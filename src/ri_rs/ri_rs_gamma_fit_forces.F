!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Nuclear forces of an energy E through the RI-RS fit coefficients Z_lP without k-points
!>        (molecules and Γ-point cells): the adjoint of the local least-squares fit of
!>        compute_Z_lP_gamma. Indices: µ, ν AOs ϕ_µ (Γ-point: image sums), l, l' RI-RS grid
!>        points r_l, P RI functions φ_P of the RI atom a, S_a the grid points of its fit sphere.
!>        The fit of atom a solves
!>
!>          A_a Z_a = d_a,   A_ll' = D_ll' + λ δ_ll' max(D_ll, f),   D_ll' = O_ll'²,
!>          O_ll' = Σ_µ ϕ_µ(r_l) ϕ_µ(r_l'),   d_lP = Σ_µν ϕ_µ(r_l) ϕ_ν(r_l) (µν|m|P),
!>
!>        on l, l' ∈ S_a (λ = TIKHONOV, f = jacobi_floor, the Jacobi scaling of the solve written
!>        back into the unscaled system). For R_lP = ∂E/∂Z_lP the adjoint system A_a B_a = R_a
!>        gives
!>
!>          dE = Σ_a Σ_{l∈S_a} Σ_{P∈a} B_lP [ d(d_lP) − Σ_{l'∈S_a} dA_ll' Z_l'P ],
!>
!>        through the AO values (dA and d(d_lP), evaluated in the AO pair form of
!>        add_rhs_derivative_terms, which stays accurate for small λ) and through the three-centre
!>        integrals in d_lP. The grid points move with their atoms (r_l = R_A(l) + s_l) and every
!>        AO image with its atom. Under a strain ε the offsets s_l stay fixed and the positions of
!>        the atoms and their images move by ε: the AO values give the virial of add_ao_value_forces,
!>        the integrals that of the three centres of every image triple (add_rhs_derivative_terms).
! **************************************************************************************************
MODULE ri_rs_gamma_fit_forces
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom,&
                                              auto_ri_type
   USE cell_types,                      ONLY: pbc
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_info,&
                                              dbcsr_iterator_blocks_left,&
                                              dbcsr_iterator_next_block,&
                                              dbcsr_iterator_readonly_start,&
                                              dbcsr_iterator_stop,&
                                              dbcsr_iterator_type,&
                                              dbcsr_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE ri_rs_ao_on_grid,                ONLY: evaluate_ao_basis_on_grid
   USE ri_rs_grid_optimization,         ONLY: jacobi_floor,&
                                              solve_Z_lP_of_cluster
   USE ri_rs_setup,                     ONLY: build_phi_on_sphere,&
                                              classify_z_lp_atoms,&
                                              lpt_assign_atoms
   USE ri_rs_three_centre_integrals,    ONLY: three_centre_context_create,&
                                              three_centre_context_release,&
                                              three_centre_image_cells_of_atom_triple,&
                                              three_centre_integral_derivatives_image_sum,&
                                              three_centre_workspace_create,&
                                              three_centre_workspace_release
   USE ri_rs_types,                     ONLY: ri_rs_ao_radius,&
                                              ri_rs_env,&
                                              three_centre_context_type,&
                                              three_centre_workspace_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_gamma_fit_forces'

   PUBLIC :: forces_stress_from_fit_coefficients_gamma

   ! Grid rows per chunk of the AO gradients and pair densities
   INTEGER, PARAMETER, PRIVATE :: grid_chunk = 1024

CONTAINS

! **************************************************************************************************
!> \brief Adds dE/dR_A of an energy E that depends on the RI-RS fit coefficients Z_lP, given
!>        R_lP = ∂E/∂Z_lP, through the adjoint of the local fit (module header). Every RI atom a is
!>        solved on a single rank or, for large fit spheres and for fewer atoms than ranks, on a
!>        ScaLAPACK rank subgroup: B_a = A_a⁻¹ R_a, with Z_a the stored Z_lP of the energy. With
!>        AUTO_RI the integrals of the reference RI basis enter through the contraction U_Pp. With
!>        virial also the stress, −dE/dε, of the same terms.
!> \param qs_env atoms
!> \param ri_rs RI-RS grid, AO and RI basis sets, ranks; mat_Z_lP gives the layout of mat_R
!> \param auto_ri AUTO_RI basis φ_p = Σ_P U_Pp φ_P of the fit
!> \param mat_R R_lP = ∂E/∂Z_lP in the layout of ri_rs%mat_Z_lP, on (a subset of) its pattern;
!>        values on grid rows outside the fit sphere of the column atom are ignored
!> \param dE_dR dE/dR_A, indexed (direction, atom); the term is added, complete on every rank
!> \param virial -dE/dε (CP2K convention of pv_virial); the term is added, complete on every
!>        rank on return (optional)
! **************************************************************************************************
   SUBROUTINE forces_stress_from_fit_coefficients_gamma(qs_env, ri_rs, auto_ri, mat_R, dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(dbcsr_type), INTENT(IN)                       :: mat_R
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: dE_dR
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT), &
         OPTIONAL                                        :: virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_fit_coefficients_gamma'

      INTEGER :: atom_P, G, handle, i_blk, idx, iphase, mepos_sub, my_group, n_big, n_groups, &
         n_loc_ri, n_local_grid, n_small, natom, phase_hi, stride_sub
      INTEGER, ALLOCATABLE, DIMENSION(:) :: ao_atoms, ao_col_start, big_list, local_grid_idx, &
         my_atoms_A, my_atoms_B, n_local_grid_atom, recv_atom_first, recv_atom_first_Z, &
         recv_offset, recv_offset_Z, recv_row_blk, recv_row_blk_Z, ref_blk_sizes, row_offset, &
         small_list, solver_group, solver_rank, sphere_row
      INTEGER, DIMENSION(:), POINTER                     :: r_blk_sizes, ri_blk_sizes
      LOGICAL                                            :: periodic_images, use_dist
      LOGICAL, ALLOCATABLE                               :: ao_nonzero(:, :), fit_atom(:)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cutoff_ri_per_atom, recv_values, &
                                                            recv_values_Z
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B_a, gradient, phi_local, U_Pp, xi, Z_a
      REAL(KIND=dp), DIMENSION(3, 3)                     :: virial_local
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env_sub
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_sub
      TYPE(three_centre_context_type)                    :: ctx_3c

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, natom=natom)
      CPASSERT(natom == ri_rs%n_atom)
      CPASSERT(SIZE(dE_dR, 1) == 3 .AND. SIZE(dE_dR, 2) == natom)
      para_env => ri_rs%para_env
      NULLIFY (para_env_sub, blacs_env_sub)
      periodic_images = ANY(ri_rs%cell%perd /= 0)

      ! Grid row blocks and RI atom columns of Z_lP; (µν|m|P) in the reference RI basis
      CALL dbcsr_get_info(ri_rs%mat_Z_lP, row_blk_size=r_blk_sizes, col_blk_size=ri_blk_sizes)
      ALLOCATE (row_offset(SIZE(r_blk_sizes)))
      row_offset(1) = 0
      DO i_blk = 2, SIZE(r_blk_sizes)
         row_offset(i_blk) = row_offset(i_blk - 1) + r_blk_sizes(i_blk - 1)
      END DO
      ALLOCATE (ref_blk_sizes(natom))
      ref_blk_sizes(:) = ri_blk_sizes
      IF (auto_ri%enabled) ref_blk_sizes(:) = auto_ri%sizes_ref_RI

      ! Fit spheres |r_l − R_a| ≤ r_c + r_RI(a) and the solvers of compute_Z_lP_gamma: every atom
      ! with RI functions, fewer atoms than ranks shared by rank subgroups
      ALLOCATE (cutoff_ri_per_atom(natom), fit_atom(natom))
      cutoff_ri_per_atom(:) = ri_rs%ri_metric%cutoff_radius + ri_rs%radius_ri_per_atom(:)
      fit_atom(:) = ri_blk_sizes(:) > 0
      CALL classify_z_lp_atoms(ri_rs, ri_rs%grid_points, cutoff_ri_per_atom, ref_blk_sizes, &
                               fit_atom, .TRUE., n_local_grid_atom, small_list, n_small, &
                               big_list, n_big, G, periodic_images)
      CALL lpt_assign_atoms(small_list, n_small, n_local_grid_atom, para_env%num_pe, &
                            para_env%mepos, my_atoms_A)
      n_groups = 1
      my_group = 0
      IF (n_big > 0) THEN
         n_groups = para_env%num_pe/G
         my_group = MIN(para_env%mepos/G, n_groups - 1)
         CALL lpt_assign_atoms(big_list, n_big, n_local_grid_atom, n_groups, my_group, my_atoms_B)
      ELSE
         ALLOCATE (my_atoms_B(0))
      END IF

      ! Solver of every atom: rank solver_rank (single-rank fit) or rank subgroup solver_group
      ALLOCATE (solver_rank(natom), solver_group(natom))
      solver_rank(:) = -1
      solver_group(:) = -1
      solver_rank(my_atoms_A) = para_env%mepos
      solver_group(my_atoms_B) = my_group
      CALL para_env%max(solver_rank)
      CALL para_env%max(solver_group)

      ! Blocks of R_lP and of the fit coefficients Z_lP of the energy to the ranks that solve
      ! their atom: the adjoint takes Z as the energy used it (with small λ, Z is determined only
      ! to the solver's rounding along the nearly singular directions of A_a, and E is not)
      CALL send_R_to_solvers(para_env, mat_R, solver_rank, solver_group, G, n_groups, &
                             recv_row_blk, recv_atom_first, recv_offset, recv_values)
      CALL send_R_to_solvers(para_env, ri_rs%mat_Z_lP, solver_rank, solver_group, G, n_groups, &
                             recv_row_blk_Z, recv_atom_first_Z, recv_offset_Z, recv_values_Z)

      ! derivative_order = 1: tables of the radial integrals one order higher for the derivatives
      CALL three_centre_context_create(ctx_3c, ri_rs%ri_metric, ri_rs%basis_set_AO, &
                                       ri_rs%basis_set_AO, ri_rs%basis_set_RI, &
                                       ri_rs%atomic_kind_set, ri_rs%cell, &
                                       natom, para_env, ri_rs%particle_set, derivative_order=1)

      ALLOCATE (gradient(3, natom), sphere_row(ri_rs%n_grid_points))
      gradient(:, :) = 0.0_dp
      sphere_row(:) = 0
      virial_local(:, :) = 0.0_dp

      ! Phase A: atoms of a single rank (LAPACK); phase B: atoms of a rank subgroup (ScaLAPACK),
      ! the subgroup ranks share the pair and row work as in compute_d_lp
      DO iphase = 1, 2
         IF (iphase == 1) THEN
            use_dist = .FALSE.
            mepos_sub = 0
            stride_sub = 1
            phase_hi = SIZE(my_atoms_A)
         ELSE
            IF (n_big == 0) CYCLE
            use_dist = .TRUE.
            ALLOCATE (para_env_sub)
            CALL para_env_sub%from_split(para_env, my_group)
            CALL cp_blacs_env_create(blacs_env=blacs_env_sub, para_env=para_env_sub)
            mepos_sub = para_env_sub%mepos
            stride_sub = para_env_sub%num_pe
            phase_hi = SIZE(my_atoms_B)
         END IF

         DO idx = 1, phase_hi
            IF (iphase == 1) THEN
               atom_P = my_atoms_A(idx)
            ELSE
               atom_P = my_atoms_B(idx)
            END IF
            n_loc_ri = ri_blk_sizes(atom_P)
            IF (n_loc_ri == 0) CYCLE

            ! ϕ_µ(r_l) on the fit sphere of atom a, exactly as in the fit
            CALL build_phi_on_sphere(ri_rs, ri_rs%eps_filter, ri_rs%grid_points, atom_P, &
                                     cutoff_ri_per_atom(atom_P), local_grid_idx, n_local_grid, &
                                     phi_local, ao_atoms, ao_col_start, &
                                     periodic_images=periodic_images, ao_nonzero=ao_nonzero)

            ! Z_a and R_a on the sphere rows
            ALLOCATE (Z_a(n_local_grid, n_loc_ri), B_a(n_local_grid, n_loc_ri))
            DO i_blk = 1, n_local_grid
               sphere_row(local_grid_idx(i_blk)) = i_blk
            END DO
            CALL R_of_atom(recv_row_blk_Z, recv_atom_first_Z, recv_offset_Z, recv_values_Z, atom_P, &
                           r_blk_sizes, row_offset, sphere_row, Z_a)
            CALL R_of_atom(recv_row_blk, recv_atom_first, recv_offset, recv_values, atom_P, &
                           r_blk_sizes, row_offset, sphere_row, B_a)
            sphere_row(local_grid_idx(1:n_local_grid)) = 0

            ! B_a = A_a⁻¹ R_a with the Jacobi-scaled solve of the fit, B = s (s D s + λ)⁻¹ s R
            IF (use_dist) THEN
               CALL solve_Z_lP_of_cluster(phi_local, B_a, ri_rs%tikhonov, para_env_sub, blacs_env_sub)
            ELSE
               CALL solve_Z_lP_of_cluster(phi_local, B_a, ri_rs%tikhonov)
            END IF

            ! Ξ_lµ = ∂/∂ϕ_µ(r_l) of Σ_lP B_lP (d_lP − Σ_l' A_ll' Z_l'P) at fixed B and Z, in the
            ! pair form of add_rhs_derivative_terms, and the derivative of the integrals
            ALLOCATE (xi(n_local_grid, SIZE(phi_local, 2)))
            xi(:, :) = 0.0_dp
            IF (auto_ri%enabled) THEN
               CALL auto_ri_contraction_of_atom(auto_ri, atom_P, U_Pp)
               CALL add_rhs_derivative_terms(ctx_3c, phi_local, ao_atoms, ao_col_start, ao_nonzero, &
                                             Z_a, B_a, atom_P, periodic_images, mepos_sub, &
                                             stride_sub, PRESENT(virial), xi, gradient, virial_local, &
                                             U_Pp)
               DEALLOCATE (U_Pp)
            ELSE
               CALL add_rhs_derivative_terms(ctx_3c, phi_local, ao_atoms, ao_col_start, ao_nonzero, &
                                             Z_a, B_a, atom_P, periodic_images, mepos_sub, &
                                             stride_sub, PRESENT(virial), xi, gradient, virial_local)
            END IF
            IF (mepos_sub == 0) CALL add_tikhonov_diagonal_term(phi_local, Z_a, B_a, ri_rs%tikhonov, xi)
            IF (use_dist) CALL para_env_sub%sum(xi)
            IF (PRESENT(virial)) THEN
               CALL add_ao_value_forces(ri_rs, local_grid_idx(1:n_local_grid), ao_atoms, ao_col_start, &
                                        xi, periodic_images, mepos_sub, stride_sub, gradient, virial_local)
            ELSE
               CALL add_ao_value_forces(ri_rs, local_grid_idx(1:n_local_grid), ao_atoms, ao_col_start, &
                                        xi, periodic_images, mepos_sub, stride_sub, gradient)
            END IF

            DEALLOCATE (xi, Z_a, B_a, phi_local, local_grid_idx, ao_atoms, ao_col_start, ao_nonzero)
         END DO

         IF (iphase == 2) THEN
            CALL cp_blacs_env_release(blacs_env_sub)
            CALL para_env_sub%free()
            DEALLOCATE (para_env_sub)
         END IF
      END DO

      CALL three_centre_context_release(ctx_3c)

      CALL para_env%sum(gradient)
      dE_dR(:, :) = dE_dR(:, :) + gradient(:, :)
      IF (PRESENT(virial)) THEN
         CALL para_env%sum(virial_local)
         virial(:, :) = virial(:, :) + virial_local(:, :)
      END IF

      DEALLOCATE (gradient, sphere_row, row_offset, ref_blk_sizes, cutoff_ri_per_atom, fit_atom, &
                  n_local_grid_atom, small_list, big_list, my_atoms_A, my_atoms_B, solver_rank, &
                  solver_group, recv_row_blk, recv_atom_first, recv_offset, recv_values, &
                  recv_row_blk_Z, recv_atom_first_Z, recv_offset_Z, recv_values_Z)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_fit_coefficients_gamma

! **************************************************************************************************
!> \brief Sends every block (grid row block, RI atom a) of R_lP (or of another matrix in the layout
!>        of Z_lP) to the ranks that solve the fit of atom a: rank solver_rank(a), or all ranks of
!>        subgroup solver_group(a) (ranks r with MIN(r/G, n_groups − 1) = solver_group(a)). The
!>        received blocks are sorted by atom.
!> \param para_env all ranks
!> \param mat_R R_lP, any distribution
!> \param solver_rank rank of the single-rank fit of every atom (-1: subgroup or no fit)
!> \param solver_group subgroup of the distributed fit of every atom (-1: single rank or no fit)
!> \param G ranks per subgroup
!> \param n_groups number of subgroups
!> \param recv_row_blk grid row block of every received block
!> \param recv_atom_first received blocks of atom a: recv_atom_first(a), ..., recv_atom_first(a+1)-1
!> \param recv_offset offset of every received block in recv_values (block in column-major order)
!> \param recv_values values of the received blocks
! **************************************************************************************************
   SUBROUTINE send_R_to_solvers(para_env, mat_R, solver_rank, solver_group, G, n_groups, &
                                recv_row_blk, recv_atom_first, recv_offset, recv_values)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(dbcsr_type), INTENT(IN)                       :: mat_R
      INTEGER, DIMENSION(:), INTENT(IN)                  :: solver_rank, solver_group
      INTEGER, INTENT(IN)                                :: G, n_groups
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: recv_row_blk, recv_atom_first, &
                                                            recv_offset
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: recv_values

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'send_R_to_solvers'

      INTEGER                                            :: col, handle, i, i_hdr, ipass, n_atom, &
                                                            n_recv, num_pe, pos, rank, row
      INTEGER, ALLOCATABLE, DIMENSION(:) :: count_atom, recv_atom, recv_count_hdr, recv_count_val, &
         recv_displ_hdr, recv_displ_val, recv_hdr, send_count_hdr, send_count_val, send_displ_hdr, &
         send_displ_val, send_hdr, sorted_off, sorted_row
      INTEGER, DIMENSION(:), POINTER                     :: c_sizes, r_sizes
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: recv_buffer, send_values
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: blk
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      num_pe = para_env%num_pe
      n_atom = SIZE(solver_rank)
      ALLOCATE (send_count_hdr(0:num_pe - 1), send_count_val(0:num_pe - 1), &
                send_displ_hdr(0:num_pe - 1), send_displ_val(0:num_pe - 1), &
                recv_count_hdr(0:num_pe - 1), recv_count_val(0:num_pe - 1), &
                recv_displ_hdr(0:num_pe - 1), recv_displ_val(0:num_pe - 1))

      ! Pass 1 counts the headers (row block, atom) and values per destination, pass 2 packs them
      DO ipass = 1, 2
         IF (ipass == 1) THEN
            send_count_hdr(:) = 0
            send_count_val(:) = 0
         ELSE
            send_displ_hdr(0) = 0
            send_displ_val(0) = 0
            DO rank = 1, num_pe - 1
               send_displ_hdr(rank) = send_displ_hdr(rank - 1) + send_count_hdr(rank - 1)
               send_displ_val(rank) = send_displ_val(rank - 1) + send_count_val(rank - 1)
            END DO
            ALLOCATE (send_hdr(MAX(1, SUM(send_count_hdr))), send_values(MAX(1, SUM(send_count_val))))
            send_count_hdr(:) = 0
            send_count_val(:) = 0
         END IF
         CALL dbcsr_iterator_readonly_start(iter, mat_R)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, blk)
            DO rank = 0, num_pe - 1
               IF (solver_rank(col) /= rank .AND. &
                   .NOT. (solver_group(col) >= 0 .AND. MIN(rank/G, n_groups - 1) == solver_group(col))) CYCLE
               IF (ipass == 2) THEN
                  pos = send_displ_hdr(rank) + send_count_hdr(rank)
                  send_hdr(pos + 1:pos + 2) = [row, col]
                  pos = send_displ_val(rank) + send_count_val(rank)
                  send_values(pos + 1:pos + SIZE(blk)) = RESHAPE(blk, [SIZE(blk)])
               END IF
               send_count_hdr(rank) = send_count_hdr(rank) + 2
               send_count_val(rank) = send_count_val(rank) + SIZE(blk)
            END DO
         END DO
         CALL dbcsr_iterator_stop(iter)
      END DO

      CALL para_env%alltoall(send_count_hdr, recv_count_hdr, 1)
      CALL para_env%alltoall(send_count_val, recv_count_val, 1)
      recv_displ_hdr(0) = 0
      recv_displ_val(0) = 0
      DO rank = 1, num_pe - 1
         recv_displ_hdr(rank) = recv_displ_hdr(rank - 1) + recv_count_hdr(rank - 1)
         recv_displ_val(rank) = recv_displ_val(rank - 1) + recv_count_val(rank - 1)
      END DO
      ALLOCATE (recv_hdr(MAX(1, SUM(recv_count_hdr))), recv_buffer(MAX(1, SUM(recv_count_val))))
      CALL para_env%alltoall(send_hdr, send_count_hdr, send_displ_hdr, recv_hdr, recv_count_hdr, &
                             recv_displ_hdr)
      CALL para_env%alltoall(send_values, send_count_val, send_displ_val, recv_buffer, &
                             recv_count_val, recv_displ_val)
      DEALLOCATE (send_hdr, send_values)

      ! Offsets of the received blocks in recv_buffer: blocks of a source rank are consecutive and
      ! in the order of their headers
      n_recv = SUM(recv_count_hdr)/2
      ALLOCATE (recv_atom(n_recv), sorted_row(n_recv), sorted_off(n_recv), recv_offset(n_recv), &
                recv_row_blk(n_recv))
      CALL dbcsr_get_info(mat_R, row_blk_size=r_sizes, col_blk_size=c_sizes)
      i = 0
      DO rank = 0, num_pe - 1
         pos = recv_displ_val(rank)
         DO i_hdr = 1, recv_count_hdr(rank)/2
            i = i + 1
            sorted_row(i) = recv_hdr(recv_displ_hdr(rank) + 2*i_hdr - 1)
            recv_atom(i) = recv_hdr(recv_displ_hdr(rank) + 2*i_hdr)
            sorted_off(i) = pos
            ! a block has the rows of its row block × the RI functions of its atom
            pos = pos + r_sizes(sorted_row(i))*c_sizes(recv_atom(i))
         END DO
      END DO
      DEALLOCATE (recv_hdr)

      ! Counting sort by atom
      ALLOCATE (count_atom(n_atom + 1), recv_atom_first(n_atom + 1))
      count_atom(:) = 0
      DO i = 1, n_recv
         count_atom(recv_atom(i)) = count_atom(recv_atom(i)) + 1
      END DO
      recv_atom_first(1) = 1
      DO i = 1, n_atom
         recv_atom_first(i + 1) = recv_atom_first(i) + count_atom(i)
      END DO
      count_atom(:) = 0
      DO i = 1, n_recv
         pos = recv_atom_first(recv_atom(i)) + count_atom(recv_atom(i))
         recv_row_blk(pos) = sorted_row(i)
         recv_offset(pos) = sorted_off(i)
         count_atom(recv_atom(i)) = count_atom(recv_atom(i)) + 1
      END DO
      CALL MOVE_ALLOC(recv_buffer, recv_values)
      DEALLOCATE (recv_atom, sorted_row, sorted_off, count_atom, send_count_hdr, send_count_val, &
                  send_displ_hdr, send_displ_val, recv_count_hdr, recv_count_val, recv_displ_hdr, &
                  recv_displ_val)

      CALL timestop(handle)

   END SUBROUTINE send_R_to_solvers

! **************************************************************************************************
!> \brief Columns of atom a on the rows of its fit sphere from the received blocks of a matrix in
!>        the layout of Z_lP (R_lP or Z_lP); rows of the blocks outside the sphere are left out
!>        (Z_lP is zero there by construction).
!> \param recv_row_blk grid row block of every received block
!> \param recv_atom_first first received block of every atom
!> \param recv_offset offset of every received block in recv_values
!> \param recv_values values of the received blocks
!> \param atom_P atom a
!> \param r_blk_sizes rows of every grid row block
!> \param row_offset first grid row − 1 of every row block
!> \param sphere_row sphere row of every grid row, 0 outside the sphere
!> \param R_a the columns of atom a on the sphere rows, overwritten
! **************************************************************************************************
   SUBROUTINE R_of_atom(recv_row_blk, recv_atom_first, recv_offset, recv_values, atom_P, &
                        r_blk_sizes, row_offset, sphere_row, R_a)
      INTEGER, DIMENSION(:), INTENT(IN)                  :: recv_row_blk, recv_atom_first, &
                                                            recv_offset
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: recv_values
      INTEGER, INTENT(IN)                                :: atom_P
      INTEGER, DIMENSION(:), INTENT(IN)                  :: r_blk_sizes, row_offset, sphere_row
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: R_a

      INTEGER                                            :: i, ib, n_rows, p, pos, r, s

      R_a(:, :) = 0.0_dp
      DO i = recv_atom_first(atom_P), recv_atom_first(atom_P + 1) - 1
         ib = recv_row_blk(i)
         n_rows = r_blk_sizes(ib)
         pos = recv_offset(i)
         DO r = 1, n_rows
            s = sphere_row(row_offset(ib) + r)
            IF (s == 0) CYCLE
            DO p = 1, SIZE(R_a, 2)
               R_a(s, p) = recv_values(pos + (p - 1)*n_rows + r)
            END DO
         END DO
      END DO

   END SUBROUTINE R_of_atom

! **************************************************************************************************
!> \brief Tikhonov part of the diagonal of A_a, λ O_ll² for O_ll > √f (constant λ f below), as
!>        derivative with respect to ϕ_µ(r_l) of −Σ_lP B_lP A_ll Z_lP:
!>
!>          Ξ_lµ += −4 λ C_ll O_ll ϕ_µ(r_l),   C_ll = Σ_P B_lP Z_lP
!>
!> \param phi ϕ_µ(r_l) on the sphere rows
!> \param Z fit coefficients Z_lP on the sphere rows
!> \param B adjoint coefficients B_lP on the sphere rows
!> \param tikhonov λ
!> \param xi Ξ_lµ, accumulated
! **************************************************************************************************
   SUBROUTINE add_tikhonov_diagonal_term(phi, Z, B, tikhonov, xi)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi, Z, B
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: xi

      INTEGER                                            :: l
      REAL(KIND=dp)                                      :: O_ll

      DO l = 1, SIZE(phi, 1)
         O_ll = DOT_PRODUCT(phi(l, :), phi(l, :))
         IF (O_ll > SQRT(jacobi_floor)) THEN
            xi(l, :) = xi(l, :) - 4.0_dp*tikhonov*DOT_PRODUCT(B(l, :), Z(l, :))*O_ll*phi(l, :)
         END IF
      END DO

   END SUBROUTINE add_tikhonov_diagonal_term

! **************************************************************************************************
!> \brief Derivative of Σ_lP B_lP (d_lP − Σ_l' D_ll' Z_l'P) through the AO values and the
!>        three-centre integrals, in the AO pair form of the fit: with ρ_µν(r_l) = ϕ_µ(r_l) ϕ_ν(r_l),
!>        d_lP = Σ_µν ρ_µν(r_l) I_µν,P and D_ll' = Σ_µν ρ_µν(r_l) ρ_µν(r_l'),
!>
!>          Σ_lP B_lP (d_lP − Σ_l' D_ll' Z_l'P) = Σ_lP Σ_µν ρ_µν(r_l) [B_lP E_µν,P − Z_lP Q_µν,P]
!>                                               + Σ_µνP Q_µν,P I_µν,P  (at fixed E, Q: derivative),
!>          Q_µν,P = Σ_l ρ_µν(r_l) B_lP,   F_µν,P = Σ_l ρ_µν(r_l) Z_lP,   E_µν,P = I_µν,P − F_µν,P,
!>
!>        E the residual of the fit of the pair densities. Per unordered AO atom pair (j, k) with the
!>        factor p_jk (2 for j ≠ k, as in compute_d_lp) and per image triple (R, S) of the integrals
!>        I_µν,P = Σ_RS (µ_R ν_S|m|P_0):
!>
!>          AO values:  Ξ_lµ += p_jk Σ_ν W_l,µν ϕ_ν(r_l),  Ξ_lν += p_jk Σ_µ W_l,µν ϕ_µ(r_l),
!>                      W_l,µν = Σ_P (B_lP E_µν,P − Z_lP Q_µν,P),
!>          integrals:  dE/dR_j += p_jk Σ_µνP Q_µν,P ∂(µ_R ν_S|m|P)/∂R_j (also k; P: minus both).
!>
!>        The virial of the integrals moves the three centres of every image triple (R, S):
!>
!>          −dE/dε_αβ −= g_j,α (r_j − r_P)_β + g_k,α (r_k − r_P)_β + p_jk Σ_µνP Q_µν,P M_µν,P,αβ,
!>          g_j,α = p_jk Σ_µνP Q_µν,P ∂_α I_µν,P/∂R_j (also k),
!>          M_µν,P,αβ = Σ_RS [∂_α(µ_R ν_S|m|P)/∂R_j R_β + ∂_α(µ_R ν_S|m|P)/∂R_k S_β],
!>
!>        r_j, r_k, r_P the positions of the triple without lattice shifts, as in the integrals.
!>        The pair form never builds C_ll' = Σ_P B_lP Z_l'P, which is large for small λ (B ∝ 1/λ),
!>        so that its terms do not cancel. With AUTO_RI the integrals are those of the reference RI
!>        functions: E = I U − F, and Q_ref = Q Uᵀ for the integral derivatives.
!>        Q, F and W of a pair come from single DGEMMs with (B_lP ; Z_lP) stored function index
!>        first; g_j, g_k and M are contracted with Q in
!>        three_centre_integral_derivatives_image_sum.
!>        OpenMP over the first atom of the pair, MPI subgroup ranks by its index as compute_d_lp;
!>        the thread partials are added in thread order.
!> \param ctx three-centre integral context
!> \param phi ϕ_µ(r_l) on the sphere rows, active AO atoms ao_atoms
!> \param ao_atoms active AO atoms
!> \param ao_col_start first column of every active AO atom; last entry n_AO + 1
!> \param ao_nonzero non-zero support of the AO atoms on the sphere rows
!> \param Z fit coefficients Z_lP on the sphere rows (RI basis of the fit)
!> \param B adjoint coefficients B_lP on the sphere rows (RI basis of the fit)
!> \param atom_P RI atom a
!> \param periodic_images Γ-point image sums
!> \param mepos rank in the subgroup
!> \param stride ranks of the subgroup
!> \param calc_virial also the virial of the integrals
!> \param xi Ξ_lµ, accumulated
!> \param gradient dE/dR_A, accumulated
!> \param virial -dE/dε of the integrals, accumulated if calc_virial
!> \param U_Pp AUTO_RI contraction U_Pp of atom a, reference × fit RI functions (optional)
! **************************************************************************************************
   SUBROUTINE add_rhs_derivative_terms(ctx, phi, ao_atoms, ao_col_start, ao_nonzero, Z, B, atom_P, &
                                       periodic_images, mepos, stride, calc_virial, xi, gradient, &
                                       virial, U_Pp)

!$    USE OMP_LIB, ONLY: omp_get_num_threads, omp_get_thread_num

      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      INTEGER, DIMENSION(:), INTENT(IN)                  :: ao_atoms, ao_col_start
      LOGICAL, DIMENSION(:, :), INTENT(IN)               :: ao_nonzero
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: Z, B
      INTEGER, INTENT(IN)                                :: atom_P
      LOGICAL, INTENT(IN)                                :: periodic_images
      INTEGER, INTENT(IN)                                :: mepos, stride
      LOGICAL, INTENT(IN)                                :: calc_virial
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: xi, gradient
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT)      :: virial
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: U_Pp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_rhs_derivative_terms'

      INTEGER :: atom_j, atom_k, beta, c, handle, i_thr, j, jj, jk, jsize, jstart, k, kk, ksize, &
                 kstart, l, l0, max_ao, my_thr, n_ao, n_img, n_items, n_ll, n_ref, n_ri, n_S, &
                 n_thr, point
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: grid_index
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells_j, cells_k
      LOGICAL                                            :: contract
      REAL(KIND=dp)                                      :: phi_k, s, w
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: work_3c
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), TARGET   :: eq_buf, i_buf, qf_buf, qref_buf, &
                                                            rho_buf, w_buf
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: BZ_pair, BZ_t, gradient_prv, phi_t, U, &
                                                            xi_t
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: EQ, I_sum, Q_ref, QF, rho, W_t
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
         POINTER                                         :: int_3c, Q_3c
      REAL(KIND=dp), DIMENSION(3)                        :: g_j, g_k, r_j, r_k, r_P
      REAL(KIND=dp), DIMENSION(3, 3)                     :: moment, virial_prv
      TYPE(three_centre_workspace_type)                  :: ws_der, ws_val

      CALL timeset(routineN, handle)
      n_S = SIZE(phi, 1)
      n_ao = SIZE(phi, 2)
      n_ri = SIZE(B, 2)
      n_items = SIZE(ao_atoms)
      ! U local, the parallel region does not refer to the optional argument
      contract = PRESENT(U_Pp)
      IF (contract) THEN
         ALLOCATE (U, SOURCE=U_Pp)
         n_ref = SIZE(U_Pp, 1)
      ELSE
         ALLOCATE (U(1, 1))
         U(:, :) = 0.0_dp
         n_ref = n_ri
      END IF
      max_ao = 0
      DO jj = 1, n_items
         max_ao = MAX(max_ao, ao_col_start(jj + 1) - ao_col_start(jj))
      END DO

      ! Function index first: ϕ_µ(r_l) as phi_t(µ, l), (B_lP ; Z_lP) as BZ_t(1:2 n_ri, l)
      ALLOCATE (phi_t(n_ao, n_S), BZ_t(2*n_ri, n_S))
      phi_t(:, :) = TRANSPOSE(phi)
      BZ_t(1:n_ri, :) = TRANSPOSE(B)
      BZ_t(n_ri + 1:2*n_ri, :) = TRANSPOSE(Z)

      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(ctx, phi_t, BZ_t, ao_atoms, ao_col_start, ao_nonzero, U, contract, atom_P, &
      !$OMP        periodic_images, mepos, stride, calc_virial, xi, gradient, virial, n_S, n_ao, &
      !$OMP        n_ri, n_ref, n_items, max_ao) &
      !$OMP PRIVATE(atom_j, atom_k, beta, c, i_thr, j, jj, jk, jsize, jstart, k, kk, ksize, &
      !$OMP         kstart, l, l0, my_thr, n_img, n_ll, n_thr, point, grid_index, cells_j, cells_k, &
      !$OMP         phi_k, s, w, work_3c, eq_buf, i_buf, qf_buf, qref_buf, rho_buf, w_buf, &
      !$OMP         BZ_pair, gradient_prv, xi_t, EQ, I_sum, Q_ref, QF, rho, W_t, int_3c, Q_3c, &
      !$OMP         g_j, g_k, r_j, r_k, r_P, moment, virial_prv, ws_der, ws_val)
      n_thr = 1
      my_thr = 0
!$    n_thr = omp_get_num_threads()
!$    my_thr = omp_get_thread_num()
      CALL three_centre_workspace_create(ws_val, ctx)
      CALL three_centre_workspace_create(ws_der, ctx, derivative_order=1)
      ! work arrays of the largest AO atom pair, allocated once per thread
      ALLOCATE (grid_index(n_S), BZ_pair(2*n_ri, n_S), xi_t(n_ao, n_S), &
                gradient_prv(3, SIZE(gradient, 2)), rho_buf(max_ao**2*grid_chunk), &
                w_buf(max_ao**2*grid_chunk), qf_buf(max_ao**2*2*n_ri), eq_buf(max_ao**2*2*n_ri), &
                qref_buf(max_ao**2*n_ref), i_buf(max_ao**2*n_ref), work_3c(0))
      xi_t(:, :) = 0.0_dp
      gradient_prv(:, :) = 0.0_dp
      virial_prv(:, :) = 0.0_dp
      ! position of the RI atom as in the integrals
      r_P = pbc(ctx%particle_set(atom_P)%r(1:3), ctx%cell)

      ! Static assignment of the first pair atom to the threads: reproducible sums
      DO jj = 1, n_items
         IF (MOD(jj - 1, n_thr) /= my_thr) CYCLE
         atom_j = ao_atoms(jj)
         IF (MOD(atom_j - 1, stride) /= mepos) CYCLE
         jstart = ao_col_start(jj)
         jsize = ao_col_start(jj + 1) - jstart
         DO kk = jj, n_items
            atom_k = ao_atoms(kk)
            kstart = ao_col_start(kk)
            ksize = ao_col_start(kk + 1) - kstart
            n_ll = 0
            DO point = 1, n_S
               IF (.NOT. (ao_nonzero(point, jj) .AND. ao_nonzero(point, kk))) CYCLE
               n_ll = n_ll + 1
               grid_index(n_ll) = point
               ! (B_lP ; Z_lP) of the common support, contiguous
               BZ_pair(:, n_ll) = BZ_t(:, point)
            END DO
            IF (n_ll == 0) CYCLE
            jk = jsize*ksize
            ! views of the pair, index (ν−1) jsize + µ, leading dimension jk
            rho(1:jk, 1:grid_chunk) => rho_buf(1:jk*grid_chunk)
            W_t(1:jk, 1:grid_chunk) => w_buf(1:jk*grid_chunk)
            QF(1:jk, 1:2*n_ri) => qf_buf(1:jk*2*n_ri)
            EQ(1:jk, 1:2*n_ri) => eq_buf(1:jk*2*n_ri)
            I_sum(1:jk, 1:n_ref) => i_buf(1:jk*n_ref)
            int_3c(1:jsize, 1:ksize, 1:n_ref) => i_buf(1:jk*n_ref)

            ! (Q, F)_µν,P = Σ_l ρ_µν(r_l) (B_lP, Z_lP),  ρ_µν(r_l) = ϕ_µ(r_l) ϕ_ν(r_l)
            QF(:, :) = 0.0_dp
            DO l0 = 1, n_ll, grid_chunk
               c = MIN(grid_chunk, n_ll - l0 + 1)
               DO l = 1, c
                  point = grid_index(l0 + l - 1)
                  DO k = 1, ksize
                     rho((k - 1)*jsize + 1:k*jsize, l) = phi_t(jstart:jstart + jsize - 1, point)* &
                                                         phi_t(kstart + k - 1, point)
                  END DO
               END DO
               CALL dgemm('N', 'T', jk, 2*n_ri, c, 1.0_dp, rho, jk, BZ_pair(:, l0:l0 + c - 1), &
                          2*n_ri, 1.0_dp, QF, jk)
            END DO
            ! Q in the reference RI basis of the integrals, Q Uᵀ with AUTO_RI
            IF (contract) THEN
               Q_ref(1:jk, 1:n_ref) => qref_buf(1:jk*n_ref)
               CALL dgemm('N', 'T', jk, n_ref, n_ri, 1.0_dp, QF, jk, U, n_ref, 0.0_dp, Q_ref, jk)
               Q_3c(1:jsize, 1:ksize, 1:n_ref) => qref_buf(1:jk*n_ref)
            ELSE
               Q_3c(1:jsize, 1:ksize, 1:n_ref) => qf_buf(1:jk*n_ri)
            END IF

            ! Image triples (R, S): I = Σ_RS (µ_R ν_S|m|P) and g_j,α = Σ_µνP Q_µν,P ∂_α I_µν,P/∂R_j
            ! (also k; P: minus both); a pair without integrals still enters through F and Q
            CALL three_centre_image_cells_of_atom_triple(ctx, atom_j, atom_k, atom_P, periodic_images, &
                                                         cells_j, cells_k, n_img)
            IF (calc_virial) THEN
               CALL three_centre_integral_derivatives_image_sum(int_3c, g_j, g_k, Q_3c, ctx, &
                                                                ws_der, ws_val, work_3c, atom_j, &
                                                                atom_k, atom_P, cells_j, cells_k, &
                                                                n_img, moment)
            ELSE
               CALL three_centre_integral_derivatives_image_sum(int_3c, g_j, g_k, Q_3c, ctx, &
                                                                ws_der, ws_val, work_3c, atom_j, &
                                                                atom_k, atom_P, cells_j, cells_k, &
                                                                n_img)
            END IF
            DEALLOCATE (cells_j, cells_k)
            IF (n_img > 0) THEN
               ! dE/dR_j += p_jk g_j, also k; P: minus both
               IF (atom_j /= atom_k) THEN
                  g_j(:) = 2.0_dp*g_j(:)
                  g_k(:) = 2.0_dp*g_k(:)
                  IF (calc_virial) moment(:, :) = 2.0_dp*moment(:, :)
               END IF
               gradient_prv(:, atom_j) = gradient_prv(:, atom_j) + g_j
               gradient_prv(:, atom_k) = gradient_prv(:, atom_k) + g_k
               gradient_prv(:, atom_P) = gradient_prv(:, atom_P) - g_j - g_k
               ! −g_j ⊗ (r_j − r_P) − g_k ⊗ (r_k − r_P) − p_jk Σ_µνP Q_µν,P M_µν,P
               IF (calc_virial) THEN
                  r_j = pbc(ctx%particle_set(atom_j)%r(1:3), ctx%cell)
                  r_k = pbc(ctx%particle_set(atom_k)%r(1:3), ctx%cell)
                  DO beta = 1, 3
                     virial_prv(:, beta) = virial_prv(:, beta) - g_j(:)*(r_j(beta) - r_P(beta)) - &
                                           g_k(:)*(r_k(beta) - r_P(beta)) - moment(:, beta)
                  END DO
               END IF
            END IF

            ! (E, −Q), E = I − F (AUTO_RI: I U − F) the residual of the fit of the pair densities
            IF (contract) THEN
               EQ(:, 1:n_ri) = QF(:, n_ri + 1:2*n_ri)
               CALL dgemm('N', 'N', jk, n_ri, n_ref, 1.0_dp, I_sum, jk, U, n_ref, -1.0_dp, EQ, jk)
            ELSE
               EQ(:, 1:n_ri) = I_sum(:, :) - QF(:, n_ri + 1:2*n_ri)
            END IF
            EQ(:, n_ri + 1:2*n_ri) = -QF(:, 1:n_ri)

            ! W_l,µν = Σ_P (B_lP E_µν,P − Z_lP Q_µν,P), then
            ! Ξ_lµ += p_jk Σ_ν W_l,µν ϕ_ν(r_l),  Ξ_lν += p_jk Σ_µ W_l,µν ϕ_µ(r_l)
            DO l0 = 1, n_ll, grid_chunk
               c = MIN(grid_chunk, n_ll - l0 + 1)
               CALL dgemm('N', 'N', jk, c, 2*n_ri, 1.0_dp, EQ, jk, BZ_pair(:, l0:l0 + c - 1), &
                          2*n_ri, 0.0_dp, W_t, jk)
               IF (atom_j /= atom_k) W_t(:, 1:c) = 2.0_dp*W_t(:, 1:c)
               DO l = 1, c
                  point = grid_index(l0 + l - 1)
                  DO k = 1, ksize
                     phi_k = phi_t(kstart + k - 1, point)
                     s = 0.0_dp
                     DO j = 1, jsize
                        w = W_t((k - 1)*jsize + j, l)
                        xi_t(jstart + j - 1, point) = xi_t(jstart + j - 1, point) + w*phi_k
                        s = s + w*phi_t(jstart + j - 1, point)
                     END DO
                     xi_t(kstart + k - 1, point) = xi_t(kstart + k - 1, point) + s
                  END DO
               END DO
            END DO
         END DO
      END DO

      ! Thread partials in thread order, Ξ_lµ += xi_t(µ, l)
      DO i_thr = 0, n_thr - 1
         IF (i_thr == my_thr) THEN
            DO l = 1, n_S
               xi(l, :) = xi(l, :) + xi_t(:, l)
            END DO
            gradient(:, :) = gradient(:, :) + gradient_prv(:, :)
            virial(:, :) = virial(:, :) + virial_prv(:, :)
         END IF
         !$OMP BARRIER
      END DO
      DEALLOCATE (grid_index, BZ_pair, xi_t, gradient_prv, rho_buf, w_buf, qf_buf, eq_buf, &
                  qref_buf, i_buf, work_3c)
      CALL three_centre_workspace_release(ws_val)
      CALL three_centre_workspace_release(ws_der)
      !$OMP END PARALLEL
      DEALLOCATE (U, phi_t, BZ_t)

      CALL timestop(handle)

   END SUBROUTINE add_rhs_derivative_terms

! **************************************************************************************************
!> \brief Forces of the derivatives Ξ_lµ = ∂E/∂ϕ_µ(r_l) on the sphere rows: the grid point
!>        r_l = R_A(l) + s_l moves with its atom, all images of ϕ_µ with the atom of µ,
!>
!>          dE/dR_A += Σ_lµ Ξ_lµ ∇Φ_µ(r_l) (δ_{A,A(l)} − δ_{A,A(µ)}),
!>
!>        with ∇Φ_µ of the same image sums and AO radius as build_phi_on_sphere, evaluated in
!>        chunks of rows (chunk i on the subgroup rank MOD(i, stride)), and the virial of the
!>        images x_T = r_l − R_µ − T, which move by ε (x_T − s_l) under a strain,
!>
!>          −dE/dε_αβ = −Σ_lµ Ξ_lµ [Σ_T ∂_α ϕ_µ(x_T) x_T,β − ∂_α Φ_µ(r_l) s_l,β].
!>
!> \param ri_rs grid, atoms, AO basis sets and cell
!> \param local_grid_idx grid row of every sphere row (the rows of xi)
!> \param ao_atoms active AO atoms
!> \param ao_col_start first column of every active AO atom; last entry n_AO + 1
!> \param xi Ξ_lµ, complete
!> \param periodic_images Γ-point image sums
!> \param mepos rank in the subgroup
!> \param stride ranks of the subgroup
!> \param gradient dE/dR_A, accumulated
!> \param virial -dE/dε, accumulated (optional)
! **************************************************************************************************
   SUBROUTINE add_ao_value_forces(ri_rs, local_grid_idx, ao_atoms, ao_col_start, xi, periodic_images, &
                                  mepos, stride, gradient, virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: local_grid_idx, ao_atoms, ao_col_start
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xi
      LOGICAL, INTENT(IN)                                :: periodic_images
      INTEGER, INTENT(IN)                                :: mepos, stride
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: gradient
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT), &
         OPTIONAL                                        :: virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_ao_value_forces'

      INTEGER                                            :: ao_atom, beta, c, col_start, handle, &
                                                            i_chunk, iactive, l, l0, mu, n_mu, n_S
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: phi_chunk, points
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dphi
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: dphi_moment
      REAL(KIND=dp), DIMENSION(3)                        :: g

      CALL timeset(routineN, handle)
      n_S = SIZE(local_grid_idx)
      i_chunk = -1
      DO l0 = 1, n_S, grid_chunk
         i_chunk = i_chunk + 1
         IF (MOD(i_chunk, stride) /= mepos) CYCLE
         c = MIN(grid_chunk, n_S - l0 + 1)
         ALLOCATE (points(3, c))
         points(:, :) = ri_rs%grid_points(:, local_grid_idx(l0:l0 + c - 1))
         DO iactive = 1, SIZE(ao_atoms)
            ao_atom = ao_atoms(iactive)
            col_start = ao_col_start(iactive)
            n_mu = ao_col_start(iactive + 1) - col_start
            ALLOCATE (phi_chunk(c, n_mu), dphi(3, c, n_mu))
            phi_chunk(:, :) = 0.0_dp
            dphi(:, :, :) = 0.0_dp
            ! ∂Φ_µ(r_l)/∂r_l, Φ_µ(r) = Σ_T ϕ_µ(r − R_µ − T) for |r − R_µ − T| ≤ r_AO(A)
            IF (PRESENT(virial)) THEN
               ALLOCATE (dphi_moment(3, 3, c, n_mu))
               dphi_moment(:, :, :, :) = 0.0_dp
               CALL evaluate_ao_basis_on_grid(phi_chunk, points, &
                                              ri_rs%basis_set_AO(ri_rs%particle_set(ao_atom)%atomic_kind% &
                                                                 kind_number)%gto_basis_set, &
                                              ri_rs%particle_set(ao_atom)%r, ri_rs%cell, dphi=dphi, &
                                              cutoff_squared=ri_rs_ao_radius(ri_rs, ao_atom)**2, &
                                              periodic_images=periodic_images, dphi_moment=dphi_moment)
               ! −Σ_µ Ξ_lµ [Σ_T ∂_α ϕ_µ(x_T) x_T,β − ∂_α Φ_µ(r_l) s_l,β]
               DO l = 1, c
                  DO beta = 1, 3
                     virial(:, beta) = virial(:, beta) - &
                                       MATMUL(dphi_moment(:, beta, l, :), &
                                              xi(l0 + l - 1, col_start:col_start + n_mu - 1)) + &
                                       MATMUL(dphi(:, l, :), xi(l0 + l - 1, col_start:col_start + n_mu - 1))* &
                                       ri_rs%grid_point_offset(beta, local_grid_idx(l0 + l - 1))
                  END DO
               END DO
               DEALLOCATE (dphi_moment)
            ELSE
               CALL evaluate_ao_basis_on_grid(phi_chunk, points, &
                                              ri_rs%basis_set_AO(ri_rs%particle_set(ao_atom)%atomic_kind% &
                                                                 kind_number)%gto_basis_set, &
                                              ri_rs%particle_set(ao_atom)%r, ri_rs%cell, dphi=dphi, &
                                              cutoff_squared=ri_rs_ao_radius(ri_rs, ao_atom)**2, &
                                              periodic_images=periodic_images)
            END IF
            DO l = 1, c
               g(:) = 0.0_dp
               DO mu = 1, n_mu
                  g(:) = g(:) + xi(l0 + l - 1, col_start + mu - 1)*dphi(:, l, mu)
               END DO
               gradient(:, ri_rs%grid_point_atom(local_grid_idx(l0 + l - 1))) = &
                  gradient(:, ri_rs%grid_point_atom(local_grid_idx(l0 + l - 1))) + g(:)
               gradient(:, ao_atom) = gradient(:, ao_atom) - g(:)
            END DO
            DEALLOCATE (phi_chunk, dphi)
         END DO
         DEALLOCATE (points)
      END DO

      CALL timestop(handle)

   END SUBROUTINE add_ao_value_forces

END MODULE ri_rs_gamma_fit_forces
