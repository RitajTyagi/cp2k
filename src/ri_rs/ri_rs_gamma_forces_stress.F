!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Nuclear forces of energies of the RI-RS representation without k-points (molecules and
!>        Γ-point cells) from their derivatives with respect to the AO values on the grid, the RI
!>        metric M and the interaction V in the RI basis. Indices: µ AOs ϕ_µ (Γ-point: image sums
!>        Φ_µ(r) = Σ_T ϕ_µ(r − T)), l grid points r_l, P, Q RI functions φ_P, A atoms. The grid
!>        points move with their atoms, r_l = R_A(l) + s_l, all images of an AO with its atom.
! **************************************************************************************************
MODULE ri_rs_gamma_forces_stress
   USE ai_contraction,                  ONLY: ab_contract
   USE auto_ri_types,                   ONLY: auto_ri_type
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE coulomb_integral_interface,      ONLY: compute_coulomb_2c_derivs,&
                                              coulomb_integral_cleanup,&
                                              coulomb_integral_context_type,&
                                              coulomb_integral_init
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_distribution_release, dbcsr_distribution_type, dbcsr_get_info, &
        dbcsr_get_readonly_block_p, dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, &
        dbcsr_iterator_readonly_start, dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_release, &
        dbcsr_type, dbcsr_type_antisymmetric, dbcsr_type_symmetric
   USE cp_dbcsr_operations,             ONLY: copy_fm_to_dbcsr,&
                                              cp_dbcsr_dist2d_to_dist
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_transpose
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE distribution_2d_types,           ONLY: distribution_2d_type
   USE integral_library_types,          ONLY: coulomb_operator_type,&
                                              library_libint
   USE kinds,                           ONLY: dp
   USE kpoint_coulomb_2c,               ONLY: ewald_reciprocal_forces_stress
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_release,&
                                              kpoint_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: ncoset
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type,&
                                              release_neighbor_list_sets
   USE qs_tensors,                      ONLY: build_2c_derivatives,&
                                              build_2c_neighbor_lists
   USE r12_fundamentals,                ONLY: r12_fundamentals_init
   USE ri_rs_ao_on_grid,                ONLY: evaluate_ao_basis_on_grid
   USE ri_rs_types,                     ONLY: ri_rs_ao_radius,&
                                              ri_rs_env
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_gamma_forces_stress'

   PUBLIC :: forces_from_ao_values_on_grid, metric_and_interaction_adjoints, &
             forces_from_two_centre_matrix, forces_from_reciprocal_ewald_sum, &
             ri_matrix_to_reference_basis

CONTAINS

! **************************************************************************************************
!> \brief Forces of an energy E(ϕ) through the AO values on the grid, from Ξ_lµ = ∂E/∂Φ_µ(r_l),
!>
!>          dE/dR_A = Σ_lµ Ξ_lµ ∇Φ_µ(r_l) (δ_A,A(l) − δ_A,A(µ)),
!>
!>        ∇Φ_µ the gradient with respect to the point r of the AO values of
!>        build_ao_values_on_grid_dbcsr (same images and radius). Ξ is evaluated block by block of
!>        ϕ on the rank that owns the block. Under a strain ε the images x_T = r_l − R_µ − T of
!>        Φ_µ(r_l) = Σ_T ϕ_µ(x_T) move by ε (x_T − s_l), s_l = r_l − R_A(l) the fixed offset of the
!>        grid point from its atom, so
!>
!>          −dE/dε_αβ = −Σ_lµ Ξ_lµ [Σ_T ∂_α ϕ_µ(x_T) x_T,β − ∂_α Φ_µ(r_l) s_l,β].
!>
!> \param ri_rs grid r_l, the atom of every grid point, AO basis and radii
!> \param mat_xi Ξ_lµ, with the row blocks and the column blocks of ri_rs%mat_phi_mu_l
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom); the term is added, complete on
!>        every rank on return
!> \param virial -dE/dε (CP2K convention of pv_virial); the term is added, complete on every
!>        rank on return
! **************************************************************************************************
   SUBROUTINE forces_from_ao_values_on_grid(ri_rs, mat_xi, dE_dR, virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(dbcsr_type), INTENT(IN)                       :: mat_xi
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: dE_dR
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT), &
         OPTIONAL                                        :: virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_from_ao_values_on_grid'

      INTEGER                                            :: atom_l, beta, handle, i_blk, iatom, &
                                                            ikind, l, n_rows, row_first
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: row_start
      INTEGER, DIMENSION(:), POINTER                     :: r_blk_sizes
      LOGICAL                                            :: periodic_images
      REAL(KIND=dp)                                      :: gradient(3), virial_local(3, 3)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dE_dR_local, phi
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dphi
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: dphi_moment
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xi_block
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(gto_basis_set_type), POINTER                  :: ao_basis

      CALL timeset(routineN, handle)

      periodic_images = ANY(ri_rs%cell%perd /= 0)
      virial_local(:, :) = 0.0_dp
      CALL dbcsr_get_info(mat_xi, row_blk_size=r_blk_sizes)
      ALLOCATE (row_start(SIZE(r_blk_sizes)))
      row_start(1) = 1
      DO i_blk = 2, SIZE(r_blk_sizes)
         row_start(i_blk) = row_start(i_blk - 1) + r_blk_sizes(i_blk - 1)
      END DO
      ALLOCATE (dE_dR_local(3, SIZE(dE_dR, 2)))
      dE_dR_local(:, :) = 0.0_dp

      ! ∇Φ_µ(r_l) of the block, as ϕ in build_ao_values_on_grid_dbcsr, contracted with Ξ_lµ
      CALL dbcsr_iterator_readonly_start(iter, mat_xi)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, i_blk, iatom, xi_block)
         n_rows = SIZE(xi_block, 1)
         row_first = row_start(i_blk)
         ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
         ao_basis => ri_rs%basis_set_AO(ikind)%gto_basis_set
         ALLOCATE (phi(n_rows, SIZE(xi_block, 2)), dphi(3, n_rows, SIZE(xi_block, 2)))
         phi(:, :) = 0.0_dp
         dphi(:, :, :) = 0.0_dp
         IF (PRESENT(virial)) THEN
            ALLOCATE (dphi_moment(3, 3, n_rows, SIZE(xi_block, 2)))
            dphi_moment(:, :, :, :) = 0.0_dp
            CALL evaluate_ao_basis_on_grid(phi, ri_rs%grid_points(:, row_first:row_first + n_rows - 1), &
                                           ao_basis, ri_rs%particle_set(iatom)%r, ri_rs%cell, dphi=dphi, &
                                           cutoff_squared=ri_rs_ao_radius(ri_rs, iatom)**2, &
                                           periodic_images=periodic_images, dphi_moment=dphi_moment)
            ! −Σ_µ Ξ_lµ [Σ_T ∂_α ϕ_µ(x_T) x_T,β − ∂_α Φ_µ(r_l) s_l,β]
            DO l = 1, n_rows
               DO beta = 1, 3
                  virial_local(:, beta) = virial_local(:, beta) - &
                                          MATMUL(dphi_moment(:, beta, l, :), xi_block(l, :)) + &
                                          MATMUL(dphi(:, l, :), xi_block(l, :))* &
                                          ri_rs%grid_point_offset(beta, row_first + l - 1)
               END DO
            END DO
            DEALLOCATE (dphi_moment)
         ELSE
            CALL evaluate_ao_basis_on_grid(phi, ri_rs%grid_points(:, row_first:row_first + n_rows - 1), &
                                           ao_basis, ri_rs%particle_set(iatom)%r, ri_rs%cell, dphi=dphi, &
                                           cutoff_squared=ri_rs_ao_radius(ri_rs, iatom)**2, &
                                           periodic_images=periodic_images)
         END IF
         DO l = 1, n_rows
            ! Σ_µ Ξ_lµ ∇Φ_µ(r_l): + on the atom of r_l, − on the atom of the AOs µ
            gradient(1) = SUM(xi_block(l, :)*dphi(1, l, :))
            gradient(2) = SUM(xi_block(l, :)*dphi(2, l, :))
            gradient(3) = SUM(xi_block(l, :)*dphi(3, l, :))
            atom_l = ri_rs%grid_point_atom(row_first + l - 1)
            dE_dR_local(:, atom_l) = dE_dR_local(:, atom_l) + gradient
            dE_dR_local(:, iatom) = dE_dR_local(:, iatom) - gradient
         END DO
         DEALLOCATE (phi, dphi)
      END DO
      CALL dbcsr_iterator_stop(iter)

      CALL ri_rs%para_env%sum(dE_dR_local)
      dE_dR(:, :) = dE_dR + dE_dR_local
      IF (PRESENT(virial)) THEN
         CALL ri_rs%para_env%sum(virial_local)
         virial(:, :) = virial + virial_local
      END IF
      DEALLOCATE (dE_dR_local, row_start)

      CALL timestop(handle)

   END SUBROUTINE forces_from_ao_values_on_grid

! **************************************************************************************************
!> \brief Derivatives of E(Ṽ), Ṽ = M⁺ V M⁺, with respect to V and the RI metric M for the smooth
!>        regularized inverse M⁺ = U diag(f(λ)) Uᵀ of M = U diag(λ) Uᵀ, f(λ) = λ/(λ² + µ²),
!>        µ = ε Tr M/n, from Φ̃ = ∂E/∂Ṽ (symmetric):
!>
!>          Γ^V = M⁺ Φ̃ M⁺,
!>          G   = V M⁺ Φ̃ + Φ̃ M⁺ V   (= ∂E/∂M⁺),
!>          Γ^M = U [ (Uᵀ G U) ∘ F + 1 (ε/n) Σ_k (Uᵀ G U)_kk ∂f(λ_k)/∂µ ] Uᵀ,
!>          F_ij = (µ² − λ_i λ_j)/[(λ_i² + µ²)(λ_j² + µ²)],   ∂f/∂µ = −2µλ/(λ² + µ²)²,
!>
!>        so that dE = Tr[Γ^V dV] + Tr[Γ^M dM] (regularized_metric_inverse_adjoint for distributed
!>        real matrices).
!> \param Phi Φ̃
!> \param eigenvectors U
!> \param eigenvalues λ
!> \param relative_eps ε
!> \param interaction V
!> \param gamma_V Γ^V, created here
!> \param gamma_M Γ^M, created here
! **************************************************************************************************
   SUBROUTINE metric_and_interaction_adjoints(Phi, eigenvectors, eigenvalues, relative_eps, &
                                              interaction, gamma_V, gamma_M)
      TYPE(cp_fm_type), INTENT(IN)                       :: Phi, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenvalues
      REAL(KIND=dp), INTENT(IN)                          :: relative_eps
      TYPE(cp_fm_type), INTENT(IN)                       :: interaction
      TYPE(cp_fm_type), INTENT(OUT)                      :: gamma_V, gamma_M

      CHARACTER(LEN=*), PARAMETER :: routineN = 'metric_and_interaction_adjoints'

      INTEGER                                            :: handle, i, i_col, i_row, j, n, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: mu, mu_term
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: f
      TYPE(cp_fm_type)                                   :: inverse, work_1, work_2

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(Phi, nrow_global=n)
      CALL cp_fm_create(inverse, Phi%matrix_struct)
      CALL cp_fm_create(work_1, Phi%matrix_struct)
      CALL cp_fm_create(work_2, Phi%matrix_struct)
      CALL cp_fm_create(gamma_V, Phi%matrix_struct)
      CALL cp_fm_create(gamma_M, Phi%matrix_struct)

      ! M⁺ = U diag(f(λ)) Uᵀ
      mu = relative_eps*SUM(eigenvalues)/REAL(n, dp)
      ALLOCATE (f(n))
      f(:) = eigenvalues/(eigenvalues**2 + mu**2)
      CALL cp_fm_to_fm(eigenvectors, work_1)
      CALL cp_fm_column_scale(work_1, f)
      CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, work_1, eigenvectors, 0.0_dp, inverse)

      ! Γ^V = (M⁺ Φ̃) M⁺
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, inverse, Phi, 0.0_dp, work_1)
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, work_1, inverse, 0.0_dp, gamma_V)

      ! G = V (M⁺ Φ̃) + [V (M⁺ Φ̃)]ᵀ
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, interaction, work_1, 0.0_dp, work_2)
      CALL cp_fm_transpose(work_2, work_1)
      CALL cp_fm_scale_and_add(1.0_dp, work_2, 1.0_dp, work_1)

      ! G̃ = Uᵀ G U, then G̃_ij F_ij and the term of µ on the diagonal
      CALL parallel_gemm("T", "N", n, n, n, 1.0_dp, eigenvectors, work_2, 0.0_dp, work_1)
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, work_1, eigenvectors, 0.0_dp, work_2)
      CALL cp_fm_get_info(work_2, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      mu_term = 0.0_dp
      DO i_col = 1, ncol_local
         j = col_indices(i_col)
         DO i_row = 1, nrow_local
            i = row_indices(i_row)
            IF (i == j) mu_term = mu_term - work_2%local_data(i_row, i_col)*2.0_dp*mu*eigenvalues(i)/ &
                                  (eigenvalues(i)**2 + mu**2)**2
         END DO
      END DO
      CALL work_2%matrix_struct%para_env%sum(mu_term)
      DO i_col = 1, ncol_local
         j = col_indices(i_col)
         DO i_row = 1, nrow_local
            i = row_indices(i_row)
            work_2%local_data(i_row, i_col) = work_2%local_data(i_row, i_col)* &
                                              (mu**2 - eigenvalues(i)*eigenvalues(j))/ &
                                              ((eigenvalues(i)**2 + mu**2)*(eigenvalues(j)**2 + mu**2))
            IF (i == j) work_2%local_data(i_row, i_col) = work_2%local_data(i_row, i_col) + &
                                                          relative_eps*mu_term/REAL(n, dp)
         END DO
      END DO

      ! Γ^M = U G̃' Uᵀ
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, eigenvectors, work_2, 0.0_dp, work_1)
      CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, work_1, eigenvectors, 0.0_dp, gamma_M)

      DEALLOCATE (f)
      CALL cp_fm_release(inverse)
      CALL cp_fm_release(work_1)
      CALL cp_fm_release(work_2)

      CALL timestop(handle)

   END SUBROUTINE metric_and_interaction_adjoints

! **************************************************************************************************
!> \brief With AUTO_RI, the derivative of an energy with respect to a matrix of the reference RI
!>        functions, A_PQ, from that with respect to A_pq = Σ_PQ U_Pp A_PQ U_Qq of the AUTO_RI
!>        functions (frozen U): Γ_ref = U Γ Uᵀ
!> \param auto_ri AUTO_RI basis with its contraction U^A of every atom A
!> \param gamma_opt Γ, n_opt x n_opt
!> \param gamma_ref Γ_ref, n_ref x n_ref, created here
! **************************************************************************************************
   SUBROUTINE ri_matrix_to_reference_basis(auto_ri, gamma_opt, gamma_ref)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(cp_fm_type), INTENT(IN)                       :: gamma_opt
      TYPE(cp_fm_type), INTENT(OUT)                      :: gamma_ref

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ri_matrix_to_reference_basis'

      INTEGER                                            :: handle, i_col, i_row, iatom, n_opt, &
                                                            n_ref, ncol_local, nrow_local, p_ref
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_opt, first_opt, first_ref
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      TYPE(cp_blacs_env_type), POINTER                   :: context
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ref, struct_U
      TYPE(cp_fm_type)                                   :: fm_U, fm_UG

      CALL timeset(routineN, handle)

      n_ref = SUM(auto_ri%sizes_ref_RI)
      n_opt = SUM(auto_ri%sizes_opt_RI)
      ALLOCATE (first_ref(SIZE(auto_ri%sizes_ref_RI)), first_opt(SIZE(auto_ri%sizes_opt_RI)), &
                atom_of_opt(n_opt))
      first_ref(1) = 0
      first_opt(1) = 0
      DO iatom = 2, SIZE(first_ref)
         first_ref(iatom) = first_ref(iatom - 1) + auto_ri%sizes_ref_RI(iatom - 1)
         first_opt(iatom) = first_opt(iatom - 1) + auto_ri%sizes_opt_RI(iatom - 1)
      END DO
      DO iatom = 1, SIZE(first_opt)
         atom_of_opt(first_opt(iatom) + 1:first_opt(iatom) + auto_ri%sizes_opt_RI(iatom)) = iatom
      END DO

      ! U_Pp, n_ref x n_opt, block diagonal with the atom-local blocks U^A (as
      ! auto_ri_contract_ri_matrix)
      context => gamma_opt%matrix_struct%context
      NULLIFY (struct_U, struct_ref)
      CALL cp_fm_struct_create(struct_U, context=context, nrow_global=n_ref, ncol_global=n_opt)
      CALL cp_fm_struct_create(struct_ref, context=context, nrow_global=n_ref, ncol_global=n_ref)
      CALL cp_fm_create(fm_U, struct_U)
      CALL cp_fm_create(fm_UG, struct_U)
      CALL cp_fm_create(gamma_ref, struct_ref)
      CALL cp_fm_struct_release(struct_U)
      CALL cp_fm_struct_release(struct_ref)
      CALL cp_fm_set_all(fm_U, 0.0_dp)
      CALL cp_fm_get_info(fm_U, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         iatom = atom_of_opt(col_indices(i_col))
         DO i_row = 1, nrow_local
            p_ref = row_indices(i_row) - first_ref(iatom)
            IF (p_ref < 1 .OR. p_ref > auto_ri%sizes_ref_RI(iatom)) CYCLE
            fm_U%local_data(i_row, i_col) = auto_ri%U_Pp_atom(auto_ri%U_Pp_atom_offset(iatom) + &
                                                              p_ref - 1 + auto_ri%sizes_ref_RI(iatom)* &
                                                              (col_indices(i_col) - first_opt(iatom) - 1))
         END DO
      END DO

      ! Γ_ref = (U Γ) Uᵀ
      CALL parallel_gemm("N", "N", n_ref, n_opt, n_opt, 1.0_dp, fm_U, gamma_opt, 0.0_dp, fm_UG)
      CALL parallel_gemm("N", "T", n_ref, n_ref, n_opt, 1.0_dp, fm_UG, fm_U, 0.0_dp, gamma_ref)

      CALL cp_fm_release(fm_U)
      CALL cp_fm_release(fm_UG)
      DEALLOCATE (first_ref, first_opt, atom_of_opt)

      CALL timestop(handle)

   END SUBROUTINE ri_matrix_to_reference_basis

! **************************************************************************************************
!> \brief Forces of f Tr[Γ A] for a two-centre matrix of the functions of the RI_AUX basis,
!>        lattice-summed in a periodic cell, A_PQ = Σ_T (P|v|Q T), with the neighbour list and the
!>        integral engine of its values (RI_2c_integral_mat, build_2c_integrals): with the
!>        derivatives D_PQ = Σ_T ∂(P|v|Q T)/∂R_A(P) of the first centre (build_2c_derivatives) and
!>        Γ symmetric,
!>
!>          dE/dR_A = 2 f Σ_{P∈A, Q∈B} Γ_PQ D_PQ = −dE/dR_B   (atom pairs A ≠ B, each once).
!>
!>        The pairs of one atom with its own images do not move. Under a strain every pair term
!>        (P|v|Q T) changes with the separation R_A − R_B − T (virial_of_two_centre_matrix).
!> \param qs_env atoms, cell, RI_AUX basis and the 2D distribution
!> \param gamma Γ (symmetric), n x n with n the functions of the RI_AUX basis
!> \param v_operator v
!> \param factor f
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom); the term is added, complete on
!>        every rank on return
!> \param virial -dE/dε (CP2K convention of pv_virial); the term is added, complete on every
!>        rank on return
! **************************************************************************************************
   SUBROUTINE forces_from_two_centre_matrix(qs_env, gamma, v_operator, factor, dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: gamma
      TYPE(coulomb_operator_type), INTENT(IN)            :: v_operator
      REAL(KIND=dp), INTENT(IN)                          :: factor
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: dE_dR
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT), &
         OPTIONAL                                        :: virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_from_two_centre_matrix'

      INTEGER                                            :: handle, i_xyz, icol, irow, natom, nkind
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: sizes_RI
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: term
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dE_dR_local
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: der_block, gamma_block
      TYPE(dbcsr_distribution_type)                      :: dbcsr_dist
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_type)                                   :: gamma_dbcsr
      TYPE(dbcsr_type), DIMENSION(1, 3)                  :: derivatives
      TYPE(distribution_2d_type), POINTER                :: dist_2d
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_RI
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: nl_2c
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      NULLIFY (nl_2c, dist_2d)
      CALL get_qs_env(qs_env, para_env=para_env, distribution_2d=dist_2d, qs_kind_set=qs_kind_set, &
                      nkind=nkind, natom=natom)
      ALLOCATE (basis_set_RI(nkind))
      CALL basis_set_list_setup(basis_set_RI, "RI_AUX", qs_kind_set)

      ! D_PQ of the atom pairs of the neighbour list of the values, in symmetric storage
      CALL build_2c_neighbor_lists(nl_2c, basis_set_RI, basis_set_RI, v_operator, "RI_RS_2c_der", &
                                   qs_env, sym_ij=.TRUE., dist_2d=dist_2d)
      CALL cp_dbcsr_dist2d_to_dist(dist_2d, dbcsr_dist)
      ALLOCATE (sizes_RI(natom))
      CALL sizes_of_ri_atoms(qs_env, basis_set_RI, sizes_RI)
      DO i_xyz = 1, 3
         CALL dbcsr_create(derivatives(1, i_xyz), "d(P|v|Q)", dbcsr_dist, dbcsr_type_antisymmetric, &
                           sizes_RI, sizes_RI)
      END DO
      CALL build_2c_derivatives(derivatives, 0.0_dp, qs_env, nl_2c, basis_set_RI, basis_set_RI, &
                                v_operator)

      ! Γ in the same distribution and symmetric storage: the blocks of Γ and D at the stored
      ! coordinates (P, Q) are on the same rank, D_PQ = ∂(P|v|Q)/∂R_A(P) also for A(P) > A(Q)
      CALL dbcsr_create(gamma_dbcsr, "Gamma", dbcsr_dist, dbcsr_type_symmetric, sizes_RI, sizes_RI)
      CALL copy_fm_to_dbcsr(gamma, gamma_dbcsr, keep_sparsity=.FALSE.)
      CALL dbcsr_distribution_release(dbcsr_dist)
      IF (PRESENT(virial)) THEN
         CALL virial_of_two_centre_matrix(qs_env, nl_2c, gamma_dbcsr, basis_set_RI, v_operator, &
                                          factor, virial)
      END IF
      CALL release_neighbor_list_sets(nl_2c)

      ALLOCATE (dE_dR_local(3, SIZE(dE_dR, 2)))
      dE_dR_local(:, :) = 0.0_dp
      DO i_xyz = 1, 3
         CALL dbcsr_iterator_readonly_start(iter, derivatives(1, i_xyz))
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, irow, icol, der_block)
            IF (irow == icol) CYCLE
            CALL dbcsr_get_readonly_block_p(gamma_dbcsr, irow, icol, gamma_block, found)
            CPASSERT(found)
            ! blocks (A, B) and (B, A) of the symmetric Γ and A
            term = 2.0_dp*factor*SUM(der_block*gamma_block)
            dE_dR_local(i_xyz, irow) = dE_dR_local(i_xyz, irow) + term
            dE_dR_local(i_xyz, icol) = dE_dR_local(i_xyz, icol) - term
         END DO
         CALL dbcsr_iterator_stop(iter)
         CALL dbcsr_release(derivatives(1, i_xyz))
      END DO
      CALL dbcsr_release(gamma_dbcsr)
      CALL para_env%sum(dE_dR_local)
      dE_dR(:, :) = dE_dR + dE_dR_local
      DEALLOCATE (dE_dR_local, basis_set_RI)
      DEALLOCATE (sizes_RI)

      CALL timestop(handle)

   END SUBROUTINE forces_from_two_centre_matrix

! **************************************************************************************************
!> \brief Virial of f Tr[Γ A] for A_PQ = Σ_T (P|v|Q T) (forces_from_two_centre_matrix): every pair
!>        (A, B T) of the neighbour list adds its gradient times the separation of the centres,
!>
!>          −dE/dε_αβ = −Σ_pairs p f Σ_{P∈A, Q∈B} Γ_PQ ∂_α(P|v|Q T)/∂R_A (R_A − R_B − T)_β,
!>
!>        p = 2 for A ≠ B (one of (A, B) and (B, A) is listed), p = 1 for an atom and its own
!>        images (all T listed). The pairs of the rank are those of its blocks of Γ.
!> \param qs_env atoms and the RI_AUX basis
!> \param nl_2c symmetric neighbour list of the pairs, distributed as gamma_dbcsr
!> \param gamma_dbcsr Γ in symmetric storage
!> \param basis_set_RI RI_AUX basis of every kind
!> \param v_operator v
!> \param factor f
!> \param virial -dE/dε (CP2K convention of pv_virial); the term is added, complete on every
!>        rank on return
! **************************************************************************************************
   SUBROUTINE virial_of_two_centre_matrix(qs_env, nl_2c, gamma_dbcsr, basis_set_RI, v_operator, &
                                          factor, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: nl_2c
      TYPE(dbcsr_type), INTENT(IN)                       :: gamma_dbcsr
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_RI
      TYPE(coulomb_operator_type), INTENT(IN)            :: v_operator
      REAL(KIND=dp), INTENT(IN)                          :: factor
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT)      :: virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'virial_of_two_centre_matrix'

      INTEGER                                            :: handle, i_xyz, iatom, ikind, iset, &
                                                            jatom, jkind, jset, max_l, ncoi, ncoj, &
                                                            sgfi, sgfj
      INTEGER, DIMENSION(:), POINTER                     :: lmax_i, lmax_j, lmin_i, lmin_j, npgfi, &
                                                            npgfj, nsgfi, nsgfj
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf_i, first_sgf_j
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: pair_factor
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dij_contr, gamma_ij
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dij
      REAL(KIND=dp), DIMENSION(3)                        :: rij, term
      REAL(KIND=dp), DIMENSION(3, 3)                     :: virial_local
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: gamma_block, rpgf_i, rpgf_j, sphi_i, &
                                                            sphi_j, zeti, zetj
      TYPE(coulomb_integral_context_type)                :: context
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env)
      max_l = 0
      DO ikind = 1, SIZE(basis_set_RI)
         max_l = MAX(max_l, MAXVAL(basis_set_RI(ikind)%gto_basis_set%lmax))
      END DO
      CALL r12_fundamentals_init(2*max_l + 1, v_operator, para_env)
      CALL coulomb_integral_init(context, max_am_2c=max_l, derivative_order=1, library=library_libint)
      virial_local(:, :) = 0.0_dp

      CALL neighbor_list_iterator_create(nl_iterator, nl_2c)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         ! pair (A, B T), r_AB = R_B + T − R_A
         CALL get_iterator_info(nl_iterator, ikind=ikind, jkind=jkind, iatom=iatom, jatom=jatom, r=rij)
         IF (NORM2(rij) <= 0.0_dp) CYCLE
         ! Γ_PQ of the pair, P ∈ A, Q ∈ B, from the stored block (min, max)
         IF (iatom <= jatom) THEN
            CALL dbcsr_get_readonly_block_p(gamma_dbcsr, iatom, jatom, gamma_block, found)
         ELSE
            CALL dbcsr_get_readonly_block_p(gamma_dbcsr, jatom, iatom, gamma_block, found)
         END IF
         CPASSERT(found)
         pair_factor = MERGE(1.0_dp, 2.0_dp, iatom == jatom)
         CALL get_gto_basis_set(basis_set_RI(ikind)%gto_basis_set, first_sgf=first_sgf_i, lmax=lmax_i, &
                                lmin=lmin_i, npgf=npgfi, nsgf_set=nsgfi, pgf_radius=rpgf_i, sphi=sphi_i, &
                                zet=zeti)
         CALL get_gto_basis_set(basis_set_RI(jkind)%gto_basis_set, first_sgf=first_sgf_j, lmax=lmax_j, &
                                lmin=lmin_j, npgf=npgfj, nsgf_set=nsgfj, pgf_radius=rpgf_j, sphi=sphi_j, &
                                zet=zetj)
         DO iset = 1, SIZE(npgfi)
            ncoi = npgfi(iset)*ncoset(lmax_i(iset))
            sgfi = first_sgf_i(1, iset)
            DO jset = 1, SIZE(npgfj)
               ncoj = npgfj(jset)*ncoset(lmax_j(jset))
               sgfj = first_sgf_j(1, jset)
               ALLOCATE (dij(ncoi, ncoj, 3), dij_contr(nsgfi(iset), nsgfj(jset)), &
                         gamma_ij(nsgfi(iset), nsgfj(jset)))
               IF (iatom <= jatom) THEN
                  gamma_ij(:, :) = gamma_block(sgfi:sgfi + nsgfi(iset) - 1, sgfj:sgfj + nsgfj(jset) - 1)
               ELSE
                  gamma_ij(:, :) = TRANSPOSE(gamma_block(sgfj:sgfj + nsgfj(jset) - 1, &
                                                         sgfi:sgfi + nsgfi(iset) - 1))
               END IF
               ! ∂(P|v|Q T)/∂R_A with R_A = 0, R_B + T = r_AB
               dij(:, :, :) = 0.0_dp
               CALL compute_coulomb_2c_derivs(dij, lmin_i(iset), lmax_i(iset), npgfi(iset), zeti(:, iset), &
                                              rpgf_i(:, iset), [0.0_dp, 0.0_dp, 0.0_dp], lmin_j(jset), &
                                              lmax_j(jset), npgfj(jset), zetj(:, jset), rpgf_j(:, jset), &
                                              rij, NORM2(rij), context, v_operator)
               DO i_xyz = 1, 3
                  dij_contr(:, :) = 0.0_dp
                  CALL ab_contract(dij_contr, dij(:, :, i_xyz), sphi_i(:, sgfi:), sphi_j(:, sgfj:), &
                                   ncoi, ncoj, nsgfi(iset), nsgfj(jset))
                  term(i_xyz) = pair_factor*factor*SUM(gamma_ij*dij_contr)
               END DO
               ! −term ⊗ (R_A − R_B − T) = term ⊗ r_AB
               DO i_xyz = 1, 3
                  virial_local(:, i_xyz) = virial_local(:, i_xyz) + term(:)*rij(i_xyz)
               END DO
               DEALLOCATE (dij, dij_contr, gamma_ij)
            END DO
         END DO
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)
      CALL coulomb_integral_cleanup(context)

      CALL para_env%sum(virial_local)
      virial(:, :) = virial + virial_local

      CALL timestop(handle)

   END SUBROUTINE virial_of_two_centre_matrix

! **************************************************************************************************
!> \brief Number of RI_AUX basis functions of every atom
!> \param qs_env atoms
!> \param basis_set_RI RI_AUX basis of every kind
!> \param sizes_RI number of functions of every atom
! **************************************************************************************************
   SUBROUTINE sizes_of_ri_atoms(qs_env, basis_set_RI, sizes_RI)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_RI
      INTEGER, DIMENSION(:), INTENT(OUT)                 :: sizes_RI

      INTEGER                                            :: iatom
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL get_qs_env(qs_env, particle_set=particle_set)
      DO iatom = 1, SIZE(sizes_RI)
         sizes_RI(iatom) = basis_set_RI(particle_set(iatom)%atomic_kind%kind_number)%gto_basis_set%nsgf
      END DO

   END SUBROUTINE sizes_of_ri_atoms

! **************************************************************************************************
!> \brief Forces of f Tr[Γ V^erf(ω)] for the reciprocal Ewald sum of a 3D cell at the Γ-point
!>        (add_ewald_reciprocal), V^erf(ω)_PQ = (4π/Ω) Σ_{G≠0} e^{−G²/4ω²}/G² ρ_P(G) ρ_Q(G)*
!>        − π/(Ω ω²) c_P c_Q, with the k-point routine at q = 0 (ewald_reciprocal_forces_stress):
!>
!>          dE/dR_A = −2 f Σ_{G≠0} (4π/Ω) e^{−G²/4ω²}/G² G Im Σ_{P∈A} (Γ ρ)_P* ρ_P,
!>
!>        and the virial of the same routine (G → (1 − εᵀ) G at fixed G·R, Ω → (1 + Tr ε) Ω, also
!>        for the term −π/(Ω ω²) c_P c_Q). The source rank sums over all G vectors with the
!>        replicated Γ.
!> \param qs_env atoms, cell and the RI_AUX basis
!> \param gamma Γ (symmetric), n x n with n the functions of the RI_AUX basis
!> \param omega ω
!> \param factor f
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom); the term is added, complete on
!>        every rank on return
!> \param virial -dE/dε (CP2K convention of pv_virial); the term is added, complete on every
!>        rank on return
! **************************************************************************************************
   SUBROUTINE forces_from_reciprocal_ewald_sum(qs_env, gamma, omega, factor, dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: gamma
      REAL(KIND=dp), INTENT(IN)                          :: omega, factor
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: dE_dR
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT), &
         OPTIONAL                                        :: virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_from_reciprocal_ewald_sum'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: gamma_q
      INTEGER                                            :: handle, n, n_q
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: owned_q
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: weights
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dE_dR_local, gamma_full
      REAL(KIND=dp), DIMENSION(3, 3)                     :: virial_local
      TYPE(kpoint_type), POINTER                         :: gamma_point
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env)
      CALL cp_fm_get_info(gamma, nrow_global=n)
      ALLOCATE (gamma_full(n, n))
      CALL cp_fm_get_submatrix(gamma, gamma_full)
      ! the q point q = 0 on the source rank only
      n_q = MERGE(1, 0, para_env%is_source())
      ALLOCATE (gamma_q(n, n, n_q), owned_q(n_q), weights(n_q))
      owned_q(:) = 1
      weights(:) = factor
      IF (n_q == 1) gamma_q(:, :, 1) = CMPLX(gamma_full, 0.0_dp, KIND=dp)
      DEALLOCATE (gamma_full)
      NULLIFY (gamma_point)
      CALL kpoint_create(gamma_point)
      gamma_point%nkp = 1
      ALLOCATE (gamma_point%xkp(3, 1))
      gamma_point%xkp(:, :) = 0.0_dp
      ALLOCATE (dE_dR_local(3, SIZE(dE_dR, 2)))
      dE_dR_local(:, :) = 0.0_dp
      virial_local(:, :) = 0.0_dp
      CALL ewald_reciprocal_forces_stress(gamma_q, qs_env, gamma_point, "RI_AUX", omega, owned_q, &
                                          weights, dE_dR_local, virial=virial_local)
      CALL kpoint_release(gamma_point)
      CALL para_env%sum(dE_dR_local)
      dE_dR(:, :) = dE_dR + dE_dR_local
      IF (PRESENT(virial)) THEN
         CALL para_env%sum(virial_local)
         virial(:, :) = virial + virial_local
      END IF
      DEALLOCATE (dE_dR_local, gamma_q, owned_q, weights)

      CALL timestop(handle)

   END SUBROUTINE forces_from_reciprocal_ewald_sum

END MODULE ri_rs_gamma_forces_stress
