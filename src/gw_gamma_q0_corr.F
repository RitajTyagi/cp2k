!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief The part of the Γ-point (q → 0) head-and-wing correction of W that the RI-RS and the
!>        tensor-based Γ-only GW share: set-up and frequency set of the correction, the maps of
!>        the auxiliary charge c_P (V(0), F_density, G_extern) and the 3D sphere-tail operator,
!>        AO commutators [H, r^α] and transition dipoles, MO exponentials and dipole products of
!>        the head and wings, products with the inverse M⁺_c of the RI metric, the fold of
!>        ΔW into W_f = M⁺ W M⁺ (1D, 2D) or of the sphere-tail term (3D), and the transform of
!>        MO-diagonal Σ^c shifts to the AO basis. Physics and notation: gw_ri_rs_Gamma_q0_corr.
! **************************************************************************************************
MODULE gw_gamma_q0_corr
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE commutator_rpnl,                 ONLY: build_com_mom_nl
   USE constants_operator,              ONLY: operator_verfc
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_desymmetrize, dbcsr_p_type, dbcsr_release, dbcsr_scale, dbcsr_set, &
        dbcsr_type, dbcsr_type_antisymmetric, dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_reserve_all_blocks
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              cp_dbcsr_sm_fm_multiply,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_trace,&
                                              cp_fm_transpose
   USE cp_fm_diag,                      ONLY: cp_fm_syevd
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_maxabsval,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm,&
                                              cp_fm_to_fm_submat,&
                                              cp_fm_type
   USE gw_gamma_q0_corr_types,          ONLY: q0_corr_bulk,&
                                              q0_corr_slab,&
                                              q0_corr_type,&
                                              q0_corr_wire
   USE gw_ri_rs_Gamma_q0_corr_kernels,  ONLY: q0_corr_cell_geometry,&
                                              q0_corr_ff_atom,&
                                              q0_corr_ff_atom2,&
                                              q0_corr_ff_exact,&
                                              q0_corr_ff_mode,&
                                              q0_corr_ff_off,&
                                              q0_corr_ff_zexact,&
                                              q0_corr_form_factors_nodes,&
                                              q0_corr_image_stencil,&
                                              q0_corr_madelung_3d,&
                                              q0_corr_min_images,&
                                              q0_corr_n_tab_rem,&
                                              q0_corr_n_tab_slab,&
                                              q0_corr_slab_axes,&
                                              q0_corr_z_moments,&
                                              slab_atom_heights
   USE input_constants,                 ONLY: G0W0,&
                                              ri_rs_Gamma,&
                                              ri_rs_Gamma_static_cohsex,&
                                              tensor_Gamma_static_cohsex
   USE kinds,                           ONLY: dp
   USE kpoint_coulomb_2c,               ONLY: add_ewald_reciprocal,&
                                              build_2c_coulomb_matrix_kp
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_release,&
                                              kpoint_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: twopi
   USE message_passing,                 ONLY: mp_comm_type
   USE mp2_ri_2c,                       ONLY: RI_2c_integral_mat
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_r3d_rs_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integrate_potential,          ONLY: integrate_v_rspace
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_operators_ao,                 ONLY: build_lin_mom_matrix
   USE ri_rs_api,                       ONLY: charges_of_ri_functions
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_gamma_q0_corr'

   ! Relative eigenvalue cut for V_b^(±1/2), V_b = Π V(0) Π: removes the charge null direction
   ! and the linear dependence of the RI basis.
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_null_V_b = 1.0E-10_dp

   PUBLIC :: q0_corr_init, &
             q0_corr_commutator_matrices, &
             q0_corr_build_coulomb_maps, &
             q0_corr_add_folded_to_W, &
             q0_corr_tail_operator, &
             q0_corr_transition_dipoles, &
             q0_corr_ov_block, &
             q0_corr_mo_exponentials, &
             q0_corr_vir_dipole_product, &
             q0_corr_eh_weights, &
             q0_corr_fm_times_rep, &
             q0_corr_minv_c_rep, &
             q0_corr_add_mo_diag_to_ao, &
             q0_corr_ao_moment_matrices, &
             q0_corr_ao_head_sigma

CONTAINS

! **************************************************************************************************
!> \brief Sphere-tail operator of the 3D Γ-point correction in the RI basis,
!>
!>          K_PQ = V^tr_PQ − V^E_PQ − ξ c_P c_Q ,
!>
!>        V^tr = (P|θ(R_c − r)/r|Q) the truncated Coulomb operator of Σ^x, V^E = qc%fm_V_zero, ξ the
!>        Madelung constant and c_P = ∫φ_P the auxiliary charges.
!> \param qs_env QS environment, for the cell and the RI 2c integrals
!> \param bs_env band-structure environment; needs qc%fm_V_zero and the charges
!> \param fm_K K_PQ, created here in the RI x RI structure
! **************************************************************************************************
   SUBROUTINE q0_corr_tail_operator(qs_env, bs_env, fm_K)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_K

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_tail_operator'

      INTEGER                                            :: handle, i_col, i_row, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: t_start, xi_madelung
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: c
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_Vtr
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      qc => bs_env%q0_corr
      CPASSERT(qc%geometry == q0_corr_bulk)
      CPASSERT(qc%V_zero_cached)
      CPASSERT(.NOT. bs_env%auto_ri%enabled)

      CALL get_qs_env(qs_env, cell=cell)
      xi_madelung = q0_corr_madelung_3d(cell%hmat)

      ! V^tr_PQ = (P|v_tr|Q) at the Γ-point, the raw integrals (no M⁻¹) of the Σ^x operator
      CALL RI_2c_integral_mat(qs_env, fm_Vtr, bs_env%fm_struct_RI_RI, bs_env%n_RI, &
                              bs_env%trunc_coulomb)

      ! K = V^tr − V^E − ξ c cᵀ with the unnormalized charges c = |c| ĉ
      CALL cp_fm_create(fm_K, bs_env%fm_struct_RI_RI)
      ALLOCATE (c(bs_env%n_RI))
      c(:) = qc%charge_norm*qc%charge
      CALL cp_fm_get_info(fm_K, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         DO i_row = 1, nrow_local
            fm_K%local_data(i_row, i_col) = fm_Vtr(1, 1)%local_data(i_row, i_col) - &
                                            qc%fm_V_zero%local_data(i_row, i_col) - &
                                            xi_madelung*c(row_indices(i_row))*c(col_indices(i_col))
         END DO
      END DO
      CALL cp_fm_release(fm_Vtr)
      DEALLOCATE (c)
      qc%wall_time = qc%wall_time + m_walltime() - t_start

      CALL timestop(handle)

   END SUBROUTINE q0_corr_tail_operator

! **************************************************************************************************
!> \brief Coulomb side of the correction: V(0) (q0_corr_coulomb_at_zero), the charges
!>        ĉ_P = c_P/|c|, the neutral body V_b = Π V(0) Π and the two maps
!>
!>          F_density = M⁺_c Π V_b^(1/2) ,    G_extern = V(0) Π V_b^(−1/2) ,
!>
!>        with Π_PQ = δ_PQ − ĉ_P ĉ_Q (slab, wire) or Π = 1 (bulk) and V_b^(±1/2) restricted to the
!>        eigenvalues λ > eps_null_V_b λ_max.
!> \param qs_env QS environment, for the 2c Coulomb integrals and the RI_AUX basis
!> \param bs_env band-structure environment; fills bs_env%q0_corr (charge, maps)
! **************************************************************************************************
   SUBROUTINE q0_corr_build_coulomb_maps(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_build_coulomb_maps'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: charge_cplx
      INTEGER                                            :: col, handle, i_col, i_row, n_RI, &
                                                            ncol_local, nrow_local, row
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: cut, norm_c, t_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues, scaling
      TYPE(cp_fm_type)                                   :: fm_inv_sqrt, fm_Pi, fm_sqrt, fm_Vb, &
                                                            fm_vec, fm_work
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      qc => bs_env%q0_corr
      n_RI = bs_env%n_RI

      ! qc%measure and qc%b_recip are set by q0_corr_init
      CPASSERT(qc%enabled)

      ! 1. V_PQ(0), Ewald sum without G = 0, distributed in qc%fm_V_zero.
      CALL q0_corr_coulomb_at_zero(qs_env, bs_env)

      ! 2. ĉ_P = c_P/|c|, c_P = ∫ dr φ_P(r), replicated.
      ALLOCATE (qc%charge(n_RI))
      ! charges_of_ri_functions returns c_P as complex numbers; they are real.
      ALLOCATE (charge_cplx(SIZE(qc%charge)))
      CALL charges_of_ri_functions(qs_env, charge_cplx)
      qc%charge(:) = REAL(charge_cplx, dp)
      DEALLOCATE (charge_cplx)
      norm_c = NORM2(qc%charge)
      IF (norm_c <= 0.0_dp) THEN
         CPABORT('Gamma-point correction: the RI_AUX basis carries no charge at all')
      END IF
      qc%charge(:) = qc%charge/norm_c
      qc%charge_norm = norm_c

      ! Π_PQ = δ_PQ − ĉ_P ĉ_Q (slab, wire), Π_PQ = δ_PQ (bulk), on the local block.
      CALL cp_fm_create(fm_Pi, bs_env%fm_struct_RI_RI)
      CALL cp_fm_get_info(fm_Pi, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         col = col_indices(i_col)
         DO i_row = 1, nrow_local
            row = row_indices(i_row)
            fm_Pi%local_data(i_row, i_col) = 0.0_dp
            IF (qc%geometry == q0_corr_slab .OR. qc%geometry == q0_corr_wire) THEN
               fm_Pi%local_data(i_row, i_col) = -qc%charge(row)*qc%charge(col)
            END IF
            IF (row == col) fm_Pi%local_data(i_row, i_col) = fm_Pi%local_data(i_row, i_col) + 1.0_dp
         END DO
      END DO

      ! 3. V_b = Π V(0) Π
      CALL cp_fm_create(fm_work, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_Vb, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, qc%fm_V_zero, fm_Pi, 0.0_dp, fm_work)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_Pi, fm_work, 0.0_dp, fm_Vb)

      ! V_b = U diag(λ) Uᵀ; eigenvalues λ ≤ cut = eps_null_V_b λ_max are dropped.
      CALL cp_fm_create(fm_vec, bs_env%fm_struct_RI_RI)
      ALLOCATE (eigenvalues(n_RI), scaling(n_RI))
      CALL cp_fm_syevd(fm_Vb, fm_vec, eigenvalues)
      cut = MAX(eps_null_V_b*MAXVAL(eigenvalues), 0.0_dp)
      ! V_b^(1/2) = (U diag(λ^(1/2))) Uᵀ
      CALL cp_fm_create(fm_sqrt, bs_env%fm_struct_RI_RI)
      scaling(:) = 0.0_dp
      WHERE (eigenvalues > cut) scaling = SQRT(eigenvalues)
      CALL cp_fm_to_fm(fm_vec, fm_work)
      CALL cp_fm_column_scale(fm_work, scaling)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, 1.0_dp, fm_work, fm_vec, 0.0_dp, fm_sqrt)
      ! V_b^(-1/2) = (U diag(λ^(-1/2))) Uᵀ on the same retained subspace
      CALL cp_fm_create(fm_inv_sqrt, bs_env%fm_struct_RI_RI)
      scaling(:) = 0.0_dp
      WHERE (eigenvalues > cut) scaling = 1.0_dp/SQRT(eigenvalues)
      CALL cp_fm_to_fm(fm_vec, fm_work)
      CALL cp_fm_column_scale(fm_work, scaling)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, 1.0_dp, fm_work, fm_vec, 0.0_dp, fm_inv_sqrt)
      CALL cp_fm_release(fm_vec)
      CALL cp_fm_release(fm_Vb)
      DEALLOCATE (eigenvalues, scaling)

      ! 4. F_density = M⁺_c Π V_b^(1/2), with the correction's inverse metric M⁺_c.
      CALL cp_fm_create(qc%fm_F_density, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_Pi, fm_sqrt, 0.0_dp, fm_work)
      ! F_density = M⁺_c (Π V_b^(1/2))
      CALL q0_corr_minv_c_fm(bs_env, fm_work, qc%fm_F_density)
      ! G_extern = V(0) Π V_b^(−1/2), the full V(0) on the left, no metric inverse.
      CALL cp_fm_create(qc%fm_G_extern, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_Pi, fm_inv_sqrt, 0.0_dp, fm_work)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, qc%fm_V_zero, fm_work, &
                         0.0_dp, qc%fm_G_extern)

      CALL cp_fm_release(fm_Pi)
      CALL cp_fm_release(fm_work)
      CALL cp_fm_release(fm_sqrt)
      CALL cp_fm_release(fm_inv_sqrt)

      qc%wall_time = qc%wall_time + m_walltime() - t_start
      CALL timestop(handle)

   END SUBROUTINE q0_corr_build_coulomb_maps

! **************************************************************************************************
!> \brief V_PQ(q = 0) of the RI basis, the Ewald sum with the singular G = 0 term omitted.
!>        For a wire of repeat L, the reciprocal sum keeps the finite part after subtracting
!>        -2 log(2 |sin(qL/2)|)/L times the RI charge product.
!>        2D slab:
!>
!>          V_PQ(0) = Σ_{L∈box} (P0|erfc(ω_s r)/r|QL)
!>                  + Re Σ_p [F_p ρ_P(p) ρ_Q(p)* + Σ_i w_i(p) R_PQ(p, k_i)] ,
!>
!>        p the in-plane reciprocal vectors, F_p = 2π erfc(p/2ω_s)/(A p), F_0 = −2√π/(A ω_s),
!>        Σ_i the Gauss-Legendre quadrature of the k_z integral, ρ_P(k) = ∫ dr φ_P(r) e^(−ik·r).
!>        3D bulk:
!>
!>          V_PQ(0) = Σ_{L∈box} (P0|erfc(ωr)/r|QL)
!>                  + (4π/Ω) Σ_{G≠0} exp(−G²/4ω²)/G² ρ_P(G) ρ_Q(G)* − π/(Ωω²) c_P c_Q .
!> \param qs_env QS environment, for cell, particles and the RI_AUX basis
!> \param bs_env band-structure environment (SIZE_LATTICE_SUM); V(0) is stored in qc%fm_V_zero
! **************************************************************************************************
   SUBROUTINE q0_corr_coulomb_at_zero(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_coulomb_at_zero'
      REAL(KIND=dp), PARAMETER                           :: eps_imag_V0 = 1.0E-10_dp, &
                                                            omega_height = 5.0_dp, &
                                                            omega_rc_3d = 8.0_dp

      INTEGER                                            :: handle, ikind, ipgf, iset, n_images, &
                                                            ndim, re_im, size_box
      REAL(KIND=dp)                                      :: alpha_min, ewald_omega, height_min, &
                                                            max_imag, max_real, mu_min, omega_eff, &
                                                            r_c
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type)                                   :: fm_work
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_V
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(kpoint_type), POINTER                         :: kpoints_zero
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(q0_corr_type), POINTER                        :: qc
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, particle_set=particle_set, cell=cell, &
                      qs_kind_set=qs_kind_set, atomic_kind_set=atomic_kind_set)

      ! Private one-point k-point set at q = 0, leaving kpoints_chi_eps_W untouched.
      NULLIFY (kpoints_zero)
      CALL kpoint_create(kpoints_zero)
      ALLOCATE (kpoints_zero%xkp(3, 1))
      kpoints_zero%xkp(:, 1) = 0.0_dp
      kpoints_zero%nkp = 1
      kpoints_zero%kp_scheme = "GENERAL"
      ! The box of the lattice sum comes from nkp_grid, so keep the production mesh here.
      kpoints_zero%nkp_grid = bs_env%nkp_grid_chi_eps_W_orig

      ! mat_V(1, 1) = Re V(0), mat_V(1, 2) = Im V(0), all blocks reserved and zeroed.
      NULLIFY (mat_V)
      ALLOCATE (mat_V(1:1, 2))
      DO re_im = 1, 2
         NULLIFY (mat_V(1, re_im)%matrix)
         ALLOCATE (mat_V(1, re_im)%matrix)
         CALL dbcsr_create(mat_V(1, re_im)%matrix, template=bs_env%mat_RI_RI%matrix)
         CALL dbcsr_reserve_all_blocks(mat_V(1, re_im)%matrix)
         CALL dbcsr_set(mat_V(1, re_im)%matrix, 0.0_dp)
      END DO

      qc => bs_env%q0_corr
      ndim = COUNT(cell%perd /= 0)
      IF (ndim < 3) THEN
         ! Use the chain repeat or the shortest slab height to scale the Ewald parameter.
         IF (ndim == 1) THEN
            height_min = NORM2(cell%hmat(:, FINDLOC(cell%perd, 1, DIM=1)))
         ELSE
            height_min = twopi/MAXVAL(NORM2(qc%b_recip(:, 1:2), DIM=1))
         END IF
         ewald_omega = omega_height/height_min
         ! Most diffuse pair of RI_AUX primitives: μ_min = α_min/2 (a = b = α_min).
         alpha_min = HUGE(1.0_dp)
         DO ikind = 1, SIZE(qs_kind_set)
            NULLIFY (basis)
            CALL get_qs_kind(qs_kind_set(ikind), basis_set=basis, basis_type="RI_AUX")
            IF (.NOT. ASSOCIATED(basis)) CYCLE
            DO iset = 1, basis%nset
               DO ipgf = 1, basis%npgf(iset)
                  alpha_min = MIN(alpha_min, basis%zet(ipgf, iset))
               END DO
            END DO
         END DO
         mu_min = 0.5_dp*alpha_min
         ! Effective erfc decay rate of that pair, ω_eff² = μ ω_s²/(μ + ω_s²).
         omega_eff = SQRT(mu_min*ewald_omega**2/(mu_min + ewald_omega**2))
         ! Cover the requested erfc tail for diffuse functions and short chain repeats.
         IF (ndim == 1) THEN
            size_box = 1 + CEILING(LOG(1.0_dp + 2.0_dp*CEILING(8.0_dp/(omega_eff*height_min)))/LOG(3.0_dp))
         ELSE IF (omega_eff*height_min >= 4.0_dp) THEN
            size_box = 2
         ELSE
            size_box = 3
         END IF
         kpoints_zero%nkp_grid = [1, 1, 1]
      ELSE
         ! Ewald parameter ω = 8/r_c, r_c = ((N−1)/2) h_min the image-box radius, N = 3^(S−1) images
         ! per direction (S = size_lattice_sum_V), h_min = min_α 2π/|b_α|.
         n_images = 3**(bs_env%size_lattice_sum_V - 1)
         IF (n_images < 3) THEN
            CALL cp_abort(__LOCATION__, '3D Gamma-point correction: '// &
                          'SIZE_LATTICE_SUM must be at least 2')
         END IF
         height_min = twopi/MAXVAL(NORM2(qc%b_recip, DIM=1))
         r_c = 0.5_dp*REAL(n_images - 1, dp)*height_min
         ewald_omega = omega_rc_3d/r_c
         size_box = bs_env%size_lattice_sum_V
      END IF
      CALL build_2c_coulomb_matrix_kp(mat_V, kpoints_zero, basis_type="RI_AUX", cell=cell, &
                                      particle_set=particle_set, qs_kind_set=qs_kind_set, &
                                      atomic_kind_set=atomic_kind_set, size_lattice_sum=size_box, &
                                      operator_type=operator_verfc, ikp_start=1, ikp_end=1, omega=ewald_omega)

      ! Re V(0) is kept in qc%fm_V_zero, which the regular W path reuses.
      CALL cp_fm_create(qc%fm_V_zero, bs_env%fm_struct_RI_RI)
      CALL cp_fm_set_all(qc%fm_V_zero, 0.0_dp)
      CALL copy_dbcsr_to_fm(mat_V(1, 1)%matrix, qc%fm_V_zero)
      CALL add_ewald_reciprocal(qc%fm_V_zero, qs_env, "RI_AUX", ewald_omega)
      qc%V_zero_cached = .TRUE.
      CALL cp_fm_maxabsval(qc%fm_V_zero, max_real)

      ! Im V(0), checked on the distributed matrix.
      CALL cp_fm_create(fm_work, bs_env%fm_struct_RI_RI)
      CALL cp_fm_set_all(fm_work, 0.0_dp)
      CALL copy_dbcsr_to_fm(mat_V(1, 2)%matrix, fm_work)
      CALL cp_fm_maxabsval(fm_work, max_imag)
      CALL cp_fm_release(fm_work)
      CALL dbcsr_deallocate_matrix_set(mat_V)
      DEALLOCATE (kpoints_zero%xkp)
      CALL kpoint_release(kpoints_zero)

      ! Im V(0) = 0 for a centrosymmetric image box.
      IF (max_imag > eps_imag_V0*MAX(1.0_dp, max_real)) THEN
         CPABORT('Gamma-point correction: V(q=0) came back complex')
      END IF

      CALL timestop(handle)

   END SUBROUTINE q0_corr_coulomb_at_zero

! **************************************************************************************************
!> \brief Decide whether the Γ-point correction runs and set wire, slab or bulk, the 3D sphere-tail
!>        switch, the measure (wire repeat L, layer area A or cell volume Ω), the reciprocal
!>        vectors b_i and the frequency set of the correction:
!>
!>          dynamic (G0W0, evGW0):  ω_k = minimax ω_k (k = 1 .. n_t),  t2w = γ^cos,  w2t = γ̃^cos
!>          static (static COHSEX): ω = 0,  t2w(1, t) = w⁰_t,  w2t = 1
!>
!>        so f(iω_k) = Σ_t t2w(k, t) f(iτ_t) and the outputs (τ points, or ω = 0) are
!>        f_out(i) = Σ_k w2t(i, k) f(iω_k).
!> \param bs_env band-structure environment; sets q0_corr%enabled, %geometry, %i_wire,
!>        %i_normal, %i_par, %tail_3d, %measure, %b_recip and %static, %n_w, %freq, %t2w, %w2t of bs_env%ri_rs
! **************************************************************************************************
   SUBROUTINE q0_corr_init(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      REAL(KIND=dp), PARAMETER                           :: eps_wire_axis = 1.0E-8_dp

      INTEGER                                            :: n_t
      REAL(KIND=dp), DIMENSION(3)                        :: a_perp
      TYPE(q0_corr_type), POINTER                        :: qc

      qc => bs_env%q0_corr

      ! On for the periodic Γ-only drivers (PERIODIC X, Y, Z, XY, XZ, YZ or XYZ), RI-RS and
      ! tensor-based; off for molecules.
      qc%enabled = bs_env%gamma_point_W
      IF (.NOT. qc%enabled) RETURN

      ! Frequency set: the minimax grid (dynamic) or the single frequency ω = 0 (static COHSEX)
      n_t = bs_env%num_time_freq_points
      SELECT CASE (bs_env%gw_implementation)
      CASE (ri_rs_Gamma_static_cohsex, tensor_Gamma_static_cohsex)
         qc%static = .TRUE.
      CASE DEFAULT
         qc%static = .FALSE.
      END SELECT
      IF (ALLOCATED(qc%freq)) DEALLOCATE (qc%freq)
      IF (ALLOCATED(qc%t2w)) DEALLOCATE (qc%t2w)
      IF (ALLOCATED(qc%w2t)) DEALLOCATE (qc%w2t)
      IF (qc%static) THEN
         ! f(0) = Σ_t w⁰_t f(iτ_t); the output is ω = 0 itself
         qc%n_w = 1
         ALLOCATE (qc%freq(1), qc%t2w(1, n_t), qc%w2t(1, 1))
         qc%freq(1) = 0.0_dp
         qc%t2w(1, :) = bs_env%time_frequency_grid%time_weights_at_zero_frequency(1:n_t)
         qc%w2t(1, 1) = 1.0_dp
      ELSE
         ! f(iω_k) = Σ_t γ^cos_kt f(iτ_t),  f(iτ_t) = Σ_k γ̃^cos_tk f(iω_k)
         qc%n_w = n_t
         ALLOCATE (qc%freq(n_t), qc%t2w(n_t, n_t), qc%w2t(n_t, n_t))
         qc%freq(:) = bs_env%time_frequency_grid%frequency(1:n_t)
         qc%t2w(:, :) = bs_env%time_frequency_grid%cosine_time_to_frequency(1:n_t, 1:n_t)
         qc%w2t(:, :) = bs_env%time_frequency_grid%cosine_frequency_to_time(1:n_t, 1:n_t)
      END IF

      ! Wire (E_1 Coulomb over the repeat L), slab (2π/q head over the layer area) or bulk
      ! (4π/q² head over the cell volume).
      SELECT CASE (COUNT(bs_env%periodic /= 0))
      CASE (1)
         qc%geometry = q0_corr_wire
      CASE (2)
         qc%geometry = q0_corr_slab
      CASE DEFAULT
         qc%geometry = q0_corr_bulk
      END SELECT
      qc%i_wire = 0
      ! slab: layer normal i_normal and in-plane axes i_par (check_gw_input: a_{i_par} ⊥ ê_{i_normal})
      qc%i_normal = 0
      qc%i_par(:) = 0
      IF (qc%geometry == q0_corr_slab) CALL q0_corr_slab_axes(bs_env%periodic, qc%i_par, qc%i_normal)
      IF (qc%geometry == q0_corr_wire) THEN
         qc%i_wire = FINDLOC(bs_env%periodic /= 0, .TRUE., DIM=1)
         ! a_{i_wire} ∥ ê_{i_wire}: the kernels use the Cartesian displacement along the axis;
         ! a_⊥ = a_{i_wire} without its component along ê_{i_wire}, |a_⊥| ≤ eps_wire_axis |a|
         a_perp(:) = bs_env%hmat(:, qc%i_wire)
         a_perp(qc%i_wire) = 0.0_dp
         IF (NORM2(a_perp) > eps_wire_axis*NORM2(bs_env%hmat(:, qc%i_wire))) THEN
            CALL cp_abort(__LOCATION__, 'Gamma-point correction: the periodic cell '// &
                          'vector of a wire must be parallel to its Cartesian axis '// &
                          '(e.g. PERIODIC X with A = L 0 0)')
         END IF
      END IF
      ! Sphere-tail term of the 3D head (q0_corr_tail_operator): off for slabs, wires and
      ! AUTO_RI; an anisotropic head switches it off later (q0_corr_direction_coefficients).
      qc%tail_3d = qc%geometry == q0_corr_bulk .AND. .NOT. bs_env%auto_ri%enabled
      ! L, A or Ω and the reciprocal vectors.
      CALL q0_corr_cell_geometry(bs_env, qc%geometry == q0_corr_slab, qc%measure, qc%b_recip, qc%i_wire)

   END SUBROUTINE q0_corr_init

! **************************************************************************************************
!> \brief AO matrices of the commutator [H, r^α] = −∂^α + [V_nl, r^α], α = x, y, z, built as in
!>        the COMMUTATOR_HR print path of qs_scf_post_gpw. Built once in
!>        create_and_init_bs_env_for_gw, before the SCF environment (sap_ppnl) is released.
!> \param qs_env QS environment, for the AO overlap template, neighbor lists and pseudopotential
!> \param moments the three antisymmetric AO matrices, allocated here (caller deallocates)
! **************************************************************************************************
   SUBROUTINE q0_corr_commutator_matrices(qs_env, moments)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: moments

      INTEGER                                            :: i_dir
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb, sap_ppnl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      NULLIFY (matrix_s, particle_set, qs_kind_set, sab_orb, sap_ppnl, cell, dft_control)
      CALL get_qs_env(qs_env, matrix_s=matrix_s, particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, sab_orb=sab_orb, sap_ppnl=sap_ppnl, &
                      cell=cell, dft_control=dft_control)

      ! Antisymmetric (real, anti-Hermitian operator), sparsity of sab_orb, zero-initialized.
      CALL dbcsr_allocate_matrix_set(moments, 3)
      DO i_dir = 1, 3
         ALLOCATE (moments(i_dir)%matrix)
         CALL dbcsr_create(moments(i_dir)%matrix, template=matrix_s(1)%matrix, &
                           name='COMMUTATOR_HR', matrix_type=dbcsr_type_antisymmetric)
         CALL cp_dbcsr_alloc_block_from_nbl(moments(i_dir)%matrix, sab_orb)
         CALL dbcsr_set(moments(i_dir)%matrix, 0.0_dp)
      END DO
      ! Accumulate [r^α, V_nl] (build_com_mom_nl, matrix_rv) ...
      CALL build_com_mom_nl(qs_kind_set, sab_orb, sap_ppnl, dft_control%qs_control%eps_ppnl, &
                            particle_set, cell, matrix_rv=moments)
      ! ... plus ⟨µ|∂^α|ν⟩ (build_lin_mom_matrix), ...
      CALL build_lin_mom_matrix(qs_env, moments)
      ! ... and negate: −(∂^α + [r^α, V_nl]) = −∂^α + [V_nl, r^α] = [H, r^α].
      DO i_dir = 1, 3
         CALL dbcsr_scale(moments(i_dir)%matrix, alpha_scalar=-1.0_dp)
      END DO

   END SUBROUTINE q0_corr_commutator_matrices

! **************************************************************************************************
!> \brief Optical transition dipoles between occupied i and empty a at the Γ-point, in the velocity gauge,
!>
!>          µ^α_ia = ⟨a|[H, r^α]|i⟩/(ε_a − ε_i),   [H, r^α] = −∂^α + [V_nl, r^α] ,
!>
!>        built as distributed n_occ x n_vir matrices (q0_corr_ov_block). The AO matrices of
!>        [H, r^α] are built once in create_and_init_bs_env_for_gw, before the SCF environment is
!>        released (q0_corr%mat_commutator).
!> \param bs_env band-structure environment, for the Γ-point MO coefficients and eigenvalues
!> \param n_dir number of Cartesian directions α = 1 .. n_dir (the last active one of
!>        q0_corr_active_dirs)
!> \param fm_mu fm_mu(α, spin) = µ^α_ia, n_occ x n_vir (row i, column a − n_occ), created here;
!>        n_vir = n_mo − n_occ, n_mo = bs_env%n_mo_retained (n_ao if ≤ 0)
! **************************************************************************************************
   SUBROUTINE q0_corr_transition_dipoles(bs_env, n_dir, fm_mu)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: n_dir
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: fm_mu

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_transition_dipoles'

      INTEGER                                            :: handle, i_col, i_dir, i_row, i_spin, &
                                                            n_occ, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: delta
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: moments

      CALL timeset(routineN, handle)

      ! ⟨a|r^α|i⟩ = ⟨a|[H, r^α]|i⟩/(ε_a − ε_i): the position operator itself is not used under PBC.

      ! moments(α) = AO matrix of [H, r^α], α = x, y, z (q0_corr_commutator_matrices).
      moments => bs_env%q0_corr%mat_commutator
      CPASSERT(ASSOCIATED(moments))

      ALLOCATE (fm_mu(n_dir, bs_env%n_spin))
      DO i_spin = 1, bs_env%n_spin
         n_occ = bs_env%n_occ(i_spin)
         DO i_dir = 1, n_dir
            ! ⟨a|[H, r^α]|i⟩ for occupied i (rows) and empty a (columns)
            CALL q0_corr_ov_block(bs_env, i_spin, moments(i_dir)%matrix, fm_mu(i_dir, i_spin))
            ! µ^α_ia = ⟨a|[H, r^α]|i⟩ / Δ_ia on the local elements, Δ_ia = ε_a − ε_i > 0
            CALL cp_fm_get_info(fm_mu(i_dir, i_spin), nrow_local=nrow_local, &
                                ncol_local=ncol_local, row_indices=row_indices, &
                                col_indices=col_indices)
            DO i_col = 1, ncol_local
               DO i_row = 1, nrow_local
                  delta = bs_env%eigenval_scf_Gamma(n_occ + col_indices(i_col), i_spin) - &
                          bs_env%eigenval_scf_Gamma(row_indices(i_row), i_spin)
                  CPASSERT(delta > 0.0_dp)
                  fm_mu(i_dir, i_spin)%local_data(i_row, i_col) = &
                     fm_mu(i_dir, i_spin)%local_data(i_row, i_col)/delta
               END DO
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE q0_corr_transition_dipoles

! **************************************************************************************************
!> \brief Occupied-empty block of an AO matrix X (any DBCSR symmetry) at the Γ-point,
!>
!>          O_ia = ⟨a|X|i⟩ = Σ_µν C_µa X_µν C_νi ,
!>          i ≤ n_occ (rows),  a = n_occ + 1 .. n_mo (columns),
!>
!>        computed as G = X C_occ and O = Gᵀ C_vir.
!> \param bs_env band-structure environment, for the Γ-point MO coefficients
!> \param i_spin spin channel
!> \param mat_ao the AO matrix X (DBCSR, any symmetry)
!> \param fm_ov O, n_occ x n_vir, distributed; created here
! **************************************************************************************************
   SUBROUTINE q0_corr_ov_block(bs_env, i_spin, mat_ao, fm_ov)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      TYPE(dbcsr_type), INTENT(IN)                       :: mat_ao
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_ov

      INTEGER                                            :: n_ao, n_mo, n_occ, n_vir
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao_occ, struct_ov
      TYPE(cp_fm_type)                                   :: fm_C_occ, fm_G
      TYPE(dbcsr_type)                                   :: mat_full

      n_ao = bs_env%n_ao
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      n_occ = bs_env%n_occ(i_spin)
      n_vir = n_mo - n_occ
      CPASSERT(n_occ > 0 .AND. n_vir > 0)

      NULLIFY (struct_ao_occ, struct_ov)
      CALL cp_fm_struct_create(struct_ao_occ, &
                               template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                               ncol_global=n_occ)
      CALL cp_fm_struct_create(struct_ov, &
                               template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                               nrow_global=n_occ, ncol_global=n_vir)
      CALL cp_fm_create(fm_G, struct_ao_occ)
      CALL cp_fm_create(fm_C_occ, struct_ao_occ)
      CALL cp_fm_create(fm_ov, struct_ov)
      CALL cp_fm_struct_release(struct_ao_occ)
      CALL cp_fm_struct_release(struct_ov)

      ! X with full (non-symmetric) storage
      CALL dbcsr_create(mat_full, template=mat_ao, matrix_type=dbcsr_type_no_symmetry)
      CALL dbcsr_desymmetrize(mat_ao, mat_full)
      ! G = X C_occ, C_occ the first n_occ MO columns (copied to its own matrix)
      CALL cp_fm_to_fm_submat(bs_env%fm_mo_coeff_Gamma(i_spin), fm_C_occ, n_ao, n_occ, 1, 1, 1, 1)
      CALL cp_dbcsr_sm_fm_multiply(mat_full, fm_C_occ, fm_G, ncol=n_occ)
      CALL dbcsr_release(mat_full)
      CALL cp_fm_release(fm_C_occ)
      ! O = Gᵀ C_vir, C_vir the MO columns n_occ+1 .. n_mo: O_ia = Σ_µ (X C)_µi C_µa = ⟨a|X|i⟩
      CALL parallel_gemm('T', 'N', n_occ, n_vir, n_ao, 1.0_dp, fm_G, &
                         bs_env%fm_mo_coeff_Gamma(i_spin), 0.0_dp, fm_ov, b_first_col=n_occ + 1)
      CALL cp_fm_release(fm_G)

   END SUBROUTINE q0_corr_ov_block

! **************************************************************************************************
!> \brief Y = op(A) X for a distributed cp_fm A and a replicated skinny X (n x k), with Y replicated
!>        on every rank of A: one DGEMM on the local block of A and one sum over the ranks.
!>        Replaces parallel_gemm, which can abort in COSMA for such skinny operands.
!> \param trans 'N' for Y = A X, 'T' for Y = Aᵀ X
!> \param fm_A distributed matrix
!> \param X replicated right-hand side, SIZE(X, 1) = columns of op(A)
!> \param Y replicated result, SIZE(Y, 1) = rows of op(A)
! **************************************************************************************************
   SUBROUTINE q0_corr_fm_times_rep(trans, fm_A, X, Y)
      CHARACTER(LEN=1), INTENT(IN)                       :: trans
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_A
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: Y

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_fm_times_rep'

      INTEGER                                            :: handle, i_col, i_row, k, lda, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: X_loc, Y_loc

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(fm_A, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      k = SIZE(X, 2)
      CPASSERT(SIZE(Y, 2) == k)
      Y(:, :) = 0.0_dp

      IF (nrow_local > 0 .AND. ncol_local > 0) THEN
         lda = SIZE(fm_A%local_data, 1)
         IF (trans == 'N' .OR. trans == 'n') THEN
            ! Y_loc = A_loc X(cols of A_loc, :), then Y(rows of A_loc, :) += Y_loc
            ALLOCATE (X_loc(ncol_local, k), Y_loc(nrow_local, k))
            DO i_col = 1, ncol_local
               X_loc(i_col, :) = X(col_indices(i_col), :)
            END DO
            CALL dgemm('N', 'N', nrow_local, k, ncol_local, 1.0_dp, fm_A%local_data, lda, &
                       X_loc, ncol_local, 0.0_dp, Y_loc, nrow_local)
            DO i_row = 1, nrow_local
               Y(row_indices(i_row), :) = Y(row_indices(i_row), :) + Y_loc(i_row, :)
            END DO
         ELSE
            ! Y_loc = A_locᵀ X(rows of A_loc, :), then Y(cols of A_loc, :) += Y_loc
            ALLOCATE (X_loc(nrow_local, k), Y_loc(ncol_local, k))
            DO i_row = 1, nrow_local
               X_loc(i_row, :) = X(row_indices(i_row), :)
            END DO
            CALL dgemm('T', 'N', ncol_local, k, nrow_local, 1.0_dp, fm_A%local_data, lda, &
                       X_loc, nrow_local, 0.0_dp, Y_loc, ncol_local)
            DO i_col = 1, ncol_local
               Y(col_indices(i_col), :) = Y(col_indices(i_col), :) + Y_loc(i_col, :)
            END DO
         END IF
         DEALLOCATE (X_loc, Y_loc)
      END IF

      ! Each element of A contributed on exactly one rank: the sum over A's ranks completes Y.
      CALL fm_A%matrix_struct%para_env%sum(Y)

      CALL timestop(handle)

   END SUBROUTINE q0_corr_fm_times_rep

! **************************************************************************************************
!> \brief The inverse metric M⁺_c of the correction: qc%fm_Minv_corr if it exists, otherwise
!>        M⁺ = bs_env%fm_Minv_Gamma (compute_Minv_Gamma).
!> \param bs_env band-structure environment
!> \return pointer to M⁺_c
! **************************************************************************************************
   FUNCTION q0_corr_minv_c(bs_env) RESULT(fm_Minv_c)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), POINTER                          :: fm_Minv_c

      fm_Minv_c => bs_env%fm_Minv_Gamma
      IF (ASSOCIATED(bs_env%q0_corr%fm_Minv_corr%matrix_struct)) THEN
         fm_Minv_c => bs_env%q0_corr%fm_Minv_corr
      END IF

   END FUNCTION q0_corr_minv_c

! **************************************************************************************************
!> \brief Y = M⁺_c X for a replicated X (n_RI x k), with the inverse metric of the correction
!>        (q0_corr_minv_c).
!> \param bs_env band-structure environment
!> \param X replicated right-hand side, n_RI x k
!> \param Y replicated result, n_RI x k
! **************************************************************************************************
   SUBROUTINE q0_corr_minv_c_rep(bs_env, X, Y)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: Y

      CALL q0_corr_fm_times_rep('N', q0_corr_minv_c(bs_env), X, Y)

   END SUBROUTINE q0_corr_minv_c_rep

! **************************************************************************************************
!> \brief fm_Y = M⁺_c fm_X for a distributed n_RI x n_RI matrix X (q0_corr_minv_c).
!> \param bs_env band-structure environment
!> \param fm_X distributed right-hand side (RI x RI structure)
!> \param fm_Y distributed result, created by the caller
! **************************************************************************************************
   SUBROUTINE q0_corr_minv_c_fm(bs_env, fm_X, fm_Y)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_X, fm_Y

      INTEGER                                            :: n_RI

      n_RI = bs_env%n_RI
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, q0_corr_minv_c(bs_env), fm_X, 0.0_dp, fm_Y)

   END SUBROUTINE q0_corr_minv_c_fm

! **************************************************************************************************
!> \brief Factorized exponentials of the response at the time τ,
!>
!>          e_i = e^(−|ε_i − ε_F| τ) ,   e_a = e^(−|ε_a − ε_F| τ) ,   e_i e_a = e^(−Δ_ia τ) ,
!>
!>        since ε_i < ε_F < ε_a.
!> \param bs_env band-structure environment, for the Γ-point eigenvalues and ε_F
!> \param i_spin spin channel
!> \param tau imaginary time τ (Hartree⁻¹)
!> \param exp_occ e_i, i = 1 .. n_occ
!> \param exp_vir e_a, a = n_occ + 1 .. n_occ + n_vir (index a − n_occ)
! **************************************************************************************************
   SUBROUTINE q0_corr_mo_exponentials(bs_env, i_spin, tau, exp_occ, exp_vir)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      REAL(KIND=dp), INTENT(IN)                          :: tau
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: exp_occ, exp_vir

      INTEGER                                            :: i_a, i_i, n_occ
      REAL(KIND=dp)                                      :: e_fermi

      n_occ = SIZE(exp_occ)
      e_fermi = bs_env%e_fermi(i_spin)
      DO i_i = 1, n_occ
         exp_occ(i_i) = EXP(-ABS(bs_env%eigenval_scf_Gamma(i_i, i_spin) - e_fermi)*tau)
      END DO
      DO i_a = 1, SIZE(exp_vir)
         exp_vir(i_a) = EXP(-ABS(bs_env%eigenval_scf_Gamma(n_occ + i_a, i_spin) - e_fermi)*tau)
      END DO

   END SUBROUTINE q0_corr_mo_exponentials

! **************************************************************************************************
!> \brief Empty-state factor of the wing response at one time and direction,
!>
!>          D_ia = e_i µ_ia e_a ,   Q = C_vir Dᵀ   (n_AO x n_occ) ,
!>
!>        C_vir the MO columns n_occ + 1 .. n_occ + n_vir, e_i, e_a of q0_corr_mo_exponentials.
!> \param bs_env band-structure environment, for the Γ-point MO coefficients
!> \param i_spin spin channel
!> \param fm_mu_dir µ_ia of one direction, n_occ x n_vir (q0_corr_transition_dipoles)
!> \param exp_occ e_i, n_occ
!> \param exp_vir e_a, n_vir
!> \param fm_D work matrix D, layout of fm_mu_dir; overwritten
!> \param fm_Q Q, n_AO x n_occ; overwritten
! **************************************************************************************************
   SUBROUTINE q0_corr_vir_dipole_product(bs_env, i_spin, fm_mu_dir, exp_occ, exp_vir, fm_D, fm_Q)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mu_dir
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: exp_occ, exp_vir
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_D, fm_Q

      INTEGER                                            :: i_col, i_row, n_occ, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices

      n_occ = SIZE(exp_occ)
      CALL cp_fm_get_info(fm_D, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      ! D_ia = e_i µ_ia e_a on the local elements
      DO i_col = 1, ncol_local
         DO i_row = 1, nrow_local
            fm_D%local_data(i_row, i_col) = exp_occ(row_indices(i_row))* &
                                            fm_mu_dir%local_data(i_row, i_col)* &
                                            exp_vir(col_indices(i_col))
         END DO
      END DO
      ! Q = C_vir Dᵀ
      CALL parallel_gemm('N', 'T', bs_env%n_ao, n_occ, SIZE(exp_vir), 1.0_dp, &
                         bs_env%fm_mo_coeff_Gamma(i_spin), fm_D, 0.0_dp, fm_Q, &
                         a_first_col=n_occ + 1)

   END SUBROUTINE q0_corr_vir_dipole_product

! **************************************************************************************************
!> \brief Wire: per-state weights of the static electron-hole density of the response,
!>
!>          y_ia = 2 (µ_ia)²/(ε_a − ε_i) ,   y_i = Σ_a y_ia ,   y_a = Σ_i y_ia ,
!>
!>        from the local (i, a) elements of µ and one sum over its ranks.
!> \param bs_env band-structure environment, for the Γ-point eigenvalues
!> \param i_spin spin channel
!> \param fm_mu_wire µ_ia along the wire axis, n_occ x n_vir (q0_corr_transition_dipoles)
!> \param y_mo y_n at the MO index n (y_a at n_occ + a), complete; entries beyond n_mo are zero
! **************************************************************************************************
   SUBROUTINE q0_corr_eh_weights(bs_env, i_spin, fm_mu_wire, y_mo)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mu_wire
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: y_mo

      INTEGER                                            :: i_a, i_col, i_i, i_row, n_occ, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: y_ia

      n_occ = bs_env%n_occ(i_spin)
      y_mo(:) = 0.0_dp
      CALL cp_fm_get_info(fm_mu_wire, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         i_a = n_occ + col_indices(i_col)
         DO i_row = 1, nrow_local
            i_i = row_indices(i_row)
            y_ia = 2.0_dp*fm_mu_wire%local_data(i_row, i_col)**2/ &
                   (bs_env%eigenval_scf_Gamma(i_a, i_spin) - bs_env%eigenval_scf_Gamma(i_i, i_spin))
            y_mo(i_i) = y_mo(i_i) + y_ia
            y_mo(i_a) = y_mo(i_a) + y_ia
         END DO
      END DO
      CALL fm_mu_wire%matrix_struct%para_env%sum(y_mo)

   END SUBROUTINE q0_corr_eh_weights

! **************************************************************************************************
!> \brief Adds the Γ-point correction to the folded W, fm_W_folded_time(i) = M⁺ W_i M⁺, at the
!>        outputs i of the frequency set: W_i = W(iτ_i) (dynamic) or W(iω = 0) (static COHSEX),
!>        ΔW_i = Σ_k w2t_ik ΔW(iω_k) with w2t = γ̃^cos (dynamic) or 1 (static, ω_k = 0).
!>        3D: W_f,i += [Σ_k w2t_ik (1/ε_0(iω_k) − 1)] M⁺ K M⁺ (K: q0_corr_tail_operator).
!>        2D: with ∫dr φ_P e^{−q|z−z_s|} ≈ c_P − q m_P + (q²/2) s_P (q0_corr_z_moments) and all
!>        kernels at the in-plane minimum-image displacement R_PQ of the atoms of P, Q (classes A, B):
!>
!>          ΔW_PQ(iω) = (1/A) [ c_P c_Q (K_h + K^rem_h,AB) − (m_P c_Q + c_P m_Q) K_h1
!>                              + (m_P m_Q + (s_P c_Q + c_P s_Q)/2) K_h2 ]
!>                    + (1/√A) Σ_α [ T_Pα (c_Q (K_w,α + K^rem_w,α,B) − m_Q K_w1,α)
!>                                   − (c_P (K_w,α + K^rem_w,α,A) − m_P K_w1,α) T_Qα ] ,
!>
!>        written as ΔW = E K Eᵀ with per-atom coefficient columns E = [E_a | E_T(iω)] and folded as
!>        M⁺_c ΔW M⁺_c = F K Fᵀ, F = M⁺_c E, M⁺_c the inverse of the RI metric of the correction
!>        (compute_Minv_Gamma).
!>        1D: q0_corr_add_folded_to_W_wire.
!> \param bs_env band-structure environment; uses and releases the correction data of qc
!> \param qs_env QS environment, for the atom positions and the z moments of the RI_AUX basis
!> \param fm_W_folded_time M⁺ W_i M⁺ per output i (SIZE(qc%w2t, 1) of them: the time points, or
!>        the single ω = 0); the folded correction is added
! **************************************************************************************************
   SUBROUTINE q0_corr_add_folded_to_W(bs_env, qs_env, fm_W_folded_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: fm_W_folded_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_add_folded_to_W'

      ! TEMPORARY DIAGNOSTIC: 2D kernel groups of the GC_TEST_NO_R / GC_TEST_OFF switches
      INTEGER, PARAMETER                                 :: gc_head = 1, gc_wing = 2, gc_remh = 3, &
                                                            gc_remw = 4
      CHARACTER(LEN=4), DIMENSION(4), PARAMETER          :: gc_tok = ['HEAD', 'WING', 'REMH', 'REMW']

      INTEGER :: A_at, B_at, ff_mode, handle, i_atom, i_col, i_row, i_t, I_glob, J_glob, k, l, n_atom, &
                 n_ea, n_out, n_RI, n_w, ncol_local, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_RI
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: ao_head ! TEMPORARY DIAGNOSTIC
      LOGICAL, DIMENSION(4)                              :: gc_no_r, gc_off ! TEMPORARY DIAGNOSTIC
      REAL(KIND=dp)                                      :: inv_A, inv_sqrt_A, start_time, w_t
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: c, m_z, s_z, v_ab, v_ba
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: coef, frac_atom
      TYPE(cp_fm_struct_type), POINTER                   :: struct_aa, struct_F, struct_Ta
      TYPE(cp_fm_type)                                   :: fm_F_a, fm_F_T, fm_KT, fm_tmp
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_H, fm_K_aa, fm_K_Ta
      TYPE(q0_corr_type), POINTER                        :: qc
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      start_time = m_walltime()

      qc => bs_env%q0_corr
      CPASSERT(qc%ready)
      n_RI = bs_env%n_RI
      ! n_w correction frequencies ω_k, n_out outputs i (τ points, or ω = 0)
      n_w = qc%n_w
      n_out = SIZE(qc%w2t, 1)
      CPASSERT(SIZE(fm_W_folded_time) == n_out)

      SELECT CASE (qc%geometry)
      CASE (q0_corr_bulk)
         ! ------------------------------------------------------------------------------------------
         ! 3D: W_f,i += w_i M⁺ K M⁺,  w_i = Σ_k w2t_ik (1/ε_0(iω_k) − 1)
         ! ------------------------------------------------------------------------------------------
         IF (qc%tail_3d) THEN
            CPASSERT(ALLOCATED(qc%tail_factor))
            CALL cp_fm_create(fm_tmp, bs_env%fm_struct_RI_RI)
            CALL cp_fm_create(fm_KT, bs_env%fm_struct_RI_RI)
            CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, qc%fm_K_tail, bs_env%fm_Minv_Gamma, &
                               0.0_dp, fm_tmp)
            CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, bs_env%fm_Minv_Gamma, fm_tmp, &
                               0.0_dp, fm_KT)
            CALL cp_fm_release(fm_tmp)
            CALL cp_fm_release(qc%fm_K_tail)
            DO i_t = 1, n_out
               w_t = SUM(qc%w2t(i_t, :)*qc%tail_factor)
               CALL cp_fm_scale_and_add(1.0_dp, fm_W_folded_time(i_t), w_t, fm_KT)
            END DO
            CALL cp_fm_release(fm_KT)
         END IF
         qc%wall_time = qc%wall_time + m_walltime() - start_time
         CALL timestop(handle)
         RETURN
      CASE (q0_corr_wire)
         ! ------------------------------------------------------------------------------------------
         ! 1D: per-frequency fold of the five wire kernels (timing line printed there)
         ! ------------------------------------------------------------------------------------------
         qc%wall_time = qc%wall_time + m_walltime() - start_time
         CALL q0_corr_add_folded_to_W_wire(bs_env, qs_env, fm_W_folded_time)
         CALL timestop(handle)
         RETURN
      CASE (q0_corr_slab)
         ! 2D: below
      CASE DEFAULT
         CPABORT("Gamma-point correction: geometry not set")
      END SELECT

      ! ------------------------------------------------------------------------------------------
      ! 2D: 1. charges c_P = |c| ĉ_P, fractional atom positions along a_{i_par(1)}, a_{i_par(2)},
      !        atom of every RI function and the out-of-plane moments m_P, s_P
      ! ------------------------------------------------------------------------------------------
      inv_A = 1.0_dp/qc%measure
      inv_sqrt_A = 1.0_dp/SQRT(qc%measure)
      ALLOCATE (c(n_RI))
      c(:) = qc%charge_norm*qc%charge
      NULLIFY (particle_set)
      CALL get_qs_env(qs_env, particle_set=particle_set)
      n_atom = SIZE(particle_set)
      ALLOCATE (frac_atom(2, n_atom), atom_of_RI(n_RI))
      DO i_atom = 1, n_atom
         frac_atom(1, i_atom) = DOT_PRODUCT(bs_env%ri_rs%cell%h_inv(qc%i_par(1), :), particle_set(i_atom)%r)
         frac_atom(2, i_atom) = DOT_PRODUCT(bs_env%ri_rs%cell%h_inv(qc%i_par(2), :), particle_set(i_atom)%r)
         atom_of_RI(bs_env%i_RI_start_from_atom(i_atom):bs_env%i_RI_end_from_atom(i_atom)) = i_atom
      END DO
      ! TEMPORARY DIAGNOSTIC (never for a PR): switches per 2D kernel group, each a comma-separated
      ! list of HEAD (K_h, K_h1, K_h2), WING (K_w, K_w1), REMH (K^rem_h), REMW (K^rem_w) or ALL
      ! (a set but empty variable = ALL):
      !   GC_TEST_NO_R=<list>: the listed groups are looked up at R = 0, as the pair A = B is
      !   GC_TEST_OFF=<list>:  the listed groups are taken as zero
      gc_no_r(:) = .FALSE.
      gc_off(:) = .FALSE.
      BLOCK
         CHARACTER(LEN=64)                               :: gc_val
         CHARACTER(LEN=128)                              :: gc_msg
         INTEGER                                         :: gc_stat, i_g, i_var
         LOGICAL, DIMENSION(4)                           :: gc_sel

         DO i_var = 1, 2
            gc_val = ''
            IF (i_var == 1) CALL GET_ENVIRONMENT_VARIABLE("GC_TEST_NO_R", VALUE=gc_val, STATUS=gc_stat)
            IF (i_var == 2) CALL GET_ENVIRONMENT_VARIABLE("GC_TEST_OFF", VALUE=gc_val, STATUS=gc_stat)
            IF (gc_stat /= 0) CYCLE
            DO i_g = 1, 4
               gc_sel(i_g) = LEN_TRIM(gc_val) == 0 .OR. INDEX(gc_val, 'ALL') > 0 .OR. &
                             INDEX(gc_val, gc_tok(i_g)) > 0
            END DO
            IF (i_var == 1) gc_no_r(:) = gc_sel(:)
            IF (i_var == 2) gc_off(:) = gc_sel(:)
         END DO
         IF ((ANY(gc_no_r) .OR. ANY(gc_off)) .AND. bs_env%unit_nr > 0) THEN
            gc_msg = 'GC_TEST 2D kernels: zero displacement for'
            IF (.NOT. ANY(gc_no_r)) gc_msg = TRIM(gc_msg)//' none'
            DO i_g = 1, 4
               IF (gc_no_r(i_g)) gc_msg = TRIM(gc_msg)//' '//gc_tok(i_g)
            END DO
            gc_msg = TRIM(gc_msg)//', switched off:'
            IF (.NOT. ANY(gc_off)) gc_msg = TRIM(gc_msg)//' none'
            DO i_g = 1, 4
               IF (gc_off(i_g)) gc_msg = TRIM(gc_msg)//' '//gc_tok(i_g)
            END DO
            WRITE (bs_env%unit_nr, '(T2,A)') TRIM(gc_msg)
         END IF
      END BLOCK
      ! TEMPORARY DIAGNOSTIC: GC_TEST_FF replaces the table-based HEAD group (K_h, K_h1, K_h2) by the
      ! node sum with the form factors of the RI functions (q0_corr_add_ff_head)
      ff_mode = q0_corr_ff_mode()
      IF (ff_mode /= q0_corr_ff_off) gc_off(gc_head) = .TRUE.
      ! TEMPORARY DIAGNOSTIC: GC_TEST_AO (qc%ao_head, set by q0_corr_ao_moment_matrices) keeps the
      ! atom-pair kernel K_i for Σ^c (q0_corr_ao_head_sigma) and adds nothing to W (no head, no wings)
      ao_head = qc%ao_head
      IF (ao_head) THEN
         IF (qc%static) CPABORT("GC_TEST_AO: not implemented for static COHSEX")
         IF (ff_mode /= q0_corr_ff_off) CPABORT("GC_TEST_AO cannot be combined with GC_TEST_FF")
         IF (bs_env%unit_nr > 0 .AND. qc%ao_head_inner) WRITE (bs_env%unit_nr, '(T2,A)') &
            'GC_TEST_AO: 2D head applied to Sigma_c in the AO basis (exact pair charges), INNER '// &
            '(K on the G indices); W unchanged'
         IF (bs_env%unit_nr > 0 .AND. .NOT. qc%ao_head_inner) WRITE (bs_env%unit_nr, '(T2,A)') &
            'GC_TEST_AO: 2D head applied to Sigma_c in the AO basis (exact pair charges), OUTER '// &
            '(K on the indices of O^k G O^l); W unchanged'
      END IF
      ALLOCATE (m_z(n_RI), s_z(n_RI))
      CALL q0_corr_z_moments(qs_env, m_z, s_z)
      n_ea = 3*n_atom

      ! layouts: F (n_RI x n_ea, rows as M⁺), K_aa (n_ea x n_ea), K_Ta (n_ea x n_ea, rows (A,α))
      NULLIFY (struct_F, struct_aa, struct_Ta)
      CALL cp_fm_struct_create(struct_F, template_fmstruct=bs_env%fm_struct_RI_RI, ncol_global=n_ea)
      CALL cp_fm_struct_create(struct_aa, template_fmstruct=bs_env%fm_struct_RI_RI, &
                               nrow_global=n_ea, ncol_global=n_ea)
      struct_Ta => struct_aa

      ! 2. F_a = M⁺_c E_a, E_a(P, (A,k)) = {c_P, m_P, s_P}_k on the atom of P
      ALLOCATE (coef(n_RI, 3))
      coef(:, 1) = c(:)
      coef(:, 2) = m_z(:)
      coef(:, 3) = s_z(:)
      CALL cp_fm_create(fm_F_a, struct_F)
      ! TEMPORARY DIAGNOSTIC: F_a not needed for GC_TEST_AO
      IF (.NOT. ao_head) CALL q0_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F_a)

      ! 3. K_aa,i = Σ_j c_ij K_aa(iω_j) (c_ij = w2t_ij) per output i and K_Ta(iω_j) per frequency
      !    j on their local elements
      CPASSERT(n_out <= n_w)
      ALLOCATE (fm_K_aa(n_out), fm_K_Ta(n_w), v_ab(n_w), v_ba(n_w))
      DO i_t = 1, n_w
         IF (i_t <= n_out) CALL cp_fm_create(fm_K_aa(i_t), struct_aa)
         CALL cp_fm_create(fm_K_Ta(i_t), struct_Ta)
      END DO
      CALL cp_fm_get_info(fm_K_aa(1), nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(dynamic, 4) &
!$OMP          SHARED(ncol_local, nrow_local, row_indices, col_indices, fm_K_aa, fm_K_Ta, bs_env, qc, &
!$OMP                 frac_atom, n_out, n_w, inv_A, inv_sqrt_A, gc_no_r, gc_off) &
!$OMP          PRIVATE(i_col, i_row, I_glob, J_glob, A_at, B_at, k, l, v_ab, v_ba, i_t)
      DO i_col = 1, ncol_local
         J_glob = col_indices(i_col)
         B_at = (J_glob - 1)/3 + 1
         l = MOD(J_glob - 1, 3) + 1
         DO i_row = 1, nrow_local
            I_glob = row_indices(i_row)
            A_at = (I_glob - 1)/3 + 1
            k = MOD(I_glob - 1, 3) + 1
            ! head block, symmetrized over the two orderings of the atom pair
            CALL head_element(A_at, B_at, k, l, v_ab)
            CALL head_element(B_at, A_at, l, k, v_ba)
            DO i_t = 1, n_out
               fm_K_aa(i_t)%local_data(i_row, i_col) = 0.5_dp*inv_A*SUM(qc%w2t(i_t, :)*(v_ab + v_ba))
            END DO
            ! wing block: row (A,α = k), column (B,l); average of the Ta and the transposed aT form
            CALL wing_element(A_at, B_at, k, l, v_ab, v_ba)
            DO i_t = 1, n_w
               fm_K_Ta(i_t)%local_data(i_row, i_col) = 0.5_dp*inv_sqrt_A*(v_ab(i_t) + v_ba(i_t))
            END DO
         END DO
      END DO
!$OMP END PARALLEL DO

      ! TEMPORARY DIAGNOSTIC (GC_TEST_AO): K_i replicated for Σ^c, W unchanged; ΔW = E_a K_i E_aᵀ
      ! with the K_i = fm_K_aa(i) of step 5 (W_f,i += F_a K_i F_aᵀ, F_a = M⁺_c E_a)
      IF (ao_head) THEN
         IF (ALLOCATED(qc%K_aa_ao)) DEALLOCATE (qc%K_aa_ao)
         ALLOCATE (qc%K_aa_ao(n_ea, n_ea, n_out))
         qc%K_aa_ao(:, :, :) = 0.0_dp
         DO i_t = 1, n_out
            DO i_col = 1, ncol_local
               DO i_row = 1, nrow_local
                  qc%K_aa_ao(row_indices(i_row), col_indices(i_col), i_t) = &
                     fm_K_aa(i_t)%local_data(i_row, i_col)
               END DO
            END DO
         END DO
         CALL bs_env%para_env%sum(qc%K_aa_ao)
         DO i_t = 1, n_w
            IF (i_t <= n_out) CALL cp_fm_release(fm_K_aa(i_t))
            CALL cp_fm_release(fm_K_Ta(i_t))
         END DO
         DEALLOCATE (fm_K_aa, fm_K_Ta)
      ELSE

         ! 4. H_i = Σ_j c_ij F_T(iω_j) K_Ta(iω_j)
         ALLOCATE (fm_H(n_out))
         DO i_t = 1, n_out
            CALL cp_fm_create(fm_H(i_t), struct_F, set_zero=.TRUE.)
         END DO
         CALL cp_fm_create(fm_F_T, struct_F)
         CALL cp_fm_create(fm_tmp, struct_F)
         DO k = 1, n_w
            ! F_T(iω_k) = M⁺_c E_T(iω_k), E_T(P, (A,α)) = T_Pα(iω_k) on the atom of P
            coef(:, 1:3) = qc%T_RI(:, 1:3, k)
            CALL q0_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F_T)
            CALL parallel_gemm('N', 'N', n_RI, n_ea, n_ea, 1.0_dp, fm_F_T, fm_K_Ta(k), 0.0_dp, fm_tmp)
            DO i_t = 1, n_out
               CALL cp_fm_scale_and_add(1.0_dp, fm_H(i_t), qc%w2t(i_t, k), fm_tmp)
            END DO
         END DO
         CALL cp_fm_release(fm_F_T)
         CALL cp_fm_release(fm_tmp)
         DO i_t = 1, n_w
            CALL cp_fm_release(fm_K_Ta(i_t))
         END DO

         ! 5. Y_i = ½ F_a K_aa,i + H_i,  W_f,i += Y_i F_aᵀ + F_a Y_iᵀ
         DO i_t = 1, n_out
            CALL parallel_gemm('N', 'N', n_RI, n_ea, n_ea, 0.5_dp, fm_F_a, fm_K_aa(i_t), 1.0_dp, fm_H(i_t))
            CALL cp_fm_release(fm_K_aa(i_t))
            CALL parallel_gemm('N', 'T', n_RI, n_RI, n_ea, 1.0_dp, fm_H(i_t), fm_F_a, 1.0_dp, &
                               fm_W_folded_time(i_t))
            CALL parallel_gemm('N', 'T', n_RI, n_RI, n_ea, 1.0_dp, fm_F_a, fm_H(i_t), 1.0_dp, &
                               fm_W_folded_time(i_t))
            CALL cp_fm_release(fm_H(i_t))
         END DO
         DEALLOCATE (fm_H, fm_K_aa, fm_K_Ta)
      END IF ! TEMPORARY DIAGNOSTIC: GC_TEST_AO
      CALL cp_fm_release(fm_F_a)
      CALL cp_fm_struct_release(struct_F)
      CALL cp_fm_struct_release(struct_aa)

      ! TEMPORARY DIAGNOSTIC: head of the zone cell with the form factors of the RI functions
      IF (ff_mode /= q0_corr_ff_off) THEN
         CALL q0_corr_add_ff_head(bs_env, qs_env, ff_mode, c, m_z, s_z, frac_atom, atom_of_RI, &
                                  gc_no_r(gc_head), fm_W_folded_time)
      END IF

      ! The correction is now inside W; its ingredients are dead.
      DEALLOCATE (qc%K_head, qc%K_wing, qc%T_RI)
      DEALLOCATE (qc%K_head1, qc%K_head2, qc%K_wing1)
      DEALLOCATE (qc%K_rem_head, qc%K_rem_wing)
      DEALLOCATE (c, frac_atom, atom_of_RI, m_z, s_z, coef, v_ab, v_ba)

      qc%wall_time = qc%wall_time + m_walltime() - start_time
      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T59,A,F7.1,A)') &
         'Computed Γ-point correction of W (2D slab),', 'Execution time', qc%wall_time, ' s'

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Table points and weights of the kernel at the minimum-image fractional displacement of
!>        atoms X − Y (layout of q0_corr_tabulate: i_R = 1 + i_u + n i_v over [−1/2, 1/2]²):
!>        K(R_XY) = Σ_p wt_p K(idx_p), the product of the 1D stencils of q0_corr_image_stencil
!>        (bilinear, or the average of the images ±1/2 per direction at a tie).
!> \param X first atom
!> \param Y second atom
!> \param n table points per direction
!> \param grp kernel group of the look-up (TEMPORARY DIAGNOSTIC: R = 0 if gc_no_r(grp))
!> \param idx table indices
!> \param wt weights
! **************************************************************************************************
      SUBROUTINE pair_stencil(X, Y, n, grp, idx, wt)
         INTEGER, INTENT(IN)                                :: X, Y, n, grp
         INTEGER, DIMENSION(4), INTENT(OUT)                 :: idx
         REAL(KIND=dp), DIMENSION(4), INTENT(OUT)           :: wt

         INTEGER                                            :: a, b
         INTEGER, DIMENSION(2)                              :: i_u, i_v
         REAL(KIND=dp), DIMENSION(2)                        :: d_XY, w_u, w_v

         d_XY(:) = frac_atom(:, X) - frac_atom(:, Y)
         ! TEMPORARY DIAGNOSTIC: look-up at zero in-plane displacement
         IF (gc_no_r(grp)) d_XY(:) = 0.0_dp
         CALL q0_corr_image_stencil(d_XY(1), n, i_u, w_u)
         CALL q0_corr_image_stencil(d_XY(2), n, i_v, w_v)
         DO b = 1, 2
            DO a = 1, 2
               idx(a + 2*(b - 1)) = 1 + i_u(a) + n*i_v(b)
               wt(a + 2*(b - 1)) = w_u(a)*w_v(b)
            END DO
         END DO
      END SUBROUTINE pair_stencil

! **************************************************************************************************
!> \brief Head kernel of coefficient types (k, l) for the atom pair (X, Y), at R_XY, per frequency
!>        (without the 1/A): c c: K_h + K^rem_h, c m / m c: −K_h1, m m: K_h2, c s / s c: K_h2/2.
!> \param X atom of the first function
!> \param Y atom of the second function
!> \param k coefficient type of the first (1 c, 2 m, 3 s)
!> \param l coefficient type of the second
!> \param v kernel per frequency
! **************************************************************************************************
      SUBROUTINE head_element(X, Y, k, l, v)
         INTEGER, INTENT(IN)                                :: X, Y, k, l
         REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v

         INTEGER                                            :: cls_hi, cls_lo, i_pair, kl, p
         INTEGER, DIMENSION(4)                              :: idx
         REAL(KIND=dp), DIMENSION(4)                        :: wt

         v(:) = 0.0_dp
         kl = 10*MIN(k, l) + MAX(k, l)
         IF (kl == 23 .OR. kl == 33) RETURN
         ! K(R_XY) = Σ_p wt_p K(idx_p)
         CALL pair_stencil(X, Y, q0_corr_n_tab_slab, gc_head, idx, wt)
         DO p = 1, 4
            ! TEMPORARY DIAGNOSTIC: HEAD switched off
            IF (gc_off(gc_head)) EXIT
            SELECT CASE (kl)
            CASE (11)
               v(:) = v(:) + wt(p)*qc%K_head(idx(p), :)
            CASE (12)
               v(:) = v(:) + wt(p)*qc%K_head1(idx(p), :)
            CASE (22, 13)
               v(:) = v(:) + wt(p)*qc%K_head2(idx(p), :)
            END SELECT
         END DO
         ! c m / m c: −K_h1
         IF (kl == 12) v(:) = -v(:)
         ! (s_P c_Q + c_P s_Q)/2: half of K_h2 in each of the c s and s c entries
         IF (kl == 13) v(:) = 0.5_dp*v(:)
         ! remainder outside the cell, charge-charge only, per pair of form-factor classes
         ! TEMPORARY DIAGNOSTIC: REMH switched off
         IF (kl == 11 .AND. .NOT. gc_off(gc_remh)) THEN
            CALL pair_stencil(X, Y, q0_corr_n_tab_rem, gc_remh, idx, wt)
            cls_lo = MIN(qc%atom_class(X), qc%atom_class(Y))
            cls_hi = MAX(qc%atom_class(X), qc%atom_class(Y))
            i_pair = cls_lo + cls_hi*(cls_hi - 1)/2
            DO p = 1, 4
               v(:) = v(:) + wt(p)*qc%K_rem_head(idx(p), :, i_pair)
            END DO
         END IF
      END SUBROUTINE head_element

! **************************************************************************************************
!> \brief Wing kernels (without 1/√A) of the element (T_X α, coefficient type l of atom Y), with the
!>        class of Y, in the Ta form and in the aT form of the transposed element (s: 0):
!>          Ta at R_XY: c: K_w,α + K^rem_w,α,     m: −K_w1,α
!>          aT at R_YX: c: −(K_w,α + K^rem_w,α),  m: +K_w1,α     (K^rem only for in-plane α)
!> \param X atom of T
!> \param Y atom of the coefficient
!> \param alpha Cartesian component of T
!> \param l coefficient type
!> \param v_ta Ta form per frequency
!> \param v_at aT form per frequency
! **************************************************************************************************
      SUBROUTINE wing_element(X, Y, alpha, l, v_ta, v_at)
         INTEGER, INTENT(IN)                                :: X, Y, alpha, l
         REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v_ta, v_at

         v_ta(:) = 0.0_dp
         v_at(:) = 0.0_dp
         IF (l == 3) RETURN
         CALL wing_kernel(X, Y, Y, alpha, l, v_ta)
         CALL wing_kernel(Y, X, Y, alpha, l, v_at)
         v_at(:) = -v_at(:)
      END SUBROUTINE wing_element

! **************************************************************************************************
!> \brief Wing kernel at R_XY with the class of atom Z: c: K_w,α + K^rem_w,α, m: −K_w1,α.
!> \param X first atom of the displacement
!> \param Y second atom of the displacement
!> \param Z atom whose height / class selects the form factor
!> \param alpha Cartesian component
!> \param l coefficient type (1 c, 2 m)
!> \param v kernel per frequency
! **************************************************************************************************
      SUBROUTINE wing_kernel(X, Y, Z, alpha, l, v)
         INTEGER, INTENT(IN)                                :: X, Y, Z, alpha, l
         REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v

         INTEGER                                            :: j_par, p
         INTEGER, DIMENSION(4)                              :: idx
         REAL(KIND=dp), DIMENSION(4)                        :: wt

         ! K(R_XY) = Σ_p wt_p K(idx_p)
         CALL pair_stencil(X, Y, q0_corr_n_tab_slab, gc_wing, idx, wt)
         v(:) = 0.0_dp
         DO p = 1, 4
            ! TEMPORARY DIAGNOSTIC: WING switched off
            IF (gc_off(gc_wing)) EXIT
            IF (l == 1) THEN
               v(:) = v(:) + wt(p)*qc%K_wing(idx(p), alpha, :)
            ELSE
               v(:) = v(:) + wt(p)*qc%K_wing1(idx(p), alpha, :)
            END IF
         END DO
         ! m: −K_w1,α
         IF (l /= 1) v(:) = -v(:)
         ! remainder of the in-plane α = i_par(j_par), stored as component j_par
         j_par = FINDLOC(qc%i_par, alpha, DIM=1)
         ! TEMPORARY DIAGNOSTIC: REMW switched off
         IF (l == 1 .AND. j_par > 0 .AND. .NOT. gc_off(gc_remw)) THEN
            CALL pair_stencil(X, Y, q0_corr_n_tab_rem, gc_remw, idx, wt)
            DO p = 1, 4
               v(:) = v(:) + wt(p)*qc%K_rem_wing(idx(p), j_par, :, qc%atom_class(Z))
            END DO
         END IF
      END SUBROUTINE wing_kernel

   END SUBROUTINE q0_corr_add_folded_to_W

! **************************************************************************************************
!> \brief TEMPORARY DIAGNOSTIC (GC_TEST_FF): slab head of the zone cell around Γ as a sum over the
!>        nodes q_n of q0_corr_tabulate (qc%ff_q, weights κ_n(iω) = qc%ff_kappa), with the form
!>        factors γ_P(q) of the RI functions about their atoms (q0_corr_form_factors_nodes):
!>
!>          ΔW_PQ,i = (1/A) Σ_n κ̃_{i,n} Re[γ_P(q_n) γ_Q(q_n)* Ψ_AB(q_n)],  κ̃_{i,n} = Σ_k w2t_ik κ_n(iω_k),
!>          Ψ_AB(q) = Σ_images w e^{i q·R},  R = u_1 a_{i_par(1)} + u_2 a_{i_par(2)},
!>
!>        A, B the atoms of P, Q and u_c the minimum images of frac_atom(c, A) − frac_atom(c, B)
!>        (q0_corr_min_images; two images of weight 1/2 at a tie). Folded as
!>        W_f,i += M⁺_c ΔW_i M⁺_c. Per atom pair the local block is one DGEMM,
!>        Re[γ_P h_Q] = Re γ_P Re h_Q − Im γ_P Im h_Q with h_Q(n) = κ̃_{i,n} Ψ_AB(q_n) γ_Q(q_n)*.
!>        Mode ATOM2 (debug): Σ_n κ̃_{i,n} Re Ψ_AB(q_n) [c_P c_Q − q_n (m_P c_Q + c_P m_Q)
!>        + q_n² (m_P m_Q + (s_P c_Q + c_P s_Q)/2)], the second-order form of the tables, as the DGEMM
!>        [c_P | m_P | s_P] [h1_Q; h2_Q; h3_Q]; it must reproduce the table-based head up to quadrature
!>        and table interpolation.
!>        Prints the self-checks γ_P(0) = c_P (EXACT), γ_P(q) = c_P − q m_P + q² s_P/2 + O(q³)
!>        (ZEXACT) and Σ_n κ_n(iω_1) against the table K_h(R = 0, iω_1).
!> \param bs_env band-structure environment; uses and releases qc%ff_q, qc%ff_kappa
!> \param qs_env QS environment, for the RI_AUX basis and the atom heights
!> \param ff_mode q0_corr_ff_atom, q0_corr_ff_zexact, q0_corr_ff_exact or q0_corr_ff_atom2
!> \param c charges c_P (self-checks, ATOM2)
!> \param m_z moments m_P (self-check, ATOM2)
!> \param s_z moments s_P (self-check, ATOM2)
!> \param frac_atom fractional in-plane atom positions along a_{i_par(1)}, a_{i_par(2)}
!> \param atom_of_RI atom of every RI function
!> \param no_r R = 0 for every pair (GC_TEST_NO_R=HEAD)
!> \param fm_W_folded_time M⁺ W_i M⁺ per output i; the folded head is added
! **************************************************************************************************
   SUBROUTINE q0_corr_add_ff_head(bs_env, qs_env, ff_mode, c, m_z, s_z, frac_atom, atom_of_RI, &
                                  no_r, fm_W_folded_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: ff_mode
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: c, m_z, s_z
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: frac_atom
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_RI
      LOGICAL, INTENT(IN)                                :: no_r
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: fm_W_folded_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_add_ff_head'
      ! TEMPORARY DIAGNOSTIC: GC_TEST_FF_NOMIC (set) = pair phase from the plain difference of the
      ! home-cell atom positions (wrapped into [0, 1)), no minimum image, no tie averaging
      INTEGER                                            :: nomic_stat
      LOGICAL                                            :: nomic
      CHARACTER(LEN=6), DIMENSION(4), PARAMETER          :: mode_name = ['ATOM  ', 'ZEXACT', 'EXACT ', &
                                                                         'ATOM2 ']
      REAL(KIND=dp), PARAMETER                           :: q_check = 1.0E-3_dp

      COMPLEX(KIND=dp)                                   :: h_q
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: psi
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: gamma_chk, gamma_ff
      INTEGER :: A_at, a_u, B_at, b_v, handle, i_c, i_col, i_n, i_pair, i_row, i_seg, i_t, j_seg, &
                 n_cseg, n_kk, n_node, n_out, n_RI, n_rseg, nc, ncol_local, nr, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: cseg, rseg
      INTEGER, DIMENSION(2)                              :: i_p, n_img
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: err_q0, err_qs, inv_A, k_sum, k_tab, q_n, &
                                                            re_psi
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: blk, g_rows, h, kappa_t, q_chk
      REAL(KIND=dp), DIMENSION(2)                        :: d_ab, w_p
      REAL(KIND=dp), DIMENSION(2, 2)                     :: u_img, w_img
      REAL(KIND=dp), DIMENSION(3)                        :: R_cart
      TYPE(cp_fm_type)                                   :: fm_dW, fm_tmp
      TYPE(cp_fm_type), POINTER                          :: fm_Minv_c
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)

      qc => bs_env%q0_corr
      CPASSERT(ALLOCATED(qc%ff_q) .AND. ALLOCATED(qc%ff_kappa))
      n_RI = bs_env%n_RI
      n_out = SIZE(qc%w2t, 1)
      n_node = SIZE(qc%ff_q, 2)
      inv_A = 1.0_dp/qc%measure

      ! TEMPORARY DIAGNOSTIC: GC_TEST_FF_NOMIC
      CALL GET_ENVIRONMENT_VARIABLE("GC_TEST_FF_NOMIC", STATUS=nomic_stat)
      nomic = (nomic_stat == 0)
      IF (nomic .AND. bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A)') &
         'GC_TEST_FF_NOMIC: pair phase e^{iq·(R_A − R_B)} of home-cell positions, no minimum image'

      ! self-checks: (1) γ_P(0) = c_P (EXACT); (2) γ_P(q) − (c_P − q m_P + q² s_P/2) = O(q³) (ZEXACT)
      ! at |q| = q_check along the first node; (3) Σ_n κ_n(iω_1) against the table K_h(R = 0, iω_1)
      ALLOCATE (q_chk(3, 1), gamma_chk(n_RI, 1))
      q_chk(:, 1) = 0.0_dp
      CALL q0_corr_form_factors_nodes(qs_env, q0_corr_ff_exact, q_chk, gamma_chk)
      err_q0 = MAXVAL(ABS(gamma_chk(:, 1) - c(:)))
      q_chk(:, 1) = q_check*qc%ff_q(:, 1)/NORM2(qc%ff_q(:, 1))
      CALL q0_corr_form_factors_nodes(qs_env, q0_corr_ff_zexact, q_chk, gamma_chk)
      err_qs = MAXVAL(ABS(gamma_chk(:, 1) - (c(:) - q_check*m_z(:) + 0.5_dp*q_check**2*s_z(:))))
      DEALLOCATE (q_chk, gamma_chk)
      k_sum = SUM(qc%ff_kappa(:, 1))
      ! K_h(R = 0) by the bilinear stencil of the table (R = 0 is not a table point)
      CALL q0_corr_image_stencil(0.0_dp, q0_corr_n_tab_slab, i_p, w_p)
      k_tab = 0.0_dp
      DO b_v = 1, 2
         DO a_u = 1, 2
            k_tab = k_tab + w_p(a_u)*w_p(b_v)*qc%K_head(1 + i_p(a_u) + q0_corr_n_tab_slab*i_p(b_v), 1)
         END DO
      END DO
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,ES12.4,A,ES12.4)') 'GC_TEST_FF check: EXACT max_P |γ_P(0) − c_P| =', &
            err_q0, '   max_P |c_P| =', MAXVAL(ABS(c))
         WRITE (bs_env%unit_nr, '(T2,A,ES9.2,A,ES12.4)') 'GC_TEST_FF check: ZEXACT |q| =', q_check, &
            ', max_P |γ_P(q) − (c − q m + q² s/2)| =', err_qs
         WRITE (bs_env%unit_nr, '(T2,A,ES16.8,A,ES16.8)') 'GC_TEST_FF check: Σ_n κ_n(iω_1) =', k_sum, &
            '   table K_h(R=0, iω_1) =', k_tab
         WRITE (bs_env%unit_nr, '(T2,A,A,A,I8)') 'GC_TEST_FF head of the zone cell: mode ', &
            TRIM(mode_name(ff_mode)), ', nodes', n_node
      END IF

      ! γ_P(q_n) of the mode, replicated
      ALLOCATE (gamma_ff(n_RI, n_node))
      IF (ff_mode == q0_corr_ff_atom2) THEN
         CALL q0_corr_form_factors_nodes(qs_env, q0_corr_ff_atom, qc%ff_q, gamma_ff)
      ELSE
         CALL q0_corr_form_factors_nodes(qs_env, ff_mode, qc%ff_q, gamma_ff)
      END IF
      ! κ̃_{i,n} = Σ_k w2t_ik κ_n(iω_k)
      ALLOCATE (kappa_t(n_node, n_out))
      kappa_t(:, :) = MATMUL(qc%ff_kappa, TRANSPOSE(qc%w2t))

      CALL cp_fm_create(fm_dW, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_tmp, bs_env%fm_struct_RI_RI)
      CALL cp_fm_get_info(fm_dW, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      ! local rows (columns) of one atom are a contiguous range of local indices: segments
      ! rseg(i) .. rseg(i + 1) − 1 (cseg likewise)
      ALLOCATE (rseg(nrow_local + 1), cseg(ncol_local + 1))
      n_rseg = 0
      DO i_row = 1, nrow_local
         IF (i_row > 1) THEN
            IF (atom_of_RI(row_indices(i_row)) == atom_of_RI(row_indices(i_row - 1))) CYCLE
         END IF
         n_rseg = n_rseg + 1
         rseg(n_rseg) = i_row
      END DO
      rseg(n_rseg + 1) = nrow_local + 1
      n_cseg = 0
      DO i_col = 1, ncol_local
         IF (i_col > 1) THEN
            IF (atom_of_RI(col_indices(i_col)) == atom_of_RI(col_indices(i_col - 1))) CYCLE
         END IF
         n_cseg = n_cseg + 1
         cseg(n_cseg) = i_col
      END DO
      cseg(n_cseg + 1) = ncol_local + 1

      ! [Re γ_P | −Im γ_P] on the local rows (ATOM2: [c_P | m_P | s_P])
      n_kk = 2
      IF (ff_mode == q0_corr_ff_atom2) n_kk = 3
      ALLOCATE (g_rows(MAX(nrow_local, 1), n_kk*n_node))
      DO i_row = 1, nrow_local
         IF (ff_mode == q0_corr_ff_atom2) THEN
            g_rows(i_row, 1:n_node) = c(row_indices(i_row))
            g_rows(i_row, n_node + 1:2*n_node) = m_z(row_indices(i_row))
            g_rows(i_row, 2*n_node + 1:3*n_node) = s_z(row_indices(i_row))
         ELSE
            g_rows(i_row, 1:n_node) = REAL(gamma_ff(row_indices(i_row), :), KIND=dp)
            g_rows(i_row, n_node + 1:2*n_node) = -AIMAG(gamma_ff(row_indices(i_row), :))
         END IF
      END DO

      fm_Minv_c => q0_corr_minv_c(bs_env)
      DO i_t = 1, n_out
         CALL cp_fm_set_all(fm_dW, 0.0_dp)
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP          PRIVATE(i_pair, i_seg, j_seg, A_at, B_at, d_ab, u_img, w_img, n_img, a_u, b_v, R_cart, &
!$OMP                  i_n, psi, h, h_q, nr, nc, i_c, i_col, blk, q_n, re_psi) &
!$OMP          SHARED(n_rseg, n_cseg, rseg, cseg, atom_of_RI, row_indices, col_indices, frac_atom, &
!$OMP                 no_r, bs_env, qc, n_node, ncol_local, kappa_t, i_t, gamma_ff, g_rows, nrow_local, &
!$OMP                 inv_A, fm_dW, n_kk, ff_mode, c, m_z, s_z, nomic)
         ALLOCATE (psi(n_node), h(n_kk*n_node, MAX(ncol_local, 1)), blk(MAX(nrow_local, 1), MAX(ncol_local, 1)))
!$OMP DO SCHEDULE(dynamic)
         DO i_pair = 1, n_rseg*n_cseg
            i_seg = MOD(i_pair - 1, n_rseg) + 1
            j_seg = (i_pair - 1)/n_rseg + 1
            A_at = atom_of_RI(row_indices(rseg(i_seg)))
            B_at = atom_of_RI(col_indices(cseg(j_seg)))
            ! Ψ_AB(q_n) = Σ_images w e^{i q_n·R}
            d_ab(:) = frac_atom(:, A_at) - frac_atom(:, B_at)
            IF (no_r) d_ab(:) = 0.0_dp
            IF (nomic) THEN
               ! TEMPORARY DIAGNOSTIC: R_A − R_B from the wrapped home-cell fractions, one image of weight 1
               d_ab(:) = (frac_atom(:, A_at) - FLOOR(frac_atom(:, A_at))) - &
                         (frac_atom(:, B_at) - FLOOR(frac_atom(:, B_at)))
               IF (no_r) d_ab(:) = 0.0_dp
               u_img(1, :) = d_ab(:)
               w_img(1, :) = 1.0_dp
               n_img(:) = 1
            ELSE
               CALL q0_corr_min_images(d_ab(1), u_img(:, 1), w_img(:, 1), n_img(1))
               CALL q0_corr_min_images(d_ab(2), u_img(:, 2), w_img(:, 2), n_img(2))
            END IF
            psi(:) = (0.0_dp, 0.0_dp)
            DO b_v = 1, n_img(2)
               DO a_u = 1, n_img(1)
                  R_cart(:) = u_img(a_u, 1)*bs_env%hmat(:, qc%i_par(1)) + &
                              u_img(b_v, 2)*bs_env%hmat(:, qc%i_par(2))
                  DO i_n = 1, n_node
                     psi(i_n) = psi(i_n) + w_img(a_u, 1)*w_img(b_v, 2)* &
                                EXP(CMPLX(0.0_dp, DOT_PRODUCT(qc%ff_q(:, i_n), R_cart), KIND=dp))
                  END DO
               END DO
            END DO
            ! h_Q(n) = κ̃_{i,n} Ψ_AB(q_n) γ_Q(q_n)*, stored as [Re h; Im h]
            nr = rseg(i_seg + 1) - rseg(i_seg)
            nc = cseg(j_seg + 1) - cseg(j_seg)
            DO i_c = 1, nc
               i_col = cseg(j_seg) + i_c - 1
               IF (ff_mode == q0_corr_ff_atom2) THEN
                  ! h1 = κ̃ Re Ψ (c − q m + q² s/2),  h2 = κ̃ Re Ψ (−q c + q² m),  h3 = κ̃ Re Ψ q² c/2
                  DO i_n = 1, n_node
                     q_n = NORM2(qc%ff_q(:, i_n))
                     re_psi = kappa_t(i_n, i_t)*REAL(psi(i_n), KIND=dp)
                     h(i_n, i_c) = re_psi*(c(col_indices(i_col)) - q_n*m_z(col_indices(i_col)) + &
                                           0.5_dp*q_n**2*s_z(col_indices(i_col)))
                     h(n_node + i_n, i_c) = re_psi*(-q_n*c(col_indices(i_col)) + q_n**2*m_z(col_indices(i_col)))
                     h(2*n_node + i_n, i_c) = re_psi*0.5_dp*q_n**2*c(col_indices(i_col))
                  END DO
               ELSE
                  DO i_n = 1, n_node
                     h_q = kappa_t(i_n, i_t)*psi(i_n)*CONJG(gamma_ff(col_indices(i_col), i_n))
                     h(i_n, i_c) = REAL(h_q, KIND=dp)
                     h(n_node + i_n, i_c) = AIMAG(h_q)
                  END DO
               END IF
            END DO
            ! ΔW(P∈A, Q∈B) = (1/A) [Re γ_P | −Im γ_P] [Re h_Q; Im h_Q]
            CALL dgemm('N', 'N', nr, nc, n_kk*n_node, inv_A, g_rows(rseg(i_seg):rseg(i_seg + 1) - 1, :), nr, &
                       h, n_kk*n_node, 0.0_dp, blk, SIZE(blk, 1))
            fm_dW%local_data(rseg(i_seg):rseg(i_seg + 1) - 1, cseg(j_seg):cseg(j_seg + 1) - 1) = blk(1:nr, 1:nc)
         END DO
!$OMP END DO
         DEALLOCATE (psi, h, blk)
!$OMP END PARALLEL
         ! W_f,i += M⁺_c ΔW_i M⁺_c
         CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_dW, fm_Minv_c, 0.0_dp, fm_tmp)
         CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_Minv_c, fm_tmp, 1.0_dp, &
                            fm_W_folded_time(i_t))
      END DO

      CALL cp_fm_release(fm_dW)
      CALL cp_fm_release(fm_tmp)
      DEALLOCATE (gamma_ff, kappa_t, rseg, cseg, g_rows)
      DEALLOCATE (qc%ff_q, qc%ff_kappa)

      CALL timestop(handle)

   END SUBROUTINE q0_corr_add_ff_head

! **************************************************************************************************
!> \brief Wire: adds the Γ-point correction to the folded W, fm_W_folded_time(i_t) = M⁺ W(iτ_t) M⁺,
!>
!>          ΔW_PQ(iω) = (1/L)  [ c_P c_Q K_1 + (π̂_P c_Q + c_P π̂_Q) K_2 + π̂_P π̂_Q K_3 ]
!>                    + (1/√L) [ (T_P c_Q − c_P T_Q) K_4 + (T_P π̂_Q − π̂_P T_Q) K_5 ] ,
!>
!>        K_i = K_i(R_PQ, iω) (q0_corr_tabulate_wire) at the minimum-image displacement R_PQ
!>        along the wire of the atoms of P and Q, T_P = T_RI(P, i_wire, iω). Per frequency, written as
!>        ΔW = E K Eᵀ with the per-atom coefficient columns E = [c | π̂(iω) | T(iω)], folded as
!>        M⁺_c ΔW M⁺_c = F K Fᵀ (F = M⁺_c E) and transformed to the outputs i of the frequency set
!>        (τ points with w2t = γ̃^cos, or ω = 0 with w2t = 1),
!>
!>          W_f,i += Σ_k w2t_ik F(iω_k) K(iω_k) F(iω_k)ᵀ .
!> \param bs_env band-structure environment; uses and releases the wire data of qc
!> \param qs_env QS environment, for the atom positions
!> \param fm_W_folded_time M⁺ W_i M⁺ per output i (SIZE(qc%w2t, 1)); the folded correction is added
! **************************************************************************************************
   SUBROUTINE q0_corr_add_folded_to_W_wire(bs_env, qs_env, fm_W_folded_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: fm_W_folded_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_add_folded_to_W_wire'

      INTEGER :: A_at, B_at, handle, i_atom, i_col, i_row, i_t, i_w, I_glob, J_glob, k, l, n_atom, &
                 n_ea, n_out, n_RI, n_tab, ncol_local, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_RI
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: inv_L, inv_sqrt_L, start_time
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: s_atom
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: coef
      TYPE(cp_fm_struct_type), POINTER                   :: struct_aa, struct_F
      TYPE(cp_fm_type)                                   :: fm_dW, fm_F, fm_K, fm_tmp
      TYPE(q0_corr_type), POINTER                        :: qc
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      start_time = m_walltime()

      qc => bs_env%q0_corr
      CPASSERT(qc%geometry == q0_corr_wire)
      CPASSERT(ALLOCATED(qc%K_wire) .AND. ALLOCATED(qc%pi_hat))
      CPASSERT(ALLOCATED(qc%T_RI))
      n_RI = bs_env%n_RI
      ! outputs i of the frequency set (τ points, or ω = 0)
      n_out = SIZE(qc%w2t, 1)
      n_tab = SIZE(qc%K_wire, 1)
      inv_L = 1.0_dp/qc%measure
      inv_sqrt_L = 1.0_dp/SQRT(qc%measure)

      ! fractional position s = x_A/L along the wire (a_{i_wire} ∥ ê_{i_wire}) and the atom of every
      ! RI function
      NULLIFY (particle_set)
      CALL get_qs_env(qs_env, particle_set=particle_set)
      n_atom = SIZE(particle_set)
      ALLOCATE (s_atom(n_atom), atom_of_RI(n_RI))
      DO i_atom = 1, n_atom
         s_atom(i_atom) = particle_set(i_atom)%r(qc%i_wire)*inv_L
         atom_of_RI(bs_env%i_RI_start_from_atom(i_atom):bs_env%i_RI_end_from_atom(i_atom)) = i_atom
      END DO
      n_ea = 3*n_atom

      ! layouts: F (n_RI x n_ea, rows as M⁺), K (n_ea x n_ea), ΔW_f (n_RI x n_RI)
      NULLIFY (struct_F, struct_aa)
      CALL cp_fm_struct_create(struct_F, template_fmstruct=bs_env%fm_struct_RI_RI, ncol_global=n_ea)
      CALL cp_fm_struct_create(struct_aa, template_fmstruct=bs_env%fm_struct_RI_RI, &
                               nrow_global=n_ea, ncol_global=n_ea)
      CALL cp_fm_create(fm_F, struct_F)
      CALL cp_fm_create(fm_tmp, struct_F)
      CALL cp_fm_create(fm_K, struct_aa)
      CALL cp_fm_create(fm_dW, bs_env%fm_struct_RI_RI)
      CALL cp_fm_get_info(fm_K, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      ! coefficient types k = 1 c (charges c = |c| ĉ), 2 π̂(iω), 3 T(iω) = T_RI(:, i_wire, iω)
      ALLOCATE (coef(n_RI, 3))
      coef(:, 1) = qc%charge_norm*qc%charge(:)

      DO i_w = 1, qc%n_w
         ! F(iω) = M⁺_c E(iω), E(P, (A,k)) = {c_P, π̂_P(iω), T_P(iω)}_k on the atom A of P
         coef(:, 2) = qc%pi_hat(:, i_w)
         coef(:, 3) = qc%T_RI(:, qc%i_wire, i_w)
         CALL q0_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F)

         ! K(iω), row (A,k), column (B,l), symmetrized over the two orderings of the atom pair
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(static) &
!$OMP          SHARED(ncol_local, nrow_local, row_indices, col_indices, fm_K, i_w) &
!$OMP          PRIVATE(i_col, i_row, I_glob, J_glob, A_at, B_at, k, l)
         DO i_col = 1, ncol_local
            J_glob = col_indices(i_col)
            B_at = (J_glob - 1)/3 + 1
            l = MOD(J_glob - 1, 3) + 1
            DO i_row = 1, nrow_local
               I_glob = row_indices(i_row)
               A_at = (I_glob - 1)/3 + 1
               k = MOD(I_glob - 1, 3) + 1
               fm_K%local_data(i_row, i_col) = 0.5_dp*(kernel_element(A_at, B_at, k, l, i_w) + &
                                                       kernel_element(B_at, A_at, l, k, i_w))
            END DO
         END DO
!$OMP END PARALLEL DO

         ! ΔW_f(iω) = F K Fᵀ = M⁺_c ΔW(iω) M⁺_c
         CALL parallel_gemm('N', 'N', n_RI, n_ea, n_ea, 1.0_dp, fm_F, fm_K, 0.0_dp, fm_tmp)
         CALL parallel_gemm('N', 'T', n_RI, n_RI, n_ea, 1.0_dp, fm_tmp, fm_F, 0.0_dp, fm_dW)

         ! W_f,i += w2t_ik ΔW_f(iω_k)
         DO i_t = 1, n_out
            CALL cp_fm_scale_and_add(1.0_dp, fm_W_folded_time(i_t), qc%w2t(i_t, i_w), fm_dW)
         END DO
      END DO

      CALL cp_fm_release(fm_F)
      CALL cp_fm_release(fm_tmp)
      CALL cp_fm_release(fm_K)
      CALL cp_fm_release(fm_dW)
      CALL cp_fm_struct_release(struct_F)
      CALL cp_fm_struct_release(struct_aa)

      ! The correction is now inside W; its ingredients are dead.
      DEALLOCATE (qc%K_wire, qc%pi_hat, qc%C_eff, qc%profile, qc%T_RI)
      DEALLOCATE (s_atom, atom_of_RI, coef)

      qc%wall_time = qc%wall_time + m_walltime() - start_time
      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T59,A,F7.1,A)') &
         'Computed Γ-point correction of W (1D wire),', 'Execution time', qc%wall_time, ' s'

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Kernel entry of row (X, k), column (Y, l) of K(iω) (types 1 c, 2 π̂, 3 T), at
!>        R_XY = x_X − x_Y, linearly interpolated in the minimum-image fractional displacement:
!>          c c: K_1/L,   c π̂, π̂ c: K_2/L,   π̂ π̂: K_3/L,   T c: +K_4/√L,   c T: −K_4/√L,
!>          T π̂: +K_5/√L,   π̂ T: −K_5/√L,   T T: 0 .
!> \param X atom of the row
!> \param Y atom of the column
!> \param k coefficient type of the row
!> \param l coefficient type of the column
!> \param iw frequency index
!> \return the entry
! **************************************************************************************************
      FUNCTION kernel_element(X, Y, k, l, iw) RESULT(v)
         INTEGER, INTENT(IN)                                :: X, Y, k, l, iw
         REAL(KIND=dp)                                      :: v

         INTEGER                                            :: i_kern
         INTEGER, DIMENSION(2)                              :: i_u
         REAL(KIND=dp), DIMENSION(2)                        :: w_u

         ! table column of the pair type
         SELECT CASE (10*k + l)
         CASE (11)
            i_kern = 1
         CASE (12, 21)
            i_kern = 2
         CASE (22)
            i_kern = 3
         CASE (13, 31)
            i_kern = 4
         CASE (23, 32)
            i_kern = 5
         CASE DEFAULT
            v = 0.0_dp
            RETURN
         END SELECT
         ! K(R_XY) = Σ_p w_p K(1 + i_p) at du = s_X − s_Y (minimum image, ties averaged)
         CALL q0_corr_image_stencil(s_atom(X) - s_atom(Y), n_tab, i_u, w_u)
         v = w_u(1)*qc%K_wire(i_u(1) + 1, i_kern, iw) + w_u(2)*qc%K_wire(i_u(2) + 1, i_kern, iw)
         ! 1/L for the even kernels, ±1/√L for the odd ones (+ with T in the row)
         SELECT CASE (10*k + l)
         CASE (11, 12, 21, 22)
            v = v*inv_L
         CASE (31, 32)
            v = v*inv_sqrt_L
         CASE DEFAULT
            v = -v*inv_sqrt_L
         END SELECT
      END FUNCTION kernel_element

   END SUBROUTINE q0_corr_add_folded_to_W_wire

! **************************************************************************************************
!> \brief F = M⁺_c E for a block-sparse E whose column (A, k) (index n_k(A−1) + k) holds coef(P, k)
!>        on the rows P of atom A only; F must have the row layout of M⁺_c:
!>          F(:, (A,k)) = Σ_{P∈A} M⁺_c(:, P) coef(P, k)
!> \param bs_env band-structure environment, for M⁺_c (q0_corr_minv_c)
!> \param coef per-function coefficients, (n_RI, n_k), replicated
!> \param atom_of_RI atom of every RI function
!> \param n_atom number of atoms
!> \param fm_F result, n_RI x n_k n_atom
! **************************************************************************************************
   SUBROUTINE q0_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: coef
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_RI
      INTEGER, INTENT(IN)                                :: n_atom
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_F

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_minv_c_atom_columns'
      INTEGER, PARAMETER                                 :: chunk = 2048, row_blk = 256

      INTEGER :: c0, c1, handle, i_blk, i_col, j_col, jc, k, n_blk, n_e, n_k, ncol_F, ncol_local, &
                 nrow_F, nrow_local, P, r0, r1
      INTEGER, DIMENSION(:), POINTER                     :: col_F, col_indices, row_F, row_indices
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: buf
      TYPE(cp_fm_type), POINTER                          :: fm_Minv_c
      TYPE(mp_comm_type)                                 :: comm_row

      CALL timeset(routineN, handle)
      fm_Minv_c => q0_corr_minv_c(bs_env)
      n_k = SIZE(coef, 2)
      n_e = n_k*n_atom

      CALL cp_fm_get_info(fm_Minv_c, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      CALL cp_fm_get_info(fm_F, nrow_local=nrow_F, ncol_local=ncol_F, row_indices=row_F, &
                          col_indices=col_F)
      CPASSERT(nrow_F == nrow_local)
      CPASSERT(ALL(row_F(1:nrow_local) == row_indices(1:nrow_local)))

      ! ranks sharing a process row hold the same rows of M⁺ and of F
      CALL comm_row%from_split(fm_Minv_c%matrix_struct%para_env, &
                               fm_Minv_c%matrix_struct%context%mepos(1), &
                               fm_Minv_c%matrix_struct%context%mepos(2))

      ! (M⁺ E) by column chunks of F
      DO c0 = 1, n_e, chunk
         c1 = MIN(c0 + chunk - 1, n_e)
         ALLOCATE (buf(nrow_local, c0:c1))
         buf(:, :) = 0.0_dp
         ! buf(:, (A,k)) = Σ_{P∈A} coef(P, k) M⁺(:, P) on the local rows; the threads split the rows
         ! (several P add into the same column)
         n_blk = (nrow_local + row_blk - 1)/row_blk
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(static) PRIVATE(i_blk, r0, r1, i_col, P, k, jc) &
!$OMP          SHARED(n_blk, nrow_local, ncol_local, col_indices, n_k, atom_of_RI, c0, c1, coef, &
!$OMP                 buf, fm_Minv_c)
         DO i_blk = 1, n_blk
            r0 = (i_blk - 1)*row_blk + 1
            r1 = MIN(i_blk*row_blk, nrow_local)
            DO i_col = 1, ncol_local
               P = col_indices(i_col)
               DO k = 1, n_k
                  jc = n_k*(atom_of_RI(P) - 1) + k
                  IF (jc < c0 .OR. jc > c1) CYCLE
                  IF (coef(P, k) == 0.0_dp) CYCLE
                  buf(r0:r1, jc) = buf(r0:r1, jc) + &
                                   coef(P, k)*fm_Minv_c%local_data(r0:r1, i_col)
               END DO
            END DO
         END DO
!$OMP END PARALLEL DO
         CALL comm_row%sum(buf)
         DO j_col = 1, ncol_F
            jc = col_F(j_col)
            IF (jc < c0 .OR. jc > c1) CYCLE
            fm_F%local_data(1:nrow_local, j_col) = buf(:, jc)
         END DO
         DEALLOCATE (buf)
      END DO
      CALL comm_row%free()

      CALL timestop(handle)

   END SUBROUTINE q0_corr_minv_c_atom_columns

! **************************************************************************************************
!> \brief Adds an orbital-diagonal shift to an AO matrix (Cᵀ S C = 1, so ⟨n|ΔΣ|n⟩ = shift_n),
!>
!>          fm_ao_µν += Σ_{n ≤ n_mo} (S C)_µn shift_n (S C)_νn .
!> \param bs_env band-structure environment, for S = fm_s_Gamma and C = fm_mo_coeff_Gamma
!> \param i_spin spin channel of C
!> \param shift shift_n, n = 1 .. n_mo (n_mo = n_mo_retained, n_ao if ≤ 0)
!> \param fm_ao n_ao x n_ao matrix in the layout of fm_s_Gamma, updated in place
!> \param fm_SC S C of spin i_spin, if already built by the caller; built here otherwise
! **************************************************************************************************
   SUBROUTINE q0_corr_add_mo_diag_to_ao(bs_env, i_spin, shift, fm_ao, fm_SC)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: shift
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_ao
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: fm_SC

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_add_mo_diag_to_ao'

      INTEGER                                            :: handle, n_ao, n_mo
      TYPE(cp_fm_type)                                   :: fm_SC_own

      CALL timeset(routineN, handle)

      n_ao = bs_env%n_ao
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      CPASSERT(SIZE(shift) >= n_mo)

      IF (PRESENT(fm_SC)) THEN
         CALL add_SC_diag_SCt(n_ao, n_mo, shift, fm_SC, fm_ao)
      ELSE
         ! S C
         CALL cp_fm_create(fm_SC_own, bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct)
         CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, bs_env%fm_s_Gamma, &
                            bs_env%fm_mo_coeff_Gamma(i_spin), 0.0_dp, fm_SC_own)
         CALL add_SC_diag_SCt(n_ao, n_mo, shift, fm_SC_own, fm_ao)
         CALL cp_fm_release(fm_SC_own)
      END IF

      CALL timestop(handle)

   END SUBROUTINE q0_corr_add_mo_diag_to_ao

! **************************************************************************************************
!> \brief fm_ao_µν += Σ_{n ≤ n_mo} (S C)_µn shift_n (S C)_νn for a given S C.
!> \param n_ao number of AO functions
!> \param n_mo number of shifted orbitals
!> \param shift shift_n, n = 1 .. n_mo
!> \param fm_SC S C (n_ao x n_ao)
!> \param fm_ao n_ao x n_ao matrix, updated in place
! **************************************************************************************************
   SUBROUTINE add_SC_diag_SCt(n_ao, n_mo, shift, fm_SC, fm_ao)
      INTEGER, INTENT(IN)                                :: n_ao, n_mo
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: shift
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_SC, fm_ao

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: scaling
      TYPE(cp_fm_type)                                   :: fm_C_scaled

      ! (S C) diag(shift), zero beyond n_mo
      ALLOCATE (scaling(n_ao))
      scaling(:) = 0.0_dp
      scaling(1:n_mo) = shift(1:n_mo)
      CALL cp_fm_create(fm_C_scaled, fm_SC%matrix_struct)
      CALL cp_fm_to_fm(fm_SC, fm_C_scaled)
      CALL cp_fm_column_scale(fm_C_scaled, scaling)
      ! fm_ao += [(S C) diag(shift)] (S C)ᵀ
      CALL parallel_gemm('N', 'T', n_ao, n_ao, n_mo, 1.0_dp, fm_C_scaled, fm_SC, 1.0_dp, fm_ao)

      DEALLOCATE (scaling)
      CALL cp_fm_release(fm_C_scaled)

   END SUBROUTINE add_SC_diag_SCt

! **************************************************************************************************
!> \brief TEMPORARY DIAGNOSTIC (GC_TEST_AO): AO matrices of the slab head with exact pair charges and
!>        out-of-plane moments (Γ-point matrices of the periodic cell, layout of fm_s_Gamma),
!>
!>          O^1_λµ = S_λµ,   O^2_λµ = ⟨λ| |z − z_s| |µ⟩,   O^3_λµ = ⟨λ| (z − z_s)² |µ⟩,
!>
!>        z = r_{i_normal}, z_s the sheet plane of slab_atom_heights and z − z_s taken by the minimum
!>        image along the normal with the period l_z of slab_atom_heights. O^2, O^3 are integrated on
!>        the real-space grid of the SCF (integrate_v_rspace, the potential pre-multiplied by the
!>        volume element as in qs_ks_methods):
!>
!>          O^v_λµ = Σ_r ϕ_λ(r) [v(r) ΔV] ϕ_µ(r),
!>
!>        so they are built here, before the SCF grids and task lists are released. Self-check:
!>        v = 1 must reproduce S. Plausibility: Tr(O^k D)/Tr(S D), D = Σ_i^occ C_µi C_νi.
!>        Does nothing unless GC_TEST_AO is set and the cell has two periodic directions (RI-RS
!>        Γ-only G0W0 only); sets q0_corr%ao_head.
!> \param qs_env QS environment (pw_env, task list, matrix_s, neighbor list, particles, cell)
!> \param bs_env band-structure environment (fm_s_Gamma, MOs of the plausibility check)
! **************************************************************************************************
   SUBROUTINE q0_corr_ao_moment_matrices(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_ao_moment_matrices'

      CHARACTER(LEN=16)                                  :: env_val

      INTEGER                                            :: env_stat, handle, i, i_normal, i_v, j, k, &
                                                            n_ao, n_occ
      INTEGER, DIMENSION(2)                              :: i_par
      INTEGER, DIMENSION(2, 3)                           :: bo
      INTEGER, DIMENSION(3)                              :: lb
      REAL(KIND=dp)                                      :: dvol, dz, l_z, max_dev, max_s, start_time, &
                                                            tr_m, tr_q, tr_s, z_sheet
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: z_atom
      REAL(KIND=dp), DIMENSION(3, 3)                     :: dh
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type)                                   :: fm_D, fm_v
      TYPE(dbcsr_p_type)                                 :: mat_v
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dbcsr_type), TARGET                           :: matrix_v
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: v_rspace
      TYPE(q0_corr_type), POINTER                        :: qc

      ! TEMPORARY DIAGNOSTIC: GC_TEST_AO (set; value INNER selects the old inner-index variant)
      CALL GET_ENVIRONMENT_VARIABLE("GC_TEST_AO", VALUE=env_val, STATUS=env_stat)
      IF (env_stat /= 0) RETURN
      bs_env%q0_corr%ao_head_inner = (TRIM(ADJUSTL(env_val)) == "INNER")
      IF (.NOT. bs_env%gamma_point_W .OR. COUNT(bs_env%periodic /= 0) /= 2) RETURN
      IF (bs_env%gw_implementation /= ri_rs_Gamma) &
         CPABORT("GC_TEST_AO: only for the RI-RS Gamma-only G0W0 (not static COHSEX, not tensor)")
      IF (bs_env%gw_flavour /= G0W0) CPABORT("GC_TEST_AO: not implemented for evGW0")

      CALL timeset(routineN, handle)
      start_time = m_walltime()
      qc => bs_env%q0_corr

      NULLIFY (pw_env, matrix_s, sab_orb, particle_set, cell, dft_control, auxbas_pw_pool)
      CALL get_qs_env(qs_env, pw_env=pw_env, matrix_s=matrix_s, sab_orb=sab_orb, &
                      particle_set=particle_set, cell=cell, dft_control=dft_control)
      IF (dft_control%qs_control%gapw) CPABORT("GC_TEST_AO: GPW only (AO products on the grid)")
      CPASSERT(dft_control%nimages == 1)

      ! sheet plane z_s and period l_z along the normal, as for the RI moments (q0_corr_z_moments)
      CALL q0_corr_slab_axes(cell%perd, i_par, i_normal)
      ALLOCATE (z_atom(SIZE(particle_set)))
      CALL slab_atom_heights(particle_set, cell, z_atom, z_sheet)
      l_z = cell%hmat(i_normal, i_normal)
      DEALLOCATE (z_atom)

      ! grid function on the auxiliary basis grid: point (i, j, k) at Σ_d dh(:, d) (n_d − lb_d)
      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)
      CALL auxbas_pw_pool%create_pw(v_rspace)
      dvol = v_rspace%pw_grid%dvol
      dh(:, :) = v_rspace%pw_grid%dh
      lb(:) = v_rspace%pw_grid%bounds(1, :)
      bo(:, :) = v_rspace%pw_grid%bounds_local

      ! AO matrix with the sparsity of the overlap
      mat_v%matrix => matrix_v
      CALL dbcsr_create(matrix_v, template=matrix_s(1)%matrix, name='GC_TEST_AO v')
      CALL cp_dbcsr_alloc_block_from_nbl(matrix_v, sab_orb)

      n_ao = bs_env%n_ao
      CALL cp_fm_create(fm_v, bs_env%fm_s_Gamma%matrix_struct)
      IF (ALLOCATED(qc%fm_O_ao)) CALL cp_fm_release(qc%fm_O_ao)
      ALLOCATE (qc%fm_O_ao(3))
      DO i_v = 1, 3
         CALL cp_fm_create(qc%fm_O_ao(i_v), bs_env%fm_s_Gamma%matrix_struct)
      END DO
      ! O^1 = S
      CALL cp_fm_to_fm(bs_env%fm_s_Gamma, qc%fm_O_ao(1))

      ! i_v = 1: v = 1 (self-check), 2: v = |z − z_s|, 3: v = (z − z_s)²
      DO i_v = 1, 3
         ! v(r) ΔV at the local grid points
         DO k = bo(1, 3), bo(2, 3)
            DO j = bo(1, 2), bo(2, 2)
               DO i = bo(1, 1), bo(2, 1)
                  dz = dh(i_normal, 1)*REAL(i - lb(1), dp) + dh(i_normal, 2)*REAL(j - lb(2), dp) + &
                       dh(i_normal, 3)*REAL(k - lb(3), dp) - z_sheet
                  IF (l_z > 0.0_dp) dz = dz - l_z*ANINT(dz/l_z)
                  SELECT CASE (i_v)
                  CASE (1)
                     v_rspace%array(i, j, k) = dvol
                  CASE (2)
                     v_rspace%array(i, j, k) = ABS(dz)*dvol
                  CASE DEFAULT
                     v_rspace%array(i, j, k) = dz*dz*dvol
                  END SELECT
               END DO
            END DO
         END DO
         ! O^v_λµ = Σ_r ϕ_λ(r) [v(r) ΔV] ϕ_µ(r)
         CALL dbcsr_set(matrix_v, 0.0_dp)
         CALL integrate_v_rspace(v_rspace=v_rspace, hmat=mat_v, qs_env=qs_env, calculate_forces=.FALSE.)
         IF (i_v == 1) THEN
            ! self-check: max |O^(v=1) − S|
            CALL copy_dbcsr_to_fm(matrix_v, fm_v)
            CALL cp_fm_scale_and_add(1.0_dp, fm_v, -1.0_dp, bs_env%fm_s_Gamma)
            CALL cp_fm_maxabsval(fm_v, max_dev)
            CALL cp_fm_maxabsval(bs_env%fm_s_Gamma, max_s)
         ELSE
            CALL copy_dbcsr_to_fm(matrix_v, qc%fm_O_ao(i_v))
         END IF
      END DO
      CALL auxbas_pw_pool%give_back_pw(v_rspace)
      CALL dbcsr_release(matrix_v)

      ! plausibility: mean |z − z_s| and (z − z_s)² of the electrons, Tr(O^k D)/Tr(S D)
      n_occ = bs_env%n_occ(1)
      CALL cp_fm_create(fm_D, bs_env%fm_s_Gamma%matrix_struct)
      CALL parallel_gemm('N', 'T', n_ao, n_ao, n_occ, 1.0_dp, bs_env%fm_mo_coeff_Gamma(1), &
                         bs_env%fm_mo_coeff_Gamma(1), 0.0_dp, fm_D)
      CALL cp_fm_trace(qc%fm_O_ao(1), fm_D, tr_s)
      CALL cp_fm_trace(qc%fm_O_ao(2), fm_D, tr_m)
      CALL cp_fm_trace(qc%fm_O_ao(3), fm_D, tr_q)
      ! Mulliken populations q_nA = Σ_{µ∈A} (S C)_µn C_µn of the levels around the gap: the scheme
      ! assigns pair charges Mulliken-like, q^{nm}_A = Σ_{µ∈A} (S C_n)_µ C_µm
      CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, bs_env%fm_s_Gamma, &
                         bs_env%fm_mo_coeff_Gamma(1), 0.0_dp, fm_D)
      BLOCK
         INTEGER                                         :: i_atom, i_col, i_n, i_row, n_atom_ao, &
                                                            ncol_loc, nrow_loc
         INTEGER, ALLOCATABLE, DIMENSION(:)              :: atom_of_ao
         INTEGER, DIMENSION(:), POINTER                  :: col_ind, row_ind
         REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: q_pop

         n_atom_ao = SIZE(bs_env%i_ao_start_from_atom)
         ALLOCATE (atom_of_ao(n_ao), q_pop(n_atom_ao, n_ao))
         DO i_atom = 1, n_atom_ao
            atom_of_ao(bs_env%i_ao_start_from_atom(i_atom):bs_env%i_ao_end_from_atom(i_atom)) = i_atom
         END DO
         q_pop(:, :) = 0.0_dp
         CALL cp_fm_get_info(fm_D, nrow_local=nrow_loc, ncol_local=ncol_loc, row_indices=row_ind, &
                             col_indices=col_ind)
         DO i_col = 1, ncol_loc
            DO i_row = 1, nrow_loc
               q_pop(atom_of_ao(row_ind(i_row)), col_ind(i_col)) = q_pop(atom_of_ao(row_ind(i_row)), &
                  col_ind(i_col)) + fm_D%local_data(i_row, i_col)*bs_env%fm_mo_coeff_Gamma(1)%local_data(i_row, i_col)
            END DO
         END DO
         CALL bs_env%para_env%sum(q_pop)
         IF (bs_env%unit_nr > 0) THEN
            DO i_n = MAX(1, n_occ - 11), MIN(n_ao, n_occ + 12)
               WRITE (bs_env%unit_nr, '(T2,A,I5,A,F10.4,A,2F10.4,A,F10.4)') 'GC_TEST_AO Mulliken: n =', i_n, &
                  '  e =', bs_env%eigenval_scf_Gamma(i_n, 1)*27.211386_dp, ' eV,  min/max q_A =', &
                  MINVAL(q_pop(:, i_n)), MAXVAL(q_pop(:, i_n)), ',  sum =', SUM(q_pop(:, i_n))
            END DO
         END IF
         DEALLOCATE (atom_of_ao, q_pop)
      END BLOCK
      ! size of the full-space propagator Σ_m C_µm C_νm (= S⁻¹ without canonical orthogonalization)
      BLOCK
         REAL(KIND=dp)                                   :: max_p, tr_p

         CALL parallel_gemm('N', 'T', n_ao, n_ao, MIN(n_ao, bs_env%n_mo_retained), 1.0_dp, &
                            bs_env%fm_mo_coeff_Gamma(1), bs_env%fm_mo_coeff_Gamma(1), 0.0_dp, fm_D)
         CALL cp_fm_maxabsval(fm_D, max_p)
         CALL cp_fm_trace(qc%fm_O_ao(1), fm_D, tr_p)
         IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,ES12.4,A,F10.3,A,2I6)') &
            'GC_TEST_AO check: max|Σ_m C_µm C_νm| =', max_p, ',  Tr(S Σ_m C_m C_mᵀ) =', tr_p, &
            ',  n_mo_retained, n_ao =', bs_env%n_mo_retained, n_ao
      END BLOCK
      CALL cp_fm_release(fm_D)
      CALL cp_fm_release(fm_v)

      qc%ao_head = .TRUE.

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,ES12.4,A,ES12.4)') 'GC_TEST_AO check: max|O^(v=1) - S| =', &
            max_dev, ',  max|S| =', max_s
         WRITE (bs_env%unit_nr, '(T2,A,F12.6,A,F12.6,A,F12.4)') &
            'GC_TEST_AO check: Tr(O^2 D)/Tr(S D) =', tr_m/tr_s, ' bohr,  Tr(O^3 D)/Tr(S D) =', &
            tr_q/tr_s, ' bohr^2,  Tr(S D) =', tr_s
         WRITE (bs_env%unit_nr, '(T2,A,I3,A,F10.4,A,F10.4,A,F8.1,A)') &
            'GC_TEST_AO: AO moment matrices on the grid, normal', i_normal, ', z_s =', z_sheet, &
            ' bohr, l_z =', l_z, ' bohr, time', m_walltime() - start_time, ' s'
      END IF

      CALL timestop(handle)

   END SUBROUTINE q0_corr_ao_moment_matrices

! **************************************************************************************************
!> \brief TEMPORARY DIAGNOSTIC (GC_TEST_AO): slab head of the Γ-point correction applied to one
!>        Σ^c(±i|τ_i|) in the AO basis. The charge and out-of-plane moments of the pair densities are
!>        the exact AO integrals O^k of q0_corr_ao_moment_matrices (O^k symmetric), and
!>        K_i = qc%K_aa_ao(:, :, i) is the atom-pair kernel of q0_corr_add_folded_to_W
!>        (ΔW = E_a K_i E_aᵀ in the RI scheme). The kernel is attached to the OUTER AO indices λ, σ
!>        (default), where Y^{kl} = O^k G^x O^l is bounded (the pair density of ϕ_λ with an orbital
!>        sits at the atom A(λ)):
!>
!>          ΔS^x_λσ(i) = Σ_{k,l} K_i[(A(λ),k),(A(σ),l)] [O^k G^x(i|τ_i|) O^l]_λσ .            (1)
!>
!>        GC_TEST_AO=INNER (qc%ao_head_inner) keeps the old variant with K_i on the indices µ, ν
!>        contracted with G, ΔS^x_λσ = Σ_{k,l} [O^k (G^x ∘ K_i^{kl}) O^l]_λσ,
!>        [G^x ∘ K_i^{kl}]_µν = G^x_µν K_i[(A(µ),k),(A(ν),l)].
!>        ΔS is symmetrized, ΔS ← ½ (ΔS + ΔSᵀ), and fm_Sigma += sgn ΔS: Σ^c_neg −= ΔS^occ (sgn = −1),
!>        Σ^c_pos += ΔS^vir (sgn = +1), as S^occ/vir in compute_Sigma_c. K_i is non-zero only for
!>        (k,l) = (1,1), (1,2), (2,1), (2,2), (1,3), (3,1).
!> \param bs_env band-structure environment (qc%fm_O_ao, qc%K_aa_ao, AO ranges of the atoms)
!> \param i_t output i of the correction (time point τ_i)
!> \param fm_G G^occ or G^vir at i|τ_i| (layout of fm_s_Gamma)
!> \param sgn −1 for G^occ (negative time), +1 for G^vir (positive time)
!> \param fm_Sigma Σ^c(∓i|τ_i|) in the layout of fm_s_Gamma, updated in place
! **************************************************************************************************
   SUBROUTINE q0_corr_ao_head_sigma(bs_env, i_t, fm_G, sgn, fm_Sigma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_t
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_G
      REAL(KIND=dp), INTENT(IN)                          :: sgn
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_Sigma

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_ao_head_sigma'
      ! (k, l) blocks of K_i that head_element of q0_corr_add_folded_to_W fills
      INTEGER, DIMENSION(2, 6), PARAMETER :: kl_nonzero = RESHAPE([1, 1, 1, 2, 1, 3, 2, 1, 2, 2, 3, 1], [2, 6])

      INTEGER                                            :: handle, i_atom, i_col, i_kl, i_row, I_glob, &
                                                            J_glob, k, l, n_ao, ncol_local, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_ao
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      TYPE(cp_fm_type)                                   :: fm_dS, fm_GK, fm_X
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)

      qc => bs_env%q0_corr
      CPASSERT(ALLOCATED(qc%K_aa_ao))
      CPASSERT(ALLOCATED(qc%fm_O_ao))
      CPASSERT(i_t <= SIZE(qc%K_aa_ao, 3))
      n_ao = bs_env%n_ao

      ! atom A(µ) of every AO
      ALLOCATE (atom_of_ao(n_ao))
      DO i_atom = 1, SIZE(bs_env%i_ao_start_from_atom)
         atom_of_ao(bs_env%i_ao_start_from_atom(i_atom):bs_env%i_ao_end_from_atom(i_atom)) = i_atom
      END DO
      CPASSERT(3*MAXVAL(atom_of_ao) == SIZE(qc%K_aa_ao, 1))

      CALL cp_fm_get_info(fm_G, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      CALL cp_fm_create(fm_GK, fm_G%matrix_struct)
      CALL cp_fm_create(fm_X, fm_G%matrix_struct)
      CALL cp_fm_create(fm_dS, fm_G%matrix_struct, set_zero=.TRUE.)

      IF (qc%ao_head_inner) THEN
         ! TEMPORARY DIAGNOSTIC (GC_TEST_AO=INNER): ΔS = Σ_k O^k X_k, X_k = Σ_l (G ∘ K^{kl}) O^l
         DO k = 1, 3
            CALL cp_fm_set_all(fm_X, 0.0_dp)
            DO i_kl = 1, SIZE(kl_nonzero, 2)
               IF (kl_nonzero(1, i_kl) /= k) CYCLE
               l = kl_nonzero(2, i_kl)
               ! [G ∘ K^{kl}]_µν = G_µν K_i[(A(µ),k),(A(ν),l)], index (A,k) = 3(A−1) + k
               DO i_col = 1, ncol_local
                  J_glob = 3*(atom_of_ao(col_indices(i_col)) - 1) + l
                  DO i_row = 1, nrow_local
                     I_glob = 3*(atom_of_ao(row_indices(i_row)) - 1) + k
                     fm_GK%local_data(i_row, i_col) = fm_G%local_data(i_row, i_col)*qc%K_aa_ao(I_glob, J_glob, i_t)
                  END DO
               END DO
               CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, fm_GK, qc%fm_O_ao(l), 1.0_dp, fm_X)
            END DO
            ! ΔS += O^k X_k
            CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, qc%fm_O_ao(k), fm_X, 1.0_dp, fm_dS)
         END DO
      ELSE
         ! (1): ΔS_λσ = Σ_{k,l} K_i[(A(λ),k),(A(σ),l)] Y^{kl}_λσ, Y^{kl} = (O^k G) O^l
         DO k = 1, 3
            ! fm_GK = O^k G
            CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, qc%fm_O_ao(k), fm_G, 0.0_dp, fm_GK)
            DO i_kl = 1, SIZE(kl_nonzero, 2)
               IF (kl_nonzero(1, i_kl) /= k) CYCLE
               l = kl_nonzero(2, i_kl)
               ! fm_X = Y^{kl} = O^k G O^l
               CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, fm_GK, qc%fm_O_ao(l), 0.0_dp, fm_X)
               ! ΔS_λσ += K_i[(A(λ),k),(A(σ),l)] Y^{kl}_λσ, index (A,k) = 3(A−1) + k
               DO i_col = 1, ncol_local
                  J_glob = 3*(atom_of_ao(col_indices(i_col)) - 1) + l
                  DO i_row = 1, nrow_local
                     I_glob = 3*(atom_of_ao(row_indices(i_row)) - 1) + k
                     fm_dS%local_data(i_row, i_col) = fm_dS%local_data(i_row, i_col) + &
                                                      qc%K_aa_ao(I_glob, J_glob, i_t)*fm_X%local_data(i_row, i_col)
                  END DO
               END DO
            END DO
         END DO
      END IF

      ! fm_Sigma += sgn ½ (ΔS + ΔSᵀ)
      CALL cp_fm_transpose(fm_dS, fm_GK)
      CALL cp_fm_scale_and_add(1.0_dp, fm_Sigma, 0.5_dp*sgn, fm_dS)
      CALL cp_fm_scale_and_add(1.0_dp, fm_Sigma, 0.5_dp*sgn, fm_GK)

      CALL cp_fm_release(fm_GK)
      CALL cp_fm_release(fm_X)
      CALL cp_fm_release(fm_dS)
      DEALLOCATE (atom_of_ao)

      CALL timestop(handle)

   END SUBROUTINE q0_corr_ao_head_sigma
END MODULE gw_gamma_q0_corr
