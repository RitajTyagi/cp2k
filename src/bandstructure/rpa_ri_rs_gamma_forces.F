!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Forces of the RPA total energy E = E^DFT − E^xc + E^EXX + E_c^RPA of RI_RS_RPA without
!>        k-points (molecules and cells periodic in one, two or three directions at the Γ-point)
!>        and its stress (3D cells). add_rpa_ri_rs_gamma_forces adds the forces and the virial of
!>        E^EXX + E_c^RPA − E^xc to qs_env; qs_forces adds those of E^DFT.
!>
!>        E_c^RPA and E^EXX depend on the atoms through the AO values ϕ_µ(r_l) on the RI-RS grid,
!>        the fit coefficients Z_lP, the RI metric M (through M⁺), the Coulomb matrix V and the
!>        SCF orbitals C_µn and energies ε_n. The derivatives with respect to the first four are
!>        computed at fixed orbitals; the orbitals enter through the unrelaxed density matrices
!>        Θ_pq (change with the Kohn-Sham matrix) and Θ̃_pq (change with the overlap matrix) and
!>        the Z-vector equation of kpoint_z_vector_solver at the single k-point Γ.
! **************************************************************************************************
MODULE rpa_ri_rs_gamma_forces
   USE auto_ri_integrals,               ONLY: optimized_M_regularization
   USE cp_cfm_types,                    ONLY: cp_cfm_to_fm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_copy, dbcsr_create, dbcsr_distribution_type, dbcsr_filter, dbcsr_p_type, &
        dbcsr_release, dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale_and_add,&
                                              cp_fm_transpose,&
                                              cp_fm_triangular_multiply
   USE cp_fm_types,                     ONLY: cp_fm_copy_general,&
                                              cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE gw_gamma_q0_corr,                ONLY: q0_corr_coulomb_at_zero_forces,&
                                              q0_corr_fm_times_rep
   USE gw_ri_rs_chi_sigma_kernels,      ONLY: build_G_ao
   USE gw_utils_fm,                     ONLY: fm_regularized_metric_inverse
   USE input_constants,                 ONLY: do_potential_coulomb
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: kpoint_env_type,&
                                              kpoint_release,&
                                              kpoint_type
   USE kpoint_z_vector_solver,          ONLY: forces_from_relaxed_density_matrix_kp,&
                                              kpoints_with_all_scf_orbitals,&
                                              orbital_basis_matrices_create,&
                                              orbital_basis_matrices_release,&
                                              relaxed_density_matrix_kp_from_z_vector
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE physcon,                         ONLY: evolt
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE post_scf_bandstructure_utils,    ONLY: G_occ_vir_column_factors
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kpp1_env_types,               ONLY: kpp1_release,&
                                              qs_kpp1_env_type
   USE qs_matrix_w,                     ONLY: compute_matrix_w
   USE ri_rs_api,                       ONLY: &
        create_ao_matrix_in_phi_layout, exchange_energy_derivatives_gamma, &
        exchange_interaction_forces_gamma, exchange_interaction_in_ri_basis, &
        exchange_matrix_gamma, forces_from_ao_values_on_grid, &
        forces_stress_from_fit_coefficients_gamma, madelung_scale_strain_derivative, &
        metric_and_interaction_adjoints, ri_2c_matrix_gamma
   USE ri_rs_gamma_dbcsr_matrices,      ONLY: choose_grid_block_batches,&
                                              contract_grid_block_batches,&
                                              create_square_dbcsr_distribution,&
                                              release_dbcsr_distribution_and_matrices
   USE ri_rs_gamma_forces_stress,       ONLY: ri_matrix_to_reference_basis
   USE ri_rs_types,                     ONLY: grid_panel_cache_release,&
                                              grid_panel_cache_type
   USE rpa_ri_rs_kp_forces_stress,      ONLY: add_forces_and_stress_to_qs_env,&
                                              minus_xc_energy_forces_and_ao_operator
   USE virial_types,                    ONLY: virial_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rpa_ri_rs_gamma_forces'

   ! |d| below which sinh(d)/d is evaluated as 1 + d²/6
   REAL(KIND=dp), PARAMETER, PRIVATE                  :: eps_sinhc = 1.0E-4_dp
   ! band gap (eV) below which the orbital response (Θ, Z-vector equation) is warned about
   REAL(KIND=dp), PARAMETER, PRIVATE                  :: small_gap_eV = 0.1_dp

   PUBLIC :: rpa_gamma_derivatives_type, rpa_gamma_derivatives_init, &
             rpa_gamma_derivatives_add_frequency, rpa_gamma_derivatives_release, &
             add_rpa_ri_rs_gamma_forces

! **************************************************************************************************
!> \brief Derivatives of E_c^RPA, accumulated over the frequencies ω_j by
!>        rpa_gamma_derivatives_add_frequency:
!>
!>          A_tau(t) = 𝒜(τ_t) = ∂E_c/∂χ(τ_t)
!>          gamma_K  = Γ_K = ∂E_c/∂K,   K = A Aᵀ = M⁺ V M⁺
!>          G_M      = ∂E_c/∂M,   G_Minv = ∂E_c/∂M⁺   (charge neutralisation of a 3D cell only;
!>                                                    not symmetrized)
! **************************************************************************************************
   TYPE rpa_gamma_derivatives_type
      LOGICAL                                            :: periodic = .FALSE.
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: A_tau
      TYPE(cp_fm_type)                                   :: gamma_K = cp_fm_type(), &
                                                            K = cp_fm_type(), &
                                                            G_M = cp_fm_type(), &
                                                            G_Minv = cp_fm_type()
      ! ĉ = c/|c|, replicated (n_RI, 1)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: c_hat
   END TYPE rpa_gamma_derivatives_type

CONTAINS

! **************************************************************************************************
!> \brief Allocates the accumulators of rpa_gamma_derivatives_type and computes K = A Aᵀ.
!> \param bs_env band-structure environment (RI layout, number of time points)
!> \param fm_A A = M⁺ Bᵀ of E_c^RPA
!> \param derivs the derivatives, zero on return
!> \param c_hat ĉ (3D cell, charge neutralisation of χ), replicated (n_RI, 1)
! **************************************************************************************************
   SUBROUTINE rpa_gamma_derivatives_init(bs_env, fm_A, derivs, c_hat)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_A
      TYPE(rpa_gamma_derivatives_type), INTENT(INOUT)    :: derivs
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: c_hat

      INTEGER                                            :: i_t, n_RI

      n_RI = bs_env%n_RI
      ALLOCATE (derivs%A_tau(bs_env%num_time_freq_points))
      DO i_t = 1, bs_env%num_time_freq_points
         CALL cp_fm_create(derivs%A_tau(i_t), bs_env%fm_struct_RI_RI)
         CALL cp_fm_set_all(derivs%A_tau(i_t), 0.0_dp)
      END DO
      CALL cp_fm_create(derivs%gamma_K, bs_env%fm_struct_RI_RI)
      CALL cp_fm_set_all(derivs%gamma_K, 0.0_dp)
      ! K = A Aᵀ
      CALL cp_fm_create(derivs%K, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, 1.0_dp, fm_A, fm_A, 0.0_dp, derivs%K)
      derivs%periodic = PRESENT(c_hat)
      IF (derivs%periodic) THEN
         ALLOCATE (derivs%c_hat, SOURCE=c_hat)
         CALL cp_fm_create(derivs%G_M, bs_env%fm_struct_RI_RI)
         CALL cp_fm_set_all(derivs%G_M, 0.0_dp)
         CALL cp_fm_create(derivs%G_Minv, bs_env%fm_struct_RI_RI)
         CALL cp_fm_set_all(derivs%G_Minv, 0.0_dp)
      END IF

   END SUBROUTINE rpa_gamma_derivatives_init

! **************************************************************************************************
!> \brief Releases rpa_gamma_derivatives_type.
!> \param derivs the derivatives
! **************************************************************************************************
   SUBROUTINE rpa_gamma_derivatives_release(derivs)
      TYPE(rpa_gamma_derivatives_type), INTENT(INOUT)    :: derivs

      IF (ALLOCATED(derivs%A_tau)) CALL cp_fm_release(derivs%A_tau)
      CALL cp_fm_release(derivs%gamma_K)
      CALL cp_fm_release(derivs%K)
      CALL cp_fm_release(derivs%G_M)
      CALL cp_fm_release(derivs%G_Minv)
      IF (ALLOCATED(derivs%c_hat)) DEALLOCATE (derivs%c_hat)

   END SUBROUTINE rpa_gamma_derivatives_release

! **************************************************************************************************
!> \brief Adds the derivatives of the term of frequency ω_j of E_c^RPA,
!>
!>          e_j = c_j Tr[ln ε − ε + 1],   ε = 1 + Aᵀ χ' A = Uᵀ U,   c_j = w_j/(8π),
!>
!>        to the accumulators. With Z = A U⁻¹ (so that A ε⁻¹ Aᵀ = Z Zᵀ):
!>
!>          𝒜'_j = ∂e_j/∂χ' = c_j (Z Zᵀ − K),   Γ_K += −c_j (χ' Z)(χ' Z)ᵀ.
!>
!>        3D cell, χ' = χ + L0 e eᵀ − e Xᵀ − X eᵀ (e = M ĉ, v0 = M⁺ ĉ, X0 = χ v0, L0 = v0ᵀ X0,
!>        X = M M⁺ X0), with a = 𝒜' e, β = eᵀ a, y = M⁺ M a:
!>
!>          𝒜_j  = 𝒜'_j + β v0 v0ᵀ − v0 yᵀ − y v0ᵀ
!>          G_M  += 2 L0 a ĉᵀ − 2 (𝒜' X) ĉᵀ − 2 a (M⁺ X0)ᵀ
!>          G_M⁺ += 2 β X0 ĉᵀ − 2 (M a) X0ᵀ − 2 (χ y) ĉᵀ,
!>          χ y  = χ' y − L0 e (eᵀ y) + e (Xᵀ y) + X (eᵀ y).
!>
!>        Molecule: 𝒜_j = 𝒜'_j. Then 𝒜(τ_t) += T_jt 𝒜_j, χ(ω_j) = Σ_t T_jt χ(τ_t).
!> \param bs_env band-structure environment (time-frequency grid, M⁺)
!> \param derivs the accumulators
!> \param j_w frequency index j
!> \param fm_chi χ'(iω_j)
!> \param fm_A A
!> \param fm_U Cholesky factor U of ε (upper triangle)
!> \param fm_M bare metric M (3D cell)
!> \param e e (3D cell)
!> \param v0 v0 (3D cell)
!> \param X0 X0 = χ v0 (3D cell)
!> \param Minv_X0 M⁺ X0 (3D cell)
!> \param X X = M M⁺ X0 (3D cell)
!> \param L0 L0 (3D cell)
! **************************************************************************************************
   SUBROUTINE rpa_gamma_derivatives_add_frequency(bs_env, derivs, j_w, fm_chi, fm_A, fm_U, fm_M, &
                                                  e, v0, X0, Minv_X0, X, L0)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(rpa_gamma_derivatives_type), INTENT(INOUT)    :: derivs
      INTEGER, INTENT(IN)                                :: j_w
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_chi, fm_A, fm_U
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: fm_M
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: e, v0, X0, Minv_X0, X
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: L0

      CHARACTER(LEN=*), PARAMETER :: routineN = 'rpa_gamma_derivatives_add_frequency'

      INTEGER                                            :: handle, i_t, n_RI
      REAL(KIND=dp)                                      :: beta, c_j
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: a, A_X, chi_y, Ma, y
      TYPE(cp_fm_type)                                   :: fm_adj, fm_chi_Z, fm_Z

      CALL timeset(routineN, handle)

      n_RI = bs_env%n_RI
      c_j = bs_env%time_frequency_grid%frequency_weights(j_w)/(8.0_dp*pi)

      ! Z = A U⁻¹
      CALL cp_fm_create(fm_Z, bs_env%fm_struct_RI_RI)
      CALL cp_fm_to_fm(fm_A, fm_Z)
      CALL cp_fm_triangular_multiply(fm_U, fm_Z, side='R', invert_tr=.TRUE.)

      ! 𝒜' = c_j (Z Zᵀ − K)
      CALL cp_fm_create(fm_adj, bs_env%fm_struct_RI_RI)
      CALL cp_fm_to_fm(derivs%K, fm_adj)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, c_j, fm_Z, fm_Z, -c_j, fm_adj)

      ! Γ_K −= c_j (χ' Z)(χ' Z)ᵀ
      CALL cp_fm_create(fm_chi_Z, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_chi, fm_Z, 0.0_dp, fm_chi_Z)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, -c_j, fm_chi_Z, fm_chi_Z, 1.0_dp, derivs%gamma_K)
      CALL cp_fm_release(fm_chi_Z)
      CALL cp_fm_release(fm_Z)

      IF (derivs%periodic) THEN
         CPASSERT(PRESENT(fm_M) .AND. PRESENT(e) .AND. PRESENT(v0))
         CPASSERT(PRESENT(X0) .AND. PRESENT(Minv_X0))
         CPASSERT(PRESENT(X) .AND. PRESENT(L0))
         ALLOCATE (a(n_RI, 1), A_X(n_RI, 1), Ma(n_RI, 1), y(n_RI, 1), chi_y(n_RI, 1))
         ! a = 𝒜' e, β = eᵀ a, 𝒜' X, M a, y = M⁺ M a
         CALL q0_corr_fm_times_rep('N', fm_adj, e, a)
         beta = SUM(e(:, 1)*a(:, 1))
         CALL q0_corr_fm_times_rep('N', fm_adj, X, A_X)
         CALL q0_corr_fm_times_rep('N', fm_M, a, Ma)
         CALL q0_corr_fm_times_rep('N', bs_env%fm_Minv_Gamma, Ma, y)
         ! χ y = χ' y − L0 e (eᵀ y) + e (Xᵀ y) + X (eᵀ y)
         CALL q0_corr_fm_times_rep('N', fm_chi, y, chi_y)
         chi_y(:, 1) = chi_y(:, 1) - L0*e(:, 1)*SUM(e(:, 1)*y(:, 1)) + e(:, 1)*SUM(X(:, 1)*y(:, 1)) + &
                       X(:, 1)*SUM(e(:, 1)*y(:, 1))
         ! G_M += 2 L0 a ĉᵀ − 2 (𝒜' X) ĉᵀ − 2 a (M⁺ X0)ᵀ
         CALL fm_add_outer_product(derivs%G_M, 2.0_dp*L0, a, derivs%c_hat)
         CALL fm_add_outer_product(derivs%G_M, -2.0_dp, A_X, derivs%c_hat)
         CALL fm_add_outer_product(derivs%G_M, -2.0_dp, a, Minv_X0)
         ! G_M⁺ += 2 β X0 ĉᵀ − 2 (M a) X0ᵀ − 2 (χ y) ĉᵀ
         CALL fm_add_outer_product(derivs%G_Minv, 2.0_dp*beta, X0, derivs%c_hat)
         CALL fm_add_outer_product(derivs%G_Minv, -2.0_dp, Ma, X0)
         CALL fm_add_outer_product(derivs%G_Minv, -2.0_dp, chi_y, derivs%c_hat)
         ! 𝒜 = 𝒜' + β v0 v0ᵀ − v0 yᵀ − y v0ᵀ
         CALL fm_add_outer_product(fm_adj, beta, v0, v0)
         CALL fm_add_outer_product(fm_adj, -1.0_dp, v0, y)
         CALL fm_add_outer_product(fm_adj, -1.0_dp, y, v0)
         DEALLOCATE (a, A_X, Ma, y, chi_y)
      END IF

      ! 𝒜(τ_t) += T_jt 𝒜_j
      DO i_t = 1, bs_env%num_time_freq_points
         CALL cp_fm_scale_and_add(1.0_dp, derivs%A_tau(i_t), &
                                  bs_env%time_frequency_grid%cosine_time_to_frequency(j_w, i_t), fm_adj)
      END DO
      CALL cp_fm_release(fm_adj)

      CALL timestop(handle)

   END SUBROUTINE rpa_gamma_derivatives_add_frequency

! **************************************************************************************************
!> \brief fm += α x yᵀ with replicated vectors x, y (n, 1)
!> \param fm the matrix
!> \param alpha α
!> \param x x
!> \param y y
! **************************************************************************************************
   SUBROUTINE fm_add_outer_product(fm, alpha, x, y)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: x, y

      INTEGER                                            :: i_col, i_row, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices

      CALL cp_fm_get_info(fm, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         DO i_row = 1, nrow_local
            fm%local_data(i_row, i_col) = fm%local_data(i_row, i_col) + &
                                          alpha*x(row_indices(i_row), 1)*y(col_indices(i_col), 1)
         END DO
      END DO

   END SUBROUTINE fm_add_outer_product

! **************************************************************************************************
!> \brief fm ← ½ (fm + fmᵀ)
!> \param fm the matrix
! **************************************************************************************************
   SUBROUTINE fm_symmetrize(fm)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm

      TYPE(cp_fm_type)                                   :: work

      CALL cp_fm_create(work, fm%matrix_struct)
      CALL cp_fm_transpose(fm, work)
      CALL cp_fm_scale_and_add(0.5_dp, fm, 0.5_dp, work)
      CALL cp_fm_release(work)

   END SUBROUTINE fm_symmetrize

! **************************************************************************************************
!> \brief Adds the derivative with respect to M of E(M⁺), from G = ∂E/∂M⁺ (symmetric), for the
!>        smooth regularized inverse M⁺ = U diag(f(λ)) Uᵀ, f(λ) = λ/(λ² + µ²), µ = ε Tr M/n:
!>
!>          Γ^M += U [ (Uᵀ G U) ∘ F + 1 (ε/n) Σ_k (Uᵀ G U)_kk ∂f(λ_k)/∂µ ] Uᵀ,
!>          F_ij = (µ² − λ_i λ_j)/[(λ_i² + µ²)(λ_j² + µ²)],   ∂f/∂µ = −2µλ/(λ² + µ²)²
!> \param G G
!> \param eigenvectors U
!> \param eigenvalues λ
!> \param relative_eps ε
!> \param gamma_M Γ^M, the term is added
! **************************************************************************************************
   SUBROUTINE add_metric_inverse_adjoint(G, eigenvectors, eigenvalues, relative_eps, gamma_M)
      TYPE(cp_fm_type), INTENT(IN)                       :: G, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenvalues
      REAL(KIND=dp), INTENT(IN)                          :: relative_eps
      TYPE(cp_fm_type), INTENT(IN)                       :: gamma_M

      INTEGER                                            :: i, i_col, i_row, j, n, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: mu, mu_term
      TYPE(cp_fm_type)                                   :: work_1, work_2

      CALL cp_fm_get_info(G, nrow_global=n)
      CALL cp_fm_create(work_1, G%matrix_struct)
      CALL cp_fm_create(work_2, G%matrix_struct)
      mu = relative_eps*SUM(eigenvalues)/REAL(n, dp)

      ! G̃ = Uᵀ G U
      CALL parallel_gemm("T", "N", n, n, n, 1.0_dp, eigenvectors, G, 0.0_dp, work_1)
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

      ! Γ^M += U G̃' Uᵀ
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, eigenvectors, work_2, 0.0_dp, work_1)
      CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, work_1, eigenvectors, 1.0_dp, gamma_M)

      CALL cp_fm_release(work_1)
      CALL cp_fm_release(work_2)

   END SUBROUTINE add_metric_inverse_adjoint

! **************************************************************************************************
!> \brief Adds the forces of E^EXX + E_c^RPA − E^xc[n] of RI_RS_RPA without k-points (molecule,
!>        1D, 2D or 3D cell at the Γ-point) to qs_env, and with an analytic stress (3D cell)
!>        −dE/dε to the virial:
!>
!>          dE/dR_A = Σ_lµ Ξ_lµ dϕ_µ(r_l) + Σ_lP R_lP dZ_lP + Tr[Γ^V dV] + Tr[Γ^M dM]
!>                    + s Σ_pq [P_pq ⟨ψ_q|∂H|ψ_p⟩ − W_pq ⟨ψ_q|∂S|ψ_p⟩] + d(−E^xc)/dR_A|_P
!>
!>        with the relaxed density matrices P, W of the Z-vector equation (kpoint_z_vector_solver
!>        at Γ) from the unrelaxed Θ, Θ̃ (compute_theta_gamma). The strain derivative takes the
!>        same terms with every lattice-sum image at its separation (pv_virial convention), plus
!>        the cell-only G = 0 term of E^EXX.
!> \param qs_env Quickstep environment of the converged SCF; its forces and virial are updated
!> \param bs_env band-structure environment of RI_RS_RPA (grid, Z_lP, ϕ_µ(r_l), M⁺, MOs, χ grid)
!> \param derivs derivatives of E_c^RPA of rpa_correlation_energy_gamma
! **************************************************************************************************
   SUBROUTINE add_rpa_ri_rs_gamma_forces(qs_env, bs_env, derivs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(rpa_gamma_derivatives_type), INTENT(INOUT)    :: derivs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_rpa_ri_rs_gamma_forces'

      INTEGER                                            :: handle, ispin, n_ao, n_spin, natom
      LOGICAL                                            :: low_dim, use_virial, z_vector_converged
      REAL(KIND=dp)                                      :: eps_metric, t1
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: metric_eigenvalues
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dE_dR, virial
      TYPE(coulomb_operator_type)                        :: coulomb
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: energy_weighted, relaxed, unrelaxed, &
                                                            unrelaxed_energy_weighted
      TYPE(cp_fm_type)                                   :: fm_Phi, fm_V_x, gamma_M, gamma_V, &
                                                            metric_eigenvectors
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_one_body, fm_theta, fm_theta_e
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_M
      TYPE(dbcsr_type)                                   :: mat_R, mat_xi, matrix_Phi
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_kpp1_env_type)                             :: kernel_env
      TYPE(virial_type), POINTER                         :: cp2k_virial

      CALL timeset(routineN, handle)

      t1 = m_walltime()
      n_ao = bs_env%n_ao
      n_spin = bs_env%n_spin
      CALL get_qs_env(qs_env, natom=natom, para_env=para_env, virial=cp2k_virial)
      ALLOCATE (dE_dR(3, natom))
      dE_dR(:, :) = 0.0_dp
      ! virial = −dE/dε (CP2K convention of pv_virial), allocated only with an analytic stress:
      ! the routines below take it as an optional argument
      use_virial = cp2k_virial%pv_availability .AND. (.NOT. cp2k_virial%pv_numer)
      IF (use_virial) ALLOCATE (virial(3, 3), SOURCE=0.0_dp)
      IF (bs_env%n_mo_retained < n_ao) THEN
         CALL cp_abort(__LOCATION__, &
                       "RI_RS_RPA forces without k-points need all n_AO orbitals: "// &
                       "the canonical orthogonalization of the Kohn-Sham matrix removed orbitals")
      END IF
      DO ispin = 1, n_spin
         IF (bs_env%eigenval_scf_Gamma(bs_env%n_occ(ispin) + 1, ispin) - &
             bs_env%eigenval_scf_Gamma(bs_env%n_occ(ispin), ispin) < small_gap_eV/evolt) THEN
            CALL cp_warn(__LOCATION__, &
                         "RI_RS_RPA forces: the band gap is below 0.1 eV, the "// &
                         "orbital response of the forces may be inaccurate")
         END IF
      END DO

      ! 1. −E^xc[n] at the fixed SCF density matrix: forces (added to qs_env) and the one-body
      !    operator O^σ = −⟨ψ_p|v^xc_σ|ψ_q⟩ of Θ
      ALLOCATE (fm_one_body(n_spin), fm_theta(n_spin), fm_theta_e(n_spin))
      DO ispin = 1, n_spin
         CALL cp_fm_create(fm_one_body(ispin), bs_env%fm_s_Gamma%matrix_struct)
         CALL cp_fm_create(fm_theta(ispin), bs_env%fm_s_Gamma%matrix_struct)
         CALL cp_fm_create(fm_theta_e(ispin), bs_env%fm_s_Gamma%matrix_struct)
         CALL cp_fm_set_all(fm_theta(ispin), 0.0_dp)
         CALL cp_fm_set_all(fm_theta_e(ispin), 0.0_dp)
      END DO
      CALL minus_xc_operator_in_mo_basis(qs_env, bs_env, fm_one_body)

      ! 2. E^EXX: Ξ_x, R_x, Φ̃_x on the grid and the exchange matrices K^σ (added to O^σ)
      CALL exchange_derivatives(qs_env, bs_env, coulomb, fm_one_body, fm_V_x, mat_xi, mat_R, &
                                matrix_Phi)

      ! 3. E_c^RPA: Ξ_c, R_c on the grid (added to Ξ, R) and Θ, Θ̃ of χ
      CALL correlation_grid_derivatives(bs_env, derivs, mat_xi, mat_R, fm_theta, fm_theta_e)

      ! 4. Θ, Θ̃ of E^EXX − E^xc (one-body operator O^σ = K^σ − v^xc_σ in the MO basis)
      DO ispin = 1, n_spin
         CALL add_one_body_term(bs_env, ispin, fm_one_body(ispin), fm_theta(ispin), fm_theta_e(ispin))
      END DO
      CALL cp_fm_release(fm_one_body)

      ! 5. AO values and fit coefficients on the grid
      !
      !      dE/dR_A += Σ_lµ Ξ_lµ dϕ_µ(r_l)/dR_A + Σ_lP R_lP dZ_lP/dR_A
      !
      CALL forces_from_ao_values_on_grid(bs_env%ri_rs, mat_xi, dE_dR, virial)
      CALL dbcsr_release(mat_xi)
      CALL forces_stress_from_fit_coefficients_gamma(qs_env, bs_env%ri_rs, bs_env%auto_ri, mat_R, dE_dR, &
                                                     virial)
      CALL dbcsr_release(mat_R)

      ! 6. Interaction V and RI metric M. E^EXX depends on Ṽ_x = M⁺ V M⁺ and E_c^RPA on
      !    K = M⁺ V M⁺ with the same V (molecule: (P|1/r|Q); 3D: Ewald sum without G = 0), so
      !
      !      Φ = Φ̃_x + Γ_K,   Γ^V = M⁺ Φ M⁺,   Γ^M = DK[V M⁺ Φ + Φ M⁺ V] (+ periodic: DK[G_M⁺] + G_M)
      !
      !    1D, 2D: two interactions, V_x the truncated Coulomb operator of E^EXX and V_c = Π V(0) Π
      !    of E_c^RPA: Φ = Φ̃_x here, the terms of Γ_K in correlation_interaction_forces_low_dim
      low_dim = bs_env%do_periodic .AND. COUNT(bs_env%periodic /= 0) < 3
      CALL cp_fm_create(fm_Phi, bs_env%fm_struct_RI_RI)
      CALL copy_dbcsr_to_fm(matrix_Phi, fm_Phi)
      CALL dbcsr_release(matrix_Phi)
      IF (.NOT. low_dim) CALL cp_fm_scale_and_add(1.0_dp, fm_Phi, 1.0_dp, derivs%gamma_K)
      CALL fm_symmetrize(fm_Phi)
      IF (bs_env%auto_ri%enabled .AND. .NOT. bs_env%do_periodic) THEN
         ! molecular AUTO_RI basis: M X = M_AA X diag(λ), M⁺ = X diag(λ/(λ² + µ²)) Xᵀ
         CPASSERT(ALLOCATED(bs_env%auto_ri%M_pq_eigenvalues))
         CALL cp_fm_create(metric_eigenvectors, bs_env%fm_struct_RI_RI)
         CALL cp_fm_to_fm(bs_env%auto_ri%M_pq_eigenvectors, metric_eigenvectors)
         ALLOCATE (metric_eigenvalues, SOURCE=bs_env%auto_ri%M_pq_eigenvalues)
         eps_metric = optimized_M_regularization
      ELSE
         ! M = U diag(λ) Uᵀ of the metric inverted in compute_Minv_Gamma (ε = 0: plain inverse)
         eps_metric = MAX(bs_env%regularization_RI, 0.0_dp)
         CALL ri_2c_matrix_gamma(qs_env, fm_M, bs_env%fm_struct_RI_RI, bs_env%ri_metric, &
                                 bs_env%auto_ri)
         CALL fm_regularized_metric_inverse(fm_M(1, 1), eps_metric, eigenvectors=metric_eigenvectors, &
                                            eigenvalues=metric_eigenvalues)
         CALL cp_fm_release(fm_M)
      END IF
      CALL metric_and_interaction_adjoints(fm_Phi, metric_eigenvectors, metric_eigenvalues, eps_metric, &
                                           fm_V_x, gamma_V, gamma_M)
      CALL cp_fm_release(fm_Phi)
      CALL cp_fm_release(fm_V_x)
      IF (low_dim) THEN
         CALL correlation_interaction_forces_low_dim(qs_env, bs_env, derivs, metric_eigenvectors, &
                                                     metric_eigenvalues, eps_metric, gamma_M, dE_dR)
      END IF
      IF (derivs%periodic) THEN
         CALL fm_symmetrize(derivs%G_Minv)
         CALL add_metric_inverse_adjoint(derivs%G_Minv, metric_eigenvectors, metric_eigenvalues, &
                                         eps_metric, gamma_M)
         CALL fm_symmetrize(derivs%G_M)
         CALL cp_fm_scale_and_add(1.0_dp, gamma_M, 1.0_dp, derivs%G_M)
      END IF
      CALL cp_fm_release(metric_eigenvectors)
      DEALLOCATE (metric_eigenvalues)
      CALL exchange_interaction_forces_gamma(qs_env, gamma_V, gamma_M, coulomb, bs_env%ri_metric, &
                                             bs_env%auto_ri, dE_dR, virial)
      CALL cp_fm_release(gamma_V)
      CALL cp_fm_release(gamma_M)

      ! 7. dE/dR_A at fixed orbitals to the MP2 part of the forces, −dE/dε to pv_mp2 and
      !    pv_virial (complete on every rank, added by rank 0). 3D cell: the G = 0 term
      !    (s/2) m Σ_σ n_occ^σ of E^EXX (Tr[D^σ S D^σ S] = n_occ^σ) has no force at fixed cell; its
      !    strain derivative through m = ξ of the Ewald sum,
      !
      !      −dE/dε_αβ −= (s/2) Σ_σ n_occ^σ dm/dε_αβ
      !
      IF (use_virial) THEN
         virial(:, :) = virial - 0.5_dp*bs_env%spin_degeneracy*REAL(SUM(bs_env%n_occ(1:n_spin)), dp)* &
                        madelung_scale_strain_derivative(qs_env, coulomb)
      ELSE
         ! zero virial: add_forces_and_stress_to_qs_env adds it only with an analytic stress
         ALLOCATE (virial(3, 3), SOURCE=0.0_dp)
      END IF
      CALL add_forces_and_stress_to_qs_env(qs_env, bs_env, dE_dR, virial)
      DEALLOCATE (dE_dR, virial)

      ! 8. Unrelaxed density matrices in the SCF orbitals ψ_p of the Γ-point kpoint_type,
      !
      !      P⁰ = (1/s) [C^SCFᵀ S C] Θ [Cᵀ S C^SCF],   W⁰ the same with Θ̃,
      !
      !    the Z-vector equation, the relaxed P, W and their forces and virial
      !    (kpoint_z_vector_solver)
      CALL kpoints_with_all_scf_orbitals(qs_env, kpoints)
      CALL orbital_basis_matrices_create(qs_env, kpoints, unrelaxed)
      CALL orbital_basis_matrices_create(qs_env, kpoints, unrelaxed_energy_weighted)
      DO ispin = 1, n_spin
         CALL theta_in_scf_orbitals(bs_env, kpoints, ispin, para_env, fm_theta(ispin), &
                                    unrelaxed(1, ispin))
         CALL theta_in_scf_orbitals(bs_env, kpoints, ispin, para_env, fm_theta_e(ispin), &
                                    unrelaxed_energy_weighted(1, ispin))
      END DO
      CALL cp_fm_release(fm_theta)
      CALL cp_fm_release(fm_theta_e)
      CALL relaxed_density_matrix_kp_from_z_vector(qs_env, kpoints, kernel_env, unrelaxed, &
                                                   unrelaxed_energy_weighted, relaxed, &
                                                   energy_weighted, z_vector_converged)
      IF (.NOT. z_vector_converged) THEN
         CALL cp_abort(__LOCATION__, &
                       "RI_RS_RPA forces: the Z-vector equation did not converge")
      END IF
      CALL orbital_basis_matrices_release(unrelaxed)
      CALL orbital_basis_matrices_release(unrelaxed_energy_weighted)
      CALL forces_from_relaxed_density_matrix_kp(qs_env, kpoints, kernel_env, relaxed, &
                                                 energy_weighted)
      CALL kpp1_release(kernel_env)
      CALL orbital_basis_matrices_release(relaxed)
      CALL orbital_basis_matrices_release(energy_weighted)
      CALL kpoint_release(kpoints)

      ! 9. Energy-weighted density matrix of the SCF, for the forces of E^DFT in qs_forces
      CALL compute_matrix_w(qs_env, .TRUE.)

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T58,A,F7.1,A)') 'Computed RPA forces,', ' Execution time', &
            m_walltime() - t1, ' s'
         CALL m_flush(bs_env%unit_nr)
      END IF

      CALL timestop(handle)

   END SUBROUTINE add_rpa_ri_rs_gamma_forces

! **************************************************************************************************
!> \brief Forces of −E^xc[n] at the fixed SCF density matrix (added to qs_env) and the one-body
!>        operator O^σ = Cᵀ (−v^xc_σ) C in the basis of the orbitals C of bs_env.
!> \param qs_env Quickstep environment of the converged SCF
!> \param bs_env band-structure environment (orbitals)
!> \param fm_one_body O^σ, created by the caller
! **************************************************************************************************
   SUBROUTINE minus_xc_operator_in_mo_basis(qs_env, bs_env, fm_one_body)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_one_body

      INTEGER                                            :: ispin
      TYPE(cp_fm_type)                                   :: fm_ao
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: minus_xc_ao

      NULLIFY (minus_xc_ao)
      CALL minus_xc_energy_forces_and_ao_operator(qs_env, minus_xc_ao)
      CALL cp_fm_create(fm_ao, bs_env%fm_s_Gamma%matrix_struct)
      DO ispin = 1, bs_env%n_spin
         CALL copy_dbcsr_to_fm(minus_xc_ao(ispin, 1)%matrix, fm_ao)
         CALL ao_to_mo_basis(bs_env, ispin, fm_ao, fm_one_body(ispin))
      END DO
      CALL cp_fm_release(fm_ao)
      CALL dbcsr_deallocate_matrix_set(minus_xc_ao)

   END SUBROUTINE minus_xc_operator_in_mo_basis

! **************************************************************************************************
!> \brief X_MO = Cᵀ X_AO C with the orbitals C of spin ispin of bs_env
!> \param bs_env band-structure environment
!> \param ispin spin
!> \param fm_ao X_AO
!> \param fm_mo X_MO
! **************************************************************************************************
   SUBROUTINE ao_to_mo_basis(bs_env, ispin, fm_ao, fm_mo)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: ispin
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_ao, fm_mo

      INTEGER                                            :: n_ao
      TYPE(cp_fm_type)                                   :: work

      n_ao = bs_env%n_ao
      CALL cp_fm_create(work, fm_ao%matrix_struct)
      CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, fm_ao, bs_env%fm_mo_coeff_Gamma(ispin), &
                         0.0_dp, work)
      CALL parallel_gemm('T', 'N', n_ao, n_ao, n_ao, 1.0_dp, bs_env%fm_mo_coeff_Gamma(ispin), work, &
                         0.0_dp, fm_mo)
      CALL cp_fm_release(work)

   END SUBROUTINE ao_to_mo_basis

! **************************************************************************************************
!> \brief Derivatives of E^EXX = (s/2) Σ_σ Tr[D^σ K^σ], K^σ = −ϕᵀ [(ϕ D^σ ϕᵀ) ∘ (Z Ṽ_x Zᵀ)] ϕ, at
!>        fixed D^σ (the G = 0 term m S D S of a 2D or 3D cell does not depend on the atoms at
!>        fixed orbitals, Tr[D S D S] = n_occ, and is left out with its terms of Θ and Θ̃), with
!>        the interaction of exact_exchange_energy_gamma (molecule, 3D: Coulomb; 1D, 2D: the
!>        truncated Coulomb operator bs_env%trunc_coulomb):
!>
!>          Ξ_x, R_x, Φ̃_x of exchange_energy_derivatives_gamma with f = −s,
!>          O^σ += K^σ in the MO basis (∂E^EXX/∂D^σ = s K^σ, the factor s is applied in Θ)
!> \param qs_env QS environment
!> \param bs_env band-structure environment
!> \param coulomb interaction of E^EXX, set here
!> \param fm_one_body O^σ in the MO basis, K^σ is added
!> \param fm_V_x V of Ṽ_x = M⁺ V M⁺, created here
!> \param mat_xi Ξ_x (pattern of ϕ), created here
!> \param mat_R R_x (pattern of Z), created here
!> \param matrix_Phi Φ̃_x, created here
! **************************************************************************************************
   SUBROUTINE exchange_derivatives(qs_env, bs_env, coulomb, fm_one_body, fm_V_x, mat_xi, mat_R, &
                                   matrix_Phi)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(coulomb_operator_type), INTENT(OUT)           :: coulomb
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_one_body
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_V_x
      TYPE(dbcsr_type), INTENT(OUT)                      :: mat_xi, mat_R, matrix_Phi

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_derivatives'

      INTEGER                                            :: handle, ispin, n_spin
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: pan_first, pan_last
      REAL(KIND=dp)                                      :: madelung_scale
      TYPE(cp_fm_type)                                   :: fm_ao, fm_mo
      TYPE(dbcsr_p_type), ALLOCATABLE, DIMENSION(:)      :: matrix_K_p
      TYPE(dbcsr_type)                                   :: matrix_V_aux
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:)        :: matrix_D
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: matrix_K
      TYPE(grid_panel_cache_type)                        :: panel_cache

      CALL timeset(routineN, handle)

      n_spin = bs_env%n_spin

      ! v of E^EXX as exact_exchange_energy_gamma: Coulomb (molecule, 3D) or the truncated
      ! Coulomb operator (1D, 2D)
      IF (bs_env%do_periodic .AND. COUNT(bs_env%periodic /= 0) < 3) THEN
         coulomb = bs_env%trunc_coulomb
      ELSE
         coulomb%potential_type = do_potential_coulomb
      END IF

      ! Ṽ_x = M⁺ V M⁺ and V, as exact_exchange_energy_gamma
      CALL exchange_interaction_in_ri_basis(qs_env, bs_env%fm_Minv_Gamma, coulomb, bs_env%auto_ri, &
                                            bs_env%ri_rs%mat_Z_lP, matrix_V_aux, madelung_scale, -1, &
                                            interaction=fm_V_x)
      CALL dbcsr_filter(matrix_V_aux, bs_env%eps_filter)

      ! D^σ = C^σ_occ C^σ_occᵀ in the AO layout of ϕ_µ(r_l), K^σ
      CALL cp_fm_create(fm_ao, bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_create(fm_mo, bs_env%fm_s_Gamma%matrix_struct)
      ALLOCATE (matrix_D(n_spin), matrix_K(n_spin), matrix_K_p(n_spin))
      DO ispin = 1, n_spin
         CALL parallel_gemm('N', 'T', bs_env%n_ao, bs_env%n_ao, bs_env%n_occ(ispin), 1.0_dp, &
                            bs_env%fm_mo_coeff_Gamma(ispin), bs_env%fm_mo_coeff_Gamma(ispin), &
                            0.0_dp, fm_ao)
         CALL create_ao_matrix_in_phi_layout(bs_env%ri_rs, matrix_D(ispin), "D")
         CALL copy_fm_to_dbcsr(fm_ao, matrix_D(ispin), keep_sparsity=.FALSE.)
         CALL dbcsr_filter(matrix_D(ispin), bs_env%eps_filter)
         CALL create_ao_matrix_in_phi_layout(bs_env%ri_rs, matrix_K(ispin), "K")
         matrix_K_p(ispin)%matrix => matrix_K(ispin)
      END DO

      CALL choose_grid_block_batches(bs_env%ri_rs, bs_env%para_env, pan_first, pan_last, 0.0_dp)
      CALL exchange_matrix_gamma(bs_env%ri_rs, matrix_D, matrix_V_aux, matrix_K_p, -1.0_dp, &
                                 bs_env%eps_filter, bs_env%para_env, pan_first, pan_last, &
                                 panel_cache=panel_cache)
      CALL exchange_energy_derivatives_gamma(bs_env%ri_rs, matrix_D, matrix_V_aux, &
                                             -bs_env%spin_degeneracy, bs_env%eps_filter, &
                                             bs_env%para_env, pan_first, pan_last, panel_cache, &
                                             mat_xi, mat_R, matrix_Phi)
      CALL grid_panel_cache_release(panel_cache)
      DEALLOCATE (pan_first, pan_last)

      ! O^σ += Cᵀ K^σ C
      DO ispin = 1, n_spin
         CALL copy_dbcsr_to_fm(matrix_K(ispin), fm_ao)
         CALL ao_to_mo_basis(bs_env, ispin, fm_ao, fm_mo)
         CALL cp_fm_scale_and_add(1.0_dp, fm_one_body(ispin), 1.0_dp, fm_mo)
         CALL dbcsr_release(matrix_D(ispin))
         CALL dbcsr_release(matrix_K(ispin))
      END DO
      DEALLOCATE (matrix_D, matrix_K, matrix_K_p)
      CALL dbcsr_release(matrix_V_aux)
      CALL cp_fm_release(fm_ao)
      CALL cp_fm_release(fm_mo)

      CALL timestop(handle)

   END SUBROUTINE exchange_derivatives

! **************************************************************************************************
!> \brief Derivatives of E_c^RPA = Σ_t Tr[𝒜(τ_t) χ(τ_t)] + ... at fixed 𝒜, with
!>        χ(τ) = s Σ_σ Zᵀ [(ϕ G^occ ϕᵀ) ∘ (ϕ G^vir ϕᵀ)] Z, by two grid passes per τ_t and spin
!>        (B = Z 𝒜 Zᵀ, the pair cutoff of get_mat_chi_Gamma_tau):
!>
!>          J^occ = ∂E_c/∂G^occ = s ϕᵀ [(ϕ G^vir ϕᵀ) ∘ B] ϕ,  J^vir the same with G^occ,
!>          Ξ_c  += 2 s [((ϕ G^vir ϕᵀ) ∘ B) ϕ G^occ + ((ϕ G^occ ϕᵀ) ∘ B) ϕ G^vir],
!>          R_c  += 2 s [(ϕ G^occ ϕᵀ) ∘ (ϕ G^vir ϕᵀ)] Z 𝒜,
!>
!>        and the terms of Θ, Θ̃ of G^occ/vir = C diag(g^occ/vir) Cᵀ:
!>
!>          Θ_pq  += J̃^occ_pq g^occ[p,q] + J̃^vir_pq g^vir[p,q],   J̃ = Cᵀ J C,
!>          Θ̃_pq  += the same with (ε g)[p,q]   (divided differences, add_greens_function_term).
!> \param bs_env band-structure environment
!> \param derivs 𝒜(τ_t)
!> \param mat_xi Ξ, Ξ_c is added
!> \param mat_R R, R_c is added
!> \param fm_theta Θ^σ, the terms are added
!> \param fm_theta_e Θ̃^σ, the terms are added
! **************************************************************************************************
   SUBROUTINE correlation_grid_derivatives(bs_env, derivs, mat_xi, mat_R, fm_theta, fm_theta_e)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(rpa_gamma_derivatives_type), INTENT(IN)       :: derivs
      TYPE(dbcsr_type), INTENT(INOUT)                    :: mat_xi, mat_R
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_theta, fm_theta_e

      CHARACTER(LEN=*), PARAMETER :: routineN = 'correlation_grid_derivatives'

      INTEGER                                            :: handle, i_sector, i_t, ispin
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: pan_first, pan_last
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: blk_aux, dist_row_aux
      REAL(KIND=dp)                                      :: cutoff, tau
      TYPE(cp_fm_type)                                   :: fm_ao, fm_mo
      TYPE(dbcsr_distribution_type)                      :: dist_aux_aux
      TYPE(dbcsr_p_type), DIMENSION(1)                   :: adj_p, chi_p, R_p
      TYPE(dbcsr_p_type), DIMENSION(2)                   :: G_half_p, J_p, xi_p
      TYPE(dbcsr_type), DIMENSION(2), TARGET             :: matrix_G, matrix_J
      TYPE(dbcsr_type), TARGET                           :: matrix_adj, matrix_chi, R_c, xi_c

      CALL timeset(routineN, handle)

      cutoff = bs_env%ri_rs%cutoff_radius_v_w
      CALL create_square_dbcsr_distribution(bs_env%ri_rs%mat_Z_lP, 'COL', dist_aux_aux, blk_aux, &
                                            dist_row_aux)
      CALL choose_grid_block_batches(bs_env%ri_rs, bs_env%para_env, pan_first, pan_last, cutoff)

      CALL dbcsr_create(xi_c, template=bs_env%ri_rs%mat_phi_mu_l, name="Xi_c")
      CALL dbcsr_copy(xi_c, bs_env%ri_rs%mat_phi_mu_l)
      CALL dbcsr_set(xi_c, 0.0_dp)
      CALL dbcsr_create(R_c, template=bs_env%ri_rs%mat_Z_lP, name="R_c")
      CALL dbcsr_copy(R_c, bs_env%ri_rs%mat_Z_lP)
      CALL dbcsr_set(R_c, 0.0_dp)
      CALL dbcsr_create(matrix_chi, template=bs_env%mat_chi_Gamma_tau(1)%matrix)
      DO i_sector = 1, 2
         CALL create_ao_matrix_in_phi_layout(bs_env%ri_rs, matrix_J(i_sector), "J")
         J_p(i_sector)%matrix => matrix_J(i_sector)
         xi_p(i_sector)%matrix => xi_c
      END DO
      chi_p(1)%matrix => matrix_chi
      R_p(1)%matrix => R_c
      adj_p(1)%matrix => matrix_adj
      CALL cp_fm_create(fm_ao, bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_create(fm_mo, bs_env%fm_s_Gamma%matrix_struct)

      DO i_t = 1, bs_env%num_time_freq_points
         tau = bs_env%time_frequency_grid%imaginary_time(i_t)

         ! 𝒜(τ_t) in the RI x RI layout of the columns of Z
         CALL dbcsr_create(matrix_adj, "A_aux", dist_aux_aux, dbcsr_type_no_symmetry, blk_aux, blk_aux)
         CALL copy_fm_to_dbcsr(derivs%A_tau(i_t), matrix_adj, keep_sparsity=.FALSE.)
         CALL dbcsr_filter(matrix_adj, bs_env%eps_filter)

         DO ispin = 1, bs_env%n_spin
            ! matrix_G = [G^vir, G^occ]; the half products take [G^occ, G^vir]
            CALL build_G_ao(bs_env, tau, ispin, .FALSE., .TRUE., matrix_G(1))
            CALL build_G_ao(bs_env, tau, ispin, .TRUE., .FALSE., matrix_G(2))
            G_half_p(1)%matrix => matrix_G(2)
            G_half_p(2)%matrix => matrix_G(1)

            ! J^occ = s ϕᵀ [(ϕ G^vir ϕᵀ) ∘ B] ϕ, J^vir = s ϕᵀ [(ϕ G^occ ϕᵀ) ∘ B] ϕ,
            ! Ξ_c += s [((ϕ G^vir ϕᵀ) ∘ B) ϕ G^occ + ((ϕ G^occ ϕᵀ) ∘ B) ϕ G^vir]
            CALL contract_grid_block_batches(L_A=bs_env%ri_rs%mat_phi_mu_l, M_A=matrix_G, &
                                             L_B=bs_env%ri_rs%mat_Z_lP, M_B=matrix_adj, &
                                             L_out=bs_env%ri_rs%mat_phi_mu_l, mat_out=J_p, &
                                             scale=bs_env%spin_degeneracy, eps=bs_env%eps_filter, &
                                             para_env=bs_env%para_env, &
                                             pan_first=pan_first, pan_last=pan_last, &
                                             lb_eq_la=.FALSE., lout_eq_la=.TRUE., zero_out=.TRUE., &
                                             cell=bs_env%ri_rs%cell, centroids=bs_env%ri_rs%chunk_centroids, &
                                             cutoff=cutoff, M_half=G_half_p, mat_half=xi_p)

            ! R_c += s [(ϕ G^occ ϕᵀ) ∘ (ϕ G^vir ϕᵀ)] Z 𝒜 (output: the χ of this spin, not used)
            CALL contract_grid_block_batches(L_A=bs_env%ri_rs%mat_phi_mu_l, M_A=matrix_G(2:2), &
                                             L_B=bs_env%ri_rs%mat_phi_mu_l, M_B=matrix_G(1), &
                                             L_out=bs_env%ri_rs%mat_Z_lP, mat_out=chi_p, &
                                             scale=bs_env%spin_degeneracy, eps=bs_env%eps_filter, &
                                             para_env=bs_env%para_env, &
                                             pan_first=pan_first, pan_last=pan_last, &
                                             lb_eq_la=.TRUE., lout_eq_la=.FALSE., zero_out=.TRUE., &
                                             cell=bs_env%ri_rs%cell, centroids=bs_env%ri_rs%chunk_centroids, &
                                             cutoff=cutoff, M_half=adj_p, mat_half=R_p)

            ! Θ += J̃^occ g^occ[p,q] + J̃^vir g^vir[p,q], Θ̃ with (ε g)[p,q]
            CALL copy_dbcsr_to_fm(matrix_J(1), fm_ao)
            CALL ao_to_mo_basis(bs_env, ispin, fm_ao, fm_mo)
            CALL add_greens_function_term(bs_env, ispin, tau, .TRUE., fm_mo, fm_theta(ispin), &
                                          fm_theta_e(ispin))
            CALL copy_dbcsr_to_fm(matrix_J(2), fm_ao)
            CALL ao_to_mo_basis(bs_env, ispin, fm_ao, fm_mo)
            CALL add_greens_function_term(bs_env, ispin, tau, .FALSE., fm_mo, fm_theta(ispin), &
                                          fm_theta_e(ispin))

            CALL dbcsr_release(matrix_G(1))
            CALL dbcsr_release(matrix_G(2))
         END DO
         CALL dbcsr_release(matrix_adj)
      END DO

      ! Ξ += 2 Ξ_c, R += 2 R_c (both factors of ϕ and of Z)
      CALL dbcsr_add(mat_xi, xi_c, 1.0_dp, 2.0_dp)
      CALL dbcsr_add(mat_R, R_c, 1.0_dp, 2.0_dp)

      DO i_sector = 1, 2
         CALL dbcsr_release(matrix_J(i_sector))
      END DO
      CALL dbcsr_release(xi_c)
      CALL dbcsr_release(R_c)
      CALL dbcsr_release(matrix_chi)
      CALL cp_fm_release(fm_ao)
      CALL cp_fm_release(fm_mo)
      CALL release_dbcsr_distribution_and_matrices(dist=dist_aux_aux, mapped_dist=dist_row_aux)
      DEALLOCATE (pan_first, pan_last)

      CALL timestop(handle)

   END SUBROUTINE correlation_grid_derivatives

! **************************************************************************************************
!> \brief Θ_pq += J_pq g[p,q] and Θ̃_pq += J_pq (ε g)[p,q] for G = C diag(g) Cᵀ of one sector
!>        (G_occ_vir_column_factors, g_n = e^{x_n}, x_n = −τ|ε_n − ε_F| inside the sector, 0
!>        outside), with the divided differences
!>
!>          g[p,q] = (g_p − g_q)/(ε_p − ε_q)
!>                 = σ τ e^{(x_p + x_q)/2} sinh(d)/d,  d = (x_p − x_q)/2   (p, q in the sector;
!>                                                     σ = +1 occupied, −1 empty)
!>          (ε g)[p,q] = ½ (g_p + g_q) + ½ (ε_p + ε_q) g[p,q]
!> \param bs_env band-structure environment (orbital energies, ε_F, n_occ)
!> \param ispin spin
!> \param tau τ
!> \param occ occupied sector (G^occ) or empty sector (G^vir)
!> \param fm_J J̃ = Cᵀ J C
!> \param fm_theta Θ
!> \param fm_theta_e Θ̃
! **************************************************************************************************
   SUBROUTINE add_greens_function_term(bs_env, ispin, tau, occ, fm_J, fm_theta, fm_theta_e)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), INTENT(IN)                          :: tau
      LOGICAL, INTENT(IN)                                :: occ
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_J, fm_theta, fm_theta_e

      INTEGER                                            :: first_mo, i_col, i_row, ncol_local, &
                                                            nrow_local, p, q
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: in_p, in_q
      REAL(KIND=dp)                                      :: d, dd, sigma
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: column_factors, energy, g, x

      ASSOCIATE (n_ao => bs_env%n_ao)
         ALLOCATE (g(n_ao), x(n_ao), energy(n_ao))
         energy(:) = bs_env%eigenval_scf_Gamma(1:n_ao, ispin)
         x(:) = -tau*ABS(energy(:) - bs_env%e_fermi(ispin))
         ! g_n = f_n², f_n of the propagator of the energy (zero outside the sector)
         CALL G_occ_vir_column_factors(bs_env, tau, ispin, occ, first_mo, column_factors)
         g(:) = 0.0_dp
         g(first_mo:UBOUND(column_factors, 1)) = column_factors(:)**2
         DEALLOCATE (column_factors)
      END ASSOCIATE
      sigma = 1.0_dp
      IF (.NOT. occ) sigma = -1.0_dp

      CALL cp_fm_get_info(fm_J, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         q = col_indices(i_col)
         in_q = (q <= bs_env%n_occ(ispin)) .EQV. occ
         DO i_row = 1, nrow_local
            p = row_indices(i_row)
            in_p = (p <= bs_env%n_occ(ispin)) .EQV. occ
            IF (in_p .AND. in_q) THEN
               IF (g(p) == 0.0_dp .AND. g(q) == 0.0_dp) THEN
                  dd = 0.0_dp
               ELSE
                  d = 0.5_dp*(x(p) - x(q))
                  dd = sigma*tau*EXP(0.5_dp*(x(p) + x(q)))*sinhc(d)
               END IF
            ELSE IF (in_p) THEN
               dd = g(p)/(energy(p) - energy(q))
            ELSE IF (in_q) THEN
               dd = g(q)/(energy(q) - energy(p))
            ELSE
               CYCLE
            END IF
            fm_theta%local_data(i_row, i_col) = fm_theta%local_data(i_row, i_col) + &
                                                fm_J%local_data(i_row, i_col)*dd
            fm_theta_e%local_data(i_row, i_col) = fm_theta_e%local_data(i_row, i_col) + &
                                                  fm_J%local_data(i_row, i_col)* &
                                                  (0.5_dp*(g(p) + g(q)) + 0.5_dp*(energy(p) + energy(q))*dd)
         END DO
      END DO
      DEALLOCATE (g, x, energy)

   END SUBROUTINE add_greens_function_term

! **************************************************************************************************
!> \brief sinh(d)/d
!> \param d d
!> \return sinh(d)/d
! **************************************************************************************************
   ELEMENTAL FUNCTION sinhc(d) RESULT(val)
      REAL(KIND=dp), INTENT(IN)                          :: d
      REAL(KIND=dp)                                      :: val

      IF (ABS(d) < eps_sinhc) THEN
         val = 1.0_dp + d*d/6.0_dp
      ELSE
         val = SINH(d)/d
      END IF

   END FUNCTION sinhc

! **************************************************************************************************
!> \brief Θ and Θ̃ of the energy s Σ_i O_ii of a one-body operator O (∂E/∂D = s O; E^EXX: O = K,
!>        −E^xc: O = −v^xc) with integer occupations f_p:
!>
!>          Θ_pq  += s O_pq f[p,q],      f[i,a] = 1/(ε_i − ε_a),  f[p,q] = 0 in one sector
!>          Θ̃_pq  += s O_pq (ε f)[p,q],  (ε f)[i,j] = 1, (ε f)[i,a] = ε_i/(ε_i − ε_a), (ε f)[a,b] = 0
!> \param bs_env band-structure environment
!> \param ispin spin
!> \param fm_O O in the MO basis
!> \param fm_theta Θ
!> \param fm_theta_e Θ̃
! **************************************************************************************************
   SUBROUTINE add_one_body_term(bs_env, ispin, fm_O, fm_theta, fm_theta_e)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: ispin
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_O, fm_theta, fm_theta_e

      INTEGER                                            :: i, i_col, i_row, ncol_local, nrow_local, &
                                                            p, q
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: occ_p, occ_q
      REAL(KIND=dp)                                      :: f_ia, o_pq

      CALL cp_fm_get_info(fm_O, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         q = col_indices(i_col)
         occ_q = q <= bs_env%n_occ(ispin)
         DO i_row = 1, nrow_local
            p = row_indices(i_row)
            occ_p = p <= bs_env%n_occ(ispin)
            o_pq = bs_env%spin_degeneracy*fm_O%local_data(i_row, i_col)
            IF (occ_p .AND. occ_q) THEN
               fm_theta_e%local_data(i_row, i_col) = fm_theta_e%local_data(i_row, i_col) + o_pq
            ELSE IF (occ_p .NEQV. occ_q) THEN
               i = MERGE(p, q, occ_p)
               f_ia = 1.0_dp/(bs_env%eigenval_scf_Gamma(p, ispin) - bs_env%eigenval_scf_Gamma(q, ispin))
               IF (.NOT. occ_p) f_ia = -f_ia
               fm_theta%local_data(i_row, i_col) = fm_theta%local_data(i_row, i_col) + o_pq*f_ia
               fm_theta_e%local_data(i_row, i_col) = fm_theta_e%local_data(i_row, i_col) + &
                                                     o_pq*bs_env%eigenval_scf_Gamma(i, ispin)*f_ia
            END IF
         END DO
      END DO

   END SUBROUTINE add_one_body_term

! **************************************************************************************************
!> \brief Unrelaxed density matrix in the SCF orbitals C^SCF of the Γ-point kpoint_type,
!>
!>          P⁰ = (1/s) Tᵀ Θ T,   T = Cᵀ S C^SCF,
!>
!>        with the orbitals C of bs_env (same Kohn-Sham matrix; T is orthogonal up to the
!>        rotations within degenerate orbitals).
!> \param bs_env band-structure environment (S, C, s)
!> \param kpoints Γ-point kpoint_type of kpoints_with_all_scf_orbitals
!> \param ispin spin
!> \param para_env ranks of bs_env and of the k-point group
!> \param fm_theta Θ
!> \param cfm_p0 P⁰ in the layout of the orbitals of the k-point group
! **************************************************************************************************
   SUBROUTINE theta_in_scf_orbitals(bs_env, kpoints, ispin, para_env, fm_theta, cfm_p0)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER, INTENT(IN)                                :: ispin
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_theta
      TYPE(cp_cfm_type), INTENT(IN)                      :: cfm_p0

      INTEGER                                            :: n_ao
      TYPE(cp_fm_type)                                   :: fm_c_scf, fm_group, fm_T, fm_work
      TYPE(kpoint_env_type), POINTER                     :: kp

      n_ao = bs_env%n_ao
      kp => kpoints%kp_env(1)

      ! C^SCF (real at Γ) in the layout of bs_env
      CALL cp_fm_create(fm_group, kp%mos(ispin)%cmo_coeff%matrix_struct)
      CALL cp_cfm_to_fm(kp%mos(ispin)%cmo_coeff, mtargetr=fm_group)
      CALL cp_fm_create(fm_c_scf, bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_copy_general(fm_group, fm_c_scf, para_env)

      ! T = Cᵀ (S C^SCF)
      CALL cp_fm_create(fm_work, bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_create(fm_T, bs_env%fm_s_Gamma%matrix_struct)
      CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, bs_env%fm_s_Gamma, fm_c_scf, 0.0_dp, fm_work)
      CALL parallel_gemm('T', 'N', n_ao, n_ao, n_ao, 1.0_dp, bs_env%fm_mo_coeff_Gamma(ispin), fm_work, &
                         0.0_dp, fm_T)

      ! P⁰ = (1/s) Tᵀ (Θ T)
      CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, fm_theta, fm_T, 0.0_dp, fm_work)
      CALL parallel_gemm('T', 'N', n_ao, n_ao, n_ao, 1.0_dp/bs_env%spin_degeneracy, fm_T, fm_work, &
                         0.0_dp, fm_c_scf)
      CALL cp_fm_copy_general(fm_c_scf, fm_group, para_env)
      CALL cp_fm_to_cfm(msourcer=fm_group, mtarget=cfm_p0)

      CALL cp_fm_release(fm_group)
      CALL cp_fm_release(fm_c_scf)
      CALL cp_fm_release(fm_work)
      CALL cp_fm_release(fm_T)

   END SUBROUTINE theta_in_scf_orbitals

! **************************************************************************************************
!> \brief Forces of E_c^RPA through its interaction in a 1D or 2D cell, where E_c depends on
!>        K = M⁺ V_c M⁺ with V_c = Π V(0) Π, Π = 1 − ĉ ĉᵀ, V(0) of q0_corr_coulomb_at_zero:
!>
!>          Γ^V_c = M⁺ Γ_K M⁺,   Γ^M += DK[V_c M⁺ Γ_K + Γ_K M⁺ V_c]   (metric_and_interaction_adjoints),
!>          dE/dR_A += Tr[Γ^V(0) ∂V(0)/∂R_A],   Γ^V(0) = Π Γ^V_c Π
!>
!>        (ĉ does not depend on the atoms). With AUTO_RI, V(0) is that of the reference functions
!>        and Γ^V(0) goes to them first, Γ_ref = U Γ^V(0) Uᵀ.
!> \param qs_env QS environment
!> \param bs_env band-structure environment (V(0) in q0_corr%fm_V_zero, AUTO_RI basis)
!> \param derivs derivatives of E_c^RPA (Γ_K, ĉ)
!> \param eigenvectors eigenvectors U of the RI metric M
!> \param eigenvalues eigenvalues λ of M
!> \param eps_metric relative regularization ε of M⁺
!> \param gamma_M Γ^M, the metric term of E_c is added
!> \param dE_dR dE/dR_A, the V(0) term is added (complete on every rank)
! **************************************************************************************************
   SUBROUTINE correlation_interaction_forces_low_dim(qs_env, bs_env, derivs, eigenvectors, &
                                                     eigenvalues, eps_metric, gamma_M, dE_dR)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(rpa_gamma_derivatives_type), INTENT(IN)       :: derivs
      TYPE(cp_fm_type), INTENT(IN)                       :: eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenvalues
      REAL(KIND=dp), INTENT(IN)                          :: eps_metric
      TYPE(cp_fm_type), INTENT(IN)                       :: gamma_M
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: dE_dR

      CHARACTER(LEN=*), PARAMETER :: routineN = 'correlation_interaction_forces_low_dim'

      INTEGER                                            :: handle
      TYPE(cp_fm_type)                                   :: gamma_K, gamma_M_c, gamma_V_c, &
                                                            gamma_V_ref, V_c

      CALL timeset(routineN, handle)

      CPASSERT(derivs%periodic)
      CPASSERT(bs_env%q0_corr%V_zero_cached)

      ! V_c = Π V(0) Π, as the energy (coulomb_factor_and_charge_vectors_periodic)
      CALL cp_fm_create(V_c, bs_env%fm_struct_RI_RI)
      CALL cp_fm_to_fm(bs_env%q0_corr%fm_V_zero, V_c)
      CALL fm_project_out_charge(V_c, derivs%c_hat)

      ! Γ^V_c = M⁺ Γ_K M⁺,  Γ^M += DK[V_c M⁺ Γ_K + Γ_K M⁺ V_c]
      CALL cp_fm_create(gamma_K, bs_env%fm_struct_RI_RI)
      CALL cp_fm_to_fm(derivs%gamma_K, gamma_K)
      CALL fm_symmetrize(gamma_K)
      CALL metric_and_interaction_adjoints(gamma_K, eigenvectors, eigenvalues, eps_metric, V_c, &
                                           gamma_V_c, gamma_M_c)
      CALL cp_fm_scale_and_add(1.0_dp, gamma_M, 1.0_dp, gamma_M_c)
      CALL cp_fm_release(gamma_K)
      CALL cp_fm_release(gamma_M_c)
      CALL cp_fm_release(V_c)

      ! Γ^V(0) = Π Γ^V_c Π and Tr[Γ^V(0) ∂V(0)/∂R_A]
      CALL fm_project_out_charge(gamma_V_c, derivs%c_hat)
      IF (bs_env%auto_ri%enabled) THEN
         CALL ri_matrix_to_reference_basis(bs_env%auto_ri, gamma_V_c, gamma_V_ref)
         CALL q0_corr_coulomb_at_zero_forces(qs_env, bs_env, gamma_V_ref, dE_dR)
         CALL cp_fm_release(gamma_V_ref)
      ELSE
         CALL q0_corr_coulomb_at_zero_forces(qs_env, bs_env, gamma_V_c, dE_dR)
      END IF
      CALL cp_fm_release(gamma_V_c)

      CALL timestop(handle)

   END SUBROUTINE correlation_interaction_forces_low_dim

! **************************************************************************************************
!> \brief X ← Π X Π = X − ĉ (X ĉ)ᵀ − (X ĉ) ĉᵀ + (ĉᵀ X ĉ) ĉ ĉᵀ for a symmetric X, Π = 1 − ĉ ĉᵀ
!> \param fm X
!> \param c_hat ĉ (unit vector), replicated (n, 1)
! **************************************************************************************************
   SUBROUTINE fm_project_out_charge(fm, c_hat)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: c_hat

      REAL(KIND=dp)                                      :: c_X_c
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: X_c

      ALLOCATE (X_c(SIZE(c_hat, 1), 1))
      CALL q0_corr_fm_times_rep('N', fm, c_hat, X_c)
      c_X_c = SUM(c_hat(:, 1)*X_c(:, 1))
      CALL fm_add_outer_product(fm, -1.0_dp, c_hat, X_c)
      CALL fm_add_outer_product(fm, -1.0_dp, X_c, c_hat)
      CALL fm_add_outer_product(fm, c_X_c, c_hat, c_hat)
      DEALLOCATE (X_c)

   END SUBROUTINE fm_project_out_charge

END MODULE rpa_ri_rs_gamma_forces
