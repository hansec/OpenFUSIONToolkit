!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file xmhd_equil_diag.F90
!
!> 3D MHD equilibrium diagnostics and outer-loop Redl-Landreman bootstrap module
!!
!! Implements the flux-surface-tracer (\f$ \hat{T} \f$) equilibrium analysis and
!! self-consistent bootstrap current pipeline for 3D toroidal equilibria:
!! - Frozen-\f$ \mathbf{B} \f$ steady anisotropic heat solver (\ref equil_solve_tracer_T)
!! - Target kinetic profile suite P1/P2/P3 and Lagrange projection (\ref equil_project_profiles)
!! - Single-pass 3D volume binning for \f$ V(\hat{T}), \Psi_t(\hat{T}), I(\hat{T}) \f$
!!   and island-safe \f$ d\hat{T}/d\psi_t \f$ (\ref equil_volume_binning)
!! - Parallel periodic field-line tracing via \ref tracing::oft_tracer_rk "oft_tracer_rk"
!!   for \f$ \iota, \varepsilon, f_t, \langle B^2\rangle, \langle B^{-1}\rangle \f$ and
!!   Poincare sections (\ref equil_trace_surfaces)
!! - Boozer Jacobian identity + Redl (2021) / Landreman (2022) bootstrap evaluation
!!   with under-relaxation (\ref equil_compute_bootstrap)
!! - Full-quadrature force-balance residual \f$ R_{\mathrm{FB}} \f$ and Saxena (2025)
!!   two-term quasi-symmetry error \f$ F_{\mathrm{QS}} \f$ (\ref equil_eval_diagnostics)
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_physics
!---------------------------------------------------------------------------------
MODULE xmhd_equil_diag
USE oft_base
USE oft_quadrature
USE oft_mesh_type, ONLY: oft_mesh, mesh_findcell, mesh_findcell2, cell_is_curved, &
  mesh_periodic_wrap, periodic_map_inverse
USE multigrid, ONLY: multigrid_mesh
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_native_solvers, ONLY: oft_native_gmres_solver
USE oft_solver_utils, ONLY: create_diag_pre, create_cg_solver, create_bjacobi_pre
USE fem_base, ONLY: oft_afem_type, oft_ml_fem_type
USE fem_utils, ONLY: fem_interp
USE oft_lag_basis, ONLY: oft_scalar_fem, oft_3D_lagrange_cast
USE oft_lag_operators, ONLY: oft_lag_rinterp, oft_lag_ginterp, oft_lag_getmop, &
  oft_lag_getpdop, oft_lag_project
USE mhd_utils, ONLY: mu0, elec_charge
USE neoclassical_utils, ONLY: redl_bootstrap, redl_collisionality
USE tracing, ONLY: oft_tracer_rk
IMPLICIT NONE
#include "local.h"
PRIVATE
!------------------------------------------------------------------------------
!> Specification of target kinetic profiles on normalized flux tracer \f$ s = \hat{T} \in [0, 1] \f$
!------------------------------------------------------------------------------
TYPE, PUBLIC :: equil_profile_spec
  INTEGER(i4) :: prof_type = 1 !< Profile family: 1=P1 (smooth edge), 2=P2 (Landreman), 3=P3 (n/T split matching P1 p(s))
  REAL(r8) :: n0 = 5.0d19      !< Core electron/ion density [m^-3]
  REAL(r8) :: n_edge = 1.0d19  !< Edge density [m^-3] (used in P2)
  REAL(r8) :: T0 = 1.5d3       !< Core electron/ion temperature [eV]
  REAL(r8) :: T_edge = 20.0_r8 !< Edge temperature floor [eV]
  REAL(r8) :: Zeff = 1.0_r8    !< Effective charge
  REAL(r8) :: Zion = 1.0_r8    !< Main ion charge
  REAL(r8) :: alpha_n = 1.2_r8 !< Density exponent for P3 (informational; exact n=p/(2eT))
  REAL(r8) :: alpha_T = 0.8_r8 !< Temperature exponent for P3
  REAL(r8) :: p_scale = 1.0_r8 !< Overall pressure/temperature scaling multiplier
END TYPE equil_profile_spec
!------------------------------------------------------------------------------
!> Flux-surface geometry, bootstrap current, and diagnostic container
!------------------------------------------------------------------------------
TYPE, PUBLIC :: equil_bs_state
  INTEGER(i4) :: ns = 80       !< Number of flux-surface bins in \f$ \hat{T} \in [0, 1] \f$
  INTEGER(i4) :: ntr = 48      !< Number of field-line launch points
  INTEGER(i4) :: nfp = 3       !< Number of field periods in full torus
  INTEGER(i4) :: taxis = 1     !< Toroidal symmetry axis (1=x for NCSX, 3=z for standard torus)
  INTEGER(i4) :: helicity_N = 0 !< Quasi-symmetry helicity N (0 for QA, nfp for QH)
  LOGICAL :: initialized = .FALSE. !< Arrays allocated?
  !--- Global equilibrium scalars
  REAL(r8) :: V_tot = 0.0_r8     !< Full-device plasma volume [m^3]
  REAL(r8) :: Phi_t = 0.0_r8     !< Total toroidal flux [Wb] (signed)
  REAL(r8) :: s_B_sign = 1.0_r8  !< Sign of toroidal flux (+1 or -1)
  REAL(r8) :: I_tor_tot = 0.0_r8 !< Total toroidal current [A] (signed along +phi)
  REAL(r8) :: I_bs_pred = 0.0_r8 !< Predicted total toroidal bootstrap current [A]
  REAL(r8) :: beta_avg = 0.0_r8  !< Volume-averaged plasma beta \f$ 2\mu_0\langle p\rangle / \langle B^2\rangle \f$
  REAL(r8) :: E_mag = 0.0_r8     !< Full-device magnetic energy [J]
  REAL(r8) :: E_th = 0.0_r8      !< Full-device thermal energy \f$ \frac{3}{2}\int p\,dV \f$ [J]
  REAL(r8) :: R_ax0 = 1.45_r8    !< Magnetic axis major radius at \f$ \phi=0 \f$ [m]
  REAL(r8) :: Z_ax0 = 0.0_r8     !< Magnetic axis vertical position at \f$ \phi=0 \f$ [m]
  REAL(r8) :: R_out0 = 1.80_r8   !< Outboard wall major radius at \f$ \phi=0, Z=Z_{\mathrm{ax},0} \f$ [m]
  REAL(r8) :: R_fb_all = 0.0_r8  !< Full-volume force-balance residual \f$ \|J\times B-\nabla p\|/\|\nabla p\| \f$
  REAL(r8) :: R_fb_core = 0.0_r8 !< Core (\f$ \hat{T} < 0.85 \f$) force-balance residual
  REAL(r8) :: R_fb_edge = 0.0_r8 !< Edge (\f$ \hat{T} \ge 0.85 \f$) force-balance residual
  REAL(r8) :: R_fb_perp = 0.0_r8 !< Perpendicular force-balance residual \f$ \|J\times B-\nabla_\perp p\|/\|\nabla p\| \f$
  REAL(r8) :: R_fb_par = 0.0_r8  !< Parallel pressure alignment error \f$ \|\hat{b}\cdot\nabla p\|/\|\nabla p\| \f$
  REAL(r8) :: F_qs_rel = 0.0_r8  !< Volume-RMS relative two-term QS error
  REAL(r8) :: F_qs_sax = 0.0_r8  !< Volume-RMS Saxena-normalized two-term QS error
  REAL(r8) :: jdotB_match = 0.0_r8 !< Relative L2 discrepancy between \f$ \langle J\cdot B\rangle \f$ and \f$ \langle J_{\mathrm{bs}}\cdot B\rangle \f$
  !--- 1D flux-surface grid (0:ns)
  REAL(r8), ALLOCATABLE :: s_grid(:)    !< \f$ \hat{T} \f$ grid [0:ns]
  REAL(r8), ALLOCATABLE :: V(:)         !< Cumulative full-torus volume [m^3]
  REAL(r8), ALLOCATABLE :: Phi_tor(:)   !< Cumulative toroidal flux [Wb] (signed)
  REAL(r8), ALLOCATABLE :: psi_t(:)     !< Unsigned \f$ |\Phi_{\mathrm{tor}}|/(2\pi) \f$ [Wb/rad]
  REAL(r8), ALLOCATABLE :: I_cur(:)     !< Cumulative \f$ \frac{\mu_0}{2\pi} I_{\mathrm{tor}} \f$ [T*m]
  REAL(r8), ALLOCATABLE :: B2_vol(:)    !< Bin-averaged \f$ B^2 \f$ [T^2]
  REAL(r8), ALLOCATABLE :: JdotB_vol(:) !< Bin-averaged \f$ (J_{\mathrm{SI}}\cdot B) \f$ [T*A/m^2]
  REAL(r8), ALLOCATABLE :: dV_dpsi(:)   !< \f$ V'(\psi_t) \f$ [m^3*rad/Wb]
  REAL(r8), ALLOCATABLE :: ds_dpsi(:)   !< Island-safe \f$ d\hat{T}/d\psi_t \f$ [rad/Wb]
  REAL(r8), ALLOCATABLE :: iota(:)      !< Rotational transform \f$ \iota \f$
  REAL(r8), ALLOCATABLE :: eps(:)       !< Effective inverse aspect ratio \f$ (B_{\max}-B_{\min})/(B_{\max}+B_{\min}) \f$
  REAL(r8), ALLOCATABLE :: ft(:)        !< Trapped-particle fraction \f$ f_t \f$
  REAL(r8), ALLOCATABLE :: B2_avg(:)    !< Flux-surface average \f$ \langle B^2\rangle \f$ [T^2]
  REAL(r8), ALLOCATABLE :: Binv_avg(:)  !< Flux-surface average \f$ \langle B^{-1}\rangle \f$ [T^-1]
  REAL(r8), ALLOCATABLE :: G_booz(:)    !< Boozer covariant toroidal factor \f$ G \f$ [T*m]
  REAL(r8), ALLOCATABLE :: Gtilde(:)    !< Effective helical Boozer factor \f$ \tilde{G} \f$ [T*m]
  REAL(r8), ALLOCATABLE :: qR(:)        !< Connection length \f$ q R \f$ [m]
  REAL(r8), ALLOCATABLE :: conf_wt(:)   !< Confinement/closed-surface weight in [0, 1]
  REAL(r8), ALLOCATABLE :: nu_e_star(:) !< Electron collisionality
  REAL(r8), ALLOCATABLE :: nu_i_star(:) !< Ion collisionality
  REAL(r8), ALLOCATABLE :: jdotB_bs(:)  !< Redl \f$ \langle J_{\mathrm{bs}}\cdot B\rangle \f$ [T*A/m^2]
  REAL(r8), ALLOCATABLE :: lam_bs_new(:)!< Raw updated \f$ \lambda_{\mathrm{bs}} = \langle J_{\mathrm{bs}}\cdot B\rangle / \langle B^2\rangle \f$ [A/(T*m^2)]
  REAL(r8), ALLOCATABLE :: lam_bs(:)    !< Under-relaxed \f$ \lambda_{\mathrm{bs}} \f$ [A/(T*m^2)]
  !--- Traced-line raw diagnostics (1:ntr)
  REAL(r8), ALLOCATABLE :: tr_rstart(:) !< Starting R at \f$ \phi=0 \f$ [m]
  REAL(r8), ALLOCATABLE :: tr_sbar(:)   !< \f$ \langle \hat{T}\rangle \f$ along field line
  REAL(r8), ALLOCATABLE :: tr_sstd(:)   !< Standard deviation of \f$ \hat{T} \f$ along field line
  REAL(r8), ALLOCATABLE :: tr_iota(:)   !< Measured rotational transform
  REAL(r8), ALLOCATABLE :: tr_eps(:)    !< Measured \f$ \varepsilon \f$
  REAL(r8), ALLOCATABLE :: tr_ft(:)     !< Measured trapped fraction \f$ f_t \f$
  REAL(r8), ALLOCATABLE :: tr_B2(:)     !< Measured \f$ \langle B^2\rangle \f$
  REAL(r8), ALLOCATABLE :: tr_Binv(:)   !< Measured \f$ \langle B^{-1}\rangle \f$
  REAL(r8), ALLOCATABLE :: tr_Bmin(:)   !< Minimum |B| along trace
  REAL(r8), ALLOCATABLE :: tr_Bmax(:)   !< Maximum |B| along trace
  LOGICAL,  ALLOCATABLE :: tr_good(:)   !< Closed, non-stochastic surface flag
  !--- Magnetic axis table on 1 field period
  INTEGER(i4) :: nphi_ax = 128          !< Number of toroidal samples for axis curve
  REAL(r8), ALLOCATABLE :: r_ax_phi(:)  !< Magnetic axis R(phi) [1:nphi_ax]
  REAL(r8), ALLOCATABLE :: z_ax_phi(:)  !< Magnetic axis Z(phi) [1:nphi_ax]
END TYPE equil_bs_state
!------------------------------------------------------------------------------
!> Internal interpolator for projecting a 1D function of \f$ \hat{T} \f$ onto Lagrange FE
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_lag_rinterp) :: s_table_interp
  INTEGER(i4) :: mode = 1 !< 1=pressure from spec, 2=mu0*lam_bs from 1D table
  REAL(r8) :: T_max = 1.0_r8
  REAL(r8) :: T_wall = 0.0_r8
  TYPE(equil_profile_spec) :: spec
  INTEGER(i4) :: ns = 0
  REAL(r8), POINTER :: s_grid(:) => NULL()
  REAL(r8), POINTER :: y_grid(:) => NULL()
CONTAINS
  PROCEDURE :: interp => s_table_interp_apply
END TYPE s_table_interp
!------------------------------------------------------------------------------
!> Type-II Anderson Acceleration history state for 1D fixed-point profiles
!------------------------------------------------------------------------------
TYPE, PUBLIC :: equil_aa_state
  INTEGER(i4) :: n = 0           !< Profile length (ns + 1)
  INTEGER(i4) :: m_max = 0       !< History depth (0 = plain damped Picard)
  INTEGER(i4) :: hist_len = 0    !< Number of stored iterates (<= m_max + 1)
  REAL(r8) :: beta = 0.6_r8      !< Mixing / damping factor
  REAL(r8) :: reg = 1.0d-10      !< Tikhonov regularization factor
  REAL(r8) :: max_gamma = 8.0_r8 !< L1 safeguard bound on Anderson weights
  REAL(r8), ALLOCATABLE :: x_hist(:,:) !< Stored input iterates x_k [n, m_max+1]
  REAL(r8), ALLOCATABLE :: f_hist(:,:) !< Stored residuals f_k = g(x_k) - x_k [n, m_max+1]
END TYPE equil_aa_state
!------------------------------------------------------------------------------
!> Internal interpolator for projecting |B| onto scalar Lagrange FE (for grad|B|)
!------------------------------------------------------------------------------
TYPE, EXTENDS(fem_interp) :: bmag_interp
  CLASS(fem_interp), POINTER :: B_interp => NULL()
CONTAINS
  PROCEDURE :: interp => bmag_interp_apply
END TYPE bmag_interp
!--- 16-point Gauss-Legendre nodes and weights on [0, 1]
REAL(r8), PARAMETER :: GL16_X(16) = (/ &
  0.005299532504175034_r8, 0.027712488463383712_r8, 0.067184398806084122_r8, 0.122297795822498480_r8, &
  0.191061877798678122_r8, 0.270991611171386308_r8, 0.359198224610370543_r8, 0.452493745081181279_r8, &
  0.547506254918818721_r8, 0.640801775389629457_r8, 0.729008388828613692_r8, 0.808938122201321878_r8, &
  0.877702204177501520_r8, 0.932815601193915878_r8, 0.972287511536616288_r8, 0.994700467495824966_r8 /)
REAL(r8), PARAMETER :: GL16_W(16) = (/ &
  0.013576229705877047_r8, 0.031126761969323946_r8, 0.047579255841246392_r8, 0.062314485627766936_r8, &
  0.074797994408288370_r8, 0.084578259697501269_r8, 0.091301707522461792_r8, 0.094725305227534249_r8, &
  0.094725305227534249_r8, 0.091301707522461792_r8, 0.084578259697501269_r8, 0.074797994408288370_r8, &
  0.062314485627766936_r8, 0.047579255841246392_r8, 0.031126761969323946_r8, 0.013576229705877047_r8 /)
!---
PUBLIC :: equil_bs_init, equil_bs_delete, equil_eval_profile, equil_solve_tracer_T, &
  equil_l2_project, equil_project_profiles, equil_volume_binning, equil_trace_surfaces, &
  equil_compute_bootstrap, equil_eval_diagnostics, equil_write_profile_table, &
  equil_cyl_coords, equil_grad_phi, equil_aa_init, equil_aa_step, equil_aa_delete
CONTAINS
!------------------------------------------------------------------------------
!> Convert 3D mesh point to cylindrical (R, phi, Z) for a given symmetry axis
!------------------------------------------------------------------------------
PURE SUBROUTINE equil_cyl_coords(pt, taxis, R, phi, Z)
REAL(r8), INTENT(in) :: pt(3)
INTEGER(i4), INTENT(in) :: taxis
REAL(r8), INTENT(out) :: R, phi, Z
SELECT CASE(taxis)
  CASE(1) ! NCSX: (x,y,z) = (Z,X,Y), revolved about x-axis
    Z   = pt(1)
    R   = SQRT(pt(2)**2 + pt(3)**2)
    phi = ATAN2(pt(3), pt(2))
  CASE(2) ! Revolved about y-axis: (x,y,z) = (Y,Z,X)
    Z   = pt(2)
    R   = SQRT(pt(3)**2 + pt(1)**2)
    phi = ATAN2(pt(1), pt(3))
  CASE DEFAULT ! Standard z-axis: (x,y,z) = (X,Y,Z)
    Z   = pt(3)
    R   = SQRT(pt(1)**2 + pt(2)**2)
    phi = ATAN2(pt(2), pt(1))
END SELECT
END SUBROUTINE equil_cyl_coords
!------------------------------------------------------------------------------
!> Exact contravariant toroidal angle gradient \f$ \nabla \phi \f$ in mesh coordinates
!------------------------------------------------------------------------------
PURE FUNCTION equil_grad_phi(pt, taxis) RESULT(gphi)
REAL(r8), INTENT(in) :: pt(3)
INTEGER(i4), INTENT(in) :: taxis
REAL(r8) :: gphi(3)
REAL(r8) :: r2
SELECT CASE(taxis)
  CASE(1)
    r2 = MAX(pt(2)**2 + pt(3)**2, 1.0d-30)
    gphi = (/ 0.0_r8, -pt(3)/r2, pt(2)/r2 /)
  CASE(2)
    r2 = MAX(pt(3)**2 + pt(1)**2, 1.0d-30)
    gphi = (/ pt(3)/r2, 0.0_r8, -pt(1)/r2 /)
  CASE DEFAULT
    r2 = MAX(pt(1)**2 + pt(2)**2, 1.0d-30)
    gphi = (/ -pt(2)/r2, pt(1)/r2, 0.0_r8 /)
END SELECT
END FUNCTION equil_grad_phi
!------------------------------------------------------------------------------
!> Convert cylindrical (R, phi, Z) back to 3D mesh coordinates
!------------------------------------------------------------------------------
PURE FUNCTION equil_mesh_pt(R, phi, Z, taxis) RESULT(pt)
REAL(r8), INTENT(in) :: R, phi, Z
INTEGER(i4), INTENT(in) :: taxis
REAL(r8) :: pt(3)
SELECT CASE(taxis)
  CASE(1)
    pt = (/ Z, R*COS(phi), R*SIN(phi) /)
  CASE(2)
    pt = (/ R*SIN(phi), Z, R*COS(phi) /)
  CASE DEFAULT
    pt = (/ R*COS(phi), R*SIN(phi), Z /)
END SELECT
END FUNCTION equil_mesh_pt
!------------------------------------------------------------------------------
!> Quintic C^2 smoothstep on [0, 1]
!------------------------------------------------------------------------------
PURE FUNCTION smoothstep5(x) RESULT(val)
REAL(r8), INTENT(in) :: x
REAL(r8) :: val, t
t = MIN(MAX(x, 0.0_r8), 1.0_r8)
val = t*t*t*(10.0_r8 + t*(-15.0_r8 + 6.0_r8*t))
END FUNCTION smoothstep5
!------------------------------------------------------------------------------
!> Allocate and initialize an @ref equil_bs_state container
!------------------------------------------------------------------------------
SUBROUTINE equil_bs_init(state, ns, ntr, nfp, taxis, helicity_N)
TYPE(equil_bs_state), INTENT(inout) :: state
INTEGER(i4), OPTIONAL, INTENT(in) :: ns, ntr, nfp, taxis, helicity_N
INTEGER(i4) :: j
IF(state%initialized)CALL equil_bs_delete(state)
IF(PRESENT(ns))state%ns = ns
IF(PRESENT(ntr))state%ntr = ntr
IF(PRESENT(nfp))state%nfp = nfp
IF(PRESENT(taxis))state%taxis = taxis
IF(PRESENT(helicity_N))state%helicity_N = helicity_N
ALLOCATE(state%s_grid(0:state%ns), state%V(0:state%ns), state%Phi_tor(0:state%ns), &
  state%psi_t(0:state%ns), state%I_cur(0:state%ns), state%B2_vol(0:state%ns), &
  state%JdotB_vol(0:state%ns), state%dV_dpsi(0:state%ns), state%ds_dpsi(0:state%ns), &
  state%iota(0:state%ns), state%eps(0:state%ns), state%ft(0:state%ns), &
  state%B2_avg(0:state%ns), state%Binv_avg(0:state%ns), state%G_booz(0:state%ns), &
  state%Gtilde(0:state%ns), state%qR(0:state%ns), state%conf_wt(0:state%ns), &
  state%nu_e_star(0:state%ns), state%nu_i_star(0:state%ns), state%jdotB_bs(0:state%ns), &
  state%lam_bs_new(0:state%ns), state%lam_bs(0:state%ns))
DO j = 0, state%ns
  state%s_grid(j) = REAL(j, r8) / REAL(state%ns, r8)
END DO
state%V = 0.0_r8; state%Phi_tor = 0.0_r8; state%psi_t = 0.0_r8; state%I_cur = 0.0_r8
state%B2_vol = 0.0_r8; state%JdotB_vol = 0.0_r8; state%dV_dpsi = 0.0_r8; state%ds_dpsi = 0.0_r8
state%iota = 0.0_r8; state%eps = 0.0_r8; state%ft = 0.0_r8; state%B2_avg = 0.0_r8
state%Binv_avg = 0.0_r8; state%G_booz = 0.0_r8; state%Gtilde = 0.0_r8; state%qR = 0.0_r8
state%conf_wt = 1.0_r8; state%nu_e_star = 0.0_r8; state%nu_i_star = 0.0_r8
state%jdotB_bs = 0.0_r8; state%lam_bs_new = 0.0_r8; state%lam_bs = 0.0_r8
ALLOCATE(state%tr_rstart(state%ntr), state%tr_sbar(state%ntr), state%tr_sstd(state%ntr), &
  state%tr_iota(state%ntr), state%tr_eps(state%ntr), state%tr_ft(state%ntr), &
  state%tr_B2(state%ntr), state%tr_Binv(state%ntr), state%tr_Bmin(state%ntr), &
  state%tr_Bmax(state%ntr), state%tr_good(state%ntr))
state%tr_rstart = 0.0_r8; state%tr_sbar = 0.0_r8; state%tr_sstd = 0.0_r8
state%tr_iota = 0.0_r8; state%tr_eps = 0.0_r8; state%tr_ft = 0.0_r8
state%tr_B2 = 0.0_r8; state%tr_Binv = 0.0_r8; state%tr_Bmin = 0.0_r8; state%tr_Bmax = 0.0_r8
state%tr_good = .FALSE.
ALLOCATE(state%r_ax_phi(state%nphi_ax), state%z_ax_phi(state%nphi_ax))
state%r_ax_phi = 0.0_r8; state%z_ax_phi = 0.0_r8
state%initialized = .TRUE.
END SUBROUTINE equil_bs_init
!------------------------------------------------------------------------------
!> Deallocate an @ref equil_bs_state container
!------------------------------------------------------------------------------
SUBROUTINE equil_bs_delete(state)
TYPE(equil_bs_state), INTENT(inout) :: state
IF(.NOT.state%initialized)RETURN
DEALLOCATE(state%s_grid, state%V, state%Phi_tor, state%psi_t, state%I_cur, state%B2_vol, &
  state%JdotB_vol, state%dV_dpsi, state%ds_dpsi, state%iota, state%eps, state%ft, &
  state%B2_avg, state%Binv_avg, state%G_booz, state%Gtilde, state%qR, state%conf_wt, &
  state%nu_e_star, state%nu_i_star, state%jdotB_bs, state%lam_bs_new, state%lam_bs)
DEALLOCATE(state%tr_rstart, state%tr_sbar, state%tr_sstd, state%tr_iota, state%tr_eps, &
  state%tr_ft, state%tr_B2, state%tr_Binv, state%tr_Bmin, state%tr_Bmax, state%tr_good)
DEALLOCATE(state%r_ax_phi, state%z_ax_phi)
state%initialized = .FALSE.
END SUBROUTINE equil_bs_delete
!------------------------------------------------------------------------------
!> Evaluate kinetic profiles and their derivatives with respect to \f$ s = \hat{T} \in [0, 1] \f$
!------------------------------------------------------------------------------
PURE SUBROUTINE equil_eval_profile(spec, s_in, Te, Ti, ne, ni, dTe_ds, dTi_ds, dne_ds, dni_ds, p, dp_ds)
TYPE(equil_profile_spec), INTENT(in) :: spec
REAL(r8), INTENT(in) :: s_in
REAL(r8), INTENT(out) :: Te, Ti, ne, ni, dTe_ds, dTi_ds, dne_ds, dni_ds, p, dp_ds
REAL(r8) :: s, oms, T0_eff, Te_edge_eff, dT_span, p_p1, dp_p1, aT, g_T, dg_T
s = MIN(MAX(s_in, 0.0_r8), 1.0_r8)
oms = MAX(1.0_r8 - s, 0.0_r8)
T0_eff = spec%T0 * spec%p_scale
Te_edge_eff = spec%T_edge * MIN(spec%p_scale, 1.0_r8)
IF(Te_edge_eff >= T0_eff)Te_edge_eff = 0.05_r8 * T0_eff
dT_span = T0_eff - Te_edge_eff
SELECT CASE(spec%prof_type)
  CASE(1) ! P1: Smooth edge, flat n, T = T_edge + (T0 - T_edge)*(1 - s)^2
    ne = spec%n0
    dne_ds = 0.0_r8
    Te = Te_edge_eff + dT_span * (oms**2)
    dTe_ds = -2.0_r8 * dT_span * oms
    ni = ne
    dni_ds = dne_ds
    Ti = Te
    dTi_ds = dTe_ds
  CASE(2) ! P2: Landreman 2022 / Saxena QA_Case2: broad n(1-s^5), linear T(1-s)
    ne = spec%n_edge + (spec%n0 - spec%n_edge) * (1.0_r8 - s**5)
    dne_ds = -5.0_r8 * (spec%n0 - spec%n_edge) * (s**4)
    Te = Te_edge_eff + dT_span * oms
    dTe_ds = -dT_span
    ni = ne
    dni_ds = dne_ds
    Ti = Te
    dTi_ds = dTe_ds
  CASE(3) ! P3: Exact same p(s) as P1, but split into steeper n and flatter T
    ! p_P1(s) = 2 * n0 * e * [T_edge + (T0 - T_edge)*(1-s)^2]
    p_p1  = 2.0_r8 * spec%n0 * elec_charge * (Te_edge_eff + dT_span * (oms**2))
    dp_p1 = 2.0_r8 * spec%n0 * elec_charge * (-2.0_r8 * dT_span * oms)
    aT = spec%alpha_T
    ! Smoothly regularize (1-s)^aT near s=1 (eps_s = 1e-4) so dT/ds is finite at s=1
    g_T  = ((oms + 1.0d-4)**aT - (1.0d-4)**aT) / ((1.0_r8 + 1.0d-4)**aT - (1.0d-4)**aT)
    dg_T = -aT * ((oms + 1.0d-4)**(aT - 1.0_r8)) / ((1.0_r8 + 1.0d-4)**aT - (1.0d-4)**aT)
    Te = Te_edge_eff + dT_span * g_T
    dTe_ds = dT_span * dg_T
    ne = p_p1 / (2.0_r8 * elec_charge * Te)
    dne_ds = (dp_p1 / (2.0_r8 * elec_charge) - ne * dTe_ds) / Te
    ni = ne
    dni_ds = dne_ds
    Ti = Te
    dTi_ds = dTe_ds
  CASE DEFAULT
    ne = spec%n0; dne_ds = 0.0_r8
    Te = Te_edge_eff + dT_span * (oms**2); dTe_ds = -2.0_r8 * dT_span * oms
    ni = ne; dni_ds = dne_ds; Ti = Te; dTi_ds = dTe_ds
END SELECT
p = elec_charge * (ne * Te + ni * Ti)
dp_ds = elec_charge * (dne_ds * Te + ne * dTe_ds + dni_ds * Ti + ni * dTi_ds)
END SUBROUTINE equil_eval_profile
!------------------------------------------------------------------------------
!> Piece-wise linear interpolation on uniform grid s_grid(0:ns) = j/ns
!------------------------------------------------------------------------------
PURE FUNCTION eval_1d_uniform(ns, y, s_in) RESULT(val)
INTEGER(i4), INTENT(in) :: ns
REAL(r8), INTENT(in) :: y(0:ns)
REAL(r8), INTENT(in) :: s_in
REAL(r8) :: val, s, x, frac
INTEGER(i4) :: idx
s = MIN(MAX(s_in, 0.0_r8), 1.0_r8)
x = s * REAL(ns, r8)
idx = MIN(MAX(INT(FLOOR(x), i4), 0_i4), ns - 1_i4)
frac = x - REAL(idx, r8)
val = (1.0_r8 - frac) * y(idx) + frac * y(idx + 1)
END FUNCTION eval_1d_uniform
!------------------------------------------------------------------------------
!> Interpolator callback for projecting p(s) or mu0*lam_bs(s) onto Lagrange FE
!------------------------------------------------------------------------------
SUBROUTINE s_table_interp_apply(self, cell, f, gop, val)
CLASS(s_table_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: Tval(1), s, Te, Ti, ne, ni, dTe, dTi, dne, dni, p, dp
CALL self%oft_lag_rinterp%interp(cell, f, gop, Tval)
s = 1.0_r8 - (Tval(1) - self%T_wall) / MAX(self%T_max - self%T_wall, 1.0d-30)
s = MIN(MAX(s, 0.0_r8), 1.0_r8)
IF(self%mode == 1)THEN
  CALL equil_eval_profile(self%spec, s, Te, Ti, ne, ni, dTe, dTi, dne, dni, p, dp)
  val(1) = p
ELSE
  val(1) = mu0 * eval_1d_uniform(self%ns, self%y_grid, s)
END IF
END SUBROUTINE s_table_interp_apply
!------------------------------------------------------------------------------
!> Interpolator callback for projecting |B| onto scalar Lagrange FE
!------------------------------------------------------------------------------
SUBROUTINE bmag_interp_apply(self, cell, f, gop, val)
CLASS(bmag_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: Bvec(3)
CALL self%B_interp%interp(cell, f, gop, Bvec)
val(1) = SQRT(SUM(Bvec**2))
END SUBROUTINE bmag_interp_apply
!------------------------------------------------------------------------------
!> Solve frozen-B steady anisotropic heat equation for flux-surface tracer T
!!
!! Solves \f$ -\nabla\cdot[( (1-\epsilon_\perp)\hat{\mathbf{b}}\hat{\mathbf{b}}
!! + \epsilon_\perp \mathbf{I})\nabla T] = 1 \f$ with \f$ T = 0 \f$ on the boundary,
!! returning the Lagrange vector `T_vec` and its global maximum `T_max_out`.
!------------------------------------------------------------------------------
SUBROUTINE equil_solve_tracer_T(ml_lag, B_interp, T_vec, perp_ratio, T_max_out, rel_res_out)
TYPE(oft_ml_fem_type), INTENT(inout) :: ml_lag
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(oft_vector), INTENT(inout) :: T_vec
REAL(r8), INTENT(in) :: perp_ratio
REAL(r8), INTENT(out) :: T_max_out
REAL(r8), OPTIONAL, INTENT(out) :: rel_res_out
INTEGER(i4) :: i, ierr
REAL(r8) :: rhs_norm, res_norm, tmax_loc
REAL(r8), POINTER :: vals(:)
CLASS(oft_vector), POINTER :: ones, rhs
CLASS(oft_matrix), POINTER :: mop, pdop
CLASS(oft_afem_type), POINTER :: lag_rep
CLASS(oft_solver), POINTER :: cg_sol, bj_pre
DEBUG_STACK_PUSH
lag_rep => ml_lag%current_level
NULLIFY(mop, pdop, vals, cg_sol, bj_pre)
CALL ml_lag%vec_create(ones)
CALL ml_lag%vec_create(rhs)
CALL ones%set(1.0_r8)
CALL oft_lag_getmop(lag_rep, mop, 'none')
CALL mop%apply(ones, rhs)
CALL oft_lag_getpdop(lag_rep, pdop, B_interp, 'zerob', perp=perp_ratio)
!--- Zero Dirichlet boundary entries in RHS and initial guess
CALL rhs%get_local(vals)
DO i = 1, lag_rep%ne
  IF(lag_rep%global%gbe(i))vals(i) = 0.0_r8
END DO
CALL rhs%restore_local(vals)
DEALLOCATE(vals)
CALL T_vec%set(0.0_r8)
rhs_norm = SQRT(rhs%dot(rhs))
!--- Solve SPD anisotropic heat system with Block-Jacobi LU preconditioned CG
CALL create_cg_solver(cg_sol)
CALL create_bjacobi_pre(bj_pre, 1)
cg_sol%A => pdop
bj_pre%A => pdop
cg_sol%pre => bj_pre
cg_sol%its = 2000
cg_sol%atol = MAX(1.0d-12 * rhs_norm, 1.0d-15)
cg_sol%rtol = 1.0d-12
cg_sol%pm = .FALSE.
CALL cg_sol%apply(T_vec, rhs)
res_norm = SQRT(rhs%dot(rhs))
IF(PRESENT(rel_res_out))rel_res_out = res_norm / MAX(rhs_norm, 1.0d-30)
!--- Compute global maximum of T
CALL T_vec%get_local(vals)
tmax_loc = MAXVAL(vals)
DEALLOCATE(vals)
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(tmax_loc, T_max_out, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#else
T_max_out = tmax_loc
#endif
!--- Clean up
CALL cg_sol%delete(); DEALLOCATE(cg_sol)
CALL bj_pre%delete(); DEALLOCATE(bj_pre)
CALL pdop%delete(); DEALLOCATE(pdop)
CALL mop%delete(); DEALLOCATE(mop)
CALL ones%delete(); DEALLOCATE(ones)
CALL rhs%delete(); DEALLOCATE(rhs)
DEBUG_STACK_POP
END SUBROUTINE equil_solve_tracer_T
!------------------------------------------------------------------------------
!> L2-project a scalar fem_interp onto a scalar Lagrange FE coefficient vector
!!
!! Computes \f$ b_i = \int \phi_i f\,dV \f$ via \ref oft_lag_operators::oft_lag_project
!! and solves \f$ M u = b \f$ using diagonally preconditioned CG.
!------------------------------------------------------------------------------
SUBROUTINE equil_l2_project(lag_rep, field, u_vec)
CLASS(oft_afem_type), INTENT(inout) :: lag_rep
CLASS(fem_interp), INTENT(inout) :: field
CLASS(oft_vector), INTENT(inout) :: u_vec
CLASS(oft_vector), POINTER :: rhs
CLASS(oft_matrix), POINTER :: mop
CLASS(oft_solver), POINTER :: cg_sol, diag_pre
REAL(r8) :: rhs_norm
DEBUG_STACK_PUSH
NULLIFY(rhs, mop, cg_sol, diag_pre)
CALL lag_rep%vec_create(rhs)
CALL oft_lag_project(lag_rep, field, rhs)
rhs_norm = SQRT(rhs%dot(rhs))
IF(rhs_norm < 1.0d-30)THEN
  CALL u_vec%set(0.0_r8)
  CALL rhs%delete(); DEALLOCATE(rhs)
  DEBUG_STACK_POP
  RETURN
END IF
CALL oft_lag_getmop(lag_rep, mop, 'none')
CALL create_cg_solver(cg_sol)
CALL create_diag_pre(diag_pre)
cg_sol%A => mop
cg_sol%pre => diag_pre
diag_pre%A => mop
cg_sol%its = 500
cg_sol%atol = MAX(1.0d-13 * rhs_norm, 1.0d-30)
cg_sol%rtol = 1.0d-12
cg_sol%pm = .FALSE.
CALL u_vec%set(0.0_r8)
CALL cg_sol%apply(u_vec, rhs)
CALL cg_sol%delete(); DEALLOCATE(cg_sol)
CALL diag_pre%delete(); DEALLOCATE(diag_pre)
CALL mop%delete(); DEALLOCATE(mop)
CALL rhs%delete(); DEALLOCATE(rhs)
DEBUG_STACK_POP
END SUBROUTINE equil_l2_project
!------------------------------------------------------------------------------
!> Project prescribed pressure p(s) [Pa] and/or bootstrap drive mu0*lam_bs(s) [1/m]
!! onto scalar Lagrange FE vectors from flux-surface tracer T_vec
!------------------------------------------------------------------------------
SUBROUTINE equil_project_profiles(lag_rep, T_vec, T_max, T_wall, spec, p_vec, state, lam_mu_vec)
CLASS(oft_afem_type), INTENT(inout) :: lag_rep
CLASS(oft_vector), TARGET, INTENT(inout) :: T_vec
REAL(r8), INTENT(in) :: T_max, T_wall
TYPE(equil_profile_spec), INTENT(in) :: spec
CLASS(oft_vector), OPTIONAL, INTENT(inout) :: p_vec
TYPE(equil_bs_state), OPTIONAL, TARGET, INTENT(in) :: state
CLASS(oft_vector), OPTIONAL, INTENT(inout) :: lam_mu_vec
TYPE(s_table_interp) :: interp_obj
DEBUG_STACK_PUSH
interp_obj%u => T_vec
interp_obj%T_max = T_max
interp_obj%T_wall = T_wall
interp_obj%spec = spec
CALL interp_obj%setup(lag_rep)
IF(PRESENT(p_vec))THEN
  interp_obj%mode = 1
  CALL equil_l2_project(lag_rep, interp_obj, p_vec)
END IF
IF(PRESENT(lam_mu_vec).AND.PRESENT(state))THEN
  interp_obj%mode = 2
  interp_obj%ns = state%ns
  interp_obj%s_grid => state%s_grid
  interp_obj%y_grid => state%lam_bs
  CALL equil_l2_project(lag_rep, interp_obj, lam_mu_vec)
END IF
CALL interp_obj%delete()
DEBUG_STACK_POP
END SUBROUTINE equil_project_profiles
!------------------------------------------------------------------------------
!> Apply 3-point binomial smoothing (with endpoint preservation) k_pass times
!------------------------------------------------------------------------------
PURE SUBROUTINE smooth_1d(n, y, k_pass)
INTEGER(i4), INTENT(in) :: n, k_pass
REAL(r8), INTENT(inout) :: y(0:n)
REAL(r8) :: tmp(0:n)
INTEGER(i4) :: k, j
DO k = 1, k_pass
  tmp(0) = y(0)
  tmp(n) = y(n)
  DO j = 1, n - 1
    tmp(j) = 0.25_r8 * y(j - 1) + 0.5_r8 * y(j) + 0.25_r8 * y(j + 1)
  END DO
  y = tmp
END DO
END SUBROUTINE smooth_1d
!------------------------------------------------------------------------------
!> Step 1: Single-pass 3D volume binning for V(s), Psi_t(s), I(s), V'(psi_t), ds/dpsi_t
!!
!! Loops once over all local cells and quadrature points, accumulates differential
!! bin integrals, performs one MPI_ALLREDUCE, and computes monotone cumulative
!! profiles and island-safe derivatives.
!------------------------------------------------------------------------------
SUBROUTINE equil_volume_binning(mesh, B_interp, J_interp, T_interp, T_max, T_wall, state, quad_order)
CLASS(oft_mesh), INTENT(in) :: mesh
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(fem_interp), INTENT(inout) :: J_interp
CLASS(fem_interp), INTENT(inout) :: T_interp
REAL(r8), INTENT(in) :: T_max, T_wall
TYPE(equil_bs_state), INTENT(inout) :: state
INTEGER(i4), OPTIONAL, INTENT(in) :: quad_order
INTEGER(i4) :: i, m, b, j, ns, qord, ierr
REAL(r8) :: det, vol, goptmp(3,4), pt(3), gphi(3), Bval(3), Jval(3), Tval(1)
REAL(r8) :: s, dphi_per, nfp_r, dV_full, b2, dpsi, ds_step, dV_loc
REAL(r8), ALLOCATABLE :: bins_loc(:,:), bins_glob(:,:)
REAL(r8), ALLOCATABLE :: V_sm(:), psi_sm(:), dV_ds(:), dpsi_ds(:)
LOGICAL :: curved
TYPE(oft_quad_type) :: quad
DEBUG_STACK_PUSH
ns = state%ns
qord = 6
IF(PRESENT(quad_order))qord = quad_order
CALL mesh%quad_rule(qord, quad)
nfp_r = REAL(state%nfp, r8)
dphi_per = 2.0_r8 * pi / nfp_r
ALLOCATE(bins_loc(5, ns), bins_glob(5, ns))
bins_loc = 0.0_r8
DO i = 1, mesh%nc
  curved = cell_is_curved(mesh, i)
  IF(.NOT.curved)CALL mesh%jacobian(i, quad%pts(:,1), goptmp, vol)
  DO m = 1, quad%np
    IF(curved)CALL mesh%jacobian(i, quad%pts(:,m), goptmp, vol)
    det = vol * quad%wts(m)
    pt = mesh%log2phys(i, quad%pts(:,m))
    gphi = equil_grad_phi(pt, state%taxis)
    CALL B_interp%interp(i, quad%pts(:,m), goptmp, Bval)
    CALL J_interp%interp(i, quad%pts(:,m), goptmp, Jval)
    CALL T_interp%interp(i, quad%pts(:,m), goptmp, Tval)
    s = 1.0_r8 - (Tval(1) - T_wall) / MAX(T_max - T_wall, 1.0d-30)
    s = MIN(MAX(s, 0.0_r8), 1.0_r8)
    b = MIN(MAX(INT(FLOOR(s * REAL(ns, r8)), i4) + 1_i4, 1_i4), ns)
    dV_full = nfp_r * det
    b2 = SUM(Bval**2)
    bins_loc(1, b) = bins_loc(1, b) + dV_full
    bins_loc(2, b) = bins_loc(2, b) + DOT_PRODUCT(Bval, gphi) * det / dphi_per
    bins_loc(3, b) = bins_loc(3, b) + DOT_PRODUCT(Jval, gphi) * det / (2.0_r8 * pi * dphi_per)
    bins_loc(4, b) = bins_loc(4, b) + b2 * dV_full
    bins_loc(5, b) = bins_loc(5, b) + (DOT_PRODUCT(Jval, Bval) / mu0) * dV_full
  END DO
END DO
CALL quad%delete()
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(bins_loc, bins_glob, 5 * ns, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
bins_glob = bins_loc
#endif
!--- Cumulative profiles
state%V(0) = 0.0_r8
state%Phi_tor(0) = 0.0_r8
state%I_cur(0) = 0.0_r8
state%B2_vol(0) = 0.0_r8
state%JdotB_vol(0) = 0.0_r8
DO b = 1, ns
  state%V(b)       = state%V(b - 1)       + bins_glob(1, b)
  state%Phi_tor(b) = state%Phi_tor(b - 1) + bins_glob(2, b)
  state%I_cur(b)   = state%I_cur(b - 1)   + bins_glob(3, b)
  IF(bins_glob(1, b) > 1.0d-20)THEN
    state%B2_vol(b)    = bins_glob(4, b) / bins_glob(1, b)
    state%JdotB_vol(b) = bins_glob(5, b) / bins_glob(1, b)
  ELSE
    state%B2_vol(b)    = state%B2_vol(b - 1)
    state%JdotB_vol(b) = state%JdotB_vol(b - 1)
  END IF
END DO
state%B2_vol(0) = state%B2_vol(1)
state%JdotB_vol(0) = state%JdotB_vol(1)
state%V_tot = state%V(ns)
state%Phi_t = state%Phi_tor(ns)
state%s_B_sign = SIGN(1.0_r8, state%Phi_t)
IF(ABS(state%Phi_t) < 1.0d-30)state%s_B_sign = 1.0_r8
state%I_tor_tot = (2.0_r8 * pi / mu0) * state%I_cur(ns)
state%E_mag = SUM(bins_glob(4, :)) / (2.0_r8 * mu0)
!--- Unsigned toroidal flux psi_t = |Phi_tor| / (2*pi), enforced monotone
DO j = 0, ns
  state%psi_t(j) = MAX(state%s_B_sign * state%Phi_tor(j) / (2.0_r8 * pi), 0.0_r8)
  IF(j > 0)state%psi_t(j) = MAX(state%psi_t(j), state%psi_t(j - 1))
END DO
!--- Smooth cumulative V(s) and psi_t(s) gently before differentiation
ALLOCATE(V_sm(0:ns), psi_sm(0:ns), dV_ds(0:ns), dpsi_ds(0:ns))
V_sm = state%V
psi_sm = state%psi_t
CALL smooth_1d(ns, V_sm, 3)
CALL smooth_1d(ns, psi_sm, 3)
DO j = 1, ns
  V_sm(j)   = MAX(V_sm(j), V_sm(j - 1))
  psi_sm(j) = MAX(psi_sm(j), psi_sm(j - 1))
END DO
ds_step = 1.0_r8 / REAL(ns, r8)
DO j = 0, ns
  IF(j == 0)THEN
    dV_ds(j)   = (V_sm(1) - V_sm(0)) / ds_step
    dpsi_ds(j) = (psi_sm(1) - psi_sm(0)) / ds_step
  ELSE IF(j == ns)THEN
    dV_ds(j)   = (V_sm(ns) - V_sm(ns - 1)) / ds_step
    dpsi_ds(j) = (psi_sm(ns) - psi_sm(ns - 1)) / ds_step
  ELSE
    dV_ds(j)   = (V_sm(j + 1) - V_sm(j - 1)) / (2.0_r8 * ds_step)
    dpsi_ds(j) = (psi_sm(j + 1) - psi_sm(j - 1)) / (2.0_r8 * ds_step)
  END IF
END DO
!--- V'(psi_t) and island-safe ds/dpsi_t
DO j = 0, ns
  IF(j == 0)THEN
    dpsi   = psi_sm(1) - psi_sm(0)
    dV_loc = V_sm(1) - V_sm(0)
  ELSE IF(j == ns)THEN
    dpsi   = psi_sm(ns) - psi_sm(ns - 1)
    dV_loc = V_sm(ns) - V_sm(ns - 1)
  ELSE
    dpsi   = psi_sm(j + 1) - psi_sm(j - 1)
    dV_loc = V_sm(j + 1) - V_sm(j - 1)
  END IF
  IF(dpsi > 1.0d-12 * state%psi_t(ns))THEN
    state%dV_dpsi(j) = dV_loc / dpsi
    IF(j == 0 .OR. j == ns)THEN
      state%ds_dpsi(j) = ds_step / dpsi
    ELSE
      state%ds_dpsi(j) = (2.0_r8 * ds_step) / dpsi
    END IF
  ELSE
    state%dV_dpsi(j) = state%V_tot / MAX(state%psi_t(ns), 1.0d-30)
    state%ds_dpsi(j) = 0.0_r8
  END IF
END DO
!--- Guard against spurious spike in ds_dpsi if a bin had very tiny dpsi; cap at 5 / psi_LCFS
DO j = 0, ns
  state%ds_dpsi(j) = MIN(state%ds_dpsi(j), 5.0_r8 / MAX(state%psi_t(ns), 1.0d-30))
END DO
CALL smooth_1d(ns, state%dV_dpsi, 2)
CALL smooth_1d(ns, state%ds_dpsi, 2)
DEALLOCATE(bins_loc, bins_glob, V_sm, psi_sm, dV_ds, dpsi_ds)
DEBUG_STACK_POP
END SUBROUTINE equil_volume_binning
!------------------------------------------------------------------------------
!> Locate magnetic axis at phi=0 from T_max and trace 3D axis curve R_ax(phi), Z_ax(phi)
!------------------------------------------------------------------------------
SUBROUTINE equil_find_mag_axis(ml_mesh, B_interp, T_interp, T_max, T_wall, state)
TYPE(multigrid_mesh), TARGET, INTENT(inout) :: ml_mesh
CLASS(fem_interp), TARGET, INTENT(inout) :: B_interp
CLASS(fem_interp), INTENT(inout) :: T_interp
REAL(r8), INTENT(in) :: T_max, T_wall
TYPE(equil_bs_state), INTENT(inout) :: state
INTEGER(i4) :: i, m, k, nphi, ierr, cell, cell_loc, owner, round, max_rounds
INTEGER(i4), ALLOCATABLE :: base_to_loc(:)
REAL(r8) :: goptmp(3,4), vol, pt(3), R, phi, Z, Tval(1), best_loc(4), best_glob(4)
REAL(r8) :: dphi_per, phi_lo, phi_w, frac, pt_start(3), f(4), fmin, fmax, amap(3,4)
REAL(r8) :: send_buf(6), glob_buf(6), Bval(3)
REAL(r8), ALLOCATABLE :: r_sum(:), z_sum(:), w_sum(:), r_glob(:), z_glob(:), w_glob(:)
LOGICAL :: found_phi0, active, wrapped
CLASS(oft_mesh), POINTER :: mesh, base_mesh
TYPE(oft_tracer_rk), TARGET :: tr
TYPE(oft_quad_type) :: quad
DEBUG_STACK_PUSH
mesh => ml_mesh%mesh
IF(ml_mesh%nbase < ml_mesh%mgdim)THEN
  base_mesh => ml_mesh%meshes(ml_mesh%nbase)
  ALLOCATE(base_to_loc(base_mesh%nc))
  base_to_loc = 0
  IF(ml_mesh%mgdim == ml_mesh%nbase + 1)THEN
    DO i = 1, mesh%nc
      k = INT(mesh%global%lc(i), i4)
      IF(k >= 1 .AND. k <= base_mesh%nc)base_to_loc(k) = i
    END DO
  END IF
ELSE
  base_mesh => ml_mesh%mesh
END IF
nphi = state%nphi_ax
dphi_per = 2.0_r8 * pi / REAL(state%nfp, r8)
phi_lo = -0.5_r8 * dphi_per
!--- Step A: Find quadrature point with maximum T near phi = 0 (within 0.08 rad)
CALL mesh%quad_rule(4, quad)
best_loc = (/ -1.0d30, 0.0_r8, 0.0_r8, 0.0_r8 /)
DO i = 1, mesh%nc
  CALL mesh%jacobian(i, quad%pts(:,1), goptmp, vol)
  DO m = 1, quad%np
    pt = mesh%log2phys(i, quad%pts(:,m))
    CALL equil_cyl_coords(pt, state%taxis, R, phi, Z)
    IF(ABS(phi) > 0.08_r8)CYCLE
    CALL T_interp%interp(i, quad%pts(:,m), goptmp, Tval)
    IF(Tval(1) > best_loc(1))THEN
      best_loc(1) = Tval(1)
      best_loc(2) = R
      best_loc(3) = Z
      best_loc(4) = phi
    END IF
  END DO
END DO
CALL quad%delete()
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(best_loc(1), best_glob(1), 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
IF(best_loc(1) >= best_glob(1) - 1.0d-14 * MAX(ABS(best_glob(1)), 1.0_r8))THEN
  best_loc(1) = 1.0_r8
ELSE
  best_loc = 0.0_r8
END IF
CALL MPI_ALLREDUCE(best_loc, best_glob, 4, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
state%R_ax0 = best_glob(2) / MAX(best_glob(1), 1.0_r8)
state%Z_ax0 = best_glob(3) / MAX(best_glob(1), 1.0_r8)
#else
state%R_ax0 = best_loc(2)
state%Z_ax0 = best_loc(3)
#endif
!--- Step B: 2-pass field-line trace (Pass 1 refines (R_ax0,Z_ax0) from phi=0 crossings;
!--- Pass 2 traces from the refined axis to build the 3D axis curve (R_ax(phi), Z_ax(phi)))
ALLOCATE(r_sum(nphi), z_sum(nphi), w_sum(nphi), r_glob(nphi), z_glob(nphi), w_glob(nphi))
DO m = 1, 2
  r_sum = 0.0_r8; z_sum = 0.0_r8; w_sum = 0.0_r8
  pt_start = equil_mesh_pt(state%R_ax0, 0.0_r8, state%Z_ax0, state%taxis)
  tr%ml_mesh => ml_mesh
  tr%B => B_interp
  tr%neq = 3
  tr%tol = 1.0d-7
  tr%maxsteps = 30000
  tr%maxtrans = 1000
  CALL tr%setup(pt_start, init=.TRUE.)
  active = .TRUE.
  max_rounds = 400
  DO round = 1, max_rounds
    IF(.NOT.active)EXIT
    pt = tr%y(1:3)
    IF(mesh%periodic%nper > 0)THEN
      wrapped = mesh_periodic_wrap(mesh, pt, amap)
      IF(wrapped)CALL tr%apply_map(amap)
    END IF
    cell = 0
    CALL mesh_findcell(base_mesh, cell, tr%y(1:3), f)
    fmin = MINVAL(f); fmax = MAXVAL(f)
    IF(cell == 0 .OR. fmax > 1.0_r8 + 1.0d-2 .OR. fmin < -1.0d-2)THEN
      active = .FALSE.
      EXIT
    END IF
    IF(ml_mesh%nbase < ml_mesh%mgdim)THEN
      owner = ml_mesh%meshes(ml_mesh%nbase + 1)%base%lcpart(cell) - 1
    ELSE
      owner = oft_env%rank
    END IF
    send_buf = 0.0_r8
    IF(owner == oft_env%rank)THEN
      cell_loc = 0
      IF(ALLOCATED(base_to_loc))THEN
        cell_loc = base_to_loc(cell)
      ELSE
        cell_loc = cell
      END IF
      CALL tr%setup(tr%y, cell=cell_loc)
      IF(tr%cell == 0 .AND. cell_loc > 0)CALL tr%setup(tr%y, cell=0)
      IF(tr%cell == 0)THEN
        active = .FALSE.
      ELSE
        DO WHILE(tr%nsteps < 12000)
          CALL tr%step()
          IF(tr%cell /= 0 .AND. tr%estatus == 0)THEN
            CALL equil_cyl_coords(tr%y(1:3), state%taxis, R, phi, Z)
            phi_w = MODULO(phi - phi_lo, dphi_per)
            k = MIN(MAX(INT(FLOOR(phi_w / dphi_per * REAL(nphi, r8)), i4) + 1_i4, 1_i4), nphi)
            r_sum(k) = r_sum(k) + R
            z_sum(k) = z_sum(k) + Z
            w_sum(k) = w_sum(k) + 1.0_r8
          END IF
          IF(tr%cell == 0 .OR. tr%estatus /= 0)EXIT
        END DO
      END IF
      send_buf(1:3) = tr%y(1:3)
      send_buf(4) = tr%t
      send_buf(5) = tr%h
      send_buf(6) = REAL(tr%nsteps, r8)
      IF(tr%estatus /= 0 .OR. tr%nsteps >= 12000 .OR. .NOT.active)send_buf(6) = -1.0_r8
    END IF
#ifdef HAVE_MPI
    CALL MPI_ALLREDUCE(send_buf, glob_buf, 6, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
    glob_buf = send_buf
#endif
    IF(glob_buf(6) < 0.0_r8)THEN
      active = .FALSE.
    ELSE
      tr%y(1:3) = glob_buf(1:3)
      tr%t = glob_buf(4)
      tr%h = glob_buf(5)
      tr%nsteps = NINT(glob_buf(6), i4)
    END IF
  END DO
  CALL tr%delete()
#ifdef HAVE_MPI
  CALL MPI_ALLREDUCE(r_sum, r_glob, nphi, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
  CALL MPI_ALLREDUCE(z_sum, z_glob, nphi, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
  CALL MPI_ALLREDUCE(w_sum, w_glob, nphi, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
  r_glob = r_sum; z_glob = z_sum; w_glob = w_sum
#endif
  DO k = 1, nphi
    IF(w_glob(k) > 0.5_r8)THEN
      state%r_ax_phi(k) = r_glob(k) / w_glob(k)
      state%z_ax_phi(k) = z_glob(k) / w_glob(k)
    ELSE
      state%r_ax_phi(k) = state%R_ax0
      state%z_ax_phi(k) = state%Z_ax0
    END IF
  END DO
  k = nphi / 2
  IF(w_glob(k) > 0.5_r8 .AND. w_glob(k + 1) > 0.5_r8)THEN
    state%R_ax0 = 0.5_r8 * (state%r_ax_phi(k) + state%r_ax_phi(k + 1))
    state%Z_ax0 = 0.5_r8 * (state%z_ax_phi(k) + state%z_ax_phi(k + 1))
  END IF
END DO
!--- Find outboard boundary R_out0 along (R, phi=0, Z_ax0) on base_mesh
R = state%R_ax0
DO i = 1, 200
  pt = equil_mesh_pt(R + 0.01_r8, 0.0_r8, state%Z_ax0, state%taxis)
  cell = 0
  CALL mesh_findcell(base_mesh, cell, pt, f)
  IF(cell == 0 .OR. MAXVAL(f) > 1.0_r8 + 1.0d-4 .OR. MINVAL(f) < -1.0d-4)EXIT
  R = R + 0.01_r8
END DO
!--- Bisect the last 0.01 m interval to 1e-4 m
frac = 0.01_r8
DO i = 1, 8
  frac = 0.5_r8 * frac
  pt = equil_mesh_pt(R + frac, 0.0_r8, state%Z_ax0, state%taxis)
  cell = 0
  CALL mesh_findcell(base_mesh, cell, pt, f)
  IF(cell /= 0 .AND. MAXVAL(f) <= 1.0_r8 + 1.0d-4 .AND. MINVAL(f) >= -1.0d-4)R = R + frac
END DO
state%R_out0 = R
DEALLOCATE(r_sum, z_sum, w_sum, r_glob, z_glob, w_glob)
IF(ALLOCATED(base_to_loc))DEALLOCATE(base_to_loc)
DEBUG_STACK_POP
END SUBROUTINE equil_find_mag_axis
!------------------------------------------------------------------------------
!> Interpolate magnetic axis (R_ax, Z_ax) at toroidal angle phi on periodic table
!------------------------------------------------------------------------------
PURE SUBROUTINE eval_mag_axis(state, phi, r_ax, z_ax)
TYPE(equil_bs_state), INTENT(in) :: state
REAL(r8), INTENT(in) :: phi
REAL(r8), INTENT(out) :: r_ax, z_ax
REAL(r8) :: dphi_per, phi_lo, x, frac
INTEGER(i4) :: nphi, k1, k2
nphi = state%nphi_ax
dphi_per = 2.0_r8 * pi / REAL(state%nfp, r8)
phi_lo = -0.5_r8 * dphi_per
x = MODULO(phi - phi_lo, dphi_per) / dphi_per * REAL(nphi, r8) - 0.5_r8
k1 = MODULO(INT(FLOOR(x), i4), nphi) + 1_i4
k2 = MODULO(k1, nphi) + 1_i4
frac = x - FLOOR(x)
r_ax = (1.0_r8 - frac) * state%r_ax_phi(k1) + frac * state%r_ax_phi(k2)
z_ax = (1.0_r8 - frac) * state%z_ax_phi(k1) + frac * state%z_ax_phi(k2)
END SUBROUTINE eval_mag_axis
!------------------------------------------------------------------------------
!> Step 2: Parallel periodic field-line tracing for iota, eps, f_t, <B^2>, <1/B>, Poincare
!!
!! Traces `state%ntr` field lines simultaneously across all MPI ranks using
!! synchronous round transfers (no OpenMP oversubscription). Accumulates exact
!! \f$ dl/B = ds \f$ weighted flux-surface averages and exact 16-point Gauss-Legendre
!! trapped-particle fractions using the singularity-free \f$ u = \sqrt{1-\lambda B_{\max}} \f$
!! quadrature transform.
!------------------------------------------------------------------------------
SUBROUTINE equil_trace_surfaces(ml_mesh, B_interp, T_interp, T_max, T_wall, state, &
    nfp_trace, poinc_file, trace_tol)
TYPE(multigrid_mesh), TARGET, INTENT(inout) :: ml_mesh
CLASS(fem_interp), TARGET, INTENT(inout) :: B_interp
CLASS(fem_interp), INTENT(inout) :: T_interp
REAL(r8), INTENT(in) :: T_max, T_wall
TYPE(equil_bs_state), INTENT(inout) :: state
INTEGER(i4), OPTIONAL, INTENT(in) :: nfp_trace
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: poinc_file
REAL(r8), OPTIONAL, INTENT(in) :: trace_tol
INTEGER(i4) :: ntr, nfpt, i, j, k, q, round, max_rounds, ierr, cell, cell_loc, owner, n_active
INTEGER(i4) :: max_samp, io_unit, ip
INTEGER(i4), ALLOCATABLE :: nsamp(:), ncross(:), status_tr(:), base_to_loc(:), last_bcell(:)
REAL(r8) :: tol_use, dphi_per, dphi_target, r_lo, r_hi, pt(3), pt_old(3), pt_unmap(3)
REAL(r8) :: f(4), fmin, fmax, amap(3,4), inv_map(3,4), t_old, ds_step
REAL(r8) :: R0, phi0, Z0, R1, phi1, Z1, R_un, phi_un, Z_un, rax0, zax0, rax1, zax1
REAL(r8) :: th0, th1, dphi, dth, B0(3), B1(3), bm0, bm1, bmid, T0(1), T1(1), smid
REAL(r8) :: gop_tmp(3,4), vol_tmp, frac, R_c, Z_c, phi_c, u_q, lam_q, int_ft, sqrt_avg
REAL(r8), ALLOCATABLE :: acc_loc(:,:), acc_glob(:,:)
REAL(r8), ALLOCATABLE :: bmin_loc(:), bmax_loc(:), bmin_glob(:), bmax_glob(:)
REAL(r8), ALLOCATABLE :: st_send(:,:), st_glob(:,:)
REAL(r8), ALLOCATABLE :: phi_tot(:), th_tot(:), th_reg(:,:) ! regression accumulators
REAL(r8), ALLOCATABLE :: B_samp(:,:), ds_samp(:,:)
REAL(r8), ALLOCATABLE :: ft_loc(:,:), ft_glob(:,:), ds_ft_loc(:), ds_ft_glob(:)
!--- Poincare puncture buffer (3 planes: phi = 0, pi/(2*nfp), pi/nfp)
INTEGER(i4), PARAMETER :: max_poinc = 200000
INTEGER(i4) :: npoinc_loc
INTEGER(i4), ALLOCATABLE :: poinc_line(:), poinc_plane(:)
REAL(r8), ALLOCATABLE :: poinc_RZ(:,:)
REAL(r8) :: phi_planes(3), phi_p, s0, s1
LOGICAL :: wrapped, write_poinc, crossed
CLASS(oft_mesh), POINTER :: mesh, base_mesh
TYPE(oft_tracer_rk), ALLOCATABLE, TARGET :: tracers(:)
DEBUG_STACK_PUSH
mesh => ml_mesh%mesh
IF(ml_mesh%nbase < ml_mesh%mgdim)THEN
  base_mesh => ml_mesh%meshes(ml_mesh%nbase)
  ALLOCATE(base_to_loc(base_mesh%nc))
  base_to_loc = 0
  IF(ml_mesh%mgdim == ml_mesh%nbase + 1)THEN
    DO i = 1, mesh%nc
      k = INT(mesh%global%lc(i), i4)
      IF(k >= 1 .AND. k <= base_mesh%nc)base_to_loc(k) = i
    END DO
  END IF
ELSE
  base_mesh => ml_mesh%mesh
END IF
ntr = state%ntr
nfpt = 100
IF(PRESENT(nfp_trace))nfpt = nfp_trace
tol_use = 1.0d-7
IF(PRESENT(trace_tol))tol_use = trace_tol
write_poinc = PRESENT(poinc_file)
IF(write_poinc)THEN
  IF(LEN_TRIM(poinc_file) == 0)write_poinc = .FALSE.
END IF
!--- First find magnetic axis curve and outboard wall radius at phi = 0
CALL equil_find_mag_axis(ml_mesh, B_interp, T_interp, T_max, T_wall, state)
dphi_per = 2.0_r8 * pi / REAL(state%nfp, r8)
dphi_target = REAL(nfpt, r8) * dphi_per
phi_planes = (/ 0.0_r8, 0.25_r8 * dphi_per, 0.5_r8 * dphi_per - 1.0d-6 /)
!--- Launch radii from near axis to near outboard wall (slightly clustered near edge)
r_lo = state%R_ax0 + 0.06_r8 * (state%R_out0 - state%R_ax0)
r_hi = state%R_ax0 + 0.96_r8 * (state%R_out0 - state%R_ax0)
ALLOCATE(tracers(ntr), status_tr(ntr), nsamp(ntr), ncross(ntr), last_bcell(ntr))
ALLOCATE(acc_loc(5, ntr), acc_glob(5, ntr))
ALLOCATE(bmin_loc(ntr), bmax_loc(ntr), bmin_glob(ntr), bmax_glob(ntr))
ALLOCATE(st_send(9, ntr), st_glob(9, ntr))
ALLOCATE(phi_tot(ntr), th_tot(ntr), th_reg(4, ntr))
max_samp = MAX(80000, nfpt * 600)
ALLOCATE(B_samp(max_samp, ntr), ds_samp(max_samp, ntr))
ALLOCATE(ds_ft_loc(ntr), ds_ft_glob(ntr))
ds_ft_loc = 0.0_r8
last_bcell = 0
IF(write_poinc)THEN
  ALLOCATE(poinc_line(max_poinc), poinc_plane(max_poinc), poinc_RZ(2, max_poinc))
  npoinc_loc = 0
END IF
acc_loc = 0.0_r8
bmin_loc = 1.0d30
bmax_loc = 0.0_r8
nsamp = 0
ncross = 0
phi_tot = 0.0_r8
th_tot = 0.0_r8
th_reg = 0.0_r8 ! (1)=N, (2)=sum(phi), (3)=sum(phi^2), (4)=sum(phi*th) -> wait use 5 for sum(th)
status_tr = 1   ! 1=active, 0=done(target reached), -1=exited/failed
DO i = 1, ntr
  frac = REAL(i - 1, r8) / REAL(MAX(ntr - 1, 1), r8)
  ! Mildly denser spacing near axis and edge using blended linear + cosine
  state%tr_rstart(i) = r_lo + (r_hi - r_lo) * (0.7_r8 * frac + 0.3_r8 * 0.5_r8 * (1.0_r8 - COS(pi * frac)))
  pt = equil_mesh_pt(state%tr_rstart(i), 0.0_r8, state%Z_ax0, state%taxis)
  tracers(i)%ml_mesh => ml_mesh
  tracers(i)%B => B_interp
  tracers(i)%neq = 3
  tracers(i)%tol = tol_use
  tracers(i)%maxsteps = MAX(100000, nfpt * 1500)
  tracers(i)%maxtrans = 5000
  CALL tracers(i)%setup(pt, init=.TRUE.)
END DO
!--- Synchronous round-based parallel tracing across all MPI ranks
max_rounds = MAX(2000, nfpt * 40)
DO round = 1, max_rounds
  n_active = COUNT(status_tr == 1)
  IF(n_active == 0)EXIT
  st_send = 0.0_r8
  DO i = 1, ntr
    IF(status_tr(i) /= 1)CYCLE
    pt = tracers(i)%y(1:3)
    IF(mesh%periodic%nper > 0)THEN
      wrapped = mesh_periodic_wrap(mesh, pt, amap)
      IF(wrapped)CALL tracers(i)%apply_map(amap)
    END IF
    cell = last_bcell(i)
    CALL mesh_findcell(base_mesh, cell, tracers(i)%y(1:3), f)
    fmin = MINVAL(f); fmax = MAXVAL(f)
    IF(cell == 0 .OR. fmax > 1.0_r8 + 1.0d-2 .OR. fmin < -1.0d-2)THEN
      cell = 0
      CALL mesh_findcell2(base_mesh, cell, tracers(i)%y(1:3), 24, f)
      fmin = MINVAL(f); fmax = MAXVAL(f)
    END IF
    IF(cell == 0 .OR. fmax > 1.0_r8 + 1.0d-2 .OR. fmin < -1.0d-2)THEN
      status_tr(i) = -1
      CYCLE
    END IF
    last_bcell(i) = cell
    IF(ml_mesh%nbase < ml_mesh%mgdim)THEN
      owner = ml_mesh%meshes(ml_mesh%nbase + 1)%base%lcpart(cell) - 1
    ELSE
      owner = oft_env%rank
    END IF
    IF(owner /= oft_env%rank)CYCLE
    !--- Advance tracer locally until it exits this domain, finishes target, or fails
    cell_loc = 0
    IF(ALLOCATED(base_to_loc))THEN
      cell_loc = base_to_loc(cell)
    ELSE
      cell_loc = cell
    END IF
    CALL tracers(i)%setup(tracers(i)%y, cell=cell_loc)
    IF(tracers(i)%cell == 0)THEN
      st_send(9, i) = -10.0_r8
      CYCLE
    END IF
    CALL mesh%jacobian(tracers(i)%cell, tracers(i)%f, gop_tmp, vol_tmp)
    CALL B_interp%interp(tracers(i)%cell, tracers(i)%f, gop_tmp, B0)
    CALL T_interp%interp(tracers(i)%cell, tracers(i)%f, gop_tmp, T0)
    bm0 = MAX(SQRT(SUM(B0**2)), 1.0d-12)
    DO WHILE(tracers(i)%nsteps < tracers(i)%maxsteps)
      pt_old = tracers(i)%y(1:3)
      t_old  = tracers(i)%t
      CALL equil_cyl_coords(pt_old, state%taxis, R0, phi0, Z0)
      CALL eval_mag_axis(state, phi0, rax0, zax0)
      th0 = ATAN2(-(Z0 - zax0), R0 - rax0)
      CALL tracers(i)%step()
      ds_step = tracers(i)%t - t_old
      !--- Compute continuous unmapped endpoint for exact dphi
      IF(tracers(i)%mapped)THEN
        inv_map = periodic_map_inverse(tracers(i)%pmap)
        pt_unmap = MATMUL(inv_map(:, 1:3), tracers(i)%y(1:3)) + inv_map(:, 4)
      ELSE
        pt_unmap = tracers(i)%y(1:3)
      END IF
      CALL equil_cyl_coords(pt_unmap, state%taxis, R_un, phi_un, Z_un)
      CALL equil_cyl_coords(tracers(i)%y(1:3), state%taxis, R1, phi1, Z1)
      CALL eval_mag_axis(state, phi1, rax1, zax1)
      th1 = ATAN2(-(Z1 - zax1), R1 - rax1)
      dphi = ATAN2(SIN(phi_un - phi0), COS(phi_un - phi0))
      dth  = ATAN2(SIN(th1 - th0), COS(th1 - th0))
      phi_tot(i) = phi_tot(i) + dphi
      th_tot(i)  = th_tot(i)  + dth
      !--- Evaluate B and T at new point if still inside local domain
      IF(tracers(i)%cell /= 0 .AND. tracers(i)%estatus == 0)THEN
        CALL mesh%jacobian(tracers(i)%cell, tracers(i)%f, gop_tmp, vol_tmp)
        CALL B_interp%interp(tracers(i)%cell, tracers(i)%f, gop_tmp, B1)
        CALL T_interp%interp(tracers(i)%cell, tracers(i)%f, gop_tmp, T1)
        bm1 = MAX(SQRT(SUM(B1**2)), 1.0d-12)
      ELSE
        bm1 = bm0
        T1  = T0
      END IF
      IF(ds_step > 0.0_r8)THEN
        bmid = 0.5_r8 * (bm0 + bm1)
        smid = 1.0_r8 - (0.5_r8 * (T0(1) + T1(1)) - T_wall) / MAX(T_max - T_wall, 1.0d-30)
        smid = MIN(MAX(smid, 0.0_r8), 1.0_r8)
        acc_loc(1, i) = acc_loc(1, i) + ds_step
        acc_loc(2, i) = acc_loc(2, i) + (bmid**2) * ds_step
        acc_loc(3, i) = acc_loc(3, i) + (1.0_r8 / bmid) * ds_step
        acc_loc(4, i) = acc_loc(4, i) + smid * ds_step
        acc_loc(5, i) = acc_loc(5, i) + (smid**2) * ds_step
        bmin_loc(i) = MIN(bmin_loc(i), bm0, bm1)
        bmax_loc(i) = MAX(bmax_loc(i), bm0, bm1)
        IF(nsamp(i) < max_samp)THEN
          nsamp(i) = nsamp(i) + 1
          B_samp(nsamp(i), i)  = bmid
          ds_samp(nsamp(i), i) = ds_step
          ds_ft_loc(i) = ds_ft_loc(i) + ds_step
        END IF
      END IF
      !--- Detect Poincare crossings (in unmapped segment [phi0, phi0 + dphi])
      IF(write_poinc .AND. ABS(dphi) > 1.0d-12)THEN
        DO ip = 1, 3
          phi_p = phi_planes(ip)
          s0 = phi0 - phi_p
          s1 = (phi0 + dphi) - phi_p
          ! Check standard crossing of plane within current period
          crossed = ((s0 <= 0.0_r8 .AND. s1 > 0.0_r8) .OR. (s0 >= 0.0_r8 .AND. s1 < 0.0_r8))
          IF(crossed .AND. ABS(s1 - s0) < 0.5_r8 * dphi_per)THEN
            frac = -s0 / (s1 - s0)
            IF(frac >= 0.0_r8 .AND. frac <= 1.0_r8 .AND. npoinc_loc < max_poinc)THEN
              R_c = (1.0_r8 - frac) * R0 + frac * R_un
              Z_c = (1.0_r8 - frac) * Z0 + frac * Z_un
              npoinc_loc = npoinc_loc + 1
              poinc_line(npoinc_loc)  = i
              poinc_plane(npoinc_loc) = ip
              poinc_RZ(1, npoinc_loc) = R_c
              poinc_RZ(2, npoinc_loc) = Z_c
            END IF
          END IF
        END DO
      END IF
      bm0 = bm1
      T0  = T1
      IF(ABS(phi_tot(i)) >= dphi_target)THEN
        st_send(9, i) = 0.0_r8 ! Completed target toroidal transit!
        EXIT
      END IF
      IF(tracers(i)%cell == 0 .OR. tracers(i)%estatus /= 0)THEN
        IF(tracers(i)%estatus /= 0)THEN
          ! Recover from curved grazing partition-face clip failure (estatus=-6) by advancing
          ! 2e-4 m along the local B direction and letting the next round pick up cleanly
          IF(tracers(i)%estatus == -6 .AND. ncross(i) < 200 .AND. bm0 > 1.0d-12)THEN
            ncross(i) = ncross(i) + 1
            tracers(i)%y(1:3) = pt_old + (5.0d-4 / bm0) * B0
            tracers(i)%t = t_old + (5.0d-4 / bm0)
            tracers(i)%h = 0.0_r8
            tracers(i)%estatus = 0
            st_send(9, i) = 1.0_r8
          ELSE
            st_send(9, i) = -1.0_r8
          END IF
        ELSE
          st_send(9, i) = 1.0_r8 ! Continue on neighboring rank
        END IF
        EXIT
      END IF
    END DO
    IF(tracers(i)%nsteps >= tracers(i)%maxsteps)st_send(9, i) = 0.0_r8
    st_send(1:3, i) = tracers(i)%y(1:3)
    st_send(4, i)   = tracers(i)%t
    st_send(5, i)   = tracers(i)%h
    st_send(6, i)   = REAL(tracers(i)%nsteps, r8)
    st_send(7, i)   = phi_tot(i)
    st_send(8, i)   = th_tot(i)
    ! Encode status cleanly: +10=active, +20=done, -10=failed/exited
    IF(st_send(9, i) > 0.5_r8)THEN
      st_send(9, i) = 10.0_r8
    ELSE IF(st_send(9, i) < -0.5_r8)THEN
      st_send(9, i) = -10.0_r8
    ELSE
      st_send(9, i) = 20.0_r8
    END IF
  END DO
  !--- Synchronize all updated tracer states across ranks in one collective
#ifdef HAVE_MPI
  CALL MPI_ALLREDUCE(st_send, st_glob, 9 * ntr, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
  st_glob = st_send
#endif
  DO i = 1, ntr
    IF(status_tr(i) /= 1)CYCLE
    IF(st_glob(9, i) > 15.0_r8)THEN
      status_tr(i) = 0
    ELSE IF(st_glob(9, i) < -5.0_r8)THEN
      status_tr(i) = -1
    ELSE IF(st_glob(9, i) > 5.0_r8)THEN
      status_tr(i) = 1
    ELSE
      status_tr(i) = -1 ! No rank claimed ownership
    END IF
    IF(status_tr(i) >= 0)THEN
      tracers(i)%y(1:3) = st_glob(1:3, i)
      tracers(i)%t      = st_glob(4, i)
      tracers(i)%h      = st_glob(5, i)
      tracers(i)%nsteps = NINT(st_glob(6, i), i4)
      phi_tot(i)        = st_glob(7, i)
      th_tot(i)         = st_glob(8, i)
    END IF
  END DO
END DO
!--- Reduce global flux-surface integrals and B_min, B_max
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(acc_loc, acc_glob, 5 * ntr, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(bmin_loc, bmin_glob, ntr, OFT_MPI_R8, MPI_MIN, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(bmax_loc, bmax_glob, ntr, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#else
acc_glob  = acc_loc
bmin_glob = bmin_loc
bmax_glob = bmax_loc
#endif
!--- Exact 16-point Gauss-Legendre trapped fraction f_t using u = sqrt(1 - lambda*B_max) in [0, 1]
ALLOCATE(ft_loc(16, ntr), ft_glob(16, ntr))
ft_loc = 0.0_r8
DO i = 1, ntr
  IF(bmax_glob(i) <= 1.0d-12 .OR. nsamp(i) == 0)CYCLE
  DO q = 1, 16
    u_q = GL16_X(q)
    lam_q = (1.0_r8 - u_q**2) / bmax_glob(i)
    DO k = 1, nsamp(i)
      ft_loc(q, i) = ft_loc(q, i) + SQRT(MAX(1.0_r8 - lam_q * B_samp(k, i), 0.0_r8)) * ds_samp(k, i)
    END DO
  END DO
END DO
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(ft_loc, ft_glob, 16 * ntr, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(ds_ft_loc, ds_ft_glob, ntr, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
ft_glob = ft_loc
ds_ft_glob = ds_ft_loc
#endif
!--- Assemble traced-line diagnostics
DO i = 1, ntr
  IF(acc_glob(1, i) > 1.0d-12 .AND. ABS(phi_tot(i)) > 2.0_r8 * dphi_per .AND. bmax_glob(i) > 1.0d-12)THEN
    state%tr_B2(i)   = acc_glob(2, i) / acc_glob(1, i)
    state%tr_Binv(i) = acc_glob(3, i) / acc_glob(1, i)
    state%tr_sbar(i) = acc_glob(4, i) / acc_glob(1, i)
    state%tr_sstd(i) = SQRT(MAX(acc_glob(5, i) / acc_glob(1, i) - state%tr_sbar(i)**2, 0.0_r8))
    state%tr_Bmin(i) = bmin_glob(i)
    state%tr_Bmax(i) = bmax_glob(i)
    state%tr_eps(i)  = (bmax_glob(i) - bmin_glob(i)) / MAX(bmax_glob(i) + bmin_glob(i), 1.0d-30)
    state%tr_iota(i) = th_tot(i) / phi_tot(i)
    ! f_t = 1 - (3/4)*<B^2> * (2/B_max^2) * int_0^1 [ u*(1-u^2) / <sqrt(1 - (1-u^2)*B/B_max)> ] du
    int_ft = 0.0_r8
    DO q = 1, 16
      u_q = GL16_X(q)
      sqrt_avg = ft_glob(q, i) / MAX(ds_ft_glob(i), 1.0d-30)
      IF(sqrt_avg > 1.0d-12)THEN
        int_ft = int_ft + GL16_W(q) * u_q * (1.0_r8 - u_q**2) / sqrt_avg
      END IF
    END DO
    state%tr_ft(i) = MIN(MAX(1.0_r8 - 1.5_r8 * (state%tr_B2(i) / (bmax_glob(i)**2)) * int_ft, 0.0_r8), 0.999_r8)
    ! Flag closed non-stochastic surface: completed >=50% of target transit, didn't exit early, low s_std
    state%tr_good(i) = (ABS(phi_tot(i)) >= MIN(0.5_r8 * dphi_target, 20.0_r8 * dphi_per)) &
                       .AND. (state%tr_sstd(i) < 0.08_r8)
  ELSE
    state%tr_B2(i)   = 0.0_r8
    state%tr_Binv(i) = 0.0_r8
    state%tr_sbar(i) = 1.0_r8
    state%tr_sstd(i) = 1.0_r8
    state%tr_Bmin(i) = 0.0_r8
    state%tr_Bmax(i) = 0.0_r8
    state%tr_eps(i)  = 0.0_r8
    state%tr_iota(i) = 0.0_r8
    state%tr_ft(i)   = 0.0_r8
    state%tr_good(i) = .FALSE.
  END IF
END DO
!--- Optionally write Poincare punctures (ordered rank by rank)
IF(write_poinc)THEN
  IF(oft_env%head_proc)THEN
    OPEN(NEWUNIT=io_unit, FILE=TRIM(poinc_file), STATUS='REPLACE')
    WRITE(io_unit, '(A)') '# line  plane(1=0,2=30deg,3=60deg)  R[m]  Z[m]'
    CLOSE(io_unit)
  END IF
  DO k = 0, oft_env%nprocs - 1
    CALL oft_mpi_barrier(ierr)
    IF(k /= oft_env%rank)CYCLE
    OPEN(NEWUNIT=io_unit, FILE=TRIM(poinc_file), POSITION='APPEND', STATUS='OLD')
    DO j = 1, npoinc_loc
      WRITE(io_unit, '(2I6,2ES16.7)') poinc_line(j), poinc_plane(j), poinc_RZ(1, j), poinc_RZ(2, j)
    END DO
    CLOSE(io_unit)
  END DO
  CALL oft_mpi_barrier(ierr)
  DEALLOCATE(poinc_line, poinc_plane, poinc_RZ)
END IF
!--- Clean up
DO i = 1, ntr
  CALL tracers(i)%delete()
END DO
DEALLOCATE(tracers, status_tr, nsamp, ncross, last_bcell, acc_loc, acc_glob, &
  bmin_loc, bmax_loc, bmin_glob, bmax_glob, st_send, st_glob, &
  phi_tot, th_tot, th_reg, B_samp, ds_samp, ft_loc, ft_glob, ds_ft_loc, ds_ft_glob)
IF(ALLOCATED(base_to_loc))DEALLOCATE(base_to_loc)
DEBUG_STACK_POP
END SUBROUTINE equil_trace_surfaces
!------------------------------------------------------------------------------
!> Steps 3 & 4: Interpolate traced geometry onto s_grid, apply Boozer identity,
!! evaluate Redl (2021) bootstrap current, and under-relax lambda_bs(s)
!------------------------------------------------------------------------------
SUBROUTINE equil_compute_bootstrap(spec, state, omega, bs_residual, taper_edge)
TYPE(equil_profile_spec), INTENT(in) :: spec
TYPE(equil_bs_state), INTENT(inout) :: state
REAL(r8), INTENT(in) :: omega
REAL(r8), INTENT(out) :: bs_residual
LOGICAL, OPTIONAL, INTENT(in) :: taper_edge
INTEGER(i4) :: ns, ntr, ngood, i, j, k, kbest
INTEGER(i4), ALLOCATABLE :: ord(:)
REAL(r8), ALLOCATABLE :: sg(:), ig(:), eg(:), ftg(:), b2g(:), binvg(:)
REAL(r8), ALLOCATABLE :: Te(:), Ti(:), ne(:), ni(:), pe(:), pi_arr(:), Zeff(:), Zion(:)
REAL(r8), ALLOCATABLE :: dTe_dpsi(:), dTi_dpsi(:), dne_dpsi(:), dni_dpsi(:)
REAL(r8) :: s, frac, tmp, dTe_ds, dTi_ds, dne_ds, dni_ds, p_loc, dp_ds
REAL(r8) :: iota_eff, s_last_good, wt_axis, wt_edge, num, den, dpsi_j, I_co
LOGICAL :: do_taper
DEBUG_STACK_PUSH
ns = state%ns
ntr = state%ntr
do_taper = .FALSE.
IF(PRESENT(taper_edge))do_taper = taper_edge
!--- Collect good traced surfaces sorted by sbar
ngood = COUNT(state%tr_good)
IF(ngood < 3)THEN
  ! Fallback: use all lines with positive B2 and |iota| > 1e-3
  ngood = 0
  DO i = 1, ntr
    IF(state%tr_B2(i) > 1.0d-8 .AND. ABS(state%tr_iota(i)) > 1.0d-3)ngood = ngood + 1
  END DO
END IF
IF(ngood < 2)THEN
  state%lam_bs_new = 0.0_r8
  bs_residual = 1.0_r8
  DEBUG_STACK_POP
  RETURN
END IF
ALLOCATE(ord(ngood), sg(ngood), ig(ngood), eg(ngood), ftg(ngood), b2g(ngood), binvg(ngood))
k = 0
DO i = 1, ntr
  IF(state%tr_good(i) .OR. (COUNT(state%tr_good) < 3 .AND. state%tr_B2(i) > 1.0d-8 .AND. ABS(state%tr_iota(i)) > 1.0d-3))THEN
    k = k + 1
    sg(k)    = state%tr_sbar(i)
    ig(k)    = state%tr_iota(i)
    eg(k)    = state%tr_eps(i)
    ftg(k)   = state%tr_ft(i)
    b2g(k)   = state%tr_B2(i)
    binvg(k) = state%tr_Binv(i)
  END IF
END DO
!--- Simple insertion sort by sg(k)
DO i = 2, ngood
  k = i
  DO WHILE(k > 1)
    IF(sg(k) >= sg(k - 1))EXIT
    tmp = sg(k);    sg(k)    = sg(k - 1);    sg(k - 1)    = tmp
    tmp = ig(k);    ig(k)    = ig(k - 1);    ig(k - 1)    = tmp
    tmp = eg(k);    eg(k)    = eg(k - 1);    eg(k - 1)    = tmp
    tmp = ftg(k);   ftg(k)   = ftg(k - 1);   ftg(k - 1)   = tmp
    tmp = b2g(k);   b2g(k)   = b2g(k - 1);   b2g(k - 1)   = tmp
    tmp = binvg(k); binvg(k) = binvg(k - 1); binvg(k - 1) = tmp
    k = k - 1
  END DO
END DO
s_last_good = sg(ngood)
!--- Interpolate traced quantities onto s_grid(0:ns)
DO j = 0, ns
  s = state%s_grid(j)
  IF(s <= sg(1))THEN
    ! Extrapolate smoothly to magnetic axis: iota, B2, Binv constant; eps ~ sqrt(s), ft ~ sqrt(eps) ~ s^0.25
    frac = SQRT(MAX(s, 0.0_r8) / MAX(sg(1), 1.0d-6))
    state%iota(j)     = ig(1)
    state%eps(j)      = eg(1) * frac
    state%ft(j)       = ftg(1) * SQRT(frac)
    state%B2_avg(j)   = b2g(1)
    state%Binv_avg(j) = binvg(1)
    state%conf_wt(j)  = 1.0_r8
  ELSE IF(s >= sg(ngood))THEN
    state%iota(j)     = ig(ngood)
    state%eps(j)      = eg(ngood)
    state%ft(j)       = ftg(ngood)
    state%B2_avg(j)   = b2g(ngood)
    state%Binv_avg(j) = binvg(ngood)
    ! If outer surfaces were stochastic/open (s_last_good < 0.90), taper smoothly to 0
    IF(s_last_good < 0.90_r8)THEN
      state%conf_wt(j) = 1.0_r8 - smoothstep5((s - s_last_good) / MAX(1.0_r8 - s_last_good, 0.02_r8))
    ELSE
      state%conf_wt(j) = 1.0_r8
    END IF
  ELSE
    ! Locate bracket sg(kbest) <= s <= sg(kbest+1)
    kbest = 1
    DO k = 1, ngood - 1
      IF(s >= sg(k) .AND. s <= sg(k + 1))THEN
        kbest = k
        EXIT
      END IF
    END DO
    IF(sg(kbest + 1) - sg(kbest) > 1.0d-12)THEN
      frac = (s - sg(kbest)) / (sg(kbest + 1) - sg(kbest))
    ELSE
      frac = 0.0_r8
    END IF
    state%iota(j)     = (1.0_r8 - frac) * ig(kbest)    + frac * ig(kbest + 1)
    state%eps(j)      = (1.0_r8 - frac) * eg(kbest)    + frac * eg(kbest + 1)
    state%ft(j)       = (1.0_r8 - frac) * ftg(kbest)   + frac * ftg(kbest + 1)
    state%B2_avg(j)   = (1.0_r8 - frac) * b2g(kbest)   + frac * b2g(kbest + 1)
    state%Binv_avg(j) = (1.0_r8 - frac) * binvg(kbest) + frac * binvg(kbest + 1)
    state%conf_wt(j)  = 1.0_r8
  END IF
END DO
!--- Gentle 1-pass smoothing on interior traced geometry (preserves endpoints)
CALL smooth_1d(ns, state%iota, 1)
CALL smooth_1d(ns, state%eps, 1)
CALL smooth_1d(ns, state%ft, 1)
CALL smooth_1d(ns, state%B2_avg, 1)
CALL smooth_1d(ns, state%Binv_avg, 1)
!--- Step 3: Exact Boozer Jacobian identity & kinetic profiles on s_grid(0:ns)
ALLOCATE(Te(0:ns), Ti(0:ns), ne(0:ns), ni(0:ns), pe(0:ns), pi_arr(0:ns), &
  Zeff(0:ns), Zion(0:ns), dTe_dpsi(0:ns), dTi_dpsi(0:ns), dne_dpsi(0:ns), dni_dpsi(0:ns))
DO j = 0, ns
  s = state%s_grid(j)
  CALL equil_eval_profile(spec, s, Te(j), Ti(j), ne(j), ni(j), &
    dTe_ds, dTi_ds, dne_ds, dni_ds, p_loc, dp_ds)
  pe(j) = elec_charge * ne(j) * Te(j)
  pi_arr(j) = elec_charge * ni(j) * Ti(j)
  Zeff(j) = spec%Zeff
  Zion(j) = spec%Zion
  ! Co-B toroidal current function: s_B_sign * I_cur (>0 for co-B current)
  I_co = state%s_B_sign * state%I_cur(j)
  ! G + iota*I_co = V'(psi_t)*<B^2> / (4*pi^2) > 0
  state%G_booz(j) = state%dV_dpsi(j) * state%B2_avg(j) / (4.0_r8 * pi**2) - state%iota(j) * I_co
  state%Gtilde(j) = state%G_booz(j) + REAL(state%helicity_N, r8) * I_co
  iota_eff = state%iota(j) - REAL(state%helicity_N, r8)
  IF(ABS(iota_eff) < 1.0d-3)iota_eff = SIGN(1.0d-3, iota_eff)
  state%qR(j) = state%dV_dpsi(j) * state%B2_avg(j) * state%Binv_avg(j) &
              / (4.0_r8 * pi**2 * ABS(iota_eff))
  ! Effective poloidal flux derivatives: d/dpsi_pol = (1/(iota - N)) * (ds/dpsi_t) * d/ds
  dTe_dpsi(j) = (dTe_ds * state%ds_dpsi(j)) / iota_eff
  dTi_dpsi(j) = (dTi_ds * state%ds_dpsi(j)) / iota_eff
  dne_dpsi(j) = (dne_ds * state%ds_dpsi(j)) / iota_eff
  dni_dpsi(j) = (dni_ds * state%ds_dpsi(j)) / iota_eff
END DO
!--- Step 4: Physical collisionality + Redl (2021) bootstrap current
CALL redl_collisionality(ns + 1, Te, Ti, ne, ni, Zeff, Zion, state%qR, state%eps, &
  state%nu_e_star, state%nu_i_star)
CALL redl_bootstrap(ns + 1, Te, Ti, ne, ni, pe, pi_arr, Zeff, MAX(state%eps, 1.0d-4), &
  state%ft, state%Gtilde, dTe_dpsi, dTi_dpsi, dne_dpsi, dni_dpsi, &
  state%nu_e_star, state%nu_i_star, state%jdotB_bs)
!--- Convert to lambda_bs = <J_bs . B> / <B^2> with smooth axis & edge guards
DO j = 0, ns
  s = state%s_grid(j)
  wt_axis = smoothstep5(s / 0.02_r8)
  wt_edge = state%conf_wt(j)
  IF(do_taper .AND. s > 0.96_r8)THEN
    wt_edge = wt_edge * (1.0_r8 - smoothstep5((s - 0.96_r8) / 0.04_r8))
  END IF
  IF(state%B2_avg(j) > 1.0d-12)THEN
    state%lam_bs_new(j) = (wt_axis * wt_edge) * state%jdotB_bs(j) / state%B2_avg(j)
  ELSE
    state%lam_bs_new(j) = 0.0_r8
  END IF
END DO
state%lam_bs_new(0) = 0.0_r8
!--- Predicted total toroidal bootstrap current:
!--- I_bs_pred = s_B_sign * int_0^1 lam_bs_new(s) * dPsi_t = s_B_sign * 2*pi * int lam_bs_new dpsi_t
state%I_bs_pred = 0.0_r8
DO j = 1, ns
  dpsi_j = state%Phi_tor(j) - state%Phi_tor(j - 1)
  state%I_bs_pred = state%I_bs_pred + 0.5_r8 * (state%lam_bs_new(j - 1) + state%lam_bs_new(j)) * dpsi_j
END DO
!--- Relative L2 Picard residual between lam_bs_new and previous lam_bs
num = 0.0_r8; den = 0.0_r8
DO j = 1, ns
  dpsi_j = MAX(state%V(j) - state%V(j - 1), 0.0_r8)
  num = num + dpsi_j * (0.5_r8 * ((state%lam_bs_new(j) - state%lam_bs(j)) &
      + (state%lam_bs_new(j - 1) - state%lam_bs(j - 1))))**2
  den = den + dpsi_j * (0.5_r8 * (state%lam_bs_new(j) + state%lam_bs_new(j - 1)))**2
END DO
bs_residual = SQRT(num / MAX(den, 1.0d-30))
!--- Under-relax lambda_bs
state%lam_bs = (1.0_r8 - omega) * state%lam_bs + omega * state%lam_bs_new
DEALLOCATE(ord, sg, ig, eg, ftg, b2g, binvg, &
  Te, Ti, ne, ni, pe, pi_arr, Zeff, Zion, dTe_dpsi, dTi_dpsi, dne_dpsi, dni_dpsi)
DEBUG_STACK_POP
END SUBROUTINE equil_compute_bootstrap
!------------------------------------------------------------------------------
!> Full-quadrature equilibrium diagnostics:
!! - Exact FE-quadrature force-balance residual R_FB (total, core s<0.85, edge s>=0.85)
!! - Volume-averaged beta, E_mag, E_th
!! - Bootstrap current match ||<J.B> - <J_bs.B>|| / ||<J_bs.B>||
!! - Saxena (2025) two-term quasi-symmetry error F_QS
!------------------------------------------------------------------------------
SUBROUTINE equil_eval_diagnostics(mesh, lag_rep, B_interp, J_interp, p_vec, T_vec, &
    T_max, T_wall, state, quad_order)
CLASS(oft_mesh), TARGET, INTENT(in) :: mesh
CLASS(oft_afem_type), INTENT(inout) :: lag_rep
CLASS(fem_interp), TARGET, INTENT(inout) :: B_interp
CLASS(fem_interp), INTENT(inout) :: J_interp
CLASS(oft_vector), TARGET, INTENT(inout) :: p_vec
CLASS(oft_vector), TARGET, INTENT(inout) :: T_vec
REAL(r8), INTENT(in) :: T_max, T_wall
TYPE(equil_bs_state), INTENT(inout) :: state
INTEGER(i4), OPTIONAL, INTENT(in) :: quad_order
INTEGER(i4) :: i, m, j, qord, ierr
REAL(r8) :: det, vol, goptmp(3,4), Bval(3), Jval(3), pval(1), gpval(3), Tval(1), gTval(3)
REAL(r8) :: gBval(3), jxb(3), f_err(3), f_perp(3), bhat(3), gp_par, s, nfp_r, dV_full, bmag, b2
REAL(r8) :: ds_dpsi_loc, gtilde_loc, iota_loc, iota_eff, F_qs_fac, gpsi(3), t1, t2, fT
REAL(r8) :: acc_loc(16), acc_glob(16), num, den, dV_j, jb_tgt, R0_ref
LOGICAL :: curved
TYPE(oft_quad_type) :: quad
TYPE(oft_lag_rinterp) :: p_interp, T_rinterp
TYPE(oft_lag_ginterp) :: gp_interp, gT_interp, gB_interp
TYPE(bmag_interp) :: bm_proj_interp
CLASS(oft_vector), POINTER :: bmag_vec
DEBUG_STACK_PUSH
qord = 6
IF(PRESENT(quad_order))qord = quad_order
CALL mesh%quad_rule(qord, quad)
nfp_r = REAL(state%nfp, r8)
R0_ref = MAX(state%R_ax0, 0.5_r8)
!--- Setup interpolators for p, grad(p), T, grad(T)
p_interp%u => p_vec;  CALL p_interp%setup(lag_rep)
gp_interp%u => p_vec; CALL gp_interp%setup(lag_rep)
T_rinterp%u => T_vec; CALL T_rinterp%setup(lag_rep)
gT_interp%u => T_vec; CALL gT_interp%setup(lag_rep)
!--- Project |B| onto Lagrange space to evaluate smooth grad(|B|) for two-term QS error
CALL lag_rep%vec_create(bmag_vec)
bm_proj_interp%B_interp => B_interp
bm_proj_interp%mesh => mesh
CALL equil_l2_project(lag_rep, bm_proj_interp, bmag_vec)
gB_interp%u => bmag_vec; CALL gB_interp%setup(lag_rep)
!--- Quadrature pass
acc_loc = 0.0_r8
DO i = 1, mesh%nc
  curved = cell_is_curved(mesh, i)
  IF(.NOT.curved)CALL mesh%jacobian(i, quad%pts(:,1), goptmp, vol)
  DO m = 1, quad%np
    IF(curved)CALL mesh%jacobian(i, quad%pts(:,m), goptmp, vol)
    det = vol * quad%wts(m)
    dV_full = nfp_r * det
    CALL B_interp%interp(i, quad%pts(:,m), goptmp, Bval)
    CALL J_interp%interp(i, quad%pts(:,m), goptmp, Jval)
    CALL p_interp%interp(i, quad%pts(:,m), goptmp, pval)
    CALL gp_interp%interp(i, quad%pts(:,m), goptmp, gpval)
    CALL T_rinterp%interp(i, quad%pts(:,m), goptmp, Tval)
    CALL gT_interp%interp(i, quad%pts(:,m), goptmp, gTval)
    CALL gB_interp%interp(i, quad%pts(:,m), goptmp, gBval)
    s = 1.0_r8 - (Tval(1) - T_wall) / MAX(T_max - T_wall, 1.0d-30)
    s = MIN(MAX(s, 0.0_r8), 1.0_r8)
    b2 = SUM(Bval**2)
    bmag = SQRT(MAX(b2, 1.0d-30))
    bhat = Bval / bmag
    jxb = cross_product(Jval, Bval) / mu0
    f_err = jxb - gpval
    gp_par = DOT_PRODUCT(gpval, bhat)
    f_perp = jxb - (gpval - gp_par * bhat)
    acc_loc(1)  = acc_loc(1)  + dV_full
    acc_loc(2)  = acc_loc(2)  + pval(1) * dV_full
    acc_loc(3)  = acc_loc(3)  + b2 * dV_full
    acc_loc(4)  = acc_loc(4)  + SUM(f_err**2) * dV_full
    acc_loc(5)  = acc_loc(5)  + SUM(gpval**2) * dV_full
    acc_loc(15) = acc_loc(15) + SUM(f_perp**2) * dV_full
    acc_loc(16) = acc_loc(16) + (gp_par**2) * dV_full
    IF(s < 0.85_r8)THEN
      acc_loc(6) = acc_loc(6) + SUM(f_err**2) * dV_full
      acc_loc(7) = acc_loc(7) + SUM(gpval**2) * dV_full
    ELSE
      acc_loc(8) = acc_loc(8) + SUM(f_err**2) * dV_full
      acc_loc(9) = acc_loc(9) + SUM(gpval**2) * dV_full
    END IF
    !--- Two-term QS error on interior closed surfaces (0.05 <= s <= 0.90)
    IF(s >= 0.05_r8 .AND. s <= 0.90_r8)THEN
      ds_dpsi_loc = eval_1d_uniform(state%ns, state%ds_dpsi, s)
      gtilde_loc  = eval_1d_uniform(state%ns, state%Gtilde, s)
      iota_loc    = eval_1d_uniform(state%ns, state%iota, s)
      iota_eff = iota_loc - REAL(state%helicity_N, r8)
      IF(ABS(ds_dpsi_loc) > 1.0d-12 .AND. ABS(iota_eff) > 1.0d-3)THEN
        ! grad(s) = -grad(T) / (T_max - T_wall); grad(psi_t) = grad(s) / (ds/dpsi_t)
        gpsi = (-gTval / MAX(T_max - T_wall, 1.0d-30)) / ds_dpsi_loc
        F_qs_fac = gtilde_loc / iota_eff
        t1 = DOT_PRODUCT(cross_product(Bval, gpsi), gBval)
        t2 = F_qs_fac * DOT_PRODUCT(Bval, gBval)
        fT = t1 - t2
        acc_loc(10) = acc_loc(10) + (fT**2) * dV_full
        acc_loc(11) = acc_loc(11) + (t1**2) * dV_full
        acc_loc(12) = acc_loc(12) + (t2**2) * dV_full
        acc_loc(13) = acc_loc(13) + ((bmag**2 * SQRT(SUM(gpsi**2)) / R0_ref)**2) * dV_full
        acc_loc(14) = acc_loc(14) + dV_full
      END IF
    END IF
  END DO
END DO
CALL quad%delete()
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(acc_loc, acc_glob, 16, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
acc_glob = acc_loc
#endif
state%E_th      = 1.5_r8 * acc_glob(2)
state%E_mag     = acc_glob(3) / (2.0_r8 * mu0)
state%beta_avg  = 2.0_r8 * mu0 * acc_glob(2) / MAX(acc_glob(3), 1.0d-30)
state%R_fb_all  = SQRT(acc_glob(4) / MAX(acc_glob(5), 1.0d-30))
state%R_fb_core = SQRT(acc_glob(6) / MAX(acc_glob(7), 1.0d-30))
state%R_fb_edge = SQRT(acc_glob(8) / MAX(acc_glob(9), 1.0d-30))
state%R_fb_perp = SQRT(acc_glob(15) / MAX(acc_glob(5), 1.0d-30))
state%R_fb_par  = SQRT(acc_glob(16) / MAX(acc_glob(5), 1.0d-30))
IF(acc_glob(14) > 1.0d-12)THEN
  state%F_qs_rel = SQRT(acc_glob(10)) / MAX(SQRT(acc_glob(11)) + SQRT(acc_glob(12)), 1.0d-30)
  state%F_qs_sax = SQRT(acc_glob(10) / MAX(acc_glob(13), 1.0d-30))
ELSE
  state%F_qs_rel = 0.0_r8
  state%F_qs_sax = 0.0_r8
END IF
!--- Compare actual <J.B> (from volume binning) against prescribed lambda_bs * <B^2>
num = 0.0_r8; den = 0.0_r8
DO j = 1, state%ns
  dV_j = MAX(state%V(j) - state%V(j - 1), 0.0_r8)
  jb_tgt = 0.5_r8 * (state%lam_bs(j - 1) * state%B2_avg(j - 1) + state%lam_bs(j) * state%B2_avg(j))
  num = num + dV_j * (state%JdotB_vol(j) - jb_tgt)**2
  den = den + dV_j * (jb_tgt**2)
END DO
IF(den > 1.0d-20)THEN
  state%jdotB_match = SQRT(num / den)
ELSE
  state%jdotB_match = 0.0_r8
END IF
!--- Clean up
CALL p_interp%delete(); CALL gp_interp%delete()
CALL T_rinterp%delete(); CALL gT_interp%delete()
CALL gB_interp%delete()
CALL bmag_vec%delete(); DEALLOCATE(bmag_vec)
DEBUG_STACK_POP
END SUBROUTINE equil_eval_diagnostics
!------------------------------------------------------------------------------
!> Write full 1D flux-surface table (s, V, psi_t, I, iota, eps, f_t, G, qR, nu*, <J_bs.B>, <J.B>)
!------------------------------------------------------------------------------
SUBROUTINE equil_write_profile_table(state, spec, filename)
TYPE(equil_bs_state), INTENT(in) :: state
TYPE(equil_profile_spec), INTENT(in) :: spec
CHARACTER(LEN=*), INTENT(in) :: filename
INTEGER(i4) :: j, io_unit
REAL(r8) :: Te, Ti, ne, ni, dTe, dTi, dne, dni, p, dp
IF(.NOT.oft_env%head_proc)RETURN
OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='REPLACE')
WRITE(io_unit, '(A)') '# s  V[m3]  psi_t[Wb/rad]  I_tor[A]  iota  eps  ft  B2[T2]  G[Tm]  qR[m]  nu_e*  nu_i*  p[Pa]  jdotB_bs  lam_bs  jdotB_actual  dV_dpsi  ds_dpsi'
DO j = 0, state%ns
  CALL equil_eval_profile(spec, state%s_grid(j), Te, Ti, ne, ni, dTe, dTi, dne, dni, p, dp)
  WRITE(io_unit, '(18ES15.6)') state%s_grid(j), state%V(j), state%psi_t(j), &
    (2.0_r8 * pi / mu0) * state%I_cur(j), state%iota(j), state%eps(j), state%ft(j), &
    state%B2_avg(j), state%G_booz(j), state%qR(j), state%nu_e_star(j), state%nu_i_star(j), &
    p, state%jdotB_bs(j), state%lam_bs(j), state%JdotB_vol(j), state%dV_dpsi(j), state%ds_dpsi(j)
END DO
CLOSE(io_unit)
END SUBROUTINE equil_write_profile_table
!------------------------------------------------------------------------------
!> Initialize Type-II Anderson Acceleration buffer for 1D bootstrap profile
!------------------------------------------------------------------------------
SUBROUTINE equil_aa_init(aa, n, m_max, beta)
TYPE(equil_aa_state), INTENT(inout) :: aa
INTEGER(i4), INTENT(in) :: n, m_max
REAL(r8), OPTIONAL, INTENT(in) :: beta
CALL equil_aa_delete(aa)
aa%n = n
aa%m_max = MAX(m_max, 0)
aa%hist_len = 0
IF(PRESENT(beta))aa%beta = beta
IF(aa%m_max > 0 .AND. n > 0)THEN
  ALLOCATE(aa%x_hist(n, aa%m_max + 1), aa%f_hist(n, aa%m_max + 1))
  aa%x_hist = 0.0_r8
  aa%f_hist = 0.0_r8
END IF
END SUBROUTINE equil_aa_init
!------------------------------------------------------------------------------
!> Release Anderson Acceleration buffer
!------------------------------------------------------------------------------
SUBROUTINE equil_aa_delete(aa)
TYPE(equil_aa_state), INTENT(inout) :: aa
IF(ALLOCATED(aa%x_hist))DEALLOCATE(aa%x_hist)
IF(ALLOCATED(aa%f_hist))DEALLOCATE(aa%f_hist)
aa%n = 0; aa%m_max = 0; aa%hist_len = 0
END SUBROUTINE equil_aa_delete
!------------------------------------------------------------------------------
!> Advance 1D fixed-point iterate x_k -> x_{k+1} via safeguarded Type-II Anderson
!! Acceleration in the volume-weighted L2 norm.
!------------------------------------------------------------------------------
SUBROUTINE equil_aa_step(aa, x_curr, g_new, wts, x_next, used_aa)
TYPE(equil_aa_state), INTENT(inout) :: aa
REAL(r8), INTENT(in) :: x_curr(:) !< Current iterate x_k
REAL(r8), INTENT(in) :: g_new(:)  !< Fixed-point map evaluation g(x_k)
REAL(r8), INTENT(in) :: wts(:)    !< Non-negative quadrature weights (e.g. bin volume)
REAL(r8), INTENT(out) :: x_next(:)!< Accelerated next iterate x_{k+1}
LOGICAL, OPTIONAL, INTENT(out) :: used_aa !< True if AA weights were accepted
INTEGER(i4) :: n, mk, j, k, i, info
REAL(r8) :: tr, b_aa
REAL(r8), ALLOCATABLE :: f_curr(:), df(:,:), dx(:,:), ata(:,:), rhs(:), gam(:)
LOGICAL :: ok
n = SIZE(x_curr)
b_aa = aa%beta
ok = .FALSE.
IF(aa%m_max <= 0 .OR. aa%n /= n)THEN
  x_next = (1.0_r8 - b_aa) * x_curr + b_aa * g_new
  IF(PRESENT(used_aa))used_aa = .FALSE.
  RETURN
END IF
ALLOCATE(f_curr(n))
f_curr = g_new - x_curr
!--- Append (x_curr, f_curr) to rolling history buffer (most recent at index hist_len)
IF(aa%hist_len < aa%m_max + 1)THEN
  aa%hist_len = aa%hist_len + 1
  aa%x_hist(:, aa%hist_len) = x_curr
  aa%f_hist(:, aa%hist_len) = f_curr
ELSE
  DO j = 1, aa%m_max
    aa%x_hist(:, j) = aa%x_hist(:, j + 1)
    aa%f_hist(:, j) = aa%f_hist(:, j + 1)
  END DO
  aa%x_hist(:, aa%m_max + 1) = x_curr
  aa%f_hist(:, aa%m_max + 1) = f_curr
END IF
mk = aa%hist_len - 1
IF(mk >= 1)THEN
  ALLOCATE(df(n, mk), dx(n, mk), ata(mk, mk), rhs(mk), gam(mk))
  DO j = 1, mk
    ! Differences relative to newest iterate k = aa%hist_len
    dx(:, j) = aa%x_hist(:, aa%hist_len) - aa%x_hist(:, aa%hist_len - j)
    df(:, j) = aa%f_hist(:, aa%hist_len) - aa%f_hist(:, aa%hist_len - j)
  END DO
  ! Volume-weighted normal equations: (DF^T W DF + reg*I) gamma = DF^T W f_curr
  tr = 0.0_r8
  DO j = 1, mk
    rhs(j) = SUM(wts * df(:, j) * f_curr)
    DO k = 1, mk
      ata(j, k) = SUM(wts * df(:, j) * df(:, k))
    END DO
    tr = tr + ata(j, j)
  END DO
  IF(tr > 1.0d-30)THEN
    DO j = 1, mk
      ata(j, j) = ata(j, j) + aa%reg * (tr / REAL(mk, r8))
    END DO
    CALL solve_small_linear(mk, ata, rhs, gam, info)
    IF(info == 0 .AND. SUM(ABS(gam)) <= aa%max_gamma)THEN
      x_next = x_curr + b_aa * f_curr
      DO j = 1, mk
        x_next = x_next - gam(j) * (dx(:, j) + b_aa * df(:, j))
      END DO
      ok = .TRUE.
    END IF
  END IF
  DEALLOCATE(df, dx, ata, rhs, gam)
END IF
IF(.NOT.ok)THEN
  x_next = (1.0_r8 - b_aa) * x_curr + b_aa * g_new
END IF
IF(PRESENT(used_aa))used_aa = ok
DEALLOCATE(f_curr)
END SUBROUTINE equil_aa_step
!------------------------------------------------------------------------------
!> Tiny pivoted Gaussian elimination for m x m Anderson normal equations
!------------------------------------------------------------------------------
PURE SUBROUTINE solve_small_linear(m, A_in, b_in, x, info)
INTEGER(i4), INTENT(in) :: m
REAL(r8), INTENT(in) :: A_in(m, m), b_in(m)
REAL(r8), INTENT(out) :: x(m)
INTEGER(i4), INTENT(out) :: info
INTEGER(i4) :: i, j, k, piv
REAL(r8) :: A(m, m), b(m), maxv, tmp, fac
A = A_in; b = b_in; x = 0.0_r8; info = 0
DO k = 1, m
  piv = k; maxv = ABS(A(k, k))
  DO i = k + 1, m
    IF(ABS(A(i, k)) > maxv)THEN
      maxv = ABS(A(i, k)); piv = i
    END IF
  END DO
  IF(maxv < 1.0d-30)THEN
    info = k; RETURN
  END IF
  IF(piv /= k)THEN
    DO j = k, m
      tmp = A(k, j); A(k, j) = A(piv, j); A(piv, j) = tmp
    END DO
    tmp = b(k); b(k) = b(piv); b(piv) = tmp
  END IF
  DO i = k + 1, m
    fac = A(i, k) / A(k, k)
    DO j = k + 1, m
      A(i, j) = A(i, j) - fac * A(k, j)
    END DO
    b(i) = b(i) - fac * b(k)
  END DO
END DO
DO i = m, 1, -1
  tmp = b(i)
  DO j = i + 1, m
    tmp = tmp - A(i, j) * x(j)
  END DO
  x(i) = tmp / A(i, i)
END DO
END SUBROUTINE solve_small_linear
END MODULE xmhd_equil_diag
