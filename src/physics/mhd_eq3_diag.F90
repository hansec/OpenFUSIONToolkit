!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file mhd_eq3_diag.F90
!
!> 3D MHD equilibrium diagnostics and outer-loop Redl-Landreman bootstrap module
!!
!! Implements the flux-surface marker (\f$ \hat{T} \f$) equilibrium analysis and
!! self-consistent bootstrap current pipeline for 3D toroidal equilibria:
!! - Frozen-\f$ \mathbf{B} \f$ steady anisotropic heat solver (\ref equil_solve_marker_T)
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
MODULE mhd_eq3_diag
USE oft_base
USE oft_quadrature
USE oft_mesh_type, ONLY: oft_mesh, mesh_findcell, mesh_findcell2, cell_is_curved, &
  mesh_periodic_wrap, periodic_map_inverse
USE multigrid, ONLY: multigrid_mesh
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_matrix_ptr, OFT_ACCESS_ACCUMULATE
USE oft_solver_base, ONLY: oft_solver
USE oft_native_solvers, ONLY: oft_native_gmres_solver, oft_ml_precond
USE oft_lu, ONLY: oft_lusolver
USE oft_solver_utils, ONLY: create_diag_pre, create_cg_solver, create_bjacobi_pre
USE fem_base, ONLY: oft_afem_type, oft_ml_fem_type, oft_ml_fe_vecspace
USE fem_composite, ONLY: oft_fem_comp_type
USE fem_utils, ONLY: fem_interp
USE oft_lag_basis, ONLY: oft_scalar_fem, oft_3D_lagrange_cast, oft_lag_eval_all, oft_lag_geval_all
USE oft_lag_operators, ONLY: oft_lag_rinterp, oft_lag_ginterp, oft_lag_vrinterp, &
  oft_lag_getmop, oft_lag_vgetmop, oft_lag_getpdop, oft_lag_project, oft_lag_vproject, &
  oft_lag_zerob, lag_base_pop, lag_base_push
USE mhd_utils, ONLY: mu0, elec_charge
USE neoclassical_utils, ONLY: redl_bootstrap, redl_collisionality
USE tracing, ONLY: oft_tracer_rk
IMPLICIT NONE
#include "local.h"
PRIVATE
!------------------------------------------------------------------------------
!> Specification of target kinetic profiles on normalized flux marker \f$ s = \hat{T} \in [0, 1] \f$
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
  LOGICAL :: taper_p_edge = .FALSE. !< Apply smooth C^2 gradient taper near s=1 (for P2 wall compatibility)
  REAL(r8) :: s_taper_p = 0.95_r8   !< Start of edge pressure taper
  LOGICAL :: use_psi_profile = .FALSE. !< Evaluate kinetic profiles on normalized toroidal flux s_psi = psi_t/psi_t_edge
  LOGICAL :: use_ext_p = .FALSE. !< Use external tabular pressure profile state%p_ext(0:ns) [Pa]
  LOGICAL :: ext_prof_on_psi = .FALSE. !< External p_ext and lam_bs tables are tabulated on s_psi in [0,1]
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
  REAL(r8) :: V_tot = 0.0_r8     !< Full-device mesh volume [m^3]
  REAL(r8) :: V_lcfs = 0.0_r8    !< Full-device closed plasma volume (s <= s_lcfs) [m^3]
  REAL(r8) :: V_open = 0.0_r8    !< Full-device open SOL/vacuum volume (s > s_lcfs) [m^3]
  REAL(r8) :: s_lcfs = 1.0_r8    !< Normalized marker value s_T at LCFS (1.0 in fixed-boundary)
  REAL(r8) :: Phi_t = 0.0_r8     !< Total mesh toroidal flux [Wb] (signed)
  REAL(r8) :: Phi_lcfs = 0.0_r8  !< Closed plasma toroidal flux inside LCFS [Wb] (signed)
  REAL(r8) :: J_sol_ratio = 0.0_r8 !< L2 ratio ||J||_SOL / ||J||_plasma (0 in fixed-boundary)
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
  REAL(r8) :: R_fb_isl = 0.0_r8  !< Island/separatrix band (\f$ s \in (s_{\mathrm{LCFS}}, s_{\mathrm{LCFS}}+0.06] \f$) force-balance residual vs \f$ \|\nabla p\|_{\mathrm{plasma}} \f$
  REAL(r8) :: R_fb_vac = 0.0_r8  !< Outer vacuum buffer (\f$ s > s_{\mathrm{LCFS}}+0.06 \f$) force-balance residual vs \f$ \|\nabla p\|_{\mathrm{plasma}} \f$
  REAL(r8) :: J_core_frac = 0.0_r8 !< Core current L2 ratio \f$ \|J\|_{\mathrm{core}}/\|J\|_{\mathrm{plasma}} \f$
  REAL(r8) :: J_edge_frac = 0.0_r8 !< Edge current L2 ratio \f$ \|J\|_{\mathrm{edge}}/\|J\|_{\mathrm{plasma}} \f$
  REAL(r8) :: J_isl_ratio = 0.0_r8 !< Island/separatrix band current L2 ratio \f$ \|J\|_{\mathrm{isl}}/\|J\|_{\mathrm{plasma}} \f$
  REAL(r8) :: J_vac_ratio = 0.0_r8 !< Outer vacuum buffer current L2 ratio \f$ \|J\|_{\mathrm{vac}}/\|J\|_{\mathrm{plasma}} \f$
  REAL(r8) :: R_fb_perp = 0.0_r8 !< Perpendicular force-balance residual \f$ \|J\times B-\nabla_\perp p\|/\|\nabla p\| \f$
  REAL(r8) :: R_fb_par = 0.0_r8  !< Parallel pressure alignment error \f$ \|\hat{b}\cdot\nabla p\|/\|\nabla p\| \f$
  REAL(r8) :: R_fb_mag = 0.0_r8  !< Magnetic-pressure normalized force-balance residual \f$ \|J\times B-\nabla p\|/\|B^2/(\mu_0 a_{\mathrm{eff}})\| \f$
  REAL(r8) :: R_fb_mag_core = 0.0_r8 !< Core magnetic-pressure normalized force-balance residual
  REAL(r8) :: R_fb_gB2 = 0.0_r8  !< Strong-form residual normalized by \f$ \|\nabla(|B|^2/(2\mu_0))\|_{L^2} \f$
  REAL(r8) :: R_fb_gB2_core = 0.0_r8 !< Core strong-form residual normalized by \f$ \|\nabla(|B|^2/(2\mu_0))\|_{L^2} \f$
  REAL(r8) :: R_fb_weak_p = 0.0_r8 !< Weak-form L2-projected residual \f$ \|F_h\|_{L^2}/\|\nabla p\|_{L^2} \f$
  REAL(r8) :: R_fb_weak_p_core = 0.0_r8 !< Core weak-form L2-projected residual \f$ \|F_h\|_{L^2}/\|\nabla p\|_{L^2} \f$
  REAL(r8) :: R_fb_weak_gB2 = 0.0_r8 !< Weak-form L2-projected residual \f$ \|F_h\|_{L^2}/\|\nabla(|B|^2/(2\mu_0))\|_{L^2} \f$
  REAL(r8) :: R_fb_weak_gB2_core = 0.0_r8 !< Core weak-form L2-projected residual (MRX/VMEC parity)
  REAL(r8) :: R_fb_proj = 0.0_r8 !< L2-projected continuous current force-balance residual (all plasma)
  REAL(r8) :: R_fb_proj_core = 0.0_r8 !< L2-projected continuous current force-balance residual (core)
  REAL(r8) :: a_eff = 0.0_r8     !< Effective minor radius \f$ \sqrt{V_{\mathrm{plasma}} / (2\pi^2 R_{\mathrm{ax},0})} \f$ [m]
  REAL(r8) :: F_qs_rel = 0.0_r8  !< Volume-RMS relative two-term QS error
  REAL(r8) :: F_qs_sax = 0.0_r8  !< Volume-RMS Saxena-normalized two-term QS error
  REAL(r8) :: jdotB_match = 0.0_r8 !< Relative L2 discrepancy between \f$ \langle J\cdot B\rangle \f$ and \f$ \langle J_{\mathrm{bs}}\cdot B\rangle \f$
  !--- 1D flux-surface grid (0:ns)
  REAL(r8), ALLOCATABLE :: s_grid(:)    !< \f$ \hat{T} \f$ grid [0:ns]
  REAL(r8), ALLOCATABLE :: s_psi(:)     !< Normalized toroidal flux \f$ \psi_t / \psi_{t,\mathrm{edge}} \f$ on s_grid [0:ns]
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
  REAL(r8), ALLOCATABLE :: lam_cd(:)    !< Optional prescribed force-free RF/ECCD \f$ \lambda_{\mathrm{CD}}(s_\psi) \f$ [A/(T*m^2)]
  REAL(r8), ALLOCATABLE :: p_ext(:)     !< Optional external target pressure table p(s) [Pa] [0:ns]
  !--- Traced-line raw diagnostics (1:ntr)
  REAL(r8), ALLOCATABLE :: tr_rstart(:) !< Starting R at \f$ \phi=0 \f$ [m]
  REAL(r8), ALLOCATABLE :: tr_s0(:)     !< Marker s_T at traced launch point (R_start, phi=0, Z_launch)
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
  !--- Field-line Boozer spectrum extraction data
  INTEGER(i4) :: booz_mmax = 6          !< Max poloidal Boozer mode m
  INTEGER(i4) :: booz_nmax = 6          !< Max toroidal Boozer mode |n| (in field periods)
  INTEGER(i4) :: booz_nmodes = 0        !< Total number of cosine Boozer modes
  INTEGER(i4), ALLOCATABLE :: booz_m(:) !< Poloidal mode indices [1:booz_nmodes]
  INTEGER(i4), ALLOCATABLE :: booz_n(:) !< Right-handed toroidal mode indices [1:booz_nmodes]
  REAL(r8), ALLOCATABLE :: tr_Bmn(:,:)  !< Extracted Boozer B_mn(m,n) [booz_nmodes, ntr]
  REAL(r8), ALLOCATABLE :: tr_booz_res(:)!< Relative weighted L2 Boozer reconstruction residual [ntr]
  REAL(r8), ALLOCATABLE :: tr_GplusI(:) !< Field-line exact G + iota*I_co [T*m] [ntr]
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
  LOGICAL :: use_psi_map = .FALSE. !< Map s_T -> s_psi before evaluating mode 1 pressure
  LOGICAL :: use_psi_lam = .FALSE. !< Map s_T -> s_psi before evaluating mode 2 lam_bs
  LOGICAL :: helical_flatten = .FALSE. !< Multiply mode 2 lam_bs by local |grad T| flattening weight inside islands
  REAL(r8) :: helical_cut = 0.5_r8 !< Threshold ratio |grad T|/<|grad T|>_s below which smoothstep5 suppresses lam_bs
  REAL(r8) :: s_lcfs = 1.0_r8 !< Normalized marker LCFS cutoff (1.0 in fixed-boundary)
  REAL(r8) :: T_max = 1.0_r8
  REAL(r8) :: T_wall = 0.0_r8
  TYPE(equil_profile_spec) :: spec
  INTEGER(i4) :: ns = 0
  REAL(r8), POINTER :: s_grid(:) => NULL()
  REAL(r8), POINTER :: s_psi_grid(:) => NULL()
  REAL(r8), POINTER :: y_grid(:) => NULL()
  REAL(r8), POINTER :: cd_grid(:) => NULL()
  REAL(r8), POINTER :: p_grid(:) => NULL()
  REAL(r8), POINTER :: gT_avg(:) => NULL()
  TYPE(oft_lag_ginterp), POINTER :: gT_interp => NULL()
CONTAINS
  PROCEDURE :: interp => s_table_interp_apply
END TYPE s_table_interp
!------------------------------------------------------------------------------
!> SPD diagonal similarity-scaled wrapper around a factored preconditioner:
!! \f$ P_k^{-1} = S_k \, P_0^{-1} \, S_k \f$ with \f$ S_k = \sqrt{\mathrm{diag}(A_0)/\mathrm{diag}(A_k)} \f$.
!! Preserves strict symmetry and positive-definiteness for PCG when \f$ P_0^{-1} \f$ is SPD.
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_solver) :: diag_scaled_pre
  CLASS(oft_solver), POINTER :: base_pre => NULL() !< Already-factored SPD preconditioner
  CLASS(oft_vector), POINTER :: scale_vec => NULL() !< Positive diagonal scaling S_k
  CLASS(oft_vector), POINTER :: work_in => NULL() !< Reusable scratch vector
CONTAINS
  !> Apply P_k^{-1} g = S_k * (P_0^{-1} (S_k * g))
  PROCEDURE :: apply => diag_scaled_pre_apply
  !> Clean up internal scratch vector (does not destroy base_pre or scale_vec)
  PROCEDURE :: delete => diag_scaled_pre_delete
END TYPE diag_scaled_pre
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
!--- Helper interpolator evaluating pointwise strong force residual (J x B)/mu0 - grad(p) for weak L2 projection
TYPE, EXTENDS(fem_interp) :: force_err_interp
  CLASS(fem_interp), POINTER :: B_interp => NULL()
  CLASS(fem_interp), POINTER :: J_interp => NULL()
  CLASS(fem_interp), POINTER :: gp_interp => NULL()
CONTAINS
  PROCEDURE :: interp => force_err_interp_apply
END TYPE force_err_interp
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
PUBLIC :: equil_bs_init, equil_bs_delete, equil_eval_profile, equil_solve_marker_T, &
  equil_calibrate_transport_p, equil_solve_transport_p, &
  equil_l2_project, equil_project_profiles, equil_volume_binning, equil_trace_surfaces, &
  equil_detect_lcfs, equil_compute_bootstrap, equil_eval_diagnostics, equil_write_profile_table, &
  equil_write_boozer_bc, equil_eval_poloidal_grid, equil_dump_poloidal_grid, equil_dump_b3d_grid, &
  equil_load_ext_lam, equil_load_ext_p, equil_set_ext_lam, equil_set_ext_p, &
  equil_interp_sphi_table, &
  equil_cyl_coords, equil_grad_phi, equil_aa_init, equil_aa_step, equil_aa_delete, &
  equil_dp_tan_setup, equil_dp_tan_apply, equil_dp_tan_delete, &
  equil_eval_pdop_rhs, equil_solve_fixed_p, equil_solve_kperp_matched_p
!------------------------------------------------------------------------------
!> Persistent linear anisotropic conduction tangent state (ET-1)
!!
!! Reuses the assembled SPD anisotropic conduction matrix \f$ A_T(\mathbf{B}^*) \f$
!! and mass matrix \f$ M \f$ to evaluate exact linearized marker and pressure
!! responses \f$ (\delta T, \delta p) \f$ to magnetic field perturbations \f$ \delta\mathbf{B} \f$.
!------------------------------------------------------------------------------
TYPE, PUBLIC :: equil_dp_tan_state
  LOGICAL :: initialized = .FALSE.
  REAL(r8) :: perp_ratio = 1.0d-5
  REAL(r8) :: T_scale_ref = 1.0_r8
  REAL(r8) :: q_coef(4) = 0.0_r8
  CLASS(oft_matrix), POINTER :: pdop => NULL()
  CLASS(oft_matrix), POINTER :: mop => NULL()
  CLASS(oft_solver), POINTER :: cg_sol => NULL()
  CLASS(oft_solver), POINTER :: bj_pre => NULL()
  REAL(r8), ALLOCATABLE :: dq_du(:)
END TYPE equil_dp_tan_state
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
ALLOCATE(state%s_grid(0:state%ns), state%s_psi(0:state%ns), state%V(0:state%ns), state%Phi_tor(0:state%ns), &
  state%psi_t(0:state%ns), state%I_cur(0:state%ns), state%B2_vol(0:state%ns), &
  state%JdotB_vol(0:state%ns), state%dV_dpsi(0:state%ns), state%ds_dpsi(0:state%ns), &
  state%iota(0:state%ns), state%eps(0:state%ns), state%ft(0:state%ns), &
  state%B2_avg(0:state%ns), state%Binv_avg(0:state%ns), state%G_booz(0:state%ns), &
  state%Gtilde(0:state%ns), state%qR(0:state%ns), state%conf_wt(0:state%ns), &
  state%nu_e_star(0:state%ns), state%nu_i_star(0:state%ns), state%jdotB_bs(0:state%ns), &
  state%lam_bs_new(0:state%ns), state%lam_bs(0:state%ns), state%lam_cd(0:state%ns), state%p_ext(0:state%ns))
DO j = 0, state%ns
  state%s_grid(j) = REAL(j, r8) / REAL(state%ns, r8)
  state%s_psi(j)  = state%s_grid(j)
END DO
state%s_lcfs = 1.0_r8; state%V_lcfs = 0.0_r8; state%V_open = 0.0_r8
state%Phi_lcfs = 0.0_r8; state%J_sol_ratio = 0.0_r8
state%V = 0.0_r8; state%Phi_tor = 0.0_r8; state%psi_t = 0.0_r8; state%I_cur = 0.0_r8
state%B2_vol = 0.0_r8; state%JdotB_vol = 0.0_r8; state%dV_dpsi = 0.0_r8; state%ds_dpsi = 0.0_r8
state%iota = 0.0_r8; state%eps = 0.0_r8; state%ft = 0.0_r8; state%B2_avg = 0.0_r8
state%Binv_avg = 0.0_r8; state%G_booz = 0.0_r8; state%Gtilde = 0.0_r8; state%qR = 0.0_r8
state%conf_wt = 1.0_r8; state%nu_e_star = 0.0_r8; state%nu_i_star = 0.0_r8
state%jdotB_bs = 0.0_r8; state%lam_bs_new = 0.0_r8; state%lam_bs = 0.0_r8; state%lam_cd = 0.0_r8; state%p_ext = 0.0_r8
ALLOCATE(state%tr_rstart(state%ntr), state%tr_s0(state%ntr), state%tr_sbar(state%ntr), state%tr_sstd(state%ntr), &
  state%tr_iota(state%ntr), state%tr_eps(state%ntr), state%tr_ft(state%ntr), &
  state%tr_B2(state%ntr), state%tr_Binv(state%ntr), state%tr_Bmin(state%ntr), &
  state%tr_Bmax(state%ntr), state%tr_good(state%ntr), &
  state%tr_booz_res(state%ntr), state%tr_GplusI(state%ntr))
state%tr_rstart = 0.0_r8; state%tr_s0 = 0.0_r8; state%tr_sbar = 0.0_r8; state%tr_sstd = 0.0_r8
state%tr_iota = 0.0_r8; state%tr_eps = 0.0_r8; state%tr_ft = 0.0_r8
state%tr_B2 = 0.0_r8; state%tr_Binv = 0.0_r8; state%tr_Bmin = 0.0_r8; state%tr_Bmax = 0.0_r8
state%tr_good = .FALSE.; state%tr_booz_res = 1.0_r8; state%tr_GplusI = 0.0_r8
state%booz_nmodes = 0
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
DEALLOCATE(state%s_grid, state%s_psi, state%V, state%Phi_tor, state%psi_t, state%I_cur, state%B2_vol, &
  state%JdotB_vol, state%dV_dpsi, state%ds_dpsi, state%iota, state%eps, state%ft, &
  state%B2_avg, state%Binv_avg, state%G_booz, state%Gtilde, state%qR, state%conf_wt, &
  state%nu_e_star, state%nu_i_star, state%jdotB_bs, state%lam_bs_new, state%lam_bs, state%lam_cd, state%p_ext)
DEALLOCATE(state%tr_rstart, state%tr_s0, state%tr_sbar, state%tr_sstd, state%tr_iota, state%tr_eps, &
  state%tr_ft, state%tr_B2, state%tr_Binv, state%tr_Bmin, state%tr_Bmax, state%tr_good, &
  state%tr_booz_res, state%tr_GplusI)
IF(ALLOCATED(state%booz_m))DEALLOCATE(state%booz_m)
IF(ALLOCATED(state%booz_n))DEALLOCATE(state%booz_n)
IF(ALLOCATED(state%tr_Bmn))DEALLOCATE(state%tr_Bmn)
state%booz_nmodes = 0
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
REAL(r8) :: u, w_tap, dw_tap, ds_tap, p_edge_loc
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
!--- Optional narrow C^2 edge taper so dp/ds -> 0 smoothly at s = 1 (wall compatibility)
IF(spec%taper_p_edge .AND. s > spec%s_taper_p)THEN
  ds_tap = MAX(1.0_r8 - spec%s_taper_p, 1.0d-4)
  u = MIN(MAX((s - spec%s_taper_p) / ds_tap, 0.0_r8), 1.0_r8)
  w_tap = 1.0_r8 - smoothstep5(u)
  dw_tap = -(30.0_r8 * u*u * (1.0_r8 - u)**2) / ds_tap
  p_edge_loc = 2.0_r8 * elec_charge * spec%n_edge * Te_edge_eff
  dp_ds = dp_ds * w_tap + (p - p_edge_loc) * dw_tap
  p = p_edge_loc + (p - p_edge_loc) * w_tap
END IF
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
!> Piece-wise linear interpolation on arbitrary monotone grid xgrid(0:ns)
!------------------------------------------------------------------------------
PURE FUNCTION eval_1d_grid(ns, xgrid, y, x_in) RESULT(val)
INTEGER(i4), INTENT(in) :: ns
REAL(r8), INTENT(in) :: xgrid(0:ns)
REAL(r8), INTENT(in) :: y(0:ns)
REAL(r8), INTENT(in) :: x_in
REAL(r8) :: val, x, dx, frac
INTEGER(i4) :: lo, hi, mid
IF(x_in <= xgrid(0))THEN
  val = y(0)
  RETURN
ELSE IF(x_in >= xgrid(ns))THEN
  val = y(ns)
  RETURN
END IF
x = x_in
lo = 0_i4
hi = ns
DO WHILE(hi - lo > 1_i4)
  mid = (lo + hi) / 2_i4
  IF(xgrid(mid) <= x)THEN
    lo = mid
  ELSE
    hi = mid
  END IF
END DO
dx = xgrid(lo + 1) - xgrid(lo)
IF(dx > 1.0d-30)THEN
  frac = (x - xgrid(lo)) / dx
ELSE
  frac = 0.0_r8
END IF
val = (1.0_r8 - frac) * y(lo) + frac * y(lo + 1)
END FUNCTION eval_1d_grid
!------------------------------------------------------------------------------
!> Interpolator callback for projecting p(s) or mu0*lam_bs(s) onto Lagrange FE
!------------------------------------------------------------------------------
SUBROUTINE s_table_interp_apply(self, cell, f, gop, val)
CLASS(s_table_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: Tval(1), gTval(3), s, s_eval, Te, Ti, ne, ni, dTe, dTi, dne, dni, p, dp, w_tap
REAL(r8) :: gT_mag, gT_ref, w_hel
CALL self%oft_lag_rinterp%interp(cell, f, gop, Tval)
s = 1.0_r8 - (Tval(1) - self%T_wall) / MAX(self%T_max - self%T_wall, 1.0d-30)
s = MIN(MAX(s, 0.0_r8), 1.0_r8)
IF(self%s_lcfs < 0.9999_r8 .AND. s >= self%s_lcfs)THEN
  val(1) = 0.0_r8
  RETURN
END IF
IF(self%mode == 3)THEN
  val(1) = MAX(eval_1d_uniform(self%ns, self%p_grid, s), 0.0_r8)
ELSE IF(self%mode == 1)THEN
  IF(self%use_psi_map)THEN
    s_eval = eval_1d_grid(self%ns, self%s_grid, self%s_psi_grid, s)
  ELSE IF(self%s_lcfs < 0.9999_r8)THEN
    s_eval = MIN(MAX(s / MAX(self%s_lcfs, 1.0d-4), 0.0_r8), 1.0_r8)
  ELSE
    s_eval = s
  END IF
  IF(self%spec%use_ext_p .AND. ASSOCIATED(self%p_grid))THEN
    p = MAX(eval_1d_uniform(self%ns, self%p_grid, s_eval), 0.0_r8)
  ELSE
    CALL equil_eval_profile(self%spec, s_eval, Te, Ti, ne, ni, dTe, dTi, dne, dni, p, dp)
    IF(self%s_lcfs < 0.9999_r8 .AND. self%spec%T_edge > 1.0d-12 .AND. s_eval > 0.95_r8)THEN
      w_tap = 1.0_r8 - smoothstep5((s_eval - 0.95_r8) / 0.05_r8)
      p = p * w_tap
    END IF
  END IF
  val(1) = p
ELSE
  IF(self%use_psi_lam)THEN
    s_eval = eval_1d_grid(self%ns, self%s_grid, self%s_psi_grid, s)
    val(1) = mu0 * eval_1d_uniform(self%ns, self%y_grid, s_eval)
  ELSE
    val(1) = mu0 * eval_1d_grid(self%ns, self%s_grid, self%y_grid, s)
  END IF
  IF(self%helical_flatten .AND. ASSOCIATED(self%gT_interp) .AND. ASSOCIATED(self%gT_avg))THEN
    CALL self%gT_interp%interp(cell, f, gop, gTval)
    gT_mag = SQRT(SUM(gTval**2)) / MAX(self%T_max - self%T_wall, 1.0d-30)
    gT_ref = eval_1d_grid(self%ns, self%s_grid, self%gT_avg, s)
    IF(gT_ref > 1.0d-12 .AND. self%helical_cut > 1.0d-6)THEN
      w_hel = smoothstep5((gT_mag / gT_ref) / self%helical_cut)
      val(1) = val(1) * w_hel
    END IF
  END IF
  IF(ASSOCIATED(self%cd_grid))THEN
    IF(ASSOCIATED(self%s_psi_grid))THEN
      s_eval = eval_1d_grid(self%ns, self%s_grid, self%s_psi_grid, s)
    ELSE IF(self%s_lcfs < 0.9999_r8)THEN
      s_eval = MIN(MAX(s / MAX(self%s_lcfs, 1.0d-4), 0.0_r8), 1.0_r8)
    ELSE
      s_eval = s
    END IF
    val(1) = val(1) + mu0 * eval_1d_uniform(self%ns, self%cd_grid, s_eval)
  END IF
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
!> Pointwise force-balance error \f$ (\mathbf{J}\times\mathbf{B})/\mu_0 - \nabla p \f$
!! for weak-form \f$ L^2 \f$ projection into the velocity FE test space.
!------------------------------------------------------------------------------
SUBROUTINE force_err_interp_apply(self, cell, f, gop, val)
CLASS(force_err_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: Bvec(3), Jvec(3), gpvec(3)
CALL self%B_interp%interp(cell, f, gop, Bvec)
CALL self%J_interp%interp(cell, f, gop, Jvec)
CALL self%gp_interp%interp(cell, f, gop, gpvec)
val(1:3) = cross_product(Jvec, Bvec) / mu0 - gpvec
END SUBROUTINE force_err_interp_apply
!------------------------------------------------------------------------------
!> Solve frozen-B steady anisotropic heat equation for flux-surface marker T
!!
!! Solves \f$ -\nabla\cdot[( (1-\epsilon_\perp)\hat{\mathbf{b}}\hat{\mathbf{b}}
!! + \epsilon_\perp \mathbf{I})\nabla T] = 1 \f$ with \f$ T = 0 \f$ on the boundary,
!! returning the Lagrange vector `T_vec` and its global maximum `T_max_out`.
!------------------------------------------------------------------------------
SUBROUTINE equil_solve_marker_T(ml_lag, B_interp, T_vec, perp_ratio, T_max_out, rel_res_out, &
    use_mg, cg_its_out, core_cut)
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_lag
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(oft_vector), INTENT(inout) :: T_vec
REAL(r8), INTENT(in) :: perp_ratio
REAL(r8), INTENT(out) :: T_max_out
REAL(r8), OPTIONAL, INTENT(out) :: rel_res_out
LOGICAL, OPTIONAL, INTENT(in) :: use_mg
INTEGER(i4), OPTIONAL, INTENT(out) :: cg_its_out
REAL(r8), OPTIONAL, INTENT(in) :: core_cut !< Optional core-localized 2nd-pass source cutoff in (0,1)
INTEGER(i4) :: i, lev, nlev_p, minlev_p, fine_lev, ierr, its_done
REAL(r8) :: rhs_norm, res_norm, tmax_loc, tmax_pass1, cut_val, s_src
REAL(r8), POINTER :: vals(:), tvals(:)
CLASS(oft_vector), POINTER :: ones, rhs
CLASS(oft_matrix), POINTER :: mop, pdop
CLASS(oft_afem_type), POINTER :: lag_rep
CLASS(oft_solver), POINTER :: cg_sol, bj_pre
TYPE(oft_matrix_ptr), ALLOCATABLE :: pdop_ml(:)
TYPE(oft_ml_fe_vecspace), TARGET :: ml_vs
TYPE(oft_lag_zerob), TARGET :: lag_zb
TYPE(oft_native_gmres_solver), POINTER :: fgmres_sol, sm_gmres, coarse_sol
TYPE(oft_ml_precond), POINTER :: mg_top, mg_cur
TYPE(oft_lusolver), POINTER :: coarse_lu
LOGICAL :: do_mg, do_core
DEBUG_STACK_PUSH
fine_lev = ml_lag%level
lag_rep => ml_lag%current_level
do_mg = .FALSE.
IF(PRESENT(use_mg))do_mg = use_mg
cut_val = 0.0_r8
IF(PRESENT(core_cut))cut_val = core_cut
do_core = (cut_val > 1.0d-4 .AND. cut_val < 0.99_r8)
minlev_p = MAX(ml_lag%minlev, ml_lag%blevel + 1)
IF(do_mg .AND. (fine_lev <= minlev_p))do_mg = .FALSE.
NULLIFY(mop, pdop, vals, tvals, cg_sol, bj_pre, fgmres_sol, coarse_sol, mg_top, mg_cur, coarse_lu)
CALL ml_lag%vec_create(ones)
CALL ml_lag%vec_create(rhs)
CALL ones%set(1.0_r8)
CALL oft_lag_getmop(lag_rep, mop, 'none')
CALL mop%apply(ones, rhs)
!--- Zero Dirichlet boundary entries in RHS and initial guess
CALL rhs%get_local(vals)
DO i = 1, lag_rep%ne
  IF(lag_rep%global%gbe(i))vals(i) = 0.0_r8
END DO
CALL rhs%restore_local(vals)
DEALLOCATE(vals)
CALL T_vec%set(0.0_r8)
rhs_norm = SQRT(rhs%dot(rhs))
IF(do_mg)THEN
  !--- Build p-multigrid hierarchy (p = 1 .. order on finest mesh)
  nlev_p = fine_lev - minlev_p + 1
  ALLOCATE(pdop_ml(nlev_p))
  DO i = 1, nlev_p
    lev = minlev_p + i - 1
    CALL ml_lag%set_level(lev)
    NULLIFY(pdop_ml(i)%m)
    CALL assemble_const_pdop(ml_lag%current_level, pdop_ml(i)%m, B_interp, perp_ratio, &
      ml_lag%current_level%global%gbe)
  END DO
  CALL ml_lag%set_level(fine_lev)
  pdop => pdop_ml(nlev_p)%m
  ml_vs%ML_FE_rep => ml_lag
  ml_vs%base_pop => lag_base_pop
  ml_vs%base_push => lag_base_push
  lag_zb%ML_lag_rep => ml_lag
  !--- Construct V-cycle p-MG: fine BJ-LU FGMRES(2) smoothers + exact p=1 direct LU coarse solve
  ALLOCATE(mg_top)
  mg_cur => mg_top
  DO i = nlev_p, 1, -1
    lev = minlev_p + i - 1
    mg_cur%ml_vecspace => ml_vs
    mg_cur%level = lev
    mg_cur%minlevel = minlev_p
    mg_cur%A => pdop_ml(i)%m
    mg_cur%bc => lag_zb
    IF(i == 1)THEN
      ALLOCATE(coarse_lu)
      coarse_lu%A => pdop_ml(1)%m
      IF(oft_env%nprocs > 1)THEN
#ifdef HAVE_MUMPS
        coarse_lu%package = 'mumps'
        coarse_lu%distributed = .TRUE.
#elif defined(HAVE_SUPERLU_DIST)
        coarse_lu%package = 'superd'
        coarse_lu%distributed = .TRUE.
#else
        coarse_lu%package = 'umfpack'
        coarse_lu%distributed = .FALSE.
#endif
      ELSE
        coarse_lu%package = 'umfpack'
        coarse_lu%distributed = .FALSE.
      END IF
      ALLOCATE(coarse_sol)
      coarse_sol%A => pdop_ml(1)%m
      coarse_sol%pre => coarse_lu
      coarse_sol%bc => lag_zb
      coarse_sol%its = 2
      coarse_sol%nrits = 2
      coarse_sol%pm = .FALSE.
      mg_cur%smooth_up => coarse_sol
      NULLIFY(mg_cur%smooth_down, mg_cur%base_solve)
    ELSE
      ALLOCATE(sm_gmres)
      sm_gmres%A => pdop_ml(i)%m
      sm_gmres%bc => lag_zb
      sm_gmres%its = 2
      sm_gmres%nrits = 2
      sm_gmres%pm = .FALSE.
      CALL create_bjacobi_pre(sm_gmres%pre, 1)
      sm_gmres%pre%A => pdop_ml(i)%m
      mg_cur%smooth_up => sm_gmres
      mg_cur%smooth_down => sm_gmres
      mg_cur%symmetric = .TRUE.
      ALLOCATE(oft_ml_precond::mg_cur%base_solve)
      SELECT TYPE(nxt => mg_cur%base_solve)
        TYPE IS(oft_ml_precond)
          mg_cur => nxt
      END SELECT
    END IF
  END DO
  ALLOCATE(fgmres_sol)
  fgmres_sol%A => pdop
  fgmres_sol%pre => mg_top
  fgmres_sol%bc => lag_zb
  fgmres_sol%its = 400
  fgmres_sol%nrits = 30
  fgmres_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-15)
  fgmres_sol%rtol = 1.0d-10
  fgmres_sol%pm = .FALSE.
  CALL fgmres_sol%apply(T_vec, rhs)
  res_norm = SQRT(rhs%dot(rhs))
  its_done = fgmres_sol%cits
  IF(do_core)THEN
    CALL T_vec%get_local(tvals)
    tmax_loc = MAXVAL(tvals)
#ifdef HAVE_MPI
    CALL MPI_ALLREDUCE(tmax_loc, tmax_pass1, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#else
    tmax_pass1 = tmax_loc
#endif
    CALL ones%get_local(vals)
    DO i = 1, lag_rep%ne
      s_src = MAX(0.0_r8, (tvals(i) / MAX(tmax_pass1, 1.0d-30) - cut_val) / MAX(1.0_r8 - cut_val, 1.0d-4))
      vals(i) = s_src * s_src
    END DO
    CALL ones%restore_local(vals)
    DEALLOCATE(vals, tvals)
    CALL mop%apply(ones, rhs)
    CALL rhs%get_local(vals)
    DO i = 1, lag_rep%ne
      IF(lag_rep%global%gbe(i))vals(i) = 0.0_r8
    END DO
    CALL rhs%restore_local(vals)
    DEALLOCATE(vals)
    CALL T_vec%set(0.0_r8)
    rhs_norm = SQRT(rhs%dot(rhs))
    fgmres_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-15)
    CALL fgmres_sol%apply(T_vec, rhs)
    res_norm = SQRT(rhs%dot(rhs))
    its_done = its_done + fgmres_sol%cits
  END IF
  CALL fgmres_sol%delete(.TRUE.); DEALLOCATE(fgmres_sol)
  DO i = 1, nlev_p
    CALL pdop_ml(i)%m%delete(); DEALLOCATE(pdop_ml(i)%m)
  END DO
  DEALLOCATE(pdop_ml)
  NULLIFY(pdop)
ELSE
  CALL assemble_const_pdop(lag_rep, pdop, B_interp, perp_ratio, lag_rep%global%gbe)
  !--- Solve SPD anisotropic heat system with FP32 Mono Block-Jacobi LU (row_perm=F) inside FP64 PCG
  CALL create_cg_solver(cg_sol)
  CALL create_bjacobi_pre(bj_pre, 1)
  CALL set_bjacobi_fp32_lu(bj_pre)
  cg_sol%A => pdop
  bj_pre%A => pdop
  cg_sol%pre => bj_pre
  cg_sol%its = 10000
  cg_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-15)
  cg_sol%rtol = 1.0d-10
  cg_sol%pm = .FALSE.
  CALL cg_sol%apply(T_vec, rhs)
  res_norm = SQRT(rhs%dot(rhs))
  its_done = cg_sol%cits
  IF(do_core)THEN
    CALL T_vec%get_local(tvals)
    tmax_loc = MAXVAL(tvals)
#ifdef HAVE_MPI
    CALL MPI_ALLREDUCE(tmax_loc, tmax_pass1, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#else
    tmax_pass1 = tmax_loc
#endif
    CALL ones%get_local(vals)
    DO i = 1, lag_rep%ne
      s_src = MAX(0.0_r8, (tvals(i) / MAX(tmax_pass1, 1.0d-30) - cut_val) / MAX(1.0_r8 - cut_val, 1.0d-4))
      vals(i) = s_src * s_src
    END DO
    CALL ones%restore_local(vals)
    DEALLOCATE(vals, tvals)
    CALL mop%apply(ones, rhs)
    CALL rhs%get_local(vals)
    DO i = 1, lag_rep%ne
      IF(lag_rep%global%gbe(i))vals(i) = 0.0_r8
    END DO
    CALL rhs%restore_local(vals)
    DEALLOCATE(vals)
    CALL T_vec%set(0.0_r8)
    rhs_norm = SQRT(rhs%dot(rhs))
    cg_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-15)
    CALL cg_sol%apply(T_vec, rhs)
    res_norm = SQRT(rhs%dot(rhs))
    its_done = its_done + cg_sol%cits
  END IF
  CALL cg_sol%delete(); DEALLOCATE(cg_sol)
  CALL bj_pre%delete(); DEALLOCATE(bj_pre)
  CALL pdop%delete(); DEALLOCATE(pdop)
END IF
IF(PRESENT(rel_res_out))rel_res_out = res_norm / MAX(rhs_norm, 1.0d-30)
IF(PRESENT(cg_its_out))cg_its_out = its_done
IF(oft_env%head_proc .AND. (res_norm / MAX(rhs_norm, 1.0d-30)) > 1.0d-5)THEN
  WRITE(*,'(A,ES10.2,A,I5)')'WARNING: equil_solve_marker_T unconverged rel_res=', &
    res_norm / MAX(rhs_norm, 1.0d-30), '  its=', its_done
END IF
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
CALL mop%delete(); DEALLOCATE(mop)
CALL ones%delete(); DEALLOCATE(ones)
CALL rhs%delete(); DEALLOCATE(rhs)
DEBUG_STACK_POP
END SUBROUTINE equil_solve_marker_T
!------------------------------------------------------------------------------
!> Calibrate smooth 1D transport heat source Q(u) = sum_{m=1}^4 c_m * u^m
!! (with smooth positive u = 0.5*(T/T_scale_ref + sqrt((T/T_scale_ref)^2 + 1e-8)))
!! so the SPD anisotropic conduction PDE L_aniso(B) p = Q(u), p|_bdy = 0
!! reproduces p_target_vec in L2(Omega) without any discrete s_lcfs switch (SP-5).
!------------------------------------------------------------------------------
SUBROUTINE equil_calibrate_transport_p(ml_lag, B_interp, T_vec, p_target_vec, perp_ratio, &
    T_scale_ref, q_coef, fit_rel_err)
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_lag
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(oft_vector), INTENT(inout) :: T_vec, p_target_vec
REAL(r8), INTENT(in) :: perp_ratio, T_scale_ref
REAL(r8), INTENT(out) :: q_coef(4)
REAL(r8), OPTIONAL, INTENT(out) :: fit_rel_err
INTEGER(i4) :: i, j, k, m, info, ipiv(4)
REAL(r8) :: u_raw, u_pos, rhs_norm, Gmat(4,4), bvec(4), err_sq, tgt_sq
REAL(r8), POINTER :: tvals(:), uvals(:), rvals(:)
CLASS(oft_vector), POINTER :: u_vec, rhs, tmp_v
CLASS(oft_vector), POINTER :: p1, p2, p3, p4
CLASS(oft_matrix), POINTER :: mop, pdop
CLASS(oft_afem_type), POINTER :: lag_rep
CLASS(oft_solver), POINTER :: cg_sol, bj_pre
EXTERNAL :: DGESV
DEBUG_STACK_PUSH
lag_rep => ml_lag%current_level
NULLIFY(mop, pdop, cg_sol, bj_pre, u_vec, rhs, tmp_v, p1, p2, p3, p4, tvals, uvals, rvals)
CALL ml_lag%vec_create(u_vec)
CALL ml_lag%vec_create(rhs)
CALL ml_lag%vec_create(tmp_v)
CALL ml_lag%vec_create(p1); CALL ml_lag%vec_create(p2)
CALL ml_lag%vec_create(p3); CALL ml_lag%vec_create(p4)
CALL oft_lag_getmop(lag_rep, mop, 'none')
CALL oft_lag_getpdop(lag_rep, pdop, B_interp, 'list', perp=perp_ratio, be_flag=lag_rep%global%gbe)
CALL create_cg_solver(cg_sol)
CALL create_bjacobi_pre(bj_pre, 1)
cg_sol%A => pdop; bj_pre%A => pdop; cg_sol%pre => bj_pre
cg_sol%its = 10000; cg_sol%rtol = 1.0d-10; cg_sol%pm = .FALSE.
CALL T_vec%get_local(tvals)
DO m = 1, 4
  CALL u_vec%get_local(uvals)
  DO i = 1, lag_rep%ne
    u_raw = tvals(i) / MAX(T_scale_ref, 1.0d-30)
    u_pos = 0.5_r8 * (u_raw + SQRT(u_raw*u_raw + 1.0d-8))
    uvals(i) = u_pos**m
  END DO
  CALL u_vec%restore_local(uvals)
  DEALLOCATE(uvals)
  CALL mop%apply(u_vec, rhs)
  CALL rhs%get_local(rvals)
  DO i = 1, lag_rep%ne
    IF(lag_rep%global%gbe(i))rvals(i) = 0.0_r8
  END DO
  CALL rhs%restore_local(rvals)
  DEALLOCATE(rvals)
  rhs_norm = SQRT(rhs%dot(rhs))
  cg_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-15)
  SELECT CASE(m)
    CASE(1); CALL p1%set(0.0_r8); CALL cg_sol%apply(p1, rhs)
    CASE(2); CALL p2%set(0.0_r8); CALL cg_sol%apply(p2, rhs)
    CASE(3); CALL p3%set(0.0_r8); CALL cg_sol%apply(p3, rhs)
    CASE(4); CALL p4%set(0.0_r8); CALL cg_sol%apply(p4, rhs)
  END SELECT
END DO
DEALLOCATE(tvals)
!--- Assemble 4x4 L2 Gram matrix G(j,k) = <p_j, M p_k> and b(j) = <p_j, M p_target>
DO j = 1, 4
  SELECT CASE(j)
    CASE(1); CALL mop%apply(p1, tmp_v)
    CASE(2); CALL mop%apply(p2, tmp_v)
    CASE(3); CALL mop%apply(p3, tmp_v)
    CASE(4); CALL mop%apply(p4, tmp_v)
  END SELECT
  Gmat(j,1) = p1%dot(tmp_v); Gmat(j,2) = p2%dot(tmp_v)
  Gmat(j,3) = p3%dot(tmp_v); Gmat(j,4) = p4%dot(tmp_v)
  bvec(j)   = p_target_vec%dot(tmp_v)
END DO
!--- Small Tikhonov regularization for smooth conditioning of polynomial basis
DO j = 1, 4
  Gmat(j,j) = Gmat(j,j) + 1.0d-10 * MAX(Gmat(1,1), 1.0d-30)
END DO
q_coef = bvec
CALL DGESV(4, 1, Gmat, 4, ipiv, q_coef, 4, info)
IF(info /= 0)q_coef = (/ bvec(1)/MAX(Gmat(1,1),1.0d-30), 0.0_r8, 0.0_r8, 0.0_r8 /)
IF(PRESENT(fit_rel_err))THEN
  CALL u_vec%set(0.0_r8)
  CALL u_vec%add(1.0_r8, q_coef(1), p1)
  CALL u_vec%add(1.0_r8, q_coef(2), p2)
  CALL u_vec%add(1.0_r8, q_coef(3), p3)
  CALL u_vec%add(1.0_r8, q_coef(4), p4)
  CALL u_vec%add(1.0_r8, -1.0_r8, p_target_vec)
  CALL mop%apply(u_vec, tmp_v)
  err_sq = MAX(u_vec%dot(tmp_v), 0.0_r8)
  CALL mop%apply(p_target_vec, tmp_v)
  tgt_sq = MAX(p_target_vec%dot(tmp_v), 1.0d-30)
  fit_rel_err = SQRT(err_sq / tgt_sq)
END IF
CALL cg_sol%delete(); DEALLOCATE(cg_sol)
CALL bj_pre%delete(); DEALLOCATE(bj_pre)
CALL pdop%delete(); DEALLOCATE(pdop)
CALL mop%delete(); DEALLOCATE(mop)
CALL u_vec%delete(); DEALLOCATE(u_vec)
CALL rhs%delete(); DEALLOCATE(rhs)
CALL tmp_v%delete(); DEALLOCATE(tmp_v)
CALL p1%delete(); DEALLOCATE(p1); CALL p2%delete(); DEALLOCATE(p2)
CALL p3%delete(); DEALLOCATE(p3); CALL p4%delete(); DEALLOCATE(p4)
DEBUG_STACK_POP
END SUBROUTINE equil_calibrate_transport_p
!------------------------------------------------------------------------------
!> Solve SPD anisotropic transport PDE L_aniso(B) p = Q(u), p|_bdy = 0 using
!! calibrated smooth source Q(u) = sum_{m=1}^4 q_coef(m)*u^m (zero discrete s_lcfs, SP-5).
!------------------------------------------------------------------------------
SUBROUTINE equil_solve_transport_p(ml_lag, B_interp, T_vec, p_vec, perp_ratio, &
    T_scale_ref, q_coef, rel_res_out)
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_lag
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(oft_vector), INTENT(inout) :: T_vec, p_vec
REAL(r8), INTENT(in) :: perp_ratio, T_scale_ref, q_coef(4)
REAL(r8), OPTIONAL, INTENT(out) :: rel_res_out
INTEGER(i4) :: i
REAL(r8) :: u_raw, u_pos, rhs_norm, res_norm
REAL(r8), POINTER :: tvals(:), qvals(:), rvals(:)
CLASS(oft_vector), POINTER :: q_vec, rhs
CLASS(oft_matrix), POINTER :: mop, pdop
CLASS(oft_afem_type), POINTER :: lag_rep
CLASS(oft_solver), POINTER :: cg_sol, bj_pre
DEBUG_STACK_PUSH
lag_rep => ml_lag%current_level
NULLIFY(mop, pdop, cg_sol, bj_pre, q_vec, rhs, tvals, qvals, rvals)
CALL ml_lag%vec_create(q_vec)
CALL ml_lag%vec_create(rhs)
CALL T_vec%get_local(tvals)
CALL q_vec%get_local(qvals)
DO i = 1, lag_rep%ne
  u_raw = tvals(i) / MAX(T_scale_ref, 1.0d-30)
  u_pos = 0.5_r8 * (u_raw + SQRT(u_raw*u_raw + 1.0d-8))
  qvals(i) = q_coef(1)*u_pos + q_coef(2)*(u_pos**2) + q_coef(3)*(u_pos**3) + q_coef(4)*(u_pos**4)
END DO
CALL q_vec%restore_local(qvals)
DEALLOCATE(tvals, qvals)
CALL oft_lag_getmop(lag_rep, mop, 'none')
CALL mop%apply(q_vec, rhs)
CALL rhs%get_local(rvals)
DO i = 1, lag_rep%ne
  IF(lag_rep%global%gbe(i))rvals(i) = 0.0_r8
END DO
CALL rhs%restore_local(rvals)
DEALLOCATE(rvals)
rhs_norm = SQRT(rhs%dot(rhs))
CALL p_vec%set(0.0_r8)
CALL oft_lag_getpdop(lag_rep, pdop, B_interp, 'list', perp=perp_ratio, be_flag=lag_rep%global%gbe)
CALL create_cg_solver(cg_sol)
CALL create_bjacobi_pre(bj_pre, 1)
cg_sol%A => pdop; bj_pre%A => pdop; cg_sol%pre => bj_pre
cg_sol%its = 10000
cg_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-15)
cg_sol%rtol = 1.0d-10
cg_sol%pm = .FALSE.
CALL cg_sol%apply(p_vec, rhs)
res_norm = SQRT(rhs%dot(rhs))
IF(PRESENT(rel_res_out))rel_res_out = res_norm / MAX(rhs_norm, 1.0d-30)
CALL cg_sol%delete(); DEALLOCATE(cg_sol)
CALL bj_pre%delete(); DEALLOCATE(bj_pre)
CALL pdop%delete(); DEALLOCATE(pdop)
CALL mop%delete(); DEALLOCATE(mop)
CALL q_vec%delete(); DEALLOCATE(q_vec)
CALL rhs%delete(); DEALLOCATE(rhs)
DEBUG_STACK_POP
END SUBROUTINE equil_solve_transport_p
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
cg_sol%its = -3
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
!! onto scalar Lagrange FE vectors from flux-surface marker T_vec
!------------------------------------------------------------------------------
SUBROUTINE equil_project_profiles(lag_rep, T_vec, T_max, T_wall, spec, p_vec, state, lam_mu_vec, &
    helical_flatten, helical_cut, T_lag_rep)
CLASS(oft_afem_type), TARGET, INTENT(inout) :: lag_rep
CLASS(oft_vector), TARGET, INTENT(inout) :: T_vec
REAL(r8), INTENT(in) :: T_max, T_wall
TYPE(equil_profile_spec), INTENT(in) :: spec
CLASS(oft_vector), OPTIONAL, INTENT(inout) :: p_vec
TYPE(equil_bs_state), OPTIONAL, TARGET, INTENT(in) :: state
CLASS(oft_vector), OPTIONAL, INTENT(inout) :: lam_mu_vec
LOGICAL, OPTIONAL, INTENT(in) :: helical_flatten
REAL(r8), OPTIONAL, INTENT(in) :: helical_cut
CLASS(oft_afem_type), OPTIONAL, TARGET, INTENT(inout) :: T_lag_rep
TYPE(s_table_interp) :: interp_obj
TYPE(oft_lag_rinterp) :: T_rloc
TYPE(oft_lag_ginterp), TARGET :: gT_loc
TYPE(oft_quad_type) :: quad
CLASS(oft_afem_type), POINTER :: T_lag_eff
CLASS(oft_scalar_fem), POINTER :: lag_s
INTEGER(i4) :: i, m, b, ns_loc, ierr
REAL(r8) :: det, vol, goptmp(3,4), Tval(1), gTval(3), s_loc, gT_mag
REAL(r8), ALLOCATABLE :: b_loc(:,:), b_glob(:,:), b_thr(:,:)
REAL(r8), ALLOCATABLE, TARGET :: gT_avg_arr(:)
LOGICAL :: do_hel, curved
DEBUG_STACK_PUSH
T_lag_eff => lag_rep
IF(PRESENT(T_lag_rep))T_lag_eff => T_lag_rep
do_hel = .FALSE.
IF(PRESENT(helical_flatten))do_hel = helical_flatten
interp_obj%u => T_vec
interp_obj%T_max = T_max
interp_obj%T_wall = T_wall
interp_obj%spec = spec
interp_obj%use_psi_map = .FALSE.
interp_obj%use_psi_lam = .FALSE.
interp_obj%helical_flatten = .FALSE.
interp_obj%helical_cut = 0.5_r8
IF(PRESENT(helical_cut))interp_obj%helical_cut = helical_cut
interp_obj%s_lcfs = 1.0_r8
NULLIFY(interp_obj%p_grid, interp_obj%gT_avg, interp_obj%gT_interp)
IF(PRESENT(state))THEN
  interp_obj%ns = state%ns
  interp_obj%s_grid => state%s_grid
  interp_obj%s_psi_grid => state%s_psi
  interp_obj%p_grid => state%p_ext
  interp_obj%s_lcfs = state%s_lcfs
  IF(spec%use_psi_profile .AND. state%psi_t(state%ns) > 1.0d-20)interp_obj%use_psi_map = .TRUE.
  IF(spec%ext_prof_on_psi .AND. state%psi_t(state%ns) > 1.0d-20)THEN
    interp_obj%use_psi_map = .TRUE.
    interp_obj%use_psi_lam = .TRUE.
  END IF
END IF
CALL interp_obj%setup(T_lag_eff)
IF(PRESENT(p_vec))THEN
  interp_obj%mode = 1
  CALL equil_l2_project(lag_rep, interp_obj, p_vec)
END IF
IF(PRESENT(lam_mu_vec).AND.PRESENT(state))THEN
  IF(do_hel)THEN
    IF(.NOT.oft_3D_lagrange_cast(lag_s, T_lag_eff)) &
      CALL oft_abort('Invalid scalar Lagrange FE for helical_flatten', 'equil_project_profiles', __FILE__)
    ns_loc = state%ns
    ALLOCATE(b_loc(2, ns_loc), b_glob(2, ns_loc), gT_avg_arr(0:ns_loc))
    b_loc = 0.0_r8
    T_rloc%u => T_vec; CALL T_rloc%setup(T_lag_eff)
    gT_loc%u => T_vec; CALL gT_loc%setup(T_lag_eff)
    CALL lag_s%mesh%quad_rule(4, quad)
    !$omp parallel default(shared) private(i,m,b,curved,goptmp,vol,det,Tval,gTval,s_loc,gT_mag,b_thr)
    ALLOCATE(b_thr(2, ns_loc))
    b_thr = 0.0_r8
    !$omp do schedule(guided)
    DO i = 1, lag_s%mesh%nc
      curved = cell_is_curved(lag_s%mesh, i)
      IF(.NOT.curved)CALL lag_s%mesh%jacobian(i, quad%pts(:,1), goptmp, vol)
      DO m = 1, quad%np
        IF(curved)CALL lag_s%mesh%jacobian(i, quad%pts(:,m), goptmp, vol)
        det = vol * quad%wts(m)
        CALL T_rloc%interp(i, quad%pts(:,m), goptmp, Tval)
        CALL gT_loc%interp(i, quad%pts(:,m), goptmp, gTval)
        s_loc = 1.0_r8 - (Tval(1) - T_wall) / MAX(T_max - T_wall, 1.0d-30)
        s_loc = MIN(MAX(s_loc, 0.0_r8), 1.0_r8)
        b = MIN(MAX(INT(FLOOR(s_loc * REAL(ns_loc, r8)), i4) + 1_i4, 1_i4), ns_loc)
        gT_mag = SQRT(SUM(gTval**2)) / MAX(T_max - T_wall, 1.0d-30)
        b_thr(1, b) = b_thr(1, b) + det
        b_thr(2, b) = b_thr(2, b) + (gT_mag**2) * det
      END DO
    END DO
    !$omp end do
    !$omp critical(hel_bin_accum)
    b_loc = b_loc + b_thr
    !$omp end critical(hel_bin_accum)
    DEALLOCATE(b_thr)
    !$omp end parallel
    CALL quad%delete()
    CALL T_rloc%delete()
#ifdef HAVE_MPI
    CALL MPI_ALLREDUCE(b_loc, b_glob, 2 * ns_loc, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
    b_glob = b_loc
#endif
    gT_avg_arr = 0.0_r8
    DO b = 1, ns_loc
      IF(b_glob(1, b) > 1.0d-20)THEN
        gT_avg_arr(b) = SQRT(b_glob(2, b) / b_glob(1, b))
      ELSE
        gT_avg_arr(b) = gT_avg_arr(b - 1)
      END IF
    END DO
    gT_avg_arr(0) = gT_avg_arr(1)
    CALL smooth_1d(ns_loc, gT_avg_arr, 2)
    interp_obj%helical_flatten = .TRUE.
    interp_obj%gT_interp => gT_loc
    interp_obj%gT_avg => gT_avg_arr
  END IF
  interp_obj%mode = 2
  interp_obj%y_grid => state%lam_bs
  IF(MAXVAL(ABS(state%lam_cd)) > 1.0d-12)THEN
    interp_obj%cd_grid => state%lam_cd
  ELSE
    NULLIFY(interp_obj%cd_grid)
  END IF
  CALL equil_l2_project(lag_rep, interp_obj, lam_mu_vec)
  IF(do_hel)THEN
    NULLIFY(interp_obj%gT_interp, interp_obj%gT_avg)
    CALL gT_loc%delete()
    DEALLOCATE(b_loc, b_glob, gT_avg_arr)
  END IF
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
INTEGER(i4) :: i, m, b, j, ns, ns_in, ns_out, qord, ierr
REAL(r8) :: det, vol, goptmp(3,4), pt(3), gphi(3), Bval(3), Jval(3), Tval(1)
REAL(r8) :: s, dphi_per, nfp_r, dV_full, b2, dpsi, ds_loc, dV_loc
REAL(r8), ALLOCATABLE :: bins_loc(:,:), bins_glob(:,:), bins_thr(:,:)
REAL(r8), ALLOCATABLE :: V_sm(:), psi_sm(:), dV_ds(:), dpsi_ds(:)
LOGICAL :: curved
TYPE(oft_quad_type) :: quad
DEBUG_STACK_PUSH
ns = state%ns
!--- Build LCFS-adaptive 2-piece uniform s_grid concentrating 85% of bins inside [0, s_lcfs]
IF(state%s_lcfs < 0.9999_r8 .AND. ns >= 20_i4)THEN
  ns_in = MAX(MIN(NINT(0.85_r8 * REAL(ns, r8), i4), ns - 5_i4), 10_i4)
  ns_out = ns - ns_in
  DO j = 0, ns_in
    state%s_grid(j) = state%s_lcfs * REAL(j, r8) / REAL(ns_in, r8)
  END DO
  DO j = 1, ns_out
    state%s_grid(ns_in + j) = state%s_lcfs + (1.0_r8 - state%s_lcfs) * REAL(j, r8) / REAL(ns_out, r8)
  END DO
  state%s_grid(ns_in) = state%s_lcfs
  state%s_grid(ns) = 1.0_r8
ELSE
  ns_in = ns
  ns_out = 0_i4
  DO j = 0, ns
    state%s_grid(j) = REAL(j, r8) / REAL(ns, r8)
  END DO
END IF
qord = 6
IF(PRESENT(quad_order))qord = quad_order
CALL mesh%quad_rule(qord, quad)
nfp_r = REAL(state%nfp, r8)
dphi_per = 2.0_r8 * pi / nfp_r
ALLOCATE(bins_loc(5, ns), bins_glob(5, ns))
bins_loc = 0.0_r8
!$omp parallel default(shared) private(i,m,b,curved,goptmp,vol,det,pt,gphi,Bval,Jval,Tval,s,dV_full,b2,bins_thr)
ALLOCATE(bins_thr(5, ns))
bins_thr = 0.0_r8
!$omp do schedule(guided)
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
    IF(ns_in == ns)THEN
      b = MIN(MAX(INT(FLOOR(s * REAL(ns, r8)), i4) + 1_i4, 1_i4), ns)
    ELSE IF(s <= state%s_lcfs)THEN
      b = MIN(MAX(INT(FLOOR((s / MAX(state%s_lcfs, 1.0d-12)) * REAL(ns_in, r8)), i4) + 1_i4, 1_i4), ns_in)
    ELSE
      b = ns_in + MIN(MAX(INT(FLOOR(((s - state%s_lcfs) / MAX(1.0_r8 - state%s_lcfs, 1.0d-12)) * REAL(ns_out, r8)), i4) &
        + 1_i4, 1_i4), ns_out)
    END IF
    dV_full = nfp_r * det
    b2 = SUM(Bval**2)
    bins_thr(1, b) = bins_thr(1, b) + dV_full
    bins_thr(2, b) = bins_thr(2, b) + DOT_PRODUCT(Bval, gphi) * det / dphi_per
    bins_thr(3, b) = bins_thr(3, b) + DOT_PRODUCT(Jval, gphi) * det / (2.0_r8 * pi * dphi_per)
    bins_thr(4, b) = bins_thr(4, b) + b2 * dV_full
    bins_thr(5, b) = bins_thr(5, b) + (DOT_PRODUCT(Jval, Bval) / mu0) * dV_full
  END DO
END DO
!$omp end do
!$omp critical(vol_bin_accum)
bins_loc = bins_loc + bins_thr
!$omp end critical(vol_bin_accum)
DEALLOCATE(bins_thr)
!$omp end parallel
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
state%V_lcfs = state%V(ns_in)
state%V_open = MAX(state%V_tot - state%V_lcfs, 0.0_r8)
state%Phi_t = state%Phi_tor(ns)
state%Phi_lcfs = state%Phi_tor(ns_in)
state%s_B_sign = SIGN(1.0_r8, state%Phi_t)
IF(ABS(state%Phi_t) < 1.0d-30)state%s_B_sign = 1.0_r8
state%I_tor_tot = (2.0_r8 * pi / mu0) * state%I_cur(ns)
state%E_mag = SUM(bins_glob(4, :)) / (2.0_r8 * mu0)
!--- Unsigned toroidal flux psi_t = |Phi_tor| / (2*pi), enforced monotone
DO j = 0, ns
  state%psi_t(j) = MAX(state%s_B_sign * state%Phi_tor(j) / (2.0_r8 * pi), 0.0_r8)
  IF(j > 0)state%psi_t(j) = MAX(state%psi_t(j), state%psi_t(j - 1))
END DO
dpsi = state%psi_t(ns_in)
IF(dpsi <= 1.0d-30)dpsi = state%psi_t(ns)
DO j = 0, ns
  state%s_psi(j) = MIN(MAX(state%psi_t(j) / MAX(dpsi, 1.0d-30), 0.0_r8), 1.0_r8)
END DO
state%s_psi(0) = 0.0_r8
state%s_psi(ns_in:ns) = 1.0_r8
!--- Smooth cumulative V(s) and psi_t(s) gently within core & SOL segments (preserving LCFS!)
ALLOCATE(V_sm(0:ns), psi_sm(0:ns), dV_ds(0:ns), dpsi_ds(0:ns))
V_sm = state%V
psi_sm = state%psi_t
CALL smooth_1d(ns_in, V_sm(0:ns_in), 3)
CALL smooth_1d(ns_in, psi_sm(0:ns_in), 3)
IF(ns_out >= 2_i4)THEN
  CALL smooth_1d(ns_out, V_sm(ns_in:ns), 2)
  CALL smooth_1d(ns_out, psi_sm(ns_in:ns), 2)
END IF
DO j = 1, ns
  V_sm(j)   = MAX(V_sm(j), V_sm(j - 1))
  psi_sm(j) = MAX(psi_sm(j), psi_sm(j - 1))
END DO
!--- V'(psi_t) and island-safe ds/dpsi_t using exact local grid spacing
DO j = 0, ns
  IF(j == 0)THEN
    dpsi   = psi_sm(1) - psi_sm(0)
    dV_loc = V_sm(1) - V_sm(0)
    ds_loc = state%s_grid(1) - state%s_grid(0)
  ELSE IF(j == ns)THEN
    dpsi   = psi_sm(ns) - psi_sm(ns - 1)
    dV_loc = V_sm(ns) - V_sm(ns - 1)
    ds_loc = state%s_grid(ns) - state%s_grid(ns - 1)
  ELSE IF(ns_in < ns .AND. j == ns_in)THEN
    ! One-sided interior derivative at LCFS (avoid mixing core & SOL step sizes)
    dpsi   = psi_sm(ns_in) - psi_sm(ns_in - 1)
    dV_loc = V_sm(ns_in) - V_sm(ns_in - 1)
    ds_loc = state%s_grid(ns_in) - state%s_grid(ns_in - 1)
  ELSE
    dpsi   = psi_sm(j + 1) - psi_sm(j - 1)
    dV_loc = V_sm(j + 1) - V_sm(j - 1)
    ds_loc = state%s_grid(j + 1) - state%s_grid(j - 1)
  END IF
  dV_ds(j)   = dV_loc / MAX(ds_loc, 1.0d-30)
  dpsi_ds(j) = dpsi / MAX(ds_loc, 1.0d-30)
  IF(dpsi > 1.0d-12 * state%psi_t(ns))THEN
    state%dV_dpsi(j) = dV_loc / dpsi
    state%ds_dpsi(j) = ds_loc / dpsi
  ELSE
    state%dV_dpsi(j) = state%V_tot / MAX(state%psi_t(ns), 1.0d-30)
    state%ds_dpsi(j) = 0.0_r8
  END IF
END DO
!--- Guard against spurious spike in ds_dpsi if a bin had very tiny dpsi; cap at 5 / psi_LCFS
DO j = 0, ns
  state%ds_dpsi(j) = MIN(state%ds_dpsi(j), 5.0_r8 / MAX(state%psi_t(ns_in), 1.0d-30))
END DO
CALL smooth_1d(ns_in, state%dV_dpsi(0:ns_in), 2)
CALL smooth_1d(ns_in, state%ds_dpsi(0:ns_in), 2)
IF(ns_out >= 2_i4)THEN
  CALL smooth_1d(ns_out, state%dV_dpsi(ns_in:ns), 2)
  CALL smooth_1d(ns_out, state%ds_dpsi(ns_in:ns), 2)
END IF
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
INTEGER(i4) :: i, j, m, k, nphi, ierr, cell, cell_loc, cell_old, owner, round, max_rounds, nclip, max_tr_steps
INTEGER(i4), ALLOCATABLE :: base_to_loc(:)
REAL(r8) :: goptmp(3,4), vol, pt(3), pt_old(3), pt_unmap(3), pt_cent(3), R, phi, Z, Tval(1)
REAL(r8) :: best_loc(4), best_glob(4), best_thr(4)
REAL(r8) :: dphi_per, phi_lo, phi_w, frac, pt_start(3), f(4), f_old(4), fmin, fmax, amap(3,4), inv_map(3,4), t_old, bm0
REAL(r8) :: send_buf(8), glob_buf(8), Bval(3)
REAL(r8) :: R_ax_prev, Z_ax_prev, R_pk, Z_pk, R_ax_in, Z_ax_in
REAL(r8) :: R0_ax, phi0_ax, Z0_ax, R_un, phi_un, Z_un, dphi_ax, phi_ax_acc, phi_ax_tgt
REAL(r8), ALLOCATABLE :: r_sum(:), z_sum(:), w_sum(:), r_glob(:), z_glob(:), w_glob(:)
LOGICAL :: active, wrapped, warm_ax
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
R_ax_prev = state%R_ax0
Z_ax_prev = state%Z_ax0
!--- Step A: Find quadrature point with maximum T near phi = 0 (within 0.08 rad),
!--- OpenMP-parallelized with fast cell-centroid angle pre-filtering.
CALL mesh%quad_rule(4, quad)
best_loc = (/ -1.0d30, 0.0_r8, 0.0_r8, 0.0_r8 /)
!$omp parallel default(shared) private(i,j,m,pt_cent,pt,R,phi,Z,goptmp,vol,Tval,best_thr)
best_thr = (/ -1.0d30, 0.0_r8, 0.0_r8, 0.0_r8 /)
!$omp do schedule(dynamic,16)
DO i = 1, mesh%nc
  pt_cent = 0.0_r8
  DO j = 1, mesh%cell_np
    pt_cent = pt_cent + mesh%r(:, mesh%lc(j, i))
  END DO
  pt_cent = pt_cent / REAL(MAX(mesh%cell_np, 1_i4), r8)
  CALL equil_cyl_coords(pt_cent, state%taxis, R, phi, Z)
  IF(ABS(phi) > 0.25_r8)CYCLE
  CALL mesh%jacobian(i, quad%pts(:,1), goptmp, vol)
  DO m = 1, quad%np
    pt = mesh%log2phys(i, quad%pts(:,m))
    CALL equil_cyl_coords(pt, state%taxis, R, phi, Z)
    IF(ABS(phi) > 0.08_r8)CYCLE
    CALL T_interp%interp(i, quad%pts(:,m), goptmp, Tval)
    IF(Tval(1) > best_thr(1))THEN
      best_thr(1) = Tval(1)
      best_thr(2) = R
      best_thr(3) = Z
      best_thr(4) = phi
    END IF
  END DO
END DO
!$omp end do
!$omp critical(ax_peak_reduce)
IF(best_thr(1) > best_loc(1))best_loc = best_thr
!$omp end critical(ax_peak_reduce)
!$omp end parallel
CALL quad%delete()
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(best_loc(1), best_glob(1), 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
IF(best_loc(1) >= best_glob(1) - 1.0d-14 * MAX(ABS(best_glob(1)), 1.0_r8))THEN
  best_loc(1) = 1.0_r8
ELSE
  best_loc = 0.0_r8
END IF
CALL MPI_ALLREDUCE(best_loc, best_glob, 4, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
R_pk = best_glob(2) / MAX(best_glob(1), 1.0_r8)
Z_pk = best_glob(3) / MAX(best_glob(1), 1.0_r8)
#else
R_pk = best_loc(2)
Z_pk = best_loc(3)
#endif
!--- Warm-start axis from previous outer iteration if close to peak T; else cold-start from peak T
warm_ax = .FALSE.
IF(R_ax_prev > 0.0_r8 .AND. state%R_out0 > R_ax_prev)THEN
  IF(SQRT((R_ax_prev - R_pk)**2 + (Z_ax_prev - Z_pk)**2) < 0.15_r8 * (state%R_out0 - R_ax_prev))THEN
    warm_ax = .TRUE.
  END IF
END IF
IF(warm_ax)THEN
  state%R_ax0 = R_ax_prev
  state%Z_ax0 = Z_ax_prev
ELSE
  state%R_ax0 = R_pk
  state%Z_ax0 = Z_pk
END IF
!--- Step B: Short angle-terminated 5-period field-line trace (1 pass on warm start if shift < 5mm,
!--- 2 passes on cold start or shift >= 5mm) to center (R_ax0,Z_ax0) and build 3D axis curve
phi_ax_tgt = 5.0_r8 * dphi_per
ALLOCATE(r_sum(nphi), z_sum(nphi), w_sum(nphi), r_glob(nphi), z_glob(nphi), w_glob(nphi))
DO m = 1, 2
  R_ax_in = state%R_ax0
  Z_ax_in = state%Z_ax0
  r_sum = 0.0_r8; z_sum = 0.0_r8; w_sum = 0.0_r8
  pt_start = equil_mesh_pt(state%R_ax0, 0.0_r8, state%Z_ax0, state%taxis)
  tr%ml_mesh => ml_mesh
  tr%B => B_interp
  tr%neq = 3
  tr%tol = 1.0d-6
  tr%maxsteps = 4000
  tr%maxtrans = 500
  CALL tr%setup(pt_start, init=.TRUE.)
  active = .TRUE.
  nclip = 0
  phi_ax_acc = 0.0_r8
  max_rounds = 120
  max_tr_steps = 4000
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
      cell = 0
      CALL mesh_findcell2(base_mesh, cell, tr%y(1:3), 24, f)
      fmin = MINVAL(f); fmax = MAXVAL(f)
    END IF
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
        DO WHILE(tr%nsteps < max_tr_steps .AND. ABS(phi_ax_acc) < phi_ax_tgt)
          pt_old = tr%y(1:3)
          t_old = tr%t
          cell_old = tr%cell
          f_old = tr%f
          CALL equil_cyl_coords(pt_old, state%taxis, R0_ax, phi0_ax, Z0_ax)
          CALL tr%step()
          IF(tr%mapped)THEN
            inv_map = periodic_map_inverse(tr%pmap)
            pt_unmap = MATMUL(inv_map(:, 1:3), tr%y(1:3)) + inv_map(:, 4)
          ELSE
            pt_unmap = tr%y(1:3)
          END IF
          CALL equil_cyl_coords(pt_unmap, state%taxis, R_un, phi_un, Z_un)
          dphi_ax = ATAN2(SIN(phi_un - phi0_ax), COS(phi_un - phi0_ax))
          phi_ax_acc = phi_ax_acc + dphi_ax
          IF(tr%cell /= 0 .AND. tr%estatus == 0)THEN
            CALL equil_cyl_coords(tr%y(1:3), state%taxis, R, phi, Z)
            phi_w = MODULO(phi - phi_lo, dphi_per)
            k = MIN(MAX(INT(FLOOR(phi_w / dphi_per * REAL(nphi, r8)), i4) + 1_i4, 1_i4), nphi)
            r_sum(k) = r_sum(k) + R
            z_sum(k) = z_sum(k) + Z
            w_sum(k) = w_sum(k) + 1.0_r8
          END IF
          IF(tr%cell == 0 .OR. tr%estatus /= 0)THEN
            IF(tr%estatus == -6 .AND. nclip < 200 .AND. cell_old > 0)THEN
              CALL mesh%jacobian(cell_old, f_old, goptmp, vol)
              CALL B_interp%interp(cell_old, f_old, goptmp, Bval)
              bm0 = MAX(SQRT(SUM(Bval**2)), 1.0d-12)
              IF(bm0 > 1.0d-12)THEN
                nclip = nclip + 1
                tr%y(1:3) = pt_old + (5.0d-4 / bm0) * Bval
                tr%t = t_old + (5.0d-4 / bm0)
                tr%h = 0.0_r8
                tr%estatus = 0
              END IF
            END IF
            EXIT
          END IF
        END DO
      END IF
      send_buf(1:3) = tr%y(1:3)
      send_buf(4) = tr%t
      send_buf(5) = tr%h
      send_buf(6) = REAL(tr%nsteps, r8)
      send_buf(7) = REAL(nclip, r8)
      send_buf(8) = phi_ax_acc
      IF(tr%estatus /= 0 .OR. tr%nsteps >= max_tr_steps .OR. ABS(phi_ax_acc) >= phi_ax_tgt .OR. .NOT.active)THEN
        send_buf(6) = -1.0_r8
      END IF
    END IF
#ifdef HAVE_MPI
    CALL MPI_ALLREDUCE(send_buf, glob_buf, 8, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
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
      nclip = NINT(glob_buf(7), i4)
      phi_ax_acc = glob_buf(8)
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
  ! Fill any sparse empty angle bins by periodic linear interpolation from populated neighbors
  IF(ANY(w_glob <= 0.5_r8) .AND. ANY(w_glob > 0.5_r8))THEN
    DO k = 1, nphi
      IF(w_glob(k) > 0.5_r8)CYCLE
      DO i = 1, nphi / 2
        IF(w_glob(MODULO(k - 1 - i, nphi) + 1) > 0.5_r8 .AND. w_glob(MODULO(k - 1 + i, nphi) + 1) > 0.5_r8)THEN
          state%r_ax_phi(k) = 0.5_r8 * (state%r_ax_phi(MODULO(k - 1 - i, nphi) + 1) &
                                      + state%r_ax_phi(MODULO(k - 1 + i, nphi) + 1))
          state%z_ax_phi(k) = 0.5_r8 * (state%z_ax_phi(MODULO(k - 1 - i, nphi) + 1) &
                                      + state%z_ax_phi(MODULO(k - 1 + i, nphi) + 1))
          EXIT
        END IF
      END DO
    END DO
  END IF
  k = nphi / 2
  IF(w_glob(k) > 0.5_r8 .AND. w_glob(k + 1) > 0.5_r8)THEN
    state%R_ax0 = 0.5_r8 * (state%r_ax_phi(k) + state%r_ax_phi(k + 1))
    state%Z_ax0 = 0.5_r8 * (state%z_ax_phi(k) + state%z_ax_phi(k + 1))
  END IF
  IF(m == 1 .AND. warm_ax)THEN
    IF(SQRT((state%R_ax0 - R_ax_in)**2 + (state%Z_ax0 - Z_ax_in)**2) < 5.0d-3)EXIT
  END IF
END DO
!--- Find outboard boundary R_out0 along (R, phi=0, Z_ax0) on finest curved mesh (MPI-invariant)
R = state%R_ax0
frac = MAX(0.01_r8, 0.005_r8 * ABS(state%R_ax0))
DO i = 1, 400
  pt = equil_mesh_pt(R + frac, 0.0_r8, state%Z_ax0, state%taxis)
  IF(.NOT.equil_pt_in_mesh(mesh, pt))EXIT
  R = R + frac
END DO
!--- Bisect the last interval to < 1e-4 * R_ax0
DO i = 1, 10
  frac = 0.5_r8 * frac
  pt = equil_mesh_pt(R + frac, 0.0_r8, state%Z_ax0, state%taxis)
  IF(equil_pt_in_mesh(mesh, pt))R = R + frac
END DO
state%R_out0 = R
DEALLOCATE(r_sum, z_sum, w_sum, r_glob, z_glob, w_glob)
IF(ALLOCATED(base_to_loc))DEALLOCATE(base_to_loc)
DEBUG_STACK_POP
END SUBROUTINE equil_find_mag_axis
!------------------------------------------------------------------------------
!> MPI-invariant check whether physical point pt lies inside the finest (curved) mesh
!------------------------------------------------------------------------------
LOGICAL FUNCTION equil_pt_in_mesh(mesh, pt) RESULT(in_mesh)
CLASS(oft_mesh), INTENT(inout) :: mesh !< Finest volume mesh (local partition in MPI)
REAL(r8), INTENT(in) :: pt(3) !< Physical coordinates
INTEGER(i4) :: cell, ierr
REAL(r8) :: f(4)
LOGICAL :: loc_in
cell = 0
CALL mesh_findcell(mesh, cell, pt, f)
loc_in = (cell /= 0) .AND. (MAXVAL(f) <= 1.0_r8 + 1.0d-4) .AND. (MINVAL(f) >= -1.0d-4)
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(loc_in, in_mesh, 1, MPI_LOGICAL, MPI_LOR, oft_env%COMM, ierr)
#else
in_mesh = loc_in
#endif
END FUNCTION equil_pt_in_mesh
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
    nfp_trace, poinc_file, trace_tol, extract_boozer, booz_mmax, booz_nmax, booz_stel_sym, &
    phi_launch, p_interp, poinc_p_file, booz_hanning, poinc_T_file, r_launch_custom, &
    poinc_npts_out, poinc_r_out, poinc_z_out, poinc_p_out, poinc_T_out, poinc_line_out, poinc_plane_out)
TYPE(multigrid_mesh), TARGET, INTENT(inout) :: ml_mesh
CLASS(fem_interp), TARGET, INTENT(inout) :: B_interp
CLASS(fem_interp), INTENT(inout) :: T_interp
REAL(r8), INTENT(in) :: T_max, T_wall
TYPE(equil_bs_state), INTENT(inout) :: state
INTEGER(i4), OPTIONAL, INTENT(in) :: nfp_trace
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: poinc_file
REAL(r8), OPTIONAL, INTENT(in) :: trace_tol
LOGICAL, OPTIONAL, INTENT(in) :: extract_boozer
INTEGER(i4), OPTIONAL, INTENT(in) :: booz_mmax, booz_nmax
LOGICAL, OPTIONAL, INTENT(in) :: booz_stel_sym
REAL(r8), OPTIONAL, INTENT(in) :: phi_launch !< Launch toroidal plane [rad] (0 or pi/nfp for stelsym)
CLASS(fem_interp), OPTIONAL, INTENT(inout) :: p_interp !< Optional FE pressure interpolator for Poincare pressure sampling
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: poinc_p_file !< Optional 5-column (line,plane,R,Z,p) Poincare output file
LOGICAL, OPTIONAL, INTENT(in) :: booz_hanning !< Use Hanning-windowed O(1/L^3) c0/iota regression (default .TRUE.)
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: poinc_T_file !< Optional 5-column (line,plane,R,Z,T) Poincare marker-T output file
REAL(r8), OPTIONAL, INTENT(in) :: r_launch_custom(:) !< Optional explicit launch radii R at launch plane (Z=0 if stelsym)
INTEGER(i4), OPTIONAL, INTENT(out) :: poinc_npts_out !< Optional total in-memory Poincare puncture count returned
REAL(r8), OPTIONAL, INTENT(out) :: poinc_r_out(:) !< Optional in-memory Poincare R [m]
REAL(r8), OPTIONAL, INTENT(out) :: poinc_z_out(:) !< Optional in-memory Poincare Z [m]
REAL(r8), OPTIONAL, INTENT(out) :: poinc_p_out(:) !< Optional in-memory Poincare p [Pa]
REAL(r8), OPTIONAL, INTENT(out) :: poinc_T_out(:) !< Optional in-memory Poincare marker T
INTEGER(i4), OPTIONAL, INTENT(out) :: poinc_line_out(:) !< Optional in-memory Poincare field-line index (1..ntr)
INTEGER(i4), OPTIONAL, INTENT(out) :: poinc_plane_out(:) !< Optional in-memory Poincare plane index (1..3)
INTEGER(i4) :: ntr, nfpt, i, j, k, q, round, max_rounds, ierr, cell, cell_loc, owner, n_active
INTEGER(i4) :: max_samp, io_unit, ip, mmax_b, nmax_b, nmodes, p, m_idx, n_idx, info, ns_loc
INTEGER(i4) :: npoinc_tot, npoinc_cap, npoinc_copy
INTEGER(i4), ALLOCATABLE :: nsamp(:), ncross(:), status_tr(:), base_to_loc(:), last_bcell(:)
INTEGER(i4), ALLOCATABLE :: p_rcnt(:), p_disp(:), p_int_all(:)
REAL(r8), ALLOCATABLE :: p_real_all(:)
REAL(r8) :: tol_use, dphi_per, dphi_target, r_lo, r_hi, z_launch, pt(3), pt_old(3), pt_unmap(3)
REAL(r8) :: phi_l, phi_use, phi_b0, r_ax_l, z_ax_l, r_out_l, r_scan, dr_step
REAL(r8) :: f(4), fmin, fmax, amap(3,4), inv_map(3,4), t_old, ds_step
REAL(r8) :: R0, phi0, Z0, R1, phi1, Z1, R_un, phi_un, Z_un, rax0, zax0, rax1, zax1
REAL(r8) :: th0, th1, dphi, dth, B0(3), B1(3), bm0, bm1, bmid, T0(1), T1(1), P0(1), P1(1), P_c, T_c, smid
REAL(r8) :: gop_tmp(3,4), vol_tmp, frac, R_c, Z_c, u_q, lam_q, int_ft, sqrt_avg
REAL(r8) :: zraw_old, dzraw, z_max, u_h, w_h, wk, sw, zbar, phibar, thbar, varz, c0, cth, iota_reg
REAL(r8) :: zB, thB, phiB, c1, s1, c2, s2, val_p, tr_diag, err2, dzB_tot, w_p, w_q, reg_p
REAL(r8), ALLOCATABLE :: acc_loc(:,:), acc_glob(:,:)
REAL(r8), ALLOCATABLE :: bmin_loc(:), bmax_loc(:), bmin_glob(:), bmax_glob(:)
REAL(r8), ALLOCATABLE :: st_send(:,:), st_glob(:,:)
REAL(r8), ALLOCATABLE :: phi_tot(:), th_tot(:), zraw_tot(:), reg_loc(:,:), reg_glob(:,:)
REAL(r8), ALLOCATABLE :: B_samp(:,:), ds_samp(:,:), zraw_samp(:,:), phi_samp(:,:), th_samp(:,:)
REAL(r8), ALLOCATABLE :: ft_loc(:,:), ft_glob(:,:), ds_ft_loc(:), ds_ft_glob(:)
REAL(r8), ALLOCATABLE :: cm(:), sm(:), cn(:), sn(:), Phi_mat(:,:), y_vec(:)
REAL(r8), ALLOCATABLE :: A_loc(:,:,:), A_glob(:,:,:), b_loc(:,:), b_glob(:,:), bb_loc(:), bb_glob(:)
REAL(r8), ALLOCATABLE :: A_reg(:,:), coef_b(:), c0_line(:), iota_line(:)
!--- Poincare puncture buffer (3 planes: phi = 0, pi/(2*nfp), pi/nfp)
INTEGER(i4), PARAMETER :: max_poinc = 2000000
INTEGER(i4) :: npoinc_loc, nstep_since_T
INTEGER(i4), ALLOCATABLE :: poinc_line(:), poinc_plane(:)
REAL(r8), ALLOCATABLE :: poinc_RZ(:,:), poinc_P(:), poinc_T(:)
REAL(r8) :: phi_planes(3), phi_p, s0, s1_p, dphi_since_T
LOGICAL :: wrapped, write_poinc, write_poinc_p, write_poinc_T, crossed, do_booz, do_stelsym, do_hanning
LOGICAL :: want_poinc_mem, need_poinc, need_poinc_p, need_poinc_T
LOGICAL :: subsample_T, eval_T_now
CLASS(oft_mesh), POINTER :: mesh, base_mesh
TYPE(oft_tracer_rk), ALLOCATABLE, TARGET :: tracers(:)
EXTERNAL :: DSYRK, DGEMV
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
write_poinc_p = PRESENT(p_interp) .AND. PRESENT(poinc_p_file)
IF(write_poinc_p)THEN
  IF(LEN_TRIM(poinc_p_file) == 0)write_poinc_p = .FALSE.
END IF
write_poinc_T = PRESENT(poinc_T_file)
IF(write_poinc_T)THEN
  IF(LEN_TRIM(poinc_T_file) == 0)write_poinc_T = .FALSE.
END IF
want_poinc_mem = PRESENT(poinc_npts_out) .AND. PRESENT(poinc_r_out) .AND. PRESENT(poinc_z_out)
need_poinc = write_poinc .OR. write_poinc_p .OR. write_poinc_T .OR. want_poinc_mem
need_poinc_p = write_poinc_p .OR. (want_poinc_mem .AND. PRESENT(p_interp) .AND. PRESENT(poinc_p_out))
need_poinc_T = write_poinc_T .OR. (want_poinc_mem .AND. PRESENT(poinc_T_out))
IF(PRESENT(poinc_npts_out))poinc_npts_out = 0_i4
do_booz = .FALSE.
IF(PRESENT(extract_boozer))do_booz = extract_boozer
do_hanning = .TRUE.
IF(PRESENT(booz_hanning))do_hanning = booz_hanning
mmax_b = state%booz_mmax
IF(PRESENT(booz_mmax))mmax_b = booz_mmax
nmax_b = state%booz_nmax
IF(PRESENT(booz_nmax))nmax_b = booz_nmax
do_stelsym = .TRUE.
IF(PRESENT(booz_stel_sym))do_stelsym = booz_stel_sym
!--- First find magnetic axis curve and outboard wall radius at phi = 0
CALL equil_find_mag_axis(ml_mesh, B_interp, T_interp, T_max, T_wall, state)
dphi_per = 2.0_r8 * pi / REAL(state%nfp, r8)
dphi_target = REAL(nfpt, r8) * dphi_per
phi_planes = (/ 0.0_r8, 0.25_r8 * dphi_per, 0.5_r8 * dphi_per - 1.0d-6 /)
!--- Determine launch toroidal plane (default phi=0; optional half-period symmetry plane pi/nfp)
phi_l = 0.0_r8
IF(PRESENT(phi_launch))phi_l = phi_launch
phi_b0 = phi_l
phi_use = phi_l
IF(ABS(phi_l) > 0.5_r8 * dphi_per - 1.0d-4)THEN
  phi_use = SIGN(0.5_r8 * dphi_per - 1.0d-4, phi_l)
END IF
IF(ABS(phi_l) < 1.0d-10)THEN
  r_ax_l = state%R_ax0
  z_ax_l = state%Z_ax0
  r_out_l = state%R_out0
ELSE
  CALL eval_mag_axis(state, phi_use, r_ax_l, z_ax_l)
  IF(do_stelsym .AND. ABS(z_ax_l) < 0.02_r8 * MAX(state%R_out0 - state%R_ax0, 0.1_r8))z_ax_l = 0.0_r8
  r_scan = r_ax_l
  dr_step = MAX(0.01_r8, 0.005_r8 * MAX(r_ax_l, 0.5_r8))
  DO i = 1, 500
    pt = equil_mesh_pt(r_scan + dr_step, phi_use, z_ax_l, state%taxis)
    IF(.NOT.equil_pt_in_mesh(mesh, pt))EXIT
    r_scan = r_scan + dr_step
  END DO
  DO i = 1, 10
    dr_step = 0.5_r8 * dr_step
    pt = equil_mesh_pt(r_scan + dr_step, phi_use, z_ax_l, state%taxis)
    IF(equil_pt_in_mesh(mesh, pt))r_scan = r_scan + dr_step
  END DO
  r_out_l = r_scan
END IF
!--- Launch radii from near axis to near outboard wall (slightly clustered near edge)
r_lo = r_ax_l + 0.06_r8 * (r_out_l - r_ax_l)
r_hi = r_ax_l + 0.96_r8 * (r_out_l - r_ax_l)
z_launch = z_ax_l
IF(do_stelsym .AND. ABS(z_ax_l) < 0.02_r8 * MAX(r_out_l - r_ax_l, 0.1_r8))THEN
  z_launch = 0.0_r8
END IF
ALLOCATE(tracers(ntr), status_tr(ntr), nsamp(ntr), ncross(ntr), last_bcell(ntr))
ALLOCATE(acc_loc(5, ntr), acc_glob(5, ntr))
ALLOCATE(bmin_loc(ntr), bmax_loc(ntr), bmin_glob(ntr), bmax_glob(ntr))
ALLOCATE(st_send(10, ntr), st_glob(10, ntr))
ALLOCATE(phi_tot(ntr), th_tot(ntr), zraw_tot(ntr))
max_samp = MIN(600000_i4, MAX(25000_i4, (nfpt * 700_i4) / MAX(oft_env%nprocs, 1_i4) + 5000_i4))
ALLOCATE(B_samp(max_samp, ntr), ds_samp(max_samp, ntr), zraw_samp(max_samp, ntr), &
  phi_samp(max_samp, ntr), th_samp(max_samp, ntr))
ALLOCATE(ds_ft_loc(ntr), ds_ft_glob(ntr))
ds_ft_loc = 0.0_r8
last_bcell = 0
IF(need_poinc)THEN
  ALLOCATE(poinc_line(max_poinc), poinc_plane(max_poinc), poinc_RZ(2, max_poinc))
  IF(need_poinc_p)ALLOCATE(poinc_P(max_poinc))
  IF(need_poinc_T)ALLOCATE(poinc_T(max_poinc))
  npoinc_loc = 0
END IF
acc_loc = 0.0_r8
bmin_loc = 1.0d30
bmax_loc = 0.0_r8
nsamp = 0
ncross = 0
phi_tot = 0.0_r8
th_tot = 0.0_r8
zraw_tot = 0.0_r8
status_tr = 1   ! 1=active, 0=done(target reached), -1=exited/failed
DO i = 1, ntr
  IF(PRESENT(r_launch_custom))THEN
    state%tr_rstart(i) = r_launch_custom(MIN(i, SIZE(r_launch_custom)))
  ELSE
    frac = REAL(i - 1, r8) / REAL(MAX(ntr - 1, 1), r8)
    ! Mildly denser spacing near axis and edge using blended linear + cosine
    state%tr_rstart(i) = r_lo + (r_hi - r_lo) * (0.7_r8 * frac + 0.3_r8 * 0.5_r8 * (1.0_r8 - COS(pi * frac)))
  END IF
  pt = equil_mesh_pt(state%tr_rstart(i), phi_use, z_launch, state%taxis)
  tracers(i)%ml_mesh => ml_mesh
  tracers(i)%B => B_interp
  tracers(i)%neq = 3
  tracers(i)%tol = tol_use
  tracers(i)%maxsteps = MAX(100000, nfpt * 1500)
  tracers(i)%maxtrans = 5000
  CALL tracers(i)%setup(pt, init=.TRUE.)
END DO
!--- Synchronous round-based parallel tracing across all MPI ranks
subsample_T = (.NOT. need_poinc_T) .AND. (.NOT. need_poinc_p)
max_rounds = MAX(2000, nfpt * 40)
DO round = 1, max_rounds
  n_active = COUNT(status_tr == 1)
  IF(n_active == 0)EXIT
  st_send = 0.0_r8
  !$omp parallel do default(shared) private(i,pt,pt_old,pt_unmap,wrapped,amap,inv_map, &
  !$omp cell,cell_loc,owner,f,fmin,fmax,gop_tmp,vol_tmp,B0,B1,T0,T1,P0,P1,P_c,T_c,bm0,bm1,bmid,smid, &
  !$omp t_old,ds_step,R0,phi0,Z0,R1,phi1,Z1,R_un,phi_un,Z_un,rax0,zax0,rax1,zax1, &
  !$omp th0,th1,dphi,dth,zraw_old,dzraw,ip,phi_p,s0,s1_p,crossed,frac,R_c,Z_c, &
  !$omp dphi_since_T,nstep_since_T,eval_T_now) schedule(dynamic,1)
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
    P0 = 0.0_r8
    IF(need_poinc_p)CALL p_interp%interp(tracers(i)%cell, tracers(i)%f, gop_tmp, P0)
    IF(round == 1)THEN
      state%tr_s0(i) = MIN(MAX(1.0_r8 - (T0(1) - T_wall) / MAX(T_max - T_wall, 1.0d-30), 0.0_r8), 1.0_r8)
    END IF
    bm0 = MAX(SQRT(SUM(B0**2)), 1.0d-12)
    dphi_since_T = 0.0_r8
    nstep_since_T = 0_i4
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
      dphi_since_T = dphi_since_T + ABS(dphi)
      nstep_since_T = nstep_since_T + 1_i4
      eval_T_now = (.NOT. subsample_T) .OR. (dphi_since_T >= 0.05_r8 * dphi_per) .OR. &
                   (nstep_since_T >= 8_i4) .OR. (ABS(phi_tot(i)) >= dphi_target)
      !--- Evaluate B (every step) and T (subsampled on in-loop topology traces)
      IF(tracers(i)%cell /= 0 .AND. tracers(i)%estatus == 0)THEN
        CALL mesh%jacobian(tracers(i)%cell, tracers(i)%f, gop_tmp, vol_tmp)
        CALL B_interp%interp(tracers(i)%cell, tracers(i)%f, gop_tmp, B1)
        IF(eval_T_now)THEN
          CALL T_interp%interp(tracers(i)%cell, tracers(i)%f, gop_tmp, T1)
          dphi_since_T = 0.0_r8
          nstep_since_T = 0_i4
        ELSE
          T1 = T0
        END IF
        IF(need_poinc_p)THEN
          CALL p_interp%interp(tracers(i)%cell, tracers(i)%f, gop_tmp, P1)
        ELSE
          P1 = P0
        END IF
        bm1 = MAX(SQRT(SUM(B1**2)), 1.0d-12)
      ELSE
        bm1 = bm0
        T1  = T0
        P1  = P0
      END IF
      IF(ds_step > 0.0_r8)THEN
        bmid = 0.5_r8 * (bm0 + bm1)
        smid = 1.0_r8 - (0.5_r8 * (T0(1) + T1(1)) - T_wall) / MAX(T_max - T_wall, 1.0d-30)
        smid = MIN(MAX(smid, 0.0_r8), 1.0_r8)
        zraw_old = zraw_tot(i)
        dzraw = (bmid**2) * ds_step
        zraw_tot(i) = zraw_old + dzraw
        acc_loc(1, i) = acc_loc(1, i) + ds_step
        acc_loc(2, i) = acc_loc(2, i) + dzraw
        acc_loc(3, i) = acc_loc(3, i) + (1.0_r8 / bmid) * ds_step
        acc_loc(4, i) = acc_loc(4, i) + smid * ds_step
        acc_loc(5, i) = acc_loc(5, i) + (smid**2) * ds_step
        bmin_loc(i) = MIN(bmin_loc(i), bm0, bm1)
        bmax_loc(i) = MAX(bmax_loc(i), bm0, bm1)
        IF(nsamp(i) < max_samp)THEN
          nsamp(i) = nsamp(i) + 1
          B_samp(nsamp(i), i)    = bmid
          ds_samp(nsamp(i), i)   = ds_step
          zraw_samp(nsamp(i), i) = zraw_old + 0.5_r8 * dzraw
          phi_samp(nsamp(i), i)  = phi_tot(i) - 0.5_r8 * dphi
          th_samp(nsamp(i), i)   = th_tot(i)  - 0.5_r8 * dth
          ds_ft_loc(i) = ds_ft_loc(i) + ds_step
        END IF
      END IF
      !--- Detect Poincare crossings (in unmapped segment [phi0, phi0 + dphi])
      IF(need_poinc .AND. ABS(dphi) > 1.0d-12)THEN
        DO ip = 1, 3
          phi_p = phi_planes(ip)
          s0 = phi0 - phi_p
          s1_p = (phi0 + dphi) - phi_p
          ! Check standard crossing of plane within current period
          crossed = ((s0 <= 0.0_r8 .AND. s1_p > 0.0_r8) .OR. (s0 >= 0.0_r8 .AND. s1_p < 0.0_r8))
          IF(crossed .AND. ABS(s1_p - s0) < 0.5_r8 * dphi_per)THEN
            frac = -s0 / (s1_p - s0)
            IF(frac >= 0.0_r8 .AND. frac <= 1.0_r8)THEN
              R_c = (1.0_r8 - frac) * R0 + frac * R_un
              Z_c = (1.0_r8 - frac) * Z0 + frac * Z_un
              P_c = (1.0_r8 - frac) * P0(1) + frac * P1(1)
              T_c = (1.0_r8 - frac) * T0(1) + frac * T1(1)
              !$omp critical(poinc_append)
              IF(npoinc_loc < max_poinc)THEN
                npoinc_loc = npoinc_loc + 1
                poinc_line(npoinc_loc)  = i
                poinc_plane(npoinc_loc) = ip
                poinc_RZ(1, npoinc_loc) = R_c
                poinc_RZ(2, npoinc_loc) = Z_c
                IF(need_poinc_p)poinc_P(npoinc_loc) = P_c
                IF(need_poinc_T)poinc_T(npoinc_loc) = T_c
              END IF
              !$omp end critical(poinc_append)
            END IF
          END IF
        END DO
      END IF
      bm0 = bm1
      T0  = T1
      P0  = P1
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
    st_send(10, i)  = zraw_tot(i)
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
  CALL MPI_ALLREDUCE(st_send, st_glob, 10 * ntr, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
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
      zraw_tot(i)       = st_glob(10, i)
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
!$omp parallel do default(shared) private(i,q,u_q,lam_q,k) schedule(dynamic,1)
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
!--- Hanning-windowed linear regression of phi(zraw) and theta(zraw) for O(1/L^3) c0 and iota
ALLOCATE(reg_loc(7, ntr), reg_glob(7, ntr), c0_line(ntr), iota_line(ntr))
reg_loc = 0.0_r8
!$omp parallel do default(shared) private(i,z_max,k,u_h,w_h) schedule(dynamic,1)
DO i = 1, ntr
  z_max = MAX(acc_glob(2, i), zraw_tot(i))
  IF(z_max <= 1.0d-12 .OR. nsamp(i) == 0)CYCLE
  DO k = 1, nsamp(i)
    u_h = MIN(MAX(zraw_samp(k, i) / z_max, 0.0_r8), 1.0_r8)
    w_h = (SIN(pi * u_h)**2) * (B_samp(k, i)**2) * ds_samp(k, i)
    reg_loc(1, i) = reg_loc(1, i) + w_h
    reg_loc(2, i) = reg_loc(2, i) + w_h * zraw_samp(k, i)
    reg_loc(3, i) = reg_loc(3, i) + w_h * (zraw_samp(k, i)**2)
    reg_loc(4, i) = reg_loc(4, i) + w_h * phi_samp(k, i)
    reg_loc(5, i) = reg_loc(5, i) + w_h * zraw_samp(k, i) * phi_samp(k, i)
    reg_loc(6, i) = reg_loc(6, i) + w_h * th_samp(k, i)
    reg_loc(7, i) = reg_loc(7, i) + w_h * zraw_samp(k, i) * th_samp(k, i)
  END DO
END DO
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(reg_loc, reg_glob, 7 * ntr, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
reg_glob = reg_loc
#endif
c0_line = 0.0_r8
iota_line = 0.0_r8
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
    c0 = phi_tot(i) / MAX(acc_glob(2, i), 1.0d-30)
    IF(do_hanning .AND. reg_glob(1, i) > 1.0d-12)THEN
      zbar   = reg_glob(2, i) / reg_glob(1, i)
      phibar = reg_glob(4, i) / reg_glob(1, i)
      thbar  = reg_glob(6, i) / reg_glob(1, i)
      varz   = reg_glob(3, i) - reg_glob(1, i) * (zbar**2)
      IF(varz > 1.0d-20)THEN
        c0  = (reg_glob(5, i) - reg_glob(1, i) * zbar * phibar) / varz
        cth = (reg_glob(7, i) - reg_glob(1, i) * zbar * thbar) / varz
        IF(ABS(c0) > 1.0d-20)THEN
          iota_reg = cth / c0
          IF(ABS(iota_reg - state%tr_iota(i)) < 0.05_r8 * MAX(ABS(state%tr_iota(i)), 0.2_r8))THEN
            state%tr_iota(i) = iota_reg
          END IF
        END IF
      END IF
    END IF
    c0_line(i) = c0
    iota_line(i) = state%tr_iota(i)
    IF(ABS(c0) > 1.0d-20)THEN
      state%tr_GplusI(i) = 1.0_r8 / ABS(c0)
    ELSE
      state%tr_GplusI(i) = 0.0_r8
    END IF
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
    ! Flag closed non-stochastic surface: never exited domain, completed >=80% target transit, low s_std
    state%tr_good(i) = (status_tr(i) == 0) &
                       .AND. (ABS(phi_tot(i)) >= 0.80_r8 * dphi_target) &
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
    state%tr_GplusI(i) = 0.0_r8
    state%tr_good(i) = .FALSE.
  END IF
END DO
!--- Optional exact field-line Boozer spectrum least-squares extraction
IF(do_booz)THEN
  state%booz_mmax = mmax_b
  state%booz_nmax = nmax_b
  nmodes = (nmax_b + 1) + mmax_b * (2 * nmax_b + 1)
  IF(ALLOCATED(state%booz_m))DEALLOCATE(state%booz_m)
  IF(ALLOCATED(state%booz_n))DEALLOCATE(state%booz_n)
  IF(ALLOCATED(state%tr_Bmn))DEALLOCATE(state%tr_Bmn)
  ALLOCATE(state%booz_m(nmodes), state%booz_n(nmodes), state%tr_Bmn(nmodes, ntr))
  state%booz_nmodes = nmodes
  state%tr_Bmn = 0.0_r8
  state%tr_booz_res = 1.0_r8
  p = 0
  DO n_idx = 0, nmax_b
    p = p + 1
    state%booz_m(p) = 0
    state%booz_n(p) = n_idx
  END DO
  DO m_idx = 1, mmax_b
    DO n_idx = -nmax_b, nmax_b
      p = p + 1
      state%booz_m(p) = m_idx
      state%booz_n(p) = n_idx
    END DO
  END DO
  ALLOCATE(A_loc(nmodes, nmodes, ntr), A_glob(nmodes, nmodes, ntr))
  ALLOCATE(b_loc(nmodes, ntr), b_glob(nmodes, ntr), bb_loc(ntr), bb_glob(ntr))
  A_loc = 0.0_r8; b_loc = 0.0_r8; bb_loc = 0.0_r8
  !$omp parallel default(shared) private(i,ns_loc,k,wk,sw,zB,thB,phiB,c1,s1,c2,s2, &
  !$omp m_idx,n_idx,p,val_p,cm,sm,cn,sn,Phi_mat,y_vec)
  ALLOCATE(cm(0:mmax_b), sm(0:mmax_b), cn(0:nmax_b), sn(0:nmax_b))
  !$omp do schedule(dynamic,1)
  DO i = 1, ntr
    ns_loc = nsamp(i)
    IF(.NOT.state%tr_good(i) .OR. ns_loc == 0 .OR. ABS(c0_line(i)) <= 1.0d-20)CYCLE
    ALLOCATE(Phi_mat(nmodes, ns_loc), y_vec(ns_loc))
    DO k = 1, ns_loc
      wk = (B_samp(k, i)**2) * ds_samp(k, i)
      sw = SQRT(MAX(wk, 0.0_r8))
      zB = c0_line(i) * zraw_samp(k, i)
      thB = iota_line(i) * zB
      phiB = REAL(state%nfp, r8) * (zB + phi_b0)
      cm(0) = 1.0_r8; sm(0) = 0.0_r8
      c1 = COS(thB); s1 = SIN(thB)
      DO m_idx = 1, mmax_b
        cm(m_idx) = cm(m_idx - 1) * c1 - sm(m_idx - 1) * s1
        sm(m_idx) = sm(m_idx - 1) * c1 + cm(m_idx - 1) * s1
      END DO
      cn(0) = 1.0_r8; sn(0) = 0.0_r8
      c2 = COS(phiB); s2 = SIN(phiB)
      DO n_idx = 1, nmax_b
        cn(n_idx) = cn(n_idx - 1) * c2 - sn(n_idx - 1) * s2
        sn(n_idx) = sn(n_idx - 1) * c2 + cn(n_idx - 1) * s2
      END DO
      DO p = 1, nmodes
        m_idx = state%booz_m(p)
        n_idx = state%booz_n(p)
        IF(n_idx >= 0)THEN
          val_p = cm(m_idx) * cn(n_idx) + sm(m_idx) * sn(n_idx)
        ELSE
          val_p = cm(m_idx) * cn(-n_idx) - sm(m_idx) * sn(-n_idx)
        END IF
        Phi_mat(p, k) = sw * val_p
      END DO
      y_vec(k) = sw * B_samp(k, i)
    END DO
    CALL DSYRK('U', 'N', nmodes, ns_loc, 1.0_r8, Phi_mat, nmodes, 0.0_r8, A_loc(:,:,i), nmodes)
    CALL DGEMV('N', nmodes, ns_loc, 1.0_r8, Phi_mat, nmodes, y_vec, 1, 0.0_r8, b_loc(:,i), 1)
    bb_loc(i) = DOT_PRODUCT(y_vec, y_vec)
    DEALLOCATE(Phi_mat, y_vec)
  END DO
  !$omp end do
  DEALLOCATE(cm, sm, cn, sn)
  !$omp end parallel
#ifdef HAVE_MPI
  CALL MPI_ALLREDUCE(A_loc, A_glob, nmodes * nmodes * ntr, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
  CALL MPI_ALLREDUCE(b_loc, b_glob, nmodes * ntr, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
  CALL MPI_ALLREDUCE(bb_loc, bb_glob, ntr, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
  A_glob = A_loc; b_glob = b_loc; bb_glob = bb_loc
#endif
  !$omp parallel default(shared) private(i,p,q,tr_diag,dzB_tot,reg_p,w_p,w_q,info,err2,A_reg,coef_b)
  ALLOCATE(A_reg(nmodes, nmodes), coef_b(nmodes))
  !$omp do schedule(dynamic,1)
  DO i = 1, ntr
    IF(.NOT.state%tr_good(i) .OR. bb_glob(i) <= 1.0d-20)CYCLE
    DO q = 1, nmodes
      DO p = 1, q - 1
        A_glob(q, p, i) = A_glob(p, q, i)
      END DO
    END DO
    tr_diag = 0.0_r8
    DO p = 1, nmodes
      tr_diag = tr_diag + A_glob(p, p, i)
    END DO
    dzB_tot = ABS(c0_line(i)) * MAX(acc_glob(2, i), 1.0d-12)
    A_reg = A_glob(:,:,i)
    DO p = 1, nmodes
      ! Gentle spectral Sobolev regularization + near-rational frequency-collision guard:
      ! If a higher-order mode (m+|n|) collides in |m*iota - n*Nfp| with a lower-order mode
      ! within 2*pi / dzB_tot (unresolvable on this finite trace), damp the higher-order alias.
      reg_p = 1.0d-8 * (1.0_r8 + REAL(state%booz_m(p)**2 + state%booz_n(p)**2, r8))
      IF(p > 1)THEN
        w_p = ABS(REAL(state%booz_m(p), r8) * iota_line(i) - REAL(state%booz_n(p) * state%nfp, r8))
        IF(w_p * dzB_tot < 2.0_r8 * pi)THEN
          reg_p = 1.0_r8 ! Collides with (0,0) on rational surface
        ELSE
          DO q = 1, nmodes
            IF(q == p)CYCLE
            IF(state%booz_m(q) + ABS(state%booz_n(q)) >= state%booz_m(p) + ABS(state%booz_n(p)))CYCLE
            w_q = ABS(REAL(state%booz_m(q), r8) * iota_line(i) - REAL(state%booz_n(q) * state%nfp, r8))
            IF(ABS(w_p - w_q) * dzB_tot < 2.0_r8 * pi)THEN
              reg_p = 1.0_r8 ! Unresolved alias of lower-order harmonic q
              EXIT
            END IF
          END DO
        END IF
      END IF
      A_reg(p, p) = A_reg(p, p) + reg_p * (tr_diag / REAL(nmodes, r8))
    END DO
    CALL solve_small_linear(nmodes, A_reg, b_glob(:,i), coef_b, info)
    IF(info == 0)THEN
      state%tr_Bmn(:, i) = coef_b
      err2 = bb_glob(i) - 2.0_r8 * DOT_PRODUCT(coef_b, b_glob(:,i)) &
           + DOT_PRODUCT(coef_b, MATMUL(A_glob(:,:,i), coef_b))
      state%tr_booz_res(i) = SQRT(MAX(err2, 0.0_r8) / MAX(bb_glob(i), 1.0d-30))
    END IF
  END DO
  !$omp end do
  DEALLOCATE(A_reg, coef_b)
  !$omp end parallel
  DEALLOCATE(A_loc, A_glob, b_loc, b_glob, bb_loc, bb_glob)
END IF
DEALLOCATE(reg_loc, reg_glob, c0_line, iota_line)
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
END IF
IF(write_poinc_p)THEN
  IF(oft_env%head_proc)THEN
    OPEN(NEWUNIT=io_unit, FILE=TRIM(poinc_p_file), STATUS='REPLACE')
    WRITE(io_unit, '(A)') '# line  plane  R[m]  Z[m]  p[Pa]'
    CLOSE(io_unit)
  END IF
  DO k = 0, oft_env%nprocs - 1
    CALL oft_mpi_barrier(ierr)
    IF(k /= oft_env%rank)CYCLE
    OPEN(NEWUNIT=io_unit, FILE=TRIM(poinc_p_file), POSITION='APPEND', STATUS='OLD')
    DO j = 1, npoinc_loc
      WRITE(io_unit, '(2I6,3ES16.7)') poinc_line(j), poinc_plane(j), poinc_RZ(1, j), poinc_RZ(2, j), poinc_P(j)
    END DO
    CLOSE(io_unit)
  END DO
  CALL oft_mpi_barrier(ierr)
END IF
IF(write_poinc_T)THEN
  IF(oft_env%head_proc)THEN
    OPEN(NEWUNIT=io_unit, FILE=TRIM(poinc_T_file), STATUS='REPLACE')
    WRITE(io_unit, '(A)') '# line  plane  R[m]  Z[m]  T'
    CLOSE(io_unit)
  END IF
  DO k = 0, oft_env%nprocs - 1
    CALL oft_mpi_barrier(ierr)
    IF(k /= oft_env%rank)CYCLE
    OPEN(NEWUNIT=io_unit, FILE=TRIM(poinc_T_file), POSITION='APPEND', STATUS='OLD')
    DO j = 1, npoinc_loc
      WRITE(io_unit, '(2I6,3ES16.7)') poinc_line(j), poinc_plane(j), poinc_RZ(1, j), poinc_RZ(2, j), poinc_T(j)
    END DO
    CLOSE(io_unit)
  END DO
  CALL oft_mpi_barrier(ierr)
END IF
!--- Optionally return in-memory Poincare puncture arrays
IF(want_poinc_mem)THEN
  npoinc_cap = MIN(SIZE(poinc_r_out), SIZE(poinc_z_out))
  IF(PRESENT(poinc_p_out))npoinc_cap = MIN(npoinc_cap, SIZE(poinc_p_out))
  IF(PRESENT(poinc_T_out))npoinc_cap = MIN(npoinc_cap, SIZE(poinc_T_out))
  IF(PRESENT(poinc_line_out))npoinc_cap = MIN(npoinc_cap, SIZE(poinc_line_out))
  IF(PRESENT(poinc_plane_out))npoinc_cap = MIN(npoinc_cap, SIZE(poinc_plane_out))
#ifdef HAVE_MPI
  ALLOCATE(p_rcnt(oft_env%nprocs), p_disp(oft_env%nprocs))
  CALL MPI_ALLGATHER(npoinc_loc, 1, OFT_MPI_I4, p_rcnt, 1, OFT_MPI_I4, oft_env%COMM, ierr)
  npoinc_tot = SUM(p_rcnt)
  p_disp(1) = 0_i4
  DO k = 2, oft_env%nprocs
    p_disp(k) = p_disp(k - 1) + p_rcnt(k - 1)
  END DO
  npoinc_copy = MIN(npoinc_tot, npoinc_cap)
  poinc_npts_out = npoinc_copy
  IF(npoinc_copy > 0_i4)THEN
    ALLOCATE(p_real_all(MAX(npoinc_tot, 1_i4)))
    CALL MPI_ALLGATHERV(poinc_RZ(1, 1:MAX(npoinc_loc, 1_i4)), npoinc_loc, OFT_MPI_R8, &
      p_real_all, p_rcnt, p_disp, OFT_MPI_R8, oft_env%COMM, ierr)
    poinc_r_out(1:npoinc_copy) = p_real_all(1:npoinc_copy)
    CALL MPI_ALLGATHERV(poinc_RZ(2, 1:MAX(npoinc_loc, 1_i4)), npoinc_loc, OFT_MPI_R8, &
      p_real_all, p_rcnt, p_disp, OFT_MPI_R8, oft_env%COMM, ierr)
    poinc_z_out(1:npoinc_copy) = p_real_all(1:npoinc_copy)
    IF(PRESENT(poinc_p_out))THEN
      IF(need_poinc_p)THEN
        CALL MPI_ALLGATHERV(poinc_P(1:MAX(npoinc_loc, 1_i4)), npoinc_loc, OFT_MPI_R8, &
          p_real_all, p_rcnt, p_disp, OFT_MPI_R8, oft_env%COMM, ierr)
        poinc_p_out(1:npoinc_copy) = p_real_all(1:npoinc_copy)
      ELSE
        poinc_p_out(1:npoinc_copy) = 0.0_r8
      END IF
    END IF
    IF(PRESENT(poinc_T_out))THEN
      IF(need_poinc_T)THEN
        CALL MPI_ALLGATHERV(poinc_T(1:MAX(npoinc_loc, 1_i4)), npoinc_loc, OFT_MPI_R8, &
          p_real_all, p_rcnt, p_disp, OFT_MPI_R8, oft_env%COMM, ierr)
        poinc_T_out(1:npoinc_copy) = p_real_all(1:npoinc_copy)
      ELSE
        poinc_T_out(1:npoinc_copy) = 0.0_r8
      END IF
    END IF
    DEALLOCATE(p_real_all)
    IF(PRESENT(poinc_line_out) .OR. PRESENT(poinc_plane_out))THEN
      ALLOCATE(p_int_all(MAX(npoinc_tot, 1_i4)))
      IF(PRESENT(poinc_line_out))THEN
        CALL MPI_ALLGATHERV(poinc_line(1:MAX(npoinc_loc, 1_i4)), npoinc_loc, OFT_MPI_I4, &
          p_int_all, p_rcnt, p_disp, OFT_MPI_I4, oft_env%COMM, ierr)
        poinc_line_out(1:npoinc_copy) = p_int_all(1:npoinc_copy)
      END IF
      IF(PRESENT(poinc_plane_out))THEN
        CALL MPI_ALLGATHERV(poinc_plane(1:MAX(npoinc_loc, 1_i4)), npoinc_loc, OFT_MPI_I4, &
          p_int_all, p_rcnt, p_disp, OFT_MPI_I4, oft_env%COMM, ierr)
        poinc_plane_out(1:npoinc_copy) = p_int_all(1:npoinc_copy)
      END IF
      DEALLOCATE(p_int_all)
    END IF
  END IF
  DEALLOCATE(p_rcnt, p_disp)
#else
  npoinc_copy = MIN(npoinc_loc, npoinc_cap)
  poinc_npts_out = npoinc_copy
  IF(npoinc_copy > 0_i4)THEN
    poinc_r_out(1:npoinc_copy) = poinc_RZ(1, 1:npoinc_copy)
    poinc_z_out(1:npoinc_copy) = poinc_RZ(2, 1:npoinc_copy)
    IF(PRESENT(poinc_p_out))THEN
      IF(need_poinc_p)THEN
        poinc_p_out(1:npoinc_copy) = poinc_P(1:npoinc_copy)
      ELSE
        poinc_p_out(1:npoinc_copy) = 0.0_r8
      END IF
    END IF
    IF(PRESENT(poinc_T_out))THEN
      IF(need_poinc_T)THEN
        poinc_T_out(1:npoinc_copy) = poinc_T(1:npoinc_copy)
      ELSE
        poinc_T_out(1:npoinc_copy) = 0.0_r8
      END IF
    END IF
    IF(PRESENT(poinc_line_out))poinc_line_out(1:npoinc_copy) = poinc_line(1:npoinc_copy)
    IF(PRESENT(poinc_plane_out))poinc_plane_out(1:npoinc_copy) = poinc_plane(1:npoinc_copy)
  END IF
#endif
END IF
IF(ALLOCATED(poinc_line))DEALLOCATE(poinc_line, poinc_plane, poinc_RZ)
IF(ALLOCATED(poinc_P))DEALLOCATE(poinc_P)
IF(ALLOCATED(poinc_T))DEALLOCATE(poinc_T)
!--- Synchronize initial launch marker values tr_s0 across MPI ranks
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(MPI_IN_PLACE, state%tr_s0, ntr, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#endif
!--- Clean up
DO i = 1, ntr
  CALL tracers(i)%delete()
END DO
DEALLOCATE(tracers, status_tr, nsamp, ncross, last_bcell, acc_loc, acc_glob, &
  bmin_loc, bmax_loc, bmin_glob, bmax_glob, st_send, st_glob, &
  phi_tot, th_tot, zraw_tot, B_samp, ds_samp, zraw_samp, phi_samp, th_samp, &
  ft_loc, ft_glob, ds_ft_loc, ds_ft_glob)
IF(ALLOCATED(base_to_loc))DEALLOCATE(base_to_loc)
DEBUG_STACK_POP
END SUBROUTINE equil_trace_surfaces
!------------------------------------------------------------------------------
!> Detect evolving Last Closed Flux Surface (LCFS) in normalized marker s_T
!! from traced field lines (closed tr_good lines vs open wall-hitting lines)
!------------------------------------------------------------------------------
SUBROUTINE equil_detect_lcfs(state, s_lcfs_out, omega_lcfs, s_lcfs_fallback)
TYPE(equil_bs_state), INTENT(inout) :: state
REAL(r8), INTENT(out) :: s_lcfs_out
REAL(r8), OPTIONAL, INTENT(in) :: omega_lcfs
REAL(r8), OPTIONAL, INTENT(in) :: s_lcfs_fallback
INTEGER(i4) :: i, ngood, last_good
REAL(r8) :: om, s_raw, s_prev, s_open_next, ds_ext
om = 0.7_r8
IF(PRESENT(omega_lcfs))om = omega_lcfs
ngood = COUNT(state%tr_good)
IF(ngood < 3)THEN
  IF(PRESENT(s_lcfs_fallback))THEN
    IF(s_lcfs_fallback > 0.0_r8)state%s_lcfs = s_lcfs_fallback
  END IF
  s_lcfs_out = state%s_lcfs
  RETURN
END IF
! Find outermost and second-outermost closed surfaces (highest tr_sbar among tr_good lines)
s_raw = 0.0_r8
s_prev = 0.0_r8
last_good = 0
DO i = 1, state%ntr
  IF(state%tr_good(i))THEN
    IF(state%tr_sbar(i) > s_raw)THEN
      s_prev = s_raw
      s_raw = state%tr_sbar(i)
      last_good = i
    ELSE IF(state%tr_sbar(i) > s_prev)THEN
      s_prev = state%tr_sbar(i)
    END IF
  END IF
END DO
! Extrapolate half a closed-line spacing from the closed side (never jump across the separatrix cliff!)
ds_ext = MIN(MAX(0.5_r8 * (s_raw - s_prev), 0.002_r8), 0.015_r8)
IF(last_good > 0 .AND. last_good < state%ntr)THEN
  s_open_next = state%tr_s0(last_good + 1)
  IF(s_open_next > s_raw .AND. s_open_next <= 1.0_r8)THEN
    ds_ext = MIN(ds_ext, 0.5_r8 * (s_open_next - s_raw))
  END IF
END IF
s_raw = MIN(MAX(s_raw + ds_ext, 0.15_r8), 0.998_r8)
IF(state%s_lcfs >= 0.9999_r8)THEN
  state%s_lcfs = s_raw
ELSE
  state%s_lcfs = (1.0_r8 - om) * state%s_lcfs + om * s_raw
END IF
s_lcfs_out = state%s_lcfs
END SUBROUTINE equil_detect_lcfs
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
REAL(r8) :: s, s_eval, dseval_dpsi, frac, tmp, dTe_ds, dTi_ds, dne_ds, dni_ds, p_loc, dp_ds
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
    ! If outer surfaces were stochastic/open (s_last_good < 0.90 or free-boundary s_lcfs < 0.9999), taper smoothly to 0
    IF(state%s_lcfs < 0.9999_r8)THEN
      IF(s >= state%s_lcfs)THEN
        state%conf_wt(j) = 0.0_r8
      ELSE
        state%conf_wt(j) = 1.0_r8 - smoothstep5((s - s_last_good) / MAX(state%s_lcfs - s_last_good, 0.01_r8))
      END IF
    ELSE IF(s_last_good < 0.90_r8)THEN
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
  IF(spec%use_psi_profile .AND. state%Phi_lcfs > 1.0d-20)THEN
    s_eval = state%s_psi(j)
    IF(state%ds_dpsi(j) > 1.0d-12 .AND. s <= state%s_lcfs)THEN
      dseval_dpsi = (2.0_r8 * pi) / state%Phi_lcfs
    ELSE
      dseval_dpsi = 0.0_r8
    END IF
  ELSE
    s_eval = s
    dseval_dpsi = state%ds_dpsi(j)
  END IF
  CALL equil_eval_profile(spec, s_eval, Te(j), Ti(j), ne(j), ni(j), &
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
  ! Effective poloidal flux derivatives: d/dpsi_pol = (1/(iota - N)) * (ds_eval/dpsi_t) * d/ds_eval
  dTe_dpsi(j) = (dTe_ds * dseval_dpsi) / iota_eff
  dTi_dpsi(j) = (dTi_ds * dseval_dpsi) / iota_eff
  dne_dpsi(j) = (dne_ds * dseval_dpsi) / iota_eff
  dni_dpsi(j) = (dni_ds * dseval_dpsi) / iota_eff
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
  IF(spec%use_psi_profile .AND. state%Phi_lcfs > 1.0d-20)THEN
    wt_axis = smoothstep5(state%s_psi(j) / 0.02_r8)
  ELSE
    wt_axis = smoothstep5(s / 0.02_r8)
  END IF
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
    T_max, T_wall, state, quad_order, vlag_rep, T_lag_rep)
CLASS(oft_mesh), TARGET, INTENT(in) :: mesh
CLASS(oft_afem_type), TARGET, INTENT(inout) :: lag_rep
CLASS(fem_interp), TARGET, INTENT(inout) :: B_interp
CLASS(fem_interp), TARGET, INTENT(inout) :: J_interp
CLASS(oft_vector), TARGET, INTENT(inout) :: p_vec
CLASS(oft_vector), TARGET, INTENT(inout) :: T_vec
REAL(r8), INTENT(in) :: T_max, T_wall
TYPE(equil_bs_state), INTENT(inout) :: state
INTEGER(i4), OPTIONAL, INTENT(in) :: quad_order
CLASS(oft_fem_comp_type), OPTIONAL, TARGET, INTENT(inout) :: vlag_rep
CLASS(oft_afem_type), OPTIONAL, TARGET, INTENT(inout) :: T_lag_rep
CLASS(oft_afem_type), POINTER :: T_lag_eff
INTEGER(i4) :: i, m, j, qord, ierr, ib
REAL(r8) :: det, vol, goptmp(3,4), Bval(3), Jval(3), Jpval(3), Fhval(3), pval(1), gpval(3), Tval(1), gTval(3)
REAL(r8) :: gBval(3), gB2(3), jxb(3), f_err(3), f_perp(3), f_proj(3), bhat(3), gp_par, s, nfp_r, dV_full, bmag, b2
REAL(r8) :: ds_dpsi_loc, gtilde_loc, iota_loc, iota_eff, F_qs_fac, gpsi(3), t1, t2, fT
REAL(r8) :: acc_loc(32), acc_glob(32), num, den, dV_j, jb_tgt, R0_ref, s_core_cut, j2, s_psi_loc, s_isl_cut
REAL(r8) :: a_eff_loc, mag_scale
REAL(r8), POINTER :: bc_vals(:)
LOGICAL :: curved, in_plasma, use_psi_cut, do_jproj
TYPE(oft_quad_type) :: quad
TYPE(oft_lag_rinterp) :: p_interp, T_rinterp
TYPE(oft_lag_ginterp), TARGET :: gp_interp
TYPE(oft_lag_ginterp) :: gT_interp, gB_interp
TYPE(oft_lag_vrinterp) :: Jp_interp, Fh_interp
TYPE(bmag_interp) :: bm_proj_interp
TYPE(force_err_interp) :: fe_proj_interp
CLASS(oft_vector), POINTER :: bmag_vec, Jp_vec, Jp_rhs, Fh_vec, Fh_rhs
CLASS(oft_matrix), POINTER :: vmop, vmop_bc
CLASS(oft_solver), POINTER :: vminv, vminv_bc
CLASS(oft_scalar_fem), POINTER :: lag_s
DEBUG_STACK_PUSH
T_lag_eff => lag_rep
IF(PRESENT(T_lag_rep))T_lag_eff => T_lag_rep
qord = MAX(6_i4, 2_i4 * MAX(lag_rep%order, T_lag_eff%order) + 1_i4)
IF(PRESENT(quad_order))qord = quad_order
CALL mesh%quad_rule(qord, quad)
nfp_r = REAL(state%nfp, r8)
R0_ref = MAX(state%R_ax0, 0.5_r8)
s_core_cut = 0.85_r8 * state%s_lcfs
s_isl_cut = MIN(state%s_lcfs + 0.06_r8, 1.0_r8)
use_psi_cut = (state%psi_t(state%ns) > 1.0d-20)
do_jproj = PRESENT(vlag_rep)
!--- Setup interpolators for p, grad(p), T, grad(T)
p_interp%u => p_vec;  CALL p_interp%setup(lag_rep)
gp_interp%u => p_vec; CALL gp_interp%setup(lag_rep)
T_rinterp%u => T_vec; CALL T_rinterp%setup(T_lag_eff)
gT_interp%u => T_vec; CALL gT_interp%setup(T_lag_eff)
!--- Project |B| onto Lagrange space to evaluate smooth grad(|B|) for two-term QS error & grad(B^2/2mu0)
CALL lag_rep%vec_create(bmag_vec)
bm_proj_interp%B_interp => B_interp
bm_proj_interp%mesh => mesh
CALL equil_l2_project(lag_rep, bm_proj_interp, bmag_vec)
gB_interp%u => bmag_vec; CALL gB_interp%setup(lag_rep)
!--- Optional L2 projection of curl(B) and weak-form momentum residual F_h onto vector Lagrange FE (FU-2)
NULLIFY(Jp_vec, Jp_rhs, Fh_vec, Fh_rhs, vmop, vmop_bc, vminv, vminv_bc, lag_s, bc_vals)
IF(do_jproj)THEN
  IF(.NOT.oft_3D_lagrange_cast(lag_s, lag_rep)) &
    CALL oft_abort('Invalid scalar Lagrange FE for J/F projection', 'equil_eval_diagnostics', __FILE__)
  ! (1) Unconstrained L2 projection of continuous J_proj
  CALL oft_lag_vgetmop(vlag_rep, vmop, 'none')
  CALL create_cg_solver(vminv)
  vminv%A => vmop
  vminv%its = -3
  vminv%pm = .FALSE.
  CALL create_diag_pre(vminv%pre)
  CALL vlag_rep%vec_create(Jp_vec)
  CALL vlag_rep%vec_create(Jp_rhs)
  CALL oft_lag_vproject(lag_s, J_interp, Jp_rhs)
  CALL Jp_vec%set(0.0_r8)
  CALL vminv%apply(Jp_vec, Jp_rhs)
  CALL vminv%delete(.TRUE.); DEALLOCATE(vminv)
  CALL vmop%delete(); DEALLOCATE(vmop)
  CALL Jp_rhs%delete(); DEALLOCATE(Jp_rhs)
  Jp_interp%u => Jp_vec
  CALL Jp_interp%setup(lag_rep)
  ! (2) Weak-form momentum residual F_h in velocity test space [H_{0,h}^p]^3 (bc='all')
  CALL oft_lag_vgetmop(vlag_rep, vmop_bc, 'all')
  CALL create_cg_solver(vminv_bc)
  vminv_bc%A => vmop_bc
  vminv_bc%its = -3
  vminv_bc%pm = .FALSE.
  CALL create_diag_pre(vminv_bc%pre)
  CALL vlag_rep%vec_create(Fh_vec)
  CALL vlag_rep%vec_create(Fh_rhs)
  fe_proj_interp%B_interp => B_interp
  fe_proj_interp%J_interp => J_interp
  fe_proj_interp%gp_interp => gp_interp
  fe_proj_interp%mesh => mesh
  CALL oft_lag_vproject(lag_s, fe_proj_interp, Fh_rhs)
  ! Zero global boundary DOFs on Fh_rhs to match vbc='all' velocity test space
  DO ib = 1, 3
    NULLIFY(bc_vals)
    CALL Fh_rhs%get_local(bc_vals, ib)
    DO i = 1, lag_s%nbe
      j = lag_s%lbe(i)
      IF(lag_s%global%gbe(j))bc_vals(j) = 0.0_r8
    END DO
    CALL Fh_rhs%restore_local(bc_vals, ib)
    DEALLOCATE(bc_vals)
  END DO
  CALL Fh_vec%set(0.0_r8)
  CALL vminv_bc%apply(Fh_vec, Fh_rhs)
  CALL vminv_bc%delete(.TRUE.); DEALLOCATE(vminv_bc)
  CALL vmop_bc%delete(); DEALLOCATE(vmop_bc)
  CALL Fh_rhs%delete(); DEALLOCATE(Fh_rhs)
  Fh_interp%u => Fh_vec
  CALL Fh_interp%setup(lag_rep)
END IF
!--- Quadrature pass
acc_loc = 0.0_r8
!$omp parallel do default(shared) private(i,m,curved,goptmp,vol,det,dV_full, &
!$omp Bval,Jval,Jpval,Fhval,pval,gpval,Tval,gTval,gBval,s,in_plasma,b2,j2,bmag,bhat, &
!$omp gB2,jxb,f_err,gp_par,f_perp,f_proj,s_psi_loc,ds_dpsi_loc,gtilde_loc,iota_loc, &
!$omp iota_eff,gpsi,F_qs_fac,t1,t2,fT) reduction(+:acc_loc) schedule(guided)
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
    in_plasma = (state%s_lcfs >= 0.9999_r8) .OR. (s <= state%s_lcfs)
    b2 = SUM(Bval**2)
    j2 = SUM(Jval**2)
    bmag = SQRT(MAX(b2, 1.0d-30))
    bhat = Bval / bmag
    gB2 = (bmag / mu0) * gBval
    jxb = cross_product(Jval, Bval) / mu0
    f_err = jxb - gpval
    gp_par = DOT_PRODUCT(gpval, bhat)
    f_perp = jxb - (gpval - gp_par * bhat)
    IF(do_jproj)THEN
      CALL Jp_interp%interp(i, quad%pts(:,m), goptmp, Jpval)
      f_proj = cross_product(Jpval, Bval) / mu0 - gpval
      CALL Fh_interp%interp(i, quad%pts(:,m), goptmp, Fhval)
    END IF
    IF(in_plasma)THEN
      acc_loc(1)  = acc_loc(1)  + dV_full
      acc_loc(2)  = acc_loc(2)  + pval(1) * dV_full
      acc_loc(3)  = acc_loc(3)  + b2 * dV_full
      acc_loc(4)  = acc_loc(4)  + SUM(f_err**2) * dV_full
      acc_loc(5)  = acc_loc(5)  + SUM(gpval**2) * dV_full
      acc_loc(15) = acc_loc(15) + SUM(f_perp**2) * dV_full
      acc_loc(16) = acc_loc(16) + (gp_par**2) * dV_full
      acc_loc(17) = acc_loc(17) + j2 * dV_full
      acc_loc(25) = acc_loc(25) + (b2 * b2) * dV_full
      acc_loc(29) = acc_loc(29) + SUM(gB2**2) * dV_full
      IF(do_jproj)THEN
        acc_loc(27) = acc_loc(27) + SUM(f_proj**2) * dV_full
        acc_loc(31) = acc_loc(31) + SUM(Fhval**2) * dV_full
      END IF
      IF(use_psi_cut)THEN
        s_psi_loc = eval_1d_grid(state%ns, state%s_grid, state%s_psi, s)
      ELSE
        s_psi_loc = s / MAX(state%s_lcfs, 1.0d-12)
      END IF
      IF(s_psi_loc < 0.85_r8)THEN
        acc_loc(6)  = acc_loc(6)  + SUM(f_err**2) * dV_full
        acc_loc(7)  = acc_loc(7)  + SUM(gpval**2) * dV_full
        acc_loc(19) = acc_loc(19) + j2 * dV_full
        acc_loc(26) = acc_loc(26) + (b2 * b2) * dV_full
        acc_loc(30) = acc_loc(30) + SUM(gB2**2) * dV_full
        IF(do_jproj)THEN
          acc_loc(28) = acc_loc(28) + SUM(f_proj**2) * dV_full
          acc_loc(32) = acc_loc(32) + SUM(Fhval**2) * dV_full
        END IF
      ELSE
        acc_loc(8)  = acc_loc(8)  + SUM(f_err**2) * dV_full
        acc_loc(9)  = acc_loc(9)  + SUM(gpval**2) * dV_full
        acc_loc(20) = acc_loc(20) + j2 * dV_full
      END IF
    ELSE
      acc_loc(18) = acc_loc(18) + j2 * dV_full
      IF(s <= s_isl_cut)THEN
        acc_loc(21) = acc_loc(21) + SUM(f_err**2) * dV_full
        acc_loc(22) = acc_loc(22) + j2 * dV_full
      ELSE
        acc_loc(23) = acc_loc(23) + SUM(f_err**2) * dV_full
        acc_loc(24) = acc_loc(24) + j2 * dV_full
      END IF
    END IF
    !--- Two-term QS error on interior closed surfaces (0.05 <= s/s_lcfs <= 0.90)
    IF(s >= 0.05_r8 * state%s_lcfs .AND. s <= 0.90_r8 * state%s_lcfs)THEN
      ds_dpsi_loc = eval_1d_grid(state%ns, state%s_grid, state%ds_dpsi, s)
      gtilde_loc  = eval_1d_grid(state%ns, state%s_grid, state%Gtilde, s)
      iota_loc    = eval_1d_grid(state%ns, state%s_grid, state%iota, s)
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
CALL MPI_ALLREDUCE(acc_loc, acc_glob, 32, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
acc_glob = acc_loc
#endif
state%E_th      = 1.5_r8 * acc_glob(2)
state%E_mag     = acc_glob(3) / (2.0_r8 * mu0)
state%beta_avg  = 2.0_r8 * mu0 * acc_glob(2) / MAX(acc_glob(3), 1.0d-30)
state%R_fb_all  = SQRT(acc_glob(4) / MAX(acc_glob(5), 1.0d-30))
state%R_fb_core = SQRT(acc_glob(6) / MAX(acc_glob(7), 1.0d-30))
state%R_fb_edge = SQRT(acc_glob(8) / MAX(acc_glob(9), 1.0d-30))
state%R_fb_isl  = SQRT(acc_glob(21) / MAX(acc_glob(5), 1.0d-30))
state%R_fb_vac  = SQRT(acc_glob(23) / MAX(acc_glob(5), 1.0d-30))
state%R_fb_perp = SQRT(acc_glob(15) / MAX(acc_glob(5), 1.0d-30))
state%R_fb_par  = SQRT(acc_glob(16) / MAX(acc_glob(5), 1.0d-30))
a_eff_loc = SQRT(MAX(acc_glob(1), 1.0d-30) / (2.0_r8 * pi * pi * R0_ref))
state%a_eff = a_eff_loc
mag_scale = 1.0_r8 / (mu0 * a_eff_loc)
state%R_fb_mag      = SQRT(acc_glob(4) / MAX(acc_glob(25) * mag_scale * mag_scale, 1.0d-30))
state%R_fb_mag_core = SQRT(acc_glob(6) / MAX(acc_glob(26) * mag_scale * mag_scale, 1.0d-30))
state%R_fb_gB2      = SQRT(acc_glob(4) / MAX(acc_glob(29), 1.0d-30))
state%R_fb_gB2_core = SQRT(acc_glob(6) / MAX(acc_glob(30), 1.0d-30))
IF(do_jproj)THEN
  state%R_fb_proj      = SQRT(acc_glob(27) / MAX(acc_glob(5), 1.0d-30))
  state%R_fb_proj_core = SQRT(acc_glob(28) / MAX(acc_glob(7), 1.0d-30))
  state%R_fb_weak_p      = SQRT(acc_glob(31) / MAX(acc_glob(5), 1.0d-30))
  state%R_fb_weak_p_core = SQRT(acc_glob(32) / MAX(acc_glob(7), 1.0d-30))
  state%R_fb_weak_gB2      = SQRT(acc_glob(31) / MAX(acc_glob(29), 1.0d-30))
  state%R_fb_weak_gB2_core = SQRT(acc_glob(32) / MAX(acc_glob(30), 1.0d-30))
  CALL Jp_interp%delete()
  CALL Jp_vec%delete(); DEALLOCATE(Jp_vec)
  CALL Fh_interp%delete()
  CALL Fh_vec%delete(); DEALLOCATE(Fh_vec)
ELSE
  state%R_fb_proj      = 0.0_r8
  state%R_fb_proj_core = 0.0_r8
  state%R_fb_weak_p      = 0.0_r8
  state%R_fb_weak_p_core = 0.0_r8
  state%R_fb_weak_gB2      = 0.0_r8
  state%R_fb_weak_gB2_core = 0.0_r8
END IF
IF(acc_glob(17) > 1.0d-30)THEN
  state%J_sol_ratio = SQRT(acc_glob(18) / acc_glob(17))
  state%J_core_frac = SQRT(acc_glob(19) / acc_glob(17))
  state%J_edge_frac = SQRT(acc_glob(20) / acc_glob(17))
  state%J_isl_ratio = SQRT(acc_glob(22) / acc_glob(17))
  state%J_vac_ratio = SQRT(acc_glob(24) / acc_glob(17))
ELSE
  state%J_sol_ratio = 0.0_r8
  state%J_core_frac = 0.0_r8
  state%J_edge_frac = 0.0_r8
  state%J_isl_ratio = 0.0_r8
  state%J_vac_ratio = 0.0_r8
END IF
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
REAL(r8) :: Te, Ti, ne, ni, dTe, dTi, dne, dni, p, dp, s_eval
IF(.NOT.oft_env%head_proc)RETURN
OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='REPLACE')
WRITE(io_unit, '(A)') '# s  V[m3]  psi_t[Wb/rad]  I_tor[A]  iota  eps  ft  B2[T2]  G[Tm]  qR[m]  nu_e*  nu_i*  p[Pa]  jdotB_bs  lam_bs  jdotB_actual  dV_dpsi  ds_dpsi'
DO j = 0, state%ns
  s_eval = state%s_grid(j)
  IF(spec%use_psi_profile .AND. state%psi_t(state%ns) > 1.0d-20)s_eval = state%s_psi(j)
  CALL equil_eval_profile(spec, s_eval, Te, Ti, ne, ni, dTe, dTi, dne, dni, p, dp)
  WRITE(io_unit, '(18ES15.6)') state%s_grid(j), state%V(j), state%psi_t(j), &
    (2.0_r8 * pi / mu0) * state%I_cur(j), state%iota(j), state%eps(j), state%ft(j), &
    state%B2_avg(j), state%G_booz(j), state%qR(j), state%nu_e_star(j), state%nu_i_star(j), &
    p, state%jdotB_bs(j), state%lam_bs(j), state%JdotB_vol(j), state%dV_dpsi(j), state%ds_dpsi(j)
END DO
CLOSE(io_unit)
END SUBROUTINE equil_write_profile_table
!------------------------------------------------------------------------------
!> Write extracted multi-surface Boozer spectra in IPP Greifswald `.bc` format
!! (directly readable by SFINCS geometryScheme=11) plus a diagnostic summary table
!------------------------------------------------------------------------------
SUBROUTINE equil_write_boozer_bc(state, spec, bc_filename, diag_filename)
TYPE(equil_bs_state), INTENT(in) :: state
TYPE(equil_profile_spec), INTENT(in) :: spec
CHARACTER(LEN=*), INTENT(in) :: bc_filename
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: diag_filename
INTEGER(i4) :: ntr, nmodes, ngood, nkeep, i, k, p, idx, io_unit, m_idx, n_bc
INTEGER(i4), ALLOCATABLE :: ord(:), keep(:)
REAL(r8), ALLOCATABLE :: s_psi_tr(:)
REAL(r8) :: psi_edge, flux_bc, a_eff, R0_ref, s_T, s_p, iota_rh, I_co, G_loc, dV_loc
REAL(r8) :: curr_pol_nper, curr_tor, sqrtg00, Te, Ti, ne, ni, dTe, dTi, dne, dni, p_loc, dp_ds
REAL(r8) :: dp_dspsi, r00_col, gpi_vol, b00_val
IF(.NOT.oft_env%head_proc)RETURN
IF(state%booz_nmodes <= 0 .OR. .NOT.ALLOCATED(state%tr_Bmn))RETURN
ntr = state%ntr
nmodes = state%booz_nmodes
IF(state%s_lcfs < 0.9999_r8 .AND. ABS(state%Phi_lcfs) > 1.0d-20)THEN
  psi_edge = MAX(ABS(state%Phi_lcfs) / (2.0_r8 * pi), 1.0d-30)
  a_eff    = SQRT(MAX(state%V_lcfs / (2.0_r8 * pi**2 * MAX(state%R_ax0, 0.1_r8)), 1.0d-8))
ELSE
  psi_edge = MAX(state%psi_t(state%ns), 1.0d-30)
  a_eff    = SQRT(MAX(state%V_tot / (2.0_r8 * pi**2 * MAX(state%R_ax0, 0.1_r8)), 1.0d-8))
END IF
flux_bc  = -2.0_r8 * pi * psi_edge
R0_ref   = MAX(state%R_ax0, 0.1_r8)
ALLOCATE(s_psi_tr(ntr), ord(ntr), keep(ntr))
ngood = 0
DO i = 1, ntr
  s_psi_tr(i) = eval_1d_grid(state%ns, state%s_grid, state%s_psi, state%tr_sbar(i))
  IF(state%tr_good(i) .AND. state%tr_sbar(i) <= state%s_lcfs &
     .AND. state%tr_booz_res(i) < 0.05_r8 .AND. state%tr_GplusI(i) > 1.0d-12 &
     .AND. s_psi_tr(i) > 1.0d-4 .AND. s_psi_tr(i) < 0.999_r8)THEN
    ngood = ngood + 1
    ord(ngood) = i
  END IF
END DO
!--- Insertion sort good surfaces by ascending s_psi
DO i = 2, ngood
  k = i
  DO WHILE(k > 1)
    IF(s_psi_tr(ord(k)) >= s_psi_tr(ord(k - 1)))EXIT
    idx = ord(k); ord(k) = ord(k - 1); ord(k - 1) = idx
    k = k - 1
  END DO
END DO
!--- Deduplicate closely spaced surfaces (ds_psi < 2e-3) keeping lower Boozer residual
nkeep = 0
DO i = 1, ngood
  idx = ord(i)
  IF(nkeep == 0)THEN
    nkeep = 1; keep(1) = idx
  ELSE IF(s_psi_tr(idx) - s_psi_tr(keep(nkeep)) >= 2.0d-3)THEN
    nkeep = nkeep + 1; keep(nkeep) = idx
  ELSE IF(state%tr_booz_res(idx) < state%tr_booz_res(keep(nkeep)))THEN
    keep(nkeep) = idx
  END IF
END DO
!--- Write IPP .bc file for SFINCS geometryScheme=11
IF(nkeep >= 1)THEN
  OPEN(NEWUNIT=io_unit, FILE=TRIM(bc_filename), STATUS='REPLACE')
  WRITE(io_unit, '(A)') 'CC Boozer-coordinate data file generated by OFT/MUG equil_extract_boozer'
  WRITE(io_unit, '(A)') 'CC Right-handed OFT fields mapped to IPP left-handed .bc convention for SFINCS geometryScheme=11'
  WRITE(io_unit, '(A)') ' m0b  n0b nsurf nper flux/[Tm^2]     a/[m]     R/[m]'
  WRITE(io_unit, '(4I5,ES15.6,2F10.5)') state%booz_mmax, state%booz_nmax, nkeep, state%nfp, &
    flux_bc, a_eff, R0_ref
  DO k = 1, nkeep
    idx = keep(k)
    s_T = state%tr_sbar(idx)
    s_p = s_psi_tr(idx)
    iota_rh = state%tr_iota(idx)
    I_co = state%s_B_sign * eval_1d_grid(state%ns, state%s_grid, state%I_cur, s_T)
    G_loc = state%tr_GplusI(idx) - iota_rh * I_co
    dV_loc = eval_1d_grid(state%ns, state%s_grid, state%dV_dpsi, s_T)
    curr_pol_nper = +(2.0_r8 * pi * G_loc) / (mu0 * REAL(state%nfp, r8))
    curr_tor = -(2.0_r8 * pi * I_co) / mu0
    IF(spec%use_psi_profile)THEN
      CALL equil_eval_profile(spec, s_p, Te, Ti, ne, ni, dTe, dTi, dne, dni, p_loc, dp_ds)
      dp_dspsi = dp_ds
    ELSE
      CALL equil_eval_profile(spec, s_T, Te, Ti, ne, ni, dTe, dTi, dne, dni, p_loc, dp_ds)
      dp_dspsi = dp_ds * eval_1d_grid(state%ns, state%s_grid, state%ds_dpsi, s_T) * psi_edge
    END IF
    sqrtg00 = -dV_loc * psi_edge / REAL(state%nfp, r8)
    WRITE(io_unit, '(A)') '       s         iota  curr_pol/nper    curr_tor    pprime   sqrt g(0,0)'
    WRITE(io_unit, '(A)') '                            [A]            [A]   dp/ds,[Pa] (dV/ds)/nper'
    WRITE(io_unit, '(6ES14.5)') s_p, -iota_rh, curr_pol_nper, curr_tor, dp_dspsi, sqrtg00
    WRITE(io_unit, '(A)') '    m    n        r/[m]           z/[m] (phib-phi)*nper/twopi     bmn/[T]'
    DO p = 1, nmodes
      m_idx = state%booz_m(p)
      IF(m_idx == 0)THEN
        n_bc = state%booz_n(p)
      ELSE
        n_bc = -state%booz_n(p)
      END IF
      r00_col = 0.0_r8
      IF(m_idx == 0 .AND. n_bc == 0)r00_col = R0_ref
      WRITE(io_unit, '(2I5,4ES16.7)') m_idx, n_bc, r00_col, 0.0_r8, 0.0_r8, state%tr_Bmn(p, idx)
    END DO
  END DO
  CLOSE(io_unit)
END IF
!--- Optional per-line diagnostic summary table
IF(PRESENT(diag_filename))THEN
  IF(LEN_TRIM(diag_filename) > 0)THEN
    OPEN(NEWUNIT=io_unit, FILE=TRIM(diag_filename), STATUS='REPLACE')
    WRITE(io_unit, '(A)') '# line  R_start  s_T  s_psi  s_std  iota_RH  G_booz  I_co  GplusI_tr  GplusI_vol  B00  booz_res  good'
    DO i = 1, ntr
      s_T = state%tr_sbar(i)
      s_p = s_psi_tr(i)
      iota_rh = state%tr_iota(i)
      I_co = state%s_B_sign * eval_1d_grid(state%ns, state%s_grid, state%I_cur, s_T)
      G_loc = state%tr_GplusI(i) - iota_rh * I_co
      gpi_vol = eval_1d_grid(state%ns, state%s_grid, state%dV_dpsi, s_T) * state%tr_B2(i) / (4.0_r8 * pi**2)
      b00_val = state%tr_Bmn(1, i)
      WRITE(io_unit, '(I5,11ES15.6,L4)') i, state%tr_rstart(i), s_T, s_p, state%tr_sstd(i), &
        iota_rh, G_loc, I_co, state%tr_GplusI(i), gpi_vol, b00_val, state%tr_booz_res(i), state%tr_good(i)
    END DO
    CLOSE(io_unit)
  END IF
END IF
DEALLOCATE(s_psi_tr, ord, keep)
END SUBROUTINE equil_write_boozer_bc
!------------------------------------------------------------------------------
!> Load externally computed 1D lambda_bs(s) [A/(T*m^2)] profile from ASCII file
!! (2 columns: s_T, lam_bs) and interpolate onto state%s_grid(0:ns)
!------------------------------------------------------------------------------
SUBROUTINE equil_load_ext_lam(filename, state)
CHARACTER(LEN=*), INTENT(in) :: filename
TYPE(equil_bs_state), INTENT(inout) :: state
INTEGER(i4) :: io_unit, ierr, npts, i, j, k
REAL(r8) :: lv, s, frac
REAL(r8), ALLOCATABLE :: s_in(:), l_in(:)
CHARACTER(LEN=256) :: line
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='OLD', ACTION='READ', IOSTAT=ierr)
  IF(ierr /= 0)CALL oft_abort('Unable to open ext_lam_file', 'equil_load_ext_lam', __FILE__)
  npts = 0
  DO
    READ(io_unit, '(A)', IOSTAT=ierr) line
    IF(ierr /= 0)EXIT
    line = ADJUSTL(line)
    IF(LEN_TRIM(line) == 0 .OR. line(1:1) == '#')CYCLE
    npts = npts + 1
  END DO
  REWIND(io_unit)
  ALLOCATE(s_in(npts), l_in(npts))
  i = 0
  DO
    READ(io_unit, '(A)', IOSTAT=ierr) line
    IF(ierr /= 0)EXIT
    line = ADJUSTL(line)
    IF(LEN_TRIM(line) == 0 .OR. line(1:1) == '#')CYCLE
    i = i + 1
    READ(line, *) s_in(i), l_in(i)
  END DO
  CLOSE(io_unit)
  DO j = 0, state%ns
    s = state%s_grid(j)
    IF(npts == 0)THEN
      state%lam_bs(j) = 0.0_r8
    ELSE IF(s <= s_in(1))THEN
      state%lam_bs(j) = l_in(1)
    ELSE IF(s >= s_in(npts))THEN
      state%lam_bs(j) = l_in(npts)
    ELSE
      lv = l_in(npts)
      DO k = 1, npts - 1
        IF(s >= s_in(k) .AND. s <= s_in(k + 1))THEN
          frac = (s - s_in(k)) / MAX(s_in(k + 1) - s_in(k), 1.0d-30)
          lv = (1.0_r8 - frac) * l_in(k) + frac * l_in(k + 1)
          EXIT
        END IF
      END DO
      state%lam_bs(j) = lv
    END IF
  END DO
  DEALLOCATE(s_in, l_in)
END IF
#ifdef HAVE_MPI
CALL MPI_BCAST(state%lam_bs, state%ns + 1, OFT_MPI_R8, 0, oft_env%COMM, ierr)
#endif
END SUBROUTINE equil_load_ext_lam
!------------------------------------------------------------------------------
!> Load externally specified 1D pressure profile p(s) [Pa] from ASCII file
!! (2 columns: s, p[Pa]) and interpolate onto state%s_grid(0:ns)
!------------------------------------------------------------------------------
SUBROUTINE equil_load_ext_p(filename, state)
CHARACTER(LEN=*), INTENT(in) :: filename
TYPE(equil_bs_state), INTENT(inout) :: state
INTEGER(i4) :: io_unit, ierr, npts, i, j, k
REAL(r8) :: pv, s, frac
REAL(r8), ALLOCATABLE :: s_in(:), p_in(:)
CHARACTER(LEN=256) :: line
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='OLD', ACTION='READ', IOSTAT=ierr)
  IF(ierr /= 0)CALL oft_abort('Unable to open ext_p_file', 'equil_load_ext_p', __FILE__)
  npts = 0
  DO
    READ(io_unit, '(A)', IOSTAT=ierr) line
    IF(ierr /= 0)EXIT
    line = ADJUSTL(line)
    IF(LEN_TRIM(line) == 0 .OR. line(1:1) == '#')CYCLE
    npts = npts + 1
  END DO
  REWIND(io_unit)
  ALLOCATE(s_in(npts), p_in(npts))
  i = 0
  DO
    READ(io_unit, '(A)', IOSTAT=ierr) line
    IF(ierr /= 0)EXIT
    line = ADJUSTL(line)
    IF(LEN_TRIM(line) == 0 .OR. line(1:1) == '#')CYCLE
    i = i + 1
    READ(line, *) s_in(i), p_in(i)
  END DO
  CLOSE(io_unit)
  DO j = 0, state%ns
    s = state%s_grid(j)
    IF(npts == 0)THEN
      state%p_ext(j) = 0.0_r8
    ELSE IF(s <= s_in(1))THEN
      state%p_ext(j) = p_in(1)
    ELSE IF(s >= s_in(npts))THEN
      state%p_ext(j) = p_in(npts)
    ELSE
      pv = p_in(npts)
      DO k = 1, npts - 1
        IF(s >= s_in(k) .AND. s <= s_in(k + 1))THEN
          frac = (s - s_in(k)) / MAX(s_in(k + 1) - s_in(k), 1.0d-30)
          pv = (1.0_r8 - frac) * p_in(k) + frac * p_in(k + 1)
          EXIT
        END IF
      END DO
      state%p_ext(j) = pv
    END IF
  END DO
  DEALLOCATE(s_in, p_in)
END IF
#ifdef HAVE_MPI
CALL MPI_BCAST(state%p_ext, state%ns + 1, OFT_MPI_R8, 0, oft_env%COMM, ierr)
#endif
END SUBROUTINE equil_load_ext_p
!------------------------------------------------------------------------------
!> Interpolate caller-provided 1D lambda_bs(s) [A/(T*m^2)] array onto state%s_grid(0:ns)
!------------------------------------------------------------------------------
SUBROUTINE equil_set_ext_lam(npts, s_arr, lam_arr, state)
INTEGER(i4), INTENT(in) :: npts !< Number of input points
REAL(r8), INTENT(in) :: s_arr(npts) !< Input normalized flux coordinate array
REAL(r8), INTENT(in) :: lam_arr(npts) !< Input lambda_bs [A/(T*m^2)] array
TYPE(equil_bs_state), INTENT(inout) :: state !< Equilibrium state receiving interpolated state%lam_bs
INTEGER(i4) :: i, j, k
REAL(r8) :: s, frac, lv, tmp
REAL(r8), ALLOCATABLE :: s_loc(:), l_loc(:)
DEBUG_STACK_PUSH
IF(npts <= 0_i4)THEN
  state%lam_bs = 0.0_r8
  DEBUG_STACK_POP
  RETURN
END IF
ALLOCATE(s_loc(npts), l_loc(npts))
s_loc = s_arr
l_loc = lam_arr
DO i = 2, npts
  k = i
  DO WHILE(k > 1)
    IF(s_loc(k) >= s_loc(k - 1))EXIT
    tmp = s_loc(k); s_loc(k) = s_loc(k - 1); s_loc(k - 1) = tmp
    tmp = l_loc(k); l_loc(k) = l_loc(k - 1); l_loc(k - 1) = tmp
    k = k - 1
  END DO
END DO
DO j = 0, state%ns
  s = state%s_grid(j)
  IF(s <= s_loc(1))THEN
    state%lam_bs(j) = l_loc(1)
  ELSE IF(s >= s_loc(npts))THEN
    state%lam_bs(j) = l_loc(npts)
  ELSE
    lv = l_loc(npts)
    DO k = 1, npts - 1
      IF(s >= s_loc(k) .AND. s <= s_loc(k + 1))THEN
        frac = (s - s_loc(k)) / MAX(s_loc(k + 1) - s_loc(k), 1.0d-30)
        lv = (1.0_r8 - frac) * l_loc(k) + frac * l_loc(k + 1)
        EXIT
      END IF
    END DO
    state%lam_bs(j) = lv
  END IF
END DO
DEALLOCATE(s_loc, l_loc)
DEBUG_STACK_POP
END SUBROUTINE equil_set_ext_lam
!------------------------------------------------------------------------------
!> Interpolate caller-provided 1D pressure p(s) [Pa] array onto state%s_grid(0:ns)
!------------------------------------------------------------------------------
SUBROUTINE equil_set_ext_p(npts, s_arr, p_arr, state)
INTEGER(i4), INTENT(in) :: npts !< Number of input points
REAL(r8), INTENT(in) :: s_arr(npts) !< Input normalized flux coordinate array
REAL(r8), INTENT(in) :: p_arr(npts) !< Input pressure [Pa] array
TYPE(equil_bs_state), INTENT(inout) :: state !< Equilibrium state receiving interpolated state%p_ext
INTEGER(i4) :: i, j, k
REAL(r8) :: s, frac, pv, tmp
REAL(r8), ALLOCATABLE :: s_loc(:), p_loc(:)
DEBUG_STACK_PUSH
IF(npts <= 0_i4)THEN
  state%p_ext = 0.0_r8
  DEBUG_STACK_POP
  RETURN
END IF
ALLOCATE(s_loc(npts), p_loc(npts))
s_loc = s_arr
p_loc = p_arr
DO i = 2, npts
  k = i
  DO WHILE(k > 1)
    IF(s_loc(k) >= s_loc(k - 1))EXIT
    tmp = s_loc(k); s_loc(k) = s_loc(k - 1); s_loc(k - 1) = tmp
    tmp = p_loc(k); p_loc(k) = p_loc(k - 1); p_loc(k - 1) = tmp
    k = k - 1
  END DO
END DO
DO j = 0, state%ns
  s = state%s_grid(j)
  IF(s <= s_loc(1))THEN
    state%p_ext(j) = p_loc(1)
  ELSE IF(s >= s_loc(npts))THEN
    state%p_ext(j) = p_loc(npts)
  ELSE
    pv = p_loc(npts)
    DO k = 1, npts - 1
      IF(s >= s_loc(k) .AND. s <= s_loc(k + 1))THEN
        frac = (s - s_loc(k)) / MAX(s_loc(k + 1) - s_loc(k), 1.0d-30)
        pv = (1.0_r8 - frac) * p_loc(k) + frac * p_loc(k + 1)
        EXIT
      END IF
    END DO
    state%p_ext(j) = pv
  END IF
END DO
DEALLOCATE(s_loc, p_loc)
DEBUG_STACK_POP
END SUBROUTINE equil_set_ext_p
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
!------------------------------------------------------------------------------
!> Evaluate exact FE cylindrical field (B_R, B_phi, B_Z), pressure p, and marker T
!! on a uniform 2D poloidal (R, Z) grid (or 1D midplane chord when nz == 1) at phi_plane
!! into caller-provided arrays.
!------------------------------------------------------------------------------
SUBROUTINE equil_eval_poloidal_grid(ml_mesh, B_interp, p_interp, T_interp, taxis, &
    phi_plane, nr, nz, z_chord, R_out, Z_out, inside_out, BR_out, Bphi_out, BZ_out, p_out, T_out)
TYPE(multigrid_mesh), TARGET, INTENT(inout) :: ml_mesh !< Multigrid mesh container
CLASS(fem_interp), INTENT(inout) :: B_interp !< Magnetic field interpolator
CLASS(fem_interp), INTENT(inout) :: p_interp !< Pressure interpolator
CLASS(fem_interp), INTENT(inout) :: T_interp !< Marker temperature interpolator
INTEGER(i4), INTENT(in) :: taxis !< Toroidal symmetry axis
REAL(r8), INTENT(in) :: phi_plane !< Toroidal evaluation plane [rad]
INTEGER(i4), INTENT(in) :: nr !< Number of R grid points
INTEGER(i4), INTENT(in) :: nz !< Number of Z grid points (1 for 1D chord at z_chord)
REAL(r8), INTENT(in) :: z_chord !< Z coordinate [m] used when nz == 1
REAL(r8), INTENT(out) :: R_out(nr) !< Radial grid coordinates [m]
REAL(r8), INTENT(out) :: Z_out(nz) !< Vertical grid coordinates [m]
INTEGER(i4), INTENT(out) :: inside_out(nr, nz) !< 1 if point lies inside mesh, 0 otherwise
REAL(r8), INTENT(out) :: BR_out(nr, nz) !< Cylindrical B_R [T]
REAL(r8), INTENT(out) :: Bphi_out(nr, nz) !< Cylindrical B_phi [T]
REAL(r8), INTENT(out) :: BZ_out(nr, nz) !< Cylindrical B_Z [T]
REAL(r8), INTENT(out) :: p_out(nr, nz) !< Pressure p [Pa]
REAL(r8), INTENT(out) :: T_out(nr, nz) !< Marker T
CLASS(oft_mesh), POINTER :: mesh
INTEGER(i4) :: i, j, cell, ierr
REAL(r8) :: r_min, r_max, z_min, z_max, R_pt, Z_pt, phi_pt, pt(3)
REAL(r8) :: f(4), fmin, fmax, gop_tmp(3,4), vol_tmp, Bv(3), pv(1), Tv(1)
REAL(r8) :: cp, sp, B_R, B_phi, B_Z, inv_w
REAL(r8), ALLOCATABLE :: out_loc(:,:,:), out_glob(:,:,:)
DEBUG_STACK_PUSH
mesh => ml_mesh%mesh
r_min = 1.0d30; r_max = -1.0d30
z_min = 1.0d30; z_max = -1.0d30
DO i = 1, mesh%np
  CALL equil_cyl_coords(mesh%r(:, i), taxis, R_pt, phi_pt, Z_pt)
  r_min = MIN(r_min, R_pt); r_max = MAX(r_max, R_pt)
  z_min = MIN(z_min, Z_pt); z_max = MAX(z_max, Z_pt)
END DO
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(MPI_IN_PLACE, r_min, 1, OFT_MPI_R8, MPI_MIN, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(MPI_IN_PLACE, r_max, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(MPI_IN_PLACE, z_min, 1, OFT_MPI_R8, MPI_MIN, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(MPI_IN_PLACE, z_max, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#endif
DO i = 1, nr
  R_out(i) = r_min + (r_max - r_min) * REAL(i - 1, r8) / REAL(MAX(nr - 1, 1), r8)
END DO
DO j = 1, nz
  IF(nz == 1)THEN
    Z_out(j) = z_chord
  ELSE
    Z_out(j) = z_min + (z_max - z_min) * REAL(j - 1, r8) / REAL(nz - 1, r8)
  END IF
END DO
cp = COS(phi_plane); sp = SIN(phi_plane)
ALLOCATE(out_loc(6, nr, nz), out_glob(6, nr, nz))
out_loc = 0.0_r8
!$omp parallel do default(shared) private(i,j,R_pt,Z_pt,pt,cell,f,fmin,fmax,gop_tmp,vol_tmp,Bv,pv,Tv,B_R,B_phi,B_Z) schedule(dynamic,1)
DO j = 1, nz
  Z_pt = Z_out(j)
  cell = 0
  DO i = 1, nr
    R_pt = R_out(i)
    pt = equil_mesh_pt(R_pt, phi_plane, Z_pt, taxis)
    CALL mesh_findcell(mesh, cell, pt, f)
    fmin = MINVAL(f); fmax = MAXVAL(f)
    IF(cell == 0 .OR. fmin < -1.0d-2 .OR. fmax > 1.0_r8 + 1.0d-2)THEN
      cell = 0
      CALL mesh_findcell2(mesh, cell, pt, 24, f)
      fmin = MINVAL(f); fmax = MAXVAL(f)
    END IF
    IF(cell > 0 .AND. fmin >= -1.0d-2 .AND. fmax <= 1.0_r8 + 1.0d-2)THEN
      CALL mesh%jacobian(cell, f, gop_tmp, vol_tmp)
      CALL B_interp%interp(cell, f, gop_tmp, Bv)
      CALL p_interp%interp(cell, f, gop_tmp, pv)
      CALL T_interp%interp(cell, f, gop_tmp, Tv)
      SELECT CASE(taxis)
        CASE(1)
          B_Z   = Bv(1)
          B_R   = Bv(2) * cp + Bv(3) * sp
          B_phi = -Bv(2) * sp + Bv(3) * cp
        CASE(2)
          B_Z   = Bv(2)
          B_R   = Bv(3) * cp + Bv(1) * sp
          B_phi = -Bv(3) * sp + Bv(1) * cp
        CASE DEFAULT
          B_Z   = Bv(3)
          B_R   = Bv(1) * cp + Bv(2) * sp
          B_phi = -Bv(1) * sp + Bv(2) * cp
      END SELECT
      out_loc(1, i, j) = 1.0_r8
      out_loc(2, i, j) = B_R
      out_loc(3, i, j) = B_phi
      out_loc(4, i, j) = B_Z
      out_loc(5, i, j) = pv(1)
      out_loc(6, i, j) = Tv(1)
    END IF
  END DO
END DO
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(out_loc, out_glob, 6 * nr * nz, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
out_glob = out_loc
#endif
DO j = 1, nz
  DO i = 1, nr
    IF(out_glob(1, i, j) > 0.5_r8)THEN
      inv_w = 1.0_r8 / out_glob(1, i, j)
      inside_out(i, j) = 1_i4
      BR_out(i, j)     = out_glob(2, i, j) * inv_w
      Bphi_out(i, j)   = out_glob(3, i, j) * inv_w
      BZ_out(i, j)     = out_glob(4, i, j) * inv_w
      p_out(i, j)      = out_glob(5, i, j) * inv_w
      T_out(i, j)      = out_glob(6, i, j) * inv_w
    ELSE
      inside_out(i, j) = 0_i4
      BR_out(i, j)     = 0.0_r8
      Bphi_out(i, j)   = 0.0_r8
      BZ_out(i, j)     = 0.0_r8
      p_out(i, j)      = 0.0_r8
      T_out(i, j)      = 0.0_r8
    END IF
  END DO
END DO
DEALLOCATE(out_loc, out_glob)
DEBUG_STACK_POP
END SUBROUTINE equil_eval_poloidal_grid
!------------------------------------------------------------------------------
!> Evaluate exact FE cylindrical field (B_R, B_phi, B_Z), pressure p, and marker T
!! on a uniform 2D poloidal (R, Z) grid (or 1D midplane chord when nz == 1) at phi_plane
!------------------------------------------------------------------------------
SUBROUTINE equil_dump_poloidal_grid(ml_mesh, B_interp, p_interp, T_interp, taxis, &
    phi_plane, nr, nz, filename, z_chord)
TYPE(multigrid_mesh), TARGET, INTENT(inout) :: ml_mesh
CLASS(fem_interp), INTENT(inout) :: B_interp, p_interp, T_interp
INTEGER(i4), INTENT(in) :: taxis, nr, nz
REAL(r8), INTENT(in) :: phi_plane
CHARACTER(LEN=*), INTENT(in) :: filename
REAL(r8), OPTIONAL, INTENT(in) :: z_chord
INTEGER(i4) :: i, j, io_unit
REAL(r8) :: z_mid
INTEGER(i4), ALLOCATABLE :: inside_arr(:,:)
REAL(r8), ALLOCATABLE :: R_arr(:), Z_arr(:), BR_arr(:,:), Bphi_arr(:,:), BZ_arr(:,:), p_arr(:,:), T_arr(:,:)
z_mid = 0.0_r8
IF(PRESENT(z_chord))z_mid = z_chord
ALLOCATE(R_arr(nr), Z_arr(nz), inside_arr(nr, nz))
ALLOCATE(BR_arr(nr, nz), Bphi_arr(nr, nz), BZ_arr(nr, nz), p_arr(nr, nz), T_arr(nr, nz))
CALL equil_eval_poloidal_grid(ml_mesh, B_interp, p_interp, T_interp, taxis, &
  phi_plane, nr, nz, z_mid, R_arr, Z_arr, inside_arr, BR_arr, Bphi_arr, BZ_arr, p_arr, T_arr)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='REPLACE')
  WRITE(io_unit, '(A,2I6,4ES16.7)') '# nr nz r_min r_max z_min z_max: ', &
    nr, nz, R_arr(1), R_arr(nr), Z_arr(1), Z_arr(nz)
  WRITE(io_unit, '(A)') '# R[m]  Z[m]  inside  B_R[T]  B_phi[T]  B_Z[T]  p[Pa]  T'
  DO j = 1, nz
    DO i = 1, nr
      WRITE(io_unit, '(2ES16.7,I3,5ES16.7)') R_arr(i), Z_arr(j), inside_arr(i, j), &
        BR_arr(i, j), Bphi_arr(i, j), BZ_arr(i, j), p_arr(i, j), T_arr(i, j)
    END DO
  END DO
  CLOSE(io_unit)
END IF
DEALLOCATE(R_arr, Z_arr, inside_arr, BR_arr, Bphi_arr, BZ_arr, p_arr, T_arr)
END SUBROUTINE equil_dump_poloidal_grid
!------------------------------------------------------------------------------
!> Dump cylindrical 3D magnetic field and pressure on a fixed (R, Z, phi) box
!! across one field period to an unformatted stream binary file for exact
!! cross-mesh 3D L2 self-convergence comparisons.
!------------------------------------------------------------------------------
SUBROUTINE equil_dump_b3d_grid(ml_mesh, B_interp, p_interp, taxis, nfp, &
    nr, nz, nphi, r_bounds, filename)
TYPE(multigrid_mesh), TARGET, INTENT(inout) :: ml_mesh
CLASS(fem_interp), INTENT(inout) :: B_interp, p_interp
INTEGER(i4), INTENT(in) :: taxis, nfp, nr, nz, nphi
REAL(r8), INTENT(in) :: r_bounds(4)
CHARACTER(LEN=*), INTENT(in) :: filename
CLASS(oft_mesh), POINTER :: mesh
INTEGER(i4) :: i, j, k, cell, io_unit, ierr
REAL(r8) :: r_min, r_max, z_min, z_max, R_pt, Z_pt, phi_pt, dphi, pt(3)
REAL(r8) :: f(4), fmin, fmax, gop_tmp(3,4), vol_tmp, Bv(3), pv(1)
REAL(r8) :: phi_use, cp, sp, B_R, B_phi, B_Z
REAL(r8), ALLOCATABLE :: out_loc(:,:,:,:), out_glob(:,:,:,:)
DEBUG_STACK_PUSH
mesh => ml_mesh%mesh
r_min = r_bounds(1); r_max = r_bounds(2)
z_min = r_bounds(3); z_max = r_bounds(4)
dphi = 2.0_r8 * pi / REAL(MAX(nfp, 1_i4), r8)
ALLOCATE(out_loc(5, nr, nz, nphi), out_glob(5, nr, nz, nphi))
out_loc = 0.0_r8
!$omp parallel do default(shared) private(i,j,k,R_pt,Z_pt,phi_pt,phi_use,cp,sp,pt,cell,f,fmin,fmax,gop_tmp,vol_tmp,Bv,pv,B_R,B_phi,B_Z) schedule(dynamic,1)
DO k = 1, nphi
  phi_pt = REAL(k - 1, r8) * dphi / REAL(MAX(nphi, 1_i4), r8)
  DO j = 1, nz
    Z_pt = z_min + (z_max - z_min) * REAL(j - 1, r8) / REAL(MAX(nz - 1, 1_i4), r8)
    cell = 0
    DO i = 1, nr
      R_pt = r_min + (r_max - r_min) * REAL(i - 1, r8) / REAL(MAX(nr - 1, 1_i4), r8)
      phi_use = phi_pt
      pt = equil_mesh_pt(R_pt, phi_use, Z_pt, taxis)
      CALL mesh_findcell(mesh, cell, pt, f)
      fmin = MINVAL(f); fmax = MAXVAL(f)
      IF(cell == 0 .OR. fmin < -1.0d-2 .OR. fmax > 1.0_r8 + 1.0d-2)THEN
        cell = 0
        CALL mesh_findcell2(mesh, cell, pt, 24, f)
        fmin = MINVAL(f); fmax = MAXVAL(f)
      END IF
      IF(cell == 0 .OR. fmin < -1.0d-2 .OR. fmax > 1.0_r8 + 1.0d-2)THEN
        phi_use = phi_pt - dphi
        pt = equil_mesh_pt(R_pt, phi_use, Z_pt, taxis)
        cell = 0
        CALL mesh_findcell2(mesh, cell, pt, 24, f)
        fmin = MINVAL(f); fmax = MAXVAL(f)
      END IF
      IF(cell > 0 .AND. fmin >= -1.0d-2 .AND. fmax <= 1.0_r8 + 1.0d-2)THEN
        cp = COS(phi_use); sp = SIN(phi_use)
        CALL mesh%jacobian(cell, f, gop_tmp, vol_tmp)
        CALL B_interp%interp(cell, f, gop_tmp, Bv)
        CALL p_interp%interp(cell, f, gop_tmp, pv)
        SELECT CASE(taxis)
          CASE(1)
            B_Z   = Bv(1)
            B_R   = Bv(2) * cp + Bv(3) * sp
            B_phi = -Bv(2) * sp + Bv(3) * cp
          CASE(2)
            B_Z   = Bv(2)
            B_R   = Bv(3) * cp + Bv(1) * sp
            B_phi = -Bv(3) * sp + Bv(1) * cp
          CASE DEFAULT
            B_Z   = Bv(3)
            B_R   = Bv(1) * cp + Bv(2) * sp
            B_phi = -Bv(1) * sp + Bv(2) * cp
        END SELECT
        out_loc(1, i, j, k) = 1.0_r8
        out_loc(2, i, j, k) = B_R
        out_loc(3, i, j, k) = B_phi
        out_loc(4, i, j, k) = B_Z
        out_loc(5, i, j, k) = pv(1)
      END IF
    END DO
  END DO
END DO
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(out_loc, out_glob, 5 * nr * nz * nphi, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
out_glob = out_loc
#endif
IF(oft_env%head_proc)THEN
  DO k = 1, nphi
    DO j = 1, nz
      DO i = 1, nr
        IF(out_glob(1, i, j, k) > 0.5_r8)THEN
          out_glob(2:5, i, j, k) = out_glob(2:5, i, j, k) / out_glob(1, i, j, k)
          out_glob(1, i, j, k) = 1.0_r8
        ELSE
          out_glob(:, i, j, k) = 0.0_r8
        END IF
      END DO
    END DO
  END DO
  OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='REPLACE', ACCESS='STREAM', FORM='UNFORMATTED')
  WRITE(io_unit) nfp, nr, nz, nphi, r_min, r_max, z_min, z_max
  WRITE(io_unit) out_glob(1, :, :, :)
  WRITE(io_unit) out_glob(2, :, :, :)
  WRITE(io_unit) out_glob(3, :, :, :)
  WRITE(io_unit) out_glob(4, :, :, :)
  WRITE(io_unit) out_glob(5, :, :, :)
  CLOSE(io_unit)
END IF
DEALLOCATE(out_loc, out_glob)
DEBUG_STACK_POP
END SUBROUTINE equil_dump_b3d_grid
!------------------------------------------------------------------------------
!> Assemble and cache the SPD anisotropic conduction operator \f$ A_T(\mathbf{B}^*) \f$
!! and smooth source derivative \f$ Q'(u^*)/T_{\mathrm{scale}} \f$ for fast
!! coupled tangent solves (ET-1).
!------------------------------------------------------------------------------
SUBROUTINE equil_dp_tan_setup(dt_st, ml_lag, B_interp, T_vec, perp_ratio, T_scale_ref, q_coef)
TYPE(equil_dp_tan_state), INTENT(inout) :: dt_st !< Conduction tangent state container
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_lag !< Scalar Lagrange ML FE rep
CLASS(fem_interp), INTENT(inout) :: B_interp !< Converged equilibrium magnetic field interpolator
CLASS(oft_vector), INTENT(inout) :: T_vec !< Converged equilibrium marker field T*(x)
REAL(r8), INTENT(in) :: perp_ratio !< Anisotropic ratio kappa_perp / kappa_par
REAL(r8), INTENT(in) :: T_scale_ref !< Smooth source normalization T_scale (SP-5)
REAL(r8), INTENT(in) :: q_coef(4) !< Polynomial source coefficients Q(u) = sum_{m=1}^4 q_coef(m) u^m
CLASS(oft_afem_type), POINTER :: lag_rep
REAL(r8), POINTER :: tvals(:)
REAL(r8) :: u_raw, u_sq, u_pos, du_pos
INTEGER(i4) :: i
DEBUG_STACK_PUSH
IF(dt_st%initialized)CALL equil_dp_tan_delete(dt_st)
lag_rep => ml_lag%current_level
dt_st%perp_ratio = perp_ratio
dt_st%T_scale_ref = MAX(T_scale_ref, 1.0d-30)
dt_st%q_coef = q_coef
NULLIFY(dt_st%pdop, dt_st%mop, dt_st%cg_sol, dt_st%bj_pre, tvals)
CALL oft_lag_getmop(lag_rep, dt_st%mop, 'none')
CALL oft_lag_getpdop(lag_rep, dt_st%pdop, B_interp, 'list', perp=perp_ratio, be_flag=lag_rep%global%gbe)
CALL create_cg_solver(dt_st%cg_sol)
CALL create_bjacobi_pre(dt_st%bj_pre, 1)
dt_st%cg_sol%A => dt_st%pdop
dt_st%bj_pre%A => dt_st%pdop
dt_st%cg_sol%pre => dt_st%bj_pre
dt_st%cg_sol%its = 10000
dt_st%cg_sol%rtol = 1.0d-11
dt_st%cg_sol%pm = .FALSE.
!--- Precompute nodal derivative dQ/dT = Q'(u_pos) * (du_pos/du_raw) / T_scale_ref
ALLOCATE(dt_st%dq_du(lag_rep%ne))
CALL T_vec%get_local(tvals)
DO i = 1, lag_rep%ne
  u_raw = tvals(i) / dt_st%T_scale_ref
  u_sq = SQRT(u_raw * u_raw + 1.0d-8)
  u_pos = 0.5_r8 * (u_raw + u_sq)
  du_pos = 0.5_r8 * (1.0_r8 + u_raw / u_sq)
  dt_st%dq_du(i) = (q_coef(1) + 2.0_r8*q_coef(2)*u_pos + 3.0_r8*q_coef(3)*(u_pos**2) &
    + 4.0_r8*q_coef(4)*(u_pos**3)) * du_pos / dt_st%T_scale_ref
END DO
DEALLOCATE(tvals)
dt_st%initialized = .TRUE.
DEBUG_STACK_POP
END SUBROUTINE equil_dp_tan_setup
!------------------------------------------------------------------------------
!> Compute exact linearized marker and pressure responses \f$ (\delta T, \delta p) \f$
!! to a magnetic field perturbation \f$ \delta\mathbf{B} \f$ via the analytical
!! Frechet derivative of \f$ A_T(\mathbf{B}) \f$ (reusing cached \f$ A_T(\mathbf{B}^*) \f$).
!------------------------------------------------------------------------------
SUBROUTINE equil_dp_tan_apply(dt_st, ml_lag, B_interp, dB_interp, T_vec, p_vec, dp_out, dT_out, fixed_source)
TYPE(equil_dp_tan_state), INTENT(inout) :: dt_st !< Conduction tangent state container
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_lag !< Scalar Lagrange ML FE rep
CLASS(fem_interp), INTENT(inout) :: B_interp !< Converged equilibrium magnetic field B*
CLASS(fem_interp), INTENT(inout) :: dB_interp !< Magnetic field perturbation delta_B
CLASS(oft_vector), TARGET, INTENT(inout) :: T_vec !< Converged equilibrium marker T*
CLASS(oft_vector), TARGET, INTENT(inout) :: p_vec !< Converged equilibrium pressure p*
CLASS(oft_vector), INTENT(inout) :: dp_out !< Linearized pressure response delta_p [Pa]
CLASS(oft_vector), OPTIONAL, INTENT(inout) :: dT_out !< Optional linearized marker response delta_T
LOGICAL, OPTIONAL, INTENT(in) :: fixed_source !< Hold Q(u*) spatially fixed (omit Q'(u*) dT term)?
CLASS(oft_scalar_fem), POINTER :: lag_s
CLASS(oft_vector), POINTER :: rhs_T, rhs_p, dT_loc, q_src, mq_src
TYPE(oft_lag_ginterp) :: gT_fe, gp_fe
INTEGER(i4) :: i, m, jr
INTEGER(i4), ALLOCATABLE :: j_loc(:)
REAL(r8), ALLOCATABLE :: gop(:,:), rT_loc(:), rp_loc(:)
REAL(r8), POINTER, CONTIGUOUS :: rvals(:)
REAL(r8), POINTER :: tv(:), qv(:)
REAL(r8) :: goptmp(3,4), vol, det, Bv(3), dBv(3), bmag, bhat(3), dbhat(3)
REAL(r8) :: gTv(3), gpv(3), fT(3), fp(3), par_diff, rhs_norm
LOGICAL :: curved, do_fixed
DEBUG_STACK_PUSH
IF(.NOT.dt_st%initialized)CALL oft_abort("Call equil_dp_tan_setup before equil_dp_tan_apply", &
  "equil_dp_tan_apply", __FILE__)
IF(.NOT.oft_3D_lagrange_cast(lag_s, ml_lag%current_level)) &
  CALL oft_abort("Invalid Lagrange FE", "equil_dp_tan_apply", __FILE__)
do_fixed = .FALSE.
IF(PRESENT(fixed_source))do_fixed = fixed_source
par_diff = 1.0_r8 - dt_st%perp_ratio
gT_fe%u => T_vec; CALL gT_fe%setup(lag_s)
gp_fe%u => p_vec; CALL gp_fe%setup(lag_s)
ALLOCATE(rT_loc(lag_s%ne), rp_loc(lag_s%ne))
rT_loc = 0.0_r8; rp_loc = 0.0_r8
!$omp parallel private(i,m,jr,j_loc,gop,curved,goptmp,vol,det,Bv,dBv,bmag,bhat,dbhat,gTv,gpv,fT,fp)
ALLOCATE(j_loc(lag_s%nce), gop(3, lag_s%nce))
!$omp do schedule(guided)
DO i = 1, lag_s%mesh%nc
  CALL lag_s%ncdofs(i, j_loc)
  curved = cell_is_curved(lag_s%mesh, i)
  DO m = 1, lag_s%quad%np
    IF(curved .OR. m == 1)CALL lag_s%mesh%jacobian(i, lag_s%quad%pts(:,m), goptmp, vol)
    det = vol * lag_s%quad%wts(m)
    CALL B_interp%interp(i, lag_s%quad%pts(:,m), goptmp, Bv)
    bmag = SQRT(DOT_PRODUCT(Bv, Bv))
    IF(bmag < 1.0d-14)CYCLE
    bhat = Bv / bmag
    CALL dB_interp%interp(i, lag_s%quad%pts(:,m), goptmp, dBv)
    dbhat = (dBv - DOT_PRODUCT(bhat, dBv) * bhat) / bmag
    CALL gT_fe%interp(i, lag_s%quad%pts(:,m), goptmp, gTv)
    CALL gp_fe%interp(i, lag_s%quad%pts(:,m), goptmp, gpv)
    fT = -par_diff * (DOT_PRODUCT(dbhat, gTv) * bhat + DOT_PRODUCT(bhat, gTv) * dbhat) * det
    fp = -par_diff * (DOT_PRODUCT(dbhat, gpv) * bhat + DOT_PRODUCT(bhat, gpv) * dbhat) * det
    CALL oft_lag_geval_all(lag_s, i, lag_s%quad%pts(:,m), gop, goptmp)
    DO jr = 1, lag_s%nce
      !$omp atomic
      rT_loc(j_loc(jr)) = rT_loc(j_loc(jr)) + DOT_PRODUCT(gop(:,jr), fT)
      !$omp atomic
      rp_loc(j_loc(jr)) = rp_loc(j_loc(jr)) + DOT_PRODUCT(gop(:,jr), fp)
    END DO
  END DO
END DO
DEALLOCATE(j_loc, gop)
!$omp end parallel
CALL gT_fe%delete(); CALL gp_fe%delete()
NULLIFY(rhs_T, rhs_p, dT_loc, q_src, mq_src, rvals, tv, qv)
CALL ml_lag%vec_create(rhs_T)
CALL ml_lag%vec_create(rhs_p)
CALL ml_lag%vec_create(dT_loc)
CALL ml_lag%vec_create(q_src)
CALL ml_lag%vec_create(mq_src)
!--- Assemble rhs_T and rhs_p with seam stitch + Dirichlet zeroing
CALL rhs_T%set(0.0_r8)
CALL rhs_T%borrow_local(rvals, OFT_ACCESS_ACCUMULATE)
rvals = rT_loc
CALL rhs_T%release_local(rvals, OFT_ACCESS_ACCUMULATE, .TRUE.)
CALL rhs_T%get_local(rvals)
DO i = 1, lag_s%ne
  IF(lag_s%global%gbe(i))rvals(i) = 0.0_r8
END DO
CALL rhs_T%restore_local(rvals); DEALLOCATE(rvals)
CALL rhs_p%set(0.0_r8)
CALL rhs_p%borrow_local(rvals, OFT_ACCESS_ACCUMULATE)
rvals = rp_loc
CALL rhs_p%release_local(rvals, OFT_ACCESS_ACCUMULATE, .TRUE.)
!--- Step 1: Solve A_T(B*) dT = -dA_T[dB] T*
rhs_norm = SQRT(MAX(rhs_T%dot(rhs_T), 0.0_r8))
CALL dT_loc%set(0.0_r8)
IF(rhs_norm > 1.0d-30)THEN
  dt_st%cg_sol%atol = MAX(1.0d-11 * rhs_norm, 1.0d-15)
  CALL dt_st%cg_sol%apply(dT_loc, rhs_T)
END IF
IF(PRESENT(dT_out))CALL dT_out%add(0.0_r8, 1.0_r8, dT_loc)
!--- Step 2: Add smooth source chain-rule term +M*(Q'(u*) dT / T_scale) unless fixed_source=T
IF(.NOT.do_fixed)THEN
  CALL dT_loc%get_local(tv)
  CALL q_src%get_local(qv)
  DO i = 1, lag_s%ne
    qv(i) = dt_st%dq_du(i) * tv(i)
  END DO
  CALL q_src%restore_local(qv)
  DEALLOCATE(tv, qv)
  CALL dt_st%mop%apply(q_src, mq_src)
  CALL rhs_p%add(1.0_r8, 1.0_r8, mq_src)
END IF
CALL rhs_p%get_local(rvals)
DO i = 1, lag_s%ne
  IF(lag_s%global%gbe(i))rvals(i) = 0.0_r8
END DO
CALL rhs_p%restore_local(rvals); DEALLOCATE(rvals)
!--- Solve A_T(B*) dp = rhs_p
rhs_norm = SQRT(MAX(rhs_p%dot(rhs_p), 0.0_r8))
CALL dp_out%set(0.0_r8)
IF(rhs_norm > 1.0d-30)THEN
  dt_st%cg_sol%atol = MAX(1.0d-11 * rhs_norm, 1.0d-15)
  CALL dt_st%cg_sol%apply(dp_out, rhs_p)
END IF
DEALLOCATE(rT_loc, rp_loc)
CALL rhs_T%delete(); DEALLOCATE(rhs_T)
CALL rhs_p%delete(); DEALLOCATE(rhs_p)
CALL dT_loc%delete(); DEALLOCATE(dT_loc)
CALL q_src%delete(); DEALLOCATE(q_src)
CALL mq_src%delete(); DEALLOCATE(mq_src)
DEBUG_STACK_POP
END SUBROUTINE equil_dp_tan_apply
!------------------------------------------------------------------------------
!> Release storage allocated by @ref equil_dp_tan_setup
!------------------------------------------------------------------------------
SUBROUTINE equil_dp_tan_delete(dt_st)
TYPE(equil_dp_tan_state), INTENT(inout) :: dt_st !< Conduction tangent state container
DEBUG_STACK_PUSH
IF(.NOT.dt_st%initialized)THEN
  DEBUG_STACK_POP
  RETURN
END IF
IF(ASSOCIATED(dt_st%cg_sol))THEN
  CALL dt_st%cg_sol%delete(); DEALLOCATE(dt_st%cg_sol)
END IF
IF(ASSOCIATED(dt_st%bj_pre))THEN
  CALL dt_st%bj_pre%delete(); DEALLOCATE(dt_st%bj_pre)
END IF
IF(ASSOCIATED(dt_st%pdop))THEN
  CALL dt_st%pdop%delete(); DEALLOCATE(dt_st%pdop)
END IF
IF(ASSOCIATED(dt_st%mop))THEN
  CALL dt_st%mop%delete(); DEALLOCATE(dt_st%mop)
END IF
IF(ALLOCATED(dt_st%dq_du))DEALLOCATE(dt_st%dq_du)
dt_st%initialized = .FALSE.
DEBUG_STACK_POP
END SUBROUTINE equil_dp_tan_delete
!------------------------------------------------------------------------------
!> Compute exact fixed anisotropic conduction RHS \f$ \mathbf{b}_Q = A_T(\mathbf{B})\,p \f$
!! (with boundary rows zeroed) so \f$ A_T(\mathbf{B}^*)\,p^* = \mathbf{b}_Q \f$ reproduces
!! \f$ p^* \f$ to machine precision (ET-1v / ET-2).
!------------------------------------------------------------------------------
SUBROUTINE equil_eval_pdop_rhs(ml_lag, B_interp, p_vec, perp_ratio, rhs_out)
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_lag
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(oft_vector), INTENT(inout) :: p_vec, rhs_out
REAL(r8), INTENT(in) :: perp_ratio
CLASS(oft_matrix), POINTER :: pdop
CLASS(oft_afem_type), POINTER :: lag_rep
REAL(r8), POINTER :: rvals(:)
INTEGER(i4) :: i
DEBUG_STACK_PUSH
lag_rep => ml_lag%current_level
NULLIFY(pdop, rvals)
CALL oft_lag_getpdop(lag_rep, pdop, B_interp, 'list', perp=perp_ratio, be_flag=lag_rep%global%gbe)
CALL pdop%apply(p_vec, rhs_out)
CALL rhs_out%get_local(rvals)
DO i = 1, lag_rep%ne
  IF(lag_rep%global%gbe(i))rvals(i) = 0.0_r8
END DO
CALL rhs_out%restore_local(rvals); DEALLOCATE(rvals)
CALL pdop%delete(); DEALLOCATE(pdop)
DEBUG_STACK_POP
END SUBROUTINE equil_eval_pdop_rhs
!------------------------------------------------------------------------------
!> Solve SPD anisotropic conduction \f$ A_T(\mathbf{B})\,p = \mathbf{b}_Q \f$ with
!! a fixed precomputed RHS vector \f$ \mathbf{b}_Q \f$ (ET-1v / ET-2).
!------------------------------------------------------------------------------
SUBROUTINE equil_solve_fixed_p(ml_lag, B_interp, rhs_fixed, p_vec, perp_ratio, rel_res_out)
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_lag
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(oft_vector), INTENT(inout) :: rhs_fixed, p_vec
REAL(r8), INTENT(in) :: perp_ratio
REAL(r8), OPTIONAL, INTENT(out) :: rel_res_out
CLASS(oft_matrix), POINTER :: pdop
CLASS(oft_afem_type), POINTER :: lag_rep
CLASS(oft_solver), POINTER :: cg_sol, bj_pre
CLASS(oft_vector), POINTER :: rhs_tmp
REAL(r8) :: rhs_norm, res_norm
DEBUG_STACK_PUSH
lag_rep => ml_lag%current_level
NULLIFY(pdop, cg_sol, bj_pre, rhs_tmp)
CALL ml_lag%vec_create(rhs_tmp)
CALL rhs_tmp%add(0.0_r8, 1.0_r8, rhs_fixed)
rhs_norm = SQRT(MAX(rhs_tmp%dot(rhs_tmp), 0.0_r8))
CALL oft_lag_getpdop(lag_rep, pdop, B_interp, 'list', perp=perp_ratio, be_flag=lag_rep%global%gbe)
CALL create_cg_solver(cg_sol)
CALL create_bjacobi_pre(bj_pre, 1)
cg_sol%A => pdop; bj_pre%A => pdop; cg_sol%pre => bj_pre
cg_sol%its = 10000
cg_sol%atol = MAX(1.0d-11 * rhs_norm, 1.0d-15)
cg_sol%rtol = 1.0d-11
cg_sol%pm = .FALSE.
CALL cg_sol%apply(p_vec, rhs_tmp)
res_norm = SQRT(MAX(rhs_tmp%dot(rhs_tmp), 0.0_r8))
IF(PRESENT(rel_res_out))rel_res_out = res_norm / MAX(rhs_norm, 1.0d-30)
CALL cg_sol%delete(); DEALLOCATE(cg_sol)
CALL bj_pre%delete(); DEALLOCATE(bj_pre)
CALL pdop%delete(); DEALLOCATE(pdop)
CALL rhs_tmp%delete(); DEALLOCATE(rhs_tmp)
DEBUG_STACK_POP
END SUBROUTINE equil_solve_fixed_p
!------------------------------------------------------------------------------
!> Build and project gradient-masked pressure profile \f$ p_{\mathrm{eff}}(s_V(T)) \f$
!!
!! Preserves the reference pressure gradient \f$ dp_{\mathrm{ref}}/ds_V \f$ on nested
!! flux surfaces where the 3D anisotropic marker maintains an O(1) flux-corrected
!! gradient \f$ f_{\mathrm{nest}}(s_V) = s_V |dT_{\mathrm{norm}}/ds_V| \f$, while
!! smoothly masking \f$ w_{\mathrm{nested}}(s_V) \to 0 \f$ across islands and
!! stochastic edge layers so \f$ dp_{\mathrm{eff}}/dT \propto |dT/ds_V|^3 \to 0 \f$
!! without quantile derivative amplification (M7.5).
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!> Build fast trace-free normalized toroidal flux CDF s_Phi(s_T) on nhist bins
!!
!! Accumulates physical toroidal flux \f$ \Phi_{\mathrm{tor}}(T_0) =
!! (N_{\mathrm{fp}}/2\pi) \int_{\Omega(T_0)} (B_\phi / R)\,dV \f$ via OpenMP
!! volume quadrature with zero field-line tracing (< 5 ms).
!------------------------------------------------------------------------------
SUBROUTINE build_phi_cdf_of_T(mesh, lag_rep, B_interp, T_vec, T_max, T_wall, &
    taxis, nfp, qord, nhist, sPhi_of_sT, Phi_tot_out)
CLASS(oft_mesh), INTENT(in) :: mesh
CLASS(oft_afem_type), INTENT(inout) :: lag_rep
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(oft_vector), TARGET, INTENT(inout) :: T_vec
REAL(r8), INTENT(in) :: T_max, T_wall
INTEGER(i4), INTENT(in) :: taxis, nfp, qord, nhist
REAL(r8), INTENT(out) :: sPhi_of_sT(0:nhist)
REAL(r8), OPTIONAL, INTENT(out) :: Phi_tot_out
INTEGER(i4) :: i, m, b, ierr
REAL(r8) :: det, vol, goptmp(3,4), pt(3), gphi(3), Bval(3), Tval(1), s_loc, dphi_per, phi_tot
REAL(r8), ALLOCATABLE :: h_loc(:), h_glob(:), h_thr(:)
TYPE(oft_lag_rinterp) :: T_rloc
TYPE(oft_quad_type) :: quad
LOGICAL :: curved
DEBUG_STACK_PUSH
ALLOCATE(h_loc(nhist), h_glob(nhist))
h_loc = 0.0_r8
dphi_per = 2.0_r8 * pi / REAL(MAX(nfp, 1_i4), r8)
T_rloc%u => T_vec
CALL T_rloc%setup(lag_rep)
CALL mesh%quad_rule(qord, quad)
!$omp parallel default(shared) private(i,m,b,curved,goptmp,vol,det,pt,gphi,Bval,Tval,s_loc,h_thr)
ALLOCATE(h_thr(nhist))
h_thr = 0.0_r8
!$omp do schedule(guided)
DO i = 1, mesh%nc
  curved = cell_is_curved(mesh, i)
  IF(.NOT.curved)CALL mesh%jacobian(i, quad%pts(:,1), goptmp, vol)
  DO m = 1, quad%np
    IF(curved)CALL mesh%jacobian(i, quad%pts(:,m), goptmp, vol)
    det = vol * quad%wts(m)
    pt = mesh%log2phys(i, quad%pts(:,m))
    gphi = equil_grad_phi(pt, taxis)
    CALL B_interp%interp(i, quad%pts(:,m), goptmp, Bval)
    CALL T_rloc%interp(i, quad%pts(:,m), goptmp, Tval)
    s_loc = 1.0_r8 - (Tval(1) - T_wall) / MAX(T_max - T_wall, 1.0d-30)
    s_loc = MIN(MAX(s_loc, 0.0_r8), 1.0_r8)
    b = MIN(MAX(INT(FLOOR(s_loc * REAL(nhist, r8)), i4) + 1_i4, 1_i4), nhist)
    h_thr(b) = h_thr(b) + DOT_PRODUCT(Bval, gphi) * det / dphi_per
  END DO
END DO
!$omp end do
!$omp critical(phi_cdf_hist)
h_loc = h_loc + h_thr
!$omp end critical(phi_cdf_hist)
DEALLOCATE(h_thr)
!$omp end parallel
CALL quad%delete()
CALL T_rloc%delete()
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(h_loc, h_glob, nhist, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
h_glob = h_loc
#endif
sPhi_of_sT(0) = 0.0_r8
DO b = 1, nhist
  sPhi_of_sT(b) = sPhi_of_sT(b - 1) + h_glob(b)
END DO
phi_tot = sPhi_of_sT(nhist)
IF(PRESENT(Phi_tot_out))Phi_tot_out = phi_tot
IF(ABS(phi_tot) > 1.0d-30)THEN
  sPhi_of_sT = ABS(sPhi_of_sT) / ABS(phi_tot)
ELSE
  DO b = 0, nhist
    sPhi_of_sT(b) = REAL(b, r8) / REAL(nhist, r8)
  END DO
END IF
!--- Enforce strict monotonicity against tiny signed noise
sPhi_of_sT(0) = 0.0_r8
DO b = 1, nhist
  sPhi_of_sT(b) = MIN(MAX(sPhi_of_sT(b), sPhi_of_sT(b - 1)), 1.0_r8)
END DO
sPhi_of_sT(nhist) = 1.0_r8
DEALLOCATE(h_loc, h_glob)
DEBUG_STACK_POP
END SUBROUTINE build_phi_cdf_of_T
!------------------------------------------------------------------------------
!> Assemble SPD 3D anisotropic conduction matrix with constant perpendicular
!! diffusivity \f$ \kappa_\perp = \texttt{perp\_ratio} \f$ via batched BLAS DSYRK
!!
!! Drop-in accelerated replacement for \ref oft_lag_operators::oft_lag_getpdop
!! on both hexahedral and tetrahedral scalar Lagrange spaces.
!------------------------------------------------------------------------------
SUBROUTINE assemble_const_pdop(fe_rep, mat, B_interp, perp_ratio, be_flag)
CLASS(oft_afem_type), TARGET, INTENT(inout) :: fe_rep
CLASS(oft_matrix), POINTER, INTENT(inout) :: mat
CLASS(fem_interp), INTENT(inout) :: B_interp
REAL(r8), INTENT(in) :: perp_ratio
LOGICAL, INTENT(in) :: be_flag(:)
INTEGER(i4) :: i, m, jr, jc, nce, np
INTEGER(i4), ALLOCATABLE :: j(:)
REAL(r8) :: vol, det, goptmp(3,4), B_nodal(3), bnorm, par_diff, perp_diff
REAL(r8) :: w_par, w_perp
REAL(r8), ALLOCATABLE :: gop(:,:), pdop(:,:), A_par(:,:), A_perp(:,:)
LOGICAL :: curved
CLASS(oft_vector), POINTER :: oft_lag_vec
CLASS(oft_scalar_fem), POINTER :: lag_rep
EXTERNAL :: DSYRK
DEBUG_STACK_PUSH
IF(.NOT.oft_3D_lagrange_cast(lag_rep, fe_rep))CALL oft_abort("Incorrect FE type", &
  "assemble_const_pdop", __FILE__)
IF(.NOT.ASSOCIATED(mat))THEN
  CALL lag_rep%mat_create(mat)
ELSE
  CALL mat%zero
END IF
perp_diff = perp_ratio
par_diff = 1.0_r8 - perp_diff
nce = lag_rep%nce
np = lag_rep%quad%np
!$omp parallel private(j,gop,det,pdop,A_par,A_perp,B_nodal,bnorm,w_par,w_perp,curved,goptmp,m,vol,jc,jr)
ALLOCATE(j(nce), gop(3, nce), pdop(nce, nce), A_par(nce, np), A_perp(nce, 3*np))
!$omp do schedule(guided)
DO i = 1, lag_rep%mesh%nc
  CALL lag_rep%ncdofs(i, j)
  curved = cell_is_curved(lag_rep%mesh, i)
  DO m = 1, np
    IF(curved .OR. m == 1)CALL lag_rep%mesh%jacobian(i, lag_rep%quad%pts(:,m), goptmp, vol)
    det = vol * lag_rep%quad%wts(m)
    CALL oft_lag_geval_all(lag_rep, i, lag_rep%quad%pts(:,m), gop, goptmp)
    CALL B_interp%interp(i, lag_rep%quad%pts(:,m), goptmp, B_nodal)
    bnorm = MAX(SQRT(SUM(B_nodal**2)), 1.0d-30)
    B_nodal = B_nodal / bnorm
    w_par = SQRT(MAX(par_diff * det, 0.0_r8))
    w_perp = SQRT(MAX(perp_diff * det, 0.0_r8))
    DO jr = 1, nce
      A_par(jr, m) = w_par * (gop(1, jr)*B_nodal(1) + gop(2, jr)*B_nodal(2) + gop(3, jr)*B_nodal(3))
      A_perp(jr, 3*m - 2) = w_perp * gop(1, jr)
      A_perp(jr, 3*m - 1) = w_perp * gop(2, jr)
      A_perp(jr, 3*m)     = w_perp * gop(3, jr)
    END DO
  END DO
  CALL DSYRK('L', 'N', nce, np, 1.0_r8, A_par, nce, 0.0_r8, pdop, nce)
  CALL DSYRK('L', 'N', nce, 3*np, 1.0_r8, A_perp, nce, 1.0_r8, pdop, nce)
  DO jc = 2, nce
    DO jr = 1, jc - 1
      pdop(jr, jc) = pdop(jc, jr)
    END DO
  END DO
  DO jr = 1, nce
    IF(be_flag(j(jr)))THEN
      pdop(jr, :) = 0.0_r8
      pdop(:, jr) = 0.0_r8
    END IF
  END DO
  CALL mat%atomic_add_values(j, j, pdop, nce, nce)
END DO
DEALLOCATE(j, gop, pdop, A_par, A_perp)
!$omp end parallel
ALLOCATE(pdop(1, 1), j(1))
pdop(1, 1) = 1.0_r8
DO i = 1, lag_rep%ne
  IF(lag_rep%be(i))CYCLE
  IF(.NOT.be_flag(i))CYCLE
  j(1) = i
  CALL mat%add_values(j, j, pdop, 1, 1)
END DO
DO i = 1, lag_rep%nbe
  IF(.NOT.lag_rep%linkage%leo(i))CYCLE
  IF(.NOT.be_flag(lag_rep%lbe(i)))CYCLE
  j(1) = lag_rep%lbe(i)
  CALL mat%add_values(j, j, pdop, 1, 1)
END DO
DEALLOCATE(j, pdop)
CALL lag_rep%vec_create(oft_lag_vec)
CALL mat%assemble(oft_lag_vec)
CALL oft_lag_vec%delete()
DEALLOCATE(oft_lag_vec)
DEBUG_STACK_POP
END SUBROUTINE assemble_const_pdop
!------------------------------------------------------------------------------
!> Assemble SPD 3D anisotropic conduction matrix with spatially varying
!! perpendicular diffusivity \f$ \kappa_\perp(s_\Phi(T_0(\mathbf{x}))) \f$
!------------------------------------------------------------------------------
SUBROUTINE assemble_kperp_pdop(fe_rep, mat, B_interp, T_interp, T_max, T_wall, &
    nhist, sPhi_of_sT, nv, kperp_of_sPhi, be_flag, gamma_of_sPhi, aniso_eps, &
    cache_bhat, cache_sphi, cache_det, cache_goptmp, cache_ready)
CLASS(oft_afem_type), TARGET, INTENT(inout) :: fe_rep
CLASS(oft_matrix), POINTER, INTENT(inout) :: mat
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(fem_interp), INTENT(inout) :: T_interp
REAL(r8), INTENT(in) :: T_max, T_wall
INTEGER(i4), INTENT(in) :: nhist, nv
REAL(r8), INTENT(in) :: sPhi_of_sT(0:nhist), kperp_of_sPhi(0:nv)
LOGICAL, INTENT(in) :: be_flag(:)
REAL(r8), OPTIONAL, INTENT(in) :: gamma_of_sPhi(0:nv)
REAL(r8), OPTIONAL, INTENT(in) :: aniso_eps
REAL(r8), OPTIONAL, INTENT(inout) :: cache_bhat(:,:,:), cache_sphi(:,:), cache_det(:,:), cache_goptmp(:,:,:,:)
LOGICAL, OPTIONAL, INTENT(inout) :: cache_ready
INTEGER(i4) :: i, m, jr, jc, nce, np, ngam
INTEGER(i4), ALLOCATABLE :: j(:)
REAL(r8) :: vol, det, goptmp(3,4), B_nodal(3), bnorm, Tval(1), sT, s_phi, k_perp_q, par_q, gam_q
REAL(r8) :: w_par, w_perp, w_gam, eps_fix, alpha_q
REAL(r8), ALLOCATABLE :: gop(:,:), rop(:), pdop(:,:), A_par(:,:), A_perp(:,:), A_gam(:,:)
LOGICAL :: curved, has_gamma, has_fixed_aniso, use_cache, fill_cache
CLASS(oft_vector), POINTER :: oft_lag_vec
CLASS(oft_scalar_fem), POINTER :: lag_rep
EXTERNAL :: DSYRK
DEBUG_STACK_PUSH
IF(.NOT.oft_3D_lagrange_cast(lag_rep, fe_rep))CALL oft_abort("Incorrect FE type", &
  "assemble_kperp_pdop", __FILE__)
IF(.NOT.ASSOCIATED(mat))THEN
  CALL lag_rep%mat_create(mat)
ELSE
  CALL mat%zero
END IF
has_gamma = PRESENT(gamma_of_sPhi)
has_fixed_aniso = .FALSE.
eps_fix = 0.0_r8
IF(PRESENT(aniso_eps))THEN
  IF(aniso_eps > 0.0_r8)THEN
    has_fixed_aniso = .TRUE.
    eps_fix = aniso_eps
  END IF
END IF
use_cache = .FALSE.
fill_cache = .FALSE.
IF(PRESENT(cache_bhat) .AND. PRESENT(cache_sphi) .AND. PRESENT(cache_det) .AND. &
   PRESENT(cache_goptmp) .AND. PRESENT(cache_ready))THEN
  IF(cache_ready)THEN
    use_cache = .TRUE.
  ELSE
    fill_cache = .TRUE.
  END IF
END IF
nce = lag_rep%nce
np = lag_rep%quad%np
!$omp parallel private(j,gop,rop,det,pdop,A_par,A_perp,A_gam,B_nodal,bnorm,Tval,sT,s_phi,k_perp_q,par_q,gam_q,w_par,w_perp,w_gam,alpha_q,curved,goptmp,m,vol,jc,jr,ngam)
ALLOCATE(j(nce), gop(3, nce), rop(nce), pdop(nce, nce))
ALLOCATE(A_par(nce, np), A_perp(nce, 3*np))
IF(has_gamma)ALLOCATE(A_gam(nce, np))
!$omp do schedule(guided)
DO i = 1, lag_rep%mesh%nc
  CALL lag_rep%ncdofs(i, j)
  curved = cell_is_curved(lag_rep%mesh, i)
  ngam = 0_i4
  DO m = 1, np
    IF(use_cache)THEN
      goptmp = cache_goptmp(:, :, m, i)
      det = cache_det(m, i)
      B_nodal = cache_bhat(:, m, i)
      s_phi = cache_sphi(m, i)
      CALL oft_lag_geval_all(lag_rep, i, lag_rep%quad%pts(:,m), gop, goptmp)
    ELSE
      IF(curved .OR. m == 1)CALL lag_rep%mesh%jacobian(i, lag_rep%quad%pts(:,m), goptmp, vol)
      det = vol * lag_rep%quad%wts(m)
      CALL oft_lag_geval_all(lag_rep, i, lag_rep%quad%pts(:,m), gop, goptmp)
      CALL B_interp%interp(i, lag_rep%quad%pts(:,m), goptmp, B_nodal)
      bnorm = MAX(SQRT(SUM(B_nodal**2)), 1.0d-30)
      B_nodal = B_nodal / bnorm
      CALL T_interp%interp(i, lag_rep%quad%pts(:,m), goptmp, Tval)
      sT = MIN(MAX(1.0_r8 - (Tval(1) - T_wall) / MAX(T_max - T_wall, 1.0d-30), 0.0_r8), 1.0_r8)
      s_phi = eval_1d_uniform(nhist, sPhi_of_sT, sT)
      IF(fill_cache)THEN
        cache_goptmp(:, :, m, i) = goptmp
        cache_det(m, i) = det
        cache_bhat(:, m, i) = B_nodal
        cache_sphi(m, i) = s_phi
      END IF
    END IF
    k_perp_q = eval_1d_uniform(nv, kperp_of_sPhi, s_phi)
    IF(has_fixed_aniso)THEN
      alpha_q = k_perp_q / eps_fix
      par_q = alpha_q * (1.0_r8 - eps_fix)
    ELSE
      par_q = 1.0_r8 - k_perp_q
    END IF
    w_par = SQRT(MAX(par_q * det, 0.0_r8))
    w_perp = SQRT(MAX(k_perp_q * det, 0.0_r8))
    DO jr = 1, nce
      A_par(jr, m) = w_par * (gop(1, jr)*B_nodal(1) + gop(2, jr)*B_nodal(2) + gop(3, jr)*B_nodal(3))
      A_perp(jr, 3*m - 2) = w_perp * gop(1, jr)
      A_perp(jr, 3*m - 1) = w_perp * gop(2, jr)
      A_perp(jr, 3*m)     = w_perp * gop(3, jr)
    END DO
    IF(has_gamma)THEN
      gam_q = eval_1d_uniform(nv, gamma_of_sPhi, s_phi)
      IF(gam_q > 1.0d-14)THEN
        CALL oft_lag_eval_all(lag_rep, i, lag_rep%quad%pts(:,m), rop)
        ngam = ngam + 1_i4
        w_gam = SQRT(MAX(gam_q * det, 0.0_r8))
        DO jr = 1, nce
          A_gam(jr, ngam) = w_gam * rop(jr)
        END DO
      END IF
    END IF
  END DO
  CALL DSYRK('L', 'N', nce, np, 1.0_r8, A_par, nce, 0.0_r8, pdop, nce)
  CALL DSYRK('L', 'N', nce, 3*np, 1.0_r8, A_perp, nce, 1.0_r8, pdop, nce)
  IF(has_gamma .AND. ngam > 0_i4)THEN
    CALL DSYRK('L', 'N', nce, ngam, 1.0_r8, A_gam, nce, 1.0_r8, pdop, nce)
  END IF
  DO jc = 2, nce
    DO jr = 1, jc - 1
      pdop(jr, jc) = pdop(jc, jr)
    END DO
  END DO
  !--- Symmetric Dirichlet BC elimination (homogeneous p=0 on wall)
  DO jr = 1, nce
    IF(be_flag(j(jr)))THEN
      pdop(jr, :) = 0.0_r8
      pdop(:, jr) = 0.0_r8
    END IF
  END DO
  CALL mat%atomic_add_values(j, j, pdop, nce, nce)
END DO
DEALLOCATE(j, gop, rop, pdop, A_par, A_perp)
IF(has_gamma)DEALLOCATE(A_gam)
!$omp end parallel
IF(fill_cache)cache_ready = .TRUE.
ALLOCATE(pdop(1, 1), j(1))
pdop(1, 1) = 1.0_r8
DO i = 1, lag_rep%ne
  IF(lag_rep%be(i))CYCLE
  IF(.NOT.be_flag(i))CYCLE
  j(1) = i
  CALL mat%add_values(j, j, pdop, 1, 1)
END DO
DO i = 1, lag_rep%nbe
  IF(.NOT.lag_rep%linkage%leo(i))CYCLE
  IF(.NOT.be_flag(lag_rep%lbe(i)))CYCLE
  j(1) = lag_rep%lbe(i)
  CALL mat%add_values(j, j, pdop, 1, 1)
END DO
DEALLOCATE(j, pdop)
CALL lag_rep%vec_create(oft_lag_vec)
CALL mat%assemble(oft_lag_vec)
CALL oft_lag_vec%delete()
DEALLOCATE(oft_lag_vec)
DEBUG_STACK_POP
END SUBROUTINE assemble_kperp_pdop
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!> Load a 2-column ASCII profile table `(s_Phi, val)` and linearly interpolate
!! onto a uniform `[0, 1]` grid `arr_out(0:nv)`, clamped to `[val_min, val_max]`.
!! Skips blank lines and `#` / `!` comment lines; MPI-broadcasts from head rank.
!------------------------------------------------------------------------------
SUBROUTINE load_1d_sphi_table(filename, nv, arr_out, val_min, val_max)
CHARACTER(LEN=*), INTENT(in) :: filename
INTEGER(i4), INTENT(in) :: nv
REAL(r8), INTENT(out) :: arr_out(0:nv)
REAL(r8), INTENT(in) :: val_min, val_max
INTEGER(i4), PARAMETER :: max_pts = 4096_i4
INTEGER(i4) :: io_u, ierr, npts, i, k, idx
REAL(r8) :: s_val, v_val, sp_k, frac, tmp
REAL(r8), ALLOCATABLE :: s_in(:), v_in(:)
CHARACTER(LEN=256) :: line, s_trim
DEBUG_STACK_PUSH
arr_out = val_min
IF(oft_env%head_proc)THEN
  ALLOCATE(s_in(max_pts), v_in(max_pts))
  npts = 0_i4
  OPEN(NEWUNIT=io_u, FILE=TRIM(filename), STATUS='OLD', ACTION='READ', IOSTAT=ierr)
  IF(ierr /= 0)CALL oft_abort("Cannot open 1D s_Phi profile file: "//TRIM(filename), &
    "load_1d_sphi_table", __FILE__)
  DO
    READ(io_u, '(A)', IOSTAT=ierr) line
    IF(ierr /= 0)EXIT
    s_trim = ADJUSTL(line)
    IF(LEN_TRIM(s_trim) == 0)CYCLE
    IF(s_trim(1:1) == '#' .OR. s_trim(1:1) == '!')CYCLE
    READ(s_trim, *, IOSTAT=ierr) s_val, v_val
    IF(ierr /= 0)CYCLE
    IF(npts < max_pts)THEN
      npts = npts + 1_i4
      s_in(npts) = s_val
      v_in(npts) = v_val
    END IF
  END DO
  CLOSE(io_u)
  IF(npts < 2)CALL oft_abort("1D s_Phi profile file needs >= 2 rows: "//TRIM(filename), &
    "load_1d_sphi_table", __FILE__)
  ! Insertion sort by s_in ascending
  DO i = 2, npts
    k = i
    DO WHILE(k > 1)
      IF(s_in(k) >= s_in(k - 1))EXIT
      tmp = s_in(k); s_in(k) = s_in(k - 1); s_in(k - 1) = tmp
      tmp = v_in(k); v_in(k) = v_in(k - 1); v_in(k - 1) = tmp
      k = k - 1
    END DO
  END DO
  idx = 1_i4
  DO k = 0, nv
    sp_k = REAL(k, r8) / REAL(nv, r8)
    IF(sp_k <= s_in(1))THEN
      v_val = v_in(1)
    ELSE IF(sp_k >= s_in(npts))THEN
      v_val = v_in(npts)
    ELSE
      DO WHILE(idx < npts - 1 .AND. s_in(idx + 1) < sp_k)
        idx = idx + 1_i4
      END DO
      IF(s_in(idx + 1) > s_in(idx) + 1.0d-30)THEN
        frac = (sp_k - s_in(idx)) / (s_in(idx + 1) - s_in(idx))
      ELSE
        frac = 0.0_r8
      END IF
      v_val = (1.0_r8 - frac) * v_in(idx) + frac * v_in(idx + 1)
    END IF
    arr_out(k) = MIN(MAX(v_val, val_min), val_max)
  END DO
  DEALLOCATE(s_in, v_in)
END IF
#ifdef HAVE_MPI
CALL MPI_BCAST(arr_out, nv + 1_i4, OFT_MPI_R8, 0, oft_env%COMM, ierr)
#endif
DEBUG_STACK_POP
END SUBROUTINE load_1d_sphi_table
!------------------------------------------------------------------------------
!> Interpolate an in-memory 1D profile `(s_in, v_in)` onto a uniform `s_Phi`
!! grid `0:nv` with clamping `[val_min, val_max]`.
!------------------------------------------------------------------------------
SUBROUTINE equil_interp_sphi_table(npts, s_in, v_in, nv, arr_out, val_min, val_max)
INTEGER(i4), INTENT(in) :: npts !< Number of input points (>= 2)
REAL(r8), INTENT(in) :: s_in(npts) !< Input s_Phi coordinates
REAL(r8), INTENT(in) :: v_in(npts) !< Input profile values
INTEGER(i4), INTENT(in) :: nv !< Uniform output grid resolution (output size 0:nv)
REAL(r8), INTENT(out) :: arr_out(0:nv) !< Interpolated uniform s_Phi table
REAL(r8), INTENT(in) :: val_min !< Lower clamp
REAL(r8), INTENT(in) :: val_max !< Upper clamp
INTEGER(i4) :: i, k, idx
REAL(r8) :: sp_k, frac, tmp, v_val
REAL(r8), ALLOCATABLE :: s_loc(:), v_loc(:)
DEBUG_STACK_PUSH
arr_out = val_min
IF(npts < 2_i4)THEN
  IF(npts == 1_i4)arr_out = MIN(MAX(v_in(1), val_min), val_max)
  DEBUG_STACK_POP
  RETURN
END IF
ALLOCATE(s_loc(npts), v_loc(npts))
s_loc = s_in
v_loc = v_in
DO i = 2, npts
  k = i
  DO WHILE(k > 1)
    IF(s_loc(k) >= s_loc(k - 1))EXIT
    tmp = s_loc(k); s_loc(k) = s_loc(k - 1); s_loc(k - 1) = tmp
    tmp = v_loc(k); v_loc(k) = v_loc(k - 1); v_loc(k - 1) = tmp
    k = k - 1
  END DO
END DO
idx = 1_i4
DO k = 0, nv
  sp_k = REAL(k, r8) / REAL(nv, r8)
  IF(sp_k <= s_loc(1))THEN
    v_val = v_loc(1)
  ELSE IF(sp_k >= s_loc(npts))THEN
    v_val = v_loc(npts)
  ELSE
    DO WHILE(idx < npts - 1 .AND. s_loc(idx + 1) < sp_k)
      idx = idx + 1_i4
    END DO
    IF(s_loc(idx + 1) > s_loc(idx) + 1.0d-30)THEN
      frac = (sp_k - s_loc(idx)) / (s_loc(idx + 1) - s_loc(idx))
    ELSE
      frac = 0.0_r8
    END IF
    v_val = (1.0_r8 - frac) * v_loc(idx) + frac * v_loc(idx + 1)
  END IF
  arr_out(k) = MIN(MAX(v_val, val_min), val_max)
END DO
DEALLOCATE(s_loc, v_loc)
DEBUG_STACK_POP
END SUBROUTINE equil_interp_sphi_table
!------------------------------------------------------------------------------
!> Apply SPD diagonally scaled preconditioner: u = S_k * (P_0^{-1} (S_k * g))
!------------------------------------------------------------------------------
SUBROUTINE diag_scaled_pre_apply(self, u, g)
CLASS(diag_scaled_pre), INTENT(inout) :: self !< Preconditioner object
CLASS(oft_vector), INTENT(inout) :: u !< Output preconditioned vector
CLASS(oft_vector), INTENT(inout) :: g !< Input residual vector
DEBUG_STACK_PUSH
IF(.NOT.ASSOCIATED(self%work_in))CALL g%new(self%work_in)
CALL self%work_in%copy(g)
CALL self%work_in%mult(self%scale_vec)
CALL u%set(0.0_r8)
CALL self%base_pre%apply(u, self%work_in)
CALL u%mult(self%scale_vec)
DEBUG_STACK_POP
END SUBROUTINE diag_scaled_pre_apply
!------------------------------------------------------------------------------
!> Release internal scratch storage for @ref diag_scaled_pre
!------------------------------------------------------------------------------
SUBROUTINE diag_scaled_pre_delete(self, propogate)
CLASS(diag_scaled_pre), INTENT(inout) :: self !< Preconditioner object
LOGICAL, OPTIONAL, INTENT(in) :: propogate !< Unused (base_pre owned externally)
DEBUG_STACK_PUSH
IF(ASSOCIATED(self%work_in))THEN
  CALL self%work_in%delete()
  DEALLOCATE(self%work_in)
END IF
NULLIFY(self%base_pre, self%scale_vec, self%A, self%pre, self%bc)
self%initialized = .FALSE.
DEBUG_STACK_POP
END SUBROUTINE diag_scaled_pre_delete
!------------------------------------------------------------------------------
!> Direct 3D SPD anisotropic conduction pressure solver (`kperp_matched`)
!!
!! Solves the strictly symmetric positive-definite (SPD) 3D anisotropic
!! conduction PDE:
!! \f[
!!   -\nabla\cdot\big((1-\kappa_\perp)\hat{\mathbf{b}}\hat{\mathbf{b}}\cdot\nabla p
!!   + \kappa_\perp(s_\Phi)\nabla_\perp p\big)
!!   + \gamma_{\mathrm{SOL}}(s_\Phi)\,p = Q(s_\Phi)
!! \f]
!! with homogeneous wall BC \f$ p = 0 \f$, using BLAS `DSYRK` element assembly
!! (\ref assemble_kperp_pdop) and exact toroidal-flux coordinate \f$ s_\Phi(T_0) \f$.
!!
!! Supports three clean operating modes:
!! 1. **LCFS-pinned calibrated conduction (default):** Uniform nested heating
!!    \f$ Q \f$ (`uniform_q=.TRUE.`), mild \f$ \kappa_\perp(s_\Phi) \f$ calibration
!!    across nested surfaces, elevated \f$ \kappa_\perp \to k_{\mathrm{mask,max}} \f$
!!    inside traced interior islands (`mask_islands=.TRUE.`), and smooth sub-cell
!!    volumetric sink \f$ \gamma_{\mathrm{SOL}} \f$ past traced \f$ T_{\mathrm{LCFS}} \f$
!!    (`lcfs_clamp=.TRUE.`). On island-free nested equilibria (\f$ s_{\mathrm{stoch}} \ge 0.97 \f$),
!!    both \f$ \gamma_{\mathrm{SOL}} \f$ and island masking remain identically inactive.
!! 2. **SOL-as-island calibrated conduction (`mask_sol=.TRUE., lcfs_clamp=.FALSE.`):**
!!    Keeps \f$ p = 0 \f$ on the outer wall only and elevates \f$ \kappa_\perp \f$
!!    smoothly across both traced interior islands and the outer chaotic/SOL band.
!! 3. **Direct prescribed-diffusivity transport (`direct_transport=.TRUE.`):**
!!    Single-pass (`n_passes=0`) SPD solve using a user-supplied \f$ \kappa_\perp(s_\Phi) \f$
!!    table (`kperp_prof_file`, or uniform `perp_ratio`) and optional heating table
!!    (`q_prof_file`, defaulting to uniform nested \f$ Q \f$), respecting the prescribed
!!    \f$ \kappa_\perp \f$ verbatim unless `mask_islands=.TRUE.` is explicitly requested.
!------------------------------------------------------------------------------
SUBROUTINE equil_solve_kperp_matched_p(ml_lag, B_interp, T_vec, T_max, T_wall, spec, state, &
    p_vec, perp_ratio, core_cut, quad_order, hold_p0, n_passes, k_min_fac, k_max_fac, &
    env_halfwin, diag_file, mask_sol, lcfs_clamp, mask_islands, k_mask_max, kperp_persist, kperp_omega, &
    uniform_q, direct_transport, kperp_prof_file, q_prof_file, s_stoch_persist, freeze_topo, fixed_aniso, &
    w_nested_persist, kperp_arr, q_arr)
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_lag
CLASS(fem_interp), INTENT(inout) :: B_interp
CLASS(oft_vector), TARGET, INTENT(inout) :: T_vec
REAL(r8), INTENT(in) :: T_max, T_wall
TYPE(equil_profile_spec), INTENT(in) :: spec
TYPE(equil_bs_state), TARGET, INTENT(in) :: state
CLASS(oft_vector), TARGET, INTENT(inout) :: p_vec
REAL(r8), INTENT(in) :: perp_ratio
REAL(r8), OPTIONAL, INTENT(in) :: core_cut, k_min_fac, k_max_fac, env_halfwin, k_mask_max, kperp_omega
INTEGER(i4), OPTIONAL, INTENT(in) :: quad_order, n_passes
LOGICAL, OPTIONAL, INTENT(in) :: hold_p0, mask_sol, lcfs_clamp, mask_islands, uniform_q
LOGICAL, OPTIONAL, INTENT(in) :: direct_transport, freeze_topo, fixed_aniso
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: diag_file, kperp_prof_file, q_prof_file
REAL(r8), OPTIONAL, INTENT(inout) :: kperp_persist(0:300), s_stoch_persist, w_nested_persist(0:300)
REAL(r8), OPTIONAL, INTENT(in) :: kperp_arr(0:300) !< Optional in-memory kperp/kpar(s_Phi) table on uniform 0:300 grid
REAL(r8), OPTIONAL, INTENT(in) :: q_arr(0:300) !< Optional in-memory heating source Q(s_Phi) table on uniform 0:300 grid
INTEGER(i4), PARAMETER :: nhist = 4096_i4, nv = 300_i4
INTEGER(i4) :: i, k, ipass, npass_eff, qord, ierr, idx_lo, hw, k_lo, k_hi, io_u, cg_its_tot
INTEGER(i4) :: n_anch, isl_cnt, n_sol_tr, k_anch_lo, k_anch_hi, k_sl_hi, n_fac_p
REAL(r8) :: cut_src, cut_src_eff, kmin_f, kmax_f, hw_sp, k_min, k_max, k_mask_hi, omega_kp, ds_p, sp_k, frac, s_loc
REAL(r8) :: Te, Ti, ne, ni, dTe, dTi, dne, dni, p_val, dp_val, q_max_tab
REAL(r8) :: a3, b3, c3, rhs_norm, res_norm, pmax_loc, pmax_curr, p_scale_fin
REAL(r8) :: slope_num, slope_den, g_ref, k_ratio_min, k_ratio_max, aniso_min, aniso_max
REAL(r8) :: c_anch, k_num_est, d_eff_k, fac_k, t_asm, t_p0, t_cg, t_cdf, r_dyn
REAL(r8) :: s_stoch, s_open, sT_lcfs, sT_lo, sT_hi, sp_bar, sp_lo, sp_hi, dsp_i, rel_std_i
REAL(r8) :: sp_isl_lo, sp_isl_hi, isl_dsp_max, w_isl, w_reg, p_sol_max
REAL(r8), POINTER :: vals(:), tvals(:), d0_vals(:), dk_vals(:), sc_vals(:)
REAL(r8), ALLOCATABLE :: sPhi_T0(:), sPhi_curr(:), p0_of_sPhi(:), p_of_sPhi(:)
REAL(r8), ALLOCATABLE :: g_raw(:), g_med3(:), g_env(:), p_ref(:), dp_ref_abs(:)
REAL(r8), ALLOCATABLE :: kperp_of_sPhi(:), kperp_pre0(:), log_kp(:), w_nested(:), gamma_sol(:), q_tab(:)
REAL(r8), ALLOCATABLE :: qcache_bhat(:,:,:), qcache_sphi(:,:), qcache_det(:,:), qcache_goptmp(:,:,:,:)
REAL(r8), ALLOCATABLE, TARGET :: Q_of_sT(:)
CLASS(oft_afem_type), POINTER :: lag_rep
CLASS(oft_scalar_fem), POINTER :: slag_rep
CLASS(oft_mesh), POINTER :: mesh
CLASS(oft_vector), POINTER :: src_vec, rhs_Q, rhs_work, scale_vec
CLASS(oft_matrix), POINTER :: mop, pdop, pdop0
CLASS(oft_solver), POINTER :: cg_sol, bj_pre0
TYPE(diag_scaled_pre), TARGET :: ds_pre
TYPE(oft_timer) :: sub_t
TYPE(oft_lag_rinterp) :: T0_rloc
TYPE(s_table_interp) :: Q_interp
LOGICAL :: do_hold_p0, do_mask_sol, do_lcfs_clamp, do_mask_islands, do_uniform_q
LOGICAL :: do_direct, has_kperp_file, has_q_file, has_kperp_arr, has_q_arr
LOGICAL :: has_persist, do_freeze_topo, do_fixed_aniso, in_isl
LOGICAL :: qcache_ready
REAL(r8) :: aniso_eps_arg
DEBUG_STACK_PUSH
lag_rep => ml_lag%current_level
IF(.NOT.oft_3D_lagrange_cast(slag_rep, lag_rep))CALL oft_abort("Incorrect FE type", &
  "equil_solve_kperp_matched_p", __FILE__)
mesh => slag_rep%mesh
cut_src = 0.22_r8
IF(PRESENT(core_cut))THEN
  IF(core_cut > 0.05_r8 .AND. core_cut < 0.50_r8)cut_src = core_cut
END IF
cut_src_eff = cut_src
qord = 6
IF(PRESENT(quad_order))qord = quad_order
do_hold_p0 = .FALSE.
IF(PRESENT(hold_p0))do_hold_p0 = hold_p0
has_kperp_file = .FALSE.
IF(PRESENT(kperp_prof_file))THEN
  IF(LEN_TRIM(kperp_prof_file) > 0)has_kperp_file = .TRUE.
END IF
has_q_file = .FALSE.
IF(PRESENT(q_prof_file))THEN
  IF(LEN_TRIM(q_prof_file) > 0)has_q_file = .TRUE.
END IF
has_kperp_arr = .FALSE.
IF(PRESENT(kperp_arr))THEN
  IF(ANY(kperp_arr > 0.0_r8))has_kperp_arr = .TRUE.
END IF
has_q_arr = .FALSE.
IF(PRESENT(q_arr))THEN
  IF(ANY(q_arr > 0.0_r8))has_q_arr = .TRUE.
END IF
do_direct = has_kperp_file .OR. has_kperp_arr
IF(PRESENT(direct_transport))do_direct = do_direct .OR. direct_transport
do_mask_sol = .FALSE.
IF(PRESENT(mask_sol))do_mask_sol = mask_sol
do_lcfs_clamp = (.NOT. do_mask_sol)
IF(PRESENT(lcfs_clamp))do_lcfs_clamp = lcfs_clamp
do_uniform_q = .TRUE.
IF(PRESENT(uniform_q))do_uniform_q = uniform_q
! Interior island diffusivity masking: default T in calibrated mode, F in direct_transport
do_mask_islands = (.NOT. do_direct)
IF(PRESENT(mask_islands))do_mask_islands = mask_islands
IF(do_mask_sol)do_mask_islands = .TRUE.
npass_eff = 5
IF(PRESENT(n_passes))npass_eff = MAX(n_passes, 0_i4)
IF(do_direct)npass_eff = 0_i4
kmin_f = 0.02_r8
IF(PRESENT(k_min_fac))kmin_f = k_min_fac
kmax_f = 100.0_r8
IF(PRESENT(k_max_fac))kmax_f = k_max_fac
k_mask_hi = 5.0d-5
IF(PRESENT(k_mask_max))k_mask_hi = MIN(MAX(k_mask_max, perp_ratio), 5.0d-3)
omega_kp = 0.5_r8
IF(PRESENT(kperp_omega))omega_kp = MIN(MAX(kperp_omega, 0.1_r8), 1.0_r8)
has_persist = .FALSE.
IF(PRESENT(kperp_persist) .AND. (.NOT. do_direct))THEN
  IF(kperp_persist(0) > 0.0_r8)has_persist = .TRUE.
END IF
do_freeze_topo = .FALSE.
IF(PRESENT(freeze_topo))do_freeze_topo = freeze_topo
do_fixed_aniso = .TRUE.
IF(PRESENT(fixed_aniso))do_fixed_aniso = fixed_aniso
aniso_eps_arg = MERGE(perp_ratio, -1.0_r8, do_fixed_aniso)
hw_sp = 0.06_r8
IF(PRESENT(env_halfwin))hw_sp = env_halfwin
IF(do_fixed_aniso)THEN
  k_min = MAX(kmin_f * perp_ratio, 1.0d-12)
  k_max = MAX(kmax_f, 100.0_r8) * perp_ratio
  k_mask_hi = MIN(MAX(k_mask_hi, perp_ratio), 100.0_r8 * perp_ratio)
ELSE
  k_min = MAX(kmin_f * perp_ratio, 1.0d-10)
  k_max = MIN(MAX(kmax_f * perp_ratio, k_mask_hi), 5.0d-3)
  IF(.NOT.(do_mask_sol .OR. do_mask_islands))k_max = MIN(kmax_f * perp_ratio, 1.0d-3)
END IF
ALLOCATE(sPhi_T0(0:nhist), sPhi_curr(0:nhist), p0_of_sPhi(0:nv), p_of_sPhi(0:nv), Q_of_sT(0:nhist))
ALLOCATE(g_raw(0:nv), g_med3(0:nv), g_env(0:nv), p_ref(0:nv), dp_ref_abs(0:nv))
ALLOCATE(kperp_of_sPhi(0:nv), kperp_pre0(0:nv), log_kp(0:nv), w_nested(0:nv), gamma_sol(0:nv), q_tab(0:nv))
w_nested = 1.0_r8
gamma_sol = 0.0_r8
s_stoch = 1.0_r8
s_open = 1.0_r8
sT_lcfs = 1.0_r8
!--- 1. Build trace-free s_Phi(s_T) coordinate map from baseline marker T_vec (< 5 ms)
CALL build_phi_cdf_of_T(mesh, lag_rep, B_interp, T_vec, T_max, T_wall, &
  state%taxis, state%nfp, qord, nhist, sPhi_T0)
!--- 1b. Traced-topology masks (LCFS pinning / SOL masking / interior islands)
IF((do_mask_sol .OR. do_lcfs_clamp .OR. do_mask_islands .OR. do_uniform_q) .AND. state%ntr > 4)THEN
  ! Detect contiguous outer chaotic/SOL boundary s_stoch (in s_Phi) by scanning INWARD
  ! from the outer wall so interior rational islands surrounded by nested outer surfaces
  ! are NEVER mistaken for an outer SOL! Require >= 2 contiguous outer open/chaotic lines
  ! with s_stoch < 0.90 so a single wall-grazing outermost line on a nested equilibrium
  ! (e.g. W7-X) never triggers SOL clamping.
  ! First pass: find innermost open wall-hitting line s_open (for sp_bar > 0.35)
  DO i = 1, state%ntr
    IF(state%tr_sbar(i) <= 1.0d-12)CYCLE
    sp_bar = eval_1d_uniform(nhist, sPhi_T0, MIN(MAX(state%tr_sbar(i), 0.0_r8), 1.0_r8))
    IF((.NOT.state%tr_good(i)) .AND. sp_bar > 0.35_r8)s_open = MIN(s_open, sp_bar)
  END DO
  ! Detect outer chaotic/SOL boundary s_stoch via majority-chaotic tail test:
  ! Scan forward (i = 1..ntr) and locate the innermost chaotic/open line (sp_bar > 0.38)
  ! for which >= 55% of all outer lines [i..ntr] are chaotic/open (with at least 3 chaotic lines).
  ! This cleanly bridges embedded remnant islands inside the chaotic sea (e.g. 2/3 in li383)
  ! while never mistaking interior islands or single wall-grazing lines (e.g. W7-X) for a SOL!
  n_sol_tr = 0_i4
  k_anch_lo = 0_i4  ! total valid lines in outer tail [i..ntr]
  DO i = state%ntr, 1, -1
    IF(state%tr_sbar(i) <= 1.0d-12)CYCLE
    sp_bar = eval_1d_uniform(nhist, sPhi_T0, MIN(MAX(state%tr_sbar(i), 0.0_r8), 1.0_r8))
    sT_lo = MIN(MAX(state%tr_sbar(i) - 2.0_r8 * state%tr_sstd(i), 0.0_r8), 1.0_r8)
    sT_hi = MIN(MAX(state%tr_sbar(i) + 2.0_r8 * state%tr_sstd(i), 0.0_r8), 1.0_r8)
    sp_lo = eval_1d_uniform(nhist, sPhi_T0, sT_lo)
    sp_hi = eval_1d_uniform(nhist, sPhi_T0, sT_hi)
    dsp_i = sp_hi - sp_lo
    rel_std_i = state%tr_sstd(i) / MAX(1.0_r8 - state%tr_sbar(i), 1.0d-4)
    k_anch_lo = k_anch_lo + 1_i4
    IF(sp_bar > 0.38_r8 .AND. ((.NOT.state%tr_good(i)) .OR. (dsp_i > 0.30_r8) .OR. &
       (s_open < 0.90_r8 .AND. ((dsp_i > 0.14_r8) .OR. (rel_std_i > 0.30_r8)))))THEN
      n_sol_tr = n_sol_tr + 1_i4
      IF(n_sol_tr >= 3_i4 .AND. REAL(n_sol_tr, r8) >= 0.55_r8 * REAL(k_anch_lo, r8))THEN
        s_stoch = MIN(s_stoch, sp_bar)
      END IF
    END IF
  END DO
  IF(n_sol_tr < 3_i4 .OR. s_stoch >= 0.90_r8)THEN
    s_stoch = 1.0_r8
  ELSE
    s_stoch = MIN(MAX(s_stoch, 0.42_r8), 0.90_r8)
  END IF
  ! Under-relax or freeze s_stoch across outer iterations to prevent discrete line-step sawtooth
  IF(PRESENT(s_stoch_persist))THEN
    IF(s_stoch_persist > 0.0_r8)THEN
      IF(do_freeze_topo)THEN
        s_stoch = s_stoch_persist
      ELSE IF(s_stoch < 0.97_r8 .AND. s_stoch_persist < 0.97_r8)THEN
        s_stoch = 0.5_r8 * s_stoch_persist + 0.5_r8 * s_stoch
      END IF
    END IF
    s_stoch_persist = s_stoch
  END IF
  ! Invert sPhi_T0 to find corresponding sT_lcfs (T_LCFS/T_max = 1 - sT_lcfs)
  idx_lo = 0
  DO WHILE(idx_lo < nhist - 1 .AND. sPhi_T0(idx_lo + 1) < s_stoch)
    idx_lo = idx_lo + 1
  END DO
  sT_lcfs = REAL(idx_lo, r8) / REAL(nhist, r8)
  ! Apply outer SOL mask (Variant A) or volumetric SPD zero-clamp sink (Variants B1/B2)
  DO k = 0, nv
    sp_k = REAL(k, r8) * (1.0_r8 / REAL(nv, r8))
    IF(do_mask_sol .AND. s_stoch < 0.97_r8)THEN
      w_reg = smoothstep5((s_stoch + 0.015_r8 - sp_k) / 0.045_r8)
      w_nested(k) = w_nested(k) * w_reg
    END IF
    IF(do_lcfs_clamp .AND. s_stoch < 0.97_r8)THEN
      ! Smooth sub-cell volumetric SPD sink gamma_SOL(s_Phi) >= 0 for s_Phi >= s_stoch
      ! Decay length sqrt(kperp/gamma) ~ 0.2 mm drives p -> 0 past T_LCFS with zero Gibbs ringing!
      gamma_sol(k) = 2.0_r8 * smoothstep5((sp_k - s_stoch) / 0.025_r8)
      IF(sp_k >= s_stoch)w_nested(k) = 0.0_r8
    END IF
  END DO
  ! Detect traced interior rational-island bands (contiguous locked-iota plateaus inside s_stoch).
  ! When freeze_topo is active, freeze the interior island mask alongside s_stoch to eliminate
  ! discrete hairline island jitter on the final relaxation iterations.
  IF(do_freeze_topo .AND. PRESENT(w_nested_persist))THEN
    IF(w_nested_persist(0) >= 0.0_r8)w_nested = w_nested_persist
  ELSE IF(do_mask_islands .AND. (.NOT. do_freeze_topo) .AND. state%ntr > 6)THEN
    in_isl = .FALSE.; isl_cnt = 0; isl_dsp_max = 0.0_r8
    sp_isl_lo = 1.0_r8; sp_isl_hi = 0.0_r8
    DO i = 2, state%ntr
      sp_bar = eval_1d_uniform(nhist, sPhi_T0, MIN(MAX(state%tr_sbar(i), 0.0_r8), 1.0_r8))
      sT_lo = MIN(MAX(state%tr_sbar(i) - 2.0_r8 * state%tr_sstd(i), 0.0_r8), 1.0_r8)
      sT_hi = MIN(MAX(state%tr_sbar(i) + 2.0_r8 * state%tr_sstd(i), 0.0_r8), 1.0_r8)
      dsp_i = eval_1d_uniform(nhist, sPhi_T0, sT_hi) - eval_1d_uniform(nhist, sPhi_T0, sT_lo)
      IF(state%tr_good(i) .AND. state%tr_good(i - 1) .AND. &
         ABS(state%tr_iota(i) - state%tr_iota(i - 1)) < 5.0d-4 .AND. &
         sp_bar > 0.18_r8 .AND. sp_bar < s_stoch - 0.01_r8)THEN
        sT_lo = MIN(MAX(MIN(state%tr_sbar(i - 1) - 2.0_r8 * state%tr_sstd(i - 1), &
                            state%tr_sbar(i)     - 2.0_r8 * state%tr_sstd(i)), 0.0_r8), 1.0_r8)
        sp_isl_lo = MIN(sp_isl_lo, eval_1d_uniform(nhist, sPhi_T0, sT_lo))
        sT_hi = MIN(MAX(MAX(state%tr_sbar(i - 1) + 2.0_r8 * state%tr_sstd(i - 1), &
                            state%tr_sbar(i)     + 2.0_r8 * state%tr_sstd(i)), 0.0_r8), 1.0_r8)
        sp_isl_hi = MAX(sp_isl_hi, eval_1d_uniform(nhist, sPhi_T0, sT_hi))
        isl_dsp_max = MAX(isl_dsp_max, dsp_i)
        isl_cnt = isl_cnt + 1
        in_isl = .TRUE.
      ELSE IF(in_isl)THEN
        IF(isl_cnt >= 2 .AND. isl_dsp_max > 0.025_r8 .AND. &
           sp_isl_hi > sp_isl_lo + 0.010_r8 .AND. sp_isl_lo > 0.16_r8)THEN
          DO k = 0, nv
            sp_k = REAL(k, r8) * (1.0_r8 / REAL(nv, r8))
            IF(sp_k >= sp_isl_lo - 0.018_r8 .AND. sp_k <= sp_isl_hi + 0.018_r8)THEN
              IF(sp_k >= sp_isl_lo .AND. sp_k <= sp_isl_hi)THEN
                w_isl = 0.0_r8
              ELSE IF(sp_k < sp_isl_lo)THEN
                w_isl = smoothstep5((sp_isl_lo - sp_k) / 0.018_r8)
              ELSE
                w_isl = smoothstep5((sp_k - sp_isl_hi) / 0.018_r8)
              END IF
              w_nested(k) = w_nested(k) * w_isl
            END IF
          END DO
          IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1))) &
            WRITE(*,'(4X,A,F6.3,A,F6.3,A,F7.4,A,I3,A,F6.4)') &
            'KperpHybrid IslandMask: s_Phi=[', sp_isl_lo, ',', sp_isl_hi, &
            ']  iota=', state%tr_iota(i - 1), '  cnt=', isl_cnt, '  dsp_max=', isl_dsp_max
        END IF
        in_isl = .FALSE.; isl_cnt = 0; isl_dsp_max = 0.0_r8
        sp_isl_lo = 1.0_r8; sp_isl_hi = 0.0_r8
      END IF
    END DO
  END IF
  IF(PRESENT(w_nested_persist) .AND. (.NOT. do_freeze_topo))w_nested_persist = w_nested
  IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1))) &
    WRITE(*,'(4X,A,F6.3,A,F6.3,A,F7.5,A,ES9.2,A,L1,A,L1,A,L1)') &
    'KperpHybrid Topo: s_stoch=', s_stoch, '  s_open=', s_open, &
    '  sT_lcfs=', sT_lcfs, '  T_lcfs/T0=', 1.0_r8 - sT_lcfs, &
    '  mask_sol=', do_mask_sol, '  lcfs_clamp=', do_lcfs_clamp, '  mask_islands=', do_mask_islands
END IF
!--- 2. Build fixed, strictly positive smooth core-only source rhs_Q = int Q(s_Phi) N_i dV
!--- Q(s_Phi) = 1 in inner core, C^2 smoothstep to 0 strictly before cut_src_eff
NULLIFY(src_vec, rhs_Q, rhs_work, scale_vec, mop, pdop, pdop0, cg_sol, bj_pre0, vals, tvals, d0_vals, dk_vals, sc_vals)
t_asm = 0.0_r8; t_p0 = 0.0_r8; t_cg = 0.0_r8; t_cdf = 0.0_r8; n_fac_p = 1_i4
CALL ml_lag%vec_create(rhs_Q)
CALL ml_lag%vec_create(rhs_work)
IF(has_q_arr .OR. has_q_file)THEN
  IF(has_q_arr)THEN
    q_tab = MAX(q_arr, 0.0_r8)
  ELSE
    CALL load_1d_sphi_table(q_prof_file, nv, q_tab, 0.0_r8, 1.0d30)
  END IF
  q_max_tab = MAX(MAXVAL(q_tab), 1.0d-30)
  q_tab = q_tab / q_max_tab
  DO k = 0, nhist
    Q_of_sT(k) = eval_1d_uniform(nv, q_tab, sPhi_T0(k))
    IF(do_lcfs_clamp .AND. s_stoch < 0.97_r8)THEN
      Q_of_sT(k) = Q_of_sT(k) * smoothstep5((s_stoch - sPhi_T0(k)) / 0.025_r8)
    END IF
  END DO
ELSE IF(do_uniform_q)THEN
  DO k = 0, nhist
    IF(s_stoch < 0.97_r8)THEN
      Q_of_sT(k) = eval_1d_uniform(nv, w_nested, sPhi_T0(k)) * &
        smoothstep5((s_stoch - sPhi_T0(k)) / 0.025_r8)
    ELSE
      Q_of_sT(k) = eval_1d_uniform(nv, w_nested, sPhi_T0(k))
    END IF
  END DO
ELSE
  DO k = 0, nhist
    Q_of_sT(k) = smoothstep5((cut_src_eff - sPhi_T0(k)) / (0.65_r8 * cut_src_eff))
  END DO
END IF
Q_interp%u => T_vec
Q_interp%T_max = T_max
Q_interp%T_wall = T_wall
Q_interp%spec = spec
Q_interp%mode = 3
Q_interp%ns = nhist
Q_interp%s_lcfs = 1.0_r8
Q_interp%p_grid => Q_of_sT
CALL Q_interp%setup(lag_rep)
CALL oft_lag_project(lag_rep, Q_interp, rhs_Q)
CALL Q_interp%delete()
CALL rhs_Q%get_local(vals)
DO i = 1, lag_rep%ne
  IF(lag_rep%global%gbe(i))vals(i) = 0.0_r8
END DO
CALL rhs_Q%restore_local(vals)
DEALLOCATE(vals)
rhs_norm = SQRT(MAX(rhs_Q%dot(rhs_Q), 1.0d-30))
!--- 3. Evaluate target reference pressure p_ref(s_Phi) and |d(p_ref/p0)/ds_Phi|
ds_p = 1.0_r8 / REAL(nv, r8)
DO k = 0, nv
  sp_k = REAL(k, r8) * ds_p
  IF(spec%use_ext_p)THEN
    p_ref(k) = MAX(eval_1d_uniform(state%ns, state%p_ext, sp_k), 0.0_r8)
  ELSE
    CALL equil_eval_profile(spec, sp_k, Te, Ti, ne, ni, dTe, dTi, dne, dni, p_val, dp_val)
    p_ref(k) = MAX(p_val, 0.0_r8)
  END IF
END DO
dp_ref_abs(0) = ABS(p_ref(1) - p_ref(0)) / (ds_p * MAX(p_ref(0), 1.0d-30))
DO k = 1, nv - 1
  dp_ref_abs(k) = ABS(p_ref(k + 1) - p_ref(k - 1)) / (2.0_r8 * ds_p * MAX(p_ref(0), 1.0d-30))
END DO
dp_ref_abs(nv) = ABS(p_ref(nv) - p_ref(nv - 1)) / (ds_p * MAX(p_ref(0), 1.0d-30))
!--- 4. Pass 0: Initial solve (prescribed profile, warm-started kperp_persist, or uniform perp_ratio)
IF(has_kperp_arr .OR. has_kperp_file)THEN
  IF(has_kperp_arr)THEN
    kperp_of_sPhi = MIN(MAX(kperp_arr, 1.0d-10), 0.5_r8)
  ELSE
    CALL load_1d_sphi_table(kperp_prof_file, nv, kperp_of_sPhi, 1.0d-10, 0.5_r8)
  END IF
  IF(do_mask_islands)THEN
    DO k = 0, nv
      sp_k = REAL(k, r8) * ds_p
      IF(w_nested(k) < 0.999_r8 .AND. ((.NOT.do_lcfs_clamp) .OR. sp_k < s_stoch))THEN
        kperp_of_sPhi(k) = EXP(w_nested(k) * LOG(kperp_of_sPhi(k)) + (1.0_r8 - w_nested(k)) * LOG(k_mask_hi))
      END IF
    END DO
  END IF
  IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1)))THEN
    IF(has_kperp_arr)THEN
      WRITE(*,'(4X,A,2ES9.2,A)') 'KperpDirect: using in-memory kperp_arr  kperp/kpar=[', &
        MINVAL(kperp_of_sPhi), MAXVAL(kperp_of_sPhi), ']'
    ELSE
      WRITE(*,'(4X,A,A,A,2ES9.2,A)') &
        'KperpDirect: loaded ', TRIM(kperp_prof_file), '  kperp/kpar=[', &
        MINVAL(kperp_of_sPhi), MAXVAL(kperp_of_sPhi), ']'
    END IF
  END IF
ELSE IF(has_persist)THEN
  kperp_of_sPhi = kperp_persist
ELSE
  kperp_of_sPhi = perp_ratio
  IF(do_direct .AND. do_mask_islands)THEN
    DO k = 0, nv
      sp_k = REAL(k, r8) * ds_p
      IF(w_nested(k) < 0.999_r8 .AND. ((.NOT.do_lcfs_clamp) .OR. sp_k < s_stoch))THEN
        kperp_of_sPhi(k) = EXP(w_nested(k) * LOG(kperp_of_sPhi(k)) + (1.0_r8 - w_nested(k)) * LOG(k_mask_hi))
      END IF
    END DO
  END IF
END IF
T0_rloc%u => T_vec
CALL T0_rloc%setup(lag_rep)
! Allocate per-quadrature-point cache (B_hat, s_phi, det, goptmp) when multiple passes run
qcache_ready = .FALSE.
IF(npass_eff > 0_i4)THEN
  ALLOCATE(qcache_bhat(3, slag_rep%quad%np, mesh%nc), qcache_sphi(slag_rep%quad%np, mesh%nc))
  ALLOCATE(qcache_det(slag_rep%quad%np, mesh%nc), qcache_goptmp(3, 4, slag_rep%quad%np, mesh%nc))
END IF
CALL sub_t%tick()
IF(do_lcfs_clamp .OR. has_persist .OR. has_kperp_file .OR. has_kperp_arr .OR. (do_direct .AND. do_mask_islands) .OR. do_fixed_aniso)THEN
  IF(npass_eff > 0_i4)THEN
    IF(do_lcfs_clamp .AND. s_stoch < 0.97_r8)THEN
      CALL assemble_kperp_pdop(lag_rep, pdop0, B_interp, T0_rloc, T_max, T_wall, &
        nhist, sPhi_T0, nv, kperp_of_sPhi, lag_rep%global%gbe, gamma_of_sPhi=gamma_sol, aniso_eps=aniso_eps_arg, &
        cache_bhat=qcache_bhat, cache_sphi=qcache_sphi, cache_det=qcache_det, &
        cache_goptmp=qcache_goptmp, cache_ready=qcache_ready)
    ELSE
      CALL assemble_kperp_pdop(lag_rep, pdop0, B_interp, T0_rloc, T_max, T_wall, &
        nhist, sPhi_T0, nv, kperp_of_sPhi, lag_rep%global%gbe, aniso_eps=aniso_eps_arg, &
        cache_bhat=qcache_bhat, cache_sphi=qcache_sphi, cache_det=qcache_det, &
        cache_goptmp=qcache_goptmp, cache_ready=qcache_ready)
    END IF
  ELSE
    IF(do_lcfs_clamp .AND. s_stoch < 0.97_r8)THEN
      CALL assemble_kperp_pdop(lag_rep, pdop0, B_interp, T0_rloc, T_max, T_wall, &
        nhist, sPhi_T0, nv, kperp_of_sPhi, lag_rep%global%gbe, gamma_of_sPhi=gamma_sol, aniso_eps=aniso_eps_arg)
    ELSE
      CALL assemble_kperp_pdop(lag_rep, pdop0, B_interp, T0_rloc, T_max, T_wall, &
        nhist, sPhi_T0, nv, kperp_of_sPhi, lag_rep%global%gbe, aniso_eps=aniso_eps_arg)
    END IF
  END IF
ELSE
  CALL assemble_const_pdop(lag_rep, pdop0, B_interp, perp_ratio, lag_rep%global%gbe)
END IF
t_asm = t_asm + sub_t%tock()
CALL sub_t%tick()
CALL create_cg_solver(cg_sol)
CALL create_bjacobi_pre(bj_pre0, 1)
CALL set_bjacobi_fp32_lu(bj_pre0)
cg_sol%A => pdop0
bj_pre0%A => pdop0
cg_sol%pre => bj_pre0
cg_sol%its = 8000
cg_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-18)
cg_sol%rtol = 1.0d-10
cg_sol%pm = .FALSE.
CALL p_vec%set(0.0_r8)
CALL rhs_work%add(0.0_r8, 1.0_r8, rhs_Q)
CALL cg_sol%apply(p_vec, rhs_work)
cg_its_tot = cg_sol%cits
CALL cg_sol%delete(); DEALLOCATE(cg_sol)
t_p0 = t_p0 + sub_t%tock()
IF(npass_eff > 0_i4)THEN
  CALL ml_lag%vec_create(scale_vec)
  ds_pre%base_pre => bj_pre0
  ds_pre%scale_vec => scale_vec
  kperp_pre0 = kperp_of_sPhi
END IF
!--- 5. Iterative trace-free Phi(p) -> kperp(s_Phi) calibration & direct SPD solve
hw = MAX(4_i4, NINT(hw_sp * REAL(nv, r8), i4))
p0_of_sPhi = 0.0_r8
DO ipass = 1, npass_eff
  CALL sub_t%tick()
  CALL p_vec%get_local(vals)
  pmax_loc = MAXVAL(vals)
  DEALLOCATE(vals)
#ifdef HAVE_MPI
  CALL MPI_ALLREDUCE(pmax_loc, pmax_curr, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#else
  pmax_curr = pmax_loc
#endif
  CALL build_phi_cdf_of_T(mesh, lag_rep, B_interp, p_vec, pmax_curr, 0.0_r8, &
    state%taxis, state%nfp, qord, nhist, sPhi_curr)
  t_cdf = t_cdf + sub_t%tock()
  ! Invert monotonically to p_norm(s_Phi)
  p_of_sPhi(0) = 1.0_r8
  p_of_sPhi(nv) = 0.0_r8
  idx_lo = 0
  DO k = 1, nv - 1
    sp_k = REAL(k, r8) * ds_p
    DO WHILE(idx_lo < nhist - 1 .AND. sPhi_curr(idx_lo + 1) < sp_k)
      idx_lo = idx_lo + 1
    END DO
    IF(sPhi_curr(idx_lo + 1) > sPhi_curr(idx_lo) + 1.0d-30)THEN
      frac = (sp_k - sPhi_curr(idx_lo)) / (sPhi_curr(idx_lo + 1) - sPhi_curr(idx_lo))
    ELSE
      frac = 0.0_r8
    END IF
    s_loc = (REAL(idx_lo, r8) + MIN(MAX(frac, 0.0_r8), 1.0_r8)) / REAL(nhist, r8)
    p_of_sPhi(k) = MAX(1.0_r8 - s_loc, 0.0_r8)
  END DO
  IF(ipass == 1)p0_of_sPhi = p_of_sPhi
  ! Compute unsmoothed |dp_norm/ds_Phi| and smooth nested background envelope bridging over islands
  g_raw(0) = MAX((p_of_sPhi(0) - p_of_sPhi(1)) / ds_p, 0.0_r8)
  DO k = 1, nv - 1
    g_raw(k) = MAX((p_of_sPhi(k - 1) - p_of_sPhi(k + 1)) / (2.0_r8 * ds_p), 0.0_r8)
  END DO
  g_raw(nv) = MAX((p_of_sPhi(nv - 1) - p_of_sPhi(nv)) / ds_p, 0.0_r8)
  g_med3(0) = g_raw(0); g_med3(nv) = g_raw(nv)
  DO k = 1, nv - 1
    a3 = g_raw(k - 1); b3 = g_raw(k); c3 = g_raw(k + 1)
    g_med3(k) = MAX(MIN(a3, b3), MIN(MAX(a3, b3), c3))
  END DO
  g_env(0) = g_med3(0)
  DO k = 1, nv - 1
    k_lo = MAX(1_i4, k - hw)
    k_hi = MIN(nv - 1_i4, k + hw)
    a3 = REAL(k - k_lo, r8) / REAL(MAX(k_hi - k_lo, 1_i4), r8)
    b3 = (1.0_r8 - a3) * g_med3(k_lo) + a3 * g_med3(k_hi)
    g_env(k) = MAX(b3, g_med3(k))
  END DO
  g_env(nv) = g_med3(nv)
  CALL smooth_1d(nv, g_env, 4)
  ! Scale-invariant, kperp_num-aware multiplicative kperp update anchored on nested outer barrier
  g_ref = MAX(g_env(NINT(0.25_r8 * REAL(nv, r8), i4)), 1.0d-6)
  c_anch = 0.0_r8; n_anch = 0_i4
  IF(do_uniform_q)THEN
    k_anch_lo = NINT(0.10_r8 * REAL(nv, r8), i4)
    k_anch_hi = NINT(MIN(0.45_r8, MAX(s_stoch - 0.02_r8, 0.25_r8)) * REAL(nv, r8), i4)
  ELSE IF(do_mask_sol .OR. do_lcfs_clamp .OR. do_mask_islands)THEN
    k_anch_lo = NINT(0.30_r8 * REAL(nv, r8), i4)
    k_anch_hi = NINT(MIN(0.50_r8, MAX(s_stoch - 0.01_r8, 0.34_r8)) * REAL(nv, r8), i4)
  ELSE
    k_anch_lo = NINT(0.32_r8 * REAL(nv, r8), i4)
    k_anch_hi = NINT(0.45_r8 * REAL(nv, r8), i4)
  END IF
  DO k = k_anch_lo, k_anch_hi
    IF(w_nested(k) < 0.75_r8)CYCLE
    a3 = MAX(dp_ref_abs(k), 0.15_r8)
    c_anch = c_anch + g_env(k) / a3
    n_anch = n_anch + 1_i4
  END DO
  IF(n_anch == 0_i4)THEN
    DO k = NINT(0.20_r8 * REAL(nv, r8), i4), NINT(0.42_r8 * REAL(nv, r8), i4)
      IF(w_nested(k) < 0.50_r8)CYCLE
      a3 = MAX(dp_ref_abs(k), 0.15_r8)
      c_anch = c_anch + g_env(k) / a3
      n_anch = n_anch + 1_i4
    END DO
  END IF
  c_anch = MAX(c_anch / REAL(MAX(n_anch, 1_i4), r8), 1.0d-6)
  ! Effective numerical perpendicular floor estimate so updates step cleanly out of k_num
  IF(do_fixed_aniso)THEN
    k_num_est = 0.0_r8
  ELSE IF(do_uniform_q)THEN
    k_num_est = perp_ratio
  ELSE
    k_num_est = MAX(10.0_r8 * perp_ratio, 1.0d-6)
  END IF
  DO k = 0, nv
    sp_k = REAL(k, r8) * ds_p
    IF(sp_k < 0.06_r8)THEN
      a3 = MAX(dp_ref_abs(NINT(0.06_r8 * REAL(nv, r8), i4)), 0.15_r8)
    ELSE
      a3 = MAX(dp_ref_abs(k), 0.12_r8)
    END IF
    fac_k = g_env(k) / (c_anch * a3)
    IF(do_fixed_aniso)THEN
      fac_k = MIN(MAX(fac_k, 0.15_r8), 6.0_r8)
    ELSE IF(do_uniform_q)THEN
      fac_k = MIN(MAX(fac_k, 0.20_r8), 4.0_r8)
    ELSE IF(do_mask_sol .OR. do_lcfs_clamp .OR. do_mask_islands)THEN
      fac_k = MIN(MAX(fac_k, 0.12_r8), 8.0_r8)
    ELSE
      fac_k = MIN(MAX(fac_k, 0.20_r8), 5.0_r8)
    END IF
    IF(sp_k > 0.45_r8 .AND. (.NOT.do_uniform_q))fac_k = MIN(fac_k, 1.0_r8)
    d_eff_k = (kperp_of_sPhi(k) + k_num_est) * (fac_k**MERGE(0.75_r8, 0.8_r8, do_uniform_q)) - k_num_est
    ! Preserve full target anisotropy outside nested core:
    ! With fixed_aniso, alpha(s_Phi) scales BOTH kpar and kperp (constant anisotropy 1/perp_ratio),
    ! blending smoothly back to alpha=1 past s_stoch so gamma_sol keeps its exact SOL decay length.
    IF(do_fixed_aniso)THEN
      IF(s_stoch >= 0.97_r8)THEN
        b3 = kmax_f * perp_ratio
      ELSE
        b3 = (kmax_f * perp_ratio) * smoothstep5((s_stoch - sp_k) / 0.04_r8) + &
             perp_ratio * (1.0_r8 - smoothstep5((s_stoch - sp_k) / 0.04_r8))
      END IF
    ELSE IF(do_uniform_q)THEN
      IF(s_stoch >= 0.97_r8)THEN
        b3 = MIN(kmax_f * perp_ratio, 1.0d-3)
      ELSE
        b3 = MIN(kmax_f * perp_ratio, 1.0d-3) * smoothstep5((s_stoch - sp_k) / 0.04_r8) + &
             perp_ratio * (1.0_r8 - smoothstep5((s_stoch - sp_k) / 0.04_r8))
      END IF
    ELSE
      b3 = k_max * smoothstep5((0.28_r8 - sp_k) / 0.10_r8) + perp_ratio * (1.0_r8 - smoothstep5((0.28_r8 - sp_k) / 0.10_r8))
    END IF
    kperp_of_sPhi(k) = MIN(MAX(d_eff_k, k_min), b3)
    IF(do_fixed_aniso .AND. s_stoch < 0.97_r8)THEN
      w_reg = smoothstep5((s_stoch - sp_k) / 0.04_r8)
      kperp_of_sPhi(k) = EXP(w_reg * LOG(kperp_of_sPhi(k)) + (1.0_r8 - w_reg) * LOG(perp_ratio))
    END IF
    ! In masked island / SOL bands, raise kperp (or alpha) smoothly toward k_mask_hi inside the 3D SPD PDE
    IF((do_mask_sol .OR. do_mask_islands) .AND. w_nested(k) < 0.999_r8)THEN
      IF((.NOT.do_lcfs_clamp) .OR. sp_k < s_stoch)THEN
        kperp_of_sPhi(k) = EXP(w_nested(k) * LOG(kperp_of_sPhi(k)) + (1.0_r8 - w_nested(k)) * LOG(k_mask_hi))
      END IF
    END IF
  END DO
  ! Gentle log-space smoothing so kappa_perp(s_Phi) is C^1 smooth across islands
  log_kp = LOG(kperp_of_sPhi)
  CALL smooth_1d(nv, log_kp, 3)
  DO k = 0, nv
    kperp_of_sPhi(k) = MIN(MAX(EXP(log_kp(k)), k_min), k_max)
  END DO
  ! Optional outer-iteration under-relaxation on the final pass
  IF(ipass == npass_eff .AND. has_persist .AND. omega_kp < 0.999_r8)THEN
    DO k = 0, nv
      kperp_of_sPhi(k) = EXP((1.0_r8 - omega_kp) * LOG(MAX(kperp_persist(k), k_min)) + &
                             omega_kp * LOG(kperp_of_sPhi(k)))
      kperp_of_sPhi(k) = MIN(MAX(kperp_of_sPhi(k), k_min), k_max)
    END DO
  END IF
  ! Assemble SPD anisotropic conduction operator with kperp_new(s_Phi(T_0(x))) and solve for p_vec
  CALL sub_t%tick()
  IF(do_lcfs_clamp .AND. s_stoch < 0.97_r8)THEN
    CALL assemble_kperp_pdop(lag_rep, pdop, B_interp, T0_rloc, T_max, T_wall, &
      nhist, sPhi_T0, nv, kperp_of_sPhi, lag_rep%global%gbe, gamma_of_sPhi=gamma_sol, aniso_eps=aniso_eps_arg, &
      cache_bhat=qcache_bhat, cache_sphi=qcache_sphi, cache_det=qcache_det, &
      cache_goptmp=qcache_goptmp, cache_ready=qcache_ready)
  ELSE
    CALL assemble_kperp_pdop(lag_rep, pdop, B_interp, T0_rloc, T_max, T_wall, &
      nhist, sPhi_T0, nv, kperp_of_sPhi, lag_rep%global%gbe, aniso_eps=aniso_eps_arg, &
      cache_bhat=qcache_bhat, cache_sphi=qcache_sphi, cache_det=qcache_det, &
      cache_goptmp=qcache_goptmp, cache_ready=qcache_ready)
  END IF
  t_asm = t_asm + sub_t%tock()
  ! Decide between SPD diagonally scaled LU reuse (r_dyn <= 2) vs fresh LU factorization.
  ! Cap reused-LU PCG at 35 iterations (~0.5x LU cost); if unconverged, immediately
  ! refresh the base LU so reuse is strictly guaranteed never to be slower than LU.
  r_dyn = MAXVAL(kperp_of_sPhi / MAX(kperp_pre0, 1.0d-30)) / &
          MAX(MINVAL(kperp_of_sPhi / MAX(kperp_pre0, 1.0d-30)), 1.0d-30)
  CALL sub_t%tick()
  IF(r_dyn > 2.0_r8)THEN
    ! Large localized diffusivity jump (e.g. Pass 1 or IslandMask onset): refresh base LU directly
    CALL bj_pre0%delete(); DEALLOCATE(bj_pre0)
    CALL pdop0%delete(); DEALLOCATE(pdop0)
    pdop0 => pdop; NULLIFY(pdop)
    CALL create_bjacobi_pre(bj_pre0, 1)
    CALL set_bjacobi_fp32_lu(bj_pre0)
    bj_pre0%A => pdop0
    ds_pre%base_pre => bj_pre0
    kperp_pre0 = kperp_of_sPhi
    n_fac_p = n_fac_p + 1_i4
    CALL create_cg_solver(cg_sol)
    cg_sol%A => pdop0
    cg_sol%pre => bj_pre0
    cg_sol%its = 8000
    cg_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-18)
    cg_sol%rtol = 1.0d-10
    cg_sol%pm = .FALSE.
    CALL p_vec%set(0.0_r8)
    CALL rhs_work%add(0.0_r8, 1.0_r8, rhs_Q)
    CALL cg_sol%apply(p_vec, rhs_work)
    res_norm = SQRT(MAX(rhs_work%dot(rhs_work), 0.0_r8))
    cg_its_tot = cg_its_tot + cg_sol%cits
    CALL cg_sol%delete(); DEALLOCATE(cg_sol)
    t_p0 = t_p0 + sub_t%tock()
  ELSE
    ! Reuse factored bj_pre0 via exact SPD diagonal similarity scaling: P_k^{-1} = S_k * P_0^{-1} * S_k
    CALL pdop0%D%get_local(d0_vals)
    CALL pdop%D%get_local(dk_vals)
    CALL scale_vec%get_local(sc_vals)
    DO i = 1, lag_rep%ne
      sc_vals(i) = SQRT(MAX(d0_vals(i), 1.0d-30) / MAX(dk_vals(i), 1.0d-30))
    END DO
    CALL scale_vec%restore_local(sc_vals)
    DEALLOCATE(d0_vals, dk_vals, sc_vals)
    NULLIFY(d0_vals, dk_vals, sc_vals)
    CALL create_cg_solver(cg_sol)
    cg_sol%A => pdop
    cg_sol%pre => ds_pre
    cg_sol%its = 35
    cg_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-18)
    cg_sol%rtol = 1.0d-10
    cg_sol%pm = .FALSE.
    CALL p_vec%set(0.0_r8)
    CALL rhs_work%add(0.0_r8, 1.0_r8, rhs_Q)
    CALL cg_sol%apply(p_vec, rhs_work)
    res_norm = SQRT(MAX(rhs_work%dot(rhs_work), 0.0_r8))
    cg_its_tot = cg_its_tot + cg_sol%cits
    CALL cg_sol%delete(); DEALLOCATE(cg_sol)
    t_cg = t_cg + sub_t%tock()
    IF(res_norm > MAX(1.0d-9 * rhs_norm, 1.0d-17))THEN
      ! Reused preconditioner did not converge within 35 iters: refresh base LU & finish solve
      CALL sub_t%tick()
      CALL bj_pre0%delete(); DEALLOCATE(bj_pre0)
      CALL pdop0%delete(); DEALLOCATE(pdop0)
      pdop0 => pdop; NULLIFY(pdop)
      CALL create_bjacobi_pre(bj_pre0, 1)
      CALL set_bjacobi_fp32_lu(bj_pre0)
      bj_pre0%A => pdop0
      ds_pre%base_pre => bj_pre0
      kperp_pre0 = kperp_of_sPhi
      n_fac_p = n_fac_p + 1_i4
      CALL create_cg_solver(cg_sol)
      cg_sol%A => pdop0
      cg_sol%pre => bj_pre0
      cg_sol%its = 8000
      cg_sol%atol = MAX(1.0d-10 * rhs_norm, 1.0d-18)
      cg_sol%rtol = 1.0d-10
      cg_sol%pm = .FALSE.
      CALL p_vec%set(0.0_r8)
      CALL rhs_work%add(0.0_r8, 1.0_r8, rhs_Q)
      CALL cg_sol%apply(p_vec, rhs_work)
      res_norm = SQRT(MAX(rhs_work%dot(rhs_work), 0.0_r8))
      cg_its_tot = cg_its_tot + cg_sol%cits
      CALL cg_sol%delete(); DEALLOCATE(cg_sol)
      t_p0 = t_p0 + sub_t%tock()
    ELSE
      CALL pdop%delete(); DEALLOCATE(pdop); NULLIFY(pdop)
    END IF
  END IF
END DO
IF(npass_eff > 0_i4)THEN
  CALL ds_pre%delete()
  CALL scale_vec%delete(); DEALLOCATE(scale_vec)
END IF
CALL bj_pre0%delete(); DEALLOCATE(bj_pre0)
CALL pdop0%delete(); DEALLOCATE(pdop0); NULLIFY(pdop0)
IF(ALLOCATED(qcache_bhat))DEALLOCATE(qcache_bhat, qcache_sphi, qcache_det, qcache_goptmp)
IF(PRESENT(kperp_persist))kperp_persist = kperp_of_sPhi
CALL T0_rloc%delete()
CALL rhs_work%delete(); DEALLOCATE(rhs_work)
CALL rhs_Q%delete(); DEALLOCATE(rhs_Q)
!--- 6. Final Phi(p) profile & physical amplitude scaling (hold_p0 vs natural pedestal-loss scale)
CALL p_vec%get_local(vals)
pmax_loc = MAXVAL(vals)
! Enforce strict non-negativity against roundoff
DO i = 1, lag_rep%ne
  IF(vals(i) < 0.0_r8)vals(i) = 0.0_r8
END DO
CALL p_vec%restore_local(vals)
DEALLOCATE(vals)
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(pmax_loc, pmax_curr, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#else
pmax_curr = pmax_loc
#endif
CALL build_phi_cdf_of_T(mesh, lag_rep, B_interp, p_vec, pmax_curr, 0.0_r8, &
  state%taxis, state%nfp, qord, nhist, sPhi_curr)
p_of_sPhi(0) = 1.0_r8
p_of_sPhi(nv) = 0.0_r8
idx_lo = 0
DO k = 1, nv - 1
  sp_k = REAL(k, r8) * ds_p
  DO WHILE(idx_lo < nhist - 1 .AND. sPhi_curr(idx_lo + 1) < sp_k)
    idx_lo = idx_lo + 1
  END DO
  IF(sPhi_curr(idx_lo + 1) > sPhi_curr(idx_lo) + 1.0d-30)THEN
    frac = (sp_k - sPhi_curr(idx_lo)) / (sPhi_curr(idx_lo + 1) - sPhi_curr(idx_lo))
  ELSE
    frac = 0.0_r8
  END IF
  s_loc = (REAL(idx_lo, r8) + MIN(MAX(frac, 0.0_r8), 1.0_r8)) / REAL(nhist, r8)
  p_of_sPhi(k) = MAX(1.0_r8 - s_loc, 0.0_r8)
END DO
IF(npass_eff == 0)p0_of_sPhi = p_of_sPhi
IF(do_direct .OR. (s_stoch >= 0.97_r8 .AND. MINVAL(w_nested) > 0.99_r8))THEN
  p_scale_fin = p_ref(0) / MAX(pmax_curr, 1.0d-30)
ELSE
  ! Match nested core gradient weighted by w_nested on s_Phi in [0.12, min(0.45/0.85, s_stoch)]
  slope_num = 0.0_r8; slope_den = 0.0_r8
  k_sl_hi = NINT(MIN(MERGE(0.85_r8, 0.45_r8, do_fixed_aniso), MAX(s_stoch - 0.02_r8, 0.25_r8)) * REAL(nv, r8), i4)
  DO k = NINT(0.12_r8 * REAL(nv, r8), i4), k_sl_hi
    c3 = w_nested(k)
    a3 = c3 * MAX((p_of_sPhi(k - 1) - p_of_sPhi(k + 1)) / (2.0_r8 * ds_p), 0.0_r8) * pmax_curr
    b3 = c3 * dp_ref_abs(k) * p_ref(0)
    slope_num = slope_num + a3 * b3
    slope_den = slope_den + a3 * a3
  END DO
  IF(slope_den > 1.0d-30)THEN
    p_scale_fin = MIN(slope_num / slope_den, p_ref(0) / MAX(pmax_curr, 1.0d-30))
  ELSE
    p_scale_fin = p_ref(0) / MAX(pmax_curr, 1.0d-30)
  END IF
  IF(do_hold_p0)THEN
    p_scale_fin = MIN(p_ref(0) / MAX(pmax_curr, 1.0d-30), 1.45_r8 * p_scale_fin)
  END IF
END IF
CALL p_vec%scale(p_scale_fin)
k_ratio_min = MINVAL(kperp_of_sPhi) / MAX(perp_ratio, 1.0d-30)
k_ratio_max = MAXVAL(kperp_of_sPhi) / MAX(perp_ratio, 1.0d-30)
IF(do_fixed_aniso)THEN
  aniso_min = (1.0_r8 - perp_ratio) / MAX(perp_ratio, 1.0d-30)
  aniso_max = aniso_min
ELSE
  aniso_min = (1.0_r8 - MAXVAL(kperp_of_sPhi)) / MAX(MAXVAL(kperp_of_sPhi), 1.0d-30)
  aniso_max = (1.0_r8 - MINVAL(kperp_of_sPhi)) / MAX(MINVAL(kperp_of_sPhi), 1.0d-30)
END IF
p_sol_max = 0.0_r8
IF(s_stoch < 0.95_r8)THEN
  p_sol_max = MAXVAL(p_of_sPhi(MIN(NINT((s_stoch + 0.04_r8) * REAL(nv, r8), i4), nv):nv))
END IF
IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1))) &
  WRITE(*,'(4X,A,I5,A,I2,A,2ES9.2,A,2ES9.2,A,F6.3,A,F6.3,A,ES9.2,A,4F6.2,A)') &
  'KperpMatched: cg_its=', cg_its_tot, '  nfac=', n_fac_p, '  kp/kp0=[', k_ratio_min, k_ratio_max, &
  ']  kpar/kp=[', aniso_min, aniso_max, ']  p0/pref=', (pmax_curr*p_scale_fin)/MAX(p_ref(0), 1.0d-30), &
  '  p(0.35)/p0=', p_of_sPhi(NINT(0.35_r8 * REAL(nv, r8), i4)), '  p_sol/p0=', p_sol_max, &
  '  t(asm,p0,cg,cdf)=[', t_asm, t_p0, t_cg, t_cdf, ']'
IF(PRESENT(diag_file))THEN
  IF(LEN_TRIM(diag_file) > 0 .AND. oft_env%head_proc)THEN
    OPEN(NEWUNIT=io_u, FILE=TRIM(diag_file), STATUS='REPLACE')
    WRITE(io_u, '(A,ES11.3,A,2ES10.2,A,2ES10.2,A,F6.3)') '# KperpMatched diag: perp0=', perp_ratio, &
      ' kp/kp0=[', k_ratio_min, k_ratio_max, '] kpar/kp=[', aniso_min, aniso_max, '] s_stoch=', s_stoch
    WRITE(io_u, '(A)') '# s_Phi  p0_norm  p_norm  kperp_over_kperp0  kpar_over_kperp  p_ref[Pa]  p_final[Pa]  w_nested  gamma_sol'
    DO k = 0, nv
      sp_k = REAL(k, r8) * ds_p
      WRITE(io_u, '(9ES16.7)') sp_k, p0_of_sPhi(k), p_of_sPhi(k), &
        kperp_of_sPhi(k) / MAX(perp_ratio, 1.0d-30), &
        MERGE(aniso_min, (1.0_r8 - kperp_of_sPhi(k)) / MAX(kperp_of_sPhi(k), 1.0d-30), do_fixed_aniso), &
        p_ref(k), p_of_sPhi(k) * pmax_curr * p_scale_fin, w_nested(k), gamma_sol(k)
    END DO
    CLOSE(io_u)
  END IF
END IF
DEALLOCATE(sPhi_T0, sPhi_curr, p0_of_sPhi, p_of_sPhi, Q_of_sT, g_raw, g_med3, g_env, p_ref, dp_ref_abs, kperp_of_sPhi, kperp_pre0, log_kp, w_nested, gamma_sol, q_tab)
DEBUG_STACK_POP
END SUBROUTINE equil_solve_kperp_matched_p
!------------------------------------------------------------------------------
!> Configure single-block Block-Jacobi LU sub-solver to use FP32 STRUMPACK LU
!! with row_perm = .FALSE. inside FP64 outer PCG (faster factorization, ~32% less RAM).
!------------------------------------------------------------------------------
SUBROUTINE set_bjacobi_fp32_lu(bj_pre)
CLASS(oft_solver), INTENT(inout) :: bj_pre
IF(ASSOCIATED(bj_pre%pre))THEN
  SELECT TYPE(lu_sub => bj_pre%pre)
    CLASS IS(oft_lusolver)
      lu_sub%single_prec = .TRUE.
      lu_sub%row_perm = .FALSE.
  END SELECT
END IF
END SUBROUTINE set_bjacobi_fp32_lu
END MODULE mhd_eq3_diag
