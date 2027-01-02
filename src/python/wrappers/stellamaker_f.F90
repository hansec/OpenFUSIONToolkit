!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file stellamaker_f.F90
!
!> Fortran part of Python wrapper for StellaMaker 3D MHD equilibrium functionality
!!
!! Exposes the production 5-field (B, V) fixed-point 3D MHD equilibrium solver
!! (\ref mhd_eq3), anisotropic flux-surface marker and pressure solvers
!! (\ref mhd_eq3_diag), and free-boundary coil / Biot-Savart harmonic lift
!! infrastructure (\ref mhd_eq3_freeb) to Python via `ISO_C_BINDING`.
!!
!! @authors Chris Hansen
!! @date January 2027
!! @ingroup doxy_oft_python
!---------------------------------------------------------------------------------
MODULE stellamaker_f
USE iso_c_binding, ONLY: c_int, c_double, c_char, c_loc, c_null_char, c_ptr, &
  c_f_pointer, c_bool, c_null_ptr, c_associated
!---Base
USE oft_base
USE oft_io, ONLY: hdf5_write, hdf5_read, hdf5_field_exist, xdmf_plot_file, oft_file_exist
!---Grid
USE oft_mesh_type, ONLY: oft_mesh, mesh_findcell, mesh_findcell2
USE multigrid, ONLY: multigrid_mesh, multigrid_reset
!---Linear Algebra
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
!---FEM
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lag_basis, ONLY: oft_lag_setup, oft_scalar_fem, oft_3D_lagrange_cast, lagrange_vector_unpack
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp, oft_lag_vgetmop, oft_lag_vproject
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, oft_hcurl_grad_rinterp, &
  oft_hcurl_grad_cinterp
!---Physics
USE taylor, ONLY: taylor_vacuum, oft_taylor_ifield
USE mhd_utils, ONLY: mu0
USE mhd_eq3, ONLY: xmhd_sub_fields, xmhd_ML_lagrange, xmhd_ML_vlagrange, &
  xmhd_ML_H1, xmhd_ML_H1grad, xmhd_ML_hcurl, xmhd_ML_hcurl_grad, &
  xmhd_taxis, xmhd_minlev, xmhd_bnorm_force, den_scale, xmhd_si_pre_only, &
  mhd_eq3_setup, mhd_eq3_relax, mhd_eq3_cleanup, mhd_eq3_get_eta, &
  mhd_eq3_sync_B
USE mhd_eq3_diag, ONLY: equil_profile_spec, equil_bs_state, equil_bs_init, &
  equil_bs_delete, equil_eval_profile, equil_solve_marker_T, equil_calibrate_transport_p, &
  equil_solve_transport_p, equil_l2_project, equil_project_profiles, equil_volume_binning, &
  equil_trace_surfaces, equil_detect_lcfs, equil_compute_bootstrap, equil_eval_diagnostics, &
  equil_eval_poloidal_grid, equil_set_ext_lam, equil_set_ext_p, equil_interp_sphi_table, &
  equil_aa_state, equil_aa_init, equil_aa_step, equil_aa_delete, &
  equil_eval_pdop_rhs, equil_solve_fixed_p, equil_solve_kperp_matched_p
USE mhd_eq3_freeb, ONLY: freeb_state, freeb_load_coils, freeb_set_coils, freeb_init_vacuum, &
  freeb_level2_update, freeb_project_eta, freeb_add_tokamak_seed, freeb_add_tok2d, &
  freeb_init_vmec3d, freeb_delete
!---Wrappers
USE oft_base_f, ONLY: copy_string, copy_string_rev
IMPLICIT NONE
#include "local.h"
!---------------------------------------------------------------------------------
!> StellaMaker settings structure for C/Python interop
!!
!! Fields are grouped strictly by C type (`c_double`, then `c_int`, then `c_bool`)
!! to ensure unambiguous struct layout across Fortran and Python `ctypes.Structure`.
!!
!! `profile_mode` enum values:
!! - `0`: `kperp_matched` (default calibrated 3D SPD anisotropic conduction)
!! - `1`: `direct_transport` (single-pass 3D SPD conduction with prescribed kperp/Q)
!! - `2`: `transport_target` (SP-5 calibrated smooth transport source)
!! - `3`: `marker_lcfs` (direct projection of kinetic profile onto marker T)
!! - `4`: `fixed_conduction` (exact fixed conduction RHS `bQ`)
!---------------------------------------------------------------------------------
TYPE, BIND(C) :: stellamaker_settings_type
  !--- Real (c_double) parameters
  REAL(KIND=c_double) :: perp_ratio = 1.0d-4 !< Anisotropic marker/pressure diffusion ratio kperp/kpar
  REAL(KIND=c_double) :: dt_relax = 2.0d-3 !< Initial Backward Euler relaxation timestep [s]
  REAL(KIND=c_double) :: dt_max = -1.0d0 !< Maximum SER timestep [s] (<= dt_relax disables SER)
  REAL(KIND=c_double) :: ser_factor = 1.6d0 !< Multiplicative SER timestep growth factor
  REAL(KIND=c_double) :: bs_omega = 0.5d0 !< Bootstrap Picard under-relaxation factor
  REAL(KIND=c_double) :: aa_beta = -1.0d0 !< Anderson mixing parameter (<= 0 uses bs_omega)
  REAL(KIND=c_double) :: nl_tol_max = 1.0d-4 !< Coarsest inexact Newton tolerance
  REAL(KIND=c_double) :: nl_tol_min = 1.0d-7 !< Tightest inexact Newton tolerance
  REAL(KIND=c_double) :: si_min = -1.0d0 !< Optional xmhd_si override (< 0 disables)
  REAL(KIND=c_double) :: fb_tol = 1.0d-2 !< Force-balance convergence tolerance (<= 0 disables)
  REAL(KIND=c_double) :: bs_tol = 1.0d-2 !< Bootstrap residual convergence tolerance
  REAL(KIND=c_double) :: dB_tol = 1.0d-4 !< Relative magnetic-field change convergence tolerance
  REAL(KIND=c_double) :: target_beta = -1.0d0 !< Target volume-averaged beta fraction (< 0 disables)
  REAL(KIND=c_double) :: target_Eth = 0.0d0 !< Target stored thermal energy [J] (<= 0 disables)
  REAL(KIND=c_double) :: helical_bs_cut = 0.5d0 !< Island-flattening |grad T| threshold for lam_bs
  REAL(KIND=c_double) :: marker_core_cut = 0.0d0 !< Optional 2nd-pass core marker source cutoff in (0,1)
  REAL(KIND=c_double) :: trace_phi_frac = 0.0d0 !< Launch toroidal plane fraction of one field period (2*pi/nfp)
  REAL(KIND=c_double) :: vac_R0 = 1.5d0 !< Reference major radius R0 [m] for vacuum/freeb loop init
  REAL(KIND=c_double) :: vac_Z0 = 0.0d0 !< Reference vertical position Z0 [m] for vacuum/freeb loop init
  REAL(KIND=c_double) :: eta_vac_ratio = 10.0d0 !< Free-boundary SOL/vacuum resistivity multiplier
  REAL(KIND=c_double) :: freeb_omega = 0.5d0 !< Under-relaxation for Level-2 free-boundary update
  REAL(KIND=c_double) :: freeb_init_lcfs_s = 0.85d0 !< Fallback initial s_lcfs before closed surfaces form
  REAL(KIND=c_double) :: freeb_fix_lcfs_s = -1.0d0 !< Fixed s_lcfs override (< 0 enables dynamic detection)
  REAL(KIND=c_double) :: freeb_seed_Ip = 0.0d0 !< Optional Bennett seed toroidal current [A] for tokamak startup
  REAL(KIND=c_double) :: freeb_seed_R = 1.50d0 !< Seed center major radius [m]
  REAL(KIND=c_double) :: freeb_seed_a = 0.30d0 !< Seed Bennett core radius [m]
  REAL(KIND=c_double) :: kperp_min_fac = 0.02d0 !< Lower clamp factor in kperp_matched mode
  REAL(KIND=c_double) :: kperp_max_fac = 100.0d0 !< Upper clamp factor in kperp_matched mode
  REAL(KIND=c_double) :: kperp_env_hw = 0.06d0 !< Local upper-envelope half-window in s_Phi
  REAL(KIND=c_double) :: kperp_mask_max = 5.0d-5 !< Maximum kperp in masked island/SOL bands
  REAL(KIND=c_double) :: kperp_omega = 0.5d0 !< Log-space outer under-relaxation on kperp(s_Phi)
  !--- Integer (c_int) parameters
  INTEGER(KIND=c_int) :: profile_mode = 0 !< 0=kperp_matched, 1=direct_transport, 2=transport_target, 3=marker_lcfs, 4=fixed_conduction
  INTEGER(KIND=c_int) :: ns = 80 !< Number of 1D flux-surface bins
  INTEGER(KIND=c_int) :: ntr = 48 !< Number of traced field lines
  INTEGER(KIND=c_int) :: nfp_trace = 120 !< Field-line tracing length in field periods
  INTEGER(KIND=c_int) :: n_outer = 15 !< Maximum number of outer Picard iterations
  INTEGER(KIND=c_int) :: nsteps_inner = 6 !< Inner Backward Euler steps per outer iteration
  INTEGER(KIND=c_int) :: nsteps_first = 10 !< Inner Backward Euler steps on outer iteration 1
  INTEGER(KIND=c_int) :: divclean_freq = 1 !< Divergence-cleaning frequency in outer iterations
  INTEGER(KIND=c_int) :: aa_depth = 0 !< Anderson acceleration history depth (0 = plain Picard)
  INTEGER(KIND=c_int) :: freeb_mode = 0 !< 0=fixed-boundary, 1=Level-1 shell, 2=Level-2 open Biot-Savart
  INTEGER(KIND=c_int) :: freeb_start_iter = 1 !< First outer iteration for Level-2 boundary updates
  INTEGER(KIND=c_int) :: kperp_n_passes = 5 !< Calibration passes in kperp_matched mode
  INTEGER(KIND=c_int) :: booz_mmax = 6 !< Maximum Boozer poloidal mode number m
  INTEGER(KIND=c_int) :: booz_nmax = 6 !< Maximum Boozer toroidal mode number |n|
  !--- Logical (c_bool) parameters
  LOGICAL(KIND=c_bool) :: enable_bootstrap = .FALSE. !< Enable self-consistent Redl-Landreman bootstrap current
  LOGICAL(KIND=c_bool) :: freeze_lam_bs = .FALSE. !< Freeze lambda_bs during solve
  LOGICAL(KIND=c_bool) :: helical_bs_flatten = .FALSE. !< Suppress lambda_bs inside islands via |grad T|
  LOGICAL(KIND=c_bool) :: marker_use_mg = .FALSE. !< Use p-MG preconditioner in marker T solve
  LOGICAL(KIND=c_bool) :: eval_j_proj = .FALSE. !< Compute L2-projected continuous J and weak force balance
  LOGICAL(KIND=c_bool) :: use_psi_profile = .FALSE. !< Evaluate analytic kinetic profiles on s_psi
  LOGICAL(KIND=c_bool) :: taper_edge = .FALSE. !< Smoothly taper bootstrap current near edge
  LOGICAL(KIND=c_bool) :: reset_V = .FALSE. !< Reset velocity V to zero at start of each outer iteration
  LOGICAL(KIND=c_bool) :: inexact_nl = .FALSE. !< Residual-slaved inexact inner Newton tolerance
  LOGICAL(KIND=c_bool) :: adaptive_nl_tol = .TRUE. !< Stage-adaptive inner Newton tolerance
  LOGICAL(KIND=c_bool) :: si_pre_only = .FALSE. !< Apply semi-implicit stabilization in preconditioner only
  LOGICAL(KIND=c_bool) :: verbose_inner = .FALSE. !< Print per-step inner Backward Euler diagnostics
  LOGICAL(KIND=c_bool) :: pm = .FALSE. !< Print detailed linear/nonlinear solver progress
  LOGICAL(KIND=c_bool) :: kperp_hold_p0 = .FALSE. !< Hold core peak pressure near p_ref(0)
  LOGICAL(KIND=c_bool) :: kperp_uniform_q = .TRUE. !< Use uniform nested heating source Q
  LOGICAL(KIND=c_bool) :: kperp_lcfs_clamp = .TRUE. !< Volumetric SPD p=0 clamp outside traced T_LCFS
  LOGICAL(KIND=c_bool) :: kperp_mask_islands = .TRUE. !< Elevate diffusivity in traced interior island bands
  LOGICAL(KIND=c_bool) :: kperp_mask_sol = .FALSE. !< Elevate diffusivity in SOL instead of LCFS clamp
  LOGICAL(KIND=c_bool) :: kperp_fixed_aniso = .TRUE. !< Scale both kpar and kperp at fixed anisotropy 1/perp_ratio
  LOGICAL(KIND=c_bool) :: extract_boozer = .FALSE. !< Extract field-line Boozer spectrum on final trace
  LOGICAL(KIND=c_bool) :: booz_stel_sym = .TRUE. !< Assume stellarator symmetry in Boozer extraction
  LOGICAL(KIND=c_bool) :: booz_hanning = .TRUE. !< Use Hanning-windowed O(1/L^3) iota/c0 regression
END TYPE stellamaker_settings_type
!---------------------------------------------------------------------------------
!> StellaMaker global equilibrium statistics structure for C/Python interop
!!
!! Fields are grouped strictly by C type (`c_double`, then `c_int`).
!---------------------------------------------------------------------------------
TYPE, BIND(C) :: stellamaker_stats_type
  REAL(KIND=c_double) :: beta_avg = 0.0d0 !< Volume-averaged plasma beta (fraction)
  REAL(KIND=c_double) :: I_tor_tot = 0.0d0 !< Total toroidal current [A]
  REAL(KIND=c_double) :: I_bs_pred = 0.0d0 !< Predicted total bootstrap current [A]
  REAL(KIND=c_double) :: E_mag = 0.0d0 !< Full-device magnetic energy [J]
  REAL(KIND=c_double) :: E_th = 0.0d0 !< Full-device thermal energy [J]
  REAL(KIND=c_double) :: E_kin = 0.0d0 !< Full-device kinetic energy [J]
  REAL(KIND=c_double) :: V_tot = 0.0d0 !< Full-device mesh volume [m^3]
  REAL(KIND=c_double) :: V_lcfs = 0.0d0 !< Full-device closed plasma volume [m^3]
  REAL(KIND=c_double) :: V_open = 0.0d0 !< Full-device open SOL/vacuum volume [m^3]
  REAL(KIND=c_double) :: s_lcfs = 1.0d0 !< Normalized marker LCFS value
  REAL(KIND=c_double) :: Phi_t = 0.0d0 !< Total mesh toroidal flux [Wb]
  REAL(KIND=c_double) :: Phi_lcfs = 0.0d0 !< Closed plasma toroidal flux [Wb]
  REAL(KIND=c_double) :: R_ax0 = 0.0d0 !< Magnetic axis major radius at phi=0 [m]
  REAL(KIND=c_double) :: Z_ax0 = 0.0d0 !< Magnetic axis vertical coordinate at phi=0 [m]
  REAL(KIND=c_double) :: R_out0 = 0.0d0 !< Outboard wall major radius at phi=0 [m]
  REAL(KIND=c_double) :: R_lcfs0 = 0.0d0 !< Outboard LCFS major radius at phi=0, Z=Z_ax0 [m]
  REAL(KIND=c_double) :: s_stoch = 1.0d0 !< Traced closed-surface toroidal flux fraction Phi_LCFS/Phi_tot
  REAL(KIND=c_double) :: a_eff = 0.0d0 !< Effective minor radius [m]
  REAL(KIND=c_double) :: iota_ax = 0.0d0 !< Rotational transform on axis
  REAL(KIND=c_double) :: iota_mid = 0.0d0 !< Rotational transform at mid-radius
  REAL(KIND=c_double) :: iota_edge = 0.0d0 !< Rotational transform at edge
  REAL(KIND=c_double) :: R_fb_all = 0.0d0 !< Full-volume force-balance residual
  REAL(KIND=c_double) :: R_fb_perp = 0.0d0 !< Perpendicular force-balance residual
  REAL(KIND=c_double) :: R_fb_par = 0.0d0 !< Parallel pressure alignment error
  REAL(KIND=c_double) :: R_fb_core = 0.0d0 !< Core force-balance residual
  REAL(KIND=c_double) :: R_fb_edge = 0.0d0 !< Edge force-balance residual
  REAL(KIND=c_double) :: R_fb_isl = 0.0d0 !< Island/separatrix band force-balance residual
  REAL(KIND=c_double) :: R_fb_vac = 0.0d0 !< Outer vacuum buffer force-balance residual
  REAL(KIND=c_double) :: R_fb_mag = 0.0d0 !< Magnetic-pressure normalized force-balance residual
  REAL(KIND=c_double) :: R_fb_mag_core = 0.0d0 !< Core magnetic-pressure normalized force-balance residual
  REAL(KIND=c_double) :: R_fb_gB2 = 0.0d0 !< Strong-form grad(B^2/2mu0)-normalized residual
  REAL(KIND=c_double) :: R_fb_gB2_core = 0.0d0 !< Core strong-form grad(B^2/2mu0)-normalized residual
  REAL(KIND=c_double) :: R_fb_weak_p = 0.0d0 !< Weak-form grad(p)-normalized residual
  REAL(KIND=c_double) :: R_fb_weak_p_core = 0.0d0 !< Core weak-form grad(p)-normalized residual
  REAL(KIND=c_double) :: R_fb_weak_gB2 = 0.0d0 !< Weak-form grad(B^2/2mu0)-normalized residual
  REAL(KIND=c_double) :: R_fb_weak_gB2_core = 0.0d0 !< Core weak-form grad(B^2/2mu0)-normalized residual
  REAL(KIND=c_double) :: R_fb_proj = 0.0d0 !< Projected-J force-balance residual
  REAL(KIND=c_double) :: R_fb_proj_core = 0.0d0 !< Core projected-J force-balance residual
  REAL(KIND=c_double) :: J_core_frac = 0.0d0 !< Core current L2 fraction
  REAL(KIND=c_double) :: J_edge_frac = 0.0d0 !< Edge current L2 fraction
  REAL(KIND=c_double) :: J_isl_ratio = 0.0d0 !< Island-band current L2 ratio
  REAL(KIND=c_double) :: J_vac_ratio = 0.0d0 !< Vacuum-buffer current L2 ratio
  REAL(KIND=c_double) :: J_sol_ratio = 0.0d0 !< SOL current L2 ratio
  REAL(KIND=c_double) :: F_qs_rel = 0.0d0 !< Relative two-term quasi-symmetry error
  REAL(KIND=c_double) :: F_qs_sax = 0.0d0 !< Saxena-normalized two-term quasi-symmetry error
  REAL(KIND=c_double) :: jdotB_match = 0.0d0 !< Relative discrepancy between <J.B> and <J_bs.B>
  REAL(KIND=c_double) :: bs_res = 0.0d0 !< Final bootstrap fixed-point residual
  REAL(KIND=c_double) :: dB_rel = 0.0d0 !< Final relative magnetic-field step change
  REAL(KIND=c_double) :: dBn_rel = 0.0d0 !< Final Level-2 free-boundary normal-field change
  REAL(KIND=c_double) :: alpha_img = 0.0d0 !< Final Level-2 poloidal image-current coefficient
  REAL(KIND=c_double) :: T_max = 0.0d0 !< Peak marker temperature T_max
  REAL(KIND=c_double) :: T0 = 0.0d0 !< Core temperature T0 [eV] (after any target_beta calibration)
  INTEGER(KIND=c_int) :: n_tr_good = 0 !< Number of closed non-stochastic traced field lines
  INTEGER(KIND=c_int) :: ntr = 0 !< Total number of traced field lines
  INTEGER(KIND=c_int) :: ns = 0 !< Number of 1D flux-surface bins
  INTEGER(KIND=c_int) :: lits_cum = 0 !< Cumulative linear (GMRES) iterations
  INTEGER(KIND=c_int) :: nlits_cum = 0 !< Cumulative nonlinear (Newton) iterations
  INTEGER(KIND=c_int) :: n_outer_done = 0 !< Outer Picard iterations completed
END TYPE stellamaker_stats_type
!---------------------------------------------------------------------------------
!> StellaMaker wrapper instance owning FE spaces, solution fields, and solver state
!---------------------------------------------------------------------------------
TYPE :: stellamaker_obj
  INTEGER(i4) :: order = 2 !< MHD FE polynomial order
  INTEGER(i4) :: marker_order = 0 !< Optional decoupled scalar marker order (0 -> match order)
  INTEGER(i4) :: t_order = 2 !< Effective marker FE order
  INTEGER(i4) :: t_qord = 6 !< Quadrature order for diagnostics and binning
  INTEGER(i4) :: minlev = -1 !< Minimum multigrid level
  INTEGER(i4) :: nfp = 3 !< Number of toroidal field periods
  INTEGER(i4) :: qs_N = 0 !< Quasi-symmetry helicity N
  INTEGER(i4) :: lits_cum = 0 !< Cumulative linear iterations from last solve
  INTEGER(i4) :: nlits_cum = 0 !< Cumulative nonlinear iterations from last solve
  INTEGER(i4) :: n_outer_done = 0 !< Outer iterations completed in last solve
  LOGICAL :: use_decoupled_T = .FALSE. !< Marker T uses separate higher-order Lagrange space?
  LOGICAL :: setup_done = .FALSE. !< FE spaces and vectors constructed?
  LOGICAL :: xmhd_ready = .FALSE. !< Persistent 5-field mhd_eq3 solver initialized?
  LOGICAL :: coils_loaded = .FALSE. !< Free-boundary coil segments or TF loaded?
  LOGICAL :: ic_set = .FALSE. !< Initial magnetic field B populated?
  LOGICAL :: loaded_rst = .FALSE. !< Initial magnetic field loaded from checkpoint?
  LOGICAL :: solved = .FALSE. !< Equilibrium solve or initial diagnostic evaluation completed?
  LOGICAL :: io_ready = .FALSE. !< XDMF plot file initialized?
  LOGICAL :: has_ext_p = .FALSE. !< External tabular pressure profile active?
  LOGICAL :: has_ext_lam = .FALSE. !< External tabular lambda_bs/inductive profile active?
  LOGICAL :: has_kperp_in = .FALSE. !< In-memory kperp(s_Phi) table provided?
  LOGICAL :: has_q_in = .FALSE. !< In-memory Q(s_Phi) table provided?
  LOGICAL :: fix_Ip_target = .FALSE. !< Closed-loop inductive drive controller active?
  REAL(r8) :: T_max = 0.0_r8 !< Peak marker T from latest solve
  REAL(r8) :: ekin_full = 0.0_r8 !< Full-torus kinetic energy [J]
  REAL(r8) :: bs_res = 0.0_r8 !< Latest bootstrap residual
  REAL(r8) :: dB_rel = 0.0_r8 !< Latest relative B-field change
  REAL(r8) :: dBn_rel = 0.0_r8 !< Latest Level-2 boundary B_n relative change
  REAL(r8) :: alpha_img = 0.0_r8 !< Latest Level-2 poloidal image coefficient
  REAL(r8) :: target_Itor = 0.0_r8 !< Optional target toroidal current [A]
  REAL(r8) :: ip_ctrl_omega = 0.6_r8 !< Gain for closed-loop fix_Ip_target controller
  REAL(r8) :: ext_lam_scale = 1.0_r8 !< Scale factor for external inductive lambda profile
  REAL(r8) :: lam_avg_ext = 0.0_r8 !< Trapezoidal average of lam_ext_orig over [0,1]
  REAL(r8) :: cd_I_target = 0.0_r8 !< Prescribed Gaussian ECCD driven current [A]
  REAL(r8) :: cd_s0 = 0.25_r8 !< Gaussian ECCD center in s_psi
  REAL(r8) :: cd_sigma = 0.08_r8 !< Gaussian ECCD width in s_psi
  REAL(r8) :: s_stoch_persist = -1.0_r8 !< Persistent traced chaotic boundary s_Phi
  REAL(r8) :: kperp_persist(0:300) = -1.0_r8 !< Persistent calibrated kperp(s_Phi) table
  REAL(r8) :: w_nested_persist(0:300) = -1.0_r8 !< Persistent nested-surface mask w_nested(s_Phi)
  REAL(r8) :: kperp_in(0:300) = -1.0_r8 !< Caller-provided kperp(s_Phi) table for direct_transport
  REAL(r8) :: q_in(0:300) = -1.0_r8 !< Caller-provided heating source Q(s_Phi) table
  REAL(r8), ALLOCATABLE :: lam_ext_orig(:) !< Original external lambda profile [0:ns]
  REAL(r8), ALLOCATABLE :: p_ext_orig(:) !< Original external pressure profile [0:ns]
  TYPE(multigrid_mesh), POINTER :: ml_mesh => NULL() !< Owned 3D periodic multigrid mesh
  TYPE(oft_ml_fem_type), POINTER :: ML_lag_T => NULL() !< Scalar Lagrange FE space for marker T
  TYPE(xml_node), POINTER :: xml_node => NULL() !< Optional XML root/<xmhd>/<pre> node
  CLASS(oft_vector), POINTER :: B_vec => NULL() !< Magnetic field in H(curl)+Grad(H^1) [T]
  CLASS(oft_vector), POINTER :: V_vec => NULL() !< Velocity field in vector Lagrange [m/s]
  CLASS(oft_vector), POINTER :: T_vec => NULL() !< Flux-surface marker T on ML_lag_T
  CLASS(oft_vector), POINTER :: p_vec => NULL() !< Pressure p on xmhd_ML_lagrange [Pa]
  CLASS(oft_vector), POINTER :: p_T_vec => NULL() !< Pressure p on ML_lag_T (aliases p_vec when coupled)
  CLASS(oft_vector), POINTER :: lam_mu_vec => NULL() !< Prescribed mu0*lambda_bs on xmhd_ML_lagrange [1/m]
  CLASS(oft_vector), POINTER :: eta_vec => NULL() !< Spatially varying resistivity eta [m^2/s]
  CLASS(oft_vector), POINTER :: p_rhs_fixed => NULL() !< Fixed conduction RHS bQ for profile_mode=4
  TYPE(oft_hcurl_grad_rinterp) :: B_fe !< Magnetic field FE interpolator
  TYPE(oft_hcurl_grad_cinterp) :: J_fe !< Curl(B) = mu0*J FE interpolator
  TYPE(oft_lag_rinterp) :: T_fe !< Marker T FE interpolator
  TYPE(oft_lag_rinterp) :: p_fe !< Pressure p FE interpolator
  TYPE(equil_profile_spec) :: spec !< Target kinetic profile specification
  TYPE(equil_bs_state) :: state !< Flux-surface geometry, bootstrap, and diagnostic state
  TYPE(equil_aa_state) :: aa_state !< Anderson acceleration history state
  TYPE(freeb_state) :: fb_state !< Free-boundary coil and Biot-Savart state
  TYPE(stellamaker_settings_type) :: settings !< Solver and physics settings
  TYPE(xdmf_plot_file) :: xdmf_plot !< XDMF output container
END TYPE stellamaker_obj
!--- Enforce single active StellaMaker instance (mhd_eq3 holds module-level FE/solver globals)
LOGICAL :: sm_active = .FALSE.
CONTAINS
!---------------------------------------------------------------------------------
!> Cast a C pointer back to a Fortran @ref stellamaker_obj pointer
!---------------------------------------------------------------------------------
FUNCTION stellamaker_ccast(sm_cptr, sm_fptr, error_str) RESULT(success)
TYPE(c_ptr), INTENT(in) :: sm_cptr !< C pointer to StellaMaker object
TYPE(stellamaker_obj), POINTER, INTENT(out) :: sm_fptr !< Fortran StellaMaker object pointer
CHARACTER(KIND=c_char), OPTIONAL, INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
LOGICAL :: success
IF(PRESENT(error_str))CALL copy_string('', error_str)
IF(.NOT.C_ASSOCIATED(sm_cptr))THEN
  IF(PRESENT(error_str))CALL copy_string('StellaMaker object not associated', error_str)
  success = .FALSE.
  RETURN
END IF
CALL C_F_POINTER(sm_cptr, sm_fptr)
success = .TRUE.
END FUNCTION stellamaker_ccast
!---------------------------------------------------------------------------------
!> Populate normalized Gaussian force-free RF/ECCD profile `st%lam_cd(0:ns)` on s_psi
!---------------------------------------------------------------------------------
SUBROUTINE sm_update_lam_cd(st, I_tgt, s0, sig)
TYPE(equil_bs_state), INTENT(inout) :: st !< Equilibrium state
REAL(r8), INTENT(in) :: I_tgt !< Driven current target [A]
REAL(r8), INTENT(in) :: s0 !< Gaussian center in s_psi
REAL(r8), INTENT(in) :: sig !< Gaussian width in s_psi
INTEGER(i4) :: j
REAL(r8) :: sj, g_int, phi_ref, sig_use
sig_use = MAX(sig, 1.0d-3)
DO j = 0, st%ns
  sj = REAL(j, r8) / REAL(st%ns, r8)
  st%lam_cd(j) = EXP(-0.5_r8 * ((sj - s0) / sig_use)**2)
END DO
st%lam_cd(st%ns) = 0.0_r8
g_int = (0.5_r8 * (st%lam_cd(0) + st%lam_cd(st%ns)) + SUM(st%lam_cd(1:st%ns - 1))) / REAL(st%ns, r8)
phi_ref = st%Phi_lcfs
IF(ABS(phi_ref) < 1.0d-12)phi_ref = st%Phi_t
IF(ABS(g_int * phi_ref) > 1.0d-12)THEN
  st%lam_cd = st%lam_cd * (I_tgt / (g_int * phi_ref))
ELSE
  st%lam_cd = 0.0_r8
END IF
END SUBROUTINE sm_update_lam_cd
!---------------------------------------------------------------------------------
!> Internal helper invoking `equil_solve_kperp_matched_p` with optional decoupled projection
!---------------------------------------------------------------------------------
SUBROUTINE sm_solve_kperp_p(self, B_fe, n_passes_in, freeze_topo_in, direct_flag)
TYPE(stellamaker_obj), INTENT(inout) :: self !< StellaMaker instance
TYPE(oft_hcurl_grad_rinterp), INTENT(inout) :: B_fe !< Active magnetic-field interpolator
INTEGER(i4), INTENT(in) :: n_passes_in !< Number of calibration passes
LOGICAL, INTENT(in) :: freeze_topo_in !< Freeze traced topology masks on final iterations?
LOGICAL, INTENT(in) :: direct_flag !< Direct transport (single-pass) flag
TYPE(oft_lag_rinterp) :: p_T_fe
CALL equil_solve_kperp_matched_p(self%ML_lag_T, B_fe, self%T_vec, self%T_max, 0.0_r8, &
  self%spec, self%state, self%p_T_vec, self%settings%perp_ratio, &
  core_cut=self%settings%marker_core_cut, quad_order=self%t_qord, &
  hold_p0=LOGICAL(self%settings%kperp_hold_p0), n_passes=n_passes_in, &
  k_min_fac=self%settings%kperp_min_fac, k_max_fac=self%settings%kperp_max_fac, &
  env_halfwin=self%settings%kperp_env_hw, &
  mask_sol=LOGICAL(self%settings%kperp_mask_sol), &
  lcfs_clamp=LOGICAL(self%settings%kperp_lcfs_clamp), &
  mask_islands=LOGICAL(self%settings%kperp_mask_islands), &
  k_mask_max=self%settings%kperp_mask_max, &
  kperp_persist=self%kperp_persist, kperp_omega=self%settings%kperp_omega, &
  uniform_q=LOGICAL(self%settings%kperp_uniform_q), &
  direct_transport=direct_flag, &
  s_stoch_persist=self%s_stoch_persist, freeze_topo=freeze_topo_in, &
  fixed_aniso=LOGICAL(self%settings%kperp_fixed_aniso), &
  w_nested_persist=self%w_nested_persist, &
  kperp_arr=self%kperp_in, q_arr=self%q_in)
IF(self%use_decoupled_T)THEN
  p_T_fe%u => self%p_T_vec
  CALL p_T_fe%setup(self%ML_lag_T%current_level)
  CALL equil_l2_project(xmhd_ML_lagrange%current_level, p_T_fe, self%p_vec)
  CALL p_T_fe%delete()
END IF
END SUBROUTINE sm_solve_kperp_p
!---------------------------------------------------------------------------------
!> Allocate a new StellaMaker wrapper object (enforcing single active instance)
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_alloc(sm_ptr, error_str) BIND(C, NAME="stellamaker_alloc")
TYPE(c_ptr), INTENT(out) :: sm_ptr !< Pointer to allocated StellaMaker object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
CALL copy_string('', error_str)
sm_ptr = C_NULL_PTR
IF(sm_active)THEN
  CALL copy_string('Only one active StellaMaker instance is supported at a time', error_str)
  RETURN
END IF
ALLOCATE(self)
sm_active = .TRUE.
sm_ptr = C_LOC(self)
END SUBROUTINE stellamaker_alloc
!---------------------------------------------------------------------------------
!> Destroy a StellaMaker wrapper object and release all owned FE, mesh, and solver state
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_destroy(sm_ptr, error_str) BIND(C, NAME="stellamaker_destroy")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
INTEGER(i4) :: i, base_max
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
!--- Clean up persistent mhd_eq3 solver first (references FE spaces)
IF(self%xmhd_ready)THEN
  CALL mhd_eq3_cleanup()
  self%xmhd_ready = .FALSE.
END IF
!--- Clean up free-boundary, Anderson, and equilibrium diagnostic states
IF(self%fb_state%initialized .OR. self%coils_loaded)CALL freeb_delete(self%fb_state)
CALL equil_aa_delete(self%aa_state)
IF(self%state%initialized)CALL equil_bs_delete(self%state)
IF(ALLOCATED(self%lam_ext_orig))DEALLOCATE(self%lam_ext_orig)
IF(ALLOCATED(self%p_ext_orig))DEALLOCATE(self%p_ext_orig)
!--- Release working vectors
IF(ASSOCIATED(self%B_vec))THEN
  CALL self%B_vec%delete(); DEALLOCATE(self%B_vec)
END IF
IF(ASSOCIATED(self%V_vec))THEN
  CALL self%V_vec%delete(); DEALLOCATE(self%V_vec)
END IF
IF(ASSOCIATED(self%T_vec))THEN
  CALL self%T_vec%delete(); DEALLOCATE(self%T_vec)
END IF
IF(self%use_decoupled_T)THEN
  IF(ASSOCIATED(self%p_T_vec))THEN
    CALL self%p_T_vec%delete(); DEALLOCATE(self%p_T_vec)
  END IF
ELSE
  NULLIFY(self%p_T_vec)
END IF
IF(ASSOCIATED(self%p_vec))THEN
  CALL self%p_vec%delete(); DEALLOCATE(self%p_vec)
END IF
IF(ASSOCIATED(self%lam_mu_vec))THEN
  CALL self%lam_mu_vec%delete(); DEALLOCATE(self%lam_mu_vec)
END IF
IF(ASSOCIATED(self%eta_vec))THEN
  CALL self%eta_vec%delete(); DEALLOCATE(self%eta_vec)
END IF
IF(ASSOCIATED(self%p_rhs_fixed))THEN
  CALL self%p_rhs_fixed%delete(); DEALLOCATE(self%p_rhs_fixed)
END IF
!--- Release decoupled marker FE space
IF(self%use_decoupled_T)THEN
  IF(ASSOCIATED(self%ML_lag_T))THEN
    CALL self%ML_lag_T%delete(); DEALLOCATE(self%ML_lag_T)
  END IF
ELSE
  NULLIFY(self%ML_lag_T)
END IF
!--- Release xmhd module FE spaces (composite wrappers before base spaces)
IF(ASSOCIATED(xmhd_ML_vlagrange))THEN
  CALL xmhd_ML_vlagrange%delete(); DEALLOCATE(xmhd_ML_vlagrange)
END IF
IF(ASSOCIATED(xmhd_ML_hcurl_grad))THEN
  CALL xmhd_ML_hcurl_grad%delete(); DEALLOCATE(xmhd_ML_hcurl_grad)
END IF
IF(ASSOCIATED(xmhd_ML_H1grad))THEN
  ! Levels >= mgdim alias xmhd_ML_H1%levels(i+1)%fe; only delete standalone coarse base levels
  IF(ASSOCIATED(self%ml_mesh))THEN
    base_max = MIN(self%ml_mesh%mgdim - 1, xmhd_ML_H1grad%nlevels)
    DO i = xmhd_ML_H1grad%minlev, base_max
      IF(ASSOCIATED(xmhd_ML_H1grad%levels(i)%fe))THEN
        CALL xmhd_ML_H1grad%levels(i)%fe%delete()
        DEALLOCATE(xmhd_ML_H1grad%levels(i)%fe)
      END IF
    END DO
  END IF
  DEALLOCATE(xmhd_ML_H1grad)
END IF
IF(ASSOCIATED(xmhd_ML_hcurl))THEN
  CALL xmhd_ML_hcurl%delete(); DEALLOCATE(xmhd_ML_hcurl)
END IF
IF(ASSOCIATED(xmhd_ML_H1))THEN
  CALL xmhd_ML_H1%delete(); DEALLOCATE(xmhd_ML_H1)
END IF
IF(ASSOCIATED(xmhd_ML_lagrange))THEN
  CALL xmhd_ML_lagrange%delete(); DEALLOCATE(xmhd_ML_lagrange)
END IF
NULLIFY(self%xml_node)
!--- Release owned 3D multigrid mesh
IF(ASSOCIATED(self%ml_mesh))THEN
  CALL multigrid_reset(self%ml_mesh)
  DEALLOCATE(self%ml_mesh)
END IF
DEALLOCATE(self)
sm_active = .FALSE.
oft_env%pm = pm_save
END SUBROUTINE stellamaker_destroy
!---------------------------------------------------------------------------------
!> Construct FE spaces, working vectors, and diagnostic state on a 3D periodic mesh
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_setup(sm_ptr, mesh_ptr, order, marker_order, minlev, nfp, qs_N, &
    xml_ptr, error_str) BIND(C, NAME="stellamaker_setup")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
TYPE(c_ptr), VALUE, INTENT(in) :: mesh_ptr !< Pointer to 3D periodic multigrid_mesh
INTEGER(KIND=c_int), VALUE, INTENT(in) :: order !< MHD FE polynomial order (>= 1)
INTEGER(KIND=c_int), VALUE, INTENT(in) :: marker_order !< Optional decoupled marker FE order (0 -> match order)
INTEGER(KIND=c_int), VALUE, INTENT(in) :: minlev !< Minimum multigrid level (-1 for single-level)
INTEGER(KIND=c_int), VALUE, INTENT(in) :: nfp !< Number of toroidal field periods (>= 1)
INTEGER(KIND=c_int), VALUE, INTENT(in) :: qs_N !< Quasi-symmetry helicity N
TYPE(c_ptr), VALUE, INTENT(in) :: xml_ptr !< Optional pointer to XML node from oftpy_load_xml
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
INTEGER(i4) :: fe_minlev, h1_minlev, lag_minlev, ns_loc, ntr_loc
LOGICAL :: do_full_interp, pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(self%setup_done)THEN
  CALL copy_string('StellaMaker setup has already been called on this instance', error_str)
  RETURN
END IF
IF(.NOT.C_ASSOCIATED(mesh_ptr))THEN
  CALL copy_string('Mesh object not associated', error_str)
  RETURN
END IF
IF(order < 1_c_int)THEN
  CALL copy_string('FE order must be >= 1', error_str)
  RETURN
END IF
IF(nfp < 1_c_int)THEN
  CALL copy_string('Number of field periods nfp must be >= 1', error_str)
  RETURN
END IF
CALL C_F_POINTER(mesh_ptr, self%ml_mesh)
IF(.NOT.self%ml_mesh%mesh%periodic%revolved)THEN
  NULLIFY(self%ml_mesh)
  CALL copy_string('Volume mesh is not rotationally periodic', error_str)
  RETURN
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
IF(C_ASSOCIATED(xml_ptr))THEN
  CALL C_F_POINTER(xml_ptr, self%xml_node)
ELSE
  NULLIFY(self%xml_node)
END IF
self%order = INT(order, i4)
self%marker_order = INT(marker_order, i4)
self%minlev = INT(minlev, i4)
self%nfp = INT(nfp, i4)
self%qs_N = INT(qs_N, i4)
self%t_order = self%order
IF(self%marker_order > 0_i4)self%t_order = self%marker_order
self%use_decoupled_T = (self%t_order /= self%order)
self%t_qord = MIN(MAX(2_i4 * self%order + 2_i4, 2_i4 * self%t_order + 2_i4), 10_i4)
!--- Setup FE spaces matching MUG_ncsx_equil
fe_minlev = self%minlev
h1_minlev = self%minlev
lag_minlev = self%minlev
IF(fe_minlev > 0_i4)THEN
  h1_minlev = fe_minlev + 1_i4
END IF
do_full_interp = (fe_minlev > 0_i4) .AND. (fe_minlev < self%ml_mesh%mgdim + self%order - 1_i4)
ALLOCATE(xmhd_ML_lagrange, xmhd_ML_vlagrange)
CALL oft_lag_setup(self%ml_mesh, self%order, xmhd_ML_lagrange, &
  ML_vlag_obj=xmhd_ML_vlagrange, minlev=lag_minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
ALLOCATE(xmhd_ML_H1)
CALL oft_h1_setup(self%ml_mesh, self%order + 1_i4, xmhd_ML_H1, minlev=h1_minlev)
CALL h1_setup_interp(xmhd_ML_H1)
ALLOCATE(xmhd_ML_hcurl)
CALL oft_hcurl_setup(self%ml_mesh, self%order, xmhd_ML_hcurl, minlev=fe_minlev)
CALL hcurl_setup_interp(xmhd_ML_hcurl)
ALLOCATE(xmhd_ML_hcurl_grad, xmhd_ML_H1grad)
CALL oft_hcurl_grad_setup(xmhd_ML_hcurl, xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, minlev=fe_minlev)
CALL hcurl_grad_setup_interp(xmhd_ML_hcurl_grad, xmhd_ML_H1, create_full=do_full_interp)
!--- Optional decoupled scalar Lagrange space for high-order marker T
NULLIFY(self%ML_lag_T, self%p_T_vec)
IF(self%use_decoupled_T)THEN
  ALLOCATE(self%ML_lag_T)
  CALL oft_lag_setup(self%ml_mesh, self%t_order, self%ML_lag_T, minlev=-1_i4)
  CALL lag_setup_interp(self%ML_lag_T)
ELSE
  self%ML_lag_T => xmhd_ML_lagrange
END IF
!--- Allocate working solution vectors
CALL xmhd_ML_hcurl_grad%vec_create(self%B_vec)
CALL xmhd_ML_vlagrange%vec_create(self%V_vec)
CALL self%ML_lag_T%vec_create(self%T_vec)
CALL xmhd_ML_lagrange%vec_create(self%p_vec)
IF(self%use_decoupled_T)THEN
  CALL self%ML_lag_T%vec_create(self%p_T_vec)
ELSE
  self%p_T_vec => self%p_vec
END IF
CALL xmhd_ML_lagrange%vec_create(self%lam_mu_vec)
CALL xmhd_ML_lagrange%vec_create(self%eta_vec)
CALL self%B_vec%set(0.0_r8)
CALL self%V_vec%set(0.0_r8)
CALL self%T_vec%set(0.0_r8)
CALL self%p_vec%set(0.0_r8)
IF(self%use_decoupled_T)CALL self%p_T_vec%set(0.0_r8)
CALL self%lam_mu_vec%set(0.0_r8)
CALL self%eta_vec%set(0.0_r8)
!--- Initialize equilibrium diagnostic state and profile storage
ns_loc = MAX(INT(self%settings%ns, i4), 4_i4)
ntr_loc = MAX(INT(self%settings%ntr, i4), 4_i4)
CALL equil_bs_init(self%state, ns=ns_loc, ntr=ntr_loc, nfp=self%nfp, taxis=1_i4, helicity_N=self%qs_N)
self%state%booz_mmax = INT(self%settings%booz_mmax, i4)
self%state%booz_nmax = INT(self%settings%booz_nmax, i4)
ALLOCATE(self%lam_ext_orig(0:ns_loc), self%p_ext_orig(0:ns_loc))
self%lam_ext_orig = 0.0_r8
self%p_ext_orig = 0.0_r8
self%kperp_persist = -1.0_r8
self%w_nested_persist = -1.0_r8
self%s_stoch_persist = -1.0_r8
self%kperp_in = -1.0_r8
self%q_in = -1.0_r8
self%setup_done = .TRUE.
oft_env%pm = pm_save
END SUBROUTINE stellamaker_setup
!---------------------------------------------------------------------------------
!> Update StellaMaker settings from Python
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_set_settings(sm_ptr, settings, error_str) BIND(C, NAME="stellamaker_set_settings")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
TYPE(stellamaker_settings_type), INTENT(in) :: settings !< New settings structure
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
INTEGER(i4) :: ns_new, ntr_new
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(settings%profile_mode < 0_c_int .OR. settings%profile_mode > 4_c_int)THEN
  CALL copy_string('Invalid profile_mode (must be 0..4)', error_str)
  RETURN
END IF
IF(settings%ns < 4_c_int .OR. settings%ntr < 4_c_int)THEN
  CALL copy_string('ns and ntr must both be >= 4', error_str)
  RETURN
END IF
self%settings = settings
self%spec%use_psi_profile = LOGICAL(settings%use_psi_profile)
IF(self%setup_done)THEN
  ns_new = INT(settings%ns, i4)
  ntr_new = INT(settings%ntr, i4)
  IF(ns_new /= self%state%ns .OR. ntr_new /= self%state%ntr)THEN
    IF(self%state%initialized)CALL equil_bs_delete(self%state)
    CALL equil_bs_init(self%state, ns=ns_new, ntr=ntr_new, nfp=self%nfp, taxis=1_i4, helicity_N=self%qs_N)
    IF(ALLOCATED(self%lam_ext_orig))DEALLOCATE(self%lam_ext_orig)
    IF(ALLOCATED(self%p_ext_orig))DEALLOCATE(self%p_ext_orig)
    ALLOCATE(self%lam_ext_orig(0:ns_new), self%p_ext_orig(0:ns_new))
    self%lam_ext_orig = 0.0_r8
    self%p_ext_orig = 0.0_r8
    self%has_ext_p = .FALSE.
    self%has_ext_lam = .FALSE.
    self%spec%use_ext_p = .FALSE.
  END IF
  self%state%booz_mmax = INT(settings%booz_mmax, i4)
  self%state%booz_nmax = INT(settings%booz_nmax, i4)
END IF
END SUBROUTINE stellamaker_set_settings
!---------------------------------------------------------------------------------
!> Retrieve current StellaMaker settings into Python
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_get_settings(sm_ptr, settings, error_str) BIND(C, NAME="stellamaker_get_settings")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
TYPE(stellamaker_settings_type), INTENT(out) :: settings !< Output settings structure
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
settings = self%settings
END SUBROUTINE stellamaker_get_settings
!---------------------------------------------------------------------------------
!> Initialize magnetic field with fixed-boundary harmonic vacuum toroidal flux mode
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_init_vacuum(sm_ptr, flux, vac_R0, vac_Z0, error_str) BIND(C, NAME="stellamaker_init_vacuum")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
REAL(KIND=c_double), VALUE, INTENT(in) :: flux !< Toroidal magnetic flux [Wb]
REAL(KIND=c_double), VALUE, INTENT(in) :: vac_R0 !< Magnetic axis reference major radius R0 [m]
REAL(KIND=c_double), VALUE, INTENT(in) :: vac_Z0 !< Magnetic axis reference vertical coordinate Z0 [m]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
TYPE(oft_taylor_ifield) :: vac_field
REAL(r8) :: hcpc(3, 1), hcpv(3, 1)
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_init_vacuum', error_str)
  RETURN
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
hcpc(:, 1) = (/ REAL(vac_Z0, r8), REAL(vac_R0, r8), 0.0_r8 /)
hcpv(:, 1) = (/ 0.0_r8, 0.0_r8, 0.5_r8 / MAX(REAL(vac_R0, r8), 1.0_r8) /)
CALL vac_field%setup(1_i4, hcpc, hcpv, ML_hcurl=xmhd_ML_hcurl, ML_h1=xmhd_ML_H1, &
  ML_hcurl_grad=xmhd_ML_hcurl_grad, ML_h1grad=xmhd_ML_H1grad, ML_lagrange=xmhd_ML_lagrange)
CALL taylor_vacuum(vac_field)
CALL self%B_vec%add(0.0_r8, REAL(flux, r8), vac_field%hvac(1)%f)
CALL vac_field%delete()
CALL self%V_vec%set(0.0_r8)
self%settings%vac_R0 = vac_R0
self%settings%vac_Z0 = vac_Z0
self%settings%freeb_mode = 0_c_int
self%ic_set = .TRUE.
self%loaded_rst = .FALSE.
self%solved = .FALSE.
IF(self%xmhd_ready)THEN
  CALL mhd_eq3_cleanup()
  self%xmhd_ready = .FALSE.
END IF
oft_env%pm = pm_save
END SUBROUTINE stellamaker_init_vacuum
!---------------------------------------------------------------------------------
!> Load 3D MAKEGRID/SIMSOPT coil filament file for free-boundary initialization
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_load_coils(sm_ptr, coils_file, R0_B0_tf, error_str) BIND(C, NAME="stellamaker_load_coils")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
CHARACTER(KIND=c_char), INTENT(in) :: coils_file(OFT_PATH_SLEN) !< Path to coils.* file (empty for TF-only)
REAL(KIND=c_double), VALUE, INTENT(in) :: R0_B0_tf !< Optional axisymmetric R0*B0 [T*m]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
CHARACTER(LEN=OFT_PATH_SLEN) :: fname
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
CALL copy_string_rev(coils_file, fname)
IF(LEN_TRIM(fname) > 0)THEN
  IF(.NOT.oft_file_exist(TRIM(fname)))THEN
    CALL copy_string('Specified coils_file does not exist', error_str)
    RETURN
  END IF
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
CALL freeb_load_coils(self%fb_state%coils, TRIM(fname), R0_B0_tf=REAL(R0_B0_tf, r8), taxis=1_i4)
self%coils_loaded = .TRUE.
oft_env%pm = pm_save
END SUBROUTINE stellamaker_load_coils
!---------------------------------------------------------------------------------
!> Set 3D coil filament segments directly from NumPy arrays (in device X, Y, Z [m])
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_set_coils(sm_ptr, nseg, r1_ptr, r2_ptr, cur_ptr, R0_B0_tf, error_str) &
    BIND(C, NAME="stellamaker_set_coils")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: nseg !< Number of straight filament segments
TYPE(c_ptr), VALUE, INTENT(in) :: r1_ptr !< Start points `(3, nseg)` Fortran / `(nseg, 3)` C-contiguous [m]
TYPE(c_ptr), VALUE, INTENT(in) :: r2_ptr !< End points `(3, nseg)` Fortran / `(nseg, 3)` C-contiguous [m]
TYPE(c_ptr), VALUE, INTENT(in) :: cur_ptr !< Segment currents `(nseg)` [A]
REAL(KIND=c_double), VALUE, INTENT(in) :: R0_B0_tf !< Optional axisymmetric R0*B0 [T*m]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
REAL(r8), POINTER :: r1_tmp(:,:), r2_tmp(:,:), cur_tmp(:)
REAL(r8) :: dummy_r(3, 1), dummy_c(1)
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(nseg < 0_c_int)THEN
  CALL copy_string('nseg must be >= 0', error_str)
  RETURN
END IF
IF(nseg > 0_c_int)THEN
  IF(.NOT.(C_ASSOCIATED(r1_ptr) .AND. C_ASSOCIATED(r2_ptr) .AND. C_ASSOCIATED(cur_ptr)))THEN
    CALL copy_string('Coil array pointers must be associated when nseg > 0', error_str)
    RETURN
  END IF
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
IF(nseg > 0_c_int)THEN
  CALL C_F_POINTER(r1_ptr, r1_tmp, [3, INT(nseg, i4)])
  CALL C_F_POINTER(r2_ptr, r2_tmp, [3, INT(nseg, i4)])
  CALL C_F_POINTER(cur_ptr, cur_tmp, [INT(nseg, i4)])
  CALL freeb_set_coils(self%fb_state%coils, INT(nseg, i4), r1_tmp, r2_tmp, cur_tmp, &
    R0_B0_tf=REAL(R0_B0_tf, r8), taxis=1_i4)
ELSE
  dummy_r = 0.0_r8
  dummy_c = 0.0_r8
  CALL freeb_set_coils(self%fb_state%coils, 0_i4, dummy_r, dummy_r, dummy_c, &
    R0_B0_tf=REAL(R0_B0_tf, r8), taxis=1_i4)
END IF
self%coils_loaded = .TRUE.
oft_env%pm = pm_save
END SUBROUTINE stellamaker_set_coils
!---------------------------------------------------------------------------------
!> Initialize free-boundary vacuum field via exact Hodge decomposition of loaded coils
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_init_freeb_vacuum(sm_ptr, freeb_mode, error_str) BIND(C, NAME="stellamaker_init_freeb_vacuum")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: freeb_mode !< Free-boundary mode (1=Level-1 shell, 2=Level-2 open)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_init_freeb_vacuum', error_str)
  RETURN
END IF
IF(freeb_mode /= 1_c_int .AND. freeb_mode /= 2_c_int)THEN
  CALL copy_string('freeb_mode must be 1 (Level-1) or 2 (Level-2)', error_str)
  RETURN
END IF
IF(.NOT.self%coils_loaded)THEN
  CALL copy_string('Load or set coils before calling stellamaker_init_freeb_vacuum', error_str)
  RETURN
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
self%settings%freeb_mode = freeb_mode
CALL freeb_init_vacuum(self%fb_state, self%ml_mesh, xmhd_ML_hcurl, xmhd_ML_H1, &
  xmhd_ML_hcurl_grad, xmhd_ML_H1grad, xmhd_ML_lagrange, self%B_vec, self%nfp, &
  self%settings%vac_R0, self%settings%vac_Z0, '', self%fb_state%coils%R0_B0_tf, &
  populate_B=(.NOT.self%loaded_rst), taxis=1_i4, use_existing_coils=.TRUE.)
IF((.NOT.self%loaded_rst) .AND. ABS(self%settings%freeb_seed_Ip) > 1.0_r8)THEN
  CALL freeb_add_tokamak_seed(self%fb_state, self%ml_mesh, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
    self%B_vec, self%settings%freeb_seed_R, self%settings%vac_Z0, &
    self%settings%freeb_seed_a, self%settings%freeb_seed_Ip, &
    keep_coil_bn=(freeb_mode == 1_c_int))
END IF
IF(.NOT.self%loaded_rst)CALL self%V_vec%set(0.0_r8)
self%ic_set = .TRUE.
self%solved = .FALSE.
IF(self%xmhd_ready)THEN
  CALL mhd_eq3_cleanup()
  self%xmhd_ready = .FALSE.
END IF
oft_env%pm = pm_save
END SUBROUTINE stellamaker_init_freeb_vacuum
!---------------------------------------------------------------------------------
!> Initialize fixed-boundary magnetic field from a periodic 3D VMEC binary grid
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_init_vmec3d(sm_ptr, vmec_file, error_str) BIND(C, NAME="stellamaker_init_vmec3d")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
CHARACTER(KIND=c_char), INTENT(in) :: vmec_file(OFT_PATH_SLEN) !< Path to 3D VMEC binary field grid
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
CHARACTER(LEN=OFT_PATH_SLEN) :: fname
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_init_vmec3d', error_str)
  RETURN
END IF
CALL copy_string_rev(vmec_file, fname)
IF(LEN_TRIM(fname) == 0 .OR. (.NOT.oft_file_exist(TRIM(fname))))THEN
  CALL copy_string('Specified vmec_file does not exist', error_str)
  RETURN
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
CALL freeb_init_vmec3d(self%ml_mesh, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
  self%B_vec, TRIM(fname), taxis=1_i4)
CALL self%V_vec%set(0.0_r8)
self%settings%freeb_mode = 0_c_int
self%ic_set = .TRUE.
self%loaded_rst = .FALSE.
self%solved = .FALSE.
IF(self%xmhd_ready)THEN
  CALL mhd_eq3_cleanup()
  self%xmhd_ready = .FALSE.
END IF
oft_env%pm = pm_save
END SUBROUTINE stellamaker_init_vmec3d
!---------------------------------------------------------------------------------
!> Add a 2D axisymmetric TokaMaker plasma field onto the free-boundary vacuum field
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_add_tok2d(sm_ptr, tok2d_file, error_str) BIND(C, NAME="stellamaker_add_tok2d")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
CHARACTER(KIND=c_char), INTENT(in) :: tok2d_file(OFT_PATH_SLEN) !< Path to 2D TokaMaker (BR, Bphi, BZ) table
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
CHARACTER(LEN=OFT_PATH_SLEN) :: fname
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%fb_state%initialized)THEN
  CALL copy_string('Call stellamaker_init_freeb_vacuum before stellamaker_add_tok2d', error_str)
  RETURN
END IF
CALL copy_string_rev(tok2d_file, fname)
IF(LEN_TRIM(fname) == 0 .OR. (.NOT.oft_file_exist(TRIM(fname))))THEN
  CALL copy_string('Specified tok2d_file does not exist', error_str)
  RETURN
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
CALL freeb_add_tok2d(self%fb_state, self%ml_mesh, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
  self%B_vec, TRIM(fname), keep_coil_bn=(self%settings%freeb_mode == 1_c_int))
IF(self%xmhd_ready)THEN
  CALL mhd_eq3_cleanup()
  self%xmhd_ready = .FALSE.
END IF
oft_env%pm = pm_save
END SUBROUTINE stellamaker_add_tok2d
!---------------------------------------------------------------------------------
!> Load equilibrium state (B, optional V, lam_bs_1d) from an HDF5 checkpoint file
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_load_checkpoint(sm_ptr, filename, restart_order, error_str) &
    BIND(C, NAME="stellamaker_load_checkpoint")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
CHARACTER(KIND=c_char), INTENT(in) :: filename(OFT_PATH_SLEN) !< Path to HDF5 checkpoint file
INTEGER(KIND=c_int), VALUE, INTENT(in) :: restart_order !< Source polynomial order (< 0 or == order for direct load)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
CHARACTER(LEN=OFT_PATH_SLEN) :: fname
INTEGER(i4) :: rst_ord, src_lev, lev
CLASS(oft_vector), POINTER :: B_coarse, B_next
REAL(r8), ALLOCATABLE :: lam_in(:)
REAL(r8) :: slcfs_in(1)
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_load_checkpoint', error_str)
  RETURN
END IF
CALL copy_string_rev(filename, fname)
IF(LEN_TRIM(fname) == 0 .OR. (.NOT.oft_file_exist(TRIM(fname))))THEN
  CALL copy_string('Requested checkpoint file does not exist', error_str)
  RETURN
END IF
rst_ord = INT(restart_order, i4)
IF(rst_ord > 0_i4 .AND. rst_ord < self%order)THEN
  src_lev = self%ml_mesh%mgdim + rst_ord - 1_i4
  IF(src_lev < xmhd_ML_hcurl_grad%minlev)THEN
    CALL copy_string('Prolongation requires setup minlev <= mgdim + restart_order - 1', error_str)
    RETURN
  END IF
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
CALL self%V_vec%set(0.0_r8)
IF(rst_ord > 0_i4 .AND. rst_ord < self%order)THEN
  NULLIFY(B_coarse, B_next)
  CALL xmhd_ML_hcurl_grad%set_level(src_lev, propogate=.TRUE.)
  CALL xmhd_ML_hcurl_grad%vec_create(B_coarse)
  CALL xmhd_ML_hcurl_grad%current_level%vec_load(B_coarse, TRIM(fname), 'B')
  DO lev = src_lev + 1_i4, xmhd_ML_hcurl_grad%nlevels
    CALL xmhd_ML_hcurl_grad%set_level(lev, propogate=.TRUE.)
    IF(lev == xmhd_ML_hcurl_grad%nlevels)THEN
      CALL xmhd_ML_hcurl_grad%interp_matrices(lev)%m%apply(B_coarse, self%B_vec)
    ELSE
      CALL xmhd_ML_hcurl_grad%vec_create(B_next)
      CALL xmhd_ML_hcurl_grad%interp_matrices(lev)%m%apply(B_coarse, B_next)
      CALL B_coarse%delete(); DEALLOCATE(B_coarse)
      B_coarse => B_next
      NULLIFY(B_next)
    END IF
  END DO
  CALL B_coarse%delete(); DEALLOCATE(B_coarse)
ELSE
  CALL xmhd_ML_hcurl_grad%current_level%vec_load(self%B_vec, TRIM(fname), 'B')
  IF(hdf5_field_exist(TRIM(fname), 'V_x') .AND. (.NOT.LOGICAL(self%settings%reset_V)))THEN
    CALL xmhd_ML_vlagrange%current_level%vec_load(self%V_vec, TRIM(fname), 'V')
  END IF
END IF
IF(hdf5_field_exist(TRIM(fname), 'lam_bs_1d'))THEN
  ALLOCATE(lam_in(0:self%state%ns))
  CALL hdf5_read(lam_in, TRIM(fname), 'lam_bs_1d')
  IF(LOGICAL(self%settings%enable_bootstrap) .OR. LOGICAL(self%settings%freeze_lam_bs))THEN
    self%state%lam_bs = lam_in
  END IF
  DEALLOCATE(lam_in)
END IF
IF(hdf5_field_exist(TRIM(fname), 's_lcfs'))THEN
  CALL hdf5_read(slcfs_in, TRIM(fname), 's_lcfs')
  self%state%s_lcfs = slcfs_in(1)
END IF
self%ic_set = .TRUE.
self%loaded_rst = .TRUE.
self%solved = .FALSE.
IF(self%xmhd_ready)THEN
  CALL mhd_eq3_cleanup()
  self%xmhd_ready = .FALSE.
END IF
oft_env%pm = pm_save
END SUBROUTINE stellamaker_load_checkpoint
!---------------------------------------------------------------------------------
!> Save current equilibrium fields (B, V, T, p, lam_bs_1d) to an HDF5 checkpoint
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_save_checkpoint(sm_ptr, filename, error_str) BIND(C, NAME="stellamaker_save_checkpoint")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
CHARACTER(KIND=c_char), INTENT(in) :: filename(OFT_PATH_SLEN) !< Output HDF5 checkpoint path
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
CHARACTER(LEN=OFT_PATH_SLEN) :: fname
INTEGER(i4) :: ierr
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_save_checkpoint', error_str)
  RETURN
END IF
CALL copy_string_rev(filename, fname)
IF(LEN_TRIM(fname) == 0)THEN
  CALL copy_string('Checkpoint filename must be non-empty', error_str)
  RETURN
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
CALL xmhd_ML_hcurl_grad%current_level%vec_save(self%B_vec, TRIM(fname), 'B', append=.FALSE.)
CALL xmhd_ML_vlagrange%current_level%vec_save(self%V_vec, TRIM(fname), 'V', append=.TRUE.)
CALL self%ML_lag_T%current_level%vec_save(self%T_vec, TRIM(fname), 'T', append=.TRUE.)
CALL xmhd_ML_lagrange%current_level%vec_save(self%p_vec, TRIM(fname), 'p', append=.TRUE.)
CALL oft_mpi_barrier(ierr)
IF(oft_env%head_proc)THEN
  CALL hdf5_write(self%state%lam_bs, TRIM(fname), 'lam_bs_1d')
  IF(self%settings%freeb_mode > 0_c_int)CALL hdf5_write((/ self%state%s_lcfs /), TRIM(fname), 's_lcfs')
END IF
CALL oft_mpi_barrier(ierr)
oft_env%pm = pm_save
END SUBROUTINE stellamaker_save_checkpoint
!---------------------------------------------------------------------------------
!> Configure analytic kinetic profile parameters (P1/P2/P3)
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_set_analytic_profile(sm_ptr, prof_type, n0, n_edge, T0, T_edge, &
    Zeff, Zion, alpha_T, taper_p_edge, s_taper_p, error_str) BIND(C, NAME="stellamaker_set_analytic_profile")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: prof_type !< Profile family (1=P1, 2=P2, 3=P3)
REAL(KIND=c_double), VALUE, INTENT(in) :: n0 !< Core density [m^-3]
REAL(KIND=c_double), VALUE, INTENT(in) :: n_edge !< Edge density [m^-3]
REAL(KIND=c_double), VALUE, INTENT(in) :: T0 !< Core temperature [eV]
REAL(KIND=c_double), VALUE, INTENT(in) :: T_edge !< Edge temperature floor [eV]
REAL(KIND=c_double), VALUE, INTENT(in) :: Zeff !< Effective charge
REAL(KIND=c_double), VALUE, INTENT(in) :: Zion !< Main ion charge
REAL(KIND=c_double), VALUE, INTENT(in) :: alpha_T !< Temperature exponent (P3)
LOGICAL(KIND=c_bool), VALUE, INTENT(in) :: taper_p_edge !< Smooth C^2 edge pressure taper?
REAL(KIND=c_double), VALUE, INTENT(in) :: s_taper_p !< Taper onset in normalized flux s
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
self%spec%prof_type = INT(prof_type, i4)
self%spec%n0 = REAL(n0, r8)
self%spec%n_edge = REAL(n_edge, r8)
self%spec%T0 = REAL(T0, r8)
self%spec%T_edge = REAL(T_edge, r8)
self%spec%Zeff = REAL(Zeff, r8)
self%spec%Zion = REAL(Zion, r8)
self%spec%alpha_T = REAL(alpha_T, r8)
self%spec%p_scale = 1.0_r8
self%spec%taper_p_edge = LOGICAL(taper_p_edge)
self%spec%s_taper_p = REAL(s_taper_p, r8)
self%spec%use_ext_p = .FALSE.
self%has_ext_p = .FALSE.
END SUBROUTINE stellamaker_set_analytic_profile
!---------------------------------------------------------------------------------
!> Prescribe a 1D tabular target pressure profile p(s) [Pa] from NumPy arrays
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_set_p_profile(sm_ptr, npts, s_ptr, p_ptr, on_psi, error_str) &
    BIND(C, NAME="stellamaker_set_p_profile")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: npts !< Number of profile points (<= 0 clears external p)
TYPE(c_ptr), VALUE, INTENT(in) :: s_ptr !< Normalized flux coordinate array `(npts)`
TYPE(c_ptr), VALUE, INTENT(in) :: p_ptr !< Pressure values [Pa] `(npts)`
LOGICAL(KIND=c_bool), VALUE, INTENT(in) :: on_psi !< Tabulated on s_psi (True) or s_T (False)?
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
REAL(r8), POINTER :: s_tmp(:), p_tmp(:)
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_set_p_profile', error_str)
  RETURN
END IF
IF(npts <= 0_c_int)THEN
  self%spec%use_ext_p = .FALSE.
  self%has_ext_p = .FALSE.
  self%state%p_ext = 0.0_r8
  self%p_ext_orig = 0.0_r8
  RETURN
END IF
IF(.NOT.(C_ASSOCIATED(s_ptr) .AND. C_ASSOCIATED(p_ptr)))THEN
  CALL copy_string('Pressure profile array pointers must be associated', error_str)
  RETURN
END IF
CALL C_F_POINTER(s_ptr, s_tmp, [INT(npts, i4)])
CALL C_F_POINTER(p_ptr, p_tmp, [INT(npts, i4)])
CALL equil_set_ext_p(INT(npts, i4), s_tmp, p_tmp, self%state)
self%p_ext_orig = self%state%p_ext
self%spec%use_ext_p = .TRUE.
self%spec%ext_prof_on_psi = LOGICAL(on_psi)
self%has_ext_p = .TRUE.
END SUBROUTINE stellamaker_set_p_profile
!---------------------------------------------------------------------------------
!> Prescribe a 1D parallel current drive profile lambda(s) [A/(T*m^2)] from NumPy arrays
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_set_lam_profile(sm_ptr, npts, s_ptr, lam_ptr, target_Itor, &
    fix_Ip_target, ip_ctrl_omega, ext_lam_scale, error_str) BIND(C, NAME="stellamaker_set_lam_profile")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: npts !< Number of profile points (<= 0 clears external lambda)
TYPE(c_ptr), VALUE, INTENT(in) :: s_ptr !< Normalized flux coordinate array `(npts)`
TYPE(c_ptr), VALUE, INTENT(in) :: lam_ptr !< Parallel current profile lambda [A/(T*m^2)] `(npts)`
REAL(KIND=c_double), VALUE, INTENT(in) :: target_Itor !< Optional target total toroidal current [A]
LOGICAL(KIND=c_bool), VALUE, INTENT(in) :: fix_Ip_target !< Enable closed-loop Ip feedback controller?
REAL(KIND=c_double), VALUE, INTENT(in) :: ip_ctrl_omega !< Damping gain for fix_Ip_target controller
REAL(KIND=c_double), VALUE, INTENT(in) :: ext_lam_scale !< Scale factor for external inductive lambda
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
REAL(r8), POINTER :: s_tmp(:), lam_tmp(:)
INTEGER(i4) :: ns_loc
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_set_lam_profile', error_str)
  RETURN
END IF
self%target_Itor = REAL(target_Itor, r8)
self%fix_Ip_target = LOGICAL(fix_Ip_target)
self%ip_ctrl_omega = REAL(ip_ctrl_omega, r8)
self%ext_lam_scale = REAL(ext_lam_scale, r8)
IF(npts <= 0_c_int)THEN
  self%has_ext_lam = .FALSE.
  self%lam_ext_orig = 0.0_r8
  self%lam_avg_ext = 0.0_r8
  RETURN
END IF
IF(.NOT.(C_ASSOCIATED(s_ptr) .AND. C_ASSOCIATED(lam_ptr)))THEN
  CALL copy_string('Lambda profile array pointers must be associated', error_str)
  RETURN
END IF
CALL C_F_POINTER(s_ptr, s_tmp, [INT(npts, i4)])
CALL C_F_POINTER(lam_ptr, lam_tmp, [INT(npts, i4)])
CALL equil_set_ext_lam(INT(npts, i4), s_tmp, lam_tmp, self%state)
self%lam_ext_orig = self%state%lam_bs
IF(LOGICAL(self%settings%enable_bootstrap))self%state%lam_bs = 0.0_r8
ns_loc = self%state%ns
self%lam_avg_ext = (0.5_r8 * (self%lam_ext_orig(0) + self%lam_ext_orig(ns_loc)) + &
  SUM(self%lam_ext_orig(1:ns_loc - 1))) / REAL(ns_loc, r8)
self%has_ext_lam = .TRUE.
END SUBROUTINE stellamaker_set_lam_profile
!---------------------------------------------------------------------------------
!> Prescribe in-memory 1D transport profiles kperp/kpar(s_Phi) and/or Q(s_Phi)
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_set_transport_profiles(sm_ptr, npts_k, sk_ptr, k_ptr, &
    npts_q, sq_ptr, q_ptr, error_str) BIND(C, NAME="stellamaker_set_transport_profiles")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: npts_k !< Number of kperp(s_Phi) points (<= 0 clears)
TYPE(c_ptr), VALUE, INTENT(in) :: sk_ptr !< s_Phi coordinates for kperp `(npts_k)`
TYPE(c_ptr), VALUE, INTENT(in) :: k_ptr !< kperp/kpar values `(npts_k)`
INTEGER(KIND=c_int), VALUE, INTENT(in) :: npts_q !< Number of Q(s_Phi) points (<= 0 clears)
TYPE(c_ptr), VALUE, INTENT(in) :: sq_ptr !< s_Phi coordinates for Q `(npts_q)`
TYPE(c_ptr), VALUE, INTENT(in) :: q_ptr !< Heating source Q values `(npts_q)`
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
REAL(r8), POINTER :: s_tmp(:), v_tmp(:)
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(npts_k >= 2_c_int .AND. C_ASSOCIATED(sk_ptr) .AND. C_ASSOCIATED(k_ptr))THEN
  CALL C_F_POINTER(sk_ptr, s_tmp, [INT(npts_k, i4)])
  CALL C_F_POINTER(k_ptr, v_tmp, [INT(npts_k, i4)])
  CALL equil_interp_sphi_table(INT(npts_k, i4), s_tmp, v_tmp, 300_i4, self%kperp_in, 1.0d-10, 0.5_r8)
  self%has_kperp_in = .TRUE.
ELSE
  self%kperp_in = -1.0_r8
  self%has_kperp_in = .FALSE.
END IF
IF(npts_q >= 2_c_int .AND. C_ASSOCIATED(sq_ptr) .AND. C_ASSOCIATED(q_ptr))THEN
  CALL C_F_POINTER(sq_ptr, s_tmp, [INT(npts_q, i4)])
  CALL C_F_POINTER(q_ptr, v_tmp, [INT(npts_q, i4)])
  CALL equil_interp_sphi_table(INT(npts_q, i4), s_tmp, v_tmp, 300_i4, self%q_in, 0.0_r8, 1.0d30)
  self%has_q_in = .TRUE.
ELSE
  self%q_in = -1.0_r8
  self%has_q_in = .FALSE.
END IF
END SUBROUTINE stellamaker_set_transport_profiles
!---------------------------------------------------------------------------------
!> Configure prescribed Gaussian RF/ECCD force-free parallel current drive
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_set_eccd(sm_ptr, cd_I_target, cd_s0, cd_sigma, error_str) BIND(C, NAME="stellamaker_set_eccd")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
REAL(KIND=c_double), VALUE, INTENT(in) :: cd_I_target !< Driven toroidal current [A] (0 disables)
REAL(KIND=c_double), VALUE, INTENT(in) :: cd_s0 !< Gaussian center in s_psi in [0,1]
REAL(KIND=c_double), VALUE, INTENT(in) :: cd_sigma !< Gaussian width in s_psi
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
self%cd_I_target = REAL(cd_I_target, r8)
self%cd_s0 = REAL(cd_s0, r8)
self%cd_sigma = REAL(cd_sigma, r8)
END SUBROUTINE stellamaker_set_eccd
!---------------------------------------------------------------------------------
!> Run the production 3D MHD fixed-point equilibrium outer Picard/Anderson loop
!!
!! Faithfully mirrors the production pipeline of `MUG_ncsx_equil`:
!! 1. Setup persistent 5-field `(B, V)` relaxation solver (`mhd_eq3_setup`)
!! 2. Initial marker T solve, volume binning, initial pressure solve, and optional
!!    `target_beta` calibration
!! 3. Outer Picard/Anderson loop with `topo_fresh`-guarded surface tracing,
!!    LCFS detection, Redl-Landreman bootstrap + Anderson mixing, pressure solve,
!!    optional SOL resistivity projection, adaptive `nl_tol` + LU refactor trigger,
!!    `mhd_eq3_relax`, optional Level-2 `freeb_level2_update`, SER dt ramping,
!!    and `freeze_topo` on the final 2 outer iterations
!! 4. Final profile, trace, and diagnostic evaluation
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_solve(sm_ptr, n_outer_done, converged, timings_prod, timings_nonprod, error_str) &
    BIND(C, NAME="stellamaker_solve")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), INTENT(out) :: n_outer_done !< Number of outer Picard iterations executed
LOGICAL(KIND=c_bool), INTENT(out) :: converged !< Did outer fixed-point loop satisfy convergence tolerances?
REAL(KIND=c_double), INTENT(out) :: timings_prod(8) !< Production timings [tot,setup,mhd,freeb,marker_T,topo_tr,p_solve,boot_bin]
REAL(KIND=c_double), INTENT(out) :: timings_nonprod(5) !< Diagnostic timings [tot,loop_diag,post_poinc,post_chord,post_eval_io]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
TYPE(xmhd_sub_fields) :: ic_fields
TYPE(oft_timer) :: tot_timer, iter_timer, sub_timer, stage_timer
INTEGER(i4) :: k, j, idx_p, ns, n_outer, nst, lits, nlits, lits_cum, nlits_cum, lits_prev, nlits_prev
INTEGER(i4) :: nfp_trace, nfp_tr_k, tr_its, freeb_mode
REAL(r8) :: rel_res, bs_res, ekin, dB_rel, dBn_rel, alpha_img, beta_ratio, t_tr_one
REAL(r8) :: ekin_full, ekin_eth, dt_curr, dt_end, nl_tol_stage, outer_err, aa_mix
REAL(r8) :: s_lcfs_val, phi_launch_rad, lam_scale_it, lam_scale_curr, p_scale_e, p_scale_curr
REAL(r8) :: eth_orig, s_mid, w_p, p_mid, ip_corr, alpha_ol, dI_ip, I_ind_est
REAL(r8) :: tr_T_scale, tr_s_edge, tr_q_coef(4), tr_fit_err, tr_p_res
REAL(r8) :: t_setup_tot, t_marker_tot, t_topo_tr_tot, t_p_solve_tot, t_boot_bin_tot
REAL(r8) :: t_relax_tot, t_freeb_tot, t_loop_diag_tot, t_post_poinc_tot, t_post_chord_tot, t_post_eval_io_tot
REAL(r8) :: t_prod_tot, t_nonprod_tot, t_wall, t_iter
REAL(r8), ALLOCATABLE :: lam_prev(:), aa_wts(:)
LOGICAL :: do_clean, do_force_pre, conv_f, used_aa, use_eta_vec, has_cd
LOGICAL :: use_kperp_matched, use_direct_transport, use_transport_target, use_fixed_cond
LOGICAL :: use_kperp_hybrid, topo_fresh, enable_bs, freeze_lam, do_mg_T, pm_save
n_outer_done = 0_c_int
converged = .FALSE._c_bool
timings_prod = 0.0_c_double
timings_nonprod = 0.0_c_double
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_solve', error_str)
  RETURN
END IF
IF(.NOT.self%ic_set)THEN
  CALL copy_string('Initialize magnetic field before calling stellamaker_solve', error_str)
  RETURN
END IF
use_kperp_matched = (self%settings%profile_mode == 0_c_int .OR. self%settings%profile_mode == 1_c_int)
use_direct_transport = (self%settings%profile_mode == 1_c_int) .OR. self%has_kperp_in
use_transport_target = (self%settings%profile_mode == 2_c_int)
use_fixed_cond = (self%settings%profile_mode == 4_c_int)
IF(self%use_decoupled_T .AND. (use_transport_target .OR. use_fixed_cond))THEN
  CALL copy_string('transport_target and fixed_conduction modes require marker_order == order', error_str)
  RETURN
END IF
freeb_mode = INT(self%settings%freeb_mode, i4)
IF(freeb_mode > 0_i4 .AND. (.NOT.self%fb_state%initialized))THEN
  CALL copy_string('Free-boundary mode requires stellamaker_init_freeb_vacuum first', error_str)
  RETURN
END IF
!--- Initialize timers and local controls
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
CALL tot_timer%tick()
CALL stage_timer%tick()
t_setup_tot = 0.0_r8; t_marker_tot = 0.0_r8; t_topo_tr_tot = 0.0_r8
t_p_solve_tot = 0.0_r8; t_boot_bin_tot = 0.0_r8; t_relax_tot = 0.0_r8; t_freeb_tot = 0.0_r8
t_loop_diag_tot = 0.0_r8; t_post_poinc_tot = 0.0_r8; t_post_chord_tot = 0.0_r8; t_post_eval_io_tot = 0.0_r8
ns = self%state%ns
n_outer = MAX(INT(self%settings%n_outer, i4), 0_i4)
nfp_trace = MAX(INT(self%settings%nfp_trace, i4), 10_i4)
enable_bs = LOGICAL(self%settings%enable_bootstrap)
freeze_lam = LOGICAL(self%settings%freeze_lam_bs)
self%spec%use_psi_profile = LOGICAL(self%settings%use_psi_profile)
phi_launch_rad = self%settings%trace_phi_frac * (2.0_r8 * pi / REAL(self%nfp, r8))
do_mg_T = LOGICAL(self%settings%marker_use_mg) .AND. (.NOT.self%use_decoupled_T) .AND. &
  (xmhd_ML_lagrange%minlev < xmhd_ML_lagrange%nlevels)
!--- Setup persistent 5-field (B, V) mhd_eq3 relaxation solver when n_outer > 0
IF(n_outer > 0_i4)THEN
  IF(.NOT.self%xmhd_ready)THEN
    CALL xmhd_ML_hcurl_grad%vec_create(ic_fields%B)
    CALL ic_fields%B%add(0.0_r8, 1.0_r8, self%B_vec)
    CALL xmhd_ML_vlagrange%vec_create(ic_fields%V)
    IF(self%loaded_rst .AND. (.NOT.LOGICAL(self%settings%reset_V)))THEN
      CALL ic_fields%V%add(0.0_r8, 1.0_r8, self%V_vec)
    END IF
    CALL xmhd_ML_lagrange%vec_create(ic_fields%Ne)
    CALL ic_fields%Ne%set(self%spec%n0)
    CALL xmhd_ML_lagrange%vec_create(ic_fields%Ti)
    CALL ic_fields%Ti%set(1.0_r8)
    den_scale = self%spec%n0
    xmhd_taxis = 1_i4
    xmhd_minlev = self%minlev
    xmhd_si_pre_only = LOGICAL(self%settings%si_pre_only)
    xmhd_bnorm_force = (freeb_mode == 0_i4)
    CALL mhd_eq3_setup(ic_fields, pre_xml_node=self%xml_node)
    CALL ic_fields%B%delete(); DEALLOCATE(ic_fields%B)
    CALL ic_fields%V%delete(); DEALLOCATE(ic_fields%V)
    CALL ic_fields%Ne%delete(); DEALLOCATE(ic_fields%Ne)
    CALL ic_fields%Ti%delete(); DEALLOCATE(ic_fields%Ti)
    self%xmhd_ready = .TRUE.
  ELSE
    CALL mhd_eq3_sync_B(self%B_vec)
  END IF
END IF
t_setup_tot = stage_timer%tock()
!--- Initial frozen-B marker T solve, volume binning, initial pressure, and optional target_beta calibration
self%B_fe%u => self%B_vec; CALL self%B_fe%setup(xmhd_ML_hcurl_grad%current_level)
self%J_fe%u => self%B_vec; CALL self%J_fe%setup(xmhd_ML_hcurl_grad%current_level)
CALL sub_timer%tick()
CALL equil_solve_marker_T(self%ML_lag_T, self%B_fe, self%T_vec, self%settings%perp_ratio, &
  self%T_max, rel_res, use_mg=do_mg_T, cg_its_out=tr_its, core_cut=self%settings%marker_core_cut)
t_marker_tot = t_marker_tot + sub_timer%tock()
self%T_fe%u => self%T_vec; CALL self%T_fe%setup(self%ML_lag_T%current_level)
tr_T_scale = self%T_max
tr_s_edge = 1.0_r8
tr_q_coef = 0.0_r8
tr_fit_err = 0.0_r8
topo_fresh = .FALSE.
use_kperp_hybrid = LOGICAL(self%settings%kperp_mask_sol) .OR. &
  LOGICAL(self%settings%kperp_lcfs_clamp) .OR. &
  LOGICAL(self%settings%kperp_mask_islands) .OR. &
  LOGICAL(self%settings%kperp_uniform_q)
IF(use_fixed_cond)THEN
  IF(.NOT.ASSOCIATED(self%p_rhs_fixed))CALL xmhd_ML_lagrange%vec_create(self%p_rhs_fixed)
  CALL stage_timer%tick()
  CALL equil_volume_binning(self%ml_mesh%mesh, self%B_fe, self%J_fe, self%T_fe, &
    self%T_max, 0.0_r8, self%state, self%t_qord)
  t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
  CALL stage_timer%tick()
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
    self%spec, p_vec=self%p_vec, state=self%state)
  tr_T_scale = self%T_max
  tr_s_edge = self%state%s_lcfs
  CALL equil_eval_pdop_rhs(xmhd_ML_lagrange, self%B_fe, self%p_vec, self%settings%perp_ratio, self%p_rhs_fixed)
  t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
ELSE
  IF(freeb_mode > 0_i4)THEN
    IF(self%settings%freeb_fix_lcfs_s > 0.0_r8)THEN
      self%state%s_lcfs = self%settings%freeb_fix_lcfs_s
    ELSE
      CALL stage_timer%tick()
      CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, self%T_max, 0.0_r8, &
        self%state, nfp_trace=nfp_trace, phi_launch=phi_launch_rad)
      topo_fresh = .TRUE.
      t_topo_tr_tot = t_topo_tr_tot + stage_timer%tock()
      CALL stage_timer%tick()
      CALL equil_detect_lcfs(self%state, s_lcfs_val, omega_lcfs=1.0_r8, &
        s_lcfs_fallback=self%settings%freeb_init_lcfs_s)
      t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
    END IF
  END IF
  CALL stage_timer%tick()
  CALL equil_volume_binning(self%ml_mesh%mesh, self%B_fe, self%J_fe, self%T_fe, &
    self%T_max, 0.0_r8, self%state, self%t_qord)
  t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
  self%kperp_persist = -1.0_r8
  self%w_nested_persist = -1.0_r8
  self%s_stoch_persist = -1.0_r8
  IF(use_kperp_matched)THEN
    IF(use_kperp_hybrid .AND. (.NOT.topo_fresh))THEN
      CALL stage_timer%tick()
      IF(enable_bs .AND. (.NOT.freeze_lam))THEN
        nfp_tr_k = MIN(nfp_trace, 240_i4)
      ELSE
        nfp_tr_k = MERGE(MIN(nfp_trace, 240_i4), MIN(nfp_trace, 360_i4), n_outer >= 3_i4)
      END IF
      CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, self%T_max, 0.0_r8, &
        self%state, nfp_trace=nfp_tr_k, phi_launch=phi_launch_rad)
      topo_fresh = .TRUE.
      t_topo_tr_tot = t_topo_tr_tot + stage_timer%tock()
    END IF
    CALL stage_timer%tick()
    CALL sm_solve_kperp_p(self, self%B_fe, INT(self%settings%kperp_n_passes, i4), &
      .FALSE., use_direct_transport)
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  ELSE
    CALL stage_timer%tick()
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
      self%spec, p_vec=self%p_vec, state=self%state, T_lag_rep=self%ML_lag_T%current_level)
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  END IF
  IF(use_transport_target)THEN
    CALL stage_timer%tick()
    tr_T_scale = self%T_max
    tr_s_edge = self%state%s_lcfs
    CALL equil_calibrate_transport_p(xmhd_ML_lagrange, self%B_fe, self%T_vec, self%p_vec, &
      self%settings%perp_ratio, tr_T_scale, tr_q_coef, tr_fit_err)
    CALL equil_solve_transport_p(xmhd_ML_lagrange, self%B_fe, self%T_vec, self%p_vec, &
      self%settings%perp_ratio, tr_T_scale, tr_q_coef, tr_p_res)
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  END IF
END IF
CALL stage_timer%tick()
CALL equil_eval_diagnostics(self%ml_mesh%mesh, xmhd_ML_lagrange%current_level, self%B_fe, self%J_fe, &
  self%p_vec, self%T_vec, self%T_max, 0.0_r8, self%state, self%t_qord, &
  T_lag_rep=self%ML_lag_T%current_level)
t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
IF(self%settings%target_beta > 0.0_r8 .AND. self%state%beta_avg > 1.0d-12)THEN
  beta_ratio = self%settings%target_beta / self%state%beta_avg
  self%spec%T0 = self%spec%T_edge + (self%spec%T0 - self%spec%T_edge) * beta_ratio
  CALL stage_timer%tick()
  IF(use_kperp_matched)THEN
    CALL self%p_vec%scale(beta_ratio)
    IF(self%use_decoupled_T)CALL self%p_T_vec%scale(beta_ratio)
  ELSE
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
      self%spec, p_vec=self%p_vec, state=self%state, T_lag_rep=self%ML_lag_T%current_level)
  END IF
  t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  CALL stage_timer%tick()
  CALL equil_eval_diagnostics(self%ml_mesh%mesh, xmhd_ML_lagrange%current_level, self%B_fe, self%J_fe, &
    self%p_vec, self%T_vec, self%T_max, 0.0_r8, self%state, self%t_qord, &
    T_lag_rep=self%ML_lag_T%current_level)
  t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
END IF
CALL self%B_fe%delete(); CALL self%J_fe%delete(); CALL self%T_fe%delete()
has_cd = (ABS(self%cd_I_target) > 1.0_r8)
IF(has_cd)CALL sm_update_lam_cd(self%state, self%cd_I_target, self%cd_s0, self%cd_sigma)
IF((enable_bs .AND. self%loaded_rst) .OR. freeze_lam .OR. self%has_ext_lam .OR. has_cd)THEN
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
    self%spec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
    helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
    helical_cut=self%settings%helical_bs_cut, T_lag_rep=self%ML_lag_T%current_level)
END IF
!--- Initialize Anderson Acceleration state for outer bootstrap fixed point
aa_mix = self%settings%bs_omega
IF(self%settings%aa_beta > 0.0_r8)aa_mix = self%settings%aa_beta
CALL equil_aa_delete(self%aa_state)
CALL equil_aa_init(self%aa_state, ns + 1_i4, INT(self%settings%aa_depth, i4), beta=aa_mix)
ALLOCATE(lam_prev(0:ns), aa_wts(0:ns))
!--- Outer fixed-point Picard / Anderson loop
lits_cum = 0_i4
nlits_cum = 0_i4
lits_prev = 0_i4
nlits_prev = 0_i4
conv_f = .FALSE.
bs_res = 1.0_r8
dB_rel = 1.0_r8
dBn_rel = 0.0_r8
alpha_img = 0.0_r8
ekin_full = 0.0_r8
ekin_eth = 0.0_r8
t_wall = 0.0_r8
dt_curr = self%settings%dt_relax
lam_scale_curr = 1.0_r8
p_scale_curr = 1.0_r8
ip_corr = 1.0_r8
use_eta_vec = (freeb_mode > 0_i4) .AND. (self%settings%eta_vac_ratio > 1.001_r8)
self%n_outer_done = 0_i4
DO k = 1, n_outer
  CALL iter_timer%tick()
  self%B_fe%u => self%B_vec; CALL self%B_fe%setup(xmhd_ML_hcurl_grad%current_level)
  self%J_fe%u => self%B_vec; CALL self%J_fe%setup(xmhd_ML_hcurl_grad%current_level)
  self%T_fe%u => self%T_vec; CALL self%T_fe%setup(self%ML_lag_T%current_level)
  IF((.NOT.use_transport_target) .AND. (.NOT.use_fixed_cond) .AND. &
     ((enable_bs .AND. (.NOT.freeze_lam)) .OR. (freeb_mode > 0_i4 .AND. k > 1_i4)))THEN
    IF(.NOT.topo_fresh)THEN
      CALL sub_timer%tick()
      IF(self%s_stoch_persist > 0.0_r8 .AND. self%s_stoch_persist < 0.90_r8)THEN
        nfp_tr_k = nfp_trace
      ELSE
        nfp_tr_k = MERGE(MIN(nfp_trace, 240_i4), nfp_trace, (k <= n_outer - 3_i4 .AND. dB_rel > 2.0d-3))
      END IF
      CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, self%T_max, 0.0_r8, &
        self%state, nfp_trace=nfp_tr_k, phi_launch=phi_launch_rad)
      topo_fresh = .TRUE.
      t_tr_one = sub_timer%tock()
      t_topo_tr_tot = t_topo_tr_tot + t_tr_one
    END IF
    IF(freeb_mode > 0_i4)THEN
      CALL stage_timer%tick()
      IF(self%settings%freeb_fix_lcfs_s > 0.0_r8)THEN
        self%state%s_lcfs = self%settings%freeb_fix_lcfs_s
      ELSE
        CALL equil_detect_lcfs(self%state, s_lcfs_val, omega_lcfs=0.40_r8, &
          s_lcfs_fallback=self%settings%freeb_init_lcfs_s)
      END IF
      CALL equil_volume_binning(self%ml_mesh%mesh, self%B_fe, self%J_fe, self%T_fe, &
        self%T_max, 0.0_r8, self%state, self%t_qord)
      t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
    END IF
  END IF
  CALL stage_timer%tick()
  IF(has_cd)CALL sm_update_lam_cd(self%state, self%cd_I_target, self%cd_s0, self%cd_sigma)
  IF(use_transport_target .OR. use_fixed_cond)THEN
    IF(use_fixed_cond)THEN
      CALL equil_solve_fixed_p(xmhd_ML_lagrange, self%B_fe, self%p_rhs_fixed, self%p_vec, &
        self%settings%perp_ratio, tr_p_res)
    ELSE
      IF(self%fix_Ip_target .AND. ABS(self%target_Itor) > 1.0_r8 .AND. self%has_ext_lam)THEN
        CALL equil_solve_transport_p(xmhd_ML_lagrange, self%B_fe, self%T_vec, self%p_vec, &
          self%settings%perp_ratio, self%T_max, tr_q_coef, tr_p_res)
      ELSE
        CALL equil_solve_transport_p(xmhd_ML_lagrange, self%B_fe, self%T_vec, self%p_vec, &
          self%settings%perp_ratio, tr_T_scale, tr_q_coef, tr_p_res)
      END IF
    END IF
    IF(freeze_lam .OR. self%has_ext_lam)THEN
      self%state%s_lcfs = tr_s_edge
      IF(self%fix_Ip_target .AND. ABS(self%target_Itor) > 1.0_r8 .AND. self%has_ext_lam .AND. &
         ABS(self%lam_avg_ext * self%state%Phi_lcfs) > 1.0_r8)THEN
        alpha_ol = self%target_Itor / (self%lam_avg_ext * self%state%Phi_lcfs)
        IF(k >= 2_i4 .OR. ABS(self%state%I_tor_tot) > 1.0_r8)THEN
          dI_ip = self%target_Itor - self%state%I_tor_tot
          I_ind_est = MAX(ABS(alpha_ol * self%lam_avg_ext * self%state%Phi_lcfs), 0.20_r8 * ABS(self%target_Itor))
          ip_corr = MIN(MAX(ip_corr + self%ip_ctrl_omega * (dI_ip / SIGN(I_ind_est, self%target_Itor)), 0.50_r8), 2.50_r8)
        END IF
        lam_scale_curr = MIN(MAX(alpha_ol * ip_corr, 0.15_r8), 3.00_r8)
        self%state%lam_bs = lam_scale_curr * self%lam_ext_orig
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
          self%spec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
          helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
          helical_cut=self%settings%helical_bs_cut)
      ELSE
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, tr_T_scale, 0.0_r8, &
          self%spec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
          helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
          helical_cut=self%settings%helical_bs_cut)
      END IF
    ELSE
      CALL self%lam_mu_vec%set(0.0_r8)
    END IF
    bs_res = 0.0_r8
    used_aa = .FALSE.
    IF(use_eta_vec)THEN
      CALL freeb_project_eta(xmhd_ML_lagrange%current_level, self%T_vec, tr_T_scale, 0.0_r8, &
        tr_s_edge, mhd_eq3_get_eta(), self%settings%eta_vac_ratio, self%eta_vec)
    END IF
  ELSE IF(enable_bs .AND. (.NOT.freeze_lam))THEN
    IF(self%settings%target_Eth > 1.0_r8 .AND. (.NOT.self%has_ext_p) .AND. self%state%E_th > 1.0_r8)THEN
      p_scale_e = MIN(MAX(self%settings%target_Eth / self%state%E_th, 0.85_r8), 1.18_r8)
      self%spec%T0 = self%spec%T_edge + (self%spec%T0 - self%spec%T_edge) * (0.5_r8 + 0.5_r8 * p_scale_e)
    END IF
    lam_prev = self%state%lam_bs
    IF(self%settings%aa_depth > 0_c_int)THEN
      CALL equil_compute_bootstrap(self%spec, self%state, omega=0.0_r8, bs_residual=bs_res, &
        taper_edge=LOGICAL(self%settings%taper_edge))
      aa_wts(0) = 0.0_r8
      aa_wts(1:ns) = MAX(self%state%V(1:ns) - self%state%V(0:ns - 1), 1.0d-12)
      CALL equil_aa_step(self%aa_state, lam_prev, self%state%lam_bs_new, aa_wts, &
        self%state%lam_bs, used_aa=used_aa)
      self%state%lam_bs(0) = 0.0_r8
    ELSE
      CALL equil_compute_bootstrap(self%spec, self%state, omega=self%settings%bs_omega, &
        bs_residual=bs_res, taper_edge=LOGICAL(self%settings%taper_edge))
      used_aa = .FALSE.
    END IF
    IF(self%has_ext_lam .AND. ABS(self%ext_lam_scale) > 1.0d-12)THEN
      lam_scale_it = self%ext_lam_scale
      IF(ABS(self%target_Itor) > 1.0_r8 .AND. ABS(self%lam_avg_ext * self%state%Phi_lcfs) > 1.0_r8)THEN
        alpha_ol = (self%target_Itor - self%state%I_bs_pred) / (self%lam_avg_ext * self%state%Phi_lcfs)
        IF(self%fix_Ip_target)THEN
          IF(k >= 2_i4 .OR. ABS(self%state%I_tor_tot) > 1.0_r8)THEN
            dI_ip = self%target_Itor - self%state%I_tor_tot
            I_ind_est = MAX(ABS(alpha_ol * self%lam_avg_ext * self%state%Phi_lcfs), 0.20_r8 * ABS(self%target_Itor))
            ip_corr = MIN(MAX(ip_corr + self%ip_ctrl_omega * (dI_ip / SIGN(I_ind_est, self%target_Itor)), 0.50_r8), 2.50_r8)
          END IF
          lam_scale_it = MIN(MAX(alpha_ol * ip_corr, 0.15_r8), 3.00_r8)
        ELSE
          lam_scale_it = MIN(MAX(alpha_ol, 0.15_r8), 1.80_r8)
        END IF
      END IF
      lam_prev = self%state%lam_bs
      DO j = 0, ns
        IF(self%state%s_grid(j) <= self%state%s_lcfs)THEN
          s_mid = MIN(MAX(self%state%s_psi(j), 0.0_r8), 1.0_r8)
          idx_p = MIN(MAX(INT(s_mid * REAL(ns, r8)), 0_i4), ns - 1_i4)
          w_p = s_mid * REAL(ns, r8) - REAL(idx_p, r8)
          p_mid = (1.0_r8 - w_p) * self%lam_ext_orig(idx_p) + w_p * self%lam_ext_orig(idx_p + 1)
          self%state%lam_bs(j) = self%state%lam_bs(j) + lam_scale_it * p_mid
        END IF
      END DO
      IF(use_kperp_matched)THEN
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
          self%spec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
          helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
          helical_cut=self%settings%helical_bs_cut, T_lag_rep=self%ML_lag_T%current_level)
      ELSE
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
          self%spec, p_vec=self%p_vec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
          helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
          helical_cut=self%settings%helical_bs_cut, T_lag_rep=self%ML_lag_T%current_level)
      END IF
      self%state%lam_bs = lam_prev
    ELSE
      IF(use_kperp_matched)THEN
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
          self%spec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
          helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
          helical_cut=self%settings%helical_bs_cut, T_lag_rep=self%ML_lag_T%current_level)
      ELSE
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
          self%spec, p_vec=self%p_vec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
          helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
          helical_cut=self%settings%helical_bs_cut, T_lag_rep=self%ML_lag_T%current_level)
      END IF
    END IF
  ELSE IF(freeze_lam .OR. self%has_ext_lam)THEN
    IF(ABS(self%target_Itor) > 1.0_r8 .AND. self%has_ext_lam .AND. &
       ABS(self%lam_avg_ext * self%state%Phi_lcfs) > 1.0_r8)THEN
      alpha_ol = self%target_Itor / (self%lam_avg_ext * self%state%Phi_lcfs)
      IF(self%fix_Ip_target)THEN
        IF(k >= 2_i4 .OR. ABS(self%state%I_tor_tot) > 1.0_r8)THEN
          dI_ip = self%target_Itor - self%state%I_tor_tot
          I_ind_est = MAX(ABS(alpha_ol * self%lam_avg_ext * self%state%Phi_lcfs), 0.20_r8 * ABS(self%target_Itor))
          ip_corr = MIN(MAX(ip_corr + self%ip_ctrl_omega * (dI_ip / SIGN(I_ind_est, self%target_Itor)), 0.50_r8), 2.50_r8)
        END IF
        lam_scale_curr = MIN(MAX(alpha_ol * ip_corr, 0.15_r8), 3.00_r8)
      ELSE
        lam_scale_curr = MIN(MAX(alpha_ol, 0.50_r8), 2.50_r8)
      END IF
      self%state%lam_bs = lam_scale_curr * self%lam_ext_orig
    END IF
    IF(self%settings%target_Eth > 1.0_r8 .AND. self%has_ext_p)THEN
      eth_orig = 0.0_r8
      DO j = 1, ns
        IF(self%state%s_grid(j - 1) >= self%state%s_lcfs)CYCLE
        s_mid = MIN(MAX(0.5_r8 * (self%state%s_psi(j - 1) + self%state%s_psi(j)), 0.0_r8), 1.0_r8)
        idx_p = MIN(MAX(INT(s_mid * REAL(ns, r8)), 0_i4), ns - 1_i4)
        w_p = s_mid * REAL(ns, r8) - REAL(idx_p, r8)
        p_mid = (1.0_r8 - w_p) * self%p_ext_orig(idx_p) + w_p * self%p_ext_orig(idx_p + 1)
        eth_orig = eth_orig + 1.5_r8 * p_mid * MAX(self%state%V(j) - self%state%V(j - 1), 0.0_r8)
      END DO
      IF(eth_orig > 1.0_r8)THEN
        p_scale_curr = MIN(MAX(self%settings%target_Eth / eth_orig, 0.50_r8), 2.50_r8)
        self%state%p_ext = p_scale_curr * self%p_ext_orig
      END IF
    END IF
    IF(use_kperp_matched)THEN
      IF(self%settings%target_Eth > 1.0_r8)THEN
        CALL sm_solve_kperp_p(self, self%B_fe, INT(self%settings%kperp_n_passes, i4), &
          .FALSE., use_direct_transport)
      END IF
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
        self%spec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
        helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
        helical_cut=self%settings%helical_bs_cut, T_lag_rep=self%ML_lag_T%current_level)
    ELSE
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
        self%spec, p_vec=self%p_vec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
        helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
        helical_cut=self%settings%helical_bs_cut, T_lag_rep=self%ML_lag_T%current_level)
    END IF
    bs_res = 0.0_r8
    used_aa = .FALSE.
  ELSE IF(has_cd)THEN
    IF(use_kperp_matched)THEN
      IF(self%settings%target_Eth > 1.0_r8)THEN
        CALL sm_solve_kperp_p(self, self%B_fe, INT(self%settings%kperp_n_passes, i4), &
          .FALSE., use_direct_transport)
      END IF
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
        self%spec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
        helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
        helical_cut=self%settings%helical_bs_cut, T_lag_rep=self%ML_lag_T%current_level)
    ELSE
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
        self%spec, p_vec=self%p_vec, state=self%state, lam_mu_vec=self%lam_mu_vec, &
        helical_flatten=LOGICAL(self%settings%helical_bs_flatten), &
        helical_cut=self%settings%helical_bs_cut, T_lag_rep=self%ML_lag_T%current_level)
    END IF
    bs_res = 0.0_r8
    used_aa = .FALSE.
  ELSE
    IF(use_kperp_matched)THEN
      IF(self%settings%target_Eth > 1.0_r8)THEN
        CALL sm_solve_kperp_p(self, self%B_fe, INT(self%settings%kperp_n_passes, i4), &
          .FALSE., use_direct_transport)
      END IF
    ELSE
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
        self%spec, p_vec=self%p_vec, state=self%state, T_lag_rep=self%ML_lag_T%current_level)
    END IF
    CALL self%lam_mu_vec%set(0.0_r8)
    bs_res = 0.0_r8
    used_aa = .FALSE.
  END IF
  IF((.NOT.use_transport_target) .AND. (.NOT.use_fixed_cond) .AND. use_eta_vec)THEN
    CALL freeb_project_eta(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
      self%state%s_lcfs, mhd_eq3_get_eta(), self%settings%eta_vac_ratio, self%eta_vec)
  END IF
  t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  CALL self%B_fe%delete(); CALL self%J_fe%delete(); CALL self%T_fe%delete()
  !--- Adaptive inexact inner Newton tolerance
  IF(LOGICAL(self%settings%inexact_nl))THEN
    IF(k == 1_i4)THEN
      nl_tol_stage = self%settings%nl_tol_max
    ELSE
      outer_err = MAX(bs_res, 5.0_r8 * dB_rel)
      nl_tol_stage = MIN(self%settings%nl_tol_max, MAX(self%settings%nl_tol_min, 2.0d-3 * outer_err))
    END IF
  ELSE IF(LOGICAL(self%settings%adaptive_nl_tol) .AND. n_outer >= 4_i4)THEN
    IF(k <= n_outer - 3_i4 .AND. dB_rel > 2.0d-3)THEN
      nl_tol_stage = 1.0d-4
    ELSE IF(k == n_outer - 2_i4 .AND. dB_rel > 1.0d-3)THEN
      nl_tol_stage = 1.0d-5
    ELSE
      nl_tol_stage = -1.0_r8
    END IF
  ELSE
    nl_tol_stage = -1.0_r8
  END IF
  !--- Inner MHD relaxation stage (Backward Euler on 5-field (B, V))
  CALL sub_timer%tick()
  nst = INT(self%settings%nsteps_inner, i4)
  IF(k == 1_i4)nst = INT(self%settings%nsteps_first, i4)
  do_clean = (self%settings%divclean_freq > 0_c_int)
  IF(do_clean)do_clean = (MOD(k, INT(self%settings%divclean_freq, i4)) == 0_i4)
  do_force_pre = (k == 1_i4) .OR. use_eta_vec
  IF(k > 1_i4 .AND. nlits_prev > 0_i4)THEN
    IF((REAL(lits_prev, r8) / REAL(MAX(nlits_prev, 1_i4), r8) > 35.0_r8) .OR. &
       (lits_prev > 180_i4))do_force_pre = .TRUE.
  END IF
  IF(enable_bs .OR. freeze_lam .OR. self%has_ext_lam .OR. has_cd)THEN
    IF(use_eta_vec)THEN
      CALL mhd_eq3_relax(nst, dt_curr, LOGICAL(self%settings%reset_V), do_clean, &
        self%B_vec, self%V_vec, ekin, dB_rel, lits, nlits, &
        p_vec=self%p_vec, lam_mu_vec=self%lam_mu_vec, &
        force_pre_update=do_force_pre, verbose=LOGICAL(self%settings%verbose_inner), &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=self%settings%si_min, eta_vec=self%eta_vec)
    ELSE
      CALL mhd_eq3_relax(nst, dt_curr, LOGICAL(self%settings%reset_V), do_clean, &
        self%B_vec, self%V_vec, ekin, dB_rel, lits, nlits, &
        p_vec=self%p_vec, lam_mu_vec=self%lam_mu_vec, &
        force_pre_update=do_force_pre, verbose=LOGICAL(self%settings%verbose_inner), &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=self%settings%si_min)
    END IF
  ELSE
    IF(use_eta_vec)THEN
      CALL mhd_eq3_relax(nst, dt_curr, LOGICAL(self%settings%reset_V), do_clean, &
        self%B_vec, self%V_vec, ekin, dB_rel, lits, nlits, &
        p_vec=self%p_vec, force_pre_update=do_force_pre, &
        verbose=LOGICAL(self%settings%verbose_inner), &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=self%settings%si_min, eta_vec=self%eta_vec)
    ELSE
      CALL mhd_eq3_relax(nst, dt_curr, LOGICAL(self%settings%reset_V), do_clean, &
        self%B_vec, self%V_vec, ekin, dB_rel, lits, nlits, &
        p_vec=self%p_vec, force_pre_update=do_force_pre, &
        verbose=LOGICAL(self%settings%verbose_inner), &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=self%settings%si_min)
    END IF
  END IF
  t_relax_tot = t_relax_tot + sub_timer%tock()
  topo_fresh = .FALSE.
  !--- Level-2 open free-boundary Biot-Savart + harmonic lift update
  IF(freeb_mode == 2_i4 .AND. k >= INT(self%settings%freeb_start_iter, i4))THEN
    CALL sub_timer%tick()
    self%B_fe%u => self%B_vec; CALL self%B_fe%setup(xmhd_ML_hcurl_grad%current_level)
    self%J_fe%u => self%B_vec; CALL self%J_fe%setup(xmhd_ML_hcurl_grad%current_level)
    CALL freeb_level2_update(self%fb_state, self%ml_mesh, xmhd_ML_H1grad, &
      self%B_fe, self%J_fe, self%B_vec, self%settings%freeb_omega, dBn_rel, alpha_img)
    CALL self%B_fe%delete(); CALL self%J_fe%delete()
    t_freeb_tot = t_freeb_tot + sub_timer%tock()
  END IF
  !--- SER dt adaptation
  IF(self%settings%dt_max > self%settings%dt_relax)THEN
    IF(dt_end < 0.9_r8 * dt_curr)THEN
      dt_curr = MAX(self%settings%dt_relax * 0.25_r8, dt_end)
    ELSE
      dt_curr = MIN(self%settings%dt_max, dt_curr * self%settings%ser_factor)
    END IF
  END IF
  lits_cum = lits_cum + lits
  nlits_cum = nlits_cum + nlits
  lits_prev = lits
  nlits_prev = nlits
  !--- Post-stage marker T, pressure, and diagnostics
  self%B_fe%u => self%B_vec; CALL self%B_fe%setup(xmhd_ML_hcurl_grad%current_level)
  self%J_fe%u => self%B_vec; CALL self%J_fe%setup(xmhd_ML_hcurl_grad%current_level)
  CALL sub_timer%tick()
  CALL equil_solve_marker_T(self%ML_lag_T, self%B_fe, self%T_vec, self%settings%perp_ratio, &
    self%T_max, rel_res, use_mg=do_mg_T, cg_its_out=tr_its, core_cut=self%settings%marker_core_cut)
  t_marker_tot = t_marker_tot + sub_timer%tock()
  self%T_fe%u => self%T_vec; CALL self%T_fe%setup(self%ML_lag_T%current_level)
  IF(use_transport_target .OR. use_fixed_cond)THEN
    CALL stage_timer%tick()
    IF(use_fixed_cond)THEN
      CALL equil_solve_fixed_p(xmhd_ML_lagrange, self%B_fe, self%p_rhs_fixed, self%p_vec, &
        self%settings%perp_ratio, tr_p_res)
    ELSE
      IF(self%fix_Ip_target .AND. ABS(self%target_Itor) > 1.0_r8 .AND. self%has_ext_lam)THEN
        CALL equil_solve_transport_p(xmhd_ML_lagrange, self%B_fe, self%T_vec, self%p_vec, &
          self%settings%perp_ratio, self%T_max, tr_q_coef, tr_p_res)
      ELSE
        CALL equil_solve_transport_p(xmhd_ML_lagrange, self%B_fe, self%T_vec, self%p_vec, &
          self%settings%perp_ratio, tr_T_scale, tr_q_coef, tr_p_res)
      END IF
    END IF
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
    IF(self%fix_Ip_target .AND. ABS(self%target_Itor) > 1.0_r8 .AND. self%has_ext_lam)THEN
      CALL stage_timer%tick()
      CALL equil_volume_binning(self%ml_mesh%mesh, self%B_fe, self%J_fe, self%T_fe, &
        self%T_max, 0.0_r8, self%state, self%t_qord)
      t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
      CALL stage_timer%tick()
      CALL equil_eval_diagnostics(self%ml_mesh%mesh, xmhd_ML_lagrange%current_level, self%B_fe, self%J_fe, &
        self%p_vec, self%T_vec, self%T_max, 0.0_r8, self%state, self%t_qord, &
        T_lag_rep=self%ML_lag_T%current_level)
      t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
    ELSE
      CALL stage_timer%tick()
      CALL equil_eval_diagnostics(self%ml_mesh%mesh, xmhd_ML_lagrange%current_level, self%B_fe, self%J_fe, &
        self%p_vec, self%T_vec, tr_T_scale, 0.0_r8, self%state, self%t_qord, &
        T_lag_rep=self%ML_lag_T%current_level)
      t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
    END IF
  ELSE
    CALL stage_timer%tick()
    CALL equil_volume_binning(self%ml_mesh%mesh, self%B_fe, self%J_fe, self%T_fe, &
      self%T_max, 0.0_r8, self%state, self%t_qord)
    t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
    IF(use_kperp_matched)THEN
      IF(use_kperp_hybrid .AND. MOD(k, 2_i4) == 0_i4 .AND. k <= n_outer - 2_i4)THEN
        CALL stage_timer%tick()
        IF(self%s_stoch_persist > 0.0_r8 .AND. self%s_stoch_persist < 0.90_r8)THEN
          nfp_tr_k = MIN(nfp_trace, 360_i4)
        ELSE
          nfp_tr_k = MERGE(MIN(nfp_trace, 240_i4), MIN(nfp_trace, 360_i4), (k <= n_outer - 3_i4 .AND. dB_rel > 2.0d-3))
        END IF
        CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, self%T_max, 0.0_r8, &
          self%state, nfp_trace=nfp_tr_k, phi_launch=phi_launch_rad)
        topo_fresh = .TRUE.
        t_topo_tr_tot = t_topo_tr_tot + stage_timer%tock()
      END IF
      CALL stage_timer%tick()
      CALL sm_solve_kperp_p(self, self%B_fe, &
        MERGE(1_i4, MIN(INT(self%settings%kperp_n_passes, i4), 2_i4), k >= 2_i4), &
        (k > n_outer - 2_i4), use_direct_transport)
      t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
    ELSE
      CALL stage_timer%tick()
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, self%T_vec, self%T_max, 0.0_r8, &
        self%spec, p_vec=self%p_vec, state=self%state, T_lag_rep=self%ML_lag_T%current_level)
      t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
    END IF
    CALL stage_timer%tick()
    CALL equil_eval_diagnostics(self%ml_mesh%mesh, xmhd_ML_lagrange%current_level, self%B_fe, self%J_fe, &
      self%p_vec, self%T_vec, self%T_max, 0.0_r8, self%state, self%t_qord, &
      T_lag_rep=self%ML_lag_T%current_level)
    t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
  END IF
  CALL self%B_fe%delete(); CALL self%J_fe%delete(); CALL self%T_fe%delete()
  ekin_full = REAL(self%nfp, r8) * ekin
  ekin_eth = ekin_full / MAX(self%state%E_th, 1.0d-30)
  t_iter = iter_timer%tock()
  t_wall = t_wall + t_iter
  self%n_outer_done = k
  IF(oft_env%head_proc .AND. oft_env%pm)THEN
    WRITE(*,'(A,I3,A,F6.1,A,F6.3,A,F9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,I4,A,I3)') &
      'Outer ', k, ' [', t_wall, 's] beta=', self%state%beta_avg * 100.0_r8, &
      '% Itor=', self%state%I_tor_tot * 1.0d-3, 'kA Rfb_p=', self%state%R_fb_perp, &
      ' Rbs=', bs_res, ' dB=', dB_rel, ' lits=', lits, ' nl=', nlits
  END IF
  IF(k >= 3_i4)THEN
    conv_f = (dB_rel < self%settings%dB_tol)
    IF(self%settings%fb_tol > 0.0_r8)conv_f = conv_f .AND. (self%state%R_fb_perp < self%settings%fb_tol)
    IF(enable_bs .AND. (.NOT.freeze_lam))conv_f = conv_f .AND. (bs_res < self%settings%bs_tol)
    IF(freeb_mode == 2_i4 .AND. k >= INT(self%settings%freeb_start_iter, i4))THEN
      conv_f = conv_f .AND. (dBn_rel < 5.0_r8 * self%settings%dB_tol)
    END IF
    IF(conv_f)EXIT
  END IF
END DO
!--- Final profile, field-line trace, bootstrap, and diagnostics evaluation
CALL stage_timer%tick()
self%B_fe%u => self%B_vec; CALL self%B_fe%setup(xmhd_ML_hcurl_grad%current_level)
self%J_fe%u => self%B_vec; CALL self%J_fe%setup(xmhd_ML_hcurl_grad%current_level)
self%T_fe%u => self%T_vec; CALL self%T_fe%setup(self%ML_lag_T%current_level)
CALL equil_volume_binning(self%ml_mesh%mesh, self%B_fe, self%J_fe, self%T_fe, &
  self%T_max, 0.0_r8, self%state, self%t_qord)
t_post_eval_io_tot = t_post_eval_io_tot + stage_timer%tock()
CALL stage_timer%tick()
CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, self%T_max, 0.0_r8, self%state, &
  nfp_trace=nfp_trace, extract_boozer=LOGICAL(self%settings%extract_boozer), &
  booz_mmax=INT(self%settings%booz_mmax, i4), booz_nmax=INT(self%settings%booz_nmax, i4), &
  booz_stel_sym=LOGICAL(self%settings%booz_stel_sym), phi_launch=phi_launch_rad, &
  booz_hanning=LOGICAL(self%settings%booz_hanning))
t_post_poinc_tot = t_post_poinc_tot + stage_timer%tock()
CALL stage_timer%tick()
CALL equil_compute_bootstrap(self%spec, self%state, omega=0.0_r8, bs_residual=bs_res, &
  taper_edge=LOGICAL(self%settings%taper_edge))
IF(LOGICAL(self%settings%eval_j_proj))THEN
  CALL equil_eval_diagnostics(self%ml_mesh%mesh, xmhd_ML_lagrange%current_level, self%B_fe, self%J_fe, &
    self%p_vec, self%T_vec, self%T_max, 0.0_r8, self%state, self%t_qord, &
    vlag_rep=xmhd_ML_vlagrange%current_level, T_lag_rep=self%ML_lag_T%current_level)
ELSE
  CALL equil_eval_diagnostics(self%ml_mesh%mesh, xmhd_ML_lagrange%current_level, self%B_fe, self%J_fe, &
    self%p_vec, self%T_vec, self%T_max, 0.0_r8, self%state, self%t_qord, &
    T_lag_rep=self%ML_lag_T%current_level)
END IF
CALL self%B_fe%delete(); CALL self%J_fe%delete(); CALL self%T_fe%delete()
t_post_eval_io_tot = t_post_eval_io_tot + stage_timer%tock()
DEALLOCATE(lam_prev, aa_wts)
!--- Record summary state and timing arrays
t_prod_tot = t_setup_tot + t_relax_tot + t_freeb_tot + t_marker_tot + &
  t_topo_tr_tot + t_p_solve_tot + t_boot_bin_tot
t_nonprod_tot = t_loop_diag_tot + t_post_poinc_tot + t_post_chord_tot + t_post_eval_io_tot
timings_prod = (/ t_prod_tot, t_setup_tot, t_relax_tot, t_freeb_tot, &
  t_marker_tot, t_topo_tr_tot, t_p_solve_tot, t_boot_bin_tot /)
timings_nonprod = (/ t_nonprod_tot, t_loop_diag_tot, t_post_poinc_tot, &
  t_post_chord_tot, t_post_eval_io_tot /)
self%ekin_full = ekin_full
self%bs_res = bs_res
self%dB_rel = dB_rel
self%dBn_rel = dBn_rel
self%alpha_img = alpha_img
self%lits_cum = lits_cum
self%nlits_cum = nlits_cum
self%solved = .TRUE.
n_outer_done = INT(self%n_outer_done, c_int)
converged = LOGICAL(conv_f, c_bool)
oft_env%pm = pm_save
END SUBROUTINE stellamaker_solve
!---------------------------------------------------------------------------------
!> Retrieve global equilibrium scalar diagnostics into a C-interop struct
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_get_stats(sm_ptr, stats, error_str) BIND(C, NAME="stellamaker_get_stats")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
TYPE(stellamaker_stats_type), INTENT(out) :: stats !< Output global statistics struct
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
INTEGER(i4), PARAMETER :: n_scan = 200_i4
INTEGER(i4) :: ns, i, j, cell, ierr
REAL(r8) :: s_stoch_eff, f_lcfs, phi_abs, phi_prev, phi_curr, frac, sT_eff
REAL(r8) :: R_curr, R_prev, sT_curr, sT_prev, pt(3), f(4), fmin, fmax, gop(3, 4), vol, Tv(1)
REAL(r8) :: scan_loc(2, n_scan), scan_glob(2, n_scan)
LOGICAL :: found_lcfs
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_get_stats', error_str)
  RETURN
END IF
ns = self%state%ns
!--- Compute effective closed-surface toroidal flux fraction s_stoch and outboard R_lcfs0
IF(self%s_stoch_persist > 0.0_r8)THEN
  s_stoch_eff = MIN(MAX(self%s_stoch_persist, 0.0_r8), 1.0_r8)
ELSE IF(self%state%s_lcfs < 0.9999_r8 .AND. ABS(self%state%Phi_t) > 1.0d-30)THEN
  s_stoch_eff = MIN(MAX(ABS(self%state%Phi_lcfs / self%state%Phi_t), 0.0_r8), 1.0_r8)
ELSE
  s_stoch_eff = 1.0_r8
END IF
f_lcfs = s_stoch_eff
IF(self%state%s_lcfs < 0.9999_r8 .AND. ABS(self%state%Phi_t) > 1.0d-30)THEN
  f_lcfs = MIN(f_lcfs, MIN(MAX(ABS(self%state%Phi_lcfs / self%state%Phi_t), 0.0_r8), 1.0_r8))
END IF
stats%s_stoch = f_lcfs
stats%R_lcfs0 = self%state%R_out0
IF(f_lcfs < 0.995_r8 .AND. self%T_max > 1.0d-30 .AND. &
   self%state%R_out0 > self%state%R_ax0 .AND. ABS(self%state%Phi_t) > 1.0d-30)THEN
  phi_abs = ABS(self%state%Phi_t)
  sT_eff = 1.0_r8
  DO j = 1, ns
    phi_prev = ABS(self%state%Phi_tor(j - 1)) / phi_abs
    phi_curr = ABS(self%state%Phi_tor(j)) / phi_abs
    IF(phi_curr >= f_lcfs)THEN
      IF(phi_curr > phi_prev + 1.0d-30)THEN
        frac = MIN(MAX((f_lcfs - phi_prev) / (phi_curr - phi_prev), 0.0_r8), 1.0_r8)
      ELSE
        frac = 0.0_r8
      END IF
      sT_eff = self%state%s_grid(j - 1) + frac * (self%state%s_grid(j) - self%state%s_grid(j - 1))
      EXIT
    END IF
  END DO
  IF(self%state%s_lcfs < 0.9999_r8 .AND. sT_eff > self%state%s_lcfs)sT_eff = self%state%s_lcfs
  self%T_fe%u => self%T_vec
  CALL self%T_fe%setup(self%ML_lag_T%current_level)
  scan_loc = 0.0_r8
  cell = 0_i4
  DO i = 1, n_scan
    R_curr = self%state%R_ax0 + (self%state%R_out0 - self%state%R_ax0) * &
      REAL(i - 1, r8) / REAL(n_scan - 1, r8)
    pt = (/ self%state%Z_ax0, R_curr, 0.0_r8 /)
    CALL mesh_findcell(self%ml_mesh%mesh, cell, pt, f)
    fmin = MINVAL(f); fmax = MAXVAL(f)
    IF(cell == 0_i4 .OR. fmin < -1.0d-2 .OR. fmax > 1.0_r8 + 1.0d-2)THEN
      cell = 0_i4
      CALL mesh_findcell2(self%ml_mesh%mesh, cell, pt, 24_i4, f)
      fmin = MINVAL(f); fmax = MAXVAL(f)
    END IF
    IF(cell > 0_i4 .AND. fmin >= -1.0d-2 .AND. fmax <= 1.0_r8 + 1.0d-2)THEN
      CALL self%ml_mesh%mesh%jacobian(cell, f, gop, vol)
      CALL self%T_fe%interp(cell, f, gop, Tv)
      scan_loc(1, i) = 1.0_r8
      scan_loc(2, i) = Tv(1)
    END IF
  END DO
  CALL self%T_fe%delete()
#ifdef HAVE_MPI
  CALL MPI_ALLREDUCE(scan_loc, scan_glob, 2 * n_scan, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
  scan_glob = scan_loc
#endif
  found_lcfs = .FALSE.
  R_prev = self%state%R_ax0
  sT_prev = 0.0_r8
  DO i = 1, n_scan
    IF(scan_glob(1, i) <= 0.5_r8)CYCLE
    R_curr = self%state%R_ax0 + (self%state%R_out0 - self%state%R_ax0) * &
      REAL(i - 1, r8) / REAL(n_scan - 1, r8)
    sT_curr = 1.0_r8 - (scan_glob(2, i) / scan_glob(1, i)) / self%T_max
    IF(sT_curr >= sT_eff)THEN
      IF(found_lcfs .AND. sT_curr > sT_prev + 1.0d-30)THEN
        frac = MIN(MAX((sT_eff - sT_prev) / (sT_curr - sT_prev), 0.0_r8), 1.0_r8)
        stats%R_lcfs0 = R_prev + frac * (R_curr - R_prev)
      ELSE
        stats%R_lcfs0 = R_curr
      END IF
      EXIT
    END IF
    R_prev = R_curr
    sT_prev = sT_curr
    found_lcfs = .TRUE.
  END DO
END IF
stats%beta_avg = self%state%beta_avg
stats%I_tor_tot = self%state%I_tor_tot
stats%I_bs_pred = self%state%I_bs_pred
stats%E_mag = self%state%E_mag
stats%E_th = self%state%E_th
stats%E_kin = self%ekin_full
stats%V_tot = self%state%V_tot
stats%V_lcfs = self%state%V_lcfs
stats%V_open = self%state%V_open
stats%s_lcfs = self%state%s_lcfs
stats%Phi_t = self%state%Phi_t
stats%Phi_lcfs = self%state%Phi_lcfs
stats%R_ax0 = self%state%R_ax0
stats%Z_ax0 = self%state%Z_ax0
stats%R_out0 = self%state%R_out0
stats%a_eff = self%state%a_eff
stats%iota_ax = self%state%iota(0)
stats%iota_mid = self%state%iota(ns / 2)
stats%iota_edge = self%state%iota(ns)
stats%R_fb_all = self%state%R_fb_all
stats%R_fb_perp = self%state%R_fb_perp
stats%R_fb_par = self%state%R_fb_par
stats%R_fb_core = self%state%R_fb_core
stats%R_fb_edge = self%state%R_fb_edge
stats%R_fb_isl = self%state%R_fb_isl
stats%R_fb_vac = self%state%R_fb_vac
stats%R_fb_mag = self%state%R_fb_mag
stats%R_fb_mag_core = self%state%R_fb_mag_core
stats%R_fb_gB2 = self%state%R_fb_gB2
stats%R_fb_gB2_core = self%state%R_fb_gB2_core
stats%R_fb_weak_p = self%state%R_fb_weak_p
stats%R_fb_weak_p_core = self%state%R_fb_weak_p_core
stats%R_fb_weak_gB2 = self%state%R_fb_weak_gB2
stats%R_fb_weak_gB2_core = self%state%R_fb_weak_gB2_core
stats%R_fb_proj = self%state%R_fb_proj
stats%R_fb_proj_core = self%state%R_fb_proj_core
stats%J_core_frac = self%state%J_core_frac
stats%J_edge_frac = self%state%J_edge_frac
stats%J_isl_ratio = self%state%J_isl_ratio
stats%J_vac_ratio = self%state%J_vac_ratio
stats%J_sol_ratio = self%state%J_sol_ratio
stats%F_qs_rel = self%state%F_qs_rel
stats%F_qs_sax = self%state%F_qs_sax
stats%jdotB_match = self%state%jdotB_match
stats%bs_res = self%bs_res
stats%dB_rel = self%dB_rel
stats%dBn_rel = self%dBn_rel
stats%alpha_img = self%alpha_img
stats%T_max = self%T_max
stats%T0 = self%spec%T0
stats%n_tr_good = INT(COUNT(self%state%tr_good), c_int)
stats%ntr = INT(self%state%ntr, c_int)
stats%ns = INT(self%state%ns, c_int)
stats%lits_cum = INT(self%lits_cum, c_int)
stats%nlits_cum = INT(self%nlits_cum, c_int)
stats%n_outer_done = INT(self%n_outer_done, c_int)
END SUBROUTINE stellamaker_get_stats
!---------------------------------------------------------------------------------
!> Retrieve 1D flux-surface equilibrium profiles of length `ns + 1`
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_get_profiles(sm_ptr, ns_in, s_grid, s_psi, V, Phi_tor, iota, &
    p_prof, lam_bs, eps, ft, jdotB_bs, error_str) BIND(C, NAME="stellamaker_get_profiles")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: ns_in !< Expected number of bins (output length is ns_in + 1)
TYPE(c_ptr), VALUE, INTENT(in) :: s_grid !< Optional output s_grid(ns+1)
TYPE(c_ptr), VALUE, INTENT(in) :: s_psi !< Optional output s_psi(ns+1)
TYPE(c_ptr), VALUE, INTENT(in) :: V !< Optional output V(ns+1) [m^3]
TYPE(c_ptr), VALUE, INTENT(in) :: Phi_tor !< Optional output Phi_tor(ns+1) [Wb]
TYPE(c_ptr), VALUE, INTENT(in) :: iota !< Optional output iota(ns+1)
TYPE(c_ptr), VALUE, INTENT(in) :: p_prof !< Optional output p_prof(ns+1) [Pa]
TYPE(c_ptr), VALUE, INTENT(in) :: lam_bs !< Optional output lam_bs(ns+1) [A/(T*m^2)]
TYPE(c_ptr), VALUE, INTENT(in) :: eps !< Optional output eps(ns+1)
TYPE(c_ptr), VALUE, INTENT(in) :: ft !< Optional output ft(ns+1)
TYPE(c_ptr), VALUE, INTENT(in) :: jdotB_bs !< Optional output jdotB_bs(ns+1) [T*A/m^2]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
INTEGER(i4) :: ns, nlen, j
REAL(r8) :: s_eval, Te, Ti, ne, ni, dTe, dTi, dne, dni, p_val, dp_val
REAL(r8), POINTER :: arr_tmp(:)
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_get_profiles', error_str)
  RETURN
END IF
ns = self%state%ns
IF(INT(ns_in, i4) /= ns)THEN
  CALL copy_string('ns_in does not match current StellaMaker state ns', error_str)
  RETURN
END IF
nlen = ns + 1_i4
IF(C_ASSOCIATED(s_grid))THEN
  CALL C_F_POINTER(s_grid, arr_tmp, [nlen]); arr_tmp = self%state%s_grid(0:ns)
END IF
IF(C_ASSOCIATED(s_psi))THEN
  CALL C_F_POINTER(s_psi, arr_tmp, [nlen]); arr_tmp = self%state%s_psi(0:ns)
END IF
IF(C_ASSOCIATED(V))THEN
  CALL C_F_POINTER(V, arr_tmp, [nlen]); arr_tmp = self%state%V(0:ns)
END IF
IF(C_ASSOCIATED(Phi_tor))THEN
  CALL C_F_POINTER(Phi_tor, arr_tmp, [nlen]); arr_tmp = self%state%Phi_tor(0:ns)
END IF
IF(C_ASSOCIATED(iota))THEN
  CALL C_F_POINTER(iota, arr_tmp, [nlen]); arr_tmp = self%state%iota(0:ns)
END IF
IF(C_ASSOCIATED(p_prof))THEN
  CALL C_F_POINTER(p_prof, arr_tmp, [nlen])
  IF(self%spec%use_ext_p)THEN
    arr_tmp = self%state%p_ext(0:ns)
  ELSE
    DO j = 0, ns
      IF(self%spec%use_psi_profile)THEN
        s_eval = self%state%s_psi(j)
      ELSE
        s_eval = self%state%s_grid(j)
      END IF
      CALL equil_eval_profile(self%spec, s_eval, Te, Ti, ne, ni, dTe, dTi, dne, dni, p_val, dp_val)
      arr_tmp(j + 1) = p_val
    END DO
  END IF
END IF
IF(C_ASSOCIATED(lam_bs))THEN
  CALL C_F_POINTER(lam_bs, arr_tmp, [nlen]); arr_tmp = self%state%lam_bs(0:ns)
END IF
IF(C_ASSOCIATED(eps))THEN
  CALL C_F_POINTER(eps, arr_tmp, [nlen]); arr_tmp = self%state%eps(0:ns)
END IF
IF(C_ASSOCIATED(ft))THEN
  CALL C_F_POINTER(ft, arr_tmp, [nlen]); arr_tmp = self%state%ft(0:ns)
END IF
IF(C_ASSOCIATED(jdotB_bs))THEN
  CALL C_F_POINTER(jdotB_bs, arr_tmp, [nlen]); arr_tmp = self%state%jdotB_bs(0:ns)
END IF
END SUBROUTINE stellamaker_get_profiles
!---------------------------------------------------------------------------------
!> Trace magnetic field lines and return Poincare punctures directly in memory
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_trace_poincare(sm_ptr, ntr_in, nfp_tr_in, phi_launch, eval_p, eval_T, &
    max_pts, npts_out, r_out, z_out, p_out, T_out, line_out, plane_out, poinc_prefix, error_str) &
    BIND(C, NAME="stellamaker_trace_poincare")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: ntr_in !< Number of launch lines (<= 0 uses settings%ntr)
INTEGER(KIND=c_int), VALUE, INTENT(in) :: nfp_tr_in !< Field periods to trace (<= 0 uses settings%nfp_trace)
REAL(KIND=c_double), VALUE, INTENT(in) :: phi_launch !< Launch toroidal angle [rad]
LOGICAL(KIND=c_bool), VALUE, INTENT(in) :: eval_p !< Sample FE pressure p at punctures?
LOGICAL(KIND=c_bool), VALUE, INTENT(in) :: eval_T !< Sample FE marker T at punctures?
INTEGER(KIND=c_int), VALUE, INTENT(in) :: max_pts !< Capacity of output puncture arrays
INTEGER(KIND=c_int), INTENT(out) :: npts_out !< Number of punctures returned (<= max_pts)
TYPE(c_ptr), VALUE, INTENT(in) :: r_out !< Output R [m] `(max_pts)`
TYPE(c_ptr), VALUE, INTENT(in) :: z_out !< Output Z [m] `(max_pts)`
TYPE(c_ptr), VALUE, INTENT(in) :: p_out !< Optional output p [Pa] `(max_pts)`
TYPE(c_ptr), VALUE, INTENT(in) :: T_out !< Optional output T `(max_pts)`
TYPE(c_ptr), VALUE, INTENT(in) :: line_out !< Optional output 1-based line index `(max_pts)`
TYPE(c_ptr), VALUE, INTENT(in) :: plane_out !< Optional output 1-based plane index `(max_pts)`
CHARACTER(KIND=c_char), INTENT(in) :: poinc_prefix(OFT_PATH_SLEN) !< Optional ASCII file prefix (empty for memory-only)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
TYPE(equil_bs_state) :: tr_state
INTEGER(i4) :: ntr_use, nfp_use, cap, npts_f
REAL(r8) :: T_max_use
REAL(r8), POINTER :: r_f(:), z_f(:), p_f(:), T_f(:)
INTEGER(i4), POINTER :: line_f(:), plane_f(:)
REAL(r8), ALLOCATABLE :: p_dummy(:), T_dummy(:)
INTEGER(i4), ALLOCATABLE :: line_dummy(:), plane_dummy(:)
CHARACTER(LEN=OFT_PATH_SLEN) :: prefix_f, f_poinc, f_poinc_p, f_poinc_T
LOGICAL :: do_p, do_T, pm_save
npts_out = 0_c_int
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done .OR. (.NOT.self%ic_set))THEN
  CALL copy_string('Setup and initialize magnetic field before stellamaker_trace_poincare', error_str)
  RETURN
END IF
cap = MAX(INT(max_pts, i4), 0_i4)
IF(cap <= 0_i4 .OR. (.NOT.C_ASSOCIATED(r_out)) .OR. (.NOT.C_ASSOCIATED(z_out)))THEN
  CALL copy_string('max_pts > 0 and r_out/z_out pointers are required', error_str)
  RETURN
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
ntr_use = INT(ntr_in, i4)
IF(ntr_use <= 0_i4)ntr_use = self%state%ntr
nfp_use = INT(nfp_tr_in, i4)
IF(nfp_use <= 0_i4)nfp_use = INT(self%settings%nfp_trace, i4)
do_p = LOGICAL(eval_p)
do_T = LOGICAL(eval_T)
CALL copy_string_rev(poinc_prefix, prefix_f)
f_poinc = ''; f_poinc_p = ''; f_poinc_T = ''
IF(LEN_TRIM(prefix_f) > 0)THEN
  f_poinc = TRIM(prefix_f)//'_poinc.dat'
  IF(do_p)f_poinc_p = TRIM(prefix_f)//'_poinc_p.dat'
  IF(do_T)f_poinc_T = TRIM(prefix_f)//'_poinc_T.dat'
END IF
CALL C_F_POINTER(r_out, r_f, [cap])
CALL C_F_POINTER(z_out, z_f, [cap])
NULLIFY(p_f, T_f, line_f, plane_f)
IF(C_ASSOCIATED(p_out))CALL C_F_POINTER(p_out, p_f, [cap])
IF(C_ASSOCIATED(T_out))CALL C_F_POINTER(T_out, T_f, [cap])
IF(C_ASSOCIATED(line_out))CALL C_F_POINTER(line_out, line_f, [cap])
IF(C_ASSOCIATED(plane_out))CALL C_F_POINTER(plane_out, plane_f, [cap])
IF(.NOT.ASSOCIATED(p_f))ALLOCATE(p_dummy(cap))
IF(.NOT.ASSOCIATED(T_f))ALLOCATE(T_dummy(cap))
IF(.NOT.ASSOCIATED(line_f))ALLOCATE(line_dummy(cap))
IF(.NOT.ASSOCIATED(plane_f))ALLOCATE(plane_dummy(cap))
T_max_use = self%T_max
IF(T_max_use <= 1.0d-30)T_max_use = 1.0_r8
self%B_fe%u => self%B_vec; CALL self%B_fe%setup(xmhd_ML_hcurl_grad%current_level)
self%T_fe%u => self%T_vec; CALL self%T_fe%setup(self%ML_lag_T%current_level)
CALL equil_bs_init(tr_state, ns=self%state%ns, ntr=ntr_use, nfp=self%nfp, taxis=1_i4, helicity_N=self%qs_N)
IF(do_p)THEN
  self%p_fe%u => self%p_vec; CALL self%p_fe%setup(xmhd_ML_lagrange%current_level)
  IF(ASSOCIATED(p_f) .AND. ASSOCIATED(T_f) .AND. ASSOCIATED(line_f) .AND. ASSOCIATED(plane_f))THEN
    CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, T_max_use, 0.0_r8, tr_state, &
      nfp_trace=nfp_use, poinc_file=TRIM(f_poinc), phi_launch=REAL(phi_launch, r8), &
      p_interp=self%p_fe, poinc_p_file=TRIM(f_poinc_p), poinc_T_file=TRIM(f_poinc_T), &
      poinc_npts_out=npts_f, poinc_r_out=r_f, poinc_z_out=z_f, &
      poinc_p_out=p_f, poinc_T_out=T_f, poinc_line_out=line_f, poinc_plane_out=plane_f)
  ELSE
    CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, T_max_use, 0.0_r8, tr_state, &
      nfp_trace=nfp_use, poinc_file=TRIM(f_poinc), phi_launch=REAL(phi_launch, r8), &
      p_interp=self%p_fe, poinc_p_file=TRIM(f_poinc_p), poinc_T_file=TRIM(f_poinc_T), &
      poinc_npts_out=npts_f, poinc_r_out=r_f, poinc_z_out=z_f, &
      poinc_p_out=p_dummy, poinc_T_out=T_dummy, poinc_line_out=line_dummy, poinc_plane_out=plane_dummy)
    IF(ASSOCIATED(p_f) .AND. npts_f > 0_i4)p_f(1:npts_f) = p_dummy(1:npts_f)
    IF(ASSOCIATED(T_f) .AND. npts_f > 0_i4)T_f(1:npts_f) = T_dummy(1:npts_f)
    IF(ASSOCIATED(line_f) .AND. npts_f > 0_i4)line_f(1:npts_f) = line_dummy(1:npts_f)
    IF(ASSOCIATED(plane_f) .AND. npts_f > 0_i4)plane_f(1:npts_f) = plane_dummy(1:npts_f)
  END IF
  CALL self%p_fe%delete()
ELSE
  IF(ASSOCIATED(T_f) .AND. ASSOCIATED(line_f) .AND. ASSOCIATED(plane_f))THEN
    IF(do_T)THEN
      CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, T_max_use, 0.0_r8, tr_state, &
        nfp_trace=nfp_use, poinc_file=TRIM(f_poinc), phi_launch=REAL(phi_launch, r8), &
        poinc_T_file=TRIM(f_poinc_T), &
        poinc_npts_out=npts_f, poinc_r_out=r_f, poinc_z_out=z_f, &
        poinc_T_out=T_f, poinc_line_out=line_f, poinc_plane_out=plane_f)
    ELSE
      CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, T_max_use, 0.0_r8, tr_state, &
        nfp_trace=nfp_use, poinc_file=TRIM(f_poinc), phi_launch=REAL(phi_launch, r8), &
        poinc_npts_out=npts_f, poinc_r_out=r_f, poinc_z_out=z_f, &
        poinc_line_out=line_f, poinc_plane_out=plane_f)
      IF(npts_f > 0_i4)T_f(1:npts_f) = 0.0_r8
    END IF
    IF(ASSOCIATED(p_f) .AND. npts_f > 0_i4)p_f(1:npts_f) = 0.0_r8
  ELSE
    IF(do_T)THEN
      CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, T_max_use, 0.0_r8, tr_state, &
        nfp_trace=nfp_use, poinc_file=TRIM(f_poinc), phi_launch=REAL(phi_launch, r8), &
        poinc_T_file=TRIM(f_poinc_T), &
        poinc_npts_out=npts_f, poinc_r_out=r_f, poinc_z_out=z_f, &
        poinc_T_out=T_dummy, poinc_line_out=line_dummy, poinc_plane_out=plane_dummy)
    ELSE
      CALL equil_trace_surfaces(self%ml_mesh, self%B_fe, self%T_fe, T_max_use, 0.0_r8, tr_state, &
        nfp_trace=nfp_use, poinc_file=TRIM(f_poinc), phi_launch=REAL(phi_launch, r8), &
        poinc_npts_out=npts_f, poinc_r_out=r_f, poinc_z_out=z_f, &
        poinc_line_out=line_dummy, poinc_plane_out=plane_dummy)
      T_dummy = 0.0_r8
    END IF
    IF(ASSOCIATED(p_f) .AND. npts_f > 0_i4)p_f(1:npts_f) = 0.0_r8
    IF(ASSOCIATED(T_f) .AND. npts_f > 0_i4)T_f(1:npts_f) = T_dummy(1:npts_f)
    IF(ASSOCIATED(line_f) .AND. npts_f > 0_i4)line_f(1:npts_f) = line_dummy(1:npts_f)
    IF(ASSOCIATED(plane_f) .AND. npts_f > 0_i4)plane_f(1:npts_f) = plane_dummy(1:npts_f)
  END IF
END IF
CALL equil_bs_delete(tr_state)
CALL self%B_fe%delete(); CALL self%T_fe%delete()
IF(ALLOCATED(p_dummy))DEALLOCATE(p_dummy)
IF(ALLOCATED(T_dummy))DEALLOCATE(T_dummy)
IF(ALLOCATED(line_dummy))DEALLOCATE(line_dummy)
IF(ALLOCATED(plane_dummy))DEALLOCATE(plane_dummy)
npts_out = INT(npts_f, c_int)
oft_env%pm = pm_save
END SUBROUTINE stellamaker_trace_poincare
!---------------------------------------------------------------------------------
!> Evaluate exact FE cylindrical fields (B_R, B_phi, B_Z), p, and T on a 2D poloidal
!! (R, Z) grid (or 1D midplane chord at `z_chord` when `nz == 1`) into caller arrays
!!
!! Output 2D arrays have Fortran shape `(nr, nz)`, which maps directly to C-contiguous
!! NumPy shape `(nz, nr)` without transposition.
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_eval_poloidal_grid(sm_ptr, phi_plane, nr, nz, z_chord, &
    R_out, Z_out, inside_out, BR_out, Bphi_out, BZ_out, p_out, T_out, error_str) &
    BIND(C, NAME="stellamaker_eval_poloidal_grid")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
REAL(KIND=c_double), VALUE, INTENT(in) :: phi_plane !< Toroidal plane angle [rad]
INTEGER(KIND=c_int), VALUE, INTENT(in) :: nr !< Number of R grid points (>= 1)
INTEGER(KIND=c_int), VALUE, INTENT(in) :: nz !< Number of Z grid points (1 for 1D chord)
REAL(KIND=c_double), VALUE, INTENT(in) :: z_chord !< Z coordinate [m] used when nz == 1
TYPE(c_ptr), VALUE, INTENT(in) :: R_out !< Output R coordinates `(nr)` [m]
TYPE(c_ptr), VALUE, INTENT(in) :: Z_out !< Output Z coordinates `(nz)` [m]
TYPE(c_ptr), VALUE, INTENT(in) :: inside_out !< Output inside mask `(nr, nz)` Fortran / `(nz, nr)` C (int32)
TYPE(c_ptr), VALUE, INTENT(in) :: BR_out !< Output B_R `(nr, nz)` Fortran / `(nz, nr)` C [T]
TYPE(c_ptr), VALUE, INTENT(in) :: Bphi_out !< Output B_phi `(nr, nz)` Fortran / `(nz, nr)` C [T]
TYPE(c_ptr), VALUE, INTENT(in) :: BZ_out !< Output B_Z `(nr, nz)` Fortran / `(nz, nr)` C [T]
TYPE(c_ptr), VALUE, INTENT(in) :: p_out !< Output p `(nr, nz)` Fortran / `(nz, nr)` C [Pa]
TYPE(c_ptr), VALUE, INTENT(in) :: T_out !< Output marker T `(nr, nz)` Fortran / `(nz, nr)` C
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
INTEGER(i4) :: nr_f, nz_f
REAL(r8), POINTER :: R_f(:), Z_f(:), BR_f(:,:), Bphi_f(:,:), BZ_f(:,:), p_f(:,:), T_f(:,:)
INTEGER(i4), POINTER :: ins_f(:,:)
LOGICAL :: pm_save
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done .OR. (.NOT.self%ic_set))THEN
  CALL copy_string('Setup and initialize magnetic field before stellamaker_eval_poloidal_grid', error_str)
  RETURN
END IF
nr_f = INT(nr, i4)
nz_f = INT(nz, i4)
IF(nr_f < 1_i4 .OR. nz_f < 1_i4)THEN
  CALL copy_string('nr and nz must both be >= 1', error_str)
  RETURN
END IF
IF(.NOT.(C_ASSOCIATED(R_out) .AND. C_ASSOCIATED(Z_out) .AND. C_ASSOCIATED(inside_out) .AND. &
         C_ASSOCIATED(BR_out) .AND. C_ASSOCIATED(Bphi_out) .AND. C_ASSOCIATED(BZ_out) .AND. &
         C_ASSOCIATED(p_out) .AND. C_ASSOCIATED(T_out)))THEN
  CALL copy_string('All output array pointers must be associated in stellamaker_eval_poloidal_grid', error_str)
  RETURN
END IF
pm_save = oft_env%pm
oft_env%pm = LOGICAL(self%settings%pm)
CALL C_F_POINTER(R_out, R_f, [nr_f])
CALL C_F_POINTER(Z_out, Z_f, [nz_f])
CALL C_F_POINTER(inside_out, ins_f, [nr_f, nz_f])
CALL C_F_POINTER(BR_out, BR_f, [nr_f, nz_f])
CALL C_F_POINTER(Bphi_out, Bphi_f, [nr_f, nz_f])
CALL C_F_POINTER(BZ_out, BZ_f, [nr_f, nz_f])
CALL C_F_POINTER(p_out, p_f, [nr_f, nz_f])
CALL C_F_POINTER(T_out, T_f, [nr_f, nz_f])
self%B_fe%u => self%B_vec; CALL self%B_fe%setup(xmhd_ML_hcurl_grad%current_level)
self%p_fe%u => self%p_vec; CALL self%p_fe%setup(xmhd_ML_lagrange%current_level)
self%T_fe%u => self%T_vec; CALL self%T_fe%setup(self%ML_lag_T%current_level)
CALL equil_eval_poloidal_grid(self%ml_mesh, self%B_fe, self%p_fe, self%T_fe, &
  self%state%taxis, REAL(phi_plane, r8), nr_f, nz_f, REAL(z_chord, r8), &
  R_f, Z_f, ins_f, BR_f, Bphi_f, BZ_f, p_f, T_f)
CALL self%B_fe%delete(); CALL self%p_fe%delete(); CALL self%T_fe%delete()
oft_env%pm = pm_save
END SUBROUTINE stellamaker_eval_poloidal_grid
!---------------------------------------------------------------------------------
!> Create an FE field interpolator handle for pointwise 3D evaluation
!!
!! `field_id`:
!! - `1`: Magnetic field B [T] (3 components)
!! - `2`: Current density J = curl(B)/mu0 [A/m^2] (3 components)
!! - `3`: Pressure p [Pa] (scalar in `val(1)`)
!! - `4`: Marker temperature T (scalar in `val(1)`)
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_get_field_interp(sm_ptr, field_id, int_ptr, error_str) &
    BIND(C, NAME="stellamaker_get_field_interp")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: field_id !< Field selector (1=B, 2=J, 3=p, 4=T)
TYPE(c_ptr), INTENT(out) :: int_ptr !< Returned opaque interpolator pointer
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
TYPE(oft_hcurl_grad_rinterp), POINTER :: b_int
TYPE(oft_hcurl_grad_cinterp), POINTER :: j_int
TYPE(oft_lag_rinterp), POINTER :: s_int
int_ptr = C_NULL_PTR
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_get_field_interp', error_str)
  RETURN
END IF
SELECT CASE(INT(field_id, i4))
  CASE(1)
    ALLOCATE(b_int)
    b_int%u => self%B_vec
    CALL b_int%setup(xmhd_ML_hcurl_grad%current_level)
    int_ptr = C_LOC(b_int)
  CASE(2)
    ALLOCATE(j_int)
    j_int%u => self%B_vec
    CALL j_int%setup(xmhd_ML_hcurl_grad%current_level)
    int_ptr = C_LOC(j_int)
  CASE(3)
    ALLOCATE(s_int)
    s_int%u => self%p_vec
    CALL s_int%setup(xmhd_ML_lagrange%current_level)
    int_ptr = C_LOC(s_int)
  CASE(4)
    ALLOCATE(s_int)
    s_int%u => self%T_vec
    CALL s_int%setup(self%ML_lag_T%current_level)
    int_ptr = C_LOC(s_int)
  CASE DEFAULT
    CALL copy_string('Invalid field_id (must be 1=B, 2=J, 3=p, or 4=T)', error_str)
END SELECT
END SUBROUTINE stellamaker_get_field_interp
!---------------------------------------------------------------------------------
!> Evaluate (field_id > 0) or destroy (field_id < 0) a StellaMaker field interpolator
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_apply_field_interp(sm_ptr, int_ptr, field_id, pt, val, cell, error_str) &
    BIND(C, NAME="stellamaker_apply_field_interp")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
TYPE(c_ptr), VALUE, INTENT(in) :: int_ptr !< Interpolator pointer from stellamaker_get_field_interp
INTEGER(KIND=c_int), VALUE, INTENT(in) :: field_id !< Field ID (1..4 evaluate; -1..-4 free interpolator)
REAL(KIND=c_double), INTENT(in) :: pt(3) !< 3D evaluation point in OFT mesh coordinates
REAL(KIND=c_double), INTENT(out) :: val(3) !< Evaluated field value (scalar fields populate val(1))
INTEGER(KIND=c_int), INTENT(inout) :: cell !< Cell guess on input; located cell (>0) or <=0 if outside mesh
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
TYPE(oft_hcurl_grad_rinterp), POINTER :: b_int
TYPE(oft_hcurl_grad_cinterp), POINTER :: j_int
TYPE(oft_lag_rinterp), POINTER :: s_int
INTEGER(i4) :: fid, cell_f
REAL(r8) :: pt_f(3), f(4), fmin, fmax, gop(3, 4), vol, v3(3), v1(1)
val = 0.0_c_double
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.C_ASSOCIATED(int_ptr))THEN
  CALL copy_string('Field interpolator pointer not associated', error_str)
  cell = -1_c_int
  RETURN
END IF
fid = INT(field_id, i4)
IF(fid < 0_i4)THEN
  SELECT CASE(-fid)
    CASE(1)
      CALL C_F_POINTER(int_ptr, b_int)
      CALL b_int%delete()
      DEALLOCATE(b_int)
    CASE(2)
      CALL C_F_POINTER(int_ptr, j_int)
      CALL j_int%delete()
      DEALLOCATE(j_int)
    CASE(3, 4)
      CALL C_F_POINTER(int_ptr, s_int)
      CALL s_int%delete()
      DEALLOCATE(s_int)
    CASE DEFAULT
      CALL copy_string('Invalid negative field_id for interpolator destroy', error_str)
  END SELECT
  RETURN
END IF
pt_f = REAL(pt, r8)
cell_f = MAX(INT(cell, i4), 0_i4)
CALL mesh_findcell(self%ml_mesh%mesh, cell_f, pt_f, f)
fmin = MINVAL(f); fmax = MAXVAL(f)
IF(cell_f == 0_i4 .OR. fmin < -1.0d-2 .OR. fmax > 1.0_r8 + 1.0d-2)THEN
  cell_f = 0_i4
  CALL mesh_findcell2(self%ml_mesh%mesh, cell_f, pt_f, 24_i4, f)
  fmin = MINVAL(f); fmax = MAXVAL(f)
END IF
IF(cell_f <= 0_i4 .OR. fmin < -1.0d-2 .OR. fmax > 1.0_r8 + 1.0d-2)THEN
  cell = -ABS(INT(cell_f, c_int))
  RETURN
END IF
CALL self%ml_mesh%mesh%jacobian(cell_f, f, gop, vol)
SELECT CASE(fid)
  CASE(1)
    CALL C_F_POINTER(int_ptr, b_int)
    CALL b_int%interp(cell_f, f, gop, v3)
    val = REAL(v3, c_double)
  CASE(2)
    CALL C_F_POINTER(int_ptr, j_int)
    CALL j_int%interp(cell_f, f, gop, v3)
    val = REAL(v3 / mu0, c_double)
  CASE(3, 4)
    CALL C_F_POINTER(int_ptr, s_int)
    CALL s_int%interp(cell_f, f, gop, v1)
    val(1) = REAL(v1(1), c_double)
  CASE DEFAULT
    CALL copy_string('Invalid field_id (must be 1=B, 2=J, 3=p, or 4=T)', error_str)
    cell = -(INT(self%ml_mesh%mesh%np, c_int) + 1_c_int)
    RETURN
END SELECT
cell = INT(cell_f, c_int)
END SUBROUTINE stellamaker_apply_field_interp
!---------------------------------------------------------------------------------
!> Initialize XDMF plotting output for StellaMaker fields
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_setup_io(sm_ptr, basepath, legacy_hdf5, error_str) BIND(C, NAME="stellamaker_setup_io")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
CHARACTER(KIND=c_char), INTENT(in) :: basepath(OFT_PATH_SLEN) !< Output directory prefix (empty for CWD)
LOGICAL(KIND=c_bool), VALUE, INTENT(in) :: legacy_hdf5 !< Use legacy HDF5 format?
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
CHARACTER(LEN=OFT_PATH_SLEN) :: pathprefix
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%setup_done)THEN
  CALL copy_string('Call stellamaker_setup before stellamaker_setup_io', error_str)
  RETURN
END IF
CALL copy_string_rev(basepath, pathprefix)
IF(LEN_TRIM(pathprefix) > 0)THEN
  CALL self%xdmf_plot%setup('stellamaker', TRIM(pathprefix), .NOT.LOGICAL(legacy_hdf5))
ELSE
  CALL self%xdmf_plot%setup('stellamaker', persistent_space_tracking=(.NOT.LOGICAL(legacy_hdf5)))
END IF
CALL self%ml_mesh%mesh%setup_io(self%xdmf_plot, self%order)
self%io_ready = .TRUE.
END SUBROUTINE stellamaker_setup_io
!---------------------------------------------------------------------------------
!> Save B, J, V, p, T, and lam_bs fields to the configured XDMF plot file
!---------------------------------------------------------------------------------
SUBROUTINE stellamaker_save_xdmf(sm_ptr, error_str) BIND(C, NAME="stellamaker_save_xdmf")
TYPE(c_ptr), VALUE, INTENT(in) :: sm_ptr !< Pointer to StellaMaker object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string
TYPE(stellamaker_obj), POINTER :: self
CLASS(oft_scalar_fem), POINTER :: lag_rep
CLASS(oft_matrix), POINTER :: vmop
CLASS(oft_solver), POINTER :: lminv
CLASS(oft_vector), POINTER :: ap, bp, T_mhd_vec
REAL(r8), TARGET, ALLOCATABLE :: bvout(:,:)
REAL(r8), POINTER :: vals(:)
TYPE(oft_hcurl_grad_rinterp) :: bi
TYPE(oft_hcurl_grad_cinterp) :: ji
TYPE(oft_lag_rinterp) :: ti
IF(.NOT.stellamaker_ccast(sm_ptr, self, error_str))RETURN
IF(.NOT.self%io_ready)THEN
  CALL copy_string('Call stellamaker_setup_io before stellamaker_save_xdmf', error_str)
  RETURN
END IF
IF(.NOT.oft_3D_lagrange_cast(lag_rep, xmhd_ML_lagrange%current_level))THEN
  CALL copy_string('Invalid scalar Lagrange FE representation', error_str)
  RETURN
END IF
NULLIFY(vmop, lminv, ap, bp, T_mhd_vec, vals)
ALLOCATE(bvout(3, lag_rep%ne))
!--- Scalars: p [Pa], T, lam_bs [A/(T*m^2)]
CALL self%p_vec%get_local(vals)
CALL self%ml_mesh%mesh%save_vertex_scalar(vals, self%xdmf_plot, 'p')
IF(self%use_decoupled_T)THEN
  CALL xmhd_ML_lagrange%vec_create(T_mhd_vec)
  ti%u => self%T_vec
  CALL ti%setup(self%ML_lag_T%current_level)
  CALL equil_l2_project(xmhd_ML_lagrange%current_level, ti, T_mhd_vec)
  CALL ti%delete()
  CALL T_mhd_vec%get_local(vals)
  CALL self%ml_mesh%mesh%save_vertex_scalar(vals, self%xdmf_plot, 'T')
  CALL T_mhd_vec%delete(); DEALLOCATE(T_mhd_vec)
ELSE
  CALL self%T_vec%get_local(vals)
  CALL self%ml_mesh%mesh%save_vertex_scalar(vals, self%xdmf_plot, 'T')
END IF
CALL self%lam_mu_vec%get_local(vals)
vals = vals / mu0
CALL self%ml_mesh%mesh%save_vertex_scalar(vals, self%xdmf_plot, 'lam_bs')
DEALLOCATE(vals)
!--- Velocity V [m/s]
vals => bvout(1,:); CALL self%V_vec%get_local(vals, 1)
vals => bvout(2,:); CALL self%V_vec%get_local(vals, 2)
vals => bvout(3,:); CALL self%V_vec%get_local(vals, 3)
CALL lagrange_vector_unpack(lag_rep, bvout)
CALL self%ml_mesh%mesh%save_vertex_vector(bvout, self%xdmf_plot, 'V')
!--- Project B [T] and J [A/m^2] onto vector Lagrange
CALL oft_lag_vgetmop(xmhd_ML_vlagrange%current_level, vmop, 'none')
CALL create_cg_solver(lminv)
lminv%A => vmop
lminv%its = -3_i4
lminv%pm = .FALSE.
CALL create_diag_pre(lminv%pre)
CALL xmhd_ML_vlagrange%vec_create(ap)
CALL xmhd_ML_vlagrange%vec_create(bp)
bi%u => self%B_vec; CALL bi%setup(xmhd_ML_hcurl_grad%current_level)
CALL oft_lag_vproject(lag_rep, bi, bp)
CALL ap%set(0.0_r8)
CALL lminv%apply(ap, bp)
vals => bvout(1,:); CALL ap%get_local(vals, 1)
vals => bvout(2,:); CALL ap%get_local(vals, 2)
vals => bvout(3,:); CALL ap%get_local(vals, 3)
CALL lagrange_vector_unpack(lag_rep, bvout)
CALL self%ml_mesh%mesh%save_vertex_vector(bvout, self%xdmf_plot, 'B')
CALL bi%delete()
ji%u => self%B_vec; CALL ji%setup(xmhd_ML_hcurl_grad%current_level)
CALL oft_lag_vproject(lag_rep, ji, bp)
CALL ap%set(0.0_r8)
CALL lminv%apply(ap, bp)
vals => bvout(1,:); CALL ap%get_local(vals, 1)
vals => bvout(2,:); CALL ap%get_local(vals, 2)
vals => bvout(3,:); CALL ap%get_local(vals, 3)
CALL lagrange_vector_unpack(lag_rep, bvout)
bvout = bvout / mu0
CALL self%ml_mesh%mesh%save_vertex_vector(bvout, self%xdmf_plot, 'J')
CALL ji%delete()
CALL lminv%delete(.TRUE.); DEALLOCATE(lminv)
CALL vmop%delete(); DEALLOCATE(vmop)
CALL ap%delete(); DEALLOCATE(ap)
CALL bp%delete(); DEALLOCATE(bp)
DEALLOCATE(bvout)
END SUBROUTINE stellamaker_save_xdmf
END MODULE stellamaker_f
