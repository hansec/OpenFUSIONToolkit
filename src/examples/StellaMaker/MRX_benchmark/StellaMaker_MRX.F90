!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!!StellaMaker Example: 3D Stellarator Equilibria and MRX Benchmarks    {#doc_stellamaker_mrx_ex1}
!!=========================
!!
!![TOC]
!!
!! This example demonstrates how to compute three-dimensional magnetohydrodynamic
!! (MHD) equilibria in stellarator geometries using **StellaMaker**
!! (\ref doc_stellamaker_main), built on the 5-field \f$ (\mathbf{B}, \mathbf{V}) \f$
!! visco-resistive Stokes-MHD relaxation module (\ref xmhd_equil) and finite-element
!! flux-surface diagnostics (\ref xmhd_equil_diag).
!!
!! Two canonical benchmark configurations on single-field-period curved quadratic
!! (\f$ Q_2 \f$) hexahedral meshes are included:
!! 1. **W7-X EIM (\f$ \beta = 1.0\% \f$, \f$ J_{\mathrm{bs}} = 0 \f$):** An
!!    island-free fixed-boundary stellarator with strictly nested flux surfaces
!!    (\f$ |\iota| \in [0.85, 0.96] \f$), ideal for verification against VMEC++
!!    and MRX (`oft.in`). Because all traced lines are nested (\f$ s_{\mathrm{stoch}} = 1 \f$),
!!    the default fixed-anisotropy SPD pressure closure (`profile_mode='kperp_matched'`)
!!    reduces automatically to smooth nested-surface transport.
!! 2. **NCSX li383 (\f$ \beta \approx 4.2\% \f$, \f$ I_{\mathrm{tor}} = -174.5\text{ kA} \f$):**
!!    An island-bearing equilibrium with spontaneous \f$ m/n = 2/1 \f$ (\f$ \iota = 1/2 \f$)
!!    and \f$ 5/3 \f$ (\f$ \iota = 3/5 \f$) island chains, demonstrating fixed-anisotropy
!!    SPD 3D anisotropic-conduction pressure flattening with volumetric LCFS pinning
!!    and traced interior island masking (`profile_mode='kperp_matched'` in `oft_li383.in`;
!!    `profile_mode='direct_transport'`, `'standard'`/`'marker_lcfs'`, and
!!    `'transport_target'` are also supported).
!!
!! Key numerical features exercised by this driver include:
!! - Decoupled higher-order scalar Lagrange space (`marker_order`, e.g., \f$ p_T = p + 1 \f$)
!!   for the anisotropic-conduction pseudo-temperature (marker \f$ T \f$) and SPD pressure solve,
!!   lowering numerical cross-field diffusion by more than an order of magnitude without
!!   enlarging the 5-field MHD Jacobian.
!! - Initialization from either a curl-free vacuum harmonic field
!!   (\ref taylor::taylor_vacuum "taylor_vacuum") or a divergence-free \f$ L^2 \f$-projected
!!   3D VMEC magnetic field (`vmec_init_file`).
!! - Stage-1 Block-Schur (`oft_in.xml`, recommended for \f$ p = 1, 2 \f$, free-boundary, or
!!   low-RAM solves) and Stage-2 Monolithic coupled \f$ (\mathbf{B}, \mathbf{V}) \f$ PTC
!!   (`oft_mono.xml`, single-precision STRUMPACK LU inside `FP64` GMRES with adaptive LU
!!   reuse and even-order hexahedral subgrid Hartmann stabilization `xmhd_v_subgrid`).
!! - Multi-stage workflow orchestration via the bundled `run_stellamaker.py` wrapper script.
!!
!!\section doc_stellamaker_mrx_ex1_code Code Walk Through
!!
!!\subsection doc_stellamaker_mrx_ex1_inc Module Includes and Runtime Options
!! We import the OFT base runtime, multigrid mesh builder, compatible finite
!! element spaces (\f$ H(\mathrm{curl}) \oplus \nabla H^1 \f$ for \f$ \mathbf{B} \f$,
!! vector Lagrange for \f$ \mathbf{V} \f$, and scalar Lagrange for pressure \f$ p \f$,
!! marker temperature \f$ T \f$, and parallel current drive \f$ \lambda \f$), and
!! the StellaMaker equilibrium relaxation and diagnostic modules.
! START SOURCE
PROGRAM StellaMaker_MRX
!---Runtime and I/O
USE oft_base
USE oft_io, ONLY: oft_file_exist
!---Grid
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
!---Linear algebra
USE oft_la_base, ONLY: oft_vector, oft_matrix
!---Finite element spaces
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, oft_hcurl_grad_rinterp, &
  oft_hcurl_grad_cinterp, hcurl_grad_getmop
!---Physics
USE taylor, ONLY: taylor_vacuum, oft_taylor_ifield
USE xmhd_equil, ONLY: xmhd_sub_fields, xmhd_ML_lagrange, xmhd_ML_vlagrange, &
  xmhd_ML_H1, xmhd_ML_H1grad, xmhd_ML_hcurl, xmhd_ML_hcurl_grad, &
  xmhd_taxis, xmhd_minlev, den_scale, xmhd_equil_setup, xmhd_equil_relax, &
  xmhd_equil_cleanup
USE xmhd_equil_diag, ONLY: equil_profile_spec, equil_bs_state, equil_bs_init, &
  equil_bs_delete, equil_solve_marker_T, equil_calibrate_transport_p, &
  equil_solve_transport_p, equil_project_profiles, equil_l2_project, &
  equil_solve_kperp_matched_p, equil_volume_binning, equil_trace_surfaces, &
  equil_eval_diagnostics, equil_write_profile_table, equil_dump_poloidal_grid, &
  equil_load_ext_lam, equil_load_ext_p, equil_compute_bootstrap
USE xmhd_freeb, ONLY: freeb_init_vmec3d
IMPLICIT NONE
!---Runtime options (namelist stellamaker_options)
INTEGER(i4) :: order = 2
INTEGER(i4) :: marker_order = 0
INTEGER(i4) :: minlev = -1
INTEGER(i4) :: nfp = 5
INTEGER(i4) :: ns = 100
INTEGER(i4) :: ntr = 60
INTEGER(i4) :: nfp_trace = 200
INTEGER(i4) :: prof_type = 2
INTEGER(i4) :: n_outer = 6
INTEGER(i4) :: nsteps_first = 4
INTEGER(i4) :: nsteps_inner = 4
INTEGER(i4) :: divclean_freq = 2
REAL(r8) :: flux = 2.10706_r8
REAL(r8) :: vac_R0 = 5.9685_r8
REAL(r8) :: vac_Z0 = 0.0_r8
REAL(r8) :: trace_phi_frac = 0.0_r8
REAL(r8) :: n0 = 1.0e20_r8
REAL(r8) :: n_edge = 1.0e19_r8
REAL(r8) :: T0 = 1948.9_r8
REAL(r8) :: T_edge = 100.0_r8
REAL(r8) :: target_Itor = 0.0_r8
REAL(r8) :: perp_ratio = 1.0e-5_r8
REAL(r8) :: marker_core_cut = 0.0_r8
REAL(r8) :: dt_relax = 2.0e-3_r8
REAL(r8) :: dt_max = 6.0e-3_r8
REAL(r8) :: ser_factor = 1.3_r8
REAL(r8) :: dB_tol = 1.0e-5_r8
INTEGER(i4) :: kperp_n_passes = 5
REAL(r8) :: kperp_min_fac = 0.02_r8
REAL(r8) :: kperp_max_fac = 100.0_r8
REAL(r8) :: kperp_mask_max = 5.0e-5_r8
REAL(r8) :: kperp_omega = 0.5_r8
LOGICAL :: kperp_hold_p0 = .FALSE.
LOGICAL :: kperp_fixed_aniso = .TRUE.
LOGICAL :: kperp_uniform_q = .TRUE.
LOGICAL :: kperp_lcfs_clamp = .TRUE.
LOGICAL :: kperp_mask_islands = .TRUE.
LOGICAL :: kperp_mask_sol = .FALSE.
LOGICAL :: kperp_direct_transport = .FALSE.
LOGICAL :: adaptive_nl_tol = .TRUE.
LOGICAL :: fix_Ip_target = .FALSE.
LOGICAL :: use_psi_profile = .TRUE.
LOGICAL :: ext_prof_on_psi = .TRUE.
LOGICAL :: write_poinc = .TRUE.
LOGICAL :: write_poinc_p = .TRUE.
CHARACTER(LEN=32) :: profile_mode = 'kperp_matched'
CHARACTER(LEN=256) :: kperp_prof_file = ''
CHARACTER(LEN=256) :: q_prof_file = ''
CHARACTER(LEN=256) :: vmec_init_file = ''
CHARACTER(LEN=256) :: ext_p_file = ''
CHARACTER(LEN=256) :: ext_lam_file = ''
CHARACTER(LEN=256) :: restart_file = ''
CHARACTER(LEN=256) :: save_file = ''
CHARACTER(LEN=256) :: compare_b_file = ''
CHARACTER(LEN=256) :: out_prefix = 'stellamaker_out'
NAMELIST/stellamaker_options/order,marker_order,minlev,nfp,ns,ntr,nfp_trace,prof_type, &
  n_outer,nsteps_first,nsteps_inner,divclean_freq,flux,vac_R0,vac_Z0, &
  trace_phi_frac,n0,n_edge,T0,T_edge,target_Itor,perp_ratio,marker_core_cut, &
  dt_relax,dt_max,ser_factor,dB_tol,kperp_n_passes,kperp_min_fac,kperp_max_fac, &
  kperp_mask_max,kperp_omega,kperp_hold_p0,kperp_fixed_aniso,kperp_uniform_q,kperp_lcfs_clamp,kperp_mask_islands, &
  kperp_mask_sol,kperp_direct_transport,kperp_prof_file,q_prof_file,adaptive_nl_tol, &
  fix_Ip_target,use_psi_profile,ext_prof_on_psi,write_poinc,write_poinc_p, &
  profile_mode,vmec_init_file,ext_p_file,ext_lam_file,restart_file,save_file, &
  compare_b_file,out_prefix
!---Local objects
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), POINTER :: ML_lag_T
TYPE(oft_taylor_ifield) :: vac_field
TYPE(xmhd_sub_fields) :: ic_fields
TYPE(equil_profile_spec) :: spec
TYPE(equil_bs_state) :: state
TYPE(oft_hcurl_grad_rinterp) :: B_fe
TYPE(oft_hcurl_grad_cinterp) :: J_fe
TYPE(oft_lag_rinterp) :: T_fe, p_fe, p_T_fe
TYPE(oft_timer) :: tot_timer, stage_timer
CLASS(oft_vector), POINTER :: B_vec, V_vec, T_vec, p_vec, p_T_vec, lam_mu_vec
INTEGER(i4) :: ierr, io_unit, k, nsteps_k, tr_its, lits_k, nlits_k, lits_tot, nlits_tot
INTEGER(i4) :: lits_prev, nlits_prev, t_order, t_qord
REAL(r8) :: hcpc(3,1), hcpv(3,1), phi_launch_rad
REAL(r8) :: T_max, rel_res, tr_T_scale, tr_q_coef(4), tr_fit_err, tr_p_res
REAL(r8) :: dt_cur, dB_rel, ekin_eth, t_wall, lam_avg_ext, lam_scale_it, nl_tol_stage
REAL(r8) :: kperp_persist(0:300), w_nested_persist(0:300), s_stoch_persist
REAL(r8) :: t_setup_tot, t_mhd_tot, t_marker_tot, t_topo_tr_tot, t_p_solve_tot, t_boot_bin_tot
REAL(r8) :: t_post_poinc_tot, t_post_chord_tot, t_post_eval_io_tot, t_prod_tot, t_nonprod_tot
REAL(r8), ALLOCATABLE :: lam_ext_orig(:)
LOGICAL :: loaded_rst, use_transport_target, use_kperp_matched, use_decoupled_T, use_kperp_hybrid
LOGICAL :: do_clean, do_force_pre
LOGICAL :: user_mask_isl_t, user_mask_isl_f, user_lcfs_t, user_lcfs_f
! STOP SOURCE
!!
!!\subsection doc_stellamaker_mrx_ex1_setup Mesh, Finite Elements, and Initial Field
!! After reading the runtime namelist and constructing the periodic curved-\f$ Q_2 \f$
!! hexahedral mesh, we build the compatible finite element spaces (plus an optional
!! decoupled higher-order scalar Lagrange space when `marker_order > order`) and
!! initialize \f$ \mathbf{B}_0 \f$ from either a restart checkpoint (`restart_file`),
!! a divergence-free \f$ L^2 \f$-projected 3D VMEC equilibrium (`vmec_init_file`),
!! or the curl-free vacuum harmonic mode with prescribed toroidal flux (`flux`).
! START SOURCE
CALL oft_init
CALL tot_timer%tick()
CALL stage_timer%tick()
t_setup_tot = 0.0_r8; t_mhd_tot = 0.0_r8; t_marker_tot = 0.0_r8
t_topo_tr_tot = 0.0_r8; t_p_solve_tot = 0.0_r8; t_boot_bin_tot = 0.0_r8
t_post_poinc_tot = 0.0_r8; t_post_chord_tot = 0.0_r8; t_post_eval_io_tot = 0.0_r8
OPEN(NEWUNIT=io_unit, FILE=oft_env%ifile)
kperp_mask_islands = .FALSE.
kperp_lcfs_clamp = .FALSE.
READ(io_unit, stellamaker_options, IOSTAT=ierr)
user_mask_isl_t = kperp_mask_islands
user_lcfs_t = kperp_lcfs_clamp
REWIND(io_unit)
kperp_mask_islands = .TRUE.
kperp_lcfs_clamp = .TRUE.
READ(io_unit, stellamaker_options, IOSTAT=ierr)
CLOSE(io_unit)
user_mask_isl_f = (.NOT. kperp_mask_islands)
user_lcfs_f = (.NOT. kperp_lcfs_clamp)
IF(LEN_TRIM(kperp_prof_file) > 0)kperp_direct_transport = .TRUE.
IF(TRIM(profile_mode) == 'direct_transport')THEN
  kperp_direct_transport = .TRUE.
  profile_mode = 'kperp_matched'
END IF
IF(TRIM(profile_mode) == 'standard' .OR. TRIM(profile_mode) == 'tracer_lcfs')profile_mode = 'marker_lcfs'
IF(.NOT. user_mask_isl_t .AND. .NOT. user_mask_isl_f)THEN
  kperp_mask_islands = (.NOT. kperp_direct_transport)
ELSE
  kperp_mask_islands = user_mask_isl_t
END IF
IF(.NOT. user_lcfs_t .AND. .NOT. user_lcfs_f)THEN
  kperp_lcfs_clamp = (.NOT. kperp_mask_sol)
ELSE
  kperp_lcfs_clamp = user_lcfs_t
END IF
!---Construct single-field-period curved-Q2 hexahedral mesh
CALL multigrid_construct(mg_mesh)
!---Build compatible finite element spaces
ALLOCATE(xmhd_ML_lagrange, xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh, order, xmhd_ML_lagrange, ML_vlag_obj=xmhd_ML_vlagrange, minlev=minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
ALLOCATE(xmhd_ML_H1)
CALL oft_h1_setup(mg_mesh, order+1, xmhd_ML_H1, minlev=minlev)
CALL h1_setup_interp(xmhd_ML_H1)
ALLOCATE(xmhd_ML_hcurl)
CALL oft_hcurl_setup(mg_mesh, order, xmhd_ML_hcurl, minlev=minlev)
CALL hcurl_setup_interp(xmhd_ML_hcurl)
ALLOCATE(xmhd_ML_hcurl_grad, xmhd_ML_H1grad)
CALL oft_hcurl_grad_setup(xmhd_ML_hcurl, xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, minlev=minlev)
CALL hcurl_grad_setup_interp(xmhd_ML_hcurl_grad, xmhd_ML_H1)
!---Optional decoupled scalar Lagrange space for high-order marker T and p (e.g., p_T=4 with p=3)
t_order = order
IF(marker_order > 0)t_order = marker_order
use_decoupled_T = (t_order /= order)
t_qord = 2 * MAX(order, t_order) + 2
IF(use_decoupled_T)THEN
  ALLOCATE(ML_lag_T)
  CALL oft_lag_setup(mg_mesh, t_order, ML_lag_T, minlev=-1)
  CALL lag_setup_interp(ML_lag_T)
  IF(oft_env%head_proc)WRITE(*,'(A,I1,A,I1,A,I8,A,I2)') &
    'Decoupled scalar marker space active: order_MHD=', order, '  marker_order=', t_order, &
    '  nDOFs_T=', ML_lag_T%current_level%global%ne, '  qord=', t_qord
ELSE
  ML_lag_T => xmhd_ML_lagrange
END IF
!---Allocate field vectors
NULLIFY(B_vec, V_vec, T_vec, p_vec, p_T_vec, lam_mu_vec)
CALL xmhd_ML_hcurl_grad%vec_create(B_vec)
CALL xmhd_ML_vlagrange%vec_create(V_vec)
CALL ML_lag_T%vec_create(T_vec)
CALL xmhd_ML_lagrange%vec_create(p_vec)
IF(use_decoupled_T)THEN
  CALL ML_lag_T%vec_create(p_T_vec)
ELSE
  p_T_vec => p_vec
END IF
CALL xmhd_ML_lagrange%vec_create(lam_mu_vec)
!---Configure profile and flux-surface diagnostic state
spec%prof_type = prof_type
spec%n0 = n0; spec%n_edge = n_edge
spec%T0 = T0; spec%T_edge = T_edge
spec%use_psi_profile = use_psi_profile
spec%use_ext_p = (LEN_TRIM(ext_p_file) > 0)
spec%ext_prof_on_psi = ext_prof_on_psi
CALL equil_bs_init(state, ns=ns, ntr=ntr, nfp=nfp, taxis=1, helicity_N=0)
phi_launch_rad = trace_phi_frac * (2.0_r8 * pi / REAL(nfp, r8))
!---Load optional external pressure and parallel current profiles
ALLOCATE(lam_ext_orig(0:ns))
lam_ext_orig = 0.0_r8; lam_avg_ext = 0.0_r8
IF(LEN_TRIM(ext_lam_file) > 0)THEN
  CALL equil_load_ext_lam(TRIM(ext_lam_file), state)
  lam_ext_orig = state%lam_bs
  lam_avg_ext = (0.5_r8 * (lam_ext_orig(0) + lam_ext_orig(ns)) + SUM(lam_ext_orig(1:ns-1))) / REAL(ns, r8)
END IF
IF(LEN_TRIM(ext_p_file) > 0)CALL equil_load_ext_p(TRIM(ext_p_file), state)
!---Initialize B from restart file, 3D VMEC grid, or curl-free vacuum field
loaded_rst = .FALSE.
IF(LEN_TRIM(restart_file) > 0)THEN
  IF(.NOT.oft_file_exist(TRIM(restart_file))) &
    CALL oft_abort('Requested restart_file does not exist', 'StellaMaker_MRX', __FILE__)
  CALL xmhd_ML_hcurl_grad%current_level%vec_load(B_vec, TRIM(restart_file), 'B')
  loaded_rst = .TRUE.
ELSE IF(LEN_TRIM(vmec_init_file) > 0)THEN
  CALL freeb_init_vmec3d(mg_mesh, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
    B_vec, TRIM(vmec_init_file), taxis=1)
ELSE
  hcpc(:,1) = (/ vac_Z0, vac_R0, 0.0_r8 /)
  hcpv(:,1) = (/ 0.0_r8, 0.0_r8, 0.5_r8 / MAX(vac_R0, 1.0_r8) /)
  CALL vac_field%setup(1, hcpc, hcpv, ML_hcurl=xmhd_ML_hcurl, ML_h1=xmhd_ML_H1, &
    ML_hcurl_grad=xmhd_ML_hcurl_grad, ML_h1grad=xmhd_ML_H1grad, ML_lagrange=xmhd_ML_lagrange)
  CALL taylor_vacuum(vac_field)
  CALL B_vec%add(0.0_r8, flux, vac_field%hvac(1)%f)
  CALL vac_field%delete()
END IF
! STOP SOURCE
!!
!!\subsection doc_stellamaker_mrx_ex1_relax Outer Fixed-Point Equilibrium Loop
!! On each outer iteration we:
!! 1. Solve the anisotropic parallel-conduction marker PDE on \f$ H_h^{(p_T)} \f$
!!    \f$ -\nabla\cdot(\hat{\mathbf{b}}\hat{\mathbf{b}} + \epsilon\,\mathbf{I})\nabla T = S \f$
!!    to tag flux surfaces (with optional core-localized source `marker_core_cut`).
!! 2. Update the pressure field \f$ p(\mathbf{x}) \f$ using fixed-anisotropy
!!    scalar-scaled SPD 3D anisotropic conduction with volumetric LCFS pinning
!!    and traced interior island masking (`profile_mode='kperp_matched'`, default,
!!    projected onto \f$ H_h^{(p)} \f$ via Galerkin \f$ L^2 \f$ projection when
!!    \f$ p_T > p \f$), direct prescribed-diffusivity transport
!!    (`profile_mode='direct_transport'`), quantile volume binning
!!    (`profile_mode='standard'`/`'marker_lcfs'`), or fixed-source PDE transport
!!    (`profile_mode='transport_target'`). Topology tracing runs at startup and
!!    every second outer step, then freezes (`freeze_topo`) over the final two
!!    iterations for monotone terminal convergence.
!! 3. Advance the 5-field visco-resistive MHD equations (\ref xmhd_equil::xmhd_equil_relax
!!    "xmhd_equil_relax") with implicit Backward Euler pseudo-transient continuation,
!!    adaptive inner Newton tolerances (`adaptive_nl_tol`), and adaptive LU reuse.
! START SOURCE
!---Initialize 5-field (B, V) relaxation solver
IF(n_outer > 0)THEN
  CALL xmhd_ML_hcurl_grad%vec_create(ic_fields%B)
  CALL ic_fields%B%add(0.0_r8, 1.0_r8, B_vec)
  CALL xmhd_ML_vlagrange%vec_create(ic_fields%V)
  CALL xmhd_ML_lagrange%vec_create(ic_fields%Ne)
  CALL ic_fields%Ne%set(n0)
  CALL xmhd_ML_lagrange%vec_create(ic_fields%Ti)
  CALL ic_fields%Ti%set(1.0_r8)
  den_scale = n0
  xmhd_taxis = 1
  xmhd_minlev = minlev
  CALL xmhd_equil_setup(ic_fields)
  CALL ic_fields%B%delete(); DEALLOCATE(ic_fields%B)
  CALL ic_fields%V%delete(); DEALLOCATE(ic_fields%V)
  CALL ic_fields%Ne%delete(); DEALLOCATE(ic_fields%Ne)
  CALL ic_fields%Ti%delete(); DEALLOCATE(ic_fields%Ti)
END IF
t_setup_tot = stage_timer%tock()
!---Initial marker T solve and optional smooth transport-source calibration
B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
CALL stage_timer%tick()
CALL equil_solve_marker_T(ML_lag_T, B_fe, T_vec, perp_ratio, T_max, rel_res, &
  use_mg=.FALSE., cg_its_out=tr_its, core_cut=marker_core_cut)
t_marker_tot = t_marker_tot + stage_timer%tock()
T_fe%u => T_vec; CALL T_fe%setup(ML_lag_T%current_level)
use_transport_target = (TRIM(profile_mode) == 'transport_target')
use_kperp_matched = (TRIM(profile_mode) == 'kperp_matched')
use_kperp_hybrid = kperp_mask_sol .OR. kperp_lcfs_clamp .OR. kperp_mask_islands .OR. kperp_uniform_q
kperp_persist = -1.0_r8
w_nested_persist = -1.0_r8
s_stoch_persist = -1.0_r8
tr_T_scale = T_max; tr_q_coef = 0.0_r8
IF(use_transport_target)THEN
  CALL stage_timer%tick()
  CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, t_qord)
  t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
  CALL stage_timer%tick()
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
    spec, p_vec=p_vec, state=state, T_lag_rep=ML_lag_T%current_level)
  CALL equil_calibrate_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
    tr_T_scale, tr_q_coef, tr_fit_err)
  t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  IF(oft_env%head_proc)WRITE(*,'(A,ES10.2,A,4ES11.3)') &
    'Calibrated transport_target fit_err=', tr_fit_err, '  q_coef=', tr_q_coef
END IF
!---Outer Picard / PTC relaxation loop
dt_cur = dt_relax
lits_tot = 0; nlits_tot = 0; lits_prev = 0; nlits_prev = 0
dB_rel = 1.0_r8; ekin_eth = 0.0_r8
DO k = 1, n_outer
  IF(k > 1)THEN
    CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
    CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
    CALL stage_timer%tick()
    CALL equil_solve_marker_T(ML_lag_T, B_fe, T_vec, perp_ratio, T_max, rel_res, &
      use_mg=.FALSE., cg_its_out=tr_its, core_cut=marker_core_cut)
    t_marker_tot = t_marker_tot + stage_timer%tock()
    CALL T_fe%setup(ML_lag_T%current_level)
  END IF
  CALL stage_timer%tick()
  CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, t_qord)
  t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
  !---Optional constant-Itor rescaling for finite-current stellarators (e.g., NCSX li383)
  IF(LEN_TRIM(ext_lam_file) > 0)THEN
    lam_scale_it = 1.0_r8
    IF(fix_Ip_target .AND. ABS(target_Itor) > 1.0_r8 .AND. ABS(lam_avg_ext * state%Phi_lcfs) > 1.0_r8)THEN
      lam_scale_it = target_Itor / (lam_avg_ext * state%Phi_lcfs)
    END IF
    state%lam_bs = lam_scale_it * lam_ext_orig
  END IF
  !---Update p(x) and lam(x)
  IF(use_transport_target)THEN
    CALL stage_timer%tick()
    CALL equil_solve_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
      tr_T_scale, tr_q_coef, tr_p_res)
    IF(LEN_TRIM(ext_lam_file) > 0)THEN
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, tr_T_scale, 0.0_r8, &
        spec, state=state, lam_mu_vec=lam_mu_vec, T_lag_rep=ML_lag_T%current_level)
    ELSE
      CALL lam_mu_vec%set(0.0_r8)
    END IF
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  ELSE IF(use_kperp_matched)THEN
    IF(use_kperp_hybrid .AND. (k == 1 .OR. (MOD(k, 2_i4) == 0_i4 .AND. k <= n_outer - 2_i4)))THEN
      CALL stage_timer%tick()
      CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, &
        nfp_trace=MERGE(MIN(nfp_trace, 360_i4), &
          MERGE(MIN(nfp_trace, 240_i4), MIN(nfp_trace, 360_i4), k <= n_outer - 3_i4), &
          (s_stoch_persist > 0.0_r8 .AND. s_stoch_persist < 0.90_r8)), &
        phi_launch=phi_launch_rad)
      t_topo_tr_tot = t_topo_tr_tot + stage_timer%tock()
    END IF
    CALL stage_timer%tick()
    CALL equil_solve_kperp_matched_p(ML_lag_T, B_fe, T_vec, T_max, 0.0_r8, &
      spec, state, p_T_vec, perp_ratio, core_cut=marker_core_cut, quad_order=t_qord, &
      hold_p0=kperp_hold_p0, n_passes=MERGE(kperp_n_passes, MERGE(2_i4, 1_i4, k == 2_i4), k == 1_i4), &
      k_min_fac=kperp_min_fac, k_max_fac=kperp_max_fac, &
      mask_sol=kperp_mask_sol, lcfs_clamp=kperp_lcfs_clamp, mask_islands=kperp_mask_islands, &
      k_mask_max=kperp_mask_max, kperp_persist=kperp_persist, kperp_omega=kperp_omega, &
      uniform_q=kperp_uniform_q, direct_transport=kperp_direct_transport, &
      kperp_prof_file=kperp_prof_file, q_prof_file=q_prof_file, &
      s_stoch_persist=s_stoch_persist, freeze_topo=(k > n_outer - 2_i4), fixed_aniso=kperp_fixed_aniso, &
      w_nested_persist=w_nested_persist)
    IF(use_decoupled_T)THEN
      p_T_fe%u => p_T_vec; CALL p_T_fe%setup(ML_lag_T%current_level)
      CALL equil_l2_project(xmhd_ML_lagrange%current_level, p_T_fe, p_vec)
      CALL p_T_fe%delete()
    END IF
    IF(LEN_TRIM(ext_lam_file) > 0)THEN
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
        spec, state=state, lam_mu_vec=lam_mu_vec, T_lag_rep=ML_lag_T%current_level)
    ELSE
      CALL lam_mu_vec%set(0.0_r8)
    END IF
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  ELSE
    CALL stage_timer%tick()
    IF(LEN_TRIM(ext_lam_file) > 0)THEN
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
        spec, p_vec=p_vec, state=state, lam_mu_vec=lam_mu_vec, T_lag_rep=ML_lag_T%current_level)
    ELSE
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
        spec, p_vec=p_vec, state=state, T_lag_rep=ML_lag_T%current_level)
      CALL lam_mu_vec%set(0.0_r8)
    END IF
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  END IF
  !---Adaptive inner Newton tolerance and LU refactor trigger
  IF(adaptive_nl_tol .AND. n_outer >= 4_i4)THEN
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
  do_force_pre = (k == 1)
  IF(k > 1 .AND. nlits_prev > 0)THEN
    IF((REAL(lits_prev, r8) / REAL(MAX(nlits_prev, 1_i4), r8) > 35.0_r8) .OR. &
       (lits_prev > 180_i4))do_force_pre = .TRUE.
  END IF
  !---Advance 5-field visco-resistive MHD relaxation
  nsteps_k = nsteps_inner
  IF(k == 1)nsteps_k = nsteps_first
  do_clean = (divclean_freq > 0 .AND. MOD(k, MAX(divclean_freq, 1)) == 0)
  CALL stage_timer%tick()
  CALL xmhd_equil_relax(nsteps_k, dt_cur, .FALSE., do_clean, B_vec, V_vec, &
    ekin_eth, dB_rel, lits_k, nlits_k, p_vec=p_vec, lam_mu_vec=lam_mu_vec, &
    force_pre_update=do_force_pre, nl_tol_in=nl_tol_stage)
  t_mhd_tot = t_mhd_tot + stage_timer%tock()
  lits_tot = lits_tot + lits_k; nlits_tot = nlits_tot + nlits_k
  lits_prev = lits_k; nlits_prev = nlits_k
  IF(oft_env%head_proc)WRITE(*,'(A,I3,A,ES10.2,A,ES10.2,A,I5,A,ES9.2)') &
    'Outer ', k, ': dB_rel=', dB_rel, '  Ek/Eth=', ekin_eth, '  lits=', lits_k, '  dt=', dt_cur
  IF(dB_rel < dB_tol .AND. k >= 2)EXIT
  dt_cur = MIN(dt_cur * ser_factor, dt_max)
END DO
! STOP SOURCE
!!
!!\subsection doc_stellamaker_mrx_ex1_diag Field-Line Tracing, Force-Balance Diagnostics, and Checkpointing
!! After the outer loop converges, we evaluate the final flux-surface marker and
!! pressure fields, trace periodic field lines to produce Poincare puncture files
!! (`*_poinc.dat`, `*_poinc_p.dat`, `*_poinc_T.dat`) and midplane chords
!! (`*_midplane_p.dat`), compute strong and weak force-balance residuals, and write
!! the radial profile table (`*_prof.dat`) and optional HDF5 checkpoint (`save_file`).
!! Core solver timings (`TIMING_PROD`) are reported separately from post-convergence
!! plotting and diagnostic I/O (`TIMING_NONPROD`).
! START SOURCE
CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
CALL stage_timer%tick()
CALL equil_solve_marker_T(ML_lag_T, B_fe, T_vec, perp_ratio, T_max, rel_res, &
  use_mg=.FALSE., cg_its_out=tr_its, core_cut=marker_core_cut)
t_marker_tot = t_marker_tot + stage_timer%tock()
CALL T_fe%setup(ML_lag_T%current_level)
CALL stage_timer%tick()
CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, t_qord)
t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
IF(use_transport_target)THEN
  CALL stage_timer%tick()
  CALL equil_solve_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
    tr_T_scale, tr_q_coef, tr_p_res)
  t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
ELSE IF(use_kperp_matched)THEN
  IF(n_outer == 0 .AND. use_kperp_hybrid)THEN
    CALL stage_timer%tick()
    CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=MIN(nfp_trace, 360_i4), &
      phi_launch=phi_launch_rad)
    t_topo_tr_tot = t_topo_tr_tot + stage_timer%tock()
  END IF
  CALL stage_timer%tick()
  CALL equil_solve_kperp_matched_p(ML_lag_T, B_fe, T_vec, T_max, 0.0_r8, &
    spec, state, p_T_vec, perp_ratio, core_cut=marker_core_cut, quad_order=t_qord, &
    hold_p0=kperp_hold_p0, n_passes=MERGE(kperp_n_passes, 1_i4, n_outer == 0), &
    k_min_fac=kperp_min_fac, k_max_fac=kperp_max_fac, &
    mask_sol=kperp_mask_sol, lcfs_clamp=kperp_lcfs_clamp, mask_islands=kperp_mask_islands, &
    k_mask_max=kperp_mask_max, kperp_persist=kperp_persist, kperp_omega=kperp_omega, &
    uniform_q=kperp_uniform_q, direct_transport=kperp_direct_transport, &
    kperp_prof_file=kperp_prof_file, q_prof_file=q_prof_file, &
    s_stoch_persist=s_stoch_persist, freeze_topo=(n_outer > 0), fixed_aniso=kperp_fixed_aniso, &
    w_nested_persist=w_nested_persist)
  IF(use_decoupled_T)THEN
    p_T_fe%u => p_T_vec; CALL p_T_fe%setup(ML_lag_T%current_level)
    CALL equil_l2_project(xmhd_ML_lagrange%current_level, p_T_fe, p_vec)
    CALL p_T_fe%delete()
  END IF
  t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
ELSE
  CALL stage_timer%tick()
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
    spec, p_vec=p_vec, state=state, T_lag_rep=ML_lag_T%current_level)
  t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
END IF
p_fe%u => p_vec; CALL p_fe%setup(xmhd_ML_lagrange%current_level)
CALL stage_timer%tick()
IF(write_poinc .AND. write_poinc_p)THEN
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
    poinc_file=TRIM(out_prefix)//'_poinc.dat', phi_launch=phi_launch_rad, &
    p_interp=p_fe, poinc_p_file=TRIM(out_prefix)//'_poinc_p.dat', &
    poinc_T_file=TRIM(out_prefix)//'_poinc_T.dat')
  t_post_poinc_tot = t_post_poinc_tot + stage_timer%tock()
  CALL stage_timer%tick()
  CALL equil_dump_poloidal_grid(mg_mesh, B_fe, p_fe, T_fe, state%taxis, phi_launch_rad, &
    500_i4, 1_i4, TRIM(out_prefix)//'_midplane_p.dat', z_chord=state%Z_ax0)
  t_post_chord_tot = t_post_chord_tot + stage_timer%tock()
ELSE IF(write_poinc)THEN
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
    poinc_file=TRIM(out_prefix)//'_poinc.dat', phi_launch=phi_launch_rad)
  t_post_poinc_tot = t_post_poinc_tot + stage_timer%tock()
ELSE
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
    phi_launch=phi_launch_rad)
  t_post_poinc_tot = t_post_poinc_tot + stage_timer%tock()
END IF
CALL stage_timer%tick()
CALL equil_compute_bootstrap(spec, state, omega=0.0_r8, bs_residual=rel_res)
CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
  p_vec, T_vec, T_max, 0.0_r8, state, t_qord, vlag_rep=xmhd_ML_vlagrange%current_level, &
  T_lag_rep=ML_lag_T%current_level)
CALL equil_write_profile_table(state, spec, TRIM(out_prefix)//'_prof.dat')
IF(LEN_TRIM(save_file) > 0)THEN
  CALL xmhd_ML_hcurl_grad%current_level%vec_save(B_vec, TRIM(save_file), 'B')
END IF
IF(LEN_TRIM(compare_b_file) > 0 .AND. oft_file_exist(TRIM(compare_b_file)))THEN
  CALL compare_b_l2(TRIM(compare_b_file))
END IF
t_post_eval_io_tot = t_post_eval_io_tot + stage_timer%tock()
t_wall = tot_timer%tock()
t_prod_tot = t_setup_tot + t_mhd_tot + t_marker_tot + t_topo_tr_tot + t_p_solve_tot + t_boot_bin_tot
t_nonprod_tot = t_post_poinc_tot + t_post_chord_tot + t_post_eval_io_tot
IF(oft_env%head_proc)THEN
  WRITE(*,'(A)')'======================================================'
  WRITE(*,'(A,F8.2,A,I6,A,I4)')'STELLAMAKER SUMMARY  t_tot=', t_wall, 's  lits=', lits_tot, '  nlits=', nlits_tot
  WRITE(*,'(A,7(A,F7.2))')'  TIMING_PROD    [s]: ', &
    'tot=', t_prod_tot, '  setup=', t_setup_tot, '  mhd=', t_mhd_tot, &
    '  marker_T=', t_marker_tot, '  topo_tr=', t_topo_tr_tot, &
    '  p_solve=', t_p_solve_tot, '  boot_bin=', t_boot_bin_tot
  WRITE(*,'(A,4(A,F7.2))')'  TIMING_NONPROD [s]: ', &
    'tot=', t_nonprod_tot, '  post_poinc=', t_post_poinc_tot, &
    '  post_chord=', t_post_chord_tot, '  post_eval_io=', t_post_eval_io_tot
  WRITE(*,'(A,F9.4,A,F9.3)')'  <beta> [%]    = ', state%beta_avg*100.0_r8, '   I_tor [kA] = ', state%I_tor_tot*1.0e-3_r8
  WRITE(*,'(A,3ES11.3)')'  R_FB (c,w,w2) = ', state%R_fb_core, state%R_fb_weak_gB2_core, state%R_fb_weak_gB2_core**2
  WRITE(*,'(A,3F9.5)')'  iota (0,0.5,1)= ', state%iota(0), state%iota(ns/2), state%iota(ns)
  WRITE(*,'(A,2F9.5)')'  Axis (R0,Z0)  = ', state%R_ax0, state%Z_ax0
  WRITE(*,'(A)')'======================================================'
END IF
!---Clean up
DEALLOCATE(lam_ext_orig)
IF(n_outer > 0)CALL xmhd_equil_cleanup()
CALL B_vec%delete(); DEALLOCATE(B_vec)
CALL V_vec%delete(); DEALLOCATE(V_vec)
CALL T_vec%delete(); DEALLOCATE(T_vec)
IF(use_decoupled_T)THEN
  CALL p_T_vec%delete(); DEALLOCATE(p_T_vec)
  CALL ML_lag_T%delete(); DEALLOCATE(ML_lag_T)
END IF
CALL p_vec%delete(); DEALLOCATE(p_vec)
CALL lam_mu_vec%delete(); DEALLOCATE(lam_mu_vec)
CALL equil_bs_delete(state)
CALL oft_finalize
CONTAINS
! Compute exact 3D FE L2 difference ||B - B_ref||_L2 / ||B_ref||_L2 against a reference checkpoint
SUBROUTINE compare_b_l2(ref_path)
CHARACTER(LEN=*), INTENT(in) :: ref_path
CLASS(oft_vector), POINTER :: B_ref, B_diff, B_tmp
CLASS(oft_matrix), POINTER :: b_mop
REAL(r8) :: diff_sq, ref_sq, rel_l2
NULLIFY(B_ref, B_diff, B_tmp, b_mop)
CALL xmhd_ML_hcurl_grad%vec_create(B_ref)
CALL xmhd_ML_hcurl_grad%vec_create(B_diff)
CALL xmhd_ML_hcurl_grad%vec_create(B_tmp)
CALL xmhd_ML_hcurl_grad%current_level%vec_load(B_ref, TRIM(ref_path), 'B')
CALL B_diff%add(0.0_r8, 1.0_r8, B_vec)
CALL B_diff%add(1.0_r8, -1.0_r8, B_ref)
CALL hcurl_grad_getmop(xmhd_ML_hcurl_grad%current_level, b_mop, 'none')
CALL b_mop%apply(B_diff, B_tmp)
diff_sq = MAX(B_diff%dot(B_tmp), 0.0_r8)
CALL b_mop%apply(B_ref, B_tmp)
ref_sq = MAX(B_ref%dot(B_tmp), 1.0d-30)
rel_l2 = SQRT(diff_sq / ref_sq)
IF(oft_env%head_proc)WRITE(*,'(A,ES12.4,2A)') &
  'COMPARE_B_L2: rel_L2_diff = ', rel_l2, '  vs ', TRIM(ref_path)
CALL b_mop%delete(); DEALLOCATE(b_mop)
CALL B_ref%delete(); DEALLOCATE(B_ref)
CALL B_diff%delete(); DEALLOCATE(B_diff)
CALL B_tmp%delete(); DEALLOCATE(B_tmp)
END SUBROUTINE compare_b_l2
END PROGRAM StellaMaker_MRX
! STOP SOURCE
!!
!!\section doc_stellamaker_mrx_ex1_input Input Files
!!
!! The default input file `oft.in` configures the island-free W7-X EIM \f$ \beta = 1.0\% \f$
!! verification case on a 720-element curved-\f$ Q_2 \f$ hexahedral mesh using the
!! production default fixed-anisotropy SPD closure (`profile_mode='kperp_matched'`),
!! decoupled scalar marker space (`order=3`, `marker_order=4`), and Monolithic `FP32`
!! STRUMPACK preconditioning (`oft_mono.xml`). A companion input file `oft_li383.in`
!! runs the island-bearing NCSX `li383` equilibrium with LCFS pinning and interior
!! island masking (`order=2`, `marker_order=3`, `perp_ratio=1.0e-6`, `marker_core_cut=0.65`)
!! using Stage-1 Block-Schur (`oft_in.xml`).
!!
! OFT_DOC_INCLUDE: oft.in
!!
!! Linear preconditioning is configured through `oft_in.xml` (Stage-1 Block-Schur
!! with single-precision STRUMPACK LU factors, recommended for \f$ p = 1, 2 \f$ and
!! low-RAM runs):
!!
! OFT_DOC_INCLUDE: oft_in.xml
!!
!! Or `oft_mono.xml` (Monolithic coupled \f$ (\mathbf{B}, \mathbf{V}) \f$ PTC with
!! single-precision STRUMPACK LU inside `FP64` GMRES, recommended production default
!! at \f$ p = 3 \f$ with `xmhd_si=0.0`, `nu_visc=10.0`, `xmhd_drag=10.0`, and
!! `xmhd_v_subgrid=1.5e-3`):
!!
! OFT_DOC_INCLUDE: oft_mono.xml
!!
!!\section doc_stellamaker_mrx_ex1_run Running and Post-Processing
!!
!! Run the default W7-X EIM \f$ \beta = 1.0\% \f$ benchmark (`order=3`, `marker_order=4`,
!! Monolithic `FP32` STRUMPACK) with OpenMP threading (always disable nested BLAS threading
!! via `OPENBLAS_NUM_THREADS=1` on Linux or `VECLIB_MAXIMUM_THREADS=1` on macOS):
!!
!!\verbatim
!!~$ OMP_NUM_THREADS=12 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 ./StellaMaker_MRX oft.in oft_mono.xml
!!\endverbatim
!!
!! Run the island-bearing NCSX `li383` pressure-flattening benchmark:
!!
!!\verbatim
!!~$ OMP_NUM_THREADS=12 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 ./StellaMaker_MRX oft_li383.in oft_in.xml
!!\endverbatim
!!
!! Or orchestrate multi-stage Monolithic PTC / pressure-flattening recipes with the
!! bundled `run_stellamaker.py` wrapper (which sets BLAS/OpenMP threading guardrails,
!! decoupled `marker_order`, constant-`dt` LU reuse, and `xmhd_v_subgrid` stabilization):
!!
!!\verbatim
!!~$ python3 run_stellamaker.py --exe ./StellaMaker_MRX --base-in oft.in --recipe monolithic --order 3 --marker-order 4 --precision fp32
!!~$ python3 run_stellamaker.py --exe ./StellaMaker_MRX --base-in oft_li383.in --recipe flatten --profile-mode kperp_matched --order 3 --marker-order 4 --precision fp32
!!\endverbatim
!!
!! To optionally initialize from a VMEC `wout_*.nc` equilibrium instead of a pure
!! vacuum field, precompute a periodic 3D cylindrical binary grid with
!! `eval_vmec_b_on_mesh.py` and set `vmec_init_file='vmec_b3d.bin'` in `oft.in`:
!!
!!\verbatim
!!~$ python3 eval_vmec_b_on_mesh.py wout_example.nc vmec_b3d.bin
!!\endverbatim
!!
!! Inspect the resulting Poincare cross-sections, rotational transform \f$ |\iota(s_\psi)| \f$,
!! and midplane pressure and marker \f$ T \f$ profiles using the included plotting utility:
!!
!!\verbatim
!!~$ python3 plot_mrx_benchmark.py w7x_eim_b10
!!\endverbatim
