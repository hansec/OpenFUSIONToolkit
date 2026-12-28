!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Self-consistent 3D MHD fixed-point equilibrium solver using Lagrange-only B
! (xmhd_equil_lag, continuous C^0 vector Lagrange magnetic field with local
! k_db = MAX(k_db, eta) divergence cleaning) for direct apples-to-apples
! benchmarking against the H(curl)+Grad(H^1) solver (MUG_ncsx_equil).
!---------------------------------------------------------------------------------
PROGRAM MUG_ncsx_equil_lag
USE oft_base
USE oft_io, ONLY: hdf5_write, hdf5_read, hdf5_field_exist, xdmf_plot_file, oft_file_exist
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_la_base, ONLY: oft_vector
USE fem_base, ONLY: oft_ml_fem_type
USE fem_composite, ONLY: oft_ml_fem_comp_type
USE oft_lag_basis, ONLY: oft_lag_setup, oft_scalar_fem, oft_3D_lagrange_cast, lagrange_vector_unpack
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp, oft_lag_vrinterp, &
  oft_lag_vcinterp, oft_lag_vgetmop, oft_lag_vproject
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, oft_hcurl_grad_rinterp
USE taylor, ONLY: taylor_vacuum, oft_taylor_ifield
USE mhd_utils, ONLY: mu0
USE xmhd_equil_lag, ONLY: xmhd_sub_fields, xmhd_ML_lagrange, xmhd_ML_vlagrange, &
  xmhd_ML_hcurl, xmhd_taxis, xmhd_minlev, den_scale, xmhd_si_pre_only, &
  xmhd_equil_lag_setup, xmhd_equil_lag_relax, xmhd_equil_lag_cleanup, &
  xmhd_equil_lag_get_eta, xmhd_equil_lag_sync_B, xmhd_equil_lag_get_derr
USE xmhd_equil_diag, ONLY: equil_profile_spec, equil_bs_state, equil_bs_init, &
  equil_bs_delete, equil_solve_tracer_T, equil_project_profiles, equil_volume_binning, &
  equil_trace_surfaces, equil_detect_lcfs, equil_compute_bootstrap, equil_eval_diagnostics, &
  equil_write_profile_table, equil_write_boozer_bc, equil_load_ext_lam, equil_load_ext_p, &
  equil_aa_state, equil_aa_init, equil_aa_step, equil_aa_delete
USE xmhd_freeb, ONLY: freeb_state, freeb_init_vacuum, freeb_project_to_vlag, &
  freeb_level2_update_vlag, freeb_project_eta, freeb_add_tokamak_seed, freeb_delete
IMPLICIT NONE
!--- Runtime options (identical namelist to MUG_ncsx_equil for exact apples-to-apples runs)
INTEGER(i4) :: order = 2
INTEGER(i4) :: minlev = -1
INTEGER(i4) :: restart_order = -1
INTEGER(i4) :: nfp = 3
INTEGER(i4) :: qs_N = 0
INTEGER(i4) :: ns = 80
INTEGER(i4) :: ntr = 48
INTEGER(i4) :: nfp_trace = 120
INTEGER(i4) :: booz_mmax = 6
INTEGER(i4) :: booz_nmax = 6
INTEGER(i4) :: prof_type = 1
INTEGER(i4) :: n_outer = 15
INTEGER(i4) :: nsteps_inner = 6
INTEGER(i4) :: nsteps_first = 10
INTEGER(i4) :: divclean_freq = 1
INTEGER(i4) :: aa_depth = 0
INTEGER(i4) :: freeb_mode = 0
INTEGER(i4) :: freeb_start_iter = 1
REAL(r8) :: flux = 0.5_r8
REAL(r8) :: vac_R0 = 1.5_r8
REAL(r8) :: vac_Z0 = 0.0_r8
REAL(r8) :: R0_B0_tf = 0.0_r8
REAL(r8) :: eta_vac_ratio = 10.0_r8
REAL(r8) :: freeb_omega = 0.5_r8
REAL(r8) :: freeb_init_lcfs_s = 0.85_r8
REAL(r8) :: freeb_fix_lcfs_s = -1.0_r8
REAL(r8) :: freeb_seed_Ip = 0.0_r8
REAL(r8) :: freeb_seed_R = 1.50_r8
REAL(r8) :: freeb_seed_a = 0.30_r8
REAL(r8) :: trace_phi_frac = 0.0_r8
REAL(r8) :: s_taper_p = 0.95_r8
REAL(r8) :: n0 = 5.0d19
REAL(r8) :: n_edge = 1.0d19
REAL(r8) :: T0 = 1.5d3
REAL(r8) :: T_edge = 20.0_r8
REAL(r8) :: Zeff = 1.0_r8
REAL(r8) :: Zion = 1.0_r8
REAL(r8) :: alpha_T = 0.8_r8
REAL(r8) :: target_beta = -1.0_r8
REAL(r8) :: target_Itor = 0.0_r8
REAL(r8) :: target_Eth  = 0.0_r8
REAL(r8) :: ext_lam_scale = 1.0_r8
REAL(r8) :: perp_ratio = 1.0d-4
REAL(r8) :: dt_relax = 2.0d-3
REAL(r8) :: dt_max = -1.0_r8
REAL(r8) :: ser_factor = 1.6_r8
REAL(r8) :: bs_omega = 0.5_r8
REAL(r8) :: aa_beta = -1.0_r8
REAL(r8) :: nl_tol_max = 1.0d-4
REAL(r8) :: nl_tol_min = 1.0d-7
REAL(r8) :: si_min = -1.0_r8
REAL(r8) :: fb_tol = 1.0d-2
REAL(r8) :: bs_tol = 1.0d-2
REAL(r8) :: dB_tol = 1.0d-4
LOGICAL :: enable_bootstrap = .FALSE.
LOGICAL :: freeze_lam_bs = .FALSE.
LOGICAL :: use_psi_profile = .FALSE.
LOGICAL :: ext_prof_on_psi = .FALSE.
LOGICAL :: write_boozer = .FALSE.
LOGICAL :: booz_stel_sym = .TRUE.
LOGICAL :: write_poinc = .TRUE.
LOGICAL :: taper_edge = .FALSE.
LOGICAL :: taper_p_edge = .FALSE.
LOGICAL :: reset_V = .FALSE.
LOGICAL :: inexact_nl = .FALSE.
LOGICAL :: si_pre_only = .FALSE.
LOGICAL :: verbose_inner = .FALSE.
LOGICAL :: dump_xdmf = .TRUE.
LOGICAL :: pm = .FALSE.
CHARACTER(LEN=256) :: out_prefix = 'ncsx_eq_lag'
CHARACTER(LEN=256) :: restart_file = ''
CHARACTER(LEN=256) :: save_file = ''
CHARACTER(LEN=256) :: ext_lam_file = ''
CHARACTER(LEN=256) :: ext_p_file = ''
CHARACTER(LEN=256) :: coils_file = ''
NAMELIST/ncsx_equil_options/order,minlev,restart_order,nfp,qs_N,ns,ntr,nfp_trace,booz_mmax,booz_nmax, &
  prof_type,n_outer,nsteps_inner,nsteps_first,divclean_freq,aa_depth,freeb_mode,freeb_start_iter, &
  flux,vac_R0,vac_Z0,R0_B0_tf,eta_vac_ratio,freeb_omega,freeb_init_lcfs_s,freeb_fix_lcfs_s, &
  freeb_seed_Ip,freeb_seed_R,freeb_seed_a,trace_phi_frac,s_taper_p, &
  n0,n_edge,T0,T_edge,Zeff,Zion,alpha_T,target_beta,target_Itor,target_Eth,ext_lam_scale,perp_ratio,dt_relax,dt_max,ser_factor, &
  bs_omega,aa_beta,nl_tol_max,nl_tol_min,si_min,fb_tol,bs_tol,dB_tol, &
  enable_bootstrap,freeze_lam_bs,use_psi_profile,ext_prof_on_psi,write_boozer,booz_stel_sym,write_poinc, &
  taper_edge,taper_p_edge,reset_V,inexact_nl,si_pre_only,verbose_inner,dump_xdmf,pm, &
  out_prefix,restart_file,save_file,ext_lam_file,ext_p_file,coils_file
!--- Local objects
INTEGER(i4) :: ierr, io_unit, hist_unit, k, j, idx_p, nst, lits, nlits, lits_cum, nlits_cum
INTEGER(i4) :: fe_minlev, h1_minlev
REAL(r8) :: T_max, rel_res, bs_res, ekin, dB_rel, t_wall, t_iter, beta_ratio, derr_val
REAL(r8) :: ekin_full, ekin_eth, dt_curr, dt_end, nl_tol_stage, outer_err, aa_mix
REAL(r8) :: s_lcfs_val, dBn_rel, alpha_img, phi_launch_rad, lam_avg_ext, lam_scale_it, p_avg_ext, p_scale_e
REAL(r8) :: lam_scale_curr, p_scale_curr, eth_orig, s_mid, w_p, p_mid
REAL(r8), ALLOCATABLE :: lam_in(:), lam_prev(:), lam_ext_orig(:), p_ext_orig(:), aa_wts(:)
LOGICAL :: do_force_pre, converged, loaded_rst, used_aa, use_eta_vec
TYPE(multigrid_mesh), TARGET :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ml_H1, ml_H1grad
TYPE(oft_ml_fem_comp_type), TARGET :: ml_hcurl_grad
TYPE(oft_taylor_ifield) :: vac_field
TYPE(xmhd_sub_fields) :: ic_fields
CLASS(oft_vector), POINTER :: B_vec, B_hg, B_harm_vlag, V_vec, T_vec, p_vec, lam_mu_vec, eta_vec
TYPE(oft_lag_vrinterp), TARGET :: B_fe
TYPE(oft_lag_vcinterp), TARGET :: J_fe
TYPE(oft_lag_rinterp), TARGET :: T_fe
TYPE(oft_hcurl_grad_rinterp) :: Bhg_fe
TYPE(equil_profile_spec) :: spec
TYPE(equil_bs_state) :: state
TYPE(equil_aa_state) :: aa_state
TYPE(freeb_state) :: fb_state
TYPE(oft_timer) :: tot_timer, iter_timer
TYPE(xdmf_plot_file) :: plot_file
REAL(r8) :: hcpc(3,1), hcpv(3,1)
!---
CALL oft_init
OPEN(NEWUNIT=io_unit, FILE=oft_env%ifile)
READ(io_unit, ncsx_equil_options, IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr /= 0)CALL oft_abort('Error reading ncsx_equil_options', 'MUG_ncsx_equil_lag', __FILE__)
oft_env%pm = pm
CALL tot_timer%tick()
!--- Setup mesh and FE spaces
CALL multigrid_construct(mg_mesh)
IF(.NOT.mg_mesh%mesh%periodic%revolved)CALL oft_abort('Mesh is not rotationally periodic', &
  'MUG_ncsx_equil_lag', __FILE__)
fe_minlev = minlev
h1_minlev = minlev
ALLOCATE(xmhd_ML_lagrange, xmhd_ML_vlagrange, xmhd_ML_hcurl)
CALL oft_lag_setup(mg_mesh, order, xmhd_ML_lagrange, ML_vlag_obj=xmhd_ML_vlagrange, minlev=minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
CALL oft_h1_setup(mg_mesh, order + 1, ml_H1, minlev=h1_minlev)
CALL h1_setup_interp(ml_H1)
CALL oft_hcurl_setup(mg_mesh, order, xmhd_ML_hcurl, minlev=fe_minlev)
CALL hcurl_setup_interp(xmhd_ML_hcurl)
CALL oft_hcurl_grad_setup(xmhd_ML_hcurl, ml_H1, ml_hcurl_grad, ml_H1grad, minlev=fe_minlev)
CALL hcurl_grad_setup_interp(ml_hcurl_grad, ml_H1)
!--- Allocate working vectors (B_vec in vector Lagrange!)
CALL xmhd_ML_vlagrange%vec_create(B_vec)
CALL xmhd_ML_vlagrange%vec_create(B_harm_vlag)
CALL ml_hcurl_grad%vec_create(B_hg)
CALL xmhd_ML_vlagrange%vec_create(V_vec)
CALL xmhd_ML_lagrange%vec_create(T_vec)
CALL xmhd_ML_lagrange%vec_create(p_vec)
CALL xmhd_ML_lagrange%vec_create(lam_mu_vec)
CALL xmhd_ML_lagrange%vec_create(eta_vec)
CALL lam_mu_vec%set(0.0_r8)
CALL eta_vec%set(0.0_r8)
!--- Initialize profile spec and diagnostic state
spec%prof_type = prof_type
spec%n0 = n0
spec%n_edge = n_edge
spec%T0 = T0
spec%T_edge = T_edge
spec%Zeff = Zeff
spec%Zion = Zion
spec%alpha_T = alpha_T
spec%p_scale = 1.0_r8
spec%taper_p_edge = taper_p_edge
spec%s_taper_p = s_taper_p
spec%use_psi_profile = use_psi_profile
spec%use_ext_p = (LEN_TRIM(ext_p_file) > 0)
spec%ext_prof_on_psi = ext_prof_on_psi
CALL equil_bs_init(state, ns=ns, ntr=ntr, nfp=nfp, taxis=1, helicity_N=qs_N)
state%booz_mmax = booz_mmax
state%booz_nmax = booz_nmax
phi_launch_rad = trace_phi_frac * (2.0_r8 * pi / REAL(nfp, r8))
!--- Load restart if requested
loaded_rst = .FALSE.
IF(LEN_TRIM(restart_file) > 0)THEN
  IF(oft_file_exist(TRIM(restart_file)))THEN
    CALL xmhd_ML_vlagrange%current_level%vec_load(B_vec, TRIM(restart_file), 'B')
    IF(hdf5_field_exist(TRIM(restart_file), 'V_x') .AND. (.NOT.reset_V))THEN
      CALL xmhd_ML_vlagrange%current_level%vec_load(V_vec, TRIM(restart_file), 'V')
    END IF
    IF(hdf5_field_exist(TRIM(restart_file), 'lam_bs_1d'))THEN
      ALLOCATE(lam_in(0:ns))
      CALL hdf5_read(lam_in, TRIM(restart_file), 'lam_bs_1d')
      IF(enable_bootstrap .OR. freeze_lam_bs)state%lam_bs = lam_in
      DEALLOCATE(lam_in)
    END IF
    IF(oft_env%head_proc)WRITE(*,'(2A)')'Loaded Lagrange-B restart state from ', TRIM(restart_file)
    loaded_rst = .TRUE.
  ELSE
    CALL oft_abort('Requested restart_file does not exist', 'MUG_ncsx_equil_lag', __FILE__)
  END IF
END IF
ALLOCATE(lam_ext_orig(0:ns))
lam_ext_orig = 0.0_r8
lam_avg_ext = 0.0_r8
IF(LEN_TRIM(ext_lam_file) > 0)THEN
  CALL equil_load_ext_lam(TRIM(ext_lam_file), state)
  lam_ext_orig = state%lam_bs
  IF(enable_bootstrap)state%lam_bs = 0.0_r8
  lam_avg_ext = (0.5_r8 * (lam_ext_orig(0) + lam_ext_orig(ns)) + SUM(lam_ext_orig(1:ns-1))) / REAL(ns, r8)
  IF(oft_env%head_proc)WRITE(*,'(2A)')'Loaded external lam_bs profile from ', TRIM(ext_lam_file)
END IF
ALLOCATE(p_ext_orig(0:ns))
p_ext_orig = 0.0_r8
p_avg_ext = 0.0_r8
IF(LEN_TRIM(ext_p_file) > 0)THEN
  CALL equil_load_ext_p(TRIM(ext_p_file), state)
  p_ext_orig = state%p_ext
  p_avg_ext = (0.5_r8 * (p_ext_orig(0) + p_ext_orig(ns)) + SUM(p_ext_orig(1:ns-1))) / REAL(ns, r8)
  IF(oft_env%head_proc)WRITE(*,'(2A)')'Loaded external pressure profile from ', TRIM(ext_p_file)
END IF
!--- Initialize vacuum field (compute exact curl-free harmonic field and project to vector Lagrange!)
IF(freeb_mode > 0)THEN
  CALL freeb_init_vacuum(fb_state, mg_mesh, xmhd_ML_hcurl, ml_H1, &
    ml_hcurl_grad, ml_H1grad, xmhd_ML_lagrange, B_hg, nfp, &
    vac_R0, vac_Z0, TRIM(coils_file), R0_B0_tf, populate_B=(.NOT.loaded_rst), taxis=1)
  IF((.NOT.loaded_rst) .AND. ABS(freeb_seed_Ip) > 1.0_r8)THEN
    CALL freeb_add_tokamak_seed(fb_state, mg_mesh, ml_hcurl_grad, ml_H1grad, &
      B_hg, freeb_seed_R, vac_Z0, freeb_seed_a, freeb_seed_Ip)
  END IF
  ! Project unit-flux harmonic mode B_harm into vector Lagrange for Level-2 image current removal
  Bhg_fe%u => fb_state%B_harm
  CALL Bhg_fe%setup(ml_hcurl_grad%current_level)
  CALL freeb_project_to_vlag(xmhd_ML_lagrange, xmhd_ML_vlagrange, Bhg_fe, B_harm_vlag)
  CALL Bhg_fe%delete()
  IF(.NOT.loaded_rst)THEN
    Bhg_fe%u => B_hg
    CALL Bhg_fe%setup(ml_hcurl_grad%current_level)
    CALL freeb_project_to_vlag(xmhd_ML_lagrange, xmhd_ML_vlagrange, Bhg_fe, B_vec)
    CALL Bhg_fe%delete()
  END IF
ELSE IF(.NOT.loaded_rst)THEN
  hcpc(:,1) = (/ vac_Z0, vac_R0, 0.0_r8 /)
  hcpv(:,1) = (/ 0.0_r8, 0.0_r8, 0.5_r8 / MAX(vac_R0, 1.0_r8) /)
  CALL vac_field%setup(1, hcpc, hcpv, ML_hcurl=xmhd_ML_hcurl, ML_h1=ml_H1, &
    ML_hcurl_grad=ml_hcurl_grad, ML_h1grad=ml_H1grad, ML_lagrange=xmhd_ML_lagrange)
  CALL taylor_vacuum(vac_field)
  CALL B_hg%add(0.0_r8, flux, vac_field%hvac(1)%f)
  CALL vac_field%delete()
  Bhg_fe%u => B_hg
  CALL Bhg_fe%setup(ml_hcurl_grad%current_level)
  CALL freeb_project_to_vlag(xmhd_ML_lagrange, xmhd_ML_vlagrange, Bhg_fe, B_vec)
  CALL Bhg_fe%delete()
END IF
CALL B_hg%delete(); DEALLOCATE(B_hg)
!--- Setup persistent Lagrange-B (B, V) xmhd_equil_lag relaxation solver
IF(n_outer > 0)THEN
  CALL xmhd_ML_vlagrange%vec_create(ic_fields%B)
  CALL ic_fields%B%add(0.0_r8, 1.0_r8, B_vec)
  CALL xmhd_ML_vlagrange%vec_create(ic_fields%V)
  IF(loaded_rst .AND. (.NOT.reset_V))CALL ic_fields%V%add(0.0_r8, 1.0_r8, V_vec)
  CALL xmhd_ML_lagrange%vec_create(ic_fields%Ne)
  CALL ic_fields%Ne%set(n0)
  CALL xmhd_ML_lagrange%vec_create(ic_fields%Ti)
  CALL ic_fields%Ti%set(1.0_r8)
  den_scale = n0
  xmhd_taxis = 1
  xmhd_minlev = minlev
  xmhd_si_pre_only = si_pre_only
  CALL xmhd_equil_lag_setup(ic_fields)
  CALL ic_fields%B%delete(); DEALLOCATE(ic_fields%B)
  CALL ic_fields%V%delete(); DEALLOCATE(ic_fields%V)
  CALL ic_fields%Ne%delete(); DEALLOCATE(ic_fields%Ne)
  CALL ic_fields%Ti%delete(); DEALLOCATE(ic_fields%Ti)
END IF
!--- Open history log
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=hist_unit, FILE=TRIM(out_prefix)//'_hist.dat', STATUS='REPLACE')
  WRITE(hist_unit, '(A)') '# iter  t_wall[s]  beta[%]  I_tor[kA]  I_bs_pred[kA]  R_fb_all  R_fb_perp  R_fb_par  R_fb_core  R_fb_edge  R_bs  jdotB_match  Ekin_Eth  dB_rel  iota0  iota_mid  iota_edge  F_qs_rel  F_qs_sax  lits  nlits  divB_err'
END IF
!--- Initial frozen-B tracer T solve, volume binning, and optional target_beta calibration
B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_lagrange%current_level)
J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_lagrange%current_level)
CALL equil_solve_tracer_T(xmhd_ML_lagrange, B_fe, T_vec, perp_ratio, T_max, rel_res)
T_fe%u => T_vec; CALL T_fe%setup(xmhd_ML_lagrange%current_level)
IF(freeb_mode > 0)THEN
  IF(freeb_fix_lcfs_s > 0.0_r8)THEN
    state%s_lcfs = freeb_fix_lcfs_s
  ELSE
    CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=MIN(nfp_trace, 60), &
      phi_launch=phi_launch_rad)
    CALL equil_detect_lcfs(state, s_lcfs_val, omega_lcfs=1.0_r8, s_lcfs_fallback=freeb_init_lcfs_s)
  END IF
  IF(oft_env%head_proc)WRITE(*,'(A,F7.4,A,I3,A,I3)') &
    'Free-boundary initial LCFS: s_lcfs=', state%s_lcfs, '  good=', COUNT(state%tr_good), '/', state%ntr
END IF
CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec, state=state)
CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
  p_vec, T_vec, T_max, 0.0_r8, state, 2*order+2)
IF(target_beta > 0.0_r8 .AND. state%beta_avg > 1.0d-12)THEN
  beta_ratio = target_beta / state%beta_avg
  spec%T0 = spec%T_edge + (spec%T0 - spec%T_edge) * beta_ratio
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec, state=state)
  CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
    p_vec, T_vec, T_max, 0.0_r8, state, 2*order+2)
  IF(oft_env%head_proc)WRITE(*,'(A,F9.2,A,F7.4,A)') &
    'Calibrated T0 = ', spec%T0, ' eV -> initial <beta> = ', state%beta_avg*100.0_r8, '%'
END IF
CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete()
IF((enable_bootstrap .AND. loaded_rst) .OR. freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0))THEN
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
    spec, state=state, lam_mu_vec=lam_mu_vec)
END IF
aa_mix = bs_omega
IF(aa_beta > 0.0_r8)aa_mix = aa_beta
CALL equil_aa_init(aa_state, ns + 1, aa_depth, beta=aa_mix)
ALLOCATE(lam_prev(0:ns), aa_wts(0:ns))
!--- Outer fixed-point loop
lits_cum = 0; nlits_cum = 0
converged = .FALSE.
bs_res = 1.0_r8; dB_rel = 1.0_r8; dBn_rel = 0.0_r8; alpha_img = 0.0_r8
ekin_eth = 0.0_r8; t_wall = 0.0_r8; derr_val = 0.0_r8
dt_curr = dt_relax
lam_scale_curr = 1.0_r8; p_scale_curr = 1.0_r8
use_eta_vec = (freeb_mode > 0) .AND. (eta_vac_ratio > 1.001_r8)
DO k = 1, n_outer
  CALL iter_timer%tick()
  B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_lagrange%current_level)
  J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_lagrange%current_level)
  T_fe%u => T_vec; CALL T_fe%setup(xmhd_ML_lagrange%current_level)
  IF((enable_bootstrap .AND. (.NOT.freeze_lam_bs)) .OR. (freeb_mode > 0 .AND. k > 1))THEN
    CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
      phi_launch=phi_launch_rad)
    IF(freeb_mode > 0)THEN
      IF(freeb_fix_lcfs_s > 0.0_r8)THEN
        state%s_lcfs = freeb_fix_lcfs_s
      ELSE
        CALL equil_detect_lcfs(state, s_lcfs_val, omega_lcfs=0.40_r8, s_lcfs_fallback=freeb_init_lcfs_s)
      END IF
      CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
    END IF
  END IF
  IF(enable_bootstrap .AND. (.NOT.freeze_lam_bs))THEN
    IF(target_Eth > 1.0_r8 .AND. LEN_TRIM(ext_p_file) == 0 .AND. state%E_th > 1.0_r8)THEN
      p_scale_e = MIN(MAX(target_Eth / state%E_th, 0.85_r8), 1.18_r8)
      spec%T0 = spec%T_edge + (spec%T0 - spec%T_edge) * (0.5_r8 + 0.5_r8 * p_scale_e)
    END IF
    lam_prev = state%lam_bs
    IF(aa_depth > 0)THEN
      CALL equil_compute_bootstrap(spec, state, omega=0.0_r8, bs_residual=bs_res, taper_edge=taper_edge)
      aa_wts(0) = 0.0_r8
      aa_wts(1:ns) = MAX(state%V(1:ns) - state%V(0:ns-1), 1.0d-12)
      CALL equil_aa_step(aa_state, lam_prev, state%lam_bs_new, aa_wts, state%lam_bs, used_aa=used_aa)
      state%lam_bs(0) = 0.0_r8
    ELSE
      CALL equil_compute_bootstrap(spec, state, omega=bs_omega, bs_residual=bs_res, taper_edge=taper_edge)
      used_aa = .FALSE.
    END IF
    IF(LEN_TRIM(ext_lam_file) > 0 .AND. ABS(ext_lam_scale) > 1.0d-12)THEN
      lam_scale_it = ext_lam_scale
      IF(ABS(target_Itor) > 1.0_r8 .AND. ABS(lam_avg_ext * state%Phi_lcfs) > 1.0_r8)THEN
        lam_scale_it = MIN(MAX((target_Itor - state%I_bs_pred) / (lam_avg_ext * state%Phi_lcfs), 0.15_r8), 1.80_r8)
      END IF
      lam_prev = state%lam_bs
      DO j = 0, ns
        IF(state%s_grid(j) <= state%s_lcfs)THEN
          s_mid = MIN(MAX(state%s_psi(j), 0.0_r8), 1.0_r8)
          idx_p = MIN(MAX(INT(s_mid * REAL(ns, r8)), 0), ns - 1)
          w_p = s_mid * REAL(ns, r8) - REAL(idx_p, r8)
          p_mid = (1.0_r8 - w_p) * lam_ext_orig(idx_p) + w_p * lam_ext_orig(idx_p + 1)
          state%lam_bs(j) = state%lam_bs(j) + lam_scale_it * p_mid
        END IF
      END DO
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
        spec, p_vec=p_vec, state=state, lam_mu_vec=lam_mu_vec)
      state%lam_bs = lam_prev
    ELSE
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
        spec, p_vec=p_vec, state=state, lam_mu_vec=lam_mu_vec)
    END IF
  ELSE IF(freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0))THEN
    IF(ABS(target_Itor) > 1.0_r8 .AND. LEN_TRIM(ext_lam_file) > 0 .AND. ABS(lam_avg_ext * state%Phi_lcfs) > 1.0_r8)THEN
      lam_scale_curr = MIN(MAX(target_Itor / (lam_avg_ext * state%Phi_lcfs), 0.50_r8), 2.50_r8)
      state%lam_bs = lam_scale_curr * lam_ext_orig
    END IF
    IF(target_Eth > 1.0_r8 .AND. LEN_TRIM(ext_p_file) > 0)THEN
      eth_orig = 0.0_r8
      DO j = 1, ns
        IF(state%s_grid(j-1) >= state%s_lcfs)CYCLE
        s_mid = MIN(MAX(0.5_r8 * (state%s_psi(j-1) + state%s_psi(j)), 0.0_r8), 1.0_r8)
        idx_p = MIN(MAX(INT(s_mid * REAL(ns, r8)), 0), ns - 1)
        w_p = s_mid * REAL(ns, r8) - REAL(idx_p, r8)
        p_mid = (1.0_r8 - w_p) * p_ext_orig(idx_p) + w_p * p_ext_orig(idx_p + 1)
        eth_orig = eth_orig + 1.5_r8 * p_mid * MAX(state%V(j) - state%V(j-1), 0.0_r8)
      END DO
      IF(eth_orig > 1.0_r8)THEN
        p_scale_curr = MIN(MAX(target_Eth / eth_orig, 0.50_r8), 2.50_r8)
        state%p_ext = p_scale_curr * p_ext_orig
      END IF
    END IF
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
      spec, p_vec=p_vec, state=state, lam_mu_vec=lam_mu_vec)
    bs_res = 0.0_r8; used_aa = .FALSE.
  ELSE
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec, state=state)
    CALL lam_mu_vec%set(0.0_r8)
    bs_res = 0.0_r8; used_aa = .FALSE.
  END IF
  IF(use_eta_vec)THEN
    CALL freeb_project_eta(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
      state%s_lcfs, xmhd_equil_lag_get_eta(), eta_vac_ratio, eta_vec)
  END IF
  CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete()
  IF(inexact_nl)THEN
    IF(k == 1)THEN
      nl_tol_stage = nl_tol_max
    ELSE
      outer_err = MAX(bs_res, 5.0_r8 * dB_rel)
      nl_tol_stage = MIN(nl_tol_max, MAX(nl_tol_min, 2.0d-3 * outer_err))
    END IF
  ELSE
    nl_tol_stage = -1.0_r8
  END IF
  nst = nsteps_inner
  IF(k == 1)nst = nsteps_first
  do_force_pre = (k == 1) .OR. (enable_bootstrap .AND. k <= 3) .OR. use_eta_vec
  IF(enable_bootstrap .OR. freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0))THEN
    IF(use_eta_vec)THEN
      CALL xmhd_equil_lag_relax(nst, dt_curr, reset_V, B_vec, V_vec, &
        ekin, dB_rel, lits, nlits, p_vec=p_vec, lam_mu_vec=lam_mu_vec, &
        force_pre_update=do_force_pre, verbose=verbose_inner, &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min, eta_vec=eta_vec)
    ELSE
      CALL xmhd_equil_lag_relax(nst, dt_curr, reset_V, B_vec, V_vec, &
        ekin, dB_rel, lits, nlits, p_vec=p_vec, lam_mu_vec=lam_mu_vec, &
        force_pre_update=do_force_pre, verbose=verbose_inner, &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min)
    END IF
  ELSE
    IF(use_eta_vec)THEN
      CALL xmhd_equil_lag_relax(nst, dt_curr, reset_V, B_vec, V_vec, &
        ekin, dB_rel, lits, nlits, p_vec=p_vec, &
        force_pre_update=do_force_pre, verbose=verbose_inner, &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min, eta_vec=eta_vec)
    ELSE
      CALL xmhd_equil_lag_relax(nst, dt_curr, reset_V, B_vec, V_vec, &
        ekin, dB_rel, lits, nlits, p_vec=p_vec, &
        force_pre_update=do_force_pre, verbose=verbose_inner, &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min)
    END IF
  END IF
  derr_val = xmhd_equil_lag_get_derr()
  !--- Level-2 open free-boundary Biot-Savart + harmonic lift update for Lagrange-B
  IF(freeb_mode == 2 .AND. k >= freeb_start_iter)THEN
    B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_lagrange%current_level)
    J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_lagrange%current_level)
    CALL freeb_level2_update_vlag(fb_state, mg_mesh, ml_H1grad, xmhd_ML_lagrange, xmhd_ML_vlagrange, &
      B_fe, J_fe, B_vec, B_harm_vlag, freeb_omega, dBn_rel, alpha_img)
    CALL xmhd_equil_lag_sync_B(B_vec)
    CALL B_fe%delete(); CALL J_fe%delete()
  END IF
  IF(dt_max > dt_relax)THEN
    IF(dt_end < 0.9_r8 * dt_curr)THEN
      dt_curr = MAX(dt_relax * 0.25_r8, dt_end)
    ELSE
      dt_curr = MIN(dt_max, dt_curr * ser_factor)
    END IF
  END IF
  lits_cum  = lits_cum  + lits
  nlits_cum = nlits_cum + nlits
  !--- Post-stage exact diagnostics
  B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_lagrange%current_level)
  J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_lagrange%current_level)
  CALL equil_solve_tracer_T(xmhd_ML_lagrange, B_fe, T_vec, perp_ratio, T_max, rel_res)
  T_fe%u => T_vec; CALL T_fe%setup(xmhd_ML_lagrange%current_level)
  CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec, state=state)
  CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
    p_vec, T_vec, T_max, 0.0_r8, state, 2*order+2)
  CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete()
  ekin_full = REAL(nfp, r8) * ekin
  ekin_eth  = ekin_full / MAX(state%E_th, 1.0d-30)
  t_iter = iter_timer%tock()
  t_wall = t_wall + t_iter
  IF(oft_env%head_proc)THEN
    WRITE(*,'(A,I3,A,F6.1,A,F6.3,A,F9.2,A,F9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES8.1,A,I4,A,I3,A,ES9.2)') &
      'Outer ', k, ' [', t_wall, 's] beta=', state%beta_avg*100.0_r8, &
      '% Itor=', state%I_tor_tot*1.0d-3, 'kA Ibs=', state%I_bs_pred*1.0d-3, &
      'kA Rfb=', state%R_fb_all, ' (perp=', state%R_fb_perp, ',par=', state%R_fb_par, &
      ') Rbs=', bs_res, ' dB=', dB_rel, ' Ek/Eth=', ekin_eth, ' dt=', dt_end, ' lits=', lits, ' nl=', nlits, ' divB2=', derr_val
    IF(freeb_mode > 0)THEN
      WRITE(*,'(4X,A,F6.4,A,F7.3,A,ES9.2,A,ES9.2,A,ES10.2,A,F8.4,A,F8.4)') &
        'FreeB: s_lcfs=', state%s_lcfs, '  V_lcfs=', state%V_lcfs, &
        '  J_sol=', state%J_sol_ratio, '  dBn=', dBn_rel, '  a_img=', alpha_img, &
        '  Phi_t=', state%Phi_t, '  Phi_lcfs=', state%Phi_lcfs
    END IF
    WRITE(hist_unit, '(I5,F10.2,F9.4,2F11.3,8ES12.4,ES12.4,3F9.5,2ES12.4,2I6,ES12.4)') &
      k, t_wall, state%beta_avg*100.0_r8, state%I_tor_tot*1.0d-3, state%I_bs_pred*1.0d-3, &
      state%R_fb_all, state%R_fb_perp, state%R_fb_par, state%R_fb_core, state%R_fb_edge, &
      bs_res, state%jdotB_match, &
      ekin_eth, dB_rel, state%iota(0), state%iota(ns/2), state%iota(ns), &
      state%F_qs_rel, state%F_qs_sax, lits, nlits, derr_val
    FLUSH(hist_unit)
  END IF
  IF(k >= 3)THEN
    converged = (dB_rel < dB_tol)
    IF(fb_tol > 0.0_r8)converged = converged .AND. (state%R_fb_perp < fb_tol)
    IF(enable_bootstrap .AND. (.NOT.freeze_lam_bs))converged = converged .AND. (bs_res < bs_tol)
    IF(freeb_mode == 2 .AND. k >= freeb_start_iter)converged = converged .AND. (dBn_rel < 5.0_r8 * dB_tol)
    IF(converged)THEN
      IF(oft_env%head_proc)WRITE(*,'(A,I3,A)')'Converged Lagrange-B fixed-point equilibrium in ', k, ' outer iterations!'
      EXIT
    END IF
  END IF
END DO
!--- Final full trace + Poincare + Boozer + diagnostics
B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_lagrange%current_level)
J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_lagrange%current_level)
T_fe%u => T_vec; CALL T_fe%setup(xmhd_ML_lagrange%current_level)
CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
IF(write_poinc)THEN
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
    poinc_file=TRIM(out_prefix)//'_poinc.dat', extract_boozer=write_boozer, &
    booz_mmax=booz_mmax, booz_nmax=booz_nmax, booz_stel_sym=booz_stel_sym, phi_launch=phi_launch_rad)
ELSE
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
    extract_boozer=write_boozer, booz_mmax=booz_mmax, booz_nmax=booz_nmax, booz_stel_sym=booz_stel_sym, &
    phi_launch=phi_launch_rad)
END IF
CALL equil_compute_bootstrap(spec, state, omega=0.0_r8, bs_residual=bs_res, taper_edge=taper_edge)
CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
  p_vec, T_vec, T_max, 0.0_r8, state, 2*order+2)
CALL equil_write_profile_table(state, spec, TRIM(out_prefix)//'_prof.dat')
IF(write_boozer)THEN
  CALL equil_write_boozer_bc(state, spec, TRIM(out_prefix)//'_boozer.bc', TRIM(out_prefix)//'_boozer_diag.dat')
END IF
CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete()
IF(LEN_TRIM(save_file) > 0)THEN
  CALL xmhd_ML_vlagrange%current_level%vec_save(B_vec, TRIM(save_file), 'B', append=.FALSE.)
  CALL xmhd_ML_vlagrange%current_level%vec_save(V_vec, TRIM(save_file), 'V', append=.TRUE.)
  CALL xmhd_ML_lagrange%current_level%vec_save(T_vec, TRIM(save_file), 'T', append=.TRUE.)
  CALL xmhd_ML_lagrange%current_level%vec_save(p_vec, TRIM(save_file), 'p', append=.TRUE.)
  CALL oft_mpi_barrier(ierr)
  IF(oft_env%head_proc)THEN
    CALL hdf5_write(state%lam_bs, TRIM(save_file), 'lam_bs_1d')
    IF(freeb_mode > 0)CALL hdf5_write((/ state%s_lcfs /), TRIM(save_file), 's_lcfs')
  END IF
  CALL oft_mpi_barrier(ierr)
  IF(oft_env%head_proc)WRITE(*,'(2A)')'Saved converged Lagrange-B equilibrium to ', TRIM(save_file)
END IF
t_wall = tot_timer%tock()
IF(oft_env%head_proc)THEN
  CLOSE(hist_unit)
  WRITE(*,*)
  WRITE(*,'(A)')'======================================================'
  WRITE(*,'(A,F8.2,A,I6,A,I4)')'FINAL EQUILIBRIUM SUMMARY  t_tot=', t_wall, 's  lits=', lits_cum, '  nlits=', nlits_cum
  WRITE(*,'(A,F9.4,A,F9.2,A)')'  <beta> [%]       = ', state%beta_avg*100.0_r8, '   T0 [eV] = ', spec%T0
  WRITE(*,'(A,F9.3,A,F9.3)')'  I_tor [kA]       = ', state%I_tor_tot*1.0d-3, '   I_bs_pred [kA] = ', state%I_bs_pred*1.0d-3
  WRITE(*,'(A,5ES11.3)')'  R_FB (all,perp,par,c,e) = ', state%R_fb_all, state%R_fb_perp, state%R_fb_par, state%R_fb_core, state%R_fb_edge
  WRITE(*,'(A,2ES11.3)')'  R_bs, J.B match  = ', bs_res, state%jdotB_match
  WRITE(*,'(A,ES11.3,A,ES11.3,A,ES11.3)')'  E_kin/E_th       = ', ekin_eth, '   dB_rel = ', dB_rel, '   divB2 = ', derr_val
  WRITE(*,'(A,3F9.5)')'  iota (0,0.5,1)   = ', state%iota(0), state%iota(ns/2), state%iota(ns)
  WRITE(*,'(A,2F9.5,A,I3,A,I3)')'  Mag axis (R0,Z0) = ', state%R_ax0, state%Z_ax0, &
    '   good=', COUNT(state%tr_good), '/', state%ntr
  WRITE(*,'(A,2ES11.3)')'  F_QS (rel, sax)  = ', state%F_qs_rel, state%F_qs_sax
  IF(freeb_mode > 0)THEN
    WRITE(*,'(A,F7.4,A,F8.4,A,F8.4,A,ES10.3)')'  FreeB s_lcfs     = ', state%s_lcfs, &
      '   V_lcfs=', state%V_lcfs, '   V_open=', state%V_open, '   J_sol=', state%J_sol_ratio
    WRITE(*,'(A,F9.5,A,F9.5,A,ES10.3,A,ES10.3)')'  FreeB Phi_t,lcfs = ', state%Phi_t, &
      ', ', state%Phi_lcfs, '   dBn_rel=', dBn_rel, '   alpha_img=', alpha_img
  END IF
  WRITE(*,'(A)')'======================================================'
END IF
!--- Clean up
IF(freeb_mode > 0)CALL freeb_delete(fb_state)
CALL equil_aa_delete(aa_state)
DEALLOCATE(lam_prev, lam_ext_orig, p_ext_orig, aa_wts)
IF(n_outer > 0)CALL xmhd_equil_lag_cleanup()
CALL B_vec%delete(); DEALLOCATE(B_vec)
CALL B_harm_vlag%delete(); DEALLOCATE(B_harm_vlag)
CALL V_vec%delete(); DEALLOCATE(V_vec)
CALL T_vec%delete(); DEALLOCATE(T_vec)
CALL p_vec%delete(); DEALLOCATE(p_vec)
CALL lam_mu_vec%delete(); DEALLOCATE(lam_mu_vec)
CALL eta_vec%delete(); DEALLOCATE(eta_vec)
CALL equil_bs_delete(state)
CALL oft_finalize
END PROGRAM MUG_ncsx_equil_lag
