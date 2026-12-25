!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Self-consistent 3D MHD fixed-point equilibrium solver for NCSX (Stage A: J_bs=0,
! Stage B: self-consistent Redl-Landreman bootstrap current) using the streamlined
! 5-field (B, V) Backward Euler relaxation module (xmhd_equil) + flux-surface
! tracer T (oft_lag_getpdop) + parallel periodic field-line tracing (xmhd_equil_diag).
!---------------------------------------------------------------------------------
PROGRAM MUG_ncsx_equil
USE oft_base
USE oft_io, ONLY: hdf5_create_file, hdf5_write, hdf5_read, hdf5_field_exist, &
  xdmf_plot_file, oft_file_exist
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_la_base, ONLY: oft_vector
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp, oft_lag_vrinterp
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, oft_hcurl_grad_rinterp, &
  oft_hcurl_grad_cinterp
USE taylor, ONLY: taylor_vacuum, oft_taylor_ifield
USE mhd_utils, ONLY: mu0
USE xmhd_equil, ONLY: xmhd_sub_fields, xmhd_ML_lagrange, xmhd_ML_vlagrange, &
  xmhd_ML_H1, xmhd_ML_H1grad, xmhd_ML_hcurl, xmhd_ML_hcurl_grad, &
  xmhd_taxis, xmhd_minlev, den_scale, xmhd_si_pre_only, xmhd_equil_setup, xmhd_equil_relax, &
  xmhd_equil_cleanup
USE xmhd_equil_diag, ONLY: equil_profile_spec, equil_bs_state, equil_bs_init, &
  equil_bs_delete, equil_solve_tracer_T, equil_project_profiles, equil_volume_binning, &
  equil_trace_surfaces, equil_compute_bootstrap, equil_eval_diagnostics, &
  equil_write_profile_table, equil_aa_state, equil_aa_init, equil_aa_step, equil_aa_delete
IMPLICIT NONE
!--- Runtime options
INTEGER(i4) :: order = 2
INTEGER(i4) :: minlev = -1
INTEGER(i4) :: restart_order = -1
INTEGER(i4) :: nfp = 3
INTEGER(i4) :: ns = 80
INTEGER(i4) :: ntr = 48
INTEGER(i4) :: nfp_trace = 120
INTEGER(i4) :: prof_type = 1
INTEGER(i4) :: n_outer = 15
INTEGER(i4) :: nsteps_inner = 6
INTEGER(i4) :: nsteps_first = 10
INTEGER(i4) :: divclean_freq = 1
INTEGER(i4) :: aa_depth = 0
REAL(r8) :: flux = 0.5_r8
REAL(r8) :: n0 = 5.0d19
REAL(r8) :: n_edge = 1.0d19
REAL(r8) :: T0 = 1.5d3
REAL(r8) :: T_edge = 20.0_r8
REAL(r8) :: Zeff = 1.0_r8
REAL(r8) :: Zion = 1.0_r8
REAL(r8) :: alpha_T = 0.8_r8
REAL(r8) :: target_beta = -1.0_r8 ! If >0, automatically rescale T0 to hit target <beta> (fraction, e.g. 0.01 = 1%)
REAL(r8) :: perp_ratio = 1.0d-4
REAL(r8) :: dt_relax = 2.0d-3
REAL(r8) :: dt_max = -1.0_r8      ! If > dt_relax, enable SER dt ramping up to dt_max
REAL(r8) :: ser_factor = 1.6_r8   ! Multiplicative SER growth factor per clean outer iter
REAL(r8) :: bs_omega = 0.5_r8
REAL(r8) :: aa_beta = -1.0_r8     ! Anderson mixing factor (defaults to bs_omega if <= 0)
REAL(r8) :: nl_tol_max = 1.0d-4   ! Coarsest inexact Newton tol on early outer iters
REAL(r8) :: nl_tol_min = 1.0d-7   ! Final exact Newton tol near convergence
REAL(r8) :: si_min = -1.0_r8      ! Optional lower bound for xmhd_si override (disabled if < 0)
REAL(r8) :: fb_tol = 1.0d-2
REAL(r8) :: bs_tol = 1.0d-2
REAL(r8) :: dB_tol = 1.0d-4
LOGICAL :: enable_bootstrap = .FALSE.
LOGICAL :: taper_edge = .FALSE.
LOGICAL :: reset_V = .FALSE.
LOGICAL :: inexact_nl = .FALSE.
LOGICAL :: si_pre_only = .FALSE.
LOGICAL :: verbose_inner = .FALSE.
LOGICAL :: dump_xdmf = .TRUE.
LOGICAL :: pm = .FALSE.
CHARACTER(LEN=128) :: out_prefix = 'ncsx_eq'
CHARACTER(LEN=128) :: restart_file = ''
CHARACTER(LEN=128) :: save_file = ''
NAMELIST/ncsx_equil_options/order,minlev,restart_order,nfp,ns,ntr,nfp_trace,prof_type, &
  n_outer,nsteps_inner,nsteps_first,divclean_freq,aa_depth,flux,n0,n_edge,T0,T_edge, &
  Zeff,Zion,alpha_T,target_beta,perp_ratio,dt_relax,dt_max,ser_factor,bs_omega,aa_beta, &
  nl_tol_max,nl_tol_min,si_min,fb_tol,bs_tol,dB_tol, &
  enable_bootstrap,taper_edge,reset_V,inexact_nl,si_pre_only,verbose_inner,dump_xdmf,pm, &
  out_prefix,restart_file,save_file
!--- Local objects
INTEGER(i4) :: ierr, io_unit, hist_unit, k, nst, lits, nlits, lits_cum, nlits_cum
INTEGER(i4) :: fe_minlev, h1_minlev, lev
REAL(r8) :: T_max, rel_res, bs_res, ekin, dB_rel, t_wall, t_iter, beta_ratio
REAL(r8) :: ekin_full, ekin_eth, dt_curr, dt_end, nl_tol_stage, outer_err, aa_mix
REAL(r8), ALLOCATABLE :: lam_in(:), lam_prev(:), aa_wts(:)
LOGICAL :: do_clean, do_force_pre, converged, loaded_rst, do_prolong, used_aa
TYPE(multigrid_mesh), TARGET :: mg_mesh
TYPE(oft_taylor_ifield) :: vac_field
TYPE(xmhd_sub_fields) :: ic_fields
CLASS(oft_vector), POINTER :: B_vec, B_coarse, B_next, V_vec, T_vec, p_vec, lam_mu_vec
TYPE(oft_hcurl_grad_rinterp), TARGET :: B_fe
TYPE(oft_hcurl_grad_cinterp), TARGET :: J_fe
TYPE(oft_lag_rinterp), TARGET :: T_fe
TYPE(equil_profile_spec) :: spec
TYPE(equil_bs_state) :: state
TYPE(equil_aa_state) :: aa_state
TYPE(oft_timer) :: tot_timer, iter_timer
TYPE(xdmf_plot_file) :: plot_file
REAL(r8), PARAMETER :: hcpc(3,1) = RESHAPE([0.d0,1.5d0,0.d0],[3,1])
REAL(r8), PARAMETER :: hcpv(3,1) = RESHAPE([0.d0,0.d0,0.4d0],[3,1])
!---
CALL oft_init
OPEN(NEWUNIT=io_unit, FILE=oft_env%ifile)
READ(io_unit, ncsx_equil_options, IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr /= 0)CALL oft_abort('Error reading ncsx_equil_options', 'MUG_ncsx_equil', __FILE__)
oft_env%pm = pm
CALL tot_timer%tick()
!--- Setup mesh and FE spaces
CALL multigrid_construct(mg_mesh)
IF(.NOT.mg_mesh%mesh%periodic%revolved)CALL oft_abort('Mesh is not rotationally periodic', &
  'MUG_ncsx_equil', __FILE__)
do_prolong = (LEN_TRIM(restart_file) > 0) .AND. (restart_order > 0) .AND. (restart_order < order)
fe_minlev = minlev
h1_minlev = minlev
IF(do_prolong)THEN
  fe_minlev = mg_mesh%mgdim + restart_order - 1
  h1_minlev = fe_minlev + 1
END IF
ALLOCATE(xmhd_ML_lagrange, xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh, order, xmhd_ML_lagrange, ML_vlag_obj=xmhd_ML_vlagrange, minlev=minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
ALLOCATE(xmhd_ML_H1)
CALL oft_h1_setup(mg_mesh, order + 1, xmhd_ML_H1, minlev=h1_minlev)
CALL h1_setup_interp(xmhd_ML_H1)
ALLOCATE(xmhd_ML_hcurl)
CALL oft_hcurl_setup(mg_mesh, order, xmhd_ML_hcurl, minlev=fe_minlev)
CALL hcurl_setup_interp(xmhd_ML_hcurl)
ALLOCATE(xmhd_ML_hcurl_grad, xmhd_ML_H1grad)
CALL oft_hcurl_grad_setup(xmhd_ML_hcurl, xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, minlev=fe_minlev)
CALL hcurl_grad_setup_interp(xmhd_ML_hcurl_grad, xmhd_ML_H1, create_full=do_prolong)
!--- Allocate working vectors
CALL xmhd_ML_hcurl_grad%vec_create(B_vec)
CALL xmhd_ML_vlagrange%vec_create(V_vec)
CALL xmhd_ML_lagrange%vec_create(T_vec)
CALL xmhd_ML_lagrange%vec_create(p_vec)
CALL xmhd_ML_lagrange%vec_create(lam_mu_vec)
CALL lam_mu_vec%set(0.0_r8)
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
CALL equil_bs_init(state, ns=ns, ntr=ntr, nfp=nfp, taxis=1, helicity_N=0)
!--- Initialize B from restart file (same order or hierarchical prolongation) or NCSX vacuum field
loaded_rst = .FALSE.
IF(LEN_TRIM(restart_file) > 0)THEN
  IF(oft_file_exist(TRIM(restart_file)))THEN
    IF(do_prolong)THEN
      CALL xmhd_ML_hcurl_grad%set_level(fe_minlev, propogate=.TRUE.)
      CALL xmhd_ML_hcurl_grad%vec_create(B_coarse)
      CALL xmhd_ML_hcurl_grad%current_level%vec_load(B_coarse, TRIM(restart_file), 'B')
      DO lev = fe_minlev + 1, xmhd_ML_hcurl_grad%nlevels
        CALL xmhd_ML_hcurl_grad%set_level(lev, propogate=.TRUE.)
        IF(lev == xmhd_ML_hcurl_grad%nlevels)THEN
          CALL xmhd_ML_hcurl_grad%interp_matrices(lev)%m%apply(B_coarse, B_vec)
        ELSE
          CALL xmhd_ML_hcurl_grad%vec_create(B_next)
          CALL xmhd_ML_hcurl_grad%interp_matrices(lev)%m%apply(B_coarse, B_next)
          CALL B_coarse%delete(); DEALLOCATE(B_coarse)
          B_coarse => B_next
          NULLIFY(B_next)
        END IF
      END DO
      CALL B_coarse%delete(); DEALLOCATE(B_coarse)
      IF(oft_env%head_proc)WRITE(*,'(A,I1,A,I1,2A)') &
        'Prolongated B from order=', restart_order, ' -> order=', order, ' via ', TRIM(restart_file)
    ELSE
      CALL xmhd_ML_hcurl_grad%current_level%vec_load(B_vec, TRIM(restart_file), 'B')
      IF(oft_env%head_proc)WRITE(*,'(2A)')'Loaded restart state from ', TRIM(restart_file)
    END IF
    IF(hdf5_field_exist(TRIM(restart_file), 'lam_bs_1d'))THEN
      ALLOCATE(lam_in(0:ns))
      CALL hdf5_read(lam_in, TRIM(restart_file), 'lam_bs_1d')
      IF(enable_bootstrap)state%lam_bs = lam_in
      DEALLOCATE(lam_in)
    END IF
    loaded_rst = .TRUE.
  ELSE
    CALL oft_abort('Requested restart_file does not exist', 'MUG_ncsx_equil', __FILE__)
  END IF
END IF
IF(.NOT.loaded_rst)THEN
  CALL vac_field%setup(1, hcpc, hcpv, ML_hcurl=xmhd_ML_hcurl, ML_h1=xmhd_ML_H1, &
    ML_hcurl_grad=xmhd_ML_hcurl_grad, ML_h1grad=xmhd_ML_H1grad, ML_lagrange=xmhd_ML_lagrange)
  CALL taylor_vacuum(vac_field)
  CALL B_vec%add(0.0_r8, flux, vac_field%hvac(1)%f)
  CALL vac_field%delete()
END IF
!--- Setup persistent 5-field (B, V) xmhd_equil relaxation solver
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
xmhd_si_pre_only = si_pre_only
CALL xmhd_equil_setup(ic_fields)
CALL ic_fields%B%delete(); DEALLOCATE(ic_fields%B)
CALL ic_fields%V%delete(); DEALLOCATE(ic_fields%V)
CALL ic_fields%Ne%delete(); DEALLOCATE(ic_fields%Ne)
CALL ic_fields%Ti%delete(); DEALLOCATE(ic_fields%Ti)
!--- Open history log
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=hist_unit, FILE=TRIM(out_prefix)//'_hist.dat', STATUS='REPLACE')
  WRITE(hist_unit, '(A)') '# iter  t_wall[s]  beta[%]  I_tor[kA]  I_bs_pred[kA]  R_fb_all  R_fb_perp  R_fb_par  R_fb_core  R_fb_edge  R_bs  jdotB_match  Ekin_Eth  dB_rel  iota0  iota_mid  iota_edge  F_qs_rel  F_qs_sax  lits  nlits'
END IF
!--- Initial frozen-B tracer T solve and optional target_beta calibration
B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
CALL equil_solve_tracer_T(xmhd_ML_lagrange, B_fe, T_vec, perp_ratio, T_max, rel_res)
T_fe%u => T_vec; CALL T_fe%setup(xmhd_ML_lagrange%current_level)
CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec)
CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
  p_vec, T_vec, T_max, 0.0_r8, state, 2*order+2)
IF(target_beta > 0.0_r8 .AND. state%beta_avg > 1.0d-12)THEN
  ! Calibrate spec%T0 to match target <beta> accurately
  beta_ratio = target_beta / state%beta_avg
  spec%T0 = spec%T_edge + (spec%T0 - spec%T_edge) * beta_ratio
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec)
  CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
    p_vec, T_vec, T_max, 0.0_r8, state, 2*order+2)
  IF(oft_env%head_proc)WRITE(*,'(A,F9.2,A,F7.4,A)') &
    'Calibrated T0 = ', spec%T0, ' eV -> initial <beta> = ', state%beta_avg*100.0_r8, '%'
END IF
CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete()
!--- If restarting with bootstrap already loaded, project initial lam_mu_vec
IF(enable_bootstrap .AND. loaded_rst)THEN
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
    spec, state=state, lam_mu_vec=lam_mu_vec)
END IF
!--- Initialize optional Anderson Acceleration for outer bootstrap fixed point
aa_mix = bs_omega
IF(aa_beta > 0.0_r8)aa_mix = aa_beta
CALL equil_aa_init(aa_state, ns + 1, aa_depth, beta=aa_mix)
ALLOCATE(lam_prev(0:ns), aa_wts(0:ns))
!--- Outer fixed-point Picard / Anderson loop
lits_cum = 0
nlits_cum = 0
converged = .FALSE.
bs_res = 1.0_r8
dB_rel = 1.0_r8
t_wall = 0.0_r8
dt_curr = dt_relax
DO k = 1, n_outer
  CALL iter_timer%tick()
  !--- Update pressure and (if enabled) bootstrap drive on current flux-surface tracer T
  !--- (T_vec and volume binning are already up-to-date from initialization or end of iter k-1)
  B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
  J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
  T_fe%u => T_vec; CALL T_fe%setup(xmhd_ML_lagrange%current_level)
  IF(enable_bootstrap)THEN
    CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace)
    lam_prev = state%lam_bs
    IF(aa_depth > 0)THEN
      ! Compute raw lam_bs_new without overwriting state%lam_bs, then apply Anderson mixing
      CALL equil_compute_bootstrap(spec, state, omega=0.0_r8, bs_residual=bs_res, taper_edge=taper_edge)
      aa_wts(0) = 0.0_r8
      aa_wts(1:ns) = MAX(state%V(1:ns) - state%V(0:ns-1), 1.0d-12)
      CALL equil_aa_step(aa_state, lam_prev, state%lam_bs_new, aa_wts, state%lam_bs, used_aa=used_aa)
      state%lam_bs(0) = 0.0_r8
    ELSE
      CALL equil_compute_bootstrap(spec, state, omega=bs_omega, bs_residual=bs_res, taper_edge=taper_edge)
      used_aa = .FALSE.
    END IF
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
      spec, p_vec=p_vec, state=state, lam_mu_vec=lam_mu_vec)
  ELSE
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec)
    CALL lam_mu_vec%set(0.0_r8)
    bs_res = 0.0_r8
    used_aa = .FALSE.
  END IF
  CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete()
  !--- Adaptive inexact inner Newton tolerance (slaved to outer residual)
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
  !--- Inner MHD relaxation stage (Backward Euler on 5-field (B, V) with optional SER dt)
  nst = nsteps_inner
  IF(k == 1)nst = nsteps_first
  do_clean = (divclean_freq > 0)
  IF(do_clean)do_clean = (MOD(k, divclean_freq) == 0)
  do_force_pre = (k == 1) .OR. (enable_bootstrap .AND. k <= 3)
  IF(enable_bootstrap)THEN
    CALL xmhd_equil_relax(nst, dt_curr, reset_V, do_clean, B_vec, V_vec, &
      ekin, dB_rel, lits, nlits, p_vec=p_vec, lam_mu_vec=lam_mu_vec, &
      force_pre_update=do_force_pre, verbose=verbose_inner, &
      nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min)
  ELSE
    CALL xmhd_equil_relax(nst, dt_curr, reset_V, do_clean, B_vec, V_vec, &
      ekin, dB_rel, lits, nlits, p_vec=p_vec, &
      force_pre_update=do_force_pre, verbose=verbose_inner, &
      nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min)
  END IF
  !--- Switched-Evolution Relaxation (SER) dt adaptation for next outer iter
  IF(dt_max > dt_relax)THEN
    IF(dt_end < 0.9_r8 * dt_curr)THEN
      dt_curr = MAX(dt_relax * 0.25_r8, dt_end)
    ELSE
      dt_curr = MIN(dt_max, dt_curr * ser_factor)
    END IF
  END IF
  lits_cum  = lits_cum  + lits
  nlits_cum = nlits_cum + nlits
  !--- Post-stage exact diagnostics (refresh T & binning on updated B)
  B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
  J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
  CALL equil_solve_tracer_T(xmhd_ML_lagrange, B_fe, T_vec, perp_ratio, T_max, rel_res)
  T_fe%u => T_vec; CALL T_fe%setup(xmhd_ML_lagrange%current_level)
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec)
  CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
  CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
    p_vec, T_vec, T_max, 0.0_r8, state, 2*order+2)
  CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete()
  ekin_full = REAL(nfp, r8) * ekin
  ekin_eth  = ekin_full / MAX(state%E_th, 1.0d-30)
  t_iter = iter_timer%tock()
  t_wall = t_wall + t_iter
  IF(oft_env%head_proc)THEN
    WRITE(*,'(A,I3,A,F6.1,A,F6.3,A,F7.2,A,F7.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES8.1,A,I4,A,I3)') &
      'Outer ', k, ' [', t_wall, 's] beta=', state%beta_avg*100.0_r8, &
      '% Itor=', state%I_tor_tot*1.0d-3, 'kA Ibs=', state%I_bs_pred*1.0d-3, &
      'kA Rfb=', state%R_fb_all, ' (perp=', state%R_fb_perp, ',par=', state%R_fb_par, &
      ') Rbs=', bs_res, ' dB=', dB_rel, ' Ek/Eth=', ekin_eth, ' dt=', dt_end, ' lits=', lits, ' nl=', nlits
    WRITE(hist_unit, '(I5,F10.2,F9.4,2F11.3,8ES12.4,ES12.4,3F9.5,2ES12.4,2I6)') &
      k, t_wall, state%beta_avg*100.0_r8, state%I_tor_tot*1.0d-3, state%I_bs_pred*1.0d-3, &
      state%R_fb_all, state%R_fb_perp, state%R_fb_par, state%R_fb_core, state%R_fb_edge, &
      bs_res, state%jdotB_match, &
      ekin_eth, dB_rel, state%iota(0), state%iota(ns/2), state%iota(ns), &
      state%F_qs_rel, state%F_qs_sax, lits, nlits
    FLUSH(hist_unit)
  END IF
  !--- Check fixed-point convergence (require at least 3 outer iterations)
  IF(k >= 3)THEN
    converged = (dB_rel < dB_tol)
    IF(fb_tol > 0.0_r8)converged = converged .AND. (state%R_fb_perp < fb_tol)
    IF(enable_bootstrap)converged = converged .AND. (bs_res < bs_tol)
    IF(converged)THEN
      IF(oft_env%head_proc)WRITE(*,'(A,I3,A)')'Converged fixed-point equilibrium in ', k, ' outer iterations!'
      EXIT
    END IF
  END IF
END DO
!--- Final full trace + Poincare + QS + profile table output
B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
T_fe%u => T_vec; CALL T_fe%setup(xmhd_ML_lagrange%current_level)
CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
  poinc_file=TRIM(out_prefix)//'_poinc.dat')
CALL equil_compute_bootstrap(spec, state, omega=0.0_r8, bs_residual=bs_res, taper_edge=taper_edge)
CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
  p_vec, T_vec, T_max, 0.0_r8, state, 2*order+2)
CALL equil_write_profile_table(state, spec, TRIM(out_prefix)//'_prof.dat')
CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete()
!--- Save restart HDF5 state if requested
IF(LEN_TRIM(save_file) > 0)THEN
  CALL xmhd_ML_hcurl_grad%current_level%vec_save(B_vec, TRIM(save_file), 'B', append=.FALSE.)
  CALL xmhd_ML_lagrange%current_level%vec_save(T_vec, TRIM(save_file), 'T', append=.TRUE.)
  CALL xmhd_ML_lagrange%current_level%vec_save(p_vec, TRIM(save_file), 'p', append=.TRUE.)
  CALL oft_mpi_barrier(ierr)
  IF(oft_env%head_proc)CALL hdf5_write(state%lam_bs, TRIM(save_file), 'lam_bs_1d')
  CALL oft_mpi_barrier(ierr)
  IF(oft_env%head_proc)WRITE(*,'(2A)')'Saved converged equilibrium to ', TRIM(save_file)
END IF
!--- Optional XDMF plot dump for PyVista/Matplotlib cross-sections
IF(dump_xdmf)THEN
  CALL plot_file%setup(TRIM(out_prefix)//'_plot')
  CALL mg_mesh%mesh%setup_io(plot_file, order)
  CALL dump_plot_fields(plot_file, mg_mesh%mesh, B_vec, V_vec, p_vec, T_vec, lam_mu_vec)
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
  WRITE(*,'(A,ES11.3,A,ES11.3)')'  E_kin/E_th       = ', ekin_eth, '   dB_rel = ', dB_rel
  WRITE(*,'(A,3F9.5)')'  iota (0,0.5,1)   = ', state%iota(0), state%iota(ns/2), state%iota(ns)
  WRITE(*,'(A,2F9.5,A,I3,A,I3)')'  Mag axis (R0,Z0) = ', state%R_ax0, state%Z_ax0, &
    '   good=', COUNT(state%tr_good), '/', state%ntr
  WRITE(*,'(A,2ES11.3)')'  F_QS (rel, sax)  = ', state%F_qs_rel, state%F_qs_sax
  WRITE(*,'(A)')'======================================================'
END IF
!--- Clean up
CALL equil_aa_delete(aa_state)
DEALLOCATE(lam_prev, aa_wts)
CALL xmhd_equil_cleanup()
CALL B_vec%delete(); DEALLOCATE(B_vec)
CALL V_vec%delete(); DEALLOCATE(V_vec)
CALL T_vec%delete(); DEALLOCATE(T_vec)
CALL p_vec%delete(); DEALLOCATE(p_vec)
CALL lam_mu_vec%delete(); DEALLOCATE(lam_mu_vec)
CALL equil_bs_delete(state)
CALL oft_finalize
CONTAINS
! Save B, J, V, p, T, lam_bs to XDMF plot file on full FE nodes
SUBROUTINE dump_plot_fields(pfile, mesh, Bv, Vv, pv, Tv, lv)
USE oft_mesh_type, ONLY: oft_mesh
USE oft_la_base, ONLY: oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
USE oft_lag_basis, ONLY: oft_scalar_fem, oft_3D_lagrange_cast, lagrange_vector_unpack
USE oft_lag_operators, ONLY: oft_lag_vgetmop, oft_lag_vproject
USE oft_hcurl_grad_operators, ONLY: oft_hcurl_grad_rinterp, oft_hcurl_grad_cinterp
TYPE(xdmf_plot_file), INTENT(inout) :: pfile
CLASS(oft_mesh), INTENT(inout) :: mesh
CLASS(oft_vector), TARGET, INTENT(inout) :: Bv, Vv, pv, Tv, lv
CLASS(oft_scalar_fem), POINTER :: lag_rep
CLASS(oft_matrix), POINTER :: vmop
CLASS(oft_solver), POINTER :: lminv
CLASS(oft_vector), POINTER :: ap, bp
REAL(r8), TARGET, ALLOCATABLE :: bvout(:,:)
REAL(r8), POINTER :: vals(:)
TYPE(oft_hcurl_grad_rinterp) :: bi
TYPE(oft_hcurl_grad_cinterp) :: ji
IF(.NOT.oft_3D_lagrange_cast(lag_rep, xmhd_ML_lagrange%current_level)) &
  CALL oft_abort('Invalid Lagrange FE', 'dump_plot_fields', __FILE__)
NULLIFY(vmop, lminv, ap, bp, vals)
ALLOCATE(bvout(3, lag_rep%ne))
!--- Scalars: p [Pa], T, lam_bs [A/(T*m^2)]
CALL pv%get_local(vals)
CALL mesh%save_vertex_scalar(vals, pfile, 'p')
CALL Tv%get_local(vals)
CALL mesh%save_vertex_scalar(vals, pfile, 'T')
CALL lv%get_local(vals)
vals = vals / mu0
CALL mesh%save_vertex_scalar(vals, pfile, 'lam_bs')
DEALLOCATE(vals)
!--- Velocity V [m/s]
vals => bvout(1,:); CALL Vv%get_local(vals, 1)
vals => bvout(2,:); CALL Vv%get_local(vals, 2)
vals => bvout(3,:); CALL Vv%get_local(vals, 3)
CALL lagrange_vector_unpack(lag_rep, bvout)
CALL mesh%save_vertex_vector(bvout, pfile, 'V')
!--- Project B [T] and J [A/m^2] onto vector Lagrange
CALL oft_lag_vgetmop(xmhd_ML_vlagrange%current_level, vmop, 'none')
CALL create_cg_solver(lminv)
lminv%A => vmop
lminv%its = -3
lminv%pm = .FALSE.
CALL create_diag_pre(lminv%pre)
CALL xmhd_ML_vlagrange%vec_create(ap)
CALL xmhd_ML_vlagrange%vec_create(bp)
! B [T]
bi%u => Bv; CALL bi%setup(xmhd_ML_hcurl_grad%current_level)
CALL oft_lag_vproject(lag_rep, bi, bp)
CALL ap%set(0.0_r8)
CALL lminv%apply(ap, bp)
vals => bvout(1,:); CALL ap%get_local(vals, 1)
vals => bvout(2,:); CALL ap%get_local(vals, 2)
vals => bvout(3,:); CALL ap%get_local(vals, 3)
CALL lagrange_vector_unpack(lag_rep, bvout)
CALL mesh%save_vertex_vector(bvout, pfile, 'B')
CALL bi%delete()
! J [A/m^2]
ji%u => Bv; CALL ji%setup(xmhd_ML_hcurl_grad%current_level)
CALL oft_lag_vproject(lag_rep, ji, bp)
CALL ap%set(0.0_r8)
CALL lminv%apply(ap, bp)
vals => bvout(1,:); CALL ap%get_local(vals, 1)
vals => bvout(2,:); CALL ap%get_local(vals, 2)
vals => bvout(3,:); CALL ap%get_local(vals, 3)
CALL lagrange_vector_unpack(lag_rep, bvout)
bvout = bvout / mu0
CALL mesh%save_vertex_vector(bvout, pfile, 'J')
CALL ji%delete()
!--- Clean up
CALL lminv%delete(.TRUE.); DEALLOCATE(lminv)
CALL vmop%delete(); DEALLOCATE(vmop)
CALL ap%delete(); DEALLOCATE(ap)
CALL bp%delete(); DEALLOCATE(bp)
DEALLOCATE(bvout)
END SUBROUTINE dump_plot_fields
END PROGRAM MUG_ncsx_equil
