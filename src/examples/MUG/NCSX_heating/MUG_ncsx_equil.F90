!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Self-consistent 3D MHD fixed-point equilibrium solver for NCSX (Stage A: J_bs=0,
! Stage B: self-consistent Redl-Landreman bootstrap current) using the streamlined
! 5-field (B, V) Backward Euler relaxation module (xmhd_equil) + flux-surface
! marker T (oft_lag_getpdop) + parallel periodic field-line tracing (xmhd_equil_diag).
!---------------------------------------------------------------------------------
PROGRAM MUG_ncsx_equil
USE oft_base
USE oft_io, ONLY: hdf5_create_file, hdf5_write, hdf5_read, hdf5_field_exist, &
  xdmf_plot_file, oft_file_exist
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_vector_ptr
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp, oft_lag_vrinterp
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, oft_hcurl_grad_rinterp, &
  oft_hcurl_grad_cinterp, hcurl_grad_getmop
USE taylor, ONLY: taylor_vacuum, oft_taylor_ifield
USE mhd_utils, ONLY: mu0
USE xmhd_equil, ONLY: xmhd_sub_fields, xmhd_ML_lagrange, xmhd_ML_vlagrange, &
  xmhd_ML_H1, xmhd_ML_H1grad, xmhd_ML_hcurl, xmhd_ML_hcurl_grad, &
  xmhd_taxis, xmhd_minlev, xmhd_bnorm_force, den_scale, xmhd_si_pre_only, &
  xmhd_equil_setup, xmhd_equil_relax, xmhd_equil_cleanup, xmhd_equil_get_eta, &
  xmhd_equil_export_gpu_mats, xmhd_equil_tangent_setup, xmhd_equil_tangent_solve, &
  xmhd_equil_tangent_cleanup
USE xmhd_equil_diag, ONLY: equil_profile_spec, equil_bs_state, equil_bs_init, &
  equil_bs_delete, equil_solve_marker_T, equil_calibrate_transport_p, equil_solve_transport_p, &
  equil_project_profiles, equil_l2_project, equil_volume_binning, &
  equil_trace_surfaces, equil_detect_lcfs, equil_compute_bootstrap, equil_eval_diagnostics, &
  equil_write_profile_table, equil_write_boozer_bc, equil_dump_poloidal_grid, equil_dump_b3d_grid, &
  equil_load_ext_lam, equil_load_ext_p, &
  equil_aa_state, equil_aa_init, equil_aa_step, equil_aa_delete, &
  equil_dp_tan_state, equil_dp_tan_setup, equil_dp_tan_apply, equil_dp_tan_delete, &
  equil_eval_pdop_rhs, equil_solve_fixed_p, equil_solve_kperp_matched_p
USE xmhd_freeb, ONLY: freeb_state, freeb_init_vacuum, freeb_level2_update, &
  freeb_project_eta, freeb_add_tokamak_seed, freeb_add_tok2d, freeb_init_vmec3d, freeb_delete
IMPLICIT NONE
!--- Runtime options
INTEGER(i4) :: order = 2
INTEGER(i4) :: marker_order = 0   ! Optional decoupled scalar marker FE order (0 -> match order; e.g. 4 with order=3)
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
INTEGER(i4) :: freeb_mode = 0     ! 0=fixed-boundary, 1=Level-1 expanded shell, 2=Level-2 open Biot-Savart+harmonic lift
INTEGER(i4) :: freeb_start_iter = 1 ! First outer iter for Level-2 boundary update
REAL(r8) :: flux = 0.5_r8
REAL(r8) :: vac_R0 = 1.5_r8
REAL(r8) :: vac_Z0 = 0.0_r8
REAL(r8) :: R0_B0_tf = 0.0_r8     ! Optional axisymmetric TF R0*B0 [T*m] in freeb_mode > 0
REAL(r8) :: eta_vac_ratio = 10.0_r8 ! SOL/vacuum resistivity multiplier eta_vac/eta_plasma
REAL(r8) :: freeb_omega = 0.5_r8  ! Under-relaxation for Level-2 boundary B_n and harmonic circulation
REAL(r8) :: freeb_init_lcfs_s = 0.85_r8 ! Fallback initial s_lcfs before closed surfaces form
REAL(r8) :: freeb_fix_lcfs_s = -1.0_r8  ! Optional fixed s_lcfs override (<0 = dynamic detection)
REAL(r8) :: freeb_seed_Ip = 0.0_r8      ! Optional initial Bennett seed Ip [A] for tokamak startup
REAL(r8) :: freeb_seed_R = 1.50_r8      ! Seed center major radius [m]
REAL(r8) :: freeb_seed_a = 0.30_r8      ! Seed Bennett core radius [m]
REAL(r8) :: trace_phi_frac = 0.0_r8     ! Launch toroidal plane fraction of period (0.0=phi=0, 0.5=pi/nfp)
REAL(r8) :: extra_chord_phi_frac = -1.0_r8 ! Optional 2nd continuous midplane chord plane fraction (e.g. 0.5 for Bullet phi=60deg)
REAL(r8) :: s_taper_p = 0.95_r8
REAL(r8) :: n0 = 5.0d19
REAL(r8) :: n_edge = 1.0d19
REAL(r8) :: T0 = 1.5d3
REAL(r8) :: T_edge = 20.0_r8
REAL(r8) :: Zeff = 1.0_r8
REAL(r8) :: Zion = 1.0_r8
REAL(r8) :: alpha_T = 0.8_r8
REAL(r8) :: target_beta = -1.0_r8 ! If >0, automatically rescale T0 to hit target <beta> (fraction, e.g. 0.01 = 1%)
REAL(r8) :: target_Itor = 0.0_r8  ! If /=0 with ext_lam_file, rescale lam_bs to hold int(lam dPhi_t)=target_Itor [A]
REAL(r8) :: target_Eth  = 0.0_r8  ! If >0 with ext_p_file, rescale p_ext to hold stored energy E_th=target_Eth [J]
REAL(r8) :: ext_lam_scale = 1.0_r8 ! Scale factor for ext_lam_file (also adds fixed core inductive drive when enable_bootstrap=T)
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
LOGICAL :: freeze_lam_bs = .FALSE.
LOGICAL :: helical_bs_flatten = .FALSE.
REAL(r8) :: helical_bs_cut = 0.5_r8
REAL(r8) :: cd_I_target = 0.0_r8  ! Optional prescribed Gaussian RF/ECCD driven current I_CD [A] (signed along +phi)
REAL(r8) :: cd_s0 = 0.25_r8       ! Gaussian RF/ECCD center in s_psi in [0,1]
REAL(r8) :: cd_sigma = 0.08_r8    ! Gaussian RF/ECCD width in s_psi
LOGICAL :: marker_use_mg = .FALSE. ! Use hierarchical p-MG preconditioner in equil_solve_marker_T
REAL(r8) :: marker_core_cut = 0.0_r8 ! Optional core-localized 2nd-pass marker source cutoff in (0,1)
LOGICAL :: export_gpu_mats = .FALSE. ! Export single-rank J_BB and S_V CSR matrices to HDF5
LOGICAL :: eval_j_proj = .FALSE.   ! Evaluate L2-projected continuous current & weak-form momentum residual
LOGICAL :: fix_Ip_target = .FALSE. ! Closed-loop inductive drive scaling to hold actual I_tor == target_Itor
REAL(r8) :: ip_ctrl_omega = 0.6_r8 ! Damping gain for closed-loop fix_Ip_target controller
LOGICAL :: use_psi_profile = .FALSE.
LOGICAL :: ext_prof_on_psi = .FALSE.
LOGICAL :: write_boozer = .FALSE.
LOGICAL :: booz_stel_sym = .TRUE.
LOGICAL :: booz_hanning = .TRUE.
LOGICAL :: write_poinc = .TRUE.
LOGICAL :: write_poinc_p = .FALSE.
LOGICAL :: dump_pol_grid = .FALSE.
INTEGER(i4) :: pol_grid_nr = 250
INTEGER(i4) :: pol_grid_nz = 250
INTEGER(i4) :: dump_b3d_nphi = 0
INTEGER(i4) :: b3d_nr = 64
INTEGER(i4) :: b3d_nz = 64
REAL(r8) :: b3d_bounds(4) = (/4.4_r8, 6.45_r8, -1.05_r8, 1.05_r8/)
LOGICAL :: taper_edge = .FALSE.
LOGICAL :: taper_p_edge = .FALSE.
LOGICAL :: reset_V = .FALSE.
LOGICAL :: inexact_nl = .FALSE.
LOGICAL :: si_pre_only = .FALSE.
LOGICAL :: verbose_inner = .FALSE.
LOGICAL :: dump_xdmf = .TRUE.
LOGICAL :: pm = .FALSE.
CHARACTER(LEN=256) :: out_prefix = 'ncsx_eq'
CHARACTER(LEN=256) :: restart_file = ''
CHARACTER(LEN=256) :: save_file = ''
CHARACTER(LEN=256) :: ext_lam_file = ''
CHARACTER(LEN=256) :: ext_p_file = ''
CHARACTER(LEN=256) :: coils_file = ''
CHARACTER(LEN=256) :: tok2d_init_file = ''         ! Optional 2D TokaMaker (dBR, dBphi, dBZ) plasma-field init
CHARACTER(LEN=256) :: vmec_init_file = ''          ! Optional 3D VMEC (BR, Bphi, BZ) binary grid init (fixed-bdy)
CHARACTER(LEN=256) :: compare_b_file = ''          ! Optional HDF5 checkpoint to compute exact 3D L2 ||B - B_ref||/||B_ref||
CHARACTER(LEN=256) :: compare_vmec_file = ''       ! Optional 3D VMEC binary grid to compute exact 3D L2 ||B - B_VMEC||/||B_VMEC||
REAL(r8) :: exact_launch_r(8) = 0.0_r8             ! Optional exact midplane launch radii R [m] for zero-quantization Poincare
CHARACTER(LEN=32)  :: profile_mode = 'kperp_matched' ! 'kperp_matched' (default), 'direct_transport', 'standard'/'marker_lcfs', 'transport_target', or 'fixed_conduction'
CHARACTER(LEN=256) :: transport_src_file = ''      ! Optional pre-calibrated smooth transport source file (SP-5)
INTEGER(i4) :: kperp_n_passes = 5                  ! Calibration passes for kperp_matched (ignored if kperp_direct_transport=T)
REAL(r8) :: kperp_min_fac = 0.02_r8                ! Lower clamp alpha_min (fixed_aniso) or kperp_min/perp_ratio on nested surfaces
REAL(r8) :: kperp_max_fac = 100.0_r8               ! Upper clamp alpha_max (fixed_aniso) or kperp_max/perp_ratio on nested surfaces
REAL(r8) :: kperp_env_hw = 0.06_r8                 ! Local upper-envelope half-window in s_Phi for gradient bridging
LOGICAL :: kperp_hold_p0 = .FALSE.                 ! Default F: floating gradient-matched p0 (set T to hold core peak near p_ref(0))
LOGICAL :: kperp_uniform_q = .TRUE.                ! Default T: uniform nested heating source Q (zero in islands & SOL)
LOGICAL :: kperp_lcfs_clamp = .TRUE.               ! Default T: volumetric SPD p=0 clamp past traced T_LCFS (auto F if mask_sol=T)
LOGICAL :: kperp_mask_islands = .TRUE.             ! Default T (calibrated) / F (direct_transport): elevate alpha/kperp in traced islands
LOGICAL :: kperp_mask_sol = .FALSE.                ! Alternative SOL-masking mode: elevate kperp in SOL instead of LCFS clamp
LOGICAL :: kperp_direct_transport = .FALSE.        ! Direct single-pass 3D SPD transport solve (no calibration loop)
LOGICAL :: kperp_fixed_aniso = .TRUE.              ! Default T: scale BOTH kpar and kperp by alpha(s_Phi) at strictly fixed anisotropy 1/perp_ratio
LOGICAL :: adaptive_nl_tol = .TRUE.                ! Default T: loosen inner Newton tol on early outer iters, exact nl_tol on final 2 iters
REAL(r8) :: kperp_mask_max = 5.0d-5                ! Max kperp in masked island/SOL bands (keeps kpar/kperp >= 2e4)
REAL(r8) :: kperp_omega = 0.5_r8                   ! Outer-iteration log-space under-relaxation on kperp(s_Phi)
CHARACTER(LEN=256) :: kperp_prof_file = ''         ! Optional 2-col (s_Phi, kperp/kpar) table for direct transport mode
CHARACTER(LEN=256) :: q_prof_file = ''             ! Optional 2-col (s_Phi, Q) heating table for kperp_matched / direct transport
!--- Optional ECCD linear tangent sensitivity scan controls (ET-1..ET-3; all default off)
LOGICAL :: run_eccd_tangent = .FALSE.
INTEGER(i4) :: tan_n_basis = 1
INTEGER(i4) :: tan_max_outer = 10
LOGICAL :: tan_couple_dp = .TRUE.
LOGICAL :: tan_couple_dlam = .TRUE.
LOGICAL :: tan_fixed_source = .FALSE.
LOGICAL :: tan_save_frozen = .FALSE.
LOGICAL :: tan_trace_basis = .TRUE.
REAL(r8) :: tan_outer_rtol = 1.0d-4
REAL(r8) :: tan_s0(16) = 0.45_r8
REAL(r8) :: tan_sigma(16) = 0.08_r8
REAL(r8) :: tan_dI_kA(16) = 5.0_r8
CHARACTER(LEN=256) :: tan_combo_file = ''
NAMELIST/ncsx_equil_options/order,marker_order,minlev,restart_order,nfp,qs_N,ns,ntr,nfp_trace,booz_mmax,booz_nmax, &
  prof_type,n_outer,nsteps_inner,nsteps_first,divclean_freq,aa_depth,freeb_mode,freeb_start_iter, &
  flux,vac_R0,vac_Z0,R0_B0_tf,eta_vac_ratio,freeb_omega,freeb_init_lcfs_s,freeb_fix_lcfs_s, &
  freeb_seed_Ip,freeb_seed_R,freeb_seed_a,trace_phi_frac,extra_chord_phi_frac,s_taper_p, &
  n0,n_edge,T0,T_edge,Zeff,Zion,alpha_T,target_beta,target_Itor,target_Eth,ext_lam_scale,perp_ratio,dt_relax,dt_max,ser_factor, &
  bs_omega,aa_beta,nl_tol_max,nl_tol_min,si_min,fb_tol,bs_tol,dB_tol, &
  enable_bootstrap,freeze_lam_bs,helical_bs_flatten,helical_bs_cut,cd_I_target,cd_s0,cd_sigma, &
  marker_use_mg,marker_core_cut,export_gpu_mats,eval_j_proj,fix_Ip_target,ip_ctrl_omega,use_psi_profile,ext_prof_on_psi,write_boozer,booz_stel_sym,booz_hanning,write_poinc,write_poinc_p,dump_pol_grid,pol_grid_nr,pol_grid_nz,dump_b3d_nphi,b3d_nr,b3d_nz,b3d_bounds, &
  taper_edge,taper_p_edge,reset_V,inexact_nl,si_pre_only,verbose_inner,dump_xdmf,pm, &
  out_prefix,restart_file,save_file,ext_lam_file,ext_p_file,coils_file,tok2d_init_file,vmec_init_file,compare_b_file,compare_vmec_file,exact_launch_r,profile_mode,transport_src_file,kperp_n_passes,kperp_min_fac,kperp_max_fac,kperp_env_hw,kperp_hold_p0,kperp_mask_sol,kperp_lcfs_clamp,kperp_mask_islands,kperp_uniform_q,kperp_direct_transport,kperp_fixed_aniso,adaptive_nl_tol,kperp_mask_max,kperp_omega,kperp_prof_file,q_prof_file, &
  run_eccd_tangent,tan_n_basis,tan_max_outer,tan_couple_dp,tan_couple_dlam,tan_fixed_source, &
  tan_save_frozen,tan_trace_basis,tan_outer_rtol,tan_s0,tan_sigma,tan_dI_kA,tan_combo_file
!--- Local objects
INTEGER(i4) :: ierr, io_unit, hist_unit, k, j, idx_p, nst, lits, nlits, lits_cum, nlits_cum, lits_prev, nlits_prev, nfp_tr_k
INTEGER(i4) :: fe_minlev, h1_minlev, lag_minlev, lev, tr_its, n_ex_launch, t_order, t_qord
REAL(r8) :: T_max, rel_res, bs_res, ekin, dB_rel, t_wall, t_iter, beta_ratio, t_tr_one
REAL(r8) :: ekin_full, ekin_eth, dt_curr, dt_end, nl_tol_stage, outer_err, aa_mix
REAL(r8) :: s_lcfs_val, dBn_rel, alpha_img, phi_launch_rad, lam_avg_ext, lam_scale_it, p_avg_ext, p_scale_e
REAL(r8) :: lam_scale_curr, p_scale_curr, eth_orig, s_mid, w_p, p_mid, cd_int, cd_s_loc
REAL(r8) :: ip_corr, alpha_ol, dI_ip, I_ind_est
REAL(r8) :: t_marker_tot, t_relax_tot, t_freeb_tot, t_trace_tot, t_diag_tot
REAL(r8) :: t_setup_tot, t_topo_tr_tot, t_p_solve_tot, t_boot_bin_tot
REAL(r8) :: t_loop_diag_tot, t_post_poinc_tot, t_post_chord_tot, t_post_eval_io_tot
REAL(r8) :: t_prod_tot, t_nonprod_tot
REAL(r8) :: tr_T_scale, tr_s_edge, tr_q_coef(4), tr_fit_err, tr_p_res
REAL(r8) :: kperp_persist(0:300), w_nested_persist(0:300), s_stoch_persist
REAL(r8), ALLOCATABLE :: lam_in(:), lam_prev(:), lam_ext_orig(:), p_ext_orig(:), aa_wts(:)
LOGICAL :: do_clean, do_force_pre, converged, loaded_rst, do_prolong, used_aa, use_eta_vec, has_cd, use_transport_target, use_fixed_cond, use_kperp_matched, use_decoupled_T, use_kperp_hybrid, topo_fresh
LOGICAL :: user_mask_isl_t, user_mask_isl_f, user_lcfs_t, user_lcfs_f
TYPE(multigrid_mesh), TARGET :: mg_mesh
TYPE(oft_ml_fem_type), POINTER :: ML_lag_T
TYPE(oft_taylor_ifield) :: vac_field
TYPE(xmhd_sub_fields) :: ic_fields
CLASS(oft_vector), POINTER :: B_vec, B_coarse, B_next, V_vec, T_vec, p_vec, p_T_vec, T_mhd_vec, lam_mu_vec, eta_vec, p_rhs_fixed
TYPE(oft_hcurl_grad_rinterp), TARGET :: B_fe
TYPE(oft_hcurl_grad_cinterp), TARGET :: J_fe
TYPE(oft_lag_rinterp), TARGET :: T_fe, p_fe, p_T_fe
TYPE(equil_profile_spec) :: spec
TYPE(equil_bs_state) :: state, state_ex
TYPE(equil_aa_state) :: aa_state
TYPE(freeb_state) :: fb_state
TYPE(oft_timer) :: tot_timer, iter_timer, sub_timer, stage_timer
TYPE(xdmf_plot_file) :: plot_file
REAL(r8) :: hcpc(3,1), hcpv(3,1)
!---
CALL oft_init
OPEN(NEWUNIT=io_unit, FILE=oft_env%ifile)
kperp_mask_islands = .FALSE.
kperp_lcfs_clamp = .FALSE.
READ(io_unit, ncsx_equil_options, IOSTAT=ierr)
IF(ierr /= 0)CALL oft_abort('Error reading ncsx_equil_options', 'MUG_ncsx_equil', __FILE__)
user_mask_isl_t = kperp_mask_islands
user_lcfs_t = kperp_lcfs_clamp
REWIND(io_unit)
kperp_mask_islands = .TRUE.
kperp_lcfs_clamp = .TRUE.
READ(io_unit, ncsx_equil_options, IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr /= 0)CALL oft_abort('Error reading ncsx_equil_options', 'MUG_ncsx_equil', __FILE__)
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
oft_env%pm = pm
CALL tot_timer%tick()
CALL stage_timer%tick()
t_setup_tot = 0.0_r8; t_marker_tot = 0.0_r8; t_topo_tr_tot = 0.0_r8
t_p_solve_tot = 0.0_r8; t_boot_bin_tot = 0.0_r8; t_relax_tot = 0.0_r8; t_freeb_tot = 0.0_r8
t_loop_diag_tot = 0.0_r8; t_post_poinc_tot = 0.0_r8; t_post_chord_tot = 0.0_r8; t_post_eval_io_tot = 0.0_r8
t_trace_tot = 0.0_r8; t_diag_tot = 0.0_r8
topo_fresh = .FALSE.
!--- Setup mesh and FE spaces
CALL multigrid_construct(mg_mesh)
IF(.NOT.mg_mesh%mesh%periodic%revolved)CALL oft_abort('Mesh is not rotationally periodic', &
  'MUG_ncsx_equil', __FILE__)
do_prolong = (LEN_TRIM(restart_file) > 0) .AND. (restart_order > 0) .AND. (restart_order < order)
fe_minlev = minlev
h1_minlev = minlev
lag_minlev = minlev
IF(do_prolong)THEN
  fe_minlev = mg_mesh%mgdim + restart_order - 1
  h1_minlev = fe_minlev + 1
END IF
IF(marker_use_mg .AND. order > 1)THEN
  IF(lag_minlev < 0 .OR. lag_minlev > mg_mesh%mgdim)lag_minlev = mg_mesh%mgdim
END IF
ALLOCATE(xmhd_ML_lagrange, xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh, order, xmhd_ML_lagrange, ML_vlag_obj=xmhd_ML_vlagrange, minlev=lag_minlev)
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
!--- Optional decoupled scalar Lagrange FE space for high-order marker T (e.g. p_T=4 with p=3 MHD)
t_order = order
IF(marker_order > 0)t_order = marker_order
use_decoupled_T = (t_order /= order)
t_qord = MIN(MAX(2_i4 * order + 2_i4, 2_i4 * t_order + 2_i4), 10_i4)
NULLIFY(ML_lag_T, p_T_vec, T_mhd_vec)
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
!--- Allocate working vectors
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
      IF(hdf5_field_exist(TRIM(restart_file), 'V_x') .AND. (.NOT.reset_V))THEN
        CALL xmhd_ML_vlagrange%current_level%vec_load(V_vec, TRIM(restart_file), 'V')
      END IF
      IF(oft_env%head_proc)WRITE(*,'(2A)')'Loaded restart state from ', TRIM(restart_file)
    END IF
    IF(hdf5_field_exist(TRIM(restart_file), 'lam_bs_1d'))THEN
      ALLOCATE(lam_in(0:ns))
      CALL hdf5_read(lam_in, TRIM(restart_file), 'lam_bs_1d')
      IF(enable_bootstrap .OR. freeze_lam_bs)state%lam_bs = lam_in
      DEALLOCATE(lam_in)
    END IF
    loaded_rst = .TRUE.
  ELSE
    CALL oft_abort('Requested restart_file does not exist', 'MUG_ncsx_equil', __FILE__)
  END IF
END IF
ALLOCATE(lam_ext_orig(0:ns))
lam_ext_orig = 0.0_r8
lam_avg_ext = 0.0_r8
IF(LEN_TRIM(ext_lam_file) > 0)THEN
  CALL equil_load_ext_lam(TRIM(ext_lam_file), state)
  lam_ext_orig = state%lam_bs
  IF(enable_bootstrap)state%lam_bs = 0.0_r8
  ! Trapezoidal average int_0^1 lam_ext(s) ds for optional constant-Itor rescaling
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
IF(freeb_mode > 0)THEN
  CALL freeb_init_vacuum(fb_state, mg_mesh, xmhd_ML_hcurl, xmhd_ML_H1, &
    xmhd_ML_hcurl_grad, xmhd_ML_H1grad, xmhd_ML_lagrange, B_vec, nfp, &
    vac_R0, vac_Z0, TRIM(coils_file), R0_B0_tf, populate_B=(.NOT.loaded_rst), taxis=1)
  IF((.NOT.loaded_rst) .AND. LEN_TRIM(tok2d_init_file) > 0)THEN
    CALL freeb_add_tok2d(fb_state, mg_mesh, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
      B_vec, TRIM(tok2d_init_file), keep_coil_bn=(freeb_mode == 1))
  ELSE IF((.NOT.loaded_rst) .AND. ABS(freeb_seed_Ip) > 1.0_r8)THEN
    CALL freeb_add_tokamak_seed(fb_state, mg_mesh, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
      B_vec, freeb_seed_R, vac_Z0, freeb_seed_a, freeb_seed_Ip)
  END IF
ELSE IF(.NOT.loaded_rst)THEN
  IF(LEN_TRIM(vmec_init_file) > 0)THEN
    CALL freeb_init_vmec3d(mg_mesh, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
      B_vec, TRIM(vmec_init_file), taxis=1)
  ELSE
    ! In hcurl_grad_mc, jump disk radius is 1/|hcpv|; keep |hcpv| small enough to span full phi=0 section
    hcpc(:,1) = (/ vac_Z0, vac_R0, 0.0_r8 /)
    hcpv(:,1) = (/ 0.0_r8, 0.0_r8, 0.5_r8 / MAX(vac_R0, 1.0_r8) /)
    CALL vac_field%setup(1, hcpc, hcpv, ML_hcurl=xmhd_ML_hcurl, ML_h1=xmhd_ML_H1, &
      ML_hcurl_grad=xmhd_ML_hcurl_grad, ML_h1grad=xmhd_ML_H1grad, ML_lagrange=xmhd_ML_lagrange)
    CALL taylor_vacuum(vac_field)
    CALL B_vec%add(0.0_r8, flux, vac_field%hvac(1)%f)
    CALL vac_field%delete()
  END IF
END IF
!--- Setup persistent 5-field (B, V) xmhd_equil relaxation solver (needed if n_outer > 0 or tangent basis scan)
IF(n_outer > 0 .OR. (run_eccd_tangent .AND. LEN_TRIM(tan_combo_file) == 0))THEN
  CALL xmhd_ML_hcurl_grad%vec_create(ic_fields%B)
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
  IF(freeb_mode > 0)xmhd_bnorm_force = .FALSE.
  CALL xmhd_equil_setup(ic_fields)
  IF(export_gpu_mats)CALL xmhd_equil_export_gpu_mats(TRIM(out_prefix))
  CALL ic_fields%B%delete(); DEALLOCATE(ic_fields%B)
  CALL ic_fields%V%delete(); DEALLOCATE(ic_fields%V)
  CALL ic_fields%Ne%delete(); DEALLOCATE(ic_fields%Ne)
  CALL ic_fields%Ti%delete(); DEALLOCATE(ic_fields%Ti)
END IF
!--- Open history log
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=hist_unit, FILE=TRIM(out_prefix)//'_hist.dat', STATUS='REPLACE')
  WRITE(hist_unit, '(A)') '# iter  t_wall[s]  beta[%]  I_tor[kA]  I_bs_pred[kA]  R_fb_all  R_fb_perp  R_fb_par  R_fb_core  R_fb_edge  R_bs  jdotB_match  Ekin_Eth  dB_rel  iota0  iota_mid  iota_edge  F_qs_rel  F_qs_sax  lits  nlits'
END IF
t_setup_tot = stage_timer%tock()
!--- Initial frozen-B marker T solve, volume binning (for s_psi), and optional target_beta calibration
B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
CALL sub_timer%tick()
CALL equil_solve_marker_T(ML_lag_T, B_fe, T_vec, perp_ratio, T_max, rel_res, &
  use_mg=(marker_use_mg .AND. (.NOT.use_decoupled_T)), cg_its_out=tr_its, core_cut=marker_core_cut)
t_tr_one = sub_timer%tock()
t_marker_tot = t_marker_tot + t_tr_one
IF(oft_env%head_proc)WRITE(*,'(A,I1,A,L1,A,I5,A,ES10.2,A,F7.3,A)') &
  'Initial marker T solve (p_T=', t_order, ', mg=', (marker_use_mg .AND. (.NOT.use_decoupled_T)), '): its=', tr_its, &
  '  rel_res=', rel_res, '  time=', t_tr_one, 's'
T_fe%u => T_vec; CALL T_fe%setup(ML_lag_T%current_level)
use_transport_target = (TRIM(profile_mode) == 'transport_target')
use_fixed_cond = (TRIM(profile_mode) == 'fixed_conduction')
use_kperp_matched = (TRIM(profile_mode) == 'kperp_matched')
NULLIFY(p_rhs_fixed)
tr_T_scale = T_max; tr_s_edge = 1.0_r8; tr_q_coef = 0.0_r8; tr_fit_err = 0.0_r8
IF(use_fixed_cond)THEN
  CALL xmhd_ML_lagrange%vec_create(p_rhs_fixed)
  CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
  IF(LEN_TRIM(transport_src_file) > 0)THEN
    CALL xmhd_ML_lagrange%current_level%vec_load(p_rhs_fixed, TRIM(transport_src_file), 'bQ')
    OPEN(NEWUNIT=io_unit, FILE=TRIM(transport_src_file)//'.meta', STATUS='OLD')
    READ(io_unit, *) tr_T_scale, tr_s_edge
    READ(io_unit, *) state%s_grid(0:ns)
    READ(io_unit, *) state%s_psi(0:ns)
    CLOSE(io_unit)
    state%s_lcfs = tr_s_edge
    CALL equil_solve_fixed_p(xmhd_ML_lagrange, B_fe, p_rhs_fixed, p_vec, perp_ratio, tr_p_res)
    IF(oft_env%head_proc)WRITE(*,'(A,ES11.4,A,ES10.2)') &
      'Loaded fixed_conduction bQ: T_scale=', tr_T_scale, '  p_res=', tr_p_res
  ELSE
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec, state=state)
    tr_T_scale = T_max
    tr_s_edge = state%s_lcfs
    CALL equil_eval_pdop_rhs(xmhd_ML_lagrange, B_fe, p_vec, perp_ratio, p_rhs_fixed)
    CALL xmhd_ML_lagrange%current_level%vec_save(p_rhs_fixed, TRIM(out_prefix)//'_bQ.h5', 'bQ', append=.FALSE.)
    IF(oft_env%head_proc)THEN
      OPEN(NEWUNIT=io_unit, FILE=TRIM(out_prefix)//'_bQ.h5.meta', STATUS='REPLACE')
      WRITE(io_unit, '(2ES22.14)') tr_T_scale, tr_s_edge
      WRITE(io_unit, '(1000ES22.14)') state%s_grid(0:ns)
      WRITE(io_unit, '(1000ES22.14)') state%s_psi(0:ns)
      CLOSE(io_unit)
      WRITE(*,'(A,ES11.4,A,F7.4)') 'Saved exact fixed_conduction bQ: T_scale=', tr_T_scale, '  s_edge=', tr_s_edge
    END IF
  END IF
ELSE IF(use_transport_target .AND. LEN_TRIM(transport_src_file) > 0)THEN
  ! Load pre-calibrated smooth transport source (zero discrete s_lcfs detection!)
  OPEN(NEWUNIT=io_unit, FILE=TRIM(transport_src_file), STATUS='OLD')
  READ(io_unit, *) tr_T_scale, tr_s_edge
  READ(io_unit, *) tr_q_coef(1:4)
  READ(io_unit, *) state%s_grid(0:ns)
  READ(io_unit, *) state%s_psi(0:ns)
  CLOSE(io_unit)
  state%s_lcfs = tr_s_edge
  IF(ABS(cd_I_target) > 1.0_r8 .OR. (fix_Ip_target .AND. ABS(target_Itor) > 1.0_r8 .AND. LEN_TRIM(ext_lam_file) > 0))THEN
    CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
  END IF
  CALL equil_solve_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
    tr_T_scale, tr_q_coef, tr_p_res)
  IF(oft_env%head_proc)WRITE(*,'(A,ES11.4,A,F7.4,A,4ES11.3)') &
    'Loaded SP-5 transport_target: T_scale=', tr_T_scale, '  s_edge=', tr_s_edge, '  q_coef=', tr_q_coef
ELSE
  topo_fresh = .FALSE.
  IF(freeb_mode > 0)THEN
    IF(freeb_fix_lcfs_s > 0.0_r8)THEN
      state%s_lcfs = freeb_fix_lcfs_s
    ELSE
      CALL stage_timer%tick()
      CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
        phi_launch=phi_launch_rad)
      topo_fresh = .TRUE.
      t_topo_tr_tot = t_topo_tr_tot + stage_timer%tock()
      CALL stage_timer%tick()
      CALL equil_detect_lcfs(state, s_lcfs_val, omega_lcfs=1.0_r8, s_lcfs_fallback=freeb_init_lcfs_s)
      t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
    END IF
    IF(oft_env%head_proc)WRITE(*,'(A,F7.4,A,I3,A,I3)') &
      'Free-boundary initial LCFS: s_lcfs=', state%s_lcfs, '  good=', COUNT(state%tr_good), '/', state%ntr
  END IF
  CALL stage_timer%tick()
  CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, t_qord)
  t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
  kperp_persist = -1.0_r8
  w_nested_persist = -1.0_r8
  s_stoch_persist = -1.0_r8
  use_kperp_hybrid = kperp_mask_sol .OR. kperp_lcfs_clamp .OR. kperp_mask_islands .OR. kperp_uniform_q
  IF(use_kperp_matched)THEN
    IF(use_kperp_hybrid .AND. (.NOT. topo_fresh))THEN
      CALL stage_timer%tick()
      IF(enable_bootstrap .AND. (.NOT. freeze_lam_bs))THEN
        nfp_tr_k = MIN(nfp_trace, 240_i4)
      ELSE
        nfp_tr_k = MERGE(MIN(nfp_trace, 240_i4), MIN(nfp_trace, 360_i4), n_outer >= 3_i4)
      END IF
      CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_tr_k, &
        phi_launch=phi_launch_rad)
      topo_fresh = .TRUE.
      t_topo_tr_tot = t_topo_tr_tot + stage_timer%tock()
    END IF
    CALL stage_timer%tick()
    CALL equil_solve_kperp_matched_p(ML_lag_T, B_fe, T_vec, T_max, 0.0_r8, &
      spec, state, p_T_vec, perp_ratio, core_cut=marker_core_cut, quad_order=t_qord, &
      hold_p0=kperp_hold_p0, n_passes=kperp_n_passes, &
      k_min_fac=kperp_min_fac, k_max_fac=kperp_max_fac, &
      env_halfwin=kperp_env_hw, diag_file=TRIM(out_prefix)//'_kperp_diag.dat', &
      mask_sol=kperp_mask_sol, lcfs_clamp=kperp_lcfs_clamp, mask_islands=kperp_mask_islands, &
      k_mask_max=kperp_mask_max, kperp_persist=kperp_persist, kperp_omega=kperp_omega, &
      uniform_q=kperp_uniform_q, direct_transport=kperp_direct_transport, &
      kperp_prof_file=kperp_prof_file, q_prof_file=q_prof_file, &
      s_stoch_persist=s_stoch_persist, freeze_topo=.FALSE., fixed_aniso=kperp_fixed_aniso, &
      w_nested_persist=w_nested_persist)
    IF(use_decoupled_T)THEN
      p_T_fe%u => p_T_vec; CALL p_T_fe%setup(ML_lag_T%current_level)
      CALL equil_l2_project(xmhd_ML_lagrange%current_level, p_T_fe, p_vec)
      CALL p_T_fe%delete()
    END IF
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  ELSE
    CALL stage_timer%tick()
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec, &
      state=state, T_lag_rep=ML_lag_T%current_level)
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  END IF
  IF(use_transport_target)THEN
    CALL stage_timer%tick()
    tr_T_scale = T_max
    tr_s_edge = state%s_lcfs
    CALL equil_calibrate_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
      tr_T_scale, tr_q_coef, tr_fit_err)
    CALL equil_solve_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
      tr_T_scale, tr_q_coef, tr_p_res)
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
    IF(oft_env%head_proc)THEN
      WRITE(*,'(A,ES11.4,A,F7.4,A,ES10.2,A,4ES11.3)') &
        'Calibrated SP-5 transport_target: T_scale=', tr_T_scale, '  s_edge=', tr_s_edge, &
        '  fit_err=', tr_fit_err, '  q_coef=', tr_q_coef
      OPEN(NEWUNIT=io_unit, FILE=TRIM(out_prefix)//'_tr_src.dat', STATUS='REPLACE')
      WRITE(io_unit, '(2ES22.14)') tr_T_scale, tr_s_edge
      WRITE(io_unit, '(4ES22.14)') tr_q_coef(1:4)
      WRITE(io_unit, '(1000ES22.14)') state%s_grid(0:ns)
      WRITE(io_unit, '(1000ES22.14)') state%s_psi(0:ns)
      CLOSE(io_unit)
    END IF
  END IF
END IF
CALL stage_timer%tick()
CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
  p_vec, T_vec, T_max, 0.0_r8, state, t_qord, T_lag_rep=ML_lag_T%current_level)
t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
IF(target_beta > 0.0_r8 .AND. state%beta_avg > 1.0d-12)THEN
  ! Calibrate spec%T0 to match target <beta> accurately
  beta_ratio = target_beta / state%beta_avg
  spec%T0 = spec%T_edge + (spec%T0 - spec%T_edge) * beta_ratio
  CALL stage_timer%tick()
  IF(use_kperp_matched)THEN
    CALL p_vec%scale(beta_ratio)
  ELSE
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec, &
      state=state, T_lag_rep=ML_lag_T%current_level)
  END IF
  t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  CALL stage_timer%tick()
  CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
    p_vec, T_vec, T_max, 0.0_r8, state, t_qord, T_lag_rep=ML_lag_T%current_level)
  t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
  IF(oft_env%head_proc)WRITE(*,'(A,F9.2,A,F7.4,A)') &
    'Calibrated T0 = ', spec%T0, ' eV -> initial <beta> = ', state%beta_avg*100.0_r8, '%'
END IF
CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete(); CALL p_fe%delete()
has_cd = (ABS(cd_I_target) > 1.0_r8)
IF(has_cd)CALL update_lam_cd_profile(state, cd_I_target, cd_s0, cd_sigma)
!--- If restarting or loading external bootstrap or RF/ECCD, project initial lam_mu_vec
IF((enable_bootstrap .AND. loaded_rst) .OR. freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0) .OR. has_cd)THEN
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
    spec, state=state, lam_mu_vec=lam_mu_vec, &
    helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut, T_lag_rep=ML_lag_T%current_level)
END IF
!--- Initialize optional Anderson Acceleration for outer bootstrap fixed point
aa_mix = bs_omega
IF(aa_beta > 0.0_r8)aa_mix = aa_beta
CALL equil_aa_init(aa_state, ns + 1, aa_depth, beta=aa_mix)
ALLOCATE(lam_prev(0:ns), aa_wts(0:ns))
!--- Outer fixed-point Picard / Anderson loop
lits_cum = 0
nlits_cum = 0
lits_prev = 0
nlits_prev = 0
converged = .FALSE.
bs_res = 1.0_r8
dB_rel = 1.0_r8
dBn_rel = 0.0_r8
alpha_img = 0.0_r8
ekin_eth = 0.0_r8
t_wall = 0.0_r8
! Stage timers were initialized at tot_timer%tick() so initial setup/T/topo/p solves are included
dt_curr = dt_relax
lam_scale_curr = 1.0_r8
p_scale_curr = 1.0_r8
ip_corr = 1.0_r8
use_eta_vec = (freeb_mode > 0) .AND. (eta_vac_ratio > 1.001_r8)
DO k = 1, n_outer
  CALL iter_timer%tick()
  !--- Update pressure, optional SOL resistivity, and (if enabled) bootstrap drive on current marker T
  B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
  J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
  T_fe%u => T_vec; CALL T_fe%setup(ML_lag_T%current_level)
  IF((.NOT.use_transport_target) .AND. (.NOT.use_fixed_cond) .AND. ((enable_bootstrap .AND. (.NOT.freeze_lam_bs)) .OR. (freeb_mode > 0 .AND. k > 1)))THEN
    IF(.NOT. topo_fresh)THEN
      CALL sub_timer%tick()
      IF(s_stoch_persist > 0.0_r8 .AND. s_stoch_persist < 0.90_r8)THEN
        nfp_tr_k = nfp_trace
      ELSE
        nfp_tr_k = MERGE(MIN(nfp_trace, 240_i4), nfp_trace, (k <= n_outer - 3_i4 .AND. dB_rel > 2.0d-3))
      END IF
      CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_tr_k, &
        phi_launch=phi_launch_rad)
      topo_fresh = .TRUE.
      t_tr_one = sub_timer%tock()
      t_trace_tot = t_trace_tot + t_tr_one
      t_topo_tr_tot = t_topo_tr_tot + t_tr_one
    END IF
IF(oft_env%head_proc .AND. state%ntr > 0)THEN
  OPEN(NEWUNIT=io_unit, FILE=TRIM(out_prefix)//'_traced_topo.dat', STATUS='REPLACE')
  WRITE(io_unit, '(A)') '# line  good  s_bar  s_std  iota'
  DO j = 1, state%ntr
    WRITE(io_unit, '(I5,I3,3ES16.7)') j, MERGE(1_i4, 0_i4, state%tr_good(j)), &
      state%tr_sbar(j), state%tr_sstd(j), state%tr_iota(j)
  END DO
  CLOSE(io_unit)
END IF
n_ex_launch = COUNT(exact_launch_r > 0.0_r8)
IF(n_ex_launch > 0)THEN
  CALL equil_bs_init(state_ex, ns=ns, ntr=n_ex_launch, nfp=nfp, taxis=1, helicity_N=qs_N)
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state_ex, nfp_trace=nfp_trace, &
    poinc_file=TRIM(out_prefix)//'_exact_poinc.dat', phi_launch=phi_launch_rad, &
    r_launch_custom=exact_launch_r(1:n_ex_launch))
  CALL equil_bs_delete(state_ex)
END IF
    IF(freeb_mode > 0)THEN
      CALL stage_timer%tick()
      IF(freeb_fix_lcfs_s > 0.0_r8)THEN
        state%s_lcfs = freeb_fix_lcfs_s
      ELSE
        CALL equil_detect_lcfs(state, s_lcfs_val, omega_lcfs=0.40_r8, s_lcfs_fallback=freeb_init_lcfs_s)
      END IF
      CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
      t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
    END IF
  END IF
  CALL stage_timer%tick()
  IF(has_cd)CALL update_lam_cd_profile(state, cd_I_target, cd_s0, cd_sigma)
  IF(use_transport_target .OR. use_fixed_cond)THEN
    ! Smooth PDE pressure mode (SP-5 transport_target or exact fixed_conduction bQ): zero discrete s_lcfs!
    IF(use_fixed_cond)THEN
      CALL equil_solve_fixed_p(xmhd_ML_lagrange, B_fe, p_rhs_fixed, p_vec, perp_ratio, tr_p_res)
    ELSE
      IF(fix_Ip_target .AND. ABS(target_Itor) > 1.0_r8 .AND. LEN_TRIM(ext_lam_file) > 0)THEN
        CALL equil_solve_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
          T_max, tr_q_coef, tr_p_res)
      ELSE
        CALL equil_solve_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
          tr_T_scale, tr_q_coef, tr_p_res)
      END IF
    END IF
    IF(freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0))THEN
      state%s_lcfs = tr_s_edge
      IF(fix_Ip_target .AND. ABS(target_Itor) > 1.0_r8 .AND. LEN_TRIM(ext_lam_file) > 0 .AND. ABS(lam_avg_ext * state%Phi_lcfs) > 1.0_r8)THEN
        alpha_ol = target_Itor / (lam_avg_ext * state%Phi_lcfs)
        IF(k >= 2 .OR. ABS(state%I_tor_tot) > 1.0_r8)THEN
          dI_ip = target_Itor - state%I_tor_tot
          I_ind_est = MAX(ABS(alpha_ol * lam_avg_ext * state%Phi_lcfs), 0.20_r8 * ABS(target_Itor))
          ip_corr = MIN(MAX(ip_corr + ip_ctrl_omega * (dI_ip / SIGN(I_ind_est, target_Itor)), 0.50_r8), 2.50_r8)
        END IF
        lam_scale_curr = MIN(MAX(alpha_ol * ip_corr, 0.15_r8), 3.00_r8)
        IF(oft_env%head_proc)WRITE(*,'(4X,A,F8.4,A,F8.4,A,F9.2,A,F9.2,A)') &
          'FixIp (tr): ip_corr=', ip_corr, '  lam_scale=', lam_scale_curr, &
          '  Itor=', state%I_tor_tot*1.0d-3, 'kA -> tgt=', target_Itor*1.0d-3, 'kA'
        state%lam_bs = lam_scale_curr * lam_ext_orig
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
          spec, state=state, lam_mu_vec=lam_mu_vec, &
          helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut)
      ELSE
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, tr_T_scale, 0.0_r8, &
          spec, state=state, lam_mu_vec=lam_mu_vec, &
          helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut)
      END IF
    ELSE
      CALL lam_mu_vec%set(0.0_r8)
    END IF
    bs_res = 0.0_r8; used_aa = .FALSE.
    IF(use_eta_vec)THEN
      CALL freeb_project_eta(xmhd_ML_lagrange%current_level, T_vec, tr_T_scale, 0.0_r8, &
        tr_s_edge, xmhd_equil_get_eta(), eta_vac_ratio, eta_vec)
    END IF
  ELSE IF(enable_bootstrap .AND. (.NOT.freeze_lam_bs))THEN
    IF(target_Eth > 1.0_r8 .AND. LEN_TRIM(ext_p_file) == 0 .AND. state%E_th > 1.0_r8)THEN
      p_scale_e = MIN(MAX(target_Eth / state%E_th, 0.85_r8), 1.18_r8)
      spec%T0 = spec%T_edge + (spec%T0 - spec%T_edge) * (0.5_r8 + 0.5_r8 * p_scale_e)
    END IF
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
    IF(LEN_TRIM(ext_lam_file) > 0 .AND. ABS(ext_lam_scale) > 1.0d-12)THEN
      ! Hybrid inductive + self-consistent bootstrap drive: hold I_ind + I_bs = target_Itor if requested
      lam_scale_it = ext_lam_scale
      IF(ABS(target_Itor) > 1.0_r8 .AND. ABS(lam_avg_ext * state%Phi_lcfs) > 1.0_r8)THEN
        alpha_ol = (target_Itor - state%I_bs_pred) / (lam_avg_ext * state%Phi_lcfs)
        IF(fix_Ip_target)THEN
          IF(k >= 2 .OR. ABS(state%I_tor_tot) > 1.0_r8)THEN
            dI_ip = target_Itor - state%I_tor_tot
            I_ind_est = MAX(ABS(alpha_ol * lam_avg_ext * state%Phi_lcfs), 0.20_r8 * ABS(target_Itor))
            ip_corr = MIN(MAX(ip_corr + ip_ctrl_omega * (dI_ip / SIGN(I_ind_est, target_Itor)), 0.50_r8), 2.50_r8)
          END IF
          lam_scale_it = MIN(MAX(alpha_ol * ip_corr, 0.15_r8), 3.00_r8)
          IF(oft_env%head_proc)WRITE(*,'(4X,A,F8.4,A,F8.4,A,F9.2,A,F9.2,A)') &
            'FixIp (hyb): ip_corr=', ip_corr, '  lam_scale=', lam_scale_it, &
            '  Itor=', state%I_tor_tot*1.0d-3, 'kA -> tgt=', target_Itor*1.0d-3, 'kA'
        ELSE
          lam_scale_it = MIN(MAX(alpha_ol, 0.15_r8), 1.80_r8)
        END IF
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
      IF(use_kperp_matched)THEN
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
          spec, state=state, lam_mu_vec=lam_mu_vec, &
          helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut, T_lag_rep=ML_lag_T%current_level)
      ELSE
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
          spec, p_vec=p_vec, state=state, lam_mu_vec=lam_mu_vec, &
          helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut, T_lag_rep=ML_lag_T%current_level)
      END IF
      state%lam_bs = lam_prev
    ELSE
      IF(use_kperp_matched)THEN
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
          spec, state=state, lam_mu_vec=lam_mu_vec, &
          helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut, T_lag_rep=ML_lag_T%current_level)
      ELSE
        CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
          spec, p_vec=p_vec, state=state, lam_mu_vec=lam_mu_vec, &
          helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut, T_lag_rep=ML_lag_T%current_level)
      END IF
    END IF
  ELSE IF(freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0))THEN
    IF(ABS(target_Itor) > 1.0_r8 .AND. LEN_TRIM(ext_lam_file) > 0 .AND. ABS(lam_avg_ext * state%Phi_lcfs) > 1.0_r8)THEN
      alpha_ol = target_Itor / (lam_avg_ext * state%Phi_lcfs)
      IF(fix_Ip_target)THEN
        IF(k >= 2 .OR. ABS(state%I_tor_tot) > 1.0_r8)THEN
          dI_ip = target_Itor - state%I_tor_tot
          I_ind_est = MAX(ABS(alpha_ol * lam_avg_ext * state%Phi_lcfs), 0.20_r8 * ABS(target_Itor))
          ip_corr = MIN(MAX(ip_corr + ip_ctrl_omega * (dI_ip / SIGN(I_ind_est, target_Itor)), 0.50_r8), 2.50_r8)
        END IF
        lam_scale_curr = MIN(MAX(alpha_ol * ip_corr, 0.15_r8), 3.00_r8)
        IF(oft_env%head_proc)WRITE(*,'(4X,A,F8.4,A,F8.4,A,F9.2,A,F9.2,A)') &
          'FixIp (ind): ip_corr=', ip_corr, '  lam_scale=', lam_scale_curr, &
          '  Itor=', state%I_tor_tot*1.0d-3, 'kA -> tgt=', target_Itor*1.0d-3, 'kA'
      ELSE
        lam_scale_curr = MIN(MAX(alpha_ol, 0.50_r8), 2.50_r8)
      END IF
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
    IF(use_kperp_matched)THEN
      ! p_vec is already up to date from initial setup (k=1) or end of outer iter k-1,
      ! unless target_Eth rescaled state%p_ext above.
      IF(target_Eth > 1.0_r8)THEN
        CALL equil_solve_kperp_matched_p(ML_lag_T, B_fe, T_vec, T_max, 0.0_r8, &
          spec, state, p_T_vec, perp_ratio, core_cut=marker_core_cut, quad_order=t_qord, &
          hold_p0=kperp_hold_p0, n_passes=kperp_n_passes, &
          k_min_fac=kperp_min_fac, k_max_fac=kperp_max_fac, &
          env_halfwin=kperp_env_hw, diag_file=TRIM(out_prefix)//'_kperp_diag.dat', &
          mask_sol=kperp_mask_sol, lcfs_clamp=kperp_lcfs_clamp, mask_islands=kperp_mask_islands, &
          k_mask_max=kperp_mask_max, kperp_persist=kperp_persist, kperp_omega=kperp_omega, &
          uniform_q=kperp_uniform_q, direct_transport=kperp_direct_transport, &
          kperp_prof_file=kperp_prof_file, q_prof_file=q_prof_file, fixed_aniso=kperp_fixed_aniso)
        IF(use_decoupled_T)THEN
          p_T_fe%u => p_T_vec; CALL p_T_fe%setup(ML_lag_T%current_level)
          CALL equil_l2_project(xmhd_ML_lagrange%current_level, p_T_fe, p_vec)
          CALL p_T_fe%delete()
        END IF
      END IF
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
        spec, state=state, lam_mu_vec=lam_mu_vec, &
        helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut, T_lag_rep=ML_lag_T%current_level)
    ELSE
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
        spec, p_vec=p_vec, state=state, lam_mu_vec=lam_mu_vec, &
        helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut, T_lag_rep=ML_lag_T%current_level)
    END IF
    bs_res = 0.0_r8
    used_aa = .FALSE.
  ELSE IF(has_cd)THEN
    IF(use_kperp_matched)THEN
      ! p_vec is already up to date from initial setup (k=1) or end of outer iter k-1,
      ! unless target_Eth rescaled state%p_ext above.
      IF(target_Eth > 1.0_r8)THEN
        CALL equil_solve_kperp_matched_p(ML_lag_T, B_fe, T_vec, T_max, 0.0_r8, &
          spec, state, p_T_vec, perp_ratio, core_cut=marker_core_cut, quad_order=t_qord, &
          hold_p0=kperp_hold_p0, n_passes=kperp_n_passes, &
          k_min_fac=kperp_min_fac, k_max_fac=kperp_max_fac, &
          env_halfwin=kperp_env_hw, diag_file=TRIM(out_prefix)//'_kperp_diag.dat', &
          mask_sol=kperp_mask_sol, lcfs_clamp=kperp_lcfs_clamp, mask_islands=kperp_mask_islands, &
          k_mask_max=kperp_mask_max, kperp_persist=kperp_persist, kperp_omega=kperp_omega, &
          uniform_q=kperp_uniform_q, direct_transport=kperp_direct_transport, &
          kperp_prof_file=kperp_prof_file, q_prof_file=q_prof_file, fixed_aniso=kperp_fixed_aniso)
        IF(use_decoupled_T)THEN
          p_T_fe%u => p_T_vec; CALL p_T_fe%setup(ML_lag_T%current_level)
          CALL equil_l2_project(xmhd_ML_lagrange%current_level, p_T_fe, p_vec)
          CALL p_T_fe%delete()
        END IF
      END IF
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
        spec, state=state, lam_mu_vec=lam_mu_vec, &
        helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut, T_lag_rep=ML_lag_T%current_level)
    ELSE
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
        spec, p_vec=p_vec, state=state, lam_mu_vec=lam_mu_vec, &
        helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut, T_lag_rep=ML_lag_T%current_level)
    END IF
    bs_res = 0.0_r8
    used_aa = .FALSE.
  ELSE
    IF(use_kperp_matched)THEN
      IF(target_Eth > 1.0_r8)THEN
        CALL equil_solve_kperp_matched_p(ML_lag_T, B_fe, T_vec, T_max, 0.0_r8, &
          spec, state, p_T_vec, perp_ratio, core_cut=marker_core_cut, quad_order=t_qord, &
          hold_p0=kperp_hold_p0, n_passes=kperp_n_passes, &
          k_min_fac=kperp_min_fac, k_max_fac=kperp_max_fac, &
          env_halfwin=kperp_env_hw, diag_file=TRIM(out_prefix)//'_kperp_diag.dat', &
          mask_sol=kperp_mask_sol, lcfs_clamp=kperp_lcfs_clamp, mask_islands=kperp_mask_islands, &
          k_mask_max=kperp_mask_max, kperp_persist=kperp_persist, kperp_omega=kperp_omega, &
          uniform_q=kperp_uniform_q, direct_transport=kperp_direct_transport, &
          kperp_prof_file=kperp_prof_file, q_prof_file=q_prof_file, fixed_aniso=kperp_fixed_aniso)
        IF(use_decoupled_T)THEN
          p_T_fe%u => p_T_vec; CALL p_T_fe%setup(ML_lag_T%current_level)
          CALL equil_l2_project(xmhd_ML_lagrange%current_level, p_T_fe, p_vec)
          CALL p_T_fe%delete()
        END IF
      END IF
    ELSE
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec, &
        state=state, T_lag_rep=ML_lag_T%current_level)
    END IF
    CALL lam_mu_vec%set(0.0_r8)
    bs_res = 0.0_r8
    used_aa = .FALSE.
  END IF
  IF((.NOT.use_transport_target) .AND. (.NOT.use_fixed_cond) .AND. use_eta_vec)THEN
    CALL freeb_project_eta(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
      state%s_lcfs, xmhd_equil_get_eta(), eta_vac_ratio, eta_vec)
  END IF
  t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
  CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete(); CALL p_fe%delete()
  !--- Adaptive inexact inner Newton tolerance (slaved to outer residual / stage)
  IF(inexact_nl)THEN
    IF(k == 1)THEN
      nl_tol_stage = nl_tol_max
    ELSE
      outer_err = MAX(bs_res, 5.0_r8 * dB_rel)
      nl_tol_stage = MIN(nl_tol_max, MAX(nl_tol_min, 2.0d-3 * outer_err))
    END IF
  ELSE IF(adaptive_nl_tol .AND. n_outer >= 4_i4)THEN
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
  !--- Inner MHD relaxation stage (Backward Euler on 5-field (B, V) with optional SER dt)
  CALL sub_timer%tick()
  nst = nsteps_inner
  IF(k == 1)nst = nsteps_first
  do_clean = (divclean_freq > 0)
  IF(do_clean)do_clean = (MOD(k, divclean_freq) == 0)
  do_force_pre = (k == 1) .OR. use_eta_vec
  IF(k > 1 .AND. nlits_prev > 0)THEN
    IF((REAL(lits_prev, r8) / REAL(MAX(nlits_prev, 1_i4), r8) > 35.0_r8) .OR. &
       (lits_prev > 180_i4))do_force_pre = .TRUE.
  END IF
  IF(enable_bootstrap .OR. freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0) .OR. has_cd)THEN
    IF(use_eta_vec)THEN
      CALL xmhd_equil_relax(nst, dt_curr, reset_V, do_clean, B_vec, V_vec, &
        ekin, dB_rel, lits, nlits, p_vec=p_vec, lam_mu_vec=lam_mu_vec, &
        force_pre_update=do_force_pre, verbose=verbose_inner, &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min, eta_vec=eta_vec)
    ELSE
      CALL xmhd_equil_relax(nst, dt_curr, reset_V, do_clean, B_vec, V_vec, &
        ekin, dB_rel, lits, nlits, p_vec=p_vec, lam_mu_vec=lam_mu_vec, &
        force_pre_update=do_force_pre, verbose=verbose_inner, &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min)
    END IF
  ELSE
    IF(use_eta_vec)THEN
      CALL xmhd_equil_relax(nst, dt_curr, reset_V, do_clean, B_vec, V_vec, &
        ekin, dB_rel, lits, nlits, p_vec=p_vec, &
        force_pre_update=do_force_pre, verbose=verbose_inner, &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min, eta_vec=eta_vec)
    ELSE
      CALL xmhd_equil_relax(nst, dt_curr, reset_V, do_clean, B_vec, V_vec, &
        ekin, dB_rel, lits, nlits, p_vec=p_vec, &
        force_pre_update=do_force_pre, verbose=verbose_inner, &
        nl_tol_in=nl_tol_stage, dt_end_out=dt_end, si_in=si_min)
    END IF
  END IF
  t_relax_tot = t_relax_tot + sub_timer%tock()
  topo_fresh = .FALSE.
  !--- Level-2 open free-boundary Biot-Savart + harmonic lift update
  IF(freeb_mode == 2 .AND. k >= freeb_start_iter)THEN
    CALL sub_timer%tick()
    B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
    J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
    CALL freeb_level2_update(fb_state, mg_mesh, xmhd_ML_H1grad, B_fe, J_fe, B_vec, &
      freeb_omega, dBn_rel, alpha_img)
    CALL B_fe%delete(); CALL J_fe%delete()
    t_freeb_tot = t_freeb_tot + sub_timer%tock()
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
  lits_prev = lits
  nlits_prev = nlits
  !--- Post-stage exact diagnostics (refresh T & binning on updated B)
  B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
  J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
  CALL sub_timer%tick()
  CALL equil_solve_marker_T(ML_lag_T, B_fe, T_vec, perp_ratio, T_max, rel_res, &
    use_mg=(marker_use_mg .AND. (.NOT.use_decoupled_T)), cg_its_out=tr_its, core_cut=marker_core_cut)
  t_marker_tot = t_marker_tot + sub_timer%tock()
  T_fe%u => T_vec; CALL T_fe%setup(ML_lag_T%current_level)
  CALL sub_timer%tick()
  IF(use_transport_target .OR. use_fixed_cond)THEN
    CALL stage_timer%tick()
    IF(use_fixed_cond)THEN
      CALL equil_solve_fixed_p(xmhd_ML_lagrange, B_fe, p_rhs_fixed, p_vec, perp_ratio, tr_p_res)
    ELSE
      IF(fix_Ip_target .AND. ABS(target_Itor) > 1.0_r8 .AND. LEN_TRIM(ext_lam_file) > 0)THEN
        CALL equil_solve_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
          T_max, tr_q_coef, tr_p_res)
      ELSE
        CALL equil_solve_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
          tr_T_scale, tr_q_coef, tr_p_res)
      END IF
    END IF
    t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
    IF(fix_Ip_target .AND. ABS(target_Itor) > 1.0_r8 .AND. LEN_TRIM(ext_lam_file) > 0)THEN
      CALL stage_timer%tick()
      CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, t_qord)
      t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
      CALL stage_timer%tick()
      CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
        p_vec, T_vec, T_max, 0.0_r8, state, t_qord, T_lag_rep=ML_lag_T%current_level)
      t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
    ELSE
      CALL stage_timer%tick()
      CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
        p_vec, T_vec, tr_T_scale, 0.0_r8, state, t_qord, T_lag_rep=ML_lag_T%current_level)
      t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
    END IF
  ELSE
    CALL stage_timer%tick()
    CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, t_qord)
    t_boot_bin_tot = t_boot_bin_tot + stage_timer%tock()
    IF(use_kperp_matched)THEN
      IF(use_kperp_hybrid .AND. MOD(k, 2_i4) == 0_i4 .AND. k <= n_outer - 2_i4)THEN
        CALL stage_timer%tick()
        IF(s_stoch_persist > 0.0_r8 .AND. s_stoch_persist < 0.90_r8)THEN
          nfp_tr_k = MIN(nfp_trace, 360_i4)
        ELSE
          nfp_tr_k = MERGE(MIN(nfp_trace, 240_i4), MIN(nfp_trace, 360_i4), (k <= n_outer - 3_i4 .AND. dB_rel > 2.0d-3))
        END IF
        CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_tr_k, &
          phi_launch=phi_launch_rad)
        topo_fresh = .TRUE.
        t_topo_tr_tot = t_topo_tr_tot + stage_timer%tock()
      END IF
      CALL stage_timer%tick()
      CALL equil_solve_kperp_matched_p(ML_lag_T, B_fe, T_vec, T_max, 0.0_r8, &
        spec, state, p_T_vec, perp_ratio, core_cut=marker_core_cut, quad_order=t_qord, &
        hold_p0=kperp_hold_p0, n_passes=MERGE(1_i4, MIN(kperp_n_passes, 2_i4), k >= 2_i4), &
        k_min_fac=kperp_min_fac, k_max_fac=kperp_max_fac, &
        env_halfwin=kperp_env_hw, diag_file=TRIM(out_prefix)//'_kperp_diag.dat', &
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
      t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
    ELSE
      CALL stage_timer%tick()
      CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec, &
        state=state, T_lag_rep=ML_lag_T%current_level)
      t_p_solve_tot = t_p_solve_tot + stage_timer%tock()
    END IF
    CALL stage_timer%tick()
    CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
      p_vec, T_vec, T_max, 0.0_r8, state, t_qord, T_lag_rep=ML_lag_T%current_level)
    t_loop_diag_tot = t_loop_diag_tot + stage_timer%tock()
  END IF
  t_diag_tot = t_diag_tot + sub_timer%tock()
  CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete(); CALL p_fe%delete()
  ekin_full = REAL(nfp, r8) * ekin
  ekin_eth  = ekin_full / MAX(state%E_th, 1.0d-30)
  t_iter = iter_timer%tock()
  t_wall = t_wall + t_iter
  IF(oft_env%head_proc)THEN
    WRITE(*,'(A,I3,A,F6.1,A,F6.3,A,F9.2,A,F9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES8.1,A,I4,A,I3)') &
      'Outer ', k, ' [', t_wall, 's] beta=', state%beta_avg*100.0_r8, &
      '% Itor=', state%I_tor_tot*1.0d-3, 'kA Ibs=', state%I_bs_pred*1.0d-3, &
      'kA Rfb=', state%R_fb_all, ' (perp=', state%R_fb_perp, ',par=', state%R_fb_par, &
      ') Rbs=', bs_res, ' dB=', dB_rel, ' Ek/Eth=', ekin_eth, ' dt=', dt_end, ' lits=', lits, ' nl=', nlits
    IF(freeb_mode > 0)THEN
      WRITE(*,'(4X,A,F6.4,A,F7.3,A,ES9.2,A,ES9.2,A,ES10.2,A,F8.4,A,F8.4)') &
        'FreeB: s_lcfs=', state%s_lcfs, '  V_lcfs=', state%V_lcfs, &
        '  J_sol=', state%J_sol_ratio, '  dBn=', dBn_rel, '  a_img=', alpha_img, &
        '  Phi_t=', state%Phi_t, '  Phi_lcfs=', state%Phi_lcfs
    END IF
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
    IF(enable_bootstrap .AND. (.NOT.freeze_lam_bs))converged = converged .AND. (bs_res < bs_tol)
    IF(freeb_mode == 2 .AND. k >= freeb_start_iter)converged = converged .AND. (dBn_rel < 5.0_r8 * dB_tol)
    IF(converged)THEN
      IF(oft_env%head_proc)WRITE(*,'(A,I3,A)')'Converged fixed-point equilibrium in ', k, ' outer iterations!'
      EXIT
    END IF
  END IF
END DO
!--- Final full trace + Poincare + optional Boozer extraction + QS + profile table output
CALL stage_timer%tick()
B_fe%u => B_vec; CALL B_fe%setup(xmhd_ML_hcurl_grad%current_level)
J_fe%u => B_vec; CALL J_fe%setup(xmhd_ML_hcurl_grad%current_level)
T_fe%u => T_vec; CALL T_fe%setup(ML_lag_T%current_level)
p_fe%u => p_vec; CALL p_fe%setup(xmhd_ML_lagrange%current_level)
CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, t_qord)
t_post_eval_io_tot = t_post_eval_io_tot + stage_timer%tock()
CALL sub_timer%tick()
CALL stage_timer%tick()
IF(write_poinc .AND. write_poinc_p)THEN
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
    poinc_file=TRIM(out_prefix)//'_poinc.dat', extract_boozer=write_boozer, &
    booz_mmax=booz_mmax, booz_nmax=booz_nmax, booz_stel_sym=booz_stel_sym, phi_launch=phi_launch_rad, &
    p_interp=p_fe, poinc_p_file=TRIM(out_prefix)//'_poinc_p.dat', booz_hanning=booz_hanning, &
    poinc_T_file=TRIM(out_prefix)//'_poinc_T.dat')
ELSE IF(write_poinc)THEN
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
    poinc_file=TRIM(out_prefix)//'_poinc.dat', extract_boozer=write_boozer, &
    booz_mmax=booz_mmax, booz_nmax=booz_nmax, booz_stel_sym=booz_stel_sym, phi_launch=phi_launch_rad, &
    booz_hanning=booz_hanning)
ELSE
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
    extract_boozer=write_boozer, booz_mmax=booz_mmax, booz_nmax=booz_nmax, booz_stel_sym=booz_stel_sym, &
    phi_launch=phi_launch_rad, booz_hanning=booz_hanning)
END IF
t_trace_tot = t_trace_tot + sub_timer%tock()
IF(oft_env%head_proc .AND. state%ntr > 0)THEN
  OPEN(NEWUNIT=io_unit, FILE=TRIM(out_prefix)//'_traced_topo.dat', STATUS='REPLACE')
  WRITE(io_unit, '(A)') '# line  good  s_bar  s_std  iota'
  DO j = 1, state%ntr
    WRITE(io_unit, '(I5,I3,3ES16.7)') j, MERGE(1_i4, 0_i4, state%tr_good(j)), &
      state%tr_sbar(j), state%tr_sstd(j), state%tr_iota(j)
  END DO
  CLOSE(io_unit)
END IF
n_ex_launch = COUNT(exact_launch_r > 0.0_r8)
IF(n_ex_launch > 0)THEN
  CALL equil_bs_init(state_ex, ns=ns, ntr=n_ex_launch, nfp=nfp, taxis=1, helicity_N=qs_N)
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state_ex, nfp_trace=nfp_trace, &
    poinc_file=TRIM(out_prefix)//'_exact_poinc.dat', phi_launch=phi_launch_rad, &
    r_launch_custom=exact_launch_r(1:n_ex_launch))
  CALL equil_bs_delete(state_ex)
END IF
t_post_poinc_tot = t_post_poinc_tot + stage_timer%tock()
CALL stage_timer%tick()
IF(write_poinc_p)THEN
  CALL equil_dump_poloidal_grid(mg_mesh, B_fe, p_fe, T_fe, state%taxis, phi_launch_rad, &
    500_i4, 1_i4, TRIM(out_prefix)//'_midplane_p.dat', z_chord=state%Z_ax0)
  IF(use_decoupled_T .AND. use_kperp_matched)THEN
    p_T_fe%u => p_T_vec; CALL p_T_fe%setup(ML_lag_T%current_level)
    CALL equil_dump_poloidal_grid(mg_mesh, B_fe, p_T_fe, T_fe, state%taxis, phi_launch_rad, &
      500_i4, 1_i4, TRIM(out_prefix)//'_midplane_pT.dat', z_chord=state%Z_ax0)
    CALL p_T_fe%delete()
  END IF
END IF
IF(extra_chord_phi_frac >= 0.0_r8)THEN
  CALL equil_dump_poloidal_grid(mg_mesh, B_fe, p_fe, T_fe, state%taxis, &
    extra_chord_phi_frac * (2.0_r8 * pi / REAL(nfp, r8)), &
    500_i4, 1_i4, TRIM(out_prefix)//'_bullet_midplane_p.dat', z_chord=0.0_r8)
END IF
IF(dump_pol_grid)THEN
  CALL equil_dump_poloidal_grid(mg_mesh, B_fe, p_fe, T_fe, state%taxis, phi_launch_rad, &
    pol_grid_nr, pol_grid_nz, TRIM(out_prefix)//'_pol_grid.dat')
END IF
IF(dump_b3d_nphi > 0)THEN
  CALL equil_dump_b3d_grid(mg_mesh, B_fe, p_fe, state%taxis, nfp, &
    b3d_nr, b3d_nz, dump_b3d_nphi, b3d_bounds, TRIM(out_prefix)//'_b3d.bin')
END IF
t_post_chord_tot = t_post_chord_tot + stage_timer%tock()
CALL stage_timer%tick()
CALL equil_compute_bootstrap(spec, state, omega=0.0_r8, bs_residual=bs_res, taper_edge=taper_edge)
IF(eval_j_proj)THEN
  CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
    p_vec, T_vec, T_max, 0.0_r8, state, t_qord, vlag_rep=xmhd_ML_vlagrange%current_level, &
    T_lag_rep=ML_lag_T%current_level)
ELSE
  CALL equil_eval_diagnostics(mg_mesh%mesh, xmhd_ML_lagrange%current_level, B_fe, J_fe, &
    p_vec, T_vec, T_max, 0.0_r8, state, t_qord, T_lag_rep=ML_lag_T%current_level)
END IF
CALL equil_write_profile_table(state, spec, TRIM(out_prefix)//'_prof.dat')
IF(write_boozer)THEN
  CALL equil_write_boozer_bc(state, spec, TRIM(out_prefix)//'_boozer.bc', TRIM(out_prefix)//'_boozer_diag.dat')
END IF
!--- Optional ECCD Linearized Monolithic Tangent Scan / Subspace Evaluation (ET-1..ET-3)
IF(run_eccd_tangent)THEN
  CALL run_eccd_tangent_driver()
END IF
CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete(); CALL p_fe%delete()
!--- Save restart HDF5 state if requested
IF(LEN_TRIM(save_file) > 0)THEN
  CALL xmhd_ML_hcurl_grad%current_level%vec_save(B_vec, TRIM(save_file), 'B', append=.FALSE.)
  CALL xmhd_ML_vlagrange%current_level%vec_save(V_vec, TRIM(save_file), 'V', append=.TRUE.)
  CALL ML_lag_T%current_level%vec_save(T_vec, TRIM(save_file), 'T', append=.TRUE.)
  CALL xmhd_ML_lagrange%current_level%vec_save(p_vec, TRIM(save_file), 'p', append=.TRUE.)
  CALL oft_mpi_barrier(ierr)
  IF(oft_env%head_proc)THEN
    CALL hdf5_write(state%lam_bs, TRIM(save_file), 'lam_bs_1d')
    IF(freeb_mode > 0)CALL hdf5_write((/ state%s_lcfs /), TRIM(save_file), 's_lcfs')
  END IF
  CALL oft_mpi_barrier(ierr)
  IF(oft_env%head_proc)WRITE(*,'(2A)')'Saved converged equilibrium to ', TRIM(save_file)
END IF
!--- Optional XDMF plot dump for PyVista/Matplotlib cross-sections
IF(dump_xdmf)THEN
  CALL plot_file%setup(TRIM(out_prefix)//'_plot')
  CALL mg_mesh%mesh%setup_io(plot_file, order)
  IF(use_decoupled_T)THEN
    CALL xmhd_ML_lagrange%vec_create(T_mhd_vec)
    T_fe%u => T_vec; CALL T_fe%setup(ML_lag_T%current_level)
    CALL equil_l2_project(xmhd_ML_lagrange%current_level, T_fe, T_mhd_vec)
    CALL T_fe%delete()
    CALL dump_plot_fields(plot_file, mg_mesh%mesh, B_vec, V_vec, p_vec, T_mhd_vec, lam_mu_vec)
    CALL T_mhd_vec%delete(); DEALLOCATE(T_mhd_vec)
  ELSE
    CALL dump_plot_fields(plot_file, mg_mesh%mesh, B_vec, V_vec, p_vec, T_vec, lam_mu_vec)
  END IF
END IF
IF(LEN_TRIM(compare_b_file) > 0)THEN
  IF(oft_file_exist(TRIM(compare_b_file)))THEN
    CALL compare_b_l2(TRIM(compare_b_file))
  ELSE IF(oft_env%head_proc)THEN
    WRITE(*,'(2A)')'WARNING: compare_b_file not found: ', TRIM(compare_b_file)
  END IF
END IF
IF(LEN_TRIM(compare_vmec_file) > 0)THEN
  IF(oft_file_exist(TRIM(compare_vmec_file)))THEN
    CALL compare_vmec_l2(TRIM(compare_vmec_file))
  ELSE IF(oft_env%head_proc)THEN
    WRITE(*,'(2A)')'WARNING: compare_vmec_file not found: ', TRIM(compare_vmec_file)
  END IF
END IF
t_post_eval_io_tot = t_post_eval_io_tot + stage_timer%tock()
t_wall = tot_timer%tock()
t_prod_tot = t_setup_tot + t_relax_tot + t_freeb_tot + t_marker_tot + t_topo_tr_tot + t_p_solve_tot + t_boot_bin_tot
t_nonprod_tot = t_loop_diag_tot + t_post_poinc_tot + t_post_chord_tot + t_post_eval_io_tot
IF(oft_env%head_proc)THEN
  CLOSE(hist_unit)
  WRITE(*,*)
  WRITE(*,'(A)')'======================================================'
  WRITE(*,'(A,F8.2,A,I6,A,I4)')'FINAL EQUILIBRIUM SUMMARY  t_tot=', t_wall, 's  lits=', lits_cum, '  nlits=', nlits_cum
  WRITE(*,'(A,F9.4,A,F9.2,A)')'  <beta> [%]       = ', state%beta_avg*100.0_r8, '   T0 [eV] = ', spec%T0
  WRITE(*,'(A,F9.3,A,F9.3)')'  I_tor [kA]       = ', state%I_tor_tot*1.0d-3, '   I_bs_pred [kA] = ', state%I_bs_pred*1.0d-3
  WRITE(*,'(A,5ES11.3)')'  R_FB (all,perp,par,c,e) = ', state%R_fb_all, state%R_fb_perp, state%R_fb_par, state%R_fb_core, state%R_fb_edge
  WRITE(*,'(A,7ES11.3)')'  Multi-norm R_FB (p,pc,m,mc,pr,prc,a)= ', state%R_fb_all, state%R_fb_core, &
    state%R_fb_mag, state%R_fb_mag_core, state%R_fb_proj, state%R_fb_proj_core, state%a_eff
  WRITE(*,'(A,8ES11.3)')'  Weak/gB2 R_FB (sg,sgc,wp,wpc,wg,wgc,wg2,wgc2)= ', &
    state%R_fb_gB2, state%R_fb_gB2_core, state%R_fb_weak_p, state%R_fb_weak_p_core, &
    state%R_fb_weak_gB2, state%R_fb_weak_gB2_core, &
    state%R_fb_weak_gB2**2, state%R_fb_weak_gB2_core**2
  WRITE(*,'(A,4ES11.3)')'  4-Zone R_FB (c,e,isl,vac) = ', state%R_fb_core, state%R_fb_edge, state%R_fb_isl, state%R_fb_vac
  WRITE(*,'(A,4ES11.3)')'  4-Zone J/Jp (c,e,isl,vac) = ', state%J_core_frac, state%J_edge_frac, state%J_isl_ratio, state%J_vac_ratio
  WRITE(*,'(A,5F8.2)')'  Stage times (relax,fb,T,tr,dg)= ', t_relax_tot, t_freeb_tot, t_marker_tot, t_trace_tot, t_diag_tot
  WRITE(*,'(A,8(A,F7.2))')'  TIMING_PROD    [s]: ', &
    'tot=', t_prod_tot, '  setup=', t_setup_tot, '  mhd=', t_relax_tot, '  freeb=', t_freeb_tot, &
    '  marker_T=', t_marker_tot, '  topo_tr=', t_topo_tr_tot, '  p_solve=', t_p_solve_tot, '  boot_bin=', t_boot_bin_tot
  WRITE(*,'(A,5(A,F7.2))')'  TIMING_NONPROD [s]: ', &
    'tot=', t_nonprod_tot, '  loop_diag=', t_loop_diag_tot, '  post_poinc=', t_post_poinc_tot, &
    '  post_chord=', t_post_chord_tot, '  post_eval_io=', t_post_eval_io_tot
  WRITE(*,'(A,2ES11.3)')'  R_bs, J.B match  = ', bs_res, state%jdotB_match
  WRITE(*,'(A,ES11.3,A,ES11.3)')'  E_kin/E_th       = ', ekin_eth, '   dB_rel = ', dB_rel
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
IF(n_outer > 0 .OR. (run_eccd_tangent .AND. LEN_TRIM(tan_combo_file) == 0))CALL xmhd_equil_cleanup()
CALL B_vec%delete(); DEALLOCATE(B_vec)
CALL V_vec%delete(); DEALLOCATE(V_vec)
CALL T_vec%delete(); DEALLOCATE(T_vec)
CALL p_vec%delete(); DEALLOCATE(p_vec)
IF(use_decoupled_T)THEN
  CALL p_T_vec%delete(); DEALLOCATE(p_T_vec)
  CALL ML_lag_T%delete(); DEALLOCATE(ML_lag_T)
END IF
CALL lam_mu_vec%delete(); DEALLOCATE(lam_mu_vec)
CALL eta_vec%delete(); DEALLOCATE(eta_vec)
IF(ASSOCIATED(p_rhs_fixed))THEN
  CALL p_rhs_fixed%delete(); DEALLOCATE(p_rhs_fixed)
END IF
CALL equil_bs_delete(state)
CALL oft_finalize
CONTAINS
! Compute exact 3D FE L2 difference ||B - B_ref||_L2 / ||B_ref||_L2 against another HDF5 checkpoint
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
! Compute exact 3D FE L2 error ||B - B_VMEC||_L2 / ||B_VMEC||_L2 (raw and scale-normalized)
SUBROUTINE compare_vmec_l2(vmec_path)
CHARACTER(LEN=*), INTENT(in) :: vmec_path
CLASS(oft_vector), POINTER :: B_ref, B_tmp
CLASS(oft_matrix), POINTER :: b_mop
REAL(r8) :: ref_sq, b_sq, dot_br, raw_l2, norm_l2, alpha_opt
NULLIFY(B_ref, B_tmp, b_mop)
CALL xmhd_ML_hcurl_grad%vec_create(B_ref)
CALL xmhd_ML_hcurl_grad%vec_create(B_tmp)
CALL freeb_init_vmec3d(mg_mesh, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, B_ref, TRIM(vmec_path), taxis=1)
CALL hcurl_grad_getmop(xmhd_ML_hcurl_grad%current_level, b_mop, 'none')
CALL b_mop%apply(B_ref, B_tmp)
ref_sq = MAX(B_ref%dot(B_tmp), 1.0d-30)
dot_br = B_vec%dot(B_tmp)
CALL b_mop%apply(B_vec, B_tmp)
b_sq = MAX(B_vec%dot(B_tmp), 1.0d-30)
raw_l2 = SQRT(MAX(b_sq - 2.0_r8 * dot_br + ref_sq, 0.0_r8) / ref_sq)
alpha_opt = dot_br / b_sq
norm_l2 = SQRT(MAX(ref_sq - (dot_br * dot_br) / b_sq, 0.0_r8) / ref_sq)
IF(oft_env%head_proc)WRITE(*,'(A,ES12.4,A,ES12.4,A,F10.6)') &
  'COMPARE_VMEC_L2: raw= ', raw_l2, '  norm= ', norm_l2, '  alpha= ', alpha_opt
CALL b_mop%delete(); DEALLOCATE(b_mop)
CALL B_ref%delete(); DEALLOCATE(B_ref)
CALL B_tmp%delete(); DEALLOCATE(B_tmp)
END SUBROUTINE compare_vmec_l2
! Fast forward-mode ECCD linear tangent scan & subspace evaluation driver (ET-1..ET-3)
SUBROUTINE run_eccd_tangent_driver()
USE oft_la_base, ONLY: oft_vector_ptr
TYPE(equil_dp_tan_state) :: dp_tan_st
TYPE(equil_bs_state) :: st_cd, st_tr
TYPE(oft_hcurl_grad_rinterp), TARGET :: dB_fe, Btmp_fe
TYPE(oft_hcurl_grad_cinterp), TARGET :: Jtmp_fe
TYPE(oft_lag_rinterp), TARGET :: Ttmp_fe
CLASS(oft_vector), POINTER :: dlam_cd, dlam_adv, lam_p, lam_m, T_pert, dp_vec, dT_vec
CLASS(oft_vector), POINTER :: dB_froz, dB_coup, dB_tmp, dV_tmp, B_pert, w_vec
TYPE(oft_vector_ptr), ALLOCATABLE :: Q_basis(:), dB_loaded(:), dT_loaded(:)
INTEGER(i4) :: kb, jm, im, m_act, lits_f, lits_m, lits_tot, n_cmb, n_ld, cu, ic
REAL(r8) :: t_fac, t_froz, t_sol_m, t_coup, t_tr, t_dp_setup
REAL(r8) :: b0_norm, p0_norm, t0_norm, beta0, h_norm, rel_res_out, eps_T, dt_norm
REAL(r8), ALLOCATABLE :: H(:,:), cs(:), sn(:), g_rhs(:), y_sol(:), wts(:)
REAL(r8) :: tmp1, tmp2, r_val, dB_f_rel, dB_c_rel, dp_c_rel, bs_res_loc
CHARACTER(LEN=32) :: ktag, cmb_name
CHARACTER(LEN=256) :: fpath
TYPE(oft_timer) :: tan_timer, sub_t
NULLIFY(dlam_cd, dlam_adv, lam_p, lam_m, T_pert, dp_vec, dT_vec, dB_froz, dB_coup, dB_tmp, dV_tmp, B_pert, w_vec)
!--- Mode B: Instant linear superposition evaluation from saved basis HDF5 vectors
IF(LEN_TRIM(tan_combo_file) > 0)THEN
  CALL xmhd_ML_hcurl_grad%vec_create(B_pert)
  CALL equil_bs_init(st_tr, ns, ntr, nfp, 1, qs_N)
  st_tr%s_lcfs = state%s_lcfs
  st_tr%s_grid = state%s_grid
  st_tr%s_psi  = state%s_psi
  st_tr%Phi_t  = state%Phi_t
  st_tr%Phi_lcfs = state%Phi_lcfs
  OPEN(NEWUNIT=cu, FILE=TRIM(tan_combo_file), STATUS='OLD')
  READ(cu, *) n_cmb, n_ld
  ALLOCATE(dB_loaded(n_ld), dT_loaded(n_ld), wts(n_ld))
  CALL xmhd_ML_lagrange%vec_create(T_pert)
  DO kb = 1, n_ld
    READ(cu, '(A)') fpath
    CALL xmhd_ML_hcurl_grad%vec_create(dB_loaded(kb)%f)
    CALL xmhd_ML_hcurl_grad%current_level%vec_load(dB_loaded(kb)%f, TRIM(ADJUSTL(fpath)), 'dB')
    CALL xmhd_ML_lagrange%vec_create(dT_loaded(kb)%f)
    CALL dT_loaded(kb)%f%set(0.0_r8)
    IF(hdf5_field_exist(TRIM(ADJUSTL(fpath)), 'dT'))THEN
      CALL xmhd_ML_lagrange%current_level%vec_load(dT_loaded(kb)%f, TRIM(ADJUSTL(fpath)), 'dT')
    END IF
  END DO
  DO ic = 1, n_cmb
    READ(cu, *) cmb_name, wts(1:n_ld)
    CALL sub_t%tick()
    CALL B_pert%add(0.0_r8, 1.0_r8, B_vec)
    CALL T_pert%add(0.0_r8, 1.0_r8, T_vec)
    DO kb = 1, n_ld
      IF(ABS(wts(kb)) > 1.0d-14)THEN
        CALL B_pert%add(1.0_r8, wts(kb), dB_loaded(kb)%f)
        CALL T_pert%add(1.0_r8, wts(kb), dT_loaded(kb)%f)
      END IF
    END DO
    Btmp_fe%u => B_pert; CALL Btmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
    Jtmp_fe%u => B_pert; CALL Jtmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
    Ttmp_fe%u => T_pert; CALL Ttmp_fe%setup(xmhd_ML_lagrange%current_level)
    CALL equil_volume_binning(mg_mesh%mesh, Btmp_fe, Jtmp_fe, Ttmp_fe, T_max, 0.0_r8, st_tr, 2*order+2)
    CALL equil_trace_surfaces(mg_mesh, Btmp_fe, Ttmp_fe, T_max, 0.0_r8, st_tr, nfp_trace=nfp_trace, &
      poinc_file=TRIM(out_prefix)//'_'//TRIM(cmb_name)//'_poinc.dat', phi_launch=phi_launch_rad)
    CALL equil_compute_bootstrap(spec, st_tr, omega=0.0_r8, bs_residual=bs_res_loc)
    CALL equil_write_profile_table(st_tr, spec, TRIM(out_prefix)//'_'//TRIM(cmb_name)//'_prof.dat')
    CALL Btmp_fe%delete(); CALL Jtmp_fe%delete(); CALL Ttmp_fe%delete()
    t_tr = sub_t%tock()
    IF(oft_env%head_proc)WRITE(*,'(A,A,A,F7.2,A,3F9.5,A,2F8.4)') &
      'TAN_COMBO: ', TRIM(cmb_name), '  t_tr=', t_tr, 's  iota(0,0.5,1)=', &
      st_tr%iota(0), st_tr%iota(ns/2), st_tr%iota(ns), '  Rax,Zax=', st_tr%R_ax0, st_tr%Z_ax0
  END DO
  CLOSE(cu)
  DO kb = 1, n_ld
    CALL dB_loaded(kb)%f%delete(); DEALLOCATE(dB_loaded(kb)%f)
    CALL dT_loaded(kb)%f%delete(); DEALLOCATE(dT_loaded(kb)%f)
  END DO
  DEALLOCATE(dB_loaded, dT_loaded, wts)
  CALL T_pert%delete(); DEALLOCATE(T_pert)
  CALL B_pert%delete(); DEALLOCATE(B_pert)
  CALL equil_bs_delete(st_tr)
  RETURN
END IF
!--- Mode A: Factor J_ss & A_T ONCE, then compute M basis responses
!--- Ensure baseline lam_mu_vec & eta_vec & smooth transport source are populated
IF(use_transport_target .OR. use_fixed_cond)THEN
  state%s_lcfs = tr_s_edge
  IF(use_fixed_cond)THEN
    tan_fixed_source = .TRUE.
    tr_q_coef = 0.0_r8
  END IF
  IF(freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0))THEN
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, tr_T_scale, 0.0_r8, &
      spec, state=state, lam_mu_vec=lam_mu_vec, helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut)
  END IF
  IF(use_eta_vec)THEN
    CALL freeb_project_eta(xmhd_ML_lagrange%current_level, T_vec, tr_T_scale, 0.0_r8, &
      tr_s_edge, xmhd_equil_get_eta(), eta_vac_ratio, eta_vec)
  END IF
ELSE
  IF(freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0))THEN
    CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
      spec, state=state, lam_mu_vec=lam_mu_vec, helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut)
  END IF
  IF(use_eta_vec)THEN
    CALL freeb_project_eta(xmhd_ML_lagrange%current_level, T_vec, T_max, 0.0_r8, &
      state%s_lcfs, xmhd_equil_get_eta(), eta_vac_ratio, eta_vec)
  END IF
  ! Calibrate smooth conduction source Q(u) on the converged state for dp(dB) coupling
  tr_T_scale = T_max
  tr_s_edge = state%s_lcfs
  CALL equil_calibrate_transport_p(xmhd_ML_lagrange, B_fe, T_vec, p_vec, perp_ratio, &
    tr_T_scale, tr_q_coef, tr_fit_err)
END IF
IF(use_eta_vec)THEN
  CALL xmhd_equil_tangent_setup(p_vec, lam_mu_vec, dt_relax, t_fac, eta_vec=eta_vec)
ELSE
  CALL xmhd_equil_tangent_setup(p_vec, lam_mu_vec, dt_relax, t_fac)
END IF
CALL sub_t%tick()
CALL equil_dp_tan_setup(dp_tan_st, xmhd_ML_lagrange, B_fe, T_vec, perp_ratio, tr_T_scale, tr_q_coef)
t_dp_setup = sub_t%tock()
IF(oft_env%head_proc)THEN
  WRITE(*,'(A)')'======================================================'
  WRITE(*,'(A,F8.3,A,F7.3,A,I3,A,L1,A,L1)') &
    'ET-1 TANGENT SETUP: t_Jss_fac=', t_fac, 's  t_AT_setup=', t_dp_setup, &
    's  n_basis=', tan_n_basis, '  couple_dp=', tan_couple_dp, '  couple_dlam=', tan_couple_dlam
  WRITE(*,'(A)')'======================================================'
END IF
!--- Allocate work vectors
CALL xmhd_ML_lagrange%vec_create(dlam_cd)
CALL xmhd_ML_lagrange%vec_create(dlam_adv)
CALL xmhd_ML_lagrange%vec_create(lam_p)
CALL xmhd_ML_lagrange%vec_create(lam_m)
CALL xmhd_ML_lagrange%vec_create(T_pert)
CALL xmhd_ML_lagrange%vec_create(dp_vec)
CALL xmhd_ML_lagrange%vec_create(dT_vec)
CALL xmhd_ML_hcurl_grad%vec_create(dB_froz)
CALL xmhd_ML_hcurl_grad%vec_create(dB_coup)
CALL xmhd_ML_hcurl_grad%vec_create(dB_tmp)
CALL xmhd_ML_hcurl_grad%vec_create(B_pert)
CALL xmhd_ML_hcurl_grad%vec_create(w_vec)
CALL xmhd_ML_vlagrange%vec_create(dV_tmp)
b0_norm = SQRT(MAX(B_vec%dot(B_vec), 1.0d-30))
p0_norm = SQRT(MAX(p_vec%dot(p_vec), 1.0d-30))
t0_norm = SQRT(MAX(T_vec%dot(T_vec), 1.0d-30))
!--- Basis state for pure ECCD perturbation projection (MUST copy psi_t so use_psi_lam=T!)
CALL equil_bs_init(st_cd, ns, ntr, nfp, 1, qs_N)
st_cd%s_lcfs = tr_s_edge
st_cd%s_grid = state%s_grid
st_cd%s_psi  = state%s_psi
st_cd%psi_t  = state%psi_t
st_cd%Phi_t  = state%Phi_t
st_cd%Phi_lcfs = state%Phi_lcfs
st_cd%lam_bs = 0.0_r8
CALL equil_bs_init(st_tr, ns, ntr, nfp, 1, qs_N)
st_tr%s_lcfs = state%s_lcfs
st_tr%s_grid = state%s_grid
st_tr%s_psi  = state%s_psi
st_tr%psi_t  = state%psi_t
st_tr%Phi_t  = state%Phi_t
st_tr%Phi_lcfs = state%Phi_lcfs
!--- Allocate outer Arnoldi GMRES Krylov storage
ALLOCATE(Q_basis(tan_max_outer + 1))
DO jm = 1, tan_max_outer + 1
  CALL xmhd_ML_hcurl_grad%vec_create(Q_basis(jm)%f)
END DO
ALLOCATE(H(tan_max_outer + 1, tan_max_outer), cs(tan_max_outer), sn(tan_max_outer), &
  g_rhs(tan_max_outer + 1), y_sol(tan_max_outer))
!--- Loop over M ECCD basis perturbations (reusing the SINGLE J_ss & A_T setup!)
DO kb = 1, tan_n_basis
  WRITE(ktag, '(A,I2.2)') 'k', kb
  CALL update_lam_cd_profile(st_cd, tan_dI_kA(kb) * 1.0d3, tan_s0(kb), tan_sigma(kb))
  CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_vec, tr_T_scale, 0.0_r8, &
    spec, state=st_cd, lam_mu_vec=dlam_cd)
  !--- Pass 0: 1-shot frozen-(p, lam*) linear tangent solve
  CALL xmhd_equil_tangent_solve(dlam_cd, dB_froz, dV_tmp, lits_f, t_froz)
  dB_f_rel = SQRT(MAX(dB_froz%dot(dB_froz), 0.0_r8)) / b0_norm
  IF(tan_save_frozen)THEN
    CALL xmhd_ML_hcurl_grad%current_level%vec_save(dB_froz, TRIM(out_prefix)//'_tan_dB_froz_'//TRIM(ktag)//'.h5', 'dB', append=.FALSE.)
    IF(tan_trace_basis)THEN
      CALL B_pert%add(0.0_r8, 1.0_r8, B_vec); CALL B_pert%add(1.0_r8, 1.0_r8, dB_froz)
      Btmp_fe%u => B_pert; CALL Btmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
      Jtmp_fe%u => B_pert; CALL Jtmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
      CALL equil_volume_binning(mg_mesh%mesh, Btmp_fe, Jtmp_fe, T_fe, T_max, 0.0_r8, st_tr, 2*order+2)
      CALL equil_trace_surfaces(mg_mesh, Btmp_fe, T_fe, T_max, 0.0_r8, st_tr, nfp_trace=nfp_trace, &
        poinc_file=TRIM(out_prefix)//'_tan_froz_'//TRIM(ktag)//'_plus_poinc.dat', phi_launch=phi_launch_rad)
      CALL equil_compute_bootstrap(spec, st_tr, omega=0.0_r8, bs_residual=bs_res_loc)
      CALL equil_write_profile_table(st_tr, spec, TRIM(out_prefix)//'_tan_froz_'//TRIM(ktag)//'_plus_prof.dat')
      CALL Btmp_fe%delete(); CALL Jtmp_fe%delete()
      CALL B_pert%add(0.0_r8, 1.0_r8, B_vec); CALL B_pert%add(1.0_r8, -1.0_r8, dB_froz)
      Btmp_fe%u => B_pert; CALL Btmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
      Jtmp_fe%u => B_pert; CALL Jtmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
      CALL equil_volume_binning(mg_mesh%mesh, Btmp_fe, Jtmp_fe, T_fe, T_max, 0.0_r8, st_tr, 2*order+2)
      CALL equil_trace_surfaces(mg_mesh, Btmp_fe, T_fe, T_max, 0.0_r8, st_tr, nfp_trace=nfp_trace, &
        poinc_file=TRIM(out_prefix)//'_tan_froz_'//TRIM(ktag)//'_minus_poinc.dat', phi_launch=phi_launch_rad)
      CALL equil_compute_bootstrap(spec, st_tr, omega=0.0_r8, bs_residual=bs_res_loc)
      CALL equil_write_profile_table(st_tr, spec, TRIM(out_prefix)//'_tan_froz_'//TRIM(ktag)//'_minus_prof.dat')
      CALL Btmp_fe%delete(); CALL Jtmp_fe%delete()
    END IF
  END IF
  !--- Coupled (dB, dp, dlam_adv) Outer Arnoldi GMRES on (I - K) dB = dB_froz
  CALL tan_timer%tick()
  lits_tot = lits_f
  m_act = 0
  rel_res_out = 0.0_r8
  IF(tan_couple_dp)THEN
    beta0 = SQRT(MAX(dB_froz%dot(dB_froz), 0.0_r8))
    IF(beta0 > 1.0d-30)THEN
      CALL Q_basis(1)%f%add(0.0_r8, 1.0_r8 / beta0, dB_froz)
      H = 0.0_r8; cs = 0.0_r8; sn = 0.0_r8; g_rhs = 0.0_r8; g_rhs(1) = beta0
      DO jm = 1, tan_max_outer
        m_act = jm
        ! Evaluate K(q_jm): dp(q_jm), dT(q_jm), optional dlam_adv(dT), then J_ss^{-1} f(dlam_adv, dp)
        dB_fe%u => Q_basis(jm)%f; CALL dB_fe%setup(xmhd_ML_hcurl_grad%current_level)
        CALL equil_dp_tan_apply(dp_tan_st, xmhd_ML_lagrange, B_fe, dB_fe, T_vec, p_vec, &
          dp_vec, dT_out=dT_vec, fixed_source=tan_fixed_source)
        CALL dB_fe%delete()
        CALL dlam_adv%set(0.0_r8)
        IF(tan_couple_dlam .AND. (freeze_lam_bs .OR. (LEN_TRIM(ext_lam_file) > 0)))THEN
          dt_norm = SQRT(MAX(dT_vec%dot(dT_vec), 0.0_r8))
          IF(dt_norm > 1.0d-30)THEN
            eps_T = 1.0d-4 * t0_norm / dt_norm
            CALL T_pert%add(0.0_r8, 1.0_r8, T_vec); CALL T_pert%add(1.0_r8, eps_T, dT_vec)
            CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_pert, tr_T_scale, 0.0_r8, &
              spec, state=state, lam_mu_vec=lam_p, helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut)
            CALL T_pert%add(0.0_r8, 1.0_r8, T_vec); CALL T_pert%add(1.0_r8, -eps_T, dT_vec)
            CALL equil_project_profiles(xmhd_ML_lagrange%current_level, T_pert, tr_T_scale, 0.0_r8, &
              spec, state=state, lam_mu_vec=lam_m, helical_flatten=helical_bs_flatten, helical_cut=helical_bs_cut)
            CALL dlam_adv%add(0.0_r8, 0.5_r8 / eps_T, lam_p)
            CALL dlam_adv%add(1.0_r8, -0.5_r8 / eps_T, lam_m)
          END IF
        END IF
        CALL xmhd_equil_tangent_solve(dlam_adv, dB_tmp, dV_tmp, lits_m, t_sol_m, dp_vec=dp_vec)
        lits_tot = lits_tot + lits_m
        ! w = (I - K) q_jm = q_jm - dB_tmp
        CALL w_vec%add(0.0_r8, 1.0_r8, Q_basis(jm)%f)
        CALL w_vec%add(1.0_r8, -1.0_r8, dB_tmp)
        ! Modified Gram-Schmidt
        DO im = 1, jm
          H(im, jm) = w_vec%dot(Q_basis(im)%f)
          CALL w_vec%add(1.0_r8, -H(im, jm), Q_basis(im)%f)
        END DO
        h_norm = SQRT(MAX(w_vec%dot(w_vec), 0.0_r8))
        H(jm + 1, jm) = h_norm
        IF(h_norm > 1.0d-14)CALL Q_basis(jm + 1)%f%add(0.0_r8, 1.0_r8 / h_norm, w_vec)
        ! Apply previous Givens rotations to column jm
        DO im = 1, jm - 1
          tmp1 =  cs(im) * H(im, jm) + sn(im) * H(im + 1, jm)
          tmp2 = -sn(im) * H(im, jm) + cs(im) * H(im + 1, jm)
          H(im, jm) = tmp1; H(im + 1, jm) = tmp2
        END DO
        r_val = SQRT(H(jm, jm)**2 + H(jm + 1, jm)**2)
        IF(r_val > 1.0d-30)THEN
          cs(jm) = H(jm, jm) / r_val
          sn(jm) = H(jm + 1, jm) / r_val
        ELSE
          cs(jm) = 1.0_r8; sn(jm) = 0.0_r8
        END IF
        H(jm, jm) = cs(jm) * H(jm, jm) + sn(jm) * H(jm + 1, jm)
        H(jm + 1, jm) = 0.0_r8
        tmp1 =  cs(jm) * g_rhs(jm) + sn(jm) * g_rhs(jm + 1)
        tmp2 = -sn(jm) * g_rhs(jm) + cs(jm) * g_rhs(jm + 1)
        g_rhs(jm) = tmp1; g_rhs(jm + 1) = tmp2
        rel_res_out = ABS(g_rhs(jm + 1)) / beta0
        IF(rel_res_out < tan_outer_rtol .OR. h_norm < 1.0d-14)EXIT
      END DO
      ! Back-substitute upper triangular H(1:m_act, 1:m_act) y = g_rhs(1:m_act)
      y_sol = 0.0_r8
      DO im = m_act, 1, -1
        tmp1 = g_rhs(im)
        DO jm = im + 1, m_act
          tmp1 = tmp1 - H(im, jm) * y_sol(jm)
        END DO
        IF(ABS(H(im, im)) > 1.0d-30)y_sol(im) = tmp1 / H(im, im)
      END DO
      CALL dB_coup%set(0.0_r8)
      DO im = 1, m_act
        CALL dB_coup%add(1.0_r8, y_sol(im), Q_basis(im)%f)
      END DO
      ! Final consistent dp_vec for converged dB_coup
      dB_fe%u => dB_coup; CALL dB_fe%setup(xmhd_ML_hcurl_grad%current_level)
      CALL equil_dp_tan_apply(dp_tan_st, xmhd_ML_lagrange, B_fe, dB_fe, T_vec, p_vec, &
        dp_vec, dT_out=dT_vec, fixed_source=tan_fixed_source)
      CALL dB_fe%delete()
    ELSE
      CALL dB_coup%set(0.0_r8)
      CALL dp_vec%set(0.0_r8)
    END IF
  ELSE
    CALL dB_coup%add(0.0_r8, 1.0_r8, dB_froz)
    CALL dp_vec%set(0.0_r8)
  END IF
  t_coup = t_froz + tan_timer%tock()
  dB_c_rel = SQRT(MAX(dB_coup%dot(dB_coup), 0.0_r8)) / b0_norm
  dp_c_rel = SQRT(MAX(dp_vec%dot(dp_vec), 0.0_r8)) / p0_norm
  !--- Save coupled dB, dp & dT to HDF5 for instant linear combination & L2 verification
  CALL xmhd_ML_hcurl_grad%current_level%vec_save(dB_coup, TRIM(out_prefix)//'_tan_dB_'//TRIM(ktag)//'.h5', 'dB', append=.FALSE.)
  CALL xmhd_ML_lagrange%current_level%vec_save(dp_vec, TRIM(out_prefix)//'_tan_dB_'//TRIM(ktag)//'.h5', 'dp', append=.TRUE.)
  CALL xmhd_ML_lagrange%current_level%vec_save(dT_vec, TRIM(out_prefix)//'_tan_dB_'//TRIM(ktag)//'.h5', 'dT', append=.TRUE.)
  t_tr = 0.0_r8
  IF(tan_trace_basis)THEN
    CALL sub_t%tick()
    CALL B_pert%add(0.0_r8, 1.0_r8, B_vec); CALL B_pert%add(1.0_r8, 1.0_r8, dB_coup)
    CALL T_pert%add(0.0_r8, 1.0_r8, T_vec); CALL T_pert%add(1.0_r8, 1.0_r8, dT_vec)
    Btmp_fe%u => B_pert; CALL Btmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
    Jtmp_fe%u => B_pert; CALL Jtmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
    Ttmp_fe%u => T_pert; CALL Ttmp_fe%setup(xmhd_ML_lagrange%current_level)
    CALL equil_volume_binning(mg_mesh%mesh, Btmp_fe, Jtmp_fe, Ttmp_fe, T_max, 0.0_r8, st_tr, 2*order+2)
    CALL equil_trace_surfaces(mg_mesh, Btmp_fe, Ttmp_fe, T_max, 0.0_r8, st_tr, nfp_trace=nfp_trace, &
      poinc_file=TRIM(out_prefix)//'_tan_'//TRIM(ktag)//'_plus_poinc.dat', phi_launch=phi_launch_rad)
    CALL equil_compute_bootstrap(spec, st_tr, omega=0.0_r8, bs_residual=bs_res_loc)
    CALL equil_write_profile_table(st_tr, spec, TRIM(out_prefix)//'_tan_'//TRIM(ktag)//'_plus_prof.dat')
    CALL Btmp_fe%delete(); CALL Jtmp_fe%delete(); CALL Ttmp_fe%delete()
    CALL B_pert%add(0.0_r8, 1.0_r8, B_vec); CALL B_pert%add(1.0_r8, -1.0_r8, dB_coup)
    CALL T_pert%add(0.0_r8, 1.0_r8, T_vec); CALL T_pert%add(1.0_r8, -1.0_r8, dT_vec)
    Btmp_fe%u => B_pert; CALL Btmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
    Jtmp_fe%u => B_pert; CALL Jtmp_fe%setup(xmhd_ML_hcurl_grad%current_level)
    Ttmp_fe%u => T_pert; CALL Ttmp_fe%setup(xmhd_ML_lagrange%current_level)
    CALL equil_volume_binning(mg_mesh%mesh, Btmp_fe, Jtmp_fe, Ttmp_fe, T_max, 0.0_r8, st_tr, 2*order+2)
    CALL equil_trace_surfaces(mg_mesh, Btmp_fe, Ttmp_fe, T_max, 0.0_r8, st_tr, nfp_trace=nfp_trace, &
      poinc_file=TRIM(out_prefix)//'_tan_'//TRIM(ktag)//'_minus_poinc.dat', phi_launch=phi_launch_rad)
    CALL equil_compute_bootstrap(spec, st_tr, omega=0.0_r8, bs_residual=bs_res_loc)
    CALL equil_write_profile_table(st_tr, spec, TRIM(out_prefix)//'_tan_'//TRIM(ktag)//'_minus_prof.dat')
    CALL Btmp_fe%delete(); CALL Jtmp_fe%delete(); CALL Ttmp_fe%delete()
    t_tr = sub_t%tock()
  END IF
  IF(oft_env%head_proc)THEN
    WRITE(*,'(A,I2,A,F5.2,A,F5.2,A,F6.2,A,F6.3,A,F6.3,A,I2,A,ES9.2,A,I4,A,3ES10.2,A,F6.2)') &
      'TAN_BASIS k=', kb, ' s0=', tan_s0(kb), ' sig=', tan_sigma(kb), ' dI=', tan_dI_kA(kb), &
      'kA  t_froz=', t_froz, 's  t_coup=', t_coup, 's  m=', m_act, ' res=', rel_res_out, &
      ' lits=', lits_tot, '  |dBf|,|dBc|,|dp|=', dB_f_rel, dB_c_rel, dp_c_rel, '  t_tr=', t_tr
  END IF
END DO
!--- Clean up tangent work objects
DO jm = 1, tan_max_outer + 1
  CALL Q_basis(jm)%f%delete(); DEALLOCATE(Q_basis(jm)%f)
END DO
DEALLOCATE(Q_basis, H, cs, sn, g_rhs, y_sol)
CALL dlam_cd%delete(); DEALLOCATE(dlam_cd)
CALL dlam_adv%delete(); DEALLOCATE(dlam_adv)
CALL lam_p%delete(); DEALLOCATE(lam_p)
CALL lam_m%delete(); DEALLOCATE(lam_m)
CALL T_pert%delete(); DEALLOCATE(T_pert)
CALL dp_vec%delete(); DEALLOCATE(dp_vec)
CALL dT_vec%delete(); DEALLOCATE(dT_vec)
CALL dB_froz%delete(); DEALLOCATE(dB_froz)
CALL dB_coup%delete(); DEALLOCATE(dB_coup)
CALL dB_tmp%delete(); DEALLOCATE(dB_tmp)
CALL B_pert%delete(); DEALLOCATE(B_pert)
CALL w_vec%delete(); DEALLOCATE(w_vec)
CALL dV_tmp%delete(); DEALLOCATE(dV_tmp)
CALL equil_bs_delete(st_cd)
CALL equil_bs_delete(st_tr)
CALL equil_dp_tan_delete(dp_tan_st)
CALL xmhd_equil_tangent_cleanup()
END SUBROUTINE run_eccd_tangent_driver
! Populate normalized Gaussian force-free RF/ECCD profile state%lam_cd(0:ns) on uniform s_psi in [0,1]
SUBROUTINE update_lam_cd_profile(st, I_tgt, s0, sig)
TYPE(equil_bs_state), INTENT(inout) :: st
REAL(r8), INTENT(in) :: I_tgt, s0, sig
INTEGER(i4) :: j
REAL(r8) :: sj, g_int, phi_ref, sig_use
sig_use = MAX(sig, 1.0d-3)
DO j = 0, st%ns
  sj = REAL(j, r8) / REAL(st%ns, r8)
  st%lam_cd(j) = EXP(-0.5_r8 * ((sj - s0) / sig_use)**2)
END DO
! Taper smoothly to zero at boundary s_psi = 1
st%lam_cd(st%ns) = 0.0_r8
! Normalize int_0^1 lam_cd(s_psi) * Phi_lcfs ds_psi = I_tgt
g_int = (0.5_r8 * (st%lam_cd(0) + st%lam_cd(st%ns)) + SUM(st%lam_cd(1:st%ns-1))) / REAL(st%ns, r8)
phi_ref = st%Phi_lcfs
IF(ABS(phi_ref) < 1.0d-12)phi_ref = st%Phi_t
IF(ABS(g_int * phi_ref) > 1.0d-12)THEN
  st%lam_cd = st%lam_cd * (I_tgt / (g_int * phi_ref))
ELSE
  st%lam_cd = 0.0_r8
END IF
END SUBROUTINE update_lam_cd_profile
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
