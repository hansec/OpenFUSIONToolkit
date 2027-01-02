!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Standalone verification driver for the 3D Redl-Landreman bootstrap & diagnostic
! pipeline (Phase 2.3):
!   mode = 1: Axisymmetric circular tokamak analytic field benchmark
!   mode = 2: NCSX vacuum field (taylor_vacuum) + P1/P2 bootstrap prediction
!---------------------------------------------------------------------------------
MODULE bs_check_helpers
USE oft_base
USE fem_utils, ONLY: fem_interp
USE xmhd_equil_diag, ONLY: equil_cyl_coords, equil_grad_phi
IMPLICIT NONE
REAL(r8) :: tok_R0 = 1.5_r8
REAL(r8) :: tok_a  = 0.35_r8
REAL(r8) :: tok_F0 = 2.25_r8
REAL(r8) :: tok_q0 = 2.0_r8
INTEGER(i4) :: tok_taxis = 1

! Analytic divergence-free axisymmetric tokamak magnetic field:
!   B = F0*grad(phi) + grad(phi) x grad(psi_p),  psi_p = c * r^2,  c = F0/(2*q0*R0)
! In right-handed (R, phi, Z): B_phi = F0/R, B_theta_RH = 2*c*r/R
TYPE, EXTENDS(fem_interp) :: tok_B_interp
CONTAINS
  PROCEDURE :: interp => tok_B_apply
END TYPE tok_B_interp

! Exact curl(B) = J_mu = +Delta*(psi_p) * grad(phi)
! For psi_p = c*( (R-R0)^2 + Z^2 ):
!   Delta*(psi_p) = R*d/dR( (1/R)*2*c*(R-R0) ) + 2*c = 2*c*(R0/R) + 2*c = 2*c*(1 + R0/R)
TYPE, EXTENDS(fem_interp) :: tok_J_interp
CONTAINS
  PROCEDURE :: interp => tok_J_apply
END TYPE tok_J_interp

! Analytic flux-surface marker T = 1 - (r/a)^2 (so s = 1 - T = (r/a)^2)
TYPE, EXTENDS(fem_interp) :: tok_T_interp
CONTAINS
  PROCEDURE :: interp => tok_T_apply
END TYPE tok_T_interp

CONTAINS
SUBROUTINE tok_B_apply(self, cell, f, gop, val)
CLASS(tok_B_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3), R, phi, Z, c, gphi(3), gpsi(3), eR(3), eZ(3)
pt = self%mesh%log2phys(cell, f)
CALL equil_cyl_coords(pt, tok_taxis, R, phi, Z)
gphi = equil_grad_phi(pt, tok_taxis)
c = tok_F0 / (2.0_r8 * tok_q0 * tok_R0)
IF(tok_taxis == 1)THEN
  eR = (/ 0.0_r8, pt(2)/R, pt(3)/R /)
  eZ = (/ 1.0_r8, 0.0_r8, 0.0_r8 /)
ELSE
  eR = (/ pt(1)/R, pt(2)/R, 0.0_r8 /)
  eZ = (/ 0.0_r8, 0.0_r8, 1.0_r8 /)
END IF
gpsi = 2.0_r8 * c * ((R - tok_R0) * eR + Z * eZ)
val(1:3) = tok_F0 * gphi + cross_product(gphi, gpsi)
END SUBROUTINE tok_B_apply

SUBROUTINE tok_J_apply(self, cell, f, gop, val)
CLASS(tok_J_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3), R, phi, Z, c, gphi(3), dstar
pt = self%mesh%log2phys(cell, f)
CALL equil_cyl_coords(pt, tok_taxis, R, phi, Z)
gphi = equil_grad_phi(pt, tok_taxis)
c = tok_F0 / (2.0_r8 * tok_q0 * tok_R0)
dstar = 2.0_r8 * c * (1.0_r8 + tok_R0 / R)
val(1:3) = dstar * gphi
END SUBROUTINE tok_J_apply

SUBROUTINE tok_T_apply(self, cell, f, gop, val)
CLASS(tok_T_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3), R, phi, Z, r2
pt = self%mesh%log2phys(cell, f)
CALL equil_cyl_coords(pt, tok_taxis, R, phi, Z)
r2 = ((R - tok_R0)**2 + Z**2) / (tok_a**2)
val(1) = MAX(1.0_r8 - r2, 0.0_r8)
END SUBROUTINE tok_T_apply
END MODULE bs_check_helpers

PROGRAM MUG_ncsx_bs_check
USE oft_base
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_la_base, ONLY: oft_vector
USE fem_base, ONLY: oft_ml_fem_type
USE fem_composite, ONLY: oft_ml_fem_comp_type
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp, oft_lag_project
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, oft_hcurl_grad_rinterp, &
  oft_hcurl_grad_cinterp
USE taylor, ONLY: taylor_vacuum, oft_taylor_ifield
USE xmhd_equil_diag, ONLY: equil_profile_spec, equil_bs_state, equil_bs_init, &
  equil_bs_delete, equil_solve_marker_T, equil_l2_project, equil_project_profiles, &
  equil_volume_binning, equil_trace_surfaces, equil_compute_bootstrap, &
  equil_eval_diagnostics, equil_write_profile_table
USE bs_check_helpers, ONLY: tok_B_interp, tok_J_interp, tok_T_interp, &
  tok_R0, tok_a, tok_F0, tok_q0, tok_taxis
IMPLICIT NONE
INTEGER(i4) :: ierr, io_unit, i
INTEGER(i4) :: mode = 2
INTEGER(i4) :: order = 2
INTEGER(i4) :: nfp = 3
INTEGER(i4) :: ns = 80
INTEGER(i4) :: ntr = 40
INTEGER(i4) :: nfp_trace = 120
INTEGER(i4) :: prof_type = 1
REAL(r8) :: flux = 0.5_r8
REAL(r8) :: n0 = 5.0d19
REAL(r8) :: n_edge = 1.0d19
REAL(r8) :: T0 = 1.5d3
REAL(r8) :: T_edge = 20.0_r8
REAL(r8) :: perp_ratio = 1.0d-4
REAL(r8) :: T_max, rel_res, bs_res, t_elapsed
LOGICAL :: use_solved_T = .TRUE.
CHARACTER(LEN=80) :: out_prefix = 'bs_check'
NAMELIST/bs_check_options/mode,order,nfp,ns,ntr,nfp_trace,prof_type,flux, &
  n0,n_edge,T0,T_edge,perp_ratio,use_solved_T,out_prefix,tok_R0,tok_a,tok_F0,tok_q0
!---
TYPE(multigrid_mesh), TARGET :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_lag, ML_H1, ML_hcurl, ML_H1grad
TYPE(oft_ml_fem_comp_type), TARGET :: ML_hcurl_grad
TYPE(oft_taylor_ifield) :: vac_field
CLASS(oft_vector), POINTER :: B_vec, T_vec, p_vec
TYPE(oft_hcurl_grad_rinterp), TARGET :: B_fe
TYPE(oft_hcurl_grad_cinterp), TARGET :: J_fe
TYPE(oft_lag_rinterp), TARGET :: T_fe
TYPE(tok_B_interp), TARGET :: B_tok
TYPE(tok_J_interp), TARGET :: J_tok
TYPE(tok_T_interp), TARGET :: T_tok
TYPE(equil_profile_spec) :: spec
TYPE(equil_bs_state) :: state
TYPE(oft_timer) :: timer
REAL(r8), PARAMETER :: hcpc(3,1) = RESHAPE([0.d0,1.5d0,0.d0],[3,1])
REAL(r8), PARAMETER :: hcpv(3,1) = RESHAPE([0.d0,0.d0,0.4d0],[3,1])

CALL oft_init
OPEN(NEWUNIT=io_unit, FILE=oft_env%ifile)
READ(io_unit, bs_check_options, IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr /= 0)CALL oft_abort('Error reading bs_check_options', 'MUG_ncsx_bs_check', __FILE__)

CALL multigrid_construct(mg_mesh)
CALL oft_lag_setup(mg_mesh, order, ML_lag, minlev=-1)
CALL lag_setup_interp(ML_lag)

spec%prof_type = prof_type
spec%n0 = n0
spec%n_edge = n_edge
spec%T0 = T0
spec%T_edge = T_edge
spec%Zeff = 1.0_r8
spec%Zion = 1.0_r8

CALL equil_bs_init(state, ns=ns, ntr=ntr, nfp=nfp, taxis=1, helicity_N=0)
CALL ML_lag%vec_create(T_vec)
CALL ML_lag%vec_create(p_vec)

IF(mode == 1)THEN
  !--- Mode 1: Analytic axisymmetric circular tokamak benchmark
  B_tok%mesh => mg_mesh%mesh; B_tok%dim = 3
  J_tok%mesh => mg_mesh%mesh; J_tok%dim = 3
  T_tok%mesh => mg_mesh%mesh; T_tok%dim = 1
  IF(use_solved_T)THEN
    CALL timer%tick()
    CALL equil_solve_marker_T(ML_lag, B_tok, T_vec, perp_ratio, T_max, rel_res)
    t_elapsed = timer%tock()
    IF(oft_env%head_proc)WRITE(*,'(A,F8.3,A,ES11.3,A,ES12.5)') &
      'Solved marker T in ', t_elapsed, ' s, rel_res=', rel_res, ', T_max=', T_max
  ELSE
    CALL equil_l2_project(ML_lag%current_level, T_tok, T_vec)
    T_max = 1.0_r8
  END IF
  T_fe%u => T_vec; CALL T_fe%setup(ML_lag%current_level)
  CALL equil_project_profiles(ML_lag%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec)
  CALL timer%tick()
  IF(use_solved_T)THEN
    CALL equil_volume_binning(mg_mesh%mesh, B_tok, J_tok, T_fe, T_max, 0.0_r8, state, 2*order+2)
    CALL equil_trace_surfaces(mg_mesh, B_tok, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
      poinc_file=TRIM(out_prefix)//'_poinc.dat')
  ELSE
    CALL equil_volume_binning(mg_mesh%mesh, B_tok, J_tok, T_tok, 1.0_r8, 0.0_r8, state, 2*order+2)
    CALL equil_trace_surfaces(mg_mesh, B_tok, T_tok, 1.0_r8, 0.0_r8, state, nfp_trace=nfp_trace, &
      poinc_file=TRIM(out_prefix)//'_poinc.dat')
  END IF
  CALL equil_compute_bootstrap(spec, state, omega=1.0_r8, bs_residual=bs_res)
  CALL equil_eval_diagnostics(mg_mesh%mesh, ML_lag%current_level, B_tok, J_tok, p_vec, T_vec, &
    T_max, 0.0_r8, state, 2*order+2)
  t_elapsed = timer%tock()
  CALL T_fe%delete()
ELSE
  !--- Mode 2: NCSX vacuum field (taylor_vacuum)
  CALL oft_h1_setup(mg_mesh, order + 1, ML_H1, minlev=-1)
  CALL h1_setup_interp(ML_H1)
  CALL oft_hcurl_setup(mg_mesh, order, ML_hcurl, minlev=-1)
  CALL hcurl_setup_interp(ML_hcurl)
  CALL oft_hcurl_grad_setup(ML_hcurl, ML_H1, ML_hcurl_grad, ML_H1grad, minlev=-1)
  CALL hcurl_grad_setup_interp(ML_hcurl_grad, ML_H1)
  CALL vac_field%setup(1, hcpc, hcpv, ML_hcurl=ML_hcurl, ML_h1=ML_H1, &
    ML_hcurl_grad=ML_hcurl_grad, ML_h1grad=ML_H1grad, ML_lagrange=ML_lag)
  CALL taylor_vacuum(vac_field)
  CALL ML_hcurl_grad%vec_create(B_vec)
  CALL B_vec%add(0.0_r8, flux, vac_field%hvac(1)%f)
  CALL vac_field%delete()
  B_fe%u => B_vec; CALL B_fe%setup(ML_hcurl_grad%current_level)
  J_fe%u => B_vec; CALL J_fe%setup(ML_hcurl_grad%current_level)
  !--- Solve frozen-B steady anisotropic heat equation for flux marker T
  CALL timer%tick()
  CALL equil_solve_marker_T(ML_lag, B_fe, T_vec, perp_ratio, T_max, rel_res)
  t_elapsed = timer%tock()
  IF(oft_env%head_proc)WRITE(*,'(A,F8.3,A,ES11.3,A,ES12.5)') &
    'Solved NCSX vacuum marker T in ', t_elapsed, ' s, rel_res=', rel_res, ', T_max=', T_max
  T_fe%u => T_vec; CALL T_fe%setup(ML_lag%current_level)
  CALL equil_project_profiles(ML_lag%current_level, T_vec, T_max, 0.0_r8, spec, p_vec=p_vec)
  !--- Full 3D bootstrap + diagnostic pipeline
  CALL timer%tick()
  CALL equil_volume_binning(mg_mesh%mesh, B_fe, J_fe, T_fe, T_max, 0.0_r8, state, 2*order+2)
  CALL equil_trace_surfaces(mg_mesh, B_fe, T_fe, T_max, 0.0_r8, state, nfp_trace=nfp_trace, &
    poinc_file=TRIM(out_prefix)//'_poinc.dat')
  CALL equil_compute_bootstrap(spec, state, omega=1.0_r8, bs_residual=bs_res)
  CALL equil_eval_diagnostics(mg_mesh%mesh, ML_lag%current_level, B_fe, J_fe, p_vec, T_vec, &
    T_max, 0.0_r8, state, 2*order+2)
  t_elapsed = timer%tock()
  CALL B_fe%delete(); CALL J_fe%delete(); CALL T_fe%delete()
  CALL B_vec%delete(); DEALLOCATE(B_vec)
END IF

CALL equil_write_profile_table(state, spec, TRIM(out_prefix)//'_prof.dat')

IF(oft_env%head_proc)THEN
  WRITE(*,*)
  WRITE(*,'(A)')'======================================================'
  WRITE(*,'(A,F8.3,A)')'3D Bootstrap & Equilibrium Check Complete in ', t_elapsed, ' s'
  WRITE(*,'(A,F10.6)')'  V_tot [m^3]       = ', state%V_tot
  WRITE(*,'(A,F10.6)')'  Phi_t [Wb]        = ', state%Phi_t
  WRITE(*,'(A,F10.3)')'  I_tor [kA]        = ', state%I_tor_tot * 1.0d-3
  WRITE(*,'(A,F10.3)')'  I_bs_pred [kA]    = ', state%I_bs_pred * 1.0d-3
  WRITE(*,'(A,F10.4)')'  <beta> [%]        = ', state%beta_avg * 100.0_r8
  WRITE(*,'(A,2F10.5)')'  Mag axis (R0,Z0)  = ', state%R_ax0, state%Z_ax0
  WRITE(*,'(A,F10.5)')'  Outboard R_out0   = ', state%R_out0
  WRITE(*,'(A,I4,A,I4)')'  Good traced lines = ', COUNT(state%tr_good), ' / ', state%ntr
  WRITE(*,'(A,3F10.5)')'  iota (0, 0.5, 1)  = ', state%iota(0), state%iota(ns/2), state%iota(ns)
  WRITE(*,'(A,3F10.5)')'  eps  (0.1,0.5,0.9)= ', state%eps(ns/10), state%eps(ns/2), state%eps(9*ns/10)
  WRITE(*,'(A,3F10.5)')'  f_t  (0.1,0.5,0.9)= ', state%ft(ns/10), state%ft(ns/2), state%ft(9*ns/10)
  WRITE(*,'(A,3F10.5)')'  G    (0.1,0.5,0.9)= ', state%G_booz(ns/10), state%G_booz(ns/2), state%G_booz(9*ns/10)
  WRITE(*,'(A,3F10.5)')'  B2_tr vs B2_vol @0.5 = ', state%B2_avg(ns/2), state%B2_vol(ns/2)
  WRITE(*,'(A,2ES12.4)')'  F_QS (rel, sax)   = ', state%F_qs_rel, state%F_qs_sax
  WRITE(*,'(A)')'  Traced sample (i, R_start, s_bar, s_std, iota, eps, ft, good):'
  DO i = 1, state%ntr, MAX(1, state%ntr/10)
    WRITE(*,'(2X,I3,F8.4,2F8.4,3F9.5,2X,L1)') i, state%tr_rstart(i), state%tr_sbar(i), &
      state%tr_sstd(i), state%tr_iota(i), state%tr_eps(i), state%tr_ft(i), state%tr_good(i)
  END DO
  WRITE(*,'(A)')'======================================================'
END IF

CALL T_vec%delete(); DEALLOCATE(T_vec)
CALL p_vec%delete(); DEALLOCATE(p_vec)
CALL equil_bs_delete(state)
CALL oft_finalize
END PROGRAM MUG_ncsx_bs_check
