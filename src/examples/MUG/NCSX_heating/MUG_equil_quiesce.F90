!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
!> @file MUG_equil_quiesce.F90
!>
!> Dynamical 7-field MHD quiescence & tangent-GMRES verification driver (WP5).
!> Loads a converged equilibrium checkpoint (`B`, `p`) produced by `MUG_ncsx_equil`
!> and hands it directly to unmodified time-dependent `xmhd::xmhd_run` with
!> `xmhd_advec=T`, `xmhd_adv_den=T`, `xmhd_adv_temp=T`, realistic mass (`mu_ion=2`),
!> low viscosity, and NO external `grad(p)` projection.
!------------------------------------------------------------------------------
MODULE equil_quiesce_probe_mod
USE oft_base
USE oft_quadrature
USE oft_mesh_type, ONLY: oft_mesh, cell_is_curved
USE oft_la_base, ONLY: oft_vector
USE oft_lag_operators, ONLY: oft_lag_rinterp, oft_lag_vrinterp
USE oft_hcurl_grad_operators, ONLY: oft_hcurl_grad_rinterp
USE mhd_utils, ONLY: elec_charge, mu0, proton_mass
USE xmhd, ONLY: oft_xmhd_probe, xmhd_sub_fields, xmhd_ML_hcurl_grad, &
  xmhd_ML_lagrange, xmhd_ML_vlagrange
IMPLICIT NONE
#include "local.h"

TYPE, EXTENDS(oft_xmhd_probe) :: quiesce_probe
  CLASS(oft_mesh), POINTER :: mesh => NULL()
  CLASS(oft_vector), POINTER :: B0 => NULL()
  INTEGER(i4) :: nfp = 3
  INTEGER(i4) :: taxis = 1
  INTEGER(i4) :: qord = 4
  INTEGER(i4) :: io_unit = -1
  REAL(r8) :: mu_ion = 2.0_r8
  REAL(r8) :: te_factor = 1.0_r8
  REAL(r8) :: v_A = 1.0d6
  REAL(r8) :: tau_A = 1.0d-6
  REAL(r8) :: B_rms0 = 1.0_r8
  REAL(r8) :: B_l2_0 = 1.0_r8
  REAL(r8) :: R_ax_init = 1.5_r8
  REAL(r8) :: Z_ax_init = 0.0_r8
  CHARACTER(LEN=256) :: hist_file = 'quiesce_hist.dat'
CONTAINS
  PROCEDURE :: setup => quiesce_probe_setup
  PROCEDURE :: apply => quiesce_probe_apply
  PROCEDURE :: flush => quiesce_probe_flush
END TYPE quiesce_probe
CONTAINS

SUBROUTINE quiesce_probe_setup(self, mesh, B0, nfp, taxis, qord, mu_ion, te_factor, v_A, tau_A, B_rms0, B_l2_0, hist_file)
CLASS(quiesce_probe), INTENT(inout) :: self
CLASS(oft_mesh), TARGET, INTENT(in) :: mesh
CLASS(oft_vector), TARGET, INTENT(in) :: B0
INTEGER(i4), INTENT(in) :: nfp, taxis, qord
REAL(r8), INTENT(in) :: mu_ion, te_factor, v_A, tau_A, B_rms0, B_l2_0
CHARACTER(LEN=*), INTENT(in) :: hist_file
self%mesh => mesh
self%B0 => B0
self%nfp = nfp
self%taxis = taxis
self%qord = qord
self%mu_ion = mu_ion
self%te_factor = te_factor
self%v_A = v_A
self%tau_A = tau_A
self%B_rms0 = B_rms0
self%B_l2_0 = B_l2_0
self%hist_file = TRIM(hist_file)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=self%io_unit, FILE=TRIM(self%hist_file), STATUS='REPLACE')
  WRITE(self%io_unit, '(A)') '# t[s]  t/tau_A  E_kin[J]  E_th[J]  E_kin/E_th  maxV[m/s]  maxV/vA  dB_L2/B0  max_dB/Brms  R_ax[m]  Z_ax[m]'
  FLUSH(self%io_unit)
END IF
END SUBROUTINE quiesce_probe_setup

SUBROUTINE quiesce_probe_apply(self, sub_fields, t)
CLASS(quiesce_probe), INTENT(inout) :: self
TYPE(xmhd_sub_fields), INTENT(inout) :: sub_fields
REAL(r8), INTENT(in) :: t
INTEGER(i4) :: i, m, ierr
REAL(r8) :: det, vol, goptmp(3,4), pt(3), R, phi, Z, Bv(3), B0v(3), Vv(3), Nv(1), Tv(1)
REAL(r8) :: acc_loc(4), acc_glob(4), max_loc(2), max_glob(2), best_loc(3), best_glob(3)
REAL(r8) :: vmag, dbmag, ekin, eth, ek_eth, vmax_va, db_l2, db_max, R_ax, Z_ax, m_i, nfp_r
LOGICAL :: curved
TYPE(oft_quad_type) :: quad
TYPE(oft_hcurl_grad_rinterp) :: B_int, B0_int
TYPE(oft_lag_vrinterp) :: V_int
TYPE(oft_lag_rinterp) :: N_int, T_int
m_i = self%mu_ion * proton_mass
nfp_r = REAL(self%nfp, r8)
B_int%u => sub_fields%B;   CALL B_int%setup(xmhd_ML_hcurl_grad%current_level)
B0_int%u => self%B0;       CALL B0_int%setup(xmhd_ML_hcurl_grad%current_level)
V_int%u => sub_fields%V;   CALL V_int%setup(xmhd_ML_lagrange%current_level)
N_int%u => sub_fields%Ne;  CALL N_int%setup(xmhd_ML_lagrange%current_level)
T_int%u => sub_fields%Ti;  CALL T_int%setup(xmhd_ML_lagrange%current_level)
CALL self%mesh%quad_rule(self%qord, quad)
acc_loc = 0.0_r8
max_loc = 0.0_r8
best_loc = (/ -1.0d30, 0.0_r8, 0.0_r8 /)
DO i = 1, self%mesh%nc
  curved = cell_is_curved(self%mesh, i)
  IF(.NOT.curved)CALL self%mesh%jacobian(i, quad%pts(:,1), goptmp, vol)
  DO m = 1, quad%np
    IF(curved)CALL self%mesh%jacobian(i, quad%pts(:,m), goptmp, vol)
    det = vol * quad%wts(m)
    CALL B_int%interp(i, quad%pts(:,m), goptmp, Bv)
    CALL B0_int%interp(i, quad%pts(:,m), goptmp, B0v)
    CALL V_int%interp(i, quad%pts(:,m), goptmp, Vv)
    CALL N_int%interp(i, quad%pts(:,m), goptmp, Nv)
    CALL T_int%interp(i, quad%pts(:,m), goptmp, Tv)
    vmag = SQRT(SUM(Vv**2))
    dbmag = SQRT(SUM((Bv - B0v)**2))
    acc_loc(1) = acc_loc(1) + 0.5_r8 * m_i * MAX(Nv(1), 0.0_r8) * SUM(Vv**2) * det * nfp_r
    acc_loc(2) = acc_loc(2) + 1.5_r8 * (1.0_r8 + self%te_factor) * elec_charge * MAX(Nv(1), 0.0_r8) * MAX(Tv(1), 0.0_r8) * det * nfp_r
    acc_loc(3) = acc_loc(3) + SUM((Bv - B0v)**2) * det * nfp_r
    acc_loc(4) = acc_loc(4) + SUM(B0v**2) * det * nfp_r
    max_loc(1) = MAX(max_loc(1), vmag)
    max_loc(2) = MAX(max_loc(2), dbmag)
    pt = self%mesh%log2phys(i, quad%pts(:,m))
    IF(self%taxis == 1)THEN
      R = SQRT(pt(2)**2 + pt(3)**2)
      phi = ATAN2(pt(3), pt(2))
      Z = pt(1)
    ELSE
      R = SQRT(pt(1)**2 + pt(2)**2)
      phi = ATAN2(pt(2), pt(1))
      Z = pt(3)
    END IF
    IF(ABS(phi) <= 0.08_r8 .AND. Tv(1) > best_loc(1))THEN
      best_loc(1) = Tv(1)
      best_loc(2) = R
      best_loc(3) = Z
    END IF
  END DO
END DO
CALL quad%delete()
CALL B_int%delete(); CALL B0_int%delete(); CALL V_int%delete()
CALL N_int%delete(); CALL T_int%delete()
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(acc_loc, acc_glob, 4, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(max_loc, max_glob, 2, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(best_loc(1), best_glob(1), 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
IF(best_loc(1) >= best_glob(1) - 1.0d-14 * MAX(ABS(best_glob(1)), 1.0_r8))THEN
  best_loc(1) = 1.0_r8
ELSE
  best_loc = 0.0_r8
END IF
CALL MPI_ALLREDUCE(best_loc, best_glob, 3, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
R_ax = best_glob(2) / MAX(best_glob(1), 1.0_r8)
Z_ax = best_glob(3) / MAX(best_glob(1), 1.0_r8)
#else
acc_glob = acc_loc
max_glob = max_loc
R_ax = best_loc(2)
Z_ax = best_loc(3)
#endif
ekin = acc_glob(1)
eth = MAX(acc_glob(2), 1.0d-30)
ek_eth = ekin / eth
vmax_va = max_glob(1) / MAX(self%v_A, 1.0_r8)
db_l2 = SQRT(acc_glob(3) / MAX(acc_glob(4), 1.0d-30))
db_max = max_glob(2) / MAX(self%B_rms0, 1.0d-30)
IF(oft_env%head_proc)THEN
  WRITE(self%io_unit, '(11ES15.6)') t, t / self%tau_A, ekin, eth, ek_eth, &
    max_glob(1), vmax_va, db_l2, db_max, R_ax, Z_ax
  FLUSH(self%io_unit)
  WRITE(*,'(A,F7.2,A,ES10.3,A,ES10.3,A,ES10.3,A,F8.5)') &
    '  QUIESCE t/tauA=', t / self%tau_A, '  Ek/Eth=', ek_eth, &
    '  maxV/vA=', vmax_va, '  dB/B0=', db_l2, '  R_ax=', R_ax
END IF
END SUBROUTINE quiesce_probe_apply

SUBROUTINE quiesce_probe_flush(self)
CLASS(quiesce_probe), INTENT(inout) :: self
IF(oft_env%head_proc .AND. self%io_unit > 0)FLUSH(self%io_unit)
END SUBROUTINE quiesce_probe_flush
END MODULE equil_quiesce_probe_mod

PROGRAM MUG_equil_quiesce
USE oft_base
USE oft_io, ONLY: oft_file_exist
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_la_base, ONLY: oft_vector
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, oft_hcurl_grad_rinterp, &
  oft_hcurl_grad_dinterp
USE mhd_utils, ONLY: elec_charge, mu0, proton_mass
USE diagnostic, ONLY: scal_int, scal_energy, vec_energy
USE xmhd, ONLY: xmhd_run, xmhd_taxis, den_scale, temp_scale, vel_scale, xmhd_minlev, &
  den_floor, temp_floor, xmhd_sub_fields, xmhd_ML_hcurl, &
  xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, xmhd_ML_lagrange, xmhd_ML_vlagrange
USE equil_quiesce_probe_mod, ONLY: quiesce_probe
IMPLICIT NONE
INTEGER(i4) :: i, ierr, io_unit
REAL(r8) :: volume, b_energy, div_error, p_int, t_max_loc, t_max_glob
REAL(r8) :: B_rms, v_A, a_minor, tau_A
REAL(r8), POINTER :: p_vals(:), t_vals(:)
CLASS(oft_vector), POINTER :: ones, p_vec, B0_vec
TYPE(xmhd_sub_fields) :: ic_fields
TYPE(multigrid_mesh), TARGET :: mg_mesh
TYPE(oft_lag_rinterp) :: scal_interp
TYPE(oft_hcurl_grad_rinterp) :: b_interp
TYPE(oft_hcurl_grad_dinterp) :: div_interp
TYPE(quiesce_probe) :: qprobe
!--- Namelist options
INTEGER(i4) :: order = 2
INTEGER(i4) :: minlev = -1
INTEGER(i4) :: nfp = 3
INTEGER(i4) :: taxis = 1
REAL(r8) :: n0 = 6.0d19
REAL(r8) :: mu_ion = 2.0_r8
REAL(r8) :: R0_ref = 1.44_r8
REAL(r8) :: t_edge_floor = 50.0_r8
REAL(r8) :: te_factor = 1.0_r8
CHARACTER(LEN=256) :: equil_file = 'equil_in.h5'
CHARACTER(LEN=256) :: out_prefix = 'quiesce'
LOGICAL :: pm = .FALSE.
NAMELIST/equil_quiesce_options/order,minlev,nfp,taxis,n0,mu_ion,R0_ref, &
  t_edge_floor,te_factor,equil_file,out_prefix,pm

CALL oft_init
OPEN(NEWUNIT=io_unit, FILE=oft_env%ifile)
READ(io_unit, equil_quiesce_options, IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr < 0)CALL oft_abort('No "equil_quiesce_options" found in input file.', 'MUG_equil_quiesce', __FILE__)
IF(ierr > 0)CALL oft_abort('Error parsing "equil_quiesce_options" in input file.', 'MUG_equil_quiesce', __FILE__)
!--- Construct mesh and FE hierarchy
CALL multigrid_construct(mg_mesh)
ALLOCATE(xmhd_ML_lagrange, xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh, order, xmhd_ML_lagrange, ML_vlag_obj=xmhd_ML_vlagrange, minlev=minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
ALLOCATE(xmhd_ML_H1)
CALL oft_h1_setup(mg_mesh, order + 1, xmhd_ML_H1, minlev=minlev)
CALL h1_setup_interp(xmhd_ML_H1)
ALLOCATE(xmhd_ML_hcurl)
CALL oft_hcurl_setup(mg_mesh, order, xmhd_ML_hcurl, minlev=minlev)
CALL hcurl_setup_interp(xmhd_ML_hcurl)
ALLOCATE(xmhd_ML_hcurl_grad, xmhd_ML_H1grad)
CALL oft_hcurl_grad_setup(xmhd_ML_hcurl, xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, minlev=minlev)
CALL hcurl_grad_setup_interp(xmhd_ML_hcurl_grad, xmhd_ML_H1)
!--- Load converged equilibrium B and p from HDF5 checkpoint
IF(.NOT.oft_file_exist(TRIM(equil_file))) &
  CALL oft_abort('equil_file does not exist', 'MUG_equil_quiesce', __FILE__)
CALL xmhd_ML_hcurl_grad%vec_create(ic_fields%B)
CALL xmhd_ML_hcurl_grad%current_level%vec_load(ic_fields%B, TRIM(equil_file), 'B')
CALL xmhd_ML_hcurl_grad%vec_create(B0_vec)
CALL B0_vec%add(0.0_r8, 1.0_r8, ic_fields%B)
CALL xmhd_ML_vlagrange%vec_create(ic_fields%V)
CALL ic_fields%V%set(0.0_r8)
CALL xmhd_ML_lagrange%vec_create(ic_fields%Ne)
CALL ic_fields%Ne%set(n0)
CALL xmhd_ML_lagrange%vec_create(p_vec)
CALL xmhd_ML_lagrange%current_level%vec_load(p_vec, TRIM(equil_file), 'p')
!--- Map p(x) [Pa] -> Ti(x) [eV] so (1 + te_factor)*n0*e*Ti = p(x) identically in unmodified xmhd.F90
CALL xmhd_ML_lagrange%vec_create(ic_fields%Ti)
NULLIFY(p_vals, t_vals)
CALL p_vec%get_local(p_vals)
ALLOCATE(t_vals(SIZE(p_vals)))
DO i = 1, SIZE(p_vals)
  t_vals(i) = MAX(p_vals(i) / ((1.0_r8 + te_factor) * n0 * elec_charge), t_edge_floor)
END DO
CALL ic_fields%Ti%restore_local(t_vals)
t_max_loc = MAXVAL(t_vals)
DEALLOCATE(p_vals, t_vals)
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(t_max_loc, t_max_glob, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#else
t_max_glob = t_max_loc
#endif
den_scale = n0
den_floor = n0 * 1.0d-2
vel_scale = -1.0_r8
temp_scale = -1.0_r8
temp_floor = MAX(t_edge_floor * 0.2_r8, 1.0_r8)
!--- Print initial equilibrium diagnostics and compute Alfven units
CALL xmhd_ML_lagrange%vec_create(ones)
CALL ones%set(1.0_r8)
scal_interp%u => ones; CALL scal_interp%setup(xmhd_ML_lagrange%current_level)
volume = scal_int(mg_mesh%mesh, scal_interp, 2*order+2)
CALL scal_interp%delete(); CALL ones%delete(); DEALLOCATE(ones)
scal_interp%u => p_vec; CALL scal_interp%setup(xmhd_ML_lagrange%current_level)
p_int = scal_int(mg_mesh%mesh, scal_interp, 2*order+2)
CALL scal_interp%delete(); CALL p_vec%delete(); DEALLOCATE(p_vec)
b_interp%u => ic_fields%B; CALL b_interp%setup(xmhd_ML_hcurl_grad%current_level)
b_energy = vec_energy(mg_mesh%mesh, b_interp, 2*order+2)
CALL b_interp%delete()
div_interp%u => ic_fields%B; CALL div_interp%setup(xmhd_ML_hcurl_grad%current_level)
div_error = scal_energy(mg_mesh%mesh, div_interp, 2*order+2)
CALL div_interp%delete()
B_rms = SQRT(b_energy / MAX(volume, 1.0d-30))
v_A = B_rms / SQRT(mu0 * n0 * mu_ion * proton_mass)
a_minor = SQRT(MAX(REAL(nfp, r8) * volume / (2.0_r8 * pi**2 * MAX(R0_ref, 0.1_r8)), 1.0d-6))
tau_A = a_minor / MAX(v_A, 1.0_r8)
IF(oft_env%head_proc)THEN
  WRITE(*,'(A)')'======================================================'
  WRITE(*,'(2A)')'WP5 Dynamical 7-Field Quiescence Handoff from ', TRIM(equil_file)
  WRITE(*,'(2X,A,ES12.4,A,F8.4,A)')'Vol/per [m^3] = ', volume, '  <beta> = ', &
    200.0_r8 * mu0 * p_int / MAX(b_energy, 1.0d-30), '%'
  WRITE(*,'(2X,A,ES12.4,A,ES12.4)')'T_max [eV]    = ', t_max_glob, '  RMS div(B) = ', SQRT(div_error / MAX(volume, 1.0d-30))
  WRITE(*,'(2X,A,F7.4,A,ES11.4,A,F6.3,A,ES11.4)')'B_rms [T]=', B_rms, '  v_A [m/s]=', v_A, &
    '  a [m]=', a_minor, '  tau_A [s]=', tau_A
  WRITE(*,'(A)')'======================================================'
END IF
!--- Setup quiescence probe and run unmodified 7-field dynamical xmhd.F90
CALL qprobe%setup(mg_mesh%mesh, B0_vec, nfp, taxis, 2*order, mu_ion, te_factor, v_A, tau_A, B_rms, &
  SQRT(b_energy * REAL(nfp, r8)), TRIM(out_prefix)//'_hist.dat')
CALL qprobe%apply(ic_fields, 0.0_r8)
oft_env%pm = pm
xmhd_taxis = taxis
xmhd_minlev = minlev
CALL xmhd_run(ic_fields, probes=qprobe)
IF(oft_env%head_proc .AND. qprobe%io_unit > 0)CLOSE(qprobe%io_unit)
CALL B0_vec%delete(); DEALLOCATE(B0_vec)
CALL oft_finalize
END PROGRAM MUG_equil_quiesce
