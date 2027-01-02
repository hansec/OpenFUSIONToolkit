!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file mhd_eq3_freeb.F90
!
!> Free-boundary 3D MHD coil Biot-Savart & Level-2 open-boundary harmonic lift module
!!
!! Implements exact free-boundary magnetic field infrastructure for 3D toroidal
!! equilibria on extended plasma + SOL/vacuum single-period meshes:
!! - Standard MAKEGRID/SIMSOPT `coils.*` 3D filament reader (device `(X,Y,Z)` ->
!!   OFT mesh `(Z,X,Y)`) with exact closed-form Hanson-Hirshman Biot-Savart kernel
!!   plus optional axisymmetric \f$ R_0 B_0 / R \f$ toroidal field
!! - Exact curl-free Hodge initialization \f$ \mathbf{B}_0 = \alpha_{\mathrm{tor}}
!!   \mathbf{B}_{\mathrm{harm}} + \nabla\phi_{\mathrm{coil}} \f$ in `H(curl)+grad(H^1)`
!! - Level-2 outer-loop 3D multi-period plasma Biot-Savart boundary update
!!   eliminating both toroidal (\f$ \nabla\phi_b \f$) and poloidal (\f$ \mathbf{B}_{\mathrm{harm}} \f$)
!!   outer-shell image currents
!! - Spatially varying SOL/vacuum resistivity field \f$ \eta(\mathbf{x}) \f$ projection
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_physics
!---------------------------------------------------------------------------------
MODULE mhd_eq3_freeb
USE oft_base
USE oft_quadrature
USE oft_mesh_type, ONLY: oft_mesh, oft_bmesh, cell_is_curved, mesh_findcell
USE multigrid, ONLY: multigrid_mesh
USE oft_la_base, ONLY: oft_vector, oft_matrix, OFT_ACCESS_ACCUMULATE
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
USE fem_base, ONLY: oft_afem_type, oft_ml_fem_type
USE fem_composite, ONLY: oft_ml_fem_comp_type
USE fem_utils, ONLY: fem_interp
USE oft_lag_operators, ONLY: oft_lag_rinterp, oft_lag_vgetmop, oft_lag_vproject
USE oft_h1_basis, ONLY: oft_h1_fem, oft_3D_h1_cast, oft_h1_eval_all
USE oft_h1_operators, ONLY: oft_h1_zeroi, oft_h1_zerogrnd, oft_h1_getlop, oft_h1_ginterp
USE oft_hcurl_grad_operators, ONLY: oft_hcurl_grad_divout, hcurl_grad_div, &
  oft_hcurl_grad_rinterp, oft_hcurl_grad_cinterp, hcurl_grad_getmop, oft_hcurl_grad_project
USE taylor, ONLY: taylor_vacuum, oft_taylor_ifield
USE mhd_utils, ONLY: mu0
USE mhd_eq3, ONLY: mhd_eq3_apply_bnorm, mhd_eq3_sync_B
USE mhd_eq3_diag, ONLY: equil_cyl_coords, equil_grad_phi, equil_l2_project
IMPLICIT NONE
#include "local.h"
PRIVATE
!------------------------------------------------------------------------------
!> 3D piecewise-linear filament coil set (in OFT mesh coordinates)
!------------------------------------------------------------------------------
TYPE, PUBLIC :: freeb_coil_set
  INTEGER(i4) :: nseg = 0          !< Total number of straight current segments
  INTEGER(i4) :: taxis = 1         !< OFT symmetry axis (1=x revolved: (x,y,z)=(Z,X,Y)_dev)
  REAL(r8) :: R0_B0_tf = 0.0_r8    !< Optional pure axisymmetric TF term R0*B0 [T*m]
  REAL(r8), ALLOCATABLE :: r1(:,:) !< Segment start points in mesh coords [3, nseg]
  REAL(r8), ALLOCATABLE :: r2(:,:) !< Segment end points in mesh coords [3, nseg]
  REAL(r8), ALLOCATABLE :: cur(:)  !< Segment current [A] [nseg]
END TYPE freeb_coil_set
!------------------------------------------------------------------------------
!> Free-boundary state container caching boundary quadrature, B_coil, and B_harm
!------------------------------------------------------------------------------
TYPE, PUBLIC :: freeb_state
  LOGICAL :: initialized = .FALSE.
  INTEGER(i4) :: nfp = 3            !< Number of field periods
  INTEGER(i4) :: taxis = 1          !< Symmetry axis (1=x)
  INTEGER(i4) :: nqb = 0            !< Number of local boundary quadrature points
  INTEGER(i4) :: bqord = 6          !< Surface quadrature order on bmesh
  INTEGER(i4) :: nloop = 64         !< Number of toroidal loop segments for poloidal image check
  REAL(r8) :: area_tot = 0.0_r8     !< Total outer boundary area per period [m^2]
  REAL(r8) :: gamma_coil = 0.0_r8   !< Vacuum coil toroidal circulation \f$ \int_{\mathcal{C}} \mathbf{B}_{\mathrm{coil}}\cdot d\mathbf{l} \f$
  REAL(r8) :: gamma_harm = 1.0_r8   !< Unit-flux harmonic toroidal circulation \f$ \int_{\mathcal{C}} \mathbf{B}_{\mathrm{harm}}\cdot d\mathbf{l} \f$
  TYPE(freeb_coil_set) :: coils     !< External coil filaments + TF
  REAL(r8), ALLOCATABLE :: pt_b(:,:)    !< Boundary quad physical points [3, nqb]
  REAL(r8), ALLOCATABLE :: norm_b(:,:)  !< Outward unit normals [3, nqb]
  REAL(r8), ALLOCATABLE :: det_b(:)     !< Surface quad weights dS [nqb]
  INTEGER(i4), ALLOCATABLE :: bq_face(:)  !< Boundary face index [nqb]
  INTEGER(i4), ALLOCATABLE :: bq_cell(:)  !< Parent 3D cell index [nqb]
  REAL(r8), ALLOCATABLE :: bq_flog(:,:)   !< Parent 3D logical coords [4, nqb]
  REAL(r8), ALLOCATABLE :: Bcoil_b(:,:)   !< Cached B_coil at boundary quad points [3, nqb]
  REAL(r8), ALLOCATABLE :: Bn_target(:)   !< Current target B_n at boundary quad points [nqb]
  REAL(r8), ALLOCATABLE :: loop_pt(:,:)   !< Closed periodic vacuum loop midpoints [3, nloop]
  REAL(r8), ALLOCATABLE :: loop_dl(:,:)   !< Closed periodic vacuum loop tangent segments [3, nloop]
  CLASS(oft_vector), POINTER :: B_harm => NULL() !< Unit-flux curl-free harmonic mode
  CLASS(oft_vector), POINTER :: bnorm_coil => NULL() !< Cached coil H^1 bnorm vector
END TYPE freeb_state
!------------------------------------------------------------------------------
!> Internal scalar interpolator for projecting spatially varying resistivity eta(x)
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_lag_rinterp) :: eta_profile_interp
  REAL(r8) :: T_max = 1.0_r8
  REAL(r8) :: T_wall = 0.0_r8
  REAL(r8) :: s_lcfs = 1.0_r8
  REAL(r8) :: eta_plasma = 1.0_r8
  REAL(r8) :: eta_vac_ratio = 10.0_r8
  REAL(r8) :: delta_s = 0.04_r8
CONTAINS
  PROCEDURE :: interp => eta_profile_interp_apply
END TYPE eta_profile_interp
!------------------------------------------------------------------------------
!> Divergence-free Bennett-profile tokamak seed poloidal field interpolator
!------------------------------------------------------------------------------
TYPE, EXTENDS(fem_interp) :: tok_seed_interp
  REAL(r8) :: R_s = 1.5_r8
  REAL(r8) :: Z_s = 0.0_r8
  REAL(r8) :: a_s = 0.30_r8
  REAL(r8) :: Ip_s = 0.0_r8
  INTEGER(i4) :: taxis = 1
CONTAINS
  PROCEDURE :: interp => tok_seed_interp_apply
END TYPE tok_seed_interp
!------------------------------------------------------------------------------
!> Axisymmetric 2D (R, Z) bilinear magnetic-field interpolator for TokaMaker init
!------------------------------------------------------------------------------
TYPE, EXTENDS(fem_interp) :: tok2d_field_interp
  INTEGER(i4) :: nr = 0
  INTEGER(i4) :: nz = 0
  INTEGER(i4) :: taxis = 1
  REAL(r8) :: R_min = 0.0_r8
  REAL(r8) :: R_max = 1.0_r8
  REAL(r8) :: Z_min = -1.0_r8
  REAL(r8) :: Z_max = 1.0_r8
  REAL(r8), ALLOCATABLE :: BR(:,:)
  REAL(r8), ALLOCATABLE :: Bphi(:,:)
  REAL(r8), ALLOCATABLE :: BZ(:,:)
CONTAINS
  PROCEDURE :: interp => tok2d_field_interp_apply
END TYPE tok2d_field_interp
!------------------------------------------------------------------------------
!> Periodic 3D (R, Z, phi) trilinear magnetic-field interpolator for VMEC init
!------------------------------------------------------------------------------
TYPE, EXTENDS(fem_interp) :: vmec3d_field_interp
  INTEGER(i4) :: nfp = 1
  INTEGER(i4) :: nr = 0
  INTEGER(i4) :: nz = 0
  INTEGER(i4) :: nphi = 0
  INTEGER(i4) :: taxis = 1
  REAL(r8) :: R_min = 0.0_r8
  REAL(r8) :: R_max = 1.0_r8
  REAL(r8) :: Z_min = -1.0_r8
  REAL(r8) :: Z_max = 1.0_r8
  REAL(r8), ALLOCATABLE :: BR(:,:,:)
  REAL(r8), ALLOCATABLE :: Bphi(:,:,:)
  REAL(r8), ALLOCATABLE :: BZ(:,:,:)
CONTAINS
  PROCEDURE :: interp => vmec3d_field_interp_apply
END TYPE vmec3d_field_interp
!---
PUBLIC :: freeb_load_coils, freeb_set_coils, freeb_eval_Bcoil, freeb_init_vacuum, freeb_level2_update, &
  freeb_project_to_vlag, freeb_level2_update_vlag, freeb_project_eta, freeb_add_tokamak_seed, &
  freeb_add_tok2d, freeb_init_vmec3d, freeb_delete
CONTAINS
!------------------------------------------------------------------------------
!> Quintic C^2 smoothstep on [0, 1]
!------------------------------------------------------------------------------
PURE FUNCTION fb_smoothstep5(x) RESULT(val)
REAL(r8), INTENT(in) :: x
REAL(r8) :: val, t
t = MIN(MAX(x, 0.0_r8), 1.0_r8)
val = t*t*t*(10.0_r8 + t*(-15.0_r8 + 6.0_r8*t))
END FUNCTION fb_smoothstep5
!------------------------------------------------------------------------------
!> Transform point or vector from device (X, Y, Z) to OFT mesh coordinates
!------------------------------------------------------------------------------
PURE FUNCTION dev_to_mesh(v_dev, taxis) RESULT(v_m)
REAL(r8), INTENT(in) :: v_dev(3)
INTEGER(i4), INTENT(in) :: taxis
REAL(r8) :: v_m(3)
SELECT CASE(taxis)
  CASE(1) ! Revolved about x-axis: (x,y,z)_mesh = (Z, X, Y)_dev
    v_m = (/ v_dev(3), v_dev(1), v_dev(2) /)
  CASE(2)
    v_m = (/ v_dev(2), v_dev(3), v_dev(1) /)
  CASE DEFAULT
    v_m = v_dev
END SELECT
END FUNCTION dev_to_mesh
!------------------------------------------------------------------------------
!> Rotate a 3D vector around the OFT symmetry axis by angle theta [rad]
!------------------------------------------------------------------------------
PURE FUNCTION rot_axis(v, cth, sth, taxis) RESULT(vr)
REAL(r8), INTENT(in) :: v(3), cth, sth
INTEGER(i4), INTENT(in) :: taxis
REAL(r8) :: vr(3)
SELECT CASE(taxis)
  CASE(1) ! Rotation around x-axis in (y, z) plane
    vr(1) = v(1)
    vr(2) = cth * v(2) - sth * v(3)
    vr(3) = sth * v(2) + cth * v(3)
  CASE(2)
    vr(1) = cth * v(1) + sth * v(3)
    vr(2) = v(2)
    vr(3) = -sth * v(1) + cth * v(3)
  CASE DEFAULT
    vr(1) = cth * v(1) - sth * v(2)
    vr(2) = sth * v(1) + cth * v(2)
    vr(3) = v(3)
END SELECT
END FUNCTION rot_axis
!------------------------------------------------------------------------------
!> Read standard MAKEGRID/SIMSOPT `coils.*` filament file and broadcast across MPI
!!
!! Format: optional 3-line header (`periods N`, `begin filament`, `mirror ...`),
!! then lines `X Y Z I [group name]` in device meters and Amperes; a line with
!! `I == 0` closes the current filament loop. Lines starting with `#` or `end`
!! terminate or are skipped.
!------------------------------------------------------------------------------
SUBROUTINE freeb_load_coils(coils, filename, R0_B0_tf, taxis)
TYPE(freeb_coil_set), INTENT(inout) :: coils
CHARACTER(LEN=*), INTENT(in) :: filename
REAL(r8), OPTIONAL, INTENT(in) :: R0_B0_tf
INTEGER(i4), OPTIONAL, INTENT(in) :: taxis
INTEGER(i4) :: io_unit, ierr, nseg, cap, pass
REAL(r8) :: x, y, z, cur_val, p_prev(3), p_curr(3), cur_prev
LOGICAL :: in_loop
CHARACTER(LEN=256) :: line, tok1
DEBUG_STACK_PUSH
IF(ALLOCATED(coils%r1))DEALLOCATE(coils%r1)
IF(ALLOCATED(coils%r2))DEALLOCATE(coils%r2)
IF(ALLOCATED(coils%cur))DEALLOCATE(coils%cur)
coils%nseg = 0
IF(PRESENT(taxis))coils%taxis = taxis
IF(PRESENT(R0_B0_tf))coils%R0_B0_tf = R0_B0_tf
IF(LEN_TRIM(filename) > 0)THEN
  IF(oft_env%head_proc)THEN
    OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='OLD', ACTION='READ', IOSTAT=ierr)
    IF(ierr /= 0)CALL oft_abort('Unable to open coils_file', 'freeb_load_coils', __FILE__)
    DO pass = 1, 2
      REWIND(io_unit)
      nseg = 0
      in_loop = .FALSE.
      p_prev = 0.0_r8
      cur_prev = 0.0_r8
      DO
        READ(io_unit, '(A)', IOSTAT=ierr) line
        IF(ierr /= 0)EXIT
        line = ADJUSTL(line)
        IF(LEN_TRIM(line) == 0)CYCLE
        IF(line(1:1) == '#' .OR. line(1:1) == '!')CYCLE
        READ(line, *, IOSTAT=ierr) tok1
        IF(ierr /= 0)CYCLE
        IF(tok1(1:3) == 'end' .OR. tok1(1:3) == 'END')EXIT
        IF(tok1(1:7) == 'periods' .OR. tok1(1:5) == 'begin' .OR. tok1(1:6) == 'mirror')CYCLE
        READ(line, *, IOSTAT=ierr) x, y, z, cur_val
        IF(ierr /= 0)CYCLE
        p_curr = dev_to_mesh((/ x, y, z /), coils%taxis)
        IF(in_loop)THEN
          IF(SUM((p_curr - p_prev)**2) > 1.0d-20)THEN
            nseg = nseg + 1
            IF(pass == 2)THEN
              coils%r1(:, nseg) = p_prev
              coils%r2(:, nseg) = p_curr
              coils%cur(nseg)   = cur_prev
            END IF
          END IF
        END IF
        IF(ABS(cur_val) < 1.0d-30)THEN
          in_loop = .FALSE.
        ELSE
          in_loop = .TRUE.
          p_prev = p_curr
          cur_prev = cur_val
        END IF
      END DO
      IF(pass == 1)THEN
        coils%nseg = nseg
        cap = MAX(nseg, 1)
        ALLOCATE(coils%r1(3, cap), coils%r2(3, cap), coils%cur(cap))
        coils%r1 = 0.0_r8; coils%r2 = 0.0_r8; coils%cur = 0.0_r8
      END IF
    END DO
    CLOSE(io_unit)
    IF(oft_env%pm .OR. oft_debug_print(1)) &
      WRITE(*,'(A,I8,2A)')'Loaded ', coils%nseg, ' 3D coil filament segments from ', TRIM(filename)
  END IF
#ifdef HAVE_MPI
  CALL MPI_BCAST(coils%nseg, 1, OFT_MPI_I4, 0, oft_env%COMM, ierr)
  IF(.NOT.oft_env%head_proc)THEN
    cap = MAX(coils%nseg, 1)
    ALLOCATE(coils%r1(3, cap), coils%r2(3, cap), coils%cur(cap))
  END IF
  IF(coils%nseg > 0)THEN
    CALL MPI_BCAST(coils%r1, 3 * coils%nseg, OFT_MPI_R8, 0, oft_env%COMM, ierr)
    CALL MPI_BCAST(coils%r2, 3 * coils%nseg, OFT_MPI_R8, 0, oft_env%COMM, ierr)
    CALL MPI_BCAST(coils%cur, coils%nseg, OFT_MPI_R8, 0, oft_env%COMM, ierr)
  END IF
#endif
END IF
DEBUG_STACK_POP
END SUBROUTINE freeb_load_coils
!------------------------------------------------------------------------------
!> Populate 3D filament coil segments directly from caller-provided arrays
!!
!! Segment endpoints `r1(:,k)` and `r2(:,k)` are in device `(X, Y, Z)` coordinates
!! [m] (unless `in_mesh_coords=.TRUE.`), transformed via @ref dev_to_mesh into
!! OFT mesh coordinates to match @ref freeb_load_coils.
!------------------------------------------------------------------------------
SUBROUTINE freeb_set_coils(coils, nseg, r1, r2, cur, R0_B0_tf, taxis, in_mesh_coords)
TYPE(freeb_coil_set), INTENT(inout) :: coils !< Coil set container
INTEGER(i4), INTENT(in) :: nseg !< Number of straight current segments
REAL(r8), INTENT(in) :: r1(3, *) !< Segment start coordinates [3, nseg]
REAL(r8), INTENT(in) :: r2(3, *) !< Segment end coordinates [3, nseg]
REAL(r8), INTENT(in) :: cur(*) !< Segment currents [A] [nseg]
REAL(r8), OPTIONAL, INTENT(in) :: R0_B0_tf !< Optional axisymmetric R0*B0 [T*m]
INTEGER(i4), OPTIONAL, INTENT(in) :: taxis !< Toroidal symmetry axis (default 1)
LOGICAL, OPTIONAL, INTENT(in) :: in_mesh_coords !< If .TRUE., r1/r2 are already in OFT mesh coords
INTEGER(i4) :: k, cap
LOGICAL :: mesh_coords
DEBUG_STACK_PUSH
IF(ALLOCATED(coils%r1))DEALLOCATE(coils%r1)
IF(ALLOCATED(coils%r2))DEALLOCATE(coils%r2)
IF(ALLOCATED(coils%cur))DEALLOCATE(coils%cur)
coils%nseg = MAX(nseg, 0_i4)
IF(PRESENT(taxis))coils%taxis = taxis
IF(PRESENT(R0_B0_tf))coils%R0_B0_tf = R0_B0_tf
mesh_coords = .FALSE.
IF(PRESENT(in_mesh_coords))mesh_coords = in_mesh_coords
cap = MAX(coils%nseg, 1_i4)
ALLOCATE(coils%r1(3, cap), coils%r2(3, cap), coils%cur(cap))
coils%r1 = 0.0_r8
coils%r2 = 0.0_r8
coils%cur = 0.0_r8
DO k = 1, coils%nseg
  IF(mesh_coords)THEN
    coils%r1(:, k) = r1(:, k)
    coils%r2(:, k) = r2(:, k)
  ELSE
    coils%r1(:, k) = dev_to_mesh(r1(:, k), coils%taxis)
    coils%r2(:, k) = dev_to_mesh(r2(:, k), coils%taxis)
  END IF
  coils%cur(k) = cur(k)
END DO
DEBUG_STACK_POP
END SUBROUTINE freeb_set_coils
!------------------------------------------------------------------------------
!> Evaluate exact vacuum coil field B_coil(pt) [T] in OFT mesh coordinates
!!
!! Uses Hanson-Hirshman (2002) exact straight-segment Biot-Savart formula plus
!! optional axisymmetric 1/R toroidal field `R0_B0_tf`.
!------------------------------------------------------------------------------
PURE SUBROUTINE freeb_eval_Bcoil(coils, pt, Bout)
TYPE(freeb_coil_set), INTENT(in) :: coils
REAL(r8), INTENT(in) :: pt(3)
REAL(r8), INTENT(out) :: Bout(3)
INTEGER(i4) :: k
REAL(r8) :: a(3), b(3), c(3), amag, bmag, denom, fac
REAL(r8), PARAMETER :: mu0_4pi = 1.0d-7
Bout = 0.0_r8
IF(ABS(coils%R0_B0_tf) > 1.0d-30)THEN
  ! grad_phi = e_phi / R, so R0*B0 * grad_phi = (R0*B0 / R) * e_phi
  Bout = coils%R0_B0_tf * equil_grad_phi(pt, coils%taxis)
END IF
DO k = 1, coils%nseg
  a = pt - coils%r1(:, k)
  b = pt - coils%r2(:, k)
  amag = SQRT(a(1)*a(1) + a(2)*a(2) + a(3)*a(3))
  bmag = SQRT(b(1)*b(1) + b(2)*b(2) + b(3)*b(3))
  denom = amag * bmag * (amag * bmag + a(1)*b(1) + a(2)*b(2) + a(3)*b(3))
  IF(denom > 1.0d-24)THEN
    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)
    fac = mu0_4pi * coils%cur(k) * (amag + bmag) / denom
    Bout = Bout + fac * c
  END IF
END DO
END SUBROUTINE freeb_eval_Bcoil
!------------------------------------------------------------------------------
!> Assemble H^1 boundary normal flux vector bnorm_i = int_{dOmega} psi_i * (Bn - Bn_avg) dS
!------------------------------------------------------------------------------
SUBROUTINE assemble_h1_bnorm(fb, ml_h1grad, Bn_vals, bnorm_vec)
TYPE(freeb_state), INTENT(in) :: fb
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_h1grad
REAL(r8), INTENT(in) :: Bn_vals(:)
CLASS(oft_vector), INTENT(inout) :: bnorm_vec
INTEGER(i4) :: q, jr, ierr
INTEGER(i4), ALLOCATABLE :: j_grad(:)
REAL(r8) :: flux_loc, flux_glob, bn_mean, bn_corr
REAL(r8), ALLOCATABLE :: rop(:)
REAL(r8), POINTER, CONTIGUOUS :: bloc(:)
CLASS(oft_h1_fem), POINTER :: grad_rep
TYPE(oft_h1_zeroi) :: h1_zeroi
DEBUG_STACK_PUSH
IF(.NOT.oft_3D_h1_cast(grad_rep, ml_h1grad%current_level)) &
  CALL oft_abort('Invalid H1 FE in assemble_h1_bnorm', 'assemble_h1_bnorm', __FILE__)
!--- Enforce exact zero net flux int_{dOmega} Bn dS = 0 (Neumann solvability)
flux_loc = 0.0_r8
DO q = 1, fb%nqb
  flux_loc = flux_loc + Bn_vals(q) * fb%det_b(q)
END DO
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(flux_loc, flux_glob, 1, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
flux_glob = flux_loc
#endif
bn_mean = flux_glob / MAX(fb%area_tot, 1.0d-30)
!--- Assemble boundary integral into H^1 vector
NULLIFY(bloc)
CALL bnorm_vec%set(0.0_r8)
CALL bnorm_vec%borrow_local(bloc, OFT_ACCESS_ACCUMULATE)
ALLOCATE(j_grad(grad_rep%nce), rop(grad_rep%nce))
DO q = 1, fb%nqb
  CALL grad_rep%ncdofs(fb%bq_cell(q), j_grad)
  CALL oft_h1_eval_all(grad_rep, fb%bq_cell(q), fb%bq_flog(:, q), rop)
  bn_corr = (Bn_vals(q) - bn_mean) * fb%det_b(q)
  DO jr = 1, grad_rep%nce
    bloc(j_grad(jr)) = bloc(j_grad(jr)) + rop(jr) * bn_corr
  END DO
END DO
DEALLOCATE(j_grad, rop)
CALL bnorm_vec%release_local(bloc, OFT_ACCESS_ACCUMULATE, .TRUE.)
h1_zeroi%ML_H1_rep => ml_h1grad
CALL h1_zeroi%apply(bnorm_vec)
DEBUG_STACK_POP
END SUBROUTINE assemble_h1_bnorm
!------------------------------------------------------------------------------
!> Build a closed periodic toroidal loop strictly inside the outer vacuum layer
!! (4% inward from outboard boundary wall) for exact circulation evaluation
!------------------------------------------------------------------------------
SUBROUTINE build_vacuum_loop(fb, ml_mesh, vac_R0, vac_Z0)
TYPE(freeb_state), INTENT(inout) :: fb
TYPE(multigrid_mesh), INTENT(inout) :: ml_mesh
REAL(r8), INTENT(in) :: vac_R0, vac_Z0
INTEGER(i4) :: k, i, cell, nl
REAL(r8) :: dphi_per, phi_lo, phi_k, R, step, f(4), pt(3), pt1(3), pt2(3)
REAL(r8), ALLOCATABLE :: pts(:,:)
CLASS(oft_mesh), POINTER :: base_mesh
DEBUG_STACK_PUSH
IF(ml_mesh%nbase < ml_mesh%mgdim)THEN
  base_mesh => ml_mesh%meshes(ml_mesh%nbase)
ELSE
  base_mesh => ml_mesh%mesh
END IF
nl = fb%nloop
ALLOCATE(pts(3, nl + 1))
IF(ALLOCATED(fb%loop_pt))DEALLOCATE(fb%loop_pt)
IF(ALLOCATED(fb%loop_dl))DEALLOCATE(fb%loop_dl)
ALLOCATE(fb%loop_pt(3, nl), fb%loop_dl(3, nl))
dphi_per = 2.0_r8 * pi / REAL(fb%nfp, r8)
phi_lo = -0.5_r8 * dphi_per
DO k = 1, nl
  phi_k = phi_lo + REAL(k - 1, r8) / REAL(nl, r8) * dphi_per
  R = vac_R0
  step = MAX(0.01_r8, 0.005_r8 * ABS(vac_R0))
  DO i = 1, 400
    pt = (/ vac_Z0, (R + step)*COS(phi_k), (R + step)*SIN(phi_k) /)
    cell = 0
    CALL mesh_findcell(base_mesh, cell, pt, f)
    IF(cell == 0 .OR. MAXVAL(f) > 1.0_r8 + 1.0d-4 .OR. MINVAL(f) < -1.0d-4)EXIT
    R = R + step
  END DO
  DO i = 1, 10
    step = 0.5_r8 * step
    pt = (/ vac_Z0, (R + step)*COS(phi_k), (R + step)*SIN(phi_k) /)
    cell = 0
    CALL mesh_findcell(base_mesh, cell, pt, f)
    IF(cell /= 0 .AND. MAXVAL(f) <= 1.0_r8 + 1.0d-4 .AND. MINVAL(f) >= -1.0d-4)R = R + step
  END DO
  ! Place loop 5% inward from outboard wall so it is guaranteed strictly inside mesh
  R = vac_R0 + 0.95_r8 * (R - vac_R0)
  pts(:, k) = (/ vac_Z0, R*COS(phi_k), R*SIN(phi_k) /)
END DO
! Exact rotated periodic endpoint at +dphi_per/2
pts(:, nl + 1) = rot_axis(pts(:, 1), COS(dphi_per), SIN(dphi_per), fb%taxis)
DO k = 1, nl
  pt1 = pts(:, k)
  pt2 = pts(:, k + 1)
  fb%loop_pt(:, k) = 0.5_r8 * (pt1 + pt2)
  fb%loop_dl(:, k) = pt2 - pt1
END DO
DEALLOCATE(pts)
DEBUG_STACK_POP
END SUBROUTINE build_vacuum_loop
!------------------------------------------------------------------------------
!> Evaluate toroidal circulation \f$ \int_{\mathcal{C}_{\mathrm{vac}}} \mathbf{B}\cdot d\mathbf{l} \f$
!! for an FE vector field using distributed MPI ownership of base_mesh cells
!------------------------------------------------------------------------------
FUNCTION eval_loop_circulation(fb, ml_mesh, B_fe) RESULT(gamma_val)
TYPE(freeb_state), INTENT(in) :: fb
TYPE(multigrid_mesh), INTENT(inout) :: ml_mesh
CLASS(fem_interp), INTENT(inout) :: B_fe
REAL(r8) :: gamma_val
INTEGER(i4) :: k, i, cell, cell_loc, owner, ierr
INTEGER(i4), ALLOCATABLE :: base_to_loc(:)
REAL(r8) :: f(4), gop(3,4), vol, Bval(3), loc_sum
CLASS(oft_mesh), POINTER :: mesh, base_mesh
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
loc_sum = 0.0_r8
DO k = 1, fb%nloop
  cell = 0
  CALL mesh_findcell(base_mesh, cell, fb%loop_pt(:, k), f)
  IF(cell == 0)CYCLE
  IF(ml_mesh%nbase < ml_mesh%mgdim)THEN
    owner = ml_mesh%meshes(ml_mesh%nbase + 1)%base%lcpart(cell) - 1
  ELSE
    owner = oft_env%rank
  END IF
  IF(owner /= oft_env%rank)CYCLE
  IF(ALLOCATED(base_to_loc))THEN
    cell_loc = base_to_loc(cell)
  ELSE
    cell_loc = cell
  END IF
  IF(cell_loc <= 0)CYCLE
  CALL mesh%jacobian(cell_loc, f, gop, vol)
  CALL B_fe%interp(cell_loc, f, gop, Bval)
  loc_sum = loc_sum + DOT_PRODUCT(Bval, fb%loop_dl(:, k))
END DO
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(loc_sum, gamma_val, 1, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
gamma_val = loc_sum
#endif
IF(ALLOCATED(base_to_loc))DEALLOCATE(base_to_loc)
DEBUG_STACK_POP
END FUNCTION eval_loop_circulation
!------------------------------------------------------------------------------
!> Initialize free-boundary state and construct exact curl-free vacuum coil field
!!
!! Uses exact Hodge decomposition on the periodic solid torus:
!! \f$ \mathbf{B}_0 = \alpha_{\mathrm{tor}}\mathbf{B}_{\mathrm{harm}} + \nabla\phi_{\mathrm{coil}} \f$,
!! guaranteeing \f$ \nabla\times\mathbf{B}_0 = 0 \f$ to machine precision,
!! \f$ \nabla\cdot\mathbf{B}_0 = 0 \f$, and \f$ \mathbf{B}_0\cdot\hat{\mathbf{n}} = \mathbf{B}_{\mathrm{coil}}\cdot\hat{\mathbf{n}} \f$.
!------------------------------------------------------------------------------
SUBROUTINE freeb_init_vacuum(fb, ml_mesh, ml_hcurl, ml_h1, ml_hcurl_grad, ml_h1grad, ml_lag, &
    B_vec, nfp, vac_R0, vac_Z0, coils_file, R0_B0_tf, populate_B, taxis, use_existing_coils)
TYPE(freeb_state), INTENT(inout) :: fb
TYPE(multigrid_mesh), INTENT(inout) :: ml_mesh
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_hcurl, ml_h1, ml_h1grad, ml_lag
TYPE(oft_ml_fem_comp_type), TARGET, INTENT(inout) :: ml_hcurl_grad
CLASS(oft_vector), TARGET, INTENT(inout) :: B_vec
INTEGER(i4), INTENT(in) :: nfp
REAL(r8), INTENT(in) :: vac_R0, vac_Z0
CHARACTER(LEN=*), INTENT(in) :: coils_file
REAL(r8), INTENT(in) :: R0_B0_tf
LOGICAL, OPTIONAL, INTENT(in) :: populate_B !< If .FALSE., only cache B_harm/coils/bmesh (for restart)
INTEGER(i4), OPTIONAL, INTENT(in) :: taxis
LOGICAL, OPTIONAL, INTENT(in) :: use_existing_coils !< If .TRUE., keep preloaded fb%coils instead of reading coils_file
INTEGER(i4) :: i, m, q, cell, ptmap(3), qord, ierr, k
REAL(r8) :: hcpc(3,1), hcpv(3,1), sgop(3,4), svol, snorm(3), flog(4), pt_b(3), cell_ctr(3)
REAL(r8) :: area_loc, det, vol, goptmp(3,4), pt(3), Bh_val(3), Bc_val(3), Bv_val(3), Jv_val(3)
REAL(r8) :: num_loc, den_loc, num_glob, den_glob, alpha_tor
REAL(r8) :: err_loc(4), err_glob(4), b_rel_err, j_rel_err
LOGICAL :: do_pop, curved, keep_coils
CLASS(oft_mesh), POINTER :: mesh
CLASS(oft_bmesh), POINTER :: smesh
TYPE(oft_quad_type) :: squad, vquad
TYPE(oft_taylor_ifield) :: vac_field
TYPE(oft_hcurl_grad_divout) :: init_divout
TYPE(oft_hcurl_grad_rinterp) :: B_fe
TYPE(oft_hcurl_grad_cinterp) :: J_fe
DEBUG_STACK_PUSH
keep_coils = .FALSE.
IF(PRESENT(use_existing_coils))keep_coils = use_existing_coils
IF(fb%initialized)THEN
  IF(keep_coils)THEN
    IF(ALLOCATED(fb%pt_b))DEALLOCATE(fb%pt_b)
    IF(ALLOCATED(fb%norm_b))DEALLOCATE(fb%norm_b)
    IF(ALLOCATED(fb%det_b))DEALLOCATE(fb%det_b)
    IF(ALLOCATED(fb%bq_face))DEALLOCATE(fb%bq_face)
    IF(ALLOCATED(fb%bq_cell))DEALLOCATE(fb%bq_cell)
    IF(ALLOCATED(fb%bq_flog))DEALLOCATE(fb%bq_flog)
    IF(ALLOCATED(fb%Bcoil_b))DEALLOCATE(fb%Bcoil_b)
    IF(ALLOCATED(fb%Bn_target))DEALLOCATE(fb%Bn_target)
    IF(ALLOCATED(fb%loop_pt))DEALLOCATE(fb%loop_pt)
    IF(ALLOCATED(fb%loop_dl))DEALLOCATE(fb%loop_dl)
    IF(ASSOCIATED(fb%B_harm))THEN
      CALL fb%B_harm%delete(); DEALLOCATE(fb%B_harm)
    END IF
    IF(ASSOCIATED(fb%bnorm_coil))THEN
      CALL fb%bnorm_coil%delete(); DEALLOCATE(fb%bnorm_coil)
    END IF
    fb%initialized = .FALSE.
  ELSE
    CALL freeb_delete(fb)
  END IF
END IF
fb%nfp = nfp
fb%taxis = 1
IF(PRESENT(taxis))fb%taxis = taxis
do_pop = .TRUE.
IF(PRESENT(populate_B))do_pop = populate_B
!--- 1. Load external coils (unless already populated via freeb_load_coils / freeb_set_coils)
IF(.NOT.keep_coils)THEN
  CALL freeb_load_coils(fb%coils, coils_file, R0_B0_tf=R0_B0_tf, taxis=fb%taxis)
END IF
!--- 2. Compute unit-flux harmonic mode B_harm via taylor_vacuum
CALL ml_hcurl_grad%vec_create(fb%B_harm)
hcpc(:,1) = (/ vac_Z0, vac_R0, 0.0_r8 /)
hcpv(:,1) = (/ 0.0_r8, 0.0_r8, 0.5_r8 / MAX(vac_R0, 1.0_r8) /)
CALL vac_field%setup(1, hcpc, hcpv, ML_hcurl=ml_hcurl, ML_h1=ml_h1, &
  ML_hcurl_grad=ml_hcurl_grad, ML_h1grad=ml_h1grad, ML_lagrange=ml_lag)
CALL taylor_vacuum(vac_field)
CALL fb%B_harm%add(0.0_r8, 1.0_r8, vac_field%hvac(1)%f)
CALL vac_field%delete()
!--- 3. Cache local outer boundary quadrature geometry and B_coil on bmesh
mesh => ml_mesh%mesh
smesh => mesh%bmesh
fb%bqord = 2 * ml_h1grad%current_level%order + 2
CALL smesh%quad_rule(fb%bqord, squad)
fb%nqb = smesh%nc * squad%np
ALLOCATE(fb%pt_b(3, MAX(fb%nqb, 1)), fb%norm_b(3, MAX(fb%nqb, 1)), fb%det_b(MAX(fb%nqb, 1)))
ALLOCATE(fb%bq_face(MAX(fb%nqb, 1)), fb%bq_cell(MAX(fb%nqb, 1)), fb%bq_flog(4, MAX(fb%nqb, 1)))
ALLOCATE(fb%Bcoil_b(3, MAX(fb%nqb, 1)), fb%Bn_target(MAX(fb%nqb, 1)))
area_loc = 0.0_r8
!$omp parallel do default(shared) private(i,m,q,cell,ptmap,k,sgop,svol,snorm,pt_b,flog,goptmp,vol) &
!$omp reduction(+:area_loc) schedule(static)
DO i = 1, smesh%nc
  CALL mesh%get_surf_map(i, cell, ptmap)
  k = 0
  IF(mesh%type == 1)k = 10 - (ptmap(1) + ptmap(2) + ptmap(3))
  DO m = 1, squad%np
    q = (i - 1) * squad%np + m
    CALL smesh%jacobian(i, squad%pts(:, m), sgop, svol)
    CALL smesh%norm(i, squad%pts(:, m), snorm)
    pt_b = smesh%log2phys(i, squad%pts(:, m))
    flog = 0.0_r8
    CALL mesh%surf_to_vol(squad%pts(:, m), ptmap, flog)
    CALL mesh%jacobian(cell, flog, goptmp, vol)
    ! Exact outward unit normal orientation via interior logical gradient (safe on concave curved faces!)
    IF(mesh%type == 3)THEN
      IF(ptmap(3) > 0)THEN
        IF(DOT_PRODUCT(snorm, goptmp(:, ptmap(3))) > 0.0_r8)snorm = -snorm
      ELSE
        IF(DOT_PRODUCT(snorm, goptmp(:, ABS(ptmap(3)))) < 0.0_r8)snorm = -snorm
      END IF
    ELSE
      IF(DOT_PRODUCT(snorm, goptmp(:, k)) > 0.0_r8)snorm = -snorm
    END IF
    fb%pt_b(:, q)    = pt_b
    fb%norm_b(:, q)  = snorm
    fb%det_b(q)      = svol * squad%wts(m)
    fb%bq_face(q)    = i
    fb%bq_cell(q)    = cell
    fb%bq_flog(:, q) = flog
    area_loc = area_loc + fb%det_b(q)
    CALL freeb_eval_Bcoil(fb%coils, pt_b, fb%Bcoil_b(:, q))
    fb%Bn_target(q) = DOT_PRODUCT(fb%Bcoil_b(:, q), snorm)
  END DO
END DO
CALL squad%delete()
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(area_loc, fb%area_tot, 1, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
fb%area_tot = area_loc
#endif
!--- 4. Build closed periodic vacuum loop and cache coil & harmonic circulations
CALL build_vacuum_loop(fb, ml_mesh, vac_R0, vac_Z0)
fb%gamma_coil = 0.0_r8
DO k = 1, fb%nloop
  CALL freeb_eval_Bcoil(fb%coils, fb%loop_pt(:, k), Bc_val)
  fb%gamma_coil = fb%gamma_coil + DOT_PRODUCT(Bc_val, fb%loop_dl(:, k))
END DO
B_fe%u => fb%B_harm; CALL B_fe%setup(ml_hcurl_grad%current_level)
fb%gamma_harm = eval_loop_circulation(fb, ml_mesh, B_fe)
!--- 5. Assemble coil bnorm vector in H^1
CALL ml_h1grad%vec_create(fb%bnorm_coil)
CALL assemble_h1_bnorm(fb, ml_h1grad, fb%Bn_target, fb%bnorm_coil)
!--- 6. Populate exact curl-free B_vec = alpha_tor * B_harm + grad(phi_coil)
IF(do_pop)THEN
  ! Exact Hodge projection alpha_tor = <B_coil, B_harm> / <B_harm, B_harm>
  qord = 2 * ml_hcurl%current_level%order + 2
  CALL mesh%quad_rule(qord, vquad)
  num_loc = 0.0_r8; den_loc = 0.0_r8
  !$omp parallel do default(shared) private(i,m,curved,goptmp,vol,det,pt,Bh_val,Bc_val) &
  !$omp reduction(+:num_loc,den_loc) schedule(guided)
  DO i = 1, mesh%nc
    curved = cell_is_curved(mesh, i)
    IF(.NOT.curved)CALL mesh%jacobian(i, vquad%pts(:, 1), goptmp, vol)
    DO m = 1, vquad%np
      IF(curved)CALL mesh%jacobian(i, vquad%pts(:, m), goptmp, vol)
      det = vol * vquad%wts(m)
      pt = mesh%log2phys(i, vquad%pts(:, m))
      CALL B_fe%interp(i, vquad%pts(:, m), goptmp, Bh_val)
      CALL freeb_eval_Bcoil(fb%coils, pt, Bc_val)
      num_loc = num_loc + DOT_PRODUCT(Bc_val, Bh_val) * det
      den_loc = den_loc + SUM(Bh_val**2) * det
    END DO
  END DO
#ifdef HAVE_MPI
  CALL MPI_ALLREDUCE(num_loc, num_glob, 1, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
  CALL MPI_ALLREDUCE(den_loc, den_glob, 1, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
  num_glob = num_loc; den_glob = den_loc
#endif
  alpha_tor = num_glob / MAX(den_glob, 1.0d-30)
  CALL B_vec%add(0.0_r8, alpha_tor, fb%B_harm)
  ! Apply Neumann harmonic lift via divout with bnorm_coil
  CALL init_divout%setup(ml_hcurl_grad, 'grnd')
  init_divout%pm = .FALSE.
  CALL ml_h1grad%vec_create(init_divout%bnorm)
  CALL init_divout%bnorm%add(0.0_r8, 1.0_r8, fb%bnorm_coil)
  CALL init_divout%apply(B_vec)
  CALL init_divout%delete()
  ! Verify L2 accuracy against exact B_coil and curl-free quality
  CALL B_fe%delete()
  B_fe%u => B_vec; CALL B_fe%setup(ml_hcurl_grad%current_level)
  J_fe%u => B_vec; CALL J_fe%setup(ml_hcurl_grad%current_level)
  err_loc = 0.0_r8
  !$omp parallel do default(shared) private(i,m,curved,goptmp,vol,det,pt,Bv_val,Jv_val,Bc_val) &
  !$omp reduction(+:err_loc) schedule(guided)
  DO i = 1, mesh%nc
    curved = cell_is_curved(mesh, i)
    IF(.NOT.curved)CALL mesh%jacobian(i, vquad%pts(:, 1), goptmp, vol)
    DO m = 1, vquad%np
      IF(curved)CALL mesh%jacobian(i, vquad%pts(:, m), goptmp, vol)
      det = vol * vquad%wts(m)
      pt = mesh%log2phys(i, vquad%pts(:, m))
      CALL B_fe%interp(i, vquad%pts(:, m), goptmp, Bv_val)
      CALL J_fe%interp(i, vquad%pts(:, m), goptmp, Jv_val)
      CALL freeb_eval_Bcoil(fb%coils, pt, Bc_val)
      err_loc(1) = err_loc(1) + SUM((Bv_val - Bc_val)**2) * det
      err_loc(2) = err_loc(2) + SUM(Bc_val**2) * det
      err_loc(3) = err_loc(3) + SUM(Jv_val**2) * det
      err_loc(4) = err_loc(4) + SUM(Bv_val**2) * det
    END DO
  END DO
  CALL vquad%delete()
  CALL J_fe%delete()
#ifdef HAVE_MPI
  CALL MPI_ALLREDUCE(err_loc, err_glob, 4, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
  err_glob = err_loc
#endif
  b_rel_err = SQRT(err_glob(1) / MAX(err_glob(2), 1.0d-30))
  j_rel_err = SQRT(err_glob(3) / MAX(err_glob(4), 1.0d-30))
  IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1)))THEN
    WRITE(*,'(A,ES11.3,A,ES11.3,A,ES11.3,A,ES11.3)') &
      'Free-boundary vacuum init: alpha_tor=', alpha_tor, &
      '  ||B-Bcoil||/||Bcoil||=', b_rel_err, '  ||curl(B)||/||B||=', j_rel_err, &
      '  gamma_coil/gamma_harm=', fb%gamma_coil / MAX(ABS(fb%gamma_harm), 1.0d-30)
  END IF
ELSE
  ! Restarting from an existing B_vec: keep clean analytic B_coil . n_b as initial Bn_target
  ! (pointwise H(curl) B_fe . n on curved hex faces is only weakly continuous and has O(1) jumps)
  CALL B_fe%delete()
END IF
CALL B_fe%delete()
fb%initialized = .TRUE.
DEBUG_STACK_POP
END SUBROUTINE freeb_init_vacuum
!------------------------------------------------------------------------------
!> Evaluate exact divergence-free Bennett-profile tokamak seed poloidal field
!------------------------------------------------------------------------------
SUBROUTINE tok_seed_interp_apply(self, cell, f, gop, val)
CLASS(tok_seed_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3), R, phi, Z, dR, dZ, r2, fac, BR, BZ, cph, sph
pt = self%mesh%log2phys(cell, f)
CALL equil_cyl_coords(pt, self%taxis, R, phi, Z)
dR = R - self%R_s
dZ = Z - self%Z_s
r2 = dR*dR + dZ*dZ
fac = (mu0 * self%Ip_s * self%R_s) / (2.0_r8 * pi * MAX(R, 1.0d-6) * (self%a_s**2 + r2))
BR =  fac * dZ
BZ = -fac * dR
cph = COS(phi); sph = SIN(phi)
SELECT CASE(self%taxis)
  CASE(1) ! (x,y,z) = (Z, R cos phi, R sin phi)
    val = (/ BZ, BR * cph, BR * sph /)
  CASE(2)
    val = (/ BR * sph, BZ, BR * cph /)
  CASE DEFAULT
    val = (/ BR * cph, BR * sph, BZ /)
END SELECT
END SUBROUTINE tok_seed_interp_apply
!------------------------------------------------------------------------------
!> Add a smooth, divergence-free axisymmetric seed poloidal field to B_vec for
!! tokamak free-boundary start-up (when vacuum coils have no closed surfaces)
!------------------------------------------------------------------------------
SUBROUTINE freeb_add_tokamak_seed(fb, ml_mesh, ml_hcurl_grad, ml_h1grad, B_vec, R_seed, Z_seed, a_seed, Ip_seed, keep_coil_bn)
TYPE(freeb_state), INTENT(inout) :: fb
TYPE(multigrid_mesh), INTENT(inout) :: ml_mesh
TYPE(oft_ml_fem_comp_type), TARGET, INTENT(inout) :: ml_hcurl_grad
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_h1grad
CLASS(oft_vector), INTENT(inout) :: B_vec
REAL(r8), INTENT(in) :: R_seed, Z_seed, a_seed, Ip_seed
LOGICAL, OPTIONAL, INTENT(in) :: keep_coil_bn
INTEGER(i4) :: q
LOGICAL :: keep_bn
REAL(r8) :: pt(3), R, phi, Z, dR, dZ, r2, fac, BR, BZ, cph, sph, Bseed_pt(3), rhs_norm
REAL(r8), ALLOCATABLE :: Bn_seed(:)
CLASS(oft_vector), POINTER :: rhs, B_seed, bnorm_init
CLASS(oft_matrix), POINTER :: mop
CLASS(oft_solver), POINTER :: cg_sol, diag_pre
TYPE(tok_seed_interp) :: seed_fe
TYPE(oft_hcurl_grad_divout) :: seed_divout
DEBUG_STACK_PUSH
keep_bn = .FALSE.
IF(PRESENT(keep_coil_bn))keep_bn = keep_coil_bn
NULLIFY(rhs, B_seed, bnorm_init, mop, cg_sol, diag_pre)
seed_fe%mesh => ml_mesh%mesh
seed_fe%R_s = R_seed
seed_fe%Z_s = Z_seed
seed_fe%a_s = MAX(a_seed, 0.05_r8)
seed_fe%Ip_s = Ip_seed
seed_fe%taxis = fb%taxis
CALL ml_hcurl_grad%vec_create(rhs)
CALL ml_hcurl_grad%vec_create(B_seed)
CALL oft_hcurl_grad_project(ml_hcurl_grad%current_level, seed_fe, rhs)
rhs_norm = SQRT(MAX(rhs%dot(rhs), 0.0_r8))
IF(rhs_norm > 1.0d-30)THEN
  CALL hcurl_grad_getmop(ml_hcurl_grad%current_level, mop, 'none')
  CALL create_cg_solver(cg_sol)
  CALL create_diag_pre(diag_pre)
  cg_sol%A => mop
  cg_sol%pre => diag_pre
  diag_pre%A => mop
  cg_sol%its = 500
  cg_sol%atol = MAX(1.0d-12 * rhs_norm, 1.0d-20)
  cg_sol%rtol = 1.0d-11
  cg_sol%pm = .FALSE.
  CALL B_seed%set(0.0_r8)
  CALL cg_sol%apply(B_seed, rhs)
  CALL B_vec%add(1.0_r8, 1.0_r8, B_seed)
  ! Update initial Bn_target (unless keep_coil_bn preserves strict Level-1 B_n = B_{n,coil})
  IF(.NOT.keep_bn)THEN
    ALLOCATE(Bn_seed(MAX(fb%nqb, 1)))
    DO q = 1, fb%nqb
      pt = fb%pt_b(:, q)
      CALL equil_cyl_coords(pt, fb%taxis, R, phi, Z)
      dR = R - R_seed; dZ = Z - Z_seed; r2 = dR*dR + dZ*dZ
      fac = (mu0 * Ip_seed * R_seed) / (2.0_r8 * pi * MAX(R, 1.0d-6) * (seed_fe%a_s**2 + r2))
      BR = fac * dZ; BZ = -fac * dR; cph = COS(phi); sph = SIN(phi)
      Bseed_pt = (/ BZ, BR * cph, BR * sph /)
      Bn_seed(q) = fb%Bn_target(q) + DOT_PRODUCT(Bseed_pt, fb%norm_b(:, q))
    END DO
    fb%Bn_target = Bn_seed
    DEALLOCATE(Bn_seed)
  END IF
  CALL ml_h1grad%vec_create(bnorm_init)
  CALL assemble_h1_bnorm(fb, ml_h1grad, fb%Bn_target, bnorm_init)
  CALL seed_divout%setup(ml_hcurl_grad, 'grnd')
  seed_divout%pm = .FALSE.
  CALL ml_h1grad%vec_create(seed_divout%bnorm)
  CALL seed_divout%bnorm%add(0.0_r8, 1.0_r8, bnorm_init)
  CALL seed_divout%apply(B_vec)
  CALL seed_divout%delete()
  CALL bnorm_init%delete(); DEALLOCATE(bnorm_init)
  CALL cg_sol%delete(); DEALLOCATE(cg_sol)
  CALL diag_pre%delete(); DEALLOCATE(diag_pre)
  CALL mop%delete(); DEALLOCATE(mop)
  IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1))) &
    WRITE(*,'(A,F9.2,A,F6.3,A,F6.3)') &
    'Added divergence-free tokamak seed field: Ip_seed=', Ip_seed*1.0d-3, &
    ' kA  R_s=', R_seed, '  a_s=', seed_fe%a_s
END IF
CALL rhs%delete(); DEALLOCATE(rhs)
CALL B_seed%delete(); DEALLOCATE(B_seed)
DEBUG_STACK_POP
END SUBROUTINE freeb_add_tokamak_seed
!------------------------------------------------------------------------------
!> Evaluate bilinearly interpolated axisymmetric (BR, Bphi, BZ) field on (R, Z)
!------------------------------------------------------------------------------
SUBROUTINE tok2d_field_eval_pt(self, pt, val)
TYPE(tok2d_field_interp), INTENT(in) :: self
REAL(r8), INTENT(in) :: pt(3)
REAL(r8), INTENT(out) :: val(3)
INTEGER(i4) :: ir, iz
REAL(r8) :: R, phi, Z, fr, fz, wr, wz, BR, Bphi, BZ, cph, sph
CALL equil_cyl_coords(pt, self%taxis, R, phi, Z)
fr = (R - self%R_min) / MAX(self%R_max - self%R_min, 1.0d-12) * REAL(self%nr - 1, r8)
fz = (Z - self%Z_min) / MAX(self%Z_max - self%Z_min, 1.0d-12) * REAL(self%nz - 1, r8)
fr = MIN(MAX(fr, 0.0_r8), REAL(self%nr - 1, r8) - 1.0d-12)
fz = MIN(MAX(fz, 0.0_r8), REAL(self%nz - 1, r8) - 1.0d-12)
ir = INT(fr, i4) + 1
iz = INT(fz, i4) + 1
wr = fr - REAL(ir - 1, r8)
wz = fz - REAL(iz - 1, r8)
BR = (1.0_r8 - wr)*(1.0_r8 - wz)*self%BR(ir, iz) + wr*(1.0_r8 - wz)*self%BR(ir+1, iz) &
   + (1.0_r8 - wr)*wz*self%BR(ir, iz+1) + wr*wz*self%BR(ir+1, iz+1)
Bphi = (1.0_r8 - wr)*(1.0_r8 - wz)*self%Bphi(ir, iz) + wr*(1.0_r8 - wz)*self%Bphi(ir+1, iz) &
     + (1.0_r8 - wr)*wz*self%Bphi(ir, iz+1) + wr*wz*self%Bphi(ir+1, iz+1)
BZ = (1.0_r8 - wr)*(1.0_r8 - wz)*self%BZ(ir, iz) + wr*(1.0_r8 - wz)*self%BZ(ir+1, iz) &
   + (1.0_r8 - wr)*wz*self%BZ(ir, iz+1) + wr*wz*self%BZ(ir+1, iz+1)
cph = COS(phi); sph = SIN(phi)
SELECT CASE(self%taxis)
  CASE(1) ! (x,y,z) = (Z, R cos phi, R sin phi); e_phi = (0, -sin phi, cos phi)
    val = (/ BZ, BR*cph - Bphi*sph, BR*sph + Bphi*cph /)
  CASE(2)
    val = (/ BR*sph + Bphi*cph, BZ, BR*cph - Bphi*sph /)
  CASE DEFAULT
    val = (/ BR*cph - Bphi*sph, BR*sph + Bphi*cph, BZ /)
END SELECT
END SUBROUTINE tok2d_field_eval_pt
!------------------------------------------------------------------------------
!> FEM interpolator callback for axisymmetric 2D TokaMaker field
!------------------------------------------------------------------------------
SUBROUTINE tok2d_field_interp_apply(self, cell, f, gop, val)
CLASS(tok2d_field_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3)
pt = self%mesh%log2phys(cell, f)
CALL tok2d_field_eval_pt(self, pt, val)
END SUBROUTINE tok2d_field_interp_apply
!------------------------------------------------------------------------------
!> Add a divergence-free L2-projected 2D axisymmetric (BR, Bphi, BZ) equilibrium
!! plasma field from a regular (R, Z) table onto B_vec (preserving any 3D vacuum
!! coil perturbation already in B_vec)
!------------------------------------------------------------------------------
SUBROUTINE freeb_add_tok2d(fb, ml_mesh, ml_hcurl_grad, ml_h1grad, B_vec, filename, keep_coil_bn)
TYPE(freeb_state), INTENT(inout) :: fb
TYPE(multigrid_mesh), INTENT(inout) :: ml_mesh
TYPE(oft_ml_fem_comp_type), TARGET, INTENT(inout) :: ml_hcurl_grad
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_h1grad
CLASS(oft_vector), INTENT(inout) :: B_vec
CHARACTER(LEN=*), INTENT(in) :: filename
LOGICAL, OPTIONAL, INTENT(in) :: keep_coil_bn
INTEGER(i4) :: io_unit, ir, iz, q, nr, nz, ios
LOGICAL :: keep_bn
REAL(r8) :: R_min, R_max, Z_min, Z_max, rhs_norm, Badd_pt(3)
REAL(r8), ALLOCATABLE :: Bn_new(:)
CLASS(oft_vector), POINTER :: rhs, B_add, bnorm_init
CLASS(oft_matrix), POINTER :: mop
CLASS(oft_solver), POINTER :: cg_sol, diag_pre
TYPE(tok2d_field_interp) :: t2d_fe
TYPE(oft_hcurl_grad_divout) :: add_divout
DEBUG_STACK_PUSH
keep_bn = .FALSE.
IF(PRESENT(keep_coil_bn))keep_bn = keep_coil_bn
OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='OLD', ACTION='READ', IOSTAT=ios)
IF(ios /= 0)CALL oft_abort('Could not open tok2d_init_file', 'freeb_add_tok2d', __FILE__)
READ(io_unit, *, IOSTAT=ios) nr, nz, R_min, R_max, Z_min, Z_max
IF(ios /= 0 .OR. nr < 2 .OR. nz < 2)CALL oft_abort('Invalid header in tok2d_init_file', 'freeb_add_tok2d', __FILE__)
t2d_fe%nr = nr; t2d_fe%nz = nz; t2d_fe%taxis = fb%taxis
t2d_fe%R_min = R_min; t2d_fe%R_max = R_max
t2d_fe%Z_min = Z_min; t2d_fe%Z_max = Z_max
ALLOCATE(t2d_fe%BR(nr, nz), t2d_fe%Bphi(nr, nz), t2d_fe%BZ(nr, nz))
DO ir = 1, nr
  DO iz = 1, nz
    READ(io_unit, *, IOSTAT=ios) t2d_fe%BR(ir, iz), t2d_fe%Bphi(ir, iz), t2d_fe%BZ(ir, iz)
    IF(ios /= 0)CALL oft_abort('Truncated tok2d_init_file', 'freeb_add_tok2d', __FILE__)
  END DO
END DO
CLOSE(io_unit)
NULLIFY(rhs, B_add, bnorm_init, mop, cg_sol, diag_pre)
t2d_fe%mesh => ml_mesh%mesh
CALL ml_hcurl_grad%vec_create(rhs)
CALL ml_hcurl_grad%vec_create(B_add)
CALL oft_hcurl_grad_project(ml_hcurl_grad%current_level, t2d_fe, rhs)
rhs_norm = SQRT(MAX(rhs%dot(rhs), 0.0_r8))
IF(rhs_norm > 1.0d-30)THEN
  CALL hcurl_grad_getmop(ml_hcurl_grad%current_level, mop, 'none')
  CALL create_cg_solver(cg_sol)
  CALL create_diag_pre(diag_pre)
  cg_sol%A => mop
  cg_sol%pre => diag_pre
  diag_pre%A => mop
  cg_sol%its = 800
  cg_sol%atol = MAX(1.0d-12 * rhs_norm, 1.0d-20)
  cg_sol%rtol = 1.0d-11
  cg_sol%pm = .FALSE.
  CALL B_add%set(0.0_r8)
  CALL cg_sol%apply(B_add, rhs)
  CALL B_vec%add(1.0_r8, 1.0_r8, B_add)
  IF(.NOT.keep_bn)THEN
    ALLOCATE(Bn_new(MAX(fb%nqb, 1)))
    DO q = 1, fb%nqb
      CALL tok2d_field_eval_pt(t2d_fe, fb%pt_b(:, q), Badd_pt)
      Bn_new(q) = fb%Bn_target(q) + DOT_PRODUCT(Badd_pt, fb%norm_b(:, q))
    END DO
    fb%Bn_target = Bn_new
    DEALLOCATE(Bn_new)
  END IF
  CALL ml_h1grad%vec_create(bnorm_init)
  CALL assemble_h1_bnorm(fb, ml_h1grad, fb%Bn_target, bnorm_init)
  CALL add_divout%setup(ml_hcurl_grad, 'grnd')
  add_divout%pm = .FALSE.
  CALL ml_h1grad%vec_create(add_divout%bnorm)
  CALL add_divout%bnorm%add(0.0_r8, 1.0_r8, bnorm_init)
  CALL add_divout%apply(B_vec)
  CALL add_divout%delete()
  CALL bnorm_init%delete(); DEALLOCATE(bnorm_init)
  CALL cg_sol%delete(); DEALLOCATE(cg_sol)
  CALL diag_pre%delete(); DEALLOCATE(diag_pre)
  CALL mop%delete(); DEALLOCATE(mop)
  IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1))) &
    WRITE(*,'(2A,I4,A,I4)') &
    'Added divergence-free 2D TokaMaker field from ', TRIM(filename), nr, 'x', nz
END IF
CALL rhs%delete(); DEALLOCATE(rhs)
CALL B_add%delete(); DEALLOCATE(B_add)
DEALLOCATE(t2d_fe%BR, t2d_fe%Bphi, t2d_fe%BZ)
DEBUG_STACK_POP
END SUBROUTINE freeb_add_tok2d
!------------------------------------------------------------------------------
!> Evaluate trilinearly interpolated periodic 3D (BR, Bphi, BZ) field on (R, Z, phi)
!------------------------------------------------------------------------------
SUBROUTINE vmec3d_field_eval_pt(self, pt, val)
TYPE(vmec3d_field_interp), INTENT(in) :: self
REAL(r8), INTENT(in) :: pt(3)
REAL(r8), INTENT(out) :: val(3)
INTEGER(i4) :: ir, iz, ip0, ip1
REAL(r8) :: R, phi, Z, dphi_per, phi_mod, fr, fz, fp, wr, wz, wp
REAL(r8) :: w00, w10, w01, w11, br0, br1, bp0, bp1, bz0, bz1
REAL(r8) :: BR, Bphi, BZ, cph, sph
CALL equil_cyl_coords(pt, self%taxis, R, phi, Z)
dphi_per = 2.0_r8 * pi / REAL(MAX(self%nfp, 1), r8)
phi_mod = MODULO(phi, dphi_per)
fr = (R - self%R_min) / MAX(self%R_max - self%R_min, 1.0d-12) * REAL(self%nr - 1, r8)
fz = (Z - self%Z_min) / MAX(self%Z_max - self%Z_min, 1.0d-12) * REAL(self%nz - 1, r8)
fp = (phi_mod / dphi_per) * REAL(self%nphi, r8)
fr = MIN(MAX(fr, 0.0_r8), REAL(self%nr - 1, r8) - 1.0d-12)
fz = MIN(MAX(fz, 0.0_r8), REAL(self%nz - 1, r8) - 1.0d-12)
ir = INT(fr, i4) + 1
iz = INT(fz, i4) + 1
ip0 = MODULO(INT(FLOOR(fp), i4), self%nphi) + 1
ip1 = MODULO(ip0, self%nphi) + 1
wr = fr - REAL(ir - 1, r8)
wz = fz - REAL(iz - 1, r8)
wp = fp - REAL(FLOOR(fp), r8)
w00 = (1.0_r8 - wr) * (1.0_r8 - wz)
w10 = wr * (1.0_r8 - wz)
w01 = (1.0_r8 - wr) * wz
w11 = wr * wz
br0 = w00*self%BR(ir,iz,ip0) + w10*self%BR(ir+1,iz,ip0) + w01*self%BR(ir,iz+1,ip0) + w11*self%BR(ir+1,iz+1,ip0)
br1 = w00*self%BR(ir,iz,ip1) + w10*self%BR(ir+1,iz,ip1) + w01*self%BR(ir,iz+1,ip1) + w11*self%BR(ir+1,iz+1,ip1)
bp0 = w00*self%Bphi(ir,iz,ip0) + w10*self%Bphi(ir+1,iz,ip0) + w01*self%Bphi(ir,iz+1,ip0) + w11*self%Bphi(ir+1,iz+1,ip0)
bp1 = w00*self%Bphi(ir,iz,ip1) + w10*self%Bphi(ir+1,iz,ip1) + w01*self%Bphi(ir,iz+1,ip1) + w11*self%Bphi(ir+1,iz+1,ip1)
bz0 = w00*self%BZ(ir,iz,ip0) + w10*self%BZ(ir+1,iz,ip0) + w01*self%BZ(ir,iz+1,ip0) + w11*self%BZ(ir+1,iz+1,ip0)
bz1 = w00*self%BZ(ir,iz,ip1) + w10*self%BZ(ir+1,iz,ip1) + w01*self%BZ(ir,iz+1,ip1) + w11*self%BZ(ir+1,iz+1,ip1)
BR   = (1.0_r8 - wp)*br0 + wp*br1
Bphi = (1.0_r8 - wp)*bp0 + wp*bp1
BZ   = (1.0_r8 - wp)*bz0 + wp*bz1
cph = COS(phi); sph = SIN(phi)
SELECT CASE(self%taxis)
  CASE(1) ! (x,y,z) = (Z, R cos phi, R sin phi); e_phi = (0, -sin phi, cos phi)
    val = (/ BZ, BR*cph - Bphi*sph, BR*sph + Bphi*cph /)
  CASE(2)
    val = (/ BR*sph + Bphi*cph, BZ, BR*cph - Bphi*sph /)
  CASE DEFAULT
    val = (/ BR*cph - Bphi*sph, BR*sph + Bphi*cph, BZ /)
END SELECT
END SUBROUTINE vmec3d_field_eval_pt
!------------------------------------------------------------------------------
!> FEM interpolator callback for periodic 3D VMEC equilibrium magnetic field
!------------------------------------------------------------------------------
SUBROUTINE vmec3d_field_interp_apply(self, cell, f, gop, val)
CLASS(vmec3d_field_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3)
pt = self%mesh%log2phys(cell, f)
CALL vmec3d_field_eval_pt(self, pt, val)
END SUBROUTINE vmec3d_field_interp_apply
!------------------------------------------------------------------------------
!> Initialize B_vec on a fixed-boundary periodic domain from a precomputed 3D
!! VMEC field binary grid via exact divergence-free L2 projection onto
!! H(curl)+grad(H^1) with zero normal boundary flux (B . n = 0)
!------------------------------------------------------------------------------
SUBROUTINE freeb_init_vmec3d(ml_mesh, ml_hcurl_grad, ml_h1grad, B_vec, filename, &
    taxis, rel_proj_err)
TYPE(multigrid_mesh), INTENT(inout) :: ml_mesh
TYPE(oft_ml_fem_comp_type), TARGET, INTENT(inout) :: ml_hcurl_grad
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_h1grad
CLASS(oft_vector), TARGET, INTENT(inout) :: B_vec
CHARACTER(LEN=*), INTENT(in) :: filename
INTEGER(i4), OPTIONAL, INTENT(in) :: taxis
REAL(r8), OPTIONAL, INTENT(out) :: rel_proj_err
INTEGER(i4) :: io_unit, ios, nfp, nr, nz, nphi, i, m, qord, ierr
REAL(r8) :: R_min, R_max, Z_min, Z_max, rhs_norm, vol, det, goptmp(3,4)
REAL(r8) :: b_ref(3), b_fe_val(3), err_loc(2), err_glob(2), proj_err
LOGICAL :: curved
CLASS(oft_mesh), POINTER :: mesh
CLASS(oft_vector), POINTER :: rhs
CLASS(oft_matrix), POINTER :: mop
CLASS(oft_solver), POINTER :: cg_sol, diag_pre
TYPE(oft_quad_type) :: vquad
TYPE(vmec3d_field_interp) :: v3d_fe
TYPE(oft_hcurl_grad_rinterp) :: B_fe
TYPE(oft_hcurl_grad_divout) :: init_divout
DEBUG_STACK_PUSH
OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='OLD', ACTION='READ', &
  ACCESS='STREAM', FORM='UNFORMATTED', IOSTAT=ios)
IF(ios /= 0)CALL oft_abort('Could not open vmec_init_file', 'freeb_init_vmec3d', __FILE__)
READ(io_unit, IOSTAT=ios) nfp, nr, nz, nphi, R_min, R_max, Z_min, Z_max
IF(ios /= 0 .OR. nr < 2 .OR. nz < 2 .OR. nphi < 2) &
  CALL oft_abort('Invalid header in vmec_init_file', 'freeb_init_vmec3d', __FILE__)
v3d_fe%nfp = nfp; v3d_fe%nr = nr; v3d_fe%nz = nz; v3d_fe%nphi = nphi
v3d_fe%taxis = 1
IF(PRESENT(taxis))v3d_fe%taxis = taxis
v3d_fe%R_min = R_min; v3d_fe%R_max = R_max
v3d_fe%Z_min = Z_min; v3d_fe%Z_max = Z_max
ALLOCATE(v3d_fe%BR(nr, nz, nphi), v3d_fe%Bphi(nr, nz, nphi), v3d_fe%BZ(nr, nz, nphi))
READ(io_unit, IOSTAT=ios) v3d_fe%BR
IF(ios == 0)READ(io_unit, IOSTAT=ios) v3d_fe%Bphi
IF(ios == 0)READ(io_unit, IOSTAT=ios) v3d_fe%BZ
CLOSE(io_unit)
IF(ios /= 0)CALL oft_abort('Truncated vmec_init_file', 'freeb_init_vmec3d', __FILE__)
mesh => ml_mesh%mesh
v3d_fe%mesh => mesh
NULLIFY(rhs, mop, cg_sol, diag_pre)
CALL ml_hcurl_grad%vec_create(rhs)
CALL oft_hcurl_grad_project(ml_hcurl_grad%current_level, v3d_fe, rhs)
rhs_norm = SQRT(MAX(rhs%dot(rhs), 0.0_r8))
IF(rhs_norm <= 1.0d-30)CALL oft_abort('Zero VMEC projection RHS', 'freeb_init_vmec3d', __FILE__)
CALL hcurl_grad_getmop(ml_hcurl_grad%current_level, mop, 'none')
CALL create_cg_solver(cg_sol)
CALL create_diag_pre(diag_pre)
cg_sol%A => mop
cg_sol%pre => diag_pre
diag_pre%A => mop
cg_sol%its = 800
cg_sol%atol = MAX(1.0d-12 * rhs_norm, 1.0d-20)
cg_sol%rtol = 1.0d-11
cg_sol%pm = .FALSE.
CALL B_vec%set(0.0_r8)
CALL cg_sol%apply(B_vec, rhs)
!--- Exact divergence-free and B.n = 0 projection in H(curl)+grad(H^1)
CALL init_divout%setup(ml_hcurl_grad, 'grnd')
init_divout%pm = .FALSE.
CALL init_divout%apply(B_vec)
CALL init_divout%delete()
!--- Measure exact k=0 L2 projection error ||B_0 - B_VMEC|| / ||B_VMEC||
B_fe%u => B_vec
CALL B_fe%setup(ml_hcurl_grad%current_level)
qord = MIN(2 * ml_h1grad%current_level%order, 8_i4)
CALL mesh%quad_rule(qord, vquad)
err_loc = 0.0_r8
DO i = 1, mesh%nc
  curved = cell_is_curved(mesh, i)
  IF(.NOT.curved)CALL mesh%jacobian(i, vquad%pts(:, 1), goptmp, vol)
  DO m = 1, vquad%np
    IF(curved)CALL mesh%jacobian(i, vquad%pts(:, m), goptmp, vol)
    det = vol * vquad%wts(m)
    CALL v3d_fe%interp(i, vquad%pts(:, m), goptmp, b_ref)
    CALL B_fe%interp(i, vquad%pts(:, m), goptmp, b_fe_val)
    err_loc(1) = err_loc(1) + SUM((b_fe_val - b_ref)**2) * det
    err_loc(2) = err_loc(2) + SUM(b_ref**2) * det
  END DO
END DO
CALL vquad%delete()
CALL B_fe%delete()
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(err_loc, err_glob, 2, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
err_glob = err_loc
#endif
proj_err = SQRT(err_glob(1) / MAX(err_glob(2), 1.0d-30))
IF(PRESENT(rel_proj_err))rel_proj_err = proj_err
IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1))) &
  WRITE(*,'(2A,I4,A,I4,A,I4,A,ES10.3)') &
  'Initialized divergence-free 3D VMEC field from ', TRIM(filename), &
  nr, 'x', nz, 'x', nphi, '  rel_L2_err=', proj_err
CALL cg_sol%delete(); DEALLOCATE(cg_sol)
CALL diag_pre%delete(); DEALLOCATE(diag_pre)
CALL mop%delete(); DEALLOCATE(mop)
CALL rhs%delete(); DEALLOCATE(rhs)
DEALLOCATE(v3d_fe%BR, v3d_fe%Bphi, v3d_fe%BZ)
DEBUG_STACK_POP
END SUBROUTINE freeb_init_vmec3d
!------------------------------------------------------------------------------
!> Level-2 open free-boundary update: 3D multi-period plasma Biot-Savart normal
!! field update + toroidal circulation image elimination + harmonic Neumann lift
!------------------------------------------------------------------------------
SUBROUTINE freeb_level2_update(fb, ml_mesh, ml_h1grad, B_fe, J_fe, B_vec, omega_b, &
    dBn_rel, alpha_img_out)
TYPE(freeb_state), INTENT(inout) :: fb
TYPE(multigrid_mesh), INTENT(inout) :: ml_mesh
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_h1grad
CLASS(fem_interp), INTENT(inout) :: B_fe
CLASS(fem_interp), INTENT(inout) :: J_fe
CLASS(oft_vector), INTENT(inout) :: B_vec
REAL(r8), INTENT(in) :: omega_b
REAL(r8), INTENT(out) :: dBn_rel
REAL(r8), INTENT(out) :: alpha_img_out
INTEGER(i4) :: i, m, q, p, ip, nsrc_loc, nsrc_tot, nbdy_tot, nquad_tot, ierr, nprocs, cnt_c, idx_c
INTEGER(i4), ALLOCATABLE :: recv_cnt(:), displs(:), cell_cnt(:), cell_off(:)
REAL(r8) :: det, vol, goptmp(3,4), pt(3), Jval(3), jmag, jmax_loc, jmax_glob, jcut
REAL(r8) :: dphi_per, ang, cth, sth, rsrc(3), wsrc(3), dr(3), r2, inv_r3, Bpl(3), bn_bs
REAL(r8) :: num_loc, den_loc, num_glob, den_glob, gamma_curr, alpha_img
REAL(r8), ALLOCATABLE :: src_loc(:,:), src_all(:,:), Bn_bs_arr(:)
REAL(r8), PARAMETER :: inv_4pi = 1.0_r8 / (4.0_r8 * pi)
LOGICAL :: curved
CLASS(oft_mesh), POINTER :: mesh
TYPE(oft_quad_type) :: vquad
CLASS(oft_vector), POINTER :: bnorm_new
DEBUG_STACK_PUSH
mesh => ml_mesh%mesh
!--- 1. Gather interior current dipoles (x', mu0*J(x')*dV' / (4*pi)) across all MPI ranks
!---    Note J_fe returns curl(B) = mu0 * J_SI, so mu0/(4*pi) * J_SI * dV = J_fe * dV / (4*pi)
IF(mesh%type == 3)THEN
  CALL mesh%quad_rule(4_i4, vquad)
ELSE
  CALL mesh%quad_rule(3_i4, vquad)
END IF
jmax_loc = 0.0_r8
!$omp parallel do default(shared) private(i,goptmp,vol,Jval) reduction(max:jmax_loc) schedule(guided)
DO i = 1, mesh%nc
  CALL mesh%jacobian(i, vquad%pts(:, 1), goptmp, vol)
  CALL J_fe%interp(i, vquad%pts(:, 1), goptmp, Jval)
  jmax_loc = MAX(jmax_loc, SQRT(SUM(Jval**2)))
END DO
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(jmax_loc, jmax_glob, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#else
jmax_glob = jmax_loc
#endif
jcut = 1.0d-5 * jmax_glob
! Count active current dipoles per cell on this rank (deterministic order under OpenMP)
ALLOCATE(cell_cnt(MAX(mesh%nc, 1)), cell_off(MAX(mesh%nc, 1)))
cell_cnt = 0
!$omp parallel do default(shared) private(i,m,curved,goptmp,vol,Jval,jmag,cnt_c) schedule(guided)
DO i = 1, mesh%nc
  cnt_c = 0
  curved = cell_is_curved(mesh, i)
  IF(.NOT.curved)CALL mesh%jacobian(i, vquad%pts(:, 1), goptmp, vol)
  DO m = 1, vquad%np
    IF(curved)CALL mesh%jacobian(i, vquad%pts(:, m), goptmp, vol)
    CALL J_fe%interp(i, vquad%pts(:, m), goptmp, Jval)
    jmag = SQRT(SUM(Jval**2))
    IF(jmag > jcut)cnt_c = cnt_c + 1
  END DO
  cell_cnt(i) = cnt_c
END DO
nsrc_loc = 0
DO i = 1, mesh%nc
  cell_off(i) = nsrc_loc
  nsrc_loc = nsrc_loc + cell_cnt(i)
END DO
ALLOCATE(src_loc(6, MAX(nsrc_loc, 1)))
!$omp parallel do default(shared) private(i,m,curved,goptmp,vol,Jval,jmag,det,idx_c) schedule(guided)
DO i = 1, mesh%nc
  IF(cell_cnt(i) == 0)CYCLE
  idx_c = cell_off(i)
  curved = cell_is_curved(mesh, i)
  IF(.NOT.curved)CALL mesh%jacobian(i, vquad%pts(:, 1), goptmp, vol)
  DO m = 1, vquad%np
    IF(curved)CALL mesh%jacobian(i, vquad%pts(:, m), goptmp, vol)
    CALL J_fe%interp(i, vquad%pts(:, m), goptmp, Jval)
    jmag = SQRT(SUM(Jval**2))
    IF(jmag > jcut)THEN
      det = vol * vquad%wts(m)
      idx_c = idx_c + 1
      src_loc(1:3, idx_c) = mesh%log2phys(i, vquad%pts(:, m))
      src_loc(4:6, idx_c) = Jval * (det * inv_4pi)
    END IF
  END DO
END DO
DEALLOCATE(cell_cnt, cell_off)
nquad_tot = INT(mesh%global%nc, i4) * vquad%np
CALL vquad%delete()
!--- Allgather all dipoles across MPI ranks
nprocs = oft_env%nprocs
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(fb%nqb, nbdy_tot, 1, OFT_MPI_I4, MPI_SUM, oft_env%COMM, ierr)
ALLOCATE(recv_cnt(nprocs), displs(nprocs))
CALL MPI_ALLGATHER(nsrc_loc, 1, OFT_MPI_I4, recv_cnt, 1, OFT_MPI_I4, oft_env%COMM, ierr)
nsrc_tot = SUM(recv_cnt)
recv_cnt = 6 * recv_cnt
displs(1) = 0
DO p = 2, nprocs
  displs(p) = displs(p - 1) + recv_cnt(p - 1)
END DO
ALLOCATE(src_all(6, MAX(nsrc_tot, 1)))
IF(nsrc_tot > 0)THEN
  CALL MPI_ALLGATHERV(src_loc, 6 * nsrc_loc, OFT_MPI_R8, src_all, recv_cnt, displs, &
    OFT_MPI_R8, oft_env%COMM, ierr)
END IF
DEALLOCATE(recv_cnt, displs)
#else
nbdy_tot = fb%nqb
nsrc_tot = nsrc_loc
ALLOCATE(src_all(6, MAX(nsrc_tot, 1)))
IF(nsrc_tot > 0)src_all(:, 1:nsrc_tot) = src_loc(:, 1:nsrc_tot)
#endif
#ifdef MHD_EQ3_PROFILE
IF(oft_env%head_proc)THEN
  WRITE(*,'(A,I8,A,I9,A,I9,A,F10.2)') &
    'FREEB_GPU_METRICS: N_bdy=', nbdy_tot, '  N_quad_tot=', nquad_tot, &
    '  N_quad_act=', nsrc_tot, &
    '  dense_K_MB=', 8.0_r8 * 3.0_r8 * REAL(nbdy_tot, r8) * REAL(nquad_tot, r8) * 1.0d-6
END IF
#endif
DEALLOCATE(src_loc)
!--- 2. Evaluate 3D multi-period Biot-Savart at all local boundary quadrature points
ALLOCATE(Bn_bs_arr(MAX(fb%nqb, 1)))
dphi_per = 2.0_r8 * pi / REAL(fb%nfp, r8)
num_loc = 0.0_r8; den_loc = 0.0_r8
!$omp parallel do default(shared) private(q,pt,Bpl,ip,ang,cth,sth,p,rsrc,wsrc,dr,r2,inv_r3,bn_bs) &
!$omp reduction(+:num_loc,den_loc) schedule(static)
DO q = 1, fb%nqb
  Bpl = 0.0_r8
  pt = fb%pt_b(:, q)
  DO ip = 0, fb%nfp - 1
    ang = REAL(ip, r8) * dphi_per
    cth = COS(ang); sth = SIN(ang)
    DO p = 1, nsrc_tot
      IF(ip == 0)THEN
        rsrc = src_all(1:3, p)
        wsrc = src_all(4:6, p)
      ELSE
        rsrc = rot_axis(src_all(1:3, p), cth, sth, fb%taxis)
        wsrc = rot_axis(src_all(4:6, p), cth, sth, fb%taxis)
      END IF
      dr = pt - rsrc
      r2 = dr(1)*dr(1) + dr(2)*dr(2) + dr(3)*dr(3)
      IF(r2 > 1.0d-8)THEN
        inv_r3 = 1.0_r8 / (r2 * SQRT(r2))
        Bpl(1) = Bpl(1) + (wsrc(2)*dr(3) - wsrc(3)*dr(2)) * inv_r3
        Bpl(2) = Bpl(2) + (wsrc(3)*dr(1) - wsrc(1)*dr(3)) * inv_r3
        Bpl(3) = Bpl(3) + (wsrc(1)*dr(2) - wsrc(2)*dr(1)) * inv_r3
      END IF
    END DO
  END DO
  bn_bs = DOT_PRODUCT(fb%Bcoil_b(:, q) + Bpl, fb%norm_b(:, q))
  Bn_bs_arr(q) = bn_bs
  num_loc = num_loc + ((bn_bs - fb%Bn_target(q))**2) * fb%det_b(q)
  den_loc = den_loc + (bn_bs**2) * fb%det_b(q)
END DO
DEALLOCATE(src_all)
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(num_loc, num_glob, 1, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(den_loc, den_glob, 1, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
num_glob = num_loc; den_glob = den_loc
#endif
dBn_rel = SQRT(num_glob / MAX(den_glob, 1.0d-30))
!--- 3. Under-relax target B_n and assemble new H^1 bnorm vector
DO q = 1, fb%nqb
  fb%Bn_target(q) = (1.0_r8 - omega_b) * fb%Bn_target(q) + omega_b * Bn_bs_arr(q)
END DO
DEALLOCATE(Bn_bs_arr)
CALL ml_h1grad%vec_create(bnorm_new)
CALL assemble_h1_bnorm(fb, ml_h1grad, fb%Bn_target, bnorm_new)
!--- 4. Eliminate spurious poloidal wall image current via harmonic toroidal mode B_harm
gamma_curr = eval_loop_circulation(fb, ml_mesh, B_fe)
alpha_img = (gamma_curr - fb%gamma_coil) / MAX(ABS(fb%gamma_harm), 1.0d-30) * SIGN(1.0_r8, fb%gamma_harm)
alpha_img_out = alpha_img
IF(ABS(alpha_img) > 1.0d-14)THEN
  CALL B_vec%add(1.0_r8, -omega_b * alpha_img, fb%B_harm)
END IF
!--- 5. Apply exact curl-free harmonic Neumann lift B <- B + grad(phi_b) and sync eq_u
CALL mhd_eq3_apply_bnorm(bnorm_new, B_vec)
CALL bnorm_new%delete(); DEALLOCATE(bnorm_new)
DEBUG_STACK_POP
END SUBROUTINE freeb_level2_update
!------------------------------------------------------------------------------
!> L2-project any 3-component vector interpolator onto vector Lagrange FE space
!------------------------------------------------------------------------------
SUBROUTINE freeb_project_to_vlag(ml_lag, ml_vlag, field_in, vec_out)
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_lag
TYPE(oft_ml_fem_comp_type), TARGET, INTENT(inout) :: ml_vlag
CLASS(fem_interp), INTENT(inout) :: field_in
CLASS(oft_vector), INTENT(inout) :: vec_out
CLASS(oft_matrix), POINTER :: vmop
CLASS(oft_solver), POINTER :: lminv
CLASS(oft_vector), POINTER :: rhs
DEBUG_STACK_PUSH
NULLIFY(vmop, lminv, rhs)
CALL oft_lag_vgetmop(ml_vlag%current_level, vmop, 'none')
CALL create_cg_solver(lminv)
lminv%A => vmop
lminv%its = -3
lminv%pm = .FALSE.
CALL create_diag_pre(lminv%pre)
CALL ml_vlag%vec_create(rhs)
CALL oft_lag_vproject(ml_lag%current_level, field_in, rhs)
CALL vec_out%set(0.0_r8)
CALL lminv%apply(vec_out, rhs)
CALL lminv%delete(.TRUE.); DEALLOCATE(lminv)
CALL vmop%delete(); DEALLOCATE(vmop)
CALL rhs%delete(); DEALLOCATE(rhs)
DEBUG_STACK_POP
END SUBROUTINE freeb_project_to_vlag
!------------------------------------------------------------------------------
!> Level-2 open-boundary Biot-Savart + harmonic Neumann lift for vector-Lagrange B
!------------------------------------------------------------------------------
SUBROUTINE freeb_level2_update_vlag(fb, ml_mesh, ml_h1grad, ml_lag, ml_vlag, &
    B_fe, J_fe, B_vlag, B_harm_vlag, omega_b, dBn_rel, alpha_img_out)
TYPE(freeb_state), INTENT(inout) :: fb
TYPE(multigrid_mesh), INTENT(inout) :: ml_mesh
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ml_h1grad, ml_lag
TYPE(oft_ml_fem_comp_type), TARGET, INTENT(inout) :: ml_vlag
CLASS(fem_interp), INTENT(inout) :: B_fe, J_fe
CLASS(oft_vector), INTENT(inout) :: B_vlag
CLASS(oft_vector), INTENT(inout) :: B_harm_vlag
REAL(r8), INTENT(in) :: omega_b
REAL(r8), INTENT(out) :: dBn_rel
REAL(r8), INTENT(out) :: alpha_img_out
INTEGER(i4) :: i, m, q, p, ip, nsrc_loc, nsrc_tot, nbdy_tot, nquad_tot, ierr, nprocs, cnt_c, idx_c
INTEGER(i4), ALLOCATABLE :: recv_cnt(:), displs(:), cell_cnt(:), cell_off(:)
REAL(r8) :: det, vol, goptmp(3,4), pt(3), Jval(3), Bval(3), jmag, jmax_loc, jmax_glob, jcut
REAL(r8) :: dphi, cth, sth, rsrc(3), wsrc(3), dr(3), r2, inv_r3, Bpl(3)
REAL(r8) :: bn_bs, num_loc, den_loc, num_glob, den_glob, gamma_curr, alpha_img, fac_bs
REAL(r8), ALLOCATABLE :: src_loc(:,:), src_all(:,:), Bn_bs_arr(:), dBn_arr(:)
LOGICAL :: curved
CLASS(oft_mesh), POINTER :: mesh
TYPE(oft_quad_type) :: vquad
CLASS(oft_vector), POINTER :: bnorm_diff, phi_vec, dB_vlag
CLASS(oft_matrix), POINTER :: lop
CLASS(oft_solver), POINTER :: h1inv
TYPE(oft_h1_zerogrnd) :: h1_grnd
TYPE(oft_h1_ginterp) :: gphi_fe
DEBUG_STACK_PUSH
IF(.NOT.fb%initialized)CALL oft_abort('Call freeb_init_vacuum before freeb_level2_update_vlag', &
  'freeb_level2_update_vlag', __FILE__)
mesh => ml_mesh%mesh
CALL mesh%quad_rule(MIN(fb%bqord, 4), vquad)
!--- 1. Collect local plasma current source quadrature points [pt(3), J*dV*(mu0/4pi)(3)]
jmax_loc = 0.0_r8
DO i = 1, mesh%nc
  CALL mesh%jacobian(i, vquad%pts(:, 1), goptmp, vol)
  CALL J_fe%interp(i, vquad%pts(:, 1), goptmp, Jval)
  jmax_loc = MAX(jmax_loc, SQRT(Jval(1)**2 + Jval(2)**2 + Jval(3)**2))
END DO
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(jmax_loc, jmax_glob, 1, OFT_MPI_R8, MPI_MAX, oft_env%COMM, ierr)
#else
jmax_glob = jmax_loc
#endif
jcut = 1.0d-4 * jmax_glob
nsrc_loc = 0
DO i = 1, mesh%nc
  curved = cell_is_curved(mesh, i)
  IF(.NOT.curved)CALL mesh%jacobian(i, vquad%pts(:, 1), goptmp, vol)
  DO m = 1, vquad%np
    IF(curved)CALL mesh%jacobian(i, vquad%pts(:, m), goptmp, vol)
    CALL J_fe%interp(i, vquad%pts(:, m), goptmp, Jval)
    jmag = SQRT(Jval(1)**2 + Jval(2)**2 + Jval(3)**2)
    IF(jmag > jcut)nsrc_loc = nsrc_loc + 1
  END DO
END DO
ALLOCATE(src_loc(6, MAX(nsrc_loc, 1)))
fac_bs = 1.0_r8 / (4.0_r8 * pi)
nsrc_loc = 0
DO i = 1, mesh%nc
  curved = cell_is_curved(mesh, i)
  IF(.NOT.curved)CALL mesh%jacobian(i, vquad%pts(:, 1), goptmp, vol)
  DO m = 1, vquad%np
    IF(curved)CALL mesh%jacobian(i, vquad%pts(:, m), goptmp, vol)
    CALL J_fe%interp(i, vquad%pts(:, m), goptmp, Jval)
    jmag = SQRT(Jval(1)**2 + Jval(2)**2 + Jval(3)**2)
    IF(jmag > jcut)THEN
      nsrc_loc = nsrc_loc + 1
      det = vol * vquad%wts(m)
      src_loc(1:3, nsrc_loc) = mesh%log2phys(i, vquad%pts(:, m))
      src_loc(4:6, nsrc_loc) = Jval * (det * fac_bs)
    END IF
  END DO
END DO
CALL vquad%delete()
nprocs = oft_env%nprocs
#ifdef HAVE_MPI
ALLOCATE(recv_cnt(nprocs), displs(nprocs))
CALL MPI_ALLGATHER(nsrc_loc, 1, OFT_MPI_I4, recv_cnt, 1, OFT_MPI_I4, oft_env%COMM, ierr)
nsrc_tot = SUM(recv_cnt)
displs(1) = 0
DO p = 2, nprocs
  displs(p) = displs(p - 1) + recv_cnt(p - 1)
END DO
ALLOCATE(src_all(6, MAX(nsrc_tot, 1)))
recv_cnt = 6 * recv_cnt
displs = 6 * displs
CALL MPI_ALLGATHERV(src_loc, 6*nsrc_loc, OFT_MPI_R8, src_all, recv_cnt, displs, &
  OFT_MPI_R8, oft_env%COMM, ierr)
DEALLOCATE(recv_cnt, displs)
#else
nsrc_tot = nsrc_loc
ALLOCATE(src_all(6, MAX(nsrc_tot, 1)))
IF(nsrc_tot > 0)src_all(:, 1:nsrc_tot) = src_loc(:, 1:nsrc_tot)
#endif
DEALLOCATE(src_loc)
!--- 2. Evaluate Biot-Savart B_n on boundary quad points
ALLOCATE(Bn_bs_arr(MAX(fb%nqb, 1)), dBn_arr(MAX(fb%nqb, 1)))
Bn_bs_arr = 0.0_r8
num_loc = 0.0_r8; den_loc = 0.0_r8
!$omp parallel do default(shared) private(q,pt,Bpl,ip,dphi,cth,sth,p,rsrc,wsrc,dr,r2,inv_r3,bn_bs) &
!$omp reduction(+:num_loc,den_loc) schedule(static)
DO q = 1, fb%nqb
  pt = fb%pt_b(:, q)
  Bpl = 0.0_r8
  DO ip = 0, fb%nfp - 1
    dphi = 2.0_r8 * pi * REAL(ip, r8) / REAL(fb%nfp, r8)
    cth = COS(dphi); sth = SIN(dphi)
    DO p = 1, nsrc_tot
      IF(ip == 0)THEN
        rsrc = src_all(1:3, p)
        wsrc = src_all(4:6, p)
      ELSE
        rsrc = rot_axis(src_all(1:3, p), cth, sth, fb%taxis)
        wsrc = rot_axis(src_all(4:6, p), cth, sth, fb%taxis)
      END IF
      dr = pt - rsrc
      r2 = dr(1)*dr(1) + dr(2)*dr(2) + dr(3)*dr(3)
      IF(r2 > 1.0d-8)THEN
        inv_r3 = 1.0_r8 / (r2 * SQRT(r2))
        Bpl(1) = Bpl(1) + (wsrc(2)*dr(3) - wsrc(3)*dr(2)) * inv_r3
        Bpl(2) = Bpl(2) + (wsrc(3)*dr(1) - wsrc(1)*dr(3)) * inv_r3
        Bpl(3) = Bpl(3) + (wsrc(1)*dr(2) - wsrc(2)*dr(1)) * inv_r3
      END IF
    END DO
  END DO
  bn_bs = DOT_PRODUCT(fb%Bcoil_b(:, q) + Bpl, fb%norm_b(:, q))
  Bn_bs_arr(q) = bn_bs
  num_loc = num_loc + ((bn_bs - fb%Bn_target(q))**2) * fb%det_b(q)
  den_loc = den_loc + (bn_bs**2) * fb%det_b(q)
END DO
DEALLOCATE(src_all)
#ifdef HAVE_MPI
CALL MPI_ALLREDUCE(num_loc, num_glob, 1, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
CALL MPI_ALLREDUCE(den_loc, den_glob, 1, OFT_MPI_R8, MPI_SUM, oft_env%COMM, ierr)
#else
num_glob = num_loc; den_glob = den_loc
#endif
dBn_rel = SQRT(num_glob / MAX(den_glob, 1.0d-30))
!--- 3. Under-relax target B_n and eliminate poloidal wall image current
DO q = 1, fb%nqb
  fb%Bn_target(q) = (1.0_r8 - omega_b) * fb%Bn_target(q) + omega_b * Bn_bs_arr(q)
END DO
gamma_curr = eval_loop_circulation(fb, ml_mesh, B_fe)
alpha_img = (gamma_curr - fb%gamma_coil) / MAX(ABS(fb%gamma_harm), 1.0d-30) * SIGN(1.0_r8, fb%gamma_harm)
alpha_img_out = alpha_img
IF(ABS(alpha_img) > 1.0d-14)THEN
  CALL B_vlag%add(1.0_r8, -omega_b * alpha_img, B_harm_vlag)
END IF
!--- 4. Compute remaining boundary normal mismatch dBn = Bn_target - B_vlag . n_b
DO q = 1, fb%nqb
  CALL mesh%jacobian(fb%bq_cell(q), fb%bq_flog(:, q), goptmp, vol)
  CALL B_fe%interp(fb%bq_cell(q), fb%bq_flog(:, q), goptmp, Bval)
  dBn_arr(q) = fb%Bn_target(q) - DOT_PRODUCT(Bval, fb%norm_b(:, q))
END DO
DEALLOCATE(Bn_bs_arr)
!--- 5. Solve curl-free harmonic Neumann lift L * phi_b = int_{dOmega} v * dBn dS in H^1
NULLIFY(bnorm_diff, phi_vec, dB_vlag, lop, h1inv)
CALL ml_h1grad%vec_create(bnorm_diff)
CALL ml_h1grad%vec_create(phi_vec)
CALL assemble_h1_bnorm(fb, ml_h1grad, dBn_arr, bnorm_diff)
DEALLOCATE(dBn_arr)
h1_grnd%ML_H1_rep => ml_h1grad
CALL h1_grnd%apply(bnorm_diff)
CALL oft_h1_getlop(ml_h1grad%current_level, lop, 'grnd')
CALL create_cg_solver(h1inv)
h1inv%A => lop
h1inv%its = -3
h1inv%atol = 1.0d-11
h1inv%rtol = 1.0d-10
h1inv%pm = .FALSE.
CALL create_diag_pre(h1inv%pre)
CALL phi_vec%set(0.0_r8)
CALL h1inv%apply(phi_vec, bnorm_diff)
!--- 6. L2-project grad(phi_b) into vector Lagrange and add to B_vlag
gphi_fe%u => phi_vec
CALL gphi_fe%setup(ml_h1grad%current_level)
CALL ml_vlag%vec_create(dB_vlag)
CALL freeb_project_to_vlag(ml_lag, ml_vlag, gphi_fe, dB_vlag)
CALL B_vlag%add(1.0_r8, 1.0_r8, dB_vlag)
CALL gphi_fe%delete()
CALL dB_vlag%delete(); DEALLOCATE(dB_vlag)
CALL h1inv%delete(.TRUE.); DEALLOCATE(h1inv)
CALL lop%delete(); DEALLOCATE(lop)
CALL bnorm_diff%delete(); DEALLOCATE(bnorm_diff)
CALL phi_vec%delete(); DEALLOCATE(phi_vec)
DEBUG_STACK_POP
END SUBROUTINE freeb_level2_update_vlag
!------------------------------------------------------------------------------
!> Interpolator callback for spatially varying SOL/vacuum resistivity eta(x)
!------------------------------------------------------------------------------
SUBROUTINE eta_profile_interp_apply(self, cell, f, gop, val)
CLASS(eta_profile_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: Tval(1), s_T, s_lo, s_hi, u, w_vac
CALL self%oft_lag_rinterp%interp(cell, f, gop, Tval)
s_T = 1.0_r8 - (Tval(1) - self%T_wall) / MAX(self%T_max - self%T_wall, 1.0d-30)
s_T = MIN(MAX(s_T, 0.0_r8), 1.0_r8)
s_lo = MAX(self%s_lcfs - MIN(self%delta_s, 0.04_r8 * self%s_lcfs), 0.0_r8)
s_hi = MIN(self%s_lcfs + MIN(0.5_r8 * self%delta_s, 0.5_r8 * MAX(1.0_r8 - self%s_lcfs, 1.0d-4)), 1.0_r8)
u = (s_T - s_lo) / MAX(s_hi - s_lo, 1.0d-5)
w_vac = fb_smoothstep5(u)
val(1) = self%eta_plasma * (1.0_r8 + (self%eta_vac_ratio - 1.0_r8) * w_vac)
END SUBROUTINE eta_profile_interp_apply
!------------------------------------------------------------------------------
!> Project spatially varying resistivity eta(x) (eta_plasma inside LCFS ->
!! eta_vac_ratio * eta_plasma in open-field-line SOL) onto scalar Lagrange FE
!!
!! Uses direct monotone nodal evaluation on the shared scalar Lagrange space
!! of `T_vec` to eliminate L2-projection Gibbs undershoot on coarse Q2 hexes
!! and high-order p=3 elements (which otherwise drives local eta -> 0 near LCFS).
!------------------------------------------------------------------------------
SUBROUTINE freeb_project_eta(lag_rep, T_vec, T_max, T_wall, s_lcfs, eta_plasma, &
    eta_vac_ratio, eta_vec, delta_s)
CLASS(oft_afem_type), INTENT(inout) :: lag_rep
CLASS(oft_vector), TARGET, INTENT(inout) :: T_vec
REAL(r8), INTENT(in) :: T_max, T_wall, s_lcfs, eta_plasma, eta_vac_ratio
CLASS(oft_vector), INTENT(inout) :: eta_vec
REAL(r8), OPTIONAL, INTENT(in) :: delta_s
INTEGER(i4) :: i
REAL(r8) :: ds_loc, r_eta, s_lo, s_hi, s_T, u, w_vac, denom_T
REAL(r8), POINTER :: tvals(:), evals(:)
DEBUG_STACK_PUSH
ds_loc = 0.04_r8
IF(PRESENT(delta_s))ds_loc = delta_s
r_eta = MAX(eta_vac_ratio, 1.0_r8)
s_lo = MIN(s_lcfs, 0.99_r8)
s_hi = MIN(s_lcfs + MIN(ds_loc, 0.08_r8 * MAX(1.0_r8 - s_lcfs, 1.0d-4)), 1.0_r8)
denom_T = MAX(T_max - T_wall, 1.0d-30)
NULLIFY(tvals, evals)
CALL T_vec%get_local(tvals)
CALL eta_vec%get_local(evals)
DO i = 1, lag_rep%ne
  s_T = 1.0_r8 - (tvals(i) - T_wall) / denom_T
  s_T = MIN(MAX(s_T, 0.0_r8), 1.0_r8)
  u = (s_T - s_lo) / MAX(s_hi - s_lo, 1.0d-5)
  w_vac = fb_smoothstep5(u)
  evals(i) = eta_plasma * (1.0_r8 + (r_eta - 1.0_r8) * w_vac)
END DO
CALL eta_vec%restore_local(evals)
DEALLOCATE(tvals, evals)
DEBUG_STACK_POP
END SUBROUTINE freeb_project_eta
!------------------------------------------------------------------------------
!> Release all storage owned by @ref freeb_state
!------------------------------------------------------------------------------
SUBROUTINE freeb_delete(fb)
TYPE(freeb_state), INTENT(inout) :: fb
IF(ALLOCATED(fb%coils%r1))DEALLOCATE(fb%coils%r1)
IF(ALLOCATED(fb%coils%r2))DEALLOCATE(fb%coils%r2)
IF(ALLOCATED(fb%coils%cur))DEALLOCATE(fb%coils%cur)
fb%coils%nseg = 0
IF(ALLOCATED(fb%pt_b))DEALLOCATE(fb%pt_b)
IF(ALLOCATED(fb%norm_b))DEALLOCATE(fb%norm_b)
IF(ALLOCATED(fb%det_b))DEALLOCATE(fb%det_b)
IF(ALLOCATED(fb%bq_face))DEALLOCATE(fb%bq_face)
IF(ALLOCATED(fb%bq_cell))DEALLOCATE(fb%bq_cell)
IF(ALLOCATED(fb%bq_flog))DEALLOCATE(fb%bq_flog)
IF(ALLOCATED(fb%Bcoil_b))DEALLOCATE(fb%Bcoil_b)
IF(ALLOCATED(fb%Bn_target))DEALLOCATE(fb%Bn_target)
IF(ALLOCATED(fb%loop_pt))DEALLOCATE(fb%loop_pt)
IF(ALLOCATED(fb%loop_dl))DEALLOCATE(fb%loop_dl)
IF(ASSOCIATED(fb%B_harm))THEN
  CALL fb%B_harm%delete(); DEALLOCATE(fb%B_harm)
END IF
IF(ASSOCIATED(fb%bnorm_coil))THEN
  CALL fb%bnorm_coil%delete(); DEALLOCATE(fb%bnorm_coil)
END IF
fb%initialized = .FALSE.
END SUBROUTINE freeb_delete
END MODULE mhd_eq3_freeb
