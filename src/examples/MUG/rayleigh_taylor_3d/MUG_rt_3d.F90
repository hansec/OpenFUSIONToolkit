!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
!!MUG Example: 3D Rayleigh-Taylor instability with and without a magnetic field    {#doc_mug_rt_3d_ex}
!!============================
!!
!![TOC]
!!
!! This example uses the \ref xmhd "3D extended MHD" module (H(Curl) magnetic field, Lagrange fluid fields) to
!! simulate the Rayleigh-Taylor (RT) instability of a plasma supported against gravity, with and without a
!! magnetic field along the interchange direction. It is the 3D counterpart of the 2D example
!! (\ref doc_mug2d_rt_ex), with the same equilibria, seed, parameters and diagnostics. The domain is periodic in
!! both horizontal directions, and the input files provided here run the quasi-2D case: a slab one cell thick in
!! \f$ y \f$, which reproduces the 2D results. The same driver runs fully 3D cases on thicker boxes.
!!
!! Two equilibria are available, as in 2D:
!!  - An exponential profile (`profile='exp'`), whose growth rate is known exactly
!!    ([S. Chandrasekhar, Hydrodynamic and Hydromagnetic Stability (1961)](https://store.doverpublications.com/products/9780486640716),
!!    sections 92 and 97), used for the linear scan in field strength (\ref doc_mug_rt_3d_ex_scan).
!!  - A transition layer (`profile='tanh'`) between two uniform plasmas, used for the linear/nonlinear comparison
!!    and the nonlinear runs (\ref doc_mug_rt_3d_ex_nl).
!!
!! \note This example needs the group finite element pressure (`xmhd_pres_group=T`, \ref doc_mug_xmhd_eqns_pres).
!! With the default pointwise pressure, both stratified equilibria are unstable to a spurious mode that drives the
!! density negative within a few microseconds, even without gravity (see \ref doc_mug_rt_3d_ex_disc).
!!
!!\section doc_mug_rt_3d_ex_setup Problem setup
!!
!! The coordinates are \f$ x \f$ (periodic, along the in-plane field), \f$ y \f$ (periodic; the ignorable direction of the
!! 2D example) and \f$ z \f$ (vertical, between the walls), with gravity along \f$ -\hat{z} \f$
!! (\ref xmhd::g_accel "g_accel" \f$ = g > 0 \f$). The box is \f$ [-L_x/2, L_x/2] \times [-L_y/2, L_y/2] \times [-L_z/2, L_z/2] \f$,
!! built with the cube mesh generator (`cad_type=92`) from hexahedra, periodic in \f$ x \f$ and \f$ y \f$ (`ref_per=T,T,F`).
!! The pressure is \f$ p = 2 n e T \f$ (`te_factor=1`, so \f$ T_e = T_i = T \f$), and follows from total force balance,
!! \f$ \frac{d}{dz} \left( p + B_x^2 / 2 \mu_0 \right) = -m_i n_0 g \f$, with \f$ p_0 = 2 e n_0 T_0 \f$ at \f$ z = 0 \f$. The
!! driver stops if \f$ p \le 0 \f$ anywhere in the domain.
!!
!! The equilibria are those of the 2D example:
!! \f[ n_0(z) = n_0 e^{z/L}, \quad B_x(z) = B_0 e^{z/2L} \quad \text{(exp)}, \qquad
!!     n_0(z) = n_0 \left[ 1 + A \tanh(z/\delta) \right], \quad B_x = B_0 \quad \text{(tanh)} \f]
!! with a uniform field \f$ B_y = b_{y0} \f$ that can be added to either, and the theoretical growth rates (exact
!! for the exponential profile, a sharp-interface upper bound for the layer) are given in \ref doc_mug2d_rt_ex_exp and
!! \ref doc_mug2d_rt_ex_tanh. The seed is the divergence-free velocity
!! \f[ v_z = V_1 f(z) \cos(k x), \qquad v_x = -\frac{V_1}{k} f'(z) \sin(k x), \qquad v_y = 0, \qquad k = 2 \pi / L_x \f]
!! with \f$ f(z) \f$ the \f$ m = 1 \f$ eigenmode (exp) or a Gaussian-weighted \f$ \cos(\pi z / L_z) \f$ on the layer (tanh).
!!
!!\subsection doc_mug_rt_3d_ex_map Mapping from the 2D example
!!
!! The case parameters (`profile`, `n_0`, `T_0`, `L_n`, `atwood`, `delta`, `sigma`, `g`, `B_0`, `by0`, `V1`) keep their 2D
!! names and meanings in the `rt_3d_options` group. The transport, boundary conditions, time step and solver settings
!! are read from the `xmhd_options` group of \ref xmhd::xmhd_run "xmhd_run":
!!
!! | 2D (`rt_2d_options`) | 3D (`xmhd_options`) | Notes |
!! |------|------|------|
!! | `nu` | `nu_visc`, `visc_type='kin'` | 2D: dynamic viscosity \f$ m_i n \nu \f$; 3D: \f$ m_i n_0 \nu \f$ (\f$ n_0 \f$ = `den_scale`) |
!! | `eta` | `eta` | Same (diffusivity units) |
!! | `D_diff` | `d_dens` | Same |
!! | `chi` | `kappa_par=kappa_perp` | 2D: conductive flux \f$ n k \chi \nabla T \f$; 3D: \f$ n_0 k \kappa \nabla T \f$ |
!! | `gamma` | (fixed at 5/3) | |
!! | no heating | `xmhd_ohmic=F`, `xmhd_visc_heat=F` | |
!! | no upwinding | `xmhd_upwind=F` | |
!! | `timestep_cn=T` | `xmhd_diss_centered=T` | Crank-Nicolson for all terms (linear runs: BDF2 in both) |
!! | `use_mfnk`, `pre_freq`, `ittarget` | `xmhd_mfnk`, `xmhd_prefreq`, `ittarget` | |
!! | group FE pressure (always) | `xmhd_pres_group=T` | Required, see \ref doc_mug_xmhd_eqns_pres |
!! | free-slip walls, natural \f$ n \f$, \f$ T \f$ | `vbc='norm'`, `nbc='n'`, `tbc='n'` | |
!! | conducting walls (\f$ \psi \f$, \f$ B_y \f$ fixed) | `bbc='bc'` | |
!! | single temperature, \f$ p = 2 n e T \f$ | `mu_ion=1`, `te_factor=1`, `xmhd_hall=F` | |
!!
!! The viscosity and conduction weightings differ only by \f$ n/n_0 \f$, which is within a factor of 3 of 1 for both
!! profiles, and they are small corrections for the parameters used here. The 3D model has no separate
!! `den_scale` input: it is set to `n_0` by default (`n_scale` overrides it).
!!
!!\subsection doc_mug_rt_3d_ex_linear Linear runs
!!
!! The linearized model (\ref xmhd::xmhd_lin_run "xmhd_lin_run", `linear=T`) divides the linearized force by
!! \f$ m_i n_0 \f$. The response to a density perturbation through the \f$ 1/n \f$ factors of the pressure and Lorentz
!! forces, \f$ -\delta n (\nabla p_0 - J_0 \times B_0 / \mu_0) / (m_i n_0^2) \f$, is replaced by its value for an equilibrium in
!! force balance, the buoyancy force \f$ -g \, \delta n / n_0 \, \hat{z} \f$, so linear runs are valid for both profiles,
!! with or without a field. The 2D linearized model uses the exact Jacobian instead; the two agree for an exact
!! equilibrium.
!!
!!\section doc_mug_rt_3d_ex_code Code walk through
!!
!!\subsection doc_mug_rt_3d_ex_code_helper Helper module
!!
!! The helper module holds the case parameters, the functions that evaluate the equilibrium profiles
!! and the seed, an interpolation object used to project them, and the probe that writes the mode
!! history during post-processing. The vertical coordinate \f$ z \f$ is `pt(3)`.
! START SOURCE
MODULE rt_3d_helpers
USE oft_base
USE oft_io, ONLY: oft_bin_file
USE oft_quadrature, ONLY: oft_quad_type
USE oft_mesh_type, ONLY: cell_is_curved
USE fem_utils, ONLY: fem_interp
USE mhd_utils, ONLY: mu0, elec_charge, proton_mass
USE oft_lag_operators, ONLY: oft_lag_rinterp, oft_lag_vrinterp
USE xmhd, ONLY: oft_xmhd_probe, xmhd_sub_fields, xmhd_ML_lagrange
IMPLICIT NONE
CHARACTER(LEN=4) :: profile = 'tanh' ! Equilibrium profile: 'exp' (linear benchmark) or 'tanh' (transition layer)
REAL(r8) :: n_0 = 1.d19 ! Density at z=0 [m^-3]
REAL(r8) :: T_0 = 1.d2 ! Temperature at z=0 [eV]
REAL(r8) :: L_n = 0.5d0 ! Density scale length [m] (> 0 is unstable, 'exp' only)
REAL(r8) :: atwood = 0.5d0 ! Atwood number (n_top-n_bot)/(n_top+n_bot) ('tanh' only, > 0 is unstable)
REAL(r8) :: delta = 0.1d0 ! Half-width of the transition layer [m] ('tanh' only)
REAL(r8) :: sigma = 0.2d0 ! Width of the seed about z=0 [m] ('tanh' only)
REAL(r8) :: g = 1.d8 ! Gravitational acceleration along -z [m/s^2]
REAL(r8) :: B_0 = 0.d0 ! Field along x at z=0 [T]
REAL(r8) :: by0 = 0.d0 ! Uniform field along y [T]
REAL(r8) :: V1 = 1.d0 ! Seed amplitude [m/s]
REAL(r8) :: L_x = 1.d0 ! Periodic length in x [m] (set from the mesh)
REAL(r8) :: L_y = 1.d0 ! Periodic length in y [m] (set from the mesh)
REAL(r8) :: L_z = 1.d0 ! Distance between the walls [m] (set from the mesh)
! Interpolation object for the equilibrium and the seed
TYPE, EXTENDS(fem_interp) :: rt_interp
  CHARACTER(LEN=1) :: field = 'n' ! Field to evaluate: 'n', 'T', 'B' or 'V' (seed)
  INTEGER(i4) :: icomp = 0 ! Component of 'V' to return as a scalar (0: full vector)
CONTAINS
  PROCEDURE :: interp => rt_interp_apply
END TYPE rt_interp
! Probe that writes the mode history (`rt_modes.hist`) during post-processing
TYPE, EXTENDS(oft_xmhd_probe) :: rt_probe
  INTEGER(i4) :: nx = 1 ! Mode number along x
  INTEGER(i4) :: ny = 0 ! Mode number along y
  INTEGER(i4) :: quad_order = 5 ! Quadrature order for the mode integrals
  LOGICAL :: initialized = .FALSE. ! Has the history file been created?
  TYPE(oft_bin_file) :: hist ! History file
CONTAINS
  PROCEDURE :: apply => rt_probe_apply
END TYPE rt_probe
CONTAINS
! Equilibrium density n0(z)/n_0
FUNCTION n_prof(z) RESULT(f)
REAL(r8), INTENT(in) :: z
REAL(r8) :: f
IF(profile=='tanh')THEN
  f = 1.d0 + atwood*TANH(z/delta)
ELSE
  f = EXP(z/L_n)
END IF
END FUNCTION n_prof
! Equilibrium field B_x(z): B_0*exp(z/(2 L)) ('exp', constant Alfven speed) or B_0 ('tanh')
FUNCTION bx_prof(z) RESULT(f)
REAL(r8), INTENT(in) :: z
REAL(r8) :: f
IF(profile=='tanh')THEN
  f = B_0
ELSE
  f = B_0*EXP(z/(2.d0*L_n))
END IF
END FUNCTION bx_prof
! Equilibrium pressure [Pa] from total force balance, d(p + Bx^2/(2 mu0))/dz = -m_i n0 g
FUNCTION p_eq(z) RESULT(p)
REAL(r8), INTENT(in) :: z
REAL(r8) :: p,x
IF(profile=='tanh')THEN
  ! int_0^z n0 dz' = n_0 (z + A delta ln cosh(z/delta)); the uniform field exerts no force
  x = ABS(z/delta)
  p = 2.d0*elec_charge*n_0*T_0 - proton_mass*n_0*g*(z + atwood*delta*(x + LOG(1.d0+EXP(-2.d0*x)) - LOG(2.d0)))
ELSE
  p = 2.d0*elec_charge*n_0*T_0 - (proton_mass*n_0*g*L_n + B_0**2/(2.d0*mu0))*(EXP(z/L_n)-1.d0)
END IF
END FUNCTION p_eq
! Vertical structure f(z) of the seed and its derivative: the m=1 eigenmode e^{-z/2L} cos(pi z/L_z) ('exp'),
! or cos(pi z/L_z) e^{-(z/sigma)^2}, localized on the layer ('tanh')
SUBROUTINE seed_f(z, f, fp)
REAL(r8), INTENT(in) :: z
REAL(r8), INTENT(out) :: f, fp
REAL(r8) :: e
IF(profile=='tanh')THEN
  e = EXP(-(z/sigma)**2)
  f = COS(pi*z/L_z)*e
  fp = -(pi/L_z)*SIN(pi*z/L_z)*e - 2.d0*z/sigma**2*f
ELSE
  e = EXP(-z/(2.d0*L_n))
  f = e*COS(pi*z/L_z)
  fp = -e*(COS(pi*z/L_z)/(2.d0*L_n) + (pi/L_z)*SIN(pi*z/L_z))
END IF
END SUBROUTINE seed_f
! Evaluate the equilibrium (n [m^-3], T [eV], B [T]) or the seed velocity [m/s] at a point
SUBROUTINE rt_interp_apply(self,cell,f,gop,val)
CLASS(rt_interp), INTENT(inout) :: self ! Interpolation object
INTEGER(i4), INTENT(in) :: cell ! Cell for interpolation
REAL(r8), INTENT(in) :: f(:) ! Position in cell in logical coordinates
REAL(r8), INTENT(in) :: gop(3,4) ! Logical gradient vectors at f
REAL(r8), INTENT(out) :: val(:) ! Field value at the point
REAL(r8) :: pt(3),fz,fpz,k,vel(3)
pt = self%mesh%log2phys(cell,f)
SELECT CASE(self%field)
  CASE('n')
    val(1) = n_0*n_prof(pt(3))
  CASE('T')
    ! p = 2 n e T (equal ion and electron temperatures)
    val(1) = p_eq(pt(3))/(2.d0*elec_charge*n_0*n_prof(pt(3)))
  CASE('B')
    val(1:3) = [bx_prof(pt(3)), by0, 0.d0]
  CASE('V')
    ! vz = V1 f(z) cos(kx), vx = -(V1/k) f'(z) sin(kx): divergence free
    k = 2.d0*pi/L_x
    CALL seed_f(pt(3),fz,fpz)
    vel = [-(V1/k)*fpz*SIN(k*pt(1)), 0.d0, V1*fz*COS(k*pt(1))]
    IF(self%icomp>0)THEN
      val(1) = vel(self%icomp)
    ELSE
      val(1:3) = vel
    END IF
  CASE DEFAULT
    CALL oft_abort('Unknown field','rt_interp_apply',__FILE__)
END SELECT
END SUBROUTINE rt_interp_apply
! Sample the mode diagnostics and append them to `rt_modes.hist`:
! kinetic energy, the amplitude of the cos(kx x) cos(ky y) component of vz, max |vy| and the extrema of n
SUBROUTINE rt_probe_apply(self,sub_fields,t)
CLASS(rt_probe), INTENT(inout) :: self ! Probe object
TYPE(xmhd_sub_fields), INTENT(inout) :: sub_fields ! Fields at this time
REAL(r8), INTENT(in) :: t ! Time [s]
INTEGER(i4) :: i,m
LOGICAL :: curved
REAL(r8) :: goptmp(3,4),vol,pt(3),vloc(3),nloc(1),cxy,kx,ky,sums(3),vy_max,n_min,n_max
REAL(r8), POINTER, DIMENSION(:) :: vals
TYPE(oft_quad_type) :: quad
TYPE(oft_lag_vrinterp) :: vfield
TYPE(oft_lag_rinterp) :: nfield
IF(.NOT.self%initialized)THEN
  IF(oft_env%head_proc)THEN
    self%hist%filedesc = 'MUG 3D Rayleigh-Taylor example mode history'
    CALL self%hist%setup('rt_modes.hist')
    CALL self%hist%add_field('time', 'r8', desc="Simulation time [s]")
    CALL self%hist%add_field('ke', 'r8', desc="Kinetic energy [J]")
    CALL self%hist%add_field('vz_mode', 'r8', desc="Amplitude of the cos(kx x)cos(ky y) component of vz [m/s]")
    CALL self%hist%add_field('vy_max', 'r8', desc="Maximum |vy| [m/s]")
    CALL self%hist%add_field('n_min', 'r8', desc="Minimum nodal density [m^-3]")
    CALL self%hist%add_field('n_max', 'r8', desc="Maximum nodal density [m^-3]")
    CALL self%hist%write_header
  END IF
  self%initialized=.TRUE.
END IF
kx = 2.d0*pi*REAL(self%nx,8)/L_x
ky = 2.d0*pi*REAL(self%ny,8)/L_y
vfield%u=>sub_fields%V
CALL vfield%setup(xmhd_ML_lagrange%current_level)
nfield%u=>sub_fields%Ne
CALL nfield%setup(xmhd_ML_lagrange%current_level)
!---Mode projection and kinetic energy by quadrature
CALL vfield%mesh%quad_rule(self%quad_order,quad)
sums=0.d0
!$omp parallel do private(m,curved,goptmp,vol,pt,vloc,nloc,cxy) reduction(+:sums)
DO i=1,vfield%mesh%nc
  curved=cell_is_curved(vfield%mesh,i)
  DO m=1,quad%np
    IF(curved.OR.(m==1))CALL vfield%mesh%jacobian(i,quad%pts(:,m),goptmp,vol)
    pt=vfield%mesh%log2phys(i,quad%pts(:,m))
    CALL vfield%interp(i,quad%pts(:,m),goptmp,vloc)
    CALL nfield%interp(i,quad%pts(:,m),goptmp,nloc)
    cxy=COS(kx*pt(1))*COS(ky*pt(2))
    sums(1)=sums(1)+0.5d0*proton_mass*nloc(1)*SUM(vloc**2)*vol*quad%wts(m)
    sums(2)=sums(2)+vloc(3)*cxy*vol*quad%wts(m)
    sums(3)=sums(3)+cxy**2*vol*quad%wts(m)
  END DO
END DO
sums=oft_mpi_sum(sums,3)
CALL quad%delete
CALL vfield%delete
CALL nfield%delete
!---Nodal extrema
NULLIFY(vals)
CALL sub_fields%V%get_local(vals,2)
vy_max=oft_mpi_max(MAXVAL(ABS(vals)))
DEALLOCATE(vals)
CALL sub_fields%Ne%get_local(vals)
n_min=-oft_mpi_max(-MINVAL(vals))
n_max=oft_mpi_max(MAXVAL(vals))
DEALLOCATE(vals)
IF(oft_env%head_proc)THEN
  CALL self%hist%open
  CALL self%hist%write(data_r8=[t,sums(1),sums(2)/sums(3),vy_max,n_min,n_max])
  CALL self%hist%close
END IF
END SUBROUTINE rt_probe_apply
END MODULE rt_3d_helpers
!!\subsection doc_mug_rt_3d_ex_code_driver Driver program
!!
!! The driver reads the case parameters, builds the FE spaces, projects the equilibrium and the seed,
!! and runs a linear or nonlinear simulation (or, with `plot_run=T`, converts the restart files to
!! XDMF/HDF5 plot files and writes the mode history).
PROGRAM MUG_rt_3d
USE oft_base
!---Grid
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
!---Linear algebra
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
!---Lagrange FE space
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_getmop, oft_lag_project
!---H1 FE space (Grad(H^1) subspace)
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
!---Full H(Curl) FE space
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, hcurl_grad_getmop, &
  oft_hcurl_grad_project, oft_hcurl_grad_gzerop
!---Physics
USE xmhd, ONLY: xmhd_run, xmhd_lin_run, xmhd_plot, xmhd_minlev, xmhd_sub_fields, g_accel, &
  den_scale, den_floor, temp_floor, xmhd_ML_hcurl, xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
  xmhd_ML_lagrange, xmhd_ML_vlagrange
USE rt_3d_helpers
IMPLICIT NONE
!!\subsubsection doc_mug_rt_3d_ex_code_vars Local variables and input options
!!
!! The physical parameters have the same names and meanings as in the 2D example (\ref doc_mug2d_rt_ex) and are
!! read from the `rt_3d_options` group. The transport coefficients, boundary conditions, time step and solver
!! settings are read by \ref xmhd::xmhd_run "xmhd_run" from the `xmhd_options` group. The domain size is
!! taken from the mesh.
INTEGER(i4) :: io_unit,ierr,i
REAL(r8) :: nbad
REAL(r8), POINTER :: vals(:)
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_matrix), POINTER :: mop => NULL()
CLASS(oft_vector), POINTER :: u,v
TYPE(multigrid_mesh) :: mg_mesh
TYPE(xmhd_sub_fields) :: ic_fields,pert_fields
TYPE(oft_hcurl_grad_gzerop), TARGET :: hcurl_grad_gzerop
TYPE(rt_interp), TARGET :: init_field
TYPE(rt_probe) :: probe
REAL(r8) :: zmin,zmax,k,K2,v_A,v_A_crit,B_crit,gamma_rt,c_s2,p_min
INTEGER(i4) :: order = 2 ! FE order
INTEGER(i4) :: minlev = -1 ! Lowest FE level for multigrid (-1: finest level only)
LOGICAL :: linear = .FALSE. ! Run the linearized model?
LOGICAL :: plot_run = .FALSE. ! Generate plot files from existing restart files instead of running
LOGICAL :: pm = .FALSE. ! Print solver progress?
REAL(r8) :: n_scale = -1.d0 ! Density normalization used by the solver [m^-3] (<0: n_0)
NAMELIST/rt_3d_options/order,minlev,linear,plot_run,pm,profile,n_0,T_0,L_n,atwood,delta,sigma,g, &
  B_0,by0,V1,n_scale
!!\subsubsection doc_mug_rt_3d_ex_code_setup Mesh and FE setup
!!
!! The mesh must be periodic in \f$ x \f$ and \f$ y \f$ and centered on \f$ z = 0 \f$. The FE spaces are
!! built as in \ref doc_mug_recon_ex.
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,rt_3d_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)CALL oft_abort('Error reading "rt_3d_options"','MUG_rt_3d',__FILE__)
!---Ground the H(Curl) gauge on the top wall, away from the periodic boundaries
CALL multigrid_construct(mg_mesh,[0.d0,0.d0,1.d0])
L_x=oft_mpi_max(MAXVAL(mg_mesh%mesh%r(1,:)))+oft_mpi_max(-MINVAL(mg_mesh%mesh%r(1,:)))
L_y=oft_mpi_max(MAXVAL(mg_mesh%mesh%r(2,:)))+oft_mpi_max(-MINVAL(mg_mesh%mesh%r(2,:)))
zmin=-oft_mpi_max(-MINVAL(mg_mesh%mesh%r(3,:)))
zmax=oft_mpi_max(MAXVAL(mg_mesh%mesh%r(3,:)))
L_z=zmax-zmin
IF(ABS(zmax+zmin)>1.d-6*L_z)CALL oft_abort('Mesh must be centered in z','MUG_rt_3d',__FILE__)
IF(minlev<0)minlev=mg_mesh%mgmax+order-1
!---Lagrange
ALLOCATE(xmhd_ML_lagrange,xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh,order,xmhd_ML_lagrange,ML_vlag_obj=xmhd_ML_vlagrange,minlev=minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
!---Grad(H^1) subspace
ALLOCATE(xmhd_ML_H1)
CALL oft_h1_setup(mg_mesh,order+1,xmhd_ML_H1,minlev=minlev)
CALL h1_setup_interp(xmhd_ML_H1)
!---H(Curl) subspace
ALLOCATE(xmhd_ML_hcurl)
CALL oft_hcurl_setup(mg_mesh,order,xmhd_ML_hcurl,minlev=minlev)
CALL hcurl_setup_interp(xmhd_ML_hcurl)
!---Full H(Curl) space
ALLOCATE(xmhd_ML_hcurl_grad,xmhd_ML_H1grad)
CALL oft_hcurl_grad_setup(xmhd_ML_hcurl,xmhd_ML_H1,xmhd_ML_hcurl_grad,xmhd_ML_H1grad,minlev=minlev)
CALL hcurl_grad_setup_interp(xmhd_ML_hcurl_grad,xmhd_ML_H1)
hcurl_grad_gzerop%ML_hcurl_grad_rep=>xmhd_ML_hcurl_grad
!!\subsubsection doc_mug_rt_3d_ex_code_theory Theoretical growth rate
!!
!! As in 2D, the driver prints the incompressible growth rate (exact for the exponential profile, the
!! sharp-interface estimate for the transition layer) and the related parameters, and stops if the pressure
!! is not positive or if a nonlinear run is requested with the exponential profile.
IF(profile/='exp'.AND.profile/='tanh')CALL oft_abort('Unknown profile','MUG_rt_3d',__FILE__)
IF(profile=='exp'.AND.(.NOT.linear).AND.(.NOT.plot_run))CALL oft_abort( &
  'Nonlinear runs require profile="tanh" (see the example docs)','MUG_rt_3d',__FILE__)
k=2.d0*pi/L_x
v_A=B_0/SQRT(mu0*proton_mass*n_0)
IF(profile=='tanh')THEN
  ! Sharp-interface estimate between walls: gamma^2 = A g k tanh(k L_z/2) - k^2 v_A^2
  gamma_rt=atwood*g*k*TANH(k*L_z/2.d0)
  v_A_crit=SQRT(ABS(gamma_rt))/k
  gamma_rt=gamma_rt-(k*v_A)**2
ELSE
  K2=k**2+(pi/L_z)**2+1.d0/(4.d0*L_n**2)
  v_A_crit=SQRT(ABS(g/L_n)/K2)
  gamma_rt=k**2*((g/L_n)/K2-v_A**2)
END IF
B_crit=v_A_crit*SQRT(mu0*proton_mass*n_0)
gamma_rt=SIGN(SQRT(ABS(gamma_rt)),gamma_rt)
c_s2=(5.d0/3.d0)*2.d0*elec_charge*T_0/proton_mass
p_min=MIN(p_eq(zmin),p_eq(zmax))
IF(oft_env%head_proc)THEN
  WRITE(*,*)
  WRITE(*,'(2A)')'Rayleigh-Taylor case, profile = ',TRIM(profile)
  WRITE(*,'(A,3ES12.4)')'  Lx, Ly, Lz [m]      = ',L_x,L_y,L_z
  WRITE(*,'(A,ES12.4)') '  B_0 [T]             = ',B_0
  WRITE(*,'(A,ES12.4)') '  B_c [T]             = ',B_crit
  WRITE(*,'(A,ES12.4)') '  B_0/B_c             = ',B_0/B_crit
  WRITE(*,'(A,ES12.4)') '  by0 [T]             = ',by0
  WRITE(*,'(A,ES12.4)') '  v_A [m/s]           = ',v_A
  WRITE(*,'(A,ES12.4)') '  v_A^2/c_s^2         = ',v_A**2/c_s2
  WRITE(*,'(A,2ES12.4)')'  n at walls [m^-3]   = ',n_0*n_prof(zmin),n_0*n_prof(zmax)
  WRITE(*,'(A,2ES12.4)')'  T at walls [eV]     = ',p_eq(zmin)/(2.d0*elec_charge*n_0*n_prof(zmin)), &
    p_eq(zmax)/(2.d0*elec_charge*n_0*n_prof(zmax))
  IF(profile=='tanh')THEN
    WRITE(*,'(A,ES12.4)') '  g delta/c_s^2       = ',g*delta/c_s2
    IF(gamma_rt>=0.d0)THEN
      WRITE(*,'(A,ES12.4)')'  gamma (sharp interface) [1/s] = ',gamma_rt
    ELSE
      WRITE(*,'(A,ES12.4)')'  Stable (sharp interface), omega [1/s] = ',-gamma_rt
    END IF
  ELSE
    WRITE(*,'(A,ES12.4)') '  g L/c_s^2           = ',g*L_n/c_s2
    IF(gamma_rt>=0.d0)THEN
      WRITE(*,'(A,ES12.4)')'  gamma (theory) [1/s] = ',gamma_rt
    ELSE
      WRITE(*,'(A,ES12.4)')'  Stable, omega (theory) [1/s] = ',-gamma_rt
    END IF
  END IF
  WRITE(*,*)
END IF
IF(p_min<=0.d0)CALL oft_abort('Equilibrium pressure is not positive (increase T_0)','MUG_rt_3d',__FILE__)
!!\subsubsection doc_mug_rt_3d_ex_code_plot Plotting
!!
!! With `plot_run=T` the restart files of a previous run are converted to plot files by
!! \ref xmhd::xmhd_plot "xmhd_plot", which also calls the probe at each sample time to write `rt_modes.hist`.
IF(plot_run)THEN
  CALL xmhd_plot(probe)
  CALL oft_finalize
END IF
!!\subsubsection doc_mug_rt_3d_ex_code_ic Initial conditions
!!
!! Each field is projected with a mass-matrix solve, converged to a relative residual of \f$ 10^{-14} \f$. The
!! magnetic field, \f$ (B_x(z), b_{y0}, 0) \f$, is projected onto the full H(Curl) space. The seed has
!! \f$ v_y = 0 \f$, and \f$ v_z \f$ is set to exactly zero on the boundary nodes, which (with periodic \f$ x \f$
!! and \f$ y \f$) are the wall nodes only; the driver checks this by counting them.
init_field%mesh=>mg_mesh%mesh
!---Scalar Lagrange fields
NULLIFY(mop,vals)
CALL oft_lag_getmop(xmhd_ML_lagrange%current_level,mop,"none")
CALL make_cg(minv,mop)
CALL xmhd_ML_lagrange%vec_create(u)
CALL xmhd_ML_lagrange%vec_create(v)
CALL xmhd_ML_lagrange%vec_create(ic_fields%Ne)
init_field%field='n'
CALL project_lag(ic_fields%Ne)
CALL xmhd_ML_lagrange%vec_create(ic_fields%Ti)
init_field%field='T'
CALL project_lag(ic_fields%Ti)
!---Seed velocity, one component at a time (vy = 0)
CALL xmhd_ML_vlagrange%vec_create(ic_fields%V)
CALL ic_fields%V%set(0.d0)
init_field%field='V'
DO i=1,3,2
  CALL project_lag(u,i)
  CALL u%get_local(vals)
  CALL ic_fields%V%restore_local(vals,i)
END DO
!---Zero vz on the walls
CALL ic_fields%V%get_local(vals,3)
DO i=1,xmhd_ML_lagrange%current_level%ne
  IF(xmhd_ML_lagrange%current_level%global%gbe(i))vals(i)=0.d0
END DO
CALL ic_fields%V%restore_local(vals,3)
DEALLOCATE(vals)
!---Check that the global boundary is the walls only (periodic faces are not boundary faces)
nbad=0.d0
DO i=1,mg_mesh%mesh%np
  IF(mg_mesh%mesh%global%gbp(i).AND.(ABS(ABS(mg_mesh%mesh%r(3,i))-L_z/2.d0)>1.d-8*L_z))nbad=nbad+1.d0
END DO
nbad=oft_mpi_sum(nbad)
IF(nbad>0.d0)CALL oft_abort('Boundary points found away from the walls (mesh must be periodic in x and y)', &
  'MUG_rt_3d',__FILE__)
CALL cleanup_solver
!---Magnetic field
CALL hcurl_grad_getmop(xmhd_ML_hcurl_grad%current_level,mop,"none")
CALL make_cg(minv,mop)
CALL xmhd_ML_hcurl_grad%vec_create(u)
CALL xmhd_ML_hcurl_grad%vec_create(v)
CALL xmhd_ML_hcurl_grad%vec_create(ic_fields%B)
init_field%field='B'
CALL oft_hcurl_grad_project(xmhd_ML_hcurl_grad%current_level,init_field,v)
CALL hcurl_grad_gzerop%apply(v)
CALL ic_fields%B%set(0.d0)
CALL minv%apply(ic_fields%B,v)
CALL cleanup_solver
!!\subsubsection doc_mug_rt_3d_ex_code_run Run simulation
!!
!! Gravity (\ref xmhd::g_accel "g_accel"), the density normalization and the floors (1% of the smallest
!! equilibrium density and temperature, so they are inactive unless the solution goes far from the equilibrium)
!! are set in the module, and the simulation is run. In linear runs the equilibrium is passed in `ic_fields` and
!! the seed in `pert_fields`.
g_accel=g
den_scale=n_scale
IF(den_scale<0.d0)den_scale=n_0
den_floor=1.d-2*n_0*MIN(n_prof(zmin),n_prof(zmax))
temp_floor=1.d-2*MIN(p_eq(zmin)/(2.d0*elec_charge*n_0*n_prof(zmin)),p_eq(zmax)/(2.d0*elec_charge*n_0*n_prof(zmax)))
xmhd_minlev=minlev
oft_env%pm=pm
IF(linear)THEN
  pert_fields%V=>ic_fields%V
  NULLIFY(ic_fields%V)
  CALL xmhd_ML_vlagrange%vec_create(ic_fields%V)
  CALL ic_fields%V%set(0.d0)
  CALL xmhd_ML_hcurl_grad%vec_create(pert_fields%B)
  CALL pert_fields%B%set(0.d0)
  CALL xmhd_ML_lagrange%vec_create(pert_fields%Ne)
  CALL pert_fields%Ne%set(0.d0)
  CALL xmhd_ML_lagrange%vec_create(pert_fields%Ti)
  CALL pert_fields%Ti%set(0.d0)
  CALL xmhd_lin_run(ic_fields,pert_fields)
ELSE
  CALL xmhd_run(ic_fields)
END IF
CALL oft_finalize
CONTAINS
! Create a CG solver converged to a relative residual of 1E-14 for mass matrix `mat`
SUBROUTINE make_cg(solver,mat)
CLASS(oft_solver), POINTER, INTENT(inout) :: solver ! Solver
CLASS(oft_matrix), POINTER, INTENT(in) :: mat ! Mass matrix
CALL create_cg_solver(solver)
solver%A=>mat
solver%its=-3
solver%atol=0.d0
solver%rtol=1.d-14
CALL create_diag_pre(solver%pre)
END SUBROUTINE make_cg
! Project init_field onto the scalar Lagrange basis and store it in `uout` (component `icomp` of a vector seed)
SUBROUTINE project_lag(uout,icomp)
CLASS(oft_vector), INTENT(inout) :: uout ! Result
INTEGER(i4), OPTIONAL, INTENT(in) :: icomp ! Component of the vector field to project
init_field%icomp=0
IF(PRESENT(icomp))init_field%icomp=icomp
CALL oft_lag_project(xmhd_ML_lagrange%current_level,init_field,v)
init_field%icomp=0
CALL uout%set(0.d0)
CALL minv%apply(uout,v)
END SUBROUTINE project_lag
! Delete the projection solver, mass matrix and work vectors
SUBROUTINE cleanup_solver
CALL u%delete
CALL v%delete
CALL mop%delete
DEALLOCATE(u,v,mop)
NULLIFY(mop)
CALL minv%pre%delete
DEALLOCATE(minv%pre)
CALL minv%delete
DEALLOCATE(minv)
END SUBROUTINE cleanup_solver
END PROGRAM MUG_rt_3d
!!\section doc_mug_rt_3d_ex_input Input files
!!
!! The default input file runs the nonlinear transition-layer case without a field on a \f$ 32 \times 1 \times 64 \f$ hexahedral
!! mesh at second order (the slab is one cell, \f$ L_y = L_x / 32 \f$, thick), with an adaptive time step, up to the time the
!! bubble has rolled up into a mushroom shape. `run_nonlinear.py` uses the same file for the linear/nonlinear comparison,
!! and `run_scan.py` sets up the exponential profile for the linear scan (\ref doc_mug_rt_3d_ex_scan).
!!
! OFT_DOC_INCLUDE: oft.in
!!
!! The preconditioner is set in `oft_in.xml`, as in 2D: one GMRES iteration preconditioned by an LU factorization of the
!! local Jacobian (block Jacobi, one block per process).
!!
! OFT_DOC_INCLUDE: oft_in.xml
!!
!! To plot a run, set `plot_run=T` in `oft.in` (with `rst_end` equal to `nsteps`) and run the executable again in the same
!! directory. This writes XDMF/HDF5 files (`oft_xdmf.*.h5`) for VisIt or ParaView, which `plot_rt_3d.py` also reads to
!! draw the density on a \f$ y = \f$ const plane, eg.
!! \verbatim
!! python plot_rt_3d.py --runs . --times 6.E-4 7.E-4 7.4E-4 7.6E-4
!! \endverbatim
!!
!!\section doc_mug_rt_3d_ex_results Results
!!
!!\subsection doc_mug_rt_3d_ex_scan Linear growth rate scan (exponential profile)
!!
!! `run_scan.py` runs the linearized model with the settings of the 2D scan (\ref doc_mug2d_rt_ex_scan): an
!! \f$ 8 \times 1 \times 8 \f$ mesh at third order, \f$ \Delta t = 2 \times 10^{-6} \f$ s, \f$ \nu = 1 \f$ m\f$^2\f$/s,
!! \f$ \eta = 0.1 \f$ m\f$^2\f$/s, \f$ D = \chi = 0 \f$, \f$ V_1 = 1 \f$ m/s, to \f$ \gamma t = 6 \f$, with the same two fits:
!!
!! | \f$ B_0 / B_c \f$ | \f$ b_{y0} \f$ [T] | \f$ \gamma \f$ theory [s\f$^{-1}\f$] | 3D, \f$ \cosh^2 \f$ fit | 2D, \f$ \cosh^2 \f$ fit | 3D, \f$ \gamma t > 3 \f$ | 2D, \f$ \gamma t > 3 \f$ |
!! |------|------|------------|------------|------------|------------|------------|
!! | 0    | 0    | 1.2523e4   | 1.2495e4   | 1.2508e4   | 1.2503e4   | 1.2502e4   |
!! | 0.25 | 0    | 1.2125e4   | 1.2098e4   | 1.2111e4   | 1.2106e4   | 1.2105e4   |
!! | 0.5  | 0    | 1.0845e4   | 1.0822e4   | 1.0832e4   | 1.0828e4   | 1.0827e4   |
!! | 0.75 | 0    | 8.2831e3   | 8.2699e3   | 8.2751e3   | 8.2732e3   | 8.2722e3   |
!! | 0.9  | 0    | 5.4586e3   | 5.4633e3   | 5.4649e3   | 5.4655e3   | 5.4645e3   |
!! | 1.1  | 0    | stable     | stable     | stable     |            |            |
!! | 0    | 1e-2 | 1.2523e4   | 1.2494e4   | 1.2507e4   | 1.2502e4   | 1.2501e4   |
!!
!! The late-time growth rates agree with the 2D example to 0.02%, and the out-of-plane field again leaves \f$ \gamma \f$
!! unchanged. The \f$ \cosh^2 \f$ fits, which also depend on the early kinetic energy history, are 0.1% lower than in 2D.
!!
!!\subsection doc_mug_rt_3d_ex_nl Transition layer: linear and nonlinear growth
!!
!! `run_nonlinear.py` runs the transition-layer case from the default input file, linearized and nonlinear, for
!! \f$ B_0 = 0 \f$ and \f$ 2 \times 10^{-4} \f$ T, with the settings of the 2D comparison (\ref doc_mug2d_rt_ex_nl): \f$ V_1 = 1 \f$ m/s,
!! \f$ \nu = 10 \f$ m\f$^2\f$/s, \f$ \eta = 1 \f$ m\f$^2\f$/s, \f$ D = \chi = 0 \f$, \f$ \Delta t = 2 \times 10^{-6} \f$ s, 300 steps.
!! The amplitude of the \f$ \cos(kx) \f$ component of \f$ v_z \f$, written by the driver's probe to `rt_modes.hist`, is fit over
!! the same time windows as in 2D:
!!
!! | Mesh | \f$ B_0 \f$ [T] | Window [\f$ \mu \f$s] | \f$ \gamma \f$ linear [s\f$^{-1}\f$] | \f$ \gamma \f$ nonlinear [s\f$^{-1}\f$] | Ratio |
!! |------|--------|---------|----------|----------|--------|
!! | \f$ 24 \times 1 \times 48 \f$ | 0    | 240-400 | 1.4010e4 | 1.3957e4 | 0.9962 |
!! | \f$ 24 \times 1 \times 48 \f$ | 2e-4 | 310-520 | 1.0636e4 | 1.0609e4 | 0.9975 |
!! | \f$ 32 \times 1 \times 64 \f$ | 0    | 240-400 | 1.4010e4 | 1.3959e4 | 0.9963 |
!! | \f$ 32 \times 1 \times 64 \f$ | 2e-4 | 310-520 | 1.0636e4 | 1.0609e4 | 0.9975 |
!! | 2D, \f$ 48 \times 96 \f$ | 0    | 240-400 | 1.4010e4 | 1.4004e4 | 0.9996 |
!! | 2D, \f$ 48 \times 96 \f$ | 2e-4 | 310-520 | 1.0633e4 | 1.0632e4 | 0.9999 |
!!
!! The linearized rates match 2D to 0.03%. The nonlinear rates are about 0.4% below the linear ones on both meshes, so
!! the gap is not a resolution effect. Most of it comes from how the kinematic viscosity is weighted. The 3D module
!! applies \f$ m n_0 \nu \nabla^2 \mathbf{v} \f$ with a constant reference density \f$ n_0 \f$. The force per unit mass is then
!! \f$ \nu (n_0/n) \nabla^2 \mathbf{v} \f$ in a nonlinear run, while the linearized model and the 2D module both give exactly
!! \f$ \nu \nabla^2 \mathbf{v} \f$. Here \f$ n_0 \f$ is the mid-layer density, so for an Atwood number of 0.5 the factor
!! \f$ n_0/n \f$ runs from 2/3 in the heavy fluid to 2 in the light fluid. On a \f$ 16 \times 1 \times 32 \f$ mesh with \f$ B_0 = 0 \f$, doubling \f$ \nu \f$ from 10 to 20 m\f$^2\f$/s
!! changes the nonlinear/linear ratio from 0.9959 to 0.9930 (fit window 250-410 \f$ \mu \f$s at \f$ \nu = 20 \f$). About
!! 70% of the gap at \f$ \nu = 10 \f$ therefore scales with \f$ \nu \f$, and the remaining 0.1% is comparable to genuine
!! nonlinear effects.
!!
!! The slab stays invariant in \f$ y \f$: the largest \f$ |v_y| \f$ in any of these runs is \f$ 3 \times 10^{-8} \f$ m/s, ten orders of
!! magnitude below the mode amplitude.
!!
!!\subsection doc_mug_rt_3d_ex_nl_evol Nonlinear evolution
!!
!! The default input file runs the transition-layer case into the mushroom phase: \f$ B_0 = 0 \f$, \f$ D = \chi = 1 \f$
!! m\f$^2\f$/s, 450 steps. The same case was run with the 2D example on a \f$ 32 \times 64 \f$ mesh, and the 3D density on
!! the \f$ y = 0 \f$ plane was compared with it. Both fields were interpolated linearly in time and onto a common grid:
!!
!! | t [\f$ \mu \f$s] | \f$ \| n_{3D} - n_{2D} \| / \| n_{2D} - n_0 \| \f$ | max \f$ |n_{3D} - n_{2D}| / n_0 \f$ | Spike front 3D / 2D [m] | Bubble front 3D / 2D [m] |
!! |-----|--------|-------|----------------|---------------|
!! | 400 | 0.0016 | 0.004 | -0.010 / -0.010 | 0.010 / 0.005 |
!! | 500 | 0.0024 | 0.008 | -0.035 / -0.035 | 0.030 / 0.030 |
!! | 600 | 0.0066 | 0.025 | -0.130 / -0.135 | 0.110 / 0.115 |
!! | 700 | 0.024  | 0.10  | -0.395 / -0.400 | 0.285 / 0.285 |
!! | 740 | 0.048  | 0.26  | -0.550 / -0.540 | 0.360 / 0.360 |
!! | 780 | 0.11   | 0.58  | -0.710 / -0.685 | 0.435 / 0.440 |
!!
!! The fronts are the outermost crossings of \f$ n = n_0 \f$ on the spike and bubble axes, found on a grid with 0.005 m
!! spacing. They agree to within about one grid cell up to 740 \f$ \mu \f$s. The bubble then stays matched, while the 3D
!! spike runs 3-4% deeper. The large pointwise differences after 740 \f$ \mu \f$s are confined to the Kelvin-Helmholtz
!! roll-ups on the spike flanks, which are slightly tighter in 2D. This is consistent with the viscosity weighting
!! described above: the heavy spike sees a factor \f$ n_0/n \approx 2/3 \f$ less viscous damping than in 2D, and the light
!! fluid around it up to twice as much. The plane remains invariant in \f$ y \f$ (max \f$ |v_y| = 3 \times 10^{-7} \f$ m/s).
!!
!! To reproduce the 3D snapshots, run the default input files with `plot_run=F` and then `plot_run=T`, and use
!! `python plot_rt_3d.py --times 6E-4 7E-4 7.4E-4 7.8E-4`.
!!
!!\subsection doc_mug_rt_3d_ex_cost Cost
!!
!! The runs above used a 4-core, 15 GB VM, with UMFPACK as the direct preconditioner for GMRES. Times are wall-clock times
!! per step:
!!
!! | Case | DOFs | Threads | Peak memory | Time per step |
!! |------|------|---------|-------------|---------------|
!! | 3D \f$ 24 \times 1 \times 48 \f$, linear | | 2 | 5.1 GB | 2.3 s |
!! | 3D \f$ 24 \times 1 \times 48 \f$, nonlinear (\f$ D = \chi = 0 \f$) | | 2 | 5.1 GB | 8.5 s |
!! | 3D \f$ 32 \times 1 \times 64 \f$, linear | 173k | 2 | 9.2 GB | 3.5 s |
!! | 3D \f$ 32 \times 1 \times 64 \f$, nonlinear (\f$ D = \chi = 0 \f$) | 173k | 2 | 9.2 GB | 11 s |
!! | 3D \f$ 32 \times 1 \times 64 \f$, nonlinear, steps 0-300 (default input) | 173k | 4 | 9.2 GB | 17 s |
!! | 3D \f$ 32 \times 1 \times 64 \f$, nonlinear, steps 300-450 (default input) | 173k | 4 | 9.2 GB | 79 s |
!! | 2D \f$ 32 \times 64 \f$, nonlinear (default input) | | 1 | 0.95 GB | 3.7 s |
!! | 2D \f$ 48 \times 96 \f$, linear | | 1 | | 0.5 s |
!! | 2D \f$ 48 \times 96 \f$, nonlinear (\f$ D = \chi = 0 \f$) | | 1 | 1.9 GB | 4-5 s |
!!
!! Some of the 4-thread timings overlapped with other runs on the same VM. The late steps of the default run are slower
!! because the adaptive time step needs more nonlinear and GMRES iterations once the roll-ups form. ILU preconditioning
!! did not converge for these cases.
!!
!! Memory is dominated by the assembled Jacobian and its working copies, not by the LU factors. The fill of a slab one
!! cell thick is close to 2D. On a \f$ 16 \times 1 \times 32 \f$ mesh, the peak (2.7 GB) is reached during Jacobian assembly
!! and factorization. It is the same with UMFPACK in double precision and with SuperLU-DIST in single precision without row
!! permutation (wrapped in GMRES), and the time per step is also similar (6.0 and 6.4 s). Memory grows roughly linearly
!! with the number of unknowns, so a \f$ 48 \times 1 \times 96 \f$ mesh would need about 21 GB. Single-precision factors
!! should matter more for fully 3D meshes, where fill grows faster.
!!
!!\section doc_mug_rt_3d_ex_disc Discussion: pressure discretization and linear buoyancy
!!
!! Two changes to the 3D model were needed for this example; both are options or corrections that leave other uses unchanged.
!!
!! <b>Group FE pressure.</b> With equal-order Lagrange elements for \f$ n \f$, \f$ T \f$ and \f$ \mathbf{v} \f$, the default pointwise
!! pressure force \f$ \nabla (n T) / n \f$ admits a spurious mode for stratified states, which grows at the rate \f$ c_s / L_n \f$
!! of the equilibrium gradient scale. On a \f$ 16 \times 1 \times 32 \f$ mesh at second order, a nonlinear transition-layer run
!! with the pointwise form raises the kinetic energy from \f$ 10^{-10} \f$ to \f$ 10^{-6} \f$ J in one step and drives \f$ n \f$ and \f$ T \f$
!! negative by \f$ t = 12 \, \mu \f$s; the same happens with \f$ g = 0 \f$ in a stratified state with uniform pressure, while uniform
!! \f$ n \f$ and \f$ T \f$ are stable. The 2D module avoids this by interpolating the pressure from its nodal values (the group
!! finite element form, \f$ p_h = \sum_j n_j k (T_{i,j} + T_{e,j}) \phi_j \f$); `xmhd_pres_group=T` does the same in 3D
!! (\ref doc_mug_xmhd_eqns_pres), with the matching Jacobian, and removes the spurious mode.
!!
!! <b>Buoyancy in linear runs.</b> The 3D linearized model drops the \f$ 1/n \f$ variation of the force per unit mass, which for an
!! equilibrium in force balance is exactly the buoyancy force \f$ -g \, \delta n / n_0 \, \hat{z} \f$. Without it the linear runs show no RT
!! growth (the kinetic energy decays and a spurious mode with \f$ \gamma \Delta t > 1 \f$ appears later); with it the linear growth
!! rates match the theory and the 2D example (\ref doc_mug_rt_3d_ex_scan).
