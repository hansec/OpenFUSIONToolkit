!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
!!MUG Example: Cylindrical tearing mode {#doc_mug_cyl_tearing}
!!============================
!!
!![TOC]
!!
!! This example demonstrates the use of \ref doc_mhd_main "MUG" to compute the linear growth rate of
!! a resistive tearing mode in a periodic cylinder bounded by a perfectly conducting wall, following the
!! benchmark in Section 4.1 of [Sovinec et al., J. Comput. Phys. 195, 355 (2004)](https://doi.org/10.1016/j.jcp.2003.10.004).
!!
!!\section doc_mug_cyl_tearing_theory Background
!!
!! The equilibrium is the pressureless paramagnetic pinch of
!! [Bickerton (1958)](https://doi.org/10.1088/0370-1328/72/4/313), where a uniform axial electric field drives a current
!! parallel to the magnetic field in a plasma with uniform resistivity. This gives a force-free field,
!! \f$ \mu_0 \textbf{J} = \lambda \textbf{B} \f$, with
!!
!! \f[ \lambda(r) = \lambda_0 \frac{B_0 B_z}{B^2} \f]
!!
!! where \f$ B_0 = B_z(0) \f$. As the resistivity is uniform and the electric field is curl-free, this is a steady state of the
!! resistive MHD equations, so no source is required to sustain it. The axial direction is periodic with length
!! \f$ L = 2 \pi R_0 \f$, so the safety factor is \f$ q = r B_z / (R_0 B_{\theta}) \f$. Following Sovinec et al.
!! we use \f$ \lambda_0 a = 3 \f$, where \f$ a \f$ is the wall radius, and \f$ R_0/a = 5/9 \f$, which gives a safety factor that
!! decreases from \f$ q(0) = 1.2 \f$ to \f$ q(a) = 0.19 \f$. The \f$ m/n = 1/1 \f$ mode is then resonant
!! at \f$ q(r_s) = 1 \f$, with \f$ r_s = 0.386 a \f$.
!!
!! This mode is stable in ideal MHD, but has a positive tearing stability index \f$ \Delta' \f$, so it is unstable when
!! resistivity allows the field to reconnect in a thin layer around \f$ r_s \f$. For small resistivity the growth
!! rate is given by the dispersion relation of [Coppi, Greene and Johnson (1966)](https://doi.org/10.1088/0029-5515/6/2/003)
!!
!! \f[ \gamma = \left( \frac{2 \Gamma(5/4)}{\pi \Gamma(3/4)} \Delta' \right)^{4/5}
!! \left[ \frac{m^2}{R_0^2 q^4} \left( \frac{dq}{dr} \right)^2 \right]^{1/5}
!! \left( \frac{B_z}{\sqrt{\mu_0 \rho}} \right)^{2/5} \eta^{3/5} \f]
!!
!! with all quantities evaluated at \f$ r_s \f$ and \f$ \eta \f$ the magnetic diffusivity. The growth rate therefore
!! scales as \f$ S^{-3/5} \f$, where \f$ S = a V_A / \eta \f$ is the Lundquist number and \f$ V_A = B_0/\sqrt{\mu_0 \rho} \f$.
!! For this equilibrium \f$ \Delta' a = 6.72 \f$ (Sovinec et al. report 6.679).
!!
!! In this example we use \f$ a = 1 \f$ m, \f$ B_0 = 1 \f$ T and a deuterium density of \f$ 10^{20} \f$ m\f$ ^{-3} \f$,
!! giving \f$ \tau_A = a/V_A = 0.65 \f$ \f$ \mu \f$s, and \f$ S = 10^5 \f$. For these parameters the dispersion relation gives
!! \f$ \gamma \tau_A = 2.78 \times 10^{-3} \f$.
!!
!!\section doc_mug_cyl_tearing_code Code Walk Through
!!
!! The code consists of a helper module, which defines the initial conditions and diagnostics, and a main program
!! that constructs the initial conditions and runs the simulation.
!!
!!\subsection doc_mug_cyl_tearing_code_helper Helper Module
!!
!! The helper module defines two objects used by the main program:
!!  - `cyl_tearing_init`: an interpolation object that evaluates the equilibrium density, temperature and magnetic field, loaded
!!    from a radial profile file, and the initial magnetic perturbation.
!!  - `cyl_probe`: a probe object that records the magnetic field and velocity on a polar grid in the \f$ z = 0 \f$ plane
!!    during post-processing (`plot_run=T`).
! START SOURCE
MODULE cyl_tearing
USE oft_base
USE oft_io, ONLY: oft_file_exist
USE oft_mesh_type, ONLY: oft_mesh
USE fem_base, ONLY: oft_fem_type
USE fem_utils, ONLY: fem_interp
USE oft_lag_operators, ONLY: oft_lag_vrinterp
USE oft_hcurl_grad_operators, ONLY: oft_hcurl_grad_rinterp
USE diagnostic, ONLY: field_probe
USE mhd_utils, ONLY: mu0
USE xmhd, ONLY: xmhd_sub_fields, oft_xmhd_probe, xmhd_ML_lagrange, xmhd_ML_hcurl_grad
IMPLICIT NONE
!------------------------------------------------------------------------------
! Equilibrium and perturbation fields for the cylindrical tearing mode
!
! The equilibrium is read from a file with the number of points on the first line (any following values,
! such as the reference growth rate written by create_eq.py, are ignored),
! followed by one line per radial point containing r [m], B_theta [T],
! B_z [T], n [m^-3] and T [eV]. The perturbation is the field curl(psi z_hat)
! of a helical (m,n) flux function, which is zero at the wall.
!------------------------------------------------------------------------------
TYPE, EXTENDS(fem_interp) :: cyl_tearing_init
  CHARACTER(LEN=80) :: filename = 'none' ! Equilibrium profile file
  CHARACTER(LEN=1) :: field = 'n' ! Field component to evaluate ('n', 't', 'b' or 'd')
  INTEGER(i4) :: npts = 0 ! Number of points in profile
  INTEGER(i4) :: m = 1 ! Poloidal mode number of perturbation
  INTEGER(i4) :: n = 1 ! Axial mode number of perturbation
  REAL(r8) :: L = 1.d0 ! Periodic length of cylinder [m]
  REAL(r8), POINTER, DIMENSION(:,:) :: vals => NULL() ! Profile values [5,npts]
CONTAINS
  ! Load equilibrium profile
  PROCEDURE :: setup => cyl_tearing_setup
  ! Evaluate field
  PROCEDURE :: interp => cyl_tearing_apply
END TYPE cyl_tearing_init
!------------------------------------------------------------------------------
! Synthetic probes in the z = 0 plane for post-processing
!
! Probes are placed on a polar grid of `nr` radii (uniformly spaced in (0,a))
! and `nth` angles, followed by `nring` points evenly spaced in angle on a
! ring of radius `r_ring`. The probe locations are written to `probe_pts.dat`.
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_xmhd_probe) :: cyl_probe
  LOGICAL :: initialized = .FALSE. ! Flag to indicate setup has been called
  INTEGER(i4) :: nr = 200 ! Number of radial points in polar grid
  INTEGER(i4) :: nth = 8 ! Number of angles in polar grid
  INTEGER(i4) :: nring = 180 ! Number of points on ring
  REAL(r8) :: r_ring = 0.42d0 ! Radius of ring [m]
  TYPE(oft_hcurl_grad_rinterp), POINTER :: Bfield => NULL() ! Magnetic field interpolation object
  TYPE(oft_lag_vrinterp), POINTER :: Vfield => NULL() ! Velocity field interpolation object
  TYPE(field_probe) :: b_probes ! Magnetic field probes
  TYPE(field_probe) :: v_probes ! Velocity probes
CONTAINS
  ! Sample probe signals
  PROCEDURE :: apply => cyl_probe_apply
END TYPE cyl_probe
REAL(r8) :: r_wall = 1.d0 ! Wall radius [m] (set from mesh)
CONTAINS
!------------------------------------------------------------------------------
! Load equilibrium profile and set geometric parameters from the mesh
!------------------------------------------------------------------------------
SUBROUTINE cyl_tearing_setup(self,mesh)
CLASS(cyl_tearing_init), INTENT(inout) :: self
CLASS(oft_mesh), TARGET, INTENT(in) :: mesh ! Mesh
INTEGER(i4) :: i,io_unit
REAL(r8) :: zmin,zmax
self%mesh=>mesh
!---Get periodic length and wall radius from mesh
zmin=-oft_mpi_max(-MINVAL(mesh%r(3,:)))
zmax=oft_mpi_max(MAXVAL(mesh%r(3,:)))
r_wall=oft_mpi_max(MAXVAL(SQRT(mesh%r(1,:)**2+mesh%r(2,:)**2)))
self%L=zmax-zmin
!---Load equilibrium profile
IF(.NOT.oft_file_exist(TRIM(self%filename)))CALL oft_abort('Equilibrium file "'//TRIM(self%filename)//'" not found', &
  'cyl_tearing_setup',__FILE__)
OPEN(NEWUNIT=io_unit,FILE=TRIM(self%filename),STATUS='OLD')
READ(io_unit,*)self%npts
ALLOCATE(self%vals(5,self%npts))
DO i=1,self%npts
  READ(io_unit,*)self%vals(:,i)
END DO
CLOSE(io_unit)
IF(oft_env%head_proc)THEN
  WRITE(*,'(2A)')'Cylindrical tearing equilibrium loaded: ',TRIM(self%filename)
  WRITE(*,'(A,ES11.3)')'  L       = ',self%L
  WRITE(*,'(A,ES11.3)')'  a       = ',r_wall
  WRITE(*,'(A,ES11.3)')'  B_z(0)  = ',self%vals(3,1)
  WRITE(*,'(A,I8)')    '  # of points: ',self%npts
END IF
END SUBROUTINE cyl_tearing_setup
!------------------------------------------------------------------------------
! Evaluate the requested field at a given point
!
! For the perturbation ('d') the field is curl(psi z_hat), where
! psi = r_hat^m (1 - r_hat^2) cos(m theta - 2 pi n z/L) and r_hat = r/a,
! normalized so that the field has an amplitude of order one.
!------------------------------------------------------------------------------
SUBROUTINE cyl_tearing_apply(self,cell,f,gop,val)
CLASS(cyl_tearing_init), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell ! Cell for interpolation
REAL(r8), INTENT(in) :: f(:) ! Position in cell in logical coord [4]
REAL(r8), INTENT(in) :: gop(3,4) ! Logical gradient vectors at f [3,4]
REAL(r8), INTENT(out) :: val(:) ! Field value at point
REAL(r8) :: pt(3),rad,theta,Bp,Bz,rhat(3),that(3),phase,fr,ft
pt=self%mesh%log2phys(cell,f)
rad=SQRT(pt(1)**2+pt(2)**2)
theta=ATAN2(pt(2),pt(1))
rhat=[COS(theta),SIN(theta),0.d0]
that=[-SIN(theta),COS(theta),0.d0]
SELECT CASE(self%field)
  CASE('n') ! Density
    val=linterp(self%vals(1,:),self%vals(4,:),self%npts,rad,1)
  CASE('t') ! Temperature
    val=linterp(self%vals(1,:),self%vals(5,:),self%npts,rad,1)
  CASE('b') ! Equilibrium magnetic field
    Bp=linterp(self%vals(1,:),self%vals(2,:),self%npts,rad,1)
    Bz=linterp(self%vals(1,:),self%vals(3,:),self%npts,rad,1)
    val=Bp*that+[0.d0,0.d0,Bz]
  CASE('d') ! Magnetic perturbation
    rad=MIN(rad/r_wall,1.d0)
    phase=self%m*theta-self%n*2.d0*pi*pt(3)/self%L
    ! B_r = (1/r) d(psi)/d(theta), B_theta = -d(psi)/dr (times a)
    fr=-self%m*rad**(self%m-1)*(1.d0-rad**2)
    ft=-(self%m*rad**(self%m-1)-(self%m+2)*rad**(self%m+1))
    val=fr*SIN(phase)*rhat+ft*COS(phase)*that
  CASE DEFAULT
    CALL oft_abort('Unknown field component','cyl_tearing_apply',__FILE__)
END SELECT
END SUBROUTINE cyl_tearing_apply
!------------------------------------------------------------------------------
! Sample magnetic field and velocity in the z = 0 plane
!
! Signals are saved to `b_probes.hist` and `v_probes.hist`
!------------------------------------------------------------------------------
SUBROUTINE cyl_probe_apply(self,sub_fields,t)
CLASS(cyl_probe), INTENT(inout) :: self
TYPE(xmhd_sub_fields), INTENT(inout) :: sub_fields ! MHD fields at current time
REAL(r8), INTENT(in) :: t ! Current time [s]
INTEGER(i4) :: i,j,k,npts,io_unit
REAL(r8) :: theta,rad
REAL(r8), ALLOCATABLE :: pts(:,:)
CHARACTER(LEN=80) :: file_tmp
!---Setup probes on first call
IF(.NOT.self%initialized)THEN
  npts=self%nr*self%nth+self%nring
  ALLOCATE(pts(3,npts))
  k=0
  DO j=1,self%nth
    theta=(j-1)*2.d0*pi/REAL(self%nth,8)
    DO i=1,self%nr
      rad=i*r_wall/REAL(self%nr+1,8)
      k=k+1
      pts(:,k)=[rad*COS(theta),rad*SIN(theta),0.d0]
    END DO
  END DO
  DO j=1,self%nring
    theta=(j-1)*2.d0*pi/REAL(self%nring,8)
    k=k+1
    pts(:,k)=[self%r_ring*COS(theta),self%r_ring*SIN(theta),0.d0]
  END DO
  IF(oft_env%head_proc)THEN
    OPEN(NEWUNIT=io_unit,FILE='probe_pts.dat')
    WRITE(io_unit,'(4I8)')npts,self%nr,self%nth,self%nring
    DO k=1,npts
      WRITE(io_unit,'(3ES24.15)')pts(:,k)
    END DO
    CLOSE(io_unit)
  END IF
  SELECT TYPE(this=>xmhd_ML_lagrange%current_level)
    CLASS IS(oft_fem_type)
      self%v_probes%mesh=>this%mesh
      self%b_probes%mesh=>this%mesh
  END SELECT
  !---Setup velocity probes
  ALLOCATE(self%Vfield)
  CALL self%v_probes%setup(npts,pts)
  file_tmp='v_probes.hist'
  CALL self%v_probes%setup_save(file_tmp,'V')
  self%v_probes%B=>self%Vfield
  !---Setup magnetic field probes
  ALLOCATE(self%Bfield)
  CALL self%b_probes%setup(npts,pts)
  file_tmp='b_probes.hist'
  CALL self%b_probes%setup_save(file_tmp,'B')
  self%b_probes%B=>self%Bfield
  self%initialized=.TRUE.
  DEALLOCATE(pts)
END IF
!---Update interpolators and sample
self%Bfield%u=>sub_fields%B
CALL self%Bfield%setup(xmhd_ML_hcurl_grad%current_level)
self%Vfield%u=>sub_fields%V
CALL self%Vfield%setup(xmhd_ML_lagrange%current_level)
CALL self%b_probes%save(t)
CALL self%v_probes%save(t)
END SUBROUTINE cyl_probe_apply
END MODULE cyl_tearing
!!\subsection doc_mug_cyl_tearing_code_inc Main Program: Module Includes
!! The main program begins by including the required OFT modules and the helper module above.
PROGRAM MUG_cyl_tearing
!---Runtime
USE oft_base
USE oft_io, ONLY: xdmf_plot_file
!---Grid
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
!---Linear algebra
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre, create_bjacobi_pre, create_ilu_pre
!---Lagrange FE space
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_getmop, oft_lag_project, &
  oft_lag_vgetmop, oft_lag_vproject
!---H1 FE space (Grad(H^1) subspace)
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
!---Full H(Curl) FE space
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, oft_hcurl_grad_rinterp, &
  oft_hcurl_grad_project, hcurl_grad_getmop, oft_hcurl_grad_gzerop
!---Physics
USE xmhd, ONLY: xmhd_lin_run, xmhd_plot, xmhd_minlev, xmhd_taxis, xmhd_sub_fields, &
  xmhd_ML_hcurl, xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, xmhd_ML_lagrange, xmhd_ML_vlagrange
!---Self
USE cyl_tearing, ONLY: cyl_tearing_init, cyl_probe
IMPLICIT NONE
!!\subsection doc_mug_cyl_tearing_code_vars Local Variables
!! Next we define the local variables needed to initialize our case and
!! run the time-dependent solve and post-processing.
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_matrix), POINTER :: mop => NULL()
CLASS(oft_vector), POINTER :: u,v
TYPE(multigrid_mesh) :: mg_mesh
TYPE(xdmf_plot_file) :: plot_file
TYPE(xmhd_sub_fields) :: ic_fields,pert_fields
TYPE(oft_hcurl_grad_rinterp), TARGET :: bfield
TYPE(oft_hcurl_grad_gzerop) :: hcurl_grad_gzerop
TYPE(cyl_tearing_init), TARGET :: init_field
TYPE(cyl_probe) :: probes
REAL(r8), POINTER :: vals(:) => NULL()
REAL(r8), POINTER :: vec_vals(:,:) => NULL()
INTEGER(i4) :: i,ierr,io_unit
!---Runtime options
INTEGER(i4) :: order = 2
INTEGER(i4) :: minlev = -1
INTEGER(i4) :: mm = 1
INTEGER(i4) :: nn = 1
REAL(r8) :: db = 1.d-4
REAL(r8) :: escale = -1.d0
REAL(r8) :: probe_ring = 0.42d0
LOGICAL :: pm = .FALSE.
LOGICAL :: plot_run = .FALSE.
CHARACTER(LEN=80) :: eq_file = 'none'
NAMELIST/cyl_tearing_options/order,minlev,mm,nn,db,escale,eq_file,probe_ring,plot_run,pm
!!\subsection doc_mug_cyl_tearing_code_setup OFT Initialization
!! See \ref doc_api_ex1 for a detailed description of calls in this section.
CALL oft_init
!---Read in options
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,cyl_tearing_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr>0)CALL oft_abort('Error reading "cyl_tearing_options" group in input file','main',__FILE__)
IF(TRIM(eq_file)=='none')CALL oft_abort('No equilibrium file specified ("eq_file")','main',__FILE__)
probes%r_ring=probe_ring
!------------------------------------------------------------------------------
! Setup grid
!------------------------------------------------------------------------------
CALL multigrid_construct(mg_mesh,[0.d0,1.d0,0.d0])
IF((minlev/=-1).AND.(oft_env%nprocs>1).AND.(minlev<=mg_mesh%nbase))CALL oft_abort( &
  "Base transfer not supported for xMHD (minlev must be > nbase with MPI)","main",__FILE__)
!------------------------------------------------------------------------------
! Build FE structures
!------------------------------------------------------------------------------
!--- Lagrange
ALLOCATE(xmhd_ML_lagrange,xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh,order,xmhd_ML_lagrange,ML_vlag_obj=xmhd_ML_vlagrange,minlev=minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
!--- Grad(H^1) subspace
ALLOCATE(xmhd_ML_H1)
CALL oft_h1_setup(mg_mesh,order+1,xmhd_ML_H1,minlev=minlev)
CALL h1_setup_interp(xmhd_ML_H1)
!--- H(Curl) subspace
ALLOCATE(xmhd_ML_hcurl)
CALL oft_hcurl_setup(mg_mesh,order,xmhd_ML_hcurl,minlev=minlev)
CALL hcurl_setup_interp(xmhd_ML_hcurl)
!--- Full H(Curl) space
ALLOCATE(xmhd_ML_hcurl_grad,xmhd_ML_H1grad)
CALL oft_hcurl_grad_setup(xmhd_ML_hcurl,xmhd_ML_H1,xmhd_ML_hcurl_grad,xmhd_ML_H1grad,minlev=minlev)
CALL hcurl_grad_setup_interp(xmhd_ML_hcurl_grad,xmhd_ML_H1)
hcurl_grad_gzerop%ML_hcurl_grad_rep=>xmhd_ML_hcurl_grad
!---Load equilibrium profile
init_field%filename=eq_file
init_field%m=mm
init_field%n=nn
CALL init_field%setup(mg_mesh%mesh)
!!\subsection doc_mug_cyl_tearing_code_plot Perform post-processing
!!
!! To visualize the solution fields once a simulation has completed, the \ref xmhd::xmhd_plot
!! "xmhd_plot" subroutine is used. This subroutine steps through the restart files
!! produced by \ref xmhd::xmhd_lin_run "xmhd_lin_run" and generates plot files, and
!! samples the `cyl_probe` signals at evenly spaced points in time as specified in the
!! input file, see \ref doc_mug_cyl_tearing_post.
IF(plot_run)THEN
  CALL xmhd_plot(probes)
  CALL oft_finalize
END IF
!!\subsection doc_mug_cyl_tearing_code_ic Computing Initial Conditions
!!
!! The equilibrium density, temperature and magnetic field, and the magnetic perturbation, are defined by
!! `cyl_tearing_init` and are mapped onto the finite element spaces by \f$ L_2 \f$ projection,
!! which requires the solution of a mass matrix system for each field. The initial fields are also
!! saved to the plot file for visualization.
CALL plot_file%setup("cyl_tearing")
CALL mg_mesh%mesh%setup_io(plot_file,order)
!---------------------------------------------------------------------------
! Equilibrium density and temperature (scalar Lagrange)
!---------------------------------------------------------------------------
NULLIFY(mop)
CALL oft_lag_getmop(xmhd_ML_lagrange%current_level,mop,"none")
CALL create_cg_solver(minv)
CALL create_diag_pre(minv%pre)
minv%A=>mop
minv%its=-2
CALL xmhd_ML_lagrange%vec_create(u)
CALL xmhd_ML_lagrange%vec_create(v)
init_field%field='n'
CALL oft_lag_project(xmhd_ML_lagrange%current_level,init_field,v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL xmhd_ML_lagrange%vec_create(ic_fields%Ne)
CALL ic_fields%Ne%add(0.d0,1.d0,u)
CALL ic_fields%Ne%get_local(vals)
CALL mg_mesh%mesh%save_vertex_scalar(vals,plot_file,'N0')
init_field%field='t'
CALL oft_lag_project(xmhd_ML_lagrange%current_level,init_field,v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL xmhd_ML_lagrange%vec_create(ic_fields%Ti)
CALL ic_fields%Ti%add(0.d0,1.d0,u)
CALL ic_fields%Ti%get_local(vals)
CALL mg_mesh%mesh%save_vertex_scalar(vals,plot_file,'T0')
CALL u%delete
CALL v%delete
CALL mop%delete
DEALLOCATE(u,v,mop)
CALL minv%delete(.TRUE.)
DEALLOCATE(minv)
!---------------------------------------------------------------------------
! Equilibrium and perturbed magnetic fields (H(Curl) + Grad(H^1))
!---------------------------------------------------------------------------
NULLIFY(mop)
CALL hcurl_grad_getmop(xmhd_ML_hcurl_grad%current_level,mop,"none")
CALL create_cg_solver(minv)
CALL create_bjacobi_pre(minv%pre,-1)
DEALLOCATE(minv%pre%pre)
CALL create_ilu_pre(minv%pre%pre)
minv%A=>mop
minv%its=-2
CALL xmhd_ML_hcurl_grad%vec_create(u)
CALL xmhd_ML_hcurl_grad%vec_create(v)
!---Equilibrium field
init_field%field='b'
CALL oft_hcurl_grad_project(xmhd_ML_hcurl_grad%current_level,init_field,v)
CALL hcurl_grad_gzerop%apply(v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL xmhd_ML_hcurl_grad%vec_create(ic_fields%B)
CALL ic_fields%B%add(0.d0,1.d0,u)
!---Perturbation field
init_field%field='d'
CALL oft_hcurl_grad_project(xmhd_ML_hcurl_grad%current_level,init_field,v)
CALL hcurl_grad_gzerop%apply(v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL xmhd_ML_hcurl_grad%vec_create(pert_fields%B)
CALL pert_fields%B%add(0.d0,db,u)
CALL u%delete
CALL v%delete
CALL mop%delete
DEALLOCATE(u,v,mop)
CALL minv%delete(.TRUE.)
DEALLOCATE(minv)
!---------------------------------------------------------------------------
! Project magnetic fields to vector Lagrange basis for plotting
!---------------------------------------------------------------------------
NULLIFY(mop)
CALL oft_lag_vgetmop(xmhd_ML_vlagrange%current_level,mop,"none")
CALL create_cg_solver(minv)
CALL create_diag_pre(minv%pre)
minv%A=>mop
minv%its=-2
CALL xmhd_ML_vlagrange%vec_create(u)
CALL xmhd_ML_vlagrange%vec_create(v)
ALLOCATE(vec_vals(3,xmhd_ML_lagrange%current_level%ne))
!---Equilibrium field
bfield%u=>ic_fields%B
CALL bfield%setup(xmhd_ML_hcurl_grad%current_level)
CALL oft_lag_vproject(xmhd_ML_lagrange%current_level,bfield,v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
DO i=1,3
  vals=>vec_vals(i,:)
  CALL u%get_local(vals,i)
END DO
CALL mg_mesh%mesh%save_vertex_vector(vec_vals,plot_file,'B0')
!---Perturbation field
bfield%u=>pert_fields%B
CALL bfield%setup(xmhd_ML_hcurl_grad%current_level)
CALL oft_lag_vproject(xmhd_ML_lagrange%current_level,bfield,v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
DO i=1,3
  vals=>vec_vals(i,:)
  CALL u%get_local(vals,i)
END DO
CALL mg_mesh%mesh%save_vertex_vector(vec_vals,plot_file,'dB')
CALL u%delete
CALL v%delete
CALL mop%delete
DEALLOCATE(u,v,mop,vec_vals)
CALL minv%delete(.TRUE.)
DEALLOCATE(minv)
!!\subsection doc_mug_cyl_tearing_code_run Run Simulation
!!
!! Finally, the remaining equilibrium (zero flow) and perturbation fields are created and the
!! linear simulation is run using \ref xmhd::xmhd_lin_run "xmhd_lin_run".
!!
!! If `escale` is positive, it is passed to \ref xmhd::xmhd_lin_run "xmhd_lin_run", which rescales the perturbation
!! at the start of each time step so its total (kinetic plus magnetic) energy is equal to `escale`. This keeps the
!! magnitude of the solution fixed as the mode grows, which avoids overflow in long runs and keeps the linear systems
!! solved at each step similar in scale.
CALL xmhd_ML_vlagrange%vec_create(ic_fields%V)
CALL xmhd_ML_vlagrange%vec_create(pert_fields%V)
CALL xmhd_ML_lagrange%vec_create(pert_fields%Ne)
CALL xmhd_ML_lagrange%vec_create(pert_fields%Ti)
xmhd_minlev=minlev
xmhd_taxis=3
oft_env%pm=pm
IF(escale>0.d0)THEN
  CALL xmhd_lin_run(ic_fields,pert_fields,escale=escale)
ELSE
  CALL xmhd_lin_run(ic_fields,pert_fields)
END IF
!---Finalize enviroment
CALL oft_finalize
END PROGRAM MUG_cyl_tearing
! STOP SOURCE
!!
!!\section doc_mug_cyl_tearing_input Input file
!!
!! Below is an input file which can be used with this example in a parallel environment.
!! Some annotation of the options is provided inline below, for more information on the
!! available options in the \c xmhd_options group see \ref xmhd::xmhd_lin_run "xmhd_lin_run".
!! As the equilibrium is pressureless, neither the density nor the temperature is advanced (`xmhd_adv_den=F` and
!! `xmhd_adv_temp=F`), so the uniform density only provides inertia and the perturbed pressure is zero.
!! The resistivity and viscosity are uniform, with values set from the Lundquist number (\f$ S = 10^5 \f$) and
!! magnetic Prandtl number (\f$ \nu / \eta = 10^{-3} \f$) as printed by `create_eq.py`. Following Sovinec et al.,
!! the viscous force is \f$ \rho \nu \nabla^2 \mathbf{V} \f$ (`visc_type='kin'`) and the viscosity is small enough to
!! have little effect on the growth rate. Extrapolation of the initial guess for each
!! time step is also disabled (`maxextrap=1`).
!!
! OFT_DOC_INCLUDE: oft.in
!!
!!\subsection doc_mug_cyl_tearing_input_solver Solver specification
!!
!! The `oft_in.xml` file below specifies the preconditioner for the time-dependent solve.
!!
!! The time step used here (\f$ \Delta t = 20 \tau_A \f$, or \f$ \gamma \Delta t \approx 0.05 \f$) is set by the
!! growth of the tearing mode and is many orders of magnitude larger than the fast magnetosonic CFL limit, which, together with
!! the strong anisotropy of the elements near the resonant surface, makes the linear system difficult for iterative
!! preconditioners. As in \ref doc_mug_cyl_kink "the cylindrical kink example", a distributed direct solve using
!! [SuperLU-DIST](https://github.com/xiaoyeli/superlu_dist) is used as the preconditioner instead. As the case is linear and
!! the time step is fixed, the factorization is only computed once (`xmhd_prefreq` is larger than `nsteps`) and each time
!! step requires a single GMRES iteration.
!!
!! \note This example requires OFT to be built with SuperLU-DIST (eg. `--build_superlu_dist=1` with `build_libs.py`).
!! Using 2 MPI processes (with `OMP_NUM_THREADS=1`), the simulation requires approximately 30 GB of memory and takes
!! approximately 35 minutes, of which roughly half is the factorization. Halving the time step changes the growth rate by
!! less than 0.1\%.
!!
!! The simulation can be run by specifying both the FORTRAN input and XML input files to the executable as below.
!!
!!\verbatim
!!~$ mpirun -np 2 ./MUG_cyl_tearing oft.in oft_in.xml
!!\endverbatim
!!
! OFT_DOC_INCLUDE: oft_in.xml
!!
!!\section doc_mug_cyl_tearing_eq Equilibrium Creation
!!
!! The equilibrium profile file `tearing_eq.dat` is provided with this example and was created using the python script
!! `create_eq.py`. The script integrates the equations for the paramagnetic pinch field from the axis to the wall,
!!
!! \f[ \frac{d B_z}{dr} = -\lambda B_{\theta}, \qquad \frac{1}{r} \frac{d (r B_{\theta})}{dr} = \lambda B_z, \f]
!!
!! and computes \f$ \Delta' \f$ for the requested mode by integrating Newcomb's equation (with zero pressure) from the axis
!! and from the wall to the resonant surface. It then prints the growth rate from the dispersion relation above, along with
!! the resistivity and viscosity corresponding to the requested Lundquist number and magnetic Prandtl number. The density
!! and temperature are uniform. Equilibria for other parameters can be generated using the command line options of the script
!! (see `--help`). Only `--B0`, `--n0`, `--T0`, `--S` and `--Pm` can be changed with the provided mesh without affecting
!! its alignment with the resonant surface, as the wall radius (\f$ a \f$) and periodic length (\f$ L = 2 \pi R_0 \f$) are set
!! by the mesh and the radial packing of the mesh is centered on \f$ r_s \f$. The script also writes the predicted growth
!! rate, \f$ \tau_A \f$, \f$ \Delta' a \f$, \f$ r_s \f$ and \f$ S \f$ to the first line of the profile file, after the number
!! of points, where they are read by `plot_growth.py` and `plot_mode.py`.
!!
!!\verbatim
!!~$ python create_eq.py --S=1.E5
!!\endverbatim
!!
!!\section doc_mug_cyl_tearing_post Post-Processing options
!!
!!\subsection doc_mug_cyl_tearing_post_growth Growth rate
!!
!! During the simulation the evolution of some global quantities, including the kinetic and perturbed magnetic energies,
!! is written to the history file `xmhd.hist`. With energy rescaling (`escale`), the recorded energies remain close to
!! `escale` and the growth over each step is given by the ratio of the recorded total energy to `escale`. The python
!! script `plot_growth.py` reads this file, reconstructs the unscaled energies from these ratios, fits the growth rate
!! of the kinetic energy (\f$ E_K \propto e^{2 \gamma t} \f$) over the second half of the simulation and compares it to the
!! growth rate from the dispersion relation.
!!
!!\verbatim
!!~$ python plot_growth.py --hist_file=xmhd.hist
!!\endverbatim
!!
!! After an initial transient of roughly \f$ 1000 \tau_A \f$ the perturbation grows exponentially with
!! \f$ \gamma = 3.48 \times 10^3 \f$ s\f$ ^{-1} \f$ (\f$ \gamma \tau_A = 2.25 \times 10^{-3} \f$), which is 19% below the
!! dispersion relation. This difference is expected, as the dispersion relation is only valid in the limit of a thin tearing
!! layer. At \f$ S = 10^5 \f$ the layer extends over a non-negligible variation in the equilibrium, and the growth rate
!! computed by Sovinec et al. with NIMROD (Fig. 3) is also below the dispersion relation, by a similar amount
!! (\f$ \gamma \tau_A \approx 2.3 \times 10^{-3} \f$), which is reproduced more closely with additional axial resolution
!! (see \ref doc_mug_cyl_tearing_mesh). The difference from the dispersion relation decreases at larger \f$ S \f$, which requires
!! additional radial resolution near the resonant surface as the layer narrows (\f$ \delta \propto S^{-2/5} \f$).
!!
!! \image html MUG_cyl_tearing_ex-Growth.png "Time evolution of kinetic and perturbed magnetic energy, reconstructed from the rescaled history (top), and instantaneous growth rate (bottom), compared to the dispersion relation."
!!
!!\subsection doc_mug_cyl_tearing_post_plot Creating plot files
!!
!! To generate 3D plots and sample the probe signals, a plot run can be performed by setting `plot_run=T` in the
!! `cyl_tearing_options` input group, which calls \ref xmhd::xmhd_plot "xmhd_plot". With this option additional run time
!! options are available in the `xmhd_plot_options` group that control how restart files are sampled for plotting (see the input
!! file above, where `rst_end` must be set to the index of the last restart file). The `cyl_probe` object records the perturbed
!! magnetic field and velocity in the \f$ z = 0 \f$ plane on a polar grid (200 radii at 8 angles) and at 180 points on a ring
!! just outside the resonant surface (\f$ r = 0.42 a \f$, set by `probe_ring`) to the files `b_probes.hist` and `v_probes.hist`,
!! with the probe locations written to `probe_pts.dat`.
!!
!!\verbatim
!!~$ mpirun -np 2 ./MUG_cyl_tearing oft.in oft_in.xml
!!\endverbatim
!!
!! Once the post-processing run is complete `bin/OFT_build_xdmf.py` can be used to generate `*.xmf` files that can be loaded by
!! [VisIt](https://visit-dav.github.io/visit-website/index.html), [ParaView](https://www.paraview.org/), or other visualization programs.
!! The python script `plot_mode.py` uses the plot files and probe signals to show the structure of the mode. The radial profiles
!! of the \f$ m = 1 \f$ component show the axial flow localized at the resonant surface, where the radial velocity also
!! changes sharply, while the radial magnetic field is smooth, as expected for a tearing mode at small resistivity
!! (compare to Fig. 4 of Sovinec et al.).
!!
!!\verbatim
!!~$ python plot_mode.py
!!\endverbatim
!!
!! \image html MUG_cyl_tearing_ex-Mode.png "Radial profiles of the m=1 component of the perturbed radial velocity, axial velocity and radial magnetic field in the z=0 plane (top), and perturbed axial velocity in the z=0 plane (bottom left) and on a ring just outside the resonant surface (bottom right) at the last plot time, t = 1.82 ms (the simulation ends at 1.95 ms). The dotted lines mark the resonant surface and the dashed line the probe ring."
!!
!! The axial velocity also shows variations at the scale of the mesh in the azimuthal direction, similar to those shown in
!! Fig. 4(c) of Sovinec et al. These are flows along the equilibrium magnetic field, which are driven because the discrete
!! equilibrium current is not exactly parallel to the discrete magnetic field. In this pressureless model there is no
!! restoring force for parallel flow, so it is not damped and it grows with the mode. The variations decrease as the
!! azimuthal resolution is increased (see \ref doc_mug_cyl_tearing_mesh), and Sovinec et al. found that they are also
!! reduced at higher polynomial order.
!!
!!\section doc_mug_cyl_tearing_mesh Mesh Creation
!!
!! A mesh file `MUG-cyl_tearing.h5` is provided with this example. It was created using the following
!! [CUBIT](https://cubit.sandia.gov/) script, which generates one half of the periodic cylinder
!! (\f$ 0 \le z \le L/2 \f$) using hexahedral elements. In the cross-section, a small unstructured core
!! (\f$ r < 0.08 a \f$) is surrounded by concentric rings of elements with 32 elements in the azimuthal direction.
!! The radial spacing of the rings decreases toward the resonant surface, which coincides with a ring of mesh nodes,
!! reaching a minimum of \f$ 0.008 a \f$, comparable to the \f$ 32 \times 32 \f$ mesh used by Sovinec et al., and
!! increases to \f$ 0.05 a \f$ near the wall. As the perturbation has a single smooth wavelength in the axial direction
!! (\f$ n = 1 \f$), only 2 elements are used along the half length (4 per wavelength). Increasing this to 3 elements
!! increases the growth rate by 3\% (to \f$ \gamma \tau_A = 2.32 \times 10^{-3} \f$), but roughly doubles the memory and
!! run time of the simulation.
!!
!! The azimuthal resolution has a larger effect on the quality of the solution. With 16 elements in the azimuthal
!! direction (and a larger core) the growth rate is 5\% lower (compared with 3 elements along the half length), and the
!! spurious parallel flow discussed in \ref doc_mug_cyl_tearing_post_plot dominates the kinetic energy of the mode. The small core also avoids a transition
!! between the unstructured core and the rings of elements close to the resonant surface, which otherwise generates
!! spurious flow at the transition.
!!
! OFT_DOC_INCLUDE: cyl_tearing.jou
!!
!! Once complete, the mesh should be converted into the native mesh format using the `OFT_convert_cubit.py` script as
!! below. The script is located in `bin` following installation.
!!
!!\verbatim
!!~$ python OFT_convert_cubit.py --in_file=MUG-cyl_tearing.g --periodic_nodeset=1
!!\endverbatim
!!
!! \note The option `--periodic_nodeset=1` indicates that the surface corresponding to the first, and only, nodeset
!! should be treated as periodic following reflection. The full periodic mesh is created when the mesh is loaded
!! by reflecting this mesh across the \f$ z = 0 \f$ plane (`reflect=T` and `ref_periodic=T` in the
!! `native_mesh_options` group). Only entities outside the unstructured core are curved to lie on circles
!! (`cyl_mesh=T` and `cyl_rmin=0.07`).
