!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
!!MUG Example: Cylindrical tearing mode with the Lagrange-only model {#doc_mug_cyl_tearing_lag}
!!============================
!!
!![TOC]
!!
!! This example runs the cylindrical resistive tearing mode benchmark of \ref doc_mug_cyl_tearing using the
!! \ref xmhd_lag "Lagrange-only" extended MHD module, where the magnetic field is represented with continuous
!! vector Lagrange elements and diffusive divergence cleaning (see \ref doc_mug_xmhd_eqns_lag). It shares the
!! same equilibrium (`tearing_eq.dat`), mesh (`MUG-cyl_tearing.h5`), preconditioner configuration (`oft_in.xml`),
!! and post-processing scripts (`plot_growth.py` and `plot_mode.py`) as \ref doc_mug_cyl_tearing, with a
!! companion input file `oft_lag.in` that sets the divergence cleaning diffusivity `k_db`.
!!
!! Because the magnetic field uses \f$ C^0 \f$ vector Lagrange elements (matching the representation used in
!! [Sovinec et al., J. Comput. Phys. 195, 355 (2004)](https://doi.org/10.1016/j.jcp.2003.10.004)), the discrete
!! equilibrium current has smaller mesh-scale error and the magnetic block has fewer degrees of freedom than the
!! \f$ H(\mathrm{Curl}) + \nabla H^1 \f$ formulation. On the shared 96-azimuthal smooth O-grid mesh at `order=2`
!! with `k_db=5.E3` (using 16 MPI processes and distributed MUMPS), this variant runs in about 5 minutes using
!! roughly 4.8 GB per rank, gives \f$ \gamma \tau_A = 2.39 \times 10^{-3} \f$, and reduces the azimuthal
!! sideband amplitude on the probe ring at \f$ r = 0.42 a \f$ to about 2% of the \f$ m = 1 \f$ component.
!!
!!\section doc_mug_cyl_tearing_lag_code Code Walk Through
!!
!! The structure matches \ref doc_mug_cyl_tearing, replacing the \f$ H(\mathrm{Curl}) + \nabla H^1 \f$ spaces
!! and projection with vector Lagrange spaces (`xmhd_ML_vlagrange`) and `oft_lag_vproject`.
!!
!!\subsection doc_mug_cyl_tearing_lag_code_helper Helper Module
!!
!! The helper module defines the equilibrium/perturbation evaluator `cyl_tearing_init` and the synthetic probe
!! object `cyl_probe`, using `oft_lag_vrinterp` for both \f$ \mathbf{B} \f$ and \f$ \mathbf{V} \f$.
! START SOURCE
MODULE cyl_tearing_lag
USE oft_base
USE oft_io, ONLY: oft_file_exist
USE oft_mesh_type, ONLY: oft_mesh
USE fem_base, ONLY: oft_fem_type
USE fem_utils, ONLY: fem_interp
USE oft_lag_operators, ONLY: oft_lag_vrinterp
USE diagnostic, ONLY: field_probe
USE mhd_utils, ONLY: mu0
USE xmhd_lag, ONLY: xmhd_sub_fields, oft_xmhd_probe, xmhd_ML_lagrange
IMPLICIT NONE
!------------------------------------------------------------------------------
! Equilibrium and perturbation fields for the cylindrical tearing mode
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
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_xmhd_probe) :: cyl_probe
  LOGICAL :: initialized = .FALSE. ! Flag to indicate setup has been called
  INTEGER(i4) :: nr = 200 ! Number of radial points in polar grid
  INTEGER(i4) :: nth = 180 ! Number of angles in polar grid
  INTEGER(i4) :: nring = 180 ! Number of points on ring
  REAL(r8) :: r_ring = 0.42d0 ! Radius of ring [m]
  TYPE(oft_lag_vrinterp), POINTER :: Bfield => NULL() ! Magnetic field interpolation object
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
    fr=-self%m*rad**(self%m-1)*(1.d0-rad**2)
    ft=-(self%m*rad**(self%m-1)-(self%m+2)*rad**(self%m+1))
    val=fr*SIN(phase)*rhat+ft*COS(phase)*that
  CASE DEFAULT
    CALL oft_abort('Unknown field component','cyl_tearing_apply',__FILE__)
END SELECT
END SUBROUTINE cyl_tearing_apply
!------------------------------------------------------------------------------
! Sample magnetic field and velocity in the z = 0 plane
!------------------------------------------------------------------------------
SUBROUTINE cyl_probe_apply(self,sub_fields,t)
CLASS(cyl_probe), INTENT(inout) :: self
TYPE(xmhd_sub_fields), INTENT(inout) :: sub_fields ! MHD fields at current time
REAL(r8), INTENT(in) :: t ! Current time [s]
INTEGER(i4) :: i,j,k,npts,io_unit
REAL(r8) :: theta,rad
REAL(r8), ALLOCATABLE :: pts(:,:)
CHARACTER(LEN=80) :: file_tmp
IF(.NOT.self%initialized)THEN
  npts=self%nr*self%nth+self%nring
  ALLOCATE(pts(3,npts))
  k=0
  DO j=1,self%nth
    theta=(j-0.5d0)*2.d0*pi/REAL(self%nth,8)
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
CALL self%Bfield%setup(xmhd_ML_lagrange%current_level)
self%Vfield%u=>sub_fields%V
CALL self%Vfield%setup(xmhd_ML_lagrange%current_level)
CALL self%b_probes%save(t)
CALL self%v_probes%save(t)
END SUBROUTINE cyl_probe_apply
END MODULE cyl_tearing_lag
!!\subsection doc_mug_cyl_tearing_lag_code_driver Main Program
!!
!! The driver builds the scalar and vector Lagrange FE spaces, projects the equilibrium and perturbed fields,
!! and invokes \ref xmhd_lag::xmhd_lin_run "xmhd_lin_run" (or \ref xmhd_lag::xmhd_plot "xmhd_plot" when
!! `plot_run=T`).
PROGRAM MUG_cyl_tearing_lag
!---Runtime
USE oft_base
USE oft_io, ONLY: xdmf_plot_file
!---Grid
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
!---Linear algebra
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
!---Lagrange FE space
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_getmop, oft_lag_project, &
  oft_lag_vgetmop, oft_lag_vproject
!---Physics
USE xmhd_lag, ONLY: xmhd_lin_run, xmhd_plot, xmhd_minlev, xmhd_taxis, xmhd_sub_fields, &
  xmhd_ML_lagrange, xmhd_ML_vlagrange
!---Self
USE cyl_tearing_lag, ONLY: cyl_tearing_init, cyl_probe
IMPLICIT NONE
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_matrix), POINTER :: mop => NULL()
CLASS(oft_vector), POINTER :: u,v
TYPE(multigrid_mesh) :: mg_mesh
TYPE(xdmf_plot_file) :: plot_file
TYPE(xmhd_sub_fields) :: ic_fields,pert_fields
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
CALL oft_init
!---Read in options
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,cyl_tearing_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr>0)CALL oft_abort('Error reading "cyl_tearing_options" group in input file','main',__FILE__)
IF(TRIM(eq_file)=='none')CALL oft_abort('No equilibrium file specified ("eq_file")','main',__FILE__)
probes%r_ring=probe_ring
!---Setup grid
CALL multigrid_construct(mg_mesh,[0.d0,1.d0,0.d0])
IF((minlev/=-1).AND.(oft_env%nprocs>1).AND.(minlev<=mg_mesh%nbase))CALL oft_abort( &
  "Base transfer not supported for xMHD (minlev must be > nbase with MPI)","main",__FILE__)
!---Build Lagrange FE structures
ALLOCATE(xmhd_ML_lagrange,xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh,order,xmhd_ML_lagrange,ML_vlag_obj=xmhd_ML_vlagrange,minlev=minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
!---Load equilibrium profile
init_field%filename=eq_file
init_field%m=mm
init_field%n=nn
CALL init_field%setup(mg_mesh%mesh)
!---Post-processing run
IF(plot_run)THEN
  CALL xmhd_plot(probes)
  CALL oft_finalize
END IF
!---Initialize plot file
CALL plot_file%setup("cyl_tearing")
CALL mg_mesh%mesh%setup_io(plot_file,order)
!---Equilibrium density and temperature (scalar Lagrange)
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
!---Equilibrium and perturbed magnetic fields (vector Lagrange)
NULLIFY(mop)
CALL oft_lag_vgetmop(xmhd_ML_vlagrange%current_level,mop,"none")
CALL create_cg_solver(minv)
CALL create_diag_pre(minv%pre)
minv%A=>mop
minv%its=-2
CALL xmhd_ML_vlagrange%vec_create(u)
CALL xmhd_ML_vlagrange%vec_create(v)
ALLOCATE(vec_vals(3,xmhd_ML_lagrange%current_level%ne))
init_field%field='b'
CALL oft_lag_vproject(xmhd_ML_lagrange%current_level,init_field,v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL xmhd_ML_vlagrange%vec_create(ic_fields%B)
CALL ic_fields%B%add(0.d0,1.d0,u)
DO i=1,3
  vals=>vec_vals(i,:)
  CALL ic_fields%B%get_local(vals,i)
END DO
CALL mg_mesh%mesh%save_vertex_vector(vec_vals,plot_file,'B0')
init_field%field='d'
CALL oft_lag_vproject(xmhd_ML_lagrange%current_level,init_field,v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL xmhd_ML_vlagrange%vec_create(pert_fields%B)
CALL pert_fields%B%add(0.d0,db,u)
DO i=1,3
  vals=>vec_vals(i,:)
  CALL pert_fields%B%get_local(vals,i)
END DO
CALL mg_mesh%mesh%save_vertex_vector(vec_vals,plot_file,'dB')
CALL u%delete
CALL v%delete
CALL mop%delete
DEALLOCATE(u,v,mop,vec_vals)
CALL minv%delete(.TRUE.)
DEALLOCATE(minv)
!---Run linear simulation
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
!---Finalize environment
CALL oft_finalize
END PROGRAM MUG_cyl_tearing_lag
! STOP SOURCE
!!
!!\section doc_mug_cyl_tearing_lag_input Input Files
!!
!! The input file `oft_lag.in` matches `oft.in` from \ref doc_mug_cyl_tearing with the addition of the
!! divergence cleaning diffusivity `k_db=5.E3` (scaled to \f$ O(0.1 h V_A) \f$).
!!
! OFT_DOC_INCLUDE: oft_lag.in
!!
!! The solver configuration `oft_in.xml` uses distributed MUMPS direct LU preconditioning (identical to
!! \ref doc_mug_cyl_tearing):
!!
! OFT_DOC_INCLUDE: oft_in.xml
!!
!!\verbatim
!!~$ mpirun -np 16 ./MUG_cyl_tearing_lag oft_lag.in oft_in.xml
!!\endverbatim
!!
!!\section doc_mug_cyl_tearing_lag_results Results
!!
!! Post-processing with `plot_run=T` and `plot_mode.py` produces the mode structure below. On the shared
!! 96-azimuthal smooth O-grid mesh (`order=2`), the growth rate is \f$ \gamma \tau_A = 2.39 \times 10^{-3} \f$
!! and the \f$ m = 1 \f$ harmonic accounts for 99.9% of the variance of \f$ \delta V_z \f$ on the probe ring
!! at \f$ r = 0.42 a \f$ (with maximum azimuthal sideband amplitude about 2% of \f$ m = 1 \f$).
!!
!! \image html MUG_cyl_tearing_lag_ex-Mode.png "Mode structure from MUG_cyl_tearing_lag on the shared 96-azimuthal smooth O-grid mesh at order=2."
