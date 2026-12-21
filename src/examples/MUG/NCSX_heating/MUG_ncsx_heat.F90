!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
!!MUG Example: NCSX Heating    {#doc_mug_ncsx_ex}
!!============================
!!
!![TOC]
!!
!! This example demonstrates the use of \ref doc_mhd_main "MUG" to model heating of a plasma in the
!! 3D geometry of NCSX, starting from the vacuum magnetic field computed in \ref doc_marklin_ncsx_ex.
!! It illustrates: 1) Simulation of a single field period using rotational periodicity, 2) Initialization
!! from a vacuum field in a multiply connected region, and 3) Addition of a source term, uniform heating in this
!! case, using a \ref xmhd::oft_xmhd_driver "driver" object.
!!
!! The dynamics are strongly damped, using an artificially large ion mass and viscosity, so that the plasma
!! remains close to force balance as the pressure increases.
!!
!!\section doc_mug_ncsx_ex_code Code Walk Through
!!
!! The code consists of a module, which defines the heating source, and the main program.
!!
!!\subsection doc_mug_ncsx_ex_code_helper Heating source
!!
!! MUG does not have a built-in volumetric heating term, so one is added using an implementation of the abstract
!! \ref xmhd::oft_xmhd_driver "oft_xmhd_driver" class. During each time step the driver is called to modify the source
!! vector for the nonlinear solve. For a power density \f$ Q \f$ the source in the temperature equation is
!! \f[ \frac{\partial T}{\partial t} = \frac{(\gamma - 1) Q}{(1 + f_{T_e}) n k}, \f]
!! where \f$ f_{T_e} = T_e / T_i = 1 \f$ (see \ref doc_mug_xmhd_eqns_temp1), so the heating is shared
!! equally by the ions and electrons. The density is taken from the start of the time step.
! START SOURCE
MODULE ncsx_heating
USE oft_base
USE oft_la_base, ONLY: oft_vector
USE fem_base, ONLY: oft_afem_type
USE oft_lag_operators, ONLY: oft_lag_rinterp, oft_lag_project
USE mhd_utils, ONLY: elec_charge
USE xmhd, ONLY: oft_xmhd_driver, xmhd_ML_lagrange, den_scale, temp_scale
IMPLICIT NONE
!------------------------------------------------------------------------------
! Interpolation object for the temperature source, using the density in the parent class
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_lag_rinterp) :: heat_interp
  REAL(r8) :: power_dens = 0.d0 ! Heating power density [W/m^3]
CONTAINS
  PROCEDURE :: interp => heat_interp_apply
END TYPE heat_interp
!------------------------------------------------------------------------------
! Driver object for uniform heating
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_xmhd_driver) :: heat_driver
  LOGICAL :: fixed_temp = .TRUE. ! Temperature is fixed on the boundary?
  REAL(r8) :: power_dens = 0.d0 ! Heating power density [W/m^3]
CONTAINS
  PROCEDURE :: apply => heat_driver_apply
END TYPE heat_driver
REAL(r8), PARAMETER :: gamma = 5.d0/3.d0 ! Ratio of specific heats used by MUG
REAL(r8), PARAMETER :: te_factor = 1.d0 ! Ratio of electron to ion temperature (default in MUG)
CONTAINS
! Evaluate the temperature source [eV/s]
SUBROUTINE heat_interp_apply(self,cell,f,gop,val)
CLASS(heat_interp), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: dens(1)
CALL self%oft_lag_rinterp%interp(cell,f,gop,dens)
val=(gamma-1.d0)*self%power_dens/((1.d0+te_factor)*dens(1)*elec_charge)
END SUBROUTINE heat_interp_apply
!!
!! The driver projects this source onto the temperature basis functions and adds it to the source vector `v`. MUG
!! stores the density and temperature (blocks 6 and 7 of the solution vector) in scaled units, which must be
!! accounted for. If the temperature is fixed on the boundary then the corresponding rows of `v` contain the
!! boundary values and must not be modified.
! Add heating to the source vector for the current time step
SUBROUTINE heat_driver_apply(self,up,u,v,t,dt)
CLASS(heat_driver), INTENT(inout) :: self
CLASS(oft_vector), INTENT(inout) :: up ! Solution at start of time step
CLASS(oft_vector), INTENT(inout) :: u ! Initial guess for solution
CLASS(oft_vector), INTENT(inout) :: v ! Source vector for non-linear solve
REAL(r8), INTENT(in) :: t
REAL(r8), INTENT(in) :: dt
INTEGER(i4) :: i
REAL(r8), POINTER, DIMENSION(:) :: source_vals,v_vals
CLASS(oft_vector), POINTER :: dens,source
CLASS(oft_afem_type), POINTER :: lag_rep
TYPE(heat_interp) :: source_field
lag_rep=>xmhd_ML_lagrange%current_level
NULLIFY(source_vals,v_vals)
!---Project source using density from start of time step
CALL xmhd_ML_lagrange%vec_create(dens)
CALL xmhd_ML_lagrange%vec_create(source)
CALL up%get_local(v_vals,6)
CALL dens%restore_local(v_vals*den_scale)
source_field%u=>dens
source_field%power_dens=self%power_dens
CALL source_field%setup(lag_rep)
CALL oft_lag_project(lag_rep,source_field,source)
!---Add to temperature equation
CALL source%get_local(source_vals)
CALL v%get_local(v_vals,7)
DO i=1,lag_rep%ne
  IF(self%fixed_temp.AND.lag_rep%global%gbe(i))CYCLE
  v_vals(i)=v_vals(i)+dt*source_vals(i)/temp_scale
END DO
CALL v%restore_local(v_vals,7)
!---Clean up
CALL source_field%delete()
CALL dens%delete()
CALL source%delete()
DEALLOCATE(dens,source,source_vals,v_vals)
END SUBROUTINE heat_driver_apply
END MODULE ncsx_heating
!!\subsection doc_mug_ncsx_ex_code_inc Main program
!! The main program begins with the required modules and definition of the local variables. See
!! \ref doc_mug_sph_ex2 for a more detailed description of the structure of a MUG program.
PROGRAM MUG_ncsx_heat
!---Runtime
USE oft_base
!---Grid
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
!---Linear algebra
USE oft_la_base, ONLY: oft_vector
!---Lagrange FE space
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp
!---H1 FE space (Grad(H^1) subspace)
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
!---Full H(Curl) FE space
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, oft_hcurl_grad_rinterp, &
  oft_hcurl_grad_dinterp, hcurl_grad_jump_error
!---Physics
USE diagnostic, ONLY: scal_int, scal_energy, vec_energy
USE taylor, ONLY: taylor_vacuum, oft_taylor_ifield
USE xmhd, ONLY: xmhd_run, xmhd_plot, xmhd_taxis, den_scale, xmhd_minlev, &
  den_floor, temp_floor, xmhd_sub_fields, xmhd_ML_hcurl, &
  xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, xmhd_ML_lagrange, xmhd_ML_vlagrange
USE ncsx_heating, ONLY: heat_driver
IMPLICIT NONE
!---Local variables
INTEGER(i4) :: ierr,io_unit
REAL(r8) :: volume,b_energy,div_error,jump_error
CLASS(oft_vector), POINTER :: ones
TYPE(xmhd_sub_fields) :: ic_fields
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_taylor_ifield) :: vac_field
TYPE(oft_lag_rinterp) :: ones_interp
TYPE(oft_hcurl_grad_rinterp) :: b_interp
TYPE(oft_hcurl_grad_dinterp) :: div_interp
TYPE(heat_driver) :: heating
REAL(r8), PARAMETER :: hcpc(3,1) = RESHAPE([0.d0,1.5d0,0.d0],[3,1]) ! Center of jump plane
REAL(r8), PARAMETER :: hcpv(3,1) = RESHAPE([0.d0,0.d0,0.4d0],[3,1]) ! Normal of jump plane (length is 1/radius)
!---Runtime options
INTEGER(i4) :: order = 2 ! Order of FE representation
INTEGER(i4) :: minlev = -1 ! Lowest level for multi-level preconditioner (negative for single level)
INTEGER(i4) :: nfp = 3 ! Number of field periods in the full device
REAL(r8) :: flux = 0.5d0 ! Toroidal flux [Wb]
REAL(r8) :: p_heat = 1.d5 ! Heating power in the full device [W]
REAL(r8) :: n0 = 5.d19 ! Initial density [m^-3]
REAL(r8) :: t0 = 10.d0 ! Initial temperature [eV]
LOGICAL :: fixed_temp = .TRUE. ! Fixed boundary temperature? Must be consistent with `tbc` in `xmhd_options`
LOGICAL :: init_only = .FALSE. ! Stop after computing the initial magnetic field?
LOGICAL :: plot_run = .FALSE. ! Run post-processing instead of simulation?
LOGICAL :: pm = .FALSE. ! Print solver progress?
NAMELIST/ncsx_heat_options/order,minlev,nfp,flux,p_heat,n0,t0,fixed_temp,init_only,plot_run,pm
!!\subsection doc_mug_ncsx_ex_code_setup Mesh and finite element setup
!!
!! The mesh contains a single field period of NCSX and is periodic by rotation about the x-axis. The boundary
!! conditions linking the two ends of the field period are applied automatically, using the periodicity
!! information in the mesh file, when `ref_periodic=T` is set in the `native_mesh_options` input group.
!!
!! The setup of the finite element spaces is the same as in other MUG examples.
CALL oft_init
!---Read in options
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,ncsx_heat_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr<0)CALL oft_abort('No "ncsx_heat_options" found in input file.','MUG_ncsx_heat',__FILE__)
IF(ierr>0)CALL oft_abort('Error parsing "ncsx_heat_options" in input file.','MUG_ncsx_heat',__FILE__)
!---Setup grid
CALL multigrid_construct(mg_mesh)
IF(.NOT.mg_mesh%mesh%periodic%revolved)CALL oft_abort('Mesh is not rotationally periodic', &
  'MUG_ncsx_heat',__FILE__)
IF((minlev/=-1).AND.(oft_env%nprocs>1).AND.(minlev<=mg_mesh%nbase))CALL oft_abort( &
  'Base transfer not supported for xMHD (minlev must be > nbase with MPI)','MUG_ncsx_heat',__FILE__)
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
!!\subsection doc_mug_ncsx_ex_code_plot Perform post-processing
!!
!! As in other examples, \ref xmhd::xmhd_plot "xmhd_plot" is used to generate plot files once a simulation has completed.
IF(plot_run)THEN
  CALL xmhd_plot
  CALL oft_finalize
END IF
!!\subsection doc_mug_ncsx_ex_code_ic Computing initial conditions
!!
!! The initial magnetic field is the vacuum field in the region, which is computed using
!! \ref taylor::taylor_vacuum "taylor_vacuum". This is the same calculation used in \ref doc_marklin_ncsx_ex, including the
!! location of the jump plane. The result has unit toroidal flux, so it is multiplied by the desired flux. This field
!! is tangent to the boundary and curl free, so no further modification is needed for use with the
!! perfectly-conducting boundary condition (`bbc='bc'`) in MUG.
oft_env%pm=pm
CALL vac_field%setup(1,hcpc,hcpv,ML_hcurl=xmhd_ML_hcurl,ML_h1=xmhd_ML_H1,ML_hcurl_grad=xmhd_ML_hcurl_grad, &
  ML_h1grad=xmhd_ML_H1grad,ML_lagrange=xmhd_ML_lagrange)
CALL taylor_vacuum(vac_field)
CALL xmhd_ML_hcurl_grad%vec_create(ic_fields%B)
CALL ic_fields%B%add(0.d0,flux,vac_field%hvac(1)%f)
CALL vac_field%delete()
!! The plasma initially has uniform density and temperature, and is at rest. Lower bounds
!! (\ref xmhd::den_floor "den_floor", \ref xmhd::temp_floor "temp_floor") are also set to protect against
!! unphysical values.
!---Velocity
CALL xmhd_ML_vlagrange%vec_create(ic_fields%V)
!---Density
CALL xmhd_ML_lagrange%vec_create(ic_fields%Ne)
CALL ic_fields%Ne%set(n0)
den_scale = n0
den_floor = n0*1.d-2
!---Temperature
CALL xmhd_ML_lagrange%vec_create(ic_fields%Ti)
CALL ic_fields%Ti%set(t0)
temp_floor = t0*1.d-2
!!\subsection doc_mug_ncsx_ex_code_heat Heating power and checks
!!
!! The heating power is specified for the full device, so the power density is computed from the volume of the
!! mesh and the number of field periods. A summary of the initial state is also reported. The field energy should match
!! the value from \ref doc_marklin_ncsx_ex, scaled by the square of the flux, for the same element order. The divergence and the
!! change in the normal field across faces, including the periodic faces, should be small.
!---Compute volume of field period
CALL xmhd_ML_lagrange%vec_create(ones)
CALL ones%set(1.d0)
ones_interp%u=>ones
CALL ones_interp%setup(xmhd_ML_lagrange%current_level)
volume=scal_int(mg_mesh%mesh,ones_interp,2*order+2)
CALL ones_interp%delete()
CALL ones%delete()
DEALLOCATE(ones)
heating%power_dens=p_heat/(REAL(nfp,r8)*volume)
heating%fixed_temp=fixed_temp
heating%rst_warn=.FALSE. ! No data needs to be saved for restart
!---Check initial field
b_interp%u=>ic_fields%B
CALL b_interp%setup(xmhd_ML_hcurl_grad%current_level)
b_energy=vec_energy(mg_mesh%mesh,b_interp,2*order+2)
CALL b_interp%delete()
div_interp%u=>ic_fields%B
CALL div_interp%setup(xmhd_ML_hcurl_grad%current_level)
div_error=scal_energy(mg_mesh%mesh,div_interp,2*order+2)
CALL div_interp%delete()
jump_error=hcurl_grad_jump_error(xmhd_ML_hcurl_grad%current_level,ic_fields%B,2*order+2)
IF(oft_env%head_proc)THEN
  WRITE(*,*)
  WRITE(*,'(A)')'Initial state for one field period:'
  WRITE(*,'(2X,A,ES13.5)')'Volume [m^3]            = ',volume
  WRITE(*,'(2X,A,ES13.5)')'Toroidal flux [Wb]      = ',flux
  WRITE(*,'(2X,A,ES13.5)')'int(B^2) [T^2 m^3]      = ',b_energy
  WRITE(*,'(2X,A,ES13.5)')'int(B^2)/flux^2         = ',b_energy/flux**2
  WRITE(*,'(2X,A,ES13.5)')'RMS B [T]               = ',SQRT(b_energy/volume)
  WRITE(*,'(2X,A,ES13.5)')'RMS div(B) [T/m]        = ',SQRT(div_error/volume)
  WRITE(*,'(2X,A,ES13.5)')'Normal jump error       = ',jump_error
  WRITE(*,'(2X,A,ES13.5)')'Heating density [W/m^3] = ',heating%power_dens
  WRITE(*,'(2X,A,ES13.5)')'Heating power [W]       = ',heating%power_dens*volume
END IF
IF(init_only)CALL oft_finalize
!!\subsection doc_mug_ncsx_ex_code_run Run Simulation
!!
!! Finally, the simulation is run using \ref xmhd::xmhd_run "xmhd_run", with the heating object passed as the `driver` argument.
!! The symmetry axis, used to compute the toroidal flux and current recorded in the history file, is set
!! to the x-axis.
xmhd_taxis=1
xmhd_minlev=minlev
CALL xmhd_run(ic_fields,driver=heating)
!---Finalize enviroment
CALL oft_finalize
END PROGRAM MUG_ncsx_heat
! STOP SOURCE
!!
!!\section doc_mug_ncsx_ex_input Input file
!!
!! Below is an input file which can be used with this example. It takes a small number of short time steps to test the setup.
!! Many more steps, and a larger time step, are required to follow the heating of the plasma.
!!
! OFT_DOC_INCLUDE: oft.in
!!
!! Some of the parameters require additional explanation:
!!  - The viscosity is a kinematic viscosity, so it can be set directly in m^2/s.
!!  - The thermal diffusivities are defined by the heat flux \f$ q = -n k \chi \cdot \nabla T \f$ for each species. The
!!    temperature therefore diffuses with an effective coefficient of \f$ (\gamma - 1) \chi = 2 \chi / 3 \f$, see
!!    \ref doc_mug_xmhd_eqns_temp1.
!!  - The solver tolerances are absolute, using fields scaled by the characteristic values described in
!!    \ref doc_mug_xmhd_eqns_conv. As the contribution of heating to the residual in a single time step is small in these
!!    units, \f$ \approx 10^{-7} \f$ for 1 MW and a time step of 1 \f$ \mu s \f$, smaller tolerances are used than in other
!!    examples.
!!  - Heating is not applied on the boundary when the temperature is fixed there, which must be specified by
!!    setting `fixed_temp` to be consistent with `tbc`.
!!
!!\subsection doc_mug_ncsx_ex_input_solver Solver specification
!!
!! The preconditioner is a fixed number of GMRES iterations, preconditioned by an overlapping Schwarz method with blocks
!! defined by cells of the mesh (`overlap_mode=cell`). With `overlap=0` each block contains all unknowns of its cells, so
!! neighboring blocks share the unknowns on their common faces, edges and points. The number of blocks is set by
!! `xmhd_nparts` in the input file, which is divided across the MPI tasks, so it must be at least the number of tasks.
!! Setting `nlocal=-3` splits each block into three, for the magnetic field, the velocity, and the density and temperature,
!! which are each factored exactly (`lu`). This reduces the size of the factorizations, at the cost of ignoring the
!! coupling between fields within a block.
!!
! OFT_DOC_INCLUDE: oft_in.xml
!!
!! The example is run by passing both files to the executable.
!!
!!\verbatim
!!~$ ./MUG_ncsx_heat oft.in oft_in.xml
!!\endverbatim
!!
!! To run with MPI, `nlevels=2` must be set in the `mesh_options` group, which adds a level that is distributed
!! across the MPI tasks without refining the mesh. For example, on four tasks
!!
!!\verbatim
!!~$ mpiexec -n 4 ./MUG_ncsx_heat oft.in oft_in.xml
!!\endverbatim
!!
!!\section doc_mug_ncsx_ex_post Post-Processing options
!!
!! As in \ref doc_mug_sph_ex2_post, global quantities are written to the history file `xmhd.hist` during the run and
!! plot files can be created by setting `plot_run=T` and running the example again. All values correspond to the
!! modeled field period, which is one third of the full device.
!!
!! \note The mesh coordinates are a cyclic permutation of the device coordinates, \f$ (x,y,z) = (Z,X,Y) \f$, as
!! rotational periodicity must be about the x-axis.
!!
!!\section doc_mug_ncsx_ex_mesh Mesh Creation
!!
!! The mesh file `NCSX_period.h5` is shared with \ref doc_marklin_ncsx_ex. It is generated using the `NCSX_mesh.py` script in
!! the directory for that example.
