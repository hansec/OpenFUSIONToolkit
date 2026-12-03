!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Regression test driver for anisotropic pressure (CGL/double-adiabatic +
! collisional isotropization) in the 3-D xMHD module on a triply periodic box
! (wavelength lam = 2, wavevector k = pi z_hat). Supports six analytic modes:
!   'par_sound'  - parallel CGL sound wave (gamma_par = 3)
!   'perp_sound' - perpendicular CGL sound wave (gamma_perp = 2, B fixed)
!   'perp_fast'  - perpendicular CGL fast magnetosonic wave
!   'alfven'     - CGL shear Alfven wave with anisotropy-modified speed
!   'firehose'   - firehose instability growing eigenmode
!   'iso_relax'  - spatially uniform collisional isotropization relaxation
!------------------------------------------------------------------------------
MODULE test_aniso_helpers
USE oft_base
USE fem_utils, ONLY: fem_interp
IMPLICIT NONE
TYPE, EXTENDS(fem_interp) :: aniso_scalar_wave
  REAL(r8) :: k_dir(3) = (/0.d0,0.d0,1.d0/)
  REAL(r8) :: r0(3) = (/0.d0,0.d0,0.d0/)
  REAL(r8) :: lam = 2.d0
CONTAINS
  PROCEDURE :: interp => aniso_scalar_wave_interp
END TYPE aniso_scalar_wave
CONTAINS
SUBROUTINE aniso_scalar_wave_interp(self,cell,f,gop,val)
CLASS(aniso_scalar_wave), INTENT(INOUT) :: self
INTEGER(i4), INTENT(IN) :: cell
REAL(r8), INTENT(IN) :: f(:)
REAL(r8), INTENT(IN) :: gop(3,4)
REAL(r8), INTENT(OUT) :: val(:)
REAL(r8) :: pt(3)
pt=self%mesh%log2phys(cell,f)
val(1)=SIN(DOT_PRODUCT(pt-self%r0,self%k_dir)*2.d0*pi/self%lam)
END SUBROUTINE aniso_scalar_wave_interp
END MODULE test_aniso_helpers
!------------------------------------------------------------------------------
PROGRAM test_MUG_aniso
USE oft_base
!---Grid
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
!---Linear algebra
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
USE fem_utils, ONLY: diff_interp
!---Lagrange FE space
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_project, oft_lag_getmop, &
  oft_lag_vproject, oft_lag_vgetmop, oft_lag_rinterp, oft_lag_vrinterp
!---H1 FE space (Grad(H^1) subspace)
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
!---Full H(Curl) FE space
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, hcurl_grad_getmop, &
  oft_hcurl_grad_project, oft_hcurl_grad_gzerop, oft_hcurl_grad_rinterp
!---Physics
USE oft_vector_inits, ONLY: uniform_field
USE diagnostic, ONLY: scal_energy, vec_energy
USE mhd_utils, ONLY: mu0, elec_charge, proton_mass
USE xmhd, ONLY: xmhd_run, xmhd_lin_run, xmhd_plot, xmhd_minlev, xmhd_taxis, &
  xmhd_adv_b, temp_floor, xmhd_sub_fields, xmhd_ML_hcurl, xmhd_ML_H1, &
  xmhd_ML_hcurl_grad, xmhd_ML_H1grad, xmhd_ML_lagrange, xmhd_ML_vlagrange
USE test_phys_helpers, ONLY: alfven_eig, lag_vec_mode_proj
USE test_aniso_helpers, ONLY: aniso_scalar_wave
IMPLICIT NONE
!---Mass matrix solvers
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_matrix), POINTER :: mop => NULL()
!---Local vectors
CLASS(oft_vector), POINTER :: u,v,ones,swave_vec
CLASS(oft_vector), POINTER :: b,be,db,vel,dvel
CLASS(oft_vector), POINTER :: n,dn,temp,dtemp,ta,dta
TYPE(xmhd_sub_fields) :: equil_fields,pert_fields
TYPE(uniform_field) :: b0_field
TYPE(aniso_scalar_wave), TARGET :: swave
TYPE(alfven_eig), TARGET :: vwave
TYPE(oft_lag_rinterp), TARGET :: sfield
TYPE(oft_lag_vrinterp), TARGET :: vfield
TYPE(oft_hcurl_grad_rinterp), TARGET :: bfield
TYPE(diff_interp) :: err_field
TYPE(oft_hcurl_grad_gzerop), TARGET :: hcurl_grad_gzerop
TYPE(multigrid_mesh) :: mg_mesh
!---Scalars and diagnostics
REAL(r8), PARAMETER :: lam = 2.d0
REAL(r8), PARAMETER :: k_dir(3) = (/0.d0,0.d0,1.d0/)
INTEGER(i4) :: io_unit,ierr
REAL(r8) :: m_ion,cp,va2,t_par0,t_perp0,va_eff2,fh2,c_wave
REAL(r8) :: b_dir(3),v_dir(3),db_dir(3)
REAL(r8) :: dn_amp,dt_amp,dta_amp,dv_amp,db_amp
REAL(r8) :: s_norm,v_norm,b_norm,nerr,terr,taerr,verr,berr
REAL(r8) :: bproj(2),vproj(2,3),vol,ta_ratio,t_ratio
LOGICAL :: v_cos
!---Namelist options
INTEGER(i4) :: order = 2
INTEGER(i4) :: minlev = 2
CHARACTER(LEN=16) :: mode = 'par_sound'
LOGICAL :: linear = .FALSE.
LOGICAL :: do_plot = .FALSE.
REAL(r8) :: delta = 1.d-4
REAL(r8) :: n0 = 1.d19
REAL(r8) :: t0 = 1.d1
REAL(r8) :: ta0 = 0.d0
REAL(r8) :: b0 = 0.1d0
REAL(r8) :: te_factor = 1.d0
REAL(r8) :: mu_ion = 2.d0
NAMELIST/test_aniso_options/order,minlev,mode,linear,do_plot,delta,n0,t0,ta0,b0, &
  te_factor,mu_ion
!------------------------------------------------------------------------------
! Initialize environment and read options
!------------------------------------------------------------------------------
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_aniso_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr>0)CALL oft_abort('Error reading test_aniso_options','test_MUG_aniso',__FILE__)
!------------------------------------------------------------------------------
! Compute analytic mode parameters
!------------------------------------------------------------------------------
m_ion=mu_ion*proton_mass
cp=(1.d0+te_factor)*elec_charge/m_ion
va2=(b0**2)/(mu0*m_ion*n0)
t_par0=t0-(2.d0/3.d0)*ta0
t_perp0=t0+(1.d0/3.d0)*ta0
b_dir=(/0.d0,0.d0,1.d0/)
v_dir=(/0.d0,0.d0,0.d0/)
db_dir=(/0.d0,0.d0,0.d0/)
dn_amp=0.d0
dt_amp=0.d0
dta_amp=0.d0
dv_amp=0.d0
db_amp=0.d0
c_wave=0.d0
v_cos=.FALSE.
SELECT CASE(TRIM(mode))
  CASE('par_sound')
    IF(t_par0<=0.d0)CALL oft_abort('Non-positive T_par0','test_MUG_aniso',__FILE__)
    xmhd_adv_b=.FALSE.
    b_dir=(/0.d0,0.d0,1.d0/)
    c_wave=SQRT(3.d0*cp*t_par0)
    dn_amp=delta*n0
    dt_amp=delta*(2.d0/3.d0)*t_par0
    dta_amp=-delta*2.d0*t_par0
    dv_amp=delta*c_wave
    v_dir=(/0.d0,0.d0,1.d0/)
  CASE('perp_sound')
    IF(t_perp0<=0.d0)CALL oft_abort('Non-positive T_perp0','test_MUG_aniso',__FILE__)
    xmhd_adv_b=.FALSE.
    b_dir=(/1.d0,0.d0,0.d0/)
    c_wave=SQRT(2.d0*cp*t_perp0)
    dn_amp=delta*n0
    dt_amp=delta*(2.d0/3.d0)*t_perp0
    dta_amp=delta*t_perp0
    dv_amp=delta*c_wave
    v_dir=(/0.d0,0.d0,1.d0/)
  CASE('perp_fast')
    IF(t_perp0<=0.d0)CALL oft_abort('Non-positive T_perp0','test_MUG_aniso',__FILE__)
    xmhd_adv_b=.TRUE.
    b_dir=(/1.d0,0.d0,0.d0/)
    c_wave=SQRT(va2+2.d0*cp*t_perp0)
    dn_amp=delta*n0
    dt_amp=delta*(2.d0/3.d0)*t_perp0
    dta_amp=delta*t_perp0
    dv_amp=delta*c_wave
    v_dir=(/0.d0,0.d0,1.d0/)
    db_amp=delta*b0
    db_dir=(/1.d0,0.d0,0.d0/)
  CASE('alfven')
    va_eff2=va2+cp*ta0
    IF(va_eff2<=0.d0)CALL oft_abort('Non-positive v_A_eff^2 in alfven mode', &
      'test_MUG_aniso',__FILE__)
    xmhd_adv_b=.TRUE.
    b_dir=(/0.d0,0.d0,1.d0/)
    c_wave=SQRT(va_eff2)
    dv_amp=delta*c_wave
    v_dir=(/1.d0,0.d0,0.d0/)
    db_amp=delta*b0
    db_dir=(/1.d0,0.d0,0.d0/)
  CASE('firehose')
    fh2=-va2-cp*ta0
    IF(fh2<=0.d0)CALL oft_abort('Firehose threshold not exceeded','test_MUG_aniso',__FILE__)
    xmhd_adv_b=.TRUE.
    b_dir=(/0.d0,0.d0,1.d0/)
    c_wave=SQRT(fh2) ! gamma_FH / k
    dv_amp=-delta*c_wave
    v_dir=(/1.d0,0.d0,0.d0/)
    v_cos=.TRUE.
    db_amp=delta*b0
    db_dir=(/1.d0,0.d0,0.d0/)
  CASE('iso_relax')
    IF(ABS(ta0)<=0.d0)CALL oft_abort('iso_relax requires non-zero ta0','test_MUG_aniso',__FILE__)
    xmhd_adv_b=.FALSE.
    b_dir=(/0.d0,0.d0,1.d0/)
  CASE DEFAULT
    CALL oft_abort('Unknown mode in test_aniso_options','test_MUG_aniso',__FILE__)
END SELECT
!------------------------------------------------------------------------------
! Setup grid and FE structures
!------------------------------------------------------------------------------
CALL multigrid_construct(mg_mesh)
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
CALL oft_hcurl_grad_setup(xmhd_ML_hcurl,xmhd_ML_H1,xmhd_ML_hcurl_grad,xmhd_ML_H1grad,minlev)
CALL hcurl_grad_setup_interp(xmhd_ML_hcurl_grad,xmhd_ML_H1)
hcurl_grad_gzerop%ML_hcurl_grad_rep=>xmhd_ML_hcurl_grad
!------------------------------------------------------------------------------
! Project magnetic field B0 and dB in Full H(Curl)
!------------------------------------------------------------------------------
NULLIFY(mop)
CALL hcurl_grad_getmop(xmhd_ML_hcurl_grad%current_level,mop,"none")
CALL create_cg_solver(minv)
minv%A=>mop
minv%its=-3
minv%atol=1.d-12
CALL create_diag_pre(minv%pre)
CALL xmhd_ML_hcurl_grad%vec_create(u)
CALL xmhd_ML_hcurl_grad%vec_create(v)
CALL xmhd_ML_hcurl_grad%vec_create(b)
CALL xmhd_ML_hcurl_grad%vec_create(be)
CALL xmhd_ML_hcurl_grad%vec_create(db)
!---Uniform equilibrium B0
b0_field%val=b_dir
CALL oft_hcurl_grad_project(xmhd_ML_hcurl_grad%current_level,b0_field,v)
CALL hcurl_grad_gzerop%apply(v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL be%add(0.d0,1.d0,u)
CALL b%add(0.d0,b0,be)
!---Perturbed magnetic field dB
IF(ABS(db_amp)>0.d0)THEN
  vwave%mesh=>mg_mesh%mesh
  vwave%k_dir=k_dir
  vwave%lam=lam
  vwave%r0=0.d0
  vwave%v_dir=db_dir
  CALL oft_hcurl_grad_project(xmhd_ML_hcurl_grad%current_level,vwave,v)
  CALL hcurl_grad_gzerop%apply(v)
  CALL u%set(0.d0)
  CALL minv%apply(u,v)
  CALL db%add(0.d0,db_amp,u)
ELSE
  CALL db%set(0.d0)
END IF
CALL u%delete
CALL v%delete
CALL mop%delete
DEALLOCATE(u,v,mop)
CALL minv%pre%delete
CALL minv%delete
DEALLOCATE(minv)
!------------------------------------------------------------------------------
! Project scalar wave sin(k z) and initialize n, T, Ta
!------------------------------------------------------------------------------
NULLIFY(mop)
CALL oft_lag_getmop(xmhd_ML_lagrange%current_level,mop,"none")
CALL create_cg_solver(minv)
minv%A=>mop
minv%its=-3
minv%atol=1.d-12
CALL create_diag_pre(minv%pre)
CALL xmhd_ML_lagrange%vec_create(u)
CALL xmhd_ML_lagrange%vec_create(v)
CALL xmhd_ML_lagrange%vec_create(ones)
CALL xmhd_ML_lagrange%vec_create(swave_vec)
CALL xmhd_ML_lagrange%vec_create(n)
CALL xmhd_ML_lagrange%vec_create(dn)
CALL xmhd_ML_lagrange%vec_create(temp)
CALL xmhd_ML_lagrange%vec_create(dtemp)
CALL xmhd_ML_lagrange%vec_create(ta)
CALL xmhd_ML_lagrange%vec_create(dta)
!---Project sin(k z)
swave%mesh=>mg_mesh%mesh
swave%k_dir=k_dir
swave%lam=lam
swave%r0=0.d0
CALL oft_lag_project(xmhd_ML_lagrange%current_level,swave,v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL swave_vec%add(0.d0,1.d0,u)
!---Set equilibrium and perturbed scalar fields
CALL ones%set(1.d0)
CALL n%set(n0)
CALL temp%set(t0)
CALL dn%add(0.d0,dn_amp,swave_vec)
CALL dtemp%add(0.d0,dt_amp,swave_vec)
IF(TRIM(mode)=='iso_relax')THEN
  IF(linear)THEN
    ! In linear relaxation, evolve dTa about an isotropic background Ta0 = 0
    CALL ta%set(0.d0)
    CALL dta%set(ta0)
  ELSE
    CALL ta%set(ta0)
    CALL dta%set(0.d0)
  END IF
ELSE
  CALL ta%set(ta0)
  CALL dta%add(0.d0,dta_amp,swave_vec)
END IF
CALL u%delete
CALL v%delete
CALL mop%delete
DEALLOCATE(u,v,mop)
CALL minv%pre%delete
CALL minv%delete
DEALLOCATE(minv)
!------------------------------------------------------------------------------
! Project velocity perturbation dV in Vector Lagrange
!------------------------------------------------------------------------------
NULLIFY(mop)
CALL oft_lag_vgetmop(xmhd_ML_vlagrange%current_level,mop,"none")
CALL create_cg_solver(minv)
minv%A=>mop
minv%its=-3
minv%atol=1.d-12
CALL create_diag_pre(minv%pre)
CALL xmhd_ML_vlagrange%vec_create(u)
CALL xmhd_ML_vlagrange%vec_create(v)
CALL xmhd_ML_vlagrange%vec_create(vel)
CALL xmhd_ML_vlagrange%vec_create(dvel)
CALL vel%set(0.d0)
IF(ABS(dv_amp)>0.d0)THEN
  vwave%mesh=>mg_mesh%mesh
  vwave%k_dir=k_dir
  vwave%lam=lam
  vwave%v_dir=v_dir
  vwave%r0=0.d0
  IF(v_cos)vwave%r0=-k_dir*lam/4.d0 ! Quarter wavelength shift gives cos(k z)
  CALL oft_lag_vproject(xmhd_ML_lagrange%current_level,vwave,v)
  CALL u%set(0.d0)
  CALL minv%apply(u,v)
  CALL dvel%add(0.d0,dv_amp,u)
ELSE
  CALL dvel%set(0.d0)
END IF
CALL u%delete
CALL v%delete
CALL mop%delete
DEALLOCATE(u,v,mop)
CALL minv%pre%delete
CALL minv%delete
DEALLOCATE(minv)
!------------------------------------------------------------------------------
! Run xMHD simulation
!------------------------------------------------------------------------------
xmhd_minlev=minlev
xmhd_taxis=2
temp_floor=-1.d0
oft_env%pm=.FALSE.
IF(linear)THEN
  equil_fields%B=>b
  equil_fields%V=>vel
  equil_fields%Ne=>n
  equil_fields%Ti=>temp
  equil_fields%Ta=>ta
  pert_fields%B=>db
  pert_fields%V=>dvel
  pert_fields%Ne=>dn
  pert_fields%Ti=>dtemp
  pert_fields%Ta=>dta
  CALL xmhd_lin_run(equil_fields,pert_fields)
  IF(TRIM(mode)=='iso_relax')THEN
    CALL ta%add(1.d0,1.d0,dta)
    CALL temp%add(1.d0,1.d0,dtemp)
  END IF
ELSE
  CALL b%add(1.d0,1.d0,db)
  CALL vel%add(1.d0,1.d0,dvel)
  CALL n%add(1.d0,1.d0,dn)
  CALL temp%add(1.d0,1.d0,dtemp)
  CALL ta%add(1.d0,1.d0,dta)
  equil_fields%B=>b
  equil_fields%V=>vel
  equil_fields%Ne=>n
  equil_fields%Ti=>temp
  equil_fields%Ta=>ta
  CALL xmhd_run(equil_fields)
  ! Extract final perturbations relative to initial equilibrium
  CALL db%add(0.d0,1.d0,b,-b0,be)
  CALL dvel%add(0.d0,1.d0,vel)
  CALL dn%add(0.d0,1.d0,n,-n0,ones)
  CALL dtemp%add(0.d0,1.d0,temp,-t0,ones)
  CALL dta%add(0.d0,1.d0,ta,-ta0,ones)
END IF
!------------------------------------------------------------------------------
! Evaluate errors / diagnostics and write aniso.results
!------------------------------------------------------------------------------
SELECT CASE(TRIM(mode))
  CASE('par_sound','perp_sound','perp_fast')
    swave%r0=0.d0
    s_norm=scal_energy(mg_mesh%mesh,swave,order*2)
    err_field%dim=1
    err_field%a=>swave
    err_field%b=>sfield
    ! Density perturbation
    CALL dn%scale(1.d0/dn_amp)
    sfield%u=>dn
    CALL sfield%setup(xmhd_ML_lagrange%current_level)
    nerr=SQRT(scal_energy(mg_mesh%mesh,err_field,order*2)/s_norm)
    ! Temperature perturbation
    CALL dtemp%scale(1.d0/dt_amp)
    sfield%u=>dtemp
    CALL sfield%setup(xmhd_ML_lagrange%current_level)
    terr=SQRT(scal_energy(mg_mesh%mesh,err_field,order*2)/s_norm)
    ! Temperature anisotropy perturbation
    CALL dta%scale(1.d0/dta_amp)
    sfield%u=>dta
    CALL sfield%setup(xmhd_ML_lagrange%current_level)
    taerr=SQRT(scal_energy(mg_mesh%mesh,err_field,order*2)/s_norm)
    ! Velocity perturbation
    vwave%mesh=>mg_mesh%mesh
    vwave%k_dir=k_dir
    vwave%lam=lam
    vwave%r0=0.d0
    vwave%v_dir=v_dir
    v_norm=vec_energy(mg_mesh%mesh,vwave,order*2)
    err_field%dim=3
    err_field%a=>vwave
    err_field%b=>vfield
    CALL dvel%scale(1.d0/dv_amp)
    vfield%u=>dvel
    CALL vfield%setup(xmhd_ML_lagrange%current_level)
    verr=SQRT(vec_energy(mg_mesh%mesh,err_field,order*2)/v_norm)
    ! Magnetic field perturbation (fast wave only)
    IF(TRIM(mode)=='perp_fast')THEN
      vwave%v_dir=db_dir
      b_norm=vec_energy(mg_mesh%mesh,vwave,order*2)
      err_field%dim=3
      err_field%a=>vwave
      err_field%b=>bfield
      CALL db%scale(1.d0/db_amp)
      bfield%u=>db
      CALL bfield%setup(xmhd_ML_hcurl_grad%current_level)
      berr=SQRT(vec_energy(mg_mesh%mesh,err_field,order*2)/b_norm)
    END IF
    IF(oft_env%head_proc)THEN
      OPEN(NEWUNIT=io_unit,FILE='aniso.results')
      WRITE(io_unit,*)nerr
      WRITE(io_unit,*)terr
      WRITE(io_unit,*)taerr
      WRITE(io_unit,*)verr
      IF(TRIM(mode)=='perp_fast')WRITE(io_unit,*)berr
      CLOSE(io_unit)
    END IF
  CASE('alfven')
    ! Advanced one half period: wave flips sign to -sin(k z)
    vwave%mesh=>mg_mesh%mesh
    vwave%k_dir=k_dir
    vwave%lam=lam
    vwave%r0=0.d0
    vwave%v_dir=db_dir
    b_norm=vec_energy(mg_mesh%mesh,vwave,order*2)
    err_field%dim=3
    err_field%a=>vwave
    err_field%b=>bfield
    CALL db%scale(-1.d0/db_amp)
    bfield%u=>db
    CALL bfield%setup(xmhd_ML_hcurl_grad%current_level)
    berr=SQRT(vec_energy(mg_mesh%mesh,err_field,order*2)/b_norm)
    ! Velocity
    vwave%v_dir=v_dir
    v_norm=vec_energy(mg_mesh%mesh,vwave,order*2)
    err_field%dim=3
    err_field%a=>vwave
    err_field%b=>vfield
    CALL dvel%scale(-1.d0/dv_amp)
    vfield%u=>dvel
    CALL vfield%setup(xmhd_ML_lagrange%current_level)
    verr=SQRT(vec_energy(mg_mesh%mesh,err_field,order*2)/v_norm)
    IF(oft_env%head_proc)THEN
      OPEN(NEWUNIT=io_unit,FILE='aniso.results')
      WRITE(io_unit,*)berr
      WRITE(io_unit,*)verr
      CLOSE(io_unit)
    END IF
  CASE('firehose')
    ! Project normalized dB_x onto sin(k z) and cos(k z)
    CALL xmhd_ML_hcurl_grad%vec_create(v)
    CALL db%scale(1.d0/(delta*b0))
    vwave%mesh=>mg_mesh%mesh
    vwave%k_dir=k_dir
    vwave%lam=lam
    vwave%v_dir=db_dir
    vwave%r0=0.d0
    CALL oft_hcurl_grad_project(xmhd_ML_hcurl_grad%current_level,vwave,v)
    bproj(1)=db%dot(v)/vec_energy(mg_mesh%mesh,vwave,order*2)
    vwave%r0=-k_dir*lam/4.d0
    CALL oft_hcurl_grad_project(xmhd_ML_hcurl_grad%current_level,vwave,v)
    bproj(2)=db%dot(v)/vec_energy(mg_mesh%mesh,vwave,order*2)
    CALL v%delete
    DEALLOCATE(v)
    ! Project normalized dV_x onto sin(k z) and cos(k z)
    CALL dvel%scale(1.d0/(delta*c_wave))
    CALL lag_vec_mode_proj(xmhd_ML_lagrange%current_level,mg_mesh%mesh,dvel, &
      k_dir,lam,order*2,vproj)
    IF(oft_env%head_proc)THEN
      OPEN(NEWUNIT=io_unit,FILE='aniso.results')
      WRITE(io_unit,*)bproj(1),bproj(2)
      WRITE(io_unit,*)vproj(1,1),vproj(2,1)
      CLOSE(io_unit)
    END IF
  CASE('iso_relax')
    ! Compute volume-averaged Ta/Ta0 and T/T0 using scalar Lagrange mass matrix
    NULLIFY(mop)
    CALL oft_lag_getmop(xmhd_ML_lagrange%current_level,mop,"none")
    CALL xmhd_ML_lagrange%vec_create(v)
    CALL mop%apply(ones,v)
    vol=ones%dot(v)
    ta_ratio=(ta%dot(v)/vol)/ta0
    t_ratio=(temp%dot(v)/vol)/t0
    CALL v%delete
    CALL mop%delete
    DEALLOCATE(v,mop)
    IF(oft_env%head_proc)THEN
      OPEN(NEWUNIT=io_unit,FILE='aniso.results')
      WRITE(io_unit,*)ta_ratio
      WRITE(io_unit,*)t_ratio
      CLOSE(io_unit)
    END IF
END SELECT
!------------------------------------------------------------------------------
! Optional XDMF plotting check
!------------------------------------------------------------------------------
IF(do_plot)CALL xmhd_plot
!---Finalize environment
CALL oft_finalize
END PROGRAM test_MUG_aniso
