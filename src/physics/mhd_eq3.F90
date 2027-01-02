!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file mhd_eq3.F90
!
!> Module for 3D non-nested MHD equilibrium relaxation with a mixed conforming/Lagrange basis set.
!!
!! Solves the single- or two-temperature extended MHD equations (continuity, momentum,
!! induction with resistive/Hall/electron-inertia Ohm's law, and temperature) using
!! H(Curl) + Grad(H^1) elements for the magnetic field and Lagrange elements for all other
!! fields. The full system of equations is defined by the nonlinear residual
!! (@ref xmhd::xmhd_errmatrix_apply "xmhd_errmatrix_apply") and is documented in
!! \ref doc_mug_xmhd_eqns.
!!
!! Runtime options are available when using the driver (@ref xmhd::xmhd_run "xmhd_run")
!! and post-processing (@ref xmhd::xmhd_plot "xmhd_plot") routines, see their documentation
!! for available options.
!!
!! The nonlinear residual and the Jacobian share their pointwise physics between two
!! implementations (@ref xmhd::xmhd_resid_qp "xmhd_resid_qp", @ref xmhd::xmhd_jac_qp "xmhd_jac_qp"):
!! direct evaluation of the basis functions at every quadrature point (`xmhd_qcache=0`) and
!! the quadrature-point cache of \ref fem_quad_cache (`xmhd_qcache=1`, default). Local Jacobian
!! matrices are formed with batched BLAS `dgemm` calls inside OpenMP parallel regions, so the
!! BLAS must run single-threaded there (see the note in @ref xmhd::xmhd_read_settings
!! "xmhd_read_settings").
!!
!! @note Electron mass is artificially enhanced by a factor using @ref xmhd::me_factor
!! "me_factor"
!!
!! @authors Chris Hansen
!! @date September 2013
!! @ingroup doxy_oft_physics
!------------------------------------------------------------------------------
MODULE mhd_eq3
#define XMHD_ITCACHE 10
#if !defined(XMHD_RST_LEN)
#define XMHD_RST_LEN 5
#endif
USE oft_base
USE oft_sort, ONLY: search_array
USE oft_io, ONLY: hdf5_create_file, hdf5_read, hdf5_write, oft_file_exist, &
  hdf5_field_exist, oft_bin_file, xdmf_plot_file, hdf5_file, hdf5_open_file, hdf5_close_file
USE oft_quadrature
USE oft_mesh_type, ONLY: oft_mesh, cell_is_curved
USE oft_hexmesh_type, ONLY: hex_grid_forient
USE oft_lag_poly, ONLY: lag_1d
USE multigrid, ONLY: multigrid_mesh, multigrid_level, multigrid_base_pushcc
!---
USE oft_la_base, ONLY: oft_vector, oft_vector_ptr, map_list, vector_extrapolate, &
  oft_matrix, oft_matrix_ptr, oft_graph, oft_graph_ptr, oft_local_mat, &
  OFT_ACCESS_ACCUMULATE, OFT_ACCESS_READ, OFT_ACCESS_WRITE
USE oft_deriv_matrices, ONLY: oft_mf_matrix, oft_noop_matrix
USE oft_native_la, ONLY: oft_native_matrix, oft_native_submatrix, native_matrix_cast
USE oft_solver_base, ONLY: oft_solver
USE oft_native_solvers, ONLY: oft_nksolver, oft_native_gmres_solver
USE oft_la_utils, ONLY: create_vector, create_matrix, combine_matrices
USE oft_solver_utils, ONLY: create_mlpre, create_solver_xml, &
  create_cg_solver, create_diag_pre
!---
USE fem_base, ONLY: fem_max_levels, fem_common_linkage, oft_fem_type, oft_ml_fem_type
USE fem_composite, ONLY: oft_fem_comp_type, oft_ml_fem_comp_type, oft_ml_fe_comp_vecspace, &
  fem_comp_mat_create_rect
USE fem_quad_cache, ONLY: fem_cell_shared_flags, oft_qcache_geom, oft_fem_qcache, qcache_val, qcache_grad, &
  qcache_curl, fem_qcache_interp_cell, fem_qcache_accum_cell, fem_qcache_interp_cell_both, &
  fem_qcache_accum_cell_both, fem_qcache_accum_mat, fem_qcache_use_hex_sf, fem_qcache_work_size, &
  fem_qcache_cell_rows, fem_qcache_eval_cell
USE fem_utils, ONLY: fem_avg_bcc, fem_interp, cc_interp, cross_interp, &
  tensor_dot_interp, fem_partition, fem_dirichlet_diag, fem_dirichlet_vec, &
  fem_map_flag
USE fem_cell_overlap, ONLY: oft_fem_cell_overlap
USE oft_lag_basis, ONLY: oft_lag_eval_all, oft_3D_lagrange_cast, &
  oft_lag_geval_all, oft_scalar_fem, lagrange_vector_unpack, lagrange_vector_repack, &
  lagrange_vector_packrows, lagrange_vector_packcols, lagrange_vector_transmat, &
  lagrange_vector_packblock
USE oft_lag_operators, ONLY: oft_lag_getmop, oft_lag_vgetmop, oft_lag_vrinterp, oft_lag_vdinterp, &
  oft_lag_vproject, oft_lag_project_div, oft_lag_rinterp, oft_lag_ginterp, &
  lag_vbc_tensor, lag_vbc_diag, lag_vbc_local, lag_vbc_zero, lag_build_per_vinterp
USE oft_hcurl_basis, ONLY: oft_hcurl_eval_all, oft_3D_hcurl_cast, &
  oft_hcurl_ceval_all, oft_hcurl_get_cgops, oft_hcurl_fem
USE oft_hcurl_operators, ONLY: oft_hcurl_rinterp
USE oft_h1_basis, ONLY: oft_h1_fem, oft_h1_geval_all, oft_3D_h1_cast
USE oft_h1_operators, ONLY: oft_h1_zeroi
USE oft_hcurl_grad_operators, ONLY: oft_hcurl_grad_rinterp, oft_hcurl_grad_cinterp, oft_hcurl_grad_dinterp, &
  oft_hcurl_grad_divout, hcurl_grad_jump_error, hcurl_grad_div, hcurl_grad_gcorr_applyT
!---
USE diagnostic, ONLY: tfluxfun, vec_energy, weighted_vec_energy, scal_energy, &
  scal_int, field_probe
USE mhd_utils
USE xmhd_si_ops, ONLY: XMHD_DEF_LIN_RTOL, xmhd_si_coeffs, xmhd_si_local, xmhd_si_qp_D, xmhd_si_flux, &
  xmhd_sv_res_atten, xmhd_validate_si_ew
USE xmhd_schur, ONLY: xmhd_parse_schur_xml, xmhd_setup_schur_pre, attach_mat_cell_ovl, &
  xmhd_mat_add_rect, schur_n_apply, schur_t_apply, schur_t_b_solve, schur_t_v_solve
IMPLICIT NONE
#include "local.h"
PRIVATE
!---------------------------------------------------------------------------------
!> Forcing object class for xMHD
!!
!! Used to apply arbitrary external fields or dirichlet boundary conditions
!! during time advance. If passed during a run the driver is called to modify
!! the time centered source vector and/or the initial field for the NL solve.
!!
!! @note If dirichlet boundary conditions are being used both the source vector
!! and initial field should be modified consistently. Otherwise these terms will
!! unnecessarily load the linear solver.
!---------------------------------------------------------------------------------
type, abstract, public :: oft_xmhd_driver
  LOGICAL :: rst_warn = .TRUE.
contains
  !> Modify vectors to apply forcing
  procedure(xmhd_driver_apply), deferred :: apply
  !> Setup driver from restart file
  procedure :: rst_load => xmhd_driver_rst_dummy
  !> Save driver info to restart file
  procedure :: rst_save => xmhd_driver_rst_dummy
end type oft_xmhd_driver
!---------------------------------------------------------------------------------
!> Probe object class for xMHD
!!
!! Used to extract probe signals from restart files during post-processing. If
!! passed to \ref xmhd::xmhd_plot "xmhd_plot" the object is called to sample and
!! output the desired probe signals.
!---------------------------------------------------------------------------------
type, abstract, public :: oft_xmhd_probe
contains
  !> Sample probe signals from solution
  procedure(xmhd_probe_apply), deferred :: apply
  !> Flush internal write buffer
  procedure :: flush => xmhd_probe_flush
end type oft_xmhd_probe
!---------------------------------------------------------------------------------
!> NL metric matrix for xMHD
!---------------------------------------------------------------------------------
type, public, extends(oft_noop_matrix) :: oft_xmhd_errmatrix
  real(r8) :: dt = 1.E-3_r8 !< Time step
  logical :: be_rhs = .FALSE. !< Backward Euler RHS evaluation (mass + SI reference only)
  real(r8) :: be_dt = 0.d0 !< Backward Euler time step for SI reference on RHS
  real(r8) :: diag_vals(7) = 0.d0 !< Diagnostic values
  class(oft_vector), pointer :: up => NULL() !< Field at start of time step
contains
  !> Apply the matrix
  procedure :: apply_real => xmhd_errmatrix_apply
end type oft_xmhd_errmatrix
!---------------------------------------------------------------------------------
!> Mass metric matrix for Reduced MHD
!---------------------------------------------------------------------------------
type, public, extends(oft_noop_matrix) :: oft_xmhd_massmatrix
  real(r8) :: diag_vals(7) = 0.d0 !< Diagnostic values
  class(oft_vector), pointer :: u0 => NULL() !< Equilibrium field
contains
  !> Apply the matrix
  procedure :: apply_real => xmhd_massmatrix_apply
end type oft_xmhd_massmatrix
!------------------------------------------------------------------------------
!> Quadrature-point basis/geometry cache for the xMHD NL residual and Jacobian on one FE level
!!
!! Built by \ref xmhd::xmhd_qcache_setup "xmhd_qcache_setup" (finest level) or
!! \ref xmhd::xmhd_jcache_setup "xmhd_jcache_setup" (coarse polynomial levels) for the FE spaces and
!! mesh that are current when it is called, and used by
!! \ref xmhd::xmhd_resid_qcache "xmhd_resid_qcache" and \ref xmhd::xmhd_jac_qcache "xmhd_jac_qcache"
!! when `xmhd_qcache=1`. All per-cell data are plain contiguous arrays so that the kernels contain
!! no type-bound calls.
!------------------------------------------------------------------------------
type :: xmhd_qcache_data
  REAL(r8) :: setup_time = 0.d0 !< Wall time for setup [s]
  INTEGER(i8) :: mem = 0 !< Memory used by the cache [bytes]
  LOGICAL :: own_geom = .TRUE. !< Geometry owned by this cache (false for coarse polynomial levels, which share the finest level's)
  TYPE(oft_qcache_geom), POINTER :: geom => NULL() !< Geometry cache (with `cell_shared` and, if shaping is active, physical points)
  TYPE(oft_fem_qcache) :: lag !< Lagrange basis cache (values and gradients)
  TYPE(oft_fem_qcache) :: hgrad !< Grad(H^1) basis cache (gradients)
  TYPE(oft_fem_qcache) :: hcurl !< H(Curl) basis cache (values and curls)
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:,:) :: dofs_lag => NULL() !< Lagrange DOFs of each cell [nce,nc]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:,:) :: dofs_hgrad => NULL() !< Grad(H^1) DOFs of each cell [nce,nc]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:,:) :: dofs_hcurl => NULL() !< H(Curl) DOFs of each cell [nce,nc]
  REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:) :: he => NULL() !< Element size for upwinding (\ref xmhd::xmhd_elem_size "xmhd_elem_size") [nc]
  CLASS(oft_scalar_fem), POINTER :: lag_fe => NULL() !< Lagrange space the cache was built for
  CLASS(oft_h1_fem), POINTER :: hgrad_fe => NULL() !< Grad(H^1) space the cache was built for
  CLASS(oft_hcurl_fem), POINTER :: hcurl_fe => NULL() !< H(Curl) space the cache was built for
  !> Finest-level spaces on this cache's geometry, for field reconstruction on coarse polynomial levels with
  !! their own quadrature rule (`xmhd_coarse_quad`, experimental); not associated otherwise
  TYPE(xmhd_qcache_data), POINTER :: rec => NULL()
end type xmhd_qcache_data
!------------------------------------------------------------------------------
!> Precomputed positions of the local Jacobian entries of every cell in a native CSR matrix
!!
!! Built by \ref xmhd::xmhd_jac_posmap_setup "xmhd_jac_posmap_setup" for one level. Blocks with the
!! same pair of FE spaces have the same column pattern, so one position table per (row space, column
!! space) pair is stored (row-major): entry `(jr,jc)` of the pair is the position of the local entry in the row's
!! extent within its block (`map(f,g)%%ext(1,row)` + value - 1 is the index into `M`), as cached by
!! `mat_add_values` (`loc_cache`).
!------------------------------------------------------------------------------
type :: xmhd_jac_posmap_data
  INTEGER(i4) :: nc = 0 !< Number of cells
  INTEGER(i4) :: nr = 0 !< Matrix rows when built
  INTEGER(i4) :: nnz = 0 !< Matrix non-zeros when built
  INTEGER(i4) :: ncell = 0 !< Entries per cell (all space pairs)
  INTEGER(i4) :: pair(3,3) = 0 !< Offset of each (row space, column space) table in a cell's entries + 1 (0 = unused)
  INTEGER(i8) :: mem = 0 !< Memory [bytes]
  REAL(r8) :: setup_time = 0.d0 !< Wall time for setup [s]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: lc_ref => NULL() !< Column list of the matrix it was built for
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:,:) :: rel => NULL() !< Positions [ncell,nc]
end type xmhd_jac_posmap_data
!------------------------------------------------------------------------------
!> Block structure for contracting the pointwise Jacobian coefficients into local matrices
!!
!! See \ref xmhd::xmhd_jac_plan_setup "xmhd_jac_plan_setup". Row spaces `s`: 1 Lagrange, 2 H(Curl),
!! 3 Grad(H^1); cell kinds `p`: 1 fluid, 2 solid.
!------------------------------------------------------------------------------
type :: xmhd_jac_plan
  INTEGER(i4) :: nfld = 0 !< Number of fields
  INTEGER(i4) :: nct = 0 !< Total number of basis components (rows/columns of the coefficient tensor)
  INTEGER(i4) :: nqp = 0 !< Quadrature points per cell
  INTEGER(i4) :: nce(3) = 0 !< DOFs per cell of each space
  INTEGER(i4) :: ncomp(3) = [4,6,3] !< Basis components of each space (value + gradient, value + curl, gradient)
  INTEGER(i4) :: nval(3) = [1,3,0] !< Value components of each space
  INTEGER(i4) :: nder(3) = [3,3,3] !< Derivative components (gradient/curl) of each space
  INTEGER(i4), ALLOCATABLE :: fsp(:) !< Space of each field [nfld]
  INTEGER(i4), ALLOCATABLE :: co(:) !< Offset of each field's components in the coefficient tensor [nfld]
  INTEGER(i4) :: nch(3,2) = 0 !< Number of blocks
  INTEGER(i4) :: nv1(3,2) = 0 !< Number of value-only blocks (first in the list)
  INTEGER(i4) :: nvb(3,2) = 0 !< Number of blocks using value components (value-only + both)
  INTEGER(i4) :: colv(3,2) = 0 !< Local matrix columns covered by the value-component GEMM (1:colv)
  INTEGER(i4) :: cold0(3,2) = 0 !< Local matrix columns before the derivative-component GEMM (cold0+1:ntot)
  INTEGER(i4) :: ntot(3,2) = 0 !< Total local matrix columns
  INTEGER(i4) :: ntmax(3) = 1 !< Maximum of `ntot` over cell kinds
  INTEGER(i4), ALLOCATABLE :: chf(:,:,:) !< Row field of each block [nfld*nfld,3,2]
  INTEGER(i4), ALLOCATABLE :: chg(:,:,:) !< Column field of each block [nfld*nfld,3,2]
  INTEGER(i4), ALLOCATABLE :: choff(:,:,:) !< First local matrix column of each block minus one [nfld*nfld,3,2]
end type xmhd_jac_plan
!------------------------------------------------------------------------------
!> Per-thread work arrays of a Jacobian build for one row space
!------------------------------------------------------------------------------
type :: xmhd_jac_work
  REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:,:) :: ev => NULL() !< Basis value components [nce,nval,nqp]
  REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:,:) :: ed => NULL() !< Basis derivative components [nce,nder,nqp]
  REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: wv => NULL() !< Contracted trial functions for value components [ntmax,nval*nqp]
  REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: wd => NULL() !< Contracted trial functions for derivative components [ntmax,nder*nqp]
  REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:) :: c => NULL() !< Local matrices, column-major [nce,ntmax]
  !> Entry positions for column-search assembly (`loc_cache` of `mat_add_values`), one table per column
  !! space shared by all blocks with the same row and column spaces [nce*sum(nce_t)]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: ind => NULL()
end type xmhd_jac_work
!------------------------------------------------------------------------------
!> xMHD operator container
!------------------------------------------------------------------------------
type, public :: xmhd_ops
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: b1_bc => NULL() !< B-field BC flag (Curl)
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: b2_bc => NULL() !< B-field BC flag (Grad)
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: n_bc => NULL() !< Density BC flag
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: t_bc => NULL() !< Temperature BC flag
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: solid_node => NULL() !< Solid region flag
  INTEGER(4), CONTIGUOUS, POINTER, DIMENSION(:) :: v_bc_type => NULL() !< Velocity BC flag
  CLASS(oft_matrix), POINTER :: J => NULL() !< Jacobian matrix
  CLASS(oft_matrix), POINTER :: J_BB => NULL() !< Magnetic block Jacobian (Bc+Bg[+j2]) for block-Schur
  CLASS(oft_matrix), POINTER :: S_V => NULL() !< Parabolized velocity Schur complement for block-Schur
  CLASS(oft_matrix), POINTER :: J_SS => NULL() !< Scalar block Jacobian (n,T[,Te,n2]) for block-Schur
  CLASS(oft_matrix), POINTER :: J_VB => NULL() !< Off-diagonal V<-B coupling Jacobian for block-Schur (finest level)
  CLASS(oft_matrix), POINTER :: J_VS => NULL() !< Off-diagonal V<-S coupling Jacobian for block-Schur (finest level)
  CLASS(oft_matrix), POINTER :: J_BV => NULL() !< Off-diagonal B<-V coupling Jacobian for block-Schur (finest level)
  CLASS(oft_matrix), POINTER :: J_SV => NULL() !< Off-diagonal S<-V coupling Jacobian for block-Schur (finest level)
  CLASS(oft_matrix), POINTER :: b_proj_mop => NULL() !< Cached Lagrange mass matrix for B0 projection
  CLASS(oft_solver), POINTER :: b_proj_inv => NULL() !< Cached Jacobi-CG solver for B0 projection
  CLASS(oft_matrix), POINTER :: interp => NULL() !< Interpolation matrix
  TYPE(oft_xmhd_errmatrix) :: A !< NL metric matrix
  TYPE(xmhd_qcache_data), POINTER :: qc => NULL() !< Quadrature-point cache for the NL residual and Jacobian (`xmhd_qcache=1`)
  TYPE(xmhd_jac_posmap_data), POINTER :: pm => NULL() !< CSR positions of the local Jacobian entries (`xmhd_jac_posmap`)
end type xmhd_ops
!------------------------------------------------------------------------------
!> Interpolate a xMHD operator fields
!------------------------------------------------------------------------------
type :: xmhd_interp_cache
  integer(i4) :: cell = -1 !< Cell index for values
  real(r8), contiguous, pointer, dimension(:) :: bcurl => NULL() !< HCurl values (Curl)
  real(r8), contiguous, pointer, dimension(:) :: bgrad => NULL() !< HCurl values (Grad)
  real(r8), contiguous, pointer, dimension(:) :: Te => NULL() !< Lagrange values
  real(r8), contiguous, pointer, dimension(:) :: N2 => NULL() !< Hyper-diff aux values
  real(r8), contiguous, pointer, dimension(:) :: J2 => NULL() !< Hyper-res aux values (HCurl)
  real(r8), contiguous, pointer, dimension(:,:) :: lf => NULL() !< Lagrange values (N,V,Ti)
end type xmhd_interp_cache
!------------------------------------------------------------------------------
!> Interpolate a xMHD operator fields
!------------------------------------------------------------------------------
type, extends(fem_interp) :: xmhd_interp
  real(r8), contiguous, pointer, dimension(:) :: bcurl_loc => NULL() !< Local HCurl values (Curl)
  real(r8), contiguous, pointer, dimension(:) :: bgrad_loc => NULL() !< Local HCurl values (Grad)
  real(r8), contiguous, pointer, dimension(:) :: Te_loc => NULL() !< Local Te values
  real(r8), contiguous, pointer, dimension(:) :: N2_loc => NULL() !< Local hyper-diff aux values
  real(r8), contiguous, pointer, dimension(:) :: J2_loc => NULL() !< Local hyper-res aux values (HCurl)
  real(r8), contiguous, pointer, dimension(:,:) :: lf_loc => NULL() !< Local Lagrange values (V,N,Ti)
  class(oft_vector), pointer :: u => NULL() !< Field to interpolate
  class(oft_h1_fem), pointer :: grad_rep => NULL() !< Grad(H^1) FE representation
  class(oft_hcurl_fem), pointer :: curl_rep => NULL() !< H(Curl) FE representation
  class(oft_scalar_fem), pointer :: lag_rep => NULL() !< Lagrange FE representation
  type(xmhd_interp_cache), pointer :: cache(:) => NULL() !< Thread local field cache
contains
  !> Retrieve local values for interpolation
  procedure :: setup => xmhd_interp_setup
  !> Reconstruct field
  procedure :: interp => xmhd_interp_apply
  !> Destroy temporary internal storage
  procedure :: delete => xmhd_interp_delete
end type xmhd_interp
!------------------------------------------------------------------------------
!> Unpack object for local fields evaluated by @ref xmhd::xmhd_interp "xmhd_interp"
!------------------------------------------------------------------------------
type :: xmhd_loc_values
  REAL(r8) :: N = 0.d0 !< Density
  REAL(r8) :: Ti = 0.d0 !< Ion temperature (T in single fluid)
  REAL(r8) :: Te = 0.d0 !< Electron temperature
  REAL(r8) :: N2 = 0.d0 !< Hyper-diff aux field
  REAL(r8) :: B(3) = 0.d0 !< Magnetic field
  REAL(r8) :: V(3) = 0.d0 !< Velocity field
  REAL(r8) :: J2(3) = 0.d0 !< Hyper-res aux field
  REAL(r8) :: dN(3) = 0.d0 !< Density gradient
  REAL(r8) :: dTi(3) = 0.d0 !< Ion temperature gradient (T in single fluid)
  REAL(r8) :: dTe(3) = 0.d0 !< Electron temperature gradient
  REAL(r8) :: dN2(3) = 0.d0 !< Hyper-diff aux field gradient
  REAL(r8) :: J(3) = 0.d0 !< Current density (normalized, J = Curl(B))
  REAL(r8) :: J2c(3) = 0.d0 !< Hyper-res aux field curl
  REAL(r8) :: dV(3,3) = 0.d0 !< Velocity shear tensor
end type xmhd_loc_values
!------------------------------------------------------------------------------
!> Object for sub-fields used by @ref xmhd::oft_xmhd_push "oft_xmhd_push"
!! and @ref xmhd::oft_xmhd_pop "oft_xmhd_pop"
!------------------------------------------------------------------------------
type, public :: xmhd_sub_fields
  CLASS(oft_vector), POINTER :: B => NULL() !< Magnetic field "H(Curl) + Grad(H^1)"
  CLASS(oft_vector), POINTER :: V => NULL() !< Velocity "Vector Lagrange"
  CLASS(oft_vector), POINTER :: Ne => NULL() !< Electron density "Lagrange"
  CLASS(oft_vector), POINTER :: Ti => NULL() !< Ion temperature "Lagrange"
  CLASS(oft_vector), POINTER :: Te => NULL() !< Electron temperature "Lagrange"
  CLASS(oft_vector), POINTER :: N2 => NULL() !< Hyper-diff aux field "Lagrange"
  CLASS(oft_vector), POINTER :: J2 => NULL() !< Hyper-res aux field "H(Curl)"
end type xmhd_sub_fields
!---Interface definitions
abstract interface
!------------------------------------------------------------------------------
!> Modify solution vectors to apply forcing
!------------------------------------------------------------------------------
  subroutine xmhd_driver_apply(self,up,u,v,t,dt)
    import oft_xmhd_driver, oft_vector, r8
    class(oft_xmhd_driver), intent(inout) :: self !< Forcing object
    class(oft_vector), intent(inout) :: up !< Solution at start of time step
    class(oft_vector), intent(inout) :: u !< Initial guess for solution
    class(oft_vector), intent(inout) :: v !< RHS for non-linear solve
    real(r8), intent(in) :: t !< Current solution time
    real(r8), intent(in) :: dt !< Current solution timestep
  end subroutine xmhd_driver_apply
!------------------------------------------------------------------------------
!> Sample probe signals from solution
!------------------------------------------------------------------------------
  subroutine xmhd_probe_apply(self,sub_fields,t)
    import oft_xmhd_probe, xmhd_sub_fields, r8
    class(oft_xmhd_probe), intent(inout) :: self !< Probe object
    type(xmhd_sub_fields), intent(inout) :: sub_fields !< Unpacked fields at current time
    real(r8), intent(in) :: t !< Current time
  end subroutine xmhd_probe_apply
end interface
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
type, PUBLIC, extends(oft_ml_fe_comp_vecspace) :: ml_xmhd_vecspace
contains
  !> Needs docs
  PROCEDURE :: interp => oft_xmhd_interp
  !> Needs docs
  PROCEDURE :: inject => oft_xmhd_inject
end type ml_xmhd_vecspace
!------------------------------------------------------------------------------
!> Multi-level vector space for magnetic (Bc+Bg[+j2]) sub-block in block-Schur preconditioning
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_ml_fe_comp_vecspace) :: ml_xmhd_b_vecspace
CONTAINS
  !> Prolongate magnetic sub-vector with geometric gradient correction
  PROCEDURE :: interp => oft_xmhd_b_interp
  !> Restrict magnetic sub-vector with transpose gradient correction and BCs
  PROCEDURE :: inject => oft_xmhd_b_inject
END TYPE ml_xmhd_b_vecspace
!------------------------------------------------------------------------------
!> Multi-level vector space for velocity (Vx,Vy,Vz) sub-block in block-Schur preconditioning
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_ml_fe_comp_vecspace) :: ml_xmhd_v_vecspace
CONTAINS
  !> Prolongate velocity sub-vector and apply velocity BCs
  PROCEDURE :: interp => oft_xmhd_v_interp
  !> Restrict velocity sub-vector and apply velocity BCs
  PROCEDURE :: inject => oft_xmhd_v_inject
END TYPE ml_xmhd_v_vecspace
!------------------------------------------------------------------------------
!> Multi-level vector space for scalar (n,T[,Te,n2]) sub-block in block-Schur preconditioning
!------------------------------------------------------------------------------
TYPE, EXTENDS(oft_ml_fe_comp_vecspace) :: ml_xmhd_s_vecspace
CONTAINS
  !> Restrict scalar sub-vector and apply scalar BCs
  PROCEDURE :: inject => oft_xmhd_s_inject
END TYPE ml_xmhd_s_vecspace
!------------------------------------------------------------------------------
! Global variables
!------------------------------------------------------------------------------
INTEGER(i4), PARAMETER :: xmhd_rst_version = 4 !< Restart file version number
TYPE(xml_node) :: xmhd_root_node !< xMHD XML node
TYPE(xml_node) :: xmhd_pre_node !< preconditioner XML node
!---Equation control
LOGICAL :: xmhd_jcb = .TRUE. !< Include JxB force on fluid
LOGICAL :: xmhd_advec = .TRUE. !< Include fluid advection
LOGICAL :: xmhd_hall = .FALSE. !< Include Hall terms
LOGICAL, PUBLIC :: xmhd_adv_b = .TRUE. !< Advance magnetic field
LOGICAL :: xmhd_adv_den = .TRUE. !< Advance density
LOGICAL :: xmhd_adv_temp = .TRUE. !< Advance temperature
LOGICAL :: xmhd_ohmic = .FALSE. !< Resistive heating
LOGICAL :: xmhd_visc_heat = .FALSE. !< Viscous heating
LOGICAL :: xmhd_brag = .FALSE. !< Braginskii temperature-dependent thermal conduction
LOGICAL :: xmhd_linear = .FALSE. !< Compute linearized matrix
LOGICAL :: xmhd_upwind = .TRUE. !< Use upwinding
LOGICAL :: xmhd_rw = .FALSE. !< Resistive wall present
LOGICAL :: xmhd_monitor_div = .FALSE. !< Monitor div error?
LOGICAL :: xmhd_two_temp = .FALSE. !< Run 2 Temperature model
LOGICAL :: xmhd_therm_equil = .FALSE. !< Include cross-species thermalization
LOGICAL :: xmhd_diss_centered = .FALSE. !< Time-center dissipation terms
LOGICAL :: xmhd_lin_bdf2 = .TRUE. !< Use BDF2 time integration for linear runs (otherwise backward Euler)
LOGICAL :: xmhd_lin_euler_start = .FALSE. !< Start linear BDF2 runs with one backward Euler step
REAL(r8) :: xmhd_si = 0.d0 !< Semi-implicit scale factor for the magnetic (Alfven) velocity increment term
REAL(r8) :: xmhd_si_sound = 0.d0 !< Semi-implicit scale factor for the pressure (sound) velocity increment term
LOGICAL :: xmhd_si_full = .FALSE. !< Include sign-indefinite J0 and grad(p0) terms in the semi-implicit operator
CLASS(oft_vector), POINTER :: xmhd_si_ref => NULL() !< Start-of-step reference state for the semi-implicit operator
REAL(r8), ALLOCATABLE, TARGET :: xmhd_si_b_vlag(:,:) !< Cached L2-projected reference B on fine vector Lagrange [ne, 3]
CLASS(oft_vector), POINTER :: xmhd_si_b_src => NULL() !< Source vector associated with cached xmhd_si_b_vlag
LOGICAL :: xmhd_skip_update = .FALSE. !< Internal flag for skipping Jac update
INTEGER(i4) :: te_ind = -1 !< Index of electron temperature field
INTEGER(i4) :: n2_ind = -1 !< Index of hyper-diff aux field
INTEGER(i4) :: j2_ind = -1 !< Index of hyper-res aux field
INTEGER(i4), ALLOCATABLE, DIMENSION(:,:) :: xmhd_mat_mask !< Matrix block mask
!---Boundary conditions
LOGICAL :: xmhd_bnorm_force = .TRUE. !< Force B-norm to zero in cleaning
CHARACTER(LEN=2) :: bbc = 'bc' !< Magnetic field BC ('bc','ic')
CHARACTER(LEN=4) :: vbc = 'all' !< Velocity BC ('all','norm','tang')
LOGICAL :: xmhd_vbcdir = .FALSE. !< Velocity projected BC flag (OR of per-node BC types over all levels, see xmhd_set_bc)
CHARACTER(LEN=1) :: nbc = 'd' !< Density BC ('d','n')
CHARACTER(LEN=1) :: tbc = 'd' !< Temperature BC ('d','n')
CHARACTER(LEN=3) :: visc_type = 'kin' !< Viscosity type ('kin','iso')
INTEGER(i4) :: visc_itype = 1 !< Viscosity type flag (1->kin,2->iso)
LOGICAL, ALLOCATABLE, DIMENSION(:) :: reg_solid !< Solid region flag for each mesh region (valid on all MG levels)
!---Physical parameters
REAL(r8) :: jac_dt = 1.E-3_r8 !< Time step
REAL(r8) :: dt_max = -1.d0
REAL(r8) :: eta = 1.E-2_r8 !< Resistivity \f$ \eta / \mu_0 \f$
REAL(r8) :: eta_temp = -1._r8 !< Reference temperature for resistivity
REAL(r8), ALLOCATABLE, DIMENSION(:) :: eta_reg !< Resistivity scale factors
REAL(r8) :: eta_hyper = -1.d0 !< Hyper resistivity
REAL(r8) :: nu_par = -1.d0 !< Braginskii parallel viscosity, added to `nu_visc` (neg to disable)
REAL(r8) :: nu_visc = -1.d0 !< Fluid viscosity, must be set (note: dynamic viscosity is nu=nu_visc*den_scale/n0)
REAL(r8) :: nu_gyro = -1.d0 !< Gyroviscosity coefficient
REAL(r8) :: m_ion = -1.d0 !< Ion mass in SI units
REAL(r8) :: mu_ion = 2.d0 !< Ion mass in atomic units
REAL(r8) :: d_dens = 1.E0_r8 !< Particle diffusivity
REAL(r8) :: d2_dens = -1.d0 !< Particle hyper-diffusivity
REAL(r8) :: te_factor = 1.d0 !< Electron temperature factor (single temperature)
REAL(r8) :: me_factor = 100.E0_r8 !< Artificial electron mass factor
REAL(r8) :: k_boltz = elec_charge !< Boltzmann constant
REAL(r8) :: temp_gamma = 5.d0/3.d0 !< Ratio of specific heats
REAL(r8) :: kappa_par(2) = 1.d0 !< Parallel thermal conductivity factor
REAL(r8) :: kappa_perp(2) = 1.d0 !< Perpendicular thermal conductivity factor
!> Lower limit on the electron perpendicular diffusivity [m^2/s] with Braginskii conduction (two temperatures)
REAL(r8), PARAMETER :: chi_perp_e_min = 0.d0
REAL(r8), PUBLIC :: vel_scale = -1.d0 !< Velocity scale factor (<0 for automatic Alfven-balanced scaling)
REAL(r8), PUBLIC :: den_scale = -1.d0 !< Density scale factor
REAL(r8), PUBLIC :: temp_scale = -1.d0 !< Temperature scale factor (<0 for automatic acoustic-balanced scaling)
REAL(r8), PUBLIC :: n2_scale = -1.d0 !< Hyper-diffusivity aux variable scale factor
REAL(r8), PUBLIC :: j2_scale = -1.d0  !< Hyper-resistivity aux variable scale factor
REAL(r8), PUBLIC :: den_floor = -1.d0 !< Density floor
REAL(r8), PUBLIC :: temp_floor = -1.d0 !< Temperature floor
REAL(r8), PUBLIC :: g_accel = 0.d0 !< Gravitational acceleration [m/s^2], acting in the -Z direction for `g_accel>0`
REAL(r8), PUBLIC :: xmhd_B_eps = 1.d-10 !< Epsilon for magnetic field normalization
INTEGER(i4) :: xmhd_taxis = 3 !< Axis for toroidal flux and current
!> Resistivity profile
PROCEDURE(oft_1d_func), PUBLIC, POINTER :: res_profile => NULL()
!> Resistivity shaping
PROCEDURE(oft_poss_func), PUBLIC, POINTER :: res_shaping => NULL()
!> Diffusivity shaping
PROCEDURE(oft_poss_func), PUBLIC, POINTER :: diff_shaping => NULL()
!> Viscosity shaping
PROCEDURE(oft_poss_func), PUBLIC, POINTER :: visc_shaping => NULL()
!> Thermal conductivity shaping
PROCEDURE(oft_poss_func), PUBLIC, POINTER :: cond_shaping => NULL()
!---Multi-level environment
INTEGER(i4) :: xmhd_blevel = 0 !< Highest level on base meshes
INTEGER(i4) :: xmhd_lev = 1 !< Active FE level
INTEGER(i4) :: xmhd_level = 1 !< Active FE level
INTEGER(i4) :: xmhd_lin_level = 1 !< Highest linear element level
INTEGER(i4) :: xmhd_nlevels = 1 !< Number of total levels
INTEGER(i4) :: xmhd_minlev = -1 !< Lowest MG level
INTEGER(i4), DIMENSION(fem_max_levels) :: nu_xmhd = 1 !< Number of smoother iterations
!---Operators and preconditioning
TYPE(oft_fem_comp_type), POINTER :: xmhd_rep => NULL() !< Active field representation
TYPE(oft_ml_fem_comp_type), TARGET :: ML_xmhd_rep !< ML container for field representation
TYPE(ml_xmhd_vecspace), TARGET :: xmhd_ml_vecspace
TYPE(oft_mf_matrix), TARGET :: mfmat !< Matrix free operator
TYPE(xmhd_ops), POINTER :: oft_xmhd_ops => NULL() !< Operator container
TYPE(xmhd_ops), POINTER, DIMENSION(:) :: oft_xmhd_ops_ML => NULL() !< MG operator container
TYPE(oft_matrix_ptr), POINTER, DIMENSION(:) :: ml_int => NULL() !< MG interpolation operators
TYPE(oft_matrix_ptr), POINTER, DIMENSION(:) :: ml_J => NULL() !< MG Jacobian operators
!> Cell overlap builders of the Jacobian matrices, by level (referenced by `ml_J(:)%m%cell_ovl`;
!! like the operators these live for the duration of the run and are not freed)
TYPE(oft_fem_cell_overlap), POINTER, DIMENSION(:) :: xmhd_cell_ovl => NULL()
TYPE(oft_fem_cell_overlap), POINTER, DIMENSION(:) :: xmhd_cell_ovl_B => NULL() !< Cell overlap builders for `J_BB`
TYPE(oft_fem_cell_overlap), POINTER, DIMENSION(:) :: xmhd_cell_ovl_V => NULL() !< Cell overlap builders for `S_V`
TYPE(oft_fem_cell_overlap), POINTER, DIMENSION(:) :: xmhd_cell_ovl_S => NULL() !< Cell overlap builders for `J_SS`
CLASS(oft_solver), POINTER :: xmhd_pre => NULL() !< Preconditioner object
LOGICAL :: xmhd_use_schur = .FALSE. !< Use physics-based Block-Schur preconditioner
INTEGER(i4) :: xmhd_schur_type = 1 !< Block-Schur factorization type: 1=lower, 2=upper, 3=LDU, 4=diag
LOGICAL :: xmhd_schur_has_s = .FALSE. !< Active scalar fields in Block-Schur
INTEGER(i4) :: xmhd_schur_nb = 2 !< Number of magnetic fields in Block-Schur (2 or 3 with j2)
INTEGER(i4) :: xmhd_schur_ns = 0 !< Number of scalar fields in Block-Schur
INTEGER(i4) :: xmhd_schur_b_fields(3) = (/1, 2, 0/) !< Full-vector indices of B-block fields
INTEGER(i4) :: xmhd_schur_s_fields(4) = (/6, 7, 0, 0/) !< Full-vector indices of S-block fields
REAL(r8) :: xmhd_schur_sv_scale = 1.d0 !< Scaling factor on parabolized Alfven/acoustic term in S_V
TYPE(oft_ml_fem_comp_type), TARGET :: ML_schur_B !< ML container for B (Bc+Bg[+j2]) sub-block
TYPE(oft_ml_fem_comp_type), TARGET :: ML_schur_V !< ML container for V (Vx,Vy,Vz) sub-block
TYPE(oft_ml_fem_comp_type), TARGET :: ML_schur_S !< ML container for scalar sub-block
TYPE(ml_xmhd_b_vecspace), TARGET :: xmhd_ml_b_vs !< ML vector space for B sub-block
TYPE(ml_xmhd_v_vecspace), TARGET :: xmhd_ml_v_vs !< ML vector space for V sub-block
TYPE(ml_xmhd_s_vecspace), TARGET :: xmhd_ml_s_vs !< ML vector space for S sub-block
TYPE(oft_matrix_ptr), POINTER, DIMENSION(:) :: ml_JBB => NULL() !< MG B-block Jacobians
TYPE(oft_matrix_ptr), POINTER, DIMENSION(:) :: ml_SV => NULL() !< MG velocity Schur matrices
TYPE(oft_matrix_ptr), POINTER, DIMENSION(:) :: ml_JSS => NULL() !< MG scalar-block Jacobians
INTEGER(i4) :: gmres_maxits = 200
INTEGER(i4) :: gmres_ninner = 20
REAL(r8) :: lin_rtol = XMHD_DEF_LIN_RTOL !< Relative linear solver tolerance
LOGICAL :: ew_forcing = .FALSE. !< Use Eisenstat-Walker adaptive linear tolerance forcing in Newton solver
REAL(r8) :: ew_gamma = 0.9d0 !< Eisenstat-Walker forcing scaling factor \f$ \gamma \in (0,1] \f$
REAL(r8) :: ew_alpha = 1.5d0 !< Eisenstat-Walker forcing exponent \f$ \alpha \in (1,2] \f$
REAL(r8) :: ew_eta0 = 0.1d0 !< Eisenstat-Walker initial forcing term \f$ \eta_0 \in (0,1) \f$
REAL(r8) :: ew_eta_max = 0.8d0 !< Eisenstat-Walker maximum forcing term \f$ \eta_{\max} \in (0,1) \f$
INTEGER(i4) :: xmhd_prefreq = 30 !< Desired update frequency for preconditioner
INTEGER(i4) :: xmhd_opcount = 1 !< Number of time steps since preconditioner update
INTEGER(i4), DIMENSION(fem_max_levels) :: xmhd_nparts = 1 !< Total number of partitions for preconditioning (divided across MPI processes)
REAL(r8) :: xmhd_opdt = 1.d0 !< Time step for current preconditioner object
LOGICAL :: xmhd_mfnk = .FALSE. !< Use Jacobian free non-linear advance
!> Quadrature implementation of the NL residual and Jacobian: 0 = direct basis evaluation at every quadrature
!! point (reference implementation), 1 = quadrature-point cache (default), see
!! \ref xmhd::xmhd_resid_qcache "xmhd_resid_qcache" and \ref xmhd::xmhd_jac_qcache "xmhd_jac_qcache"
INTEGER(i4), PUBLIC :: xmhd_qcache = 1
LOGICAL, PUBLIC :: xmhd_hex_sf = .TRUE. !< Enable hex tensor-product sum-factorization in quadrature cache
!> Precomputed CSR positions of local Jacobian entries for native matrices: 0 = off (search every
!! entry), 1 = on (see \ref xmhd::xmhd_jac_posmap_setup "xmhd_jac_posmap_setup")
INTEGER(i4), PUBLIC :: xmhd_jac_posmap = 1
REAL(r8), PUBLIC :: xmhd_jac_posmap_maxmb = 1024.d0 !< Skip the position map of a level if it needs more memory per rank [MB] (negative: no limit)
!> EXPERIMENTAL (off by default): integrate the Jacobian of coarse polynomial levels on the finest mesh with their
!! own quadrature rule (that of the level's H(Curl) space) instead of the finest level's. This changes the coarse
!! operators of the p-multigrid preconditioner (not the solution of the nonlinear system)
LOGICAL, PUBLIC :: xmhd_coarse_quad = .FALSE.
LOGICAL, PUBLIC :: xmhd_qcheck_solid = .FALSE. !< Equivalence check only: mark a subset of cells as solid
LOGICAL, PUBLIC :: xmhd_qcheck_negsrc = .FALSE. !< Equivalence check only: set a floor source pattern
LOGICAL, PUBLIC :: xmhd_qcheck_jac = .TRUE. !< Equivalence check only: also compare the Jacobian implementations (\ref xmhd_jac_check)
!---Solver & preconditioner acceleration toggles (SP-1, SP-2, SP-3; all default off)
REAL(r8), PUBLIC :: xmhd_drag = 0.d0 !< Steady-state background drag gamma_d [1/s] (SP-1a)
REAL(r8), PUBLIC :: xmhd_drag_stab = 0.d0 !< Defect-corrected drag on (V^{n+1}-V^n) [1/s] (SP-1b, vanishes at steady state)
REAL(r8), PUBLIC :: xmhd_nu_stab = 0.d0 !< Defect-corrected Sobolev/H1 viscosity on (V^{n+1}-V^n) [m^2/s] (SP-1b, vanishes at steady state)
REAL(r8), PUBLIC :: xmhd_sv_tau_r = -1.d0 !< S_V resistive parabolization scale tau_R [s] (<0: cell atten, 0: unattenuated, >0: 1/(1+dt/tau_R)) (SP-2)
LOGICAL, PUBLIC :: xmhd_sv_full = .FALSE. !< Include equilibrium J0xQ and grad(p0) terms in Block-Schur S_V (SP-2)
LOGICAL, PUBLIC :: xmhd_pure_newton = .FALSE. !< Pure steady-state Newton (dt -> inf: zero V mass, gauge-only B mass) (SP-3)
REAL(r8), PUBLIC :: xmhd_pure_newton_mass_b = 1.d-6 !< Tiny B_c gauge mass weight when xmhd_pure_newton=T (SP-3)
REAL(r8), PUBLIC :: xmhd_v_subgrid = 0.d0 !< Hex subgrid Hartmann stabilization on (I - Pi_{p-1}) V (0 = disabled)
!---Hex subgrid Hartmann stabilization cache (active when xmhd_v_subgrid > 0 on hex order >= 2)
LOGICAL :: v_sub_active = .FALSE.
INTEGER(i4) :: v_sub_nql = 0
REAL(r8), ALLOCATABLE :: v_sub_Kref(:,:)
REAL(r8), ALLOCATABLE :: v_sub_gamma(:)
REAL(r8), ALLOCATABLE :: v_sub_Pperp(:,:,:)
INTEGER(i4), ALLOCATABLE :: v_sub_map(:,:)
!---Interpolator cache variables
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:) :: xmhd_lag_rop => NULL()
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: xmhd_lag_gop => NULL()
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: xmhd_hgrad_rop => NULL()
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: xmhd_hcurl_rop => NULL()
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: xmhd_hcurl_cop => NULL()
!$omp threadprivate(xmhd_lag_rop,xmhd_lag_gop,xmhd_hgrad_rop,xmhd_hcurl_rop,xmhd_hcurl_cop)
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: neg_source,neg_flag
!---Residual scatter synchronization
!> Cell shares a vertex (and therefore possibly DOFs) with a cell in another thread partition
!! (`mesh%tloc_c`), so its local vector contributions must be added atomically [mesh%nc]
LOGICAL, ALLOCATABLE, DIMENSION(:) :: xmhd_cell_shared
CLASS(oft_mesh), POINTER :: xmhd_cell_shared_mesh => NULL() !< Mesh used to build `xmhd_cell_shared`
!---Equivalence check only (\ref xmhd_qcache_check, `xmhd_qcheck_solid`)
LOGICAL, ALLOCATABLE, DIMENSION(:) :: xmhd_qcheck_solid_cells !< Additional solid cells (test pattern) [xmhd_qcheck_solid_mesh%nc]
CLASS(oft_mesh), POINTER :: xmhd_qcheck_solid_mesh => NULL() !< Mesh of `xmhd_qcheck_solid_cells`
CLASS(multigrid_mesh), POINTER :: mg_mesh
CLASS(oft_mesh), POINTER :: mesh
!
TYPE(oft_ml_fem_type), POINTER, PUBLIC :: xmhd_ML_lagrange => NULL()
TYPE(oft_ml_fem_type), POINTER, PUBLIC :: xmhd_ML_H1 => NULL()
TYPE(oft_ml_fem_type), POINTER, PUBLIC :: xmhd_ML_H1grad => NULL()
TYPE(oft_ml_fem_type), POINTER, PUBLIC :: xmhd_ML_hcurl => NULL()
TYPE(oft_ml_fem_comp_type), POINTER, PUBLIC :: xmhd_ML_hcurl_grad => NULL()
TYPE(oft_ml_fem_comp_type), POINTER, PUBLIC :: xmhd_ML_vlagrange => NULL()
!---External fixed-point equilibrium fields (Lagrange scalar vectors)
CLASS(oft_vector), POINTER, PUBLIC :: eq_p_field => NULL() !< Prescribed pressure field p(x) [Pa]
CLASS(oft_vector), POINTER, PUBLIC :: eq_lam_mu_field => NULL() !< Prescribed bootstrap drive mu0*lambda_bs(x) [1/m]
CLASS(oft_vector), POINTER, PUBLIC :: eq_eta_field => NULL() !< Optional spatially varying resistivity field eta(x) [m^2/s]
LOGICAL, PUBLIC :: xmhd_nl_be = .TRUE. !< Use L-stable Backward Euler (theta=1) in equilibrium advance
LOGICAL, PUBLIC :: xmhd_si_pre_only = .FALSE. !< Apply semi-implicit Alfven/resistive Schur term in preconditioner J_VV only
LOGICAL, PUBLIC :: xmhd_si_sol_scale = .FALSE. !< Scale semi-implicit weight locally in high-resistivity SOL by eta/eta_curr
!---Persistent equilibrium solver state
LOGICAL :: eq_initialized = .FALSE.
INTEGER(i4) :: eq_nl_update = 8
INTEGER(i4) :: eq_ittarget = 60
INTEGER(i4) :: eq_step_total = 0
INTEGER(i4) :: eq_n_eval = 0
INTEGER(i4) :: eq_n_lu = 0
REAL(r8) :: eq_t_eval = 0.d0
REAL(r8) :: eq_t_lu = 0.d0
REAL(r8) :: eq_t_solve = 0.d0
REAL(r8) :: eq_mesh_vol = 1.d0
REAL(r8) :: eq_dt_default = 1.d-4
CLASS(oft_vector), POINTER :: eq_u => NULL()
CLASS(oft_vector), POINTER :: eq_up => NULL()
CLASS(oft_vector), POINTER :: eq_v => NULL()
TYPE(oft_native_gmres_solver), TARGET :: eq_solver
TYPE(oft_nksolver) :: eq_nksolver
TYPE(oft_hcurl_grad_divout) :: eq_divout
TYPE(xmhd_sub_fields) :: eq_sub_fields
!---Persistent steady-state linear tangent solver state (ET-1)
LOGICAL :: tan_initialized = .FALSE.
REAL(r8) :: tan_dt_loc = 1.d0
CLASS(oft_vector), POINTER :: tan_r0 => NULL()
CLASS(oft_vector), POINTER :: tan_r1 => NULL()
CLASS(oft_vector), POINTER :: tan_rhs => NULL()
CLASS(oft_vector), POINTER :: tan_du => NULL()
CLASS(oft_vector), POINTER :: tan_lam_base => NULL()
CLASS(oft_vector), POINTER :: tan_lam_pert => NULL()
CLASS(oft_vector), POINTER :: tan_p_base => NULL()
CLASS(oft_vector), POINTER :: tan_p_pert => NULL()
CLASS(oft_vector), POINTER :: tan_eta_base => NULL()
TYPE(oft_native_gmres_solver), TARGET :: tan_solver
!
CLASS(oft_scalar_fem), POINTER :: oft_lagrange => NULL()
CLASS(oft_hcurl_fem), POINTER :: oft_hcurl => NULL()
CLASS(oft_h1_fem), POINTER :: oft_hgrad => NULL()
!------------------------------------------------------------------------------
! Exported interfaces
!------------------------------------------------------------------------------
PUBLIC xmhd_run, oft_xmhd_push, oft_xmhd_pop, xmhd_driver_apply, xmhd_minlev
PUBLIC xmhd_taxis, xmhd_plot, xmhd_probe_apply, xmhd_lin_run, xmhd_bnorm_force
PUBLIC oft_xmhd_create, oft_xmhd_ops, xmhd_set_ops, jac_dt, xmhd_linear
PUBLIC xmhd_si, xmhd_si_sound, xmhd_si_full, xmhd_si_ref, xmhd_update_si_b_vlag, ML_xmhd_rep
PUBLIC ML_schur_B, ML_schur_V, ML_schur_S
PUBLIC mhd_eq3_setup, mhd_eq3_relax, mhd_eq3_cleanup, mhd_eq3_get_eta, mhd_eq3_set_eta
PUBLIC mhd_eq3_sync_B, mhd_eq3_apply_bnorm, mhd_eq3_export_gpu_mats
PUBLIC mhd_eq3_tangent_setup, mhd_eq3_tangent_solve, mhd_eq3_tangent_cleanup
CONTAINS
!------------------------------------------------------------------------------
!> Read settings for extended MHD model from input files
!!
!! Runtime options are set in the main input file using the `xmhd_options` group.
!!
!! @warning Most default physical values in the namelist below will not be appropriate
!! for new simulations. They are merely placeholders to indicate the type of the input.
!!
!! **Option group:** `xmhd_options`
!! |  Option    |  Description  | Type [dim] |
!! |------------|---------------|------------|
!! | `xmhd_jcb=T`       | Apply magnetic force to fluid | bool |
!! | `xmhd_advec=T`     | Advect fluid | bool |
!! | `xmhd_adv_den=T`   | Advance density | bool |
!! | `xmhd_adv_temp=T`  | Advance temperature | bool |
!! | `xmhd_hall=F`      | Include Hall terms in Ohm's law | bool |
!! | `xmhd_ohmic=F`     | Include Ohmic heating | bool |
!! | `xmhd_visc_heat=F` | Include Viscous heating | bool |
!! | `xmhd_brag=F`      | Use Braginskii thermal conduction coefficients | bool |
!! | `xmhd_upwind=T`    | Use streamline upwinding for advection terms (see \ref doc_mug_xmhd_eqns_upwind). Ignored (always off) for linear runs | bool |
!! | `xmhd_therm_equil=F` | Include thermal equilibration between electrons/ions | bool |
!! | `xmhd_diss_centered=F` | Use time-centered dissipation terms for (V, Ti, Te) | bool |
!! | `xmhd_lin_bdf2=T` | Linear runs only: use second-order BDF2 time integration (otherwise first-order backward Euler) | bool |
!! | `xmhd_lin_euler_start=F` | Linear runs only: take one backward Euler step before BDF2, instead of using the initial condition for both BDF2 history levels (costs one extra preconditioner update) | bool |
!! | `xmhd_si=0`        | Semi-implicit scale factor \f$ s_A \f$ for the magnetic velocity stabilization term (requires `xmhd_jcb` and `xmhd_adv_b`; inactive in solid regions; 0 to disable): adds \f$ K(V^{n+1}-V^n) \f$ in CN (\f$ \theta=1/2 \f$) and linear backward Euler (\f$ \theta=1 \f$), and \f$ K(V^{n+1}-(4V^n-V^{n-1})/3) \f$ in linear BDF2 (\f$ \theta=2/3 \f$), with \f$ K = (\theta\Delta t)^2 W_{\text{ref}} \f$ (see \ref doc_mug_xmhd_eqns_time) | real |
!! | `xmhd_si_sound=0`  | Semi-implicit scale factor \f$ s_s \f$ for the pressure (sound) part of the velocity stabilization term (requires `xmhd_adv_den` or `xmhd_adv_temp`; inactive in solid regions; 0 to disable) | real |
!! | `xmhd_si_full=F`   | Include equilibrium \f$ J_0 \times \f$ and \f$ \nabla p_0 \f$ terms in the semi-implicit operator (see @ref xmhd_si_ops::xmhd_si_local "xmhd_si_local"; with `xmhd_si_full=F` and non-negative effective coefficients, the added weak form \f$ W \f$ is symmetric positive semidefinite) | bool |
!! | `bbc="bc"`         | Magnetic field boundary condition ("bc", "ic") | str(2) |
!! | `vbc="all"`        | Velocity boundary condition ("all", "norm", "tang", "xml": per surface from `<vel_bc>`; velocity is always fixed in solid regions) | str(4) |
!! | `nbc="d"`          | Density boundary condition ("d", "n", "x": per surface from `<den_bc>`) | str(1) |
!! | `tbc="d"`          | Temperature boundary condition ("d", "n", "x": per surface from `<temp_bc>`) | str(1) |
!! | `visc_type="kin"`  | Fluid viscosity type ("kin", "iso") | str(3) |
!! | `dt=1`             | Initial time step | real |
!! | `dt_max=dt`        | Maximum allowed time step (neg to use `dt`) | real |
!! | `eta=1E-2`         | Plasma resistivity, in diffusivity units | real |
!! | `eta_temp=-1`      | Base resistivity temperature (neg to disable) | real |
!! | `eta_hyper=-1`     | Plasma hyper-resistivity, in diffusivity units (neg to disable) | real |
!! | `nu_visc=-1`       | Fluid viscosity (`visc_type`), in diffusivity units. Must be set (0 for none). Legacy name `nu_perp` is accepted but deprecated | real |
!! | `nu_par=-1`        | Braginskii parallel viscosity, added to `nu_visc`, in diffusivity units (neg to disable) | real |
!! | `nu_gyro=-1`       | Scale factor for Braginskii ion gyroviscosity (neg to disable) | real |
!! | `d_dens=1`         | Plasma diffusivity, in diffusivity units | real |
!! | `d2_dens=-1`        | Plasma hyper-diffusivity, in diffusivity units (neg to disable) | real |
!! | `kappa_par=1`      | Parallel thermal conduction (ion, electron), in diffusivity units or as a factor on Braginskii (`xmhd_brag=T`) | real [2] |
!! | `kappa_perp=1`     | Perpendicular thermal conduction (ion, electron), in diffusivity units or as a factor on Braginskii (`xmhd_brag=T`) | real [2] |
!! | `nsteps=2000`      | Number of time steps to take | int |
!! | `rst_freq=10`      | Frequency of dump files | int |
!! | `lin_tol=1E-9`     | Linear solver absolute tolerance | real |
!! | `lin_rtol=1E-14`   | Linear solver relative tolerance vs initial residual \f$ \lVert r_0 \rVert \f$ (also acts as a floor on adaptive forcing when `ew_forcing=T`, requiring `lin_rtol <= ew_eta_max`) | real |
!! | `nl_tol=1E-5`      | Non-Linear solver tolerance | real |
!! | `ew_forcing=F`     | Use Eisenstat-Walker Choice 2 adaptive linear tolerance forcing in Newton solver (`xmhd_run` only) | bool |
!! | `ew_gamma=0.9`     | Eisenstat-Walker forcing scaling factor \f$ \gamma \in (0, 1] \f$ | real |
!! | `ew_alpha=1.5`     | Eisenstat-Walker forcing exponent \f$ \alpha \in (1, 2] \f$ | real |
!! | `ew_eta0=0.1`      | Eisenstat-Walker initial forcing term \f$ \eta_0 \in (0, 1) \f$ | real |
!! | `ew_eta_max=0.8`   | Eisenstat-Walker maximum forcing term \f$ \eta_{\max} \in (0, 1) \f$ | real |
!! | `nu_xmhd=1`        | Number of smoother iterations for MG preconditioner | int [nlevels] |
!! | `xmhd_nparts=1`    | Total number of partitions (colors) for factor based preconditioning. On distributed meshes this is divided across MPI processes (`xmhd_nparts/nprocs` per process, rounded down), so it must be at least the number of processes, and a result of one partition per process disables coloring. When the native `add_schwarz` preconditioner uses `<overlap_mode>cell</overlap_mode>`, these parts are the cores of the overlapping blocks (one block per process when 1), each split into B, V and n/T (with Te, n2) blocks with `<nlocal>-3</nlocal>` and no `groups` (j2 goes with B) | int [nlevels] |
!! | `gmres_maxits=200` | Maximum number of GMRES iterations per linear solve | int |
!! | `gmres_ninner=20`  | GMRES restart length (iterations between restarts) | int |
!! | `nclean=500`       | Frequency of divergence cleaning | int |
!! | `rst_ind=0`        | Index of restart file to initialize from | int |
!! | `maxextrap=2`      | Number of previous steps used to extrapolate the NL initial guess (<2 to disable) | int |
!! | `ittarget=60`      | Target number of linear iterations per time step | int |
!! | `mu_ion=2`         | Ion mass in atomic units | real |
!! | `me_factor=100`    | Electron mass factor | real |
!! | `te_factor=1`      | Electron temperature factor (single temperature) | real |
!! | `xmhd_prefreq=30`  | Frequency of full preconditioner update | int |
!! | `xmhd_monitor_div=F` | Monitor divergence error (\f$ \nabla \cdot B \f$ and normal jump of B across internal faces) | bool |
!! | `xmhd_mfnk=F`      | Use Matrix-Free NL solve | bool |
!! | `nl_update=2`      | Update the preconditioner when a matrix-free NL solve takes at least this many iterations | int |
!! | `vel_scale=-1`     | Velocity scaling factor (<0 for automatic Alfven-balanced scaling \f$ (\mu_0 n_0 m_i)^{-1/2} \f$, balancing the \f$ B \f$-\f$ V \f$ off-diagonal Jacobian blocks at \f$ v_A \f$) | real |
!! | `temp_scale=-1`    | Temperature scaling factor (<0 for automatic acoustic-balanced scaling \f$ v_{\text{scale}} \sqrt{m_i T_0 / k_B} \f$, balancing the \f$ V \f$-\f$ T \f$ off-diagonal Jacobian blocks symmetrically at \f$ c_s \f$) | real |
!! | `xmhd_qcache=1`    | Quadrature implementation of the NL residual and the Jacobian: 0 = evaluate basis functions directly at every quadrature point (reference implementation), 1 = precomputed quadrature-point cache (reference basis tables + per-cell geometry; used for the NL residual and for the Jacobian of all levels on the finest mesh). Both give the same result to round-off. See the BLAS threading note below | int |
!! | `xmhd_jac_posmap=1` | Precompute the CSR positions of local Jacobian entries for native matrices (0 = off: search the column list for every entry). Uses `4*sum(nce_s*nce_t)` bytes per cell and level (eg. 25 KB per cell for tets at p=3) | int |
!! | `xmhd_jac_posmap_maxmb=1024` | Memory cap of the position map per level and per MPI rank [MB] (neg for no limit). A level whose map would exceed it assembles by searching the column lists instead. The cap applies to each level separately, so the total can reach the cap times the number of levels (eg. ~3 GB per rank for p=4 with p-multigrid down to p=2) | real |
!! | `xmhd_coarse_quad=F` | **Experimental, off by default**: integrate the Jacobian of coarse polynomial MG levels with their own (lower order) quadrature rule instead of the finest level's. Changes the preconditioner, not the solution; MG convergence has only been checked on simple cases | bool |
!!
!! @note **BLAS threading.** The Jacobian forms its local matrices with many small BLAS `dgemm` calls from
!! inside OpenMP parallel regions, so the BLAS library must run single-threaded there. The OpenBLAS built by
!! `build_libs.py` (single-threaded, `USE_THREAD=0`, by default; OpenMP, `USE_OPENMP=1`, with `--oblas_threads`),
!! other OpenMP builds of OpenBLAS (eg. Ubuntu's `libopenblas0-openmp`) and MKL do this automatically. With
!! a pthreads-threaded OpenBLAS (eg. Ubuntu's default `libopenblas0-pthread`) set `OPENBLAS_NUM_THREADS=1`,
!! otherwise every small GEMM is threaded and the Jacobian build stops scaling with the number of OpenMP threads.
!
!------------------------------------------------------------------------------
SUBROUTINE xmhd_read_settings(dt,lin_tol,nl_tol,rst_ind,nsteps,rst_freq,nclean,maxextrap,ittarget,nl_update, &
  xml_root_in,allow_missing_nml)
real(r8), intent(out) :: dt !< Initial timestep
real(r8), intent(out) :: lin_tol !< Linear solver tolerance
real(r8), intent(out) :: nl_tol !< Nonlinear solver tolerance
integer(i4), intent(out) :: rst_ind !< Index of file for restart (rst_ind>0)
integer(i4), intent(out) :: nsteps !< Number of timesteps
integer(i4), intent(out) :: rst_freq !< Frequency to save restart files
integer(i4), intent(out) :: nclean !< Frequency to clean divergence
integer(i4), intent(out) :: maxextrap !< Extrapolation order for initial guess
integer(i4), intent(out) :: ittarget !< Maximum number of linear iterations
integer(i4), intent(out) :: nl_update !< Maximum number of linear iterations
TYPE(xml_node), POINTER, OPTIONAL, INTENT(in) :: xml_root_in !< Optional XML root or pre node overriding oft_env%xml
LOGICAL, OPTIONAL, INTENT(in) :: allow_missing_nml !< Allow missing xmhd_options namelist (keep defaults)?
integer(i4) :: io_unit,ierr
real(r8) :: nu_perp !< Legacy name for `nu_visc` (deprecated)
LOGICAL :: allow_missing
TYPE(xml_node), POINTER :: xml_src
TYPE(xml_node) :: empty_xml_node
!---
namelist/xmhd_options/xmhd_jcb,xmhd_advec,xmhd_adv_den,xmhd_adv_temp,xmhd_hall,xmhd_ohmic, &
  xmhd_visc_heat,xmhd_brag,xmhd_upwind,xmhd_therm_equil,bbc,vbc,nbc,tbc,visc_type,dt,eta, &
  eta_temp,nu_par,nu_visc,nu_perp,nu_gyro,d_dens,kappa_par,kappa_perp,nsteps,rst_freq,lin_tol,lin_rtol,nl_tol,nu_xmhd, &
  xmhd_nparts,nclean,rst_ind,maxextrap,ittarget,nl_update,mu_ion,me_factor,te_factor,xmhd_prefreq, &
  xmhd_monitor_div,xmhd_mfnk,xmhd_diss_centered,eta_hyper,d2_dens,gmres_ninner,gmres_maxits, &
  dt_max,xmhd_lin_bdf2,xmhd_lin_euler_start,vel_scale,temp_scale, &
  xmhd_si,xmhd_si_sound,xmhd_si_full,ew_forcing,ew_gamma,ew_alpha,ew_eta0,ew_eta_max, &
  xmhd_qcache,xmhd_hex_sf,xmhd_jac_posmap,xmhd_jac_posmap_maxmb,xmhd_coarse_quad, &
  xmhd_drag,xmhd_drag_stab,xmhd_nu_stab,xmhd_sv_tau_r,xmhd_sv_full,xmhd_pure_newton,xmhd_pure_newton_mass_b, &
  xmhd_v_subgrid
DEBUG_STACK_PUSH
!------------------------------------------------------------------------------
! Set defaults
!------------------------------------------------------------------------------
lin_tol=1.E-9_r8
lin_rtol=XMHD_DEF_LIN_RTOL
nl_tol=1.E-5_r8
ew_forcing=.FALSE.
ew_gamma=0.9d0
ew_alpha=1.5d0
ew_eta0=0.1d0
ew_eta_max=0.8d0
rst_ind=0
nsteps=2000
rst_freq=10
nclean=500
maxextrap=2
ittarget=60
nl_update=2
dt_max=-1.d0
nu_perp=-HUGE(nu_perp)
!------------------------------------------------------------------------------
! Read-in Parameters
!------------------------------------------------------------------------------
allow_missing=.FALSE.
IF(PRESENT(allow_missing_nml))allow_missing=allow_missing_nml
IF(TRIM(oft_env%ifile)/='none')THEN
  open(NEWUNIT=io_unit,FILE=oft_env%ifile,IOSTAT=ierr)
  IF(ierr==0)THEN
    read(io_unit,xmhd_options,IOSTAT=ierr)
    close(io_unit)
  ELSE
    ierr=-1
  END IF
ELSE
  ierr=-1
END IF
if(ierr<0)then
  if(.not.allow_missing)call oft_abort('No MHD options found in input file.','xmhd_read_settings',__FILE__)
  if(nu_visc<0.d0)nu_visc=1.d-2
end if
if(ierr>0)call oft_abort('Error parsing MHD options in input file.','xmhd_read_settings',__FILE__)
!---Legacy name for fluid viscosity
IF(nu_perp>-HUGE(nu_perp))THEN
  CALL oft_warn('"nu_perp" is deprecated, use "nu_visc" instead (value copied to "nu_visc")')
  nu_visc=nu_perp
END IF
IF(dt_max<0.d0)dt_max=dt
!---Look for xMHD node
xmhd_use_schur=.FALSE.
xmhd_schur_type=1
xmhd_schur_sv_scale=1.d0
xmhd_root_node=empty_xml_node
xmhd_pre_node=empty_xml_node
xml_src=>oft_env%xml
IF(PRESENT(xml_root_in))THEN
  IF(ASSOCIATED(xml_root_in))xml_src=>xml_root_in
END IF
IF(ASSOCIATED(xml_src))THEN
  IF(xml_src%associated())THEN
    CALL xml_get_element(xml_src,"xmhd",xmhd_root_node,ierr)
    IF(ierr==0)THEN
      !---Look for pre node
      CALL xml_get_element(xmhd_root_node,"pre",xmhd_pre_node,ierr)
    ELSE
      !---Allow caller to pass <xmhd> or <pre> node directly
      CALL xml_get_element(xml_src,"pre",xmhd_pre_node,ierr)
      IF(ierr==0)THEN
        xmhd_root_node=xml_src
      ELSE
        xmhd_pre_node=xml_src
      END IF
    END IF
    IF(xmhd_pre_node%associated())THEN
      CALL xmhd_parse_schur_xml(xmhd_pre_node,xmhd_use_schur,xmhd_schur_sv_scale,schur_type=xmhd_schur_type)
    END IF
  END IF
END IF
!------------------------------------------------------------------------------
! Check settings and setup
!------------------------------------------------------------------------------
m_ion=mu_ion*proton_mass ! Scale by proton mass
IF(m_ion<0.d0)CALL oft_abort('Invalid Ion mass','xmhd_read_settings',__FILE__)
IF(vel_scale==0.d0)CALL oft_abort('Velocity scale "vel_scale" must be non-zero (<0 for automatic)', &
  'xmhd_read_settings',__FILE__)
IF(temp_scale==0.d0)CALL oft_abort('Temperature scale "temp_scale" must be non-zero (<0 for automatic)', &
  'xmhd_read_settings',__FILE__)
CALL xmhd_validate_si_ew(xmhd_si,xmhd_si_sound,lin_rtol,ew_forcing, &
  ew_gamma,ew_alpha,ew_eta0,ew_eta_max,'xmhd_read_settings')
!---Check viscosity type
SELECT CASE(visc_type)
  CASE('kin')
    visc_itype=1
  CASE('iso')
    visc_itype=2
  CASE DEFAULT
    CALL oft_abort('Unknown viscosity type','xmhd_read_settings',__FILE__)
END SELECT
!---Disable JxB if no B advance
IF(.NOT.xmhd_adv_b)THEN
  xmhd_jcb=.FALSE.
  eta_hyper=-1.d0
END IF
IF(.NOT.xmhd_adv_den)d2_dens=-1.d0
IF(.NOT.xmhd_two_temp)xmhd_therm_equil=.FALSE.
IF((xmhd_jac_posmap<0).OR.(xmhd_jac_posmap>1))CALL oft_abort('Invalid "xmhd_jac_posmap" (0 or 1)', &
  'xmhd_read_settings',__FILE__)
IF((xmhd_qcache<0).OR.(xmhd_qcache>1))CALL oft_abort('Invalid "xmhd_qcache" (0 or 1)', &
  'xmhd_read_settings',__FILE__)
fem_qcache_use_hex_sf=xmhd_hex_sf
CALL xmhd_setup_regions
DEBUG_STACK_POP
END SUBROUTINE xmhd_read_settings
!------------------------------------------------------------------------------
!> Check physics settings before a time-dependent run
!!
!! Aborts if the fluid viscosity (`nu_visc`) has not been set, or if upwinding is requested
!! for an advected field whose diffusivity is not positive, which the upwinding weight requires
!! (see \ref doc_mug_xmhd_eqns_upwind).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_check_settings()
IF(nu_visc<0.d0)CALL oft_abort('Fluid viscosity "nu_visc" must be set (0 for none)', &
  'xmhd_check_settings',__FILE__)
IF(xmhd_upwind)THEN
  IF(xmhd_advec.AND.(nu_visc<=0.d0))CALL oft_abort('Upwinding requires "nu_visc>0" when advection is enabled', &
    'xmhd_check_settings',__FILE__)
  IF(xmhd_adv_den.AND.(d_dens<=0.d0))CALL oft_abort('Upwinding requires "d_dens>0" when density is advanced', &
    'xmhd_check_settings',__FILE__)
  IF(xmhd_adv_temp)THEN
    IF(kappa_perp(1)<=0.d0)CALL oft_abort('Upwinding requires "kappa_perp(1)>0" when temperature is advanced', &
      'xmhd_check_settings',__FILE__)
    IF(xmhd_two_temp.AND.(kappa_perp(2)<=0.d0))CALL oft_abort( &
      'Upwinding requires "kappa_perp(2)>0" when electron temperature is advanced','xmhd_check_settings',__FILE__)
  END IF
END IF
END SUBROUTINE xmhd_check_settings
!------------------------------------------------------------------------------
!> Main driver subroutine for extended MHD time advance
!!
!! Runtime options are set in the main input file using the group
!! `xmhd_options` group, see \ref xmhd_read_settings.
!------------------------------------------------------------------------------
subroutine xmhd_run(initial_fields,driver,probes,profile_only,qcache_check)
TYPE(xmhd_sub_fields), INTENT(inout) :: initial_fields !< Initial conditions
CLASS(oft_xmhd_driver), OPTIONAL, INTENT(inout) :: driver !< Forcing object
CLASS(oft_xmhd_probe), OPTIONAL, INTENT(inout) :: probes !< Probe object
LOGICAL, OPTIONAL, INTENT(in) :: profile_only !< Profile operator timing and stop?
LOGICAL, OPTIONAL, INTENT(in) :: qcache_check !< Compare NL residual implementations (\ref xmhd_qcache_check) and stop?
!---H(Curl) + Grad(H^1) divout solver
TYPE(oft_hcurl_grad_divout) :: divout
!---Jacobian solver
type(oft_nksolver) :: nksolver
type(oft_native_gmres_solver), target :: solver
integer(i4) :: nlevels
integer(i4), allocatable, dimension(:) :: levels
!---Local variables
class(oft_vector), pointer :: u,v,up
type(xmhd_sub_fields) :: sub_fields
type(oft_hcurl_grad_rinterp), target :: Bfield
type(oft_hcurl_grad_dinterp) :: divfield
type(oft_timer) :: mytimer
real(r8), pointer :: vals(:)
integer(i4) :: i,j,k,ierr,io_unit,io_stat,rst_version,rst_tmp,baseit,nredo,nl_update
integer(i4) :: itcount(XMHD_ITCACHE)
real(r8) :: dt,dthist(XMHD_ITCACHE)
real(r8) :: mag,div_err,mer,merp,ver,verp,gerr,cerr,verr,elapsed_time
real(r8) :: fac,lramp,tflux,tcurr,t,dtin,div_error,jump_error,derror
real(r8) :: ndens,npart,temp_avg,tempe_avg,mesh_vol,tmpint(2),temp_rms
character(LEN=XMHD_RST_LEN) :: rst_char
LOGICAL :: force_refactor,exists,rst
TYPE(oft_h1_zeroi), TARGET :: h1_zeroi
!---Extrapolation fields
integer(i4) :: nextrap
real(r8), allocatable, dimension(:) :: extrapt
type(oft_vector_ptr), allocatable, dimension(:) :: extrap_fields
!---History file fields
TYPE(oft_bin_file) :: hist_file
integer(i4) :: hist_i4(3)
real(4) :: hist_r4(11)
!---Input variables
real(r8) :: lin_tol,nl_tol,scale_tmp(4)
integer(i4) :: rst_ind,nsteps,rst_freq,nclean,maxextrap,ittarget
DEBUG_STACK_PUSH
mg_mesh=>xmhd_ML_hcurl%ml_mesh
IF(.NOT.oft_3D_hcurl_cast(oft_hcurl,xmhd_ML_hcurl%current_level))CALL oft_abort("Invalid Curl FE object","xmhd_run",__FILE__)
IF(.NOT.oft_3D_lagrange_cast(oft_lagrange,xmhd_ML_lagrange%current_level))CALL oft_abort("Invalid Lagrange FE object","xmhd_run",__FILE__)
IF(.NOT.oft_3D_h1_cast(oft_hgrad,xmhd_ML_H1grad%current_level))CALL oft_abort("Invalid Grad FE object","xmhd_run",__FILE__)
mesh=>oft_hcurl%mesh
force_refactor=.FALSE.
!------------------------------------------------------------------------------
! Read-in Parameters
!------------------------------------------------------------------------------
IF(ASSOCIATED(initial_fields%Te))xmhd_two_temp=.TRUE.
CALL xmhd_read_settings(dt,lin_tol,nl_tol,rst_ind,nsteps,rst_freq,nclean,maxextrap,ittarget,nl_update)
CALL xmhd_check_settings
IF(den_scale<0.d0)den_scale=SQRT(initial_fields%Ne%dot(initial_fields%Ne)/REAL(initial_fields%Ne%ng,8))
IF(vel_scale<0.d0)THEN
  IF((den_scale>0.d0).AND.(m_ion>0.d0))THEN
    vel_scale=1.d0/SQRT(mu0*den_scale*m_ion)
  ELSE
    CALL oft_warn('Automatic vel_scale requires positive den_scale and m_ion; falling back to 1.E3')
    vel_scale=1.d3
  END IF
END IF
IF(temp_scale<0.d0)THEN
  temp_rms=0.d0
  IF(ASSOCIATED(initial_fields%Ti))temp_rms=SQRT(initial_fields%Ti%dot(initial_fields%Ti)/REAL(initial_fields%Ti%ng,r8))
  IF(xmhd_two_temp.AND.ASSOCIATED(initial_fields%Te))temp_rms=MAX(temp_rms, &
    SQRT(initial_fields%Te%dot(initial_fields%Te)/REAL(initial_fields%Te%ng,r8)))
  IF((temp_rms>0.d0).AND.(vel_scale>0.d0).AND.(m_ion>0.d0).AND.(k_boltz>0.d0))THEN
    ! Balance acoustic V-T Jacobian blocks symmetrically at c_s (|J_VT| = |J_TV|)
    temp_scale=vel_scale*SQRT(m_ion*temp_rms/k_boltz)
  ELSE
    temp_scale=1.d0
  END IF
END IF
IF((d2_dens>0.d0).AND.(n2_scale<0.d0))n2_scale=den_scale*(REAL(oft_lagrange%order,8)/mesh%hrms)**2
IF((eta_hyper>0.d0).AND.(j2_scale<0.d0))j2_scale=(REAL(oft_lagrange%order,8)/mesh%hrms)**2
!------------------------------------------------------------------------------
! Setup ML environment
!------------------------------------------------------------------------------
CALL xmhd_setup_rep
!------------------------------------------------------------------------------
! Create solver fields
!------------------------------------------------------------------------------
call oft_xmhd_create(u)
call oft_xmhd_create(up)
call oft_xmhd_create(v)
!------------------------------------------------------------------------------
! Create extrapolation fields
!------------------------------------------------------------------------------
IF(maxextrap>1)THEN
  ALLOCATE(extrap_fields(maxextrap),extrapt(maxextrap))
  DO i=1,maxextrap
    CALL oft_xmhd_create(extrap_fields(i)%f)
    extrapt(i)=0.d0
  END DO
  nextrap=0
END IF
!------------------------------------------------------------------------------
! Create divergence cleaner
!------------------------------------------------------------------------------
call xmhd_ML_hcurl_grad%vec_create(sub_fields%B)
CALL divout%setup(xmhd_ML_hcurl_grad,"grnd")
divout%pm=.TRUE.
IF(TRIM(bbc)=="ic")divout%keep_boundary=.TRUE.
!------------------------------------------------------------------------------
! Setup history file
!------------------------------------------------------------------------------
IF(oft_env%head_proc)THEN
  CALL hist_file%setup('xmhd.hist', desc="History file for non-linear xMHD run")
  CALL hist_file%add_field('ts',   'i4', desc="Time step index")
  CALL hist_file%add_field('lits', 'i4', desc="Linear iteration count")
  CALL hist_file%add_field('nlits','i4', desc="Non-linear iteration count")
  CALL hist_file%add_field('time', 'r4', desc="Simulation time [s]")
  CALL hist_file%add_field('tflux','r4', desc="Toroidal flux [Wb]")
  CALL hist_file%add_field('tcurr','r4', desc="Toroidal current [A*mu0]")
  CALL hist_file%add_field('men',  'r4', desc="Magnetic energy [J*(2*mu0)]")
  CALL hist_file%add_field('jerr', 'r4', desc="Magnetic jump error")
  CALL hist_file%add_field('derr', 'r4', desc="Magnetic div error")
  CALL hist_file%add_field('ven',  'r4', desc="Kinetic energy [J]")
  CALL hist_file%add_field('ne',   'r4', desc="Average density [m^-3]")
  CALL hist_file%add_field('ti',   'r4', desc="Average ion temperature [eV]")
  CALL hist_file%add_field('te',   'r4', desc="Average electron temperature [eV]")
  CALL hist_file%add_field('stime','r4', desc="Walltime [s]")
END IF
!------------------------------------------------------------------------------
! Import initial fields
!------------------------------------------------------------------------------
dtin=dt
104 FORMAT (I XMHD_RST_LEN.XMHD_RST_LEN)
WRITE(rst_char,104)rst_ind
READ(rst_char,104,IOSTAT=io_stat)rst_tmp
IF((io_stat/=0).OR.(rst_tmp/=rst_ind))CALL oft_abort("Step count exceeds format width", "xmhd_run", __FILE__)
rst=oft_file_exist(TRIM('xMHD_'//rst_char//'.rst'))
IF(rst.AND.(rst_ind/=0))THEN
  CALL oft_xmhd_rst_load(u, 'xMHD_'//rst_char//'.rst', 'U', t, dt, rst_version_out=rst_version)
  IF(PRESENT(driver))CALL driver%rst_load('xMHD_'//rst_char//'.rst')
  IF(rst_version<2)THEN
    dt = dt*2.d0
  END IF
  IF(dt>dtin)dt=dtin
  !---Setup history file
  IF(oft_env%head_proc)THEN
    INQUIRE(FILE='xmhd.hist',EXIST=exists)
    IF(.NOT.exists)THEN
      CALL oft_warn('No "xmhd.hist" file present for restart, new file created.')
      CALL hist_file%write_header
    END IF
  END IF
ELSE
  IF(rst_ind>0)CALL oft_abort('Restart does not exist.','xmhd_run',__FILE__)
  CALL initial_fields%V%scale(1.d0/vel_scale)
  CALL initial_fields%Ne%scale(1.d0/den_scale)
  IF(ASSOCIATED(initial_fields%Ti))CALL initial_fields%Ti%scale(1.d0/temp_scale)
  IF(xmhd_two_temp.AND.ASSOCIATED(initial_fields%Te))CALL initial_fields%Te%scale(1.d0/temp_scale)
  CALL oft_xmhd_push(initial_fields,u)
  t=0.d0
  !---Create initial conditions restart file
  WRITE(rst_char,104)0
  CALL oft_xmhd_rst_save(u, t, dt, 'xMHD_'//rst_char//'.rst', 'U')
  IF(PRESENT(driver))CALL driver%rst_save('xMHD_'//rst_char//'.rst')
  !---Setup history file
  IF(oft_env%head_proc)CALL hist_file%write_header
END IF
IF(oft_env%head_proc)CALL hist_file%open ! Open history file
itcount=ittarget
dthist=dt
xmhd_opdt=dt
!------------------------------------------------------------------------------
! Setup Operators
!------------------------------------------------------------------------------
call xmhd_alloc_ops
jac_dt=dt/2.d0
!---Quadrature-point cache of the finest level
IF(xmhd_qcache>0)CALL xmhd_qcache_setup(oft_xmhd_ops)
!---Force velocity to zero in solid regions
IF(xmhd_rw)THEN
  NULLIFY(vals)
  DO j=1,3
    CALL u%get_local(vals,j+2)
    DO i=1,oft_lagrange%ne
      IF(oft_xmhd_ops%solid_node(i))vals(i)=0.d0
    END DO
    CALL u%restore_local(vals,j+2)
  END DO
  DEALLOCATE(vals)
END IF
ALLOCATE(neg_flag(3,mesh%nc),neg_source(3,mesh%nc))
neg_flag=0.d0
neg_source=0.d0
NULLIFY(xmhd_si_ref,xmhd_si_b_src)
IF(ALLOCATED(xmhd_si_b_vlag))DEALLOCATE(xmhd_si_b_vlag)
call xmhd_set_ops(u)
!------------------------------------------------------------------------------
! Compute energies
!------------------------------------------------------------------------------
mesh_vol=SUM(mesh%cv)
mesh_vol=oft_mpi_sum(mesh_vol)
!
oft_xmhd_ops%A%dt=-ABS(dt/2.d0)
CALL oft_xmhd_ops%A%apply(u,v)
!---Get diagnostics
mer=oft_xmhd_ops%A%diag_vals(1)/2.d0
ver=oft_xmhd_ops%A%diag_vals(2)*m_ion/2.d0
tflux=oft_xmhd_ops%A%diag_vals(3)
tcurr=oft_xmhd_ops%A%diag_vals(4)
npart=oft_xmhd_ops%A%diag_vals(5)/mesh_vol
temp_avg=oft_xmhd_ops%A%diag_vals(6)/mesh_vol
IF(xmhd_two_temp)THEN
  tempe_avg=oft_xmhd_ops%A%diag_vals(7)/mesh_vol
ELSE
  tempe_avg=-1.d0
END IF
!
IF(xmhd_monitor_div)THEN
  CALL oft_xmhd_pop(u,sub_fields)
  Bfield%u=>sub_fields%B
  CALL Bfield%setup(oft_hcurl,oft_hgrad)
  !---Compute jump error
  jump_error=hcurl_grad_jump_error(xmhd_ML_hcurl_grad%current_level,sub_fields%B,oft_hcurl%quad%order)
  divfield%u=>sub_fields%B
  CALL divfield%setup(oft_hcurl,oft_hgrad)
  derror=scal_energy(mesh,divfield,oft_hcurl%quad%order)
ELSE
  jump_error=-1.d0
  derror=-1.d0
END IF
!---Setup B-norm
IF(.NOT.xmhd_bnorm_force)THEN
  IF(.NOT.xmhd_monitor_div)CALL oft_xmhd_pop(u,sub_fields)
  CALL xmhd_ML_H1grad%vec_create(divout%bnorm)
  CALL hcurl_grad_div(xmhd_ML_hcurl_grad%current_level,sub_fields%B,divout%bnorm)
  h1_zeroi%ML_H1_rep=>xmhd_ML_H1grad
  CALL h1_zeroi%apply(divout%bnorm)
END IF
!------------------------------------------------------------------------------
! Print run information
!------------------------------------------------------------------------------
IF(oft_env%head_proc)THEN
100 FORMAT(2X,A,L1)
101 FORMAT(2X,2A)
102 FORMAT(2X,A,ES11.3)
  WRITE(*,*)
  WRITE(*,'(A)')'============================'
  WRITE(*,'(A)')'Starting non-linear xMHD run'
  WRITE(*,100)'Lorentz    = ',xmhd_jcb
  WRITE(*,100)'V-Advec    = ',xmhd_advec
  WRITE(*,100)'B-Adv      = ',xmhd_adv_b
  WRITE(*,100)'N-Adv      = ',xmhd_adv_den
  WRITE(*,100)'T-Adv      = ',xmhd_adv_temp
  IF(xmhd_two_temp)THEN
    WRITE(*,100)'Two Temp   = ',xmhd_two_temp
  ELSE
    WRITE(*,102)'Te/Ti    = ',te_factor
  END IF
  WRITE(*,100)'Hall       = ',xmhd_hall
  WRITE(*,100)'Ohmic      = ',xmhd_ohmic
  WRITE(*,100)'Visc Heat  = ',xmhd_visc_heat
  WRITE(*,100)'Upwinding  = ',xmhd_upwind
  WRITE(*,101)'B-BC       = ',bbc
  WRITE(*,101)'V-BC       = ',vbc
  IF(xmhd_adv_den)WRITE(*,101) 'N-BC       = ',nbc
  IF(xmhd_adv_temp)WRITE(*,101)'T-BC       = ',tbc
  WRITE(*,102)'t0         = ',t
  WRITE(*,102)'dt         = ',dt
  WRITE(*,102)'eta0       = ',eta
  WRITE(*,102)'eta0_Temp  = ',eta_temp
  WRITE(*,101)'visc_type  = ',visc_type
  WRITE(*,102)'  nu_par   = ',nu_par
  WRITE(*,102)'  nu_visc  = ',nu_visc
  IF(xmhd_adv_den)WRITE(*,102)'D_dens     = ',d_dens
  IF(xmhd_adv_temp)THEN
    IF(xmhd_two_temp)THEN
      WRITE(*,102)'kappa_par_i  = ',kappa_par(1)
      WRITE(*,102)'kappa_perp_i = ',kappa_perp(1)
      WRITE(*,102)'kappa_par_e  = ',kappa_par(2)
      WRITE(*,102)'kappa_perp_e = ',kappa_perp(2)
    ELSE
      WRITE(*,102)'kappa_par  = ',kappa_par(1)
      WRITE(*,102)'kappa_perp = ',kappa_perp(1)
    END IF
  END IF
  IF(temp_floor>0.d0)WRITE(*,102)'temp_floor = ',temp_floor
  IF(den_floor>0.d0)WRITE(*,102)'den_floor  = ',den_floor
  WRITE(*,102)'L-Tol      = ',lin_tol
  IF(lin_rtol/=XMHD_DEF_LIN_RTOL)WRITE(*,102)'L-RTol     = ',lin_rtol
  WRITE(*,102)'NL-Tol     = ',nl_tol
  IF(ew_forcing)THEN
    WRITE(*,100)'EW-Forcing = ',ew_forcing
    WRITE(*,102)'  ew_eta0  = ',ew_eta0
    WRITE(*,102)'  ew_max   = ',ew_eta_max
  END IF
  WRITE(*,102)'vel_scale  = ',vel_scale
  WRITE(*,102)'temp_scale = ',temp_scale
  IF(xmhd_si>0.d0)WRITE(*,102)'xmhd_si    = ',xmhd_si
  IF(xmhd_si_sound>0.d0)WRITE(*,102)'xmhd_si_s  = ',xmhd_si_sound
  WRITE(*,102)'Mag Energy = ',mer
  WRITE(*,102)'Kin Energy = ',ver
  IF(xmhd_monitor_div)WRITE(*,'(2X,A,2ES11.3)')'Div Error  = ',derror,jump_error
  WRITE(*,102)'# B-DOFs   = ',REAL(oft_hcurl%global%ne+oft_hgrad%global%ne,8)
  WRITE(*,102)'# V-DOFs   = ',REAL(3*oft_lagrange%global%ne,8)
  WRITE(*,102)'# N-DOFs   = ',REAL(oft_lagrange%global%ne,8)
  WRITE(*,102)'# T-DOFs   = ',REAL(oft_lagrange%global%ne,8)
  WRITE(*,'(A)')'============================'
  WRITE(*,*)
END IF
IF(PRESENT(profile_only))THEN
  IF(profile_only)CALL xmhd_profile(u)
END IF
IF(PRESENT(qcache_check))THEN
  IF(qcache_check)THEN
    CALL xmhd_qcache_check(u,dt)
    CALL xmhd_qcache_free
    CALL oft_finalize()
  END IF
END IF
!------------------------------------------------------------------------------
! Setup linear solver
!------------------------------------------------------------------------------
IF(xmhd_mfnk)THEN
  CALL up%set(1.d0)
  CALL up%set(mesh%hrms, iblock=1)
  CALL up%set(mesh%hrms, iblock=2)
  CALL mfmat%setup(u,oft_xmhd_ops%A,up)
  mfmat%b0=1.d-5
  solver%A=>mfmat
ELSE
  solver%A=>oft_xmhd_ops%J
END IF
solver%its=gmres_maxits
solver%atol=lin_tol
solver%rtol=lin_rtol
solver%itplot=1
solver%nrits=gmres_ninner
solver%pm=oft_env%pm
!------------------------------------------------------------------------------
! Setup Preconditioner
!------------------------------------------------------------------------------
nlevels=xmhd_nlevels-xmhd_minlev+1
NULLIFY(solver%pre)
IF(xmhd_use_schur)THEN
  CALL xmhd_init_schur_pre(solver%pre,nlevels)
ELSE IF(nlevels==1)THEN
  IF(xmhd_pre_node%associated())THEN
    CALL create_solver_xml(solver%pre,xmhd_pre_node)
  ELSE
    CALL create_diag_pre(solver%pre)
  END IF
ELSE
  ALLOCATE(levels(nlevels))
  levels=(/(i,i=xmhd_minlev,xmhd_nlevels)/)
  xmhd_ml_vecspace%ML_FE_rep=>ML_xmhd_rep
  CALL create_mlpre(solver%pre,ml_J,levels,nlevels=nlevels, &
    ml_vecspace=xmhd_ml_vecspace, &
    stype=2,nu=nu_xmhd(xmhd_minlev:xmhd_nlevels),xml_root=xmhd_pre_node)
  DEALLOCATE(levels)
END IF
xmhd_pre=>solver%pre
IF(.NOT.xmhd_use_schur)xmhd_pre%A=>oft_xmhd_ops%J
!------------------------------------------------------------------------------
! Setup Newton solver
!------------------------------------------------------------------------------
nksolver%A=>oft_xmhd_ops%A
nksolver%J_inv=>solver
nksolver%its=30
nksolver%atol=nl_tol
nksolver%rtol=1.d-20 ! Disable relative tolerance
nksolver%ew_forcing=ew_forcing
nksolver%ew_gamma=ew_gamma
nksolver%ew_alpha=ew_alpha
nksolver%ew_eta0=ew_eta0
nksolver%ew_eta_max=ew_eta_max
IF(xmhd_mfnk)THEN
  nksolver%J_update=>xmhd_mfnk_update
  nksolver%up_freq=1
ELSE
  nksolver%J_update=>xmhd_set_ops
  nksolver%up_freq=4
END IF
!------------------------------------------------------------------------------
! Begin time stepping
!------------------------------------------------------------------------------
baseit=-1
nredo=0
DO i=1,nsteps
    merp=mer
    verp=ver
    !---Clean accumulated divergence error
    IF(MOD(rst_ind+i,nclean)==0)THEN
      CALL oft_xmhd_pop(u,sub_fields)
      IF(oft_env%head_proc.AND.(oft_env%pm.OR.oft_debug_print(1)))WRITE(*,*)'  Cleaning Divergence'
      CALL divout%apply(sub_fields%B)
      CALL oft_xmhd_push(sub_fields,u)
    END IF
    IF(oft_env%head_proc)CALL mytimer%tick
    !---Update extrapolation fields
    IF(maxextrap>1)THEN
      DO j=maxextrap,2,-1
        CALL extrap_fields(j)%f%add(0.d0,1.d0,extrap_fields(j-1)%f)
        extrapt(j)=extrapt(j-1)
      END DO
      IF(nextrap<maxextrap)nextrap=nextrap+1
      CALL extrap_fields(1)%f%add(0.d0,1.d0,u)
      extrapt(1)=t
    END IF
    !---Source terms for floor values
    neg_source=neg_source/2.d0
    DO j=1,mesh%nc
      IF(neg_source(1,j)<1.d-2)neg_source(1,j)=0.d0
      IF(neg_source(2,j)<1.d-2)neg_source(2,j)=0.d0
      IF(neg_source(3,j)<1.d-2)neg_source(3,j)=0.d0
      IF(neg_flag(1,j)>0.d0)neg_source(1,j)=MAX(neg_source(1,j),MIN(2.d0,neg_flag(1,j)))
      IF(neg_flag(2,j)>0.d0)neg_source(2,j)=MAX(neg_source(2,j),MIN(2.d0,neg_flag(2,j)))
      IF(neg_flag(3,j)>0.d0)neg_source(3,j)=MAX(neg_source(3,j),MIN(2.d0,neg_flag(3,j)))
    END DO
    k=COUNT(neg_source(1,:)>0.d0)
    IF(k>0)WRITE(*,*)oft_env%rank,'N-FLOOR cells  ',k
    k=COUNT(neg_source(2,:)>0.d0)
    IF(k>0)WRITE(*,*)oft_env%rank,'T-FLOOR cells  ',k
    IF(xmhd_two_temp)THEN
      k=COUNT(neg_source(3,:)>0.d0)
      IF(k>0)WRITE(*,*)oft_env%rank,'Te-FLOOR cells ',k
    END IF
    neg_flag=0.d0
!------------------------------------------------------------------------------
! Perform NL Advance
!------------------------------------------------------------------------------
    !---Save start-of-step state before operator updates and retry loop
    CALL up%add(0.d0,1.d0,u)
    IF((xmhd_si>0.d0).OR.(xmhd_si_sound>0.d0))THEN
      xmhd_si_ref=>up
      CALL xmhd_update_si_b_vlag(up)
    END IF
    IF(i==2)xmhd_opcount=0
    IF(MOD(xmhd_opcount,xmhd_prefreq)==0.OR.ABS(xmhd_opdt-dt)/dt>.15d0)xmhd_opcount=0
    !---Update preconditioning matrices if necessary
    IF(xmhd_mfnk.AND.xmhd_opcount/=0.AND.(nksolver%lits>baseit+1.OR.nksolver%nlits>=nl_update))THEN
       IF(oft_env%head_proc)WRITE(*,*)'Update Jacobian',nksolver%lits,baseit,nredo
       IF(nredo<1)THEN
         jac_dt=dt/2.d0
         xmhd_skip_update=.FALSE.
         CALL xmhd_set_ops(u)
         xmhd_skip_update=.TRUE.
         baseit=-1
         nredo=nredo+1
       ELSE
         xmhd_opcount=0
       END IF
    END IF
    IF(xmhd_opcount==0)THEN
      jac_dt=dt/2.d0
      xmhd_skip_update=.FALSE.
      CALL xmhd_set_ops(u)
      xmhd_skip_update=.TRUE.
      IF(rst_ind==0.AND.i<3*xmhd_prefreq)force_refactor=.TRUE.
      CALL xmhd_pre%update(force_refactor)
      force_refactor=.FALSE.
      xmhd_opdt=dt
      xmhd_opcount=0
      baseit=-1
      nredo=0
    END IF
    xmhd_opcount=xmhd_opcount+1
    !---Retry loop for solver failure
    DO j=1,4
      !---Compute metric to get RHS
      IF(xmhd_hall.OR.xmhd_upwind)NULLIFY(oft_xmhd_ops%A%up)
      oft_xmhd_ops%A%dt=-abs(dt/2.d0)
      CALL oft_xmhd_ops%A%apply(u,v)
      !---Get diagnostics
      mer=oft_xmhd_ops%A%diag_vals(1)/2.d0
      ver=oft_xmhd_ops%A%diag_vals(2)*m_ion/2.d0
      tflux=oft_xmhd_ops%A%diag_vals(3)
      tcurr=oft_xmhd_ops%A%diag_vals(4)
      npart=oft_xmhd_ops%A%diag_vals(5)/mesh_vol
      temp_avg=oft_xmhd_ops%A%diag_vals(6)/mesh_vol
      IF(xmhd_two_temp)tempe_avg=oft_xmhd_ops%A%diag_vals(7)/mesh_vol
      !---Extrapolate solution
      IF(maxextrap>1)CALL vector_extrapolate(extrapt,extrap_fields,nextrap,t+dt,u)
      !---Apply driver BCs
      IF(PRESENT(driver))THEN
        CALL driver%apply(up,u,v,t,dt)
      END IF
      !---Solve Non-linear system
      IF(xmhd_hall.OR.xmhd_upwind)oft_xmhd_ops%A%up=>up
      oft_xmhd_ops%A%dt=abs(dt/2.d0)
      jac_dt=dt/2.d0
      CALL nksolver%apply(u,v)
      IF(nksolver%cits<0)THEN
        !---Apply new floor source
        DO k=1,mesh%nc
          IF(neg_flag(1,k)>0.d0)neg_source(1,k)=MAX(neg_source(1,k),MIN(2.d0,neg_flag(1,k)))
          IF(neg_flag(2,k)>0.d0)neg_source(2,k)=MAX(neg_source(2,k),MIN(2.d0,neg_flag(2,k)))
          IF(neg_flag(3,k)>0.d0)neg_source(3,k)=MAX(neg_source(3,k),MIN(2.d0,neg_flag(3,k)))
        END DO
        neg_flag=0.d0
        !
        CALL u%add(0.d0,1.d0,up)
        dt=dt/2.d0
        jac_dt=dt/2.d0
        xmhd_skip_update=.FALSE.
        CALL xmhd_set_ops(u)
        xmhd_skip_update=.TRUE.
        CALL xmhd_pre%update(force_refactor)
        force_refactor=.FALSE.
        xmhd_opdt=dt
        xmhd_opcount=0
        itcount=ittarget
        dthist=dt
      ELSE
        EXIT
      END IF
      IF(j==4)CALL oft_abort('NL Solver failed to converge.','xmhd_run',__FILE__)
    END DO
!------------------------------------------------------------------------------
! Compute energies and fluxes
!------------------------------------------------------------------------------
    !---Compute divergence error
    IF(xmhd_monitor_div)THEN
      CALL oft_xmhd_pop(up,sub_fields)
      Bfield%u=>sub_fields%B
      CALL Bfield%setup(oft_hcurl,oft_hgrad)
      !---Compute jump error
      jump_error=hcurl_grad_jump_error(xmhd_ML_hcurl_grad%current_level,sub_fields%B,oft_hcurl%quad%order)
      divfield%u=>sub_fields%B
      CALL divfield%setup(oft_hcurl,oft_hgrad)
      derror=scal_energy(mesh,divfield,oft_hcurl%quad%order)
    END IF
!------------------------------------------------------------------------------
! Write out initial solution progress
!------------------------------------------------------------------------------
    IF(oft_env%head_proc)THEN
      elapsed_time=mytimer%tock()
      hist_i4=(/rst_ind+i-1,nksolver%lits,nksolver%nlits/)
      hist_r4=REAL([t,tflux,tcurr,mer,jump_error,derror,ver,npart,temp_avg,tempe_avg,elapsed_time],4)
103 FORMAT(' Timestep',I8,ES14.6,2X,I4,2X,I4,F12.3,ES12.2)
      WRITE(*,103)rst_ind+i,t+dt,nksolver%lits,nksolver%nlits,elapsed_time,dt
      IF(oft_debug_print(1))WRITE(*,*)
      CALL hist_file%write(data_i4=hist_i4, data_r4=hist_r4)
      CALL hist_file%flush
    END IF
    !---Process probes
    IF(PRESENT(probes))THEN
      CALL oft_xmhd_pop(up,initial_fields)
      CALL initial_fields%V%scale(vel_scale)
      CALL initial_fields%Ne%scale(den_scale)
      IF(ASSOCIATED(initial_fields%Ti))CALL initial_fields%Ti%scale(temp_scale)
      IF(xmhd_two_temp.AND.ASSOCIATED(initial_fields%Te))CALL initial_fields%Te%scale(temp_scale)
      CALL probes%apply(initial_fields,t)
    END IF
!------------------------------------------------------------------------------
! Update time step and current time
!------------------------------------------------------------------------------
    IF(baseit<0)baseit=nksolver%lits
    itcount(MOD(i,XMHD_ITCACHE)+1)=nksolver%lits
    dthist(MOD(i,XMHD_ITCACHE)+1)=dt
    t=t+dt
    dt=ittarget*SUM(dthist)/SUM(itcount)
    IF(dt>dt_max)dt=dt_max
    IF(dt<1.d-12)CALL oft_abort('Time step dropped too low!','xmhd_run',__FILE__)
!------------------------------------------------------------------------------
! Write dump file
!------------------------------------------------------------------------------
    IF(MOD(i,rst_freq)==0)THEN
      IF(oft_env%head_proc)CALL mytimer%tick
      !---Create restart file
      WRITE(rst_char,104)rst_ind+i
      READ(rst_char,104,IOSTAT=io_stat)rst_tmp
      IF((io_stat/=0).OR.(rst_tmp/=rst_ind+i))CALL oft_abort("Step count exceeds format width", "xmhd_run", __FILE__)
      CALL oft_xmhd_rst_save(u, t, dt, 'xMHD_'//rst_char//'.rst', 'U')
      IF(PRESENT(driver))CALL driver%rst_save('xMHD_'//rst_char//'.rst')
      IF(oft_env%head_proc)THEN
        elapsed_time=mytimer%tock()
        WRITE(*,'(2X,A,F12.3)')'I/O Time = ',elapsed_time
        CALL hist_file%flush
        IF(PRESENT(probes))CALL probes%flush
      END IF
    END IF
END DO
IF(oft_env%head_proc)CALL hist_file%close
CALL oft_xmhd_pop(u,initial_fields)
CALL initial_fields%V%scale(vel_scale)
CALL initial_fields%Ne%scale(den_scale)
IF(ASSOCIATED(initial_fields%Ti))CALL initial_fields%Ti%scale(temp_scale)
IF(xmhd_two_temp.AND.ASSOCIATED(initial_fields%Te))CALL initial_fields%Te%scale(temp_scale)
!---Clear up memory
CALL nksolver%delete
NULLIFY(xmhd_pre)
CALL solver%delete(.TRUE.)
CALL divout%delete
CALL xmhd_clear_b_proj_cache()
!--- solver fields
NULLIFY(xmhd_si_ref,xmhd_si_b_src)
IF(ALLOCATED(xmhd_si_b_vlag))DEALLOCATE(xmhd_si_b_vlag)
CALL u%delete
CALL up%delete
CALL v%delete
DEALLOCATE(u,up,v)
!--- plotting fields
CALL sub_fields%B%delete
DEALLOCATE(sub_fields%B)
!--- interpolation objects
CALL Bfield%delete
CALL divfield%delete
!--- extrapolation fields
IF(maxextrap>1)THEN
  DO i=1,maxextrap
    CALL extrap_fields(i)%f%delete
    DEALLOCATE(extrap_fields(i)%f)
  END DO
  DEALLOCATE(extrap_fields,extrapt)
END IF
!--- quadrature-point caches
CALL xmhd_qcache_free
DEBUG_STACK_POP
end subroutine xmhd_run
!------------------------------------------------------------------------------
!> Main driver subroutine for extended MHD time advance
!!
!! Runtime options are set in the main input file using the group `xmhd_options` group,
!! see \ref xmhd_run.
!!
!! @note This method assumes that [B0, V0, Ne0, Ti0, Te0] constitute an
!! equilibrium.
!------------------------------------------------------------------------------
subroutine xmhd_lin_run(equil_fields,pert_fields,escale)
TYPE(xmhd_sub_fields), INTENT(inout) :: equil_fields !< Equilibrium fields
TYPE(xmhd_sub_fields), INTENT(inout) :: pert_fields !< Perurbed fields
REAL(r8), OPTIONAL, INTENT(in) :: escale !< Desired total energy to be used for rescaling (optional)
!---H(Curl) + Grad(H^1) divout solver
TYPE(oft_hcurl_grad_divout) :: divout
!---Jacobian solver
type(oft_native_gmres_solver), target :: solver
integer(i4) :: nlevels
integer(i4), allocatable, dimension(:) :: levels
!---Local variables
class(oft_vector), pointer :: du,u0,v,un1,un2,dutmp
type(xmhd_sub_fields) :: sub_fields
type(oft_hcurl_grad_rinterp) :: Bfield
type(oft_hcurl_grad_dinterp) :: divfield
type(oft_xmhd_massmatrix) :: mop
type(oft_timer) :: mytimer
integer(i4) :: i,j,ierr,io_unit,io_stat,rst_tmp,nl_update
integer(i4) :: itcount(XMHD_ITCACHE)
real(r8) :: dt,dthist(XMHD_ITCACHE)
real(r8) :: mag,div_err,mer,merp,ver,verp,gerr,cerr,verr,elapsed_time
real(r8) :: fac,lramp,tflux,tcurr,t,dtin,div_error,jump_error,derror,de_scale
real(r8) :: ndens,npart,temp_avg,tempe_avg,mesh_vol,temp_rms
real(r8), pointer, dimension(:) :: vals => NULL()
character(LEN=XMHD_RST_LEN) :: rst_char
TYPE(hdf5_file) :: rst_fh
character(LEN=OFT_SLEN) :: comm_line
!---Extrapolation fields
integer(i4) :: nextrap
real(r8), allocatable, dimension(:) :: extrapt
type(oft_vector_ptr), allocatable, dimension(:) :: extrap_fields
!---History file fields
TYPE(oft_bin_file) :: hist_file
integer(i4) :: hist_i4(3)
real(4) :: hist_r4(11)
logical :: rst
!---Input variables
real(r8) :: lin_tol,nl_tol
integer(i4) :: rst_ind,nsteps,rst_freq,nclean,maxextrap,ittarget
logical :: use_bdf2
DEBUG_STACK_PUSH
IF(.NOT.oft_3D_hcurl_cast(oft_hcurl,xmhd_ML_hcurl%current_level))CALL oft_abort("Invalid Curl FE object","xmhd_lin_run",__FILE__)
IF(.NOT.oft_3D_lagrange_cast(oft_lagrange,xmhd_ML_lagrange%current_level))CALL oft_abort("Invalid Lagrange FE object","xmhd_lin_run",__FILE__)
IF(.NOT.oft_3D_h1_cast(oft_hgrad,xmhd_ML_H1grad%current_level))CALL oft_abort("Invalid Grad FE object","xmhd_lin_run",__FILE__)
mg_mesh=>xmhd_ML_hcurl%ml_mesh
mesh=>oft_hcurl%mesh
!------------------------------------------------------------------------------
! Read-in Parameters
!------------------------------------------------------------------------------
IF(ASSOCIATED(equil_fields%Te).AND.ASSOCIATED(pert_fields%Te))xmhd_two_temp=.TRUE.
IF(ASSOCIATED(equil_fields%Te).NEQV.ASSOCIATED(pert_fields%Te))CALL oft_abort( &
  "Te0 and dTe ICs are required for two temp.", "xmhd_lin_run", __FILE__)
CALL xmhd_read_settings(dt,lin_tol,nl_tol,rst_ind,nsteps,rst_freq,nclean,maxextrap,ittarget,nl_update)
IF(den_scale<0.d0)den_scale=SQRT(equil_fields%Ne%dot(equil_fields%Ne)/REAL(equil_fields%Ne%ng,8))
IF(vel_scale<0.d0)THEN
  IF((den_scale>0.d0).AND.(m_ion>0.d0))THEN
    vel_scale=1.d0/SQRT(mu0*den_scale*m_ion)
  ELSE
    CALL oft_warn('Automatic vel_scale requires positive den_scale and m_ion; falling back to 1.E3')
    vel_scale=1.d3
  END IF
END IF
IF(temp_scale<0.d0)THEN
  temp_rms=0.d0
  IF(ASSOCIATED(equil_fields%Ti))temp_rms=SQRT(equil_fields%Ti%dot(equil_fields%Ti)/REAL(equil_fields%Ti%ng,r8))
  IF(xmhd_two_temp.AND.ASSOCIATED(equil_fields%Te))temp_rms=MAX(temp_rms, &
    SQRT(equil_fields%Te%dot(equil_fields%Te)/REAL(equil_fields%Te%ng,r8)))
  IF((temp_rms>0.d0).AND.(vel_scale>0.d0).AND.(m_ion>0.d0).AND.(k_boltz>0.d0))THEN
    ! Balance acoustic V-T Jacobian blocks symmetrically at c_s (|J_VT| = |J_TV|)
    temp_scale=vel_scale*SQRT(m_ion*temp_rms/k_boltz)
  ELSE
    temp_scale=1.d0
  END IF
END IF
IF((d2_dens>0.d0).AND.(n2_scale<0.d0))n2_scale=den_scale*(REAL(oft_lagrange%order,8)/mesh%hrms)**2
IF((eta_hyper>0.d0).AND.(j2_scale<0.d0))j2_scale=(REAL(oft_lagrange%order,8)/mesh%hrms)**2
!---Force heating and conduction terms to zero
xmhd_ohmic=.FALSE.
xmhd_visc_heat=.FALSE.
xmhd_brag=.FALSE.
xmhd_linear=.TRUE.
xmhd_upwind=.FALSE.
xmhd_diss_centered=.TRUE.
use_bdf2=xmhd_lin_bdf2
CALL xmhd_check_settings
!------------------------------------------------------------------------------
! Setup ML environment
!------------------------------------------------------------------------------
CALL xmhd_setup_rep
nlevels=xmhd_nlevels-xmhd_minlev+1
IF(nlevels>1)xmhd_ml_vecspace%ML_FE_rep=>ML_xmhd_rep
CALL xmhd_alloc_ops
!------------------------------------------------------------------------------
! Create solver fields
!------------------------------------------------------------------------------
call oft_xmhd_create(du)
call oft_xmhd_create(u0)
call oft_xmhd_create(v)
CALL oft_xmhd_create(un1)
CALL oft_xmhd_create(un2)
!------------------------------------------------------------------------------
! Create extrapolation fields
!------------------------------------------------------------------------------
IF(maxextrap>1)THEN
  ALLOCATE(extrap_fields(maxextrap),extrapt(maxextrap))
  DO i=1,maxextrap
    CALL oft_xmhd_create(extrap_fields(i)%f)
    extrapt(i)=0.d0
  END DO
  nextrap=0
END IF
!------------------------------------------------------------------------------
! Create divergence cleaner
!------------------------------------------------------------------------------
call xmhd_ML_hcurl_grad%vec_create(sub_fields%B)
CALL divout%setup(xmhd_ML_hcurl_grad,"grnd")
divout%pm=.TRUE.
IF(TRIM(bbc)=="ic")divout%keep_boundary=.TRUE.
IF(oft_env%head_proc.AND.(oft_env%pm.OR.oft_debug_print(1)))WRITE(*,*)'  Cleaning Divergence'
CALL divout%apply(pert_fields%B)
!------------------------------------------------------------------------------
! Setup history file
!------------------------------------------------------------------------------
IF(oft_env%head_proc)THEN
  CALL hist_file%setup('xmhd.hist', desc="History file for linear xMHD run")
104 FORMAT('E0 = ',ES11.3)
  IF(PRESENT(escale))THEN
    WRITE(comm_line,104)escale
    CALL hist_file%add_comm(comm_line)
  END IF
  CALL hist_file%add_field('ts',   'i4', desc="Time step index")
  CALL hist_file%add_field('lits', 'i4', desc="Linear iteration count")
  CALL hist_file%add_field('nlits','i4', desc="Non-linear iteration count")
  CALL hist_file%add_field('time', 'r4', desc="Simulation time [s]")
  CALL hist_file%add_field('tflux','r4', desc="Toroidal flux [Wb]")
  CALL hist_file%add_field('tcurr','r4', desc="Toroidal current [A*mu0]")
  CALL hist_file%add_field('men',  'r4', desc="Magnetic energy [J*(2*mu0)]")
  CALL hist_file%add_field('jerr', 'r4', desc="Magnetic jump error")
  CALL hist_file%add_field('derr', 'r4', desc="Magnetic div error")
  CALL hist_file%add_field('ven',  'r4', desc="Kinetic energy [J]")
  CALL hist_file%add_field('ne',   'r4', desc="Average density [m^-3]")
  CALL hist_file%add_field('ti',   'r4', desc="Average ion temperature [eV]")
  CALL hist_file%add_field('te',   'r4', desc="Average electron temperature [eV]")
  CALL hist_file%add_field('stime','r4', desc="Walltime [s]")
END IF
!------------------------------------------------------------------------------
! Import initial fields
!------------------------------------------------------------------------------
dtin=dt
105 FORMAT (I XMHD_RST_LEN.XMHD_RST_LEN)
WRITE(rst_char,105)rst_ind
READ(rst_char,105,IOSTAT=io_stat)rst_tmp
IF((io_stat/=0).OR.(rst_tmp/=rst_ind))CALL oft_abort("Step count exceeds format width", "xmhd_lin_run", __FILE__)
rst=oft_file_exist(TRIM('xMHD_'//rst_char//'.rst'))
IF(rst.AND.(rst_ind/=0))THEN
  CALL oft_xmhd_rst_load(du, 'xMHD_'//rst_char//'.rst', 'U', t, dt)
  WRITE(rst_char,105)0
  rst=oft_file_exist(TRIM('xMHD_'//rst_char//'.rst'))
  IF(.NOT.rst)CALL oft_abort('Equilibrium restart does not exist.','xmhd_lin_run',__FILE__)
  CALL oft_xmhd_rst_load(u0, 'xMHD_'//rst_char//'.rst', 'U0')
  dt=dtin
ELSE
  IF(rst_ind>0)CALL oft_abort('Restart does not exist.','xmhd_run',__FILE__)
  !---Look for restart at one level down
  WRITE(rst_char,105)xmhd_nlevels-1
  rst=oft_file_exist(TRIM('xMHD_l'//rst_char//'.rst'))
  IF(rst.AND.(xmhd_nlevels-1>=xmhd_minlev))THEN
    CALL xmhd_set_level(xmhd_level-1)
    NULLIFY(dutmp)
    CALL oft_xmhd_create(dutmp)
    CALL oft_xmhd_rst_load(dutmp, 'xMHD_l'//rst_char//'.rst', 'U', t, dt)
    dt=dtin
    CALL oft_xmhd_interp(xmhd_ml_vecspace,dutmp,du)
    CALL dutmp%delete()
    DEALLOCATE(dutmp)
  ELSE
    CALL pert_fields%V%scale(1.d0/vel_scale)
    CALL pert_fields%Ne%scale(1.d0/den_scale)
    IF(ASSOCIATED(pert_fields%Ti))CALL pert_fields%Ti%scale(1.d0/temp_scale)
    IF(xmhd_two_temp.AND.ASSOCIATED(pert_fields%Te))CALL pert_fields%Te%scale(1.d0/temp_scale)
    CALL oft_xmhd_push(pert_fields,du)
  END IF
  CALL equil_fields%V%scale(1.d0/vel_scale)
  CALL equil_fields%Ne%scale(1.d0/den_scale)
  IF(ASSOCIATED(equil_fields%Ti))CALL equil_fields%Ti%scale(1.d0/temp_scale)
  IF(xmhd_two_temp.AND.ASSOCIATED(equil_fields%Te))CALL equil_fields%Te%scale(1.d0/temp_scale)
  CALL oft_xmhd_push(equil_fields,u0)
  CALL equil_fields%V%scale(vel_scale)
  CALL equil_fields%Ne%scale(den_scale)
  IF(ASSOCIATED(equil_fields%Ti))CALL equil_fields%Ti%scale(temp_scale)
  IF(xmhd_two_temp.AND.ASSOCIATED(equil_fields%Te))CALL equil_fields%Te%scale(temp_scale)
  t=0.d0
  !---Create initial conditions restart file
  WRITE(rst_char,105)0
  CALL hdf5_open_file(rst_fh,'xMHD_'//rst_char//'.rst',create=.TRUE.,local=.FALSE.)
  CALL oft_xmhd_rst_save(du, t, dt, 'xMHD_'//rst_char//'.rst', 'U', handle=rst_fh)
  CALL xmhd_rep%vec_save(u0,'xMHD_'//rst_char//'.rst','U0', handle=rst_fh)
  CALL hdf5_close_file(rst_fh)
  !---Setup history file
  IF(oft_env%head_proc)CALL hist_file%write_header
END IF
IF(oft_env%head_proc)CALL hist_file%open ! Open history file
!------------------------------------------------------------------------------
! Setup Operators
!------------------------------------------------------------------------------
!---Force velocity to zero in solid regions
IF(xmhd_rw)THEN
  NULLIFY(vals)
  DO j=1,3
    CALL du%get_local(vals,j+2)
    DO i=1,oft_lagrange%ne
      IF(oft_xmhd_ops%solid_node(i))vals(i)=0.d0
    END DO
    CALL du%restore_local(vals,j+2)
  END DO
  DEALLOCATE(vals)
END IF
IF(mesh%periodic%revolved)THEN
  NULLIFY(vals)
  DO j=1,3
    CALL du%get_local(vals,j+2)
    DO i=1,oft_lagrange%ne
      IF(oft_lagrange%per_vmap(i)==3)vals(i)=0.d0
    END DO
    CALL du%restore_local(vals,j+2)
  END DO
  DEALLOCATE(vals)
ENDIF
!---Optionally start BDF2 with a backward Euler step (operators switched to BDF2 at step 2)
NULLIFY(xmhd_si_ref,xmhd_si_b_src)
IF(ALLOCATED(xmhd_si_b_vlag))DEALLOCATE(xmhd_si_b_vlag)
IF((xmhd_si>0.d0).OR.(xmhd_si_sound>0.d0))CALL xmhd_update_si_b_vlag(u0)
IF(use_bdf2.AND.(.NOT.xmhd_lin_euler_start))THEN
  jac_dt=dt*2.d0/3.d0
ELSE
  jac_dt=dt
END IF
call xmhd_set_ops(u0)
mop%u0=>u0
!------------------------------------------------------------------------------
! Compute energies
!------------------------------------------------------------------------------
mesh_vol=SUM(mesh%cv)
mesh_vol=oft_mpi_sum(mesh_vol)
CALL mop%apply(du,v)
!---Get diagnostics
mer=mop%diag_vals(1)/2.d0
ver=mop%diag_vals(2)*m_ion/2.d0
tflux=mop%diag_vals(3)
tcurr=mop%diag_vals(4)
npart=mop%diag_vals(5)/mesh_vol
temp_avg=mop%diag_vals(6)/mesh_vol
tempe_avg=mop%diag_vals(7)/mesh_vol
!---Compute divergence error
IF(xmhd_monitor_div)THEN
  CALL oft_xmhd_pop(du,sub_fields)
  Bfield%u=>sub_fields%B
  CALL Bfield%setup(oft_hcurl,oft_hgrad)
  !---Compute jump error
  jump_error=hcurl_grad_jump_error(xmhd_ML_hcurl_grad%current_level,sub_fields%B,oft_hcurl%quad%order)
  divfield%u=>sub_fields%B
  CALL divfield%setup(oft_hcurl,oft_hgrad)
  derror=scal_energy(mesh,divfield,oft_hcurl%quad%order)
ELSE
  jump_error=-1.d0
  derror=-1.d0
END IF
!------------------------------------------------------------------------------
! Print run information
!------------------------------------------------------------------------------
IF(oft_env%head_proc)THEN
100 FORMAT(2X,A,L1)
101 FORMAT(2X,2A)
102 FORMAT(2X,A,ES11.3)
  WRITE(*,*)
  WRITE(*,'(A)')'============================'
  WRITE(*,'(A)')'Starting linear xMHD run'
  WRITE(*,100)'Lorentz    = ',xmhd_jcb
  WRITE(*,100)'V-Advec    = ',xmhd_advec
  WRITE(*,100)'N-Adv      = ',xmhd_adv_den
  WRITE(*,100)'T-Adv      = ',xmhd_adv_temp
  WRITE(*,100)'Hall       = ',xmhd_hall
  WRITE(*,100)'Ohmic      = ',xmhd_ohmic
  WRITE(*,100)'Visc Heat  = ',xmhd_visc_heat
  WRITE(*,101)'B-BC       = ',bbc
  WRITE(*,101)'V-BC       = ',vbc
  IF(xmhd_adv_den)WRITE(*,101)'N-BC       = ',nbc
  IF(xmhd_adv_temp)WRITE(*,101)'T-BC       = ',tbc
  WRITE(*,102)'t0         = ',t
  WRITE(*,102)'dt         = ',dt
  WRITE(*,102)'eta0       = ',eta
  WRITE(*,102)'eta0_Temp  = ',eta_temp
  WRITE(*,101)'visc_type  = ',visc_type
  WRITE(*,102)'  nu_par   = ',nu_par
  WRITE(*,102)'  nu_visc  = ',nu_visc
  IF(xmhd_adv_den)WRITE(*,102)'D_dens     = ',d_dens
  IF(xmhd_adv_temp)THEN
    IF(xmhd_two_temp)THEN
      WRITE(*,102)'kappa_par_i  = ',kappa_par(1)
      WRITE(*,102)'kappa_perp_i = ',kappa_perp(1)
      WRITE(*,102)'kappa_par_e  = ',kappa_par(2)
      WRITE(*,102)'kappa_perp_e = ',kappa_perp(2)
    ELSE
      WRITE(*,102)'kappa_par  = ',kappa_par(1)
      WRITE(*,102)'kappa_perp = ',kappa_perp(1)
    END IF
  END IF
  WRITE(*,102)'L-Tol      = ',lin_tol
  IF(lin_rtol/=XMHD_DEF_LIN_RTOL)WRITE(*,102)'L-RTol     = ',lin_rtol
  WRITE(*,102)'NL-Tol     = ',nl_tol
  WRITE(*,102)'vel_scale  = ',vel_scale
  WRITE(*,102)'temp_scale = ',temp_scale
  IF(xmhd_si>0.d0)WRITE(*,102)'xmhd_si    = ',xmhd_si
  IF(xmhd_si_sound>0.d0)WRITE(*,102)'xmhd_si_s  = ',xmhd_si_sound
  WRITE(*,102)'Mag Energy = ',mer
  WRITE(*,102)'Kin Energy = ',ver
  IF(xmhd_monitor_div)WRITE(*,'(2X,A,2ES11.3)')'Div Error  = ',derror,jump_error
  WRITE(*,102)'# B-DOFs   = ',REAL(oft_hcurl%global%ne+oft_hgrad%global%ne,4)
  WRITE(*,102)'# V-DOFs   = ',REAL(3*oft_lagrange%global%ne,4)
  WRITE(*,102)'# N-DOFs   = ',REAL(oft_lagrange%global%ne,4)
  WRITE(*,102)'# T-DOFs   = ',REAL(oft_lagrange%global%ne,4)
  WRITE(*,'(A)')'============================'
  WRITE(*,*)
END IF
!------------------------------------------------------------------------------
! Setup linear solver
!------------------------------------------------------------------------------
solver%A=>oft_xmhd_ops%J
solver%its=gmres_maxits
solver%atol=lin_tol
solver%rtol=lin_rtol
solver%itplot=1
solver%nrits=gmres_ninner
solver%pm=oft_env%pm
!------------------------------------------------------------------------------
! Setup Preconditioner
!------------------------------------------------------------------------------
nlevels=xmhd_nlevels-xmhd_minlev+1
NULLIFY(solver%pre)
IF(xmhd_use_schur)THEN
  CALL xmhd_init_schur_pre(solver%pre,nlevels)
ELSE IF(nlevels==1)THEN
  IF(xmhd_pre_node%associated())THEN
    CALL create_solver_xml(solver%pre,xmhd_pre_node)
  ELSE
    CALL create_diag_pre(solver%pre)
  END IF
ELSE
  ALLOCATE(levels(nlevels))
  levels=(/(i,i=xmhd_minlev,xmhd_nlevels)/)
  xmhd_ml_vecspace%ML_FE_rep=>ML_xmhd_rep
  CALL create_mlpre(solver%pre,ml_J,levels,nlevels=nlevels, &
    ml_vecspace=xmhd_ml_vecspace, &
    stype=2,nu=nu_xmhd(xmhd_minlev:xmhd_nlevels),xml_root=xmhd_pre_node)
  DEALLOCATE(levels)
END IF
xmhd_pre=>solver%pre
IF(.NOT.xmhd_use_schur)xmhd_pre%A=>oft_xmhd_ops%J
!------------------------------------------------------------------------------
! Begin time stepping
!------------------------------------------------------------------------------
IF(PRESENT(escale))THEN
  de_scale=SQRT(escale/(ver+mer/mu0))
  CALL du%scale(de_scale)
END IF
IF(use_bdf2)THEN
  CALL un2%add(0.d0,1.d0,du)
  CALL un1%add(0.d0,1.d0,du)
END IF
DO i=1,nsteps
    merp=mer
    verp=ver
    !---Clean accumulated divergence error
    IF(MOD(rst_ind+i,nclean)==0.OR.(rst_ind+i==2))THEN
      CALL oft_xmhd_pop(du,sub_fields)
      IF(oft_env%head_proc.AND.(oft_env%pm.OR.oft_debug_print(1)))WRITE(*,*)'  Cleaning Divergence'
      CALL divout%apply(sub_fields%B)
      CALL oft_xmhd_push(sub_fields,du)
      IF(use_bdf2)THEN ! Clean BDF2 history vectors
        CALL oft_xmhd_pop(un1,sub_fields)
        CALL divout%apply(sub_fields%B)
        CALL oft_xmhd_push(sub_fields,un1)
        IF((maxextrap>1).AND.(nextrap>0))THEN
          IF(PRESENT(escale))THEN
            CALL extrap_fields(1)%f%add(0.d0,1.d0/de_scale,un1)
          ELSE
            CALL extrap_fields(1)%f%add(0.d0,1.d0,un1)
          END IF
        END IF
      END IF
      IF((maxextrap>1).AND.(nextrap>0))THEN ! Clean extrapolation history vectors that survive the shift below
        DO j=1,MIN(nextrap,maxextrap-1)
          IF(use_bdf2.AND.(j==1))CYCLE ! Already replaced by the cleaned un1
          CALL oft_xmhd_pop(extrap_fields(j)%f,sub_fields)
          CALL divout%apply(sub_fields%B)
          CALL oft_xmhd_push(sub_fields,extrap_fields(j)%f)
        END DO
      END IF
    END IF
    IF(oft_env%head_proc)CALL mytimer%tick
    !---Update extrapolation fields
    IF((maxextrap>1).AND.((i>1).OR.(.NOT.PRESENT(escale))))THEN
      DO j=maxextrap,2,-1
       CALL extrap_fields(j)%f%add(0.d0,1.d0,extrap_fields(j-1)%f)
       extrapt(j)=extrapt(j-1)
      END DO
      IF(nextrap<maxextrap)nextrap=nextrap+1
      CALL extrap_fields(1)%f%add(0.d0,1.d0,du)
      extrapt(1)=t
    END IF
!------------------------------------------------------------------------------
! Perform Linear Advance
!------------------------------------------------------------------------------
    !---Switch from the backward Euler start-up step to BDF2 (requires a preconditioner update)
    IF(use_bdf2.AND.xmhd_lin_euler_start.AND.(i==2))THEN
      jac_dt=dt*2.d0/3.d0
      CALL xmhd_set_ops(u0)
      CALL xmhd_pre%update(.TRUE.)
    END IF
    !---Compute metric to get RHS
    CALL un2%add(0.d0,1.d0,un1)
    CALL un1%add(0.d0,1.d0,du)
    IF(use_bdf2.AND.((i>1).OR.(.NOT.xmhd_lin_euler_start)))THEN
      CALL un2%add(-1.d0,4.d0,un1)
      CALL un2%scale(1.d0/3.d0)
      CALL mop%apply(un2,v)
      CALL xmhd_diag(du,mop%diag_vals,u0)
    ELSE
      CALL mop%apply(du,v)
    END IF
    ! CALL mop%apply(du,v)
    !---Get diagnostics
    mer=mop%diag_vals(1)/2.d0
    ver=mop%diag_vals(2)*m_ion/2.d0
    tflux=mop%diag_vals(3)
    tcurr=mop%diag_vals(4)
    npart=mop%diag_vals(5)/mesh_vol
    temp_avg=mop%diag_vals(6)/mesh_vol
    tempe_avg=mop%diag_vals(7)/mesh_vol
    IF((maxextrap>1).AND.(nextrap>0))CALL vector_extrapolate(extrapt,extrap_fields,nextrap,t+dt,du)
!------------------------------------------------------------------------------
! Scale fields
!------------------------------------------------------------------------------
    IF(PRESENT(escale))THEN
      de_scale=SQRT(escale/(ver+mer/mu0))
      CALL v%scale(de_scale)
      CALL un1%scale(de_scale)
    END IF
    CALL solver%apply(du,v)
!------------------------------------------------------------------------------
! Compute energies and fluxes
!------------------------------------------------------------------------------
    !---Compute divergence error
    IF(xmhd_monitor_div)THEN
      CALL oft_xmhd_pop(du,sub_fields)
      Bfield%u=>sub_fields%B
      CALL Bfield%setup(oft_hcurl,oft_hgrad)
      !---Compute jump error
      jump_error=hcurl_grad_jump_error(xmhd_ML_hcurl_grad%current_level,sub_fields%B,oft_hcurl%quad%order)
      divfield%u=>sub_fields%B
      CALL divfield%setup(oft_hcurl,oft_hgrad)
      derror=scal_energy(mesh,divfield,oft_hcurl%quad%order)
    END IF
!------------------------------------------------------------------------------
! Write out initial solution progress
!------------------------------------------------------------------------------
    IF(oft_env%head_proc)THEN
      elapsed_time=mytimer%tock()
      hist_i4=(/rst_ind+i-1,solver%cits,0/)
      hist_r4=REAL([t,tflux,tcurr,mer,jump_error,derror,ver,npart,temp_avg,tempe_avg,elapsed_time],4)
103 FORMAT(' Timestep',I8,ES14.6,2X,I4,F12.3,ES12.2)
      WRITE(*,103)rst_ind+i,t,solver%cits,elapsed_time,dt
      IF(oft_debug_print(1))WRITE(*,*)
      CALL hist_file%write(data_i4=hist_i4, data_r4=hist_r4)
      CALL hist_file%flush
    END IF
    IF(solver%cits<0)CALL oft_abort("Solver did not converge", "xmhd_lin_run", __FILE__)
    !---Update current time
    t=t+dt
!------------------------------------------------------------------------------
! Write dump file
!------------------------------------------------------------------------------
    IF(MOD(i,rst_freq)==0)THEN
      IF(oft_env%head_proc)CALL mytimer%tick
      !---Create restart file
      WRITE(rst_char,105)rst_ind+i
      READ(rst_char,105,IOSTAT=io_stat)rst_tmp
      IF((io_stat/=0).OR.(rst_tmp/=rst_ind+i))CALL oft_abort("Step count exceeds format width", "xmhd_lin_run", __FILE__)
      CALL oft_xmhd_rst_save(du, t, dt, 'xMHD_'//rst_char//'.rst', 'U')
      IF(oft_env%head_proc)THEN
        elapsed_time=mytimer%tock()
        WRITE(*,'(A,F12.3)')'  I/O Time = ',elapsed_time
        CALL hist_file%flush
      END IF
    END IF
END DO
IF(oft_env%head_proc)CALL hist_file%close
CALL oft_xmhd_pop(du,pert_fields)
CALL pert_fields%V%scale(vel_scale)
CALL pert_fields%Ne%scale(den_scale)
IF(ASSOCIATED(pert_fields%Ti))CALL pert_fields%Ti%scale(temp_scale)
IF(xmhd_two_temp.AND.ASSOCIATED(pert_fields%Te))CALL pert_fields%Te%scale(temp_scale)
!---Clear up memory
NULLIFY(xmhd_pre)
CALL solver%delete(.TRUE.)
CALL divout%delete
CALL xmhd_clear_b_proj_cache()
!--- solver fields
NULLIFY(xmhd_si_ref,xmhd_si_b_src)
IF(ALLOCATED(xmhd_si_b_vlag))DEALLOCATE(xmhd_si_b_vlag)
CALL du%delete
CALL u0%delete
CALL v%delete
DEALLOCATE(du,u0,v)
CALL un1%delete
CALL un2%delete
DEALLOCATE(un1,un2)
!--- plotting fields
CALL sub_fields%B%delete
DEALLOCATE(sub_fields%B)
!--- interpolation objects
CALL Bfield%delete
CALL divfield%delete
!--- extrapolation fields
IF(maxextrap>1)THEN
  DO i=1,maxextrap
    CALL extrap_fields(i)%f%delete
    DEALLOCATE(extrap_fields(i)%f)
  END DO
  DEALLOCATE(extrap_fields,extrapt)
END IF
!--- quadrature-point caches
CALL xmhd_qcache_free
DEBUG_STACK_POP
end subroutine xmhd_lin_run
!------------------------------------------------------------------------------
!> Evaluate upwinding weight
!!
!! Weight for the inconsistent streamline-upwind Petrov-Galerkin (SUPG) method, where the
!! streamline modification of the test functions is applied to the advection terms only (see
!! \ref doc_mug_xmhd_eqns_upwind). The weight is the optimal value for 1D advection-diffusion,
!! \f$ w = \beta h_e / (2 |v|) \f$ with \f$ \beta = \coth(Pe) - 1/Pe \f$ and \f$ Pe = |v| h_e / (2 \nu) \f$,
!! from A. N. Brooks and T. J. R. Hughes, Comput. Methods Appl. Mech. Eng. 32, 199 (1982).
!!
!! Where the local diffusivity is not positive (eg. zeroed by a shaping function) full upwinding
!! (\f$ \beta = 1 \f$) is used. Uniform zero diffusivities are rejected when upwinding is enabled
!! (see \ref xmhd::xmhd_check_settings "xmhd_check_settings").
!!
!! @result Upwinding weight [s]
!------------------------------------------------------------------------------
PURE FUNCTION xmhd_upwind_weight(v_mag,he,nu) RESULT(w_up)
REAL(r8), INTENT(in) :: v_mag !< Advection speed [m/s]
REAL(r8), INTENT(in) :: he !< Element size [m]
REAL(r8), INTENT(in) :: nu !< Diffusivity of the advected field [m^2/s]
REAL(r8) :: Pc,beta,w_up
IF(nu>0.d0)THEN
  Pc = MAX(1.d-8,v_mag*he/(2.d0*nu)) ! Peclet number
  beta = 1.d0/TANH(Pc) - 1.d0/Pc ! Beta parameter
ELSE
  beta = 1.d0 ! Full upwinding without diffusion
END IF
w_up = beta*he/(2.d0*MAX(1.d-10,v_mag)) ! Upwinding weight
END FUNCTION xmhd_upwind_weight
!------------------------------------------------------------------------------
!> Get element size used for upwinding
!!
!! Node spacing of a regular cell with the volume of cell `i`: edge length divided by
!! the Lagrange element order.
!!
!! @result Element size [m]
!------------------------------------------------------------------------------
FUNCTION xmhd_elem_size(i) RESULT(he)
INTEGER(i4), INTENT(in) :: i !< Cell index
REAL(r8) :: he
IF(mesh%cell_np==8)THEN ! Hexahedron (cube)
  he = mesh%cv(i)**(1.d0/3.d0)
ELSE ! Tetrahedron (regular)
  he = (6.d0*SQRT(2.d0)*mesh%cv(i))**(1.d0/3.d0)
END IF
he = he/REAL(oft_lagrange%order,8)
END FUNCTION xmhd_elem_size
!------------------------------------------------------------------------------
!> Test whether cell `i` of the current level's mesh is a solid cell
!!
!! Solid cells are those in solid regions (`reg_solid`, valid on all MG levels), plus the test pattern of
!! \ref xmhd_qcache_check on the mesh it was set for.
!!
!! @result Is cell `i` solid?
!------------------------------------------------------------------------------
FUNCTION xmhd_cell_solid(i) RESULT(solid)
INTEGER(i4), INTENT(in) :: i !< Cell index
LOGICAL :: solid
solid=reg_solid(mesh%reg(i))
IF(ALLOCATED(xmhd_qcheck_solid_cells))THEN
  IF(ASSOCIATED(xmhd_qcheck_solid_mesh,mesh))solid=solid.OR.xmhd_qcheck_solid_cells(i)
END IF
END FUNCTION xmhd_cell_solid
!------------------------------------------------------------------------------
!> Test whether any spatial shaping function is set
!!
!! Used to skip the physical point evaluation (`mesh%log2phys`) at each
!! quadrature point when nothing in the integration loop needs it.
!------------------------------------------------------------------------------
FUNCTION xmhd_shaping_active() RESULT(active)
LOGICAL :: active !< Is any of `res_shaping`, `visc_shaping`, `diff_shaping`, or `cond_shaping` associated?
active = ASSOCIATED(res_shaping).OR.ASSOCIATED(visc_shaping) &
  .OR.ASSOCIATED(diff_shaping).OR.ASSOCIATED(cond_shaping)
END FUNCTION xmhd_shaping_active
!------------------------------------------------------------------------------
!> Flag cells whose local vector contributions can race with other threads
!!
!! Cell loops in this module are threaded over the local mesh partitions
!! (`mesh%tloc_c`). Every DOF of a cell lives on one of its vertices, edges,
!! faces or its interior, so if every cell sharing a vertex with cell `i` is in
!! the same partition as `i`, no other partition can touch any DOF of `i` and
!! its contributions can be added without synchronization. Otherwise the cell
!! is flagged in `xmhd_cell_shared` and must use atomic updates.
!!
!! The result is cached and rebuilt only if `mesh` changes.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_setup_cell_shared()
IF(ALLOCATED(xmhd_cell_shared).AND.ASSOCIATED(xmhd_cell_shared_mesh,mesh))THEN
  IF(SIZE(xmhd_cell_shared)==mesh%nc)RETURN
END IF
DEBUG_STACK_PUSH
IF(ALLOCATED(xmhd_cell_shared))DEALLOCATE(xmhd_cell_shared)
ALLOCATE(xmhd_cell_shared(mesh%nc))
xmhd_cell_shared_mesh=>mesh
CALL fem_cell_shared_flags(mesh,xmhd_cell_shared)
IF(oft_debug_print(2))WRITE(*,'(4X,A,I8,A,I8)')'xMHD shared cells: ',COUNT(xmhd_cell_shared),' of ',mesh%nc
DEBUG_STACK_POP
END SUBROUTINE xmhd_setup_cell_shared
!------------------------------------------------------------------------------
!> Add local cell contributions to a (thread-shared) local vector
!!
!! `vec(inds(i)) += vals(i)/scale`, using `!$omp atomic` updates if `atomic` is true
!------------------------------------------------------------------------------
SUBROUTINE xmhd_scatter_add(vec,inds,vals,atomic,scale)
REAL(r8), INTENT(inout) :: vec(:) !< Target vector
INTEGER(i4), INTENT(in) :: inds(:) !< Indices in `vec` for each value [n]
REAL(r8), INTENT(in) :: vals(:) !< Values to add [n]
LOGICAL, INTENT(in) :: atomic !< Use atomic updates?
REAL(r8), OPTIONAL, INTENT(in) :: scale !< Divide values by this factor before adding
INTEGER(i4) :: i
REAL(r8) :: f
IF(PRESENT(scale))THEN
  IF(atomic)THEN
    DO i=1,SIZE(inds)
      f=vals(i)/scale
      !$omp atomic
      vec(inds(i)) = vec(inds(i)) + f
    END DO
  ELSE
    DO i=1,SIZE(inds)
      vec(inds(i)) = vec(inds(i)) + vals(i)/scale
    END DO
  END IF
ELSE
  IF(atomic)THEN
    DO i=1,SIZE(inds)
      !$omp atomic
      vec(inds(i)) = vec(inds(i)) + vals(i)
    END DO
  ELSE
    DO i=1,SIZE(inds)
      vec(inds(i)) = vec(inds(i)) + vals(i)
    END DO
  END IF
END IF
END SUBROUTINE xmhd_scatter_add
!------------------------------------------------------------------------------
!> Add `s` times the cross-product matrix of `a` to a 3x3 block of a coefficient tensor
!!
!! `D(r+i,c+j) += s*[a x]_ij`, where `[a x] v = a x v`
!------------------------------------------------------------------------------
PURE SUBROUTINE xmhd_jac_add_cross(D,r,c,a,s)
REAL(r8), INTENT(inout) :: D(:,:) !< Coefficient tensor
INTEGER(i4), INTENT(in) :: r !< Row offset
INTEGER(i4), INTENT(in) :: c !< Column offset
REAL(r8), INTENT(in) :: a(3) !< Vector
REAL(r8), INTENT(in) :: s !< Scale factor
D(r+1,c+2)=D(r+1,c+2)-s*a(3)
D(r+1,c+3)=D(r+1,c+3)+s*a(2)
D(r+2,c+1)=D(r+2,c+1)+s*a(3)
D(r+2,c+3)=D(r+2,c+3)-s*a(1)
D(r+3,c+1)=D(r+3,c+1)-s*a(2)
D(r+3,c+2)=D(r+3,c+2)+s*a(1)
END SUBROUTINE xmhd_jac_add_cross
!------------------------------------------------------------------------------
!> Pointwise linearized physics of the xMHD Jacobian at one quadrature point
!!
!! Maps the reconstructed fields at a quadrature point to the coefficient tensor `D` that couples the
!! components of the test and trial functions of every Jacobian block. The local matrix of block
!! `(f,g)` is
!! \f[ K^{fg}_{rc} = \sum_q \sum_{a,b} E^f_{r a}(x_q) D_{(f,a),(g,b)}(x_q) E^g_{c b}(x_q) \f]
!! where the components `a`,`b` of a basis function are (in this order) its value and gradient
!! (Lagrange: 4 components), its vector value and curl (H(Curl): 6 components) or its gradient (Grad(H^1):
!! 3 components), and component `a` of field `f` is row `co(f)+a` of `D`. `D` includes the quadrature
!! weight and Jacobian determinant (`det`). Entries of blocks that are not part of \ref xmhd_mat_mask are
!! not set, and in solid cells only the B blocks are set. The Hall-term coupling to the temperature is set
!! in the electron temperature column for two-temperature models.
!!
!! Shared by the direct-evaluation and the quadrature-cache implementations of \ref xmhd_build_ops, which
!! differ only in how fields and basis functions are evaluated. Floors are applied to `u0` in place. The
!! routine reads module settings only, uses no allocation and no type-bound calls, so it can be called from
!! any threaded loop.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_qp(u0,shp,det,he,eta_cell,solid,co,D,eta_ov,lam_q,eta_out)
TYPE(xmhd_loc_values), INTENT(inout) :: u0 !< Fields from \ref xmhd_interp_unpack (floors applied on output)
REAL(r8), INTENT(in) :: shp(4) !< Shaping factors from \ref xmhd_shaping_eval
REAL(r8), INTENT(in) :: det !< Jacobian determinant times quadrature weight
REAL(r8), INTENT(in) :: he !< Element size for upwinding (\ref xmhd_elem_size)
REAL(r8), INTENT(in) :: eta_cell !< Regional resistivity factor of the cell (`eta_reg`)
LOGICAL, INTENT(in) :: solid !< Solid cell?
INTEGER(i4), INTENT(in) :: co(:) !< First row/column of each field in `D` minus one [nfields]
REAL(r8), INTENT(out) :: D(:,:) !< Coefficient tensor [ncomp,ncomp]
REAL(r8), OPTIONAL, INTENT(in) :: eta_ov !< Optional local resistivity override [m^2/s]
REAL(r8), OPTIONAL, INTENT(in) :: lam_q !< Optional local bootstrap drive mu0*lambda_bs [1/m]
REAL(r8), OPTIONAL, INTENT(out) :: eta_out !< Optional effective local resistivity [m^2/s]
INTEGER(i4), PARAMETER :: lev_cevita(3,6)=RESHAPE([1,2,3, 1,3,2, 2,3,1, 2,1,3, 3,1,2, 3,2,1],[3,6])
INTEGER(i4) :: a,b,i,j,l,iB,iG,iN,iT,iTe,iN2,iJ2,iV(3),vi,vj,vk,vl,vm,vlc,ic
REAL(r8) :: tgam_fac,v0_mag,dvT(3,3),divv,bmag,bhat(3),eta_curr,nu_tmp(2),diff_tmp,chi_temp(4)
REAL(r8) :: c1,c2,c3,c4,c1u,u,uvec(3),um(3),umat(3,3),ten1(3,3),c_gyro,kd,coef,r,rate,mass_wt_b,mass_wt_v
D=0.d0
mass_wt_b=1.d0; mass_wt_v=1.d0
IF(xmhd_pure_newton)THEN
  mass_wt_b=xmhd_pure_newton_mass_b
  mass_wt_v=0.d0
END IF
iB=co(1); iG=co(2); iV=co(3:5); iN=co(6); iT=co(7)
iTe=-1; iN2=-1; iJ2=-1
IF(xmhd_two_temp)iTe=co(te_ind)
IF(n2_ind>0)iN2=co(n2_ind)
IF(j2_ind>0)iJ2=co(j2_ind)
tgam_fac=temp_gamma - 1.d0
!---Derived field quantities
v0_mag = magnitude(u0%V)
dvT = TRANSPOSE(u0%dV)
divv = u0%dV(1,1) + u0%dV(2,2) + u0%dV(3,3)
bmag = SQRT(SUM(u0%B**2)) + xmhd_B_eps
bhat = u0%B/bmag
!---Handle density and temperature floors
IF(temp_floor>0.d0)u0%Ti=MAX(temp_floor,u0%Ti)
IF(temp_floor>0.d0)u0%Te=MAX(temp_floor,u0%Te)
IF(den_floor>0.d0)u0%N=MAX(den_floor,u0%N)
!------------------------------------------------------------------------------
! Handle solid region
!------------------------------------------------------------------------------
IF(solid)THEN
  eta_curr=eta_cell*shp(1)
  IF(PRESENT(eta_out))eta_out=eta_curr
  c1=eta_curr*jac_dt*det
  DO a=1,3
    D(iB+a,iB+a)=mass_wt_b*det ! (1,1) values
    D(iB+3+a,iB+3+a)=c1 ! (1,1) curls
    D(iB+a,iG+a)=mass_wt_b*det ! (1,2)
    D(iG+a,iB+a)=det ! (2,1)
    D(iG+a,iG+a)=det ! (2,2)
  END DO
  RETURN
END IF
!---Transport coefficients
IF(PRESENT(eta_ov))THEN
  IF(eta_ov>=0.d0)THEN
    eta_curr=MAX(eta_ov,MAX(eta,1.d-12))
  ELSE
    eta_curr=eta*eta_cell
  END IF
ELSE
  eta_curr=eta*eta_cell
END IF
IF(eta_temp>0.d0)THEN
  IF(ASSOCIATED(res_profile))THEN
    eta_curr=eta*res_profile(u0%Te)
  ELSE
    eta_curr=eta*(eta_temp/u0%Te)**(3.d0/2.d0)
  END IF
END IF
eta_curr = eta_curr*shp(1)
IF(PRESENT(eta_out))eta_out=eta_curr
!---Viscous diffusion
nu_tmp(1) = nu_par
nu_tmp(2) = nu_visc
nu_tmp = nu_tmp*shp(2)
!---Density diffusion
diff_tmp = d_dens*shp(3)
!---Thermal conduction
IF(xmhd_brag)THEN
  IF(xmhd_two_temp)THEN
    chi_temp(1:2) = brag_ion_transport(u0%N,u0%Ti,mu_ion,bmag)/u0%N
    chi_temp(3:4) = brag_elec_transport(u0%N,u0%Te,bmag)/u0%N
    chi_temp(3) = kappa_par(2)*chi_temp(3)
    chi_temp(4) = MAX(chi_perp_e_min, kappa_perp(2)*chi_temp(4))
  ELSE
    chi_temp(1:2)=brag_comb_transport(u0%N,u0%Ti,mu_ion,bmag)/u0%N
  END IF
  chi_temp(1)=kappa_par(1)*chi_temp(1)
  chi_temp(2)=kappa_perp(1)*chi_temp(2)
ELSE
  chi_temp(1)=kappa_par(1)*den_scale/u0%N
  chi_temp(2)=kappa_perp(1)*den_scale/u0%N
  chi_temp(3)=kappa_par(2)*den_scale/u0%N
  chi_temp(4)=kappa_perp(2)*den_scale/u0%N
END IF
chi_temp = chi_temp*shp(4)
!------------------------------------------------------------------------------
! dB/dt rows
!------------------------------------------------------------------------------
IF(xmhd_adv_b)THEN
  !---dB_c/dt(B_c) (1,1): values and curls, -(V - J/(n e)) x B, eta J and Hall/electron inertia
  c1 = jac_dt*det
  c3 = eta_curr*c1
  um = u0%V*c1
  IF(xmhd_hall)THEN
    c2 = c1/(mu0*u0%N*elec_charge)
    c3 = c3 + me_factor*elec_mass*det/(mu0*u0%N*elec_charge**2)
    um = um - u0%J*c2
  END IF
  DO a=1,3
    D(iB+a,iB+a)=mass_wt_b*det
    D(iB+3+a,iB+3+a)=c3
    IF(PRESENT(lam_q))THEN
      IF(lam_q/=0.d0)D(iB+3+a,iB+a)=-c3*lam_q
    END IF
  END DO
  CALL xmhd_jac_add_cross(D,iB+3,iB,um,-1.d0)
  IF(xmhd_hall)CALL xmhd_jac_add_cross(D,iB+3,iB+3,u0%B,-c2)
  !---Hyper resistivity (1,j2), (j2,1), (j2,j2)
  IF(j2_ind>0)THEN
    c1 = -eta_hyper*jac_dt*det
    IF(.NOT.xmhd_diss_centered)c1 = 2.d0*c1
    DO a=1,3
      D(iB+3+a,iJ2+3+a)=c1
      D(iJ2+3+a,iB+3+a)=det
      D(iJ2+a,iJ2+a)=det
    END DO
  END IF
  !---dB_c/dt(B_g) (1,2)
  DO a=1,3
    D(iB+a,iG+a)=mass_wt_b*det
    IF(PRESENT(lam_q))THEN
      IF(lam_q/=0.d0)D(iB+3+a,iG+a)=-c3*lam_q
    END IF
  END DO
  CALL xmhd_jac_add_cross(D,iB+3,iG,um,-1.d0)
  !---dB_c/dt(V) (1,3:5): curl(phi).(phi_V e_k x B)
  c1 = jac_dt*det
  DO l=1,3
    ten1=0.d0
    CALL xmhd_jac_add_cross(ten1,0,0,u0%B,c1)
    DO i=1,3
      D(iB+3+i,iV(l)+1)=ten1(i,l)
    END DO
  END DO
  !---dB_c/dt(n) (1,6)
  IF(xmhd_hall.AND.xmhd_adv_den)THEN
    c1 = -jac_dt*det/(mu0*elec_charge*u0%N*u0%N)
    c2 = -k_boltz*u0%Te*jac_dt*det/(elec_charge*u0%N)
    c3 = c2/u0%N
    uvec = cross_product(u0%J,u0%B)*c1 + u0%dN*c3
    IF(xmhd_linear)uvec = uvec + k_boltz*u0%dTe*jac_dt*det/(elec_charge*u0%N)
    DO i=1,3
      D(iB+3+i,iN+1)=uvec(i)
      D(iB+3+i,iN+1+i)=c2
    END DO
  END IF
  !---dB_c/dt(T) (1,7), or dB_c/dt(Te) (1,te_ind) for two-temperature models
  IF(xmhd_hall.AND.xmhd_adv_temp)THEN
    c1 = k_boltz*jac_dt*det/(elec_charge*u0%N)
    IF(.NOT.xmhd_two_temp)c1=c1*te_factor
    ic=iT
    IF(xmhd_two_temp)ic=iTe
    DO i=1,3
      D(iB+3+i,ic+1)=-c1*u0%dN(i)
    END DO
  END IF
  !---dB_g/dt(B_c) (2,1) and dB_g/dt(B_g) (2,2)
  DO a=1,3
    D(iG+a,iB+a)=det
    D(iG+a,iG+a)=det
  END DO
END IF
!------------------------------------------------------------------------------
! dV/dt rows
!------------------------------------------------------------------------------
!---dV/dt(B_c) (3:5,1) and dV/dt(B_g) (3:5,2)
IF(xmhd_jcb)THEN
  c1 = -jac_dt*det/(u0%N*m_ion*mu0)
  DO l=1,3
    ten1=0.d0
    CALL xmhd_jac_add_cross(ten1,0,0,u0%J,c1)
    DO j=1,3
      D(iV(l)+1,iB+j)=ten1(l,j)
      D(iV(l)+1,iG+j)=ten1(l,j)
    END DO
    ten1=0.d0
    CALL xmhd_jac_add_cross(ten1,0,0,u0%B,-c1)
    DO j=1,3
      D(iV(l)+1,iB+3+j)=ten1(l,j)
    END DO
  END DO
END IF
!---dV/dt(V) (3:5,3:5): mass, advection, upwinding
c1u = 0.d0
IF(xmhd_upwind.AND.xmhd_advec)c1u = jac_dt*det*xmhd_upwind_weight(v0_mag,he,nu_tmp(2)*den_scale/u0%N)
c2 = den_scale*jac_dt*det/u0%N
IF(.NOT.xmhd_diss_centered)THEN
  c1u = 2.d0*c1u; c2 = 2.d0*c2
END IF
IF(xmhd_linear)c2 = jac_dt*det
c4 = 0.5d0*nu_tmp(1)*c2
c2 = nu_tmp(2)*c2
DO a=1,3
  D(iV(a)+1,iV(a)+1)=mass_wt_v*det + (xmhd_drag + xmhd_drag_stab)*jac_dt*det
  IF(xmhd_advec)THEN
    DO b=1,3
      D(iV(a)+1,iV(b)+1)=D(iV(a)+1,iV(b)+1)+dvT(a,b)*jac_dt*det
    END DO
    DO j=1,3
      D(iV(a)+1,iV(a)+1+j)=u0%V(j)*jac_dt*det
    END DO
  END IF
  IF(xmhd_upwind.AND.xmhd_advec)THEN
    DO j=1,3
      DO i=1,3
        D(iV(a)+1+i,iV(a)+1+j)=D(iV(a)+1+i,iV(a)+1+j)+c1u*u0%V(i)*u0%V(j)
      END DO
    END DO
  END IF
END DO
!---Viscous term
SELECT CASE(visc_itype)
  CASE(1) ! Kinematic viscosity
    DO a=1,3
      DO i=1,3
        D(iV(a)+1+i,iV(a)+1+i)=D(iV(a)+1+i,iV(a)+1+i)+c2
      END DO
    END DO
  CASE(2) ! Isotropic viscosity
    DO vj=1,3
      DO vi=1,3
        D(iV(vj)+1+vi,iV(vj)+1+vi)=D(iV(vj)+1+vi,iV(vj)+1+vi)+c2
        D(iV(vj)+1+vi,iV(vi)+1+vj)=D(iV(vj)+1+vi,iV(vi)+1+vj)+c2
      END DO
      DO b=1,3
        D(iV(vj)+1+vj,iV(b)+1+b)=D(iV(vj)+1+vj,iV(b)+1+b)-2.d0*c2/3.d0
      END DO
    END DO
END SELECT
IF(xmhd_nu_stab>0.d0)THEN
  DO a=1,3
    DO i=1,3
      D(iV(a)+1+i,iV(a)+1+i)=D(iV(a)+1+i,iV(a)+1+i)+xmhd_nu_stab*jac_dt*det
    END DO
  END DO
END IF
!---Parallel viscosity: (3 b_j (b . grad(phi)) - d_j phi) (2 b_m (b . grad(psi)) - 2/3 d_m psi)
IF(nu_tmp(1)>0.d0)THEN
  DO vj=1,3
    DO i=1,3
      r = 3.d0*bhat(vj)*bhat(i)
      IF(i==vj)r = r - 1.d0
      r = c4*r
      DO vm=1,3
        DO l=1,3
          u = 2.d0*bhat(vm)*bhat(l)
          IF(l==vm)u = u - 2.d0/3.d0
          D(iV(vj)+1+i,iV(vm)+1+l)=D(iV(vj)+1+i,iV(vm)+1+l)+r*u
        END DO
      END DO
    END DO
  END DO
END IF
!---Gyroviscosity
IF(nu_gyro>0.d0)THEN
  c_gyro=nu_gyro*u0%Ti*jac_dt*det/(4.d0*bmag)
  IF(.NOT.xmhd_diss_centered)c_gyro = 2.d0*c_gyro
  c_gyro=ABS(c_gyro)
  DO vj=1,3
    DO vm=1,3
      kd=0.d0
      IF(vj==vm)kd=1.d0
      DO vlc=1,6
        vi=lev_cevita(1,vlc)
        vk=lev_cevita(2,vlc)
        vl=lev_cevita(3,vlc)
        coef=c_gyro*bhat(vk)*(kd + 3.d0*bhat(vm)*bhat(vj))
        IF(MOD(vlc,2)==0)coef=-coef
        D(iV(vj)+1+vi,iV(vm)+1+vl)=D(iV(vj)+1+vi,iV(vm)+1+vl)-coef
        D(iV(vj)+1+vi,iV(vl)+1+vm)=D(iV(vj)+1+vi,iV(vl)+1+vm)-coef
        IF(vl==vm)THEN
          DO b=1,3
            D(iV(vj)+1+vi,iV(b)+1+b)=D(iV(vj)+1+vi,iV(b)+1+b)+2.d0*coef/3.d0
          END DO
        END IF
      END DO
    END DO
  END DO
  DO vi=1,3
    DO vk=1,3
      kd=0.d0
      IF(vi==vk)kd=1.d0
      DO vlc=1,6
        vj=lev_cevita(1,vlc)
        vl=lev_cevita(2,vlc)
        vm=lev_cevita(3,vlc)
        coef=c_gyro*bhat(vm)*(kd + 3.d0*bhat(vi)*bhat(vk))
        IF(MOD(vlc,2)==0)coef=-coef
        D(iV(vj)+1+vi,iV(vl)+1+vk)=D(iV(vj)+1+vi,iV(vl)+1+vk)+coef
        D(iV(vj)+1+vi,iV(vk)+1+vl)=D(iV(vj)+1+vi,iV(vk)+1+vl)+coef
        IF(vl==vk)THEN
          DO b=1,3
            D(iV(vj)+1+vi,iV(b)+1+b)=D(iV(vj)+1+vi,iV(b)+1+b)-2.d0*coef/3.d0
          END DO
        END IF
      END DO
    END DO
  END DO
END IF
!---dV/dt(n) (3:5,6)
IF(xmhd_adv_den)THEN
  c1 = jac_dt*det/(u0%N*u0%N*m_ion*mu0)
  c3 = (u0%Ti+u0%Te)*k_boltz*jac_dt*det/(u0%N*m_ion)
  c2 = c3/u0%N
  IF(xmhd_linear)THEN
    c1 = 0.d0
    c2 = k_boltz*jac_dt*det/(u0%N*m_ion)
  END IF
  uvec = -u0%dN*c2
  IF(xmhd_linear)uvec = (u0%dTi+u0%dTe)*c2
  IF(xmhd_jcb)uvec = uvec + cross_product(u0%J,u0%B)*c1
  DO l=1,3
    D(iV(l)+1,iN+1)=uvec(l)
    D(iV(l)+1,iN+1+l)=c3
  END DO
END IF
!---dV/dt(T) (3:5,7) and dV/dt(Te) (3:5,te_ind)
IF(xmhd_adv_temp)THEN
  c2 = k_boltz*jac_dt*det/(m_ion)
  IF(.NOT.xmhd_two_temp)c2=c2*(1.d0+te_factor)
  c1 = c2/u0%N
  DO l=1,3
    D(iV(l)+1,iT+1)=u0%dN(l)*c1
    D(iV(l)+1,iT+1+l)=c2
    IF(xmhd_two_temp)THEN
      D(iV(l)+1,iTe+1)=u0%dN(l)*c1
      D(iV(l)+1,iTe+1+l)=c2
    END IF
  END DO
END IF
!------------------------------------------------------------------------------
! dn/dt rows
!------------------------------------------------------------------------------
IF(xmhd_adv_den)THEN
  c2 = jac_dt*det
  c1 = c2
  c3 = 0.d0
  IF(xmhd_upwind)c3 = jac_dt*det*xmhd_upwind_weight(v0_mag,he,diff_tmp)
  !---dn/dt(V) (6,3:5)
  DO l=1,3
    D(iN+1,iV(l)+1)=u0%dN(l)*c1
    D(iN+1,iV(l)+1+l)=u0%N*c1
  END DO
  !---dn/dt(n) (6,6)
  D(iN+1,iN+1)=divv*c2 + det
  DO j=1,3
    D(iN+1,iN+1+j)=u0%V(j)*c2
    D(iN+1+j,iN+1+j)=diff_tmp*c2
  END DO
  IF(xmhd_upwind)THEN
    DO j=1,3
      DO i=1,3
        D(iN+1+i,iN+1+j)=D(iN+1+i,iN+1+j)+c3*u0%V(i)*u0%V(j)
      END DO
    END DO
  END IF
  !---Hyper diffusivity (6,n2), (n2,6), (n2,n2)
  IF(n2_ind>0)THEN
    c1 = -d2_dens*jac_dt*det
    IF(.NOT.xmhd_diss_centered)c1 = 2.d0*c1
    DO j=1,3
      D(iN+1+j,iN2+1+j)=c1
      D(iN2+1+j,iN+1+j)=det
    END DO
    D(iN2+1,iN2+1)=det
  END IF
END IF
!------------------------------------------------------------------------------
! dT/dt rows
!------------------------------------------------------------------------------
IF(xmhd_adv_temp)THEN
  !---dT/dt(B_c) (7,1)
  IF(xmhd_ohmic.AND.xmhd_adv_b.AND.(.NOT.xmhd_two_temp))THEN
    c1 = eta_curr*tgam_fac*jac_dt*det*2.d0/((1.d0+te_factor)*mu0*u0%N*k_boltz)
    DO j=1,3
      D(iT+1,iB+3+j)=-u0%J(j)*c1
    END DO
  END IF
  !---dT/dt(V) (7,3:5): advection, compression, viscous heating
  c3 = jac_dt*det ! advection
  c1 = u0%Ti*tgam_fac*c3 ! compression
  c2 = m_ion*tgam_fac*den_scale*c3/(k_boltz*u0%N)
  IF(xmhd_visc_heat)THEN
    IF(.NOT.xmhd_two_temp)c2 = c2/(1.d0+te_factor)
    umat=0.d0
    SELECT CASE(visc_itype)
      CASE(1)
        umat = -c2*nu_tmp(2)*u0%dV
      CASE(2)
        !--- Nabla(V) + (Nabla(V))^T
        umat = -c2*nu_tmp(2)*(u0%dV+dvT)
        !--- (- 2/3 I Div(V))
        umat(1,1) = umat(1,1) + c2*nu_tmp(2)*2.d0*divv/3.d0
        umat(2,2) = umat(2,2) + c2*nu_tmp(2)*2.d0*divv/3.d0
        umat(3,3) = umat(3,3) + c2*nu_tmp(2)*2.d0*divv/3.d0
    END SELECT
    IF(nu_tmp(1)>0.d0)THEN
      !--- W = Nabla(V) + (Nabla(V))^T - 2/3 I Div(V)
      ten1 = u0%dV+dvT
      ten1(1,1) = ten1(1,1) - 2.d0*divv/3.d0
      ten1(2,2) = ten1(2,2) - 2.d0*divv/3.d0
      ten1(3,3) = ten1(3,3) - 2.d0*divv/3.d0
      !--- b W b
      u = DOT_PRODUCT(bhat,MATMUL(ten1,bhat))
      !--- (b W b)(3*bb - I)/2
      DO j=1,3
        ten1(:,j) = 3.d0*bhat(j)*bhat
        ten1(j,j) = ten1(j,j) - 1.d0
      END DO
      umat = umat - 0.5d0*c2*nu_tmp(1)*u*ten1
    END IF
    !--- Gyroviscosity does no work (Pi_gv:Nabla(V) = 0), so it has no heating term
  ELSE
    umat=0.d0
  END IF
  DO l=1,3
    D(iT+1,iV(l)+1)=u0%dTi(l)*c3
    DO j=1,3
      D(iT+1,iV(l)+1+j)=umat(j,l)
    END DO
    D(iT+1,iV(l)+1+l)=D(iT+1,iV(l)+1+l)+c1
  END DO
  !---dT/dt(n) (7,6)
  IF(xmhd_ohmic.AND.xmhd_adv_den.AND.(.NOT.xmhd_two_temp))THEN
    c1 = eta_curr*tgam_fac*DOT_PRODUCT(u0%J,u0%J)*jac_dt*det/ &
      ((1.d0+te_factor)*mu0*u0%N*u0%N*k_boltz)
    D(iT+1,iN+1)=c1
  END IF
  !---dT/dt(T) (7,7): advection, compression, equilibration, conduction, upwinding
  c1u = 0.d0
  IF(xmhd_upwind)c1u = jac_dt*det*xmhd_upwind_weight(v0_mag,he,chi_temp(2)*tgam_fac)
  c2 = divv*tgam_fac ! compression
  IF(xmhd_therm_equil)c2 = c2 + 1.d0/elec_ion_therm_rate(u0%Te,u0%N,mu_ion)
  c3 = tgam_fac*jac_dt*det
  IF(.NOT.xmhd_diss_centered)THEN
    c1u = 2.d0*c1u; c3 = 2.d0*c3
  END IF
  D(iT+1,iT+1)=c2*jac_dt*det + det
  c4 = DOT_PRODUCT(u0%dN,bhat)
  DO j=1,3
    D(iT+1,iT+1+j)=u0%V(j)*jac_dt*det &
      - ((chi_temp(1)-chi_temp(2))*c4*bhat(j) + chi_temp(2)*u0%dN(j))*c3/u0%N
    DO i=1,3
      D(iT+1+i,iT+1+j)=(chi_temp(1)-chi_temp(2))*bhat(i)*bhat(j)*c3 + c1u*u0%V(i)*u0%V(j)
    END DO
    D(iT+1+j,iT+1+j)=D(iT+1+j,iT+1+j)+chi_temp(2)*c3
  END DO
  !------------------------------------------------------------------------------
  ! dTe/dt rows
  !------------------------------------------------------------------------------
  IF(xmhd_two_temp)THEN
    !---dTe/dt(B_c) (te,1)
    IF(xmhd_adv_b)THEN
      c1 = 0.d0
      IF(xmhd_ohmic)c1 = -2.d0*eta_curr*tgam_fac*jac_dt*det/(mu0*u0%N*k_boltz)
      c2 = -jac_dt*det/(u0%N*elec_charge*mu0) ! advection
      DO j=1,3
        D(iTe+1,iB+3+j)=u0%J(j)*c1 + u0%dTe(j)*c2
      END DO
    END IF
    !---dTe/dt(V) (te,3:5)
    c1 = jac_dt*det ! advection
    c2 = u0%Te*tgam_fac*c1 ! compression
    DO l=1,3
      D(iTe+1,iV(l)+1)=u0%dTe(l)*c1
      D(iTe+1,iV(l)+1+l)=c2
    END DO
    !---dTe/dt(n) (te,6)
    IF(xmhd_adv_den)THEN
      c1 = 0.d0
      IF(xmhd_ohmic)c1 = eta_curr*tgam_fac*DOT_PRODUCT(u0%J,u0%J)/(mu0*u0%N*u0%N*k_boltz)
      c1 = c1 + DOT_PRODUCT(u0%J,u0%dTe)/(mu0*u0%N*u0%N*elec_charge) ! advection
      D(iTe+1,iN+1)=c1*jac_dt*det
    END IF
    !---dT/dt(Te) (7,te) and dTe/dt(T) (te,7)
    IF(xmhd_therm_equil)THEN
      rate=elec_ion_therm_rate(u0%Te,u0%N,mu_ion)
      D(iT+1,iTe+1)=(1.d0 - 3.d0*u0%Ti/u0%Te)*jac_dt*det/(2.d0*rate)
      D(iTe+1,iT+1)=-jac_dt*det/rate
    END IF
    !---dTe/dt(Te) (te,te)
    um = u0%V-u0%J/(mu0*u0%N*elec_charge) ! advection
    c1u = 0.d0
    IF(xmhd_upwind)c1u = jac_dt*det*xmhd_upwind_weight(magnitude(um),he,chi_temp(4)*tgam_fac)
    c2 = divv*tgam_fac ! compression
    IF(xmhd_therm_equil)c2 = c2 - (1.d0 - 3.d0*u0%Ti/u0%Te)/(2.d0*elec_ion_therm_rate(u0%Te,u0%N,mu_ion))
    c3 = tgam_fac*jac_dt*det
    IF(.NOT.xmhd_diss_centered)THEN
      c1u = 2.d0*c1u; c3 = 2.d0*c3
    END IF
    D(iTe+1,iTe+1)=c2*jac_dt*det + det
    c4 = DOT_PRODUCT(u0%dN,bhat)
    DO j=1,3
      D(iTe+1,iTe+1+j)=um(j)*jac_dt*det &
        - ((chi_temp(3)-chi_temp(4))*c4*bhat(j) + chi_temp(4)*u0%dN(j))*c3/u0%N
      DO i=1,3
        D(iTe+1+i,iTe+1+j)=(chi_temp(3)-chi_temp(4))*bhat(i)*bhat(j)*c3 + c1u*um(i)*um(j)
      END DO
      D(iTe+1+j,iTe+1+j)=D(iTe+1+j,iTe+1+j)+chi_temp(4)*c3
    END DO
  END IF
END IF
END SUBROUTINE xmhd_jac_qp
!------------------------------------------------------------------------------
!> Set up the block structure used to contract \ref xmhd_jac_qp coefficient tensors into local matrices
!!
!! For each row space `s` (1 Lagrange, 2 H(Curl), 3 Grad(H^1)) and cell kind `p` (1 fluid, 2 solid), the
!! active blocks `(f,g)` of \ref xmhd_mat_mask with a row field in space `s` (solid cells: B blocks only)
!! are stored as consecutive column ranges of one local matrix `C_s(nce_s, ntot)`. Blocks are ordered
!! by the test-function components they use: value only, value and derivative (gradient/curl), derivative
!! only. One GEMM over the value components then covers the first two groups and one over the derivative
!! components the last two (see \ref xmhd_jac_contract).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_plan_setup(plan,nce_lag,nce_hcurl,nce_hgrad,nqp)
TYPE(xmhd_jac_plan), INTENT(inout) :: plan !< Block structure
INTEGER(i4), INTENT(in) :: nce_lag !< Lagrange DOFs per cell
INTEGER(i4), INTENT(in) :: nce_hcurl !< H(Curl) DOFs per cell
INTEGER(i4), INTENT(in) :: nce_hgrad !< Grad(H^1) DOFs per cell
INTEGER(i4), INTENT(in) :: nqp !< Quadrature points per cell
INTEGER(i4) :: f,g,s,p,cat,k,n,off,ncat(3)
INTEGER(i4), ALLOCATABLE :: lf(:,:),lg(:,:)
LOGICAL :: need_val,need_der
CALL xmhd_jac_plan_delete(plan)
plan%nfld=xmhd_rep%nfields
plan%nqp=nqp
plan%nce=[nce_lag,nce_hcurl,nce_hgrad]
ALLOCATE(plan%fsp(plan%nfld),plan%co(plan%nfld))
plan%fsp=1
plan%fsp(1)=2
plan%fsp(2)=3
IF(j2_ind>0)plan%fsp(j2_ind)=2
plan%nct=0
DO f=1,plan%nfld
  plan%co(f)=plan%nct
  plan%nct=plan%nct+plan%ncomp(plan%fsp(f))
END DO
n=plan%nfld*plan%nfld
ALLOCATE(plan%chf(n,3,2),plan%chg(n,3,2),plan%choff(n,3,2))
ALLOCATE(lf(n,3),lg(n,3))
plan%chf=0; plan%chg=0; plan%choff=0
DO p=1,2
  DO s=1,3
    ncat=0
    DO f=1,plan%nfld
      IF(plan%fsp(f)/=s)CYCLE
      DO g=1,plan%nfld
        IF(xmhd_mat_mask(f,g)/=1)CYCLE
        IF((p==2).AND.((f>2).OR.(g>2)))CYCLE
        !---Test-function components used by the block (see xmhd_jac_qp)
        SELECT CASE(s)
        CASE(1) ! Lagrange: gradients for V-V, diagonal n/T/Te and n-n2 couplings
          need_der=((f>=3).AND.(f<=5).AND.(g>=3).AND.(g<=5))
          IF((f==g).AND.((f==6).OR.(f==7).OR.(f==te_ind)))need_der=.TRUE.
          need_val=.TRUE.
          IF(n2_ind>0)THEN
            IF(((f==6).AND.(g==n2_ind)).OR.((f==n2_ind).AND.(g==6)))THEN
              need_der=.TRUE.; need_val=.FALSE.
            END IF
            IF((f==n2_ind).AND.(g==n2_ind))need_der=.FALSE.
          END IF
        CASE(2) ! H(Curl): values for B-B, B-Bg and J2-J2
          need_val=(f==1).AND.((g==1).OR.(g==2))
          need_der=.TRUE.
          IF(j2_ind>0)THEN
            IF((f==j2_ind).AND.(g==j2_ind))THEN
              need_val=.TRUE.; need_der=.FALSE.
            END IF
          END IF
        CASE DEFAULT ! Grad(H^1): gradients only
          need_val=.FALSE.; need_der=.TRUE.
        END SELECT
        IF(need_val.AND.need_der)THEN
          cat=2
        ELSE IF(need_val)THEN
          cat=1
        ELSE
          cat=3
        END IF
        ncat(cat)=ncat(cat)+1
        lf(ncat(cat),cat)=f
        lg(ncat(cat),cat)=g
      END DO
    END DO
    !---Concatenate value-only, both, derivative-only
    k=0; off=0
    DO cat=1,3
      DO n=1,ncat(cat)
        k=k+1
        plan%chf(k,s,p)=lf(n,cat)
        plan%chg(k,s,p)=lg(n,cat)
        plan%choff(k,s,p)=off
        off=off+plan%nce(plan%fsp(lg(n,cat)))
      END DO
      IF(cat==1)plan%cold0(s,p)=off
      IF(cat==2)plan%colv(s,p)=off
    END DO
    plan%nch(s,p)=k
    plan%nv1(s,p)=ncat(1)
    plan%nvb(s,p)=ncat(1)+ncat(2)
    plan%ntot(s,p)=off
  END DO
END DO
DO s=1,3
  plan%ntmax(s)=MAX(1,MAXVAL(plan%ntot(s,:)))
END DO
DEALLOCATE(lf,lg)
END SUBROUTINE xmhd_jac_plan_setup
!------------------------------------------------------------------------------
!> Free a Jacobian block structure
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_plan_delete(plan)
TYPE(xmhd_jac_plan), INTENT(inout) :: plan !< Block structure
IF(ALLOCATED(plan%fsp))DEALLOCATE(plan%fsp,plan%co)
IF(ALLOCATED(plan%chf))DEALLOCATE(plan%chf,plan%chg,plan%choff)
plan%nch=0; plan%nv1=0; plan%nvb=0; plan%ntot=0; plan%colv=0; plan%cold0=0
END SUBROUTINE xmhd_jac_plan_delete
!------------------------------------------------------------------------------
!> Allocate the per-thread work arrays of a Jacobian build and point local matrix views into them
!!
!! `mloc(f,g,p)%%m` is a view of the columns of block `(f,g)` in the local matrix `wk(s)%%c` of its row space
!! for cell kind `p`; only blocks of the plan are associated. `mloc(f,g,p)%%ind` is the entry position table
!! of the block's (row space, column space) pair in `wk(s)%%ind`: blocks with the same spaces have the same
!! graph, so the positions found for the first of them are reused for the others when assembling by
!! column search (reset per cell with \ref xmhd_jac_reset_ind).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_work_alloc(plan,wk,mloc)
TYPE(xmhd_jac_plan), INTENT(in) :: plan !< Block structure
TYPE(xmhd_jac_work), INTENT(inout) :: wk(3) !< Work arrays per row space
TYPE(oft_local_mat), INTENT(inout) :: mloc(:,:,:) !< Local matrix views [nfld,nfld,2]
INTEGER(i4) :: s,p,k,f,g,m,ng,t,ioff(3)
ioff(1)=0; ioff(2)=plan%nce(1); ioff(3)=plan%nce(1)+plan%nce(2)
DO s=1,3
  m=plan%nce(s)
  ALLOCATE(wk(s)%ev(m,MAX(1,plan%nval(s)),plan%nqp),wk(s)%ed(m,plan%nder(s),plan%nqp))
  ALLOCATE(wk(s)%wv(plan%ntmax(s),MAX(1,plan%nval(s))*plan%nqp))
  ALLOCATE(wk(s)%wd(plan%ntmax(s),plan%nder(s)*plan%nqp))
  ALLOCATE(wk(s)%c(m*plan%ntmax(s)),wk(s)%ind(MAX(1,m*SUM(plan%nce))))
  wk(s)%ev=0.d0; wk(s)%ed=0.d0; wk(s)%wv=0.d0; wk(s)%wd=0.d0; wk(s)%c=0.d0; wk(s)%ind=0
END DO
DO p=1,2
  DO s=1,3
    m=plan%nce(s)
    DO k=1,plan%nch(s,p)
      f=plan%chf(k,s,p); g=plan%chg(k,s,p)
      t=plan%fsp(g)
      ng=plan%nce(t)
      mloc(f,g,p)%m(1:m,1:ng)=>wk(s)%c(plan%choff(k,s,p)*m+1:(plan%choff(k,s,p)+ng)*m)
      mloc(f,g,p)%ind(1:m,1:ng)=>wk(s)%ind(ioff(t)*m+1:(ioff(t)+ng)*m)
    END DO
  END DO
END DO
END SUBROUTINE xmhd_jac_work_alloc
!------------------------------------------------------------------------------
!> Invalidate the entry position tables of a cell's local matrices (see \ref xmhd_jac_work_alloc)
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_reset_ind(mloc)
TYPE(oft_local_mat), INTENT(inout) :: mloc(:,:) !< Local matrices of the cell
INTEGER(i4) :: f,g
DO g=1,SIZE(mloc,2)
  DO f=1,SIZE(mloc,1)
    IF(ASSOCIATED(mloc(f,g)%ind))mloc(f,g)%ind(1,1)=0
  END DO
END DO
END SUBROUTINE xmhd_jac_reset_ind
!------------------------------------------------------------------------------
!> Free per-thread work arrays of a Jacobian build
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_work_free(wk,mloc)
TYPE(xmhd_jac_work), INTENT(inout) :: wk(3) !< Work arrays per row space
TYPE(oft_local_mat), INTENT(inout) :: mloc(:,:,:) !< Local matrix views
INTEGER(i4) :: s,i,j,p
DO s=1,3
  DEALLOCATE(wk(s)%ev,wk(s)%ed,wk(s)%wv,wk(s)%wd,wk(s)%c,wk(s)%ind)
END DO
DO p=1,SIZE(mloc,3)
  DO j=1,SIZE(mloc,2)
    DO i=1,SIZE(mloc,1)
      NULLIFY(mloc(i,j,p)%m,mloc(i,j,p)%ind)
    END DO
  END DO
END DO
END SUBROUTINE xmhd_jac_work_free
!------------------------------------------------------------------------------
!> Contract the coefficient tensor of one quadrature point with the trial functions
!!
!! For every block `(f,g)` of the plan and every test-function component `a` it uses, forms
!! `W(jc,(a,q)) = sum_b D((f,a),(g,b)) E^g_{jc,b}(x_q)` in the value (`wk%%wv`) or derivative (`wk%%wd`) work
!! array of the row space. Trial functions are taken from `wk(:)%%ev/ed(:,:,q)`.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_wform(plan,p,q,D,wk)
TYPE(xmhd_jac_plan), INTENT(in) :: plan !< Block structure
INTEGER(i4), INTENT(in) :: p !< Cell kind (1 fluid, 2 solid)
INTEGER(i4), INTENT(in) :: q !< Quadrature point
REAL(r8), INTENT(in) :: D(:,:) !< Coefficient tensor from \ref xmhd_jac_qp
TYPE(xmhd_jac_work), INTENT(inout) :: wk(3) !< Work arrays per row space
INTEGER(i4) :: s,k,f,g,sg,ng,off,ra,cb,a,kk,nv,nd,ncg,row
REAL(r8) :: dr(6)
DO s=1,3
  nv=plan%nval(s); nd=plan%nder(s)
  DO k=1,plan%nch(s,p)
    f=plan%chf(k,s,p); g=plan%chg(k,s,p); off=plan%choff(k,s,p)
    sg=plan%fsp(g); ng=plan%nce(sg); ncg=plan%ncomp(sg)
    ra=plan%co(f); cb=plan%co(g)
    !---Value components of the test functions
    IF(k<=plan%nvb(s,p))THEN
      DO a=1,nv
        kk=a+(q-1)*nv
        row=ra+a
        dr(1:ncg)=D(row,cb+1:cb+ncg)
        CALL wcol(wk(s)%wv(off+1:off+ng,kk))
      END DO
    END IF
    !---Derivative components (gradients or curls) of the test functions
    IF(k>plan%nv1(s,p))THEN
      DO a=1,nd
        kk=a+(q-1)*nd
        row=ra+nv+a
        dr(1:ncg)=D(row,cb+1:cb+ncg)
        CALL wcol(wk(s)%wd(off+1:off+ng,kk))
      END DO
    END IF
  END DO
END DO
CONTAINS
!> Contract one row of `D` with the trial functions of space `sg` at qp `q`: `w(jc) = sum_b dr(b) E_{jc,b}`
SUBROUTINE wcol(w)
REAL(r8), INTENT(out) :: w(:) !< Result [ng]
INTEGER(i4) :: jc
IF(ALL(dr(1:ncg)==0.d0))THEN
  w=0.d0
  RETURN
END IF
SELECT CASE(sg)
CASE(1) ! Lagrange: value, gradient
  !$omp simd
  DO jc=1,ng
    w(jc)=dr(1)*wk(1)%ev(jc,1,q)+dr(2)*wk(1)%ed(jc,1,q)+dr(3)*wk(1)%ed(jc,2,q)+dr(4)*wk(1)%ed(jc,3,q)
  END DO
CASE(2) ! H(Curl): value, curl
  !$omp simd
  DO jc=1,ng
    w(jc)=dr(1)*wk(2)%ev(jc,1,q)+dr(2)*wk(2)%ev(jc,2,q)+dr(3)*wk(2)%ev(jc,3,q) &
      +dr(4)*wk(2)%ed(jc,1,q)+dr(5)*wk(2)%ed(jc,2,q)+dr(6)*wk(2)%ed(jc,3,q)
  END DO
CASE DEFAULT ! Grad(H^1): gradient
  !$omp simd
  DO jc=1,ng
    w(jc)=dr(1)*wk(3)%ed(jc,1,q)+dr(2)*wk(3)%ed(jc,2,q)+dr(3)*wk(3)%ed(jc,3,q)
  END DO
END SELECT
END SUBROUTINE wcol
END SUBROUTINE xmhd_jac_wform
!------------------------------------------------------------------------------
!> Form the local matrices of a cell from the test functions and the contracted trial functions
!!
!! `C_s = Ev_s Wv_s^T + Ed_s Wd_s^T` over all quadrature points, where `Ev_s(nce,nval*nqp)` and
!! `Ed_s(nce,nder*nqp)` are the value and derivative components of the row-space test functions
!! (\ref xmhd_jac_gemm_nt).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_contract(plan,p,wk,jqc,cell)
TYPE(xmhd_jac_plan), INTENT(in) :: plan !< Block structure
INTEGER(i4), INTENT(in) :: p !< Cell kind (1 fluid, 2 solid)
TYPE(xmhd_jac_work), INTENT(inout) :: wk(3) !< Work arrays per row space
TYPE(xmhd_qcache_data), OPTIONAL, TARGET, INTENT(in) :: jqc !< Optional quadrature-point cache for hex sum-factorization
INTEGER(i4), OPTIONAL, INTENT(in) :: cell !< Cell index (required if `jqc` is present)
INTEGER(i4) :: s,m,n,colv,cold0,ldw
TYPE(oft_fem_qcache), POINTER :: scache
DO s=1,3
  m=plan%nce(s); n=plan%ntot(s,p)
  IF(n==0)CYCLE
  colv=plan%colv(s,p); cold0=plan%cold0(s,p); ldw=plan%ntmax(s)
  IF(PRESENT(jqc).AND.PRESENT(cell).AND.fem_qcache_use_hex_sf)THEN
    SELECT CASE(s)
    CASE(1)
      scache=>jqc%lag
    CASE(2)
      scache=>jqc%hcurl
    CASE DEFAULT
      scache=>jqc%hgrad
    END SELECT
    IF(scache%hex_sf_ok)THEN
      CALL fem_qcache_accum_mat(scache,cell,wk(s)%wv,wk(s)%wd,ldw,n,colv,cold0,wk(s)%c)
      CYCLE
    END IF
  END IF
  IF(colv>0)CALL xmhd_jac_gemm_nt(m,colv,plan%nval(s)*plan%nqp,wk(s)%ev,m,wk(s)%wv,ldw,0,0.d0,wk(s)%c,m,0)
  IF(n>colv)wk(s)%c(colv*m+1:n*m)=0.d0
  IF(n>cold0)CALL xmhd_jac_gemm_nt(m,n-cold0,plan%nder(s)*plan%nqp,wk(s)%ed,m,wk(s)%wd,ldw,cold0, &
    1.d0,wk(s)%c,m,cold0*m)
END DO
END SUBROUTINE xmhd_jac_contract
!------------------------------------------------------------------------------
!> Small GEMM `C = A B^T + beta C` used to form local Jacobian matrices (BLAS `dgemm`)
!!
!! `B` and `C` are passed as their full storage with offsets, so that column ranges of the work arrays can be
!! used without array temporaries. Called concurrently from OpenMP threads, so the BLAS must run
!! single-threaded inside OpenMP parallel regions (see the BLAS threading note in \ref xmhd_read_settings).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_gemm_nt(m,n,k,a,lda,b,ldb,ib0,beta,c,ldc,ic0)
INTEGER(i4), INTENT(in) :: m !< Rows of `A` and `C`
INTEGER(i4), INTENT(in) :: n !< Rows of `B`, columns of `C`
INTEGER(i4), INTENT(in) :: k !< Columns of `A` and `B`
INTEGER(i4), INTENT(in) :: lda !< Leading dimension of `A`
INTEGER(i4), INTENT(in) :: ldb !< Leading dimension of `B`
INTEGER(i4), INTENT(in) :: ib0 !< Offset of `B(1,1)` in `b`
INTEGER(i4), INTENT(in) :: ldc !< Leading dimension of `C`
INTEGER(i4), INTENT(in) :: ic0 !< Offset of `C(1,1)` in `c`
REAL(r8), INTENT(in) :: a(lda,*) !< Matrix `A` [m,k]
REAL(r8), INTENT(in) :: b(*) !< Storage of matrix `B` [n,k]
REAL(r8), INTENT(in) :: beta !< Scale of `C` on input
REAL(r8), INTENT(inout) :: c(*) !< Storage of matrix `C` [m,n]
CALL dgemm('N','T',m,n,k,1.d0,a,lda,b(ib0+1),ldb,beta,c(ic0+1),ldc)
END SUBROUTINE xmhd_jac_gemm_nt
!------------------------------------------------------------------------------
!> Build the CSR position map of the local Jacobian entries for the current level (native matrices)
!!
!! For every cell and every (row space, column space) pair used by the blocks of `plan`, stores the position
!! of each local entry within the row extent of its block, as `mat_add_values` computes with a search of
!! the row's column list (`oft_sort::search_array`). Assembly then adds local matrices without searching
!! (\ref xmhd_jac_add_native). Memory is `4*sum(nce_s*nce_t)` bytes per cell. The map is tied to the matrix
!! (column list, rows, non-zeros) and rebuilt by \ref xmhd_build_ops if that changes. Must not be called
!! from inside an OpenMP parallel region.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_posmap_setup(ops,plan)
TYPE(xmhd_ops), INTENT(inout) :: ops !< Operator container of the current level
TYPE(xmhd_jac_plan), INTENT(in) :: plan !< Block structure of the current level
INTEGER(i4) :: i,s,t,k,f,g,jr,jc,jp,jn,o,rf(3,3),cf(3,3)
INTEGER(i4), ALLOCATABLE :: dofs(:,:)
REAL(r8) :: est
LOGICAL :: fail
TYPE(xmhd_jac_posmap_data), POINTER :: pm
TYPE(oft_timer) :: mytimer
CALL xmhd_jac_posmap_delete(ops)
IF(xmhd_jac_posmap<=0)RETURN
SELECT TYPE(Jac=>ops%J)
CLASS IS(oft_native_matrix)
  CALL mytimer%tick
  ALLOCATE(ops%pm)
  pm=>ops%pm
  !---Space pairs used by the blocks (fluid cells use all blocks) and a representative block of each
  rf=0; cf=0; pm%ncell=0
  DO k=1,plan%nch(1,1)+plan%nch(2,1)+plan%nch(3,1)
    s=1; o=k
    DO WHILE(o>plan%nch(s,1))
      o=o-plan%nch(s,1); s=s+1
    END DO
    f=plan%chf(o,s,1); g=plan%chg(o,s,1); t=plan%fsp(g)
    IF(pm%pair(s,t)>0)CYCLE
    pm%pair(s,t)=pm%ncell+1
    pm%ncell=pm%ncell+plan%nce(s)*plan%nce(t)
    rf(s,t)=f; cf(s,t)=g
  END DO
  pm%nc=mesh%nc
  est=4.d0*REAL(pm%ncell,8)*REAL(mesh%nc,8)/1.d6
  IF((xmhd_jac_posmap_maxmb>=0.d0).AND.(est>xmhd_jac_posmap_maxmb))THEN
    IF(oft_env%head_proc.AND.(oft_env%pm.OR.oft_debug_print(1)))WRITE(*,'(2X,A,I3,A,F12.3,A)') &
      'xMHD Jacobian position map skipped (level ',xmhd_level,'): ',est,' MB'
    DEALLOCATE(ops%pm)
    NULLIFY(ops%pm)
    RETURN
  END IF
  ALLOCATE(pm%rel(pm%ncell,mesh%nc))
  fail=.FALSE.
  !$omp parallel private(i,k,s,t,f,g,jr,jc,jp,jn,o,dofs) reduction(.OR.:fail)
  ALLOCATE(dofs(MAXVAL(plan%nce),3))
  !$omp do schedule(static)
  DO i=1,mesh%nc
    CALL oft_lagrange%ncdofs(i,dofs(1:plan%nce(1),1))
    CALL oft_hcurl%ncdofs(i,dofs(1:plan%nce(2),2))
    CALL oft_hgrad%ncdofs(i,dofs(1:plan%nce(3),3))
    DO t=1,3
      DO s=1,3
        IF(pm%pair(s,t)==0)CYCLE
        f=rf(s,t); g=cf(s,t); o=pm%pair(s,t)-1
        DO jr=1,plan%nce(s)
          jp=Jac%map(f,g)%ext(1,dofs(jr,s))
          jn=Jac%map(f,g)%ext(2,dofs(jr,s))
          DO jc=1,plan%nce(t)
            k=search_array(Jac%j_map(g)%offset+dofs(jc,t),Jac%lc(jp:jn),jn-jp+1)
            IF(k==0)fail=.TRUE.
            pm%rel(o+(jr-1)*plan%nce(t)+jc,i)=k
          END DO
        END DO
      END DO
    END DO
  END DO
  DEALLOCATE(dofs)
  !$omp end parallel
  IF(fail)CALL oft_abort('Entry not found','xmhd_jac_posmap_setup',__FILE__)
  pm%nr=Jac%nr
  pm%nnz=Jac%nnz
  pm%lc_ref=>Jac%lc
  pm%mem=4_i8*SIZE(pm%rel,KIND=i8)
  pm%setup_time=mytimer%tock()
  IF(oft_debug_print(1))THEN
    WRITE(*,'(2X,A,I3,A,F10.4,A,F12.3,A)')'xMHD Jacobian position map (level ',xmhd_level,'): setup ', &
      pm%setup_time,' s, ',REAL(pm%mem,8)/1.d6,' MB (rank 0)'
  END IF
END SELECT
END SUBROUTINE xmhd_jac_posmap_setup
!------------------------------------------------------------------------------
!> Test whether the CSR position map of a level matches its Jacobian matrix
!!
!! @result Is the map present and built for the current matrix?
!------------------------------------------------------------------------------
FUNCTION xmhd_jac_posmap_valid(ops) RESULT(valid)
TYPE(xmhd_ops), INTENT(in) :: ops !< Operator container
LOGICAL :: valid
valid=.FALSE.
IF(.NOT.ASSOCIATED(ops%pm))RETURN
IF(ops%pm%nc/=mesh%nc)RETURN
SELECT TYPE(Jac=>ops%J)
CLASS IS(oft_native_matrix)
  valid=(Jac%nr==ops%pm%nr).AND.(Jac%nnz==ops%pm%nnz).AND.ASSOCIATED(ops%pm%lc_ref,Jac%lc)
END SELECT
END FUNCTION xmhd_jac_posmap_valid
!------------------------------------------------------------------------------
!> Free the CSR position map of a level (safe to call if it was never built)
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_posmap_delete(ops)
TYPE(xmhd_ops), INTENT(inout) :: ops !< Operator container
IF(.NOT.ASSOCIATED(ops%pm))RETURN
IF(ASSOCIATED(ops%pm%rel))DEALLOCATE(ops%pm%rel)
DEALLOCATE(ops%pm)
NULLIFY(ops%pm)
END SUBROUTINE xmhd_jac_posmap_delete
!------------------------------------------------------------------------------
!> Add the local Jacobian matrices of one cell to a native matrix using precomputed positions
!!
!! Equivalent to `mat_add_local` (\ref fem_composite::fem_mat_add_local "fem_mat_add_local") with
!! `mat_add_values`, without searching the column lists. Locks the row field if `tlocks` is present.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_add_native(Jac,pm,plan,mtmp,iloc,cell,tlocks)
CLASS(oft_native_matrix), INTENT(inout) :: Jac !< Jacobian matrix
TYPE(xmhd_jac_posmap_data), INTENT(in) :: pm !< Position map
TYPE(xmhd_jac_plan), INTENT(in) :: plan !< Block structure
TYPE(oft_local_mat), INTENT(in) :: mtmp(:,:) !< Local matrices of the cell
TYPE(oft_1d_int), INTENT(in) :: iloc(:) !< Local-to-global DOF maps per field
INTEGER(i4), INTENT(in) :: cell !< Cell index
INTEGER(KIND=omp_lock_kind), OPTIONAL, INTENT(inout) :: tlocks(:) !< Per-field locks
INTEGER(i4) :: f,g,s,t,o,nr,nc,jr,jc,k,jp
DO f=1,plan%nfld
  IF(PRESENT(tlocks))CALL omp_set_lock(tlocks(f))
  s=plan%fsp(f); nr=plan%nce(s)
  DO g=1,plan%nfld
    IF(.NOT.ASSOCIATED(mtmp(f,g)%m))CYCLE
    t=plan%fsp(g); nc=plan%nce(t)
    o=pm%pair(s,t)-1
    !---Row by row: positions of one row are contiguous in the map and close together in M
    DO jr=1,nr
      jp=Jac%map(f,g)%ext(1,iloc(f)%v(jr))-1
      k=o+(jr-1)*nc
      DO jc=1,nc
        Jac%M(jp+pm%rel(k+jc,cell))=Jac%M(jp+pm%rel(k+jc,cell))+mtmp(f,g)%m(jr,jc)
      END DO
    END DO
  END DO
  IF(PRESENT(tlocks))CALL omp_unset_lock(tlocks(f))
END DO
END SUBROUTINE xmhd_jac_add_native
!------------------------------------------------------------------------------
!> Scale, apply boundary conditions to and add the local Jacobian matrices of one cell
!!
!! Shared by both implementations of \ref xmhd_build_ops. Applies the velocity/density/hyper-field
!! scale factors, zeroes Dirichlet rows, rotates velocity rows for normal/tangential BCs, packs
!! revolved-periodic velocity blocks and adds the result to the matrix (without locks for cells that
!! do not share DOFs with other thread partitions, see \ref xmhd_setup_cell_shared).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_finish_cell(Jac,mtmp,iloc,j_lag,j_hgrad,j_hcurl,solid,nolock,tlocks,plan,cell)
CLASS(oft_matrix), INTENT(inout) :: Jac !< Jacobian matrix
TYPE(oft_local_mat), INTENT(inout) :: mtmp(:,:) !< Local matrices of the cell
TYPE(oft_1d_int), INTENT(in) :: iloc(:) !< Local-to-global DOF maps per field
INTEGER(i4), INTENT(in) :: j_lag(:) !< Lagrange DOFs of the cell
INTEGER(i4), INTENT(in) :: j_hgrad(:) !< Grad(H^1) DOFs of the cell
INTEGER(i4), INTENT(in) :: j_hcurl(:) !< H(Curl) DOFs of the cell
LOGICAL, INTENT(in) :: solid !< Solid cell (B blocks only)?
LOGICAL, INTENT(in) :: nolock !< Add without locking?
INTEGER(KIND=omp_lock_kind), INTENT(inout) :: tlocks(:) !< Per-field locks
TYPE(xmhd_jac_plan), INTENT(in) :: plan !< Block structure
INTEGER(i4), INTENT(in) :: cell !< Cell index
INTEGER(i4) :: m,jr,jc
REAL(r8) :: umat(3,3),uvec(3)
!---Scale factors
DO m=1,xmhd_rep%nfields
  IF(ASSOCIATED(mtmp(3,m)%m).AND.(m/=3))mtmp(3,m)%m = mtmp(3,m)%m/vel_scale
  IF(ASSOCIATED(mtmp(m,3)%m).AND.(m/=3))mtmp(m,3)%m = mtmp(m,3)%m*vel_scale
  IF(ASSOCIATED(mtmp(4,m)%m).AND.(m/=4))mtmp(4,m)%m = mtmp(4,m)%m/vel_scale
  IF(ASSOCIATED(mtmp(m,4)%m).AND.(m/=4))mtmp(m,4)%m = mtmp(m,4)%m*vel_scale
  IF(ASSOCIATED(mtmp(5,m)%m).AND.(m/=5))mtmp(5,m)%m = mtmp(5,m)%m/vel_scale
  IF(ASSOCIATED(mtmp(m,5)%m).AND.(m/=5))mtmp(m,5)%m = mtmp(m,5)%m*vel_scale
  IF(ASSOCIATED(mtmp(6,m)%m).AND.(m/=6))mtmp(6,m)%m = mtmp(6,m)%m/den_scale
  IF(ASSOCIATED(mtmp(m,6)%m).AND.(m/=6))mtmp(m,6)%m = mtmp(m,6)%m*den_scale
  IF(ASSOCIATED(mtmp(7,m)%m).AND.(m/=7))mtmp(7,m)%m = mtmp(7,m)%m/temp_scale
  IF(ASSOCIATED(mtmp(m,7)%m).AND.(m/=7))mtmp(m,7)%m = mtmp(m,7)%m*temp_scale
  IF((te_ind>0).AND.(m/=te_ind))THEN
    IF(ASSOCIATED(mtmp(te_ind,m)%m))mtmp(te_ind,m)%m = mtmp(te_ind,m)%m/temp_scale
    IF(ASSOCIATED(mtmp(m,te_ind)%m))mtmp(m,te_ind)%m = mtmp(m,te_ind)%m*temp_scale
  END IF
  IF((n2_ind>0).AND.(m/=n2_ind))THEN
    IF(ASSOCIATED(mtmp(n2_ind,m)%m))mtmp(n2_ind,m)%m = mtmp(n2_ind,m)%m/n2_scale
    IF(ASSOCIATED(mtmp(m,n2_ind)%m))mtmp(m,n2_ind)%m = mtmp(m,n2_ind)%m*n2_scale
  END IF
  IF((j2_ind>0).AND.(m/=j2_ind))THEN
    IF(ASSOCIATED(mtmp(j2_ind,m)%m))mtmp(j2_ind,m)%m = mtmp(j2_ind,m)%m/j2_scale
    IF(ASSOCIATED(mtmp(m,j2_ind)%m))mtmp(m,j2_ind)%m = mtmp(m,j2_ind)%m*j2_scale
  END IF
END DO
!---Dirichlet rows
CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%b1_bc(j_hcurl),1)
CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%b2_bc(j_hgrad),2)
IF(.NOT.solid)THEN
  CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%n_bc(j_lag),6)
  CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%t_bc(j_lag),7)
  IF(xmhd_two_temp)CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%t_bc(j_lag),te_ind)
  !---Velocity BC
  IF(ANY(oft_xmhd_ops%v_bc_type(j_lag)>1))THEN
    DO jr=1,oft_lagrange%nce
      IF(oft_lagrange%global%gbe(j_lag(jr)))THEN
        CALL lag_vbc_tensor(oft_lagrange,j_lag(jr),oft_xmhd_ops%v_bc_type(j_lag(jr)),umat)
        DO m=1,xmhd_rep%nfields
          IF(ASSOCIATED(mtmp(3,m)%m))THEN
            DO jc=1,SIZE(mtmp(3,m)%m,2)
              uvec(1)=mtmp(3,m)%m(jr,jc)
              uvec(2)=mtmp(4,m)%m(jr,jc)
              uvec(3)=mtmp(5,m)%m(jr,jc)
              uvec = MATMUL(umat,uvec)
              mtmp(3,m)%m(jr,jc)=uvec(1)
              mtmp(4,m)%m(jr,jc)=uvec(2)
              mtmp(5,m)%m(jr,jc)=uvec(3)
            END DO
          END IF
        END DO
      END IF
    END DO
  END IF
  CALL xmhd_rep%mat_zero_local_rows(mtmp,(oft_xmhd_ops%v_bc_type(j_lag)==1),3)
  CALL xmhd_rep%mat_zero_local_rows(mtmp,(ABS(oft_xmhd_ops%v_bc_type(j_lag))==1),4)
  CALL xmhd_rep%mat_zero_local_rows(mtmp,(ABS(oft_xmhd_ops%v_bc_type(j_lag))==1),5)
  !---Handle rotational periodicity
  IF(mesh%periodic%revolved)THEN
    CALL lagrange_vector_packblock(oft_lagrange,mtmp(3:5,3:5),j_lag)
    DO m=1,xmhd_rep%nfields
      IF(m>=3.AND.m<=5)CYCLE
      IF(ASSOCIATED(mtmp(m,3)%m))CALL lagrange_vector_packcols(oft_lagrange,mtmp(m,3:5),j_lag)
      IF(ASSOCIATED(mtmp(3,m)%m))CALL lagrange_vector_packrows(oft_lagrange,mtmp(3:5,m),j_lag)
    END DO
  END IF
END IF
!---Add local contribution to full matrix (precomputed positions for native matrices, if available)
IF(ASSOCIATED(oft_xmhd_ops%pm))THEN
  SELECT TYPE(Jac)
  CLASS IS(oft_native_matrix)
    IF(nolock)THEN
      CALL xmhd_jac_add_native(Jac,oft_xmhd_ops%pm,plan,mtmp,iloc,cell)
    ELSE
      CALL xmhd_jac_add_native(Jac,oft_xmhd_ops%pm,plan,mtmp,iloc,cell,tlocks)
    END IF
    RETURN
  END SELECT
END IF
!---Column search: positions found for the first block of each (row, column) space pair are reused
CALL xmhd_jac_reset_ind(mtmp)
IF(nolock)THEN
  CALL xmhd_rep%mat_add_local(Jac,mtmp,iloc)
ELSE
  CALL xmhd_rep%mat_add_local(Jac,mtmp,iloc,tlocks)
END IF
END SUBROUTINE xmhd_jac_finish_cell
!------------------------------------------------------------------------------
!> Quadrature rule of the Jacobian on the current level
!!
!! The finest level's rule, except for coarse polynomial levels on the finest mesh with the experimental
!! `xmhd_coarse_quad`, which use the rule of the level's own H(Curl) space.
!------------------------------------------------------------------------------
FUNCTION xmhd_jac_quad() RESULT(quad)
TYPE(oft_quad_type), POINTER :: quad
quad=>xmhd_ML_hcurl%levels(xmhd_ML_hcurl%nlevels)%fe%quad
IF(xmhd_coarse_quad.AND.(mesh%nc==mg_mesh%meshes(mg_mesh%mgdim)%nc))quad=>oft_hcurl%quad
END FUNCTION xmhd_jac_quad
!------------------------------------------------------------------------------
!> Update Jacobian matrix with new fields
!!
!! The local matrices are formed from the pointwise coefficient tensors of \ref xmhd_jac_qp (shared by both
!! implementations) by batched contractions over the quadrature points of each cell
!! (\ref xmhd_jac_wform, \ref xmhd_jac_contract). Basis functions and fields are either evaluated directly
!! (\ref xmhd_jac_direct; `xmhd_qcache=0`, and levels on coarse meshes) or taken from the
!! quadrature-point cache (\ref xmhd_jac_qcache; `xmhd_qcache=1`, levels on the finest mesh, including
!! coarse polynomial levels). Scaling, boundary conditions and assembly are shared
!! (\ref xmhd_jac_finish_cell).
!------------------------------------------------------------------------------
subroutine xmhd_build_ops(fullin,refin)
class(fem_interp), intent(inout) :: fullin !< Interpolator to evaluate fields
class(fem_interp), optional, intent(inout) :: refin !< Optional start-of-step reference interpolator for semi-implicit term
integer(i4) :: i,j,jr,jc,jtmp(1)
integer(KIND=omp_lock_kind), allocatable, dimension(:) :: tlocks
real(r8) :: umat(3,3)
class(oft_vector), pointer :: tmp
logical :: jac_nolock,use_qc
class(oft_matrix), pointer :: Jac
TYPE(oft_quad_type), POINTER :: quad
TYPE(xmhd_jac_plan) :: plan
TYPE(xmhd_qcache_data), POINTER :: jqc,fqc
DEBUG_STACK_PUSH
IF(xmhd_use_schur.OR.(xmhd_si>0.d0).OR.(xmhd_si_sound>0.d0))THEN
  IF(PRESENT(refin))THEN
    CALL xmhd_build_ops_schur_si(fullin,refin)
  ELSE
    CALL xmhd_build_ops_schur_si(fullin)
  END IF
  DEBUG_STACK_POP
  RETURN
END IF
IF(oft_debug_print(2))write(*,'(4X,A,I4)')'Building xMHD Jacobian: ',xmhd_level
!---
Jac=>oft_xmhd_ops%J
!---Cells not sharing DOFs with other thread partitions (see xmhd_setup_cell_shared) can add
!---to native matrices without locking; other matrix types always use the per-field locks
CALL xmhd_setup_cell_shared()
jac_nolock=.FALSE.
SELECT TYPE(Jac)
  CLASS IS(oft_native_matrix)
    jac_nolock=.TRUE.
END SELECT
!---Implementation: quadrature cache for levels on the finest mesh (see xmhd_set_ops)
use_qc=.FALSE.
NULLIFY(jqc,fqc)
IF(xmhd_qcache==1)THEN
  SELECT TYPE(fullin)
  CLASS IS(xmhd_interp)
    fqc=>oft_xmhd_ops_ML(xmhd_nlevels)%qc
    jqc=>oft_xmhd_ops%qc
    IF(ASSOCIATED(jqc))THEN
      IF(ASSOCIATED(jqc%rec))fqc=>jqc%rec ! Own quadrature rule (xmhd_coarse_quad)
    END IF
    IF(xmhd_qcache_valid(jqc).AND.ASSOCIATED(fqc))THEN
      use_qc=ASSOCIATED(jqc%geom,fqc%geom).AND.ASSOCIATED(fqc%lag_fe,fullin%lag_rep) &
        .AND.ASSOCIATED(fqc%hcurl_fe,fullin%curl_rep).AND.ASSOCIATED(fqc%hgrad_fe,fullin%grad_rep)
    END IF
  END SELECT
END IF
!------------------------------------------------------------------------------
! Reset matrices
!------------------------------------------------------------------------------
CALL Jac%zero
!--Setup thread locks
ALLOCATE(tlocks(xmhd_rep%nfields))
DO i=1,xmhd_rep%nfields
  call omp_init_lock(tlocks(i))
END DO
!------------------------------------------------------------------------------
! Construct matrix
!------------------------------------------------------------------------------
IF(use_qc)THEN
  CALL xmhd_jac_plan_setup(plan,oft_lagrange%nce,oft_hcurl%nce,oft_hgrad%nce,jqc%geom%nqp)
ELSE
  quad=>xmhd_jac_quad()
  CALL xmhd_jac_plan_setup(plan,oft_lagrange%nce,oft_hcurl%nce,oft_hgrad%nce,quad%np)
END IF
!---CSR position map (native matrices; rebuilt if the matrix changed)
IF(xmhd_jac_posmap>0)THEN
  IF(.NOT.xmhd_jac_posmap_valid(oft_xmhd_ops))CALL xmhd_jac_posmap_setup(oft_xmhd_ops,plan)
ELSE
  CALL xmhd_jac_posmap_delete(oft_xmhd_ops)
END IF
IF(use_qc)THEN
  SELECT TYPE(fullin)
  CLASS IS(xmhd_interp)
    CALL xmhd_jac_qcache(plan,jqc,fqc,fullin,Jac,jac_nolock,tlocks)
  END SELECT
ELSE
  CALL xmhd_jac_direct(plan,fullin,Jac,jac_nolock,tlocks)
END IF
CALL xmhd_jac_plan_delete(plan)
!--Destroy thread locks
DO i=1,xmhd_rep%nfields
  CALL omp_destroy_lock(tlocks(i))
END DO
DEALLOCATE(tlocks)
!------------------------------------------------------------------------------
! Set BC diagnoals
!------------------------------------------------------------------------------
IF(oft_debug_print(2))write(*,'(4X,A)')'Setting BCs'
CALL fem_dirichlet_diag(oft_hcurl,Jac,oft_xmhd_ops%b1_bc,1)
CALL fem_dirichlet_diag(oft_hgrad,Jac,oft_xmhd_ops%b2_bc,2)
CALL fem_dirichlet_diag(oft_lagrange,Jac,oft_xmhd_ops%n_bc,6)
CALL fem_dirichlet_diag(oft_lagrange,Jac,oft_xmhd_ops%t_bc,7)
IF(xmhd_two_temp)CALL fem_dirichlet_diag(oft_lagrange,Jac,oft_xmhd_ops%t_bc,te_ind)
!---Velocity BC
IF(xmhd_vbcdir)THEN
  DO i=1,oft_lagrange%nbe
    IF(.NOT.oft_lagrange%linkage%leo(i))CYCLE
    j=oft_lagrange%lbe(i)
    IF(oft_xmhd_ops%v_bc_type(j)<=1)CYCLE
    IF(.NOT.oft_lagrange%global%gbe(j))CYCLE
    jtmp=j
    CALL lag_vbc_diag(oft_lagrange,j,oft_xmhd_ops%v_bc_type(j),umat)
    CALL lagrange_vector_transmat(oft_lagrange,umat,j)
    DO jr=1,3
      DO jc=1,3
        CALL Jac%add_values(jtmp,jtmp,umat(jr,jc),1,1,jr+2,jc+2)
      END DO
    END DO
  END DO
END IF
CALL fem_dirichlet_diag(oft_lagrange,Jac,(oft_xmhd_ops%v_bc_type==1),3)
CALL fem_dirichlet_diag(oft_lagrange,Jac,(ABS(oft_xmhd_ops%v_bc_type)==1),4)
CALL fem_dirichlet_diag(oft_lagrange,Jac,(ABS(oft_xmhd_ops%v_bc_type)==1),5)
!------------------------------------------------------------------------------
! Final assembly
!------------------------------------------------------------------------------
call oft_xmhd_create(tmp)
call Jac%assemble(tmp)
call tmp%delete
DEALLOCATE(tmp)
DEBUG_STACK_POP
end subroutine xmhd_build_ops

subroutine xmhd_build_ops_schur_si(fullin,refin)
class(fem_interp), intent(inout) :: fullin !< Interpolator to evaluate fields
class(fem_interp), optional, intent(inout) :: refin !< Optional start-of-step reference interpolator for semi-implicit term
type(oft_local_mat), allocatable, dimension(:,:) :: mtmp,mtmp_solid,mtmp_sv,mtmp_b,mtmp_b_solid,mtmp_s
TYPE(oft_local_mat), ALLOCATABLE, DIMENSION(:,:) :: mtmp_jvb,mtmp_jvs,mtmp_jbv,mtmp_jsv
type(oft_1d_int), allocatable, dimension(:) :: iloc,iloc_b,iloc_v,iloc_s
integer(i4) :: ii,i,ip,j,m,n,jr,jc,jp,nrows,jtmp(1),vi,vj,vl,vm,vk,vlc,nb_f,ns_f
integer(i4), allocatable, target :: j_lag(:),j_hgrad(:),j_hcurl(:)
integer(i4), parameter :: lev_cevita(3,6)=RESHAPE([1,2,3, 1,3,2, 2,3,1, 2,1,3, 3,1,2, 3,2,1],[3,6])
integer(KIND=omp_lock_kind), allocatable, dimension(:) :: tlocks,tlocks_b,tlocks_v,tlocks_s
real(r8) :: f,diff,chi_temp(4),bmag,det,uvec(3),umat(3,3),nu_tmp(2),ten1(3,3)
real(r8) :: c_sv,c_cs,gp0_sv,dp0_sv(3),dB0_sv(3,3)
real(r8) :: si_ca,si_cs,si_gp0,si_dp0(3),dB0_si(3,3),fulltmp_ref(40),si_loc,lam_q
real(r8), pointer :: lam_loc(:),eta_loc(:)
real(r8), allocatable, target :: b0_lag_loc(:,:),bref_lag_loc(:,:)
real(r8), pointer :: b0_lag_ptr(:,:) => NULL()
real(r8), pointer :: bref_lag_ptr(:,:) => NULL()
real(r8), allocatable, target :: lag_rop(:),lag_gop(:,:),hgrad_rop(:,:)
real(r8), allocatable, target :: hcurl_rop(:,:),hcurl_cop(:,:)
real(r8), allocatable :: lag_gopt(:,:),hgrad_ropt(:,:)
real(r8), allocatable :: hcurl_ropt(:,:),hcurl_copt(:,:)
class(oft_vector), pointer :: tmp
real(r8) :: goptmp(3,4),vol,b(1,1),eta_curr,u,c1,c2,c3,c4,divv,tgam_fac,fulltmp(40)
real(r8) :: bhat(3),dvT(3,3),pt(3),diff_tmp,c_gyro,krok_delta
real(r8) :: he,v0_mag,cgop(3,6),uten(3,3,3)
logical :: curved,build_si,si_ref,build_J,build_jvb,build_jvs,build_jbv,build_jsv,use_qc,jac_nolock
class(oft_matrix), pointer :: Jac,Jac_B,Jac_V,Jac_S,Jac_VB,Jac_VS,Jac_BV,Jac_SV
type(oft_quad_type), pointer :: quad
type(xmhd_loc_values) :: u0,uref
TYPE(xmhd_jac_plan) :: plan
TYPE(xmhd_qcache_data), POINTER :: jqc,fqc
DEBUG_STACK_PUSH
NULLIFY(lam_loc,eta_loc)
IF(ASSOCIATED(eq_lam_mu_field).AND.(xmhd_level==xmhd_nlevels))CALL eq_lam_mu_field%get_local(lam_loc)
IF(ASSOCIATED(eq_eta_field).AND.(xmhd_level==xmhd_nlevels))CALL eq_eta_field%get_local(eta_loc)
IF(oft_debug_print(2))write(*,'(4X,A,I4)')'Building xMHD Jacobian: ',xmhd_level
!---
Jac=>oft_xmhd_ops%J
build_J=ASSOCIATED(Jac)
NULLIFY(Jac_B,Jac_V,Jac_S,Jac_VB,Jac_VS,Jac_BV,Jac_SV)
build_jvb=.FALSE.
build_jvs=.FALSE.
build_jbv=.FALSE.
build_jsv=.FALSE.
nb_f=xmhd_schur_nb
ns_f=0
IF(xmhd_use_schur)THEN
  Jac_B=>oft_xmhd_ops%J_BB
  Jac_V=>oft_xmhd_ops%S_V
  IF(xmhd_schur_has_s)THEN
    Jac_S=>oft_xmhd_ops%J_SS
    ns_f=xmhd_schur_ns
  END IF
  IF(ASSOCIATED(oft_xmhd_ops%J_VB))THEN
    Jac_VB=>oft_xmhd_ops%J_VB
    build_jvb=.TRUE.
  END IF
  IF(ASSOCIATED(oft_xmhd_ops%J_VS))THEN
    Jac_VS=>oft_xmhd_ops%J_VS
    build_jvs=.TRUE.
  END IF
  IF(ASSOCIATED(oft_xmhd_ops%J_BV))THEN
    Jac_BV=>oft_xmhd_ops%J_BV
    build_jbv=.TRUE.
  END IF
  IF(ASSOCIATED(oft_xmhd_ops%J_SV))THEN
    Jac_SV=>oft_xmhd_ops%J_SV
    build_jsv=.TRUE.
  END IF
END IF
quad=>xmhd_ML_hcurl%levels(xmhd_ML_hcurl%nlevels)%fe%quad !oft_hcurl%quad
tgam_fac=temp_gamma - 1.d0
build_si=(xmhd_si>0.d0).OR.(xmhd_si_sound>0.d0)
si_ref=build_si.AND.PRESENT(refin)
!------------------------------------------------------------------------------
! Reset matrices
!------------------------------------------------------------------------------
IF(build_J)CALL Jac%zero
IF(xmhd_use_schur)THEN
  CALL Jac_B%zero
  CALL Jac_V%zero
  IF(xmhd_schur_has_s)CALL Jac_S%zero
  IF(build_jvb)CALL Jac_VB%zero
  IF(build_jvs)CALL Jac_VS%zero
  IF(build_jbv)CALL Jac_BV%zero
  IF(build_jsv)CALL Jac_SV%zero
END IF
!--Setup thread locks
IF(build_J)THEN
  ALLOCATE(tlocks(xmhd_rep%nfields))
  DO i=1,xmhd_rep%nfields
    call omp_init_lock(tlocks(i))
  END DO
END IF
IF(xmhd_use_schur)THEN
  ALLOCATE(tlocks_b(nb_f),tlocks_v(3))
  DO i=1,nb_f
    CALL omp_init_lock(tlocks_b(i))
  END DO
  DO i=1,3
    CALL omp_init_lock(tlocks_v(i))
  END DO
  IF(xmhd_schur_has_s)THEN
    ALLOCATE(tlocks_s(ns_f))
    DO i=1,ns_f
      CALL omp_init_lock(tlocks_s(i))
    END DO
  END IF
END IF
NULLIFY(b0_lag_ptr)
IF(((xmhd_use_schur.AND.(xmhd_schur_sv_scale>0.d0)).OR. &
  (build_si.AND.(xmhd_si>0.d0).AND.(.NOT.si_ref))).AND.xmhd_jcb.AND.xmhd_adv_b)THEN
  IF((xmhd_level==xmhd_nlevels).AND.ALLOCATED(xmhd_si_b_vlag).AND.ASSOCIATED(xmhd_si_b_src))THEN
    SELECT TYPE(fullin)
      CLASS IS(xmhd_interp)
        IF(ASSOCIATED(fullin%u,xmhd_si_b_src))b0_lag_ptr=>xmhd_si_b_vlag
    END SELECT
  END IF
  IF(.NOT.ASSOCIATED(b0_lag_ptr))THEN
    ALLOCATE(b0_lag_loc(oft_lagrange%ne,3))
    IF(build_si.AND.(xmhd_si>0.d0).AND.(.NOT.si_ref).AND.(xmhd_level==xmhd_nlevels))THEN
      CALL xmhd_project_b_vlag(fullin,oft_lagrange,xmhd_ML_vlagrange%current_level,b0_lag_loc)
    ELSE
      CALL xmhd_project_b_vlag(fullin,oft_lagrange,xmhd_ML_vlagrange%current_level,b0_lag_loc,rtol=1.d-6)
    END IF
    b0_lag_ptr=>b0_lag_loc
  END IF
END IF
NULLIFY(bref_lag_ptr)
IF(build_si.AND.(xmhd_si>0.d0).AND.xmhd_jcb.AND.xmhd_adv_b)THEN
  IF(si_ref)THEN
    IF((xmhd_level==xmhd_nlevels).AND.ASSOCIATED(xmhd_si_ref))THEN
      IF((.NOT.ALLOCATED(xmhd_si_b_vlag)).OR.(.NOT.ASSOCIATED(xmhd_si_b_src,xmhd_si_ref)))THEN
        CALL xmhd_update_si_b_vlag(xmhd_si_ref)
      END IF
      bref_lag_ptr=>xmhd_si_b_vlag
    ELSE
      ALLOCATE(bref_lag_loc(oft_lagrange%ne,3))
      CALL xmhd_project_b_vlag(refin,oft_lagrange,xmhd_ML_vlagrange%current_level,bref_lag_loc,rtol=1.d-6)
      bref_lag_ptr=>bref_lag_loc
    END IF
  ELSE
    bref_lag_ptr=>b0_lag_ptr
  END IF
END IF
!------------------------------------------------------------------------------
! Construct matrix
!------------------------------------------------------------------------------
use_qc=.FALSE.
NULLIFY(jqc,fqc)
IF(xmhd_qcache==1)THEN
  SELECT TYPE(fullin)
  CLASS IS(xmhd_interp)
    fqc=>oft_xmhd_ops_ML(xmhd_nlevels)%qc
    jqc=>oft_xmhd_ops%qc
    IF(ASSOCIATED(jqc))THEN
      IF(ASSOCIATED(jqc%rec))fqc=>jqc%rec
    END IF
    IF(xmhd_qcache_valid(jqc).AND.ASSOCIATED(fqc))THEN
      use_qc=ASSOCIATED(jqc%geom,fqc%geom).AND.ASSOCIATED(fqc%lag_fe,fullin%lag_rep) &
        .AND.ASSOCIATED(fqc%hcurl_fe,fullin%curl_rep).AND.ASSOCIATED(fqc%hgrad_fe,fullin%grad_rep)
      IF(use_qc.AND.si_ref)THEN
        SELECT TYPE(refin)
        CLASS IS(xmhd_interp)
          ! Compatible with quadrature cache
        CLASS DEFAULT
          use_qc=.FALSE.
        END SELECT
      END IF
    END IF
  END SELECT
END IF
IF(use_qc)THEN
  CALL xmhd_setup_cell_shared()
  jac_nolock=.FALSE.
  IF(build_J)THEN
    SELECT TYPE(Jac)
      CLASS IS(oft_native_matrix)
        jac_nolock=.TRUE.
    END SELECT
  END IF
  CALL xmhd_jac_plan_setup(plan,oft_lagrange%nce,oft_hcurl%nce,oft_hgrad%nce,jqc%geom%nqp)
  IF(build_J)THEN
    IF(xmhd_jac_posmap>0)THEN
      IF(.NOT.xmhd_jac_posmap_valid(oft_xmhd_ops))CALL xmhd_jac_posmap_setup(oft_xmhd_ops,plan)
    ELSE
      CALL xmhd_jac_posmap_delete(oft_xmhd_ops)
    END IF
  END IF
  SELECT TYPE(fullin)
  CLASS IS(xmhd_interp)
    IF(si_ref)THEN
      SELECT TYPE(refin)
      CLASS IS(xmhd_interp)
        CALL xmhd_jac_schur_qcache(plan,jqc,fqc,fullin,build_si,si_ref,build_J, &
          build_jvb,build_jvs,build_jbv,build_jsv,nb_f,ns_f,b0_lag_ptr,bref_lag_ptr, &
          lam_loc,eta_loc,Jac,Jac_B,Jac_V,Jac_S,Jac_VB,Jac_VS,Jac_BV,Jac_SV, &
          jac_nolock,tlocks,tlocks_b,tlocks_v,tlocks_s,rint=refin)
      END SELECT
    ELSE
      CALL xmhd_jac_schur_qcache(plan,jqc,fqc,fullin,build_si,si_ref,build_J, &
        build_jvb,build_jvs,build_jbv,build_jsv,nb_f,ns_f,b0_lag_ptr,bref_lag_ptr, &
        lam_loc,eta_loc,Jac,Jac_B,Jac_V,Jac_S,Jac_VB,Jac_VS,Jac_BV,Jac_SV, &
        jac_nolock,tlocks,tlocks_b,tlocks_v,tlocks_s)
    END IF
  END SELECT
  CALL xmhd_jac_plan_delete(plan)
ELSE
!$omp parallel private(det,j_lag,j_hgrad,j_hcurl,lag_rop,lag_gop,hgrad_rop,hcurl_rop, &
!$omp hcurl_cop,curved,goptmp,vol,j,m,jr,jc,bhat,he,v0_mag,dvT,eta_curr,u,uvec,umat, &
!$omp mtmp,mtmp_solid,mtmp_sv,mtmp_b,mtmp_b_solid,mtmp_s,mtmp_jvb,mtmp_jvs,mtmp_jbv,mtmp_jsv, &
!$omp chi_temp,bmag,c1,c2,c3,c4,divv,nu_tmp,ten1, &
!$omp cgop,fulltmp,lag_gopt,pt,diff_tmp,hgrad_ropt,hcurl_ropt,hcurl_copt,uten,i,ii,iloc,iloc_b,iloc_v, &
!$omp iloc_s,u0,c_gyro,krok_delta,vi,vj,vl,vm,vk,vlc,c_sv,c_cs,gp0_sv,dp0_sv,dB0_sv, &
!$omp si_ca,si_cs,si_gp0,si_dp0,dB0_si,fulltmp_ref,uref,lam_q,si_loc)
!---Thread local arrays
allocate(j_lag(oft_lagrange%nce),j_hgrad(oft_hgrad%nce),j_hcurl(oft_hcurl%nce))
allocate(lag_rop(oft_lagrange%nce),lag_gop(3,oft_lagrange%nce))
allocate(hgrad_rop(3,oft_hgrad%nce))
allocate(hcurl_rop(3,oft_hcurl%nce),hcurl_cop(3,oft_hcurl%nce))
allocate(lag_gopt(oft_lagrange%nce,3),hgrad_ropt(oft_hgrad%nce,3))
allocate(hcurl_ropt(oft_hcurl%nce,3),hcurl_copt(oft_hcurl%nce,3))
allocate(mtmp(xmhd_rep%nfields,xmhd_rep%nfields))
CALL xmhd_rep%mat_setup_local(mtmp, xmhd_mat_mask)
IF(build_J)THEN
  ALLOCATE(mtmp_solid(xmhd_rep%nfields,xmhd_rep%nfields))
  mtmp_solid(1,1)%m=>mtmp(1,1)%m; mtmp_solid(1,2)%m=>mtmp(1,2)%m
  mtmp_solid(2,1)%m=>mtmp(2,1)%m; mtmp_solid(2,2)%m=>mtmp(2,2)%m
  ALLOCATE(iloc(xmhd_rep%nfields))
  iloc(1)%v=>j_hcurl
  iloc(2)%v=>j_hgrad
  DO i=3,7
    iloc(i)%v=>j_lag
  END DO
  IF(xmhd_two_temp)iloc(te_ind)%v=>j_lag
  IF(n2_ind>0)iloc(n2_ind)%v=>j_lag
  IF(j2_ind>0)iloc(j2_ind)%v=>j_hcurl
END IF
IF(xmhd_use_schur)THEN
  ALLOCATE(mtmp_sv(3,3),mtmp_b(nb_f,nb_f),mtmp_b_solid(nb_f,nb_f),iloc_b(nb_f),iloc_v(3))
  CALL ML_schur_V%current_level%mat_setup_local(mtmp_sv)
  DO vj=1,nb_f
    DO vi=1,nb_f
      mtmp_b(vi,vj)%m=>mtmp(xmhd_schur_b_fields(vi),xmhd_schur_b_fields(vj))%m
    END DO
  END DO
  mtmp_b_solid(1,1)%m=>mtmp(1,1)%m; mtmp_b_solid(1,2)%m=>mtmp(1,2)%m
  mtmp_b_solid(2,1)%m=>mtmp(2,1)%m; mtmp_b_solid(2,2)%m=>mtmp(2,2)%m
  iloc_b(1)%v=>j_hcurl; iloc_b(2)%v=>j_hgrad
  IF(nb_f>2)iloc_b(3)%v=>j_hcurl
  iloc_v(1)%v=>j_lag; iloc_v(2)%v=>j_lag; iloc_v(3)%v=>j_lag
  IF(xmhd_schur_has_s)THEN
    ALLOCATE(mtmp_s(ns_f,ns_f),iloc_s(ns_f))
    DO vi=1,ns_f
      iloc_s(vi)%v=>j_lag
      DO vj=1,ns_f
        mtmp_s(vi,vj)%m=>mtmp(xmhd_schur_s_fields(vi),xmhd_schur_s_fields(vj))%m
      END DO
    END DO
  END IF
  IF(build_jvb)THEN
    ALLOCATE(mtmp_jvb(3,nb_f))
    DO vj=1,nb_f
      DO vi=1,3
        mtmp_jvb(vi,vj)%m=>mtmp(2+vi,xmhd_schur_b_fields(vj))%m
      END DO
    END DO
  END IF
  IF(build_jvs)THEN
    ALLOCATE(mtmp_jvs(3,ns_f))
    DO vj=1,ns_f
      DO vi=1,3
        mtmp_jvs(vi,vj)%m=>mtmp(2+vi,xmhd_schur_s_fields(vj))%m
      END DO
    END DO
  END IF
  IF(build_jbv)THEN
    ALLOCATE(mtmp_jbv(nb_f,3))
    DO vj=1,3
      DO vi=1,nb_f
        mtmp_jbv(vi,vj)%m=>mtmp(xmhd_schur_b_fields(vi),2+vj)%m
      END DO
    END DO
  END IF
  IF(build_jsv)THEN
    ALLOCATE(mtmp_jsv(ns_f,3))
    DO vj=1,3
      DO vi=1,ns_f
        mtmp_jsv(vi,vj)%m=>mtmp(xmhd_schur_s_fields(vi),2+vj)%m
      END DO
    END DO
  END IF
END IF
!---Setup caching
IF(xmhd_level==xmhd_nlevels)THEN
  xmhd_lag_rop=>lag_rop
  xmhd_lag_gop=>lag_gop
  xmhd_hgrad_rop=>hgrad_rop
  xmhd_hcurl_rop=>hcurl_rop
  xmhd_hcurl_cop=>hcurl_cop
END IF
!------------------------------------------------------------------------------
! Integration loop
!------------------------------------------------------------------------------
!$omp do schedule(static)
DO ip=1,mesh%nparts
do ii=1,mesh%tloc_c(ip)%n
  i=mesh%tloc_c(ip)%v(ii)
  curved=cell_is_curved(mesh,i) ! Straight cell test
  he = xmhd_elem_size(i) ! Cell node spacing
  !---Get local to global DOF mapping
  call oft_lagrange%ncdofs(i,j_lag)
  call oft_hgrad%ncdofs(i,j_hgrad)
  call oft_hcurl%ncdofs(i,j_hcurl)
  !---Zero local matrix
  CALL xmhd_rep%mat_zero_local(mtmp)
  IF(xmhd_use_schur)CALL ML_schur_V%current_level%mat_zero_local(mtmp_sv)
!------------------------------------------------------------------------------
! Quadrature Loop
!------------------------------------------------------------------------------
  IF(xmhd_hall.AND.xmhd_two_temp)mtmp(1,7)%m=>mtmp(1,te_ind)%m ! Point hall-term coupling to electrons
  DO m=1,quad%np
!------------------------------------------------------------------------------
! Get local reconstructed operators
!------------------------------------------------------------------------------
    if(curved.OR.m==1)then
      call mesh%jacobian(i,quad%pts(:,m),goptmp,vol)
      call oft_hcurl_get_cgops(goptmp,cgop)
    end if
    det=vol*quad%wts(m)
    !---Lagrange basis functions
    CALL oft_lag_eval_all(oft_lagrange,i,quad%pts(:,m),lag_rop)
    CALL oft_lag_geval_all(oft_lagrange,i,quad%pts(:,m),lag_gop,goptmp)
    lag_gopt=TRANSPOSE(lag_gop)
    CALL oft_h1_geval_all(oft_hgrad,i,quad%pts(:,m),hgrad_rop,goptmp)
    hgrad_ropt=TRANSPOSE(hgrad_rop)
    CALL oft_hcurl_eval_all(oft_hcurl,i,quad%pts(:,m),hcurl_rop,goptmp)
    hcurl_ropt=TRANSPOSE(hcurl_rop)
    CALL oft_hcurl_ceval_all(oft_hcurl,i,quad%pts(:,m),hcurl_cop,cgop)
    hcurl_copt=TRANSPOSE(hcurl_cop)
!------------------------------------------------------------------------------
! Reconstruct fields
!------------------------------------------------------------------------------
    call fullin%interp(i,quad%pts(:,m),goptmp,fulltmp)
    CALL xmhd_interp_unpack(fulltmp,u0)
    v0_mag = magnitude(u0%V)
    dvT = TRANSPOSE(u0%dV)
    divv = u0%dV(1,1) + u0%dV(2,2) + u0%dV(3,3)
    bmag = SQRT(SUM(u0%B**2)) + xmhd_B_eps
    bhat = u0%B/bmag
    !---Handle density and temperature floors
    IF(temp_floor>0.d0)u0%Ti=MAX(temp_floor,u0%Ti)
    IF(temp_floor>0.d0)u0%Te=MAX(temp_floor,u0%Te)
    IF(den_floor>0.d0)u0%N=MAX(den_floor,u0%N)
    !---Transport coefficients
    IF(ASSOCIATED(eta_loc))THEN
      eta_curr=MAX(DOT_PRODUCT(lag_rop,eta_loc(j_lag)),MAX(eta,1.d-12))
    ELSE
      eta_curr=eta*eta_reg(mesh%reg(i))
    END IF
    IF(eta_temp>0.d0)THEN
      IF(ASSOCIATED(res_profile))THEN
        eta_curr=eta*res_profile(u0%Te)
      ELSE
        eta_curr=eta*(eta_temp/u0%Te)**(3.d0/2.d0)
      END IF
    END IF
    pt=mesh%log2phys(i,quad%pts(:,m))
    IF(ASSOCIATED(res_shaping))eta_curr = eta_curr*res_shaping(pt)
    !---Viscous diffusion
    nu_tmp(1) = nu_par
    nu_tmp(2) = nu_visc
    IF(ASSOCIATED(visc_shaping))nu_tmp = nu_tmp*visc_shaping(pt)
    !---Density diffusion
    diff_tmp=d_dens
    IF(ASSOCIATED(diff_shaping))diff_tmp = diff_tmp*diff_shaping(pt)
    !---Thermal conduction
    IF(xmhd_brag)THEN
      IF(xmhd_two_temp)THEN
        chi_temp(1:2) = brag_ion_transport(u0%N,u0%Ti,mu_ion,bmag)/u0%N
        chi_temp(3:4) = brag_elec_transport(u0%N,u0%Te,bmag)/u0%N
        chi_temp(3) = kappa_par(2)*chi_temp(3)
        chi_temp(4) = MAX(chi_perp_e_min, kappa_perp(2)*chi_temp(4))
      ELSE
        chi_temp(1:2)=brag_comb_transport(u0%N,u0%Ti,mu_ion,bmag)/u0%N
      END IF
      chi_temp(1)=kappa_par(1)*chi_temp(1)
      chi_temp(2)=kappa_perp(1)*chi_temp(2)
    ELSE
      chi_temp(1)=kappa_par(1)*den_scale/u0%N
      chi_temp(2)=kappa_perp(1)*den_scale/u0%N
      chi_temp(3)=kappa_par(2)*den_scale/u0%N
      chi_temp(4)=kappa_perp(2)*den_scale/u0%N
    END IF
    IF(ASSOCIATED(cond_shaping))chi_temp = chi_temp*cond_shaping(pt)
    !------------------------------------------------------------------------------
    ! Handle solid region
    !------------------------------------------------------------------------------
    IF(reg_solid(mesh%reg(i)))THEN
      eta_curr=eta_reg(mesh%reg(i))
      IF(ASSOCIATED(res_shaping))eta_curr = eta_curr*res_shaping(pt)
      do jc=1,oft_hcurl%nce
        uvec = eta_curr*hcurl_cop(:,jc)*jac_dt*det
        !$omp simd
        do jr=1,oft_hcurl%nce
          mtmp(1,1)%m(jr,jc) = mtmp(1,1)%m(jr,jc) &
            + (hcurl_ropt(jr,1)*hcurl_rop(1,jc) &
            +  hcurl_ropt(jr,2)*hcurl_rop(2,jc) &
            +  hcurl_ropt(jr,3)*hcurl_rop(3,jc))*det &
            + DOT_PRODUCT(hcurl_copt(jr,:),uvec)
        end do
      end do
      do jc=1,oft_hgrad%nce
        uvec=hgrad_rop(:,jc)*det
        !$omp simd
        do jr=1,oft_hcurl%nce
          mtmp(1,2)%m(jr,jc) = mtmp(1,2)%m(jr,jc) &
            + DOT_PRODUCT(hcurl_ropt(jr,:),uvec)
        end do
      end do
      do jc=1,oft_hcurl%nce
        uvec=hcurl_rop(:,jc)*det
        !$omp simd
        do jr=1,oft_hgrad%nce
          mtmp(2,1)%m(jr,jc) = mtmp(2,1)%m(jr,jc) &
            + DOT_PRODUCT(hgrad_ropt(jr,:),uvec)
        end do
      end do
      do jc=1,oft_hgrad%nce
        uvec=hgrad_rop(:,jc)*det
        !$omp simd
        do jr=1,oft_hgrad%nce
          mtmp(2,2)%m(jr,jc) = mtmp(2,2)%m(jr,jc) &
            + DOT_PRODUCT(hgrad_ropt(jr,:),uvec)
        end do
      end do
      CYCLE
    END IF
!------------------------------------------------------------------------------
! Compute dB_c/dt matrix
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
! Compute dB_c/dt(B_c) matrix (1,1)
!------------------------------------------------------------------------------
    IF(xmhd_adv_b)THEN
      c1 = jac_dt*det
      c3 = eta_curr*c1
      lam_q = 0.d0
      IF(ASSOCIATED(lam_loc))lam_q = DOT_PRODUCT(lag_rop,lam_loc(j_lag))
      umat(:,1) = u0%V*c1
      IF(xmhd_hall)THEN
        c2 = c1/(mu0*u0%N*elec_charge)
        c3 = c3 + me_factor*elec_mass*det/(mu0*u0%N*elec_charge**2)
        umat(:,1) = umat(:,1) - u0%J*c2
      END IF
      do jc=1,oft_hcurl%nce
        uvec = c3*(hcurl_cop(:,jc) - lam_q*hcurl_rop(:,jc)) - cross_product(umat(:,1),hcurl_rop(:,jc))
        IF(xmhd_hall)uvec = uvec + cross_product(hcurl_cop(:,jc),u0%B)*c2
        !$omp simd
        do jr=1,oft_hcurl%nce
          mtmp(1,1)%m(jr,jc) = mtmp(1,1)%m(jr,jc) &
            + (hcurl_ropt(jr,1)*hcurl_rop(1,jc) &
            +  hcurl_ropt(jr,2)*hcurl_rop(2,jc) &
            +  hcurl_ropt(jr,3)*hcurl_rop(3,jc))*det &
            + DOT_PRODUCT(hcurl_copt(jr,:),uvec)
        end do
      end do
      !---Hyper resistivity
      IF(j2_ind>0)THEN
        c1 = -eta_hyper*jac_dt*det
        IF(.NOT.xmhd_diss_centered)c1 = 2.d0*c1
        do jc=1,oft_hcurl%nce
          uvec = hcurl_cop(:,jc)*c1
          !$omp simd
          do jr=1,oft_hcurl%nce
            mtmp(1,j2_ind)%m(jr,jc) = mtmp(1,j2_ind)%m(jr,jc) &
            + DOT_PRODUCT(hcurl_copt(jr,:),uvec)
          end do
          uvec = hcurl_cop(:,jc)*det
          !$omp simd
          do jr=1,oft_hcurl%nce
            mtmp(j2_ind,1)%m(jr,jc) = mtmp(j2_ind,1)%m(jr,jc) &
            + DOT_PRODUCT(hcurl_copt(jr,:),uvec)
          end do
          uvec = hcurl_rop(:,jc)*det
          !$omp simd
          do jr=1,oft_hcurl%nce
            mtmp(j2_ind,j2_ind)%m(jr,jc) = mtmp(j2_ind,j2_ind)%m(jr,jc) &
            + DOT_PRODUCT(hcurl_ropt(jr,:),uvec)
          end do
        end do
      END IF
!------------------------------------------------------------------------------
! Compute dB_c/dt(B_g) matrix (1,2)
!------------------------------------------------------------------------------
      do jc=1,oft_hgrad%nce
        uvec = -c3*lam_q*hgrad_rop(:,jc) - cross_product(umat(:,1),hgrad_rop(:,jc))
        !$omp simd
        do jr=1,oft_hcurl%nce
          mtmp(1,2)%m(jr,jc) = mtmp(1,2)%m(jr,jc) &
            + (hcurl_ropt(jr,1)*hgrad_rop(1,jc) &
            +  hcurl_ropt(jr,2)*hgrad_rop(2,jc) &
            +  hcurl_ropt(jr,3)*hgrad_rop(3,jc))*det &
            + DOT_PRODUCT(hcurl_copt(jr,:),uvec)
        end do
      end do
!------------------------------------------------------------------------------
! Compute dB_c/dt(V) matrix (1,3:5)
!------------------------------------------------------------------------------
      c1 = jac_dt*det
      do jc=1,oft_lagrange%nce
        uvec = u0%B*lag_rop(jc)*c1
        !$omp simd
        do jr=1,oft_hcurl%nce
          mtmp(1,3)%m(jr,jc) = mtmp(1,3)%m(jr,jc) &
            + (hcurl_copt(jr,2)*uvec(3) - hcurl_copt(jr,3)*uvec(2))
          mtmp(1,4)%m(jr,jc) = mtmp(1,4)%m(jr,jc) &
            + (hcurl_copt(jr,3)*uvec(1) - hcurl_copt(jr,1)*uvec(3))
          mtmp(1,5)%m(jr,jc) = mtmp(1,5)%m(jr,jc) &
            + (hcurl_copt(jr,1)*uvec(2) - hcurl_copt(jr,2)*uvec(1))
        end do
      end do
!------------------------------------------------------------------------------
! Compute dB_c/dt(n) matrix (1,6)
!------------------------------------------------------------------------------
      IF(xmhd_hall.AND.xmhd_adv_den)THEN
        c1 = -jac_dt*det/(mu0*elec_charge*u0%N*u0%N)
        c2 = -k_boltz*u0%Te*jac_dt*det/(elec_charge*u0%N)
        c3 = c2/u0%N
        IF(xmhd_linear)umat(:,1)=k_boltz*u0%dTe*jac_dt*det/(elec_charge*u0%N)
        do jc=1,oft_lagrange%nce
          uvec = (cross_product(u0%J,u0%B)*c1 + u0%dN*c3)*lag_rop(jc) + lag_gop(:,jc)*c2
          IF(xmhd_linear)uvec = uvec + umat(:,1)*lag_rop(jc)
          !$omp simd
          do jr=1,oft_hcurl%nce
            mtmp(1,6)%m(jr,jc) = mtmp(1,6)%m(jr,jc) &
              + DOT_PRODUCT(hcurl_copt(jr,:),uvec)
          end do
        end do
      END IF
!------------------------------------------------------------------------------
! Compute dB_c/dt(T) matrix (1,7) or dB_c/dt(Te) matrix (1,8)
! If 'xmhd_two_temp=True', mtmp(1,7)%m => mtmp(1,8)%m
!------------------------------------------------------------------------------
      IF(xmhd_hall.AND.xmhd_adv_temp)THEN
        c1 = k_boltz*jac_dt*det/(elec_charge*u0%N)
        IF(.NOT.xmhd_two_temp)c1=c1*te_factor
        umat(:,1)=-c1*u0%dN
        do jc=1,oft_lagrange%nce
          uvec = umat(:,1)*lag_rop(jc)
          !$omp simd
          do jr=1,oft_hcurl%nce
            mtmp(1,7)%m(jr,jc) = mtmp(1,7)%m(jr,jc) &
              + DOT_PRODUCT(hcurl_copt(jr,:),uvec)
          end do
        end do
      END IF
!------------------------------------------------------------------------------
! Compute dB_g/dt matrix
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
! Compute dB_g/dt(B_c) matrix (2,1)
!------------------------------------------------------------------------------
      do jc=1,oft_hcurl%nce
        uvec=hcurl_rop(:,jc)*det
        !$omp simd
        do jr=1,oft_hgrad%nce
          mtmp(2,1)%m(jr,jc) = mtmp(2,1)%m(jr,jc) &
            + DOT_PRODUCT(hgrad_ropt(jr,:),uvec)
        end do
      end do
!------------------------------------------------------------------------------
! Compute dB_g/dt(B_g) matrix (2,2)
!------------------------------------------------------------------------------
      do jc=1,oft_hgrad%nce
        uvec=hgrad_rop(:,jc)*det
        !$omp simd
        do jr=1,oft_hgrad%nce
          mtmp(2,2)%m(jr,jc) = mtmp(2,2)%m(jr,jc) &
            + DOT_PRODUCT(hgrad_ropt(jr,:),uvec)
        end do
      end do
    END IF ! Advance B test
!------------------------------------------------------------------------------
! Compute dV/dt matrix
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
! Compute dV/dt(B_c) matrix (3:5,1)
!------------------------------------------------------------------------------
    IF(xmhd_jcb)THEN
      c1 = -jac_dt*det/(u0%N*m_ion*mu0)
      do jc=1,oft_hcurl%nce
        uvec = (cross_product(u0%J,hcurl_rop(:,jc)) + cross_product(hcurl_cop(:,jc),u0%B))*c1
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(3,1)%m(jr,jc) = mtmp(3,1)%m(jr,jc) + lag_rop(jr)*uvec(1)
          mtmp(4,1)%m(jr,jc) = mtmp(4,1)%m(jr,jc) + lag_rop(jr)*uvec(2)
          mtmp(5,1)%m(jr,jc) = mtmp(5,1)%m(jr,jc) + lag_rop(jr)*uvec(3)
        end do
      end do
!------------------------------------------------------------------------------
! Compute dV/dt(B_g) matrix (3:5,2)
!------------------------------------------------------------------------------
      c1 = -jac_dt*det/(u0%N*m_ion*mu0)
      do jc=1,oft_hgrad%nce
        uvec = cross_product(u0%J,hgrad_rop(:,jc))*c1
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(3,2)%m(jr,jc) = mtmp(3,2)%m(jr,jc) + lag_rop(jr)*uvec(1)
          mtmp(4,2)%m(jr,jc) = mtmp(4,2)%m(jr,jc) + lag_rop(jr)*uvec(2)
          mtmp(5,2)%m(jr,jc) = mtmp(5,2)%m(jr,jc) + lag_rop(jr)*uvec(3)
        end do
      end do
    END IF
!------------------------------------------------------------------------------
! Compute dV/dt(V) matrix (3:5,3:5)
!------------------------------------------------------------------------------
    !---Upwinding setup
    c1 = 0.d0
    IF(xmhd_upwind.AND.xmhd_advec)c1 = jac_dt*det*xmhd_upwind_weight(v0_mag,he,nu_tmp(2)*den_scale/u0%N)
    c2 = den_scale*jac_dt*det/u0%N
    IF(.NOT.xmhd_diss_centered)THEN
      c1 = 2.d0*c1; c2 = 2.d0*c2
    END IF
    IF(xmhd_linear)c2 = jac_dt*det
    c3=2.d0/3.d0
    c4 = 0.5d0*nu_tmp(1)*c2
    c2 = nu_tmp(2)*c2
    !---Advection and mass
    do jc=1,oft_lagrange%nce
      IF(xmhd_pure_newton)THEN
        u = lag_rop(jc)*(xmhd_drag + xmhd_drag_stab)*jac_dt*det
      ELSE
        u = lag_rop(jc)*(det + (xmhd_drag + xmhd_drag_stab)*jac_dt*det)
      END IF
      IF(xmhd_advec)THEN
        u = u + DOT_PRODUCT(u0%V,lag_gop(:,jc))*jac_dt*det
        umat = dvT*lag_rop(jc)*jac_dt*det
      ELSE
        umat = 0.d0
      END IF
      umat(1,1) = umat(1,1) + u
      umat(2,2) = umat(2,2) + u
      umat(3,3) = umat(3,3) + u
      IF(xmhd_upwind.AND.xmhd_advec)THEN
        uvec = u0%V*(DOT_PRODUCT(u0%V,lag_gop(:,jc)))*c1
      ELSE
        uvec=0.d0
      END IF
      !$omp simd private(u)
      do jr=1,oft_lagrange%nce
        u = DOT_PRODUCT(lag_gopt(jr,:),uvec)
        !---Vx submatrix (1,1:3)
        mtmp(3,3)%m(jr,jc) = mtmp(3,3)%m(jr,jc) + lag_rop(jr)*umat(1,1) + u
        mtmp(3,4)%m(jr,jc) = mtmp(3,4)%m(jr,jc) + lag_rop(jr)*umat(1,2)
        mtmp(3,5)%m(jr,jc) = mtmp(3,5)%m(jr,jc) + lag_rop(jr)*umat(1,3)
        !---Vy submatrix (2,1:3)
        mtmp(4,3)%m(jr,jc) = mtmp(4,3)%m(jr,jc) + lag_rop(jr)*umat(2,1)
        mtmp(4,4)%m(jr,jc) = mtmp(4,4)%m(jr,jc) + lag_rop(jr)*umat(2,2) + u
        mtmp(4,5)%m(jr,jc) = mtmp(4,5)%m(jr,jc) + lag_rop(jr)*umat(2,3)
        !---Vz submatrix (3,1:3)
        mtmp(5,3)%m(jr,jc) = mtmp(5,3)%m(jr,jc) + lag_rop(jr)*umat(3,1)
        mtmp(5,4)%m(jr,jc) = mtmp(5,4)%m(jr,jc) + lag_rop(jr)*umat(3,2)
        mtmp(5,5)%m(jr,jc) = mtmp(5,5)%m(jr,jc) + lag_rop(jr)*umat(3,3) + u
      end do
      !---Viscous term
      SELECT CASE(visc_itype)
        CASE(1) ! Kinematic viscosity
          DO vj=1,3
            DO vi=1,3
              !$omp simd
              DO jr=1,oft_lagrange%nce
                mtmp(2+vj,2+vj)%m(jr,jc) = mtmp(2+vj,2+vj)%m(jr,jc) &
                  + (c2 + xmhd_nu_stab*jac_dt*det)*lag_gopt(jr,vi)*lag_gop(vi,jc)
              END DO
            END DO
          END DO
        CASE(2) ! Isotropic viscosity
          DO vj=1,3
            DO vi=1,3
              !$omp simd
              DO jr=1,oft_lagrange%nce
                mtmp(2+vj,2+vj)%m(jr,jc) = mtmp(2+vj,2+vj)%m(jr,jc) &
                  + c2*lag_gopt(jr,vi)*lag_gop(vi,jc)
                mtmp(2+vj,2+vi)%m(jr,jc) = mtmp(2+vj,2+vi)%m(jr,jc) &
                  +  c2*lag_gopt(jr,vi)*lag_gop(vj,jc)
              END DO
            END DO
            !$omp simd
            DO jr=1,oft_lagrange%nce
              mtmp(2+vj,3)%m(jr,jc) = mtmp(2+vj,3)%m(jr,jc) &
                - 2.d0*c2*lag_gopt(jr,vj)*lag_gop(1,jc)/3.d0
              mtmp(2+vj,4)%m(jr,jc) = mtmp(2+vj,4)%m(jr,jc) &
                - 2.d0*c2*lag_gopt(jr,vj)*lag_gop(2,jc)/3.d0
              mtmp(2+vj,5)%m(jr,jc) = mtmp(2+vj,5)%m(jr,jc) &
                - 2.d0*c2*lag_gopt(jr,vj)*lag_gop(3,jc)/3.d0
            END DO
          END DO
      END SELECT
      !---
      IF(nu_tmp(1)>0.d0)THEN
        !--- 2 b (b . grad(psi)) - 2/3 grad(psi)
        uvec = 2.d0*bhat*DOT_PRODUCT(bhat,lag_gop(:,jc)) - 2.d0*lag_gop(:,jc)/3.d0
        DO vj=1,3
          DO jr=1,oft_lagrange%nce
            !--- 3 b_j (b . grad(phi)) - d_j phi
            u = c4*(3.d0*bhat(vj)*DOT_PRODUCT(bhat,lag_gopt(jr,:)) - lag_gopt(jr,vj))
            DO vm=1,3
              mtmp(2+vj,2+vm)%m(jr,jc) = mtmp(2+vj,2+vm)%m(jr,jc) + u*uvec(vm)
            END DO
          END DO
        END DO
      END IF
      !---
      IF(nu_gyro>0.d0)THEN
        c_gyro=nu_gyro*u0%Ti*jac_dt*det/(4.d0*bmag)
        IF(.NOT.xmhd_diss_centered)c_gyro = 2.d0*c_gyro
        DO vj=1,3
          DO vm=1,3
            IF(vj==vm)THEN
              krok_delta=1.d0
            ELSE
              krok_delta=0.d0
            END IF
            c_gyro=ABS(c_gyro)
            DO vlc=1,6
              vi=lev_cevita(1,vlc)
              vk=lev_cevita(2,vlc)
              vl=lev_cevita(3,vlc)
              DO jr=1,oft_lagrange%nce
                mtmp(2+vj,2+vm)%m(jr,jc) = mtmp(2+vj,2+vm)%m(jr,jc) &
                      - c_gyro*lag_gopt(jr,vi)*bhat(vk)*(krok_delta + 3.d0*bhat(vm)*bhat(vj))*lag_gop(vl,jc)
                mtmp(2+vj,2+vl)%m(jr,jc) = mtmp(2+vj,2+vl)%m(jr,jc) &
                      - c_gyro*lag_gopt(jr,vi)*bhat(vk)*(krok_delta + 3.d0*bhat(vm)*bhat(vj))*lag_gop(vm,jc)
                IF(vl==vm)THEN
                  mtmp(2+vj,3)%m(jr,jc) = mtmp(2+vj,3)%m(jr,jc) &
                    + 2.d0*c_gyro*lag_gopt(jr,vi)*bhat(vk)*(krok_delta + 3.d0*bhat(vm)*bhat(vj))*lag_gop(1,jc)/3.d0
                  mtmp(2+vj,4)%m(jr,jc) = mtmp(2+vj,4)%m(jr,jc) &
                    + 2.d0*c_gyro*lag_gopt(jr,vi)*bhat(vk)*(krok_delta + 3.d0*bhat(vm)*bhat(vj))*lag_gop(2,jc)/3.d0
                  mtmp(2+vj,5)%m(jr,jc) = mtmp(2+vj,5)%m(jr,jc) &
                    + 2.d0*c_gyro*lag_gopt(jr,vi)*bhat(vk)*(krok_delta + 3.d0*bhat(vm)*bhat(vj))*lag_gop(3,jc)/3.d0
                END IF
              END DO
              c_gyro=-c_gyro
            END DO
          END DO
        END DO
        !
        DO vi=1,3
          DO vk=1,3
            IF(vi==vk)THEN
              krok_delta=1.d0
            ELSE
              krok_delta=0.d0
            END IF
            c_gyro=ABS(c_gyro)
            DO vlc=1,6
              vj=lev_cevita(1,vlc)
              vl=lev_cevita(2,vlc)
              vm=lev_cevita(3,vlc)
              DO jr=1,oft_lagrange%nce
                mtmp(2+vj,2+vl)%m(jr,jc) = mtmp(2+vj,2+vl)%m(jr,jc) &
                      + c_gyro*lag_gopt(jr,vi)*bhat(vm)*(krok_delta + 3.d0*bhat(vi)*bhat(vk))*lag_gop(vk,jc)
                mtmp(2+vj,2+vk)%m(jr,jc) = mtmp(2+vj,2+vk)%m(jr,jc) &
                      + c_gyro*lag_gopt(jr,vi)*bhat(vm)*(krok_delta + 3.d0*bhat(vi)*bhat(vk))*lag_gop(vl,jc)
                IF(vl==vk)THEN
                  mtmp(2+vj,3)%m(jr,jc) = mtmp(2+vj,3)%m(jr,jc) &
                    - 2.d0*c_gyro*lag_gopt(jr,vi)*bhat(vm)*(krok_delta + 3.d0*bhat(vi)*bhat(vk))*lag_gop(1,jc)/3.d0
                  mtmp(2+vj,4)%m(jr,jc) = mtmp(2+vj,4)%m(jr,jc) &
                    - 2.d0*c_gyro*lag_gopt(jr,vi)*bhat(vm)*(krok_delta + 3.d0*bhat(vi)*bhat(vk))*lag_gop(2,jc)/3.d0
                  mtmp(2+vj,5)%m(jr,jc) = mtmp(2+vj,5)%m(jr,jc) &
                    - 2.d0*c_gyro*lag_gopt(jr,vi)*bhat(vm)*(krok_delta + 3.d0*bhat(vi)*bhat(vk))*lag_gop(3,jc)/3.d0
                END IF
              END DO
              c_gyro=-c_gyro
            END DO
          END DO
        END DO
      END IF
    end do
!------------------------------------------------------------------------------
! Compute dV/dt(n) matrix (3:5,6)
!------------------------------------------------------------------------------
    IF(xmhd_adv_den)THEN
      c1 = jac_dt*det/(u0%N*u0%N*m_ion*mu0)
      c3 = (u0%Ti+u0%Te)*k_boltz*jac_dt*det/(u0%N*m_ion)
      c2 = c3/u0%N
      IF(xmhd_linear)THEN
        c1 = 0.d0
        c2 = k_boltz*jac_dt*det/(u0%N*m_ion)
      END IF
      do jc=1,oft_lagrange%nce
        uvec = -lag_rop(jc)*u0%dN*c2 + lag_gop(:,jc)*c3
        IF(xmhd_linear)uvec = lag_rop(jc)*(u0%dTi+u0%dTe)*c2 + lag_gop(:,jc)*c3
        IF(xmhd_jcb)uvec = uvec + cross_product(u0%J,u0%B)*lag_rop(jc)*c1
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(3,6)%m(jr,jc) = mtmp(3,6)%m(jr,jc) + lag_rop(jr)*uvec(1)
          mtmp(4,6)%m(jr,jc) = mtmp(4,6)%m(jr,jc) + lag_rop(jr)*uvec(2)
          mtmp(5,6)%m(jr,jc) = mtmp(5,6)%m(jr,jc) + lag_rop(jr)*uvec(3)
        end do
      end do
    END IF
!------------------------------------------------------------------------------
! Compute dV/dt(T) matrix (3:5,7) and dV/dt(Te) matrix (3:5,8)
!------------------------------------------------------------------------------
    IF(xmhd_adv_temp)THEN
      c2 = k_boltz*jac_dt*det/(m_ion)
      IF(.NOT.xmhd_two_temp)c2=c2*(1.d0+te_factor)
      c1 = c2/u0%N
      do jc=1,oft_lagrange%nce
        uvec = lag_rop(jc)*u0%dN*c1 + lag_gop(:,jc)*c2
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(3,7)%m(jr,jc) = mtmp(3,7)%m(jr,jc) + lag_rop(jr)*uvec(1)
          mtmp(4,7)%m(jr,jc) = mtmp(4,7)%m(jr,jc) + lag_rop(jr)*uvec(2)
          mtmp(5,7)%m(jr,jc) = mtmp(5,7)%m(jr,jc) + lag_rop(jr)*uvec(3)
        end do
      end do
      IF(xmhd_two_temp)THEN
        do jc=1,oft_lagrange%nce
          uvec = lag_rop(jc)*u0%dN*c1 + lag_gop(:,jc)*c2
          !$omp simd
          do jr=1,oft_lagrange%nce
            mtmp(3,te_ind)%m(jr,jc) = mtmp(3,te_ind)%m(jr,jc) + lag_rop(jr)*uvec(1)
            mtmp(4,te_ind)%m(jr,jc) = mtmp(4,te_ind)%m(jr,jc) + lag_rop(jr)*uvec(2)
            mtmp(5,te_ind)%m(jr,jc) = mtmp(5,te_ind)%m(jr,jc) + lag_rop(jr)*uvec(3)
          end do
        end do
      END IF
    END IF
!------------------------------------------------------------------------------
! Compute dn/dt matrix
!------------------------------------------------------------------------------
    IF(xmhd_adv_den)THEN
      c2 = jac_dt*det
      c1 = c2
      !---Upwinding setup
      IF(xmhd_upwind)c3 = jac_dt*det*xmhd_upwind_weight(v0_mag,he,diff_tmp)
!------------------------------------------------------------------------------
! Compute dn/dt(V) matrix (6,3:5)
!------------------------------------------------------------------------------
      do jc=1,oft_lagrange%nce
        uvec = u0%dN*lag_rop(jc)*c1 + u0%N*lag_gop(:,jc)*c1
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(6,3)%m(jr,jc) = mtmp(6,3)%m(jr,jc) + lag_rop(jr)*uvec(1)
          mtmp(6,4)%m(jr,jc) = mtmp(6,4)%m(jr,jc) + lag_rop(jr)*uvec(2)
          mtmp(6,5)%m(jr,jc) = mtmp(6,5)%m(jr,jc) + lag_rop(jr)*uvec(3)
        end do
      end do
!------------------------------------------------------------------------------
! Compute dn/dt(n) matrix (6,6)
!------------------------------------------------------------------------------
      do jc=1,oft_lagrange%nce
        u = DOT_PRODUCT(u0%V,lag_gop(:,jc))*c2 + divv*lag_rop(jc)*c2 + lag_rop(jc)*det
        uvec = diff_tmp*c2*lag_gop(:,jc)
        IF(xmhd_upwind)uvec = uvec + u0%V*(DOT_PRODUCT(u0%V,lag_gop(:,jc)))*c3
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(6,6)%m(jr,jc) = mtmp(6,6)%m(jr,jc) + lag_rop(jr)*u &
            + DOT_PRODUCT(lag_gopt(jr,:),uvec)
        end do
      end do
      !---Hyper diffusivity
      IF(n2_ind>0)THEN
        c1 = -d2_dens*jac_dt*det
        IF(.NOT.xmhd_diss_centered)c1 = 2.d0*c1
        do jc=1,oft_lagrange%nce
          uvec = lag_gop(:,jc)*c1
          !$omp simd
          do jr=1,oft_lagrange%nce
            mtmp(6,n2_ind)%m(jr,jc) = mtmp(6,n2_ind)%m(jr,jc) &
              + DOT_PRODUCT(lag_gopt(jr,:),uvec)
          end do
          uvec = lag_gop(:,jc)*det
          !$omp simd
          do jr=1,oft_lagrange%nce
            mtmp(n2_ind,6)%m(jr,jc) = mtmp(n2_ind,6)%m(jr,jc) &
              + DOT_PRODUCT(lag_gopt(jr,:),uvec)
          end do
          u = lag_rop(jc)*det
          !$omp simd
          do jr=1,oft_lagrange%nce
            mtmp(n2_ind,n2_ind)%m(jr,jc) = mtmp(n2_ind,n2_ind)%m(jr,jc) &
              + lag_rop(jr)*u
          end do
        end do
      END IF
    END IF
!------------------------------------------------------------------------------
! Compute dT/dt matrix
!------------------------------------------------------------------------------
    IF(xmhd_adv_temp)THEN
!------------------------------------------------------------------------------
! Compute dT/dt(B_c) matrix (7,1)
!------------------------------------------------------------------------------
      IF(xmhd_ohmic.AND.xmhd_adv_b.AND.(.NOT.xmhd_two_temp))THEN
        c1 = eta_curr*tgam_fac*jac_dt*det*2.d0/((1.d0+te_factor)*mu0*u0%N*k_boltz)
        do jc=1,oft_hcurl%nce
          u = -DOT_PRODUCT(u0%J,hcurl_cop(:,jc))*c1
          !$omp simd
          do jr=1,oft_lagrange%nce
            mtmp(7,1)%m(jr,jc) = mtmp(7,1)%m(jr,jc) + lag_rop(jr)*u
          end do
        end do
      END IF
!------------------------------------------------------------------------------
! Compute dT/dt(V) matrix (7,3:5)
!------------------------------------------------------------------------------
      c3 = jac_dt*det ! advection
      c1 = u0%Ti*tgam_fac*c3 ! compression
      c2 = m_ion*tgam_fac*den_scale*c3/(k_boltz*u0%N)
      !---Viscous term
      IF(xmhd_visc_heat)THEN
        IF(.NOT.xmhd_two_temp)c2 = c2/(1.d0+te_factor)
        SELECT CASE(visc_itype)
          CASE(1)
            umat = -c2*nu_tmp(2)*u0%dV
          CASE(2)
            !--- Nabla(V) + (Nabla(V))^T
            umat = -c2*nu_tmp(2)*(u0%dV+dvT)
            !--- (- 2/3 I Div(V))
            umat(1,1) = umat(1,1) + c2*nu_tmp(2)*2.d0*divv/3.d0
            umat(2,2) = umat(2,2) + c2*nu_tmp(2)*2.d0*divv/3.d0
            umat(3,3) = umat(3,3) + c2*nu_tmp(2)*2.d0*divv/3.d0
        END SELECT
        IF(nu_tmp(1)>0.d0)THEN
          !--- W = Nabla(V) + (Nabla(V))^T - 2/3 I Div(V)
          ten1 = u0%dV+dvT
          ten1(1,1) = ten1(1,1) - 2.d0*divv/3.d0
          ten1(2,2) = ten1(2,2) - 2.d0*divv/3.d0
          ten1(3,3) = ten1(3,3) - 2.d0*divv/3.d0
          !--- b W b
          u = DOT_PRODUCT(bhat,MATMUL(ten1,bhat))
          !--- (b W b)(3*bb - I)/2
          do j=1,3
            ten1(:,j) = 3.d0*bhat(j)*bhat
            ten1(j,j) = ten1(j,j) - 1.d0
          end do
          umat = umat - 0.5d0*c2*nu_tmp(1)*u*ten1
        END IF
        !--- Gyroviscosity does no work (Pi_gv:Nabla(V) = 0), so it has no heating term
      ELSE
        umat=0.d0
      END IF
      do jc=1,oft_lagrange%nce
        uvec = lag_gop(:,jc)*c1 + u0%dTi*lag_rop(jc)*c3
        uvec = uvec + MATMUL(lag_gop(:,jc),umat)
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(7,3)%m(jr,jc) = mtmp(7,3)%m(jr,jc) + lag_rop(jr)*uvec(1)
          mtmp(7,4)%m(jr,jc) = mtmp(7,4)%m(jr,jc) + lag_rop(jr)*uvec(2)
          mtmp(7,5)%m(jr,jc) = mtmp(7,5)%m(jr,jc) + lag_rop(jr)*uvec(3)
        end do
      end do
!------------------------------------------------------------------------------
! Compute dT/dt(n) matrix (7,6)
!------------------------------------------------------------------------------
      IF(xmhd_ohmic.AND.xmhd_adv_den.AND.(.NOT.xmhd_two_temp))THEN
        c1 = eta_curr*tgam_fac*DOT_PRODUCT(u0%J,u0%J)*jac_dt*det/ &
          ((1.d0+te_factor)*mu0*u0%N*u0%N*k_boltz)
        do jc=1,oft_lagrange%nce
          u = lag_rop(jc)*c1
          !$omp simd
          do jr=1,oft_lagrange%nce
            mtmp(7,6)%m(jr,jc) = mtmp(7,6)%m(jr,jc) + lag_rop(jr)*u
          end do
        end do
      END IF
!------------------------------------------------------------------------------
! Compute dT/dt(T) matrix (7,7)
!------------------------------------------------------------------------------
      !---Upwinding setup
      IF(xmhd_upwind)c1 = jac_dt*det*xmhd_upwind_weight(v0_mag,he,chi_temp(2)*tgam_fac)
      c2 = divv*tgam_fac ! compression
      IF(xmhd_therm_equil)c2 = c2 + 1.d0/elec_ion_therm_rate(u0%Te,u0%N,mu_ion)
      c3 = tgam_fac*jac_dt*det
      IF(.NOT.xmhd_diss_centered)THEN
        c1 = 2.d0*c1; c3 = 2.d0*c3
      END IF
      do jc=1,oft_lagrange%nce
        u = (lag_rop(jc)*c2 + DOT_PRODUCT(u0%V,lag_gop(:,jc)))*jac_dt*det
        u = u + lag_rop(jc)*det
        !---Thermal conduction
        uvec = ((chi_temp(1)-chi_temp(2))*DOT_PRODUCT(lag_gop(:,jc),bhat)*bhat &
          + chi_temp(2)*lag_gop(:,jc))*c3
        u = u - ((chi_temp(1)-chi_temp(2))*DOT_PRODUCT(u0%dN,bhat)*DOT_PRODUCT(bhat,lag_gop(:,jc)) &
          + chi_temp(2)*DOT_PRODUCT(u0%dN,lag_gop(:,jc)))*c3/u0%N
        !---Upwinding
        IF(xmhd_upwind)uvec = uvec + u0%V*(DOT_PRODUCT(u0%V,lag_gop(:,jc)))*c1
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(7,7)%m(jr,jc) = mtmp(7,7)%m(jr,jc) + lag_rop(jr)*u &
            + DOT_PRODUCT(lag_gopt(jr,:),uvec)
        end do
      end do
!------------------------------------------------------------------------------
! Compute dTe/dt(B_c) matrix (8,1)
!------------------------------------------------------------------------------
    IF(xmhd_two_temp)THEN
      IF(xmhd_adv_b)THEN
        c1 = 0.d0
        IF(xmhd_ohmic)c1 = -2.d0*eta_curr*tgam_fac*jac_dt*det/(mu0*u0%N*k_boltz)
        c2 = -jac_dt*det/(u0%N*elec_charge*mu0) ! advection
        do jc=1,oft_hcurl%nce
          u = DOT_PRODUCT(u0%J*c1 + u0%dTe*c2,hcurl_cop(:,jc))
          !$omp simd
          do jr=1,oft_lagrange%nce
            mtmp(te_ind,1)%m(jr,jc) = mtmp(te_ind,1)%m(jr,jc) + lag_rop(jr)*u
          end do
        end do
      END IF
!------------------------------------------------------------------------------
! Compute dTe/dt(V) matrix (8,3:5)
!------------------------------------------------------------------------------
      c1 = jac_dt*det ! advection
      c2 = u0%Te*tgam_fac*c1 ! compression
      do jc=1,oft_lagrange%nce
        uvec = lag_gop(:,jc)*c2 + u0%dTe*lag_rop(jc)*c1
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(te_ind,3)%m(jr,jc) = mtmp(te_ind,3)%m(jr,jc) + lag_rop(jr)*uvec(1)
          mtmp(te_ind,4)%m(jr,jc) = mtmp(te_ind,4)%m(jr,jc) + lag_rop(jr)*uvec(2)
          mtmp(te_ind,5)%m(jr,jc) = mtmp(te_ind,5)%m(jr,jc) + lag_rop(jr)*uvec(3)
        end do
      end do
!------------------------------------------------------------------------------
! Compute dTe/dt(n) matrix (8,6)
!------------------------------------------------------------------------------
      IF(xmhd_adv_den)THEN
        c1 = 0.d0
        IF(xmhd_ohmic)c1 = eta_curr*tgam_fac*DOT_PRODUCT(u0%J,u0%J)/(mu0*u0%N*u0%N*k_boltz)
        c1 = c1 + DOT_PRODUCT(u0%J,u0%dTe)/(mu0*u0%N*u0%N*elec_charge) ! advection
        c1 = c1*jac_dt*det
        do jc=1,oft_lagrange%nce
          u = lag_rop(jc)*c1
          !$omp simd
          do jr=1,oft_lagrange%nce
            mtmp(te_ind,6)%m(jr,jc) = mtmp(te_ind,6)%m(jr,jc) + lag_rop(jr)*u
          end do
        end do
      END IF
!------------------------------------------------------------------------------
! Compute dT/dt(Te) matrix (7,8) and dTe/dt(T) matrix (8,7)
!------------------------------------------------------------------------------
      IF(xmhd_therm_equil)THEN
        c1 = (1.d0 - 3.d0*u0%Ti/u0%Te)*jac_dt*det/(2.d0*elec_ion_therm_rate(u0%Te,u0%N,mu_ion))
        c2 = -jac_dt*det/elec_ion_therm_rate(u0%Te,u0%N,mu_ion)
        do jc=1,oft_lagrange%nce
          !$omp simd
          do jr=1,oft_lagrange%nce
            mtmp(7,te_ind)%m(jr,jc) = mtmp(7,te_ind)%m(jr,jc) + lag_rop(jr)*lag_rop(jc)*c1
            mtmp(te_ind,7)%m(jr,jc) = mtmp(te_ind,7)%m(jr,jc) + lag_rop(jr)*lag_rop(jc)*c2
          end do
        end do
      END IF
!------------------------------------------------------------------------------
! Compute dTe/dt(Te) matrix (8,8)
!------------------------------------------------------------------------------
      umat(:,1) = u0%V-u0%J/(mu0*u0%N*elec_charge) ! advection
      !---Upwinding setup
      IF(xmhd_upwind)THEN
        v0_mag = magnitude(umat(:,1))
        c1 = jac_dt*det*xmhd_upwind_weight(v0_mag,he,chi_temp(4)*tgam_fac)
      END IF
      c2 = divv*tgam_fac ! compression
      IF(xmhd_therm_equil)c2 = c2 - (1.d0 - 3.d0*u0%Ti/u0%Te)/(2.d0*elec_ion_therm_rate(u0%Te,u0%N,mu_ion))
      c3 = tgam_fac*jac_dt*det
      IF(.NOT.xmhd_diss_centered)THEN
        c1 = 2.d0*c1; c3 = 2.d0*c3
      END IF
      do jc=1,oft_lagrange%nce
        u = (lag_rop(jc)*c2 + DOT_PRODUCT(umat(:,1),lag_gop(:,jc)))*jac_dt*det
        u = u + lag_rop(jc)*det
        !---Thermal conduction
        uvec = ((chi_temp(3)-chi_temp(4))*DOT_PRODUCT(lag_gop(:,jc),bhat)*bhat &
          + chi_temp(4)*lag_gop(:,jc))*c3
        u = u - ((chi_temp(3)-chi_temp(4))*DOT_PRODUCT(u0%dN,bhat)*DOT_PRODUCT(bhat,lag_gop(:,jc)) &
          + chi_temp(4)*DOT_PRODUCT(u0%dN,lag_gop(:,jc)))*c3/u0%N
        !---Upwinding
        IF(xmhd_upwind)uvec = uvec + umat(:,1)*(DOT_PRODUCT(umat(:,1),lag_gop(:,jc)))*c1
        !$omp simd
        do jr=1,oft_lagrange%nce
          mtmp(te_ind,te_ind)%m(jr,jc) = mtmp(te_ind,te_ind)%m(jr,jc) + lag_rop(jr)*u &
            + DOT_PRODUCT(lag_gopt(jr,:),uvec)
        end do
      end do
    END IF
    END IF
    !------------------------------------------------------------------------------
    ! Compute parabolized velocity operator for semi-implicit increment and/or block-Schur S_V
    !------------------------------------------------------------------------------
    IF(build_si.AND.(.NOT.reg_solid(mesh%reg(i))))THEN
      IF(si_ref)THEN
        CALL refin%interp(i,quad%pts(:,m),goptmp,fulltmp_ref)
        CALL xmhd_interp_unpack(fulltmp_ref,uref)
        IF(den_floor>0.d0)uref%N=MAX(den_floor,uref%N)
        IF(temp_floor>0.d0)THEN
          uref%Ti=MAX(temp_floor,uref%Ti)
          uref%Te=MAX(temp_floor,uref%Te)
        END IF
      ELSE
        uref = u0
      END IF
      si_loc = xmhd_si
      IF(xmhd_si_sol_scale.AND.ASSOCIATED(eta_loc))si_loc = xmhd_si * MIN(1.0_r8, eta / MAX(eta_curr, 1.0d-12))
      CALL xmhd_si_coeffs(uref%N,uref%Ti,uref%Te,uref%dN,uref%dTi,uref%dTe,xmhd_jcb,xmhd_adv_b, &
        xmhd_adv_den,xmhd_adv_temp,m_ion,temp_gamma,k_boltz,jac_dt,det, &
        si_loc,xmhd_si_sound,si_ca,si_cs,si_gp0,si_dp0)
      IF(si_ca>0.d0)THEN
        DO vj=1,3
          dB0_si(:,vj)=MATMUL(lag_gop,bref_lag_ptr(j_lag,vj))
        END DO
      ELSE
        dB0_si=0.d0
      END IF
      CALL xmhd_si_local(oft_lagrange%nce,lag_rop,lag_gop,lag_gopt, &
        uref%B,dB0_si,uref%J,si_ca,si_cs,si_gp0,si_dp0,xmhd_si_full,mtmp,row_offset=2,col_offset=2)
    END IF
    IF(xmhd_use_schur.AND.(.NOT.reg_solid(mesh%reg(i))))THEN
      CALL xmhd_si_coeffs(u0%N,u0%Ti,u0%Te,u0%dN,u0%dTi,u0%dTe,xmhd_jcb,xmhd_adv_b, &
        xmhd_adv_den,xmhd_adv_temp,m_ion,temp_gamma,k_boltz,jac_dt,det, &
        xmhd_schur_sv_scale,xmhd_schur_sv_scale,c_sv,c_cs,gp0_sv,dp0_sv)
      IF(c_sv>0.d0)THEN
        IF(xmhd_sv_tau_r>0.d0)THEN
          c_sv=c_sv/(1.d0+jac_dt/xmhd_sv_tau_r)
        ELSE IF(xmhd_sv_tau_r<0.d0)THEN
          c_sv=c_sv*xmhd_sv_res_atten(eta_curr,jac_dt,goptmp,mesh%cell_np)
        END IF
        DO vj=1,3
          dB0_sv(:,vj)=MATMUL(lag_gop,b0_lag_ptr(j_lag,vj))
        END DO
      ELSE
        dB0_sv=0.d0
      END IF
      CALL xmhd_si_local(oft_lagrange%nce,lag_rop,lag_gop,lag_gopt, &
        u0%B,dB0_sv,u0%J,c_sv,c_cs,gp0_sv,dp0_sv,xmhd_sv_full,mtmp_sv)
    END IF
!------------------------------------------------------------------------------
! End quadrature loop
!------------------------------------------------------------------------------
  end do
  IF(xmhd_hall.AND.xmhd_two_temp)NULLIFY(mtmp(1,7)%m) ! Remove Hall-term alias before scaling and BCs
  IF(v_sub_active.AND.(.NOT.reg_solid(mesh%reg(i))))CALL xmhd_v_subgrid_jac(i,jac_dt,mtmp(3:5,3:5))
  !------------------------------------------------------------------------------
  ! Apply row/column scaling for scaled fields (V, n, T, N2, J2)
  !------------------------------------------------------------------------------
  DO m=1,xmhd_rep%nfields
    IF(ASSOCIATED(mtmp(3,m)%m).AND.(m/=3))mtmp(3,m)%m = mtmp(3,m)%m/vel_scale
    IF(ASSOCIATED(mtmp(m,3)%m).AND.(m/=3))mtmp(m,3)%m = mtmp(m,3)%m*vel_scale
    IF(ASSOCIATED(mtmp(4,m)%m).AND.(m/=4))mtmp(4,m)%m = mtmp(4,m)%m/vel_scale
    IF(ASSOCIATED(mtmp(m,4)%m).AND.(m/=4))mtmp(m,4)%m = mtmp(m,4)%m*vel_scale
    IF(ASSOCIATED(mtmp(5,m)%m).AND.(m/=5))mtmp(5,m)%m = mtmp(5,m)%m/vel_scale
    IF(ASSOCIATED(mtmp(m,5)%m).AND.(m/=5))mtmp(m,5)%m = mtmp(m,5)%m*vel_scale
    IF(ASSOCIATED(mtmp(6,m)%m).AND.(m/=6))mtmp(6,m)%m = mtmp(6,m)%m/den_scale
    IF(ASSOCIATED(mtmp(m,6)%m).AND.(m/=6))mtmp(m,6)%m = mtmp(m,6)%m*den_scale
    IF(ASSOCIATED(mtmp(7,m)%m).AND.(m/=7))mtmp(7,m)%m = mtmp(7,m)%m/temp_scale
    IF(ASSOCIATED(mtmp(m,7)%m).AND.(m/=7))mtmp(m,7)%m = mtmp(m,7)%m*temp_scale
    IF((te_ind>0).AND.(m/=te_ind))THEN
      IF(ASSOCIATED(mtmp(te_ind,m)%m))mtmp(te_ind,m)%m = mtmp(te_ind,m)%m/temp_scale
      IF(ASSOCIATED(mtmp(m,te_ind)%m))mtmp(m,te_ind)%m = mtmp(m,te_ind)%m*temp_scale
    END IF
    IF((n2_ind>0).AND.(m/=n2_ind))THEN
      IF(ASSOCIATED(mtmp(n2_ind,m)%m))mtmp(n2_ind,m)%m = mtmp(n2_ind,m)%m/n2_scale
      IF(ASSOCIATED(mtmp(m,n2_ind)%m))mtmp(m,n2_ind)%m = mtmp(m,n2_ind)%m*n2_scale
    END IF
    IF((j2_ind>0).AND.(m/=j2_ind))THEN
      IF(ASSOCIATED(mtmp(j2_ind,m)%m))mtmp(j2_ind,m)%m = mtmp(j2_ind,m)%m/j2_scale
      IF(ASSOCIATED(mtmp(m,j2_ind)%m))mtmp(m,j2_ind)%m = mtmp(m,j2_ind)%m*j2_scale
    END IF
  END DO
  !------------------------------------------------------------------------------
  ! Apply BCs to local matrices
  !------------------------------------------------------------------------------
  CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%b1_bc(j_hcurl),1)
  CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%b2_bc(j_hgrad),2)
  CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%n_bc(j_lag),6)
  CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%t_bc(j_lag),7)
  IF(xmhd_two_temp)CALL xmhd_rep%mat_zero_local_rows(mtmp,oft_xmhd_ops%t_bc(j_lag),te_ind)
  !---Combine J_VV into parabolized S_V before velocity BCs
  IF(xmhd_use_schur.AND.(.NOT.reg_solid(mesh%reg(i))))THEN
    DO vj=1,3
      DO vi=1,3
        mtmp_sv(vi,vj)%m = mtmp_sv(vi,vj)%m + mtmp(2+vi,2+vj)%m
      END DO
    END DO
  END IF
  !---Velocity BC
  CALL lag_vbc_local(oft_lagrange,j_lag,oft_xmhd_ops%v_bc_type,mtmp,row_offset=2)
  IF(xmhd_use_schur.AND.(.NOT.reg_solid(mesh%reg(i))))THEN
    CALL lag_vbc_local(oft_lagrange,j_lag,oft_xmhd_ops%v_bc_type,mtmp_sv)
  END IF
  CALL xmhd_rep%mat_zero_local_rows(mtmp,(oft_xmhd_ops%v_bc_type(j_lag)==1),3)
  CALL xmhd_rep%mat_zero_local_rows(mtmp,(ABS(oft_xmhd_ops%v_bc_type(j_lag))==1),4)
  CALL xmhd_rep%mat_zero_local_rows(mtmp,(ABS(oft_xmhd_ops%v_bc_type(j_lag))==1),5)
  IF(xmhd_use_schur.AND.(.NOT.reg_solid(mesh%reg(i))))THEN
    CALL ML_schur_V%current_level%mat_zero_local_rows(mtmp_sv,(oft_xmhd_ops%v_bc_type(j_lag)==1),1)
    CALL ML_schur_V%current_level%mat_zero_local_rows(mtmp_sv,(ABS(oft_xmhd_ops%v_bc_type(j_lag))==1),2)
    CALL ML_schur_V%current_level%mat_zero_local_rows(mtmp_sv,(ABS(oft_xmhd_ops%v_bc_type(j_lag))==1),3)
  END IF
  !---Handle rotational periodicity
  IF(mesh%periodic%revolved)THEN
    CALL lagrange_vector_packblock(oft_lagrange,mtmp(3:5,3:5),j_lag)
    IF(xmhd_use_schur.AND.(.NOT.reg_solid(mesh%reg(i))))CALL lagrange_vector_packblock(oft_lagrange,mtmp_sv,j_lag)
    DO m=1,xmhd_rep%nfields
      IF(m>=3.AND.m<=5)CYCLE
      IF(ASSOCIATED(mtmp(m,3)%m))CALL lagrange_vector_packcols(oft_lagrange,mtmp(m,3:5),j_lag)
      IF(ASSOCIATED(mtmp(3,m)%m))CALL lagrange_vector_packrows(oft_lagrange,mtmp(3:5,m),j_lag)
    END DO
  END IF
!------------------------------------------------------------------------------
! Add local contribution to full matrix
!------------------------------------------------------------------------------
  IF(reg_solid(mesh%reg(i)))THEN
    IF(build_J)CALL xmhd_rep%mat_add_local(Jac,mtmp_solid,iloc,tlocks)
    IF(xmhd_use_schur)CALL ML_schur_B%current_level%mat_add_local(Jac_B,mtmp_b_solid,iloc_b,tlocks_b)
  ELSE
    IF(build_J)CALL xmhd_rep%mat_add_local(Jac,mtmp,iloc,tlocks)
    IF(xmhd_use_schur)THEN
      CALL ML_schur_B%current_level%mat_add_local(Jac_B,mtmp_b,iloc_b,tlocks_b)
      CALL ML_schur_V%current_level%mat_add_local(Jac_V,mtmp_sv,iloc_v,tlocks_v)
      IF(xmhd_schur_has_s)CALL ML_schur_S%current_level%mat_add_local(Jac_S,mtmp_s,iloc_s,tlocks_s)
      IF(build_jvb)CALL xmhd_mat_add_rect(Jac_VB,mtmp_jvb,iloc_v,iloc_b,3,nb_f,tlocks_v)
      IF(build_jvs)CALL xmhd_mat_add_rect(Jac_VS,mtmp_jvs,iloc_v,iloc_s,3,ns_f,tlocks_v)
      IF(build_jbv)CALL xmhd_mat_add_rect(Jac_BV,mtmp_jbv,iloc_b,iloc_v,nb_f,3,tlocks_b)
      IF(build_jsv)CALL xmhd_mat_add_rect(Jac_SV,mtmp_jsv,iloc_s,iloc_v,ns_f,3,tlocks_s)
    END IF
  END IF
end do
END DO
!---Delete temporary matrices
deallocate(j_lag,j_hgrad,j_hcurl)
deallocate(lag_rop,lag_gop,hgrad_rop)
deallocate(hcurl_rop,hcurl_cop)
deallocate(lag_gopt,hgrad_ropt,hcurl_ropt,hcurl_copt)
NULLIFY(xmhd_lag_rop,xmhd_lag_gop,xmhd_hgrad_rop,xmhd_hcurl_rop,xmhd_hcurl_cop)
!---Destroy local matrix
CALL xmhd_rep%mat_destroy_local(mtmp)
DEALLOCATE(mtmp)
IF(build_J)DEALLOCATE(mtmp_solid,iloc)
IF(xmhd_use_schur)THEN
  CALL ML_schur_V%current_level%mat_destroy_local(mtmp_sv)
  DEALLOCATE(mtmp_sv,mtmp_b,mtmp_b_solid,iloc_b,iloc_v)
  IF(xmhd_schur_has_s)DEALLOCATE(mtmp_s,iloc_s)
  IF(build_jvb)DEALLOCATE(mtmp_jvb)
  IF(build_jvs)DEALLOCATE(mtmp_jvs)
  IF(build_jbv)DEALLOCATE(mtmp_jbv)
  IF(build_jsv)DEALLOCATE(mtmp_jsv)
END IF
!$omp end parallel
END IF
IF(ALLOCATED(b0_lag_loc))DEALLOCATE(b0_lag_loc)
IF(ALLOCATED(bref_lag_loc))DEALLOCATE(bref_lag_loc)
NULLIFY(b0_lag_ptr,bref_lag_ptr)
!--Destroy thread locks
IF(build_J)THEN
  DO i=1,xmhd_rep%nfields
    CALL omp_destroy_lock(tlocks(i))
  END DO
  DEALLOCATE(tlocks)
END IF
IF(xmhd_use_schur)THEN
  DO i=1,nb_f
    CALL omp_destroy_lock(tlocks_b(i))
  END DO
  DO i=1,3
    CALL omp_destroy_lock(tlocks_v(i))
  END DO
  DEALLOCATE(tlocks_b,tlocks_v)
  IF(xmhd_schur_has_s)THEN
    DO i=1,ns_f
      CALL omp_destroy_lock(tlocks_s(i))
    END DO
    DEALLOCATE(tlocks_s)
  END IF
END IF
!------------------------------------------------------------------------------
! Set BC diagnoals
!------------------------------------------------------------------------------
IF(oft_debug_print(2))write(*,'(4X,A)')'Setting BCs'
IF(build_J)THEN
  CALL fem_dirichlet_diag(oft_hcurl,Jac,oft_xmhd_ops%b1_bc,1)
  CALL fem_dirichlet_diag(oft_hgrad,Jac,oft_xmhd_ops%b2_bc,2)
  CALL fem_dirichlet_diag(oft_lagrange,Jac,oft_xmhd_ops%n_bc,6)
  CALL fem_dirichlet_diag(oft_lagrange,Jac,oft_xmhd_ops%t_bc,7)
  IF(xmhd_two_temp)CALL fem_dirichlet_diag(oft_lagrange,Jac,oft_xmhd_ops%t_bc,te_ind)
END IF
IF(xmhd_use_schur)THEN
  CALL fem_dirichlet_diag(oft_hcurl,Jac_B,oft_xmhd_ops%b1_bc,1)
  CALL fem_dirichlet_diag(oft_hgrad,Jac_B,oft_xmhd_ops%b2_bc,2)
  IF(xmhd_schur_has_s)THEN
    CALL fem_dirichlet_diag(oft_lagrange,Jac_S,oft_xmhd_ops%n_bc,1)
    CALL fem_dirichlet_diag(oft_lagrange,Jac_S,oft_xmhd_ops%t_bc,2)
    IF(xmhd_two_temp)CALL fem_dirichlet_diag(oft_lagrange,Jac_S,oft_xmhd_ops%t_bc,3)
  END IF
END IF
!---Velocity BC
IF(xmhd_vbcdir)THEN
  DO i=1,oft_lagrange%nbe
    IF(.NOT.oft_lagrange%linkage%leo(i))CYCLE
    j=oft_lagrange%lbe(i)
    IF(oft_xmhd_ops%v_bc_type(j)<=1)CYCLE
    IF(.NOT.oft_lagrange%global%gbe(j))CYCLE
    jtmp=j
    CALL lag_vbc_diag(oft_lagrange,j,oft_xmhd_ops%v_bc_type(j),umat)
    CALL lagrange_vector_transmat(oft_lagrange,umat,j)
    DO jr=1,3
      DO jc=1,3
        IF(build_J)CALL Jac%add_values(jtmp,jtmp,umat(jr,jc),1,1,jr+2,jc+2)
        IF(xmhd_use_schur)CALL Jac_V%add_values(jtmp,jtmp,umat(jr,jc),1,1,jr,jc)
      END DO
    END DO
  END DO
END IF
IF(build_J)THEN
  CALL fem_dirichlet_diag(oft_lagrange,Jac,(oft_xmhd_ops%v_bc_type==1),3)
  CALL fem_dirichlet_diag(oft_lagrange,Jac,(ABS(oft_xmhd_ops%v_bc_type)==1),4)
  CALL fem_dirichlet_diag(oft_lagrange,Jac,(ABS(oft_xmhd_ops%v_bc_type)==1),5)
END IF
IF(xmhd_use_schur)THEN
  CALL fem_dirichlet_diag(oft_lagrange,Jac_V,(oft_xmhd_ops%v_bc_type==1),1)
  CALL fem_dirichlet_diag(oft_lagrange,Jac_V,(ABS(oft_xmhd_ops%v_bc_type)==1),2)
  CALL fem_dirichlet_diag(oft_lagrange,Jac_V,(ABS(oft_xmhd_ops%v_bc_type)==1),3)
END IF
!------------------------------------------------------------------------------
! Final assembly
!------------------------------------------------------------------------------
IF(build_J)THEN
  CALL oft_xmhd_create(tmp)
  CALL Jac%assemble(tmp)
  CALL tmp%delete
  DEALLOCATE(tmp)
END IF
IF(xmhd_use_schur)THEN
  CALL ML_schur_B%vec_create(tmp)
  CALL Jac_B%assemble(tmp)
  CALL tmp%delete
  DEALLOCATE(tmp)
  CALL ML_schur_V%vec_create(tmp)
  CALL Jac_V%assemble(tmp)
  CALL tmp%delete
  DEALLOCATE(tmp)
  IF(xmhd_schur_has_s)THEN
    CALL ML_schur_S%vec_create(tmp)
    CALL Jac_S%assemble(tmp)
    CALL tmp%delete
    DEALLOCATE(tmp)
  END IF
  IF(build_jvb)CALL Jac_VB%assemble()
  IF(build_jvs)CALL Jac_VS%assemble()
  IF(build_jbv)CALL Jac_BV%assemble()
  IF(build_jsv)CALL Jac_SV%assemble()
END IF
IF(ASSOCIATED(lam_loc))DEALLOCATE(lam_loc)
IF(ASSOCIATED(eta_loc))DEALLOCATE(eta_loc)
DEBUG_STACK_POP
end subroutine xmhd_build_ops_schur_si
!------------------------------------------------------------------------------
!> Jacobian cell loop with direct basis evaluation (see \ref xmhd_build_ops)
!!
!! Evaluates the basis functions with the standard evaluators and the fields with the interpolator
!! `fullin` at every quadrature point. On the finest level the basis arrays are shared with the
!! interpolator through the `xmhd_*_rop` cache pointers, so each basis function is evaluated once per
!! quadrature point.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_direct(plan,fullin,Jac,jac_nolock,tlocks)
TYPE(xmhd_jac_plan), INTENT(in) :: plan !< Block structure
CLASS(fem_interp), INTENT(inout) :: fullin !< Interpolator to evaluate fields
CLASS(oft_matrix), INTENT(inout) :: Jac !< Jacobian matrix
LOGICAL, INTENT(in) :: jac_nolock !< Matrix supports lock-free adds for unshared cells?
INTEGER(KIND=omp_lock_kind), INTENT(inout) :: tlocks(:) !< Per-field locks
INTEGER(i4) :: ii,i,ip,m,k,p
INTEGER(i4), ALLOCATABLE, TARGET :: j_lag(:),j_hgrad(:),j_hcurl(:)
REAL(r8), ALLOCATABLE, TARGET :: lag_rop(:),lag_gop(:,:),hgrad_rop(:,:),hcurl_rop(:,:),hcurl_cop(:,:)
REAL(r8), ALLOCATABLE :: D(:,:)
REAL(r8) :: goptmp(3,4),cgop(3,6),vol,det,fulltmp(40),pt(3),shp(4),he,eta_ov,lam_q
REAL(r8), POINTER :: lam_loc(:),eta_loc(:)
LOGICAL :: curved,need_pt
TYPE(oft_quad_type), POINTER :: quad
TYPE(xmhd_loc_values) :: u0
TYPE(xmhd_jac_work) :: wk(3)
TYPE(oft_local_mat), ALLOCATABLE :: mloc(:,:,:)
TYPE(oft_1d_int), ALLOCATABLE :: iloc(:)
NULLIFY(lam_loc,eta_loc)
IF(ASSOCIATED(eq_lam_mu_field).AND.(xmhd_level==xmhd_nlevels))CALL eq_lam_mu_field%get_local(lam_loc)
IF(ASSOCIATED(eq_eta_field).AND.(xmhd_level==xmhd_nlevels))CALL eq_eta_field%get_local(eta_loc)
quad=>xmhd_jac_quad()
need_pt=xmhd_shaping_active() ! Physical points only needed for shaping functions
!$omp parallel private(ii,i,m,k,p,j_lag,j_hgrad,j_hcurl,lag_rop,lag_gop,hgrad_rop,hcurl_rop,hcurl_cop, &
!$omp D,goptmp,cgop,vol,det,fulltmp,pt,shp,he,eta_ov,lam_q,curved,u0,wk,mloc,iloc)
ALLOCATE(j_lag(oft_lagrange%nce),j_hgrad(oft_hgrad%nce),j_hcurl(oft_hcurl%nce))
ALLOCATE(lag_rop(oft_lagrange%nce),lag_gop(3,oft_lagrange%nce),hgrad_rop(3,oft_hgrad%nce))
ALLOCATE(hcurl_rop(3,oft_hcurl%nce),hcurl_cop(3,oft_hcurl%nce))
ALLOCATE(D(plan%nct,plan%nct))
ALLOCATE(mloc(plan%nfld,plan%nfld,2),iloc(plan%nfld))
CALL xmhd_jac_work_alloc(plan,wk,mloc)
DO k=1,plan%nfld
  SELECT CASE(plan%fsp(k))
  CASE(1)
    iloc(k)%v=>j_lag
  CASE(2)
    iloc(k)%v=>j_hcurl
  CASE(3)
    iloc(k)%v=>j_hgrad
  END SELECT
END DO
!---Setup caching
IF(xmhd_level==xmhd_nlevels)THEN
  xmhd_lag_rop=>lag_rop
  xmhd_lag_gop=>lag_gop
  xmhd_hgrad_rop=>hgrad_rop
  xmhd_hcurl_rop=>hcurl_rop
  xmhd_hcurl_cop=>hcurl_cop
END IF
shp=1.d0
pt=0.d0
!$omp do schedule(static)
DO ip=1,mesh%nparts
DO ii=1,mesh%tloc_c(ip)%n
  i=mesh%tloc_c(ip)%v(ii)
  curved=cell_is_curved(mesh,i) ! Straight cell test
  he = xmhd_elem_size(i) ! Cell node spacing
  p=1
  IF(xmhd_cell_solid(i))p=2
  !---Get local to global DOF mapping
  CALL oft_lagrange%ncdofs(i,j_lag)
  CALL oft_hgrad%ncdofs(i,j_hgrad)
  CALL oft_hcurl%ncdofs(i,j_hcurl)
  DO m=1,quad%np
    IF(curved.OR.m==1)THEN
      CALL mesh%jacobian(i,quad%pts(:,m),goptmp,vol)
      CALL oft_hcurl_get_cgops(goptmp,cgop)
    END IF
    det=vol*quad%wts(m)
    !---Basis functions
    CALL oft_lag_eval_all(oft_lagrange,i,quad%pts(:,m),lag_rop)
    CALL oft_lag_geval_all(oft_lagrange,i,quad%pts(:,m),lag_gop,goptmp)
    CALL oft_h1_geval_all(oft_hgrad,i,quad%pts(:,m),hgrad_rop,goptmp)
    CALL oft_hcurl_eval_all(oft_hcurl,i,quad%pts(:,m),hcurl_rop,goptmp)
    CALL oft_hcurl_ceval_all(oft_hcurl,i,quad%pts(:,m),hcurl_cop,cgop)
    wk(1)%ev(:,1,m)=lag_rop
    DO k=1,3
      wk(1)%ed(:,k,m)=lag_gop(k,:)
      wk(3)%ed(:,k,m)=hgrad_rop(k,:)
      wk(2)%ev(:,k,m)=hcurl_rop(k,:)
      wk(2)%ed(:,k,m)=hcurl_cop(k,:)
    END DO
    !---Fields and pointwise physics
    CALL fullin%interp(i,quad%pts(:,m),goptmp,fulltmp)
    CALL xmhd_interp_unpack(fulltmp,u0)
    IF(need_pt)THEN
      pt=mesh%log2phys(i,quad%pts(:,m))
      CALL xmhd_shaping_eval(pt,shp)
    END IF
    eta_ov=-1.d0; lam_q=0.d0
    IF(ASSOCIATED(eta_loc))eta_ov=DOT_PRODUCT(lag_rop,eta_loc(j_lag))
    IF(ASSOCIATED(lam_loc))lam_q=DOT_PRODUCT(lag_rop,lam_loc(j_lag))
    CALL xmhd_jac_qp(u0,shp,det,he,eta_reg(mesh%reg(i)),xmhd_cell_solid(i),plan%co,D,eta_ov,lam_q)
    CALL xmhd_jac_wform(plan,p,m,D,wk)
  END DO
  CALL xmhd_jac_contract(plan,p,wk)
  CALL xmhd_jac_finish_cell(Jac,mloc(:,:,p),iloc,j_lag,j_hgrad,j_hcurl,(p==2), &
    jac_nolock.AND.(.NOT.xmhd_cell_shared(i)),tlocks,plan,i)
END DO
END DO
NULLIFY(xmhd_lag_rop,xmhd_lag_gop,xmhd_hgrad_rop,xmhd_hcurl_rop,xmhd_hcurl_cop)
CALL xmhd_jac_work_free(wk,mloc)
DEALLOCATE(j_lag,j_hgrad,j_hcurl,lag_rop,lag_gop,hgrad_rop,hcurl_rop,hcurl_cop,D,mloc,iloc)
!$omp end parallel
IF(ASSOCIATED(lam_loc))DEALLOCATE(lam_loc)
IF(ASSOCIATED(eta_loc))DEALLOCATE(eta_loc)
END SUBROUTINE xmhd_jac_direct
!------------------------------------------------------------------------------
!> Jacobian cell loop on the quadrature-point cache (`xmhd_qcache=1`, see \ref xmhd_build_ops)
!!
!! Per cell:
!! 1. gather the local coefficients of the fine-level fields from the interpolator's local arrays and
!!    reconstruct them at all quadrature points (\ref fem_quad_cache::fem_qcache_interp_cell
!!    "fem_qcache_interp_cell" on the fine-level cache `fqc`), packed and unpacked exactly as in
!!    \ref xmhd_interp_apply / \ref xmhd_resid_qcache;
!! 2. build the physical basis functions of the current level at all quadrature points from the
!!    reference tables of `jqc` (\ref fem_quad_cache::fem_qcache_eval_cell "fem_qcache_eval_cell" with
!!    gathered rows, exact for all spaces);
!! 3. evaluate \ref xmhd_jac_qp and contract (\ref xmhd_jac_wform, \ref xmhd_jac_contract);
!! 4. scale, apply BCs and add (\ref xmhd_jac_finish_cell).
!!
!! For coarse polynomial levels `jqc` holds the coarse spaces on the fine-level geometry and quadrature
!! (`jqc%%geom => fqc%%geom`). The cell loop contains no allocation and no type-bound calls other than the
!! matrix assembly.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_qcache(plan,jqc,fqc,fint,Jac,jac_nolock,tlocks)
TYPE(xmhd_jac_plan), INTENT(in) :: plan !< Block structure
TYPE(xmhd_qcache_data), INTENT(in) :: jqc !< Cache of the current level (test/trial spaces)
TYPE(xmhd_qcache_data), INTENT(in) :: fqc !< Cache of the finest level (field reconstruction)
TYPE(xmhd_interp), INTENT(in) :: fint !< Interpolator holding the local values of the fields
CLASS(oft_matrix), INTENT(inout) :: Jac !< Jacobian matrix
LOGICAL, INTENT(in) :: jac_nolock !< Matrix supports lock-free adds for unshared cells?
INTEGER(KIND=omp_lock_kind), INTENT(inout) :: tlocks(:) !< Per-field locks
INTEGER(i4) :: ii,i,ip,m,k,p,jr,g,nql,nqh,nqc,nqp,nlf,nlin,nhv,kte,kn2,klam,keta,wsize
INTEGER(i4), ALLOCATABLE :: rl(:),rc(:),rg(:)
REAL(r8), ALLOCATABLE :: D(:,:),work(:),lc(:,:),hcc(:,:),hgc(:,:),cpt(:,:),cshp(:,:)
REAL(r8), ALLOCATABLE :: lval(:,:,:),lgrd(:,:,:),hgv(:,:,:),hcv(:,:,:),hcj(:,:,:)
REAL(r8), POINTER :: lam_loc(:),eta_loc(:)
REAL(r8) :: vals(40),det,eta_ov,lam_q
LOGICAL :: shaping
TYPE(xmhd_loc_values) :: u0
TYPE(xmhd_jac_work) :: wk(3)
TYPE(oft_local_mat), ALLOCATABLE :: mloc(:,:,:)
TYPE(oft_1d_int), ALLOCATABLE :: iloc(:)
NULLIFY(lam_loc,eta_loc)
IF(ASSOCIATED(eq_lam_mu_field).AND.(xmhd_level==xmhd_nlevels))CALL eq_lam_mu_field%get_local(lam_loc)
IF(ASSOCIATED(eq_eta_field).AND.(xmhd_level==xmhd_nlevels))CALL eq_eta_field%get_local(eta_loc)
nql=fqc%lag%nce; nqh=fqc%hgrad%nce; nqc=fqc%hcurl%nce; nqp=fqc%geom%nqp
shaping=xmhd_shaping_active()
!---Lagrange fields: V(3), n, T, [Te], [n2] (val+grad), then [lam_mu], [eta] (val only); H(Curl): B, [J2]
nlf=5; kte=0; kn2=0
IF(xmhd_two_temp)THEN
  nlf=nlf+1; kte=nlf
END IF
IF(n2_ind>0)THEN
  nlf=nlf+1; kn2=nlf
END IF
nlin=nlf; klam=0; keta=0
IF(ASSOCIATED(lam_loc))THEN
  nlin=nlin+1; klam=nlin
END IF
IF(ASSOCIATED(eta_loc))THEN
  nlin=nlin+1; keta=nlin
END IF
nhv=1
IF(j2_ind>0)nhv=2
wsize=MAX(fem_qcache_work_size(fqc%lag,nlin),fem_qcache_work_size(fqc%hcurl,nhv), &
  fem_qcache_work_size(fqc%hgrad,1))
!$omp parallel private(ii,i,m,k,p,jr,g,rl,rc,rg,D,work,lc,hcc,hgc,cpt,cshp,lval,lgrd,hgv,hcv,hcj, &
!$omp vals,det,eta_ov,lam_q,u0,wk,mloc,iloc)
ALLOCATE(rl(jqc%lag%nce),rc(jqc%hcurl%nce),rg(jqc%hgrad%nce))
ALLOCATE(D(plan%nct,plan%nct),work(wsize))
ALLOCATE(lc(nql,nlin),hcc(nqc,nhv),hgc(nqh,1),cpt(3,nqp),cshp(4,nqp))
ALLOCATE(lval(1,nqp,nlin),lgrd(3,nqp,nlf),hgv(3,nqp,1),hcv(3,nqp,nhv),hcj(3,nqp,nhv))
ALLOCATE(mloc(plan%nfld,plan%nfld,2),iloc(plan%nfld))
CALL xmhd_jac_work_alloc(plan,wk,mloc)
cpt=0.d0; cshp=1.d0
!$omp do schedule(static)
DO ip=1,mesh%nparts
DO ii=1,mesh%tloc_c(ip)%n
  i=mesh%tloc_c(ip)%v(ii)
  p=1
  IF(xmhd_cell_solid(i))p=2
  !---Gather local coefficients of the fine-level fields
  DO jr=1,nql
    k=fqc%dofs_lag(jr,i)
    lc(jr,1:5)=fint%lf_loc(k,1:5)
    IF(kte>0)lc(jr,kte)=fint%Te_loc(k)
    IF(kn2>0)lc(jr,kn2)=fint%N2_loc(k)
    IF(klam>0)lc(jr,klam)=lam_loc(k)
    IF(keta>0)lc(jr,keta)=eta_loc(k)
  END DO
  DO jr=1,nqc
    k=fqc%dofs_hcurl(jr,i)
    hcc(jr,1)=fint%bcurl_loc(k)
    IF(j2_ind>0)hcc(jr,2)=fint%J2_loc(k)
  END DO
  DO jr=1,nqh
    hgc(jr,1)=fint%bgrad_loc(fqc%dofs_hgrad(jr,i))
  END DO
  !---Reconstruct fields at all quadrature points
  CALL fem_qcache_interp_cell_both(fqc%lag,i,lc(:,1:nlf),nlf,lval(:,:,1:nlf),lgrd,work)
  IF(nlin>nlf)CALL fem_qcache_interp_cell(fqc%lag,qcache_val,i,lc(:,nlf+1:nlin),nlin-nlf,lval(:,:,nlf+1:nlin),work)
  CALL fem_qcache_interp_cell(fqc%hgrad,qcache_grad,i,hgc,1,hgv,work)
  CALL fem_qcache_interp_cell_both(fqc%hcurl,i,hcc,nhv,hcv,hcj,work)
  !---Test/trial functions of the current level at all quadrature points
  CALL fem_qcache_cell_rows(jqc%lag,i,rl)
  CALL fem_qcache_cell_rows(jqc%hcurl,i,rc)
  CALL fem_qcache_cell_rows(jqc%hgrad,i,rg)
  CALL fem_qcache_eval_cell(jqc%lag,qcache_val,i,wk(1)%ev,rl)
  CALL fem_qcache_eval_cell(jqc%lag,qcache_grad,i,wk(1)%ed,rl)
  CALL fem_qcache_eval_cell(jqc%hcurl,qcache_val,i,wk(2)%ev,rc)
  CALL fem_qcache_eval_cell(jqc%hcurl,qcache_curl,i,wk(2)%ed,rc)
  CALL fem_qcache_eval_cell(jqc%hgrad,qcache_grad,i,wk(3)%ed,rg)
  !---Shaping factors
  IF(shaping)THEN
    DO m=1,nqp
      CALL xmhd_shaping_eval(fqc%geom%pt(:,m,i),cshp(:,m))
    END DO
  END IF
  !---Pointwise physics and contraction with the trial functions
  DO m=1,nqp
    !---Pack as in xmhd_interp_apply
    vals(1:5)=lval(1,m,1:5)
    vals(6:8)=lgrd(:,m,1)
    vals(9:11)=lgrd(:,m,2)
    vals(12:14)=lgrd(:,m,3)
    vals(15:17)=lgrd(:,m,4)
    vals(18:20)=lgrd(:,m,5)
    vals(21:23)=hgv(:,m,1)+hcv(:,m,1)
    vals(24:26)=hcj(:,m,1)
    IF(kte>0)THEN
      vals(27)=lval(1,m,kte)
      vals(28:30)=lgrd(:,m,kte)
    END IF
    IF(kn2>0)THEN
      vals(31)=lval(1,m,kn2)
      vals(32:34)=lgrd(:,m,kn2)
    END IF
    IF(j2_ind>0)THEN
      vals(35:37)=hcv(:,m,2)
      vals(38:40)=hcj(:,m,2)
    END IF
    CALL xmhd_interp_unpack(vals,u0)
    g=jqc%geom%goff(i)+(m-1)*jqc%geom%gstride(i)
    det=jqc%geom%det(g)*jqc%geom%wts(m)
    eta_ov=-1.d0; lam_q=0.d0
    IF(keta>0)eta_ov=lval(1,m,keta)
    IF(klam>0)lam_q=lval(1,m,klam)
    CALL xmhd_jac_qp(u0,cshp(:,m),det,jqc%he(i),eta_reg(mesh%reg(i)),xmhd_cell_solid(i),plan%co,D,eta_ov,lam_q)
    CALL xmhd_jac_wform(plan,p,m,D,wk)
  END DO
  CALL xmhd_jac_contract(plan,p,wk,jqc,i)
  IF(v_sub_active.AND.(p==1))CALL xmhd_v_subgrid_jac(i,jac_dt,mloc(3:5,3:5,1))
  !---Scale, apply BCs and add
  DO k=1,plan%nfld
    SELECT CASE(plan%fsp(k))
    CASE(1)
      iloc(k)%v=>jqc%dofs_lag(:,i)
    CASE(2)
      iloc(k)%v=>jqc%dofs_hcurl(:,i)
    CASE(3)
      iloc(k)%v=>jqc%dofs_hgrad(:,i)
    END SELECT
  END DO
  CALL xmhd_jac_finish_cell(Jac,mloc(:,:,p),iloc,jqc%dofs_lag(:,i),jqc%dofs_hgrad(:,i),jqc%dofs_hcurl(:,i), &
    (p==2),jac_nolock.AND.(.NOT.jqc%geom%cell_shared(i)),tlocks,plan,i)
END DO
END DO
CALL xmhd_jac_work_free(wk,mloc)
DEALLOCATE(rl,rc,rg,D,work,lc,hcc,hgc,cpt,cshp,lval,lgrd,hgv,hcv,hcj,mloc,iloc)
!$omp end parallel
IF(ASSOCIATED(lam_loc))DEALLOCATE(lam_loc)
IF(ASSOCIATED(eta_loc))DEALLOCATE(eta_loc)
END SUBROUTINE xmhd_jac_qcache
!------------------------------------------------------------------------------
!> Block-Schur and semi-implicit Jacobian cell loop on the quadrature-point cache (`xmhd_qcache=1`)
!!
!! Uses \ref fem_quad_cache (including hex 3D tensor-product sum-factorization via
!! \ref fem_quad_cache::fem_qcache_accum_mat "fem_qcache_accum_mat") to assemble the
!! coupled Jacobian and/or Block-Schur operators (`J_BB`, `S_V`, `J_SS`, and off-diagonal
!! couplings) together with the semi-implicit operator (\ref xmhd_si_ops::xmhd_si_qp_D).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_schur_qcache(plan,jqc,fqc,fint,build_si,si_ref,build_J, &
  build_jvb,build_jvs,build_jbv,build_jsv,nb_f,ns_f,b0_lag_ptr,bref_lag_ptr, &
  lam_loc,eta_loc,Jac,Jac_B,Jac_V,Jac_S,Jac_VB,Jac_VS,Jac_BV,Jac_SV, &
  jac_nolock,tlocks,tlocks_b,tlocks_v,tlocks_s,rint)
TYPE(xmhd_jac_plan), INTENT(in) :: plan !< Block structure
TYPE(xmhd_qcache_data), INTENT(in) :: jqc !< Cache of the current level (test/trial spaces)
TYPE(xmhd_qcache_data), INTENT(in) :: fqc !< Cache of the finest level (field reconstruction)
TYPE(xmhd_interp), INTENT(in) :: fint !< Interpolator holding the local values of the fields
LOGICAL, INTENT(in) :: build_si !< Add semi-implicit operator to velocity Jacobian?
LOGICAL, INTENT(in) :: si_ref !< Evaluate semi-implicit operator at reference state `rint`?
LOGICAL, INTENT(in) :: build_J !< Assemble full monolithic Jacobian `Jac`?
LOGICAL, INTENT(in) :: build_jvb,build_jvs,build_jbv,build_jsv !< Assemble Schur coupling blocks?
INTEGER(i4), INTENT(in) :: nb_f,ns_f !< Number of B and scalar fields in Schur split
REAL(r8), POINTER, INTENT(in) :: b0_lag_ptr(:,:),bref_lag_ptr(:,:) !< Projected B on Lagrange space
REAL(r8), POINTER, INTENT(in) :: lam_loc(:),eta_loc(:) !< Optional local bootstrap / resistivity overrides
CLASS(oft_matrix), POINTER, INTENT(inout) :: Jac,Jac_B,Jac_V,Jac_S,Jac_VB,Jac_VS,Jac_BV,Jac_SV
LOGICAL, INTENT(in) :: jac_nolock !< Native matrix supports lock-free adds for unshared cells?
INTEGER(KIND=omp_lock_kind), ALLOCATABLE, INTENT(inout) :: tlocks(:),tlocks_b(:),tlocks_v(:),tlocks_s(:)
TYPE(xmhd_interp), OPTIONAL, INTENT(in) :: rint !< Optional reference-state interpolator for `si_ref`
INTEGER(i4) :: ii,i,ip,m,k,p,jr,jc,g,vi,vj,vm,dir,off,kk,nql,nqh,nqc,nqp,ncel,nlf,nlin,nhv,kte,kn2,klam,keta,wsize,co3
INTEGER(i4) :: n_sv_cols,nr_sv
INTEGER(i4), ALLOCATABLE :: rl(:),rc(:),rg(:)
REAL(r8), ALLOCATABLE :: D(:,:),work(:),lc(:,:),hcc(:,:),hgc(:,:),cshp(:,:)
REAL(r8), ALLOCATABLE :: lval(:,:,:),lgrd(:,:,:),hgv(:,:,:),hcv(:,:,:),hcj(:,:,:)
REAL(r8), ALLOCATABLE :: lc_ref(:,:),hcc_ref(:,:),hgc_ref(:,:)
REAL(r8), ALLOCATABLE :: lval_ref(:,:,:),lgrd_ref(:,:,:),hgv_ref(:,:,:),hcv_ref(:,:,:),hcj_ref(:,:,:)
REAL(r8), ALLOCATABLE :: lc_b0(:,:),lc_bref(:,:),dB0_sv_q(:,:,:),dB0_si_q(:,:,:)
REAL(r8), ALLOCATABLE :: wv_sv(:,:),wd_sv(:,:)
REAL(r8), ALLOCATABLE, TARGET :: c_sv_buf(:,:)
REAL(r8) :: vals(40),vals_ref(40),det,eta_ov,eta_curr,lam_q,si_loc,goptmp(3,4)
REAL(r8) :: si_ca,si_cs,si_gp0,si_dp0(3),c_sv,c_cs,gp0_sv,dp0_sv(3)
REAL(r8) :: D_si(12,12),D_sv(12,12),dB0_tmp(3,3),dr(4)
LOGICAL :: shaping,have_b0,have_bref,same_bref,do_sv,use_sf_lag
TYPE(xmhd_loc_values) :: u0,uref
TYPE(xmhd_jac_work) :: wk(3)
TYPE(oft_local_mat), ALLOCATABLE :: mloc(:,:,:),mtmp_sv(:,:),mtmp_b(:,:),mtmp_b_solid(:,:),mtmp_s(:,:)
TYPE(oft_local_mat), ALLOCATABLE :: mtmp_jvb(:,:),mtmp_jvs(:,:),mtmp_jbv(:,:),mtmp_jsv(:,:)
TYPE(oft_1d_int), ALLOCATABLE :: iloc(:),iloc_b(:),iloc_v(:),iloc_s(:)
nql=fqc%lag%nce; nqh=fqc%hgrad%nce; nqc=fqc%hcurl%nce; nqp=fqc%geom%nqp
ncel=jqc%lag%nce
shaping=xmhd_shaping_active()
co3=plan%co(3)
have_b0=ASSOCIATED(b0_lag_ptr)
have_bref=ASSOCIATED(bref_lag_ptr)
same_bref=have_b0.AND.have_bref.AND.ASSOCIATED(bref_lag_ptr,b0_lag_ptr)
do_sv=xmhd_use_schur
use_sf_lag=jqc%lag%hex_sf_ok.AND.fem_qcache_use_hex_sf
nlf=5; kte=0; kn2=0
IF(xmhd_two_temp)THEN
  nlf=nlf+1; kte=nlf
END IF
IF(n2_ind>0)THEN
  nlf=nlf+1; kn2=nlf
END IF
nlin=nlf; klam=0; keta=0
IF(ASSOCIATED(lam_loc))THEN
  nlin=nlin+1; klam=nlin
END IF
IF(ASSOCIATED(eta_loc))THEN
  nlin=nlin+1; keta=nlin
END IF
nhv=1
IF(j2_ind>0)nhv=2
wsize=MAX(fem_qcache_work_size(fqc%lag,nlin),fem_qcache_work_size(fqc%hcurl,nhv), &
  fem_qcache_work_size(fqc%hgrad,1),fem_qcache_work_size(jqc%lag,3))
n_sv_cols=9*ncel
!$omp parallel private(ii,i,ip,m,k,p,jr,jc,g,vi,vj,vm,dir,off,kk,rl,rc,rg,D,work, &
!$omp lc,hcc,hgc,cshp,lval,lgrd,hgv,hcv,hcj,lc_ref,hcc_ref,hgc_ref, &
!$omp lval_ref,lgrd_ref,hgv_ref,hcv_ref,hcj_ref,lc_b0,lc_bref,dB0_sv_q,dB0_si_q, &
!$omp wv_sv,wd_sv,c_sv_buf,vals,vals_ref,det,eta_ov,eta_curr,lam_q,si_loc,goptmp, &
!$omp si_ca,si_cs,si_gp0,si_dp0,c_sv,c_cs,gp0_sv,dp0_sv,D_si,D_sv,dB0_tmp,dr, &
!$omp u0,uref,wk,mloc,mtmp_sv,mtmp_b,mtmp_b_solid,mtmp_s,mtmp_jvb,mtmp_jvs,mtmp_jbv,mtmp_jsv, &
!$omp iloc,iloc_b,iloc_v,iloc_s,nr_sv)
ALLOCATE(rl(ncel),rc(jqc%hcurl%nce),rg(jqc%hgrad%nce))
ALLOCATE(D(plan%nct,plan%nct),work(wsize))
ALLOCATE(lc(nql,nlin),hcc(nqc,nhv),hgc(nqh,1),cshp(4,nqp))
ALLOCATE(lval(1,nqp,nlin),lgrd(3,nqp,nlf),hgv(3,nqp,1),hcv(3,nqp,nhv),hcj(3,nqp,nhv))
IF(si_ref.AND.build_si)THEN
  ALLOCATE(lc_ref(nql,nlf),hcc_ref(nqc,1),hgc_ref(nqh,1))
  ALLOCATE(lval_ref(1,nqp,nlf),lgrd_ref(3,nqp,nlf),hgv_ref(3,nqp,1),hcv_ref(3,nqp,1),hcj_ref(3,nqp,1))
END IF
IF(have_b0)ALLOCATE(lc_b0(ncel,3),dB0_sv_q(3,nqp,3))
IF(have_bref.AND.(.NOT.same_bref))ALLOCATE(lc_bref(ncel,3),dB0_si_q(3,nqp,3))
ALLOCATE(mloc(plan%nfld,plan%nfld,2),iloc(plan%nfld))
CALL xmhd_jac_work_alloc(plan,wk,mloc)
IF(do_sv)THEN
  ALLOCATE(wv_sv(n_sv_cols,nqp),wd_sv(n_sv_cols,3*nqp),c_sv_buf(ncel,n_sv_cols))
  ALLOCATE(mtmp_sv(3,3),mtmp_b(nb_f,nb_f),mtmp_b_solid(nb_f,nb_f),iloc_b(nb_f),iloc_v(3))
  DO vj=1,3
    DO vm=1,3
      off=((vj-1)*3+(vm-1))*ncel
      mtmp_sv(vj,vm)%m=>c_sv_buf(:,off+1:off+ncel)
    END DO
  END DO
  DO vj=1,nb_f
    DO vi=1,nb_f
      mtmp_b(vi,vj)%m=>mloc(xmhd_schur_b_fields(vi),xmhd_schur_b_fields(vj),1)%m
    END DO
  END DO
  mtmp_b_solid(1,1)%m=>mloc(1,1,2)%m; mtmp_b_solid(1,2)%m=>mloc(1,2,2)%m
  mtmp_b_solid(2,1)%m=>mloc(2,1,2)%m; mtmp_b_solid(2,2)%m=>mloc(2,2,2)%m
  IF(xmhd_schur_has_s)THEN
    ALLOCATE(mtmp_s(ns_f,ns_f),iloc_s(ns_f))
    DO vj=1,ns_f
      DO vi=1,ns_f
        mtmp_s(vi,vj)%m=>mloc(xmhd_schur_s_fields(vi),xmhd_schur_s_fields(vj),1)%m
      END DO
    END DO
  END IF
  IF(build_jvb)THEN
    ALLOCATE(mtmp_jvb(3,nb_f))
    DO vj=1,nb_f
      DO vi=1,3
        mtmp_jvb(vi,vj)%m=>mloc(2+vi,xmhd_schur_b_fields(vj),1)%m
      END DO
    END DO
  END IF
  IF(build_jvs)THEN
    ALLOCATE(mtmp_jvs(3,ns_f))
    DO vj=1,ns_f
      DO vi=1,3
        mtmp_jvs(vi,vj)%m=>mloc(2+vi,xmhd_schur_s_fields(vj),1)%m
      END DO
    END DO
  END IF
  IF(build_jbv)THEN
    ALLOCATE(mtmp_jbv(nb_f,3))
    DO vj=1,3
      DO vi=1,nb_f
        mtmp_jbv(vi,vj)%m=>mloc(xmhd_schur_b_fields(vi),2+vj,1)%m
      END DO
    END DO
  END IF
  IF(build_jsv)THEN
    ALLOCATE(mtmp_jsv(ns_f,3))
    DO vj=1,3
      DO vi=1,ns_f
        mtmp_jsv(vi,vj)%m=>mloc(xmhd_schur_s_fields(vi),2+vj,1)%m
      END DO
    END DO
  END IF
END IF
cshp=1.d0
!$omp do schedule(static)
DO ip=1,mesh%nparts
DO ii=1,mesh%tloc_c(ip)%n
  i=mesh%tloc_c(ip)%v(ii)
  p=1
  IF(xmhd_cell_solid(i))p=2
  !---Gather fine-level field coefficients
  DO jr=1,nql
    k=fqc%dofs_lag(jr,i)
    lc(jr,1:5)=fint%lf_loc(k,1:5)
    IF(kte>0)lc(jr,kte)=fint%Te_loc(k)
    IF(kn2>0)lc(jr,kn2)=fint%N2_loc(k)
    IF(klam>0)lc(jr,klam)=lam_loc(k)
    IF(keta>0)lc(jr,keta)=eta_loc(k)
  END DO
  DO jr=1,nqc
    k=fqc%dofs_hcurl(jr,i)
    hcc(jr,1)=fint%bcurl_loc(k)
    IF(j2_ind>0)hcc(jr,2)=fint%J2_loc(k)
  END DO
  DO jr=1,nqh
    hgc(jr,1)=fint%bgrad_loc(fqc%dofs_hgrad(jr,i))
  END DO
  !---Reconstruct fields at all quadrature points
  CALL fem_qcache_interp_cell_both(fqc%lag,i,lc(:,1:nlf),nlf,lval(:,:,1:nlf),lgrd,work)
  IF(nlin>nlf)CALL fem_qcache_interp_cell(fqc%lag,qcache_val,i,lc(:,nlf+1:nlin),nlin-nlf,lval(:,:,nlf+1:nlin),work)
  CALL fem_qcache_interp_cell(fqc%hgrad,qcache_grad,i,hgc,1,hgv,work)
  CALL fem_qcache_interp_cell_both(fqc%hcurl,i,hcc,nhv,hcv,hcj,work)
  IF(si_ref.AND.build_si.AND.(p==1))THEN
    DO jr=1,nql
      k=fqc%dofs_lag(jr,i)
      lc_ref(jr,1:5)=rint%lf_loc(k,1:5)
      IF(kte>0)lc_ref(jr,kte)=rint%Te_loc(k)
      IF(kn2>0)lc_ref(jr,kn2)=rint%N2_loc(k)
    END DO
    DO jr=1,nqc
      hcc_ref(jr,1)=rint%bcurl_loc(fqc%dofs_hcurl(jr,i))
    END DO
    DO jr=1,nqh
      hgc_ref(jr,1)=rint%bgrad_loc(fqc%dofs_hgrad(jr,i))
    END DO
    CALL fem_qcache_interp_cell_both(fqc%lag,i,lc_ref,nlf,lval_ref,lgrd_ref,work)
    CALL fem_qcache_interp_cell(fqc%hgrad,qcache_grad,i,hgc_ref,1,hgv_ref,work)
    CALL fem_qcache_interp_cell_both(fqc%hcurl,i,hcc_ref,1,hcv_ref,hcj_ref,work)
  END IF
  IF(p==1)THEN
    IF(have_b0)THEN
      DO jr=1,ncel
        lc_b0(jr,1:3)=b0_lag_ptr(jqc%dofs_lag(jr,i),1:3)
      END DO
      CALL fem_qcache_interp_cell(jqc%lag,qcache_grad,i,lc_b0,3,dB0_sv_q,work)
    END IF
    IF(have_bref.AND.(.NOT.same_bref))THEN
      DO jr=1,ncel
        lc_bref(jr,1:3)=bref_lag_ptr(jqc%dofs_lag(jr,i),1:3)
      END DO
      CALL fem_qcache_interp_cell(jqc%lag,qcache_grad,i,lc_bref,3,dB0_si_q,work)
    END IF
  END IF
  !---Test/trial functions of the current level at all quadrature points
  CALL fem_qcache_cell_rows(jqc%lag,i,rl)
  CALL fem_qcache_cell_rows(jqc%hcurl,i,rc)
  CALL fem_qcache_cell_rows(jqc%hgrad,i,rg)
  CALL fem_qcache_eval_cell(jqc%lag,qcache_val,i,wk(1)%ev,rl)
  CALL fem_qcache_eval_cell(jqc%lag,qcache_grad,i,wk(1)%ed,rl)
  CALL fem_qcache_eval_cell(jqc%hcurl,qcache_val,i,wk(2)%ev,rc)
  CALL fem_qcache_eval_cell(jqc%hcurl,qcache_curl,i,wk(2)%ed,rc)
  CALL fem_qcache_eval_cell(jqc%hgrad,qcache_grad,i,wk(3)%ed,rg)
  IF(shaping)THEN
    DO m=1,nqp
      CALL xmhd_shaping_eval(fqc%geom%pt(:,m,i),cshp(:,m))
    END DO
  END IF
  !---Pointwise physics, SI tensor, S_V tensor, and trial contraction
  DO m=1,nqp
    vals(1:5)=lval(1,m,1:5)
    vals(6:8)=lgrd(:,m,1); vals(9:11)=lgrd(:,m,2); vals(12:14)=lgrd(:,m,3)
    vals(15:17)=lgrd(:,m,4); vals(18:20)=lgrd(:,m,5)
    vals(21:23)=hgv(:,m,1)+hcv(:,m,1)
    vals(24:26)=hcj(:,m,1)
    IF(kte>0)THEN
      vals(27)=lval(1,m,kte); vals(28:30)=lgrd(:,m,kte)
    END IF
    IF(kn2>0)THEN
      vals(31)=lval(1,m,kn2); vals(32:34)=lgrd(:,m,kn2)
    END IF
    IF(j2_ind>0)THEN
      vals(35:37)=hcv(:,m,2); vals(38:40)=hcj(:,m,2)
    END IF
    CALL xmhd_interp_unpack(vals,u0)
    g=jqc%geom%goff(i)+(m-1)*jqc%geom%gstride(i)
    det=jqc%geom%det(g)*jqc%geom%wts(m)
    eta_ov=-1.d0; lam_q=0.d0
    IF(keta>0)eta_ov=lval(1,m,keta)
    IF(klam>0)lam_q=lval(1,m,klam)
    CALL xmhd_jac_qp(u0,cshp(:,m),det,jqc%he(i),eta_reg(mesh%reg(i)),(p==2),plan%co,D,eta_ov,lam_q,eta_out=eta_curr)
    !---Semi-implicit contribution into D(V, V)
    IF(build_si.AND.(p==1))THEN
      IF(si_ref)THEN
        vals_ref=0.d0
        vals_ref(1:5)=lval_ref(1,m,1:5)
        vals_ref(15:17)=lgrd_ref(:,m,4); vals_ref(18:20)=lgrd_ref(:,m,5)
        vals_ref(21:23)=hgv_ref(:,m,1)+hcv_ref(:,m,1)
        vals_ref(24:26)=hcj_ref(:,m,1)
        IF(kte>0)THEN
          vals_ref(27)=lval_ref(1,m,kte); vals_ref(28:30)=lgrd_ref(:,m,kte)
        END IF
        CALL xmhd_interp_unpack(vals_ref,uref)
        IF(den_floor>0.d0)uref%N=MAX(den_floor,uref%N)
        IF(temp_floor>0.d0)THEN
          uref%Ti=MAX(temp_floor,uref%Ti)
          uref%Te=MAX(temp_floor,uref%Te)
        END IF
      ELSE
        uref=u0
      END IF
      si_loc=xmhd_si
      IF(xmhd_si_sol_scale.AND.ASSOCIATED(eta_loc))si_loc=xmhd_si*MIN(1.0_r8,eta/MAX(eta_curr,1.0d-12))
      CALL xmhd_si_coeffs(uref%N,uref%Ti,uref%Te,uref%dN,uref%dTi,uref%dTe,xmhd_jcb,xmhd_adv_b, &
        xmhd_adv_den,xmhd_adv_temp,m_ion,temp_gamma,k_boltz,jac_dt,det, &
        si_loc,xmhd_si_sound,si_ca,si_cs,si_gp0,si_dp0)
      IF(si_ca>0.d0)THEN
        IF(same_bref)THEN
          dB0_tmp=dB0_sv_q(:,m,:)
        ELSE
          dB0_tmp=dB0_si_q(:,m,:)
        END IF
      ELSE
        dB0_tmp=0.d0
      END IF
      CALL xmhd_si_qp_D(uref%B,dB0_tmp,uref%J,si_ca,si_cs,si_gp0,si_dp0,xmhd_si_full,D_si)
      D(co3+1:co3+12,co3+1:co3+12)=D(co3+1:co3+12,co3+1:co3+12)+D_si
    END IF
    CALL xmhd_jac_wform(plan,p,m,D,wk)
    !---Parabolized velocity Schur operator S_V
    IF(do_sv.AND.(p==1))THEN
      CALL xmhd_si_coeffs(u0%N,u0%Ti,u0%Te,u0%dN,u0%dTi,u0%dTe,xmhd_jcb,xmhd_adv_b, &
        xmhd_adv_den,xmhd_adv_temp,m_ion,temp_gamma,k_boltz,jac_dt,det, &
        xmhd_schur_sv_scale,xmhd_schur_sv_scale,c_sv,c_cs,gp0_sv,dp0_sv)
      IF(c_sv>0.d0)THEN
        IF(xmhd_sv_tau_r>0.d0)THEN
          c_sv=c_sv/(1.d0+jac_dt/xmhd_sv_tau_r)
        ELSE IF(xmhd_sv_tau_r<0.d0)THEN
          IF(mesh%cell_np==8)THEN
            goptmp(:,1:3)=jqc%geom%gop(:,1:3,g)
            goptmp(:,4)=0.d0
          ELSE
            goptmp(:,2:4)=jqc%geom%gop(:,1:3,g)
            goptmp(:,1)=-(goptmp(:,2)+goptmp(:,3)+goptmp(:,4))
          END IF
          c_sv=c_sv*xmhd_sv_res_atten(eta_curr,jac_dt,goptmp,mesh%cell_np)
        END IF
        dB0_tmp=dB0_sv_q(:,m,:)
      ELSE
        dB0_tmp=0.d0
      END IF
      CALL xmhd_si_qp_D(u0%B,dB0_tmp,u0%J,c_sv,c_cs,gp0_sv,dp0_sv,xmhd_sv_full,D_sv)
      DO vj=1,3
        DO vm=1,3
          off=((vj-1)*3+(vm-1))*ncel
          nr_sv=4*(vj-1)+1
          dr=D_sv(nr_sv,4*(vm-1)+1:4*(vm-1)+4)
          IF(ALL(dr==0.d0))THEN
            wv_sv(off+1:off+ncel,m)=0.d0
          ELSE
            !$omp simd
            DO jc=1,ncel
              wv_sv(off+jc,m)=dr(1)*wk(1)%ev(jc,1,m)+dr(2)*wk(1)%ed(jc,1,m) &
                +dr(3)*wk(1)%ed(jc,2,m)+dr(4)*wk(1)%ed(jc,3,m)
            END DO
          END IF
          DO dir=1,3
            kk=dir+(m-1)*3
            dr=D_sv(nr_sv+dir,4*(vm-1)+1:4*(vm-1)+4)
            IF(ALL(dr==0.d0))THEN
              wd_sv(off+1:off+ncel,kk)=0.d0
            ELSE
              !$omp simd
              DO jc=1,ncel
                wd_sv(off+jc,kk)=dr(1)*wk(1)%ev(jc,1,m)+dr(2)*wk(1)%ed(jc,1,m) &
                  +dr(3)*wk(1)%ed(jc,2,m)+dr(4)*wk(1)%ed(jc,3,m)
              END DO
            END IF
          END DO
        END DO
      END DO
    END IF
  END DO
  CALL xmhd_jac_contract(plan,p,wk,jqc,i)
  IF(v_sub_active.AND.(p==1))CALL xmhd_v_subgrid_jac(i,jac_dt,mloc(3:5,3:5,1))
  IF(do_sv.AND.(p==1))THEN
    IF(use_sf_lag)THEN
      CALL fem_qcache_accum_mat(jqc%lag,i,wv_sv,wd_sv,n_sv_cols,n_sv_cols,n_sv_cols,0,c_sv_buf)
    ELSE
      CALL xmhd_jac_gemm_nt(ncel,n_sv_cols,nqp,wk(1)%ev,ncel,wv_sv,n_sv_cols,0,0.d0,c_sv_buf,ncel,0)
      CALL xmhd_jac_gemm_nt(ncel,n_sv_cols,3*nqp,wk(1)%ed,ncel,wd_sv,n_sv_cols,0,1.d0,c_sv_buf,ncel,0)
    END IF
  END IF
  !---Row/column scaling for scaled fields (V, n, T, N2, J2)
  DO m=1,plan%nfld
    IF(ASSOCIATED(mloc(3,m,p)%m).AND.(m/=3))mloc(3,m,p)%m=mloc(3,m,p)%m/vel_scale
    IF(ASSOCIATED(mloc(m,3,p)%m).AND.(m/=3))mloc(m,3,p)%m=mloc(m,3,p)%m*vel_scale
    IF(ASSOCIATED(mloc(4,m,p)%m).AND.(m/=4))mloc(4,m,p)%m=mloc(4,m,p)%m/vel_scale
    IF(ASSOCIATED(mloc(m,4,p)%m).AND.(m/=4))mloc(m,4,p)%m=mloc(m,4,p)%m*vel_scale
    IF(ASSOCIATED(mloc(5,m,p)%m).AND.(m/=5))mloc(5,m,p)%m=mloc(5,m,p)%m/vel_scale
    IF(ASSOCIATED(mloc(m,5,p)%m).AND.(m/=5))mloc(m,5,p)%m=mloc(m,5,p)%m*vel_scale
    IF(ASSOCIATED(mloc(6,m,p)%m).AND.(m/=6))mloc(6,m,p)%m=mloc(6,m,p)%m/den_scale
    IF(ASSOCIATED(mloc(m,6,p)%m).AND.(m/=6))mloc(m,6,p)%m=mloc(m,6,p)%m*den_scale
    IF(ASSOCIATED(mloc(7,m,p)%m).AND.(m/=7))mloc(7,m,p)%m=mloc(7,m,p)%m/temp_scale
    IF(ASSOCIATED(mloc(m,7,p)%m).AND.(m/=7))mloc(m,7,p)%m=mloc(m,7,p)%m*temp_scale
    IF((te_ind>0).AND.(m/=te_ind))THEN
      IF(ASSOCIATED(mloc(te_ind,m,p)%m))mloc(te_ind,m,p)%m=mloc(te_ind,m,p)%m/temp_scale
      IF(ASSOCIATED(mloc(m,te_ind,p)%m))mloc(m,te_ind,p)%m=mloc(m,te_ind,p)%m*temp_scale
    END IF
    IF((n2_ind>0).AND.(m/=n2_ind))THEN
      IF(ASSOCIATED(mloc(n2_ind,m,p)%m))mloc(n2_ind,m,p)%m=mloc(n2_ind,m,p)%m/n2_scale
      IF(ASSOCIATED(mloc(m,n2_ind,p)%m))mloc(m,n2_ind,p)%m=mloc(m,n2_ind,p)%m*n2_scale
    END IF
    IF((j2_ind>0).AND.(m/=j2_ind))THEN
      IF(ASSOCIATED(mloc(j2_ind,m,p)%m))mloc(j2_ind,m,p)%m=mloc(j2_ind,m,p)%m/j2_scale
      IF(ASSOCIATED(mloc(m,j2_ind,p)%m))mloc(m,j2_ind,p)%m=mloc(m,j2_ind,p)%m*j2_scale
    END IF
  END DO
  !---Apply Dirichlet BCs
  CALL xmhd_rep%mat_zero_local_rows(mloc(:,:,p),oft_xmhd_ops%b1_bc(jqc%dofs_hcurl(:,i)),1)
  CALL xmhd_rep%mat_zero_local_rows(mloc(:,:,p),oft_xmhd_ops%b2_bc(jqc%dofs_hgrad(:,i)),2)
  IF(p==1)THEN
    CALL xmhd_rep%mat_zero_local_rows(mloc(:,:,1),oft_xmhd_ops%n_bc(jqc%dofs_lag(:,i)),6)
    CALL xmhd_rep%mat_zero_local_rows(mloc(:,:,1),oft_xmhd_ops%t_bc(jqc%dofs_lag(:,i)),7)
    IF(xmhd_two_temp)CALL xmhd_rep%mat_zero_local_rows(mloc(:,:,1),oft_xmhd_ops%t_bc(jqc%dofs_lag(:,i)),te_ind)
    IF(do_sv)THEN
      DO vj=1,3
        DO vi=1,3
          mtmp_sv(vi,vj)%m=mtmp_sv(vi,vj)%m+mloc(2+vi,2+vj,1)%m
        END DO
      END DO
    END IF
    CALL lag_vbc_local(oft_lagrange,jqc%dofs_lag(:,i),oft_xmhd_ops%v_bc_type,mloc(:,:,1),row_offset=2)
    IF(do_sv)CALL lag_vbc_local(oft_lagrange,jqc%dofs_lag(:,i),oft_xmhd_ops%v_bc_type,mtmp_sv)
    CALL xmhd_rep%mat_zero_local_rows(mloc(:,:,1),(oft_xmhd_ops%v_bc_type(jqc%dofs_lag(:,i))==1),3)
    CALL xmhd_rep%mat_zero_local_rows(mloc(:,:,1),(ABS(oft_xmhd_ops%v_bc_type(jqc%dofs_lag(:,i)))==1),4)
    CALL xmhd_rep%mat_zero_local_rows(mloc(:,:,1),(ABS(oft_xmhd_ops%v_bc_type(jqc%dofs_lag(:,i)))==1),5)
    IF(do_sv)THEN
      CALL ML_schur_V%current_level%mat_zero_local_rows(mtmp_sv,(oft_xmhd_ops%v_bc_type(jqc%dofs_lag(:,i))==1),1)
      CALL ML_schur_V%current_level%mat_zero_local_rows(mtmp_sv,(ABS(oft_xmhd_ops%v_bc_type(jqc%dofs_lag(:,i)))==1),2)
      CALL ML_schur_V%current_level%mat_zero_local_rows(mtmp_sv,(ABS(oft_xmhd_ops%v_bc_type(jqc%dofs_lag(:,i)))==1),3)
    END IF
    IF(mesh%periodic%revolved)THEN
      CALL lagrange_vector_packblock(oft_lagrange,mloc(3:5,3:5,1),jqc%dofs_lag(:,i))
      IF(do_sv)CALL lagrange_vector_packblock(oft_lagrange,mtmp_sv,jqc%dofs_lag(:,i))
      DO m=1,plan%nfld
        IF(m>=3.AND.m<=5)CYCLE
        IF(ASSOCIATED(mloc(m,3,1)%m))CALL lagrange_vector_packcols(oft_lagrange,mloc(m,3:5,1),jqc%dofs_lag(:,i))
        IF(ASSOCIATED(mloc(3,m,1)%m))CALL lagrange_vector_packrows(oft_lagrange,mloc(3:5,m,1),jqc%dofs_lag(:,i))
      END DO
    END IF
  END IF
  !---Set DOF maps and add local blocks to global matrices
  IF(build_J)THEN
    DO k=1,plan%nfld
      SELECT CASE(plan%fsp(k))
      CASE(1)
        iloc(k)%v=>jqc%dofs_lag(:,i)
      CASE(2)
        iloc(k)%v=>jqc%dofs_hcurl(:,i)
      CASE(3)
        iloc(k)%v=>jqc%dofs_hgrad(:,i)
      END SELECT
    END DO
    IF(ASSOCIATED(oft_xmhd_ops%pm))THEN
      SELECT TYPE(Jac)
      CLASS IS(oft_native_matrix)
        IF(jac_nolock.AND.(.NOT.jqc%geom%cell_shared(i)))THEN
          CALL xmhd_jac_add_native(Jac,oft_xmhd_ops%pm,plan,mloc(:,:,p),iloc,i)
        ELSE
          CALL xmhd_jac_add_native(Jac,oft_xmhd_ops%pm,plan,mloc(:,:,p),iloc,i,tlocks)
        END IF
      CLASS DEFAULT
        CALL xmhd_jac_reset_ind(mloc(:,:,p))
        CALL xmhd_rep%mat_add_local(Jac,mloc(:,:,p),iloc,tlocks)
      END SELECT
    ELSE
      CALL xmhd_jac_reset_ind(mloc(:,:,p))
      IF(jac_nolock.AND.(.NOT.jqc%geom%cell_shared(i)))THEN
        CALL xmhd_rep%mat_add_local(Jac,mloc(:,:,p),iloc)
      ELSE
        CALL xmhd_rep%mat_add_local(Jac,mloc(:,:,p),iloc,tlocks)
      END IF
    END IF
  END IF
  IF(do_sv)THEN
    iloc_b(1)%v=>jqc%dofs_hcurl(:,i); iloc_b(2)%v=>jqc%dofs_hgrad(:,i)
    IF(nb_f>2)iloc_b(3)%v=>jqc%dofs_hcurl(:,i)
    iloc_v(1)%v=>jqc%dofs_lag(:,i); iloc_v(2)%v=>jqc%dofs_lag(:,i); iloc_v(3)%v=>jqc%dofs_lag(:,i)
    IF(xmhd_schur_has_s)THEN
      DO vi=1,ns_f
        iloc_s(vi)%v=>jqc%dofs_lag(:,i)
      END DO
    END IF
    IF(p==2)THEN
      CALL xmhd_jac_reset_ind(mtmp_b_solid)
      CALL ML_schur_B%current_level%mat_add_local(Jac_B,mtmp_b_solid,iloc_b,tlocks_b)
    ELSE
      CALL xmhd_jac_reset_ind(mtmp_b)
      CALL ML_schur_B%current_level%mat_add_local(Jac_B,mtmp_b,iloc_b,tlocks_b)
      CALL xmhd_jac_reset_ind(mtmp_sv)
      CALL ML_schur_V%current_level%mat_add_local(Jac_V,mtmp_sv,iloc_v,tlocks_v)
      IF(xmhd_schur_has_s)THEN
        CALL xmhd_jac_reset_ind(mtmp_s)
        CALL ML_schur_S%current_level%mat_add_local(Jac_S,mtmp_s,iloc_s,tlocks_s)
      END IF
      IF(build_jvb)CALL xmhd_mat_add_rect(Jac_VB,mtmp_jvb,iloc_v,iloc_b,3,nb_f,tlocks_v)
      IF(build_jvs)CALL xmhd_mat_add_rect(Jac_VS,mtmp_jvs,iloc_v,iloc_s,3,ns_f,tlocks_v)
      IF(build_jbv)CALL xmhd_mat_add_rect(Jac_BV,mtmp_jbv,iloc_b,iloc_v,nb_f,3,tlocks_b)
      IF(build_jsv)CALL xmhd_mat_add_rect(Jac_SV,mtmp_jsv,iloc_s,iloc_v,ns_f,3,tlocks_s)
    END IF
  END IF
END DO
END DO
CALL xmhd_jac_work_free(wk,mloc)
DEALLOCATE(rl,rc,rg,D,work,lc,hcc,hgc,cshp,lval,lgrd,hgv,hcv,hcj,mloc,iloc)
IF(ALLOCATED(lc_ref))DEALLOCATE(lc_ref,hcc_ref,hgc_ref,lval_ref,lgrd_ref,hgv_ref,hcv_ref,hcj_ref)
IF(ALLOCATED(lc_b0))DEALLOCATE(lc_b0,dB0_sv_q)
IF(ALLOCATED(lc_bref))DEALLOCATE(lc_bref,dB0_si_q)
IF(do_sv)THEN
  DEALLOCATE(wv_sv,wd_sv,c_sv_buf,mtmp_sv,mtmp_b,mtmp_b_solid,iloc_b,iloc_v)
  IF(xmhd_schur_has_s)DEALLOCATE(mtmp_s,iloc_s)
  IF(build_jvb)DEALLOCATE(mtmp_jvb)
  IF(build_jvs)DEALLOCATE(mtmp_jvs)
  IF(build_jbv)DEALLOCATE(mtmp_jbv)
  IF(build_jsv)DEALLOCATE(mtmp_jsv)
END IF
!$omp end parallel
END SUBROUTINE xmhd_jac_schur_qcache
!------------------------------------------------------------------------------
!> Setup and allocate operators used in xMHD advance
!------------------------------------------------------------------------------
subroutine xmhd_alloc_ops
integer(i4) :: i,j,level,levelin
integer(i4), ALLOCATABLE :: j_lag(:)
LOGICAL :: need_full_J,need_lower,need_upper
REAL(r8), POINTER, CONTIGUOUS :: node_flag(:)
CLASS(oft_vector), POINTER :: vectmp
type(xmhd_ops), pointer :: ops
DEBUG_STACK_PUSH
!------------------------------------------------------------------------------
! Setup Operators and ML environment
!------------------------------------------------------------------------------
ALLOCATE(ml_int(xmhd_ML_hcurl%nlevels-xmhd_minlev))
allocate(oft_xmhd_ops_ML(xmhd_ML_hcurl%nlevels))
IF(xmhd_use_schur)THEN
  ALLOCATE(ml_JBB(xmhd_ML_hcurl%nlevels-xmhd_minlev+1))
  ALLOCATE(ml_SV(xmhd_ML_hcurl%nlevels-xmhd_minlev+1))
  ALLOCATE(xmhd_cell_ovl_B(xmhd_ML_hcurl%nlevels))
  ALLOCATE(xmhd_cell_ovl_V(xmhd_ML_hcurl%nlevels))
  IF(xmhd_schur_has_s)THEN
    ALLOCATE(ml_JSS(xmhd_ML_hcurl%nlevels-xmhd_minlev+1))
    ALLOCATE(xmhd_cell_ovl_S(xmhd_ML_hcurl%nlevels))
  END IF
ELSE
  ALLOCATE(ml_J(xmhd_ML_hcurl%nlevels-xmhd_minlev+1))
  ALLOCATE(xmhd_cell_ovl(xmhd_ML_hcurl%nlevels))
END IF
xmhd_blevel=xmhd_ML_hcurl%blevel
xmhd_nlevels=xmhd_ML_hcurl%nlevels
xmhd_level=xmhd_ML_hcurl%level
IF(oft_debug_print(1))WRITE(*,'(2X,A)')'Allocating xMHD structures'
!------------------------------------------------------------------------------
! Setup matrix mask based on included physics
!------------------------------------------------------------------------------
ALLOCATE(xmhd_mat_mask(xmhd_rep%nfields,xmhd_rep%nfields))
xmhd_mat_mask=0
!---B_c rows
IF(xmhd_adv_b)THEN
  xmhd_mat_mask(1,1:5)=1
  IF(xmhd_hall)THEN
    IF(xmhd_adv_den)xmhd_mat_mask(1,6)=1
    IF(xmhd_adv_temp)THEN
      IF(xmhd_two_temp)THEN
        xmhd_mat_mask(1,te_ind)=1
      ELSE
        xmhd_mat_mask(1,7)=1
      END IF
    END IF
  END IF
  !---B_g rows
  xmhd_mat_mask(2,1:2)=1
  !---Hyper-resistivity
  IF(j2_ind>0)THEN
    xmhd_mat_mask(1,j2_ind)=1
    xmhd_mat_mask(j2_ind,1)=1
    xmhd_mat_mask(j2_ind,j2_ind)=1
  END IF
ELSE
  xmhd_mat_mask(1,1)=2
  xmhd_mat_mask(2,2)=2
  IF(j2_ind>0)xmhd_mat_mask(j2_ind,j2_ind)=2
END IF
!---V rows
DO j=0,2
  IF(xmhd_jcb)xmhd_mat_mask(3+j,1:2)=1
  xmhd_mat_mask(3+j,3:5)=1
  IF(xmhd_adv_den)xmhd_mat_mask(3+j,6)=1
  IF(xmhd_adv_temp)THEN
    xmhd_mat_mask(3+j,7)=1
    IF(xmhd_two_temp)xmhd_mat_mask(3+j,te_ind)=1
  END IF
END DO
!---n rows
IF(xmhd_adv_den)THEN
  xmhd_mat_mask(6,3:6)=1
  IF(n2_ind>0)THEN
    xmhd_mat_mask(6,n2_ind)=1
    xmhd_mat_mask(n2_ind,6)=1
    xmhd_mat_mask(n2_ind,n2_ind)=1
  END IF
ELSE
  xmhd_mat_mask(6,6)=2
  IF(n2_ind>0)xmhd_mat_mask(n2_ind,n2_ind)=2
END IF
!---T rows
IF(xmhd_adv_temp)THEN
  xmhd_mat_mask(7,3:5)=1
  xmhd_mat_mask(7,7)=1
  !---Te rows
  IF(xmhd_two_temp)THEN
    IF(xmhd_adv_b)xmhd_mat_mask(te_ind,1)=1
    xmhd_mat_mask(te_ind,3:5)=1
    IF(xmhd_adv_den)xmhd_mat_mask(te_ind,6)=1
    xmhd_mat_mask(te_ind,te_ind)=1
    IF(xmhd_therm_equil)THEN
      xmhd_mat_mask(7,te_ind)=1
      xmhd_mat_mask(te_ind,7)=1
    END IF
  ELSE
    IF(xmhd_ohmic.AND.xmhd_adv_b)xmhd_mat_mask(7,1)=1
    IF(xmhd_ohmic.AND.xmhd_adv_den)xmhd_mat_mask(7,6)=1
  END IF
ELSE
  xmhd_mat_mask(7,7)=2
  IF(xmhd_two_temp)xmhd_mat_mask(te_ind,te_ind)=2
END IF
!------------------------------------------------------------------------------
! Create matrix objects for each level
!------------------------------------------------------------------------------
levelin=xmhd_level
need_lower=(xmhd_schur_type==1).OR.(xmhd_schur_type==3)
need_upper=(xmhd_schur_type==2).OR.(xmhd_schur_type==3)
do level=levelin,xmhd_minlev,-1
  call xmhd_set_level(level)
  ops=>oft_xmhd_ops
  !---Under Block-Schur, coarse levels never use monolithic J, and MFNK does not use fine J either
  need_full_J=(.NOT.xmhd_use_schur).OR.((level==levelin).AND.(xmhd_linear.OR.(.NOT.xmhd_mfnk)))
  IF(need_full_J)THEN
    CALL xmhd_rep%mat_create(ops%J,xmhd_mat_mask)
    IF(.NOT.xmhd_use_schur)ml_J(level-xmhd_minlev+1)%m=>ops%J
  END IF
  IF(xmhd_use_schur)THEN
    CALL ML_schur_B%current_level%mat_create(ops%J_BB, &
      xmhd_mat_mask(xmhd_schur_b_fields(1:xmhd_schur_nb),xmhd_schur_b_fields(1:xmhd_schur_nb)))
    ml_JBB(level-xmhd_minlev+1)%m=>ops%J_BB
    CALL ML_schur_V%current_level%mat_create(ops%S_V,xmhd_mat_mask(3:5,3:5))
    ml_SV(level-xmhd_minlev+1)%m=>ops%S_V
    IF(xmhd_schur_has_s)THEN
      CALL ML_schur_S%current_level%mat_create(ops%J_SS, &
        xmhd_mat_mask(xmhd_schur_s_fields(1:xmhd_schur_ns),xmhd_schur_s_fields(1:xmhd_schur_ns)))
      ml_JSS(level-xmhd_minlev+1)%m=>ops%J_SS
    END IF
    IF((level==levelin).AND.(.NOT.need_full_J))THEN
      IF(need_lower)THEN
        CALL fem_comp_mat_create_rect(ML_schur_V%current_level,ML_schur_B%current_level, &
          xmhd_mat_mask(3:5,xmhd_schur_b_fields(1:xmhd_schur_nb)),ops%J_VB)
        IF(xmhd_schur_has_s)CALL fem_comp_mat_create_rect(ML_schur_V%current_level,ML_schur_S%current_level, &
          xmhd_mat_mask(3:5,xmhd_schur_s_fields(1:xmhd_schur_ns)),ops%J_VS)
      END IF
      IF(need_upper)THEN
        CALL fem_comp_mat_create_rect(ML_schur_B%current_level,ML_schur_V%current_level, &
          xmhd_mat_mask(xmhd_schur_b_fields(1:xmhd_schur_nb),3:5),ops%J_BV)
        IF(xmhd_schur_has_s)CALL fem_comp_mat_create_rect(ML_schur_S%current_level,ML_schur_V%current_level, &
          xmhd_mat_mask(xmhd_schur_s_fields(1:xmhd_schur_ns),3:5),ops%J_SV)
      END IF
    END IF
  END IF
  !---Set number of local partitions (blocks)
  j=1
  IF(xmhd_nparts(level)>1)THEN
    IF(mesh%fullmesh)THEN
      j=xmhd_nparts(level)
    ELSE
      j=INT(REAL(xmhd_nparts(level),8)/REAL(oft_env%nprocs,8),4)
    END IF
    IF(j<=0)CALL oft_abort('Coloring results in fewer than one block per processor (xmhd_nparts < nprocs)','xmhd_alloc_ops',__FILE__)
  END IF
  !---Create cell overlap builder and set element coloring (both from the same partition)
  !---(native matrices only; other back ends keep the plain FE coloring)
  IF(.NOT.xmhd_use_schur)THEN
    CALL attach_mat_cell_ovl(ops%J,xmhd_cell_ovl(level),xmhd_ML_hcurl%ml_mesh,xmhd_rep,j)
    SELECT TYPE(this=>ops%J)
      CLASS IS(oft_native_matrix)
        !---Default field groups for field based Schwarz blocks (`nlocal=-3` without
        !   `groups`): B (curl and gradient parts), V, then n, T and the other scalar fields (Te, n2); the
        !   hyper-resistivity current (j2) goes with B
        ALLOCATE(xmhd_cell_ovl(level)%field_groups(ML_xmhd_rep%nfields))
        xmhd_cell_ovl(level)%field_groups=3
        xmhd_cell_ovl(level)%field_groups(1:2)=1
        xmhd_cell_ovl(level)%field_groups(3:5)=2
        IF(j2_ind>0)xmhd_cell_ovl(level)%field_groups(j2_ind)=1
    END SELECT
  ELSE
    CALL attach_mat_cell_ovl(ops%J_BB,xmhd_cell_ovl_B(level),xmhd_ML_hcurl%ml_mesh,ML_schur_B%current_level,j)
    CALL attach_mat_cell_ovl(ops%S_V,xmhd_cell_ovl_V(level),xmhd_ML_hcurl%ml_mesh,ML_schur_V%current_level,j)
    IF(xmhd_schur_has_s)CALL attach_mat_cell_ovl(ops%J_SS,xmhd_cell_ovl_S(level), &
      xmhd_ML_hcurl%ml_mesh,ML_schur_S%current_level,j)
  END IF
end do
IF(mesh%periodic%revolved)THEN
  CALL build_ML_interp()
ELSE
  CALL ML_xmhd_rep%build_interp(xmhd_minlev)
END IF
IF(xmhd_use_schur)THEN
  CALL ML_schur_B%build_interp(xmhd_minlev)
  IF(.NOT.mesh%periodic%revolved)CALL ML_schur_V%build_interp(xmhd_minlev)
  IF(xmhd_schur_has_s)CALL ML_schur_S%build_interp(xmhd_minlev)
END IF
!---Alias
do level=levelin,xmhd_minlev,-1
  call xmhd_set_level(level)
  ops=>oft_xmhd_ops
  IF(level>xmhd_minlev)THEN
    ops%interp=>ML_xmhd_rep%interp_matrices(level)%m
    ml_int(level-xmhd_minlev)%M=>ML_xmhd_rep%interp_matrices(level)%m
  END IF
end do
!---Setup solid node flags
NULLIFY(node_flag,vectmp)
xmhd_vbcdir=.FALSE. ! Accumulated over all levels in xmhd_set_bc
DO level=levelin,xmhd_minlev,-1
  call xmhd_set_level(level)
  !
  ALLOCATE(oft_xmhd_ops%solid_node(oft_lagrange%ne))
  oft_xmhd_ops%solid_node=.FALSE.
  CALL xmhd_ML_lagrange%vec_create(vectmp)
  CALL vectmp%set(0.d0)
  CALL vectmp%borrow_local(node_flag,OFT_ACCESS_ACCUMULATE)
  !
  ALLOCATE(j_lag(oft_lagrange%nce))
  DO i=1,mesh%nc
    IF(reg_solid(mesh%reg(i)))THEN
      CALL oft_lagrange%ncdofs(i,j_lag)
      node_flag(j_lag)=1.d0
    END IF
  END DO
  DEALLOCATE(j_lag)
  CALL vectmp%release_local(node_flag,OFT_ACCESS_ACCUMULATE,.TRUE.) ! Flags summed across processes
  CALL vectmp%borrow_local(node_flag,OFT_ACCESS_READ)
  DO i=1,oft_lagrange%ne
    IF(node_flag(i)>0.d0)oft_xmhd_ops%solid_node(i)=.TRUE.
  END DO
  CALL vectmp%release_local(node_flag,OFT_ACCESS_READ,.FALSE.)
  CALL vectmp%delete
  DEALLOCATE(vectmp)
  CALL xmhd_set_bc()
END DO
call xmhd_set_level(levelin)
! IF(oft_debug_print(2))WRITE(*,*)'  Done'
DEBUG_STACK_POP
contains
subroutine build_ML_interp()
type(oft_matrix_ptr) :: vel_interp(3,3)
class(oft_vector), pointer :: fvec,cvec,fvec_lag,cvec_lag,fvec_v,cvec_v
type(oft_graph_ptr), POINTER :: graphs(:,:),graphs_v(:,:)
type(oft_matrix_ptr), POINTER :: mats(:,:)
INTEGER(i4) :: i,j,levmin,ierr
DEBUG_STACK_PUSH
levmin=xmhd_minlev+1
OUTER: DO j=levmin,ML_xmhd_rep%nlevels
!------------------------------------------------------------------------------
! Create composite matrix
!------------------------------------------------------------------------------
  CALL xmhd_set_level(j)
  !---Specify child graphs
  ALLOCATE(graphs(ML_xmhd_rep%nfields,ML_xmhd_rep%nfields))
  DO i=1,ML_xmhd_rep%nfields
    IF(.NOT.ASSOCIATED(ML_xmhd_rep%ml_fields(i)%ml%interp_graphs(j)%g))THEN
      DEALLOCATE(graphs)
      CYCLE OUTER
    END IF
    graphs(i,i)%g=>ML_xmhd_rep%ml_fields(i)%ml%interp_graphs(j)%g
  END DO
  IF(mesh%periodic%revolved)THEN
    NULLIFY(cvec_lag,fvec_lag)
    CALL xmhd_ML_lagrange%vec_create(cvec_lag,level=xmhd_ML_lagrange%level-1)
    CALL xmhd_ML_lagrange%vec_create(fvec_lag)
    DO i=3,5
      graphs(3,i)%g=>ML_xmhd_rep%ml_fields(i)%ml%interp_graphs(j)%g
      graphs(4,i)%g=>ML_xmhd_rep%ml_fields(i)%ml%interp_graphs(j)%g
      graphs(5,i)%g=>ML_xmhd_rep%ml_fields(i)%ml%interp_graphs(j)%g
      CALL create_matrix(vel_interp(1,i-2)%m,graphs(3:3,i:i),fvec_lag,cvec_lag)
      CALL create_matrix(vel_interp(2,i-2)%m,graphs(4:4,i:i),fvec_lag,cvec_lag)
      CALL create_matrix(vel_interp(3,i-2)%m,graphs(5:5,i:i),fvec_lag,cvec_lag)
    END DO
    CALL cvec_lag%delete
    CALL fvec_lag%delete
    DEALLOCATE(cvec_lag,fvec_lag)
  ENDIF
  !---Get coarse and fine vectors
  CALL ML_xmhd_rep%vec_create(cvec,level=ML_xmhd_rep%level-1)
  CALL ML_xmhd_rep%vec_create(fvec)
  !---Construct matrix
  CALL create_matrix(ML_xmhd_rep%interp_matrices(j)%m,graphs,fvec,cvec)
  DEALLOCATE(graphs)
!------------------------------------------------------------------------------
! Combine child matrices into composite matrix
!------------------------------------------------------------------------------
  !---Specify child matrices
  ALLOCATE(mats(ML_xmhd_rep%nfields,ML_xmhd_rep%nfields))
  DO i=1,ML_xmhd_rep%nfields
    IF(.NOT.ASSOCIATED(ML_xmhd_rep%ml_fields(i)%ml%interp_matrices(j)%m))THEN
      CALL oft_abort('Sub-field matrix not allocated.','build_ML_interp',__FILE__)
    END IF
    mats(i,i)%m=>ML_xmhd_rep%ml_fields(i)%ml%interp_matrices(j)%m
  END DO
  IF(mesh%periodic%revolved)THEN
    DO i=3,5
      mats(3,i)%m=>vel_interp(1,i-2)%m
      mats(4,i)%m=>vel_interp(2,i-2)%m
      mats(5,i)%m=>vel_interp(3,i-2)%m
    END DO
    CALL lag_build_per_vinterp(xmhd_ML_lagrange,vel_interp)
  END IF
  !---Combine matrices
  CALL combine_matrices(mats,ML_xmhd_rep%nfields,ML_xmhd_rep%nfields,ML_xmhd_rep%interp_matrices(j)%m)
  IF(mesh%periodic%revolved)THEN
    IF(xmhd_use_schur)THEN
      !---Build rotated velocity-block interpolation for Block-Schur MG
      NULLIFY(cvec_v,fvec_v)
      CALL ML_schur_V%vec_create(cvec_v,level=ML_schur_V%level-1)
      CALL ML_schur_V%vec_create(fvec_v)
      ALLOCATE(graphs_v(3,3))
      DO i=1,3
        graphs_v(1,i)%g=>ML_xmhd_rep%ml_fields(2+i)%ml%interp_graphs(j)%g
        graphs_v(2,i)%g=>ML_xmhd_rep%ml_fields(2+i)%ml%interp_graphs(j)%g
        graphs_v(3,i)%g=>ML_xmhd_rep%ml_fields(2+i)%ml%interp_graphs(j)%g
      END DO
      CALL create_matrix(ML_schur_V%interp_matrices(j)%m,graphs_v,fvec_v,cvec_v)
      DEALLOCATE(graphs_v)
      CALL combine_matrices(vel_interp,3,3,ML_schur_V%interp_matrices(j)%m)
      CALL ML_schur_V%interp_matrices(j)%m%assemble
      CALL cvec_v%delete
      CALL fvec_v%delete
      DEALLOCATE(cvec_v,fvec_v)
    END IF
    DO i=3,5
      CALL mats(3,i)%m%delete()
      CALL mats(4,i)%m%delete()
      CALL mats(5,i)%m%delete()
    END DO
  END IF
  DEALLOCATE(mats)
  CALL ML_xmhd_rep%interp_matrices(j)%m%assemble
  !---Delete temporaries
  CALL cvec%delete
  CALL fvec%delete
  DEALLOCATE(cvec,fvec)
END DO OUTER
DEBUG_STACK_POP
end subroutine build_ML_interp
end subroutine xmhd_alloc_ops
!------------------------------------------------------------------------------
!> Setup material regions from XML input file
!------------------------------------------------------------------------------
subroutine xmhd_setup_regions()
!---XML solver fields
integer(i4) :: nread_id,nread_eta,nread_type,ierr,i,j,reg_type
real(r8) :: eta
TYPE(xml_node) :: inner_node
TYPE(xml_node), POINTER :: reg_node
TYPE(xml_nodelist) :: reg_nodes
integer(i4), POINTER :: regs(:),reg_types(:)
DEBUG_STACK_PUSH
ALLOCATE(reg_types(mesh%nreg))
reg_types=1
IF(.NOT.ALLOCATED(eta_reg))THEN
  ALLOCATE(eta_reg(mesh%nreg),reg_solid(mesh%nreg))
END IF
eta_reg=-1.d0
IF(xmhd_root_node%associated())THEN
  !---Look for pre node
  CALL xml_get_element(xmhd_root_node,"region",reg_nodes,ierr)
  IF(reg_nodes%n>0)THEN
    DO i=0,reg_nodes%n-1
      reg_node=>reg_nodes%nodes(i+1)!%this
      !---
      CALL xml_get_element(reg_node,"id",inner_node,ierr)
      IF(ierr/=0)CALL oft_abort("Error reading regions IDs for group", &
        "xmhd_setup_regions",__FILE__)
      CALL xml_read_content(inner_node,regs,iostat=ierr)
      IF(ierr/=0)CALL oft_abort("Error reading values in id group", &
      "xmhd_setup_regions",__FILE__)
      ! IF(nread_id==0)CALL oft_abort("Zero values given in id group", &
      !   "xmhd_setup_regions",__FILE__)
      ! IF(ierr>0)CALL oft_abort("Too many id values specified","xmhd_setup_regions", &
      ! __FILE__)
      IF(ANY(regs>mesh%nreg).OR.ANY(regs<=0))CALL oft_abort("Invalid region ID","xmhd_setup_regions",__FILE__)
      !---
      CALL xml_get_element(reg_node,"eta",inner_node,ierr)
      CALL xml_read_content(inner_node,eta,iostat=ierr)
      IF(ierr/=0)CALL oft_xml_abort("Error reading values in eta group","xmhd_setup_regions",__FILE__)
      ! IF(nread_eta==0)CALL oft_abort("Zero values given in eta group", &
      !   "xmhd_setup_regions",__FILE__)
      ! IF(ierr>0)CALL oft_abort("Too many eta values specified","xmhd_setup_regions", &
      !   __FILE__)
      IF(eta<0.d0)CALL oft_abort("Invalid eta value specified","xmhd_setup_regions", &
        __FILE__)
      !---Get region type
      CALL xml_get_element(reg_node,"type",inner_node,ierr)
      IF(ierr/=0)THEN
        reg_type=2.d0
      ELSE
        CALL xml_read_content(inner_node,reg_type,iostat=ierr)
        IF(ierr/=0)CALL oft_xml_abort("Error reading values in type group","xmhd_setup_regions",__FILE__)
        ! IF(nread_eta==0)CALL oft_abort("Zero values given in type group", &
        !   "xmhd_setup_regions",__FILE__)
        ! IF(ierr>0)CALL oft_abort("Too many type values specified","xmhd_setup_regions", &
        !   __FILE__)
        IF(reg_type<1.OR.reg_type>2)CALL oft_abort("Invalid type specified","xmhd_setup_regions", &
          __FILE__)
      END IF
      !---
      DO j=1,SIZE(regs)
        IF(eta_reg(regs(j))>0.d0)THEN
          CALL oft_abort("Region blocks overlap","xmhd_setup_regions",__FILE__)
        ELSE
          eta_reg(regs(j))=eta
        END IF
        reg_types(regs(j))=reg_type
      END DO
      DEALLOCATE(regs)
    END DO
  END IF
END IF
!
reg_solid=(reg_types==2)
DEALLOCATE(reg_types)
xmhd_rw=.FALSE.
DO i=1,mesh%nc
  IF(reg_solid(mesh%reg(i)))xmhd_rw=.TRUE.
END DO
#ifdef HAVE_MPI
call MPI_ALLREDUCE(MPI_IN_PLACE,xmhd_rw,1,OFT_MPI_LOGICAL,MPI_LOR,oft_env%COMM,ierr)
#endif
eta_reg=ABS(eta_reg)
DEBUG_STACK_POP
end subroutine xmhd_setup_regions
!------------------------------------------------------------------------------
!> Set BC flags
!------------------------------------------------------------------------------
subroutine xmhd_set_bc
integer(i4) :: i,j,k
integer(4) :: nnodes,nread,ierr,nbfs
integer(4), pointer, dimension(:) :: bc_flag
logical, allocatable, dimension(:) :: vert_flag,edge_flag,face_flag,bc_tmp
TYPE(xml_node) :: bc_node
DEBUG_STACK_PUSH
nbfs=MAXVAL(mesh%bfs)
#ifdef HAVE_MPI
call MPI_ALLREDUCE(MPI_IN_PLACE,nbfs,1,OFT_MPI_I4,MPI_MAX,oft_env%COMM,ierr)
#endif
!------------------------------------------------------------------------------
! Set boundary condition for B
!------------------------------------------------------------------------------
ALLOCATE(oft_xmhd_ops%b1_bc(oft_hcurl%ne))
ALLOCATE(oft_xmhd_ops%b2_bc(oft_hgrad%ne))
IF(xmhd_adv_b)THEN
  oft_xmhd_ops%b1_bc=.FALSE.
  oft_xmhd_ops%b2_bc=.FALSE.
  IF(bbc(1:2)=='bc')THEN
    !$omp parallel do
    DO i=1,mesh%np
      oft_xmhd_ops%b2_bc(i)=.TRUE.
    END DO
  ELSE IF(bbc(1:2)=='ic')THEN
    !$omp parallel do
    DO i=1,mesh%np
      IF(mesh%global%gbp(i))CYCLE
      oft_xmhd_ops%b2_bc(i)=.TRUE.
    END DO
    !$omp parallel do private(j)
    DO i=1,oft_hcurl%nbe
      j=oft_hcurl%lbe(i)
      IF(oft_hcurl%global%gbe(j))oft_xmhd_ops%b1_bc(j)=.TRUE.
    END DO
  ELSE
    CALL oft_abort('Invalid B Boundary Condition.','xmhd_bc',__FILE__)
  END IF
ELSE
  oft_xmhd_ops%b1_bc=.TRUE.
  oft_xmhd_ops%b2_bc=.TRUE.
END IF
!------------------------------------------------------------------------------
! Apply boundary condition to V
!------------------------------------------------------------------------------
ALLOCATE(oft_xmhd_ops%v_bc_type(oft_lagrange%ne))
oft_xmhd_ops%v_bc_type=0
IF(vbc(1:4)=='none')THEN
  !---Do nothing
ELSE IF(vbc(1:3)=='all')THEN
  DO i=1,oft_lagrange%ne
    IF(oft_lagrange%global%gbe(i))oft_xmhd_ops%v_bc_type(i)=1
  END DO
ELSE IF(vbc(1:4)=='norm')THEN
  DO i=1,oft_lagrange%ne
    IF(oft_lagrange%global%gbe(i))oft_xmhd_ops%v_bc_type(i)=2
  END DO
ELSE IF(vbc(1:4)=='tang')THEN
  DO i=1,oft_lagrange%ne
    IF(oft_lagrange%global%gbe(i))oft_xmhd_ops%v_bc_type(i)=3
  END DO
ELSE IF(vbc(1:3)=='xml')THEN
  IF(.NOT.xmhd_root_node%associated())CALL oft_abort('No xMHD node in XML file', 'xmhd_bc', __FILE__)
  CALL xml_get_element(xmhd_root_node,"vel_bc",bc_node,ierr)
  IF(ierr/=0)CALL oft_abort("Error locating velocity BC node in XML", "xmhd_bc", __FILE__)
  CALL xml_read_content(bc_node,bc_flag,iostat=ierr)
  IF((SIZE(bc_flag)<nbfs).OR.(ierr>0))CALL oft_abort("Error reading velocity BCs", "xmhd_bc", &
    __FILE__)
  ALLOCATE(vert_flag(mesh%np),edge_flag(mesh%ne),face_flag(mesh%nf),bc_tmp(oft_lagrange%ne))
  ! Loop over BC types (1->'all', 2->'norm', 3->'tang')
  DO k=3,1,-1
    vert_flag=.FALSE.
    edge_flag=.FALSE.
    face_flag=.FALSE.
    bc_tmp=.FALSE.
    DO i=1,mesh%nbf
      j = mesh%lbf(i)
      IF(mesh%bfs(i)<0)CYCLE
      IF(bc_flag(mesh%bfs(i))==k)THEN
        vert_flag(mesh%lf(:,j))=.TRUE.
        edge_flag(ABS(mesh%lfe(:,j)))=.TRUE.
        face_flag(j)=.TRUE.
      END IF
    END DO
    CALL fem_map_flag(oft_lagrange, vert_flag, edge_flag, face_flag, bc_tmp)
    bc_tmp = (oft_lagrange%global%gbe.AND.bc_tmp)
    DO i=1,oft_lagrange%ne
      IF(bc_tmp(i))oft_xmhd_ops%v_bc_type(i)=k
    END DO
  END DO
  DEALLOCATE(vert_flag,edge_flag,face_flag,bc_flag,bc_tmp)
ELSE
  CALL oft_abort('Invalid V Boundary Condition.','xmhd_bc',__FILE__)
END IF
!---Fix velocity at all nodes in solid regions
DO i=1,oft_lagrange%ne
  IF(oft_xmhd_ops%solid_node(i))oft_xmhd_ops%v_bc_type(i)=1
END DO
!---Zero the velocity components normal to the axis (y,z) on the axis of revolved
!   meshes (v_bc_type=-1); assumes rotation about x, as in the axis detection of
!   oft_lag_setup
DO i=1,oft_lagrange%ne
  IF((oft_lagrange%per_vmap(i)==3).AND.(oft_xmhd_ops%v_bc_type(i)==0))oft_xmhd_ops%v_bc_type(i)=-1
END DO
xmhd_vbcdir=xmhd_vbcdir.OR.ANY(oft_xmhd_ops%v_bc_type>1) ! Accumulate over levels (reset in xmhd_alloc_ops)
!------------------------------------------------------------------------------
! Apply boundary condition to n
!------------------------------------------------------------------------------
ALLOCATE(oft_xmhd_ops%n_bc(oft_lagrange%ne))
IF(xmhd_adv_den)THEN
  oft_xmhd_ops%n_bc=.FALSE.
  IF(nbc=='n')THEN
    !---Do nothing
  ELSE IF(nbc=='d')THEN
    oft_xmhd_ops%n_bc=oft_lagrange%global%gbe
  ELSE IF(nbc=='x')THEN
    IF(.NOT.xmhd_root_node%associated())CALL oft_abort('No xMHD node in XML file', 'xmhd_bc', __FILE__)
    CALL xml_get_element(xmhd_root_node,"den_bc",bc_node,ierr)
    IF(ierr/=0)CALL oft_abort("Error locating density BC node in XML", "xmhd_bc", __FILE__)
    CALL xml_read_content(bc_node,bc_flag,iostat=ierr)
    IF((SIZE(bc_flag)<nbfs).OR.(ierr>0))CALL oft_abort("Error reading density BCs", "xmhd_bc", &
      __FILE__)
    ALLOCATE(vert_flag(mesh%np),edge_flag(mesh%ne),face_flag(mesh%nf))
    vert_flag=.FALSE.
    edge_flag=.FALSE.
    face_flag=.FALSE.
    DO i=1,mesh%nbf
      j = mesh%lbf(i)
      IF(mesh%bfs(i)<0)CYCLE
      IF(bc_flag(mesh%bfs(i))==1)THEN ! Dirichlet on all components
        vert_flag(mesh%lf(:,j))=.TRUE.
        edge_flag(ABS(mesh%lfe(:,j)))=.TRUE.
        face_flag(j)=.TRUE.
      END IF
    END DO
    CALL fem_map_flag(oft_lagrange,vert_flag,edge_flag,face_flag,oft_xmhd_ops%n_bc)
    DEALLOCATE(vert_flag,edge_flag,face_flag,bc_flag)
    oft_xmhd_ops%n_bc = (oft_lagrange%global%gbe.AND.oft_xmhd_ops%n_bc)
  ELSE
    CALL oft_abort('Invalid N Boundary Condition.','xmhd_bc',__FILE__)
  END IF
  oft_xmhd_ops%n_bc=(oft_xmhd_ops%n_bc.OR.oft_xmhd_ops%solid_node)
ELSE
  oft_xmhd_ops%n_bc=.TRUE.
END IF
!------------------------------------------------------------------------------
! Apply boundary condition to T
!------------------------------------------------------------------------------
ALLOCATE(oft_xmhd_ops%t_bc(oft_lagrange%ne))
IF(xmhd_adv_temp)THEN
  oft_xmhd_ops%t_bc=.FALSE.
  IF(tbc=='n')THEN
    !---Do nothing
  ELSE IF(tbc=='d')THEN
    oft_xmhd_ops%t_bc=oft_lagrange%global%gbe
  ELSE IF(tbc=='x')THEN
    IF(.NOT.xmhd_root_node%associated())CALL oft_abort('No xMHD node in XML file', 'xmhd_bc', __FILE__)
    CALL xml_get_element(xmhd_root_node,"temp_bc",bc_node,ierr)
    IF(ierr/=0)CALL oft_abort("Error locating temperature BC node in XML", "xmhd_bc", __FILE__)
    CALL xml_read_content(bc_node,bc_flag,iostat=ierr)
    IF((SIZE(bc_flag)<nbfs).OR.(ierr>0))CALL oft_abort("Error reading temperature BCs", "xmhd_bc", &
      __FILE__)
    ALLOCATE(vert_flag(mesh%np),edge_flag(mesh%ne),face_flag(mesh%nf))
    vert_flag=.FALSE.
    edge_flag=.FALSE.
    face_flag=.FALSE.
    DO i=1,mesh%nbf
      j = mesh%lbf(i)
      IF(mesh%bfs(i)<0)CYCLE
      IF(bc_flag(mesh%bfs(i))==1)THEN ! Dirichlet on all components
        vert_flag(mesh%lf(:,j))=.TRUE.
        edge_flag(ABS(mesh%lfe(:,j)))=.TRUE.
        face_flag(j)=.TRUE.
      END IF
    END DO
    CALL fem_map_flag(oft_lagrange,vert_flag,edge_flag,face_flag,oft_xmhd_ops%t_bc)
    DEALLOCATE(vert_flag,edge_flag,face_flag,bc_flag)
    oft_xmhd_ops%t_bc = (oft_lagrange%global%gbe.AND.oft_xmhd_ops%t_bc)
  ELSE
    CALL oft_abort('Invalid T Boundary Condition.','xmhd_bc',__FILE__)
  END IF
  oft_xmhd_ops%t_bc=(oft_xmhd_ops%t_bc.OR.oft_xmhd_ops%solid_node)
ELSE
  oft_xmhd_ops%t_bc=.TRUE.
END IF
DEBUG_STACK_POP
end subroutine xmhd_set_bc
!------------------------------------------------------------------------------
!> Evaluate the transport shaping functions at a point
!!
!! Factors for functions that are not set are 1, so that multiplying by them is exact.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_shaping_eval(pt,shp)
REAL(r8), INTENT(in) :: pt(3) !< Physical position
REAL(r8), INTENT(out) :: shp(4) !< Shaping factors (`res_shaping`, `visc_shaping`, `diff_shaping`, `cond_shaping`)
shp=1.d0
IF(ASSOCIATED(res_shaping))shp(1)=res_shaping(pt)
IF(ASSOCIATED(visc_shaping))shp(2)=visc_shaping(pt)
IF(ASSOCIATED(diff_shaping))shp(3)=diff_shaping(pt)
IF(ASSOCIATED(cond_shaping))shp(4)=cond_shaping(pt)
END SUBROUTINE xmhd_shaping_eval
!------------------------------------------------------------------------------
!> Active test-function fluxes of the NL residual (see \ref xmhd_resid_qp)
!!
!! Entries 1-7 are the Lagrange fields (Vx, Vy, Vz, n, T, Te, n2), 8-9 the H(Curl) fields (B, J2)
!! and 10 the Grad(H^1) part of B. Fluxes that are not active are left zero by
!! \ref xmhd_resid_qp and must not be accumulated (eg. J2 only for `dt>0`, and only B in solid cells).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_resid_masks(dt,act_fluid,act_solid)
REAL(r8), INTENT(in) :: dt !< Time step (negative for diagnostics)
LOGICAL, INTENT(out) :: act_fluid(10) !< Active fluxes in fluid cells
LOGICAL, INTENT(out) :: act_solid(10) !< Active fluxes in solid cells
act_fluid=.FALSE.
act_fluid(1:3)=.TRUE.
act_fluid(4)=xmhd_adv_den
act_fluid(5)=xmhd_adv_temp
act_fluid(6)=xmhd_two_temp.AND.xmhd_adv_temp
act_fluid(7)=xmhd_adv_den.AND.(dt>0.d0).AND.(n2_ind>0)
act_fluid(8)=xmhd_adv_b
act_fluid(9)=xmhd_adv_b.AND.(dt>0.d0).AND.(j2_ind>0)
act_fluid(10)=xmhd_adv_b
act_solid=.FALSE.
act_solid(8)=xmhd_adv_b
act_solid(10)=xmhd_adv_b
END SUBROUTINE xmhd_resid_masks
!------------------------------------------------------------------------------
!> Pointwise physics of the xMHD NL residual at one quadrature point
!!
!! Maps the reconstructed fields at a quadrature point to the test-function fluxes of
!! every residual block. Shared by the direct-evaluation and quadrature-cache implementations
!! of \ref xmhd_errmatrix_apply, which differ only in how fields are reconstructed and how the
!! fluxes are contracted with the test functions:
!! - Lagrange field `k` (1-3: V, 4: n, 5: T, 6: Te, 7: n2): `res_j += phi_j*fl_v(k) + grad(phi_j).fl_g(:,k)`
!! - H(Curl) field `k` (1: B, 2: J2): `res_j += phi_j.fh_v(:,k) + curl(phi_j).fh_c(:,k)`
!! - Grad(H^1) part of B: `res_j += grad(phi_j).fg_g`
!!
!! All fluxes include the quadrature weight and Jacobian determinant (`det`). Only fluxes flagged
!! by \ref xmhd_resid_masks are set, all others are zero. Floors are applied to `u0` in place, and
!! the floor flags, negative volumes and (for `dt<0`) diagnostics are accumulated.
!!
!! The routine reads module settings only, uses no allocation and no type-bound calls, so it can be
!! called from any threaded loop.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_resid_qp(u0,np_prev,v_prev,jp_prev,pt,shp,det,dt,he,eta_cell,solid,back_step, &
  neg_src,nflag,diag_vals,neg_vols,fl_v,fl_g,fh_v,fh_c,fg_g,eta_ov,lam_q,gp_ext,has_p,do_diag,be_dt)
TYPE(xmhd_loc_values), INTENT(inout) :: u0 !< Fields from \ref xmhd_interp_unpack (floors applied on output)
REAL(r8), INTENT(in) :: np_prev !< Density at start of step, unscaled (used if `back_step`)
REAL(r8), INTENT(in) :: v_prev(3) !< Velocity at start of step, unscaled (used if `back_step` and upwinding)
REAL(r8), INTENT(in) :: jp_prev(3) !< Current density at start of step (used if `back_step`)
REAL(r8), INTENT(in) :: pt(3) !< Physical position (used for diagnostics, `dt<0`)
REAL(r8), INTENT(in) :: shp(4) !< Shaping factors from \ref xmhd_shaping_eval
REAL(r8), INTENT(in) :: det !< Jacobian determinant times quadrature weight
REAL(r8), INTENT(in) :: dt !< Time step (negative for diagnostics)
REAL(r8), INTENT(in) :: he !< Element size for upwinding
REAL(r8), INTENT(in) :: eta_cell !< Region resistivity factor of the cell
LOGICAL, INTENT(in) :: solid !< Cell is in a solid region
LOGICAL, INTENT(in) :: back_step !< Fields at the start of the step are available
REAL(r8), INTENT(in) :: neg_src(3) !< Floor sources of the cell (n, Ti, Te)
REAL(r8), INTENT(inout) :: nflag(3) !< Floor violation flags of the cell (n, Ti, Te)
REAL(r8), INTENT(inout) :: diag_vals(7) !< Diagnostic accumulators (`dt<0`)
REAL(r8), INTENT(inout) :: neg_vols(3) !< Negative volume accumulators (n, Ti, Te)
REAL(r8), INTENT(out) :: fl_v(7) !< Lagrange value fluxes
REAL(r8), INTENT(out) :: fl_g(3,7) !< Lagrange gradient fluxes
REAL(r8), INTENT(out) :: fh_v(3,2) !< H(Curl) value fluxes
REAL(r8), INTENT(out) :: fh_c(3,2) !< H(Curl) curl fluxes
REAL(r8), INTENT(out) :: fg_g(3) !< Grad(H^1) gradient flux
REAL(r8), OPTIONAL, INTENT(in) :: eta_ov !< Optional local resistivity override [m^2/s]
REAL(r8), OPTIONAL, INTENT(in) :: lam_q !< Optional local bootstrap drive mu0*lambda_bs [1/m]
REAL(r8), OPTIONAL, INTENT(in) :: gp_ext(3) !< Optional external pressure gradient [Pa/m]
LOGICAL, OPTIONAL, INTENT(in) :: has_p !< External pressure gradient active?
LOGICAL, OPTIONAL, INTENT(in) :: do_diag !< Force diagnostic accumulation (eg. BE RHS)?
REAL(r8), OPTIONAL, INTENT(in) :: be_dt !< Backward-Euler dt for defect-corrected stabilizers (SP-1b)
INTEGER(i4) :: j,ptind(2)
REAL(r8) :: mass_wt_b,mass_wt_v,stab_dt
REAL(r8) :: divv,bmag,bhat(3),vad(3),vad_mag,np0q,jp0q(3),floor_tmp(3),eta_curr,nu_tmp(2)
REAL(r8) :: diff_tmp,chi_temp(4),pt_r,uvec(3),umat(3,3),u,c1,ten1(3,3),ten2(3,3),ten3(3,3)
fl_v=0.d0; fl_g=0.d0; fh_v=0.d0; fh_c=0.d0; fg_g=0.d0
divv = u0%dV(1,1)+u0%dV(2,2)+u0%dV(3,3)
bmag = SQRT(SUM(u0%B**2)) + xmhd_B_eps
bhat = u0%B/bmag
!---Previous step fields if necessary
vad=u0%V; vad_mag = magnitude(vad)
np0q=u0%N; jp0q=u0%J
IF(back_step)THEN
  np0q = np_prev*den_scale
  IF(xmhd_upwind)THEN
    vad=v_prev*vel_scale; vad_mag = magnitude(vad)
  END IF
  jp0q = jp_prev
END IF
!---Handle floors
IF(u0%N<0.d0)neg_vols(1)=neg_vols(1)+det
IF(u0%Ti<0.d0)neg_vols(2)=neg_vols(2)+det
IF(u0%Te<0.d0)neg_vols(3)=neg_vols(3)+det
IF((den_floor>0.d0).AND.(u0%N<den_floor))nflag(1)=MAX(nflag(1),(den_floor-u0%N)/den_floor)
IF((temp_floor>0.d0).AND.(u0%Ti<temp_floor))nflag(2)=MAX(nflag(2),(temp_floor-u0%Ti)/temp_floor)
IF((temp_floor>0.d0).AND.(u0%Te<temp_floor))nflag(3)=MAX(nflag(3),(temp_floor-u0%Te)/temp_floor)
floor_tmp=(/u0%N,u0%Ti,u0%Te/)
IF(temp_floor>0.d0)u0%Ti=MAX(temp_floor,u0%Ti)
IF(temp_floor>0.d0)u0%Te=MAX(temp_floor,u0%Te)
IF(den_floor>0.d0)u0%N=MAX(den_floor,u0%N)
IF(den_floor>0.d0)np0q=MAX(den_floor,np0q)
!---Transport coefficients (if fixed)
IF(PRESENT(eta_ov))THEN
  IF(eta_ov>=0.d0)THEN
    eta_curr=MAX(eta_ov,MAX(eta,1.d-12))
  ELSE
    eta_curr=eta*eta_cell
  END IF
ELSE
  eta_curr=eta*eta_cell
END IF
eta_curr=eta_curr*shp(1)
nu_tmp(1) = nu_par
nu_tmp(2) = nu_visc
nu_tmp = nu_tmp*shp(2)
diff_tmp=d_dens*shp(3)
IF(xmhd_brag)THEN
  IF(xmhd_two_temp)THEN
    chi_temp(1:2) = brag_ion_transport(u0%N,u0%Ti,mu_ion,bmag)/u0%N
    chi_temp(3:4) = brag_elec_transport(u0%N,u0%Te,bmag)/u0%N
    chi_temp(3) = kappa_par(2)*chi_temp(3)
    chi_temp(4) = MAX(chi_perp_e_min, kappa_perp(2)*chi_temp(4))
  ELSE
    chi_temp(1:2)=brag_comb_transport(u0%N,u0%Ti,mu_ion,bmag)/u0%N
  END IF
  chi_temp(1)=kappa_par(1)*chi_temp(1)
  chi_temp(2)=kappa_perp(1)*chi_temp(2)
ELSE
  chi_temp(1)=kappa_par(1)*den_scale/u0%N
  chi_temp(2)=kappa_perp(1)*den_scale/u0%N
  chi_temp(3)=kappa_par(2)*den_scale/u0%N
  chi_temp(4)=kappa_perp(2)*den_scale/u0%N
END IF
chi_temp = chi_temp*shp(4)
!---Compute diagnostics
IF((dt<0.d0).OR.(PRESENT(do_diag).AND.do_diag))THEN
  ptind=(/1,2/)
  IF(xmhd_taxis==1)ptind(1)=3
  IF(xmhd_taxis==2)ptind(2)=3
  pt_r = MAX(1.d-10,SUM(pt(ptind)**2))
  diag_vals(1) = diag_vals(1) + SUM(u0%B**2)*det
  diag_vals(2) = diag_vals(2) + u0%N*SUM(u0%V**2)*det
  uvec=cross_product(pt,u0%B)
  diag_vals(3) = diag_vals(3) + uvec(xmhd_taxis)*det/pt_r
  uvec=cross_product(pt,u0%J)
  diag_vals(4) = diag_vals(4) + uvec(xmhd_taxis)*det/pt_r
  diag_vals(5) = diag_vals(5) + u0%N*det
  diag_vals(6) = diag_vals(6) + u0%Ti*det
  diag_vals(7) = diag_vals(7) + u0%Te*det
END IF
!------------------------------------------------------------------------------
! Compute F (u) for solid region
!------------------------------------------------------------------------------
IF(solid)THEN
  IF(xmhd_adv_b)THEN
    !---Eta J
    eta_curr=eta_cell*shp(1)
    mass_wt_b=1.d0
    IF(xmhd_pure_newton)mass_wt_b=xmhd_pure_newton_mass_b
    fh_c(:,1) = eta_curr*u0%J*dt*det
    fh_v(:,1) = mass_wt_b*u0%B*det
    fg_g = u0%B*det
  END IF
  RETURN
END IF
mass_wt_b=1.d0; mass_wt_v=1.d0
IF(xmhd_pure_newton)THEN
  mass_wt_b=xmhd_pure_newton_mass_b
  mass_wt_v=0.d0
END IF
stab_dt=ABS(dt)
IF(PRESENT(do_diag).AND.PRESENT(be_dt))THEN
  IF(do_diag)stab_dt=ABS(be_dt)
END IF
!------------------------------------------------------------------------------
! Compute F_bc (u)
!------------------------------------------------------------------------------
IF(xmhd_adv_b)THEN
  IF(eta_temp>0.d0)THEN
    IF(ASSOCIATED(res_profile))THEN
      eta_curr=eta*res_profile(u0%Te)
    ELSE
      eta_curr=eta*(eta_temp/u0%Te)**(3.d0/2.d0)
    END IF
    eta_curr = eta_curr*shp(1)
  END IF
  !---Eta (J - lam_mu * B) - VxB
  IF(PRESENT(lam_q))THEN
    uvec = eta_curr*(u0%J - lam_q*u0%B) + cross_product(u0%B,u0%V)
  ELSE
    uvec = eta_curr*u0%J + cross_product(u0%B,u0%V)
  END IF
  IF((dt>0.d0).OR.xmhd_diss_centered)THEN
    c1 = 1.d0
    IF(.NOT.xmhd_diss_centered)c1 = 2.d0
    uvec = uvec - eta_hyper*U0%J2c*c1
  END IF
  !---Hall (JxB - grad Pe)
  IF(xmhd_hall)THEN
    uvec = uvec + cross_product(u0%J,u0%B)/(mu0*u0%N*elec_charge) &
      - k_boltz*u0%Te*u0%dN/(u0%N*elec_charge)
  END IF
  uvec = uvec*dt
  !---Hall (dJ/dt)
  IF(xmhd_hall)THEN
    uvec = uvec + 0.5d0*u0%J*me_factor*elec_mass/(mu0*u0%N*elec_charge**2)
    IF(back_step)THEN
      uvec = uvec + 0.5d0*u0%J*me_factor*elec_mass/(mu0*np0q*elec_charge**2) &
        - 0.5d0*jp0q*me_factor*elec_mass/(mu0*u0%N*elec_charge**2)
    END IF
  END IF
  fh_c(:,1) = uvec*det
  fh_v(:,1) = mass_wt_b*u0%B*det
  !---Hyper-resistivity
  IF((dt>0.d0).AND.(j2_ind>0))THEN
    fh_v(:,2) = u0%J2*det
    fh_c(:,2) = u0%J*det
  END IF
!------------------------------------------------------------------------------
! Compute F_bg (u)
!------------------------------------------------------------------------------
  fg_g = u0%B*det
END IF ! Advance B
!------------------------------------------------------------------------------
! Compute F_v (u)
!------------------------------------------------------------------------------
uvec = 0.d0; umat = 0.d0
!---JxB
IF(xmhd_jcb)uvec = uvec - cross_product(u0%J,u0%B)/(u0%N*m_ion*mu0)
!---Background drag (SP-1a)
IF(xmhd_drag>0.d0)uvec = uvec + xmhd_drag*u0%V
!---Gravity
uvec(3) = uvec(3) + g_accel
!---Advection
IF(xmhd_advec)uvec = uvec + MATMUL(u0%V,u0%dV)
!---Pressure
IF(xmhd_adv_den)uvec = uvec + u0%dN*(u0%Ti+u0%Te)*k_boltz/(u0%N*m_ion)
IF(xmhd_adv_temp)uvec = uvec + (u0%dTi+u0%dTe)*k_boltz/m_ion
IF(PRESENT(has_p).AND.PRESENT(gp_ext))THEN
  IF(has_p)uvec = uvec + (gp_ext - DOT_PRODUCT(gp_ext,bhat)*bhat)/(u0%N*m_ion)
END IF
!---Viscosity
IF((dt>0.d0).OR.xmhd_diss_centered)THEN
  SELECT CASE(visc_itype)
    CASE(1)
      umat = nu_tmp(2)*u0%dV/(u0%N/den_scale)
    CASE(2)
      !--- Nabla(V) + (Nabla(V))^T
      umat = nu_tmp(2)*(u0%dV+TRANSPOSE(u0%dV))/(u0%N/den_scale)
      !--- - 2/3 I Div(V)
      u = 2.d0*nu_tmp(2)*divv/(3.d0*u0%N/den_scale)
      umat(1,1) = umat(1,1) - u
      umat(2,2) = umat(2,2) - u
      umat(3,3) = umat(3,3) - u
  END SELECT
  IF(nu_tmp(1)>0.d0)THEN
    !--- W = Nabla(V) + (Nabla(V))^T
    ten1 = (u0%dV+TRANSPOSE(u0%dV))
    !--- - 2/3 I Div(V)
    u = 2.d0*divv/3.d0
    ten1(1,1) = ten1(1,1) - u
    ten1(2,2) = ten1(2,2) - u
    ten1(3,3) = ten1(3,3) - u
    !--- b W b
    u = DOT_PRODUCT(bhat,MATMUL(ten1,bhat))
    !--- 3*bb - I
    DO j=1,3
      ten1(:,j) = 3.d0*bhat(j)*bhat
      ten1(j,j) = ten1(j,j) - 1.d0
    END DO
    umat = umat + 0.5d0*nu_tmp(1)*u*ten1*den_scale/u0%N
  END IF
  IF(nu_gyro>0.d0)THEN
    !--- W = Nabla(V) + (Nabla(V))^T
    ten3 = (u0%dV+TRANSPOSE(u0%dV))
    !--- - 2/3 I Div(V)
    u = 2.d0*divv/3.d0
    ten3(1,1) = ten3(1,1) - u
    ten3(2,2) = ten3(2,2) - u
    ten3(3,3) = ten3(3,3) - u
    !--- I + 3*bb
    DO j=1,3
      ten1(:,j) = 3.d0*bhat(j)*bhat
      ten1(j,j) = ten1(j,j) + 1.d0
    END DO
    !--- b x W (I + 3*bb) and transpose
    ten2 = MATMUL(ten1,ten3)
    ten1 = MATMUL(ten3,ten1)
    DO j=1,3
      ten1(:,j) = cross_product(bhat,ten1(:,j))
      ten2(j,:) = cross_product(ten2(j,:),bhat)
    END DO
    umat = umat - nu_gyro*u0%Ti*(ten1 - ten2)/(4.d0*bmag)
  END IF
  IF(.NOT.xmhd_diss_centered)umat = 2.d0*umat
  IF(xmhd_adv_den)uvec = uvec - MATMUL(u0%dN,umat)/u0%N
  !---Upwinding
  IF(xmhd_upwind.AND.xmhd_advec)THEN
    u = xmhd_upwind_weight(vad_mag,he,nu_tmp(2)*den_scale/u0%N)
    IF(.NOT.xmhd_diss_centered)u = 2.d0*u
    umat(:,1) = umat(:,1) + vad*u*DOT_PRODUCT(u0%V,u0%dV(:,1))
    umat(:,2) = umat(:,2) + vad*u*DOT_PRODUCT(u0%V,u0%dV(:,2))
    umat(:,3) = umat(:,3) + vad*u*DOT_PRODUCT(u0%V,u0%dV(:,3))
  END IF
END IF
!---Mass and scale (gradient flux of V_k is row k of TRANSPOSE(umat))
fl_g(:,1:3) = umat*dt*det
fl_v(1:3) = (uvec*dt + mass_wt_v*u0%V)*det
IF(xmhd_drag_stab>0.d0)fl_v(1:3) = fl_v(1:3) + (xmhd_drag_stab*stab_dt*det)*u0%V
IF(xmhd_nu_stab>0.d0)fl_g(:,1:3) = fl_g(:,1:3) + (xmhd_nu_stab*stab_dt*det)*u0%dV
!------------------------------------------------------------------------------
! Compute F_n (u)
!------------------------------------------------------------------------------
IF(xmhd_adv_den)THEN
  u = 0.d0; uvec = 0.d0
  !---Compression and advection
  u = u + DOT_PRODUCT(u0%V,u0%dN)
  u = u + u0%N*divv
  !---Density diffusion
  uvec = diff_tmp*u0%dN
  IF((dt>0.d0).OR.xmhd_diss_centered)THEN
    c1 = 1.d0
    IF(.NOT.xmhd_diss_centered)c1 = 2.d0
    uvec = uvec - c1*d2_dens*u0%dN2
  END IF
  !---Upwinding
  IF(xmhd_upwind)THEN
    c1 = xmhd_upwind_weight(vad_mag,he,diff_tmp)
    uvec = uvec + vad*c1*DOT_PRODUCT(u0%V,u0%dN)
  END IF
  IF(neg_src(1)>0.d0)u = u - neg_src(1)*den_floor/ABS(4.d0*dt)
  !---Mass and scale
  fl_g(:,4) = uvec*dt*det
  fl_v(4) = (u*dt + floor_tmp(1))*det
  !---Hyper-diffusivity
  IF((dt>0.d0).AND.(n2_ind>0))THEN
    fl_v(7) = u0%N2*det
    fl_g(:,7) = u0%dN*det
  END IF
END IF
!------------------------------------------------------------------------------
! Compute F_T (u)
!------------------------------------------------------------------------------
IF(xmhd_adv_temp)THEN
  u = 0.d0; uvec = 0.d0
  !---Viscous heating
  IF(xmhd_visc_heat)THEN
    c1 = m_ion*(temp_gamma-1.d0)/(k_boltz*u0%N/den_scale)
    IF(.NOT.xmhd_two_temp)c1=c1/(1.d0+te_factor)
    SELECT CASE(visc_itype)
      CASE(1)
        u = u - nu_tmp(2)*c1*SUM(SUM(u0%dV*u0%dV,DIM=1))
      CASE(2)
        !--- Nabla(V) + (Nabla(V))^T
        u = u - nu_tmp(2)*c1*SUM(SUM(u0%dV*(u0%dV + TRANSPOSE(u0%dV)),DIM=1))
        !--- - 2/3 I Div(V)
        u = u + 2.d0*nu_tmp(2)*c1*(divv**2)/3.d0
    END SELECT
    IF(nu_tmp(1)>0.d0)THEN
      !--- W = Nabla(V) + (Nabla(V))^T
      umat = u0%dV+TRANSPOSE(u0%dV)
      !--- - 2/3 I Div(V)
      umat(1,1) = umat(1,1)-2.d0*divv/3.d0
      umat(2,2) = umat(2,2)-2.d0*divv/3.d0
      umat(3,3) = umat(3,3)-2.d0*divv/3.d0
      !--- -Pi_par:Nabla(V) = (3/4) mu_par (b W b)^2
      u = u - 0.75d0*nu_tmp(1)*c1*DOT_PRODUCT(bhat,MATMUL(umat,bhat))**2
    END IF
    !--- Gyroviscosity does no work (Pi_gv:Nabla(V) = 0), so it has no heating term
  END IF
  !---Electron heat sources (Ohmic, Equilibration)
  IF(xmhd_two_temp)THEN
    IF(xmhd_therm_equil)u = u + (u0%Ti-u0%Te)/elec_ion_therm_rate(u0%Te,u0%N,mu_ion)
  ELSE
    IF(xmhd_ohmic)u = u &
      -eta_curr*DOT_PRODUCT(u0%J,u0%J)*(temp_gamma-1.d0)/((1.d0+te_factor)*mu0*u0%N*k_boltz)
  END IF
  !---Compression and advection
  u = u + DOT_PRODUCT(u0%V,u0%dTi)
  u = u + divv*u0%Ti*(temp_gamma-1.d0)
  !---Thermal conduction
  IF((dt>0.d0).OR.xmhd_diss_centered)THEN
    c1 = 1.d0
    IF(.NOT.xmhd_diss_centered)c1 = 2.d0
    uvec = uvec + ((chi_temp(1)-chi_temp(2))*bhat*DOT_PRODUCT(bhat,u0%dTi) &
      + chi_temp(2)*u0%dTi)*(temp_gamma-1.d0)*c1
    u = u - ((chi_temp(1)-chi_temp(2))*DOT_PRODUCT(u0%dN,bhat)*DOT_PRODUCT(bhat,u0%dTi) &
      + chi_temp(2)*DOT_PRODUCT(u0%dN,u0%dTi))*(temp_gamma-1.d0)*c1/u0%N
    !---Upwinding
    IF(xmhd_upwind)THEN
      c1 = xmhd_upwind_weight(vad_mag,he,chi_temp(2)*(temp_gamma-1.d0))
      IF(.NOT.xmhd_diss_centered)c1 = 2.d0*c1
      uvec = uvec + vad*c1*DOT_PRODUCT(u0%V,u0%dTi)
    END IF
  END IF
  IF(neg_src(2)>0.d0)u = u - neg_src(2)*temp_floor/ABS(4.d0*dt)
  !---Mass and scale
  fl_g(:,5) = uvec*dt*det
  fl_v(5) = (u*dt + floor_tmp(2))*det
END IF
!------------------------------------------------------------------------------
! Compute F_Te (u)
!------------------------------------------------------------------------------
IF(xmhd_two_temp.AND.xmhd_adv_temp)THEN
  u = 0.d0; uvec = 0.d0
  !---Collisional Heating
  IF(xmhd_therm_equil)u = u - (u0%Ti-u0%Te)/elec_ion_therm_rate(u0%Te,u0%N,mu_ion)
  !---Ohmic heating
  IF(xmhd_ohmic)u = u - eta_curr*DOT_PRODUCT(u0%J,u0%J)*(temp_gamma-1.d0)/(mu0*u0%N*k_boltz)
  !---Compression and advection
  u = u + DOT_PRODUCT(u0%V-u0%J/(mu0*u0%N*elec_charge),u0%dTe)
  u = u + (divv+DOT_PRODUCT(u0%J,u0%dN)/(mu0*elec_charge*u0%N**2))*u0%Te*(temp_gamma-1.d0)
  !---Thermal conduction
  IF((dt>0.d0).OR.xmhd_diss_centered)THEN
    c1 = 1.d0
    IF(.NOT.xmhd_diss_centered)c1 = 2.d0
    uvec = uvec + ((chi_temp(3)-chi_temp(4))*bhat*DOT_PRODUCT(bhat,u0%dTe) &
      + chi_temp(4)*u0%dTe)*(temp_gamma-1.d0)*c1
    u = u - ((chi_temp(3)-chi_temp(4))*DOT_PRODUCT(u0%dN,bhat)*DOT_PRODUCT(bhat,u0%dTe) &
      + chi_temp(4)*DOT_PRODUCT(u0%dN,u0%dTe))*(temp_gamma-1.d0)*c1/u0%N
    !---Upwinding
    IF(xmhd_upwind)THEN
      IF(back_step)THEN
        vad = vad-jp0q/(mu0*np0q*elec_charge)
      ELSE
        vad = vad-u0%J/(mu0*u0%N*elec_charge)
      END IF
      vad_mag = magnitude(vad)
      c1 = xmhd_upwind_weight(vad_mag,he,chi_temp(4)*(temp_gamma-1.d0))
      IF(.NOT.xmhd_diss_centered)c1 = 2.d0*c1
      uvec = uvec + vad*c1*DOT_PRODUCT(u0%V-u0%J/(mu0*u0%N*elec_charge),u0%dTe)
    END IF
  END IF
  IF(neg_src(3)>0.d0)u = u - neg_src(3)*temp_floor/ABS(4.d0*dt)
  !---Mass and scale
  fl_g(:,6) = uvec*dt*det
  fl_v(6) = (u*dt + floor_tmp(3))*det
END IF
END SUBROUTINE xmhd_resid_qp
!------------------------------------------------------------------------------
!> Cell loop of the xMHD NL residual using the quadrature-point cache
!!
!! Equivalent to the direct-evaluation loop in \ref xmhd_errmatrix_apply, with the work
!! restructured per cell:
!! 1. gather the local DOF coefficients of all fields (current state, and the previous step
!!    fields if `back_step`);
!! 2. reconstruct all fields at all quadrature points with the cell-batched kernels
!!    (\ref fem_quad_cache::fem_qcache_interp_cell "fem_qcache_interp_cell"): Lagrange values and
!!    gradients of all Lagrange fields at once, Grad(H^1) gradients, H(Curl) values and curls;
!! 3. evaluate the pointwise physics (\ref xmhd_resid_qp) at every quadrature point into flux
!!    arrays (including the quadrature weight and Jacobian determinant);
!! 4. contract the fluxes with the test functions
!!    (\ref fem_quad_cache::fem_qcache_accum_cell "fem_qcache_accum_cell") and scatter the
!!    local residuals as the direct loop does.
!!
!! Fields are packed exactly as in \ref xmhd_interp_apply and unpacked with
!! \ref xmhd_interp_unpack, so all scalings and conventions (eg. `dV(:,k)=grad(V_k)`) are shared.
!! Per-thread work arrays are allocated once; the cell loop has no allocation and no type-bound
!! calls, except `mesh%%log2phys` for diagnostics (`dt<0`) when physical points are not cached.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_resid_qcache(qc,dt,fint,back_step,npin,vpin,jpin,act_fluid,act_solid,need_pt, &
  bcout,bgout,vout,nout,tout,teout,j2out,n2out,diag_vals,neg_vols,p_loc,lam_loc,eta_loc,be_rhs, &
  si_ref,ref_int,bref_lag_ptr,be_dt)
TYPE(xmhd_qcache_data), INTENT(in) :: qc !< Quadrature-point cache for the current level
REAL(r8), INTENT(in) :: dt !< Time step (negative for diagnostics)
TYPE(xmhd_interp), INTENT(in) :: fint !< Interpolator holding the local values of the source field
LOGICAL, INTENT(in) :: back_step !< Previous step fields are present?
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: npin(:) !< Previous step density (local)
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: vpin(:,:) !< Previous step velocity (local, unpacked; if upwinding)
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: jpin(:) !< Previous step H(Curl) part of B (local)
LOGICAL, INTENT(in) :: act_fluid(10) !< Active fluxes in fluid cells (\ref xmhd_resid_masks)
LOGICAL, INTENT(in) :: act_solid(10) !< Active fluxes in solid cells (\ref xmhd_resid_masks)
LOGICAL, INTENT(in) :: need_pt !< Physical points needed (shaping or diagnostics)?
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: bcout(:) !< Result, H(Curl) part of B (local)
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: bgout(:) !< Result, Grad(H^1) part of B (local)
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: vout(:,:) !< Result, velocity (local, unpacked)
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: nout(:) !< Result, density (local)
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: tout(:) !< Result, temperature (local)
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: teout(:) !< Result, electron temperature (local, if present)
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: j2out(:) !< Result, hyper-resistivity field (local, if present)
REAL(r8), CONTIGUOUS, POINTER, INTENT(in) :: n2out(:) !< Result, hyper-diffusivity field (local, if present)
REAL(r8), INTENT(inout) :: diag_vals(7) !< Diagnostic accumulators (`dt<0`)
REAL(r8), INTENT(inout) :: neg_vols(3) !< Negative volume accumulators
REAL(r8), POINTER, OPTIONAL, INTENT(in) :: p_loc(:) !< Optional prescribed pressure field (local)
REAL(r8), POINTER, OPTIONAL, INTENT(in) :: lam_loc(:) !< Optional bootstrap drive field (local)
REAL(r8), POINTER, OPTIONAL, INTENT(in) :: eta_loc(:) !< Optional resistivity field (local)
LOGICAL, OPTIONAL, INTENT(in) :: be_rhs !< Backward Euler RHS evaluation (diagnostics active)?
LOGICAL, OPTIONAL, INTENT(in) :: si_ref !< Frozen semi-implicit reference state active?
TYPE(xmhd_interp), OPTIONAL, INTENT(in) :: ref_int !< Semi-implicit reference interpolator
REAL(r8), POINTER, OPTIONAL, INTENT(in) :: bref_lag_ptr(:,:) !< Projected reference B in Lagrange [ne,3]
REAL(r8), OPTIONAL, INTENT(in) :: be_dt !< Backward Euler time step for SI reference on RHS
INTEGER(i4) :: i,ii,ip,jr,k,f,m,g,nql,nqh,nqc,nqp,nlf,nlin,nhv,nhc,nhg,kte,kn2,kp,klam,keta,knp,kvp,kjp,nla,nha,wsize
INTEGER(i4) :: kdb,krn,krt,krte,krbc,krbg
INTEGER(i4) :: nla_fluid,lag_slot(7)
REAL(r8) :: vals(40),vals_ref(40),np_prev,v_prev(3),jp_prev(3),det,shp(4),fl_v(7),fl_g(3,7),fh_v(3,2),fh_c(3,2),fg_g(3)
REAL(r8) :: eta_ov,lam_q,gp_ext(3),si_ca,si_cs,si_gp0,si_dp0(3),dB0_si(3,3),si_fvec(3),si_fmat(3,3),si_dt_eff,si_loc
LOGICAL :: do_diag,has_p,has_lam,has_eta,do_si,has_siref,has_bref
REAL(r8), ALLOCATABLE, DIMENSION(:) :: work
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: lc,hcc,hgc,rl,rc,rg,cpt,cshp
REAL(r8), ALLOCATABLE, DIMENSION(:,:,:) :: lval,lgrd,hgv,hcv,hcj,lfv,lfg,hfv,hfc,gfg
LOGICAL :: act(10),shaping
TYPE(xmhd_loc_values) :: u0,uref
DEBUG_STACK_PUSH
nql=qc%lag%nce; nqh=qc%hgrad%nce; nqc=qc%hcurl%nce; nqp=qc%geom%nqp
shaping=xmhd_shaping_active()
do_diag=.FALSE.; IF(PRESENT(be_rhs))do_diag=be_rhs
has_p=.FALSE.; IF(PRESENT(p_loc))has_p=ASSOCIATED(p_loc)
has_lam=.FALSE.; IF(PRESENT(lam_loc))has_lam=ASSOCIATED(lam_loc)
has_eta=.FALSE.; IF(PRESENT(eta_loc))has_eta=ASSOCIATED(eta_loc)
do_si=(.NOT.xmhd_si_pre_only).AND.((xmhd_si>0.d0).OR.(xmhd_si_sound>0.d0))
has_siref=.FALSE.; IF(PRESENT(si_ref))has_siref=do_si.AND.si_ref
has_bref=.FALSE.; IF(PRESENT(bref_lag_ptr))has_bref=do_si.AND.ASSOCIATED(bref_lag_ptr)
!---Lagrange interpolation fields: V(3), n, T, [Te], [n2], [p], [bref(3)], [n_ref, T_ref, Te_ref] (grad needed),
!---then [lam], [eta], [n_prev], [V_prev(3)] (val only)
nlf=5; kte=0; kn2=0; kp=0; kdb=0; krn=0; krt=0; krte=0
IF(xmhd_two_temp)THEN
  nlf=nlf+1; kte=nlf
END IF
IF(n2_ind>0)THEN
  nlf=nlf+1; kn2=nlf
END IF
IF(has_p)THEN
  nlf=nlf+1; kp=nlf
END IF
IF(has_bref)THEN
  kdb=nlf+1; nlf=nlf+3
END IF
IF(has_siref)THEN
  nlf=nlf+1; krn=nlf
  nlf=nlf+1; krt=nlf
  IF(xmhd_two_temp)THEN
    nlf=nlf+1; krte=nlf
  END IF
END IF
nlin=nlf; klam=0; keta=0; knp=0; kvp=0
IF(has_lam)THEN
  nlin=nlin+1; klam=nlin
END IF
IF(has_eta)THEN
  nlin=nlin+1; keta=nlin
END IF
IF(back_step)THEN
  nlin=nlin+1; knp=nlin
  IF(xmhd_upwind)THEN
    kvp=nlin+1; nlin=nlin+3
  END IF
END IF
!---H(Curl) interpolation fields: B, [J2], [B_ref] (values and curls), then [B_prev] (curls only)
nhv=1; krbc=0
IF(j2_ind>0)nhv=2
IF(has_siref)THEN
  nhv=nhv+1; krbc=nhv
END IF
nhc=nhv; kjp=0
IF(back_step)THEN
  nhc=nhc+1; kjp=nhc
END IF
!---H(Grad) interpolation fields: Bg, [Bg_ref]
nhg=1; krbg=0
IF(has_siref)THEN
  nhg=2; krbg=2
END IF
!---Active Lagrange fluxes in fluid cells (kernel slots: Vx, Vy, Vz, n, T, Te, n2)
nla_fluid=0
DO k=1,7
  IF(act_fluid(k))THEN
    nla_fluid=nla_fluid+1
    lag_slot(nla_fluid)=k
  END IF
END DO
wsize=MAX(fem_qcache_work_size(qc%lag,MAX(nlin,7)),fem_qcache_work_size(qc%hcurl,MAX(nhc,2)), &
  fem_qcache_work_size(qc%hgrad,nhg))
!$omp parallel private(i,ii,jr,k,f,m,g,nla,nha,vals,vals_ref,np_prev,v_prev,jp_prev,det,shp,fl_v,fl_g,fh_v,fh_c, &
!$omp fg_g,eta_ov,lam_q,gp_ext,si_ca,si_cs,si_gp0,si_dp0,dB0_si,si_fvec,si_fmat,si_dt_eff,si_loc, &
!$omp work,lc,hcc,hgc,rl,rc,rg,cpt,cshp,lval,lgrd,hgv,hcv,hcj,lfv,lfg,hfv,hfc,gfg,act,u0,uref) &
!$omp reduction(+:neg_vols) reduction(+:diag_vals)
ALLOCATE(work(wsize))
ALLOCATE(lc(nql,nlin),hcc(nqc,nhc),hgc(nqh,nhg))
ALLOCATE(lval(1,nqp,nlin),lgrd(3,nqp,nlf),hgv(3,nqp,nhg),hcv(3,nqp,nhv),hcj(3,nqp,nhc))
ALLOCATE(lfv(1,nqp,7),lfg(3,nqp,7),hfv(3,nqp,2),hfc(3,nqp,2),gfg(3,nqp,1))
ALLOCATE(rl(nql,7),rc(nqc,2),rg(nqh,1))
ALLOCATE(cpt(3,nqp),cshp(4,nqp))
cpt=0.d0; cshp=1.d0
np_prev=0.d0; v_prev=0.d0; jp_prev=0.d0
!$omp do schedule(static)
DO ip=1,mesh%nparts
DO ii=1,mesh%tloc_c(ip)%n
  i=mesh%tloc_c(ip)%v(ii)
  IF(xmhd_cell_solid(i))THEN
    act=act_solid
    nla=0
  ELSE
    act=act_fluid
    nla=nla_fluid
  END IF
  nha=COUNT(act(8:9))
!------------------------------------------------------------------------------
! Gather local coefficients
!------------------------------------------------------------------------------
  DO jr=1,nql
    k=qc%dofs_lag(jr,i)
    lc(jr,1:5)=fint%lf_loc(k,1:5)
    IF(kte>0)lc(jr,kte)=fint%Te_loc(k)
    IF(kn2>0)lc(jr,kn2)=fint%N2_loc(k)
    IF(kp>0)lc(jr,kp)=p_loc(k)
    IF(kdb>0)lc(jr,kdb:kdb+2)=bref_lag_ptr(k,1:3)
    IF(krn>0)THEN
      lc(jr,krn)=ref_int%lf_loc(k,4)
      lc(jr,krt)=ref_int%lf_loc(k,5)
      IF(krte>0)lc(jr,krte)=ref_int%Te_loc(k)
    END IF
    IF(klam>0)lc(jr,klam)=lam_loc(k)
    IF(keta>0)lc(jr,keta)=eta_loc(k)
    IF(knp>0)lc(jr,knp)=npin(k)
    IF(kvp>0)lc(jr,kvp:kvp+2)=vpin(k,1:3)
  END DO
  DO jr=1,nqc
    k=qc%dofs_hcurl(jr,i)
    hcc(jr,1)=fint%bcurl_loc(k)
    IF(j2_ind>0)hcc(jr,2)=fint%J2_loc(k)
    IF(krbc>0)hcc(jr,krbc)=ref_int%bcurl_loc(k)
    IF(kjp>0)hcc(jr,kjp)=jpin(k)
  END DO
  DO jr=1,nqh
    k=qc%dofs_hgrad(jr,i)
    hgc(jr,1)=fint%bgrad_loc(k)
    IF(krbg>0)hgc(jr,krbg)=ref_int%bgrad_loc(k)
  END DO
!------------------------------------------------------------------------------
! Reconstruct fields at all quadrature points
!------------------------------------------------------------------------------
  CALL fem_qcache_interp_cell_both(qc%lag,i,lc(:,1:nlf),nlf,lval(:,:,1:nlf),lgrd,work)
  IF(nlin>nlf)CALL fem_qcache_interp_cell(qc%lag,qcache_val,i,lc(:,nlf+1:nlin),nlin-nlf,lval(:,:,nlf+1:nlin),work)
  CALL fem_qcache_interp_cell(qc%hgrad,qcache_grad,i,hgc,nhg,hgv,work)
  CALL fem_qcache_interp_cell_both(qc%hcurl,i,hcc(:,1:nhv),nhv,hcv,hcj(:,:,1:nhv),work)
  IF(nhc>nhv)CALL fem_qcache_interp_cell(qc%hcurl,qcache_curl,i,hcc(:,nhv+1:nhc),nhc-nhv,hcj(:,:,nhv+1:nhc),work)
  !---Physical points and shaping factors
  IF(need_pt)THEN
    IF(ASSOCIATED(qc%geom%pt))THEN
      cpt=qc%geom%pt(:,:,i)
    ELSE
      DO m=1,nqp
        cpt(:,m)=mesh%log2phys(i,qc%geom%pts(:,m))
      END DO
    END IF
  END IF
  IF(shaping)THEN
    DO m=1,nqp
      CALL xmhd_shaping_eval(cpt(:,m),cshp(:,m))
    END DO
  END IF
!------------------------------------------------------------------------------
! Pointwise physics
!------------------------------------------------------------------------------
  DO m=1,nqp
    !---Pack as in xmhd_interp_apply
    vals(1:5)=lval(1,m,1:5)
    vals(6:8)=lgrd(:,m,1)
    vals(9:11)=lgrd(:,m,2)
    vals(12:14)=lgrd(:,m,3)
    vals(15:17)=lgrd(:,m,4)
    vals(18:20)=lgrd(:,m,5)
    vals(21:23)=hgv(:,m,1)+hcv(:,m,1)
    vals(24:26)=hcj(:,m,1)
    IF(kte>0)THEN
      vals(27)=lval(1,m,kte)
      vals(28:30)=lgrd(:,m,kte)
    END IF
    IF(kn2>0)THEN
      vals(31)=lval(1,m,kn2)
      vals(32:34)=lgrd(:,m,kn2)
    END IF
    IF(j2_ind>0)THEN
      vals(35:37)=hcv(:,m,2)
      vals(38:40)=hcj(:,m,2)
    END IF
    CALL xmhd_interp_unpack(vals,u0)
    IF(back_step)THEN
      np_prev=lval(1,m,knp)
      IF(kvp>0)v_prev=lval(1,m,kvp:kvp+2)
      jp_prev=hcj(:,m,kjp)
    END IF
    g=qc%geom%goff(i)+(m-1)*qc%geom%gstride(i)
    det=qc%geom%det(g)*qc%geom%wts(m)
    eta_ov=-1.d0; lam_q=0.d0; gp_ext=0.d0
    IF(keta>0)eta_ov=lval(1,m,keta)
    IF(klam>0)lam_q=lval(1,m,klam)
    IF(kp>0)gp_ext=lgrd(:,m,kp)
    CALL xmhd_resid_qp(u0,np_prev,v_prev,jp_prev,cpt(:,m),cshp(:,m),det,dt,qc%he(i),eta_reg(mesh%reg(i)), &
      xmhd_cell_solid(i),back_step,neg_source(:,i),neg_flag(:,i),diag_vals,neg_vols,fl_v,fl_g,fh_v,fh_c,fg_g, &
      eta_ov,lam_q,gp_ext,has_p,do_diag,be_dt)
    !---Semi-implicit increment term s*dt^2*W_ref(V)
    IF(do_si.AND.act(1).AND.(.NOT.xmhd_cell_solid(i)))THEN
      IF(has_siref)THEN
        vals_ref=0.d0
        vals_ref(4)=lval(1,m,krn)
        vals_ref(5)=lval(1,m,krt)
        vals_ref(15:17)=lgrd(:,m,krn)
        vals_ref(18:20)=lgrd(:,m,krt)
        vals_ref(21:23)=hgv(:,m,krbg)+hcv(:,m,krbc)
        vals_ref(24:26)=hcj(:,m,krbc)
        IF(krte>0)THEN
          vals_ref(27)=lval(1,m,krte)
          vals_ref(28:30)=lgrd(:,m,krte)
        END IF
        CALL xmhd_interp_unpack(vals_ref,uref)
        IF(den_floor>0.d0)uref%N=MAX(den_floor,uref%N)
        IF(temp_floor>0.d0)THEN
          uref%Ti=MAX(temp_floor,uref%Ti)
          uref%Te=MAX(temp_floor,uref%Te)
        END IF
      ELSE
        uref=u0
      END IF
      si_dt_eff=ABS(dt)
      IF(do_diag.AND.PRESENT(be_dt))si_dt_eff=ABS(be_dt)
      si_loc=xmhd_si
      IF(xmhd_si_sol_scale.AND.has_eta)si_loc=xmhd_si*MIN(1.0_r8,eta/MAX(eta_ov,MAX(eta,1.0d-12)))
      CALL xmhd_si_coeffs(uref%N,uref%Ti,uref%Te,uref%dN,uref%dTi,uref%dTe,xmhd_jcb,xmhd_adv_b, &
        xmhd_adv_den,xmhd_adv_temp,m_ion,temp_gamma,k_boltz,si_dt_eff,det, &
        si_loc,xmhd_si_sound,si_ca,si_cs,si_gp0,si_dp0)
      IF((si_ca>0.d0).AND.(kdb>0))THEN
        dB0_si(:,1)=lgrd(:,m,kdb)
        dB0_si(:,2)=lgrd(:,m,kdb+1)
        dB0_si(:,3)=lgrd(:,m,kdb+2)
      ELSE
        dB0_si=0.d0
      END IF
      CALL xmhd_si_flux(u0%V,u0%dV,uref%B,dB0_si,uref%J,si_ca,si_cs,si_gp0,si_dp0, &
        xmhd_si_full,si_fvec,si_fmat)
      fl_v(1:3)=fl_v(1:3)+si_fvec
      fl_g(:,1:3)=fl_g(:,1:3)+si_fmat
    END IF
    !---Store active fluxes
    DO f=1,nla
      lfv(1,m,f)=fl_v(lag_slot(f))
      lfg(:,m,f)=fl_g(:,lag_slot(f))
    END DO
    DO f=1,nha
      hfv(:,m,f)=fh_v(:,f)
      hfc(:,m,f)=fh_c(:,f)
    END DO
    gfg(:,m,1)=fg_g
  END DO
!------------------------------------------------------------------------------
! Test-function contractions
!------------------------------------------------------------------------------
  IF(nla>0)THEN
    rl(:,1:nla)=0.d0
    CALL fem_qcache_accum_cell_both(qc%lag,i,lfv(:,:,1:nla),lfg(:,:,1:nla),nla,rl(:,1:nla),work)
    IF(v_sub_active.AND.act(1).AND.(dt>0.d0))CALL xmhd_v_subgrid_resid(i,dt,lc(:,1:3),rl(:,1:3))
  END IF
  IF(nha>0)THEN
    rc(:,1:nha)=0.d0
    CALL fem_qcache_accum_cell_both(qc%hcurl,i,hfv(:,:,1:nha),hfc(:,:,1:nha),nha,rc(:,1:nha),work)
  END IF
  IF(act(10))THEN
    rg=0.d0
    CALL fem_qcache_accum_cell(qc%hgrad,qcache_grad,i,gfg,1,rg,work)
  END IF
!------------------------------------------------------------------------------
! Add local contributions (atomics only on thread-partition boundaries)
!------------------------------------------------------------------------------
  IF(act(8))CALL xmhd_scatter_add(bcout,qc%dofs_hcurl(:,i),rc(:,1),qc%geom%cell_shared(i))
  IF(act(9))CALL xmhd_scatter_add(j2out,qc%dofs_hcurl(:,i),rc(:,2),qc%geom%cell_shared(i),j2_scale)
  IF(act(10))CALL xmhd_scatter_add(bgout,qc%dofs_hgrad(:,i),rg(:,1),qc%geom%cell_shared(i))
  DO f=1,nla
    SELECT CASE(lag_slot(f))
    CASE(1,2,3)
      CALL xmhd_scatter_add(vout(:,lag_slot(f)),qc%dofs_lag(:,i),rl(:,f),qc%geom%cell_shared(i),vel_scale)
    CASE(4)
      CALL xmhd_scatter_add(nout,qc%dofs_lag(:,i),rl(:,f),qc%geom%cell_shared(i),den_scale)
    CASE(5)
      CALL xmhd_scatter_add(tout,qc%dofs_lag(:,i),rl(:,f),qc%geom%cell_shared(i),temp_scale)
    CASE(6)
      CALL xmhd_scatter_add(teout,qc%dofs_lag(:,i),rl(:,f),qc%geom%cell_shared(i),temp_scale)
    CASE(7)
      CALL xmhd_scatter_add(n2out,qc%dofs_lag(:,i),rl(:,f),qc%geom%cell_shared(i),n2_scale)
    END SELECT
  END DO
END DO
END DO
DEALLOCATE(work,lc,hcc,hgc,lval,lgrd,hgv,hcv,hcj,lfv,lfg,hfv,hfc,gfg,rl,rc,rg,cpt,cshp)
!$omp end parallel
DEBUG_STACK_POP
END SUBROUTINE xmhd_resid_qcache
!------------------------------------------------------------------------------
!> Build the quadrature-point cache of the NL residual and Jacobian for the current (finest) FE level
!!
!! Uses the FE spaces, mesh and quadrature rule that are current (as set by
!! \ref xmhd_set_level) and stores the cache in `ops%%qc` (replacing any existing one). Physical
!! quadrature points are stored only when a shaping function is set. Must not be called from
!! inside an OpenMP parallel region.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_qcache_setup(ops)
TYPE(xmhd_ops), INTENT(inout) :: ops !< Operator container of the current level
INTEGER(i4) :: i
TYPE(xmhd_qcache_data), POINTER :: qc
TYPE(oft_timer) :: mytimer
DEBUG_STACK_PUSH
CALL mytimer%tick
!---Caches of coarse polynomial levels share this level's geometry: free them first
IF(ASSOCIATED(oft_xmhd_ops_ML))THEN
  DO i=1,SIZE(oft_xmhd_ops_ML)
    IF(.NOT.ASSOCIATED(oft_xmhd_ops_ML(i)%qc))CYCLE
    IF((.NOT.oft_xmhd_ops_ML(i)%qc%own_geom).OR.ASSOCIATED(oft_xmhd_ops_ML(i)%qc%rec)) &
      CALL xmhd_qcache_delete(oft_xmhd_ops_ML(i))
  END DO
END IF
CALL xmhd_qcache_delete(ops)
ALLOCATE(ops%qc)
qc=>ops%qc
ALLOCATE(qc%geom)
qc%own_geom=.TRUE.
CALL qc%geom%setup(mesh,oft_hcurl%quad,store_pts=xmhd_shaping_active(),store_shared=.TRUE.)
CALL qc%lag%setup(oft_lagrange,qc%geom,need_val=.TRUE.,need_grad=.TRUE.)
CALL qc%hgrad%setup(oft_hgrad,qc%geom,need_grad=.TRUE.)
CALL qc%hcurl%setup(oft_hcurl,qc%geom,need_val=.TRUE.,need_curl=.TRUE.)
ALLOCATE(qc%dofs_lag(oft_lagrange%nce,mesh%nc),qc%dofs_hgrad(oft_hgrad%nce,mesh%nc))
ALLOCATE(qc%dofs_hcurl(oft_hcurl%nce,mesh%nc),qc%he(mesh%nc))
!$omp parallel do
DO i=1,mesh%nc
  CALL oft_lagrange%ncdofs(i,qc%dofs_lag(:,i))
  CALL oft_hgrad%ncdofs(i,qc%dofs_hgrad(:,i))
  CALL oft_hcurl%ncdofs(i,qc%dofs_hcurl(:,i))
  qc%he(i)=xmhd_elem_size(i)
END DO
qc%lag_fe=>oft_lagrange
qc%hgrad_fe=>oft_hgrad
qc%hcurl_fe=>oft_hcurl
qc%mem=qc%geom%mem()+qc%lag%mem()+qc%hgrad%mem()+qc%hcurl%mem() &
  + 4_i8*(SIZE(qc%dofs_lag,KIND=i8)+SIZE(qc%dofs_hgrad,KIND=i8)+SIZE(qc%dofs_hcurl,KIND=i8)) &
  + 8_i8*SIZE(qc%he,KIND=i8)
qc%setup_time=mytimer%tock()
IF(oft_debug_print(1))THEN
  WRITE(*,'(2X,A,F10.4,A,F12.3,A)')'xMHD quadrature cache: setup ', &
    qc%setup_time,' s, ',REAL(qc%mem,8)/1.d6,' MB (rank 0)'
END IF
DEBUG_STACK_POP
END SUBROUTINE xmhd_qcache_setup
!------------------------------------------------------------------------------
!> Build the quadrature-point cache of the Jacobian for a coarse polynomial level
!!
!! Coarse polynomial levels live on the finest mesh and their Jacobian uses the finest level's quadrature
!! rule (see \ref xmhd_build_ops), so the cache holds the current level's FE spaces on the geometry of
!! the finest level's cache `fqc` (shared, not copied). The quadrature order is not changed. Must not be
!! called from inside an OpenMP parallel region.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jcache_setup(ops,fqc)
TYPE(xmhd_ops), INTENT(inout) :: ops !< Operator container of the current (coarse) level
TYPE(xmhd_qcache_data), POINTER, INTENT(in) :: fqc !< Cache of the finest level
INTEGER(i4) :: i
TYPE(xmhd_qcache_data), POINTER :: qc
TYPE(oft_timer) :: mytimer
DEBUG_STACK_PUSH
CALL mytimer%tick
CALL xmhd_qcache_delete(ops)
ALLOCATE(ops%qc)
qc=>ops%qc
IF(xmhd_coarse_quad)THEN
  !---Experimental: own quadrature rule, with the finest-level spaces on it for field reconstruction
  ALLOCATE(qc%geom)
  qc%own_geom=.TRUE.
  CALL qc%geom%setup(mesh,oft_hcurl%quad,store_pts=xmhd_shaping_active(),store_shared=.TRUE.)
  ALLOCATE(qc%rec)
  qc%rec%geom=>qc%geom
  qc%rec%own_geom=.FALSE.
  qc%rec%lag_fe=>fqc%lag_fe
  qc%rec%hgrad_fe=>fqc%hgrad_fe
  qc%rec%hcurl_fe=>fqc%hcurl_fe
  CALL qc%rec%lag%setup(fqc%lag_fe,qc%geom,need_val=.TRUE.,need_grad=.TRUE.)
  CALL qc%rec%hgrad%setup(fqc%hgrad_fe,qc%geom,need_grad=.TRUE.)
  CALL qc%rec%hcurl%setup(fqc%hcurl_fe,qc%geom,need_val=.TRUE.,need_curl=.TRUE.)
  qc%rec%dofs_lag=>fqc%dofs_lag ! Shared with the finest-level cache (not owned, see xmhd_qcache_delete)
  qc%rec%dofs_hgrad=>fqc%dofs_hgrad
  qc%rec%dofs_hcurl=>fqc%dofs_hcurl
  qc%mem=qc%geom%mem()+qc%rec%lag%mem()+qc%rec%hgrad%mem()+qc%rec%hcurl%mem()
ELSE
  qc%geom=>fqc%geom
  qc%own_geom=.FALSE.
END IF
CALL qc%lag%setup(oft_lagrange,qc%geom,need_val=.TRUE.,need_grad=.TRUE.)
CALL qc%hgrad%setup(oft_hgrad,qc%geom,need_grad=.TRUE.)
CALL qc%hcurl%setup(oft_hcurl,qc%geom,need_val=.TRUE.,need_curl=.TRUE.)
ALLOCATE(qc%dofs_lag(oft_lagrange%nce,mesh%nc),qc%dofs_hgrad(oft_hgrad%nce,mesh%nc))
ALLOCATE(qc%dofs_hcurl(oft_hcurl%nce,mesh%nc),qc%he(mesh%nc))
!$omp parallel do
DO i=1,mesh%nc
  CALL oft_lagrange%ncdofs(i,qc%dofs_lag(:,i))
  CALL oft_hgrad%ncdofs(i,qc%dofs_hgrad(:,i))
  CALL oft_hcurl%ncdofs(i,qc%dofs_hcurl(:,i))
  qc%he(i)=xmhd_elem_size(i)
END DO
qc%lag_fe=>oft_lagrange
qc%hgrad_fe=>oft_hgrad
qc%hcurl_fe=>oft_hcurl
qc%mem=qc%mem+qc%lag%mem()+qc%hgrad%mem()+qc%hcurl%mem() &
  + 4_i8*(SIZE(qc%dofs_lag,KIND=i8)+SIZE(qc%dofs_hgrad,KIND=i8)+SIZE(qc%dofs_hcurl,KIND=i8)) &
  + 8_i8*SIZE(qc%he,KIND=i8)
qc%setup_time=mytimer%tock()
IF(oft_debug_print(1))THEN
  WRITE(*,'(2X,A,I3,A,F10.4,A,F12.3,A)')'xMHD Jacobian quadrature cache (level ',xmhd_level,'): setup ', &
    qc%setup_time,' s, ',REAL(qc%mem,8)/1.d6,' MB (rank 0)'
END IF
DEBUG_STACK_POP
END SUBROUTINE xmhd_jcache_setup
!------------------------------------------------------------------------------
!> Test whether a quadrature-point cache matches the current settings, FE spaces and mesh
!!
!! @result Is the cache set up for the current FE spaces and mesh (with physical points if shaping is active)?
!------------------------------------------------------------------------------
FUNCTION xmhd_qcache_valid(qc) RESULT(valid)
TYPE(xmhd_qcache_data), POINTER, INTENT(in) :: qc !< Cache to check
LOGICAL :: valid
valid=.FALSE.
IF(.NOT.ASSOCIATED(qc))RETURN
IF(.NOT.ASSOCIATED(qc%lag_fe,oft_lagrange))RETURN
IF(.NOT.ASSOCIATED(qc%hgrad_fe,oft_hgrad))RETURN
IF(.NOT.ASSOCIATED(qc%hcurl_fe,oft_hcurl))RETURN
IF(.NOT.ASSOCIATED(qc%geom))RETURN
IF(.NOT.ASSOCIATED(qc%geom%mesh,mesh))RETURN
IF(qc%geom%nc/=mesh%nc)RETURN
IF(xmhd_shaping_active().AND.(.NOT.ASSOCIATED(qc%geom%pt)))RETURN
valid=.TRUE.
END FUNCTION xmhd_qcache_valid
!------------------------------------------------------------------------------
!> Free the quadrature-point cache of one level (safe to call if it was never built)
!------------------------------------------------------------------------------
SUBROUTINE xmhd_qcache_delete(ops)
TYPE(xmhd_ops), INTENT(inout) :: ops !< Operator container
IF(.NOT.ASSOCIATED(ops%qc))RETURN
IF(ASSOCIATED(ops%qc%rec))THEN
  CALL ops%qc%rec%lag%delete
  CALL ops%qc%rec%hgrad%delete
  CALL ops%qc%rec%hcurl%delete
  DEALLOCATE(ops%qc%rec) ! Geometry and DOF tables are not owned
  NULLIFY(ops%qc%rec)
END IF
CALL ops%qc%lag%delete
CALL ops%qc%hgrad%delete
CALL ops%qc%hcurl%delete
IF(ASSOCIATED(ops%qc%geom))THEN
  IF(ops%qc%own_geom)THEN
    CALL ops%qc%geom%delete
    DEALLOCATE(ops%qc%geom)
  END IF
  NULLIFY(ops%qc%geom)
END IF
IF(ASSOCIATED(ops%qc%dofs_lag))DEALLOCATE(ops%qc%dofs_lag)
IF(ASSOCIATED(ops%qc%dofs_hgrad))DEALLOCATE(ops%qc%dofs_hgrad)
IF(ASSOCIATED(ops%qc%dofs_hcurl))DEALLOCATE(ops%qc%dofs_hcurl)
IF(ASSOCIATED(ops%qc%he))DEALLOCATE(ops%qc%he)
DEALLOCATE(ops%qc)
NULLIFY(ops%qc)
END SUBROUTINE xmhd_qcache_delete
!------------------------------------------------------------------------------
!> Free the quadrature-point caches of all levels
!------------------------------------------------------------------------------
SUBROUTINE xmhd_qcache_free()
INTEGER(i4) :: i
IF(.NOT.ASSOCIATED(oft_xmhd_ops_ML))RETURN
DO i=1,SIZE(oft_xmhd_ops_ML)
  CALL xmhd_qcache_delete(oft_xmhd_ops_ML(i))
  CALL xmhd_jac_posmap_delete(oft_xmhd_ops_ML(i))
END DO
END SUBROUTINE xmhd_qcache_free
!------------------------------------------------------------------------------
!> Check the quadrature-cache NL residual against the direct-evaluation implementation
!!
!! Evaluates \ref xmhd_errmatrix_apply on the state `u` with `xmhd_qcache` = 0 (direct) and 1
!! (cache) for three cases: `dt>0` without and with fields at the start of the step (`self%%up`, a
!! perturbed copy of `u`), and the diagnostics call (`dt<0`). It prints the maximum difference of
!! each field block relative to the block's maximum magnitude (`XMHD_QCHECK field ...`), the
!! relative differences of the diagnostic values and the maximum difference of the floor flags,
!! and finally the largest relative difference (`XMHD_QCHECK max_rel`). Then (if
!! `xmhd_qcheck_jac`) the Jacobians are compared with \ref xmhd_jac_check.
!!
!! Test-only options (public module variables): `xmhd_qcheck_solid` marks every fourth cell as a
!! solid cell, and `xmhd_qcheck_negsrc` sets a non-zero floor source in about half of the cells.
!! Both are restored afterwards.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_qcache_check(u,dt)
CLASS(oft_vector), TARGET, INTENT(inout) :: u !< State to evaluate the residual at
REAL(r8), INTENT(in) :: dt !< Time step
CHARACTER(LEN=8), PARAMETER :: case_names(3) = ['dt>0    ','dt>0,up ','dt<0    ']
INTEGER(i4), PARAMETER :: nmodes = 2
INTEGER(i4), PARAMETER :: modes(nmodes) = [0,1]
INTEGER(i4), PARAMETER :: npairs = 1
INTEGER(i4), PARAMETER :: pairs(2,npairs) = RESHAPE([1,2],[2,npairs])
INTEGER(i4) :: i,k,icase,im,ipair,mode_save
REAL(r8) :: maxrel,rel,dmax,rmax,dvals(7,nmodes)
REAL(r8), POINTER, DIMENSION(:) :: va,vb
REAL(r8), ALLOCATABLE, DIMENSION(:,:,:) :: flags
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: negsrc_save
CLASS(oft_vector), POINTER :: up
TYPE(oft_vector_ptr) :: res(nmodes)
DEBUG_STACK_PUSH
mode_save=xmhd_qcache
maxrel=0.d0
NULLIFY(va,vb)
!---Fields at start of step: u with a smooth relative perturbation of every DOF
CALL xmhd_rep%vec_create(up)
CALL up%add(0.d0,1.d0,u)
DO k=1,xmhd_rep%nfields
  CALL up%get_local(va,k)
  DO i=1,SIZE(va)
    va(i)=va(i)*(1.d0+0.05d0*SIN(REAL(i,8)))
  END DO
  CALL up%restore_local(va,k)
  DEALLOCATE(va)
  NULLIFY(va)
END DO
DO im=1,nmodes
  CALL xmhd_rep%vec_create(res(im)%f)
END DO
ALLOCATE(flags(3,mesh%nc,nmodes))
!---Optional test patterns
IF(xmhd_qcheck_solid)THEN
  ALLOCATE(xmhd_qcheck_solid_cells(mesh%nc))
  xmhd_qcheck_solid_mesh=>mesh
  DO i=1,mesh%nc
    xmhd_qcheck_solid_cells(i)=(MOD(i,4)==0)
  END DO
END IF
IF(xmhd_qcheck_negsrc)THEN
  ALLOCATE(negsrc_save(3,mesh%nc))
  negsrc_save=neg_source
  DO i=1,mesh%nc
    DO k=1,3
      neg_source(k,i)=MAX(0.d0,SIN(REAL(i*k,8)))
    END DO
  END DO
END IF
!---Evaluate and compare
DO icase=1,3
  NULLIFY(oft_xmhd_ops%A%up)
  IF(icase==2)oft_xmhd_ops%A%up=>up
  IF(icase==3)THEN
    oft_xmhd_ops%A%dt=-ABS(dt/2.d0)
  ELSE
    oft_xmhd_ops%A%dt=ABS(dt/2.d0)
  END IF
  DO im=1,nmodes
    xmhd_qcache=modes(im)
    neg_flag=0.d0
    CALL oft_xmhd_ops%A%apply(u,res(im)%f)
    flags(:,:,im)=neg_flag
    dvals(:,im)=oft_xmhd_ops%A%diag_vals
  END DO
  DO ipair=1,npairs
    DO k=1,xmhd_rep%nfields
      CALL res(pairs(1,ipair))%f%get_local(va,k)
      CALL res(pairs(2,ipair))%f%get_local(vb,k)
      dmax=oft_mpi_max(MAXVAL(ABS(vb-va)))
      rmax=oft_mpi_max(MAXVAL(ABS(va)))
      rel=dmax/MAX(rmax,TINY(rmax))
      IF(rmax==0.d0)rel=dmax
      maxrel=MAX(maxrel,rel)
#ifdef MHD_EQ3_DEBUG_OUTPUT
      IF(oft_env%head_proc)WRITE(*,'(A,A,A,I1,A,I1,3A,3ES12.4)')'XMHD_QCHECK field case=',TRIM(case_names(icase)), &
        ' modes=',modes(pairs(1,ipair)),':',modes(pairs(2,ipair)),' block=',TRIM(ML_xmhd_rep%field_tags(k)), &
        ' ref_max,max_diff,rel ',rmax,dmax,rel
#endif
      DEALLOCATE(va,vb)
      NULLIFY(va,vb)
    END DO
    IF(icase==3)THEN
      DO k=1,7
        rel=ABS(dvals(k,pairs(2,ipair))-dvals(k,pairs(1,ipair)))/MAX(ABS(dvals(k,pairs(1,ipair))),TINY(rel))
        IF(dvals(k,pairs(1,ipair))==0.d0)rel=ABS(dvals(k,pairs(2,ipair)))
        maxrel=MAX(maxrel,rel)
#ifdef MHD_EQ3_DEBUG_OUTPUT
        IF(oft_env%head_proc)WRITE(*,'(A,A,I1,A,I1,A,I2,A,2ES24.15,ES12.4)')'XMHD_QCHECK diag', &
          ' modes=',modes(pairs(1,ipair)),':',modes(pairs(2,ipair)),' index=',k,' values,rel ', &
          dvals(k,pairs(1,ipair)),dvals(k,pairs(2,ipair)),rel
#endif
      END DO
    END IF
    dmax=oft_mpi_max(MAXVAL(ABS(flags(:,:,pairs(2,ipair))-flags(:,:,pairs(1,ipair)))))
    rmax=oft_mpi_max(MAXVAL(ABS(flags(:,:,pairs(1,ipair)))))
    maxrel=MAX(maxrel,dmax)
#ifdef MHD_EQ3_DEBUG_OUTPUT
    IF(oft_env%head_proc)WRITE(*,'(A,A,A,I1,A,I1,A,2ES12.4)')'XMHD_QCHECK flags case=',TRIM(case_names(icase)), &
      ' modes=',modes(pairs(1,ipair)),':',modes(pairs(2,ipair)),' max,max_diff ',rmax,dmax
#endif
  END DO
END DO
#ifdef MHD_EQ3_DEBUG_OUTPUT
IF(oft_env%head_proc)WRITE(*,'(A,ES12.4)')'XMHD_QCHECK max_rel ',maxrel
#endif
!---Restore state
xmhd_qcache=mode_save
!---Jacobian implementations on every level (same state, test patterns still active)
NULLIFY(oft_xmhd_ops%A%up)
IF(xmhd_qcheck_jac)CALL xmhd_jac_check(u)
xmhd_qcache=mode_save
NULLIFY(oft_xmhd_ops%A%up)
neg_flag=0.d0
IF(ALLOCATED(xmhd_qcheck_solid_cells))DEALLOCATE(xmhd_qcheck_solid_cells)
NULLIFY(xmhd_qcheck_solid_mesh)
IF(xmhd_qcheck_negsrc)THEN
  neg_source=negsrc_save
  DEALLOCATE(negsrc_save)
END IF
DO im=1,nmodes
  CALL res(im)%f%delete
  DEALLOCATE(res(im)%f)
END DO
CALL up%delete
DEALLOCATE(up,flags)
DEBUG_STACK_POP
END SUBROUTINE xmhd_qcache_check
!------------------------------------------------------------------------------
!> Check the quadrature-cache Jacobian and the CSR position map against the direct implementation
!!
!! Builds the Jacobians of all levels (\ref xmhd_set_ops) at the state `u` in three configurations:
!! (1) `xmhd_qcache=0` without the position map (direct evaluation, assembly by searching the CSR column
!! lists: the reference), (2) `xmhd_qcache=1` with the position map (the default), and (3) `xmhd_qcache=0`
!! with the position map. For configurations 2 and 3 it prints, for every level, the relative 2-norm
!! difference of the products with three fixed pseudo-random vectors (`rel_matvec`, through the generic
!! matrix interface) and, for native matrices, the maximum entrywise difference relative to the largest
!! entry of the same row (`rel_row`) and of the whole matrix (`rel_global`; both -1 for other matrix
!! types, eg. PETSc): `XMHD_JCHECK level=... cfgs=1:k ... matrix=native|generic ...`, and finally the
!! largest difference (`XMHD_JCHECK max_rel`). The matrix structure must be identical (it is shared).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_jac_check(u)
CLASS(oft_vector), TARGET, INTENT(inout) :: u !< State to build the Jacobians at
INTEGER(i4), PARAMETER :: cfg_mode(3)=[0,1,0],cfg_pm(3)=[0,1,1],nvec=3
INTEGER(i4) :: icfg,level,nlev,l,i,r,k,pm_save,iv
REAL(r8) :: rel_row,rel_glob,rel_mv,dmax,amax,maxrel,dnorm,anorm
LOGICAL :: native
REAL(r8), POINTER, DIMENSION(:) :: vtmp
TYPE(oft_1d_real), ALLOCATABLE :: mref(:)
TYPE(oft_vector_ptr), ALLOCATABLE :: xv(:,:),yref(:,:),ytmp(:)
pm_save=xmhd_jac_posmap
nlev=xmhd_level-xmhd_minlev+1
ALLOCATE(mref(nlev),xv(nvec,nlev),yref(nvec,nlev),ytmp(nlev))
!---Fixed pseudo-random test vectors on every level
DO l=1,nlev
  level=xmhd_level-l+1
  DO iv=1,nvec
    CALL ML_xmhd_rep%vec_create(xv(iv,l)%f,level=level)
    CALL ML_xmhd_rep%vec_create(yref(iv,l)%f,level=level)
    NULLIFY(vtmp)
    DO k=1,ML_xmhd_rep%nfields
      CALL xv(iv,l)%f%get_local(vtmp,k)
      DO i=1,SIZE(vtmp)
        vtmp(i)=SIN(0.37d0*REAL(i,8)+1.3d0*REAL(k,8)+0.71d0*REAL(iv,8)+0.11d0*REAL(oft_env%rank,8))
      END DO
      CALL xv(iv,l)%f%restore_local(vtmp,k)
      DEALLOCATE(vtmp)
      NULLIFY(vtmp)
    END DO
  END DO
  CALL ML_xmhd_rep%vec_create(ytmp(l)%f,level=level)
END DO
maxrel=0.d0
DO icfg=1,3
  xmhd_qcache=cfg_mode(icfg)
  xmhd_jac_posmap=cfg_pm(icfg)
  CALL xmhd_set_ops(u)
  DO l=1,nlev
    level=xmhd_level-l+1
    !---Reference: products with the test vectors (any matrix type) and the native CSR values
    IF(icfg==1)THEN
      DO iv=1,nvec
        CALL oft_xmhd_ops_ML(level)%J%apply(xv(iv,l)%f,yref(iv,l)%f)
      END DO
      SELECT TYPE(Jac=>oft_xmhd_ops_ML(level)%J)
      CLASS IS(oft_native_matrix)
        ALLOCATE(mref(l)%v(Jac%nnz))
        mref(l)%v=Jac%M(1:Jac%nnz)
      END SELECT
      CYCLE
    END IF
    !---Entrywise differences relative to the row and matrix maxima (native matrices only)
    native=.FALSE.
    rel_row=-1.d0; rel_glob=-1.d0
    SELECT TYPE(Jac=>oft_xmhd_ops_ML(level)%J)
    CLASS IS(oft_native_matrix)
      native=.TRUE.
      rel_row=0.d0; dmax=0.d0; amax=0.d0
      DO r=1,Jac%nr
        IF(Jac%kr(r+1)<=Jac%kr(r))CYCLE
        k=Jac%kr(r)
        i=Jac%kr(r+1)-1
        dnorm=MAXVAL(ABS(Jac%M(k:i)-mref(l)%v(k:i)))
        anorm=MAXVAL(ABS(mref(l)%v(k:i)))
        dmax=MAX(dmax,dnorm); amax=MAX(amax,anorm)
        IF(anorm>0.d0)THEN
          rel_row=MAX(rel_row,dnorm/anorm)
        ELSE
          rel_row=MAX(rel_row,dnorm)
        END IF
      END DO
    END SELECT
    IF(native)THEN ! Same matrix type on every rank
      rel_row=oft_mpi_max(rel_row)
      dmax=oft_mpi_max(dmax); amax=oft_mpi_max(amax)
      rel_glob=dmax/MAX(amax,TINY(amax))
    END IF
    !---Products with the test vectors
    rel_mv=0.d0
    DO iv=1,nvec
      CALL oft_xmhd_ops_ML(level)%J%apply(xv(iv,l)%f,ytmp(l)%f)
      CALL ytmp(l)%f%add(1.d0,-1.d0,yref(iv,l)%f)
      dnorm=ytmp(l)%f%norm(2)
      anorm=yref(iv,l)%f%norm(2)
      rel_mv=MAX(rel_mv,dnorm/MAX(anorm,TINY(anorm)))
    END DO
    maxrel=MAX(maxrel,rel_row,rel_mv)
#ifdef MHD_EQ3_DEBUG_OUTPUT
    IF(oft_env%head_proc)THEN
      IF(native)THEN
        WRITE(*,'(A,I3,A,I1,A,I1,A,I1,A,I1,A,3ES12.4)')'XMHD_JCHECK level=',level, &
          ' cfgs=1:',icfg,' modes=',cfg_mode(1),':',cfg_mode(icfg),' posmap=',cfg_pm(icfg), &
          ' matrix=native rel_row,rel_global,rel_matvec ',rel_row,rel_glob,rel_mv
      ELSE
        WRITE(*,'(A,I3,A,I1,A,I1,A,I1,A,I1,A,3ES12.4)')'XMHD_JCHECK level=',level, &
          ' cfgs=1:',icfg,' modes=',cfg_mode(1),':',cfg_mode(icfg),' posmap=',cfg_pm(icfg), &
          ' matrix=generic rel_row,rel_global,rel_matvec ',rel_row,rel_glob,rel_mv
      END IF
    END IF
#endif
  END DO
END DO
#ifdef MHD_EQ3_DEBUG_OUTPUT
IF(oft_env%head_proc)WRITE(*,'(A,ES12.4)')'XMHD_JCHECK max_rel ',maxrel
#endif
!---Cleanup
xmhd_jac_posmap=pm_save
DO l=1,nlev
  IF(ASSOCIATED(mref(l)%v))DEALLOCATE(mref(l)%v)
  DO iv=1,nvec
    CALL xv(iv,l)%f%delete
    CALL yref(iv,l)%f%delete
    DEALLOCATE(xv(iv,l)%f,yref(iv,l)%f)
  END DO
  CALL ytmp(l)%f%delete
  DEALLOCATE(ytmp(l)%f)
END DO
DEALLOCATE(mref,xv,yref,ytmp)
END SUBROUTINE xmhd_jac_check
!------------------------------------------------------------------------------
!> Compute the NL metric for solution field
!!
!! b = F(a)
!!
!! The cell loop either evaluates all basis functions directly at each quadrature point
!! (`xmhd_qcache=0`) or uses the quadrature-point cache (`xmhd_qcache=1`, see
!! \ref xmhd_resid_qcache), which is built on first use for the current level. Both share the
!! pointwise physics (\ref xmhd_resid_qp), the boundary conditions and the assembly.
!------------------------------------------------------------------------------
subroutine xmhd_errmatrix_apply(self,a,b)
class(oft_xmhd_errmatrix), intent(inout) :: self !< Error matrix object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
integer(i4) :: i,ii,ip,j,m,jr
integer(i4), allocatable, dimension(:) :: j_lag,j_hgrad,j_hcurl
real(r8) :: det,mloc(3,3),goptmp(3,4),vol,neg_vols(3),he,cgop(3,6)
real(r8) :: diag_vals(7),pt(3),shp(4),fulltmp(40),np_prev,v_prev(3),jp_prev(3)
real(r8) :: fl_v(7),fl_g(3,7),fh_v(3,2),fh_c(3,2),fg_g(3)
real(r8) :: si_ca,si_cs,si_gp0,si_dp0(3),dB0_si(3,3),si_fvec(3),si_fmat(3,3),fulltmp_ref(40)
real(r8) :: gp_ext(3),lam_q,eta_ov,si_dt_eff,si_loc
real(r8), pointer :: p_loc(:),lam_loc(:),eta_loc(:)
real(r8), allocatable, target :: bref_lag_loc(:,:)
real(r8), pointer :: bref_lag_ptr(:,:) => NULL()
real(r8), allocatable, dimension(:) :: bc_loc,bg_loc,jpin_loc,te_loc,j2_loc,n2_loc
real(r8), allocatable, dimension(:,:) :: vpin_loc,lag_loc
real(r8), target, allocatable, dimension(:) :: lag_rop
real(r8), target, allocatable, dimension(:,:) :: lag_gop,hgrad_rop,hcurl_rop,hcurl_cop
real(r8), pointer, contiguous, dimension(:) :: jpin,npin
REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: bcout,bgout,nout,tout,teout,j2out,n2out,vacc
real(r8), pointer, contiguous, dimension(:,:) :: vpin,vout
real(r8), pointer, dimension(:) :: vtmp
logical :: curved,back_step,si_ref,need_pt,use_qc,act(10),act_fluid(10),act_solid(10)
type(oft_quad_type), pointer :: quad
TYPE(oft_timer) :: eval_timer
TYPE(xmhd_interp) :: full_interp,ref_interp
type(xmhd_loc_values) :: u0,uref
DEBUG_STACK_PUSH
IF(oft_env%head_proc)CALL eval_timer%tick()
IF(oft_debug_print(1))write(*,'(2X,A)')'Apply xMHD non-linear function'
quad=>oft_hcurl%quad
neg_vols=0.d0
!------------------------------------------------------------------------------
! Get local field values from source
!------------------------------------------------------------------------------
full_interp%u=>a
CALL full_interp%setup(mesh)
NULLIFY(p_loc,lam_loc,eta_loc)
IF(ASSOCIATED(eq_p_field))CALL eq_p_field%get_local(p_loc)
IF(ASSOCIATED(eq_lam_mu_field))CALL eq_lam_mu_field%get_local(lam_loc)
IF(ASSOCIATED(eq_eta_field))CALL eq_eta_field%get_local(eta_loc)
!---Reference state for the semi-implicit term (frozen over a time step)
si_ref=((xmhd_si>0.d0).OR.(xmhd_si_sound>0.d0)).AND.ASSOCIATED(xmhd_si_ref)
IF(si_ref)THEN
  ref_interp%u=>xmhd_si_ref
  CALL ref_interp%setup(mesh)
END IF
NULLIFY(bref_lag_ptr)
IF((xmhd_si>0.d0).AND.xmhd_jcb.AND.xmhd_adv_b)THEN
  IF(si_ref)THEN
    IF((.NOT.ALLOCATED(xmhd_si_b_vlag)).OR.(.NOT.ASSOCIATED(xmhd_si_b_src,xmhd_si_ref)))THEN
      CALL xmhd_update_si_b_vlag(xmhd_si_ref)
    END IF
    bref_lag_ptr=>xmhd_si_b_vlag
  ELSE
    ALLOCATE(bref_lag_loc(oft_lagrange%ne,3))
    CALL xmhd_project_b_vlag(full_interp,oft_lagrange,xmhd_ML_vlagrange%current_level,bref_lag_loc)
    bref_lag_ptr=>bref_lag_loc
  END IF
END IF
!------------------------------------------------------------------------------
! Get local field values from previous step if necessary
!------------------------------------------------------------------------------
NULLIFY(jpin,npin,vpin)
back_step=.FALSE.
IF(ASSOCIATED(self%up))THEN
  CALL self%up%get_local(jpin,1)
  CALL self%up%get_local(npin,6)
  IF(xmhd_upwind)THEN
    ALLOCATE(vpin(oft_lagrange%ne,3))
    vtmp=>vpin(:,1)
    CALL self%up%get_local(vtmp,3)
    vtmp=>vpin(:,2)
    CALL self%up%get_local(vtmp,4)
    vtmp=>vpin(:,3)
    CALL self%up%get_local(vtmp,5)
    CALL lagrange_vector_unpack(oft_lagrange,vpin,.TRUE.)
  END IF
  back_step=.TRUE.
END IF
!------------------------------------------------------------------------------
! Get local field values for result
!------------------------------------------------------------------------------
NULLIFY(bcout,bgout,nout,tout,teout,j2out,n2out)
CALL b%set(0.d0)
CALL b%borrow_local(bcout,OFT_ACCESS_ACCUMULATE,1)
CALL b%borrow_local(bgout,OFT_ACCESS_ACCUMULATE,2)
ALLOCATE(vout(oft_lagrange%ne,3))
vout=0.d0
CALL lagrange_vector_unpack(oft_lagrange,vout,.TRUE.)
CALL b%borrow_local(nout,OFT_ACCESS_ACCUMULATE,6)
CALL b%borrow_local(tout,OFT_ACCESS_ACCUMULATE,7)
IF(xmhd_two_temp)CALL b%borrow_local(teout,OFT_ACCESS_ACCUMULATE,te_ind)
IF(j2_ind>0)CALL b%borrow_local(j2out,OFT_ACCESS_ACCUMULATE,j2_ind)
IF(n2_ind>0)CALL b%borrow_local(n2out,OFT_ACCESS_ACCUMULATE,n2_ind)
!---Zero diagnostic values
diag_vals=0.d0
!---Physical points only needed for shaping functions and diagnostics (dt<0 or be_rhs)
need_pt=xmhd_shaping_active().OR.(self%dt<0.d0).OR.self%be_rhs
!---Active fluxes
CALL xmhd_resid_masks(self%dt,act_fluid,act_solid)
!---Quadrature-point cache (built on first use, or rebuilt if the FE spaces changed)
use_qc=(xmhd_qcache>0)
IF(use_qc)THEN
  IF(.NOT.xmhd_qcache_valid(oft_xmhd_ops%qc))CALL xmhd_qcache_setup(oft_xmhd_ops)
ELSE
  CALL xmhd_setup_cell_shared()
END IF
IF(use_qc)THEN
  CALL xmhd_resid_qcache(oft_xmhd_ops%qc,self%dt,full_interp,back_step,npin,vpin,jpin,act_fluid,act_solid, &
    need_pt,bcout,bgout,vout,nout,tout,teout,j2out,n2out,diag_vals,neg_vols, &
    p_loc,lam_loc,eta_loc,self%be_rhs,si_ref,ref_interp,bref_lag_ptr,self%be_dt)
ELSE
!------------------------------------------------------------------------------
! Apply metric function
!------------------------------------------------------------------------------
!$omp parallel private(det,j_lag,j_hgrad,j_hcurl,lag_rop,lag_gop,hgrad_rop,hcurl_rop, &
!$omp hcurl_cop,curved,goptmp,vol,j,m,jr,he,cgop,bc_loc,bg_loc,lag_loc,vpin_loc,jpin_loc,te_loc, &
!$omp j2_loc,n2_loc,pt,shp,i,ii,u0,fulltmp,np_prev,v_prev,jp_prev,act,fl_v,fl_g,fh_v,fh_c,fg_g, &
!$omp si_ca,si_cs,si_gp0,si_dp0,dB0_si,si_fvec,si_fmat,fulltmp_ref,uref,gp_ext,lam_q,eta_ov,si_dt_eff,si_loc) &
!$omp reduction(+:neg_vols) reduction(+:diag_vals)
allocate(j_lag(oft_lagrange%nce),j_hgrad(oft_hgrad%nce),j_hcurl(oft_hcurl%nce))
allocate(lag_rop(oft_lagrange%nce),lag_gop(3,oft_lagrange%nce))
allocate(hgrad_rop(3,oft_hgrad%nce))
allocate(hcurl_rop(3,oft_hcurl%nce),hcurl_cop(3,oft_hcurl%nce))
allocate(bc_loc(oft_hcurl%nce),bg_loc(oft_hgrad%nce))
allocate(lag_loc(oft_lagrange%nce,5))
IF(xmhd_two_temp)allocate(te_loc(oft_lagrange%nce))
IF(j2_ind>0)allocate(j2_loc(oft_hcurl%nce))
IF(n2_ind>0)allocate(n2_loc(oft_lagrange%nce))
IF(back_step)allocate(vpin_loc(oft_lagrange%nce,4),jpin_loc(oft_hcurl%nce))
pt=0.d0
!---Setup caching
xmhd_lag_rop=>lag_rop
xmhd_lag_gop=>lag_gop
xmhd_hgrad_rop=>hgrad_rop
xmhd_hcurl_rop=>hcurl_rop
xmhd_hcurl_cop=>hcurl_cop
!---Loop over cells
!$omp do schedule(static)
DO ip=1,mesh%nparts
do ii=1,mesh%tloc_c(ip)%n
  i=mesh%tloc_c(ip)%v(ii)
  curved=cell_is_curved(mesh,i) ! Straight cell test
  he = xmhd_elem_size(i) ! Cell node spacing
  call oft_lagrange%ncdofs(i,j_lag)
  call oft_hgrad%ncdofs(i,j_hgrad)
  call oft_hcurl%ncdofs(i,j_hcurl)
  IF(xmhd_cell_solid(i))THEN
    act=act_solid
  ELSE
    act=act_fluid
  END IF
!------------------------------------------------------------------------------
! Init local entries
!------------------------------------------------------------------------------
  bc_loc=0.d0; bg_loc=0.d0; lag_loc=0.d0
  IF(xmhd_two_temp)te_loc=0.d0
  IF(j2_ind>0)j2_loc=0.d0
  IF(n2_ind>0)n2_loc=0.d0
  !---Lagrange elements
  IF(back_step)THEN
    do jr=1,oft_lagrange%nce
      vpin_loc(jr,1) = npin(j_lag(jr))
      IF(xmhd_upwind)vpin_loc(jr,2:4) = vpin(j_lag(jr),:)
    end do
    !---H(Curl) elements
    do jr=1,oft_hcurl%nce
      jpin_loc(jr) = jpin(j_hcurl(jr))
    end do
  END IF
!------------------------------------------------------------------------------
! Quadrature Loop
!------------------------------------------------------------------------------
  DO m=1,quad%np
!------------------------------------------------------------------------------
! Get local reconstructed operators
!------------------------------------------------------------------------------
    if(curved.OR.m==1)then
      call mesh%jacobian(i,quad%pts(:,m),goptmp,vol)
      call oft_hcurl_get_cgops(goptmp,cgop)
    end if
    det=vol*quad%wts(m)
    !---Get local reconstruction operators
    CALL oft_lag_eval_all(oft_lagrange,i,quad%pts(:,m),lag_rop)
    CALL oft_lag_geval_all(oft_lagrange,i,quad%pts(:,m),lag_gop,goptmp)
    CALL oft_h1_geval_all(oft_hgrad,i,quad%pts(:,m),hgrad_rop,goptmp)
    CALL oft_hcurl_eval_all(oft_hcurl,i,quad%pts(:,m),hcurl_rop,goptmp)
    CALL oft_hcurl_ceval_all(oft_hcurl,i,quad%pts(:,m),hcurl_cop,cgop)
    !---Evaluate centering values
    call full_interp%interp(i,quad%pts(:,m),goptmp,fulltmp)
    CALL xmhd_interp_unpack(fulltmp,u0)
    !---Reconstruct previous step fields if necessary
    np_prev=0.d0; v_prev=0.d0; jp_prev=0.d0
    IF(back_step)THEN
      do jr=1,oft_lagrange%nce
        np_prev = np_prev + lag_rop(jr)*vpin_loc(jr,1)
      end do
      IF(xmhd_upwind)THEN
        do jr=1,oft_lagrange%nce
          v_prev = v_prev + lag_rop(jr)*vpin_loc(jr,2:4)
        end do
      END IF
      do jr=1,oft_hcurl%nce
        jp_prev = jp_prev + jpin_loc(jr)*hcurl_cop(:,jr)
      end do
    END IF
    !---Pointwise physics
    IF(need_pt)pt=mesh%log2phys(i,quad%pts(:,m))
    CALL xmhd_shaping_eval(pt,shp)
    eta_ov=-1.d0; lam_q=0.d0; gp_ext=0.d0
    IF(ASSOCIATED(eta_loc))eta_ov=DOT_PRODUCT(lag_rop,eta_loc(j_lag))
    IF(ASSOCIATED(lam_loc))lam_q=DOT_PRODUCT(lag_rop,lam_loc(j_lag))
    IF(ASSOCIATED(p_loc))gp_ext=MATMUL(lag_gop,p_loc(j_lag))
    CALL xmhd_resid_qp(u0,np_prev,v_prev,jp_prev,pt,shp,det,self%dt,he,eta_reg(mesh%reg(i)), &
      xmhd_cell_solid(i),back_step,neg_source(:,i),neg_flag(:,i),diag_vals,neg_vols,fl_v,fl_g,fh_v,fh_c,fg_g, &
      eta_ov,lam_q,gp_ext,ASSOCIATED(p_loc),self%be_rhs,self%be_dt)
!------------------------------------------------------------------------------
! Add contributions
!------------------------------------------------------------------------------
    !---B (H(Curl), Grad(H^1)) and hyper-resistivity
    IF(act(8))THEN
      do jr=1,oft_hcurl%nce
        bc_loc(jr) = bc_loc(jr) + DOT_PRODUCT(hcurl_cop(:,jr),fh_c(:,1)) &
          + DOT_PRODUCT(hcurl_rop(:,jr),fh_v(:,1))
      end do
    END IF
    IF(act(9))THEN
      do jr=1,oft_hcurl%nce
        j2_loc(jr) = j2_loc(jr) + DOT_PRODUCT(hcurl_rop(:,jr),fh_v(:,2)) &
          + DOT_PRODUCT(hcurl_cop(:,jr),fh_c(:,2))
      end do
    END IF
    IF(act(10))THEN
      do jr=1,oft_hgrad%nce
        bg_loc(jr) = bg_loc(jr) + DOT_PRODUCT(hgrad_rop(:,jr),fg_g)
      end do
    END IF
    !---Semi-implicit increment term s*dt^2*W_ref(V) (skipped if xmhd_si_pre_only=T)
    IF((.NOT.xmhd_si_pre_only).AND.((xmhd_si>0.d0).OR.(xmhd_si_sound>0.d0)).AND.act(1).AND.(.NOT.xmhd_cell_solid(i)))THEN
      IF(si_ref)THEN
        CALL ref_interp%interp(i,quad%pts(:,m),goptmp,fulltmp_ref)
        CALL xmhd_interp_unpack(fulltmp_ref,uref)
        IF(den_floor>0.d0)uref%N=MAX(den_floor,uref%N)
        IF(temp_floor>0.d0)THEN
          uref%Ti=MAX(temp_floor,uref%Ti)
          uref%Te=MAX(temp_floor,uref%Te)
        END IF
      ELSE
        uref = u0
      END IF
      si_dt_eff = ABS(self%dt)
      IF(self%be_rhs)si_dt_eff = ABS(self%be_dt)
      si_loc = xmhd_si
      IF(xmhd_si_sol_scale.AND.ASSOCIATED(eta_loc))si_loc = xmhd_si * MIN(1.0_r8, eta / MAX(eta_ov, MAX(eta, 1.0d-12)))
      CALL xmhd_si_coeffs(uref%N,uref%Ti,uref%Te,uref%dN,uref%dTi,uref%dTe,xmhd_jcb,xmhd_adv_b, &
        xmhd_adv_den,xmhd_adv_temp,m_ion,temp_gamma,k_boltz,si_dt_eff,det, &
        si_loc,xmhd_si_sound,si_ca,si_cs,si_gp0,si_dp0)
      IF(si_ca>0.d0)THEN
        DO j=1,3
          dB0_si(:,j)=MATMUL(lag_gop,bref_lag_ptr(j_lag,j))
        END DO
      ELSE
        dB0_si=0.d0
      END IF
      CALL xmhd_si_flux(u0%V,u0%dV,uref%B,dB0_si,uref%J,si_ca,si_cs,si_gp0,si_dp0, &
        xmhd_si_full,si_fvec,si_fmat)
      fl_v(1:3) = fl_v(1:3) + si_fvec
      fl_g(:,1:3) = fl_g(:,1:3) + si_fmat
    END IF
    !---V
    IF(act(1))THEN
      do jr=1,oft_lagrange%nce
        lag_loc(jr,1:3) = lag_loc(jr,1:3) + lag_rop(jr)*fl_v(1:3) &
          + lag_gop(1,jr)*fl_g(1,1:3) + lag_gop(2,jr)*fl_g(2,1:3) &
          + lag_gop(3,jr)*fl_g(3,1:3)
      end do
    END IF
    !---n, T and hyper-diffusivity
    DO j=4,5
      IF(.NOT.act(j))CYCLE
      do jr=1,oft_lagrange%nce
        lag_loc(jr,j) = lag_loc(jr,j) + lag_rop(jr)*fl_v(j) &
          + DOT_PRODUCT(lag_gop(:,jr),fl_g(:,j))
      end do
    END DO
    IF(act(6))THEN
      do jr=1,oft_lagrange%nce
        te_loc(jr) = te_loc(jr) + lag_rop(jr)*fl_v(6) &
          + DOT_PRODUCT(lag_gop(:,jr),fl_g(:,6))
      end do
    END IF
    IF(act(7))THEN
      do jr=1,oft_lagrange%nce
        n2_loc(jr) = n2_loc(jr) + lag_rop(jr)*fl_v(7) &
          + DOT_PRODUCT(lag_gop(:,jr),fl_g(:,7))
      end do
    END IF
!------------------------------------------------------------------------------
! End quadrature loop
!------------------------------------------------------------------------------
  end do
!------------------------------------------------------------------------------
! Add local contributions
!------------------------------------------------------------------------------
  ! Only cells on thread-partition boundaries need atomic updates (see xmhd_setup_cell_shared)
  !---B rows
  IF(xmhd_adv_b)THEN
    CALL xmhd_scatter_add(bcout,j_hcurl,bc_loc,xmhd_cell_shared(i))
    IF(j2_ind>0)CALL xmhd_scatter_add(j2out,j_hcurl,j2_loc,xmhd_cell_shared(i),j2_scale)
    CALL xmhd_scatter_add(bgout,j_hgrad,bg_loc,xmhd_cell_shared(i))
  END IF
  !---Lagrange rows (V,n,T)
  IF(.NOT.xmhd_cell_solid(i))THEN
    IF(v_sub_active.AND.act(1).AND.(self%dt>0.d0))CALL xmhd_v_subgrid_resid(i,self%dt,full_interp%lf_loc(j_lag,1:3),lag_loc(:,1:3))
    DO j=1,3
      CALL xmhd_scatter_add(vout(:,j),j_lag,lag_loc(:,j),xmhd_cell_shared(i),vel_scale)
    END DO
    IF(xmhd_adv_den)CALL xmhd_scatter_add(nout,j_lag,lag_loc(:,4),xmhd_cell_shared(i),den_scale)
    IF(xmhd_adv_temp)THEN
      CALL xmhd_scatter_add(tout,j_lag,lag_loc(:,5),xmhd_cell_shared(i),temp_scale)
      IF(xmhd_two_temp)CALL xmhd_scatter_add(teout,j_lag,te_loc,xmhd_cell_shared(i),temp_scale)
    END IF
    IF(n2_ind>0)CALL xmhd_scatter_add(n2out,j_lag,n2_loc,xmhd_cell_shared(i),n2_scale)
  END IF
end do
end do
!---Delete temporary matrices
deallocate(j_lag,j_hgrad,j_hcurl)
deallocate(lag_rop,lag_gop,hgrad_rop)
deallocate(hcurl_rop,hcurl_cop)
deallocate(bc_loc,bg_loc,lag_loc)
IF(xmhd_two_temp)deallocate(te_loc)
IF(n2_ind>0)DEALLOCATE(n2_loc)
IF(j2_ind>0)DEALLOCATE(j2_loc)
IF(back_step)deallocate(vpin_loc,jpin_loc)
NULLIFY(xmhd_lag_rop,xmhd_lag_gop,xmhd_hgrad_rop,xmhd_hcurl_rop,xmhd_hcurl_cop)
!$omp end parallel
END IF
!------------------------------------------------------------------------------
! Boundary conditions
!------------------------------------------------------------------------------
IF(oft_debug_print(2))write(*,'(4X,A)')'Applying BCs'
CALL fem_dirichlet_vec(oft_hcurl,full_interp%bcurl_loc,bcout,oft_xmhd_ops%b1_bc)
CALL fem_dirichlet_vec(oft_hgrad,full_interp%bgrad_loc,bgout,oft_xmhd_ops%b2_bc)
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,4),nout,oft_xmhd_ops%n_bc)
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,5),tout,oft_xmhd_ops%t_bc)
IF(xmhd_two_temp)CALL fem_dirichlet_vec(oft_lagrange,full_interp%Te_loc,teout,oft_xmhd_ops%t_bc)
!---Velocity BC
IF(xmhd_vbcdir)THEN
  !$omp parallel do private(j,mloc)
  DO i=1,oft_lagrange%nbe
    j=oft_lagrange%lbe(i)
    IF(oft_xmhd_ops%v_bc_type(j)<=1)CYCLE
    IF(.NOT.oft_lagrange%global%gbe(j))CYCLE
    CALL lag_vbc_tensor(oft_lagrange,j,oft_xmhd_ops%v_bc_type(j),mloc)
    vout(j,:)=MATMUL(mloc,vout(j,:))
    IF(.NOT.oft_lagrange%linkage%leo(i))CYCLE
    CALL lag_vbc_diag(oft_lagrange,j,oft_xmhd_ops%v_bc_type(j),mloc)
    vout(j,:)=vout(j,:)+MATMUL(mloc,full_interp%lf_loc(j,1:3))
  END DO
END IF
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,1),vout(:,1),(oft_xmhd_ops%v_bc_type==1))
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,2),vout(:,2),(ABS(oft_xmhd_ops%v_bc_type)==1))
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,3),vout(:,3),(ABS(oft_xmhd_ops%v_bc_type)==1))
!------------------------------------------------------------------------------
! Set result from local field values, summing contributions across seams
!------------------------------------------------------------------------------
CALL lagrange_vector_repack(oft_lagrange,vout,.TRUE.)
DO j=1,3
  CALL b%borrow_local(vacc,OFT_ACCESS_ACCUMULATE,2+j)
  vacc=vout(:,j)
  CALL b%release_local(vacc,OFT_ACCESS_ACCUMULATE,.FALSE.,2+j)
END DO
CALL b%release_local(bcout,OFT_ACCESS_ACCUMULATE,.FALSE.,1)
CALL b%release_local(bgout,OFT_ACCESS_ACCUMULATE,.FALSE.,2)
CALL b%release_local(nout,OFT_ACCESS_ACCUMULATE,.FALSE.,6)
IF(xmhd_two_temp)CALL b%release_local(teout,OFT_ACCESS_ACCUMULATE,.FALSE.,te_ind)
IF(n2_ind>0)CALL b%release_local(n2out,OFT_ACCESS_ACCUMULATE,.FALSE.,n2_ind)
IF(j2_ind>0)CALL b%release_local(j2out,OFT_ACCESS_ACCUMULATE,.FALSE.,j2_ind)
CALL b%release_local(tout,OFT_ACCESS_ACCUMULATE,.TRUE.,7) ! Completes accumulation (sum across seams)
!---Pack diagnostics
IF((self%dt<0.d0).OR.self%be_rhs)THEN
  diag_vals(3:4)=diag_vals(3:4)/(2*pi)
  self%diag_vals=oft_mpi_sum(diag_vals,7)
END IF
!------------------------------------------------------------------------------
! Destroy worker arrays
!------------------------------------------------------------------------------
DEALLOCATE(vout)
IF(ASSOCIATED(p_loc))DEALLOCATE(p_loc)
IF(ASSOCIATED(lam_loc))DEALLOCATE(lam_loc)
IF(ASSOCIATED(eta_loc))DEALLOCATE(eta_loc)
IF(back_step)THEN
  DEALLOCATE(jpin,npin)
  IF(xmhd_upwind)DEALLOCATE(vpin)
END IF
CALL full_interp%delete
IF(si_ref)CALL ref_interp%delete
IF(ALLOCATED(bref_lag_loc))DEALLOCATE(bref_lag_loc)
NULLIFY(bref_lag_ptr)
!----
IF(neg_vols(1)>0.d0)WRITE(*,'(A,I6,A,ES11.3)') '[',oft_env%rank,'] NEG Ne volume   = ',REAL(neg_vols(1),4)
IF(neg_vols(2)>0.d0)WRITE(*,'(A,I6,A,ES11.3)')'[',oft_env%rank,'] NEG Ti volume   = ',REAL(neg_vols(2),4)
IF(xmhd_two_temp)THEN
  IF(neg_vols(3)>0.d0)WRITE(*,'(A,I6,A,ES11.3)')'[',oft_env%rank,'] NEG Te volume   = ',REAL(neg_vols(3),4)
END IF
IF(oft_env%head_proc)THEN
  eq_t_eval = eq_t_eval + eval_timer%tock()
  eq_n_eval = eq_n_eval + 1
END IF
DEBUG_STACK_POP
end subroutine xmhd_errmatrix_apply
!------------------------------------------------------------------------------
!> Compute the mass matrix for solution field
!!
!! b = M(a)
!------------------------------------------------------------------------------
subroutine xmhd_massmatrix_apply(self,a,b)
class(oft_xmhd_massmatrix), intent(inout) :: self !< Mass matrix object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
real(r8), allocatable :: bc_loc(:),bg_loc(:),te_loc(:),lag_loc(:,:)
integer(i4) :: i,ii,ip,j,m,jr,jc,jp,ptind(2)
integer(i4), allocatable :: j_lag(:),j_hgrad(:),j_hcurl(:)
real(r8), target, allocatable :: lag_rop(:),hgrad_rop(:,:),hcurl_rop(:,:),hcurl_cop(:,:)
REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: neqin,bcout,bgout,nout,tout,teout,vacc
real(r8), pointer, contiguous, dimension(:,:) :: vout
real(r8), pointer, dimension(:) :: vtmp
real(r8) :: mloc(3,3),goptmp(3,4),vol,f,det,cgop(3,6),fulltmp(40)
real(r8) :: neq,diag_vals(7),pt(3),pt_r,fulltmp_eq(40),si_ca,si_cs,si_gp0,si_dp0(3),dB0_si(3,3),si_f(3),umat(3,3)
logical :: curved,neq_present,build_si
type(oft_quad_type), pointer :: quad
TYPE(xmhd_interp) :: full_interp,eq_interp
type(xmhd_loc_values) :: u0,ueq
DEBUG_STACK_PUSH
IF(oft_debug_print(1))write(*,'(2X,A)')'Apply xMHD mass matrix'
quad=>oft_hcurl%quad
!------------------------------------------------------------------------------
! Get local field values from source
!------------------------------------------------------------------------------
full_interp%u=>a
CALL full_interp%setup(mesh)
build_si=((xmhd_si>0.d0).OR.(xmhd_si_sound>0.d0)).AND.ASSOCIATED(self%u0)
IF(build_si)THEN
  eq_interp%u=>self%u0
  CALL eq_interp%setup(mesh)
  IF((xmhd_si>0.d0).AND.xmhd_jcb.AND.xmhd_adv_b)THEN
    IF((.NOT.ALLOCATED(xmhd_si_b_vlag)).OR.(.NOT.ASSOCIATED(xmhd_si_b_src,self%u0)))THEN
      CALL xmhd_update_si_b_vlag(self%u0)
    END IF
  END IF
END IF
NULLIFY(neqin)
IF(ASSOCIATED(self%u0))THEN
  neq_present=.TRUE.
  CALL self%u0%get_local(neqin,6)
ELSE
  neq_present=.FALSE.
END IF
!------------------------------------------------------------------------------
! Get local field values for result
!------------------------------------------------------------------------------
NULLIFY(bcout,bgout,nout,tout,teout)
CALL b%set(0.d0)
CALL b%borrow_local(bcout,OFT_ACCESS_ACCUMULATE,1)
CALL b%borrow_local(bgout,OFT_ACCESS_ACCUMULATE,2)
ALLOCATE(vout(oft_lagrange%ne,3))
vout=0.d0
CALL lagrange_vector_unpack(oft_lagrange,vout,.TRUE.)
CALL b%borrow_local(nout,OFT_ACCESS_ACCUMULATE,6)
CALL b%borrow_local(tout,OFT_ACCESS_ACCUMULATE,7)
IF(xmhd_two_temp)CALL b%borrow_local(teout,OFT_ACCESS_ACCUMULATE,te_ind)
!---Zero diagnostic values
diag_vals=0.d0
ptind=(/1,2/)
IF(xmhd_taxis==1)ptind(1)=3
IF(xmhd_taxis==2)ptind(2)=3
CALL xmhd_setup_cell_shared()
!------------------------------------------------------------------------------
! Apply metric function
!------------------------------------------------------------------------------
!$omp parallel private(det,j_lag,j_hgrad,j_hcurl,lag_rop,hgrad_rop,hcurl_rop, &
!$omp hcurl_cop,u0,curved,goptmp,vol,j,m,jr,neq,pt,pt_r,cgop,bc_loc,bg_loc,te_loc,mloc, &
!$omp lag_loc,i,ii,fulltmp,fulltmp_eq,ueq,si_ca,si_cs,si_gp0,si_dp0,dB0_si,si_f,umat) reduction(+:diag_vals)
allocate(j_lag(oft_lagrange%nce),j_hgrad(oft_hgrad%nce),j_hcurl(oft_hcurl%nce))
allocate(lag_rop(oft_lagrange%nce),hgrad_rop(3,oft_hgrad%nce),hcurl_rop(3,oft_hcurl%nce))
allocate(hcurl_cop(3,oft_hcurl%nce))
allocate(bc_loc(oft_hcurl%nce),bg_loc(oft_hgrad%nce))
allocate(lag_loc(oft_lagrange%nce,5))
IF(xmhd_two_temp)allocate(te_loc(oft_lagrange%nce))
!---Setup caching
xmhd_lag_rop=>lag_rop
ALLOCATE(xmhd_lag_gop(3,oft_lagrange%nce))
xmhd_lag_gop=0.d0
xmhd_hgrad_rop=>hgrad_rop
xmhd_hcurl_rop=>hcurl_rop
xmhd_hcurl_cop=>hcurl_cop
!---Loop over cells
!$omp do schedule(static)
DO ip=1,mesh%nparts
do ii=1,mesh%tloc_c(ip)%n
  i=mesh%tloc_c(ip)%v(ii)
  curved=cell_is_curved(mesh,i) ! Straight cell test
  !---Get local to global DOF mapping
  call oft_lagrange%ncdofs(i,j_lag)
  call oft_hgrad%ncdofs(i,j_hgrad)
  call oft_hcurl%ncdofs(i,j_hcurl)
  !---Init local entries
  bc_loc=0.d0; bg_loc=0.d0; lag_loc=0.d0
  IF(xmhd_two_temp)te_loc=0.d0
!------------------------------------------------------------------------------
! Quadrature Loop
!------------------------------------------------------------------------------
  DO m=1,quad%np
!------------------------------------------------------------------------------
! Get local reconstructed operators
!------------------------------------------------------------------------------
    if(curved.OR.m==1)then
      call mesh%jacobian(i,quad%pts(:,m),goptmp,vol)
      call oft_hcurl_get_cgops(goptmp,cgop)
    end if
    pt=mesh%log2phys(i,quad%pts(:,m))
    det=vol*quad%wts(m)
    !---Lagrange elements
    CALL oft_lag_eval_all(oft_lagrange,i,quad%pts(:,m),lag_rop)
    CALL oft_h1_geval_all(oft_hgrad,i,quad%pts(:,m),hgrad_rop,goptmp)
    CALL oft_hcurl_eval_all(oft_hcurl,i,quad%pts(:,m),hcurl_rop,goptmp)
    CALL oft_hcurl_ceval_all(oft_hcurl,i,quad%pts(:,m),hcurl_cop,cgop)
    IF(build_si.AND.(.NOT.reg_solid(mesh%reg(i))))THEN
      CALL oft_lag_geval_all(oft_lagrange,i,quad%pts(:,m),xmhd_lag_gop,goptmp)
    END IF
    !
    call full_interp%interp(i,quad%pts(:,m),goptmp,fulltmp)
    CALL xmhd_interp_unpack(fulltmp,u0)
    !---Compute diagnostics
    pt_r = MAX(1.d-10,SUM(pt(ptind)**2))
    diag_vals(1) = diag_vals(1) + SUM(u0%B**2)*det
    mloc(:,1)=cross_product(pt,u0%B)
    diag_vals(3) = diag_vals(3) + mloc(xmhd_taxis,1)*det/pt_r
    mloc(:,1)=cross_product(pt,u0%J)
    diag_vals(4) = diag_vals(4) + mloc(xmhd_taxis,1)*det/pt_r
    IF(neq_present)THEN
      neq=0.d0
      do jr=1,oft_lagrange%nce
        neq = neq + lag_rop(jr)*neqin(j_lag(jr))
      end do
      neq = neq*den_scale
      diag_vals(2) = diag_vals(2) + neq*SUM(u0%V**2)*det
    ELSE
      neq=u0%N
      diag_vals(2) = diag_vals(2) + u0%N*SUM(u0%V**2)*det
    END IF
    diag_vals(5) = diag_vals(5) + u0%N*det
    diag_vals(6) = diag_vals(6) + u0%Ti*det
    diag_vals(7) = diag_vals(7) + u0%Te*det
!------------------------------------------------------------------------------
! Compute mass matrix
!------------------------------------------------------------------------------
    !---Compute M_bc (u)
    do jr=1,oft_hcurl%nce
      bc_loc(jr) = bc_loc(jr) + DOT_PRODUCT(hcurl_rop(:,jr),u0%B)*det
    end do
    !---Electron inertia
    IF(xmhd_hall.AND.(.NOT.reg_solid(mesh%reg(i))))THEN
      u0%J=u0%J*me_factor*elec_mass*det/(mu0*neq*elec_charge**2)
      do jr=1,oft_hcurl%nce
        bc_loc(jr) = bc_loc(jr) + DOT_PRODUCT(hcurl_cop(:,jr),u0%J)
      end do
    END IF
    !---Compute M_bg (u)
    do jr=1,oft_hgrad%nce
      bg_loc(jr) = bg_loc(jr) + DOT_PRODUCT(hgrad_rop(:,jr),u0%B)*det
    end do
    IF(reg_solid(mesh%reg(i)))CYCLE
    !---Compute F_{V,n,T) (u)
    do jr=1,oft_lagrange%nce
      lag_loc(jr,1:3) = lag_loc(jr,1:3) + lag_rop(jr)*u0%V*det
      IF(xmhd_adv_den)lag_loc(jr,4) = lag_loc(jr,4) + lag_rop(jr)*u0%N*det
      IF(xmhd_adv_temp)lag_loc(jr,5) = lag_loc(jr,5) + lag_rop(jr)*u0%Ti*det
      IF(xmhd_two_temp)te_loc(jr) = te_loc(jr) + lag_rop(jr)*u0%Te*det
    end do
    !---Semi-implicit modified velocity mass s*jac_dt^2*W(u_eq)*dV
    IF(build_si)THEN
      CALL eq_interp%interp(i,quad%pts(:,m),goptmp,fulltmp_eq)
      CALL xmhd_interp_unpack(fulltmp_eq,ueq)
      IF(den_floor>0.d0)ueq%N=MAX(den_floor,ueq%N)
      IF(temp_floor>0.d0)THEN
        ueq%Ti=MAX(temp_floor,ueq%Ti)
        ueq%Te=MAX(temp_floor,ueq%Te)
      END IF
      CALL xmhd_si_coeffs(ueq%N,ueq%Ti,ueq%Te,ueq%dN,ueq%dTi,ueq%dTe,xmhd_jcb,xmhd_adv_b, &
        xmhd_adv_den,xmhd_adv_temp,m_ion,temp_gamma,k_boltz,jac_dt,det, &
        xmhd_si,xmhd_si_sound,si_ca,si_cs,si_gp0,si_dp0)
      IF(si_ca>0.d0)THEN
        DO j=1,3
          dB0_si(:,j)=MATMUL(xmhd_lag_gop,xmhd_si_b_vlag(j_lag,j))
        END DO
      ELSE
        dB0_si=0.d0
      END IF
      CALL xmhd_si_flux(u0%V,u0%dV,ueq%B,dB0_si,ueq%J,si_ca,si_cs,si_gp0,si_dp0, &
        xmhd_si_full,si_f,umat)
      DO jr=1,oft_lagrange%nce
        lag_loc(jr,1:3) = lag_loc(jr,1:3) + lag_rop(jr)*si_f &
          + xmhd_lag_gop(1,jr)*umat(1,:) + xmhd_lag_gop(2,jr)*umat(2,:) + xmhd_lag_gop(3,jr)*umat(3,:)
      END DO
    END IF
!------------------------------------------------------------------------------
! End quadrature loop
!------------------------------------------------------------------------------
  end do
!------------------------------------------------------------------------------
! Add local contributions
!------------------------------------------------------------------------------
  ! Only cells on thread-partition boundaries need atomic updates (see xmhd_setup_cell_shared)
  !---B rows
  CALL xmhd_scatter_add(bcout,j_hcurl,bc_loc,xmhd_cell_shared(i))
  CALL xmhd_scatter_add(bgout,j_hgrad,bg_loc,xmhd_cell_shared(i))
  !---Lagrange rows (V,n,T)
  DO j=1,3
    CALL xmhd_scatter_add(vout(:,j),j_lag,lag_loc(:,j),xmhd_cell_shared(i),vel_scale)
  END DO
  IF(xmhd_adv_den)CALL xmhd_scatter_add(nout,j_lag,lag_loc(:,4),xmhd_cell_shared(i),den_scale)
  IF(xmhd_adv_temp)CALL xmhd_scatter_add(tout,j_lag,lag_loc(:,5),xmhd_cell_shared(i),temp_scale)
  IF(xmhd_two_temp)CALL xmhd_scatter_add(teout,j_lag,te_loc,xmhd_cell_shared(i),temp_scale)
end do
end do
!---Delete temporary matrices
deallocate(j_lag,j_hgrad,j_hcurl)
deallocate(lag_rop,hgrad_rop,hcurl_rop,hcurl_cop)
deallocate(bc_loc,bg_loc,lag_loc)
IF(xmhd_two_temp)deallocate(te_loc)
DEALLOCATE(xmhd_lag_gop)
NULLIFY(xmhd_lag_rop,xmhd_hgrad_rop,xmhd_hcurl_rop,xmhd_hcurl_cop)
!$omp end parallel
!------------------------------------------------------------------------------
! Boundary conditions
!------------------------------------------------------------------------------
IF(oft_debug_print(2))write(*,'(4X,A)')'Applying BCs'
CALL fem_dirichlet_vec(oft_hcurl,full_interp%bcurl_loc,bcout,oft_xmhd_ops%b1_bc)
CALL fem_dirichlet_vec(oft_hgrad,full_interp%bgrad_loc,bgout,oft_xmhd_ops%b2_bc)
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,4),nout,oft_xmhd_ops%n_bc)
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,5),tout,oft_xmhd_ops%t_bc)
IF(xmhd_two_temp)CALL fem_dirichlet_vec(oft_lagrange,full_interp%Te_loc,teout,oft_xmhd_ops%t_bc)
!------------------------------------------------------------------------------
! Velocity BC
!------------------------------------------------------------------------------
IF(xmhd_vbcdir)THEN
  !---Copy values for boundary terms
  !$omp parallel do private(j,mloc)
  DO i=1,oft_lagrange%nbe
    j=oft_lagrange%lbe(i)
    IF(oft_xmhd_ops%v_bc_type(j)<=1)CYCLE
    IF(.NOT.oft_lagrange%global%gbe(j))CYCLE
    CALL lag_vbc_tensor(oft_lagrange,j,oft_xmhd_ops%v_bc_type(j),mloc)
    vout(j,:)=MATMUL(mloc,vout(j,:))
    IF(.NOT.oft_lagrange%linkage%leo(i))CYCLE
    CALL lag_vbc_diag(oft_lagrange,j,oft_xmhd_ops%v_bc_type(j),mloc)
    vout(j,:)=vout(j,:)+MATMUL(mloc,full_interp%lf_loc(j,1:3))
  END DO
END IF
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,1),vout(:,1),(oft_xmhd_ops%v_bc_type==1))
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,2),vout(:,2),(ABS(oft_xmhd_ops%v_bc_type)==1))
CALL fem_dirichlet_vec(oft_lagrange,full_interp%lf_loc(:,3),vout(:,3),(ABS(oft_xmhd_ops%v_bc_type)==1))
!------------------------------------------------------------------------------
! Set result from local field values, summing contributions across seams
!------------------------------------------------------------------------------
CALL lagrange_vector_repack(oft_lagrange,vout,.TRUE.)
DO j=1,3
  CALL b%borrow_local(vacc,OFT_ACCESS_ACCUMULATE,2+j)
  vacc=vout(:,j)
  CALL b%release_local(vacc,OFT_ACCESS_ACCUMULATE,.FALSE.,2+j)
END DO
CALL b%release_local(bcout,OFT_ACCESS_ACCUMULATE,.FALSE.,1)
CALL b%release_local(bgout,OFT_ACCESS_ACCUMULATE,.FALSE.,2)
CALL b%release_local(nout,OFT_ACCESS_ACCUMULATE,.FALSE.,6)
IF(xmhd_two_temp)CALL b%release_local(teout,OFT_ACCESS_ACCUMULATE,.FALSE.,te_ind)
CALL b%release_local(tout,OFT_ACCESS_ACCUMULATE,.TRUE.,7) ! Completes accumulation (sum across seams)
!---Pack diagnostics
diag_vals(2)=diag_vals(2)
diag_vals(3:4)=diag_vals(3:4)/(2*pi)
diag_vals(5)=diag_vals(5)
self%diag_vals=oft_mpi_sum(diag_vals,7)
!------------------------------------------------------------------------------
! Destroy worker arrays
!------------------------------------------------------------------------------
DEALLOCATE(vout)
IF(ASSOCIATED(neqin))DEALLOCATE(neqin)
CALL full_interp%delete
IF(build_si)CALL eq_interp%delete
DEBUG_STACK_POP
end subroutine xmhd_massmatrix_apply
!------------------------------------------------------------------------------
!> Compute diagnostic values from fields
!------------------------------------------------------------------------------
subroutine xmhd_diag(u,diag_vals,ueq)
class(oft_vector), target, intent(inout) :: u !< Field for diagnostic evaluation
real(r8), intent(out) :: diag_vals(7) !< Resulting diagnostic values [7]
class(oft_vector), optional, intent(inout) :: ueq !< Equilibrium field (linear calculation)
integer(i4) :: i,ii,ip,j,m,jr,jc,jp,ptind(2)
integer(i4), allocatable :: j_lag(:),j_hgrad(:),j_hcurl(:)
real(r8), target, allocatable :: lag_rop(:),hgrad_rop(:,:),hcurl_rop(:,:),hcurl_cop(:,:)
real(r8), pointer, contiguous, dimension(:) :: neqin
real(r8), pointer, contiguous, dimension(:,:) :: vout
real(r8), pointer, dimension(:) :: vtmp
real(r8) :: mloc(3,3),goptmp(3,4),vol,f,det,cgop(3,6),fulltmp(40)
real(r8) :: neq,pt(3),pt_r
logical :: curved,neq_present
type(oft_quad_type), pointer :: quad
TYPE(xmhd_interp) :: full_interp
type(xmhd_loc_values) :: u0
DEBUG_STACK_PUSH
IF(oft_debug_print(1))write(*,'(2X,A)')'Apply xMHD mass matrix'
quad=>oft_hcurl%quad
!------------------------------------------------------------------------------
! Get local field values from source
!------------------------------------------------------------------------------
full_interp%u=>u
CALL full_interp%setup(mesh)
NULLIFY(neqin)
IF(PRESENT(ueq))THEN
  neq_present=.TRUE.
  CALL ueq%get_local(neqin,6)
ELSE
  neq_present=.FALSE.
END IF
!---Zero diagnostic values
diag_vals=0.d0
ptind=(/1,2/)
IF(xmhd_taxis==1)ptind(1)=3
IF(xmhd_taxis==2)ptind(2)=3
!------------------------------------------------------------------------------
! Apply metric function
!------------------------------------------------------------------------------
!$omp parallel private(det,j_lag,j_hgrad,j_hcurl,lag_rop,hgrad_rop,hcurl_rop, &
!$omp hcurl_cop,curved,goptmp,vol,j,m,jr,neq,pt,pt_r,cgop,u0,i,ii,fulltmp,mloc) &
!$omp reduction(+:diag_vals)
allocate(j_lag(oft_lagrange%nce),j_hgrad(oft_hgrad%nce),j_hcurl(oft_hcurl%nce))
allocate(lag_rop(oft_lagrange%nce),hgrad_rop(3,oft_hgrad%nce),hcurl_rop(3,oft_hcurl%nce))
allocate(hcurl_cop(3,oft_hcurl%nce))
!---Setup caching
xmhd_lag_rop=>lag_rop
ALLOCATE(xmhd_lag_gop(3,oft_lagrange%nce))
xmhd_lag_gop=0.d0
xmhd_hgrad_rop=>hgrad_rop
xmhd_hcurl_rop=>hcurl_rop
xmhd_hcurl_cop=>hcurl_cop
!---Loop over cells
!$omp do schedule(static)
DO ip=1,mesh%nparts
do ii=1,mesh%tloc_c(ip)%n
  i=mesh%tloc_c(ip)%v(ii)
  curved=cell_is_curved(mesh,i) ! Straight cell test
  !---Get local to global DOF mapping
  call oft_lagrange%ncdofs(i,j_lag)
  call oft_hgrad%ncdofs(i,j_hgrad)
  call oft_hcurl%ncdofs(i,j_hcurl)
!------------------------------------------------------------------------------
! Quadrature Loop
!------------------------------------------------------------------------------
  DO m=1,quad%np
!------------------------------------------------------------------------------
! Get local reconstructed operators
!------------------------------------------------------------------------------
    if(curved.OR.m==1)then
      call mesh%jacobian(i,quad%pts(:,m),goptmp,vol)
      call oft_hcurl_get_cgops(goptmp,cgop)
    end if
    pt=mesh%log2phys(i,quad%pts(:,m))
    det=vol*quad%wts(m)
    !---Lagrange elements
    CALL oft_lag_eval_all(oft_lagrange,i,quad%pts(:,m),lag_rop)
    CALL oft_h1_geval_all(oft_hgrad,i,quad%pts(:,m),hgrad_rop,goptmp)
    CALL oft_hcurl_eval_all(oft_hcurl,i,quad%pts(:,m),hcurl_rop,goptmp)
    CALL oft_hcurl_ceval_all(oft_hcurl,i,quad%pts(:,m),hcurl_cop,cgop)
    !
    call full_interp%interp(i,quad%pts(:,m),goptmp,fulltmp)
    CALL xmhd_interp_unpack(fulltmp,u0)
    !---Compute diagnostics
    pt_r = MAX(1.d-10,SUM(pt(ptind)**2))
    diag_vals(1) = diag_vals(1) + SUM(u0%B**2)*det
    mloc(:,1)=cross_product(pt,u0%B)
    diag_vals(3) = diag_vals(3) + mloc(xmhd_taxis,1)*det/pt_r
    mloc(:,1)=cross_product(pt,u0%J)
    diag_vals(4) = diag_vals(4) + mloc(xmhd_taxis,1)*det/pt_r
    IF(neq_present)THEN
      neq=0.d0
      do jr=1,oft_lagrange%nce
        neq = neq + lag_rop(jr)*neqin(j_lag(jr))
      end do
      neq = neq*den_scale
      diag_vals(2) = diag_vals(2) + neq*SUM(u0%V**2)*det
    ELSE
      neq = u0%N
      diag_vals(2) = diag_vals(2) + u0%N*SUM(u0%V**2)*det
    END IF
    diag_vals(5) = diag_vals(5) + u0%N*det
    diag_vals(6) = diag_vals(6) + u0%Ti*det
    diag_vals(7) = diag_vals(7) + u0%Te*det
  END DO
end do
end do
!---Delete temporary matrices
deallocate(j_lag,j_hgrad,j_hcurl)
deallocate(lag_rop,hgrad_rop,hcurl_rop,hcurl_cop)
DEALLOCATE(xmhd_lag_gop)
NULLIFY(xmhd_lag_rop,xmhd_hgrad_rop,xmhd_hcurl_rop,xmhd_hcurl_cop)
!$omp end parallel
!---Pack diagnostics
diag_vals(2)=diag_vals(2)
diag_vals(3:4)=diag_vals(3:4)/(2*pi)
diag_vals(5)=diag_vals(5)
diag_vals=oft_mpi_sum(diag_vals,7)
!------------------------------------------------------------------------------
! Destroy worker arrays
!------------------------------------------------------------------------------
IF(ASSOCIATED(neqin))DEALLOCATE(neqin)
CALL full_interp%delete
DEBUG_STACK_POP
end subroutine xmhd_diag
!------------------------------------------------------------------------------
!> Setup composite FE representation and ML environment
!------------------------------------------------------------------------------
subroutine xmhd_setup_rep
IF(oft_debug_print(1))WRITE(*,'(2X,A)')'Creating xMHD FE type'
!---Create FE representation
ML_xmhd_rep%nlevels=xmhd_ML_hcurl%nlevels
ML_xmhd_rep%nfields=7
IF(xmhd_two_temp)THEN
  ML_xmhd_rep%nfields=ML_xmhd_rep%nfields+1
  te_ind=ML_xmhd_rep%nfields
END IF
IF(d2_dens>0.d0)THEN
  ML_xmhd_rep%nfields=ML_xmhd_rep%nfields+1
  n2_ind=ML_xmhd_rep%nfields
END IF
IF(eta_hyper>0.d0)THEN
  ML_xmhd_rep%nfields=ML_xmhd_rep%nfields+1
  j2_ind=ML_xmhd_rep%nfields
END IF
ALLOCATE(ML_xmhd_rep%ml_fields(ML_xmhd_rep%nfields))
ALLOCATE(ML_xmhd_rep%field_tags(ML_xmhd_rep%nfields))
ML_xmhd_rep%ml_fields(1)%ml=>xmhd_ML_hcurl
ML_xmhd_rep%field_tags(1)='Bc'
ML_xmhd_rep%ml_fields(2)%ml=>xmhd_ML_H1grad
ML_xmhd_rep%field_tags(2)='Bg'
ML_xmhd_rep%ml_fields(3)%ml=>xmhd_ML_lagrange
ML_xmhd_rep%field_tags(3)='Vx'
ML_xmhd_rep%ml_fields(4)%ml=>xmhd_ML_lagrange
ML_xmhd_rep%field_tags(4)='Vy'
ML_xmhd_rep%ml_fields(5)%ml=>xmhd_ML_lagrange
ML_xmhd_rep%field_tags(5)='Vz'
ML_xmhd_rep%ml_fields(6)%ml=>xmhd_ML_lagrange
ML_xmhd_rep%field_tags(6)='n'
ML_xmhd_rep%ml_fields(7)%ml=>xmhd_ML_lagrange
ML_xmhd_rep%field_tags(7)='T'
IF(xmhd_two_temp)THEN
  ML_xmhd_rep%ml_fields(te_ind)%ml=>xmhd_ML_lagrange
  ML_xmhd_rep%field_tags(te_ind)='Te'
END IF
IF(n2_ind>0)THEN
  ML_xmhd_rep%ml_fields(n2_ind)%ml=>xmhd_ML_lagrange
  ML_xmhd_rep%field_tags(n2_ind)='n2'
END IF
IF(j2_ind>0)THEN
  ML_xmhd_rep%ml_fields(j2_ind)%ml=>xmhd_ML_hcurl
  ML_xmhd_rep%field_tags(j2_ind)='j2'
END IF
call ML_xmhd_rep%setup()
xmhd_rep=>ML_xmhd_rep%current_level
!---Declare legacy variables
xmhd_blevel=xmhd_ML_hcurl%blevel
xmhd_nlevels=xmhd_ML_hcurl%nlevels
xmhd_level=xmhd_ML_hcurl%level
IF(xmhd_minlev<0)xmhd_minlev=xmhd_nlevels
!---Setup Block-Schur sub-field composite representations if enabled
IF(xmhd_use_schur)THEN
  xmhd_schur_nb=2
  xmhd_schur_b_fields=(/1, 2, 0/)
  IF(j2_ind>0)THEN
    xmhd_schur_nb=3
    xmhd_schur_b_fields(3)=j2_ind
  END IF
  ML_schur_B%nlevels=xmhd_ML_hcurl%nlevels
  ML_schur_B%nfields=xmhd_schur_nb
  ALLOCATE(ML_schur_B%ml_fields(xmhd_schur_nb),ML_schur_B%field_tags(xmhd_schur_nb))
  ML_schur_B%ml_fields(1)%ml=>xmhd_ML_hcurl
  ML_schur_B%field_tags(1)='Bc'
  ML_schur_B%ml_fields(2)%ml=>xmhd_ML_H1grad
  ML_schur_B%field_tags(2)='Bg'
  IF(j2_ind>0)THEN
    ML_schur_B%ml_fields(3)%ml=>xmhd_ML_hcurl
    ML_schur_B%field_tags(3)='j2'
  END IF
  CALL ML_schur_B%setup()
  ML_schur_V%nlevels=xmhd_ML_lagrange%nlevels
  ML_schur_V%nfields=3
  ALLOCATE(ML_schur_V%ml_fields(3),ML_schur_V%field_tags(3))
  ML_schur_V%ml_fields(1)%ml=>xmhd_ML_lagrange
  ML_schur_V%ml_fields(2)%ml=>xmhd_ML_lagrange
  ML_schur_V%ml_fields(3)%ml=>xmhd_ML_lagrange
  ML_schur_V%field_tags=(/'Vx','Vy','Vz'/)
  CALL ML_schur_V%setup()
  xmhd_schur_has_s=(xmhd_adv_den.OR.xmhd_adv_temp)
  xmhd_schur_ns=0
  xmhd_schur_s_fields=0
  IF(xmhd_schur_has_s)THEN
    xmhd_schur_ns=2
    xmhd_schur_s_fields(1)=6
    xmhd_schur_s_fields(2)=7
    IF(xmhd_two_temp)THEN
      xmhd_schur_ns=xmhd_schur_ns+1
      xmhd_schur_s_fields(xmhd_schur_ns)=te_ind
    END IF
    IF(n2_ind>0)THEN
      xmhd_schur_ns=xmhd_schur_ns+1
      xmhd_schur_s_fields(xmhd_schur_ns)=n2_ind
    END IF
    ML_schur_S%nlevels=xmhd_ML_lagrange%nlevels
    ML_schur_S%nfields=xmhd_schur_ns
    ALLOCATE(ML_schur_S%ml_fields(xmhd_schur_ns),ML_schur_S%field_tags(xmhd_schur_ns))
    ML_schur_S%ml_fields(1)%ml=>xmhd_ML_lagrange
    ML_schur_S%field_tags(1)='n'
    ML_schur_S%ml_fields(2)%ml=>xmhd_ML_lagrange
    ML_schur_S%field_tags(2)='T'
    IF(xmhd_two_temp)THEN
      ML_schur_S%ml_fields(3)%ml=>xmhd_ML_lagrange
      ML_schur_S%field_tags(3)='Te'
    END IF
    IF(n2_ind>0)THEN
      ML_schur_S%ml_fields(xmhd_schur_ns)%ml=>xmhd_ML_lagrange
      ML_schur_S%field_tags(xmhd_schur_ns)='n2'
    END IF
    CALL ML_schur_S%setup()
  END IF
END IF
end subroutine xmhd_setup_rep
!------------------------------------------------------------------------------
!> Set the current level for xMHD model
!------------------------------------------------------------------------------
subroutine xmhd_set_level(level)
integer(i4), intent(in) :: level !< Desired level
if(level>xmhd_ML_hcurl%nlevels.OR.level<=0)then
  call oft_abort('Invalid FE level','xmhd_set_level',__FILE__)
end if
! if(level<mg_mesh%mgdim)then
!   call multigrid_level(mg_mesh,level)
! else
!   call multigrid_level(mg_mesh,mg_mesh%mgdim)
! end if
CALL ML_xmhd_rep%set_level(level)
xmhd_rep=>ML_xmhd_rep%current_level
IF(xmhd_use_schur)THEN
  CALL ML_schur_B%set_level(level)
  CALL ML_schur_V%set_level(level)
  IF(xmhd_schur_has_s)CALL ML_schur_S%set_level(level)
END IF
!---
CALL xmhd_ML_lagrange%set_level(level)
IF(ASSOCIATED(xmhd_ML_vlagrange))CALL xmhd_ML_vlagrange%set_level(level)
IF(.NOT.oft_3D_lagrange_cast(oft_lagrange,xmhd_ML_lagrange%current_level))CALL oft_abort("Invalid FE object","xmhd_set_level",__FILE__)
CALL xmhd_ML_hcurl_grad%set_level(level,propogate=.TRUE.)
IF(.NOT.oft_3D_hcurl_cast(oft_hcurl,xmhd_ML_hcurl%current_level))CALL oft_abort("Invalid Curl FE object","xmhd_run",__FILE__)
IF(.NOT.oft_3D_h1_cast(oft_hgrad,xmhd_ML_H1grad%current_level))CALL oft_abort("Invalid Grad FE object","xmhd_run",__FILE__)
xmhd_level=level
mesh=>oft_lagrange%mesh ! Mesh for the active level (coarser on geometric MG levels)
oft_xmhd_ops=>oft_xmhd_ops_ML(xmhd_level)
end subroutine xmhd_set_level
!------------------------------------------------------------------------------
!> Update Jacobian matrices on all levels with new fields
!------------------------------------------------------------------------------
subroutine xmhd_mfnk_update(uin)
class(oft_vector), target, intent(inout) :: uin !< Current field
IF(oft_debug_print(1))write(*,*)'Updating xMHD MF-Jacobian'
CALL mfmat%update(uin)
END SUBROUTINE xmhd_mfnk_update
!------------------------------------------------------------------------------
!> Setup interpolator for xMHD solution fields
!!
!! - Fetches local vector values for interpolation
!------------------------------------------------------------------------------
subroutine xmhd_interp_setup(self,mesh)
CLASS(xmhd_interp), INTENT(inout) :: self !< Interpolation object
class(oft_mesh), target, intent(inout) :: mesh
INTEGER(i4) :: i
REAL(r8), POINTER, DIMENSION(:) :: vtmp
!---Set FEM links
self%grad_rep=>oft_hgrad
self%curl_rep=>oft_hcurl
self%lag_rep=>oft_lagrange
self%mesh=>mesh
!---Get local slice
CALL self%u%get_local(self%bcurl_loc,1)
CALL self%u%get_local(self%bgrad_loc,2)
IF(.NOT.ASSOCIATED(self%lf_loc))THEN
  ALLOCATE(self%lf_loc(self%lag_rep%ne,5))
  IF(xmhd_two_temp)ALLOCATE(self%Te_loc(self%lag_rep%ne))
  IF(j2_ind>0)ALLOCATE(self%J2_loc(self%curl_rep%ne))
  IF(n2_ind>0)ALLOCATE(self%N2_loc(self%lag_rep%ne))
END IF
vtmp=>self%lf_loc(:,1)
CALL self%u%get_local(vtmp,3)
vtmp=>self%lf_loc(:,2)
CALL self%u%get_local(vtmp,4)
vtmp=>self%lf_loc(:,3)
CALL self%u%get_local(vtmp,5)
CALL lagrange_vector_unpack(oft_lagrange,self%lf_loc(:,1:3),.TRUE.)
vtmp=>self%lf_loc(:,4)
CALL self%u%get_local(vtmp,6)
vtmp=>self%lf_loc(:,5)
CALL self%u%get_local(vtmp,7)
IF(xmhd_two_temp)CALL self%u%get_local(self%Te_loc,te_ind)
IF(j2_ind>0)CALL self%u%get_local(self%J2_loc,j2_ind)
IF(n2_ind>0)CALL self%u%get_local(self%N2_loc,n2_ind)
!---Allocate thread cache
IF(.NOT.ASSOCIATED(self%cache))THEN
  ALLOCATE(self%cache(oft_env%nthreads))
  DO i=1,oft_env%nthreads
    ALLOCATE(self%cache(i)%bcurl(self%curl_rep%nce))
    ALLOCATE(self%cache(i)%bgrad(self%grad_rep%nce))
    ALLOCATE(self%cache(i)%lf(self%lag_rep%nce,5))
    IF(xmhd_two_temp)ALLOCATE(self%cache(i)%Te(self%lag_rep%nce))
    IF(j2_ind>0)ALLOCATE(self%cache(i)%J2(self%curl_rep%nce))
    IF(n2_ind>0)ALLOCATE(self%cache(i)%N2(self%lag_rep%nce))
    self%cache(i)%cell=-1
    self%cache(i)%bcurl=0.d0
    self%cache(i)%bgrad=0.d0
    self%cache(i)%lf=0.d0
    IF(xmhd_two_temp)self%cache(i)%Te=0.d0
    IF(j2_ind>0)self%cache(i)%J2=0.d0
    IF(n2_ind>0)self%cache(i)%N2=0.d0
  END DO
END IF
end subroutine xmhd_interp_setup
!------------------------------------------------------------------------------
!> Destroy interpolator for xMHD solution fields
!------------------------------------------------------------------------------
subroutine xmhd_interp_delete(self)
class(xmhd_interp), intent(inout) :: self !< Interpolation object
INTEGER(i4) :: i
!---Destroy locals
IF(ASSOCIATED(self%bgrad_loc))THEN
  DEALLOCATE(self%bgrad_loc,self%bcurl_loc,self%lf_loc)
  IF(xmhd_two_temp)DEALLOCATE(self%Te_loc)
  IF(j2_ind>0)DEALLOCATE(self%J2_loc)
  IF(n2_ind>0)DEALLOCATE(self%N2_loc)
END IF
IF(ASSOCIATED(self%cache))THEN
  DO i=1,oft_env%nthreads
    DEALLOCATE(self%cache(i)%bcurl)
    DEALLOCATE(self%cache(i)%bgrad)
    DEALLOCATE(self%cache(i)%lf)
    IF(xmhd_two_temp)DEALLOCATE(self%cache(i)%Te)
    IF(j2_ind>0)DEALLOCATE(self%cache(i)%J2)
    IF(n2_ind>0)DEALLOCATE(self%cache(i)%N2)
  END DO
  DEALLOCATE(self%cache)
END IF
NULLIFY(self%curl_rep,self%grad_rep,self%lag_rep,self%u)
end subroutine xmhd_interp_delete
!------------------------------------------------------------------------------
!> Reconstruct xMHD solution fields
!------------------------------------------------------------------------------
subroutine xmhd_interp_apply(self,cell,f,gop,val)
class(xmhd_interp), intent(inout) :: self !< Interpolation object
integer(i4), intent(in) :: cell !< Cell for interpolation
real(r8), intent(in) :: f(:) !< Position in cell in logical coord [4]
real(r8), intent(in) :: gop(3,4) !< Logical gradient vectors at f [3,4]
real(r8), intent(out) :: val(:) !< Reconstructed field at f [26-40, depending on enabled fields]
integer(i4), allocatable :: j(:)
integer(i4) :: jc,k
real(r8) :: b0(3),j0(3),cgop(3,6),Te,dTe(3),tmp,vtmp(3)
real(r8) :: N2,dN2(3),J2(3),J2c(3),lf0(5),dlf0(3,5)
real(r8), allocatable :: lag_rop(:),lag_gop(:,:)
real(r8), allocatable :: hcurl_rop(:,:),hcurl_cop(:,:),hgrad_rop(:,:)
type(xmhd_interp_cache), pointer :: tloc
DEBUG_STACK_PUSH
IF(.NOT.ASSOCIATED(self%bgrad_loc))CALL oft_abort('Setup has not been called!', &
  'xmhd_interp_apply',__FILE__)
!---Pull cache
tloc=>self%cache(oft_tid+1)
IF(tloc%cell/=cell)THEN
  allocate(j(self%curl_rep%nce))
  call self%curl_rep%ncdofs(cell,j)
  do jc=1,self%curl_rep%nce
    tloc%bcurl(jc)=self%bcurl_loc(j(jc))
    IF(j2_ind>0)tloc%J2(jc)=self%J2_loc(j(jc))
  end do
  deallocate(j)
  allocate(j(self%grad_rep%nce))
  call self%grad_rep%ncdofs(cell,j)
  do jc=1,self%grad_rep%nce
    tloc%bgrad(jc)=self%bgrad_loc(j(jc))
  end do
  deallocate(j)
  allocate(j(self%lag_rep%nce))
  call self%lag_rep%ncdofs(cell,j)
  do jc=1,self%lag_rep%nce
    tloc%lf(jc,:)=self%lf_loc(j(jc),:)
    IF(xmhd_two_temp)tloc%Te(jc)=self%Te_loc(j(jc))
    IF(n2_ind>0)tloc%N2(jc)=self%N2_loc(j(jc))
  end do
  deallocate(j)
  tloc%cell=cell
END IF
!---
lf0=0.d0; dlf0=0.d0; b0=0.d0; j0=0.d0;
Te=0.d0; dTe=0.d0
N2=0.d0; dN2=0.d0
J2=0.d0; J2c=0.d0
IF(ASSOCIATED(xmhd_lag_rop))THEN
  !---Reconstruct velocity field and shear tensor
  DO k=1,5
    tmp=0.d0
    vtmp=0.d0
    !!$omp simd reduction(+:tmp,vtmp)
    DO jc=1,self%lag_rep%nce
      tmp = tmp + tloc%lf(jc,k)*xmhd_lag_rop(jc)
      vtmp = vtmp + tloc%lf(jc,k)*xmhd_lag_gop(:,jc)
    END DO
    lf0(k)=tmp
    dlf0(:,k)=vtmp
  END DO
  IF(xmhd_two_temp)THEN
    !!$omp simd reduction(+:Te,dTe)
    DO jc=1,self%lag_rep%nce
      Te = Te + tloc%Te(jc)*xmhd_lag_rop(jc)
      dTe = dTe + tloc%Te(jc)*xmhd_lag_gop(:,jc)
    END DO
  END IF
  IF(n2_ind>0)THEN
    !!$omp simd reduction(+:N2,dN2)
    DO jc=1,self%lag_rep%nce
      N2 = N2 + tloc%N2(jc)*xmhd_lag_rop(jc)
      dN2 = dN2 + tloc%N2(jc)*xmhd_lag_gop(:,jc)
    END DO
  END IF
  !---Reconstruct magnetic field
  !!$omp simd reduction(+:b0)
  do jc=1,self%grad_rep%nce
    b0 = b0 + tloc%bgrad(jc)*xmhd_hgrad_rop(:,jc)
  end do
  !---Reconstruct magnetic field and current density
  !!$omp simd reduction(+:b0,j0)
  do jc=1,self%curl_rep%nce
    b0 = b0 + tloc%bcurl(jc)*xmhd_hcurl_rop(:,jc)
    j0 = j0 + tloc%bcurl(jc)*xmhd_hcurl_cop(:,jc)
  end do
  IF(j2_ind>0)THEN
    !!$omp simd reduction(+:J2,J2c)
    do jc=1,self%curl_rep%nce
      J2 = J2 + tloc%J2(jc)*xmhd_hcurl_rop(:,jc)
      J2c = J2c + tloc%J2(jc)*xmhd_hcurl_cop(:,jc)
    end do
  END IF
ELSE
  !---Lagrange elements
  ALLOCATE(lag_rop(self%lag_rep%nce),lag_gop(3,self%lag_rep%nce))
  CALL oft_lag_eval_all(self%lag_rep,cell,f,lag_rop)
  CALL oft_lag_geval_all(self%lag_rep,cell,f,lag_gop,gop)
  DO k=1,5
    tmp=0.d0
    vtmp=0.d0
    !!$omp simd reduction(+:tmp,vtmp)
    DO jc=1,self%lag_rep%nce
      tmp = tmp + tloc%lf(jc,k)*lag_rop(jc)
      vtmp = vtmp + tloc%lf(jc,k)*lag_gop(:,jc)
    END DO
    lf0(k)=tmp
    dlf0(:,k)=vtmp
  END DO
  IF(xmhd_two_temp)THEN
    !!$omp simd reduction(+:Te,dTe)
    DO jc=1,self%lag_rep%nce
      Te = Te + tloc%Te(jc)*lag_rop(jc)
      dTe = dTe + tloc%Te(jc)*lag_gop(:,jc)
    END DO
  END IF
  IF(n2_ind>0)THEN
    !!$omp simd reduction(+:N2,dN2)
    DO jc=1,self%lag_rep%nce
      N2 = N2 + tloc%N2(jc)*lag_rop(jc)
      dN2 = dN2 + tloc%N2(jc)*lag_gop(:,jc)
    END DO
  END IF
  DEALLOCATE(lag_rop,lag_gop)
  !---Grad(H^1) elements
  ALLOCATE(hgrad_rop(3,self%grad_rep%nce))
  CALL oft_h1_geval_all(self%grad_rep,cell,f,hgrad_rop,gop)
  !---Reconstruct magnetic field
  !!$omp simd reduction(+:b0)
  do jc=1,self%grad_rep%nce
    b0 = b0 + tloc%bgrad(jc)*hgrad_rop(:,jc)
  end do
  DEALLOCATE(hgrad_rop)
  !---H(Curl) elements
  CALL oft_hcurl_get_cgops(gop,cgop)
  ALLOCATE(hcurl_rop(3,self%curl_rep%nce),hcurl_cop(3,self%curl_rep%nce))
  CALL oft_hcurl_eval_all(self%curl_rep,cell,f,hcurl_rop,gop)
  CALL oft_hcurl_ceval_all(self%curl_rep,cell,f,hcurl_cop,cgop)
  !---Reconstruct magnetic field and current density
  !!$omp simd reduction(+:b0,j0)
  do jc=1,self%curl_rep%nce
    b0 = b0 + tloc%bcurl(jc)*hcurl_rop(:,jc)
    j0 = j0 + tloc%bcurl(jc)*hcurl_cop(:,jc)
  end do
  IF(j2_ind>0)THEN
    !!$omp simd reduction(+:J2,J2c)
    do jc=1,self%curl_rep%nce
      J2 = J2 + tloc%J2(jc)*hcurl_rop(:,jc)
      J2c = J2c + tloc%J2(jc)*hcurl_cop(:,jc)
    end do
  END IF
  DEALLOCATE(hcurl_rop,hcurl_cop)
END IF
!---Pack
val(1:5)=lf0 ! (Vx, Vy, Vz, N, Ti)
val(6:14)=RESHAPE(dlf0(:,1:3),(/9/)) ! dV_i / dx_j
val(15:17)=dlf0(:,4) ! dN / dx_j
val(18:20)=dlf0(:,5) ! dTi /dx_j
val(21:23)=b0
val(24:26)=j0
!---Optional fields at fixed offsets (entries for disabled fields are zeroed)
val(27:)=0.d0 ! Zero-length when only the base fields are requested
IF(xmhd_two_temp)THEN
  val(27) = Te
  val(28:30) = dTe
END IF
IF(n2_ind>0)THEN
  val(31) = N2
  val(32:34) = dN2
END IF
IF(j2_ind>0)THEN
  val(35:37) = J2
  val(38:40) = J2c
END IF
DEBUG_STACK_POP
end subroutine xmhd_interp_apply
!------------------------------------------------------------------------------
!> Unpack interpolation fields into xMHD field structure
!------------------------------------------------------------------------------
subroutine xmhd_interp_unpack(vals,vloc)
real(r8), intent(in) :: vals(40) !< Packed fields [40]
type(xmhd_loc_values), intent(out) :: vloc !< Unpacked fields
!---Unpack
vloc%V = vals(1:3)*vel_scale
vloc%dV = RESHAPE(vals(6:14),(/3,3/))*vel_scale
vloc%N = vals(4)*den_scale; vloc%dN = vals(15:17)*den_scale
vloc%Ti = vals(5)*temp_scale; vloc%dTi = vals(18:20)*temp_scale
vloc%B = vals(21:23); vloc%J = vals(24:26)
IF(xmhd_two_temp)THEN
  vloc%Te = vals(27)*temp_scale; vloc%dTe = vals(28:30)*temp_scale
ELSE
  vloc%Te = te_factor*vloc%Ti; vloc%dTe = te_factor*vloc%dTi
END IF
IF(n2_ind>0)THEN
  vloc%N2 = vals(31)*n2_scale
  vloc%dN2 = vals(32:34)*n2_scale
END IF
IF(j2_ind>0)THEN
  vloc%J2 = vals(35:37)*j2_scale
  vloc%J2c = vals(38:40)*j2_scale
END IF
end subroutine xmhd_interp_unpack
!------------------------------------------------------------------------------
!> Update Jacobian matrices on all levels with new solution
!------------------------------------------------------------------------------
subroutine xmhd_set_ops(uin)
class(oft_vector), target, intent(inout) :: uin !< Current solution
TYPE(xmhd_interp) :: full_interp,ref_interp
TYPE(cc_interp) :: fullcc_interp
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: fullcc,fullcctmp
integer(i4) :: i,l,k,levelin,minlev,qorder,nfields
LOGICAL :: si_ref,use_qc,jqc_ok
TYPE(xmhd_qcache_data), POINTER :: fqc
type(oft_timer) :: mytimer
IF(xmhd_skip_update)THEN
  xmhd_skip_update=.FALSE.
  RETURN
END IF
IF(oft_debug_print(1))write(*,'(2X,A)')'Update xMHD Jacobians'
!------------------------------------------------------------------------------
! Setup interpolators
!------------------------------------------------------------------------------
NULLIFY(fullcc,fullcctmp)
full_interp%u=>uin
CALL full_interp%setup(mesh)
si_ref=((xmhd_si>0.d0).OR.(xmhd_si_sound>0.d0)).AND.ASSOCIATED(xmhd_si_ref)
IF(si_ref)THEN
  ref_interp%u=>xmhd_si_ref
  CALL ref_interp%setup(mesh)
END IF
!------------------------------------------------------------------------------
! Construct Jacobian on each sublevel
!------------------------------------------------------------------------------
levelin=xmhd_level
minlev=xmhd_minlev
qorder=oft_hcurl%order
!---Quadrature-point caches (xmhd_qcache=1): finest level, then coarse polynomial levels on its geometry
use_qc=(xmhd_qcache==1).AND.(levelin==xmhd_nlevels)
IF(use_qc)THEN
  IF(.NOT.xmhd_qcache_valid(oft_xmhd_ops%qc))CALL xmhd_qcache_setup(oft_xmhd_ops)
  fqc=>oft_xmhd_ops%qc
END IF
!---Size cell-centered storage to the last enabled field in the packed layout (see xmhd_interp_apply)
nfields=26
IF(xmhd_two_temp)nfields=30
IF(n2_ind>0)nfields=34
IF(j2_ind>0)nfields=40
do i=levelin,minlev,-1
  call xmhd_set_level(i)
!------------------------------------------------------------------------------
! Level is on finest mesh, use full field representations
!------------------------------------------------------------------------------
  if(oft_lagrange%mesh%nc==mg_mesh%meshes(mg_mesh%mgdim)%nc)then
    IF(use_qc.AND.(i<levelin))THEN
      jqc_ok=xmhd_qcache_valid(oft_xmhd_ops%qc)
      IF(jqc_ok)THEN
        IF(xmhd_coarse_quad)THEN
          jqc_ok=ASSOCIATED(oft_xmhd_ops%qc%rec)
          IF(jqc_ok)jqc_ok=ASSOCIATED(oft_xmhd_ops%qc%rec%lag_fe,fqc%lag_fe)
        ELSE
          jqc_ok=ASSOCIATED(oft_xmhd_ops%qc%geom,fqc%geom)
        END IF
      END IF
      IF(.NOT.jqc_ok)CALL xmhd_jcache_setup(oft_xmhd_ops,fqc)
    END IF
    !---Construct Jacobian
    IF(si_ref)THEN
      call xmhd_build_ops(full_interp,ref_interp)
    ELSE
      call xmhd_build_ops(full_interp)
    END IF
    !---Average on lowest level to cell centers
    if(oft_lagrange%order==1.AND.i>xmhd_minlev)then
      allocate(fullcc(nfields,mesh%nc))
      call fem_avg_bcc(mesh,full_interp,fullcc,qorder,n=nfields)
    end if
!------------------------------------------------------------------------------
! Level is on coarse mesh, average fields to coarser grid
!------------------------------------------------------------------------------
  else
    !---Create cell centered storage
    if(ASSOCIATED(fullcctmp))DEALLOCATE(fullcctmp)
    allocate(fullcctmp(nfields,mesh%nc))
    !---Transfer from distributed to local grid
    if(xmhd_ML_lagrange%level==xmhd_ML_lagrange%blevel)then
      call multigrid_base_pushcc(mg_mesh,fullcc,fullcctmp,nfields)
    !---Average values to over child cells
    else
      !$omp parallel do private(k)
      do l=1,mesh%nc
        fullcctmp(:,l)=0.d0
        do k=1,8
          fullcctmp(:,l)=fullcctmp(:,l)+fullcc(:,8*(l-1)+k)/8.d0
        end do
      end do
    end if
    !---Switch storage pointers
    DEALLOCATE(fullcc)
    fullcc=>fullcctmp
    NULLIFY(fullcctmp)
    !---Setup interpolation
    fullcc_interp%bcc=>fullcc
    !---Construct Jacobian
    call xmhd_build_ops(fullcc_interp)
  end if
end do
!------------------------------------------------------------------------------
! Cleanup temporary storage
!------------------------------------------------------------------------------
if(ASSOCIATED(fullcc))deallocate(fullcc)
if(ASSOCIATED(fullcctmp))deallocate(fullcctmp)
call full_interp%delete()
IF(si_ref)CALL ref_interp%delete()
call xmhd_set_level(levelin)
end subroutine xmhd_set_ops
!------------------------------------------------------------------------------
!> Create new xMHD solution vector
!------------------------------------------------------------------------------
subroutine oft_xmhd_create(new,level,cache,native)
class(oft_vector), pointer, intent(out) :: new !< Vector to create
integer(i4), optional, intent(in) :: level !< FE level (optional)
logical, optional, intent(in) :: cache !< Allow caching? (optional)
logical, optional, intent(in) :: native !< Force native representation? (optional)
DEBUG_STACK_PUSH
CALL ML_xmhd_rep%vec_create(new,level=level,cache=cache,native=native)
DEBUG_STACK_POP
end subroutine oft_xmhd_create
!------------------------------------------------------------------------------
!> Save xMHD solution state to a restart file
!------------------------------------------------------------------------------
subroutine oft_xmhd_rst_save(u,t,dt,filename,path,handle)
class(oft_vector), pointer, intent(inout) :: u !< Solution to save
real(r8), intent(in) :: t !< Current solution time
real(r8), intent(in) :: dt !< Current timestep
character(LEN=*), intent(in) :: filename !< Name of restart file
character(LEN=*), intent(in) :: path !< Path to store solution vector in file
!> Open file handle for `filename` (optional, must be opened with `local=.FALSE.`).
!! If not present `filename` is created, replacing any existing file.
type(hdf5_file), optional, intent(inout) :: handle
type(hdf5_file) :: rst_fh
DEBUG_STACK_PUSH
IF(PRESENT(handle))THEN
  CALL rst_save_fh(handle)
ELSE
  !---Create file and write all data while open (collective)
  CALL hdf5_open_file(rst_fh,filename,create=.TRUE.,local=.FALSE.)
  CALL rst_save_fh(rst_fh)
  CALL hdf5_close_file(rst_fh)
END IF
DEBUG_STACK_POP
CONTAINS
!> Write restart data to open file
subroutine rst_save_fh(fh)
type(hdf5_file), intent(inout) :: fh !< Open file handle
CALL xmhd_rep%vec_save(u,filename,path,handle=fh)
CALL hdf5_write(t,filename,'t',handle=fh)
CALL hdf5_write(dt,filename,'dt',handle=fh)
CALL hdf5_write(xmhd_rst_version,filename,'xMHD_Version',handle=fh)
!---Save scales
CALL hdf5_write(vel_scale,filename,'vel_scale',handle=fh)
CALL hdf5_write(den_scale,filename,'den_scale',handle=fh)
CALL hdf5_write(temp_scale,filename,'temp_scale',handle=fh)
IF(n2_ind>0)CALL hdf5_write(n2_scale,filename,'n2_scale',handle=fh)
IF(j2_ind>0)CALL hdf5_write(j2_scale,filename,'j2_scale',handle=fh)
end subroutine rst_save_fh
end subroutine oft_xmhd_rst_save
!------------------------------------------------------------------------------
!> Load xMHD solution state from a restart file
!------------------------------------------------------------------------------
subroutine oft_xmhd_rst_load(u,filename,path,t,dt,rst_version_out,handle)
class(oft_vector), pointer, intent(inout) :: u !< Solution to load
character(LEN=*), intent(in) :: filename !< Name of restart file
character(LEN=*), intent(in) :: path !< Path to store solution vector in file
real(r8), optional, intent(out) :: t !< Time of loaded solution
real(r8), optional, intent(out) :: dt !< Timestep at loaded time
integer(i4), optional, intent(out) :: rst_version_out !< Version number
!> Open file handle for `filename` (optional, must be opened with `local=.FALSE.`)
type(hdf5_file), optional, intent(inout) :: handle
type(hdf5_file) :: rst_fh
integer(i4) :: i,rst_version
real(r8) :: scale_tmp
real(r8), pointer, dimension(:) :: stmp
DEBUG_STACK_PUSH
IF(PRESENT(handle))THEN
  CALL rst_load_fh(handle)
ELSE
  !---Open file once and read all data (collective)
  CALL hdf5_open_file(rst_fh,filename,readonly=.TRUE.,local=.FALSE.)
  CALL rst_load_fh(rst_fh)
  CALL hdf5_close_file(rst_fh)
END IF
DEBUG_STACK_POP
CONTAINS
!> Read restart data from open file
subroutine rst_load_fh(fh)
type(hdf5_file), intent(inout) :: fh !< Open file handle
CALL xmhd_rep%vec_load(u,filename,path,handle=fh)
IF(PRESENT(t))CALL hdf5_read(t,filename,'t',handle=fh)
IF(PRESENT(dt))CALL hdf5_read(dt,filename,'dt',handle=fh)
CALL hdf5_read(rst_version,filename,'xMHD_Version',handle=fh)
IF(PRESENT(rst_version_out))rst_version_out=rst_version
!---Rescale if necessary scales
IF(rst_version>2)THEN
  CALL hdf5_read(scale_tmp,filename,'vel_scale',handle=fh)
ELSE
  scale_tmp=1.d3
END IF
IF(vel_scale<0.d0)vel_scale=scale_tmp
IF(scale_tmp/=vel_scale)THEN
  NULLIFY(stmp)
  DO i=3,5
    CALL u%get_local(stmp, i)
    stmp=stmp*scale_tmp/vel_scale
    CALL u%restore_local(stmp, i)
  END DO
  DEALLOCATE(stmp)
END IF
IF(rst_version>3.OR.(rst_version>2.AND.hdf5_field_exist(filename,'temp_scale',handle=fh)))THEN
  CALL hdf5_read(scale_tmp,filename,'temp_scale',handle=fh)
ELSE
  scale_tmp=1.d0
END IF
IF(temp_scale<0.d0)temp_scale=scale_tmp
IF(scale_tmp/=temp_scale)THEN
  NULLIFY(stmp)
  CALL u%get_local(stmp, 7)
  stmp=stmp*scale_tmp/temp_scale
  CALL u%restore_local(stmp, 7)
  IF(xmhd_two_temp)THEN
    CALL u%get_local(stmp, te_ind)
    stmp=stmp*scale_tmp/temp_scale
    CALL u%restore_local(stmp, te_ind)
  END IF
  DEALLOCATE(stmp)
END IF
IF(rst_version>2)THEN
  CALL hdf5_read(scale_tmp,filename,'den_scale',handle=fh)
  IF(den_scale<0.d0)den_scale=scale_tmp
  IF(scale_tmp/=den_scale)THEN
    NULLIFY(stmp)
    CALL u%get_local(stmp, 6)
    stmp=stmp*scale_tmp/den_scale
    CALL u%restore_local(stmp, 6)
    DEALLOCATE(stmp)
  END IF
  IF(n2_ind>0)THEN
    CALL hdf5_read(scale_tmp,filename,'n2_scale',handle=fh)
    IF(scale_tmp/=n2_scale)THEN
      NULLIFY(stmp)
      CALL u%get_local(stmp, n2_ind)
      stmp=stmp*scale_tmp/n2_scale
      CALL u%restore_local(stmp, n2_ind)
      DEALLOCATE(stmp)
    END IF
  END IF
  IF(j2_ind>0)THEN
    CALL hdf5_read(scale_tmp,filename,'j2_scale',handle=fh)
    IF(scale_tmp/=j2_scale)THEN
      NULLIFY(stmp)
      CALL u%get_local(stmp, j2_ind)
      stmp=stmp*scale_tmp/j2_scale
      CALL u%restore_local(stmp, j2_ind)
      DEALLOCATE(stmp)
    END IF
  END IF
END IF
end subroutine rst_load_fh
end subroutine oft_xmhd_rst_load
!------------------------------------------------------------------------------
!> Replace subfields in xMHD solution vector with specified fields
!------------------------------------------------------------------------------
subroutine oft_xmhd_push(sub_fields,u)
type(xmhd_sub_fields), intent(inout) :: sub_fields !< Source fields
class(oft_vector), intent(inout) :: u !< Destination xMHD vector
real(r8), pointer, dimension(:) :: vals
DEBUG_STACK_PUSH
NULLIFY(vals)
!---Update magnetic field
IF(ASSOCIATED(sub_fields%B))THEN
  CALL sub_fields%B%get_slice(vals,1)
  CALL u%restore_slice(vals,1,wait=.TRUE.)
  DEALLOCATE(vals)
  CALL sub_fields%B%get_slice(vals,2)
  CALL u%restore_slice(vals,2)
  DEALLOCATE(vals)
END IF
!---Update velocity field
IF(ASSOCIATED(sub_fields%V))THEN
  CALL sub_fields%V%get_slice(vals,1)
  CALL u%restore_slice(vals,3,wait=.TRUE.)
  CALL sub_fields%V%get_slice(vals,2)
  CALL u%restore_slice(vals,4,wait=.TRUE.)
  CALL sub_fields%V%get_slice(vals,3)
  CALL u%restore_slice(vals,5)
END IF
!---Update density field
IF(ASSOCIATED(sub_fields%Ne))THEN
  CALL sub_fields%Ne%get_slice(vals)
  CALL u%restore_slice(vals,6)
END IF
!---Update temperature fields
IF(ASSOCIATED(sub_fields%Ti))THEN
  CALL sub_fields%Ti%get_slice(vals)
  CALL u%restore_slice(vals,7)
END IF
IF(ASSOCIATED(sub_fields%Te))THEN
  CALL sub_fields%Te%get_slice(vals)
  CALL u%restore_slice(vals,te_ind)
END IF
IF(ASSOCIATED(sub_fields%N2))THEN
  CALL sub_fields%N2%get_slice(vals)
  CALL u%restore_slice(vals,n2_ind)
END IF
IF(ASSOCIATED(vals))DEALLOCATE(vals)
IF(ASSOCIATED(sub_fields%J2))THEN
  CALL sub_fields%J2%get_slice(vals)
  CALL u%restore_slice(vals,j2_ind)
  DEALLOCATE(vals)
END IF
DEBUG_STACK_POP
end subroutine oft_xmhd_push
!------------------------------------------------------------------------------
!> Extract subfields from xMHD solution vector
!------------------------------------------------------------------------------
subroutine oft_xmhd_pop(u,sub_fields)
class(oft_vector), intent(inout) :: u !< Source xMHD vector
type(xmhd_sub_fields), intent(inout) :: sub_fields !< Destination fields
real(r8), pointer, dimension(:) :: vals
DEBUG_STACK_PUSH
NULLIFY(vals)
!---Extract magnetic field
IF(ASSOCIATED(sub_fields%B))THEN
  CALL u%get_slice(vals,1)
  CALL sub_fields%B%restore_slice(vals,1)
  DEALLOCATE(vals)
  CALL u%get_slice(vals,2)
  CALL sub_fields%B%restore_slice(vals,2)
  DEALLOCATE(vals)
END IF
!---Extract velocity field
IF(ASSOCIATED(sub_fields%V))THEN
  CALL u%get_slice(vals,3)
  CALL sub_fields%V%restore_slice(vals,1,wait=.TRUE.)
  CALL u%get_slice(vals,4)
  CALL sub_fields%V%restore_slice(vals,2,wait=.TRUE.)
  CALL u%get_slice(vals,5)
  CALL sub_fields%V%restore_slice(vals,3)
END IF
!---Extract density field
IF(ASSOCIATED(sub_fields%Ne))THEN
  CALL u%get_slice(vals,6)
  CALL sub_fields%Ne%restore_slice(vals)
END IF
!---Extract temperature field
IF(ASSOCIATED(sub_fields%Ti))THEN
  CALL u%get_slice(vals,7)
  CALL sub_fields%Ti%restore_slice(vals)
END IF
!---Extract electron temperature field
IF(ASSOCIATED(sub_fields%Te))THEN
  CALL u%get_slice(vals,te_ind)
  CALL sub_fields%Te%restore_slice(vals)
END IF
IF(ASSOCIATED(sub_fields%N2))THEN
  CALL u%get_slice(vals,n2_ind)
  CALL sub_fields%N2%restore_slice(vals)
END IF
IF(ASSOCIATED(vals))DEALLOCATE(vals)
IF(ASSOCIATED(sub_fields%J2))THEN
  CALL u%get_slice(vals,j2_ind)
  CALL sub_fields%J2%restore_slice(vals)
  DEALLOCATE(vals)
END IF
DEBUG_STACK_POP
end subroutine oft_xmhd_pop
!------------------------------------------------------------------------------
!> Interpolate a coarse level xMHD solution to the next finest level
!!
!! @note The global \ref xmhd_level is incremented by one in this subroutine
!------------------------------------------------------------------------------
subroutine oft_xmhd_interp(self,acors,afine)
class(ml_xmhd_vecspace), intent(inout) :: self
class(oft_vector), intent(inout) :: acors !< Coarse level vector to interpolate
class(oft_vector), intent(inout) :: afine !< Interpolated solution on fine level
INTEGER(i4) :: i
REAL(r8), POINTER :: acurl(:),agrad(:),tmp(:)
DEBUG_STACK_PUSH
!
CALL xmhd_set_level(xmhd_level+1) ! Step one level up
!---Interpolate
CALL afine%set(0.d0)
CALL oft_xmhd_ops%interp%apply(acors,afine)
!---Correct gradient subspace following geometric interpolation
IF(oft_hcurl%order==1)THEN
  !---Get local values
  NULLIFY(agrad,acurl)
  CALL afine%get_local(acurl,1)
  CALL afine%get_local(agrad,2)
  ALLOCATE(tmp(mesh%np))
  !---
  IF(bbc(1:2)=='bc')THEN
    !$omp parallel do if(mesh%np>OFT_OMP_VTHRESH)
    DO i=1,mesh%np
      tmp(i)=agrad(i)
      agrad(i)=0.d0
    END DO
  ELSE IF(bbc(1:2)=='ic')THEN
    !$omp parallel do if(mesh%np>OFT_OMP_VTHRESH)
    DO i=1,mesh%np
      IF(mesh%global%gbp(i))THEN
        tmp(i)=0.d0
      ELSE
        tmp(i)=agrad(i)
        agrad(i)=0.d0
      END IF
    END DO
  END IF
  !---Off-diagonal part
  !$omp parallel do if(mesh%ne>OFT_OMP_VTHRESH)
  DO i=1,mesh%ne
    acurl(i) = acurl(i) + &
      (tmp(mesh%le(2,i))-tmp(mesh%le(1,i)))*SIGN(1_i8,mesh%global%le(i))
  END DO
  !---
  CALL afine%restore_local(acurl,1,wait=.TRUE.)
  CALL afine%restore_local(agrad,2)
  DEALLOCATE(acurl,agrad,tmp)
END IF
DEBUG_STACK_POP
end subroutine oft_xmhd_interp
!------------------------------------------------------------------------------
!> Inject a fine level xMHD solution to the next coarsest level
!!
!! @note The global \ref xmhd_level is decremented by one in this subroutine
!------------------------------------------------------------------------------
subroutine oft_xmhd_inject(self,afine,acors)
class(ml_xmhd_vecspace), intent(inout) :: self
class(oft_vector), intent(inout) :: afine !< Fine level vector to inject
class(oft_vector), intent(inout) :: acors !< Injected solution on coarse level
real(r8), pointer, dimension(:) :: vtmp
INTEGER(i4) :: i
CLASS(oft_fem_type), POINTER :: curl_rep
CLASS(oft_matrix), POINTER :: interp_mat
DEBUG_STACK_PUSH
!---Restrict (with transpose of geometric gradient subspace correction on order-1 fine levels)
IF((oft_hcurl%order==1).AND.((bbc(1:2)=='bc').OR.(bbc(1:2)=='ic')))THEN
  curl_rep=>oft_hcurl
  interp_mat=>oft_xmhd_ops%interp
  CALL xmhd_set_level(xmhd_level-1) ! Step one level down
  CALL hcurl_grad_gcorr_applyT(curl_rep,interp_mat,afine,acors,keep_boundary=(bbc(1:2)=='ic'))
ELSE
  CALL xmhd_set_level(xmhd_level-1) ! Step one level down
  CALL oft_xmhd_ops_ML(xmhd_level+1)%interp%applyT(afine,acors)
END IF
!---Apply boundary conditions
NULLIFY(vtmp)
CALL acors%get_local(vtmp,iblock=1)
WHERE(oft_xmhd_ops%b1_bc)
  vtmp = 0.d0
END WHERE
CALL acors%restore_local(vtmp,iblock=1,wait=.TRUE.)
DEALLOCATE(vtmp)
!
CALL acors%get_local(vtmp,iblock=2)
WHERE(oft_xmhd_ops%b2_bc)
  vtmp = 0.d0
END WHERE
CALL acors%restore_local(vtmp,iblock=2,wait=.TRUE.)
DEALLOCATE(vtmp)
!
DO i=1,3
  CALL acors%get_local(vtmp,iblock=2+i)
  IF(i==1)THEN
    WHERE(oft_xmhd_ops%v_bc_type==1)
      vtmp = 0.d0
    END WHERE
  ELSE
    WHERE(ABS(oft_xmhd_ops%v_bc_type)==1)
       vtmp = 0.d0
    END WHERE
  END IF
  CALL acors%restore_local(vtmp,iblock=2+i,wait=.TRUE.)
END DO
!
CALL acors%get_local(vtmp,iblock=6)
WHERE(oft_xmhd_ops%n_bc)
  vtmp = 0.d0
END WHERE
CALL acors%restore_local(vtmp,iblock=6,wait=.TRUE.)
!
CALL acors%get_local(vtmp,iblock=7)
WHERE(oft_xmhd_ops%t_bc)
  vtmp = 0.d0
END WHERE
CALL acors%restore_local(vtmp,iblock=7)
!
IF(te_ind>0)THEN
  CALL acors%get_local(vtmp,iblock=te_ind)
  WHERE(oft_xmhd_ops%t_bc)
    vtmp = 0.d0
  END WHERE
  CALL acors%restore_local(vtmp,iblock=te_ind)
END IF
DEALLOCATE(vtmp)
DEBUG_STACK_POP
end subroutine oft_xmhd_inject
!------------------------------------------------------------------------------
!> Save or load driver info from restart file
!------------------------------------------------------------------------------
subroutine xmhd_driver_rst_dummy(self,rst_file)
class(oft_xmhd_driver), intent(inout) :: self !< Forcing object
character(*), intent(in) :: rst_file !< Name of restart file
IF(oft_env%head_proc.AND.self%rst_warn)THEN
  CALL oft_warn('No driver rst specified')
  self%rst_warn=.FALSE.
END IF
end subroutine xmhd_driver_rst_dummy
!------------------------------------------------------------------------------
!> Flush internal write buffers for probe object
!------------------------------------------------------------------------------
subroutine xmhd_probe_flush(self)
class(oft_xmhd_probe), intent(inout) :: self !< Probe object
end subroutine xmhd_probe_flush
!------------------------------------------------------------------------------
!> Plotting subroutine for xMHD post-processing
!!
!! Runtime options are set in the main input file using the group `xmhd_plot_options`.
!! Additionally, options from the `xmhd_options` group are also read to get run parameters,
!! see @ref xmhd::xmhd_run "xmhd_run" for a list of options.
!!
!! **Option group:** `xmhd_plot_options`
!! |  Option    |  Description  | Type [dim] |
!! |------------|---------------|------------|
!! | `probe_only=F`     | Sample probes but do not create plots | bool |
!! | `plot_div=F`       | Plot \f$ \nabla \cdot B \f$ field | bool |
!! | `file_list="none"` | List of history files to read during post-processing (w/o file ext) | str(40) |
!! | `t0=0`             | Starting time for sampling | real |
!! | `t1=1`             | End time for sampling | real |
!! | `dt=1E-6`          | Time between sampling points | real |
!! | `rst_start=0`      | First restart file to read | int |
!! | `rst_end=2000`     | Last restart file to read | int |
!------------------------------------------------------------------------------
subroutine xmhd_plot(probes)
CLASS(oft_xmhd_probe), OPTIONAL, INTENT(inout) :: probes !< Probe object (optional)
!---Lagrange mass solver
CLASS(oft_matrix), POINTER :: lmop => NULL()
CLASS(oft_solver), POINTER :: lminv => NULL()
!---Local variables
class(oft_vector), pointer :: u,uc,up,ap,bp,x
TYPE(xmhd_sub_fields) :: sub_fields
TYPE(oft_hcurl_grad_cinterp), TARGET :: Jfield
TYPE(oft_hcurl_grad_rinterp), TARGET :: Bfield
TYPE(oft_hcurl_rinterp), TARGET :: J2field
type(oft_timer) :: mytimer
real(r8), pointer :: bvout(:,:)
real(r8), pointer :: vals(:),hcvals(:)
integer(i4) :: i,j,ip,u_ip,ierr,io_flag,io_unit,io_stat,rst_cur,rst_tmp,nl_update
real(r8) :: mag,div_err,mer,merp,ver,verp,gerr,cerr,verr
real(r8) :: fac,lramp,tflux,tcurr,t,tp,td
real(r8) :: ndens
!---
TYPE(xdmf_plot_file) :: xdmf
LOGICAL :: rst,first
character(LEN=XMHD_RST_LEN) :: rst_char
TYPE(hdf5_file) :: rst_fh
CHARACTER(LEN=OFT_PATH_SLEN) :: file_tmp,file_prev
!---Input variables
real(r8) :: lin_tol,nl_tol,dt_run
integer(i4) :: rst_ind,nsteps,rst_freq,nclean,maxextrap,ittarget
!---Plot group
LOGICAL :: linear=.FALSE.
LOGICAL :: probe_only=.FALSE.
LOGICAL :: plot_div=.FALSE.
real(r8) :: t0=0._r8
real(r8) :: t1=1._r8
real(r8) :: dt=1.E-6_r8
CHARACTER(LEN=OFT_PATH_SLEN) :: file_list='none'
INTEGER(i4) :: rst_start=0
INTEGER(i4) :: rst_end=2000
!---
namelist/xmhd_plot_options/probe_only,plot_div,file_list,t0,t1,dt, &
  rst_start,rst_end
DEBUG_STACK_PUSH
IF(oft_env%head_proc)THEN
  WRITE(*,*)
  WRITE(*,'(A)')'============================'
  WRITE(*,'(2X,A)')'Starting xMHD post-processing'
END IF
mg_mesh=>xmhd_ML_hcurl%ml_mesh
IF(.NOT.oft_3D_hcurl_cast(oft_hcurl,xmhd_ML_hcurl%current_level))CALL oft_abort("Invalid Curl FE object","xmhd_plot",__FILE__)
IF(.NOT.oft_3D_lagrange_cast(oft_lagrange,xmhd_ML_lagrange%current_level))CALL oft_abort("Invalid Lagrange FE object","xmhd_plot",__FILE__)
IF(.NOT.oft_3D_h1_cast(oft_hgrad,xmhd_ML_h1grad%current_level))CALL oft_abort("Invalid Grad FE object","xmhd_plot",__FILE__)
mesh=>oft_hcurl%mesh
file_list="none"
open(NEWUNIT=io_unit,FILE=oft_env%ifile)
read(io_unit,xmhd_plot_options,IOSTAT=ierr)
close(io_unit)
if(ierr<0)call oft_abort('No MHD plot options found in input file.','xmhd_plot',__FILE__)
if(ierr>0)call oft_abort('Error parsing MHD plot options in input file.','xmhd_plot',__FILE__)
!---
CALL xdmf%setup("mug")
CALL mesh%setup_io(xdmf,oft_hcurl%order)
!------------------------------------------------------------------------------
! Check run type and optional fields
!------------------------------------------------------------------------------
!---Check for linearization fields
rst_cur=0
100 FORMAT (I XMHD_RST_LEN.XMHD_RST_LEN)
WRITE(rst_char,100)rst_cur
READ(rst_char,100,IOSTAT=io_stat)rst_tmp
IF((io_stat/=0).OR.(rst_tmp/=rst_cur))CALL oft_abort("Step count exceeds format width", "xmhd_plot", __FILE__)
file_tmp='xMHD_'//rst_char//'.rst'
CALL hdf5_open_file(rst_fh,file_tmp,readonly=.TRUE.,local=.FALSE.,success=rst,wait=.FALSE.)
IF(rst)THEN
  linear=hdf5_field_exist(file_tmp,'U0_Bc',handle=rst_fh)
  CALL hdf5_close_file(rst_fh)
END IF
!---Find first file to be processed
IF(TRIM(file_list)=="none")THEN
  rst_cur=rst_start
  WRITE(rst_char,100)rst_cur
  READ(rst_char,100,IOSTAT=io_stat)rst_tmp
  IF((io_stat/=0).OR.(rst_tmp/=rst_cur))CALL oft_abort("Step count exceeds format width", "xmhd_plot", __FILE__)
  file_tmp='xMHD_'//rst_char//'.rst'
ELSE
  OPEN(NEWUNIT=io_unit,FILE=TRIM(file_list))
  READ(io_unit,*,IOSTAT=io_flag)file_tmp
  IF(io_flag>0)CALL oft_abort('Error reading restart list','xmhd_plot',__FILE__)
  CLOSE(io_unit)
END IF
!---Check for optional fields
CALL hdf5_open_file(rst_fh,file_tmp,readonly=.TRUE.,local=.FALSE.,success=rst,wait=.FALSE.)
IF(rst)THEN
  xmhd_two_temp=hdf5_field_exist(file_tmp,'U_Te',handle=rst_fh)
  IF(hdf5_field_exist(file_tmp,'U_n2',handle=rst_fh))d2_dens=1.d0
  IF(hdf5_field_exist(file_tmp,'U_j2',handle=rst_fh))eta_hyper=1.d0
  CALL hdf5_close_file(rst_fh)
ELSE
  CALL oft_abort("First restart file cannot be found or is inaccessible",'xmhd_plot',__FILE__)
END IF
IF(oft_env%head_proc)THEN
  WRITE(*,'(4X,A,L1)')'Linear   = ',linear
  WRITE(*,'(4X,A,L1)')'Te found = ',xmhd_two_temp
  WRITE(*,'(4X,A,L1)')'N2 found = ',(d2_dens>0.d0)
  WRITE(*,'(4X,A,L1)')'J2 found = ',(eta_hyper>0.d0)
  WRITE(*,'(A)')'============================'
  WRITE(*,*)
END IF
!------------------------------------------------------------------------------
! Read-in run parameters (only `rst_freq` is used)
!------------------------------------------------------------------------------
CALL xmhd_read_settings(dt_run,lin_tol,nl_tol,rst_ind,nsteps,rst_freq,nclean,maxextrap,ittarget,nl_update)
rst_ind=rst_start
nsteps=rst_end
!------------------------------------------------------------------------------
! Setup ML environment
!------------------------------------------------------------------------------
!---Build composite representation if necessary
IF(ML_xmhd_rep%nlevels==0)THEN
  CALL xmhd_setup_rep
  ALLOCATE(oft_xmhd_ops_ML(xmhd_ML_hcurl%nlevels))
END IF
!------------------------------------------------------------------------------
! Create solver fields
!------------------------------------------------------------------------------
call oft_xmhd_create(u)
call oft_xmhd_create(uc)
call oft_xmhd_create(up)
!------------------------------------------------------------------------------
! Create plotting fields
!------------------------------------------------------------------------------
NULLIFY(hcvals)
call xmhd_ML_lagrange%vec_create(x)
call xmhd_ML_vlagrange%vec_create(ap)
call xmhd_ML_vlagrange%vec_create(bp)
allocate(bvout(3,x%n))
!---Allocate sub-fields
call xmhd_ML_hcurl_grad%vec_create(sub_fields%B)
call xmhd_ML_vlagrange%vec_create(sub_fields%V)
call xmhd_ML_lagrange%vec_create(sub_fields%Ne)
call xmhd_ML_lagrange%vec_create(sub_fields%Ti)
IF(xmhd_two_temp)call xmhd_ML_lagrange%vec_create(sub_fields%Te)
IF(n2_ind>0)call xmhd_ML_lagrange%vec_create(sub_fields%N2)
IF(j2_ind>0)call xmhd_ML_hcurl%vec_create(sub_fields%J2)
!------------------------------------------------------------------------------
! Setup Lagrange mass solver
!------------------------------------------------------------------------------
NULLIFY(lmop)
CALL oft_lag_vgetmop(xmhd_ML_vlagrange%current_level,lmop,'none')
CALL create_cg_solver(lminv)
lminv%A=>lmop
lminv%its=-2
CALL create_diag_pre(lminv%pre)
!---Load linearization fields if available
IF(linear)THEN
  rst_cur=0
  WRITE(rst_char,100)rst_cur
  READ(rst_char,100,IOSTAT=io_stat)rst_tmp
  IF((io_stat/=0).OR.(rst_tmp/=rst_cur))CALL oft_abort("Step count exceeds format width", "xmhd_plot", __FILE__)
  CALL oft_xmhd_rst_load(uc, 'xMHD_'//rst_char//'.rst', 'U0')
!------------------------------------------------------------------------------
! Retrieve sub-fields and scale
!------------------------------------------------------------------------------
  CALL oft_xmhd_pop(uc,sub_fields)
  CALL sub_fields%V%scale(vel_scale)
  CALL sub_fields%Ne%scale(den_scale)
  CALL sub_fields%Ti%scale(temp_scale)
  IF(xmhd_two_temp)CALL sub_fields%Te%scale(temp_scale)
!------------------------------------------------------------------------------
! Extract density and plot
!------------------------------------------------------------------------------
  vals=>bvout(1,:)
  CALL sub_fields%Ne%get_local(vals)
  CALL mesh%save_vertex_scalar(vals,xdmf,'N0')
!------------------------------------------------------------------------------
! Extract temperatures and plot
!------------------------------------------------------------------------------
  vals=>bvout(1,:)
  CALL sub_fields%Ti%get_local(vals)
  CALL mesh%save_vertex_scalar(vals,xdmf,'T0')
  !---Electron temperature
  IF(xmhd_two_temp)THEN
    CALL sub_fields%Te%get_local(vals)
    CALL mesh%save_vertex_scalar(vals,xdmf,'Te0')
  END IF
!------------------------------------------------------------------------------
! Extract velocity and plot
!------------------------------------------------------------------------------
  vals=>bvout(1,:)
  CALL sub_fields%V%get_local(vals,1)
  vals=>bvout(2,:)
  CALL sub_fields%V%get_local(vals,2)
  vals=>bvout(3,:)
  CALL sub_fields%V%get_local(vals,3)
  CALL lagrange_vector_unpack(oft_lagrange,bvout)
  CALL mesh%save_vertex_vector(bvout,xdmf,'V0')
!------------------------------------------------------------------------------
! Project magnetic field and plot
!------------------------------------------------------------------------------
  Bfield%u=>sub_fields%B
  CALL Bfield%setup(xmhd_ML_hcurl_grad%current_level)
  CALL oft_lag_vproject(oft_lagrange,Bfield,bp)
  CALL ap%set(0.d0)
  CALL lminv%apply(ap,bp)
  vals=>bvout(1,:)
  CALL ap%get_local(vals,1)
  vals=>bvout(2,:)
  CALL ap%get_local(vals,2)
  vals=>bvout(3,:)
  CALL ap%get_local(vals,3)
  CALL lagrange_vector_unpack(oft_lagrange,bvout)
  CALL mesh%save_vertex_vector(bvout,xdmf,'B0')
  !---Project current density and plot
  Jfield%u=>sub_fields%B
  CALL Jfield%setup(xmhd_ML_hcurl_grad%current_level)
  CALL oft_lag_vproject(oft_lagrange,Jfield,bp)
  CALL ap%set(0.d0)
  CALL lminv%apply(ap,bp)
  vals=>bvout(1,:)
  CALL ap%get_local(vals,1)
  vals=>bvout(2,:)
  CALL ap%get_local(vals,2)
  vals=>bvout(3,:)
  CALL ap%get_local(vals,3)
  CALL lagrange_vector_unpack(oft_lagrange,bvout)
  CALL mesh%save_vertex_vector(bvout,xdmf,'J0')
END IF
!------------------------------------------------------------------------------
! Count restart file list
!------------------------------------------------------------------------------
IF(file_list(1:4)/="none")THEN
  INQUIRE(FILE=TRIM(file_list),EXIST=rst)
  IF(.NOT.rst)CALL oft_abort('Restart list file does not exist.','xmhd_plot',__FILE__)
  !---
  nsteps=0
  rst_freq=1
  OPEN(NEWUNIT=io_unit,FILE=TRIM(file_list))
  DO
    READ(io_unit,*,IOSTAT=io_flag)file_tmp
    IF(io_flag>0)THEN
      CALL oft_abort('Error reading restart list','xmhd_plot',__FILE__)
    ELSE IF(io_flag<0)THEN
      EXIT
    END IF
    nsteps=nsteps+1
  END DO
  IF(oft_env%head_proc)WRITE(*,*)'Found ',INT(nsteps,2),' restart files in list'
  REWIND(io_unit)
END IF
!------------------------------------------------------------------------------
! Load fields
!------------------------------------------------------------------------------
IF(file_list(1:4)/="none")THEN
  READ(io_unit,*,IOSTAT=io_flag)file_tmp
  IF(io_flag>0)THEN
    CALL oft_abort('Error reading restart list','xmhd_plot',__FILE__)
  END IF
  rst_cur=0
ELSE
  rst_cur=rst_ind
  WRITE(rst_char,100)rst_cur
  READ(rst_char,100,IOSTAT=io_stat)rst_tmp
  IF((io_stat/=0).OR.(rst_tmp/=rst_cur))CALL oft_abort("Step count exceeds format width", "xmhd_plot", __FILE__)
  file_tmp='xMHD_'//rst_char//'.rst'
END IF
CALL hdf5_open_file(rst_fh,file_tmp,readonly=.TRUE.,local=.FALSE.,success=rst,wait=.FALSE.)
IF(.NOT.rst)THEN
  CALL oft_abort('Restart file does not exist.','xmhd_plot',__FILE__)
ELSE
  CALL oft_xmhd_rst_load(u, file_tmp, 'U', t=t, handle=rst_fh)
  CALL hdf5_close_file(rst_fh)
END IF
!---Initialize time sampling
IF(t0<t.AND.dt>0.d0)CALL oft_abort('Requested start time is not in *.rst range', &
  'xmhd_plot',__FILE__)
tp=t
td=t0
IF(td==0.d0)td=t0+dt
ip=0
u_ip=0
file_prev=file_tmp
CALL up%add(0.d0,1.d0,u)
!------------------------------------------------------------------------------
! Loop over restart files
!------------------------------------------------------------------------------
first=.TRUE.
DO
  IF(td>t1)EXIT
!------------------------------------------------------------------------------
! Load fields
!------------------------------------------------------------------------------
  IF(file_list(1:4)/="none")THEN
    READ(io_unit,*,IOSTAT=io_flag)file_tmp
    IF(io_flag>0)THEN
      CALL oft_abort('Error reading restart list','xmhd_plot',__FILE__)
    ELSE IF(io_flag<0)THEN
      EXIT
    END IF
    rst_cur=rst_cur+1
  ELSE
    IF(dt<0.d0.AND.first)rst_cur=rst_cur-rst_freq
    rst_cur=rst_cur+rst_freq
    IF(rst_cur>nsteps)EXIT
    WRITE(rst_char,100)rst_cur
    READ(rst_char,100,IOSTAT=io_stat)rst_tmp
    IF((io_stat/=0).OR.(rst_tmp/=rst_cur))CALL oft_abort("Step count exceeds format width", "xmhd_plot", __FILE__)
    file_tmp='xMHD_'//rst_char//'.rst'
  END IF
  CALL hdf5_open_file(rst_fh,file_tmp,readonly=.TRUE.,local=.FALSE.,success=rst,wait=.FALSE.)
  IF(.NOT.rst)THEN
    CALL oft_abort('Restart file does not exist.','xmhd_plot',__FILE__)
  ELSE
    CALL hdf5_read(t,file_tmp,'t',handle=rst_fh)
  END IF
  IF(dt<0.d0)td=t
  first=.FALSE.
  !---Load fields while file is open, if needed for the next sample point
  IF(td>=tp.AND.td<=t)CALL oft_xmhd_rst_load(u, file_tmp, 'U', handle=rst_fh)
  CALL hdf5_close_file(rst_fh)
!------------------------------------------------------------------------------
! Check if next sample point is in current time interval
!------------------------------------------------------------------------------
  IF(td>=tp.AND.td<=t)THEN
    IF(u_ip/=ip)THEN
      CALL oft_xmhd_rst_load(up, file_prev, 'U')
    END IF
    DO WHILE(td>=tp.AND.td<=t)
      IF(dt<0.d0)THEN
        CALL uc%add(0.d0,1.d0,u)
      ELSE
        CALL uc%add(0.d0,(td-t)/(tp-t),up,(td-tp)/(t-tp),u)
      END IF
      CALL xdmf%add_timestep(td)
!------------------------------------------------------------------------------
! Retrieve sub-fields and setup interpolations
!------------------------------------------------------------------------------
      CALL oft_xmhd_pop(uc,sub_fields)
      CALL sub_fields%V%scale(vel_scale)
      CALL sub_fields%Ne%scale(den_scale)
      CALL sub_fields%Ti%scale(temp_scale)
      IF(xmhd_two_temp)CALL sub_fields%Te%scale(temp_scale)
      IF(n2_ind>0)CALL sub_fields%N2%scale(n2_scale)
      IF(j2_ind>0)CALL sub_fields%J2%scale(j2_scale)
!------------------------------------------------------------------------------
! Save probe signals
!------------------------------------------------------------------------------
      IF(PRESENT(probes))CALL probes%apply(sub_fields,td)
      IF(probe_only)THEN
        !---Update sampling time
        td=td+dt
        IF(dt<0.d0)EXIT
        CYCLE
      END IF
!------------------------------------------------------------------------------
! Extract density and plot
!------------------------------------------------------------------------------
      vals=>bvout(1,:)
      CALL sub_fields%Ne%get_local(vals)
      CALL mesh%save_vertex_scalar(vals,xdmf,'N')
      !---Hyper-diff aux field
      IF(n2_ind>0)THEN
        CALL sub_fields%N2%get_local(vals)
        CALL mesh%save_vertex_scalar(vals,xdmf,'N2')
      END IF
!------------------------------------------------------------------------------
! Extract temperatures and plot
!------------------------------------------------------------------------------
      CALL sub_fields%Ti%get_local(vals)
      CALL mesh%save_vertex_scalar(vals,xdmf,'T')
      !---Electron temperature
      IF(xmhd_two_temp)THEN
        CALL sub_fields%Te%get_local(vals)
        CALL mesh%save_vertex_scalar(vals,xdmf,'Te')
      END IF
!------------------------------------------------------------------------------
! Extract velocity and plot
!------------------------------------------------------------------------------
      vals=>bvout(1,:)
      CALL sub_fields%V%get_local(vals,1)
      vals=>bvout(2,:)
      CALL sub_fields%V%get_local(vals,2)
      vals=>bvout(3,:)
      CALL sub_fields%V%get_local(vals,3)
      CALL lagrange_vector_unpack(oft_lagrange,bvout)
      CALL mesh%save_vertex_vector(bvout,xdmf,'V')
!------------------------------------------------------------------------------
! Project magnetic field and plot
!------------------------------------------------------------------------------
      Bfield%u=>sub_fields%B
      CALL Bfield%setup(xmhd_ML_hcurl_grad%current_level)
      CALL oft_lag_vproject(oft_lagrange,Bfield,bp)
      CALL ap%set(0.d0)
      CALL lminv%apply(ap,bp)
      vals=>bvout(1,:)
      CALL ap%get_local(vals,1)
      vals=>bvout(2,:)
      CALL ap%get_local(vals,2)
      vals=>bvout(3,:)
      CALL ap%get_local(vals,3)
      CALL lagrange_vector_unpack(oft_lagrange,bvout)
      CALL mesh%save_vertex_vector(bvout,xdmf,'B')
      !---Hyper-res aux field
      IF(j2_ind>0)THEN
        J2field%u=>sub_fields%J2
        CALL J2field%setup(oft_hcurl)
        CALL oft_lag_vproject(oft_lagrange,J2field,bp)
        CALL ap%set(0.d0)
        CALL lminv%apply(ap,bp)
        vals=>bvout(1,:)
        CALL ap%get_local(vals,1)
        vals=>bvout(2,:)
        CALL ap%get_local(vals,2)
        vals=>bvout(3,:)
        CALL ap%get_local(vals,3)
        CALL lagrange_vector_unpack(oft_lagrange,bvout)
        CALL mesh%save_vertex_vector(bvout,xdmf,'J2')
      END IF
      !---Current density
      Jfield%u=>sub_fields%B
      CALL Jfield%setup(xmhd_ML_hcurl_grad%current_level)
      CALL oft_lag_vproject(oft_lagrange,Jfield,bp)
      CALL ap%set(0.d0)
      CALL lminv%apply(ap,bp)
      vals=>bvout(1,:)
      CALL ap%get_local(vals,1)
      vals=>bvout(2,:)
      CALL ap%get_local(vals,2)
      vals=>bvout(3,:)
      CALL ap%get_local(vals,3)
      CALL lagrange_vector_unpack(oft_lagrange,bvout)
      CALL mesh%save_vertex_vector(bvout,xdmf,'J')
      !---Divergence error
      IF(plot_div)THEN
        CALL oft_lag_project_div(oft_lagrange,Bfield,x)
        vals=>bvout(1,:)
        CALL x%get_local(vals)
        CALL bp%set(0.d0)
        CALL bp%restore_local(vals,1)
        CALL ap%set(0.d0)
        CALL lminv%apply(ap,bp)
        vals=>bvout(1,:)
        CALL ap%get_local(vals,1)
        CALL mesh%save_vertex_scalar(vals,xdmf,'divB')
      END IF
!------------------------------------------------------------------------------
! Update sampling time
!------------------------------------------------------------------------------
      td=td+dt
      IF(dt<0.d0)EXIT
    END DO
    u_ip=rst_cur
    CALL up%add(0.d0,1.d0,u)
  END IF
  !---
  ip=rst_cur
  file_prev=file_tmp
  tp=t
END DO
IF(file_list(1:4)/="none")CLOSE(io_unit)
!---Clear up memory
!--- solver fields
CALL u%delete
CALL uc%delete
CALL up%delete
DEALLOCATE(u,uc,up)
CALL lminv%delete(propogate=.TRUE.)
CALL lmop%delete
DEALLOCATE(lminv,lmop)
!--- plotting fields
CALL x%delete
CALL ap%delete
CALL bp%delete
DEALLOCATE(x,ap,bp)
CALL sub_fields%B%delete
CALL sub_fields%V%delete
CALL sub_fields%Ne%delete
CALL sub_fields%Ti%delete
DEALLOCATE(sub_fields%B,sub_fields%V,sub_fields%Ne,sub_fields%Ti)
IF(xmhd_two_temp)THEN
  CALL sub_fields%Te%delete
  DEALLOCATE(sub_fields%Te)
END IF
IF(n2_ind>0)THEN
  CALL sub_fields%N2%delete
  DEALLOCATE(sub_fields%N2)
END IF
IF(j2_ind>0)THEN
  CALL sub_fields%J2%delete
  DEALLOCATE(sub_fields%J2)
END IF
!--- interpolation objects
CALL Bfield%delete
CALL Jfield%delete
IF(j2_ind>0)CALL J2field%delete
DEALLOCATE(bvout)
DEBUG_STACK_POP
end subroutine xmhd_plot
!------------------------------------------------------------------------------
!> Simple subroutine to compute timing of different solve phases
!------------------------------------------------------------------------------
subroutine xmhd_profile(u)
class(oft_vector), intent(inout) :: u
INTEGER(4) :: i,j,k
REAL(8) :: elapsed_time,matvec_time,nlop_time,build_optime,dot_time
class(oft_vector), pointer :: v
type(oft_timer) :: mytimer
CALL xmhd_rep%vec_create(v)
matvec_time=0.d0
nlop_time=0.d0
build_optime=0.d0
dot_time=0.d0
IF(oft_env%head_proc)WRITE(*,'(A)')'Starting profiling'
comm_times=0
DO i=1,10
  IF(oft_env%head_proc)CALL mytimer%tick
  CALL xmhd_set_ops(u)
  IF(oft_env%head_proc)build_optime=build_optime+mytimer%tock()
  DO j=1,10
    IF(oft_env%head_proc)CALL mytimer%tick
    CALL oft_xmhd_ops%A%apply(u, v)
    IF(oft_env%head_proc)nlop_time=nlop_time+mytimer%tock()
    !
    IF(ASSOCIATED(oft_xmhd_ops%J))THEN
      IF(oft_env%head_proc)CALL mytimer%tick
      DO k=1,10
        CALL oft_xmhd_ops%J%apply(u, v)
      END DO
      IF(oft_env%head_proc)matvec_time=matvec_time+mytimer%tock()
    END IF
    IF(oft_env%head_proc)CALL mytimer%tick
    DO k=1,100
      elapsed_time=u%dot(v)
    END DO
    IF(oft_env%head_proc)dot_time=dot_time+mytimer%tock()
  END DO
END DO
IF(oft_env%head_proc)THEN
  WRITE(*,'(A,ES11.3)')'  Dot    = ',dot_time/REAL(10*10*100,8)
  WRITE(*,'(A,ES11.3)')'  MatVec = ',matvec_time/REAL(10*10*10,8)
  WRITE(*,'(A,ES11.3)')'  NL Op  = ',nlop_time/REAL(10*10,8)
  WRITE(*,'(A,ES11.3)')'  Build  = ',build_optime/REAL(10,8)
END IF
CALL xmhd_qcache_free
CALL oft_finalize()
end subroutine xmhd_profile
!------------------------------------------------------------------------------
!> Prolongate magnetic (Bc+Bg[+j2]) sub-vector for Block-Schur MG preconditioning
!------------------------------------------------------------------------------
SUBROUTINE oft_xmhd_b_interp(self,acors,afine)
CLASS(ml_xmhd_b_vecspace), INTENT(inout) :: self !< ML vector space object
CLASS(oft_vector), INTENT(inout) :: acors !< Coarse magnetic sub-vector
CLASS(oft_vector), INTENT(inout) :: afine !< Prolongated fine magnetic sub-vector
INTEGER(i4) :: i
REAL(r8), POINTER :: acurl(:),agrad(:),tmp(:)
CLASS(oft_mesh), POINTER :: mesh_loc
CLASS(oft_hcurl_fem), POINTER :: hcurl_loc
DEBUG_STACK_PUSH
CALL self%ML_FE_rep%set_level(self%ML_FE_rep%level+1)
CALL afine%set(0.d0)
CALL self%ML_FE_rep%interp_matrices(self%ML_FE_rep%level)%m%apply(acors,afine)
IF(self%ML_FE_rep%current_level%fields(1)%fe%order==1)THEN
  IF(.NOT.oft_3D_hcurl_cast(hcurl_loc,self%ML_FE_rep%current_level%fields(1)%fe)) &
    CALL oft_abort("Invalid Curl FE type","oft_xmhd_b_interp",__FILE__)
  mesh_loc=>hcurl_loc%mesh
  NULLIFY(acurl,agrad)
  CALL afine%get_local(acurl,1)
  CALL afine%get_local(agrad,2)
  ALLOCATE(tmp(mesh_loc%np))
  IF(bbc(1:2)=='bc')THEN
    !$omp parallel do if(mesh_loc%np>OFT_OMP_VTHRESH)
    DO i=1,mesh_loc%np
      tmp(i)=agrad(i)
      agrad(i)=0.d0
    END DO
  ELSE IF(bbc(1:2)=='ic')THEN
    !$omp parallel do if(mesh_loc%np>OFT_OMP_VTHRESH)
    DO i=1,mesh_loc%np
      IF(mesh_loc%global%gbp(i))THEN
        tmp(i)=0.d0
      ELSE
        tmp(i)=agrad(i)
        agrad(i)=0.d0
      END IF
    END DO
  END IF
  !$omp parallel do if(mesh_loc%ne>OFT_OMP_VTHRESH)
  DO i=1,mesh_loc%ne
    acurl(i) = acurl(i) + &
      (tmp(mesh_loc%le(2,i))-tmp(mesh_loc%le(1,i)))*SIGN(1_i8,mesh_loc%global%le(i))
  END DO
  CALL afine%restore_local(acurl,1,wait=.TRUE.)
  CALL afine%restore_local(agrad,2)
  DEALLOCATE(acurl,agrad,tmp)
END IF
DEBUG_STACK_POP
END SUBROUTINE oft_xmhd_b_interp
!------------------------------------------------------------------------------
!> Restrict magnetic (Bc+Bg[+j2]) sub-vector for Block-Schur MG preconditioning
!------------------------------------------------------------------------------
SUBROUTINE oft_xmhd_b_inject(self,afine,acors)
CLASS(ml_xmhd_b_vecspace), INTENT(inout) :: self !< ML vector space object
CLASS(oft_vector), INTENT(inout) :: afine !< Fine magnetic sub-vector
CLASS(oft_vector), INTENT(inout) :: acors !< Restricted coarse magnetic sub-vector
INTEGER(i4) :: lev
REAL(r8), POINTER :: vtmp(:)
CLASS(oft_hcurl_fem), POINTER :: hcurl_loc
CLASS(oft_matrix), POINTER :: interp_mat
DEBUG_STACK_PUSH
IF((self%ML_FE_rep%current_level%fields(1)%fe%order==1).AND.((bbc(1:2)=='bc').OR.(bbc(1:2)=='ic')))THEN
  IF(.NOT.oft_3D_hcurl_cast(hcurl_loc,self%ML_FE_rep%current_level%fields(1)%fe)) &
    CALL oft_abort("Invalid Curl FE type","oft_xmhd_b_inject",__FILE__)
  interp_mat=>self%ML_FE_rep%interp_matrices(self%ML_FE_rep%level)%m
  CALL self%ML_FE_rep%set_level(self%ML_FE_rep%level-1)
  CALL hcurl_grad_gcorr_applyT(hcurl_loc,interp_mat,afine,acors,keep_boundary=(bbc(1:2)=='ic'))
ELSE
  CALL self%ML_FE_rep%set_level(self%ML_FE_rep%level-1)
  CALL self%ML_FE_rep%interp_matrices(self%ML_FE_rep%level+1)%m%applyT(afine,acors)
END IF
!---Apply coarse BCs
lev=self%ML_FE_rep%level
NULLIFY(vtmp)
CALL acors%get_local(vtmp,iblock=1)
WHERE(oft_xmhd_ops_ML(lev)%b1_bc)
  vtmp = 0.d0
END WHERE
CALL acors%restore_local(vtmp,iblock=1,wait=.TRUE.)
DEALLOCATE(vtmp)
CALL acors%get_local(vtmp,iblock=2)
WHERE(oft_xmhd_ops_ML(lev)%b2_bc)
  vtmp = 0.d0
END WHERE
CALL acors%restore_local(vtmp,iblock=2)
DEALLOCATE(vtmp)
DEBUG_STACK_POP
END SUBROUTINE oft_xmhd_b_inject
!------------------------------------------------------------------------------
!> Prolongate velocity (Vx,Vy,Vz) sub-vector for Block-Schur MG preconditioning
!------------------------------------------------------------------------------
SUBROUTINE oft_xmhd_v_interp(self,acors,afine)
CLASS(ml_xmhd_v_vecspace), INTENT(inout) :: self !< ML vector space object
CLASS(oft_vector), INTENT(inout) :: acors !< Coarse velocity sub-vector
CLASS(oft_vector), INTENT(inout) :: afine !< Prolongated fine velocity sub-vector
INTEGER(i4) :: lev
CLASS(oft_scalar_fem), POINTER :: lag_loc
DEBUG_STACK_PUSH
CALL self%ML_FE_rep%set_level(self%ML_FE_rep%level+1)
CALL afine%set(0.d0)
CALL self%ML_FE_rep%interp_matrices(self%ML_FE_rep%level)%m%apply(acors,afine)
!---Apply fine velocity BCs (including projected norm/tang BCs)
lev=self%ML_FE_rep%level
IF(.NOT.oft_3D_lagrange_cast(lag_loc,self%ML_FE_rep%current_level%fields(1)%fe)) &
  CALL oft_abort("Invalid Lagrange FE type","oft_xmhd_v_interp",__FILE__)
CALL lag_vbc_zero(lag_loc,oft_xmhd_ops_ML(lev)%v_bc_type,afine)
DEBUG_STACK_POP
END SUBROUTINE oft_xmhd_v_interp
!------------------------------------------------------------------------------
!> Restrict velocity (Vx,Vy,Vz) sub-vector for Block-Schur MG preconditioning
!------------------------------------------------------------------------------
SUBROUTINE oft_xmhd_v_inject(self,afine,acors)
CLASS(ml_xmhd_v_vecspace), INTENT(inout) :: self !< ML vector space object
CLASS(oft_vector), INTENT(inout) :: afine !< Fine velocity sub-vector
CLASS(oft_vector), INTENT(inout) :: acors !< Restricted coarse velocity sub-vector
INTEGER(i4) :: lev
CLASS(oft_scalar_fem), POINTER :: lag_loc
DEBUG_STACK_PUSH
CALL self%ML_FE_rep%set_level(self%ML_FE_rep%level-1)
CALL self%ML_FE_rep%interp_matrices(self%ML_FE_rep%level+1)%m%applyT(afine,acors)
!---Apply coarse velocity BCs (including projected norm/tang BCs)
lev=self%ML_FE_rep%level
IF(.NOT.oft_3D_lagrange_cast(lag_loc,self%ML_FE_rep%current_level%fields(1)%fe)) &
  CALL oft_abort("Invalid Lagrange FE type","oft_xmhd_v_inject",__FILE__)
CALL lag_vbc_zero(lag_loc,oft_xmhd_ops_ML(lev)%v_bc_type,acors)
DEBUG_STACK_POP
END SUBROUTINE oft_xmhd_v_inject
!------------------------------------------------------------------------------
!> Restrict scalar (n,T[,Te,n2]) sub-vector for Block-Schur MG preconditioning
!------------------------------------------------------------------------------
SUBROUTINE oft_xmhd_s_inject(self,afine,acors)
CLASS(ml_xmhd_s_vecspace), INTENT(inout) :: self !< ML vector space object
CLASS(oft_vector), INTENT(inout) :: afine !< Fine scalar sub-vector
CLASS(oft_vector), INTENT(inout) :: acors !< Restricted coarse scalar sub-vector
INTEGER(i4) :: lev
REAL(r8), POINTER :: vtmp(:)
DEBUG_STACK_PUSH
CALL self%ML_FE_rep%set_level(self%ML_FE_rep%level-1)
CALL self%ML_FE_rep%interp_matrices(self%ML_FE_rep%level+1)%m%applyT(afine,acors)
!---Apply coarse scalar BCs
lev=self%ML_FE_rep%level
NULLIFY(vtmp)
CALL acors%get_local(vtmp,iblock=1)
WHERE(oft_xmhd_ops_ML(lev)%n_bc)
  vtmp = 0.d0
END WHERE
CALL acors%restore_local(vtmp,iblock=1,wait=.TRUE.)
CALL acors%get_local(vtmp,iblock=2)
WHERE(oft_xmhd_ops_ML(lev)%t_bc)
  vtmp = 0.d0
END WHERE
IF(xmhd_two_temp)THEN
  CALL acors%restore_local(vtmp,iblock=2,wait=.TRUE.)
  CALL acors%get_local(vtmp,iblock=3)
  WHERE(oft_xmhd_ops_ML(lev)%t_bc)
    vtmp = 0.d0
  END WHERE
  CALL acors%restore_local(vtmp,iblock=3)
ELSE
  CALL acors%restore_local(vtmp,iblock=2)
END IF
DEALLOCATE(vtmp)
DEBUG_STACK_POP
END SUBROUTINE oft_xmhd_s_inject
!------------------------------------------------------------------------------
!> Initialize Block-Schur preconditioner using shared @ref xmhd_schur module
!------------------------------------------------------------------------------
SUBROUTINE xmhd_init_schur_pre(pre,nlevels)
CLASS(oft_solver), POINTER, INTENT(out) :: pre !< Preconditioner object
INTEGER(i4), INTENT(in) :: nlevels !< Number of MG levels
INTEGER(i4) :: i
INTEGER(i4), ALLOCATABLE :: levels(:)
DEBUG_STACK_PUSH
ALLOCATE(levels(nlevels))
levels=(/(i,i=xmhd_minlev,xmhd_nlevels)/)
IF(xmhd_schur_has_s)THEN
  CALL xmhd_setup_schur_pre(pre,xmhd_pre_node,levels,nu_xmhd(xmhd_minlev:xmhd_nlevels), &
    xmhd_schur_nb,xmhd_schur_b_fields,(/3,4,5/),.TRUE.,xmhd_schur_ns,xmhd_schur_s_fields, &
    ML_schur_B,ML_schur_V,xmhd_ml_b_vs,xmhd_ml_v_vs,ml_JBB,ml_SV,xmhd_schur_sv_scale, &
    ML_schur_S=ML_schur_S,ml_s_vs=xmhd_ml_s_vs,ml_JSS=ml_JSS,default_b_nlocal=-1, &
    A_full=oft_xmhd_ops_ML(xmhd_nlevels)%J, &
    J_VB=oft_xmhd_ops_ML(xmhd_nlevels)%J_VB,J_VS=oft_xmhd_ops_ML(xmhd_nlevels)%J_VS, &
    J_BV=oft_xmhd_ops_ML(xmhd_nlevels)%J_BV,J_SV=oft_xmhd_ops_ML(xmhd_nlevels)%J_SV)
ELSE
  CALL xmhd_setup_schur_pre(pre,xmhd_pre_node,levels,nu_xmhd(xmhd_minlev:xmhd_nlevels), &
    xmhd_schur_nb,xmhd_schur_b_fields,(/3,4,5/),.FALSE.,0,xmhd_schur_s_fields, &
    ML_schur_B,ML_schur_V,xmhd_ml_b_vs,xmhd_ml_v_vs,ml_JBB,ml_SV,xmhd_schur_sv_scale, &
    default_b_nlocal=-1,A_full=oft_xmhd_ops_ML(xmhd_nlevels)%J, &
    J_VB=oft_xmhd_ops_ML(xmhd_nlevels)%J_VB,J_BV=oft_xmhd_ops_ML(xmhd_nlevels)%J_BV)
END IF
DEALLOCATE(levels)
DEBUG_STACK_POP
END SUBROUTINE xmhd_init_schur_pre
!------------------------------------------------------------------------------
!> Update cached fine-level vector-Lagrange projection of the SI reference magnetic field
!!
!! Projects the reference \f$ H(\text{curl}) + \nabla H^1 \f$ magnetic field from `u_src`
!! onto the finest vector Lagrange space once per time step (or once per linear run) so
!! @ref xmhd::xmhd_errmatrix_apply "xmhd_errmatrix_apply",
!! @ref xmhd::xmhd_massmatrix_apply "xmhd_massmatrix_apply", and
!! @ref xmhd::xmhd_build_ops "xmhd_build_ops" evaluate \f$ \nabla \mathbf{B}_{\text{ref}} \f$
!! without repeating a mass-matrix CG projection on each residual evaluation.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_update_si_b_vlag(u_src)
CLASS(oft_vector), TARGET, INTENT(inout) :: u_src !< Reference xMHD state vector
TYPE(xmhd_interp) :: b_interp
INTEGER(i4) :: level_save
LOGICAL :: do_warm
DEBUG_STACK_PUSH
IF(.NOT.(xmhd_jcb.AND.xmhd_adv_b.AND.(xmhd_si>0.d0)))THEN
  NULLIFY(xmhd_si_b_src)
  IF(ALLOCATED(xmhd_si_b_vlag))DEALLOCATE(xmhd_si_b_vlag)
  DEBUG_STACK_POP
  RETURN
END IF
level_save=xmhd_level
IF(xmhd_level/=xmhd_nlevels)CALL xmhd_set_level(xmhd_nlevels)
b_interp%u=>u_src
CALL b_interp%setup(mesh)
do_warm=.FALSE.
IF(ALLOCATED(xmhd_si_b_vlag))THEN
  IF(SIZE(xmhd_si_b_vlag,1)==oft_lagrange%ne)THEN
    do_warm=.TRUE.
  ELSE
    DEALLOCATE(xmhd_si_b_vlag)
  END IF
END IF
IF(.NOT.ALLOCATED(xmhd_si_b_vlag))ALLOCATE(xmhd_si_b_vlag(oft_lagrange%ne,3))
CALL xmhd_project_b_vlag(b_interp,oft_lagrange,xmhd_ML_vlagrange%current_level,xmhd_si_b_vlag,warm_start=do_warm)
xmhd_si_b_src=>u_src
CALL b_interp%delete()
IF(xmhd_level/=level_save)CALL xmhd_set_level(level_save)
DEBUG_STACK_POP
END SUBROUTINE xmhd_update_si_b_vlag
!------------------------------------------------------------------------------
!> Release cached Lagrange mass matrices and CG solvers used for \f$ \mathbf{B}_0 \f$ projection
!------------------------------------------------------------------------------
SUBROUTINE xmhd_clear_b_proj_cache()
INTEGER(i4) :: i
DEBUG_STACK_PUSH
IF(ASSOCIATED(oft_xmhd_ops_ML))THEN
  DO i=1,SIZE(oft_xmhd_ops_ML)
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%b_proj_inv))THEN
      CALL oft_xmhd_ops_ML(i)%b_proj_inv%delete(.TRUE.)
      DEALLOCATE(oft_xmhd_ops_ML(i)%b_proj_inv)
    END IF
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%b_proj_mop))THEN
      CALL oft_xmhd_ops_ML(i)%b_proj_mop%delete
      DEALLOCATE(oft_xmhd_ops_ML(i)%b_proj_mop)
    END IF
  END DO
END IF
DEBUG_STACK_POP
END SUBROUTINE xmhd_clear_b_proj_cache
!------------------------------------------------------------------------------
!> L2-project the reference magnetic field onto vector Lagrange for \f$ \nabla \mathbf{B}_0 \f$
!!
!! Solves the Lagrange mass system \f$ M_V \mathbf{B}_{0,\text{lag}} =
!! \langle \boldsymbol{\phi}_{\text{lag}}, \mathbf{B}_0 \rangle \f$ on the active
!! level so `dB0(dir, comp)` = \f$ \partial B_{0,\text{comp}} / \partial x_{\text{dir}} \f$
!! can be evaluated accurately for curved \f$ \mathbf{B}_0 \f$ on serial, MPI,
!! periodic, revolved-periodic, and \f$ h+p \f$-MG meshes.
!!
!! On non-revolved meshes the 3 components decouple and a single cached scalar
!! Lagrange mass matrix (`oft_lag_getmop`, ~1/9 the entries of `oft_lag_vgetmop`)
!! is reused across calls. On revolved-periodic meshes the coupled vector mass
!! matrix (`oft_lag_vgetmop`) is cached instead to preserve periodic rotations.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_project_b_vlag(fullin,lag_rep,vlag_rep,b_loc,rtol,warm_start)
CLASS(fem_interp), INTENT(inout) :: fullin !< Reference field interpolator (packed layout, B in 21:23)
CLASS(oft_scalar_fem), TARGET, INTENT(inout) :: lag_rep !< Active scalar Lagrange FE representation
CLASS(oft_fem_comp_type), TARGET, INTENT(inout) :: vlag_rep !< Active 3-component vector Lagrange FE representation
REAL(r8), TARGET, INTENT(inout) :: b_loc(:,:) !< Unpacked nodal magnetic field [lag_rep%ne, 3] (initial guess if warm_start)
REAL(r8), OPTIONAL, INTENT(in) :: rtol !< Relative CG tolerance wrt RHS norm (default 1e-12)
LOGICAL, OPTIONAL, INTENT(in) :: warm_start !< Use incoming b_loc as initial guess (default .FALSE.)
CLASS(oft_matrix), POINTER :: mop
CLASS(oft_solver), POINTER :: minv
CLASS(oft_vector), POINTER :: rhs,sol
REAL(r8), POINTER, CONTIGUOUS :: vtmp(:)
REAL(r8), ALLOCATABLE :: vectmp(:,:),rop(:)
INTEGER(i4), ALLOCATABLE :: j_loc(:)
INTEGER(i4) :: i,jc,m
REAL(r8) :: det,vol,goptmp(3,4),fulltmp(40),tol_loc,rhs_norm
LOGICAL :: curved,pm_save,is_revolved,use_cache,do_warm
DEBUG_STACK_PUSH
NULLIFY(mop,minv,rhs,sol)
tol_loc=1.d-12
IF(PRESENT(rtol))tol_loc=rtol
do_warm=.FALSE.
IF(PRESENT(warm_start))do_warm=warm_start
is_revolved=lag_rep%mesh%periodic%revolved
use_cache=.FALSE.
IF(ASSOCIATED(oft_xmhd_ops).AND.ASSOCIATED(oft_lagrange))THEN
  use_cache=ASSOCIATED(oft_lagrange,lag_rep)
END IF
!---Integrate <phi_lag, B0> over active level cells
ALLOCATE(vectmp(3,lag_rep%ne))
vectmp=0.d0
!$omp parallel private(j_loc,rop,curved,m,goptmp,vol,det,fulltmp,jc)
ALLOCATE(j_loc(lag_rep%nce),rop(lag_rep%nce))
!$omp do schedule(guided)
DO i=1,lag_rep%mesh%nc
  CALL lag_rep%ncdofs(i,j_loc)
  curved=cell_is_curved(lag_rep%mesh,i)
  DO m=1,lag_rep%quad%np
    IF(curved.OR.(m==1))CALL lag_rep%mesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
    det=vol*lag_rep%quad%wts(m)
    fulltmp=0.d0
    CALL fullin%interp(i,lag_rep%quad%pts(:,m),goptmp,fulltmp)
    CALL oft_lag_eval_all(lag_rep,i,lag_rep%quad%pts(:,m),rop)
    DO jc=1,lag_rep%nce
      !$omp atomic
      vectmp(1,j_loc(jc))=vectmp(1,j_loc(jc))+rop(jc)*fulltmp(21)*det
      !$omp atomic
      vectmp(2,j_loc(jc))=vectmp(2,j_loc(jc))+rop(jc)*fulltmp(22)*det
      !$omp atomic
      vectmp(3,j_loc(jc))=vectmp(3,j_loc(jc))+rop(jc)*fulltmp(23)*det
    END DO
  END DO
END DO
DEALLOCATE(j_loc,rop)
!$omp end parallel
!---Build or reuse cached mass matrix and Jacobi-CG solver
IF(use_cache)THEN
  IF(.NOT.ASSOCIATED(oft_xmhd_ops%b_proj_mop))THEN
    IF(is_revolved)THEN
      CALL oft_lag_vgetmop(vlag_rep,oft_xmhd_ops%b_proj_mop,'none')
    ELSE
      CALL oft_lag_getmop(lag_rep,oft_xmhd_ops%b_proj_mop,'none')
    END IF
  END IF
  IF(.NOT.ASSOCIATED(oft_xmhd_ops%b_proj_inv))THEN
    CALL create_cg_solver(oft_xmhd_ops%b_proj_inv)
    oft_xmhd_ops%b_proj_inv%A=>oft_xmhd_ops%b_proj_mop
    oft_xmhd_ops%b_proj_inv%its=-3
    oft_xmhd_ops%b_proj_inv%pm=.FALSE.
    CALL create_diag_pre(oft_xmhd_ops%b_proj_inv%pre)
  END IF
  mop=>oft_xmhd_ops%b_proj_mop
  minv=>oft_xmhd_ops%b_proj_inv
ELSE
  IF(is_revolved)THEN
    CALL oft_lag_vgetmop(vlag_rep,mop,'none')
  ELSE
    CALL oft_lag_getmop(lag_rep,mop,'none')
  END IF
  CALL create_cg_solver(minv)
  minv%A=>mop
  minv%its=-3
  minv%pm=.FALSE.
  CALL create_diag_pre(minv%pre)
END IF
!---Solve mass system(s)
IF(is_revolved)THEN
  CALL vlag_rep%vec_create(rhs)
  CALL vlag_rep%vec_create(sol)
  CALL rhs%set(0.d0)
  CALL lagrange_vector_repack(lag_rep,vectmp)
  DO i=1,3
    CALL rhs%borrow_local(vtmp,OFT_ACCESS_ACCUMULATE,i)
    vtmp=vectmp(i,:)
    CALL rhs%release_local(vtmp,OFT_ACCESS_ACCUMULATE,(i==3),i)
  END DO
  rhs_norm=SQRT(MAX(0.d0,rhs%dot(rhs)))
  IF(rhs_norm==0.d0)THEN
    b_loc=0.d0
  ELSE
    IF(do_warm)THEN
      CALL lagrange_vector_repack(lag_rep,b_loc,.TRUE.)
      DO i=1,3
        CALL sol%restore_local(b_loc(:,i),iblock=i,wait=(i<3))
      END DO
    ELSE
      CALL sol%set(0.d0)
    END IF
    minv%rtol=tol_loc
    minv%atol=MAX(1.d-14,tol_loc*rhs_norm)
    pm_save=oft_env%pm
    oft_env%pm=.FALSE.
    CALL minv%apply(sol,rhs)
    oft_env%pm=pm_save
    DO i=1,3
      vtmp=>b_loc(:,i)
      CALL sol%get_local(vtmp,iblock=i)
    END DO
    CALL lagrange_vector_unpack(lag_rep,b_loc,.TRUE.)
  END IF
ELSE
  CALL lag_rep%vec_create(rhs)
  CALL lag_rep%vec_create(sol)
  pm_save=oft_env%pm
  oft_env%pm=.FALSE.
  DO i=1,3
    CALL rhs%set(0.d0)
    CALL rhs%borrow_local(vtmp,OFT_ACCESS_ACCUMULATE)
    vtmp=vectmp(i,:)
    CALL rhs%release_local(vtmp,OFT_ACCESS_ACCUMULATE,.TRUE.)
    rhs_norm=SQRT(MAX(0.d0,rhs%dot(rhs)))
    IF(rhs_norm==0.d0)THEN
      b_loc(:,i)=0.d0
      CYCLE
    END IF
    IF(do_warm)THEN
      CALL sol%restore_local(b_loc(:,i))
    ELSE
      CALL sol%set(0.d0)
    END IF
    minv%rtol=tol_loc
    minv%atol=MAX(1.d-14,tol_loc*rhs_norm)
    CALL minv%apply(sol,rhs)
    vtmp=>b_loc(:,i)
    CALL sol%get_local(vtmp)
  END DO
  oft_env%pm=pm_save
END IF
!---Clean up temporary vectors (and solver/matrix when uncached)
DEALLOCATE(vectmp)
CALL rhs%delete
CALL sol%delete
DEALLOCATE(rhs,sol)
IF(.NOT.use_cache)THEN
  CALL minv%delete(.TRUE.)
  DEALLOCATE(minv)
  CALL mop%delete
  DEALLOCATE(mop)
END IF
DEBUG_STACK_POP
END SUBROUTINE xmhd_project_b_vlag
!------------------------------------------------------------------------------
FUNCTION mhd_eq3_get_eta() RESULT(eta_out)
REAL(r8) :: eta_out
eta_out = eta
END FUNCTION mhd_eq3_get_eta
!------------------------------------------------------------------------------
!> Override simulation resistivity eta [m^2/s] (forces constant uniform eta)
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_set_eta(new_eta)
REAL(r8), INTENT(in) :: new_eta
eta = new_eta
eta_temp = -1.d0
END SUBROUTINE mhd_eq3_set_eta
!------------------------------------------------------------------------------
!> Initialize persistent 5-field (B, V) fixed-point equilibrium relaxation solver
!!
!! Reads `xmhd_options` and `<xmhd>` XML once, enforces equilibrium mode
!! (`xmhd_adv_den=F`, `xmhd_adv_temp=F`, `xmhd_diss_centered=T`, `xmhd_nl_be=T`),
!! builds composite FE operators, 2x2 Block-Schur preconditioner, MFNK/GMRES/Newton
!! solvers, and divergence cleaner once for reuse across outer Picard iterations.
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_setup(initial_fields, pre_xml_node)
TYPE(xmhd_sub_fields), INTENT(inout) :: initial_fields !< Initial B, V, Ne (constant rho0 reference), Ti
TYPE(xml_node), POINTER, OPTIONAL, INTENT(in) :: pre_xml_node !< Optional XML root/<xmhd>/<pre> node (falls back to oft_env%xml)
INTEGER(i4) :: nlevels, i, rst_ind, nsteps, rst_freq, nclean, maxextrap
INTEGER(i4), ALLOCATABLE :: levels(:)
REAL(r8) :: dt, lin_tol, nl_tol
TYPE(oft_h1_zeroi), TARGET :: h1_zeroi
TYPE(oft_timer) :: stimer
DEBUG_STACK_PUSH
IF(eq_initialized)CALL mhd_eq3_cleanup()
mg_mesh => xmhd_ML_hcurl%ml_mesh
IF(.NOT.oft_3D_hcurl_cast(oft_hcurl, xmhd_ML_hcurl%current_level)) &
  CALL oft_abort("Invalid Curl FE object", "mhd_eq3_setup", __FILE__)
IF(.NOT.oft_3D_lagrange_cast(oft_lagrange, xmhd_ML_lagrange%current_level)) &
  CALL oft_abort("Invalid Lagrange FE object", "mhd_eq3_setup", __FILE__)
IF(.NOT.oft_3D_h1_cast(oft_hgrad, xmhd_ML_H1grad%current_level)) &
  CALL oft_abort("Invalid Grad FE object", "mhd_eq3_setup", __FILE__)
mesh => oft_hcurl%mesh
!--- Read standard xmhd_options namelist & XML
IF(PRESENT(pre_xml_node))THEN
  CALL xmhd_read_settings(dt, lin_tol, nl_tol, rst_ind, nsteps, rst_freq, nclean, maxextrap, &
    eq_ittarget, eq_nl_update, xml_root_in=pre_xml_node, allow_missing_nml=.TRUE.)
ELSE
  CALL xmhd_read_settings(dt, lin_tol, nl_tol, rst_ind, nsteps, rst_freq, nclean, maxextrap, &
    eq_ittarget, eq_nl_update)
END IF
!--- Enforce equilibrium fixed-point (B, V) Backward Euler mode
xmhd_adv_den = .FALSE.
xmhd_adv_temp = .FALSE.
xmhd_two_temp = .FALSE.
xmhd_ohmic = .FALSE.
xmhd_visc_heat = .FALSE.
xmhd_diss_centered = .TRUE.
xmhd_nl_be = .TRUE.
xmhd_si_sound = 0.d0
d2_dens = -1.d0
eta_temp = -1.d0 ! Uniform constant eta_sim so <eta*(J - J_bs).B> = 0 => <J.B> = <J_bs.B>
CALL xmhd_check_settings()
IF(den_scale < 0.d0)den_scale = SQRT(initial_fields%Ne%dot(initial_fields%Ne) / REAL(initial_fields%Ne%ng, 8))
IF(vel_scale < 0.d0)THEN
  IF((den_scale > 0.d0).AND.(m_ion > 0.d0))THEN
    vel_scale = 1.d0 / SQRT(mu0 * den_scale * m_ion)
  ELSE
    vel_scale = 1.d3
  END IF
END IF
IF(temp_scale < 0.d0)temp_scale = 1.d0
eq_dt_default = dt
!--- Setup FE representations and solver vectors
CALL xmhd_setup_rep()
CALL oft_xmhd_create(eq_u)
CALL oft_xmhd_create(eq_up)
CALL oft_xmhd_create(eq_v)
!--- Divergence cleaner
CALL xmhd_ML_hcurl_grad%vec_create(eq_sub_fields%B)
CALL eq_divout%setup(xmhd_ML_hcurl_grad, "grnd")
eq_divout%pm = .FALSE.
IF(TRIM(bbc) == "ic")eq_divout%keep_boundary = .TRUE.
!--- Pack initial fields (copy into scaled eq_u without destroying caller's initial_fields)
CALL initial_fields%V%scale(1.d0 / vel_scale)
CALL initial_fields%Ne%scale(1.d0 / den_scale)
IF(ASSOCIATED(initial_fields%Ti))CALL initial_fields%Ti%scale(1.d0 / temp_scale)
CALL oft_xmhd_push(initial_fields, eq_u)
CALL initial_fields%V%scale(vel_scale)
CALL initial_fields%Ne%scale(den_scale)
IF(ASSOCIATED(initial_fields%Ti))CALL initial_fields%Ti%scale(temp_scale)
!--- Setup B-norm for divout
IF(.NOT.xmhd_bnorm_force)THEN
  CALL oft_xmhd_pop(eq_u, eq_sub_fields)
  CALL xmhd_ML_H1grad%vec_create(eq_divout%bnorm)
  CALL hcurl_grad_div(xmhd_ML_hcurl_grad%current_level, eq_sub_fields%B, eq_divout%bnorm)
  h1_zeroi%ML_H1_rep => xmhd_ML_H1grad
  CALL h1_zeroi%apply(eq_divout%bnorm)
END IF
!--- Allocate operators and build initial preconditioner
CALL xmhd_alloc_ops()
jac_dt = dt
xmhd_opdt = dt
xmhd_opcount = 0
ALLOCATE(neg_flag(3, mesh%nc), neg_source(3, mesh%nc))
neg_flag = 0.d0; neg_source = 0.d0
NULLIFY(xmhd_si_ref, xmhd_si_b_src)
IF(ALLOCATED(xmhd_si_b_vlag))DEALLOCATE(xmhd_si_b_vlag)
CALL xmhd_v_subgrid_setup(eq_u)
CALL xmhd_set_ops(eq_u)
eq_mesh_vol = oft_mpi_sum(SUM(mesh%cv))
!--- Setup linear solver (MFNK or assembled)
IF(xmhd_mfnk)THEN
  CALL eq_up%set(1.d0)
  CALL eq_up%set(mesh%hrms, iblock=1)
  CALL eq_up%set(mesh%hrms, iblock=2)
  CALL mfmat%setup(eq_u, oft_xmhd_ops%A, eq_up)
  mfmat%b0 = 1.d-5
  eq_solver%A => mfmat
ELSE
  eq_solver%A => oft_xmhd_ops%J
END IF
eq_solver%its = gmres_maxits
eq_solver%atol = lin_tol
eq_solver%rtol = lin_rtol
eq_solver%itplot = 1
eq_solver%nrits = gmres_ninner
eq_solver%pm = oft_env%pm
!--- Setup 2x2 Block-Schur (or XML) preconditioner
nlevels = xmhd_nlevels - xmhd_minlev + 1
NULLIFY(eq_solver%pre)
IF(xmhd_use_schur)THEN
  CALL xmhd_init_schur_pre(eq_solver%pre, nlevels)
ELSE IF(nlevels == 1)THEN
  IF(xmhd_pre_node%associated())THEN
    CALL create_solver_xml(eq_solver%pre, xmhd_pre_node)
  ELSE
    CALL create_diag_pre(eq_solver%pre)
  END IF
ELSE
  ALLOCATE(levels(nlevels))
  levels = (/(i, i=xmhd_minlev, xmhd_nlevels)/)
  xmhd_ml_vecspace%ML_FE_rep => ML_xmhd_rep
  CALL create_mlpre(eq_solver%pre, ml_J, levels, nlevels=nlevels, &
    ml_vecspace=xmhd_ml_vecspace, stype=2, nu=nu_xmhd(xmhd_minlev:xmhd_nlevels), &
    xml_root=xmhd_pre_node)
  DEALLOCATE(levels)
END IF
xmhd_pre => eq_solver%pre
IF(.NOT.xmhd_use_schur)xmhd_pre%A => oft_xmhd_ops%J
eq_t_eval = 0.d0; eq_t_lu = 0.d0; eq_t_solve = 0.d0
eq_n_eval = 0; eq_n_lu = 0
schur_n_apply = 0; schur_t_apply = 0.d0; schur_t_b_solve = 0.d0; schur_t_v_solve = 0.d0
IF(oft_env%head_proc)CALL stimer%tick()
CALL xmhd_pre%update(.TRUE.)
IF(oft_env%head_proc)THEN
  eq_t_lu = eq_t_lu + stimer%tock()
  eq_n_lu = eq_n_lu + 1
END IF
!--- Setup Newton solver
eq_nksolver%A => oft_xmhd_ops%A
eq_nksolver%J_inv => eq_solver
eq_nksolver%its = 25
eq_nksolver%atol = nl_tol
eq_nksolver%rtol = 1.d-20
eq_nksolver%ew_forcing = ew_forcing
eq_nksolver%ew_gamma = ew_gamma
eq_nksolver%ew_alpha = ew_alpha
eq_nksolver%ew_eta0 = ew_eta0
eq_nksolver%ew_eta_max = ew_eta_max
IF(xmhd_mfnk)THEN
  eq_nksolver%J_update => xmhd_mfnk_update
  eq_nksolver%up_freq = 1
ELSE
  eq_nksolver%J_update => xmhd_set_ops
  eq_nksolver%up_freq = 4
END IF
eq_step_total = 0
eq_initialized = .TRUE.
IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1)))THEN
  WRITE(*,'(A)')'======================================================'
  WRITE(*,'(A)')'Initialized persistent 5-field (B,V) mhd_eq3 solver'
  WRITE(*,'(2X,A,ES11.3,A,ES11.3,A,ES11.3)')'eta_sim = ', eta, '  nu_visc = ', nu_visc, '  mu_ion = ', mu_ion
  WRITE(*,'(2X,A,ES11.3,A,ES11.3,A,L1)')'xmhd_si = ', xmhd_si, '  dt_def  = ', eq_dt_default, '  ew = ', ew_forcing
  WRITE(*,'(2X,A,L1,A,L1,A,ES11.3)')'BlockSchur = ', xmhd_use_schur, '  MFNK = ', xmhd_mfnk, '  vel_scale = ', vel_scale
  WRITE(*,'(A)')'======================================================'
END IF
DEBUG_STACK_POP
END SUBROUTINE mhd_eq3_setup
!------------------------------------------------------------------------------
!> Perform one inner MHD relaxation stage at fixed prescribed p(x) and lambda_bs(x)
!!
!! Advances `(B, V)` by `nsteps_stage` L-stable Backward Euler steps using the
!! persistent 2x2 Block-Schur preconditioner and returns updated `B_out`, `V_out`,
!! kinetic energy, relative B-field change, and solver iteration totals.
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_relax(nsteps_stage, dt_in, reset_V, do_divclean, &
    B_out, V_out, ekin_out, dB_rel_out, lits_out, nlits_out, &
    p_vec, lam_mu_vec, force_pre_update, verbose, nl_tol_in, dt_end_out, si_in, eta_vec)
INTEGER(i4), INTENT(in) :: nsteps_stage !< Number of Backward Euler steps in this stage
REAL(r8), INTENT(in) :: dt_in !< Target time step [s]
LOGICAL, INTENT(in) :: reset_V !< Zero velocity V at start of stage?
LOGICAL, INTENT(in) :: do_divclean !< Apply H(curl) divergence clean at start of stage?
CLASS(oft_vector), INTENT(inout) :: B_out !< Updated magnetic field
CLASS(oft_vector), TARGET, INTENT(inout) :: V_out !< Updated velocity field [m/s]
REAL(r8), INTENT(out) :: ekin_out !< Final kinetic energy per period [J]
REAL(r8), INTENT(out) :: dB_rel_out !< Relative L2 change ||B_end - B_start|| / ||B_end||
INTEGER(i4), INTENT(out) :: lits_out !< Total GMRES iterations over stage
INTEGER(i4), INTENT(out) :: nlits_out !< Total Newton iterations over stage
CLASS(oft_vector), TARGET, OPTIONAL, INTENT(in) :: p_vec !< Prescribed pressure p(x) [Pa]
CLASS(oft_vector), TARGET, OPTIONAL, INTENT(in) :: lam_mu_vec !< Prescribed mu0*lambda_bs(x) [1/m]
LOGICAL, OPTIONAL, INTENT(in) :: force_pre_update !< Force preconditioner refactor at stage start?
LOGICAL, OPTIONAL, INTENT(in) :: verbose !< Print per-step progress?
REAL(r8), OPTIONAL, INTENT(in) :: nl_tol_in !< Override Newton absolute tolerance for this stage
REAL(r8), OPTIONAL, INTENT(out) :: dt_end_out !< Actual ending time step [s] after any retries
REAL(r8), OPTIONAL, INTENT(in) :: si_in !< Override semi-implicit parameter xmhd_si for this stage
CLASS(oft_vector), TARGET, OPTIONAL, INTENT(in) :: eta_vec !< Optional spatially varying resistivity eta(x) [m^2/s]
INTEGER(i4) :: i, j, baseit, nredo
REAL(r8) :: dt, dt_max_loc, mer, ver, bnorm_new, bnorm_diff, t_step, nl_tol_save, si_save
LOGICAL :: do_force, do_verb
CLASS(oft_vector), POINTER :: B_start, B_diff
TYPE(oft_timer) :: stimer, ptimer
DEBUG_STACK_PUSH
IF(.NOT.eq_initialized)CALL oft_abort("Call mhd_eq3_setup before mhd_eq3_relax", &
  "mhd_eq3_relax", __FILE__)
NULLIFY(eq_p_field, eq_lam_mu_field, eq_eta_field)
IF(PRESENT(p_vec))eq_p_field => p_vec
IF(PRESENT(lam_mu_vec))eq_lam_mu_field => lam_mu_vec
IF(PRESENT(eta_vec))eq_eta_field => eta_vec
do_force = .FALSE.
IF(PRESENT(force_pre_update))do_force = force_pre_update
do_verb = .FALSE.
IF(PRESENT(verbose))do_verb = verbose
nl_tol_save = eq_nksolver%atol
IF(PRESENT(nl_tol_in))THEN
  IF(nl_tol_in > 0.d0)eq_nksolver%atol = nl_tol_in
END IF
si_save = xmhd_si
IF(PRESENT(si_in))THEN
  IF(si_in >= 0.d0)THEN
    IF(ABS(si_in - xmhd_si) > 1.d-6)do_force = .TRUE.
    xmhd_si = si_in
  END IF
END IF
!--- When xmhd_si_pre_only=T, scale J_VV semi-implicit term harmonically with dt/tau_R
!--- so S_V matches the exact Alfven (dt<<tau_R) and resistive Hartmann (dt>>tau_R) Schur complement
IF(xmhd_si_pre_only .AND. si_save > 0.d0)THEN
  xmhd_si = si_save / (1.d0 + dt_in * MAX(eta, 1.d-6) / 0.0225d0)
END IF
!--- Save B at start of stage to measure ||Delta B|| / ||B||
CALL xmhd_ML_hcurl_grad%vec_create(B_start)
CALL xmhd_ML_hcurl_grad%vec_create(B_diff)
CALL oft_xmhd_pop(eq_u, eq_sub_fields)
CALL B_start%add(0.d0, 1.d0, eq_sub_fields%B)
!--- Optional divergence clean at start of stage (so stage ends on exact Newton solution)
IF(do_divclean)THEN
  CALL eq_divout%apply(eq_sub_fields%B)
  CALL oft_xmhd_push(eq_sub_fields, eq_u)
END IF
!--- Optionally reset velocity to zero at start of outer Picard iteration
IF(reset_V)THEN
  CALL eq_u%set(0.d0, iblock=3)
  CALL eq_u%set(0.d0, iblock=4)
  CALL eq_u%set(0.d0, iblock=5)
END IF
dt = dt_in
dt_max_loc = dt_in
lits_out = 0
nlits_out = 0
baseit = -1
nredo = 0
IF(do_force)xmhd_opcount = 0
!--- Inner Backward Euler relaxation loop
DO i = 1, nsteps_stage
  IF(oft_env%head_proc)CALL stimer%tick()
  CALL eq_up%add(0.d0, 1.d0, eq_u)
  IF(xmhd_si > 0.d0)THEN
    xmhd_si_ref => eq_up
    CALL xmhd_update_si_b_vlag(eq_up)
  END IF
  IF(MOD(xmhd_opcount, xmhd_prefreq) == 0 .OR. ABS(xmhd_opdt - dt) / MAX(dt, 1.d-30) > 0.15d0)THEN
    xmhd_opcount = 0
  END IF
  IF(xmhd_mfnk .AND. xmhd_opcount /= 0 .AND. (eq_nksolver%lits > baseit + 25 .OR. eq_nksolver%nlits >= eq_nl_update))THEN
    IF(nredo < 1)THEN
      jac_dt = dt
      xmhd_skip_update = .FALSE.
      CALL xmhd_set_ops(eq_u)
      xmhd_skip_update = .TRUE.
      baseit = -1
      nredo = nredo + 1
    ELSE
      xmhd_opcount = 0
    END IF
  END IF
  IF(xmhd_opcount == 0)THEN
    IF(oft_env%head_proc)CALL ptimer%tick()
    jac_dt = dt
    xmhd_skip_update = .FALSE.
    CALL xmhd_set_ops(eq_u)
    xmhd_skip_update = .TRUE.
    CALL xmhd_pre%update(do_force .AND. (i == 1))
    IF(oft_env%head_proc)THEN
      eq_t_lu = eq_t_lu + ptimer%tock()
      eq_n_lu = eq_n_lu + 1
    END IF
    xmhd_opdt = dt
    xmhd_opcount = 0
    baseit = -1
    nredo = 0
  END IF
  xmhd_opcount = xmhd_opcount + 1
  !--- Retry loop with dt halving if Newton fails
  DO j = 1, 5
    !--- Backward Euler RHS: M*u^n + s*dt^2*W_ref(V^n)
    NULLIFY(oft_xmhd_ops%A%up)
    oft_xmhd_ops%A%be_rhs = .TRUE.
    oft_xmhd_ops%A%be_dt  = dt
    oft_xmhd_ops%A%dt     = 0.d0
    CALL oft_xmhd_ops%A%apply(eq_u, eq_v)
    mer = oft_xmhd_ops%A%diag_vals(1) / 2.d0
    ver = oft_xmhd_ops%A%diag_vals(2) * m_ion / 2.d0
    !--- Backward Euler LHS: M*u^{n+1} + dt*F(u^{n+1}) + s*dt^2*W_ref(V^{n+1})
    oft_xmhd_ops%A%be_rhs = .FALSE.
    oft_xmhd_ops%A%be_dt  = 0.d0
    oft_xmhd_ops%A%dt     = dt
    jac_dt = dt
    IF(oft_env%head_proc)CALL ptimer%tick()
    CALL eq_nksolver%apply(eq_u, eq_v)
    IF(oft_env%head_proc)eq_t_solve = eq_t_solve + ptimer%tock()
    IF(eq_nksolver%cits < 0)THEN
      CALL eq_u%add(0.d0, 1.d0, eq_up)
      dt = dt * 0.5d0
      IF(xmhd_si_pre_only .AND. si_save > 0.d0)THEN
        xmhd_si = si_save / (1.d0 + dt * MAX(eta, 1.d-6) / 0.0225d0)
      END IF
      IF(oft_env%head_proc)CALL ptimer%tick()
      jac_dt = dt
      xmhd_skip_update = .FALSE.
      CALL xmhd_set_ops(eq_u)
      xmhd_skip_update = .TRUE.
      CALL xmhd_pre%update(.TRUE.)
      IF(oft_env%head_proc)THEN
        eq_t_lu = eq_t_lu + ptimer%tock()
        eq_n_lu = eq_n_lu + 1
      END IF
      xmhd_opdt = dt
      xmhd_opcount = 1
      IF(oft_env%head_proc .AND. (oft_env%pm .OR. oft_debug_print(1))) &
        WRITE(*,'(4X,A,ES11.3)')'NL retry: halving dt to ', dt
    ELSE
      EXIT
    END IF
    IF(j == 5)CALL oft_abort('mhd_eq3_relax NL solver failed after 5 retries', &
      'mhd_eq3_relax', __FILE__)
  END DO
  eq_step_total = eq_step_total + 1
  lits_out  = lits_out  + eq_nksolver%lits
  nlits_out = nlits_out + eq_nksolver%nlits
  IF(baseit < 0)baseit = eq_nksolver%lits
  !--- Gently recover dt back toward dt_max_loc after a retry
  IF(dt < dt_max_loc .AND. eq_nksolver%nlits <= 3)dt = MIN(dt * 1.5d0, dt_max_loc)
  IF(oft_env%head_proc .AND. do_verb)THEN
    t_step = stimer%tock()
    WRITE(*,'(4X,A,I4,A,I4,A,I3,A,F7.3,A,ES10.2,A,ES10.2)') &
      'EqStep ', eq_step_total, '  lits=', eq_nksolver%lits, '  nl=', eq_nksolver%nlits, &
      '  t=', t_step, 's  dt=', dt, '  Ekin=', ver
  END IF
END DO
!--- Final kinetic energy check on updated eq_u
oft_xmhd_ops%A%be_rhs = .TRUE.
oft_xmhd_ops%A%be_dt  = dt
oft_xmhd_ops%A%dt     = 0.d0
CALL oft_xmhd_ops%A%apply(eq_u, eq_v)
oft_xmhd_ops%A%be_rhs = .FALSE.
ekin_out = oft_xmhd_ops%A%diag_vals(2) * m_ion / 2.d0
!--- Unpack B_out and V_out (in physical units [T] and [m/s])
eq_sub_fields%V => V_out
CALL oft_xmhd_pop(eq_u, eq_sub_fields)
NULLIFY(eq_sub_fields%V)
CALL B_out%add(0.d0, 1.d0, eq_sub_fields%B)
CALL V_out%scale(vel_scale)
!--- Relative change in B over stage
CALL B_diff%add(0.d0, 1.d0, B_out)
CALL B_diff%add(1.d0, -1.d0, B_start)
bnorm_new  = SQRT(MAX(B_out%dot(B_out), 1.d-30))
bnorm_diff = SQRT(MAX(B_diff%dot(B_diff), 0.d0))
dB_rel_out = bnorm_diff / bnorm_new
IF(PRESENT(dt_end_out))dt_end_out = dt
eq_nksolver%atol = nl_tol_save
xmhd_si = si_save
CALL B_start%delete(); DEALLOCATE(B_start)
CALL B_diff%delete();  DEALLOCATE(B_diff)
DEBUG_STACK_POP
END SUBROUTINE mhd_eq3_relax
!------------------------------------------------------------------------------
!> Overwrite the magnetic field block inside persistent `eq_u` from external `B_in`
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_sync_B(B_in)
CLASS(oft_vector), INTENT(inout) :: B_in !< Updated magnetic field
DEBUG_STACK_PUSH
IF(.NOT.eq_initialized)CALL oft_abort("Call mhd_eq3_setup before mhd_eq3_sync_B", &
  "mhd_eq3_sync_B", __FILE__)
CALL eq_sub_fields%B%add(0.d0, 1.d0, B_in)
CALL oft_xmhd_push(eq_sub_fields, eq_u)
DEBUG_STACK_POP
END SUBROUTINE mhd_eq3_sync_B
!------------------------------------------------------------------------------
!> Update `eq_divout%bnorm` and apply exact curl-free harmonic Neumann lift
!! \f$ \mathbf{B} \leftarrow \mathbf{B} + \nabla\phi_b \f$ to match new boundary
!! normal flux `bnorm_in`, then synchronize `eq_u`
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_apply_bnorm(bnorm_in, B_inout)
CLASS(oft_vector), INTENT(inout) :: bnorm_in !< Target H^1 boundary normal flux vector
CLASS(oft_vector), INTENT(inout) :: B_inout !< Magnetic field updated in place
DEBUG_STACK_PUSH
IF(.NOT.eq_initialized)CALL oft_abort("Call mhd_eq3_setup before mhd_eq3_apply_bnorm", &
  "mhd_eq3_apply_bnorm", __FILE__)
IF(.NOT.ASSOCIATED(eq_divout%bnorm))THEN
  CALL xmhd_ML_H1grad%vec_create(eq_divout%bnorm)
END IF
CALL eq_divout%bnorm%add(0.d0, 1.d0, bnorm_in)
CALL eq_divout%apply(B_inout)
CALL mhd_eq3_sync_B(B_inout)
DEBUG_STACK_POP
END SUBROUTINE mhd_eq3_apply_bnorm
!------------------------------------------------------------------------------
!> Export single-rank assembled `J_BB` and `S_V` blocks in 0-based CSR HDF5 format
!! for external GPU `cuDSS` benchmarking
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_export_gpu_mats(prefix)
CHARACTER(LEN=*), INTENT(in) :: prefix !< Output path prefix
INTEGER(i4) :: nlev
CLASS(oft_vector), POINTER :: u_b, u_v
DEBUG_STACK_PUSH
IF(.NOT.eq_initialized)CALL oft_abort("Call mhd_eq3_setup before mhd_eq3_export_gpu_mats", &
  "mhd_eq3_export_gpu_mats", __FILE__)
IF(.NOT.xmhd_use_schur)THEN
#ifdef MHD_EQ3_DEBUG_OUTPUT
  IF(oft_env%head_proc)WRITE(*,'(A)')'GPU_MAT_EXPORT skipped: xmhd_use_schur is .FALSE.'
#endif
  DEBUG_STACK_POP
  RETURN
END IF
IF(oft_env%nprocs > 1)THEN
#ifdef MHD_EQ3_DEBUG_OUTPUT
  IF(oft_env%head_proc)WRITE(*,'(A)')'GPU_MAT_EXPORT skipped: single-rank (nprocs=1) required'
#endif
  DEBUG_STACK_POP
  RETURN
END IF
nlev = SIZE(ml_JBB)
CALL ML_schur_B%vec_create(u_b)
CALL ML_schur_V%vec_create(u_v)
CALL export_one_csr(ml_JBB(nlev)%m, u_b, TRIM(prefix)//'_JBB.h5', 'J_BB')
CALL export_one_csr(ml_SV(nlev)%m, u_v, TRIM(prefix)//'_SV.h5', 'S_V')
CALL u_b%delete(); DEALLOCATE(u_b)
CALL u_v%delete(); DEALLOCATE(u_v)
DEBUG_STACK_POP
CONTAINS
SUBROUTINE export_one_csr(mat_in, u_ref, fname, label)
CLASS(oft_matrix), POINTER, INTENT(in) :: mat_in
CLASS(oft_vector), INTENT(inout) :: u_ref
CHARACTER(LEN=*), INTENT(in) :: fname, label
CLASS(oft_native_matrix), POINTER :: A_nat, A_exp
TYPE(oft_native_submatrix), TARGET :: A_slc
INTEGER(i4) :: i
LOGICAL :: has_per
INTEGER(i4), ALLOCATABLE :: indptr0(:), indices0(:)
IF(.NOT.native_matrix_cast(A_nat, mat_in))THEN
  CALL oft_abort("Native matrix required for export_one_csr", "mhd_eq3_export_gpu_mats", __FILE__)
END IF
has_per = .FALSE.
IF(ASSOCIATED(u_ref%stitch_info))THEN
  IF((.NOT.u_ref%stitch_info%skip) .AND. ASSOCIATED(A_nat%i_map))THEN
    DO i = 1, A_nat%ni
      IF(A_nat%i_map(i)%per)has_per = .TRUE.
    END DO
  END IF
END IF
IF(has_per)THEN
  A_nat%full_current = .FALSE.
  CALL A_slc%setup(A_nat, u_ref)
  A_exp => A_slc
ELSE
  A_exp => A_nat
END IF
ALLOCATE(indptr0(A_exp%nr + 1), indices0(A_exp%nnz))
indptr0 = A_exp%kr(1:A_exp%nr + 1) - 1
indices0 = A_exp%lc(1:A_exp%nnz) - 1
CALL hdf5_create_file(TRIM(fname))
CALL hdf5_write((/ A_exp%nr, A_exp%nc, A_exp%nnz /), TRIM(fname), 'shape_nnz')
CALL hdf5_write(indptr0, TRIM(fname), 'indptr')
CALL hdf5_write(indices0, TRIM(fname), 'indices')
CALL hdf5_write(A_exp%M(1:A_exp%nnz), TRIM(fname), 'data')
#ifdef MHD_EQ3_DEBUG_OUTPUT
WRITE(*,'(A,A,A,I8,A,I8,A,I10,A,L1,2A)')'GPU_MAT_EXPORT: ', TRIM(label), &
  '  nr=', A_exp%nr, '  nc=', A_exp%nc, '  nnz=', A_exp%nnz, &
  '  periodic_sliced=', has_per, '  file=', TRIM(fname)
#endif
DEALLOCATE(indptr0, indices0)
IF(has_per)CALL A_slc%delete()
END SUBROUTINE export_one_csr
END SUBROUTINE mhd_eq3_export_gpu_mats
!------------------------------------------------------------------------------
!> Assemble and factor the exact coupled steady-state monolithic Jacobian
!! \f$ J_{\mathrm{ss}} \f$ once at the converged equilibrium state `eq_u`
!! for fast forward-mode IFT tangent solves (ET-1).
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_tangent_setup(p_vec, lam_mu_vec, dt_tan, t_fac_out, eta_vec)
CLASS(oft_vector), TARGET, INTENT(inout) :: p_vec !< Converged equilibrium pressure p*(x) [Pa]
CLASS(oft_vector), TARGET, INTENT(inout) :: lam_mu_vec !< Converged equilibrium mu0*lam*(x) [1/m]
REAL(r8), INTENT(in) :: dt_tan !< Steady-state scaling dt (typically matching dt_relax)
REAL(r8), INTENT(out) :: t_fac_out !< Wall time [s] for Jacobian assembly + STRUMPACK factorization
CLASS(oft_vector), TARGET, OPTIONAL, INTENT(inout) :: eta_vec !< Optional spatially varying eta(x) [m^2/s]
TYPE(oft_timer) :: stimer
DEBUG_STACK_PUSH
IF(.NOT.eq_initialized)CALL oft_abort("Call mhd_eq3_setup before mhd_eq3_tangent_setup", &
  "mhd_eq3_tangent_setup", __FILE__)
IF(tan_initialized)CALL mhd_eq3_tangent_cleanup()
CALL oft_xmhd_create(tan_r0)
CALL oft_xmhd_create(tan_r1)
CALL oft_xmhd_create(tan_rhs)
CALL oft_xmhd_create(tan_du)
CALL xmhd_ML_lagrange%vec_create(tan_lam_base)
CALL xmhd_ML_lagrange%vec_create(tan_lam_pert)
CALL xmhd_ML_lagrange%vec_create(tan_p_base)
CALL xmhd_ML_lagrange%vec_create(tan_p_pert)
CALL tan_lam_base%add(0.d0, 1.d0, lam_mu_vec)
CALL tan_p_base%add(0.d0, 1.d0, p_vec)
NULLIFY(tan_eta_base)
IF(PRESENT(eta_vec))THEN
  CALL xmhd_ML_lagrange%vec_create(tan_eta_base)
  CALL tan_eta_base%add(0.d0, 1.d0, eta_vec)
END IF
!--- Configure steady-state monolithic operator at eq_u using large dt_tan
!--- (mass_wt_b = 1 preserves O(1) H(curl)+Grad(H^1) gauge conditioning & flux constraint
!--- without row_perm=T, while 1/dt_tan << eta/a^2 and 1/dt_tan << xmhd_drag gives <0.05% steady-state error)
xmhd_pure_newton = .FALSE.
xmhd_si = 0.d0
NULLIFY(xmhd_si_ref)
tan_dt_loc = MAX(dt_tan * 100.d0, 500.d0)
jac_dt = tan_dt_loc
oft_xmhd_ops%A%be_rhs = .FALSE.
oft_xmhd_ops%A%be_dt = 0.d0
oft_xmhd_ops%A%dt = tan_dt_loc
eq_p_field => tan_p_base
eq_lam_mu_field => tan_lam_base
IF(ASSOCIATED(tan_eta_base))THEN
  eq_eta_field => tan_eta_base
ELSE
  NULLIFY(eq_eta_field)
END IF
!--- Cache baseline steady-state residual R0 = R(u*; lam*, p*)
CALL oft_xmhd_ops%A%apply(eq_u, tan_r0)
!--- Assemble coupled steady-state Jacobian J_ss and factor ONCE with STRUMPACK
CALL stimer%tick()
xmhd_skip_update = .FALSE.
CALL xmhd_set_ops(eq_u)
xmhd_skip_update = .TRUE.
CALL xmhd_pre%update(.TRUE.)
!--- Force eager STRUMPACK LU factorization inside setup so t_fac_out reflects true one-time cost
CALL tan_rhs%set(0.d0)
CALL tan_du%set(0.d0)
CALL xmhd_pre%apply(tan_du, tan_rhs)
IF(xmhd_mfnk)CALL mfmat%update(eq_u)
t_fac_out = stimer%tock()
!--- Configure tangent GMRES solver reusing the single factored preconditioner
IF(xmhd_mfnk)THEN
  tan_solver%A => mfmat
ELSE
  tan_solver%A => oft_xmhd_ops%J
END IF
tan_solver%pre => xmhd_pre
tan_solver%its = 40
tan_solver%nrits = 40
tan_solver%rtol = 1.d-7
tan_solver%atol = 1.d-14
tan_solver%pm = .FALSE.
tan_initialized = .TRUE.
DEBUG_STACK_POP
END SUBROUTINE mhd_eq3_tangent_setup
!------------------------------------------------------------------------------
!> Solve the exact linearized steady-state coupled (B, V) tangent system
!! \f$ J_{\mathrm{ss}}\,\delta\mathbf{u} = -\partial_{\lambda}R[\delta\lambda]
!! - \partial_p R[\delta p] \f$ reusing the single factored `STRUMPACK` LU.
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_tangent_solve(dlam_mu_vec, dB_out, dV_out, lits_out, t_sol_out, dp_vec)
CLASS(oft_vector), OPTIONAL, INTENT(inout) :: dlam_mu_vec !< Applied mu0*delta_lambda(x) [1/m]
CLASS(oft_vector), INTENT(inout) :: dB_out !< Linearized magnetic field response delta_B [T]
CLASS(oft_vector), TARGET, INTENT(inout) :: dV_out !< Linearized velocity response delta_V [m/s]
INTEGER(i4), INTENT(out) :: lits_out !< GMRES iterations used
REAL(r8), INTENT(out) :: t_sol_out !< Solve wall time [s]
CLASS(oft_vector), OPTIONAL, INTENT(inout) :: dp_vec !< Optional pressure perturbation delta_p(x) [Pa]
REAL(r8) :: rhs_norm
TYPE(oft_timer) :: stimer
DEBUG_STACK_PUSH
IF(.NOT.tan_initialized)CALL oft_abort("Call mhd_eq3_tangent_setup before mhd_eq3_tangent_solve", &
  "mhd_eq3_tangent_solve", __FILE__)
CALL stimer%tick()
!--- Build exact linear RHS = -(R(u*; lam*+dlam, p*+dp) - R(u*; lam*, p*))
!--- Residual A is strictly affine in (lam_mu, p) so this is machine-precision exact!
CALL tan_lam_pert%add(0.d0, 1.d0, tan_lam_base)
IF(PRESENT(dlam_mu_vec))CALL tan_lam_pert%add(1.d0, 1.d0, dlam_mu_vec)
CALL tan_p_pert%add(0.d0, 1.d0, tan_p_base)
IF(PRESENT(dp_vec))CALL tan_p_pert%add(1.d0, 1.d0, dp_vec)
eq_lam_mu_field => tan_lam_pert
eq_p_field => tan_p_pert
IF(ASSOCIATED(tan_eta_base))THEN
  eq_eta_field => tan_eta_base
ELSE
  NULLIFY(eq_eta_field)
END IF
oft_xmhd_ops%A%be_rhs = .FALSE.
oft_xmhd_ops%A%be_dt = 0.d0
oft_xmhd_ops%A%dt = tan_dt_loc
CALL oft_xmhd_ops%A%apply(eq_u, tan_r1)
!--- Restore baseline field pointers before linear solve (mfmat evaluates around u*, lam*, p*)
eq_lam_mu_field => tan_lam_base
eq_p_field => tan_p_base
CALL tan_rhs%add(0.d0, 1.d0, tan_r0)
CALL tan_rhs%add(1.d0, -1.d0, tan_r1)
rhs_norm = SQRT(MAX(tan_rhs%dot(tan_rhs), 0.d0))
IF(rhs_norm < 1.d-30)THEN
  CALL dB_out%set(0.d0)
  CALL dV_out%set(0.d0)
  lits_out = 0
  t_sol_out = stimer%tock()
  DEBUG_STACK_POP
  RETURN
END IF
tan_solver%atol = MAX(1.d-14, 1.d-7 * rhs_norm)
CALL tan_du%set(0.d0)
CALL tan_solver%apply(tan_du, tan_rhs)
lits_out = tan_solver%cits
!--- Unpack delta_B [T] and delta_V [m/s]
eq_sub_fields%V => dV_out
CALL oft_xmhd_pop(tan_du, eq_sub_fields)
NULLIFY(eq_sub_fields%V)
CALL dB_out%add(0.d0, 1.d0, eq_sub_fields%B)
CALL dV_out%scale(vel_scale)
t_sol_out = stimer%tock()
DEBUG_STACK_POP
END SUBROUTINE mhd_eq3_tangent_solve
!------------------------------------------------------------------------------
!> Release persistent storage allocated by @ref mhd_eq3_tangent_setup
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_tangent_cleanup()
DEBUG_STACK_PUSH
IF(.NOT.tan_initialized)THEN
  DEBUG_STACK_POP
  RETURN
END IF
NULLIFY(tan_solver%pre)
CALL tan_solver%delete()
CALL tan_r0%delete(); DEALLOCATE(tan_r0)
CALL tan_r1%delete(); DEALLOCATE(tan_r1)
CALL tan_rhs%delete(); DEALLOCATE(tan_rhs)
CALL tan_du%delete(); DEALLOCATE(tan_du)
CALL tan_lam_base%delete(); DEALLOCATE(tan_lam_base)
CALL tan_lam_pert%delete(); DEALLOCATE(tan_lam_pert)
CALL tan_p_base%delete(); DEALLOCATE(tan_p_base)
CALL tan_p_pert%delete(); DEALLOCATE(tan_p_pert)
IF(ASSOCIATED(tan_eta_base))THEN
  CALL tan_eta_base%delete(); DEALLOCATE(tan_eta_base)
END IF
tan_initialized = .FALSE.
DEBUG_STACK_POP
END SUBROUTINE mhd_eq3_tangent_cleanup
!------------------------------------------------------------------------------
!> Release all persistent storage allocated by @ref mhd_eq3_setup
!------------------------------------------------------------------------------
SUBROUTINE mhd_eq3_cleanup()
INTEGER(i4) :: i
TYPE(xml_node) :: empty_xml_node
DEBUG_STACK_PUSH
IF(tan_initialized)CALL mhd_eq3_tangent_cleanup()
IF(.NOT.eq_initialized)THEN
  DEBUG_STACK_POP
  RETURN
END IF
#ifdef MHD_EQ3_PROFILE
IF(oft_env%head_proc)THEN
  WRITE(*,'(A,I8,A,I8,A,I8,A,F7.2,A,I5,A,F7.2,A,I3,A,F7.2)') &
    'EQUIL_PROFILE: ncells=', mesh%global%nc, &
    '  nDOFs_B=', oft_hcurl%global%ne + oft_hgrad%global%ne, &
    '  nDOFs_V=', 3_i8 * oft_lagrange%global%ne, &
    '  t_eval=', eq_t_eval, 's(', eq_n_eval, ')  t_lu=', eq_t_lu, 's(', eq_n_lu, &
    ')  t_solve=', eq_t_solve
  WRITE(*,'(A,I6,A,F8.2,A,F8.2,A,F8.2,A,F8.2,A,F8.3)') &
    'SCHUR_PROFILE: n_apply=', schur_n_apply, &
    '  t_pre_apply=', schur_t_apply, '  t_b_solve=', schur_t_b_solve, &
    '  t_v_solve=', schur_t_v_solve, &
    '  t_gmres_other=', MAX(eq_t_solve - eq_t_eval - schur_t_apply, 0.d0), &
    '  eval_ms=', 1000.d0 * eq_t_eval / MAX(REAL(eq_n_eval, r8), 1.d0)
END IF
#endif
CALL eq_nksolver%delete()
NULLIFY(xmhd_pre)
CALL eq_solver%delete(.TRUE.)
IF(xmhd_mfnk)CALL mfmat%delete()
CALL eq_divout%delete()
CALL xmhd_clear_b_proj_cache()
CALL xmhd_v_subgrid_free()
CALL xmhd_qcache_free()
NULLIFY(xmhd_si_ref, xmhd_si_b_src, eq_p_field, eq_lam_mu_field, eq_eta_field)
IF(ALLOCATED(xmhd_si_b_vlag))DEALLOCATE(xmhd_si_b_vlag)
IF(ASSOCIATED(eq_u))THEN
  CALL eq_u%delete(); DEALLOCATE(eq_u)
END IF
IF(ASSOCIATED(eq_up))THEN
  CALL eq_up%delete(); DEALLOCATE(eq_up)
END IF
IF(ASSOCIATED(eq_v))THEN
  CALL eq_v%delete(); DEALLOCATE(eq_v)
END IF
IF(ASSOCIATED(eq_sub_fields%B))THEN
  CALL eq_sub_fields%B%delete(); DEALLOCATE(eq_sub_fields%B)
END IF
NULLIFY(eq_sub_fields%V, eq_sub_fields%Ne, eq_sub_fields%Ti, &
  eq_sub_fields%Te, eq_sub_fields%N2, eq_sub_fields%J2)
IF(ALLOCATED(neg_flag))DEALLOCATE(neg_flag)
IF(ALLOCATED(neg_source))DEALLOCATE(neg_source)
!--- Release per-level operators, matrices, and BC masks
IF(ASSOCIATED(oft_xmhd_ops_ML))THEN
  DO i = 1, SIZE(oft_xmhd_ops_ML)
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%b1_bc))DEALLOCATE(oft_xmhd_ops_ML(i)%b1_bc)
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%b2_bc))DEALLOCATE(oft_xmhd_ops_ML(i)%b2_bc)
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%n_bc))DEALLOCATE(oft_xmhd_ops_ML(i)%n_bc)
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%t_bc))DEALLOCATE(oft_xmhd_ops_ML(i)%t_bc)
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%solid_node))DEALLOCATE(oft_xmhd_ops_ML(i)%solid_node)
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%v_bc_type))DEALLOCATE(oft_xmhd_ops_ML(i)%v_bc_type)
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%J))THEN
      CALL oft_xmhd_ops_ML(i)%J%delete(); DEALLOCATE(oft_xmhd_ops_ML(i)%J)
    END IF
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%J_BB))THEN
      CALL oft_xmhd_ops_ML(i)%J_BB%delete(); DEALLOCATE(oft_xmhd_ops_ML(i)%J_BB)
    END IF
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%S_V))THEN
      CALL oft_xmhd_ops_ML(i)%S_V%delete(); DEALLOCATE(oft_xmhd_ops_ML(i)%S_V)
    END IF
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%J_SS))THEN
      CALL oft_xmhd_ops_ML(i)%J_SS%delete(); DEALLOCATE(oft_xmhd_ops_ML(i)%J_SS)
    END IF
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%J_VB))THEN
      CALL oft_xmhd_ops_ML(i)%J_VB%delete(); DEALLOCATE(oft_xmhd_ops_ML(i)%J_VB)
    END IF
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%J_VS))THEN
      CALL oft_xmhd_ops_ML(i)%J_VS%delete(); DEALLOCATE(oft_xmhd_ops_ML(i)%J_VS)
    END IF
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%J_BV))THEN
      CALL oft_xmhd_ops_ML(i)%J_BV%delete(); DEALLOCATE(oft_xmhd_ops_ML(i)%J_BV)
    END IF
    IF(ASSOCIATED(oft_xmhd_ops_ML(i)%J_SV))THEN
      CALL oft_xmhd_ops_ML(i)%J_SV%delete(); DEALLOCATE(oft_xmhd_ops_ML(i)%J_SV)
    END IF
    NULLIFY(oft_xmhd_ops_ML(i)%interp, oft_xmhd_ops_ML(i)%A%up)
  END DO
  DEALLOCATE(oft_xmhd_ops_ML)
END IF
NULLIFY(oft_xmhd_ops)
!--- Release MG matrix pointer tables
IF(ASSOCIATED(ml_int))DEALLOCATE(ml_int)
IF(ASSOCIATED(ml_J))DEALLOCATE(ml_J)
IF(ASSOCIATED(ml_JBB))DEALLOCATE(ml_JBB)
IF(ASSOCIATED(ml_SV))DEALLOCATE(ml_SV)
IF(ASSOCIATED(ml_JSS))DEALLOCATE(ml_JSS)
!--- Release cell overlap builders (after matrices that reference them)
IF(ASSOCIATED(xmhd_cell_ovl))THEN
  DO i = 1, SIZE(xmhd_cell_ovl)
    CALL xmhd_cell_ovl(i)%delete()
  END DO
  DEALLOCATE(xmhd_cell_ovl)
END IF
IF(ASSOCIATED(xmhd_cell_ovl_B))THEN
  DO i = 1, SIZE(xmhd_cell_ovl_B)
    CALL xmhd_cell_ovl_B(i)%delete()
  END DO
  DEALLOCATE(xmhd_cell_ovl_B)
END IF
IF(ASSOCIATED(xmhd_cell_ovl_V))THEN
  DO i = 1, SIZE(xmhd_cell_ovl_V)
    CALL xmhd_cell_ovl_V(i)%delete()
  END DO
  DEALLOCATE(xmhd_cell_ovl_V)
END IF
IF(ASSOCIATED(xmhd_cell_ovl_S))THEN
  DO i = 1, SIZE(xmhd_cell_ovl_S)
    CALL xmhd_cell_ovl_S(i)%delete()
  END DO
  DEALLOCATE(xmhd_cell_ovl_S)
END IF
IF(ALLOCATED(xmhd_mat_mask))DEALLOCATE(xmhd_mat_mask)
IF(ALLOCATED(eta_reg))DEALLOCATE(eta_reg)
IF(ALLOCATED(reg_solid))DEALLOCATE(reg_solid)
IF(ALLOCATED(xmhd_cell_shared))DEALLOCATE(xmhd_cell_shared)
NULLIFY(xmhd_cell_shared_mesh)
!--- Release composite FE representations and reset module pointers/flags
IF(ML_xmhd_rep%nlevels > 0)CALL ML_xmhd_rep%delete()
IF(ML_schur_B%nlevels > 0)CALL ML_schur_B%delete()
IF(ML_schur_V%nlevels > 0)CALL ML_schur_V%delete()
IF(ML_schur_S%nlevels > 0)CALL ML_schur_S%delete()
NULLIFY(xmhd_rep, oft_lagrange, oft_hcurl, oft_hgrad, mg_mesh, mesh)
NULLIFY(xmhd_ml_vecspace%ML_FE_rep, xmhd_ml_b_vs%ML_FE_rep, &
  xmhd_ml_v_vs%ML_FE_rep, xmhd_ml_s_vs%ML_FE_rep)
xmhd_root_node = empty_xml_node
xmhd_pre_node = empty_xml_node
xmhd_use_schur = .FALSE.
xmhd_schur_has_s = .FALSE.
te_ind = -1
n2_ind = -1
j2_ind = -1
vel_scale = -1.d0
temp_scale = -1.d0
eq_initialized = .FALSE.
DEBUG_STACK_POP
END SUBROUTINE mhd_eq3_cleanup
!------------------------------------------------------------------------------
!> Build hex subgrid Hartmann stabilization cache on \f$ (I - \Pi_{p-1})\mathbf{V} \f$
!!
!! On hexahedra with \f$ \mathbf{B} \in H(\mathrm{curl})_p + \nabla H^1_{p+1} \f$ and
!! \f$ \mathbf{V} \in Q_p^3 \f$, \f$ \nabla\times\mathbf{B} \in H(\mathrm{div})_p \f$ has
!! transverse polynomial degree \f$ p - 1 \f$. For even \f$ p \f$ (\f$ p = 2, 4 \f$), the
!! continuous cell-periodic Legendre mode \f$ P_p(\xi) \f$ lies in the kernel of the discrete
!! Lorentz/induction coupling. Penalizing only the orthogonal complement
!! \f$ (I - \Pi_{p-1,p-1,p-1})\mathbf{V} \f$ at the physical Hartmann rate
!! \f$ c_{\mathrm{sub}} B^2 / (\mu_0 \rho_0 \eta) \f$ eliminates this checkerboard kernel
!! while vanishing identically on \f$ Q_{p-1}^3 \f$ and at \f$ \mathbf{V} = 0 \f$.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_v_subgrid_setup(uin)
CLASS(oft_vector), TARGET, INTENT(inout) :: uin !< Reference field for cell-wise |B|^2
INTEGER(i4) :: p, n1, nql, a, b, m, ax, ay, az, bx, by, bz, ia, ib, i, jr, ind, ijk(3), finds(16)
REAL(r8) :: sq70, gpts(5), gwts(5), xi, w, t, pkm1, pk, pkp1, lp_val, b2_rms, b2_cell, vol_tot, eta_eff
REAL(r8) :: fmid(3), gop(3,4), vol, bval(3), vals(40)
REAL(r8), ALLOCATABLE :: m1d(:,:), mlo(:,:), g1d(:), lval1(:), b2_arr(:)
TYPE(xmhd_interp) :: fint
DEBUG_STACK_PUSH
CALL xmhd_v_subgrid_free()
IF(xmhd_v_subgrid <= 0.d0)THEN
  DEBUG_STACK_POP
  RETURN
END IF
IF(mesh%type /= 3 .OR. oft_lagrange%order < 2)THEN
  DEBUG_STACK_POP
  RETURN
END IF
p = oft_lagrange%order
n1 = p + 1
nql = n1**3
IF(nql /= oft_lagrange%nce)CALL oft_abort('Unexpected hex Lagrange nce', 'xmhd_v_subgrid_setup', __FILE__)
v_sub_nql = nql
!---Exact 5-point Gauss-Legendre rule on [0, 1] (exact through polynomial degree 9 >= 2*4)
sq70 = SQRT(70.d0)
gpts(1) = -SQRT(5.d0 + 2.d0*SQRT(10.d0/7.d0)) / 3.d0
gpts(2) = -SQRT(5.d0 - 2.d0*SQRT(10.d0/7.d0)) / 3.d0
gpts(3) = 0.d0
gpts(4) = -gpts(2)
gpts(5) = -gpts(1)
gwts(1) = (322.d0 - 13.d0*sq70) / 900.d0
gwts(2) = (322.d0 + 13.d0*sq70) / 900.d0
gwts(3) = 128.d0 / 225.d0
gwts(4) = gwts(2)
gwts(5) = gwts(1)
ALLOCATE(m1d(n1,n1), mlo(n1,n1), g1d(n1), lval1(n1))
m1d = 0.d0; g1d = 0.d0
DO m = 1, 5
  xi = 0.5d0 * (gpts(m) + 1.d0)
  w  = 0.5d0 * gwts(m)
  t  = gpts(m)
  ! Evaluate normalized Legendre polynomial L_p(xi) = sqrt(2p+1) * P_p(t)
  pkm1 = 1.d0; pk = t
  DO a = 2, p
    pkp1 = (REAL(2*a - 1, r8)*t*pk - REAL(a - 1, r8)*pkm1) / REAL(a, r8)
    pkm1 = pk; pk = pkp1
  END DO
  lp_val = SQRT(REAL(2*p + 1, r8)) * pk
  DO a = 1, n1
    lval1(a) = lag_1d(a, xi, oft_lagrange%xnodes, n1)
  END DO
  DO b = 1, n1
    g1d(b) = g1d(b) + w * lval1(b) * lp_val
    DO a = 1, n1
      m1d(a, b) = m1d(a, b) + w * lval1(a) * lval1(b)
    END DO
  END DO
END DO
DO b = 1, n1
  DO a = 1, n1
    mlo(a, b) = m1d(a, b) - g1d(a) * g1d(b)
  END DO
END DO
ALLOCATE(v_sub_Kref(nql, nql))
DO bz = 1, n1
  DO by = 1, n1
    DO bx = 1, n1
      ib = bx + (by - 1)*n1 + (bz - 1)*n1*n1
      DO az = 1, n1
        DO ay = 1, n1
          DO ax = 1, n1
            ia = ax + (ay - 1)*n1 + (az - 1)*n1*n1
            v_sub_Kref(ia, ib) = m1d(ax, bx)*m1d(ay, by)*m1d(az, bz) &
                               - mlo(ax, bx)*mlo(ay, by)*mlo(az, bz)
          END DO
        END DO
      END DO
    END DO
  END DO
END DO
DEALLOCATE(m1d, mlo, g1d, lval1)
!---Build per-cell local DOF -> canonical (ix,iy,iz) map, B-perp projector, and Hartmann rate
ALLOCATE(v_sub_map(nql, mesh%nc), v_sub_gamma(mesh%nc), v_sub_Pperp(3, 3, mesh%nc), b2_arr(mesh%nc))
fint%u => uin
CALL fint%setup(mesh)
fmid = (/ 0.5d0, 0.5d0, 0.5d0 /)
b2_rms = 0.d0; vol_tot = 0.d0
DO i = 1, mesh%nc
  DO jr = 1, nql
    SELECT CASE(oft_lagrange%cmap(jr)%type)
      CASE(1)
        ijk = oft_lagrange%inodesp(:, oft_lagrange%cmap(jr)%el)
      CASE(2)
        ind = oft_lagrange%cmap(jr)%ind
        IF(mesh%lce(oft_lagrange%cmap(jr)%el, i) < 0)ind = p - ind
        ijk = oft_lagrange%inodese(:, ind, oft_lagrange%cmap(jr)%el)
      CASE(3)
        CALL hex_grid_forient(mesh%lcfo(oft_lagrange%cmap(jr)%el, i), p, finds)
        ijk = oft_lagrange%inodesf(:, finds(oft_lagrange%cmap(jr)%ind), oft_lagrange%cmap(jr)%el)
      CASE(4)
        ijk = oft_lagrange%inodesc(:, oft_lagrange%cmap(jr)%ind)
    END SELECT
    v_sub_map(jr, i) = ijk(1) + (ijk(2) - 1)*n1 + (ijk(3) - 1)*n1*n1
  END DO
  CALL mesh%jacobian(i, fmid, gop, vol)
  CALL fint%interp(i, fmid, gop, vals)
  bval = vals(21:23)
  b2_arr(i) = SUM(bval**2)
  v_sub_Pperp(:, :, i) = 0.d0
  v_sub_Pperp(1, 1, i) = 1.d0
  v_sub_Pperp(2, 2, i) = 1.d0
  v_sub_Pperp(3, 3, i) = 1.d0
  IF(b2_arr(i) > 1.d-30)THEN
    DO b = 1, 3
      DO a = 1, 3
        v_sub_Pperp(a, b, i) = v_sub_Pperp(a, b, i) - bval(a)*bval(b)/b2_arr(i)
      END DO
    END DO
  END IF
  b2_rms = b2_rms + b2_arr(i) * mesh%cv(i)
  vol_tot = vol_tot + mesh%cv(i)
END DO
CALL fint%delete()
b2_rms = oft_mpi_sum(b2_rms) / MAX(oft_mpi_sum(vol_tot), 1.d-30)
DO i = 1, mesh%nc
  b2_cell = MAX(b2_arr(i), 0.1d0 * b2_rms)
  eta_eff = MAX(eta * eta_reg(mesh%reg(i)), 1.d-12)
  v_sub_gamma(i) = xmhd_v_subgrid * (b2_cell / (mu0 * MAX(den_scale * m_ion, 1.d-30) * eta_eff)) * mesh%cv(i)
END DO
DEALLOCATE(b2_arr)
v_sub_active = .TRUE.
IF(oft_debug_print(1))WRITE(*,'(2X,A,ES10.2,A,I1,A,ES10.2)') &
  'Hex subgrid Hartmann V-stabilization active: c_sub=', xmhd_v_subgrid, &
  '  p=', p, '  B_rms^2=', b2_rms
DEBUG_STACK_POP
END SUBROUTINE xmhd_v_subgrid_setup
!------------------------------------------------------------------------------
!> Release hex subgrid Hartmann stabilization storage
!------------------------------------------------------------------------------
SUBROUTINE xmhd_v_subgrid_free()
v_sub_active = .FALSE.
v_sub_nql = 0
IF(ALLOCATED(v_sub_Kref))DEALLOCATE(v_sub_Kref)
IF(ALLOCATED(v_sub_gamma))DEALLOCATE(v_sub_gamma)
IF(ALLOCATED(v_sub_Pperp))DEALLOCATE(v_sub_Pperp)
IF(ALLOCATED(v_sub_map))DEALLOCATE(v_sub_map)
END SUBROUTINE xmhd_v_subgrid_free
!------------------------------------------------------------------------------
!> Add cell-local hex subgrid perpendicular Hartmann residual on \f$ (I - \Pi_{p-1})\mathbf{V}_\perp \f$
!------------------------------------------------------------------------------
SUBROUTINE xmhd_v_subgrid_resid(cell, dt_in, v_loc, r_loc)
INTEGER(i4), INTENT(in) :: cell !< Mesh cell index
REAL(r8), INTENT(in) :: dt_in !< Time step [s]
REAL(r8), INTENT(in) :: v_loc(:,:) !< Local scaled velocity DOFs [nql, 3]
REAL(r8), INTENT(inout) :: r_loc(:,:) !< Local velocity residual [nql, 3]
INTEGER(i4) :: jr, jc, k
REAL(r8) :: sc, vp(3), P(3,3), vc(v_sub_nql, 3), rc(v_sub_nql, 3)
IF((.NOT.v_sub_active).OR.(dt_in <= 0.d0))RETURN
sc = dt_in * v_sub_gamma(cell) * vel_scale
P = v_sub_Pperp(:, :, cell)
DO jr = 1, v_sub_nql
  vp = MATMUL(P, v_loc(jr, 1:3))
  vc(v_sub_map(jr, cell), 1:3) = vp
END DO
rc = 0.d0
DO k = 1, 3
  DO jc = 1, v_sub_nql
    rc(:, k) = rc(:, k) + v_sub_Kref(:, jc) * vc(jc, k)
  END DO
END DO
DO jr = 1, v_sub_nql
  r_loc(jr, 1:3) = r_loc(jr, 1:3) + sc * rc(v_sub_map(jr, cell), 1:3)
END DO
END SUBROUTINE xmhd_v_subgrid_resid
!------------------------------------------------------------------------------
!> Add exact cell-local hex subgrid perpendicular Hartmann Jacobian to local V-V blocks
!------------------------------------------------------------------------------
SUBROUTINE xmhd_v_subgrid_jac(cell, dt_in, mvv)
INTEGER(i4), INTENT(in) :: cell !< Mesh cell index
REAL(r8), INTENT(in) :: dt_in !< Time step [s]
TYPE(oft_local_mat), INTENT(inout) :: mvv(3, 3) !< Local V-V matrix blocks
INTEGER(i4) :: jr, jc, ir, ic, a, b
REAL(r8) :: sc, val, P(3,3)
IF((.NOT.v_sub_active).OR.(dt_in <= 0.d0))RETURN
IF(SIZE(mvv(1,1)%m, DIM=1) /= v_sub_nql)RETURN
sc = dt_in * v_sub_gamma(cell)
P = v_sub_Pperp(:, :, cell)
DO b = 1, 3
  DO a = 1, 3
    IF(.NOT.ASSOCIATED(mvv(a, b)%m))CYCLE
    DO jc = 1, v_sub_nql
      ic = v_sub_map(jc, cell)
      DO jr = 1, v_sub_nql
        ir = v_sub_map(jr, cell)
        val = sc * P(a, b) * v_sub_Kref(ir, ic)
        mvv(a, b)%m(jr, jc) = mvv(a, b)%m(jr, jc) + val
      END DO
    END DO
  END DO
END DO
END SUBROUTINE xmhd_v_subgrid_jac
END MODULE mhd_eq3
