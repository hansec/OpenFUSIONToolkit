!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file thin_wall_hodlr_dev.F90
!
!> Products with packed blocks of ThinCurr HODLR matrices on the GPU
!!
!! Block values are stored one block after the other in one array (@ref tw_block_vals), which is the only host copy
!! of the blocks. A @ref tw_block_prod describes a product with some or all of these blocks and computes it in steps
!! that never update the same entry twice:
!!
!! 1. The entries of the source vector needed by each group of blocks are collected in a work vector.
!! 2. Blocks are divided into tiles with at most @ref tw_tile_width columns. The product of each row of each tile
!!    with the work vector is stored in its own slot.
!! 3. Slots are summed to coefficients (eg. \f$ V a \f$ for a compressed block \f$ U V \f$), which are stored
!!    behind the collected entries. Steps 2 and 3 are repeated for each stage of the product.
!! 4. The slots of each row of the result are summed.
!!
!! Sums in steps 3 and 4 with more than @ref tw_sum_width terms (eg. for the rows of holes, with terms from all elements)
!! are divided into partial sums first, as all other sums would wait for them.
!!
!! All steps are loops with many similar iterations, so the sizes of the blocks do not matter. For the ports example
!! (360 blocks) one product takes 0.5 ms on an A100, compared to 10 ms with one cuBLAS call for each block.
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_physics
!---------------------------------------------------------------------------------
MODULE thin_wall_hodlr_dev
USE, INTRINSIC :: iso_c_binding, ONLY: C_LOC, C_F_POINTER
USE oft_base
USE oft_device, ONLY: oft_dev_array, oft_dev_create, oft_dev_delete, oft_dev_get, oft_dev_to_device, &
  oft_dev_to_host, oft_dev_device_changed, oft_dev_host_changed
USE oft_native_kernels_dev, ONLY: nkd_csr_matvec
USE thin_wall_hodlr_kernels_rr, ONLY: gather_rr=>k_gather, tiles_rr=>k_tiles, sums_rr=>k_sums, partial_rr=>k_partial
USE thin_wall_hodlr_kernels_rc, ONLY: gather_rc=>k_gather, tiles_rc=>k_tiles, sums_rc=>k_sums, partial_rc=>k_partial
USE thin_wall_hodlr_kernels_cc, ONLY: gather_cc=>k_gather, tiles_cc=>k_tiles, sums_cc=>k_sums, partial_cc=>k_partial
USE thin_wall_hodlr_kernels_rr4, ONLY: tiles_rr4=>k_tiles, partial_rr4=>k_partial
USE thin_wall_hodlr_kernels_cc4, ONLY: tiles_cc4=>k_tiles, partial_cc4=>k_partial
USE thin_wall_hodlr_kernels_sr, ONLY: scales_r=>k_scales, gather_scaled_r=>k_gather_scaled, sums_scaled_r=>k_sums_scaled
USE thin_wall_hodlr_kernels_sc, ONLY: scales_c=>k_scales, gather_scaled_c=>k_gather_scaled, sums_scaled_c=>k_sums_scaled
IMPLICIT NONE
#include "local.h"
PRIVATE
INTEGER(i4), PARAMETER, PUBLIC :: tw_tile_width = 64 !< Maximum number of matrix columns in a tile
INTEGER(i4), PARAMETER, PUBLIC :: tw_sum_width = 64 !< Maximum number of terms in a sum
!---------------------------------------------------------------------------------
!> Integer array with a device copy
!---------------------------------------------------------------------------------
TYPE, PUBLIC :: tw_dev_ints
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: v => NULL() !< Values
  TYPE(oft_dev_array) :: dev !< Device copy of `v`
CONTAINS
  !> Create device copy, after all values are set
  PROCEDURE :: setup => dev_ints_setup
  !> Get array for use in kernels
  PROCEDURE :: get => dev_ints_get
  !> Free array
  PROCEDURE :: delete => dev_ints_delete
END TYPE tw_dev_ints
!---------------------------------------------------------------------------------
!> Values of a set of blocks, stored one after the other in one array with a device copy
!!
!! Only one of the arrays is used.
!---------------------------------------------------------------------------------
TYPE, PUBLIC :: tw_block_vals
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: r8 => NULL() !< Real values
  REAL(r4), POINTER, CONTIGUOUS, DIMENSION(:) :: r4 => NULL() !< Real values in single precision
  COMPLEX(c8), POINTER, CONTIGUOUS, DIMENSION(:) :: c8 => NULL() !< Complex values
  COMPLEX(c4), POINTER, CONTIGUOUS, DIMENSION(:) :: c4 => NULL() !< Complex values in single precision
  TYPE(oft_dev_array) :: dev !< Device copy
CONTAINS
  !> Create device copy, after all values are set
  PROCEDURE :: setup => block_vals_setup
  !> Free array (pointers to blocks in the array become invalid)
  PROCEDURE :: delete => block_vals_delete
END TYPE tw_block_vals
!---------------------------------------------------------------------------------
!> Work vectors with a device copy
!!
!! Values are real, or complex if they are accessed with `get_c`.
!---------------------------------------------------------------------------------
TYPE, PUBLIC :: tw_dev_vec
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: v => NULL() !< Values
  TYPE(oft_dev_array) :: dev !< Device copy of `v`
CONTAINS
  !> Create array, or replace it if it is too small
  PROCEDURE :: setup => dev_vec_setup
  !> Get array for use in kernels that set all entries used later
  PROCEDURE :: get_r => dev_vec_get_r
  !> Get array for use in kernels that set all entries used later (complex values)
  PROCEDURE :: get_c => dev_vec_get_c
  !> Move values to the device, after they were set on the host
  PROCEDURE :: to_device => dev_vec_to_device
  !> Move values to the host, after they were set on the device
  PROCEDURE :: to_host => dev_vec_to_host
  !> Free array
  PROCEDURE :: delete => dev_vec_delete
END TYPE tw_dev_vec
!---------------------------------------------------------------------------------
!> Real CSR matrix with a device copy, for the junction map and its transpose
!---------------------------------------------------------------------------------
TYPE, PUBLIC :: tw_dev_csr
  INTEGER(i4) :: nr = 0 !< Number of rows
  INTEGER(i4) :: nc = 0 !< Number of columns
  TYPE(tw_dev_ints) :: kr !< Row pointer [nr+1]
  TYPE(tw_dev_ints) :: lc !< Column indices
  TYPE(tw_block_vals) :: vals !< Values
CONTAINS
  !> Copy a matrix or its transpose
  PROCEDURE :: setup => dev_csr_setup
  PROCEDURE, PRIVATE :: apply_r => dev_csr_apply_r
  PROCEDURE, PRIVATE :: apply_c => dev_csr_apply_c
  !> Compute product with each of several vectors
  GENERIC :: apply => apply_r, apply_c
  !> Free all storage
  PROCEDURE :: delete => dev_csr_delete
END TYPE tw_dev_csr
!---------------------------------------------------------------------------------
!> Product of a set of blocks with vectors
!!
!! Set up with `init`, `add_input`, `add_coef`, `add_block` or `add_copy` and `add_output`, in the order of the
!! stages, and `finalize`. Positions in the work vector are positive for collected entries and negative for
!! coefficients until `finalize`.
!!
!! Entries of `tile` for each tile: 1, 2) Distance between values of successive rows and columns, 3) number
!! of columns, 4) position of the first column in the work vector, 5) slot of the first row, 6) sign,
!! 7) distance in the work vector between successive rows (1 to copy values, otherwise 0).
!---------------------------------------------------------------------------------
TYPE, PUBLIC :: tw_block_prod
  INTEGER(i4) :: nout = 0 !< Number of rows of the result
  INTEGER(i4) :: nstage = 0 !< Number of stages
  INTEGER(i4) :: ninput = 0 !< Number of collected entries
  INTEGER(i4) :: ngroup = 0 !< Number of groups of collected entries
  INTEGER(i4) :: ncoef = 0 !< Number of coefficients
  INTEGER(i4) :: nx = 0 !< Size of the work vector
  INTEGER(i4) :: nt = 0 !< Number of tiles
  INTEGER(i4) :: ns = 0 !< Number of slots
  INTEGER(i4) :: npart = 0 !< Number of partial sums
  INTEGER(i4) :: nstot = 0 !< Number of slots with those for partial sums
  INTEGER(i4) :: nterm = 0 !< Number of slots added to outputs
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: kslot !< First slot of each stage [nstage+1]
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: kstage !< First coefficient set by each stage [nstage+1]
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: kpass !< First pass of partial sums for each stage, and for the rows [nstage+2]
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: ksum !< First partial sum of each pass
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: kgroup !< First collected entry of each group [ngroup+1]
  INTEGER(i4), ALLOCATABLE, DIMENSION(:,:) :: terms !< Slot and output (<0 for coefficients) of each term, until `finalize` [2,>=nterm]
  TYPE(tw_dev_ints) :: ind !< Row of the source vector for each collected entry [ninput]
  TYPE(tw_dev_ints) :: tile !< Description of each tile [7*nt]
  TYPE(tw_dev_ints) :: stile !< Tile of each slot (0 for partial sums) [nstot]
  TYPE(tw_dev_ints) :: kcoef !< First term of each coefficient [ncoef+1]
  TYPE(tw_dev_ints) :: lcoef !< Slots of the terms of each coefficient
  TYPE(tw_dev_ints) :: krow !< First term of each row [nout+1]
  TYPE(tw_dev_ints) :: lrow !< Slots of the terms of each row
  TYPE(tw_dev_ints) :: kpart !< First term of each partial sum [npart+1]
  TYPE(tw_dev_ints) :: lpart !< Slots of the terms of each partial sum
  TYPE(tw_dev_ints) :: kchunk !< First collected entry of each chunk (scaled products)
  TYPE(tw_dev_ints) :: kblock !< First chunk of each group (scaled products) [ngroup+1]
  TYPE(tw_dev_ints) :: blk !< Group of each collected entry (scaled products) [ninput]
  TYPE(tw_dev_ints) :: rblk !< Group of each row (scaled products) [nout]
  INTEGER(i8), POINTER, CONTIGUOUS, DIMENSION(:) :: toff => NULL() !< Position of the first value of each tile [nt]
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: x => NULL() !< Work vectors (only used on the device)
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: s => NULL() !< Slots (only used on the device)
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: scale => NULL() !< Scale of each group and work space (only used on the device)
  TYPE(oft_dev_array) :: dev_toff !< Device copy of `toff`
  TYPE(oft_dev_array) :: dev_x !< Device copy of `x`
  TYPE(oft_dev_array) :: dev_s !< Device copy of `s`
  TYPE(oft_dev_array) :: dev_scale !< Device copy of `scale`
CONTAINS
  !> Start setup
  PROCEDURE :: init => block_prod_init
  !> Add a group of rows of the source vector to the collected entries
  PROCEDURE :: add_input => block_prod_add_input
  !> Add coefficients
  PROCEDURE :: add_coef => block_prod_add_coef
  !> Add a product with a block
  PROCEDURE :: add_block => block_prod_add_block
  !> Add a copy of entries of the work vector
  PROCEDURE :: add_copy => block_prod_add_copy
  !> Add results of `add_block` or `add_copy` to rows of the result or coefficients
  PROCEDURE :: add_output => block_prod_add_output
  !> Finish setup and create device copies
  PROCEDURE :: finalize => block_prod_finalize
  PROCEDURE, PRIVATE :: apply_rr => block_prod_apply_rr
  PROCEDURE, PRIVATE :: apply_rc => block_prod_apply_rc
  PROCEDURE, PRIVATE :: apply_cc => block_prod_apply_cc
  PROCEDURE, PRIVATE :: apply_rr4 => block_prod_apply_rr4
  PROCEDURE, PRIVATE :: apply_cc4 => block_prod_apply_cc4
  !> Compute product
  GENERIC :: apply => apply_rr, apply_rc, apply_cc, apply_rr4, apply_cc4
  !> Free all storage
  PROCEDURE :: delete => block_prod_delete
END TYPE tw_block_prod
CONTAINS
!---------------------------------------------------------------------------------
!> Create device copy, after all values are set
!---------------------------------------------------------------------------------
SUBROUTINE dev_ints_setup(self)
CLASS(tw_dev_ints), INTENT(inout) :: self !< Array
CALL oft_dev_create(self%dev,self%v)
END SUBROUTINE dev_ints_setup
!---------------------------------------------------------------------------------
!> Get array for use in kernels
!---------------------------------------------------------------------------------
SUBROUTINE dev_ints_get(self,array)
CLASS(tw_dev_ints), INTENT(inout) :: self !< Array
INTEGER(i4), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
CALL oft_dev_to_device(self%dev)
CALL oft_dev_get(self%dev,array)
END SUBROUTINE dev_ints_get
!---------------------------------------------------------------------------------
!> Free array
!---------------------------------------------------------------------------------
SUBROUTINE dev_ints_delete(self)
CLASS(tw_dev_ints), INTENT(inout) :: self !< Array
CALL oft_dev_delete(self%dev)
IF(ASSOCIATED(self%v))DEALLOCATE(self%v)
END SUBROUTINE dev_ints_delete
!---------------------------------------------------------------------------------
!> Create device copy, after all values are set
!---------------------------------------------------------------------------------
SUBROUTINE block_vals_setup(self)
CLASS(tw_block_vals), INTENT(inout) :: self !< Block values
IF(ASSOCIATED(self%r8))CALL oft_dev_create(self%dev,self%r8)
IF(ASSOCIATED(self%r4))CALL oft_dev_create(self%dev,self%r4)
IF(ASSOCIATED(self%c8))CALL oft_dev_create(self%dev,self%c8)
IF(ASSOCIATED(self%c4))CALL oft_dev_create(self%dev,self%c4)
CALL oft_dev_to_device(self%dev)
END SUBROUTINE block_vals_setup
!---------------------------------------------------------------------------------
!> Free array (pointers to blocks in the array become invalid)
!---------------------------------------------------------------------------------
SUBROUTINE block_vals_delete(self)
CLASS(tw_block_vals), INTENT(inout) :: self !< Block values
CALL oft_dev_delete(self%dev)
IF(ASSOCIATED(self%r8))DEALLOCATE(self%r8)
IF(ASSOCIATED(self%r4))DEALLOCATE(self%r4)
IF(ASSOCIATED(self%c8))DEALLOCATE(self%c8)
IF(ASSOCIATED(self%c4))DEALLOCATE(self%c4)
END SUBROUTINE block_vals_delete
!---------------------------------------------------------------------------------
!> Create array, or replace it if it is too small
!---------------------------------------------------------------------------------
SUBROUTINE dev_vec_setup(self,n)
CLASS(tw_dev_vec), INTENT(inout) :: self !< Vectors
INTEGER(i8), INTENT(in) :: n !< Number of real values
IF(ASSOCIATED(self%v))THEN
  IF(SIZE(self%v,KIND=i8)>=n)RETURN
  CALL self%delete()
END IF
ALLOCATE(self%v(n))
CALL oft_dev_create(self%dev,self%v)
END SUBROUTINE dev_vec_setup
!---------------------------------------------------------------------------------
!> Get array for use in kernels that set all entries used later
!---------------------------------------------------------------------------------
SUBROUTINE dev_vec_get_r(self,array)
CLASS(tw_dev_vec), INTENT(inout) :: self !< Vectors
REAL(r8), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
CALL oft_dev_get(self%dev,array)
END SUBROUTINE dev_vec_get_r
!---------------------------------------------------------------------------------
!> Get array for use in kernels that set all entries used later (complex values)
!---------------------------------------------------------------------------------
SUBROUTINE dev_vec_get_c(self,array)
CLASS(tw_dev_vec), INTENT(inout) :: self !< Vectors
COMPLEX(c8), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
REAL(r8), POINTER, CONTIGUOUS :: tmp(:)
CALL oft_dev_get(self%dev,tmp)
CALL C_F_POINTER(C_LOC(tmp),array,[SIZE(tmp,KIND=i8)/2])
END SUBROUTINE dev_vec_get_c
!---------------------------------------------------------------------------------
!> Move values to the device, after they were set on the host
!---------------------------------------------------------------------------------
SUBROUTINE dev_vec_to_device(self)
CLASS(tw_dev_vec), INTENT(inout) :: self !< Vectors
CALL oft_dev_host_changed(self%dev)
CALL oft_dev_to_device(self%dev)
END SUBROUTINE dev_vec_to_device
!---------------------------------------------------------------------------------
!> Move values to the host, after they were set on the device
!---------------------------------------------------------------------------------
SUBROUTINE dev_vec_to_host(self)
CLASS(tw_dev_vec), INTENT(inout) :: self !< Vectors
CALL oft_dev_device_changed(self%dev)
CALL oft_dev_to_host(self%dev)
END SUBROUTINE dev_vec_to_host
!---------------------------------------------------------------------------------
!> Free array
!---------------------------------------------------------------------------------
SUBROUTINE dev_vec_delete(self)
CLASS(tw_dev_vec), INTENT(inout) :: self !< Vectors
CALL oft_dev_delete(self%dev)
IF(ASSOCIATED(self%v))DEALLOCATE(self%v)
END SUBROUTINE dev_vec_delete
!---------------------------------------------------------------------------------
!> Copy a CSR matrix or its transpose
!---------------------------------------------------------------------------------
SUBROUTINE dev_csr_setup(self,nr,nc,kr,lc,vals,trans)
CLASS(tw_dev_csr), INTENT(inout) :: self !< Matrix
INTEGER(i4), INTENT(in) :: nr !< Number of rows of the source
INTEGER(i4), INTENT(in) :: nc !< Number of columns of the source
INTEGER(i4), INTENT(in) :: kr(:) !< Row pointer of the source [nr+1]
INTEGER(i4), INTENT(in) :: lc(:) !< Column indices of the source
REAL(r8), INTENT(in) :: vals(:) !< Values of the source
LOGICAL, INTENT(in) :: trans !< Store the transpose?
INTEGER(i4) :: i,j,k,nnz
CALL self%delete()
nnz=kr(nr+1)-1
self%nr=MERGE(nc,nr,trans)
self%nc=MERGE(nr,nc,trans)
ALLOCATE(self%kr%v(self%nr+1),self%lc%v(nnz),self%vals%r8(nnz))
IF(trans)THEN
  self%kr%v=0
  DO k=1,nnz
    self%kr%v(lc(k)+1)=self%kr%v(lc(k)+1)+1
  END DO
  self%kr%v(1)=1
  DO i=1,self%nr
    self%kr%v(i+1)=self%kr%v(i+1)+self%kr%v(i)
  END DO
  DO i=1,nr
    DO k=kr(i),kr(i+1)-1
      j=self%kr%v(lc(k))
      self%lc%v(j)=i
      self%vals%r8(j)=vals(k)
      self%kr%v(lc(k))=j+1
    END DO
  END DO
  DO i=self%nr,1,-1
    self%kr%v(i+1)=self%kr%v(i)
  END DO
  self%kr%v(1)=1
ELSE
  self%kr%v=kr(1:nr+1)
  self%lc%v=lc(1:nnz)
  self%vals%r8=vals(1:nnz)
END IF
CALL self%kr%setup()
CALL self%lc%setup()
CALL self%vals%setup()
END SUBROUTINE dev_csr_setup
!---------------------------------------------------------------------------------
!> Compute product of a CSR matrix with each of several real vectors
!---------------------------------------------------------------------------------
SUBROUTINE dev_csr_apply_r(self,m,x,y)
CLASS(tw_dev_csr), INTENT(inout) :: self !< Matrix
INTEGER(i4), INTENT(in) :: m !< Number of vectors
REAL(r8), POINTER, CONTIGUOUS, INTENT(in) :: x(:) !< Source vectors (device) [nc*m]
REAL(r8), POINTER, CONTIGUOUS, INTENT(in) :: y(:) !< Results (device) [nr*m]
INTEGER(i4) :: j
INTEGER(i4), POINTER, CONTIGUOUS :: kr(:),lc(:)
REAL(r8), POINTER, CONTIGUOUS :: vals(:),xj(:),yj(:)
CALL self%kr%get(kr)
CALL self%lc%get(lc)
CALL oft_dev_get(self%vals%dev,vals)
DO j=1,m
  xj=>x(INT(self%nc,i8)*(j-1)+1:INT(self%nc,i8)*j)
  yj=>y(INT(self%nr,i8)*(j-1)+1:INT(self%nr,i8)*j)
  CALL nkd_csr_matvec(self%nr,self%nc,SIZE(lc),kr,lc,vals,xj,yj)
END DO
END SUBROUTINE dev_csr_apply_r
!---------------------------------------------------------------------------------
!> Compute product of a CSR matrix with each of several complex vectors
!---------------------------------------------------------------------------------
SUBROUTINE dev_csr_apply_c(self,m,x,y)
CLASS(tw_dev_csr), INTENT(inout) :: self !< Matrix
INTEGER(i4), INTENT(in) :: m !< Number of vectors
COMPLEX(c8), POINTER, CONTIGUOUS, INTENT(in) :: x(:) !< Source vectors (device) [nc*m]
COMPLEX(c8), POINTER, CONTIGUOUS, INTENT(in) :: y(:) !< Results (device) [nr*m]
INTEGER(i4) :: j
INTEGER(i4), POINTER, CONTIGUOUS :: kr(:),lc(:)
REAL(r8), POINTER, CONTIGUOUS :: vals(:)
COMPLEX(c8), POINTER, CONTIGUOUS :: xj(:),yj(:)
CALL self%kr%get(kr)
CALL self%lc%get(lc)
CALL oft_dev_get(self%vals%dev,vals)
DO j=1,m
  xj=>x(INT(self%nc,i8)*(j-1)+1:INT(self%nc,i8)*j)
  yj=>y(INT(self%nr,i8)*(j-1)+1:INT(self%nr,i8)*j)
  CALL nkd_csr_matvec(self%nr,self%nc,SIZE(lc),kr,lc,vals,xj,yj)
END DO
END SUBROUTINE dev_csr_apply_c
!---------------------------------------------------------------------------------
!> Free all storage
!---------------------------------------------------------------------------------
SUBROUTINE dev_csr_delete(self)
CLASS(tw_dev_csr), INTENT(inout) :: self !< Matrix
CALL self%kr%delete()
CALL self%lc%delete()
CALL self%vals%delete()
self%nr=0
self%nc=0
END SUBROUTINE dev_csr_delete
!---------------------------------------------------------------------------------
!> Start setup of a product
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_init(self,nout,nstage)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
INTEGER(i4), INTENT(in) :: nout !< Number of rows of the result
INTEGER(i4), INTENT(in) :: nstage !< Number of stages
CALL self%delete()
self%nout=nout
self%nstage=nstage
ALLOCATE(self%kslot(nstage+1),self%kstage(nstage+1),self%kgroup(1),self%terms(2,1024))
ALLOCATE(self%ind%v(0),self%tile%v(0),self%toff(0))
self%kslot=0
self%kstage=0
self%kgroup=1
END SUBROUTINE block_prod_init
!---------------------------------------------------------------------------------
!> Add a group of rows of the source vector to the collected entries
!---------------------------------------------------------------------------------
FUNCTION block_prod_add_input(self,rows) RESULT(ix)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
INTEGER(i4), INTENT(in) :: rows(:) !< Rows of the source vector
INTEGER(i4) :: ix !< Position of the first entry in the work vector
INTEGER(i4) :: n
n=SIZE(rows)
ix=self%ninput+1
CALL grow(self%ind%v,self%ninput,n)
self%ind%v(ix:ix+n-1)=rows
self%ninput=self%ninput+n
self%ngroup=self%ngroup+1
self%kgroup=[self%kgroup,self%ninput+1]
END FUNCTION block_prod_add_input
!---------------------------------------------------------------------------------
!> Add coefficients that are set by one stage and used by later ones
!---------------------------------------------------------------------------------
FUNCTION block_prod_add_coef(self,istage,n) RESULT(ix)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
INTEGER(i4), INTENT(in) :: istage !< Stage that sets the coefficients
INTEGER(i4), INTENT(in) :: n !< Number of coefficients
INTEGER(i4) :: ix !< Position of the first coefficient (<0)
IF(ANY(self%kstage(istage+1:)>0))CALL oft_abort('Stages must be added in order','block_prod_add_coef',__FILE__)
ix=-(self%ncoef+1)
self%ncoef=self%ncoef+n
self%kstage(istage)=self%kstage(istage)+n ! Number for each stage until `finalize`
END FUNCTION block_prod_add_coef
!---------------------------------------------------------------------------------
!> Add tiles for one block and get their first slot
!---------------------------------------------------------------------------------
FUNCTION add_tiles(self,istage,nrow,ncol,rstride,cstride,offset,ix,sgn,xstride) RESULT(is)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
INTEGER(i4), INTENT(in) :: istage !< Stage
INTEGER(i4), INTENT(in) :: nrow !< Number of rows
INTEGER(i4), INTENT(in) :: ncol !< Number of columns
INTEGER(i4), INTENT(in) :: rstride !< Distance between rows
INTEGER(i4), INTENT(in) :: cstride !< Distance between columns
INTEGER(i8), INTENT(in) :: offset !< Position of the first value
INTEGER(i4), INTENT(in) :: ix !< Position of the first column in the work vector
INTEGER(i4), INTENT(in) :: sgn !< Sign
INTEGER(i4), INTENT(in) :: xstride !< Distance in the work vector between rows
INTEGER(i4) :: is !< First slot
INTEGER(i4) :: i,j,n
IF(ANY(self%kslot(istage+1:)>0))CALL oft_abort('Stages must be added in order','add_tiles',__FILE__)
is=self%ns+1
n=(ncol+tw_tile_width-1)/tw_tile_width
IF(INT(self%ns,i8)+INT(n,i8)*nrow>HUGE(n))CALL oft_abort('Too many slots','add_tiles',__FILE__)
CALL grow(self%tile%v,7*self%nt,7*n)
CALL grow8(self%toff,self%nt,n)
DO i=1,n
  j=(i-1)*tw_tile_width
  self%toff(self%nt+i)=offset+INT(j,i8)*cstride
  self%tile%v(7*(self%nt+i-1)+1:7*(self%nt+i))=[rstride,cstride,MIN(tw_tile_width,ncol-j), &
    MERGE(ix+j,ix-j,ix>0),is+(i-1)*nrow,sgn,xstride]
END DO
self%nt=self%nt+n
self%ns=self%ns+n*nrow
self%kslot(istage)=self%kslot(istage)+n*nrow ! Number for each stage until `finalize`
END FUNCTION add_tiles
!---------------------------------------------------------------------------------
!> Add a product with a block or its transpose
!---------------------------------------------------------------------------------
FUNCTION block_prod_add_block(self,istage,nrow,ncol,ld,offset,trans,ix,sgn) RESULT(is)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
INTEGER(i4), INTENT(in) :: istage !< Stage
INTEGER(i4), INTENT(in) :: nrow !< Number of rows of the stored block
INTEGER(i4), INTENT(in) :: ncol !< Number of columns of the stored block
INTEGER(i4), INTENT(in) :: ld !< Leading dimension of the stored block
INTEGER(i8), INTENT(in) :: offset !< Position of the first value
LOGICAL, INTENT(in) :: trans !< Use the transposed block?
INTEGER(i4), INTENT(in) :: ix !< Position in the work vector, from `add_input` or `add_coef`
INTEGER(i4), INTENT(in) :: sgn !< Sign of the product (1 or -1)
INTEGER(i4) :: is !< First slot of the product, for `add_output`
IF(trans)THEN
  is=add_tiles(self,istage,ncol,nrow,ld,1,offset,ix,sgn,0)
ELSE
  is=add_tiles(self,istage,nrow,ncol,1,ld,offset,ix,sgn,0)
END IF
END FUNCTION block_prod_add_block
!---------------------------------------------------------------------------------
!> Add a copy of entries of the work vector (product with an identity matrix)
!---------------------------------------------------------------------------------
FUNCTION block_prod_add_copy(self,istage,n,offset,ix) RESULT(is)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
INTEGER(i4), INTENT(in) :: istage !< Stage
INTEGER(i4), INTENT(in) :: n !< Number of entries
INTEGER(i8), INTENT(in) :: offset !< Position of a block value that is one
INTEGER(i4), INTENT(in) :: ix !< Position in the work vector, from `add_input` or `add_coef`
INTEGER(i4) :: is !< First slot of the product, for `add_output`
is=add_tiles(self,istage,n,1,0,0,offset,ix,1,1)
END FUNCTION block_prod_add_copy
!---------------------------------------------------------------------------------
!> Add results of `add_block` or `add_copy` to rows of the result or coefficients
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_add_output(self,is,nrow,ncol,rows,ix,sel)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
INTEGER(i4), INTENT(in) :: is !< First slot of the product
INTEGER(i4), INTENT(in) :: nrow !< Number of rows of the product (columns of a transposed block)
INTEGER(i4), INTENT(in) :: ncol !< Number of columns of the product (1 for a copy)
INTEGER(i4), OPTIONAL, INTENT(in) :: rows(:) !< Row of the result for each output
INTEGER(i4), OPTIONAL, INTENT(in) :: ix !< Position of the first coefficient, from `add_coef` (instead of `rows`)
INTEGER(i4), OPTIONAL, INTENT(in) :: sel(:) !< Row of the product for each output (default: all rows)
INTEGER(i4) :: i,j,n,ntile
INTEGER(i4), ALLOCATABLE :: tmp(:,:)
ntile=(ncol+tw_tile_width-1)/tw_tile_width
n=nrow
IF(PRESENT(sel))n=SIZE(sel)
IF(INT(self%nterm,i8)+INT(ntile,i8)*n>HUGE(n)/2)CALL oft_abort('Too many slots','block_prod_add_output',__FILE__)
IF(self%nterm+ntile*n>SIZE(self%terms,2))THEN
  ALLOCATE(tmp(2,MAX(2*SIZE(self%terms,2),self%nterm+ntile*n)))
  DO i=1,self%nterm
    tmp(:,i)=self%terms(:,i)
  END DO
  CALL MOVE_ALLOC(tmp,self%terms)
END IF
DO j=0,ntile-1
  DO i=1,n
    self%nterm=self%nterm+1
    self%terms(1,self%nterm)=is+j*nrow+i-1
    IF(PRESENT(sel))self%terms(1,self%nterm)=is+j*nrow+sel(i)-1
    IF(PRESENT(rows))THEN
      self%terms(2,self%nterm)=rows(i)
    ELSE
      self%terms(2,self%nterm)=ix-(i-1)
    END IF
  END DO
END DO
END SUBROUTINE block_prod_add_output
!---------------------------------------------------------------------------------
!> Finish setup and create device copies
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_finalize(self,scaled)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
LOGICAL, OPTIONAL, INTENT(in) :: scaled !< Set up scaling by group? Rows must only depend on the group they are part of
INTEGER(i4) :: i,j,k,n
INTEGER(i4), PARAMETER :: chunk = 64
INTEGER(i4), POINTER, CONTIGUOUS :: itmp(:)
INTEGER(i8), POINTER, CONTIGUOUS :: itmp8(:)
self%nx=self%ninput+self%ncoef
!---Change numbers of slots and coefficients in each stage to first entries
CALL to_first(self%kslot)
CALL to_first(self%kstage)
!---Remove unused space
ALLOCATE(itmp(self%ninput))
itmp=self%ind%v(1:self%ninput)
DEALLOCATE(self%ind%v)
self%ind%v=>itmp
ALLOCATE(itmp(7*self%nt))
itmp=self%tile%v(1:7*self%nt)
DEALLOCATE(self%tile%v)
self%tile%v=>itmp
ALLOCATE(itmp8(self%nt))
itmp8=self%toff(1:self%nt)
DEALLOCATE(self%toff)
self%toff=>itmp8
!---Slots of each coefficient and row
CALL sort_terms(-1,self%ncoef,self%kcoef%v,self%lcoef%v)
CALL sort_terms(1,self%nout,self%krow%v,self%lrow%v)
DEALLOCATE(self%terms)
!---Divide long sums
ALLOCATE(self%kpass(self%nstage+2),self%ksum(1),self%kpart%v(1),self%lpart%v(0))
self%kpass(1)=1
self%ksum=1
self%kpart%v=1
DO i=1,self%nstage
  CALL split_sums(self%kstage(i),self%kstage(i+1)-1,self%kcoef%v,self%lcoef%v)
  self%kpass(i+1)=SIZE(self%ksum)
END DO
CALL split_sums(1,self%nout,self%krow%v,self%lrow%v)
self%kpass(self%nstage+2)=SIZE(self%ksum)
self%nstot=self%ns+self%npart
!---Tile of each slot, and final positions of coefficients
ALLOCATE(self%stile%v(self%nstot))
self%stile%v=0
DO i=1,self%nt
  k=self%tile%v(7*(i-1)+4)
  IF(k<0)self%tile%v(7*(i-1)+4)=self%ninput-k
  n=self%ns
  IF(i<self%nt)n=self%tile%v(7*i+5)-1
  self%stile%v(self%tile%v(7*(i-1)+5):n)=i
END DO
!---Chunks and groups for scaling
IF(PRESENT(scaled))THEN
  IF(scaled)THEN
    n=0
    DO i=1,self%ngroup
      n=n+(self%kgroup(i+1)-self%kgroup(i)+chunk-1)/chunk
    END DO
    ALLOCATE(self%kchunk%v(n+1),self%kblock%v(self%ngroup+1),self%blk%v(self%ninput),self%rblk%v(self%nout))
    self%rblk%v=1 ! Rows that are in no group have no terms
    n=0
    DO i=1,self%ngroup
      self%kblock%v(i)=n+1
      DO j=self%kgroup(i),self%kgroup(i+1)-1,chunk
        n=n+1
        self%kchunk%v(n)=j
      END DO
      DO j=self%kgroup(i),self%kgroup(i+1)-1
        self%blk%v(j)=i
        self%rblk%v(self%ind%v(j))=i
      END DO
    END DO
    self%kblock%v(self%ngroup+1)=n+1
    self%kchunk%v(n+1)=self%ninput+1
    ALLOCATE(self%scale(self%ngroup+n))
    CALL self%kchunk%setup()
    CALL self%kblock%setup()
    CALL self%blk%setup()
    CALL self%rblk%setup()
    CALL oft_dev_create(self%dev_scale,self%scale)
  END IF
END IF
CALL self%ind%setup()
CALL self%tile%setup()
CALL self%stile%setup()
CALL self%kcoef%setup()
CALL self%lcoef%setup()
CALL self%krow%setup()
CALL self%lrow%setup()
CALL self%kpart%setup()
CALL self%lpart%setup()
CALL oft_dev_create(self%dev_toff,self%toff)
CONTAINS
!---Change counts to the first entry of each stage
SUBROUTINE to_first(kr)
INTEGER(i4), INTENT(inout) :: kr(:) !< Counts, first entries on output
INTEGER(i4) :: ii,m,first
first=1
DO ii=1,SIZE(kr)
  m=kr(ii)
  kr(ii)=first
  first=first+m
END DO
END SUBROUTINE to_first
!---List terms of coefficients or rows by output
SUBROUTINE sort_terms(sgn,nrow,kr,lc)
INTEGER(i4), INTENT(in) :: sgn !< 1 for rows, -1 for coefficients
INTEGER(i4), INTENT(in) :: nrow !< Number of outputs
INTEGER(i4), POINTER, CONTIGUOUS, INTENT(out) :: kr(:) !< First term of each output [nrow+1]
INTEGER(i4), POINTER, CONTIGUOUS, INTENT(out) :: lc(:) !< Slot of each term
INTEGER(i4) :: ii,m
ALLOCATE(kr(nrow+1))
kr=0
DO ii=1,self%nterm
  m=sgn*self%terms(2,ii)
  IF(m>0)kr(m)=kr(m)+1
END DO
CALL to_first(kr)
ALLOCATE(lc(kr(nrow+1)-1))
DO ii=1,self%nterm
  m=sgn*self%terms(2,ii)
  IF(m>0)THEN
    lc(kr(m))=self%terms(1,ii)
    kr(m)=kr(m)+1
  END IF
END DO
DO ii=nrow,1,-1
  kr(ii+1)=kr(ii)
END DO
kr(1)=1
END SUBROUTINE sort_terms
!---Replace groups of terms by partial sums, until no sum has too many terms
SUBROUTINE split_sums(i0,i1,kr,lc)
INTEGER(i4), INTENT(in) :: i0 !< First output
INTEGER(i4), INTENT(in) :: i1 !< Last output
INTEGER(i4), POINTER, CONTIGUOUS, INTENT(inout) :: kr(:) !< First term of each output
INTEGER(i4), POINTER, CONTIGUOUS, INTENT(inout) :: lc(:) !< Slot of each term
INTEGER(i4) :: ii,kk,kn,m,nsum,nt
INTEGER(i4), POINTER, CONTIGUOUS :: krn(:),lcn(:),kp(:),lp(:)
DO
  !---Size of new partial sums
  nsum=0
  nt=0
  DO ii=i0,i1
    m=kr(ii+1)-kr(ii)
    IF(m<=tw_sum_width)CYCLE
    nsum=nsum+(m+tw_sum_width-1)/tw_sum_width
    nt=nt+m
  END DO
  IF(nsum==0)EXIT
  ALLOCATE(kp(self%npart+nsum+1),lp(SIZE(self%lpart%v)+nt))
  kp(1:self%npart+1)=self%kpart%v
  lp(1:SIZE(self%lpart%v))=self%lpart%v
  DEALLOCATE(self%kpart%v,self%lpart%v)
  self%kpart%v=>kp
  self%lpart%v=>lp
  ALLOCATE(krn(SIZE(kr)),lcn(SIZE(lc)-nt+nsum))
  kn=0
  DO ii=1,SIZE(kr)-1
    krn(ii)=kn+1
    m=kr(ii+1)-kr(ii)
    IF((ii<i0).OR.(ii>i1).OR.(m<=tw_sum_width))THEN
      lcn(kn+1:kn+m)=lc(kr(ii):kr(ii+1)-1)
      kn=kn+m
      CYCLE
    END IF
    DO kk=kr(ii),kr(ii+1)-1,tw_sum_width
      m=MIN(tw_sum_width,kr(ii+1)-kk)
      self%npart=self%npart+1
      nt=kp(self%npart)
      lp(nt:nt+m-1)=lc(kk:kk+m-1)
      kp(self%npart+1)=nt+m
      kn=kn+1
      lcn(kn)=self%ns+self%npart
    END DO
  END DO
  krn(SIZE(kr))=kn+1
  DEALLOCATE(kr,lc)
  kr=>krn
  lc=>lcn
  self%ksum=[self%ksum,self%npart+1]
END DO
END SUBROUTINE split_sums
END SUBROUTINE block_prod_finalize
!---------------------------------------------------------------------------------
!> Create work arrays, or replace them if they are too small
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_work(self,m,nword)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
INTEGER(i4), INTENT(in) :: m !< Number of vectors
INTEGER(i4), INTENT(in) :: nword !< Size of a value in 8-byte words
IF(ASSOCIATED(self%x))THEN
  IF(SIZE(self%x,KIND=i8)>=INT(self%nx,i8)*m*nword)RETURN
  CALL oft_dev_delete(self%dev_x)
  CALL oft_dev_delete(self%dev_s)
  DEALLOCATE(self%x,self%s)
END IF
ALLOCATE(self%x(INT(self%nx,i8)*m*nword),self%s(INT(self%nstot,i8)*m*nword))
CALL oft_dev_create(self%dev_x,self%x)
CALL oft_dev_create(self%dev_s,self%s)
END SUBROUTINE block_prod_work
!---------------------------------------------------------------------------------
!> Compute product with real blocks and vectors
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_apply_rr(self,vals,m,na,a,nb,b,add)
#define KV REAL(r8)
#define KB REAL(r8)
#define KGATHER gather_rr
#define KTILES tiles_rr
#define KSUMS sums_rr
#define KPARTIAL partial_rr
#include "thin_wall_hodlr_dev.inc"
#undef KV
#undef KB
#undef KGATHER
#undef KTILES
#undef KPARTIAL
#undef KSUMS
END SUBROUTINE block_prod_apply_rr
!---------------------------------------------------------------------------------
!> Compute product with real blocks and complex vectors
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_apply_rc(self,vals,m,na,a,nb,b,add)
#define KV REAL(r8)
#define KB COMPLEX(c8)
#define KGATHER gather_rc
#define KTILES tiles_rc
#define KSUMS sums_rc
#define KPARTIAL partial_rc
#include "thin_wall_hodlr_dev.inc"
#undef KV
#undef KB
#undef KGATHER
#undef KTILES
#undef KPARTIAL
#undef KSUMS
END SUBROUTINE block_prod_apply_rc
!---------------------------------------------------------------------------------
!> Compute product with complex blocks and vectors
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_apply_cc(self,vals,m,na,a,nb,b,add)
#define KV COMPLEX(c8)
#define KB COMPLEX(c8)
#define KGATHER gather_cc
#define KTILES tiles_cc
#define KSUMS sums_cc
#define KPARTIAL partial_cc
#include "thin_wall_hodlr_dev.inc"
#undef KV
#undef KB
#undef KGATHER
#undef KTILES
#undef KPARTIAL
#undef KSUMS
END SUBROUTINE block_prod_apply_cc
!---------------------------------------------------------------------------------
!> Compute scaled product with real blocks in single precision
!!
!! The source entries of each group are divided by the largest one, to avoid underflow and overflow.
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_apply_rr4(self,vals,a,b)
#define KV REAL(r4)
#define KB REAL(r8)
#define KTILES tiles_rr4
#define KPARTIAL partial_rr4
#define KSCALES scales_r
#define KGATHER gather_scaled_r
#define KSUMS sums_scaled_r
#include "thin_wall_hodlr_dev_single.inc"
#undef KV
#undef KB
#undef KTILES
#undef KPARTIAL
#undef KSCALES
#undef KGATHER
#undef KSUMS
END SUBROUTINE block_prod_apply_rr4
!---------------------------------------------------------------------------------
!> Compute scaled product with complex blocks in single precision
!!
!! The source entries of each group are divided by the largest one, to avoid underflow and overflow.
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_apply_cc4(self,vals,a,b)
#define KV COMPLEX(c4)
#define KB COMPLEX(c8)
#define KTILES tiles_cc4
#define KPARTIAL partial_cc4
#define KSCALES scales_c
#define KGATHER gather_scaled_c
#define KSUMS sums_scaled_c
#include "thin_wall_hodlr_dev_single.inc"
#undef KV
#undef KB
#undef KTILES
#undef KPARTIAL
#undef KSCALES
#undef KGATHER
#undef KSUMS
END SUBROUTINE block_prod_apply_cc4
!---------------------------------------------------------------------------------
!> Free all storage
!---------------------------------------------------------------------------------
SUBROUTINE block_prod_delete(self)
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
CALL oft_dev_delete(self%dev_toff)
CALL oft_dev_delete(self%dev_x)
CALL oft_dev_delete(self%dev_s)
CALL oft_dev_delete(self%dev_scale)
IF(ASSOCIATED(self%toff))DEALLOCATE(self%toff)
IF(ASSOCIATED(self%x))DEALLOCATE(self%x)
IF(ASSOCIATED(self%s))DEALLOCATE(self%s)
IF(ASSOCIATED(self%scale))DEALLOCATE(self%scale)
CALL self%ind%delete()
CALL self%tile%delete()
CALL self%stile%delete()
CALL self%kcoef%delete()
CALL self%lcoef%delete()
CALL self%krow%delete()
CALL self%lrow%delete()
CALL self%kpart%delete()
CALL self%lpart%delete()
CALL self%kchunk%delete()
CALL self%kblock%delete()
CALL self%blk%delete()
CALL self%rblk%delete()
IF(ALLOCATED(self%kslot))DEALLOCATE(self%kslot)
IF(ALLOCATED(self%kstage))DEALLOCATE(self%kstage)
IF(ALLOCATED(self%kpass))DEALLOCATE(self%kpass)
IF(ALLOCATED(self%ksum))DEALLOCATE(self%ksum)
IF(ALLOCATED(self%kgroup))DEALLOCATE(self%kgroup)
IF(ALLOCATED(self%terms))DEALLOCATE(self%terms)
self%nout=0
self%nstage=0
self%ninput=0
self%ngroup=0
self%ncoef=0
self%nx=0
self%nt=0
self%ns=0
self%nterm=0
self%npart=0
self%nstot=0
END SUBROUTINE block_prod_delete
!---------------------------------------------------------------------------------
!> Make room for more entries in a list
!---------------------------------------------------------------------------------
SUBROUTINE grow(list,n,nadd)
INTEGER(i4), POINTER, CONTIGUOUS, INTENT(inout) :: list(:) !< List
INTEGER(i4), INTENT(in) :: n !< Number of entries in use
INTEGER(i4), INTENT(in) :: nadd !< Number of entries to add
INTEGER(i4), POINTER, CONTIGUOUS :: tmp(:)
IF(n+nadd<=SIZE(list))RETURN
ALLOCATE(tmp(MAX(1024,2*SIZE(list),n+nadd)))
tmp(1:n)=list(1:n)
DEALLOCATE(list)
list=>tmp
END SUBROUTINE grow
!---------------------------------------------------------------------------------
!> Make room for more entries in a list of 8-byte integers
!---------------------------------------------------------------------------------
SUBROUTINE grow8(list,n,nadd)
INTEGER(i8), POINTER, CONTIGUOUS, INTENT(inout) :: list(:) !< List
INTEGER(i4), INTENT(in) :: n !< Number of entries in use
INTEGER(i4), INTENT(in) :: nadd !< Number of entries to add
INTEGER(i8), POINTER, CONTIGUOUS :: tmp(:)
IF(n+nadd<=SIZE(list))RETURN
ALLOCATE(tmp(MAX(1024,2*SIZE(list),n+nadd)))
tmp(1:n)=list(1:n)
DEALLOCATE(list)
list=>tmp
END SUBROUTINE grow8
END MODULE thin_wall_hodlr_dev
