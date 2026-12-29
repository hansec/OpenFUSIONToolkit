!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Module body template for block product kernels, included by thin_wall_hodlr_kernels.F90. Macros:
! - KV: Type of block values
! - KB: Type of vectors
! - KZERO: Zero of type KB
!---------------------------------------------------------------------------------
USE oft_local, ONLY: i4, i8, r4, r8, c4, c8
IMPLICIT NONE
PRIVATE
PUBLIC :: k_gather, k_tiles, k_partial, k_sums
CONTAINS
!---------------------------------------------------------------------------------
!> Collect entries of vectors in the order needed by the blocks
!---------------------------------------------------------------------------------
SUBROUTINE k_gather(n,na,nx,m,ind,a,x)
INTEGER(i4), INTENT(in) :: n !< Number of entries to collect
INTEGER(i4), INTENT(in) :: na !< Size of source vectors
INTEGER(i4), INTENT(in) :: nx !< Size of collected vectors (>=n)
INTEGER(i4), INTENT(in) :: m !< Number of vectors
INTEGER(i4), INTENT(in) :: ind(n) !< Source of each entry [n]
KB, INTENT(in) :: a(na,m) !< Source vectors [na,m]
KB, INTENT(inout) :: x(nx,m) !< Collected vectors, only the first `n` rows are set [nx,m]
INTEGER(i4) :: i,j
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do collapse(2) map(to: ind,a) map(tofrom: x)
#else
!$omp parallel do collapse(2)
#endif
DO j=1,m
  DO i=1,n
    x(i,j)=a(ind(i),j)
  END DO
END DO
END SUBROUTINE k_gather
!---------------------------------------------------------------------------------
!> Products of the rows of tiles with collected vectors, each stored in its own slot
!!
!! See @ref thin_wall_hodlr_dev::tw_block_prod "tw_block_prod" for the entries of `tile`.
!---------------------------------------------------------------------------------
SUBROUTINE k_tiles(i0,i1,ns,nt,nv,nx,m,toff,tile,stile,vals,x,s)
INTEGER(i4), INTENT(in) :: i0 !< First slot
INTEGER(i4), INTENT(in) :: i1 !< Last slot
INTEGER(i4), INTENT(in) :: ns !< Number of slots
INTEGER(i4), INTENT(in) :: nt !< Number of tiles
INTEGER(i8), INTENT(in) :: nv !< Number of block values
INTEGER(i4), INTENT(in) :: nx !< Size of collected vectors
INTEGER(i4), INTENT(in) :: m !< Number of vectors
INTEGER(i8), INTENT(in) :: toff(nt) !< Position of the first value of each tile [nt]
INTEGER(i4), INTENT(in) :: tile(7,nt) !< Description of each tile [7,nt]
INTEGER(i4), INTENT(in) :: stile(ns) !< Tile of each slot [ns]
KV, INTENT(in) :: vals(nv) !< Block values [nv]
KB, INTENT(in) :: x(nx,m) !< Collected vectors [nx,m]
KB, INTENT(inout) :: s(ns,m) !< Slots, only `i0` to `i1` are set [ns,m]
INTEGER(i4) :: i,j,k,it,ir,ix,inc,nc
INTEGER(i8) :: iv
KB :: tmp
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do collapse(2) private(k,it,ir,ix,inc,nc,iv,tmp) &
!$omp map(to: toff,tile,stile,vals,x) map(tofrom: s)
#else
!$omp parallel do collapse(2) private(k,it,ir,ix,inc,nc,iv,tmp)
#endif
DO j=1,m
  DO i=i0,i1
    it=stile(i)
    ir=i-tile(5,it)
    iv=toff(it)+INT(ir,i8)*tile(1,it)
    inc=tile(2,it)
    nc=tile(3,it)
    ix=tile(4,it)+ir*tile(7,it)
    tmp=KZERO
    DO k=0,nc-1
      tmp=tmp+vals(iv+INT(k,i8)*inc)*x(ix+k,j)
    END DO
    IF(tile(6,it)<0)tmp=-tmp
    s(i,j)=tmp
  END DO
END DO
END SUBROUTINE k_tiles
!---------------------------------------------------------------------------------
!> Sums of slots, set as or added to entries of vectors
!---------------------------------------------------------------------------------
SUBROUTINE k_sums(i0,i1,n,nl,ns,m,kr,lc,s,iy,ny,add,y)
INTEGER(i4), INTENT(in) :: i0 !< First row
INTEGER(i4), INTENT(in) :: i1 !< Last row
INTEGER(i4), INTENT(in) :: n !< Number of rows
INTEGER(i4), INTENT(in) :: nl !< Number of terms
INTEGER(i4), INTENT(in) :: ns !< Number of slots
INTEGER(i4), INTENT(in) :: m !< Number of vectors
INTEGER(i4), INTENT(in) :: kr(n+1) !< First term of each row [n+1]
INTEGER(i4), INTENT(in) :: lc(nl) !< Slot of each term [nl]
KB, INTENT(in) :: s(ns,m) !< Slots [ns,m]
INTEGER(i4), INTENT(in) :: iy !< Offset of the first row in result
INTEGER(i4), INTENT(in) :: ny !< Size of result vectors
LOGICAL, INTENT(in) :: add !< Add to result? (otherwise replace)
KB, INTENT(inout) :: y(ny,m) !< Result vectors [ny,m]
INTEGER(i4) :: i,j,k
KB :: tmp
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do collapse(2) private(k,tmp) map(to: kr,lc,s) map(tofrom: y)
#else
!$omp parallel do collapse(2) private(k,tmp)
#endif
DO j=1,m
  DO i=i0,i1
    tmp=KZERO
    DO k=kr(i),kr(i+1)-1
      tmp=tmp+s(lc(k),j)
    END DO
    IF(add)tmp=tmp+y(iy+i,j)
    y(iy+i,j)=tmp
  END DO
END DO
END SUBROUTINE k_sums
!---------------------------------------------------------------------------------
!> Partial sums of slots, stored in other slots
!---------------------------------------------------------------------------------
SUBROUTINE k_partial(i0,i1,n,nl,ns,m,kr,lc,is,s)
INTEGER(i4), INTENT(in) :: i0 !< First sum
INTEGER(i4), INTENT(in) :: i1 !< Last sum
INTEGER(i4), INTENT(in) :: n !< Number of sums
INTEGER(i4), INTENT(in) :: nl !< Number of terms
INTEGER(i4), INTENT(in) :: ns !< Number of slots
INTEGER(i4), INTENT(in) :: m !< Number of vectors
INTEGER(i4), INTENT(in) :: kr(n+1) !< First term of each sum [n+1]
INTEGER(i4), INTENT(in) :: lc(nl) !< Slot of each term, not one of those that are set [nl]
INTEGER(i4), INTENT(in) :: is !< Offset of the slot of the first sum
KB, INTENT(inout) :: s(ns,m) !< Slots, only `is+i0` to `is+i1` are set [ns,m]
INTEGER(i4) :: i,j,k
KB :: tmp
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do collapse(2) private(k,tmp) map(to: kr,lc) map(tofrom: s)
#else
!$omp parallel do collapse(2) private(k,tmp)
#endif
DO j=1,m
  DO i=i0,i1
    tmp=KZERO
    DO k=kr(i),kr(i+1)-1
      tmp=tmp+s(lc(k),j)
    END DO
    s(is+i,j)=tmp
  END DO
END DO
END SUBROUTINE k_partial
