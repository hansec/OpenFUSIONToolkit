!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Module body template for scaled transfers between double-precision vectors and single-precision block
! products, included by thin_wall_hodlr_kernels.F90. Macros:
! - KS: Single-precision type
! - KD: Double-precision type
! - KABS(a): Magnitude of a value of type KD
! - KTOS(a), KTOD(a): Conversion to type KS or KD
!---------------------------------------------------------------------------------
USE oft_local, ONLY: i4, r4, r8, c4, c8
IMPLICIT NONE
PRIVATE
PUBLIC :: k_scales, k_gather_scaled, k_sums_scaled
CONTAINS
!---------------------------------------------------------------------------------
!> Largest magnitude of the source entries of each block
!!
!! Blocks are divided into chunks, so that the work can be spread evenly.
!---------------------------------------------------------------------------------
SUBROUTINE k_scales(n,na,nchunk,nb,ind,kchunk,kblock,a,cmax,scale)
INTEGER(i4), INTENT(in) :: n !< Number of entries to collect
INTEGER(i4), INTENT(in) :: na !< Size of source vector
INTEGER(i4), INTENT(in) :: nchunk !< Number of chunks
INTEGER(i4), INTENT(in) :: nb !< Number of blocks
INTEGER(i4), INTENT(in) :: ind(n) !< Source of each entry [n]
INTEGER(i4), INTENT(in) :: kchunk(nchunk+1) !< First entry of each chunk [nchunk+1]
INTEGER(i4), INTENT(in) :: kblock(nb+1) !< First chunk of each block [nb+1]
KD, INTENT(in) :: a(na) !< Source vector [na]
REAL(r8), INTENT(inout) :: cmax(nchunk) !< Largest magnitude in each chunk (work array) [nchunk]
REAL(r8), INTENT(inout) :: scale(nb) !< Largest magnitude in each block [nb]
INTEGER(i4) :: i,k
REAL(r8) :: tmp
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(k,tmp) map(to: ind,kchunk,a) map(tofrom: cmax)
#else
!$omp parallel do private(k,tmp)
#endif
DO i=1,nchunk
  tmp=0.d0
  DO k=kchunk(i),kchunk(i+1)-1
    tmp=MAX(tmp,KABS(a(ind(k))))
  END DO
  cmax(i)=tmp
END DO
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(k,tmp) map(to: kblock,cmax) map(tofrom: scale)
#else
!$omp parallel do private(k,tmp)
#endif
DO i=1,nb
  tmp=0.d0
  DO k=kblock(i),kblock(i+1)-1
    tmp=MAX(tmp,cmax(k))
  END DO
  scale(i)=tmp
END DO
END SUBROUTINE k_scales
!---------------------------------------------------------------------------------
!> Collect entries of a vector in the order needed by the blocks, divided by the scale of the block
!---------------------------------------------------------------------------------
SUBROUTINE k_gather_scaled(n,na,nx,nb,ind,blk,scale,a,x)
INTEGER(i4), INTENT(in) :: n !< Number of entries to collect
INTEGER(i4), INTENT(in) :: na !< Size of source vector
INTEGER(i4), INTENT(in) :: nx !< Size of collected vector (>=n)
INTEGER(i4), INTENT(in) :: nb !< Number of blocks
INTEGER(i4), INTENT(in) :: ind(n) !< Source of each entry [n]
INTEGER(i4), INTENT(in) :: blk(n) !< Block of each entry [n]
REAL(r8), INTENT(in) :: scale(nb) !< Scale of each block, entries are zero if it is zero [nb]
KD, INTENT(in) :: a(na) !< Source vector [na]
KS, INTENT(inout) :: x(nx) !< Collected vector, only the first `n` entries are set [nx]
INTEGER(i4) :: i
REAL(r8) :: tmp
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(tmp) map(to: ind,blk,scale,a) map(tofrom: x)
#else
!$omp parallel do private(tmp)
#endif
DO i=1,n
  tmp=scale(blk(i))
  IF(tmp<=0.d0)tmp=1.d0 ! All entries of the block are zero
  x(i)=KTOS(a(ind(i))/tmp)
END DO
END SUBROUTINE k_gather_scaled
!---------------------------------------------------------------------------------
!> Sums of slots times the scale of the block
!---------------------------------------------------------------------------------
SUBROUTINE k_sums_scaled(n,nl,ns,nb,kr,lc,blk,scale,s,y)
INTEGER(i4), INTENT(in) :: n !< Number of rows
INTEGER(i4), INTENT(in) :: nl !< Number of terms
INTEGER(i4), INTENT(in) :: ns !< Number of slots
INTEGER(i4), INTENT(in) :: nb !< Number of blocks
INTEGER(i4), INTENT(in) :: kr(n+1) !< First term of each row [n+1]
INTEGER(i4), INTENT(in) :: lc(nl) !< Slot of each term [nl]
INTEGER(i4), INTENT(in) :: blk(n) !< Block of each row, only used for rows with terms [n]
REAL(r8), INTENT(in) :: scale(nb) !< Scale of each block [nb]
KS, INTENT(in) :: s(ns) !< Slots [ns]
KD, INTENT(inout) :: y(n) !< Result, zero for rows without terms [n]
INTEGER(i4) :: i,k
KD :: tmp
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(k,tmp) map(to: kr,lc,blk,scale,s) map(tofrom: y)
#else
!$omp parallel do private(k,tmp)
#endif
DO i=1,n
  tmp=KTOD(0._r4)
  DO k=kr(i),kr(i+1)-1
    tmp=tmp+KTOD(s(lc(k)))
  END DO
  IF(kr(i+1)>kr(i))tmp=tmp*scale(blk(i))
  y(i)=tmp
END DO
END SUBROUTINE k_sums_scaled
