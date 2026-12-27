!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Module body template for device product kernels, included by native_kernels_dev.F90. The
! macros KA, KB, KR and KRZERO are described in native_kernels_prod.inc
!---------------------------------------------------------------------------------
USE oft_local, ONLY: i4, r8, c8
IMPLICIT NONE
PRIVATE
PUBLIC :: nkd_csr_matvec
INTERFACE nkd_csr_matvec
  MODULE PROCEDURE k_csr_matvec
END INTERFACE nkd_csr_matvec
CONTAINS
!---------------------------------------------------------------------------------
!> CSR matrix-vector product on the device, \f$ y = M x \f$
!!
!! Every entry of `y` is overwritten.
!---------------------------------------------------------------------------------
SUBROUTINE k_csr_matvec(nr,nc,nnz,kr,lc,vals,x,y)
INTEGER(i4), INTENT(in) :: nr !< Number of rows
INTEGER(i4), INTENT(in) :: nc !< Number of columns
INTEGER(i4), INTENT(in) :: nnz !< Number of non-zeros
INTEGER(i4), INTENT(in) :: kr(nr+1) !< CSR row pointer [nr+1]
INTEGER(i4), INTENT(in) :: lc(nnz) !< CSR column indices [nnz]
KA, INTENT(in) :: vals(nnz) !< CSR values [nnz]
KB, INTENT(in) :: x(nc) !< Source vector [nc]
KR, INTENT(out) :: y(nr) !< Result [nr]
INTEGER(i4) :: i,j
KR :: tmp
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(j,tmp) map(to: kr,lc,vals,x) map(from: y)
#else
!$omp parallel do private(j,tmp)
#endif
DO i=1,nr
  tmp=KRZERO
  DO j=kr(i),kr(i+1)-1
    tmp=tmp+vals(j)*x(lc(j))
  END DO
  y(i)=tmp
END DO
END SUBROUTINE k_csr_matvec
