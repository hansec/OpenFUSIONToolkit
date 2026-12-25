!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Informational: has_device_addr and is_device_ptr on target regions
MODULE i02_kernels
USE probe_common
IMPLICIT NONE
CONTAINS
SUBROUTINE inc(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(inout) :: x(n)
INTEGER(i4) :: i
!$omp target teams distribute parallel do has_device_addr(x)
DO i=1,n
  x(i)=x(i)+1.d0
END DO
END SUBROUTINE inc
END MODULE i02_kernels
PROGRAM i02
USE i02_kernels
IMPLICIT NONE
REAL(r8), ALLOCATABLE :: x(:)
ALLOCATE(x(1000)); x=1.d0
!$omp target data map(tofrom: x) use_device_addr(x)
CALL inc(1000,x)
!$omp end target data
CALL check(ALL(x==2.d0),'has_device_addr inside use_device_addr')
CALL finish('i02_device_addr')
END PROGRAM i02
