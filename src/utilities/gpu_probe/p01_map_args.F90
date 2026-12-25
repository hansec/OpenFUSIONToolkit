!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! 3.2: explicit-shape array arguments, "target teams distribute parallel do" with map clauses
MODULE p01_kernels
USE probe_common
IMPLICIT NONE
CONTAINS
SUBROUTINE axpy(n,a,x,y)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a
REAL(r8), INTENT(in) :: x(n)
REAL(r8), INTENT(inout) :: y(n)
INTEGER(i4) :: i
!$omp target teams distribute parallel do map(to: x) map(tofrom: y)
DO i=1,n
  y(i)=y(i)+a*x(i)
END DO
END SUBROUTINE axpy
SUBROUTINE axpy_r4(n,a,x,y)
INTEGER(i4), INTENT(in) :: n
REAL(r4), INTENT(in) :: a,x(n)
REAL(r4), INTENT(inout) :: y(n)
INTEGER(i4) :: i
!$omp target teams distribute parallel do map(to: x) map(tofrom: y)
DO i=1,n
  y(i)=y(i)+a*x(i)
END DO
END SUBROUTINE axpy_r4
END MODULE p01_kernels
PROGRAM p01
USE p01_kernels
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n=100000
INTEGER(i4) :: i
REAL(r8), ALLOCATABLE :: x(:),y(:)
REAL(r4), ALLOCATABLE :: xs(:),ys(:)
CALL check(runs_on_device(),'target region runs on a device')
ALLOCATE(x(n),y(n),xs(n),ys(n))
x=[(REAL(i,r8),i=1,n)]; y=1.d0; xs=1.0; ys=2.0
CALL axpy(n,2.d0,x,y)
CALL check(MAXVAL(ABS(y-(1.d0+2.d0*x)))==0.d0,'REAL(r8) axpy')
CALL axpy_r4(n,3.0,xs,ys)
CALL check(ALL(ys==5.0),'REAL(r4) axpy')
CALL axpy(n/2,1.d0,x(n/2+1),y(n/2+1)) ! Sequence association with an offset
CALL check(y(n)==1.d0+3.d0*n.AND.y(n/2)==1.d0+n,'section passed by first element')
CALL finish('p01_map_args')
END PROGRAM p01
