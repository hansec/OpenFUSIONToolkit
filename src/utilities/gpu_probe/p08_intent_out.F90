!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Rule 7: private INTENT(out) argument of a device routine under "teams distribute parallel do"
MODULE p08_kernels
USE probe_common
IMPLICIT NONE
CONTAINS
SUBROUTINE callee(x,h)
!$omp declare target
REAL(r8), INTENT(in) :: x
REAL(r8), INTENT(out) :: h
h=2.d0*x+1.d0
END SUBROUTINE callee
SUBROUTINE cross(a,b,c)
!$omp declare target
REAL(r8), INTENT(in) :: a(3),b(3)
REAL(r8), INTENT(out) :: c(3)
c(1)=a(2)*b(3)-a(3)*b(2)
c(2)=a(3)*b(1)-a(1)*b(3)
c(3)=a(1)*b(2)-a(2)*b(1)
END SUBROUTINE cross
SUBROUTINE run_scalar(n,a,b)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a(n,n,n)
REAL(r8), INTENT(inout) :: b(n,n,n)
INTEGER(i4) :: i,j,k
REAL(r8) :: h
!$omp target teams distribute parallel do collapse(3) map(to: a) map(tofrom: b) private(h)
DO k=1,n
  DO j=1,n
    DO i=1,n
      CALL callee(a(i,j,k),h)
      b(i,j,k)=h*a(i,j,k)
    END DO
  END DO
END DO
END SUBROUTINE run_scalar
SUBROUTINE run_array(n,a,b,s)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a(3,n),b(3,n)
REAL(r8), INTENT(inout) :: s(n)
INTEGER(i4) :: i
REAL(r8) :: c(3)
!$omp target teams distribute parallel do map(to: a,b) map(tofrom: s) private(c)
DO i=1,n
  CALL cross(a(:,i),b(:,i),c)
  s(i)=c(1)+c(2)+c(3)
END DO
END SUBROUTINE run_array
END MODULE p08_kernels
PROGRAM p08
USE p08_kernels
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n=16,m=100000
INTEGER(i4) :: i
REAL(r8) :: c(3),x(n,n,n),y(n,n,n)
REAL(r8), ALLOCATABLE :: a(:,:),b(:,:),s(:),ref(:)
CALL RANDOM_NUMBER(x); y=-1.d0
CALL run_scalar(n,x,y)
CALL check(MAXVAL(ABS(y-(2.d0*x+1.d0)*x))<1.d-13,'private scalar passed as INTENT(out)')
ALLOCATE(a(3,m),b(3,m),s(m),ref(m))
CALL RANDOM_NUMBER(a); CALL RANDOM_NUMBER(b); s=-1.d0
DO i=1,m
  CALL cross(a(:,i),b(:,i),c)
  ref(i)=SUM(c)
END DO
CALL run_array(m,a,b,s)
CALL check(MAXVAL(ABS(s-ref))<1.d-13,'private array passed as INTENT(out)')
CALL finish('p08_intent_out')
END PROGRAM p08
