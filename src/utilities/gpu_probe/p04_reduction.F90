!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Vector operations: reductions for dot products, mdot and maxpy on contiguous blocks (WP 3.2)
MODULE p04_kernels
USE probe_common
IMPLICIT NONE
CONTAINS
FUNCTION ddot_dev(n,x,y) RESULT(s)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n),y(n)
REAL(r8) :: s
INTEGER(i4) :: i
s=0.d0
!$omp target teams distribute parallel do map(to: x,y) map(tofrom: s) reduction(+: s)
DO i=1,n
  s=s+x(i)*y(i)
END DO
END FUNCTION ddot_dev
FUNCTION zdot_dev(n,x,y) RESULT(s)
INTEGER(i4), INTENT(in) :: n
COMPLEX(r8), INTENT(in) :: x(n),y(n)
COMPLEX(r8) :: s
INTEGER(i4) :: i
s=(0.d0,0.d0)
!$omp target teams distribute parallel do map(to: x,y) map(tofrom: s) reduction(+: s)
DO i=1,n
  s=s+CONJG(x(i))*y(i)
END DO
END FUNCTION zdot_dev
FUNCTION amax_dev(n,x) RESULT(s)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
REAL(r8) :: s
INTEGER(i4) :: i
s=0.d0
!$omp target teams distribute parallel do map(to: x) map(tofrom: s) reduction(MAX: s)
DO i=1,n
  s=MAX(s,ABS(x(i)))
END DO
END FUNCTION amax_dev
SUBROUTINE mdot_array(n,m,x,y,s)
INTEGER(i4), INTENT(in) :: n,m
REAL(r8), INTENT(in) :: x(n,m),y(n)
REAL(r8), INTENT(out) :: s(m)
INTEGER(i4) :: i,j
s=0.d0
!$omp target teams distribute parallel do map(to: x,y) map(tofrom: s) reduction(+: s) private(j)
DO i=1,n
  DO j=1,m
    s(j)=s(j)+x(i,j)*y(i)
  END DO
END DO
END SUBROUTINE mdot_array
SUBROUTINE mdot_nested(n,m,x,y,s)
INTEGER(i4), INTENT(in) :: n,m
REAL(r8), INTENT(in) :: x(n,m),y(n)
REAL(r8), INTENT(out) :: s(m)
INTEGER(i4) :: i,j
REAL(r8) :: tmp
!$omp target teams distribute map(to: x,y) map(from: s) private(tmp)
DO j=1,m
  tmp=0.d0
  !$omp parallel do reduction(+: tmp)
  DO i=1,n
    tmp=tmp+x(i,j)*y(i)
  END DO
  s(j)=tmp
END DO
END SUBROUTINE mdot_nested
SUBROUTINE maxpy(n,m,a,x,y)
INTEGER(i4), INTENT(in) :: n,m
REAL(r8), INTENT(in) :: a(m),x(n,m)
REAL(r8), INTENT(inout) :: y(n)
INTEGER(i4) :: i,j
REAL(r8) :: tmp
!$omp target teams distribute parallel do map(to: a,x) map(tofrom: y) private(j,tmp)
DO i=1,n
  tmp=0.d0
  DO j=1,m
    tmp=tmp+a(j)*x(i,j)
  END DO
  y(i)=y(i)+tmp
END DO
END SUBROUTINE maxpy
END MODULE p04_kernels
PROGRAM p04
USE p04_kernels
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n=200000,m=9
INTEGER(i4) :: j
REAL(r8) :: s(m),sref(m),a(m)
REAL(r8), ALLOCATABLE :: x(:,:),y(:),yref(:)
COMPLEX(r8), ALLOCATABLE :: z(:)
COMPLEX(r8) :: zs
ALLOCATE(x(n,m),y(n),yref(n),z(n))
CALL RANDOM_NUMBER(x); CALL RANDOM_NUMBER(y)
DO j=1,m
  sref(j)=DOT_PRODUCT(x(:,j),y)
END DO
CALL check(ABS(ddot_dev(n,x(:,1),y)-sref(1))<1.d-11*ABS(sref(1)),'real dot')
z=CMPLX(x(:,1),y,r8)
zs=zdot_dev(n,z,z)
CALL check(ABS(zs-DOT_PRODUCT(z,z))<1.d-11*ABS(zs),'complex dot')
CALL check(amax_dev(n,y)==MAXVAL(ABS(y)),'max reduction')
CALL mdot_array(n,m,x,y,s)
CALL check(MAXVAL(ABS(s-sref)/sref)<1.d-11,'mdot, array reduction')
CALL mdot_nested(n,m,x,y,s)
CALL check(MAXVAL(ABS(s-sref)/sref)<1.d-11,'mdot, distribute + inner parallel reduction')
a=[(REAL(j,r8),j=1,m)]
yref=y+MATMUL(x,a)
CALL maxpy(n,m,a,x,y)
CALL check(MAXVAL(ABS(y-yref))<1.d-11,'maxpy')
CALL finish('p04_reduction')
END PROGRAM p04
