!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! WP 1.3: cuSOLVER Cholesky factorization with inverse, and LU factorization with solve
PROGRAM p12
USE probe_bridge
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n=1000
INTEGER(i4) :: i,j,ierr
REAL(r8), ALLOCATABLE :: a(:,:),spd(:,:),inv(:,:),lu(:,:),b(:),x(:),e(:,:)
ALLOCATE(a(n,n),lu(n,n),b(n),x(n))
CALL RANDOM_NUMBER(a)
spd=(a+TRANSPOSE(a))/2.d0
DO i=1,n
  spd(i,i)=spd(i,i)+n; a(i,i)=a(i,i)+10.d0
END DO
inv=spd
CALL gpu_dpotri(n,inv,ierr)
DO i=1,n
  DO j=i+1,n
    inv(i,j)=inv(j,i)
  END DO
END DO
e=MATMUL(spd,inv)
DO i=1,n
  e(i,i)=e(i,i)-1.d0
END DO
CALL check(ierr==0.AND.MAXVAL(ABS(e))<1.d-11,'dpotrf + dpotri')
CALL RANDOM_NUMBER(x)
b=MATMUL(a,x); lu=a
CALL gpu_dgesv(n,lu,b,ierr)
CALL check(ierr==0.AND.MAXVAL(ABS(b-x))<1.d-8,'dgetrf + dgetrs')
CALL finish('p12_cusolver')
END PROGRAM p12
