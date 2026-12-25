!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Rule 4: cuBLAS through a C bridge with use_device_addr, transient and persistent data
PROGRAM p11
USE probe_bridge
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n=1500,m=4
INTEGER(i4) :: i,ierr
REAL(r8), ALLOCATABLE :: a(:,:),x(:,:),y(:,:),ref(:,:)
COMPLEX(r8), ALLOCATABLE :: za(:,:),zx(:),zy(:)
ALLOCATE(a(n,n),x(n,m),y(n,m),ref(n,m))
CALL RANDOM_NUMBER(a); CALL RANDOM_NUMBER(x)
ref=MATMUL(a,x); y=0.d0
CALL gpu_dgemv(n,a,x,y,ierr)
CALL check(ierr==0.AND.MAXVAL(ABS(y(:,1)-ref(:,1)))<1.d-10*n,'dgemv, transient data')
CALL gpu_dgemm(n,m,a,x,y,ierr)
CALL check(ierr==0.AND.MAXVAL(ABS(y-ref))<1.d-10*n,'dgemm')
ALLOCATE(za(n,n),zx(n),zy(n)) ! Explicit: see i04_realloc_lhs
za=CMPLX(a,-a,r8); zx=CMPLX(x(:,1),x(:,2),r8); zy=(0.d0,0.d0)
CALL gpu_zgemv(n,za,zx,zy,ierr)
CALL check(ierr==0.AND.MAXVAL(ABS(zy-MATMUL(za,zx)))<1.d-10*n,'zgemv')
! OpenMP kernel and library call share the same device arrays
!$omp target enter data map(to: a,x,y)
y=-1.d0
CALL gpu_dgemv(n,a,x,y,ierr)
CALL check(ierr==0.AND.ALL(y(:,1)==-1.d0),'dgemv, present data: no copy back')
!$omp target teams distribute parallel do
DO i=1,n
  y(i,1)=2.d0*y(i,1)
END DO
!$omp target update from(y)
CALL check(MAXVAL(ABS(y(:,1)-2.d0*ref(:,1)))<1.d-10*n,'library result used by an OpenMP kernel')
!$omp target exit data map(delete: a,x,y)
CALL finish('p11_cublas')
END PROGRAM p11
