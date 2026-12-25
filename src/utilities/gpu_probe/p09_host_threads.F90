!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! WP 1.4: target regions started from several host threads (block-Jacobi applies blocks in parallel)
MODULE p09_kernels
USE probe_common
IMPLICIT NONE
CONTAINS
SUBROUTINE work(n,m,x)
INTEGER(i4), INTENT(in) :: n,m
REAL(r8), INTENT(inout) :: x(n)
INTEGER(i4) :: i,k
!$omp target teams distribute parallel do map(tofrom: x) private(k)
DO i=1,n
  DO k=1,m
    x(i)=x(i)+1.d0
  END DO
END DO
END SUBROUTINE work
END MODULE p09_kernels
PROGRAM p09
USE p09_kernels
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n=20000,nb=8,nrep=50
INTEGER(i4) :: b,r
REAL(r8), ALLOCATABLE :: x(:,:)
ALLOCATE(x(n,nb))
DO b=1,nb
  x(:,b)=REAL(b,r8)
END DO
!$omp parallel do num_threads(4) schedule(static,1) private(r)
DO b=1,nb
  DO r=1,nrep
    CALL work(n,10,x(1,b))
  END DO
END DO
!$omp target enter data map(to: x)
!$omp parallel do num_threads(4) schedule(static,1) private(r)
DO b=1,nb
  DO r=1,nrep
    CALL work(n,10,x(1,b))
  END DO
END DO
!$omp target exit data map(from: x)
DO b=1,nb
  IF(ANY(x(:,b)/=REAL(b+20*nrep,r8)))probe_ok=.FALSE.
END DO
CALL check(probe_ok,'4 host threads, 8 blocks, transient and persistent data')
CALL finish('p09_host_threads')
END PROGRAM p09
