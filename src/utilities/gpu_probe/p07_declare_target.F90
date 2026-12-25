!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! 3.5 rule 3, 2.4: device routines from another file, private work arrays, flat settings structure
MODULE p07_kernels
USE probe_common
USE p07_device
IMPLICIT NONE
CONTAINS
SUBROUTINE cells(set,nc,nq,u,r)
TYPE(settings), INTENT(in) :: set
INTEGER(i4), INTENT(in) :: nc,nq
REAL(r8), INTENT(in) :: u(3,nc)
REAL(r8), INTENT(out) :: r(3,nc)
INTEGER(i4) :: i,m
REAL(r8) :: f(3),acc(3)
!$omp target teams distribute parallel do map(to: set,u) map(from: r) private(m,f,acc)
DO i=1,nc
  acc=0.d0
  DO m=1,nq
    CALL flux(set,u(:,i),f)
    acc=acc+f
  END DO
  r(:,i)=acc
END DO
END SUBROUTINE cells
! Per-team work array with an inner parallel loop (cell in distribute, points in parallel)
SUBROUTINE cells_team(set,nc,nq,u,r)
TYPE(settings), INTENT(in) :: set
INTEGER(i4), INTENT(in) :: nc,nq
REAL(r8), INTENT(in) :: u(3,nc)
REAL(r8), INTENT(out) :: r(3,nc)
INTEGER(i4) :: i,m
REAL(r8) :: work(3,16),f(3)
!$omp target teams distribute map(to: set,u) map(from: r) private(work,m)
DO i=1,nc
  !$omp parallel do private(f)
  DO m=1,nq
    CALL flux(set,u(:,i),f)
    work(:,m)=f
  END DO
  r(:,i)=0.d0
  DO m=1,nq
    r(:,i)=r(:,i)+work(:,m)
  END DO
END DO
END SUBROUTINE cells_team
SUBROUTINE autos(n,m,x,y)
INTEGER(i4), INTENT(in) :: n,m
REAL(r8), INTENT(in) :: x(n)
REAL(r8), INTENT(out) :: y(n)
INTEGER(i4) :: i
!$omp target teams distribute parallel do map(to: x) map(from: y)
DO i=1,n
  y(i)=auto_sum(m,x(i))
END DO
END SUBROUTINE autos
END MODULE p07_kernels
PROGRAM p07
USE p07_kernels
IMPLICIT NONE
INTEGER(i4), PARAMETER :: nc=20000,nq=11
TYPE(settings) :: set
REAL(r8), ALLOCATABLE :: u(:,:),r(:,:),ref(:,:),x(:),y(:)
ALLOCATE(u(3,nc),r(3,nc),ref(3,nc),x(nc),y(nc))
CALL RANDOM_NUMBER(u)
set%eta=2.d0; set%kappa=[1.d0,3.d0]; set%hall=.TRUE.; set%mode=2
ref=2.d0*u; ref(1,:)=ref(1,:)+3.d0*u(2,:)*u(3,:); ref=ref*nq
CALL cells(set,nc,nq,u,r)
CALL check(MAXVAL(ABS(r-ref))<1.d-12*nq,'flat structure, private arrays, routine in another file')
CALL cells_team(set,nc,nq,u,r)
CALL check(MAXVAL(ABS(r-ref))<1.d-12*nq,'team-private work array with inner parallel do')
x=u(1,:)
CALL autos(nc,10,x,y)
CALL check(MAXVAL(ABS(y-55.d0*x))<1.d-12*55,'automatic array in a device routine')
CALL finish('p07_declare_target')
END PROGRAM p07
