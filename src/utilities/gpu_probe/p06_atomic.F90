!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! 2.4: scatter from cells to rows with atomic updates, and gather by index list
MODULE p06_kernels
USE probe_common
IMPLICIT NONE
CONTAINS
SUBROUTINE scatter(nc,nl,n,dof,loc,y)
INTEGER(i4), INTENT(in) :: nc,nl,n,dof(nl,nc)
REAL(r8), INTENT(in) :: loc(nl,nc)
REAL(r8), INTENT(inout) :: y(n)
INTEGER(i4) :: i,j
!$omp target teams distribute parallel do collapse(2) map(to: dof,loc) map(tofrom: y)
DO i=1,nc
  DO j=1,nl
    !$omp atomic update
    y(dof(j,i))=y(dof(j,i))+loc(j,i)
  END DO
END DO
END SUBROUTINE scatter
SUBROUTINE scatter_z(nc,nl,n,dof,loc,y)
INTEGER(i4), INTENT(in) :: nc,nl,n,dof(nl,nc)
REAL(r8), INTENT(in) :: loc(2,nl,nc)
REAL(r8), INTENT(inout) :: y(2,n) ! Complex values as real pairs: OpenMP has no complex atomics
INTEGER(i4) :: i,j,k
!$omp target teams distribute parallel do collapse(2) map(to: dof,loc) map(tofrom: y) private(k)
DO i=1,nc
  DO j=1,nl
    k=dof(j,i)
    !$omp atomic update
    y(1,k)=y(1,k)+loc(1,j,i)
    !$omp atomic update
    y(2,k)=y(2,k)+loc(2,j,i)
  END DO
END DO
END SUBROUTINE scatter_z
END MODULE p06_kernels
PROGRAM p06
USE p06_kernels
IMPLICIT NONE
INTEGER(i4), PARAMETER :: nc=50000,nl=20,n=5000
INTEGER(i4) :: i,j
INTEGER(i4), ALLOCATABLE :: dof(:,:)
REAL(r8), ALLOCATABLE :: loc(:,:),y(:),yref(:),zl(:,:,:),zy(:,:)
ALLOCATE(dof(nl,nc),loc(nl,nc),y(n),yref(n),zl(2,nl,nc),zy(2,n))
y=0.d0; yref=0.d0; zy=0.d0
DO i=1,nc
  DO j=1,nl
    dof(j,i)=1+MOD(i*7+j*13,n)
    loc(j,i)=REAL(MOD(i+j,17),r8)
    yref(dof(j,i))=yref(dof(j,i))+loc(j,i)
  END DO
END DO
zl(1,:,:)=loc; zl(2,:,:)=-loc
CALL scatter(nc,nl,n,dof,loc,y)
CALL check(ALL(y==yref),'atomic scatter-add with heavy conflicts')
CALL scatter_z(nc,nl,n,dof,zl,zy)
CALL check(ALL(zy(1,:)==yref).AND.ALL(zy(2,:)==-yref),'pairwise atomic scatter for complex values')
CALL finish('p06_atomic')
END PROGRAM p06
