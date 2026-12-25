!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! 3.4: CSR product forms: real, complex, multi-RHS, 2-byte column offsets, inner simd or parallel reduction
MODULE p05_kernels
USE probe_common
IMPLICIT NONE
CONTAINS
SUBROUTINE spmv(nr,nc,nnz,kr,lc,a,x,y)
INTEGER(i4), INTENT(in) :: nr,nc,nnz,kr(nr+1),lc(nnz)
REAL(r8), INTENT(in) :: a(nnz),x(nc)
REAL(r8), INTENT(out) :: y(nr)
INTEGER(i4) :: i,j
REAL(r8) :: tmp
!$omp target teams distribute parallel do map(to: kr,lc,a,x) map(from: y) private(j,tmp)
DO i=1,nr
  tmp=0.d0
  DO j=kr(i),kr(i+1)-1
    tmp=tmp+a(j)*x(lc(j))
  END DO
  y(i)=tmp
END DO
END SUBROUTINE spmv
SUBROUTINE spmv_nested(nr,nc,nnz,kr,lc,a,x,y)
INTEGER(i4), INTENT(in) :: nr,nc,nnz,kr(nr+1),lc(nnz)
REAL(r8), INTENT(in) :: a(nnz),x(nc)
REAL(r8), INTENT(out) :: y(nr)
INTEGER(i4) :: i,j
REAL(r8) :: tmp
!$omp target teams distribute map(to: kr,lc,a,x) map(from: y) private(tmp)
DO i=1,nr
  tmp=0.d0
  !$omp parallel do simd reduction(+: tmp)
  DO j=kr(i),kr(i+1)-1
    tmp=tmp+a(j)*x(lc(j))
  END DO
  y(i)=tmp
END DO
END SUBROUTINE spmv_nested
! Columns stored as a per-row base plus 2-byte offsets
SUBROUTINE spmv_i2(nr,nc,nnz,kr,base,lc2,a,x,y)
INTEGER(i4), INTENT(in) :: nr,nc,nnz,kr(nr+1),base(nr)
INTEGER(i2), INTENT(in) :: lc2(nnz)
REAL(r8), INTENT(in) :: a(nnz),x(nc)
REAL(r8), INTENT(out) :: y(nr)
INTEGER(i4) :: i,j
REAL(r8) :: tmp
!$omp target teams distribute parallel do map(to: kr,base,lc2,a,x) map(from: y) private(j,tmp)
DO i=1,nr
  tmp=0.d0
  !$omp simd reduction(+: tmp)
  DO j=kr(i),kr(i+1)-1
    tmp=tmp+a(j)*x(base(i)+INT(lc2(j),i4))
  END DO
  y(i)=tmp
END DO
END SUBROUTINE spmv_i2
SUBROUTINE zspmm(nr,nc,nnz,nv,kr,lc,a,x,y)
INTEGER(i4), INTENT(in) :: nr,nc,nnz,nv,kr(nr+1),lc(nnz)
COMPLEX(r8), INTENT(in) :: a(nnz),x(nc,nv)
COMPLEX(r8), INTENT(out) :: y(nr,nv)
INTEGER(i4) :: i,j,k
COMPLEX(r8) :: tmp
!$omp target teams distribute parallel do collapse(2) map(to: kr,lc,a,x) map(from: y) private(j,tmp)
DO k=1,nv
  DO i=1,nr
    tmp=(0.d0,0.d0)
    DO j=kr(i),kr(i+1)-1
      tmp=tmp+a(j)*x(lc(j),k)
    END DO
    y(i,k)=tmp
  END DO
END DO
END SUBROUTINE zspmm
END MODULE p05_kernels
PROGRAM p05
USE p05_kernels
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n=30000,w=30,nv=3
INTEGER(i4) :: i,j,k,nnz
INTEGER(i4), ALLOCATABLE :: kr(:),lc(:),base(:)
INTEGER(i2), ALLOCATABLE :: lc2(:)
REAL(r8), ALLOCATABLE :: a(:),x(:),y(:),yref(:)
COMPLEX(r8), ALLOCATABLE :: za(:),zx(:,:),zy(:,:),zref(:,:)
ALLOCATE(kr(n+1),lc(n*(2*w+1)),base(n))
nnz=0; kr(1)=1
DO i=1,n
  base(i)=MAX(1,i-w)
  DO j=MAX(1,i-w),MIN(n,i+w),1+MOD(i,3)
    nnz=nnz+1; lc(nnz)=j
  END DO
  kr(i+1)=nnz+1
END DO
ALLOCATE(lc2(nnz),a(nnz),x(n),y(n),yref(n),za(nnz),zx(n,nv),zy(n,nv),zref(n,nv))
CALL RANDOM_NUMBER(a); CALL RANDOM_NUMBER(x)
za=CMPLX(a,-2.d0*a,r8)
DO k=1,nv
  zx(:,k)=CMPLX(x,REAL(k,r8)*x,r8)
END DO
yref=0.d0; zref=(0.d0,0.d0)
DO i=1,n
  DO j=kr(i),kr(i+1)-1
    lc2(j)=INT(lc(j)-base(i),i2)
    yref(i)=yref(i)+a(j)*x(lc(j))
    zref(i,:)=zref(i,:)+za(j)*zx(lc(j),:)
  END DO
END DO
CALL spmv(n,n,nnz,kr,lc,a,x,y)
CALL check(MAXVAL(ABS(y-yref))<1.d-11,'real CSR product')
CALL spmv_nested(n,n,nnz,kr,lc,a,x,y)
CALL check(MAXVAL(ABS(y-yref))<1.d-11,'distribute + inner parallel do simd reduction')
CALL spmv_i2(n,n,nnz,kr,base,lc2,a,x,y)
CALL check(MAXVAL(ABS(y-yref))<1.d-11,'2-byte column offsets, inner simd')
CALL zspmm(n,n,nnz,nv,kr,lc,za,zx,zy)
CALL check(MAXVAL(ABS(zy-zref))<1.d-10,'complex multi-RHS product, collapse(2)')
CALL finish('p05_spmv')
END PROGRAM p05
