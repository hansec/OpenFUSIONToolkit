!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Fortran interfaces to gpu_bridge.c and wrappers using "target data use_device_addr" (rule 4)
MODULE probe_bridge
USE probe_common
USE, INTRINSIC :: iso_c_binding
IMPLICIT NONE
INTERFACE
  FUNCTION c_dgemv(n,a,x,y) RESULT(ierr) BIND(C,NAME='probe_dgemv')
  IMPORT :: c_int,c_double
  INTEGER(c_int), VALUE :: n
  REAL(c_double), INTENT(in) :: a(*),x(*)
  REAL(c_double), INTENT(inout) :: y(*)
  INTEGER(c_int) :: ierr
  END FUNCTION c_dgemv
  FUNCTION c_dgemm(n,m,a,x,y) RESULT(ierr) BIND(C,NAME='probe_dgemm')
  IMPORT :: c_int,c_double
  INTEGER(c_int), VALUE :: n,m
  REAL(c_double), INTENT(in) :: a(*),x(*)
  REAL(c_double), INTENT(inout) :: y(*)
  INTEGER(c_int) :: ierr
  END FUNCTION c_dgemm
  FUNCTION c_zgemv(n,a,x,y) RESULT(ierr) BIND(C,NAME='probe_zgemv')
  IMPORT :: c_int,c_double_complex
  INTEGER(c_int), VALUE :: n
  COMPLEX(c_double_complex), INTENT(in) :: a(*),x(*)
  COMPLEX(c_double_complex), INTENT(inout) :: y(*)
  INTEGER(c_int) :: ierr
  END FUNCTION c_zgemv
  FUNCTION c_dpotri(n,a) RESULT(ierr) BIND(C,NAME='probe_dpotri')
  IMPORT :: c_int,c_double
  INTEGER(c_int), VALUE :: n
  REAL(c_double), INTENT(inout) :: a(*)
  INTEGER(c_int) :: ierr
  END FUNCTION c_dpotri
  FUNCTION c_dgesv(n,a,b) RESULT(ierr) BIND(C,NAME='probe_dgesv')
  IMPORT :: c_int,c_double
  INTEGER(c_int), VALUE :: n
  REAL(c_double), INTENT(inout) :: a(*),b(*)
  INTEGER(c_int) :: ierr
  END FUNCTION c_dgesv
END INTERFACE
CONTAINS
SUBROUTINE gpu_dgemv(n,a,x,y,ierr)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a(n,n),x(n)
REAL(r8), INTENT(inout) :: y(n)
INTEGER(i4), INTENT(out) :: ierr
!$omp target data map(to: a,x) map(from: y) use_device_addr(a,x,y)
ierr=c_dgemv(n,a,x,y)
!$omp end target data
END SUBROUTINE gpu_dgemv
SUBROUTINE gpu_dgemm(n,m,a,x,y,ierr)
INTEGER(i4), INTENT(in) :: n,m
REAL(r8), INTENT(in) :: a(n,n),x(n,m)
REAL(r8), INTENT(inout) :: y(n,m)
INTEGER(i4), INTENT(out) :: ierr
!$omp target data map(to: a,x) map(from: y) use_device_addr(a,x,y)
ierr=c_dgemm(n,m,a,x,y)
!$omp end target data
END SUBROUTINE gpu_dgemm
SUBROUTINE gpu_zgemv(n,a,x,y,ierr)
INTEGER(i4), INTENT(in) :: n
COMPLEX(r8), INTENT(in) :: a(n,n),x(n)
COMPLEX(r8), INTENT(inout) :: y(n)
INTEGER(i4), INTENT(out) :: ierr
!$omp target data map(to: a,x) map(from: y) use_device_addr(a,x,y)
ierr=c_zgemv(n,a,x,y)
!$omp end target data
END SUBROUTINE gpu_zgemv
SUBROUTINE gpu_dpotri(n,a,ierr)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(inout) :: a(n,n)
INTEGER(i4), INTENT(out) :: ierr
!$omp target data map(tofrom: a) use_device_addr(a)
ierr=c_dpotri(n,a)
!$omp end target data
END SUBROUTINE gpu_dpotri
SUBROUTINE gpu_dgesv(n,a,b,ierr)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(inout) :: a(n,n),b(n)
INTEGER(i4), INTENT(out) :: ierr
!$omp target data map(tofrom: a,b) use_device_addr(a,b)
ierr=c_dgesv(n,a,b)
!$omp end target data
END SUBROUTINE gpu_dgesv
END MODULE probe_bridge
