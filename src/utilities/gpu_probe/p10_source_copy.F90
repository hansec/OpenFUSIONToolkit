!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Rule 6: ALLOCATE(...,source=) copies handles, so the copy must drop them and own its device data
MODULE p10_types
USE probe_common
USE, INTRINSIC :: iso_c_binding
IMPLICIT NONE
TYPE :: solver
  INTEGER(i4) :: n = 0
  TYPE(c_ptr) :: handle = c_null_ptr
  LOGICAL :: dev = .FALSE.
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: f
END TYPE solver
CONTAINS
SUBROUTINE k_enter(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
!$omp target enter data map(to: x)
END SUBROUTINE k_enter
SUBROUTINE k_exit(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(inout) :: x(n)
!$omp target exit data map(from: x)
END SUBROUTINE k_exit
SUBROUTINE k_scale(n,a,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a
REAL(r8), INTENT(inout) :: x(n)
INTEGER(i4) :: i
!$omp target teams distribute parallel do map(tofrom: x)
DO i=1,n
  x(i)=a*x(i)
END DO
END SUBROUTINE k_scale
END MODULE p10_types
PROGRAM p10
USE p10_types
IMPLICIT NONE
INTEGER(i4), TARGET :: dummy
CLASS(solver), ALLOCATABLE :: a,b
ALLOCATE(a)
a%n=1000; ALLOCATE(a%f(1000)); a%f=1.d0
CALL k_enter(a%n,a%f); a%dev=.TRUE.; a%handle=c_loc(dummy)
ALLOCATE(b,source=a)
CALL check(C_ASSOCIATED(b%handle),'source= copies the handle (why rule 6 is needed)')
b%handle=c_null_ptr; b%dev=.FALSE.
CALL check(C_ASSOCIATED(a%handle),'clearing the copy leaves the original')
CALL k_enter(b%n,b%f); b%dev=.TRUE.
CALL k_scale(a%n,2.d0,a%f)
CALL k_scale(b%n,5.d0,b%f)
CALL k_exit(a%n,a%f); CALL k_exit(b%n,b%f)
CALL check(ALL(a%f==2.d0).AND.ALL(b%f==5.d0),'both copies own separate device data')
CALL finish('p10_source_copy')
END PROGRAM p10
