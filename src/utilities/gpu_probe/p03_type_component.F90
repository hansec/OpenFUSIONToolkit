!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! 3.1, rules 1 and 2: type-bound procedures pass pointer components to plain-array kernels
MODULE p03_types
USE probe_common
IMPLICIT NONE
TYPE :: vec
  INTEGER(i4) :: n = 0
  LOGICAL :: dev = .FALSE.
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: v => NULL()
CONTAINS
  PROCEDURE :: init => vec_init
  PROCEDURE :: add => vec_add
  PROCEDURE :: sync => vec_sync
  PROCEDURE :: delete => vec_delete
END TYPE vec
CONTAINS
SUBROUTINE k_enter(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
!$omp target enter data map(to: x)
END SUBROUTINE k_enter
SUBROUTINE k_exit(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
!$omp target exit data map(delete: x)
END SUBROUTINE k_exit
SUBROUTINE k_from(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(inout) :: x(n)
!$omp target update from(x)
END SUBROUTINE k_from
SUBROUTINE k_add(n,a,x,b,y)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a,b,x(n)
REAL(r8), INTENT(inout) :: y(n)
INTEGER(i4) :: i
!$omp target teams distribute parallel do map(to: x) map(tofrom: y)
DO i=1,n
  y(i)=a*y(i)+b*x(i)
END DO
END SUBROUTINE k_add
SUBROUTINE vec_init(self,n,val,dev)
CLASS(vec), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: val
LOGICAL, INTENT(in) :: dev
self%n=n; self%dev=dev
ALLOCATE(self%v(n)); self%v=val
IF(dev)CALL k_enter(n,self%v)
END SUBROUTINE vec_init
SUBROUTINE vec_add(self,a,b,x)
CLASS(vec), INTENT(inout) :: self
REAL(r8), INTENT(in) :: a,b
CLASS(vec), INTENT(in) :: x
CALL k_add(self%n,a,x%v,b,self%v)
END SUBROUTINE vec_add
SUBROUTINE vec_sync(self)
CLASS(vec), INTENT(inout) :: self
IF(self%dev)CALL k_from(self%n,self%v)
END SUBROUTINE vec_sync
SUBROUTINE vec_delete(self)
CLASS(vec), INTENT(inout) :: self
IF(self%dev)CALL k_exit(self%n,self%v)
DEALLOCATE(self%v); self%dev=.FALSE.; self%n=0
END SUBROUTINE vec_delete
END MODULE p03_types
PROGRAM p03
USE p03_types
IMPLICIT NONE
TYPE(vec) :: x,y,z
CALL x%init(10000,1.d0,.TRUE.)
CALL y%init(10000,2.d0,.TRUE.)
CALL z%init(10000,3.d0,.FALSE.)
CALL y%add(2.d0,3.d0,x)
CALL check(ALL(y%v==2.d0),'host copy is stale before sync')
CALL y%add(1.d0,1.d0,z)
CALL y%sync()
CALL check(ALL(y%v==10.d0),'device and host-only vectors mixed in one kernel')
CALL x%delete(); CALL y%delete(); CALL z%delete()
CALL finish('p03_type_component')
END PROGRAM p03
