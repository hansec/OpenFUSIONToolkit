!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Informational, host code only: ALLOCATE(...,source=) must deep-copy nested allocatable components.
! nvfortran 26.5 and 26.9 mark an unallocated nested component as allocated in the copy, so freeing it
! crashes. Block-Jacobi clones its ILU sub-solvers this way
MODULE i06_types
USE probe_common
IMPLICIT NONE
TYPE :: level
  INTEGER(i4) :: n = 0
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: p
  LOGICAL, ALLOCATABLE, DIMENSION(:) :: q
END TYPE level
TYPE :: sched
  INTEGER(i4) :: n = 0
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: col
  TYPE(level) :: lower
  TYPE(level) :: upper
END TYPE sched
TYPE :: ilu
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: f
  TYPE(sched), ALLOCATABLE :: s
END TYPE ilu
TYPE :: base
  INTEGER(i4) :: k = 0
END TYPE base
TYPE, EXTENDS(base) :: solver
  TYPE(ilu) :: native
END TYPE solver
CONTAINS
SUBROUTINE test(src,label)
CLASS(base), INTENT(in) :: src
CHARACTER(LEN=*), INTENT(in) :: label
CLASS(base), POINTER :: c
LOGICAL :: ok
ALLOCATE(c,source=src)
SELECT TYPE(src)
TYPE IS(solver)
  SELECT TYPE(c)
  TYPE IS(solver)
    CALL check(ALLOCATED(c%native%f).EQV.ALLOCATED(src%native%f),label//': allocation status, direct component')
    ok=(ALLOCATED(c%native%s).EQV.ALLOCATED(src%native%s))
    CALL check(ok,label//': allocation status, nested type')
    IF(ok.AND.ALLOCATED(src%native%s))THEN
      CALL check(ALLOCATED(c%native%s%lower%p).EQV.ALLOCATED(src%native%s%lower%p),label//': allocation status, first nested array')
      CALL check(ALLOCATED(c%native%s%upper%q).EQV.ALLOCATED(src%native%s%upper%q),label//': allocation status, last nested array')
      IF(ALLOCATED(src%native%s%lower%p).AND.ALLOCATED(c%native%s%lower%p)) &
        CALL check(LOC(c%native%s%lower%p(1))/=LOC(src%native%s%lower%p(1)),label//': nested array has its own memory')
    END IF
  END SELECT
END SELECT
END SUBROUTINE test
END MODULE i06_types
PROGRAM i06
USE i06_types
IMPLICIT NONE
TYPE(solver) :: a
CALL test(a,'nothing allocated')
ALLOCATE(a%native%f(10)); a%native%f=1.d0
CALL test(a,'nested type unallocated')
ALLOCATE(a%native%s)
CALL test(a,'nested type allocated, arrays not')
ALLOCATE(a%native%s%lower%p(20),a%native%s%upper%q(5)); a%native%s%lower%p=7; a%native%s%upper%q=.TRUE.
CALL test(a,'nested arrays allocated')
CALL finish('i06_source_deep_copy')
END PROGRAM i06
