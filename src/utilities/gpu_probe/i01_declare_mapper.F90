!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Informational (rule 2): user-defined mapper for a type with an allocatable component. Expected to be unsupported
PROGRAM i01
USE probe_common
IMPLICIT NONE
TYPE :: vec
  INTEGER(i4) :: n
  REAL(r8), ALLOCATABLE :: v(:)
END TYPE vec
!$omp declare mapper(vecmap: vec :: t) map(t%n) map(t%v(1:t%n))
TYPE(vec) :: x
INTEGER(i4) :: i
x%n=1000; ALLOCATE(x%v(1000)); x%v=1.d0
!$omp target teams distribute parallel do map(mapper(vecmap), tofrom: x)
DO i=1,x%n
  x%v(i)=x%v(i)+1.d0
END DO
CALL check(ALL(x%v==2.d0),'declare mapper with an allocatable component')
CALL finish('i01_declare_mapper')
END PROGRAM i01
