!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Shared helpers for the GPU offload probes: result reporting and a device check
MODULE probe_common
USE omp_lib
IMPLICIT NONE
INTEGER, PARAMETER :: i2=SELECTED_INT_KIND(4), i4=SELECTED_INT_KIND(9), i8=SELECTED_INT_KIND(18)
INTEGER, PARAMETER :: r4=SELECTED_REAL_KIND(6), r8=SELECTED_REAL_KIND(13)
LOGICAL :: probe_ok = .TRUE.
CONTAINS
! Record one check; a failed check is printed and makes the program exit non-zero
SUBROUTINE check(cond,label)
LOGICAL, INTENT(in) :: cond
CHARACTER(LEN=*), INTENT(in) :: label
IF(cond)THEN
  WRITE(*,'(2A)')'  ok    ',label
ELSE
  WRITE(*,'(2A)')'  WRONG ',label
  probe_ok=.FALSE.
END IF
END SUBROUTINE check
! True if a target region really runs on a device. Do not name this "on_device": NVHPC has a built-in
! function of that name, which silently replaces the call
FUNCTION runs_on_device() RESULT(res)
LOGICAL :: res
INTEGER(i4) :: host
host=1
!$omp target map(tofrom: host)
IF(.NOT.omp_is_initial_device())host=0
!$omp end target
res=(host==0)
END FUNCTION runs_on_device
SUBROUTINE finish(name)
CHARACTER(LEN=*), INTENT(in) :: name
IF(probe_ok)THEN
  WRITE(*,'(2A)')'PASS ',name
ELSE
  WRITE(*,'(2A)')'FAIL ',name
  STOP 1
END IF
END SUBROUTINE finish
END MODULE probe_common
