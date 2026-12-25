!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! 3.2 and rule 5: persistent data on plain arrays; map clauses on present arrays must move nothing
MODULE p02_kernels
USE probe_common
IMPLICIT NONE
CONTAINS
SUBROUTINE dev_enter(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
!$omp target enter data map(to: x)
END SUBROUTINE dev_enter
SUBROUTINE dev_exit(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
!$omp target exit data map(delete: x)
END SUBROUTINE dev_exit
SUBROUTINE dev_update_host(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(inout) :: x(n)
!$omp target update from(x)
END SUBROUTINE dev_update_host
SUBROUTINE dev_update_dev(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
!$omp target update to(x)
END SUBROUTINE dev_update_dev
SUBROUTINE scale(n,a,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a
REAL(r8), INTENT(inout) :: x(n)
INTEGER(i4) :: i
!$omp target teams distribute parallel do map(tofrom: x)
DO i=1,n
  x(i)=a*x(i)
END DO
END SUBROUTINE scale
END MODULE p02_kernels
PROGRAM p02
USE p02_kernels
USE, INTRINSIC :: iso_c_binding, ONLY: c_loc
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n=50000
INTEGER(i4) :: k,dev
REAL(r8), ALLOCATABLE, TARGET :: x(:)
dev=omp_get_default_device()
ALLOCATE(x(n)); x=1.d0
CALL check(omp_target_is_present(c_loc(x),dev)==0,'array absent before enter data')
CALL dev_enter(n,x)
CALL check(omp_target_is_present(c_loc(x),dev)/=0,'array present after enter data')
CALL scale(n,2.d0,x)
CALL check(ALL(x==1.d0),'map(tofrom) on a present array does not copy back')
x=100.d0
CALL scale(n,2.d0,x)
CALL dev_update_host(n,x)
CALL check(ALL(x==4.d0),'host change is not seen by the device; update from')
x=5.d0
CALL dev_update_dev(n,x)
CALL scale(n,3.d0,x)
CALL dev_update_host(n,x)
CALL check(ALL(x==15.d0),'update to')
CALL dev_exit(n,x)
CALL check(omp_target_is_present(c_loc(x),dev)==0,'array absent after exit data')
CALL scale(n,2.d0,x)
CALL check(ALL(x==30.d0),'same kernel copies when the array is not present')
DEALLOCATE(x)
DO k=1,200 ! Reused host addresses must not find stale entries
  ALLOCATE(x(n)); x=REAL(k,r8)
  CALL dev_enter(n,x)
  CALL scale(n,2.d0,x)
  CALL dev_update_host(n,x)
  IF(ANY(x/=2.d0*k))probe_ok=.FALSE.
  CALL dev_exit(n,x)
  DEALLOCATE(x)
END DO
CALL check(probe_ok,'allocate/enter/exit/deallocate cycle x200')
CALL finish('p02_enter_exit')
END PROGRAM p02
