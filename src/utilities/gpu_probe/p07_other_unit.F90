!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Second translation unit for p07: device routines called from kernels in another file
MODULE p07_device
USE probe_common
IMPLICIT NONE
! Flat settings structure: no pointer or allocatable components (2.4)
TYPE :: settings
  REAL(r8) :: eta = 0.d0
  REAL(r8) :: kappa(2) = 0.d0
  LOGICAL :: hall = .FALSE.
  INTEGER(i4) :: mode = 0
END TYPE settings
CONTAINS
PURE SUBROUTINE flux(set,u,f)
!$omp declare target
TYPE(settings), INTENT(in) :: set
REAL(r8), INTENT(in) :: u(3)
REAL(r8), INTENT(inout) :: f(3)
f=set%eta*u
IF(set%hall)f(1)=f(1)+set%kappa(set%mode)*u(2)*u(3)
END SUBROUTINE flux
! Automatic array sized by an argument
FUNCTION auto_sum(m,x) RESULT(s)
!$omp declare target
INTEGER(i4), VALUE :: m
REAL(r8), INTENT(in) :: x
REAL(r8) :: s
REAL(r8) :: tmp(m)
INTEGER(i4) :: k
DO k=1,m
  tmp(k)=x*k
END DO
s=0.d0
DO k=1,m
  s=s+tmp(k)
END DO
END FUNCTION auto_sum
END MODULE p07_device
