!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Informational: module arrays and scalars in device routines through "declare target" and "target update"
MODULE i03_data
USE probe_common
IMPLICIT NONE
REAL(r8) :: eta = 1.d0
REAL(r8) :: tab(8) = 0.d0
!$omp declare target(eta,tab)
CONTAINS
FUNCTION coef(i) RESULT(res)
!$omp declare target
INTEGER(i4), INTENT(in) :: i
REAL(r8) :: res
res=eta*tab(1+MOD(i,8))
END FUNCTION coef
END MODULE i03_data
PROGRAM i03
USE i03_data
IMPLICIT NONE
INTEGER(i4) :: i
REAL(r8) :: x(1000),ref(1000)
eta=3.d0; tab=[(REAL(i,r8),i=1,8)]
!$omp target update to(eta,tab)
!$omp target teams distribute parallel do map(from: x)
DO i=1,1000
  x(i)=coef(i)
END DO
ref=[(3.d0*REAL(1+MOD(i,8),r8),i=1,1000)]
CALL check(ALL(x==ref),'module variables on the device')
CALL finish('i03_module_data')
END PROGRAM i03
