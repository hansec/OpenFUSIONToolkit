!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Informational, host code only: allocation on assignment from a CMPLX array expression.
! nvfortran 26.5 and 26.9 crash or give wrong bounds here at -O2 and above, for CMPLX and CONJG array
! expressions assigned to an unallocated array. Explicit ALLOCATE first, or -O1, works
PROGRAM i04
USE probe_common
IMPLICIT NONE
REAL(r8), ALLOCATABLE :: a(:,:)
COMPLEX(r8), ALLOCATABLE :: z(:,:)
ALLOCATE(a(50,40)); a=1.d0
z=CMPLX(a,-a,r8)
CALL check(ALL(SHAPE(z)==[50,40]),'shape')
CALL check(ALL(z==(1.d0,-1.d0)),'values')
CALL finish('i04_realloc_lhs')
END PROGRAM i04
