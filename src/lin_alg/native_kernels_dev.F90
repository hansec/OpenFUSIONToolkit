!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file native_kernels_dev.F90
!
!> Plain-array device kernels for the native linear algebra backend
!!
!! Counterparts of the kernels in @ref native_kernels.F90 "native_kernels.F90" that run on a
!! GPU. Array arguments that are already on the device are used in place, all others are moved
!! by the `map` clauses for the duration of the call, so each kernel works for data in either
!! place. Backends without OpenMP offload (`shadow`) run the same loops on the host.
!!
!! Real, complex and mixed real/complex versions are generated from
!! `native_kernels_dev.inc`, as described in `native_kernels.F90`. The module to use is
!! @ref oft_native_kernels_dev.
!!
!! @warning These modules must only use @ref oft_local, see @ref oft_device_kernels
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_native_la
!---------------------------------------------------------------------------------
!> Device products with real matrix and real vectors
MODULE oft_native_kernels_dev_rr
#define KA REAL(r8)
#define KB REAL(r8)
#define KR REAL(r8)
#define KRZERO 0.d0
#include "native_kernels_dev.inc"
#undef KA
#undef KB
#undef KR
#undef KRZERO
END MODULE oft_native_kernels_dev_rr
!> Device products with real matrix and complex vectors
MODULE oft_native_kernels_dev_rc
#define KA REAL(r8)
#define KB COMPLEX(c8)
#define KR COMPLEX(c8)
#define KRZERO (0.d0,0.d0)
#include "native_kernels_dev.inc"
#undef KA
#undef KB
#undef KR
#undef KRZERO
END MODULE oft_native_kernels_dev_rc
!> Device products with complex matrix and real source vector
MODULE oft_native_kernels_dev_cr
#define KA COMPLEX(c8)
#define KB REAL(r8)
#define KR COMPLEX(c8)
#define KRZERO (0.d0,0.d0)
#include "native_kernels_dev.inc"
#undef KA
#undef KB
#undef KR
#undef KRZERO
END MODULE oft_native_kernels_dev_cr
!> Device products with complex matrix and complex vectors
MODULE oft_native_kernels_dev_cc
#define KA COMPLEX(c8)
#define KB COMPLEX(c8)
#define KR COMPLEX(c8)
#define KRZERO (0.d0,0.d0)
#include "native_kernels_dev.inc"
#undef KA
#undef KB
#undef KR
#undef KRZERO
END MODULE oft_native_kernels_dev_cc
!---------------------------------------------------------------------------------
!> Device kernels of the native linear algebra backend, for all value types
!---------------------------------------------------------------------------------
MODULE oft_native_kernels_dev
USE oft_native_kernels_dev_rr
USE oft_native_kernels_dev_rc
USE oft_native_kernels_dev_cr
USE oft_native_kernels_dev_cc
IMPLICIT NONE
PUBLIC
END MODULE oft_native_kernels_dev
