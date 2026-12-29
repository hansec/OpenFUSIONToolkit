!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file thin_wall_hodlr_kernels.F90
!
!> Plain-array device kernels for products with the blocks of ThinCurr HODLR matrices
!!
!! Used by @ref thin_wall_hodlr_dev::tw_block_prod "tw_block_prod". Each kernel sets different entries in every
!! iteration, so no atomic updates or reductions are needed. Versions for different types are generated from
!! `thin_wall_hodlr_kernels.inc` and `thin_wall_hodlr_kernels_single.inc`. Backends without OpenMP
!! offload (`shadow`) run the same loops on the host.
!!
!! @warning These modules must only use @ref oft_local, see @ref oft_device_kernels.
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_physics
!---------------------------------------------------------------------------------
!> Block products with real blocks and vectors
MODULE thin_wall_hodlr_kernels_rr
#define KV REAL(r8)
#define KB REAL(r8)
#define KZERO 0.d0
#include "thin_wall_hodlr_kernels.inc"
#undef KV
#undef KB
#undef KZERO
END MODULE thin_wall_hodlr_kernels_rr
!> Block products with real blocks and complex vectors
MODULE thin_wall_hodlr_kernels_rc
#define KV REAL(r8)
#define KB COMPLEX(c8)
#define KZERO (0.d0,0.d0)
#include "thin_wall_hodlr_kernels.inc"
#undef KV
#undef KB
#undef KZERO
END MODULE thin_wall_hodlr_kernels_rc
!> Block products with complex blocks and vectors
MODULE thin_wall_hodlr_kernels_cc
#define KV COMPLEX(c8)
#define KB COMPLEX(c8)
#define KZERO (0.d0,0.d0)
#include "thin_wall_hodlr_kernels.inc"
#undef KV
#undef KB
#undef KZERO
END MODULE thin_wall_hodlr_kernels_cc
!> Block products with real blocks and vectors in single precision
MODULE thin_wall_hodlr_kernels_rr4
#define KV REAL(r4)
#define KB REAL(r4)
#define KZERO 0._r4
#include "thin_wall_hodlr_kernels.inc"
#undef KV
#undef KB
#undef KZERO
END MODULE thin_wall_hodlr_kernels_rr4
!> Block products with complex blocks and vectors in single precision
MODULE thin_wall_hodlr_kernels_cc4
#define KV COMPLEX(c4)
#define KB COMPLEX(c4)
#define KZERO (0._r4,0._r4)
#include "thin_wall_hodlr_kernels.inc"
#undef KV
#undef KB
#undef KZERO
END MODULE thin_wall_hodlr_kernels_cc4
!> Scaled transfers between real double-precision vectors and single-precision block products
MODULE thin_wall_hodlr_kernels_sr
#define KS REAL(r4)
#define KD REAL(r8)
#define KABS(a) ABS(a)
#define KTOS(a) REAL(a,r4)
#define KTOD(a) REAL(a,r8)
#include "thin_wall_hodlr_kernels_single.inc"
#undef KS
#undef KD
#undef KABS
#undef KTOS
#undef KTOD
END MODULE thin_wall_hodlr_kernels_sr
!> Scaled transfers between complex double-precision vectors and single-precision block products
MODULE thin_wall_hodlr_kernels_sc
#define KS COMPLEX(c4)
#define KD COMPLEX(c8)
#define KABS(a) MAX(ABS(REAL(a,r8)),ABS(AIMAG(a)))
#define KTOS(a) CMPLX(a,KIND=c4)
#define KTOD(a) CMPLX(a,KIND=c8)
#include "thin_wall_hodlr_kernels_single.inc"
#undef KS
#undef KD
#undef KABS
#undef KTOS
#undef KTOD
END MODULE thin_wall_hodlr_kernels_sc
