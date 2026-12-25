# GPU offload plan for OFT

Status: **proposal; hardware, PR 457 and CPU-first order settled (section 9), implementation not
started**. No source code has been changed.
Surveyed at commit `c6cae5d5`; line numbers refer to that commit.

The survey was done by reading source and vendor documentation. Nothing was built, run or
profiled for this plan. MUG timings quoted here come from the reports attached to
[PR 457][R11]; ThinCurr has no equivalent yet. Statements marked *(estimate)* or *(inferred)*
must be confirmed by the Stage 0 baselines before later stages depend on them.

## 1. Recommendations

1. **Use OpenMP target offload for OFT's own loops, and vendor libraries for dense
   factorization, sparse LU and batched dense products.** Call the libraries through small C
   bridges, as `src/lin_alg/strumpack_bridge.cxx` and `superlu_bridge.c` do now. This avoids
   per-compiler Fortran module files (hipfort, cudafor).
2. **Keep the device copy inside `oft_native_vector` / `oft_native_matrix`** instead of adding
   GPU subclasses (reasons in 3.1). GMRES, CG and the Newton solver then need no changes.
3. **Start with ThinCurr's dense direct solvers and the sparse LU package.** Both do a lot of
   work per byte moved, so they gain even when every vector starts and ends on the host.
4. **For MUG, move the preconditioner first and the physics kernels second.** In the measured 3D
   runs the linear solve takes 85-92% of the time; the matrix-free residual takes only 5-8%. The
   whole inner GMRES with block-Jacobi can stay on the GPU between two transfers per outer
   iteration. The obstacle is ILU(0), so finding its replacement starts early (WP 3.1).
   **Build Stages 4 and 5 on [PR 457][R11]**, which already restructures the 3D residual and
   Jacobian into GPU-shaped kernels.
5. **Target NVIDIA first, on an A100, and AMD second.** NVIDIA has the only sparse LU found
   (cuDSS) with a documented fixed-pattern refactorization that needs no CPU-computed factors.
   AMD work aims at correct results on the available consumer APU; its speed there says little
   about data-center GPUs (section 4.1).
6. **Land the CPU improvements in section 7 first**, in their own PRs. They help every user, and
   GPU speedups are then measured against the improved CPU code.

## 2. Survey summary

### 2.1 What already helps

- `borrow_local` / `release_local` in `src/lin_alg/lin_alg_base.F90` take access modes (READ,
  WRITE, READWRITE, ACCUMULATE) documented as stating which copy becomes stale when a backend
  has more than one memory space.
- All native inner loops are plain-array kernels in `src/lin_alg/native_kernels.F90` and its
  `.inc` files, with explicit sizes and no MPI.
- `oft_native_pattern` is shared, reference counted and has a unique `id`, so sparsity
  structure can be uploaded once for many matrices.
- FGMRES (`native_solvers.F90`) uses only abstract vector operations, with fused `mdot` and
  `maxpy`.
- `src/base/oft_scatter.F90` uses flat index lists, which suits device pack/unpack.
- MUG's `xmhd*.F90` files access vector values only through accessors.

### 2.2 What gets in the way

| Area | Obstacle |
|---|---|
| Native kernels | Rows are split using the OpenMP thread number; `k_owned_mdot` takes an array of pointers. Both need separate device loop forms. |
| ILU(0) | Serial factorization and level-scheduled solves; poorly suited to a GPU. |
| Block-Jacobi | Sub-solvers are cloned with `ALLOCATE(..., source=)`, so device handles must not be copied. |
| Direct `%v` / `%M` access | Present in `fem/*_operators`, `thin_wall*`, `grad_shaf*`, `mugtok_td`. |
| ThinCurr kernels | Quadrature tables are a module array of types with pointer components; HODLR blocks are allocated one by one. |
| FE layer | On `main`: no stored cell-to-DOF table, bases re-evaluated at every point, no element-to-CSR map. PR 457 fixes these for `xmhd.F90` only. `tloc_c` is not a conflict-free coloring. |
| MUG 3D kernels | On `main`: polymorphic interpolation, thread-private basis pointers and a global `critical` per cell, all removed in `xmhd.F90` by PR 457. Procedure pointers and module-variable parameters remain. |
| Build | No GPU option; LTO is on for Release; `FindOFT_STRUMPACK.cmake` rejects GPU builds of STRUMPACK. |
| CI | GCC, Intel and macOS only. No GPU runner and no NVHPC or LLVM leg. |

### 2.3 Where the time goes

**ThinCurr** runs as a single process, so one GPU is enough.

- Direct time-dependent: builds an explicit inverse of `L + dt*R` (`thin_wall_solvers.F90:583`),
  then does one L product and one inverse product per step.
- Direct frequency response: LU, explicit inverse and one product per call.
- Dense assembly: `tw_compute_LmatDirect` (`thin_wall.F90:2106`) loops over all cell pairs.
- HODLR: products over a few hundred separately allocated blocks
  (`thin_wall_hodlr.F90:1707`) and a block-Jacobi preconditioner of explicit inverses.

**MUG** example cases by preconditioner:

| Block solver | Cases | Stage that helps |
|---|---|---|
| LU | gyro_gravitational, rayleigh_taylor_2d, harris_sheet | 1 (LU), then 3 |
| ILU | Spheromak_tilt, Spheromak_heating, slab_recon | 3 (preconditioner), then 5 (residual, Jacobian) |

All of these use an inner GMRES with block-Jacobi. The blocks are few and large (one per rank,
or one per field), so small-block batching does not apply.

Measured shares for 3D MUG (PR 457 reports: 4 cores, tetrahedra, block-Jacobi with ILU):

| Part | Assembled Newton-Krylov, p = 3 | Matrix-free, p = 3 |
|---|---|---|
| Residual | 0.7-0.9% | 5-8% |
| Jacobian builds, before PR 457 | about 7% | about 6% |
| Linear solve and preconditioner | most of the rest | most of the rest |

PR 457 made Jacobian builds 2.7-3.6x cheaper per run, yet time steps only 9-11% faster.

These runs used p-multigrid with a small mesh and a serial ILU solve; `main` has since gained a
threaded one (#506). The large examples are single-level instead, but point the same way: each
outer iteration does one residual and 8 inner iterations, each with a matvec and an ILU solve.
From the measured residual and matvec times, the residual would be about 10-15% of an outer
iteration at p = 2 and 7% at p = 3 *(estimate, taking an ILU solve to cost one matvec)*.
WP 0.3 must check this on the real examples.

### 2.4 What PR 457 provides

[PR 457][R11] ("Quadrature-point cache for xMHD residual and Jacobian assembly", head
`dd58222b`) is open. It branches from `a4c1991a` and conflicts with `c6cae5d5` in six places,
all in `xmhd.F90`.

| It provides | Use here |
|---|---|
| `src/fem/fem_quad_cache.F90`: reference basis tables indexed by orientation, plus per-cell geometry, in plain contiguous arrays | Replaces the basis tabulation and geometry work I would otherwise plan |
| Kernels that work on one cell at a time, with no allocation, type-bound calls or `SELECT TYPE` | Direct basis for device kernels |
| `xmhd_resid_qp` and `xmhd_jac_qp`: pointwise physics separated from the FE loops | The code to offload in Stage 5 |
| Position map from local Jacobian entries to CSR values (about 25 KB per cell at p = 3) | Scatter without searching |
| `test_fem_qcache`, `test_MUG_qcache` (72 cases) | Reference for GPU results |
| `run_bench.py` and reports, removed from the head but present in its parent `c466aae4` | MUG baselines for WP 0.3 |

Still to do before those kernels can run on a GPU:

- They take `oft_fem_qcache`, a type with pointer components, and assign local pointers. Rule 2
  in 3.5 needs flat array arguments.
- Physics settings are module variables, and `res_profile` and the shaping functions are
  procedure pointers. Collect the settings in one structure, tabulate the profile, and
  precompute shaping factors per quadrature point.
- The scatter skips atomics for cells inside a CPU thread partition. That is only valid for CPU
  threads; on a GPU every cell needs atomics or a coloring.
- `dgemm` is called inside the cell loop. Batch over cells or use explicit loops.
- Orientation handling and boundary conditions branch per cell. Group cells by kind, and apply
  boundary conditions in a separate pass.
- It covers `xmhd.F90` only, not `xmhd_lag.F90`, `xmhd_2d.F90` or the FE operators.

## 3. Architecture

### 3.1 Device copy inside the native classes

Add one component, `dev`, to `oft_native_vector`, `oft_native_cvector`, `oft_native_matrix`,
`oft_native_cmatrix`, `oft_native_dense_matrix`, `oft_native_dense_cmatrix` and
`oft_native_pattern`. It holds an "enabled" flag, `host_valid` / `device_valid` flags, and the
pointer that kernels use. When it is not enabled, behavior is exactly as today.

Why not subclasses (`oft_gpu_vector`): native types are allocated by name in the factories and
in ThinCurr, matched with exact `TYPE IS` in `lin_alg_utils.F90`, `mugtok_td.F90` and several
tests, and native operations read `%v` of their arguments directly. A subclass would miss the
first two and silently give stale data in the third.

Coherence rules:

| Event | Effect |
|---|---|
| Device kernel reads | Upload first if `device_valid` is false |
| Device kernel writes | `host_valid` becomes false |
| `borrow_local` READ or READWRITE | Download first if `host_valid` is false |
| `release_local` WRITE, READWRITE or ACCUMULATE | `device_valid` becomes false |
| Matrix `add_values`, `zero_rows`, `assemble` | `device_valid` becomes false |
| Native host operation on an enabled object | Sync to host first |

Files that touch `%v` or `%M` directly must call `sync_host` or be converted before offload is
enabled for objects they handle. Offload is opt-in per object.

### 3.2 Kernels

- Device kernels take explicit-shape array arguments and use
  `!$omp target teams distribute parallel do` with `map` clauses on those arguments. If the
  array is already on the device, the map moves nothing; if not, it is copied for that call.
  The same kernel therefore serves Stage 1 (host vectors) and Stage 3 (device vectors).
- Persistent data uses `target enter data` / `target exit data` on plain contiguous arrays.

### 3.3 Backends

New module `src/base/oft_device.F90` plus one C bridge per vendor.

| Backend | Use |
|---|---|
| `none` | Default. CPU code paths, as today. |
| `shadow` | Debugging without a GPU. "Device" data is a second host array and the bridge calls CPU BLAS/LAPACK. Plain OpenMP host fallback shares memory and would hide every missing transfer; this mode exposes them. |
| `nvidia` | cuBLAS, cuSOLVER, cuDSS, optionally cuSPARSE |
| `amd` | rocBLAS, rocSOLVER, optionally rocSPARSE |

Build option `OFT_GPU_BACKEND` (default `none`) with `OFT_GPU_ARCH`. LTO is forced off when it
is `nvidia` or `amd`. At run time, offload is enabled through `oft_env`, with a minimum size
below which work stays on the CPU. Each MPI rank picks a device from its node-local rank.

### 3.4 OpenMP versus library, by area

| Area | Choice | Reason |
|---|---|---|
| Vector operations | OpenMP | Simple loops; keeps data handling uniform |
| CSR SpMV | OpenMP first; vendor SpMV if it is >1.5x faster | Can keep OFT's 2-byte column storage |
| Dense matvec, multi-RHS | Vendor BLAS | Mature and simple to call |
| Dense Cholesky, LU, inverse | Vendor LAPACK | Not worth writing |
| Sparse LU, NVIDIA | cuDSS | Refactorization, FP32/FP64, real and complex |
| Sparse LU, AMD | STRUMPACK or SuperLU_DIST GPU build | rocSOLVER refactorization needs factors computed elsewhere first |
| ILU(0) | Do not port; replace (WP 3.1) | Sequential dependencies |
| HODLR matvec and preconditioner | OpenMP over packed blocks; MAGMA batched only if clearly faster | Avoids a new dependency |
| ACA+ compression | Stay on CPU | Sequential pivoting per block |
| ThinCurr pair integrals | OpenMP | Bespoke arithmetic, very parallel |
| FE assembly, MUG residuals | OpenMP | Bespoke |
| Nonsymmetric eigenproblems | Stay on CPU; use the symmetric form where valid (Q2) | Better algorithm first |

### 3.5 Coding rules for every work package

1. No `target` regions inside type-bound procedures; call a plain-array kernel.
2. Do not map derived types with pointer or allocatable components, and do not use
   `declare mapper`. GCC does not support it in Fortran and NVHPC does not support `mapper()`.
3. No polymorphism, procedure pointers, allocation, I/O or `critical` in device code.
4. Pass vendor libraries explicit-shape arguments inside `target data use_device_addr`.
   Bridges wait for completion before returning.
5. Run `target exit data` before deallocating the host array.
6. Device handles must become null in copies made with `ALLOCATE(..., source=)`.
7. Avoid `intent(out)` arguments that are `private` in device calls: a user reported wrong
   results with nvfortran 26.9 [R1].
8. Follow `AGENTS.md` (uppercase keywords, explicit KIND, Doxygen, ASCII). Never edit
   `src/ext_libs/`.

## 4. Compilers

| Compiler | Role | Notes |
|---|---|---|
| LLVM Flang >= 23 / AMD amdflang | Proposed reference | One front end for NVIDIA and AMD; some device-pointer clauses are listed as partial [R2]. OFT already requires Flang >= 23. |
| NVHPC | Second, NVIDIA | OpenMP 5.0 subset [R3]. OFT has a CMake branch, but does not support it for packages. |
| GCC >= 16 | Third | Broad clause coverage [R4]; needs a build with offload enabled. |

This order is provisional. WP 0.2 tests it, including the untested question of whether
offloading works from the shared library that Python loads (`liboftpy`).

The development Mac has gfortran 16 without offload targets and Flang 23, and no GPU usable by
OpenMP. It can run `none` and `shadow`; real GPU work needs another host.

### 4.1 Hardware

| Host | Use | Limits |
|---|---|---|
| A100, local Linux host | Reference for CPU baselines, GPU correctness and single-GPU timing | 40 or 80 GB, which caps dense ThinCurr cases |
| Newer and multi-GPU NVIDIA, clusters | Scaling, WP 3.4, final benchmarks | Batch access; module versions vary |
| Ryzen AI Max+ 395 (Radeon 8060S, `gfx1151`) | AMD build and correctness only | See below |
| macOS development machine | `none` and `shadow` tests; short before/after benchmark for each CPU PR, so macOS stays fast | No GPU usable by OpenMP |

Oldest hardware supported: NVIDIA Ampere (compute capability 8.0) and AMD MI100 (`gfx908`). Any
Intel support would start at Data Center GPU Max. Do not add workarounds for older devices.

About the AMD APU:

- ROCm 10.2 lists `gfx1151` as supported on Ubuntu 24.04 and 26.04 [R12], with minimum kernel
  versions [R13]. I found no official statement on rocSOLVER, rocSPARSE or OpenMP offload for
  this target, so WP 0.2 must check each one.
- Double precision runs at 1/32 of the single-precision rate, about 0.4 TFLOPS [R14].
  Arithmetic-heavy FP64 work (LU, pair integrals, FE kernels) will look much slower than on an
  Instinct GPU. Memory-bound work (SpMV, vector operations) is less affected.
- CPU and GPU share physical memory. Transfer costs are not representative, and if the runtime
  maps without copying, missing transfers stay hidden. Check coherence with `shadow` and the
  A100, never with this APU alone.
- Do not apply the speedup gates to it, or tune for it. Describe Instinct GPUs as "expected to
  work, untested" until someone runs on one.

## 5. Work packages

Hardware: **H** = any CPU host, **N** = NVIDIA GPU, **A** = AMD GPU.
Size is relative: S, M, L. One work package is one PR unless noted.

"N/A" in the HW column means NVIDIA is required to merge. AMD follows as one pass at the end of
each stage, fixing whatever fails on the APU. Gates apply to the A100 only.

### Stage 0: foundations

| WP | Task | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| 0.1 | Build option, `oft_device` module, `none` and `shadow` backends, bridge interface | `CMakeLists.txt`, `cmake/`, `base/oft_device.F90`, `base/oft_local.F90` | H | M | - |
| 0.2 | Compiler probe: small standalone programs for each construct in 3.2 and 3.5, a vendor BLAS call, and offload from a shared library loaded by Python | `src/utilities/gpu_probe/` | N, A | S | - |
| 0.3 | CPU baselines for the benchmarks in 6.2, with time split by phase. For MUG, use the PR 457 harness (kept on a branch, not on `main`) and also time the real examples on current `main`. | results file only | H | S | - |
| 0.4 | `oft-gpu` agent skill, `gpu` pytest marker, environment notes | `.agents/skills/oft-gpu/`, `src/tests/` | H | S | 0.1 |

**Done when:** a `none` build passes the existing tests unchanged; the probe table is filled in
for at least one NVIDIA compiler; and baselines show the share of time in SpMV, LU factor, LU
solve, residual, Jacobian and vector operations.

### CPU improvements: before Stage 1

| WP | Task (items from section 7) | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| C1 | ThinCurr: Q2, Q3, Q4, Q5 | `thin_wall.F90`, `thin_wall_solvers.F90` | H | M | 0.3 |
| C2 | MUG and Newton: Q1, and Q7 if the baseline confirms it | `deriv_matrices.F90`, `native_solvers.F90`, `xmhd_2d.F90` | H | S | 0.3 |

These are two PRs because `AGENTS.md` asks for one focus per PR. They come after 0.3 so the
improvement can be measured, then the baselines are repeated and used for all GPU gates. WPs 0.1
and 0.2 touch none of these files and can run at the same time.

### Stage 1: limited offload, host-resident vectors

This is the "matvec and LU on the GPU, GMRES on the CPU" step.

| WP | Task | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| 1.1 | `dev` component and coherence rules; CSR SpMV for real and complex | `native_la.F90`, `native_kernels*`, `lin_alg_utils.F90` | H, then N/A | L | 0.1 |
| 1.2 | Dense matvec, single and multi-RHS | `native_la.F90` dense types, bridge | H, then N/A | S | 1.1 |
| 1.3 | Dense Cholesky, LU and inverse; use in ThinCurr direct time-dependent and frequency solvers | `oft_lu.F90`, `thin_wall_solvers.F90` | H, then N/A | M | 1.2 |
| 1.4 | `oft_lusolver` package `cudss`: analysis once per pattern, refactorization on `refactor`, FP32 with refinement, multi-RHS | `oft_lu.F90`, `cudss_bridge.c`, `cmake/FindCUDSS.cmake` | N | M | 0.1 |
| 1.5 | AMD sparse LU: allow GPU builds of STRUMPACK, compare with SuperLU_DIST | `FindOFT_STRUMPACK.cmake`, `build_libs.py`, bridges | A | M | 3.1; only if it picks LU |

Why host vectors are acceptable here *(estimate)*: a product moves 16 bytes per row over the
bus, while an FP64 CSR product with 4-byte columns reads about 12 bytes per nonzero from
memory. With tens of nonzeros per row or more, as in the MUG Jacobians, the product should
still win. Dense products move 16N bytes for 8N^2 bytes of work. Sparse, low-order scalar
matrices will not gain, which is what the size threshold is for.

Limits: stitching stays on the host. Block-Jacobi applies blocks from several threads, so 1.4
must serialize device calls or use one queue per block. ThinCurr's `Lmat` is exposed to Python
by address, so its host copy must stay valid. GPU memory caps the dense cases: L plus the
inverse is 16N^2 bytes, or 40 GB at N = 50,000.

**Gate to continue:** at least 3x over a full CPU socket for the ThinCurr direct time-dependent
run at N >= 20,000, and at least 2x for LU factor plus solve on harris_sheet. If either misses,
profile and report before starting dependent work.

### Stage 2: ThinCurr

| WP | Task | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| 2.1 | Flat quadrature tables and cell arrays; split near and far pairs; holes and junctions in a second pass. No GPU code. | `thin_wall.F90` | H | M | - |
| 2.2 | Offload dense L and cross-inductance assembly | `thin_wall.F90` | N, A | M | 2.1 |
| 2.3 | Pack HODLR blocks by class into flat arrays with offset tables; two-phase matvec without atomics; multi-RHS | `thin_wall_hodlr.F90` | H, then N/A | L | 0.1 |
| 2.4 | Block-Jacobi preconditioner on packed blocks, including `pre_single` | `thin_wall_hodlr.F90` | H, then N/A | M | 2.3 |
| 2.5 | Offload HODLR near and diagonal block assembly | `thin_wall_hodlr.F90` | N, A | M | 2.2, 2.3 |
| 2.6 | Offload magnetic field operators (`tw_compute_Bops`) | `thin_wall.F90` | N, A | S | 2.1 |

Packing in 2.3 may also speed up the CPU path; measure it.

**Gate:** ports example (about 22,000 unknowns) with assembly at least 5x and HODLR matvec at
least 3x over a full CPU socket, with all ThinCurr tests within existing tolerances.

### Stage 3: MUG linear solver on the GPU

This stage addresses most of MUG's run time, and does not depend on Stages 4 and 5.

| WP | Task | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| 3.1 | Study: a replacement for ILU(0) in the MUG smoother. Convergence can be tested on the CPU now. | results file, then a PR | H, then N | M | 0.3 |
| 3.2 | Vector operations on the device, including `mdot` and `maxpy` on contiguous blocks | `native_la.F90`, `native_kernels*` | H, then N/A | M | 1.1 |
| 3.3 | Resident preconditioner: inner GMRES and block-Jacobi with device gather/scatter and the smoother from 3.1 | `native_solvers.F90`, `oft_lu.F90` | N, A | L | 3.1, 3.2 |
| 3.4 | Device pack/unpack in stitching; optional GPU-aware MPI | `oft_scatter.F90`, `oft_stitching.F90` | N, 2+ GPUs (cluster) | L | 3.2 |
| 3.5 | Multigrid transfer operators | `native_solvers.F90`, `fem/` | N, A | M | 3.2 |

With 3.3, an outer iteration moves one vector to the GPU and one back, however many inner
iterations it does. The residual can stay on the CPU at this point.

WP 3.1 compares polynomial or Jacobi smoothing, sparse LU per field in FP64 and FP32, smaller
overlapping blocks, and vendor ILU triangular solves, on Spheromak_tilt and slab_recon. Judge
by estimated GPU solve time, not iteration count. LU may not be viable at p = 3: the PR 457
report needed more than 8 GB and 10 minutes to factor one 86,000-row coupled block with SuperLU.
Per-field blocks are smaller, but check memory first.

3.4 must keep the sorted summation order used where three or more ranks share an entry, so
results stay reproducible.

**Gate:** no full-vector host transfers inside the inner solve, confirmed by transfer counters
in `oft_device`, and at least 2x faster time steps on Spheromak_tilt, one GPU versus a full CPU
socket. If only the solver moves and it is 85-92% of the time, the limit is about 7-12x.

### Stage 4: finite element integration

Builds on `fem_quad_cache` from PR 457.

| WP | Task | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| 4.1 | Merge PR 457, then move the CSR position map and cell-to-DOF tables from `xmhd.F90` into the FE layer so other modules can use them | `xmhd.F90`, `fem_base.F90`, `fem_composite.F90` | H | M | PR 457 |
| 4.2 | Device form of the cache: flat-argument versions of the interpolate, accumulate and evaluate kernels; upload tables once; compare atomics with coloring | `fem_quad_cache.F90` | H, then N/A | M | 0.1, 4.1 |
| 4.3 | Pilot: Lagrange mass and stiffness matrices (`oft_lag_getmop`, `oft_lag_getlop`) on the cache | `lagrange_operators.F90` | H, then N/A | M | 4.2 |
| 4.4 | H1 stiffness and Hcurl mass, curl-curl and helicity operators | `h1_operators.F90`, `hcurl_operators.F90` | N, A | M | 4.3 |

Start with straight tetrahedra, where the geometry is constant per cell. MUG 3D local matrices
are large (about 56, 215 and 645 kB per cell at p = 2, 3, 4), so scatter field blocks directly
instead of storing whole batches.

**Gate:** the pilot is at least 3x faster than a full CPU socket, and matrices match the CPU to
1e-12 relative.

### Stage 5: MUG physics

| WP | Task | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| 5.1 | 3D residual: settings structure, tabulated `res_profile`, precomputed shaping factors, then offload `xmhd_resid_qp` and its cell loop | `xmhd.F90` | H, then N/A | L | 4.2 |
| 5.2 | Fully resident matrix-free Newton-Krylov | `deriv_matrices.F90`, `native_solvers.F90` | N, A | M | 3.3, 5.1 |
| 5.3 | 3D Jacobian: offload `xmhd_jac_qp`, batched products and scatter | `xmhd.F90` | N, A | L | 5.1 |
| 5.4 | Port `xmhd_lag` to the cache on the CPU, then offload it | `xmhd_lag.F90` | H, then N/A | L | 5.3 |
| 5.5 | 2D residual and Jacobian (needs a 2D version of the cache) | `xmhd_2d.F90` | H, then N/A | L | 4.2 |

`xmhd.F90` goes first because PR 457 has already separated its physics from its loops and has
direct comparison tests. Once Stage 3 is done, the residual becomes the largest remaining CPU
part of a matrix-free step, and its transfers sit in every outer iteration. Each package has a
CPU-only refactoring PR, then an offload PR. Unsupported physics options must fall back to the
CPU path, never be ignored.

**Gate:** Spheromak_heating at least 3x faster end to end, one GPU versus a full CPU socket.

### Not planned now

TokaMaker, Marklin, mugtok physics, ACA+ compression, field-line tracing, ARPACK, and
multi-GPU ThinCurr.

### Order and parallel work

```
0.3 -> C1, C2 -> repeat 0.3          CPU improvements, before Stage 1
0.1 -> 1.1 -> 1.2 -> 1.3            ThinCurr direct (after C1)
  |     \---> 3.2 -> 3.3            MUG solver (3.3 also needs 3.1)
  |            \---> 3.4, 3.5
  |--> 1.4 (NVIDIA)                 sparse LU; used by 3.3 if 3.1 picks LU
  |    1.5 (AMD)                    only if 3.1 picks LU
  \--> 2.3 -> 2.4                   ThinCurr HODLR
0.3 -> 3.1                          smoother study, CPU only at first
2.1 -> 2.2, 2.6                     (2.5 needs 2.2 and 2.3)
PR 457 -> 4.1 -> 4.2 -> 4.3 -> 4.4  FE operators (4.2 also needs 0.1)
                  \---> 5.1 -> 5.3 -> 5.4
                  |      \---> 5.2  (also needs 3.3)
                  \---> 5.5
```

After 0.1, up to four agents can work without touching the same files: 1.1 (`native_la`), 1.4
(`oft_lu`), 2.1 (`thin_wall`) and 4.1 (`xmhd`, FE layer, once PR 457 is merged). 3.1 needs no
source changes at first and can start after 0.3. 1.3 follows 1.4 because both edit `oft_lu.F90`;
2.3 can run beside 2.1.

## 6. Testing

### 6.1 Correctness

Every work package must pass:

1. The full test suite with backend `none`.
2. Relevant tests with `shadow`, which can run on any host.
3. Relevant tests on the GPU with `OMP_TARGET_OFFLOAD=MANDATORY`, so that a silent fallback to
   the CPU fails instead of passing.
4. New tests that compare device and host results, and mix host and device access in different
   orders.

| Area | Existing tests |
|---|---|
| Vectors, matrices | `lin_alg/test_native_la`, `test_native_bjacobi`, `test_native_schwarz`, `test_nksolver` |
| LU | `lin_alg/test_solver_xml`, `test_strumpack` |
| FE | `src/tests/fem/*`; from PR 457: `test_fem_qcache` |
| ThinCurr | `test_{eig,td,fr}_{plate,cyl,torus,passive}`, `test_{eig,td,fr}_aca`, `test_thin_wall_kernels` |
| MUG | alfven, sound, hall, gyro, visc, taylor_green_2d, rt_2d, `test_jacobian_2d`; from PR 457: `test_MUG_qcache` |

Trap: the ThinCurr harness always passes `cache_file='Lmat.save'`, so a GPU assembly test can
silently load a CPU-built matrix. Delete that file first. Set `OMP_NUM_THREADS` to 1 or 2 for
regression tests, as `AGENTS.md` requires.

Device sums are not bitwise reproducible. Compare with tolerances; do not loosen an existing
tolerance without maintainer approval.

### 6.2 Benchmarks

Regression meshes are too small to show a speedup. Use ThinCurr **ports** and **REGCOIL**, and
MUG **harris_sheet**, **gyro_gravitational**, **rayleigh_taylor_2d**, **Spheromak_tilt** and
**Spheromak_heating**. Compare one GPU with all cores of one CPU socket, using the best CPU
settings.

### 6.3 Instructions for agents on other hosts

1. Read `AGENTS.md`, this plan, and the `oft-build` and `oft-test` skills.
2. Take one work package. Branch from `main`, or from the branch it depends on.
3. Ask the maintainer which build tree and Python environment to use; do not guess.
4. Touch only the listed files. If the design does not fit, stop and report.
5. Record in the PR: compiler, driver and library versions; GPU and CPU model; exact commands;
   test results including failures; timings; and bytes transferred. Leave out host names and
   account details.
6. Report a missed gate as a result. Do not tune the benchmark to pass it.

A package marked "H, then N/A" can be written and reviewed on a CPU host with `shadow`, but
does not merge until it passes on the A100 or a newer NVIDIA GPU. An AMD run is not required to
merge.

There is no GPU CI. Until there is, add a CPU leg that builds and tests `shadow`, and run GPU
tests by hand before merging.

## 7. CPU improvements worth doing regardless

| Item | Change | Basis |
|---|---|---|
| Q1 | Do not re-evaluate `f(u0)` in `mf_mat_update` when Newton just computed it | Inferred; saves one residual per Newton iteration |
| Q2 | Use a symmetric generalized eigensolver in place of inverse plus DGEEV in ThinCurr direct eigenvalues, and drop the unused left eigenvectors | Read in source |
| Q3 | Solve with LU factors instead of forming the inverse in the direct frequency solver | Read in source |
| Q4 | Use the faster kernel in `tw_compute_Lmat_MF_exp` | About 10x per pair, inferred from notebook logs |
| Q5 | Use the multi-vector HODLR product in model reduction | Read in source |
| Q6 | Remove the global `critical` in the 3D MUG residual scatter | Done for `xmhd.F90` by PR 457; `xmhd_lag.F90` remains (WP 5.4) |
| Q7 | Check whether `xmhd_2d` repeats symbolic factorization every step via `pre%update(.TRUE.)` | Needs a profile |
| Q8 | PR 457 (its own PR, before Stage 4) | Measured there: Jacobian builds 2.7-7.3x and residual 1.4-4.0x faster at 4 threads |

## 8. Risks

| Risk | Response |
|---|---|
| Fortran offload compiler defects | Probe first (0.2); simple constructs only (3.5); two compilers per GPU vendor where possible |
| Offload fails from `liboftpy` | Tested in 0.2. Fallback: keep vendor-library work, which does not rely on OpenMP device code |
| Stale data bugs | `shadow` backend, mixed-access tests, opt-in per object |
| No good GPU replacement for ILU in MUG | Study early and on the CPU (3.1); if none works, reconsider Stage 3 before building it |
| Measured MUG shares do not match production runs | WP 0.3 times the real examples; if the residual share is large, start 5.1 earlier |
| PR 457 changes in review or lands late | Stages 0-3 do not depend on it |
| GPU memory limits | Check free memory before allocating; clear error or CPU fallback |
| Several MPI ranks sharing one GPU | Document one rank per GPU as the starting configuration |
| AMD sparse LU is weaker | 1.5 is separate and does not block NVIDIA work |
| AMD performance cannot be judged on the APU | Claim correctness only; seek Instinct access before tuning |

## 9. Decisions

Settled by the maintainer:

| # | Decision |
|---|---|
| D1 | NVIDIA first, on a local A100, with newer and multi-GPU systems on clusters. AMD on a Ryzen AI Max+ 395 for initial implementation. Nothing older than the A100 generation, for any vendor. |
| D5 | CPU improvements go in separately, before the GPU work. Benchmarks run on Linux; macOS is checked for regressions. |
| D7 | PR 457 merges before Stage 4. Its harness may stay out of `main` but will be available on a branch. Record the branch name here: _to be added_. |

Still open; the recommendation applies unless changed:

| # | Question | Recommendation |
|---|---|---|
| D2 | Device copy inside the native classes, or subclasses? | Inside the native classes |
| D3 | Does ThinCurr or MUG lead? | ThinCurr direct (1.1-1.3) and `cudss` (1.4) in parallel |
| D4 | May the MUG examples change smoother if WP 3.1 finds a better one? | Yes, as an option; keep ILU as the default |
| D6 | Are the gate values acceptable? | Use as written, revise after baselines |

## 10. Sources

Vendor documentation, read December 2026. Recheck versions when starting a package.

- [R1] nvfortran wrong-results report: https://forums.developer.nvidia.com/t/nvfortran-26-9-wrong-results-with-private-intent-out-argument-to-declare-target-callee-in-target-teams-loop/384771
- [R2] Flang OpenMP support: https://flang.llvm.org/docs/OpenMPSupport.html
- [R3] NVHPC user guide: https://docs.nvidia.com/hpc-sdk/compilers/hpc-compilers-user-guide/
- [R4] GCC OpenMP status: https://gcc.gnu.org/onlinedocs/libgomp/OpenMP-Implementation-Status.html
- [R5] cuDSS: https://docs.nvidia.com/cuda/cudss/latest/advanced_features.html
- [R6] rocSOLVER refactorization: https://rocm.docs.amd.com/projects/rocSOLVER/en/latest/reference/refact.html
- [R7] hipfort with OpenMP offload: https://rocm.docs.amd.com/projects/hipfort/en/latest/how-to/openmp-offload.html
- [R8] STRUMPACK GPU support: https://portal.nersc.gov/project/sparse/strumpack/master/GPU_Support.html
- [R9] SuperLU_DIST releases: https://github.com/xiaoyeli/superlu_dist/releases
- [R10] MAGMA: https://icl.utk.edu/magma/
- [R11] PR 457: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/457 (reports: `benchmarks/xmhd_qcache/RESULTS.md` at `c466aae4`; phase reports on the fork branches `claude/xmhd-qcache-phase0` to `phase4`)
- [R12] ROCm compatibility matrix: https://rocm.docs.amd.com/en/latest/compatibility/compatibility-matrix.html
- [R13] ROCm on Strix Halo: https://rocm.docs.amd.com/en/latest/how-to/system-optimization/strixhalo.html
- [R14] Radeon 8060S specifications (third party): https://techpowerup.com/gpu-specs/radeon-8060s.c4270

[R11]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/457
