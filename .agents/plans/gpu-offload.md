# GPU offload plan for OFT

Status, 29 December 2026: **The Stage 1 gates are met, and the MUG linear solver (WPs 3.2 and 3.3) works on one
GPU.** On the A100, 3D MUG time steps are 2 to 8 times faster than with ILU on 32 cores at the same `lin_tol` of 1e-10
(end of Stage 3), and ThinCurr's direct time-dependent solver is 11.6 times faster (end of Stage 1). The CPU
improvements, the fixes and the groundwork are merged. The GPU work is on the fork branch `claude/gpu-stage1`, which is
up to date with `main` (`d807c84b9`) and goes to `main` in five PRs (end of section 5). Surveyed at commit `c6cae5d5`;
line numbers refer to that commit.

| PR | Content | State |
|---|---|---|
| [557][R17] | Correct the SuperLU ILUTP iteration counts in two tests, and run them in CI | Merged |
| [558][R18] | WP 0.5: CPU tests pass with NVHPC | Merged |
| [560][R19] | C1: ThinCurr Q2, Q3 and Q5 | Merged |
| [561][R20] | C2: MUG Q1 and Q7 | Merged |
| [562][R21] | WP 0.1: `oft_device` module, `none` and `shadow` backends | Merged |
| [563][R22] | CPU build fixes for amdflang, and single-precision SuperLU checks | Merged |
| [564][R23] | Outward normals of the boundary mesh | Merged |
| [565][R24] | Leak of LU factors after a full update with periodic grids | Merged |
| [566][R25] | Linear tolerance of the matrix-free sound wave tests | Merged |
| [567][R26] | TokaMaker: time-dependent and stability solves without a plasma | Merged |
| [568][R27] | CI builds with the NVIDIA and AMD compilers (CPU only) | Merged |
| [549][R16] | Threaded assembly without `ordered` regions (Q9) | Draft, conflicts with `main` |
| [457][R11] | Quadrature cache for `xmhd.F90` (Q8) | Open, conflicts with `main` |

The survey was done by reading source and vendor documentation. It has since been revised using
the measurements in [the Stage 0 results][R15] (32 cores of one CPU socket, one A100).
Statements marked *(estimate)* or *(inferred)* have not been measured.

## 1. Recommendations

1. **Use OpenMP target offload for OFT's own loops, and vendor libraries for dense
   factorization, sparse LU and batched dense products.** Call the libraries through small C
   bridges, as `src/lin_alg/strumpack_bridge.cxx` and `superlu_bridge.c` do now. This avoids
   per-compiler Fortran module files (hipfort, cudafor).
2. **Keep the device copy inside `oft_native_vector` / `oft_native_matrix`** instead of adding
   GPU subclasses (reasons in 3.1). GMRES, CG and the Newton solver then need no changes.
3. **Start with ThinCurr's dense direct solvers and the sparse LU package.** Both do a lot of
   work per byte moved, so they gain even when every vector starts and ends on the host.
4. **For MUG, move the preconditioner first, then the 3D residual.** In the 3D examples with ILU, the
   linear solve takes 60-86% of a time step. One full LU block on the GPU (D14) removes most of that
   and makes whole steps 2 to 8 times faster (end of Stage 3). What is left is mostly the residual on
   the CPU, so WPs 4.1, 4.2 and 5.1 come next for MUG. ILU stays on the CPU. **Build Stages 4 and 5
   on [PR 457][R11]**, which already restructures the 3D residual and Jacobian into GPU-shaped
   kernels.
5. **Target NVIDIA first, on an A100, and AMD second.** NVIDIA has the only sparse LU found
   (cuDSS) with a documented fixed-pattern refactorization that needs no CPU-computed factors.
   AMD work aims at correct results on the available consumer APU; its speed there says little
   about data-center GPUs (section 4.1).
6. **Land the CPU improvements in section 7 first**, in their own PRs. They help every user, and
   GPU speedups are then measured against the improved CPU code. The largest gain comes from
   [PR 549][R16], which makes the 2D MUG assembly loops run in parallel (Q9): 2D steps are 4-15x
   faster on 32 threads. Merge it before repeating the baselines (section 2.5).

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
| CI | GCC, Intel and macOS only. No GPU runner. CPU jobs with NVHPC and amdflang pass in trials, but are not in a PR yet (6.4). |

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

Measured 3D time steps [R15], on 32 cores of one socket ("ranks x threads"):

| Case | Setup | Step [s] | Solve | Residual | Jacobian + ILU factor |
|---|---|---|---|---|---|
| Spheromak_tilt, p = 2 | 1 x 32 | 1.76 | 78% | 19% | 2.7% |
| | 32 x 1 | 0.75 | 64% | 34% | 1.0% |
| slab_recon, p = 2 | 1 x 32 | 1.18 | 71% | 25% | 3.3% |
| | 32 x 1 | 0.64 | 60% | 36% | 2.8% |
| Spheromak_heating, p = 3 | 1 x 32 | 16.2 | 86% | 14% | under 1% |
| | 32 x 1 | 7.7 | 75% | 26% | under 1% |

"Solve" is matvec, ILU solve and vector operations. 32 MPI ranks are about twice as fast as 32
threads: with one process each per-field ILU block is solved by one thread, and the others wait
for the largest block. The PR 457 harness gives a smaller residual share (5-8%) because its
serial ILU and p-multigrid make the solve more expensive; do not use it to judge the examples.

Measured 2D time steps [R15]:

| Case | Setup | Step [s] | Residual + Jacobian | LU, all phases | Matvec |
|---|---|---|---|---|---|
| harris_sheet | 1 x 1 | 18.5 | 64% | 22% | 12% |
| | 1 x 32 | 19.5 | 95% | about 4% | 1% |
| | 32 x 1 | 1.32 | 52% | 16% | 25% |
| rayleigh_taylor_2d | 1 x 1 | 3.96 | 61% | 35% | 3% |
| | 1 x 32 | 6.60 | 77% | 23% | 0.3% |
| | 32 x 1 | 3.42 | 21% | 39% | 32% |

The 2D residual and Jacobian loops use `!$omp do ordered` without a schedule, so threads wait for
each other and more threads do not help (Q9). PR 549 fixes this. LU then takes 88% of a
rayleigh_taylor_2d step on 32 threads, which strengthens the case for WP 1.4 (section 2.5).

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
| `run_bench.py` and reports, removed from the head but kept on the branch `claude/xmhd-qcache-harness` (D7) | MUG baselines for WP 0.3 |

Still to do before those kernels can run on a GPU:

- They take `oft_fem_qcache`, a type with pointer components, and assign local pointers. Rule 2
  in 3.5 needs flat array arguments.
- Physics settings are module variables, and `res_profile` and the shaping functions are
  procedure pointers. Collect the settings in one structure, tabulate the profile, and
  precompute shaping factors per quadrature point.
- The scatter skips atomics for cells inside a CPU thread partition. That is only valid for CPU
  threads; on a GPU every cell needs atomics or a coloring.
- `xmhd_lag_rop` and the other `threadprivate` pointers are still there. They slow the NVHPC build down (end of Stage 3) and
  must not be visible to GPU kernels (rule 9 in 3.5).
- `dgemm` is called inside the cell loop. Batch over cells or use explicit loops.
- Orientation handling and boundary conditions branch per cell. Group cells by kind, and apply
  boundary conditions in a separate pass.
- It covers `xmhd.F90` only, not `xmhd_lag.F90`, `xmhd_2d.F90` or the FE operators.

### 2.5 What PR 549 provides

[PR 549][R16] ("Deterministic threaded assembly and reductions without OpenMP ordered regions",
head `bbb35752`) is an open draft. It gives the same results for any number of threads and removes
the `ordered` regions, including the three in `xmhd_2d.F90` (Q9). Cells are grouped into blocks
of 8-32, the blocks are colored so that blocks of one color share no vertex, and threads take
blocks of one color at a time with plain adds.

| It changes | Effect here |
|---|---|
| Residual and Jacobian loops in `xmhd.F90`, `xmhd_lag.F90`, `xmhd_2d.F90`; `mugtok_td.F90`; FE operators | Covers Q9 and the rest of Q6. Do not write a second fix. Changes threaded MUG timings, so repeat those baselines. |
| `thin_wall.F90`, `thin_wall_hodlr.F90` | Same files as C3 and Stage 2. The HODLR product gets 4-12% slower. |
| Dot products and norms in `native_kernels*`, plus `oft_stitching.F90` | Same files as WPs 1.1, 3.2 and 3.4 |
| `oft_asm_plan`: cached block coloring for each mesh | A conflict-free coloring to try in WP 4.2. Cells within a block still run in order, so a GPU gets one thread per block unless they use atomics. |

It conflicts with `main` at `7e5c11db` in `grad_shaf_td.F90`, with PR 457 in `xmhd.F90` and
`fem_composite.F90`, and with PR 558 in `blag_operators.F90`, `hcurl_grad_operators.F90` and
`grad_shaf.F90`. PRs 560 and 561 add no conflicts.

Measured against its merge base on the baseline host (step time, medians of 3):

| Case | Setup | Merge base [s] | PR 549 [s] | Speedup over 1 thread with PR 549 |
|---|---|---|---|---|
| rayleigh_taylor_2d | 1 x 32 | 6.61 | 1.53 | 2.6x (was 0.6x) |
| | 32 x 1 | 3.23 | 3.14, noisy | 1.3x |
| harris_sheet | 1 x 32 | 19.6 | 1.33 | 11.9x (was 0.8x) |
| | 32 x 1 | 1.33 | 1.36 | 11.6x |
| Spheromak_tilt | 1 x 32 | 1.73 | 1.81 | 6.9x (was 7.3x) |
| | 32 x 1 | 0.755 | 0.751 | 16.5x |

- From 1 to 32 threads the 2D residual gets 15-21x faster and the 2D Jacobian about 20x.
- Costs: 5% on Spheromak_tilt with 32 threads, and 4-12% on the HODLR product (1-2% on whole HODLR
  runs with 8 and 32 threads). Dense ThinCurr assembly gets 3-7% faster.
- The existing MUG and ThinCurr tests pass, without the slow ones. Its new tests of identical results
  across thread counts need a single-threaded OpenBLAS. Four of them fail with an OpenMP build of
  OpenBLAS (`--oblas_threads`), and pass with a single-threaded one, as used in CI.

**Build 2D MUG and all assembly-loop work on PR 549.** ILU, LU and dense solver work does not need to
wait for it. Before starting a package on the files above, check whether it is merged. If not, ask
the maintainer whether to wait or build on its branch.

Its guarantee of identical results applies to CPU code. GPU results are compared with tolerances
(6.1), and a build with backend `none` must keep the guarantee once it is on `main`.

## 3. Architecture

### 3.1 The native classes own and track their device copies

Each native vector, matrix and pattern records which of its copies is current, and **each of its
API functions keeps that record up to date**. Solvers, FE code and wrappers never call `oft_dev_*`
and never need to know where the data is. Matrices already do this for their full local values:
every function that changes `M` resets `full_current`.

`map` clauses alone are not enough: they copy nothing for an array that is already on the device, even
if the host values changed. Some code must know when `target update` is needed, and only the object that
owns the data sees every change.

The record is a private `oft_dev_array` component for each array that lives on the device (`v`; `M`,
and `Mfull`; `kr` and `lc` of the pattern; `Md` is never used), in `oft_native_vector`, `oft_native_cvector`,
`oft_native_matrix`, `oft_native_cmatrix`, the two dense matrix types and `oft_native_pattern`. When
offload is not enabled for an object, behavior is exactly as today.

Why not subclasses (`oft_gpu_vector`): native types are allocated by name in the factories and
in ThinCurr, matched with exact `TYPE IS` in `lin_alg_utils.F90`, `mugtok_td.F90` and several
tests, and native operations read `%v` of their arguments directly. A subclass would miss the
first two and silently give stale data in the third.

**Vectors.** "Current" means on the side where the function runs: the host, or the device once its
kernel is ported.

| Function | Make current first | Then stale |
|---|---|---|
| `set` (whole vector, not random), `copy`, `restore_local` (whole vector, no `add`) | Arguments only; all of `v` is replaced | Other copy |
| `set` of one block, `restore_local` of one block or with `add`, `restore_slice` | `v` | Other copy |
| `add`, `mult`, `scale`, `maxpy` | `v` and arguments | Other copy of `v` |
| `dot`, `mdot`, `norm`, `sum` | `v` and arguments | Nothing |
| `get_local`, `get_slice` | `v` on the host | Nothing |
| `stitch` | `v` on the host until WP 3.4 | Device copy, if values changed |
| `borrow_local` READ or READWRITE, or WRITE of one block | `v` on the host | Nothing yet |
| `borrow_local` WRITE of the whole vector | Nothing | Nothing yet |
| `release_local` WRITE or READWRITE | - | Device copy |
| `release_local` ACCUMULATE with `sync` | `v` on the host | Device copy |
| `delete` | - | Remove the device copy before deallocating `v` |

Arguments of native functions all pass through `native_get_rvals`, `native_get_cvals` and the
`native_get_vals` interface, so they can be made current there. Results of `apply` and `applyt` are
finished by `native_put_vals`, which marks the device copy stale if the host wrote them.

**Matrices.** Device kernels only read matrices until WP 5.5, so the host copy is always current.

| Function | Effect |
|---|---|
| `apply`, `applyt` on the device | Upload the values if stale, and the pattern once |
| `set_values`, `add_values`, `atomic_add_values`, `zero`, `zero_rows`, `zero_cols`, and `update_slice` of a submatrix | Device values are stale |
| Rebuilding `Mfull` | Its device copy is stale |
| `delete` | Remove the device copy first |

- `add_values` and `atomic_add_values` are called by many threads at once, so the `oft_dev_*` calls are
  thread-safe, and `oft_dev_host_changed` returns at once if the device copy is already stale.
- A pattern never changes, so it is uploaded once, by the pattern itself.

**Code that uses `%v`, `%M`, `%Md` or `%Mfull` directly** bypasses this. Every such use is listed in
3.6, with the ones that move to an API and the ones that stay and update the record themselves.
Offload stays opt-in per object, and is only enabled for an object once all code that uses it has
been converted.

### 3.2 Kernels

- Device kernels take explicit-shape array arguments and use
  `!$omp target teams distribute parallel do` with `map` clauses on those arguments. If the
  array is already on the device, the map moves nothing; if not, it is copied for that call.
  The same kernel therefore serves Stage 1 (host vectors) and Stage 3 (device vectors).
- Persistent data uses `target enter data`, `target update` and `target exit data` on plain contiguous
  arrays, all issued in `oft_device.F90` for the type that owns the array.
- Temporary arrays, and kernels whose vectors stay on the host, need only `map` clauses.
- `target` directives are only compiled for backends with OpenMP offload (`OFT_GPU_OFFLOAD`); `shadow`
  uses a plain `parallel do`. With GCC 16.2 on macOS, `target` regions that run on the CPU hang at random.

### 3.3 Backends

Module `src/base/oft_device.F90`, plus one C bridge per vendor for libraries only. Device memory is
managed with the same OpenMP directives for both vendors. The C memory functions in
`oft_device_bridge.h` exist only for `shadow`, which has no OpenMP offload.

| Backend | Use |
|---|---|
| `none` | Default. CPU code paths, as today. |
| `shadow` | Debugging without a GPU. "Device" data is a second host array and the bridge calls CPU BLAS/LAPACK. Plain OpenMP host fallback shares memory and would hide every missing transfer; this mode exposes them. |
| `nvidia` | cuBLAS, cuSOLVER, cuSPARSE, cuDSS |
| `amd` | rocBLAS, rocSOLVER, rocSPARSE |

Build option `OFT_GPU_BACKEND` (default `none`) with `OFT_GPU_ARCH`. Configuration stops with a
clear error if `nvidia` is used without NVHPC or `amd` without amdflang. LTO is forced off for
both. At run time, offload is enabled through `oft_env`, with a minimum size below which work
stays on the CPU. Each MPI rank picks a device from its node-local rank.

WP 0.1 provides `none` and `shadow`. Limits of the module that later packages must handle:

- Device arrays are 1-D, of kind `i4`, `r8` or `c8`. Matrices with 2-byte columns or `r4` values need
  more types.
- A host array has one device array. Shared data, such as a sparsity pattern, must own it.
- Bring shared arrays up to date before a parallel region starts.
- The object that holds a device array must keep its address. A copy made with `source=` is
  recognized by its new address and starts without device data.
- With OpenMP offload backends, `dev_kernel_ptr` must return the host address, which `map` translates.
  Only `shadow` needs a separate device address.
- The Python `OFT_env` cannot turn offload on yet.

`shadow` finds missing transfers but does not run the `map` and `target update` statements themselves.
Runs on a real GPU check those. To make mistakes visible there, filling stale copies with NaN moves
from the C code of `shadow` to `oft_device.F90`, as a debug option for every backend.

LLVM can also offload to the host CPU on Linux with separate memory, but this cannot replace `shadow`
now. Tested with ROCm 10.2.0 (LLVM 24.0.0git, `-fopenmp-targets=x86_64-unknown-linux-gnu`):

- C kernels and Fortran data statements work, with separate copies. Fortran kernels do not link
  (`__kmpc_target_init` undefined), because flang generates GPU-style kernels for the CPU.
- With kernels in C, missing updates and wrong map directions gave wrong results, or NaN with the fill.
  Host pointers used in device code were not reliably caught, and neither was a missing `enter data`.
- It is not available on macOS or with GCC. Try it again when flang can link such kernels.

### 3.4 OpenMP versus library, by area

| Area | Choice | Reason |
|---|---|---|
| Vector operations | OpenMP | OFT merges several updates or dot products into one pass and skips values owned by other processes, which vendor BLAS does not do |
| CSR SpMV | Vendor library (cuSPARSE, rocSPARSE), unless the OpenMP kernel is faster on OFT's own matrices (D15) | Tuned for uneven rows; the OpenMP kernel is kept as a check and a fallback |
| Dense matvec, multi-RHS | Vendor BLAS | Mature and simple to call |
| Dense Cholesky, LU, inverse | Vendor LAPACK | Not worth writing |
| Sparse LU, NVIDIA | cuDSS | Refactorization, FP32/FP64, real and complex |
| Sparse LU, AMD | Open: STRUMPACK, SuperLU_DIST 9.4 or rocSOLVER refactorization, to be timed on AMD (1.5, D16). On the A100, both libraries were slower than PARDISO on the CPU | Both support NVIDIA and AMD. SuperLU_DIST can also solve on the GPU; STRUMPACK can only with MAGMA. rocSOLVER refactorization needs factors computed elsewhere first, eg. by UMFPACK |
| ILU(0) | Stays on the CPU; GPU blocks use full LU (D14) | Sequential dependencies |
| HODLR matvec and preconditioner | OpenMP over packed blocks; MAGMA batched only if clearly faster | Avoids a new dependency |
| ACA+ compression | Stay on CPU | Sequential pivoting per block |
| ThinCurr pair integrals | OpenMP | Bespoke arithmetic, very parallel |
| FE assembly, MUG residuals | OpenMP | Bespoke |
| Nonsymmetric eigenproblems | Stay on CPU; use the symmetric form where valid (Q2) | Better algorithm first |

### 3.5 Coding rules for every work package

1. No `target` regions inside type-bound procedures; call a plain-array kernel.
2. Do not map derived types with pointer or allocatable components, and do not use
   `declare mapper`. NVHPC does not support it.
3. No polymorphism, procedure pointers, allocation, I/O or `critical` in device code.
4. Pass vendor libraries explicit-shape arguments inside `target data use_device_addr`.
   Do not use `has_device_addr`; NVHPC does not support it.
   Bridges wait for completion before returning.
5. Run `target exit data` before deallocating the host array.
6. Device handles must become null in copies made with `ALLOCATE(..., source=)`.
7. Do not use `teams loop`. With nvfortran 26.5 and 26.9 it gives wrong results for private
   `INTENT(out)` arguments [R1]; `target teams distribute parallel do` does not [R15].
   Do not call `omp_get_device_num()` in a target region (it aborts in 26.9) or name a function
   `on_device` (nvfortran replaces it with its own).
   Do not use array reductions, of fixed or run-time size. amdflang rejects the second and gives wrong
   results for the first, without an error (section 4). Use several scalar reductions in one
   kernel, or one kernel per vector.
8. Do not let a kernel fall back to the CPU inside a CPU parallel region; choose the CPU code path
   before the kernel is reached. AMD's OpenMP runtime can crash there (section 4).
9. Put kernels in modules that use only `oft_local`. nvfortran does not compile a `target` region if a
   `threadprivate` variable is visible in its scope, even if it is not used there (TPR #31776, seen with
   26.5, 26.9 and 26.11). `oft_base` and the FE and physics modules have such variables. They also cost time in CPU
   code: nvfortran looks up all visible ones on entry to each procedure (end of Stage 3).
10. Give complex scalars that a kernel reads `map(to: a)`. As `firstprivate`, the default, their value is
   wrong on the device with the same nvfortran versions, usually without an error.
11. Follow `AGENTS.md` (uppercase keywords, explicit KIND, Doxygen, ASCII). Never edit
   `src/ext_libs/`.

### 3.6 Direct access to native storage

Complete list for `main` at `7e5c11db`, outside `native_la.F90`. It was checked with the compiler: with
`v`, `M`, `Md` and `Mfull` made `PRIVATE` in a scratch copy, gfortran reports every use. Repeat that
check at the end of WP 1.1a. There are no direct uses in `fem/`, `taylor.F90`, `xmhd*.F90`,
`grad_shaf*.F90`, `oft_arpack.F90` or `solver_utils.F90`; `%M` there is a pointer to a matrix object.

**New functions** (WP 1.1a):

| Function | On | Purpose |
|---|---|---|
| `borrow_vals(vals,mode[,full])`, `release_vals(vals,mode)` | CSR and dense matrices, real and complex | Same contract as `borrow_local`: a pointer, no copy. Borrowing makes the host current; releasing after a write resets `full_current` and marks device values stale. `full=.TRUE.` gives `Mfull`, updated if needed, read only |
| `sync_host()`, `host_changed()` | Vectors and matrices | For the direct uses that stay. `host_changed` also resets `full_current` |
| `borrow_device(vals,mode[,full])`, `release_device(vals,mode)` | Vectors and matrices | The same for device kernels. The first call creates the device copy, so objects never used on the device behave as before |
| `native_pattern_borrow_device(pattern,kr,lc)` | Patterns | `kr` and `lc` for device kernels, uploaded once |
| `native_vector_setup_local(vec,n,seam)` | `oft_native_vector` | Creates or resizes a stand-alone local vector and removes an old device copy first |

**Moves to an API:**

| Where | What it does now | Change |
|---|---|---|
| `oft_lu.F90`: `lu_get_values` | Points at `M` or `Mfull` to factor | `borrow_vals` READ, with `full` for `Mfull` |
| `oft_lu.F90`: `lu_dist_update`, MKL ILU solve | Reads `M` | `borrow_vals` READ. `A` must become `INTENT(inout)` in `lu_dist_update` |
| `native_solvers.F90`: `dense_cbjprecond_setup` | Reads a dense complex `M` | `borrow_vals` READ |
| `lin_alg_utils.F90`: `combine_native` (real and complex) | Fills `M` from the sub-matrices | READ for sources, WRITE for the result. It does not reset `full_current` today; harmless only because every caller combines into a new matrix |
| `mugtok_td.F90`: five copies of one loop | Reads rows of `M` and adds them to another matrix | One helper that copies a block, with `borrow_vals` READ |
| `thin_wall_solvers.F90`: `Rmat%M` in the direct eigenvalue, frequency and time-dependent solvers, and the hash for `pre_neigs` | Reads `M` | `borrow_vals` READ |
| `thin_wall_solvers.F90`: `Minv%M`, `dense_Fmat%M` | Fills, factors and applies local dense matrices | `borrow_vals` WRITE to fill; factor and solve through WP 1.3. PR 560 changes these lines, so convert after it merges |
| `thin_wall_hodlr.F90`: `Rmat%M` in both preconditioners and the coarse space (5 places) | Reads `M` | `borrow_vals` READ |
| `thin_wall.F90`: `tw_junction_reduce_sparse` | Reads `Rexp%M` | `borrow_vals` READ |
| `thin_wall.F90`: `tw_rst_save` | Reads the last entries of `v` | `borrow_local` READ |
| `thin_wall.F90` (`Uloc`, `Uloc_pts`), `thincurr_f.F90` (`Uloc`), `native_solvers.F90` (`bjprecond_local_vec`) | Allocate `v` and set up a vector by hand | `native_vector_setup_local` |
| `thin_wall_solvers.F90` (`fmat`, `Lmat_dense`), `thincurr_f.F90` (`Lmat_dense`) | Three temporary dense matrices that point at `Lmat` | One dense matrix kept by `tw_type`. Otherwise each call would upload L again |
| `thincurr_f.F90`: `thincurr_Rmat` | Gives the address of `Rmat%M` to Python, which copies it | `borrow_vals` READ before taking the address |

**Stays direct and updates the record:**

| Where | Why | Record |
|---|---|---|
| `native_overlap_update` (additive Schwarz sub-matrix) | Gathers `amat%M` from the parent's `Mfull` through MPI and scatter plans; stays on the host, as WP 3.3 uses one block without overlap | Get the parent's values with `borrow_vals` READ and `full`. After writing: `amat%host_changed()`, in place of the `full_current` reset there now |
| `submatrix_update_slice` (block-Jacobi sub-matrix; in `native_la.F90`) | Same, from one process | Same |
| `bjprecond_apply`, `schwarz_apply` and the block-Jacobi mode with cell overlap: `ulocs`, `glocs`, `usub`, `gsub`, `usol` | Gather and scatter plans work on plain arrays, by several threads at once; stay on the host. With one block, WP 3.3 uses native vectors on the GPU instead | After a gather: `host_changed()` on that vector. Before a scatter back: `sync_host()`. `ulocs(i)` and `glocs(i)` belong to one thread; `usub`, `gsub` and `usol` are shared, so do it outside the parallel loop |
| `jblock_precond_apply` (Jacobi smoother) | Each kernel updates several vectors in one pass | `sync_host()` on `D`, `g`, `u`, `p` and `q` before each kernel that reads them, `host_changed()` on `u`, `g` and `p` after each one that writes them. It must be done per kernel, because `apply` and the boundary conditions in between may run on the device |
| `xmhd_jac_add_native` (PR 457) | Adds to `Jac%M` from many threads at precomputed positions; an API call per cell would undo its speedup | `Jac%sync_host()` and `Jac%host_changed()` once, outside the parallel region |
| Construction: `create_vector`, `create_matrix`, `native_overlap_setup`, `tw_compute_Rmat`, `tw_junction_reduce_sparse` | The object has no device copy yet | None. The first upload sends everything |
| HODLR blocks in `thin_wall_hodlr.F90` (about 180 lines) | Dense matrices used only as containers, never given to a solver | None: never enable offload for them. WP 2.3 replaces them with flat arrays that the operator owns and tracks |

**Rules for direct uses:**

1. Before reading, or changing only some values: `sync_host()`. After changing any: `host_changed()`.
2. Both calls go outside parallel regions, unless each thread has its own object.
3. No API call on the same object between the two that could run on the device.
4. Do not keep the pointer after the routine ends. Exception: `Lmat`, which Python holds as an array.
   Its host copy must therefore always stay valid, and changes made from Python are not seen. WP 1.2
   should return it read-only.
5. Before deallocating, reallocating or repointing the array, remove its device copy.
6. `kr` and `lc` may be read freely, because a pattern never changes.
7. A new direct use needs an entry in this list.

`lu_slice_setup` and `lu_slice_update` recompute `Mfull` every time because "matrix values may have been
modified directly (without resetting `full_current`)". This can be removed once the rules hold.

**Tests** also write `M` directly, without resetting `full_current`, in `test_native_la`,
`test_native_ilu`, `test_native_bjacobi`, `test_solver_xml` and `test_strumpack`. `test_native_schwarz`,
`test_cell_schwarz` and `test_cell_schwarz_fields` write it too, and reset the flag at least in part.
Convert them before running them with offload enabled, or they will fail for the wrong reason.

## 4. Compilers

| Compiler | Role | Status |
|---|---|---|
| NVHPC 26.9 | Reference for NVIDIA | Every construct this plan uses passed on the A100, including offload from a library loaded by Python [R15]. With PR 558, OFT's CPU tests pass with and without MPI, with LTO off, except for the known failures in WP 0.5. Not supported for packages. The non-slow MUG tests also pass with all offload forced on, except `test_MUG_schwarz.py`, which was not run that way. |
| amdflang 24.0.0git (ROCm 10.2.0) | Reference for AMD | On `gfx1151`, 12 of the 13 required probes and all 6 informational ones pass, including rocBLAS, rocSOLVER and offload from a library loaded by Python. The exception is array reductions (below). OFT's CPU tests give the same results as with GCC except for two tests (below), with LTO off and small build fixes. |

**Offload is supported only with the vendor compilers.** GCC and upstream LLVM Flang stay fully
supported for CPU builds and for `none` and `shadow`, but their offload is neither tested nor
supported. Vendor compilers generally support their own GPUs better, and support for LLVM should
follow as both vendors move to Flang-based compilers. When NVIDIA's arrives, rerun the probes and
the WP 0.5 tests with it. Until then keep nvfortran workarounds small and comment each one, so
they are easy to remove.

**If a vendor compiler blocks progress, stop and tell the maintainer**, who decides how to go on.
That means a defect with no small workaround, a missing feature that would change the design in
section 3, or a workaround that slows down or complicates the CPU code. Include a small program
that reproduces it, the compiler versions tried, and the options.

NVHPC also has defects in ordinary CPU code. They remain in 26.11, except that one form of the first
is fixed. Avoid these patterns in new code; [PR 558][R18] works
around the ones that affected OFT:

- Polymorphic `ALLOCATE(..., source=)` marks unallocated nested components as allocated in the copy
  and shares nested arrays, so freeing them crashes. Block-Jacobi clones its ILU sub-solvers this way.
- `MATMUL` of a non-contiguous section with a matrix of a polymorphic object corrupts memory in
  OpenMP regions.
- A method call on an element of a polymorphic array can use the wrong address.
- A loop hangs if an iteration does not reach its `ordered` region.
- `MOVE_ALLOC` sets a wrong size if its target is also used in a contained procedure.
- A `private` or `firstprivate` polymorphic pointer in a parallel region runs methods of its declared
  type and overwrites memory. This happens at every optimization level, not only with `-gopt`. Make
  such pointers `shared`.
- Assigning a `CMPLX` or `CONJG` array expression to an unallocated array gives wrong results at
  `-O2` [R15]. Allocate the array first. A simple text search of the physics, linear algebra and FE
  code found none.

- A `critical` region whose first statement assigns a polymorphic pointer takes its lock twice and
  hangs (26.5 and 26.9). PR 558 moves such statements out of the region in `tracing.F90`.
- `nvc` 26.5 and 26.9 do not export functions defined as an alias under the names that the libfabric in MPICH 4.2.3 uses,
  so MPICH does not link. 26.11 fixes it. Use the MPI included in the HPC SDK, or MPICH with `--with-device=ch3`.

Defects found with amdflang 24.0.0git:

- **Array reductions in GPU kernels.** With a size known only at run time, compilation stops with "not
  yet implemented". With a fixed size it compiles, but results were wrong at every size tried from
  16,000 iterations up, typically by 0.02-3%, without an error. The same loop in C is correct with
  `amdclang`. Scalar reductions were correct up to 3,000,000 iterations.
- **`target teams` on the CPU.** The program crashes if one such kernel runs on the CPU outside a
  parallel region and another then runs inside one. A 15-line C program does the same. Kernels that
  run on the GPU are not affected. `shadow` is: `test_device_coherence[2]` crashes. With
  `KMP_HOT_TEAMS_MAX_LEVEL=0` it passes.

[PR 563][R22] has the build changes that OFT needs for amdflang: link `libatomic`; link the
math library in the CMake checks for single-precision SuperLU and SuperLU_DIST, which otherwise turn it off;
and give ScaLAPACK the C flags for LLVM that `build_libs.py` already sets for GCC. Build the libraries
with the compiler name `flang`, not `amdflang`, and with `--hdf5_cmake_build`.

GCC 16.2 rejects a contiguous pointer component passed to a contiguous pointer argument inside `SELECT TYPE`,
which GCC 13.3 and NVHPC accept. Make such calls in a routine that has the object as an argument of the extended type, as
`native_dev_ensure_rvec` does.

The development Mac has gfortran 16 without offload targets and Flang 23, and no GPU usable by
OpenMP. It can run `none` and `shadow`; real GPU work needs another host.

### 4.1 Hardware

| Host | Use | Limits |
|---|---|---|
| A100, local Linux host | Reference for CPU baselines, GPU correctness and single-GPU timing | 40 GB, which caps dense ThinCurr cases; cuDSS 1.0.0 is installed |
| Newer and multi-GPU NVIDIA, clusters | Scaling, WP 3.4, final benchmarks | Batch access; module versions vary |
| Ryzen AI Max+ 395 (Radeon 8060S, `gfx1151`) | CPU validation of every CPU change; AMD GPU build and correctness only | See below. Ask the maintainer before each use |
| macOS development machine | CPU validation with OpenBLAS and Accelerate; `none` and `shadow` tests; short before/after benchmark for each CPU PR, so macOS stays fast | No GPU usable by OpenMP |

Oldest hardware supported: NVIDIA Ampere (compute capability 8.0) and AMD MI100 (`gfx908`). Any
Intel support would start at Data Center GPU Max. Do not add workarounds for older devices.

About the AMD APU:

- ROCm 10.2 lists `gfx1151` as supported on Ubuntu 24.04 and 26.04 [R12], with minimum kernel
  versions [R13]. OpenMP offload, rocBLAS and rocSOLVER passed the probes on it. rocSPARSE is
  installed but not tested.
- Double precision runs at 1/32 of the single-precision rate, about 0.4 TFLOPS [R14].
  Arithmetic-heavy FP64 work (LU, pair integrals, FE kernels) will look much slower than on an
  Instinct GPU. Memory-bound work (SpMV, vector operations) is less affected.
- CPU and GPU share physical memory, so transfer costs are not representative. The runtime does copy
  mapped data, because XNACK is off: a control program confirmed that the GPU sees the old value when
  a transfer is left out. Repeat that control with each test run, and still check coherence with
  `shadow` and the A100.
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
| 0.5 | Make OFT pass its CPU tests with NVHPC: ILU clone and free, `lag_1d_norm`, `lagrange_vector_unpack`, and test output parsing. Then build with MPI. | `native_solvers.F90`, `oft_lu.F90`, `fem/`, tests | H | M | - |

**Done when:** a `none` build passes the existing tests unchanged; the probe table is filled in
for at least one NVIDIA compiler; baselines show the share of time in SpMV, LU factor, LU
solve, residual, Jacobian and vector operations; and the NVHPC build passes the CPU tests.

**Progress:** 0.1 is done, in PR 562. With GCC on all three
machines, and with NVHPC on the Linux baseline host, no existing test changed and the new device tests
pass with `none` and `shadow`. No CI job builds `shadow` yet. The `gpu` marker from 0.4 is included; the
skill is not started. 0.2 is done for NVHPC and amdflang. 0.3 is done, except
gyro_gravitational. 0.5 is done in PR 558. Results, probes and benchmark scripts are on the branch given in [R15]. That branch
also turns off CUDA in the SuiteSparse build, which NVHPC builds need; it can go to `main` on its
own.

0.5 comes before any GPU test of OFT itself, so PR 558 must be merged or used as the base. Known
failures that remain with NVHPC:

- `test_gmres_schwarz_cell[additive]` takes 105 iterations, and 96-104 are accepted. The count depends
  on rounding: GCC gives 107, 103 and 106 with 1, 2 and 4 threads, and amdflang 107, 94 and 94. PR 563 accepts 91-109.
- `test_ILU_mpi4[1]` and `test_ILU_mpi4_nlocal2[1]` take 60 and 65 iterations instead of 57 and 58
  with every compiler and host tried. The references were measured with a different METIS build,
  which partitions the mesh differently. PR 557 corrects them.

### CPU improvements: before Stage 1

| WP | Task (items from section 7) | Files | State |
|---|---|---|---|
| C1 | ThinCurr: Q2, Q3, Q5 | `thin_wall_solvers.F90` | PR 560 |
| C2 | MUG and Newton: Q1 and Q7 (Q9 comes from PR 549) | `deriv_matrices.F90`, `native_solvers.F90`, `oft_lu.F90`, `xmhd.F90`, `xmhd_lag.F90`, `xmhd_2d.F90` | PR 561 |
| C3 | ThinCurr: Q4 | `thin_wall.F90` | Waits for PR 549, which changes the same file |

PRs 558, 560 and 561 merge cleanly with `main` and with each other, so their order does not matter.
Recommended order: 557, then 558, 560 and 561, then 549 once it is updated for `main` (D13). Then repeat
the 0.3 baselines and use the new numbers for all GPU gates. WPs 0.1 and 0.2 touch none of these
files and can run at the same time.

### Stage 1: limited offload, host-resident vectors

This is the "matvec and LU on the GPU, GMRES on the CPU" step.

| WP | Task | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| 1.1a | State tracking in every API function of the native types (3.1), conversion of direct uses and the new functions for them (3.6). No device kernels; tested with `shadow` | `native_la.F90`, `oft_device.F90`, files listed in 3.6 | H | L | 0.1 |
| 1.1b | OpenMP memory directives in `oft_device`; stale-data fill for every backend; CSR SpMV for real and complex, with the vendor library and with OpenMP, timed against each other on the MUG and ThinCurr matrices | `oft_device.F90`, `native_la.F90`, `native_kernels*` | H, then N/A | M | 1.1a |
| 1.2 | Dense matvec, single and multi-RHS | `native_la.F90` dense types, bridge | H, then N/A | S | 1.1b |
| 1.3 | Dense Cholesky, LU and inverse; use in ThinCurr direct time-dependent and frequency solvers | `oft_lu.F90`, `thin_wall_solvers.F90` | H, then N/A | M | 1.2 |
| 1.4 | `oft_lusolver` package `cudss`: analysis once per pattern, refactorization on `refactor`, FP32 with refinement, multi-RHS | `oft_lu.F90`, `cudss_bridge.c`, `cmake/FindCUDSS.cmake` | N | M | 0.1 |
| 1.5 | First time STRUMPACK 8.1.0 and SuperLU_DIST 9.4.0 on their own on one GPU, against cuDSS and the CPU. Then GPU builds of STRUMPACK for NVIDIA (CUDA) and AMD (HIP), no SLATE | `FindOFT_STRUMPACK.cmake`, `build_libs.py`, `strumpack_bridge.cxx`, `oft_lu.F90` | N, then A | M | 1.4 |

Why host vectors are acceptable here *(estimate)*: a product moves 16 bytes per row over the
bus, while an FP64 CSR product with 4-byte columns reads about 12 bytes per nonzero from
memory. With tens of nonzeros per row or more, as in the MUG Jacobians, the product should
still win. Dense products move 16N bytes for 8N^2 bytes of work. Sparse, low-order scalar
matrices will not gain, which is what the size threshold is for.

Limits: stitching stays on the host. Block-Jacobi applies blocks from several threads, so 1.4
must serialize device calls or use one queue per block. ThinCurr's `Lmat` is exposed to Python
by address, so its host copy must stay valid. GPU memory caps the dense cases: L plus the
inverse is 16N^2 bytes, or 40 GB at N = 50,000.

**Notes for 1.5**, from the source of STRUMPACK 8.1.0, the version `build_libs.py` uses:

- NVIDIA: `STRUMPACK_USE_CUDA` needs `nvcc`, cuBLAS and cuSOLVER, all in the CUDA toolkit. AMD:
  `STRUMPACK_USE_HIP` needs a HIP compiler, hipBLAS, hipSPARSE, rocBLAS, rocSOLVER and rocPRIM, all part
  of ROCm. Check that they are installed. MAGMA, KBLAS and SLATE are optional and stay off in OFT's build. SLATE is only
  for distributed factorization on several GPUs.
- For general LU, where the solve runs depends on MAGMA. Without it (`FrontGPU`), the factorization runs on
  the GPU, but the factors are copied back and the solves run on the CPU. With MAGMA (`FrontMAGMA`), the
  solves run on the GPU too if the factors fit there. This matters where one factorization serves many
  solves, as in MUG. Time factor and solve separately, for the number of solves MUG really does.
- MAGMA would be a new library. The maintainer approved MAGMA 2.10.0 for the comparison below only, built
  separately. Adding it to `build_libs.py` or OFT's build needs a new decision (D16).
- Matrices and vectors are passed in host memory. If a factorization does not fit on the GPU, STRUMPACK
  splits it into parts, so larger problems than with a plain GPU solver may work.
- The GPU is on by default in GPU builds. OFT must turn it off when offload is off, and block-Jacobi must
  not start several GPU factorizations at once without a check of the memory. GPU builds that also use
  MPI are not distributed over GPUs.
- `FindOFT_STRUMPACK.cmake` rejects all GPU builds today. Accept CUDA and HIP and link their libraries;
  keep rejecting SLATE, MAGMA and KBLAS. `build_libs.py` gets an option that is off by default.

**SuperLU_DIST comparison in 1.5**, before any change to OFT (written from the source and README of 9.4.0. The
NVIDIA part is done; see the results below):

- 9.4.0 can solve on the GPU for real and complex FP32 and FP64, with CUDA or HIP, and keeps the factors
  there. The vectors are copied for each solve. It is off by default and needs `SUPERLU_ACC_SOLVE=1`,
  `DiagInv=YES`, LAPACK, and the `pdgssvx` or `pdgssvx3d` driver. NVSHMEM and MAGMA are optional and stay off.
- OFT cannot use this now. It builds 8.2.1, whose GPU solve is real FP64 only and behind a compile-time flag,
  and its normal `superd` solves call `pdgssvx_ABglobal`, which has no GPU solve in 9.4.0 either.
- Build both libraries outside OFT's own library tree, STRUMPACK once with and once without MAGMA. Write out real MUG matrices (rayleigh_taylor_2d, and
  a per-field block of a 3D case) and run each library with a small driver. Use the same matrices for cuDSS.
- Report analysis, factorization, refactorization with the same pattern, and one solve, each on its own, with
  accuracy and GPU memory. Also give the total for one factorization plus the number of solves MUG does.
  For SuperLU_DIST, time the CPU and the GPU solve, and both drivers.
- On AMD, also try rocSOLVER's refactorization (`csrrf_analysis`, `csrrf_refactlu`, `csrrf_solve`) with first
  factors from UMFPACK, which OFT already links and which returns L, U and both permutations through
  `umfpack_di_get_numeric`. STRUMPACK has no public function for its factors. Refactorization and solve then
  run fully on the GPU. Limits: real FP32 and FP64 only; the pivot order stays that of the first matrix;
  each new pattern needs a CPU factorization. UMFPACK leaves entries that are zero out of L and U, but
  refactorization needs the full fill pattern, or new nonzeros there are lost. Its row scaling must be
  applied to later matrices, and OFT passes it the transpose. rocSOLVER uses general sparse kernels
  (rocSPARSE ILU(0) and triangular solves on the filled pattern), not dense blocks, so speed is an open
  question. Check the residual after each refactorization and factor again on the CPU if it is too large.
- Result: a recommendation for each vendor. If SuperLU_DIST is better, report what the upgrade to 9.x and
  the change of driver would take, and let the maintainer decide.

**Gate to continue:**

- ThinCurr direct time-dependent, ports example (21,971 unknowns): at least 3x over 32 threads,
  so 12.9 s or less for 200 steps, against 38.7 s now. Factor plus inverse takes 14.9 s and the
  products most of the rest, so 1.2 and 1.3 are both needed. C1 does not change this solver.
- `cudss`: at least 2x for LU factor plus solve on rayleigh_taylor_2d, against the best CPU setup
  measured with C2 and PR 549 together. With PR 549 alone that is 32 threads, with LU taking about
  1.3 s of a 1.53 s step. Report whole-step times too, but do not gate on them: assembly stays on
  the CPU until 5.5.

If either misses, profile and report before starting dependent work.

**Results on the A100, 27 December 2026.** From the reports of the two work sessions, measured before their branches
were combined. NVHPC 26.9, GCC 13.3, OpenBLAS 0.3.33, cuDSS 1.0.0. Another user's 30-core job ran during the CPU timings.

*Kernels.* Times in ms, best CPU time at 1 to 32 threads:

| Real sparse product (rows / nonzeros) | CPU | cuSPARSE, host vectors | cuSPARSE, device vectors | OpenMP kernel, device vectors |
|---|---|---|---|---|
| Spheromak_tilt (285k / 31.1M) | 4.9 | 0.75 | 0.30 | 3.0 |
| slab_recon (342k / 26.6M) | 4.2 | 0.76 | 0.26 | 2.6 |
| rayleigh_taylor_2d (260k / 21.0M) | 3.3 | 0.63 | 0.21 | 1.8 |
| slab_recon, small (52k / 1.5M) | 0.05 | 0.16 | 0.035 | 0.047 |

- cuSPARSE is the default (D15). Below about 1.5M nonzeros the GPU loses with host vectors, but the size
  threshold is 0 now. Set a useful default.
- Dense at 21,971 unknowns: product 2.8 ms (40 ms on 32 threads), Cholesky factor plus inverse 1.2 s without
  transfers (14.9 s).
- The NVHPC runtime keeps freed GPU memory for its own use, so a cuDSS factorization that needs 13 GB failed after OFT
  had freed 31 GB. OFT now returns arrays of 64 MiB or more to the GPU when they are freed (about 20 ms each).

*ThinCurr direct solvers.* The gate is met. Ports example (21,971 unknowns), one A100, branch `claude/gpu-stage1`:

| Run | CPU, 32 threads | GPU, 4 CPU threads | GPU, 32 CPU threads |
|---|---|---|---|
| 200 time steps, matrix filled on one thread | 39.7 s | 6.0 s | 6.1 s |
| 200 time steps, matrix filled with threads | 38.6 s | 3.8 s | **3.3 s** (11.6x) |
| One direct frequency solve | 33.2 s | 6.4 s | 6.7 s (5x) |

- Time steps are medians of 3 runs on the GPU and 2 on the CPU. Most frequency solves were timed once. Another user's
  30-core job ran on the other cores.
- Filling the matrix `L + dt*R` with threads takes 0.15 s instead of 2.8 s with NVHPC and 32 threads. The old array
  assignment made nvfortran copy L through a temporary of the same size, and one thread touched every new page.
  GCC makes no such copy, and gains 9x.
- Of the 3.4 s in a build with timers, factor plus inverse takes about 1.2 s, the products with vector transfers 1.15 s,
  uploads 0.67 s, cleanup 0.20 s and the fill 0.15 s.
- The frequency solver still fills its matrix on one thread.
- GPU memory: at most 7.8 GB. If the matrices do not fit, the run stops; it does not continue on the CPU.
- Results differ from the CPU by 8e-13 (currents), 1e-12 (sensors) and 2e-15 (frequency response).
- Not tested: factorizations and products above 46,340 rows, where only the allocation was checked. The Cholesky
  inverse is limited to about 46,000 unknowns.

*`cudss`.* The gate is met: 0.074 s of LU per step on rayleigh_taylor_2d, against about 0.165 s for MKL PARDISO (30
threads) and 1.08 s for UMFPACK (8 threads). It was measured without PR 549, where whole steps take 4 to 5 s
and do not get faster. The per-field blocks of the 3D cases need at most 2.4 GB in FP64, which settles the risk in
section 8 at p = 2, not at p = 3.

*Comparison for 1.5.* Seconds for one refactorization plus the solves MUG does with it, vectors on the host, largest block
of the 3D cases, best settings of each library:

| Library | rayleigh_taylor_2d, 21 solves | Spheromak_tilt, 1,600 solves | slab_recon, 475 solves |
|---|---|---|---|
| cuDSS | 0.14 | 3.8 | 1.2 |
| PARDISO, 16 threads | 0.61 | 20.7 | 5.4 |
| STRUMPACK, GPU, with MAGMA | 1.08 | 36.9 | 14.1 |
| STRUMPACK, GPU | 1.55 | 42.3 | 13.0 |
| STRUMPACK, CPU | 1.57 | 48.0 | 15.1 |
| SuperLU_DIST, GPU | 5.3 | 35.8 | 11.0 |
| SuperLU_DIST, CPU | 5.4 | 47.1 | 16.5 |
| UMFPACK | 4.3 | 232 | 52 |

- Row matching, the default in cuDSS, STRUMPACK and SuperLU_DIST, fails or gives wrong answers on the 2D matrix. Check
  the residual with every library.
- The GPU gains STRUMPACK 1.1 to 1.5x over its own CPU version, and SuperLU_DIST 1.0 to 1.5x. With MAGMA, STRUMPACK
  uses the GPU for about a third of the solve time.
- Not tested: FP32, several right-hand sides, AMD, and STRUMPACK or SuperLU_DIST inside MUG.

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

**Gate**, on the ports example against 32 threads, with all ThinCurr tests within existing
tolerances:

| Part | CPU now | Gate |
|---|---|---|
| Dense L assembly | 21.5 s | 5x |
| HODLR L assembly | 10.8 s | 2x; ACA+ compression stays on the CPU, and 5x faster kernels alone give about 2.4x |
| HODLR matvec | 2.33 ms | 3x |
| HODLR, 200 time steps | 4.7 s | 2x; the matvec is 58% and the preconditioner 26%, so 2.3 and 2.4 are both needed |

REGCOIL will gain at most about 1.6x: its largest phase is NumPy's least-squares solve (12.5 s),
which is not OFT code.

### Stage 3: MUG linear solver on the GPU

This stage addresses the largest part of MUG's run time. It can be built without Stages 4 and 5,
but its full benefit needs the residual on the GPU as well (WP 5.1). It comes before Stage 2 (D3).
WP 3.2 is done. WP 3.3 is done for one LU block per process; the results are at the end of this stage.

| WP | Task | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| 3.1 | **Deferred (D14).** Study: smoothers other than LU to replace ILU(0) in MUG | results file, then a PR | H, then N | M | 0.3 |
| 3.2 | **Done.** Vector operations on the device, including `mdot` and `maxpy` on up to 16 vectors at once | `native_la.F90`, `native_kernels*` | H, then N/A | M | 1.1b |
| 3.3 | **Done for one block.** Full LU of all fields in one block per process, solved with vectors on the GPU. No inner GMRES and no device gather/scatter for several blocks, which were slower in every case measured | `native_solvers.F90`, `oft_lu.F90` | N, A | L | 1.4, 3.2 |
| 3.4 | Device pack/unpack in stitching; optional GPU-aware MPI | `oft_scatter.F90`, `oft_stitching.F90` | N, 2+ GPUs (cluster) | L | 3.2 |
| 3.5 | Multigrid transfer operators | `native_solvers.F90`, `fem/` | N, A | M | 3.2 |

**One LU block instead of ILU per field.** The 3D examples use ILU(0) in one block per field, with an inner GMRES. On
Spheromak_tilt, LU in one block per field took 1.98 s per step and LU in two blocks 0.60 s, against 0.20-0.26 s for one
block (16 threads, vectors on the host). One block needs only 2 to 4 outer iterations and no inner solver, so the
version with several blocks was not built.

3.4 must keep the sorted summation order used where three or more ranks share an entry, so
results stay reproducible.

**Gate**, on Spheromak_tilt with one GPU:

- No full-vector host transfers inside the inner solve, confirmed by transfer counters in
  `oft_device`.
- Solver part of a step (matvec, preconditioner and vector operations) at least 3x faster than
  with 32 MPI ranks: 0.16 s or less, against 0.48 s now.

Whole-step speed is gated in Stage 5. With 32 ranks a step takes 0.75 s, so 2x allows 0.38 s, and
one process with 32 threads already spends 0.38 s on the residual and Jacobian alone. If 5.1 is
late, several ranks sharing the GPU is a fallback worth testing. *(Written before the results below.)*

**Results on the A100, 28 December 2026.** From the reports of the work session. Seconds per step at `lin_tol=1e-10`,
GCC build with cuDSS and vectors on the host. ILU on 32 cores, against one A100 with 32 CPU threads:

| Case | ILU, ordinary step | GPU, ordinary step | GPU, rebuild step | Average with rebuilds, ILU / GPU | GPU memory |
|---|---|---|---|---|---|
| Spheromak_tilt, p = 2 | 0.94 | 0.13 | 1.4 | 0.96 / **0.20** (4.9x) | 7.2 GB |
| slab_recon, p = 2 | 1.22 | 0.39 | 2.3 | 1.22 / **0.62** (2.0x) | 10.2 GB |
| Spheromak_heating, p = 3, FP32 factors | 9.8 | 0.58 | 8.3 | 10.2 / **1.21** (8.4x) | 23.5 GB |

- **Averages** are over 100 steps (tilt, slab) and 25 steps (heating). Rebuild steps are with the analysis kept. The first
  two rebuilds repeat it and take longer: 9.4 s for slab and 23.3 s for heating. The averages for tilt and heating contain
  none of these.
- **Gate:** met for ordinary steps, where the whole step (0.13 s) takes less than the 0.16 s allowed for the solver part.
  The solver part with rebuilds was not timed on its own in the final version. The transfer condition does not
  apply, as there is no inner solve.
- **Tolerance:** with ILU, steps are faster at the `lin_tol` of the examples (1e-9; 1e-8 for slab_recon) and less
  accurate. There, slab_recon averages 0.52 s with ILU and 0.61 s with LU, so the GPU is not faster. See D18.
- **FP32 factors** are accurate at p = 3: a tightly converged run matches converged FP64 ILU in all recorded energies. FP64
  factors need 40.6 GB and do not fit. For heating at 1e-10, ILU needed a larger `ittarget` than the example has.
- **What is left** in an ordinary step is mostly the residual on the CPU (WP 5.1).
- **NVHPC with vectors on the GPU** is slower than the GCC build: 0.23 s against 0.20 s on average for tilt. Within the
  NVHPC build, vectors on the GPU save only 0-4% of a step. The loss is in the CPU residual; see the profile below. Until
  that is fixed, GCC with cuDSS is the faster build for MUG.
- **Vector operations** (3.2) run where fewer vectors have to be moved. The GPU wins from about 70,000 entries for `maxpy`
  and 300,000 for `mdot`, and never for a single `dot` up to 3M. `gpu_min_vec_size` (default 100,000) sets the limit.
  A GMRES iteration on the Spheromak_tilt matrix takes 0.7-0.9 ms, against 6 ms on 32 threads.
- **Use:** the three 3D examples have a second input file, `oft_in_gpu.xml`. ILU stays the default (D4).

**Why NVHPC is slower: profile of Spheromak_tilt, 28 December 2026.** From the report of the work session. Milliseconds per
step with 32 threads and one A100, from builds with added timers, which add about 10 ms to an NVHPC step:

| | GCC, ordinary | NVHPC, ordinary | GCC, rebuild | NVHPC, rebuild |
|---|---|---|---|---|
| Residual, 6 evaluations | 106 | 156 | 121 | 156 |
| - computing | 81 | 107 | 89 | 106 |
| - waiting for the lock | 6 | 33 | 7 | 34 |
| - update, idle, setup and finish | 19 | 16 | 26 | 16 |
| cuDSS solves | 24 | 24 | 23 | 21 |
| cuDSS factorization | 0 | 0 | 787 | 758 |
| Jacobian assembly | 0 | 0 | 486 | 449 |
| Vector operations, transfers, rest | 3 | 2 | 20 | 16 |
| Step | 133 | 182 | 1437 | 1399 |

The whole difference is in the cell loop of `xmhd_errmatrix_apply`, and has two causes:

1. **`threadprivate` lookups.** On entry to every procedure, nvfortran (26.5, 26.9 and 26.11) looks up the `threadprivate`
   variables of every module the procedure can see, used or not. An unrelated `ONLY` list does not prevent it. There is one
   lookup of 3 to 5 ns per block of variables; a module has separate blocks for initialized and uninitialized, and for public
   and private variables. In `xmhd` that is 13 lookups from 8 modules, also in small procedures called at every quadrature
   point. gfortran makes none.
2. **`critical(xmhderr_red)`,** entered once per cell. The update inside it takes twice as long with NVHPC, and on 32 threads
   this becomes a queue.

Ordinary step in seconds without timers, from throwaway copies (two runs each, equal within 0.002):

| Variant | NVHPC | GCC |
|---|---|---|
| Unchanged | 0.171 | 0.132 |
| No lookups | 0.166 | - |
| Atomic updates instead of the lock | 0.151 | - |
| Both | **0.112** | 0.134 |
| Atomic updates and `-march=native` | - | 0.102 |

With both changes, the NVHPC average with rebuilds falls from 0.231 to 0.173 s. Iteration counts and recorded energies do not
change. The test suite was not run on these copies, and only Spheromak_tilt was measured. No compiler flag or environment
setting helped NVHPC. NVHPC compiles for the host CPU by default and the GCC build for generic x86-64, so the last row is the fair
comparison: GCC is then still faster. That row also has GCC's vectorization flags. Without the lock change, those flags do
not help.

- **Lock: no separate fix.** PR 549 removes it from `xmhd.F90` and `xmhd_lag.F90` with its colored blocks. PR 457 removes it from
  `xmhd.F90` only, with atomics for cells on the boundary of a thread partition. The two conflict there, so whichever merges
  second must keep one of them.
- **Lookups: first step of WP 5.1.** Neither PR addresses them. The experiment changed 17 files (about 340 lines), so do this
  after PR 457 merges. To avoid them, keep these variables in separate modules that time-critical code does not use, directly
  or through a module without a default `PRIVATE`. Making only the variables `PRIVATE` does not help. The experiment used
  fixed thread slots, which are not safe in nested parallel regions. GPU kernels need these variables out of their scope in
  any case (rule 9 in 3.5).
- **Limit for WP 5.1:** the residual is about 80% of an ordinary step. Everything else takes about 25 ms.

*Tests.* On the A100 with NVHPC 26.9, the eight MUG tests with LU on the GPU pass, and `lin_alg` and `base` have only
the three known failures (WP 0.5). On macOS with GCC 16.2, builds with `none` and with `shadow` (offload forced on)
have only known failures and two in SuperLU, which also fail on `main` there: STRUMPACK must be rebuilt with the fix from
PR 506. The two checks that the GPU is unused cannot pass with offload forced on.

*Not tested:* several GPUs, slow MUG tests with NVHPC, the detection of changed patterns with MUMPS, AMD, and
periodic seams on the GPU, which go through the host until WP 3.4.

### Stage 4: finite element integration

Builds on `fem_quad_cache` from PR 457. WPs 4.1 and 4.2 lead to the residual (5.1) and come first;
4.3 and 4.4 can wait.

| WP | Task | Files | HW | Size | Needs |
|---|---|---|---|---|---|
| 4.1 | Merge PR 457, then move the CSR position map and cell-to-DOF tables from `xmhd.F90` into the FE layer so other modules can use them | `xmhd.F90`, `fem_base.F90`, `fem_composite.F90` | H | M | PR 457 |
| 4.2 | Device form of the cache: flat-argument versions of the interpolate, accumulate and evaluate kernels; upload tables once; compare atomics with coloring, including the block coloring from PR 549 | `fem_quad_cache.F90` | H, then N/A | M | 0.1, 4.1 |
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
| 5.1 | 3D residual: first remove the `threadprivate` lookups (profile at the end of Stage 3) and repeat the timing, then settings structure, tabulated `res_profile`, precomputed shaping factors, then offload `xmhd_resid_qp` and its cell loop | `xmhd.F90` | H, then N/A | L | 4.2 |
| 5.2 | Fully resident matrix-free Newton-Krylov | `deriv_matrices.F90`, `native_solvers.F90` | N, A | M | 3.3, 5.1 |
| 5.3 | 3D Jacobian: offload `xmhd_jac_qp`, batched products and scatter | `xmhd.F90` | N, A | L | 5.1 |
| 5.4 | Port `xmhd_lag` to the cache on the CPU, then offload it | `xmhd_lag.F90` | H, then N/A | L | 5.3 |
| 5.5 | 2D residual and Jacobian (needs a 2D version of the cache) | `xmhd_2d.F90` | H, then N/A | L | 4.2 |

`xmhd.F90` goes first because PR 457 has already separated its physics from its loops and has
direct comparison tests. 5.1 runs beside Stage 3 because the residual is 14-36% of a step in the
3D examples and its transfers sit in every outer iteration. Each package has a
CPU-only refactoring PR, then an offload PR. Unsupported physics options must fall back to the
CPU path, never be ignored.

**Gate**, one GPU against 32 MPI ranks:

- After 3.3 and 5.1: Spheromak_tilt time steps at least 2x faster (0.38 s or less). WP 3.3 alone reaches 0.20 s.
- After 5.2 and 5.3: Spheromak_heating time steps at least 3x faster (2.6 s or less, against
  7.7 s). WP 3.3 alone reaches 1.21 s with FP32 factors.

Both limits are met before any physics runs on the GPU, so set new ones for this stage once PR 457 and PR 549 are merged
and the baselines are repeated (D6). For Spheromak_tilt, about 25 ms per ordinary step is not residual, which limits what 5.1
can reach.

### Not planned now

TokaMaker, Marklin, mugtok physics, ACA+ compression, field-line tracing, ARPACK, and
multi-GPU ThinCurr.

### PRs for the GPU work

`claude/gpu-stage1` is too large for one review, so it is split. Each PR starts from `main` once the ones it needs are
merged, and has to pass its GPU tests on the A100 first, as CI has no GPU.

| # | Content | WPs | Needs |
|---|---|---|---|
| 1 | cuDSS as a package of the native LU solver, with the matrix and vectors on the host (branch `claude/cudss-solver`) | 1.4 | - |
| 2 | `nvidia` backend; native vectors and matrices track their device copies; sparse, dense and vector kernels; cuDSS with vectors on the GPU | 1.1a, 1.1b, 1.2, 3.2 | 1 |
| 3 | ThinCurr direct solvers: dense factorizations and threaded matrix fill | 1.3 | 2 |
| 4 | MUG: symbolic factorization reused in 3D runs, GPU option in the 3D examples | 3.3 | 2 |
| 5 | ThinCurr HODLR: packed blocks, matvec and block-Jacobi preconditioner on the GPU | 2.3, 2.4 | 2 |

PR 5 is linear algebra only: assembly of the blocks (2.5) stays on the CPU. It is new work, and its gates are those of
Stage 2. PRs 475 (MPI for HODLR models) and 549 are open and change the same file, so whichever comes later has
to be updated.

### Order and parallel work

```
557, 558, C1, C2 -> 549 -> repeat 0.3   CPU work, before Stage 1 gates are judged
                      \---> C3       ThinCurr Q4
0.5 (558)                           before any GPU test of OFT with NVHPC
0.1 -> 1.1a -> 1.1b -> 1.2 -> 1.3   ThinCurr direct (after C1)
  |     \---> 3.2 -> 3.3            MUG solver (3.3 also needs 1.4)
  |            \---> 3.4, 3.5
  |--> 1.4 (NVIDIA)                 sparse LU; used by 3.3
  |     \---> 1.5 (STRUMPACK)      sparse LU
  \--> 2.3 -> 2.4                   ThinCurr HODLR
2.1 -> 2.2, 2.6                     (2.5 needs 2.2 and 2.3)
PR 457 -> 4.1 -> 4.2 -> 4.3 -> 4.4  start beside Stage 3 (4.2 also needs 0.1)
                  \---> 5.1 -> 5.3 -> 5.4
                  |      \---> 5.2  (also needs 3.3)
                  \---> 5.5
```

After 0.1, up to four agents can work without touching the same files: 1.1a (`native_la`), 1.4
(`oft_lu`), 2.1 (`thin_wall`) and 4.1 (`xmhd`, FE layer, once PR 457 is merged). 1.1a also converts lines in
`oft_lu.F90`, `mugtok_td.F90` and the ThinCurr files (3.6); do `oft_lu.F90` before 1.4 starts or after it
merges, and the ThinCurr files before 2.1 and 2.3 start. 1.3 follows 1.4 because both edit that file;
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

**Changes to CPU code are tested on three machines before a PR is opened:** the Linux baseline host,
the macOS development machine (with OpenBLAS and with Accelerate) and the AMD host. Compare every
test with the same run of `main`, not only the totals. What the first round showed:

- Require bitwise identical results only with 1 thread. Threaded runs of `main` already differ from
  each other at round-off level. PR 549 should change this.
- Try new solver tests with 1, 2, 4 and 8 threads. A test in PR 561 passed with 2 and failed with 4.
- Iteration-count limits depend on the METIS build and on rounding.
- Tests in one folder share file names, so never run two of them at the same time in one folder.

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
MUG **harris_sheet**, **gyro_gravitational** (not timed yet), **rayleigh_taylor_2d**,
**Spheromak_tilt** and **Spheromak_heating**.

Compare one GPU with all cores of one CPU socket, using the best CPU setup: 32 threads for
ThinCurr and, with PR 549, for rayleigh_taylor_2d; 32 MPI ranks with one thread each for 3D MUG.
Threads and ranks tie on harris_sheet with PR 549. Use the scripts in `src/utilities/gpu_bench/` [R15] and exclude one-time setup.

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

rayleigh_taylor_2d on 32 ranks is a poor benchmark: its linear iterations vary from about 850 to 2500
between identical runs (section 7).

There is no GPU CI. Until there is, add a CPU leg that builds and tests `shadow`, and run GPU
tests by hand before merging.

### 6.4 CI with the vendor compilers

CPU builds with both vendor compilers passed in trial runs on GitHub's Ubuntu 24.04 runners, with the open fixes included:

| Compiler | MPI | Result |
|---|---|---|
| NVHPC 26.9 | HPC-X, included in the HPC SDK | 1637 passed, 485 skipped, about 100 minutes in total |
| ROCm 10.2 (Flang) | MPICH | 1635 passed, 485 skipped |

- The compilers are installed from the vendors' package repositories. Neither needs a GPU to install or run.
- MPICH does not build with NVHPC 26.9 (section 4). HPC-X fails on runners with a certain network adapter (`mana_0`)
  unless it is limited to shared memory, so the job sets `OMPI_MCA_pml=ob1`, `OMPI_MCA_btl=self,sm` and `UCX_TLS=self,sm`.
- The change for `ci_build.yaml` is ready. Open its PR after 557, 558, 563 and 567 are merged; the jobs fail without them.
- These jobs do not test offload.

## 7. CPU improvements worth doing regardless

| Item | Change | Basis |
|---|---|---|
| Q1 | Do not re-evaluate `f(u0)` in `mf_mat_update` when Newton just computed it | **PR 561.** Saves one residual per Newton iteration. With Q7, steps are 5-12% faster on 1 thread in 2D, and about 2% at 32 ranks |
| Q2 | Use a symmetric eigensolver in place of inverse plus DGEEV in ThinCurr direct eigenvalues | **PR 560.** 10.6x faster for 10 modes with 2,757 unknowns on 32 threads; 4-6x on macOS |
| Q3 | Solve with LU factors instead of forming the inverse in the direct frequency solver | **PR 560.** Ports: 111 s to 34 s per frequency. LU was kept over the complex symmetric factorization, which is 1.8x faster with single-threaded OpenBLAS but 1.9x slower with threaded (4,761 unknowns) |
| Q4 | Use the faster kernel in `tw_compute_Lmat_MF_exp` | Not started; waits for PR 549. About 10x per pair, inferred from notebook logs |
| Q5 | Use the multi-vector HODLR product in model reduction | **PR 560.** 1.5-1.7x faster on Linux, more than 2x on macOS |
| Q6 | Remove the global `critical` in the 3D MUG residual scatter | Done for `xmhd.F90` by PR 457, and for `xmhd.F90` and `xmhd_lag.F90` by PR 549 |
| Q7 | Stop `xmhd_2d` repeating symbolic factorization at every rebuild | **PR 561.** 3-5% of a step with UMFPACK on 1 thread. Much more with STRUMPACK: a run with a falling time step went from 207 s to 72 s. Also needed for cuDSS |
| Q8 | PR 457 (its own PR, before Stage 4) | Measured there: Jacobian builds 2.7-7.3x and residual 1.4-4.0x faster at 4 threads |
| Q9 | Make the 2D MUG assembly loops run in parallel (`xmhd_2d.F90` lines 707, 893, 1225), through PR 549 | Measured (2.5): on 32 threads, 4.3x faster steps for rayleigh_taylor_2d and 14.8x for harris_sheet |

PR 549 also converts the same pattern in `mugtok_td.F90:796` and `blag_operators.F90` (lines 493,
724, 782).

Problems found on `main` along the way, not fixed yet:

- **rayleigh_taylor_2d on 32 ranks is unstable.** 2 of 16 runs stopped with "Nonlinear solve failed".
- **UMFPACK stops with "Factorization failed"** in rayleigh_taylor_2d with a time step of 2e-5. The
  cause is unknown, and the error code is not printed.
- **Eight slow MUG tests fail** (Linux, GCC): the matrix-free cases of `test_nl_r1_p3_mpi` and
  `test_hex_nl_r1_p4_mpi` in `test_sound.py` and `test_sound_lag.py`. Errors are 1.4-4% above the
  stored values, and 1% is allowed. The linear tolerance was too loose; PR 566 fixes this.
- `mugtok_td.F90` repeats the symbolic factorization as in Q7. No test covers its time stepping.

## 8. Risks

| Risk | Response |
|---|---|
| Fortran compiler defects | Constructs probed on NVHPC [R15]; simple constructs only (3.5). With one compiler per vendor there is no second one to compare with, so check GPU results against the CPU and `shadow`, and test two NVHPC releases when a defect is suspected |
| OFT itself fails with NVHPC, in CPU code | Fixed for the CPU tests by PR 558. New code can hit the same defects (section 4), and the NVHPC CI job is not merged yet (6.4), so rerun these tests for each stage. NVHPC is the only supported route to NVIDIA GPUs, so report barriers early (section 4) |
| Offload fails from `liboftpy` | Works with NVHPC and amdflang in a small test library; recheck with OFT |
| A compiler gives wrong GPU results without an error | Happened with amdflang array reductions. Compare every new kernel with the CPU at realistic sizes, not only at test-mesh sizes |
| Stale data bugs | `shadow` backend, mixed-access tests, opt-in per object, and the compiler check for direct uses (3.6) |
| Full LU of MUG blocks is too large or too slow at p = 3 | Settled for the examples: at p = 3, FP32 factors take 23.5 GB and FP64 40.6 GB. Larger p = 3 cases need a larger GPU, smaller blocks or WP 3.1 |
| PR 457 changes in review or lands late | Stages 0-3 do not depend on it. Stages 4 and 5 do |
| PR 549 is delayed or changes | C1 and C2 do not depend on it. The 2D baselines, C3 and WP 4.2 do; ask whether to wait or build on its branch (2.5) |
| PRs 457 and 549 conflict in `xmhd.F90` | Settle their merge order before WP 4.1 |
| GPU memory limits | Check free memory before allocating; clear error or CPU fallback |
| Several MPI ranks sharing one GPU | Document one rank per GPU as the starting configuration |
| AMD has no counterpart to cuDSS; STRUMPACK solves on the CPU unless built with MAGMA, and the speed of SuperLU_DIST's and rocSOLVER's GPU solves is unknown | 1.5 is separate and does not block NVIDIA work |
| AMD performance cannot be judged on the APU | Claim correctness only; seek Instinct access before tuning |

## 9. Decisions

Settled by the maintainer:

| # | Decision |
|---|---|
| D1 | NVIDIA first, on a local A100, with newer and multi-GPU systems on clusters. AMD on a Ryzen AI Max+ 395 for initial implementation. Nothing older than the A100 generation, for any vendor. |
| D2 | Device copies live inside the native classes, which track their state in each API function. OpenMP directives manage device memory; C memory functions are only for `shadow` (3.1, 3.3). |
| D5 | CPU improvements go in separately, before the GPU work, in PRs that start from `main`. Benchmarks run on Linux; macOS is checked for regressions. |
| D7 | PR 457 merges before Stage 4. Its harness stays available on the fork branch `claude/xmhd-qcache-harness` (`c466aae4`, the last commit before it was removed from the PR). Use that whole tree: the harness needs a driver program and timing code in `xmhd.F90` that were removed with it. To time later code, port those pieces to a new branch. |
| D9 | Check PR 549 before working on integration loops, and test it if it is not merged by then. Timed in December 2026 (2.5). |
| D10 | Offload is supported and tested only with vendor compilers (NVHPC, amdflang), not with GCC or upstream LLVM. If that becomes a barrier, report it and the maintainer decides (section 4). |
| D11 | CPU changes are tested on the Linux baseline host, macOS and the AMD host (6.1). |
| D12 | The ThinCurr direct frequency solver uses LU, not the complex symmetric factorization (Q3). |
| D13 | PR 558 merges before PR 549, which is then updated for both `main` and 558. 549 replaces the empty `ordered` region that 558 adds. |
| D14 | Full LU matters more than ILU. GPU work starts with LU solves (`cudss`) and general dense and sparse linear algebra. ILU on the GPU, and the study of smoothers to replace it (WP 3.1), are deferred. |
| D15 | Use vendor libraries for sparse and dense products. For sparse products, time them against an OpenMP kernel on OFT's matrices before fixing the default. |
| D16 | After cuDSS, add GPU builds of STRUMPACK for all vendors, on one GPU and without SLATE. Compare with SuperLU_DIST 9.4.0 first, with MAGMA allowed in that comparison only. No other library is added to the build without the maintainer's permission. |
| D4 | The 3D MUG examples get LU on the GPU as an option. ILU stays the default on the CPU. |
| D3 | After Stage 1, the MUG linear solver (3.2, then 3.3) comes before Stage 2, to stay within the linear algebra. Integration and assembly, including ThinCurr's L, come later. |

Still open; the recommendation applies unless changed:

| # | Question | Recommendation |
|---|---|---|
| D6 | Are the revised gate values acceptable? | Use as written (Stages 1, 2, 3 and 5 changed after the baselines), and update the CPU numbers after C1, C2 and PR 549 |
| D17 | Which sparse LU packages get GPU builds, after the comparison in 1.5? | `cudss` only on NVIDIA. Decide on STRUMPACK's GPU build for AMD after timing it there next to SuperLU_DIST and the rocSOLVER route |
| D18 | Should `lin_tol` be tightened in the 3D MUG examples? It is an absolute tolerance on scaled residuals, and the automatic `vel_scale` (PR 485) made it looser for Spheromak_tilt and slab_recon | 1e-10 for all LU runs and for slab_recon; keep 1e-9 for the other ILU runs. `nl_tol` is absolute too and limits the total accuracy on Spheromak_tilt |
| D8 | May WPs 4.1, 4.2 and 5.1 start beside Stage 3? | Yes, once PR 457 is merged |

## 10. Sources

Vendor documentation, read December 2026. Recheck versions when starting a package.

- [R1] nvfortran wrong-results report: https://forums.developer.nvidia.com/t/nvfortran-26-9-wrong-results-with-private-intent-out-argument-to-declare-target-callee-in-target-teams-loop/384771
- [R2] Flang OpenMP support: https://flang.llvm.org/docs/OpenMPSupport.html
- [R3] NVHPC user guide: https://docs.nvidia.com/hpc-sdk/compilers/hpc-compilers-user-guide/
- [R5] cuDSS: https://docs.nvidia.com/cuda/cudss/latest/advanced_features.html
- [R6] rocSOLVER refactorization: https://rocm.docs.amd.com/projects/rocSOLVER/en/latest/reference/refact.html
- [R7] hipfort with OpenMP offload: https://rocm.docs.amd.com/projects/hipfort/en/latest/how-to/openmp-offload.html
- [R8] STRUMPACK GPU support: https://portal.nersc.gov/project/sparse/strumpack/master/GPU_Support.html
- SuperLU_DIST 9.4.0: https://github.com/xiaoyeli/superlu_dist/tree/v9.4.0
- [R9] SuperLU_DIST releases: https://github.com/xiaoyeli/superlu_dist/releases
- [R10] MAGMA: https://icl.utk.edu/magma/
- [R11] PR 457: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/457 (reports: `benchmarks/xmhd_qcache/RESULTS.md` on the fork branch `claude/xmhd-qcache-harness`; phase reports on the fork branches `claude/xmhd-qcache-phase0` to `phase4`)
- [R12] ROCm compatibility matrix: https://rocm.docs.amd.com/en/latest/compatibility/compatibility-matrix.html
- [R13] ROCm on Strix Halo: https://rocm.docs.amd.com/en/latest/how-to/system-optimization/strixhalo.html
- [R14] Radeon 8060S specifications (third party): https://techpowerup.com/gpu-specs/radeon-8060s.c4270
- [R15] Stage 0 results: `.agents/plans/gpu-stage0-results.md` on the fork branch `claude/gpu-stage0-543baf` (`cc957015`; the PR 549 timings in 2.5 are newer), with `src/utilities/gpu_probe/` and `src/utilities/gpu_bench/`
- [R16] PR 549: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/549 (read and timed at `bbb35752`, December 2026)
- [R17] PR 557: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/557
- [R18] PR 558: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/558
- [R19] PR 560: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/560
- [R20] PR 561: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/561
- [R21] PR 562: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/562
- [R22] PR 563: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/563
- [R23] PR 564: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/564
- [R24] PR 565: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/565
- [R25] PR 566: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/566
- [R26] PR 567: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/567
- [R27] PR 568: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/568

[R11]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/457
[R15]: https://github.com/hansec/OpenFUSIONToolkit/blob/claude/gpu-stage0-543baf/.agents/plans/gpu-stage0-results.md
[R16]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/549
[R17]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/557
[R18]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/558
[R19]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/560
[R20]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/561
[R21]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/562
[R22]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/563
[R23]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/564
[R24]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/565
[R25]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/566
[R27]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/568
[R26]: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/567
