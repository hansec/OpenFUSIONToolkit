# GPU offload Stage 0 results: compiler probe (WP 0.2) and CPU baselines (WP 0.3)

Results for [gpu-offload.md](gpu-offload.md). Measured December 2026 on source commit `c6cae5d5` plus
the plan and probe commits (no change to OFT numerics). The PR 457 harness was run at `c466aae4`.

## Summary

1. **NVHPC works for everything the plan needs**, including offload from a Python-loaded library. OFT
   builds with NVHPC 26.9, but 52 CPU tests fail, most of them because of one compiler defect.
2. **The claim that the 3D solve takes 85-92% and the residual 5-8% does not hold for the real
   examples.** The PR 457 harness reproduces it (7.9%), but in Spheromak_tilt, Spheromak_heating
   and slab_recon the residual takes 14-25% with one process and 26-36% with one rank per core.
3. **MPI is the best CPU setup for 3D MUG**, about twice as fast as threads on the same 32
   cores. GPU gates should be measured against it.
4. **The Stage 3 gate (2x on Spheromak_tilt) is out of reach while the residual stays on the CPU** in one
   process, even with an infinitely fast solver (section 4.3).
5. **The 2D residual and Jacobian do not run in parallel under OpenMP.** This dominates both 2D examples and
   hides any gain from GPU LU. It is a CPU fix that belongs before Stage 1.
6. **Q7 is confirmed but small:** repeated symbolic factorization costs 2-5% of the run.

## 1. Test system

| Item | Value |
|---|---|
| CPU | 2 x AMD EPYC 7452 (Zen 2), 32 cores per socket, 1 thread per core, 1 NUMA node per socket |
| GPU | 1 x NVIDIA A100 PCIe 40 GB, driver 595.112.07 |
| OS | Ubuntu 24.04, kernel 6.8, SLURM (single node) |
| GCC build | GCC/gfortran 13.3.0, CMake 3.28.3, Release with LTO and `-g`, MPICH 4.2.3 |
| Libraries | OpenBLAS 0.3.33 (OpenMP threads), HDF5 1.14.6, METIS 5.1.0, SuiteSparse 7.10.1 (UMFPACK 6.3.5), SuperLU 7.0.0, ARPACK-NG 3.9.1 |
| NVIDIA compilers | NVHPC 26.5 and 26.9, each with CUDA 13.3 |

**One socket is 32 cores.** Every timing used at most 32 cores, all on socket 0, with threads bound
to cores (`OMP_PROC_BIND=close OMP_PLACES=cores`; MPI ranks bound to one core each). Timing jobs ran
one at a time and no other user had a running job. Short analysis scripts ran on the same node, unpinned, during
some jobs; step times stayed steady and a repeat agreed within 1%. OpenBLAS was built with `--oblas_threads`, which is **not** the `build_libs.py` default. With
the default (single-threaded) library the dense ThinCurr factorizations would be far slower.

## 2. NVIDIA compiler probe (WP 0.2)

Programs are in `src/utilities/gpu_probe/`. They ran on the A100 with
`OMP_TARGET_OFFLOAD=MANDATORY` and flags `-O2 -mp=gpu -gpu=cc80`. **NVHPC 26.5 and 26.9 gave the same
result for every probe.**

| Probe | Construct (plan section) | 26.5 | 26.9 |
|---|---|---|---|
| p01 | `map` on explicit-shape arguments, host or device data (3.2) | pass | pass |
| p02 | `target enter data` / `exit data` / `update` (3.2) | pass | pass |
| p03 | Arrays held in a derived type, passed to a plain kernel (3.5 rules 1, 2) | pass | pass |
| p04 | Reductions, including array reductions | pass | pass |
| p05 | CSR SpMV with 4-byte and 2-byte columns (3.4) | pass | pass |
| p06 | `atomic` scatter | pass | pass |
| p07 | `declare target` routine in another source file | pass | pass |
| p08 | Private `INTENT(out)` argument in `teams distribute parallel do` (3.5 rule 7) | pass | pass |
| p09 | Target regions launched from several host threads | pass | pass |
| p10 | `ALLOCATE(..., source=)` copies the device handle, and the copy can be cleared safely (3.5 rule 6) | pass | pass |
| p11 | cuBLAS (real and complex) through a C bridge with `use_device_addr` (3.5 rule 4) | pass | pass |
| p12 | cuSOLVER Cholesky and LU through the same bridge | pass | pass |
| p13 | Offload from a shared library loaded by Python with `ctypes` | pass | pass |
| p13 | Same, with the code in a static archive linked into the library, as in `liboftpy` | pass | pass |
| i01 | `declare mapper` | not supported | not supported |
| i02 | `has_device_addr` | not supported | not supported |
| i03 | Module data with `declare target` | pass | pass |
| i04 | Host code: assign a `CMPLX`/`CONJG` array expression to an unallocated allocatable | **wrong** | **wrong** |
| i05 | Private `INTENT(out)` argument in `target teams loop` | **wrong** | **wrong** |
| i06 | Host code: `ALLOCATE(..., source=)` with an unallocated nested component | **wrong** | **wrong** |

What this means for the plan:

- Every construct the plan intends to use works, and offload from `liboftpy` is feasible. The
  fallback listed in the plan's risk table is not needed for NVHPC.
- Rule 7 can be narrower. The defect reported in [R1] reproduces with `teams loop` (i05), but not with
  `target teams distribute parallel do` (p08), which is the form the plan prescribes. Suggested rule:
  do not use `teams loop`.
- i04 is an optimizer defect at `-O2` and above. An explicit `ALLOCATE` avoids it. A quick search of
  the OFT source for `=CMPLX(` found only element-wise uses; `CONJG` was not searched.
- i06 marks an unallocated nested component as allocated in the copy, so freeing it crashes. OFT's
  block-Jacobi clones its ILU sub-solvers this way (section 2.2).
- `omp_get_device_num()` inside a target region aborts in 26.9 ("not implemented"). `on_device` is a
  built-in name in nvfortran and silently replaces a user function with that name.

**cuDSS** is not part of either NVHPC release and is not installed on this machine. WP 1.4 needs a separate
download. **GCC offload** was not tested: the system GCC 13.3 is configured for it, but the offload
package (`mkoffload`) is not installed. Flang was not tested because it is not installed.

### 2.2 Building OFT itself with NVHPC 26.9

OFT and its libraries build with NVHPC (OpenMP, no MPI) after two small changes:

1. `-DSUITESPARSE_USE_CUDA=OFF` in `build_libs.py` (committed here). SuiteSparse otherwise turns on
   CUDA when it finds `nvcc`, and fails.
2. `--oft_use_lto=0`. CMake stops with "Link-Time Optimization is not supported on this platform".

Regression tests on the CPU (`-m "not slow"`, 2 threads). MPI tests are skipped in the NVHPC build:

| Tests | GCC (passed / failed / skipped) | NVHPC 26.9 |
|---|---|---|
| `base`, `grid`, `fem` | 653 / 0 / 241 | 354 / 6 / 534 |
| `lin_alg` | 148 / **2** / 135 | 54 / 39 / 192 |
| `physics/ThinCurr` | 206 / 0 / 0 | 203 / 3 / 0 |
| `physics/MUG` | 211 / 0 / 72 | 116 / 4 / 163 |

NVHPC failures:

- `lin_alg`: 38 tests exit with an error, 37 of them reporting a segmentation fault. The three
  backtraces taken all end in `native_ilu_sched_free`, which fits defect i06. The other test
  (`test_ilu_compare`) fails to parse its results file because nvfortran wraps long list-directed
  output lines.
- `fem`: 6 `test_div_sphere` cases (curved hexahedra) crash in `lag_1d_norm`, called from
  `hexmesh_jacobian`. Cause not found.
- `physics/MUG`: 4 cases in `test_MUG_revolved_lag.py`. The one traced stops with a segmentation
  fault in the parallel region of `lagrange_vector_unpack`. Cause not found.
- `physics/ThinCurr`: 3 `test_hodlr_junction_*` cases. This looks like a test limitation, not a wrong result: the
  test finds iteration counts in mixed Python and Fortran output, and relies on
  `GFORTRAN_UNBUFFERED_ALL`, which nvfortran ignores.

These need fixes in OFT or in NVHPC, so they are reported here and not worked around.

GCC failures: `test_ILU_mpi4[1]` (60 iterations, limit 57 + 5%) and `test_ILU_mpi4_nlocal2[1]` (65, limit
58 + 5%) in `test_native_bjacobi.py`. They fail the same way every time (4 of 4 runs). Both use SuperLU's ILUT on 4 MPI
ranks; all other variants pass. Cause not found. TokaMaker and Marklin tests were not run with either compiler.

## 3. ThinCurr baselines (WP 0.3)

Wall time in seconds. No matrix cache files were used, so every assembly is real.

### 3.1 Ports example, HODLR (21,971 unknowns)

| Phase | 8 threads | 16 threads | 32 threads |
|---|---|---|---|
| L assembly | 30.2 | 16.6 | 10.8 |
| L matvec, median of 20 | 0.00701 | 0.00402 | 0.00233 |
| 200 time steps | 12.1 | 6.6 | 4.7 |
| - L matvec | 8.0 | 4.2 | 2.7 |
| - block-Jacobi preconditioner | 3.5 | 1.8 | 1.2 |
| 100 eigenvalues (ARPACK) | 4.2 | 3.1 | 2.6 |
| B operator assembly | 10.8 | 5.8 | 3.5 |
| Peak memory [GiB], before / after B operator | 0.7 / 2.2 | 0.8 / 2.6 | 1.0 / 3.2 |

- At 32 threads, L assembly is 73% direct kernel evaluation, 11% ACA+/SVD compression (kept on the CPU by
  the plan) and 15% waiting on other threads. If only kernel evaluation is offloaded, the limit
  is 3.7x, or about 9x if the waiting also disappears, so **the 5x assembly gate is uncertain for HODLR**.
- In time stepping, L matvec is 58% and the preconditioner 26%. Both must move (WP 2.3 and 2.4): the
  matvec alone limits the gain to about 2.4x.

### 3.2 Ports example, dense direct (21,971 unknowns, 32 threads)

| Phase | Time [s] | Peak memory [GiB] |
|---|---|---|
| L assembly | 21.5 | 3.7 |
| L matvec, median of 20 | 0.040 | |
| 200 time steps, total | 38.7 | 7.4 |
| - Cholesky factor and inverse | 14.9 | |
| - dense products and the rest of the steps | about 23.8 (0.11 per step) | |
| Dense B operator | 12.1 | 15.0 |
| Direct frequency response, one frequency | 109.5 | 11.0 |
| - complex LU and explicit inverse | 106.3 | |

- This is the "direct run with at least 20,000 unknowns". It needs far less than 200 GB.
- The Stage 1 gate (3x) means 12.9 s or less for 200 steps. Factorization and products are both large, so WP 1.2
  and 1.3 are both needed.
- LU plus the inverse takes about three times the operations of LU alone, so Q3
  could save up to two thirds of the 106 s *(estimate from operation counts)*.

### 3.3 REGCOIL (64 x 64 grid; 4,035 coil and 12,289 plasma unknowns, 32 threads)

| Phase | Time [s] |
|---|---|
| Mesh generation (Python) | 3.0 |
| Cross-inductance assembly | 10.2 |
| Regularization matrix | 2.1 |
| Least squares, `numpy.linalg.lstsq` (36,481 x 4,033) | 12.5 |

Peak memory 7.4 GiB. The least-squares solve is the largest phase and is not OFT code, so offloading
assembly speeds the whole workflow up by at most about 1.6x.

## 4. MUG baselines (WP 0.3)

### 4.1 Method

A sampling profiler (main thread of every rank, every 5 ms) assigns wall time to phases from the call
stack. Profiling changed step times by less than 1% (Spheromak_tilt with and without it). "ILU solve" and "LU
solve" include block gather/scatter and time spent waiting for other blocks. Meshes and physics are
those of the shipped examples; only the number of steps, restart frequency and plotting were
changed, plus `nlevels=1` for one-process 3D runs (same mesh). Preconditioner settings are as
shipped. Unless noted, shares cover exactly one 20-step rebuild cycle (steps 3-22), without one-time setup.

### 4.2 3D examples on current code

"Ranks x threads" always fills one socket. Time is the mean per step.

| Case | Ranks x threads | Step [s] | Matvec | ILU solve | Residual | Jacobian + ILU factor | Vector ops |
|---|---|---|---|---|---|---|---|
| Spheromak_tilt, p = 2 | 1 x 32 | 1.76 | 21% | 55% | **19%** | 2.7% | 2% |
| | 4 x 8 | 0.98 | 39% | 26% | **30%** | 0.8% | 4% |
| | 32 x 1 | **0.75** | 44% | 14% | **34%** | 1.0% | 6% |
| slab_recon, p = 2 | 1 x 32 | 1.18 | 25% | 44% | **25%** | 3.3% | 2% |
| | 32 x 1 | **0.64** | 43% | 12% | **36%** | 2.8% | 5% |
| Spheromak_heating, p = 3 | 1 x 32 | 16.2 | 34% | 51% | **14%** | see note | 1% |
| | 32 x 1 | **7.7** | 55% | 16% | **26%** | see note | 4% |

Note: Spheromak_heating covers steps 3-12, which contain no rebuild. A rebuild adds about 1 s every 20
steps with 32 ranks (under 1%).

Peak memory (one process / per rank with 32 ranks, GiB): tilt 1.5 / 0.12, slab 6.5 / 0.34, heating 7.6 / 0.37.

- **The solve share is 61-86%, not 85-92%,** and the residual share is 14-36%, not 5-8%.
- With one process, ILU solve is the largest part. Blocks are per field and each is solved by one
  thread, so most threads wait for the largest block. More ranks give smaller blocks, which is why MPI wins.
- With one process, the first slab_recon step takes 41 s, mostly one-time matrix setup in
  `native_matrix_setup_full`.

### 4.3 Effect on the Stage 3 gate

On Spheromak_tilt, 32 ranks need 0.75 s per step, so the 2x gate allows 0.38 s. One process with 32 threads spends
0.33 s per step on the residual and 0.05 s on the Jacobian, which leaves nothing for the solver.
The plan's estimate of 7-12x for moving only the solver becomes at most 4.7x against threads, or
about 2x against MPI. PR 457 would help: on 32 threads its cached residual was 1.5x faster at
p = 2 and 1.8x at p = 3 (section 4.5). Options: require PR 457 before this gate, start WP 5.1 earlier (the plan's own
response to this risk), or let several ranks share the GPU.

### 4.4 2D examples on current code

| Case | Ranks x threads | Step [s] | Residual | Jacobian | LU symbolic | LU numeric | LU solve | Matvec | Vector ops |
|---|---|---|---|---|---|---|---|---|---|
| harris_sheet | 1 x 1 (step 2 only) | 18.5 | 45% | 19% | 2.3% | 4.4% | 15% | 12% | 3% |
| | 1 x 8 (step 2 only) | 15.6 | 65% | 24% | not resolved | not resolved | 6% | 4% | 1% |
| | 1 x 32 (steps 2-6) | 19.5 | 70% | 25% | 0.1% | 0.2% | 4% | 1% | 0.3% |
| | 32 x 1 (steps 2-6) | **1.32** | 42% | 10% | 0.7% | 1.9% | 13% | 25% | 7% |
| rayleigh_taylor_2d | 1 x 1 | 3.96 | 49% | 12% | 5.0% | 20% | 10% | 3% | 1% |
| | 1 x 32 | 6.60 | 64% | 13% | 3.2% | 12% | 8% | 0.3% | 0.1% |
| | 32 x 1 | **3.42** | 20% | 0.6% | 0.2% | 0.6% | 38% | 32% | 8% |

rayleigh_taylor_2d covers two rebuild cycles (steps 2-9). Its MPI run uses the solver file and
`ittarget=200` that the example documents for MPI, and needs 110 iterations per step instead of 5.
For harris_sheet with threads, LU runs one block per thread and only the main thread is sampled, so its LU split
is a rough guide.

**The 2D assembly loops are serialized.** `xmhd_2d.F90` lines 707, 893 and 1225 use `!$omp do ordered`
with no schedule. Each thread then gets one contiguous block of cells, and its first `ordered` region must
wait until all earlier blocks have finished. The measurements agree: Rayleigh-Taylor steps without a
rebuild take 2.4 s on 1 thread, 5.0 s on 8 and 4.9 s on 32. `mugtok_td.F90:796` and `blag_operators.F90` (lines 493,
724, 782) use the same pattern; they were not timed. The updates inside are already atomic or locked, so a
cyclic schedule or dropping `ordered` may be enough. This was not tried.

Effect on the plan: the Stage 1 gate asks for 2x on LU factor plus solve in harris_sheet, but LU is only 4-21% of
that run. The gate can be met without a visible change in run time.

### 4.5 PR 457 harness (commit `c466aae4`)

Linear and nonlinear iteration counts match the published ones (56/18, 217/16, 164/10). This commit
predates the threaded ILU solve (#506).

| Case | Quantity | 4 threads | 32 threads | 32 threads, cache off |
|---|---|---|---|---|
| tet_p2 | residual / matvec / Jacobian [ms] | 42.8 / 16.0 / 357 | 7.9 / 4.6 / 78 | 12.0 / 4.6 / 80 |
| tet_p3 | same | 136.5 / 82.3 / 1455 | 24.2 / 22.2 / 277 | 42.8 / 22.3 / 283 |
| tet_p4 | same | 42.2 / 34.0 / 718 | 7.6 / 9.8 / 186 | - |
| hex_p3 | same | 70.4 / 11.5 / 965 | - | - |
| tet_p2_run | step [s]; residual, Jacobian share | 2.02; 2.0%, 2.5% | 1.74; 0.4%, 0.8% | 1.73; 0.6%, 0.8% |
| tet_p3_mg_run | same | 13.3; 0.8%, 1.9% | 11.3; 0.2%, 0.5% | - |
| tet_p3_mg_mfnk_run | same | 12.3; **7.9%**, 1.7% | 10.1; 1.8%, 0.5% | 10.3; 2.9%, 0.5% |

Step times leave out the first step. The harness confirms the published shares at 4 threads. It is not a good
guide to the real examples: its serial ILU and p-multigrid smoothing make the solve far more
expensive, and it hardly gets faster from 4 to 32 threads.

## 5. Q7: repeated symbolic factorization in `xmhd_2d`

**Confirmed.** Every preconditioner rebuild calls `pre%update(.TRUE.)` (`xmhd_2d.F90` lines 362 and 563), which
redoes the symbolic step although the sparsity pattern is fixed. That is every step for harris_sheet (`pre_freq=1`),
and every 4 steps for rayleigh_taylor_2d.

| Case (1 thread) | Symbolic per rebuild [s] | Numeric per rebuild [s] | Symbolic share of the run |
|---|---|---|---|
| harris_sheet | 0.43 | 0.81 | 2.3% |
| rayleigh_taylor_2d | 0.80 | 3.19 | 5.0% |

It is worth fixing in C2, but it ranks well below the serialized loops. It will matter more
once those are fixed, and for cuDSS, whose analysis step should run once per pattern.

## 6. Plan assumptions these data contradict

| Plan text | Finding |
|---|---|
| Recommendation 4 and 2.3: solve 85-92%, residual 5-8% | True for the harness only. Real examples: solve 61-86%, residual 14-36% |
| 2.3: residual about 10-15% of an outer iteration at p = 2, 7% at p = 3 | 19-36% at p = 2, 14-26% at p = 3 |
| Stage 3 gate and its 7-12x limit | At most 4.7x against threads; 2x against the best CPU setup is not reachable with the residual on the CPU |
| 6.2: "best CPU settings" not specified | Use 32 ranks x 1 thread for MUG and 32 threads for ThinCurr |
| 1.4 and its gate: LU matters for harris_sheet | 4-21% of the run; residual and Jacobian dominate |
| Section 7: Q7 is the open 2D question | The serialized 2D loops cost much more. Suggest adding them to C2 |
| 3.5 rule 7: avoid private `INTENT(out)` | Only fails with `teams loop` |
| Section 4: "A100, 40 or 80 GB" | This one has 40 GB, so L plus its inverse must stay below about N = 50,000 |
| Stage 2 gate: assembly at least 5x | Uncertain for HODLR while ACA+ compression stays on the CPU: the limit is 3.7-9x |

## 7. How to repeat

`<build>` is the GCC build directory. Run each command inside a SLURM job with explicit CPUs, memory and
time, for example `srun -c 32 --mem=100G --time=00:30:00`. GPU jobs also need `--gres=gpu:a100:1`.

```bash
# Libraries and configuration (then run config_cmake.sh, make, make install)
python build_libs.py --nthread=16 --build_umfpack=1 --build_superlu=1 --build_arpack=1 --build_mpich=1 \
  --oblas_threads --oft_build_tests=1 --oft_build_examples=1
# Compiler probe
src/utilities/gpu_probe/run_probes.sh build nvhpc <dir>
src/utilities/gpu_probe/run_probes.sh run <dir>                     # on the GPU
# MUG examples and ThinCurr, with profiling (run with no arguments for help)
export OFT_BUILD=<build> BENCH_DIR=<output dir> MPIEXEC=<MPICH mpiexec> PYTHON=<python>
src/utilities/gpu_bench/run_bench.sh setup
src/utilities/gpu_bench/run_bench.sh mug Spheromak_tilt:22:32:1 Spheromak_tilt:22:1:32    # case:steps:ranks:threads
src/utilities/gpu_bench/run_bench.sh thincurr hodlr 32 16 8                               # or direct, freq, regcoil
src/utilities/gpu_bench/run_bench.sh report $BENCH_DIR/Spheromak_tilt_np32_omp1 2         # leave out 2 steps
# PR 457 harness, from benchmarks/xmhd_qcache at c466aae4
OMP_PROC_BIND=close OMP_PLACES=cores python run_bench.py --build-dir <build457> --threads 32 --tag t32
```

- Steps run: 22 for Spheromak_tilt and slab_recon, 12 for Spheromak_heating, 6 for harris_sheet, 9 for rayleigh_taylor_2d.
- Shares were taken after skipping 2 steps for the 3D cases and 1 step for the 2D cases.
- The scripts were tidied after the measurements. They reproduce the reported shares from the saved profiles to
  within 0.1 percentage points, and a new run of Spheromak_tilt on 32 ranks gave the same step time.
- Build OFT with `-g` added to the compiler flags (`CFLAGS`, `CXXFLAGS`, `FFLAGS`) so that samples can be resolved.
- When running an example by hand, give `oft_in.xml` on the command line. Otherwise the solver settings are ignored.

## 8. Not done

- NVHPC was tested without MPI. TokaMaker and Marklin tests were not run.
- GCC offload, Flang and cuDSS were not tested (not installed).
- Most timings are single runs. Step times within a run vary by 1-2% at a fixed iteration count, and a
  repeat of Spheromak_tilt agreed within 1%.
- gyro_gravitational (listed in plan section 6.2) was not timed; it was not part of this request.
