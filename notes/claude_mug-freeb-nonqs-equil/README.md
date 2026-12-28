# MUG 3D Free-Boundary MHD Equilibrium & Self-Consistent Bootstrap Campaign

## Overview

This folder archives the Markdown reports and handoff documents from the multi-campaign development of a high-order (`H(curl) + Grad(H^1)` and Lagrange comparison) 3D free-boundary resistive MHD fixed-point equilibrium solver in OFT-MUG (`xmhd_equil`, `xmhd_freeb`, `xmhd_equil_diag`), coupled to analytical Redl–Landreman and kinetic ambipolar SFINCS bootstrap current, external RF/ECCD current drive, and multi-period Biot–Savart / harmonic Neumann free-boundary updates.

## Branches & Commits

- **Base code branch:** `origin/claude/mug-freeb-nonqs-equil`
  - `99d62cf6` — Campaign 1: Self-consistent 3D MHD fixed-point equilibrium & Redl bootstrap solver (`xmhd_equil.F90`, `xmhd_equil_diag.F90`, `neoclassical_utils.F90`, `MUG_ncsx_equil.F90`)
  - `8e4852ee` — Campaigns 2A, 2B, & Post-Gate-C Follow-Up: Free-boundary Biot–Savart/harmonic lift (`xmhd_freeb.F90`), Lagrange representation benchmark (`xmhd_equil_lag.F90`), dynamical quiescence driver (`MUG_equil_quiesce.F90`), weak-form `MRX`/`VMEC` force-balance diagnostics, hierarchical $p$-MG tracer preconditioner, RF/ECCD current drive, closed-loop fixed-$I_p$ control, CSR GPU matrix export, `STRUMPACK` factor-update fix, and full OpenMP parallelization of `1×16` auxiliary kernels (`freeb_level2_update`, `equil_trace_surfaces`, `equil_eval_diagnostics`, `equil_volume_binning`, `equil_project_profiles`).
- **Follow-on qcache + hex sum-factorization branch:** `origin/claude/mug-equil-qcache-sumfac`
  - `c507c165` — Merge PR #457 (`origin/claude/xmhd-qcache-final`, quadrature-point cache `fem_quad_cache.F90`) preserving Block-Schur, `xmhd_si`, and `temp_scale`.
  - `efbafef5` — Implement 3D tensor-product sum-factorization for hexahedral Lagrange, $H^1$, and $H(\mathrm{curl})$ elements in `src/fem/fem_quad_cache.F90` (including fused `*_both` kernels and L1-blocked batched Jacobian contraction `fem_qcache_accum_mat`), wire into `src/physics/xmhd.F90`, and port PR #457 `qcache` + sum-factorization into `src/physics/xmhd_equil.F90` (`72/72` PR #457 pytest pass; `24×` faster cubic Hex residual evaluation; `4.18×` faster full 3-stage NCSX `li383` `p=2→3` pipeline, `824.7 s → 197.4 s`).
- **Core untouched on base branch:** `src/physics/xmhd.F90` and `src/physics/xmhd_lag.F90` remain unmodified on `claude/mug-freeb-nonqs-equil`.

## Document Index

### Reports (Chronological)
1. `mug_ncsx_heating_ryzen_report.md` — Initial NCSX heating-to-equilibrium workstation benchmarks (Campaign 0).
2. `mug_ncsx_bootstrap_equil_report.md` — Fixed-boundary NCSX self-consistent equilibrium & Redl–Landreman bootstrap validation (Campaign 1).
3. `mug_freeb_nonqs_equil_report.md` — Free-boundary tokamak & W7-X non-QS equilibria, ambipolar SFINCS coupling, and `H(curl)+Grad(H^1)` vs. Lagrange / Tet vs. Hex representation study (Campaign 2A).
4. `mug_gap_closure_report.md` — Referee-proof gap-closure suite across Gates A, B, and C: curved-$Q_2$ Hex convergence to `< 2%` strong force balance, W7-X SFINCS/VMEC++ verification, dynamical quiescence, tangent sensitivity, and `WP6.2` solver profiling (Campaign 2B).
5. `mug_post_gatec_followup_report.md` — Post-Gate-C Follow-Up (`FU-1`–`FU-6`) plus `<row_perm>F</row_perm>`, `FP32` LU preconditioning (`SuperLU`/`SuperLU-DIST`), full `1×16` OpenMP parallelization, and PR #457 quadrature-point cache + hex tensor-product sum-factorization (`4.48×` Tet `p = 3` and `15.96×` Hex `p = 3` end-to-end speedups over `UMFPACK 16×1`; direct 1-to-1 NCSX `li383` benchmark vs. open-source `MRX` down to `197.4 s` full `p=2→3` cold-start vs. `190.2 s` MRX CPU; W7-X $\beta = 3.5\%$ counter-ECCD; fixed-$I_p$ closure & 3D $n = 3$ RMP tokamak vs. 3D FreeB `VMEC++`).

### Handoff Specifications
- `mug_ncsx_bootstrap_equil_handoff.md`
- `mug_freeb_nonqs_equil_handoff.md`
- `mug_gap_closure_handoff.md`
- `mug_post_gatec_followup_handoff.md`

## Hardware & Build Environment

- **CPU:** 16 pinned physical AMD cores (`taskset -c 0-15`, zero swap, single benchmark at a time for timing-sensitive runs).
- **Toolchain:** GCC 16 Release build with MPICH, OpenMP, OpenBLAS, UMFPACK, SuperLU, SuperLU-DIST, `STRUMPACK v8.1.0`, ARPACK, HDF5, METIS (`builds/GCC16_NCSX_EQ/build_release`).
- **Artifacts not committed here:** Raw `.h5`/`.nc`/`.dat` outputs, CSR GPU benchmark matrices, and PNG figures are kept locally under the workstation's untracked `notes/` directories per `notes/README.md`.
