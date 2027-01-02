---
name: stellamaker-run
description: Configure, run, accelerate, and troubleshoot StellaMaker 3D MHD equilibrium simulations (fixed-boundary, free-boundary, islands/stochastic pressure flattening, VMEC warm-starts, and bootstrap/ECCD runs) in the Open FUSION Toolkit. Use when launching StellaMaker_MRX or MUG_ncsx_equil, choosing mesh/order/profile modes, diagnosing convergence stalls or even-order hex checkerboarding, or interpreting multi-norm force-balance residuals.
---

# Running StellaMaker 3D Equilibria

## 1. Use `run_stellamaker.py` First for Multi-Stage Workflows

Do **not** hand-edit multi-stage namelists or XML preconditioner files when a standard recipe applies. Use `src/examples/StellaMaker/MRX_benchmark/run_stellamaker.py` (also copied into `<build_dir>/examples/StellaMaker/MRX_benchmark/run_stellamaker.py`, stdlib-only CLI) to enforce safe BLAS/OpenMP threading, constant-`dt` LU reuse (`ser_factor = 1.0`), `reset_V = F`, perpendicular subgrid Hartmann stabilization (`xmhd_v_subgrid = 1.5e-3`), XML syntax, and post-stage health checks:

| Goal | Command |
|---|---|
| Production Monolithic `FP32` PTC (`p = 3, p_T = 4` on hexes) | `python3 run_stellamaker.py --exe <exe> --base-in oft.in --recipe monolithic --order 3 --marker-order 4 --precision fp32` |
| Canonical `p = 2 -> p = 3, p_T = 4` (`MUG_ncsx_equil`) | `python3 run_stellamaker.py --exe <exe> --base-in oft.in --recipe two-stage --precision fp32` |
| Same-order Block-Schur $\to$ Monolithic polish (`StellaMaker_MRX` or `MUG_ncsx_equil`) | `python3 run_stellamaker.py --exe <exe> --base-in oft.in --recipe polish --order 3 --marker-order 4 --precision fp32` |
| Island / stochastic pressure flattening (`kperp_matched`, fixed-aniso + LCFS clamp) | `python3 run_stellamaker.py --exe <exe> --base-in oft_li383.in --recipe flatten --profile-mode kperp_matched --order 3 --marker-order 4 --precision fp32 --perp-schedule 1e-6` |
| Warm start from a 3D VMEC equilibrium (`1.5–2.3×` faster) | `python3 run_stellamaker.py --exe <exe> --base-in oft.in --recipe vmec-warm --order 3 --marker-order 4 --precision fp32 --vmec-bin vmec_b3d.bin` |
| Free-boundary Level 1 $\to$ Level 2 open boundary (`MUG_ncsx_equil`) | `python3 run_stellamaker.py --exe <exe> --base-in oft.in --recipe freeb --core-cut 0.65` |

Add `--dry-run` to inspect generated stage inputs and XMLs before launching, `--precision fp64` for canonical `FP64` reference benchmarks, and `--v-subgrid 0` only when targeting an older binary without `xmhd_v_subgrid`.

## 2. Engineering Judgment Decisions (Not Hardcoded in the Script)

### 2.1 Mesh Type, Polynomial Order, and Even-Order Hex Stabilization
- **Curved-$Q_2$ Hexahedra (`grid_order = 2`, `xmhd_hex_sf = T`):** Default for all fixed-boundary 3D stellarators and free-boundary axisymmetric/RMP tokamaks (`3–5×` fewer elements, `24×` faster matrix-free evaluation via sum-factorization).
- **Curved Quadratic Tetrahedra:** Prefer for strongly non-convex 3D modular-coil free-boundary shells (e.g., W7-X 50-coil / NCSX 18-coil with tight $5/5$ divertor lobes) where uniform coarse hex shells under-resolve the concave bean waist.
- **Zero straightened cells:** Check startup output for `Removed curvature in N cells`. If `N > 0`, slightly increase poloidal/radial mesh counts (`nc >= 3, nr >= 2`).
- **Even-order hexahedral subgrid stabilization (`xmhd_v_subgrid = 1.5e-3`):** On hexahedra, $\mathbf{J} = \nabla\times\mathbf{B} \in H(\mathrm{div})_p$ has transverse degree $p - 1$ while $\mathbf{V} \in Q_p^3$ has degree $p$. For even $p \in \{2, 4\}$, the 1D Legendre mode $P_p(\xi)$ is $C^0$-continuous across cell faces ($P_p(\pm 1) = +1$) and orthogonal to degree $p - 1$, placing it in the kernel of discrete Lorentz/induction coupling. Setting `xmhd_v_subgrid = 1.5e-3` adds a cell-local SPD perpendicular subgrid Hartmann term on $(I - \Pi_{p-1})\mathbf{V}_\perp$ that vanishes on $Q_{p-1}^3$, on $\mathbf{V}_\parallel$, and at $\mathbf{V} = 0$, completely eliminating spurious `I_tor` and GMRES stagnation at `p = 2` and `p = 4` (giving uniform `FP64` Monolithic PTC with `18–21` GMRES iterations and `0` retries across `p = 2, 3, 4`).
- **Polynomial order choice:** **`p = 3`** (`p = p_geom + 1`) is the accuracy-per-DOF sweet spot on curved-$Q_2$ hex meshes (since fixed-boundary $Q_2$ wall-shape / Jacobian error caps physical convergence vs. an analytic Fourier wall around $O(h^{2.3\text{–}2.5})$). Use `p = 2` for fast exploratory runs or low-RAM scans, and `p = 4` when pushing weak/parallel force-balance residuals on coarse-to-medium meshes or future $Q_3$/free-boundary geometries.

### 2.2 Choosing the Pressure Closure (`profile_mode`)
- **`marker_lcfs` (equal-volume quantile mapping $p_{\mathrm{VMEC}}(s_V(T))$):** Use for **strictly nested / island-free** cross-code verification against VMEC++ or MRX where exact prescribed $p(\Phi)$ matching is desired. **Warning:** across magnetic islands and stochastic layers, quantile remapping cancels parallel-conduction flattening via $\nabla p = [(dp_{\mathrm{VMEC}}/ds_V)/(dT/ds_V)]\nabla T$.
- **`kperp_matched` (recommended default for islands and stochastic layers):** Solves fixed-anisotropy scalar-scaled SPD anisotropic conduction $\mathbf{K} = \alpha(s_\Phi)(\hat{\mathbf{b}}\hat{\mathbf{b}} + \epsilon\,\mathbf{I}_\perp)$ with volumetric LCFS pinning, traced interior island masking, and floating gradient-matched $p_0$ (reducing identically to $p_0/p_{\mathrm{ref}}(0) = 1.000$ when nested). Pair with decoupled `marker_order = 4` alongside `order = 3` MHD.
- **`transport_target`:** Use for **differentiable free-boundary optimization** (eliminates discrete $s_{\mathrm{LCFS}}$ ray-trace jumps in finite differences) or physical heat-source-driven transport studies. Always pair with `marker_core_cut = 0.65`, `fix_Ip_target = T` (if finite $I_p$), Stage-0 `marker_lcfs` warm-start from vacuum, and staged `perp_ratio` continuation (`1e-5 -> 1e-6 -> 1e-7`) in Block-Schur at fixed `dt = 1.5e-3`, `ser_factor = 1.0`, `nsteps = 1`.

### 2.3 Platform Threading & Sparse Direct LU Backend
- **Always prevent nested BLAS threading:** `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`.
- **Single-node CPU parallelism:** Prefer `1` MPI rank $\times$ OpenMP threads (`ppn = 1`) with shared-memory sparse direct LU (`STRUMPACK` gave the best single-node CPU performance on 16-core AMD Ryzen and Apple M5 Max; on NVIDIA GPUs use `cuDSS` when available).
- **Apple Silicon (Darwin `libgomp`) nuance:** On `order = 2` Block-Schur and moderate-size `p = 3` solves, `OMP_NUM_THREADS = 12` with `VECLIB_MAXIMUM_THREADS = 1` avoids Darwin `libgomp` pthread synchronization contention and beats `16–18` threads.
- **Preconditioner rules:** Always keep `row_perm = F` (unless extreme `eta_vac_ratio > 1000` causes zero pivots), `comp_type = none` (disable BLR/HSS compression), `xmhd_nparts = 1, 1, 1` (1-level cell-mode Additive Schwarz is `3.9–6.4×` slower on MHD and `5–14×` slower on marker-$T$ solves on 1 MPI rank), and `marker_use_mg = F`. Block-Schur (`lower`, `xmhd_si = 0.25`, `nu_visc = 150`, `dt = 2e-3`) cuts RAM `~42%` as a fallback at `p = 3` (use `FP64` or `dt <= 1e-3` / `nu_visc = 300` on high-$B$ fine meshes), while Monolithic `FP32` (`xmhd_si = 0`) is fastest at `p = 3`.

## 3. Troubleshooting Checklist

| Symptom | Likely Cause | Fix |
|---|---|---|
| Spurious `I_tor` (`+40` to `+115 kA`) and `> 1000` GMRES iters on `p = 2` or `p = 4` hexes in Monolithic mode | Even-order Legendre $P_p(\xi)$ continuous face checkerboard mode in the kernel of $H(\mathrm{div})_p$ | Set **`xmhd_v_subgrid = 1.5e-3`** in `&xmhd_options` (default in `run_stellamaker.py`); drops GMRES to `18–21` iters and `|I_tor| < 0.5 kA` |
| `R_FB,c` plateaus around `1.5e-2`–`3e-2` under mesh refinement | Visco-resistive Hartmann floor ($\propto \eta\nu$) or Stage-1 semi-implicit freezing (`xmhd_si = 0.25`) | Switch to Monolithic PTC (`xmhd_si = 0`, $\eta\nu \le 10$, `xmhd_v_subgrid = 1.5e-3`) and verify with $\eta\nu = 5$ |
| Pressure stays elevated across stochastic edge or `p(rho)` becomes overly core-peaked | `marker_lcfs` cancels flattening, or core-heated `transport_target` peaks the core | Use **`profile_mode = 'kperp_matched'`** via `--recipe flatten` |
| Diverted X-point shifts `40–50 mm` inward | Uniform marker source `S = 1` trapping heat on closed axisymmetric X-point null ring | Enable two-pass core-localized marker T (`marker_core_cut = 0.65`) |
| `transport_target` stalls / 5 NL retries from vacuum or at `perp_ratio = 1e-6` | Calibrating `q_coef` on pure vacuum or growing `dt` at high $\kappa_\parallel/\kappa_\perp$ | Use `--recipe flatten --profile-mode transport_target` (Stage-0 `marker_lcfs` warm-start, then Block-Schur at fixed `dt = 1.5e-3`, `ser_factor = 1.0`, `nsteps = 1`) |
| Block-Schur `R_FB` `2–3×` worse than expected across restarts | `reset_V = T` zeroing velocity every outer iteration | Set `reset_V = F` for cold starts, prolongations (`restart_order > 0`), and Block-Schur continuations |
| `iota (0, 0.5, 1)` prints `0.00000` or flat tail for `s > 0.92` | Missing `equil_compute_bootstrap(..., omega=0)` call, or clamped edge lines beyond outermost closed trace | Call `equil_compute_bootstrap` with `omega=0`; mask `s <= 0.92` for profile comparisons |
| Free-boundary tokamak drifts radially | Fixed PF coils have negative vertical-field decay index ($n < 0$) or open-loop $I_p$ | Verify $0 < n(R) < 1.5$, initialize with `tok2d_init_file`, and enable `fix_Ip_target = T` |

## 4. Reporting Standards
- Always report force-balance residuals and relative errors as **raw dimensionless numbers** (e.g., `4.10e-3` strong, `1.52e-3` weak, `2.56e-8` weak squared, `1.00e-3` 3D $\|\Delta\mathbf{B}\|_{L^2}/\|\mathbf{B}\|$) — reserve `%` strictly for physical plasma $\langle\beta\rangle$.
- Report both **strong-form quadrature** (`R_FB,core`, `R_FB,par`) and **weak $L^2$-projected** (`R_weak,p`, `R_weak,gB2^2`) residuals when comparing across codes.
