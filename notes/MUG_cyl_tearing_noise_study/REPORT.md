# MUG Cylindrical Tearing Mode: Velocity Noise Reduction & `order=3` H(Curl) Instability Investigation

- **Example branch:** `claude/mug-cyl-tearing-mode-180c00` on `hansec/OpenFUSIONToolkit` (updated at commit `c7f90c83`)
- **Benchmark:** Pressureless Bickerton paramagnetic pinch resistive tearing mode ($\lambda_0 a = 3$, $a = 1$, $R_0 = 5/9$, $r_s = 0.3859$, $S = 10^5$, $Pm = 10^{-3}$, `visc_type='kin'`, $\tau_A = 6.4836 \times 10^{-7}\text{ s}$), Section 4.1 of Sovinec et al., *J. Comput. Phys.* 195, 355 (2004).
- **Theory / Reference:** $\Delta' a = 6.722$, CGJ asymptotic $\gamma \tau_A = 2.778 \times 10^{-3}$, NIMROD finite-layer $\gamma \tau_A \approx 2.3 \times 10^{-3}$, exact Newcomb outer eigenfunction $B_r(0)/\max B_r = 0.4891$ (peak at $r = 0.5033$, $B_r(r_s)/\max B_r = 0.6950$).
- **Hardware & Build:** AMD Ryzen AI MAX+ 395 (16 cores / 32 threads, 123 GB RAM), GCC 16, MPICH 4.2.3, PETSc 3.25.2 (MUMPS, SuperLU-DIST, SuperLU, UMFPACK), OpenBLAS 0.3.33, HDF5 1.14.6 (`OMP_NUM_THREADS=1`).

---

## 1. Executive Summary

Starting from the handoff in `handoff_cyl_tearing/HANDOFF.md`, we investigated the mesh-scale velocity noise in `src/examples/MUG/Cyl_tearing` across mesh topology, preconditioners/time steps, equilibrium $\mathbf{B}_0$ projection, field representation (`xmhd` vs `xmhd_lag`), and polynomial order (`order=2` vs `order=3`), and then diagnosed the `order=3` core instability in `xmhd` (`H(Curl)+Grad(H^1)`).

Key outcomes:

1. **Probe aliasing fixed (`MUG_cyl_tearing.F90`):** Increased `cyl_probe` polar grid from `nth = 8` (aligned with mesh vertex spokes, aliasing $m = n_\theta \pm 1$ directly into $m = 1$) to `nth = 180` with a half-step offset `(j - 0.5) * 2*pi / 180`. On the baseline 32×32 mesh this corrected `Vpar_frac` from `0.68` (aliased) to `0.441` (true) and revealed the true $V_r(m=1)$ profile.
2. **Smooth parametric 5-block O-grid mesh (`create_mesh.py`, `cyl_mesh=F`):** Replacing the tiny `rc = 0.08` unstructured core and heavily packed rings (aspect ratio ~10 at $r_s$) with a smooth butterfly O-grid (`rc = 0.25–0.28`, mild radial grading, aspect ratio `1.4–1.7` at $r_s$) and writing smooth analytic quadratic `ho_info` nodes (avoiding the curvature step discontinuity of `cyl_mesh=T` at `r = cyl_rmin`) removed a spurious $\delta V_z$ ring at $r = r_c$ and cut `Vpar_frac` by nearly 2× at $n_\theta = 64$.
3. **Distributed MUMPS vs iterative solvers:** Distributed MUMPS at `dt = 20 τ_A` (150 steps, 1 factorization + 1 GMRES iter/step) is ~50–100× faster than iterative solvers at smaller `dt` and avoids SuperLU-DIST's 32-bit index overflow at `order=3`. Single-level cell-overlap RAS (`overlap=1`, FP64 UMFPACK) did converge at `dt = 1 τ_A` (~103–117 GMRES iters/step), but advancing to `3000 τ_A` would take ~7 h vs ~3–11 min with MUMPS at `dt = 20 τ_A`.
4. **Dual `order=2` examples committed on a shared `nth = 96` smooth O-grid (`c7f90c83`):**
   - `MUG_cyl_tearing` (`xmhd`, `H(Curl)+Grad(H^1)`): 10m50s, 6.30 GB/rank (16 ranks), $\gamma\tau_A = 2.249 \times 10^{-3}$, `Vpar_frac = 0.0229` (19× reduction), `ring_m1 = 0.988`, sidebands `0.285 / 0.057 / 0.075`.
   - `MUG_cyl_tearing_lag` (`xmhd_lag`, `k_db=5e3`): 4m48s, 4.76 GB/rank (16 ranks), $\gamma\tau_A = 2.388 \times 10^{-3}$, `Vpar_frac = 0.0588`, `ring_m1 = 0.999`, sidebands `0.080 / 0.016 / 0.023`.
5. **Root cause & fix of the `order=3` `H(Curl)+Grad(H^1)` core instability (major finding):**
   - The `order=3` core instability (`Kfrac = 0.9999`) is **not** a bug in the hex `H(Curl)` or `H1` basis functions, curl formulas, inter-element continuity, or quadrature.
   - Instead, the `order=3` `H(Curl)+Grad(H^1)` mass matrix (`hcurl_grad_getmop`) has single-cell condition number $\kappa \approx 5.3 \times 10^7$ in the core (`min_eig = 9.19e-9`, `max_eig = 0.483`). In `MUG_cyl_tearing.F90`, the CG projection uses `minv%its = -2`, which exits as soon as the CG energy functional hits floating-point stagnation (`f >= fold` in `src/lin_alg/native_solvers.F90:538`), stopping prematurely around iteration 1000–1323 at residual `~7e-8`. Because $\sqrt{\kappa} \sim 10^4$, the unconverged small-eigenvalue modes inject a large spurious current error in the core (`core_max |dJ0| = 0.403`, ~13% of $|\mathbf{J}_0| = 3$; global `rel |J0xB0| = 1.60e-3` on `ogrid_32_smooth` and `5.47e-3` on the original Cubit 32×32 mesh).
   - Replacing CG with an exact distributed MUMPS LU solve for the `B0` projection reduces `rel |J0xB0|` by **32×** on `ogrid_32_smooth` (`1.60e-3 -> 4.97e-5`) and **108×** on the original Cubit 32×32 mesh (`5.47e-3 -> 5.06e-5`), **completely eliminating the core instability on both meshes**.
   - At **`order=3`** on a compact 4,608-cell smooth O-grid (`ogrid_32_opt_nz2`, `nth = 32`, `nz = 2`, $\Delta r = 0.018$ at $r_s$), **both** `xmhd` (with exact LU `B0` projection) and `xmhd_lag` achieve virtually noiseless solutions:
     - `xmhd` (`order=3`): **10m22s**, 7.74 GB/rank, $\gamma\tau_A = 2.339 \times 10^{-3}$, `Vpar_frac = 2.00e-4` (**2,200× reduction**), `ring_m1 = 1.000`, sidebands **`0.000 / 0.000 / 0.000`**, $B_r(0)/\max B_r = 0.50$.
     - `xmhd_lag` (`order=3`, `k_db=2e3`): **6m18s**, 6.78 GB/rank, $\gamma\tau_A = 2.342 \times 10^{-3}$, `Vpar_frac = 3.55e-5` (**12,400× reduction**), `ring_m1 = 1.000`, sidebands **`0.000 / 0.000 / 0.001`**, $B_r(0)/\max B_r = 0.49$.

---

## 2. Master Comparison Table

All full runs below use `visc_type='kin'`, `dt = 20 τ_A` (`1.3e-5 s`), `150` steps, unaliased 180-angle polar probes, and distributed MUMPS (`OMP_NUM_THREADS=1`). Sideband/$m_1$ is the ratio of the largest $m \ge 2$ harmonic to $m = 1$ on the 180-point ring at $r = 0.42$.

| Run | Module | Order | `B0` proj | Full cells (`nz`) | Wall Time (ranks) | Peak RSS/rank | $\gamma\tau_A$ (last) | `Vpar_frac` | `ring_m1` | Sideband/$m_1$ ($V_r / V_\theta / V_z$) | $B_r(0)/\max B_r$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Baseline (old Cubit 32×32) | `xmhd` | 2 | CG `its=-2` | 4,352 (2) | 5m01s (8) | 2.55 GB | `2.252e-3` | `4.41e-1` | `0.359` | `3.774 / 0.704 / 0.989` | `0.39` |
| `ogrid_64_mild` (`cyl_mesh=T`) | `xmhd` | 2 | CG `its=-2` | 8,704 (2) | 5m37s (16) | 3.24 GB | `2.250e-3` | `9.55e-2` | `0.850` | `0.736 / 0.198 / 0.297` | `0.39` |
| `ogrid_64_smooth` (`cyl_mesh=F`) | `xmhd` | 2 | CG `its=-2` | 8,704 (2) | 5m49s (16) | 3.72 GB | `2.250e-3` | `5.36e-2` | `0.858` | `0.716 / 0.195 / 0.289` | `0.39` |
| `ogrid_96_smooth` (`cyl_mesh=F`) | `xmhd` | 2 | CG `its=-2` | 15,360 (2) | 10m50s (16) | 6.30 GB | `2.249e-3` | `2.29e-2` | `0.988` | `0.285 / 0.057 / 0.075` | `0.39` |
| `ogrid_32_smooth` (`order=3`) | `xmhd` | 3 | CG `its=-2` | 2,688 (2) | ~8m (16) | — | `4.79e-3` *(spur.)* | — | `0.023` | *(core KE instability, `Kfrac=0.9999`)* | — |
| `ogrid_32_smooth` (`order=3`) | `xmhd` | 3 | **MUMPS LU** | 2,688 (2) | 5m50s (16) | 3.91 GB | `2.344e-3` | `2.19e-3` | `0.999` | `0.002 / 0.008 / 0.022` | `0.50` |
| **`ogrid_32_opt` (`order=3`)** | **`xmhd`** | **3** | **MUMPS LU** | **4,608 (2)** | **10m22s (16)** | **7.74 GB** | **`2.339e-3`** | **`2.00e-4`** | **`1.000`** | **`0.000 / 0.000 / 0.000`** | **`0.50`** |
| `ogrid_64_smooth` (`k_db=154`) | `xmhd_lag` | 2 | CG diag | 8,704 (2) | 2m46s (16) | 2.40 GB | `2.62e-2` *(spur.)* | — | `0.000` | *($m=4$ corner mode, `k_db` too small)* | — |
| `ogrid_64_smooth` (`k_db=3e4`) | `xmhd_lag` | 2 | CG diag | 8,704 (2) | 2m43s (16) | 2.80 GB | `2.511e-3` | `6.36e-2` | `0.964` | `0.231 / 0.112 / 0.137` | `0.51` |
| `ogrid_96_smooth` (`k_db=5e3`) | `xmhd_lag` | 2 | CG diag | 15,360 (2) | 4m48s (16) | 4.76 GB | `2.388e-3` | `5.88e-2` | `0.999` | `0.080 / 0.016 / 0.023` | `0.51` |
| `ogrid_32_smooth` (`k_db=3e4`) | `xmhd_lag` | 3 | CG diag | 2,688 (2) | 3m34s (16) | 4.18 GB | `2.376e-3` | `5.00e-5` | `1.000` | `0.000 / 0.002 / 0.003` | `0.49` |
| `ogrid_32_smooth` (`k_db=3e3`) | `xmhd_lag` | 3 | CG diag | 2,688 (2) | 3m28s (16) | 3.86 GB | `2.370e-3` | `6.22e-5` | `1.000` | `0.000 / 0.002 / 0.003` | `0.49` |
| `ogrid_32_smooth` (`k_db=3e3`, `nz=3`) | `xmhd_lag` | 3 | CG diag | 4,032 (3) | 6m05s (16) | 7.42 GB | `2.370e-3` | — | — | *(0.004% shift vs `nz=2`)* | — |
| `ogrid_32_layer` (`k_db=5e3`) | `xmhd_lag` | 3 | CG diag | 4,480 (2) | 9m30s (8) | 10.8 GB | `2.341e-3` | `3.61e-5` | `1.000` | `0.000 / 0.000 / 0.001` | `0.49` |
| **`ogrid_32_opt` (`k_db=2e3`)** | **`xmhd_lag`** | **3** | **CG diag** | **4,608 (2)** | **6m18s (16)** | **6.78 GB** | **`2.342e-3`** | **`3.55e-5`** | **`1.000`** | **`0.000 / 0.000 / 0.001`** | **`0.49`** |

---

## 3. Physics of the Velocity Noise & Probe Aliasing

In linear pressureless MHD (`xmhd_lin_run`), the parallel component of the linearized Lorentz force is:

$$\hat{\mathbf{b}}_0 \cdot (\delta \mathbf{J} \times \mathbf{B}_0 + \mathbf{J}_0 \times \delta \mathbf{B}) = -\frac{(\mathbf{J}_{0,h} \times \mathbf{B}_{0,h}) \cdot \delta \mathbf{B}}{|\mathbf{B}_{0,h}|}$$

Although $\mathbf{J}_0 \times \mathbf{B}_0 = 0$ analytically, the discrete residual $\mathbf{J}_{0,h} \times \mathbf{B}_{0,h} \ne 0$ drives two distinct noise signatures in $\delta \mathbf{V}$:

1. **Azimuthal $m = n_\theta \pm 1$ sidebands:** The $m = n_\theta$ azimuthal element-periodic error in $\mathbf{J}_{0,h} \times \mathbf{B}_{0,h}$ beats with the $m = 1$ perturbation $\delta\mathbf{B}$, driving $m = n_\theta \pm 1$ parallel flows.
2. **Radial cell-periodic ripples in the $m = 1$ harmonic itself:** Because $\mathbf{J}_{0,h} = \nabla \times \mathbf{B}_{0,h}$ has one lower polynomial degree in $r$ than $\mathbf{B}_{0,h}$ and jumps across radial element faces, the axisymmetric ($m = 0$) radial error of period $\Delta r$ in $\mathbf{J}_{0,h} \times \mathbf{B}_{0,h}$ beats with the $m = 1$ $\delta\mathbf{B}$ to drive $\Delta r$-periodic ripples in $V_z(m=1)$ and $V_r(m=1)$.

With the original `nth = 8` polar probe grid aligned to vertex spokes, $m = n_\theta \pm 1$ aliased directly into $m = 1$. Changing to `nth = 180` with half-step offset `(j - 0.5) * 2*pi / 180` removes aliasing for all $n_\theta \le 178$.

---

## 4. Mesh Engineering: Smooth Parametric O-Grid (`create_mesh.py`)

Note: `/opt/Cubit/Cubit-17.10/bin/cubitx` and its Python 3 module failed to load on this host due to a missing system `libGLU.so.1`. We instead built a parametric Python HEX27 generator (`create_mesh.py`) using `OpenFUSIONToolkit.meshing.write_native_mesh` that constructs a 5-block butterfly O-grid core (rounded square via blended elliptical-disc map, 4 transition blocks with ~120° corners) surrounded by concentric annular rings aligned with $r_s = 0.3859$, and validated all meshes with `check_geom`:

- `ogrid_32_smooth_nz2` (`nth=32`, 2,688 full cells): `min detJ/max detJ = 0.648`, wall error `2.69e-6`.
- `ogrid_64_smooth_nz2` (`nth=64`, 8,704 full cells): `min detJ/max detJ = 0.793`, wall error `1.68e-7`.
- `ogrid_96_smooth_nz2` (`nth=96`, 15,360 full cells): `min detJ/max detJ = 0.828`, wall error `3.32e-8`, aspect ratio `1.43` at $r_s$.

**Curvature discontinuity at `cyl_rmin`:** Loading an O-grid with `cyl_mesh=T, cyl_rmin = rc - 0.001` causes `native_add_quad` to project faces/edges with $r_{\text{avg}} > r_{\min}$ onto circles while leaving nodes immediately inside $r_c$ straight. This curvature step produced a distinct spurious $\delta V_z$ ring at $r = r_c = 0.25$ in `ogrid_64_mild`. Writing smooth analytic quadratic mid-edge, mid-face, and cell-center coordinates directly into `mesh/ho_info` and loading with `cyl_mesh=F` eliminated the ring completely and reduced `Vpar_frac` from `0.0955` to `0.0536`.

---

## 5. Preconditioner & Time-Step Study

We benchmarked distributed **MUMPS** at `dt = 20 τ_A` against iterative and 2-level p-multigrid preconditioners on `ogrid_32_smooth_nz2` (`xmhd`, `order=2`, 8 ranks, `gmres_ninner=60`, `gmres_maxits=120`, `lin_tol=1e-9`, 3 steps) and `ogrid_64_smooth_nz2` (16 ranks):

| Preconditioner | `dt` ($\tau_A$) | Result (3-step test on `ogrid_32_smooth_nz2`) | Notes |
|---|---|---|---|
| 2-level p-MG (`minlev=2`, RAS `overlap=1` FP64 UMFPACK + coarse MUMPS) | 20 | Stalled at iter 120 (`rel_res = 2.2e-2`) | 86 s/step |
| 2-level p-MG (same) | 5 | Stalled at iter 120 (`rel_res = 7.4e-3`) | 75 s/step |
| 2-level p-MG (same) | 1 | Step 1: 120 its (`2.3e-5`), Step 2 failed | 41 s/step |
| Single-level RAS (`overlap=1`, `overlap_mode=cell`, FP64 UMFPACK) | 5 | Stalled at iter 120 (`rel_res = 7.4e-2`) | 28 s/step |
| Single-level RAS (`overlap=1`, `overlap_mode=cell`, FP64 UMFPACK) | 1 | **Converged: 111, 117, 103 its** | 8.4 s/step, 2.46 GB/rank; 3000 steps $\approx$ 7 h |
| Single-level RAS (`overlap=1`, `overlap_mode=cell`, FP64 ILU) | 1, 0.5 | Stalled at iter 120 (`1.6e-2`, `1.2e-2`) | 13 s/step |
| Distributed **MUMPS** (`<package>mumps</package><distributed>T</distributed>`) | 20 | **Converged: 1 iter/step** | 18–70 s factor once, 1–3 s/step; 150 steps in 3–11 min |

Because the linear system is constant across all 150 steps (`xmhd_prefreq=1000`), distributed MUMPS at `dt = 20 τ_A` dominates iterative solvers by ~50–100× in wall time and scales cleanly on this workstation.

---

## 6. $H(\text{curl})$ Equilibrium Projection Diagnostic (`order=2`)

To test whether the `order=2` `H(Curl)` velocity noise could be reduced without changing mesh or FE order, we modified the `B0` projection to minimize the $H(\text{curl})$ inner product:

$$(M + \alpha W) \mathbf{B}_{0,h} = (\mathbf{B}_0^{\text{exact}}, \mathbf{w}) + \alpha (\mathbf{J}_0^{\text{exact}}, \nabla \times \mathbf{w})$$

on `ogrid_32_smooth_nz2` (`order=2`):

| $\alpha$ | `rel \|J0 x B0\|` | `rel \|dB0\|` | `rel \|dJ0\|` |
|---|---|---|---|
| `0` (standard $L^2$) | `6.137e-4` | `3.439e-5` | `1.401e-3` |
| `1e-3` | `6.060e-4` | `3.503e-5` | `1.367e-3` |
| `1e-2` | `6.060e-4` | `3.535e-5` | `1.367e-3` |
| `1e-1` | `7.924e-4` | `3.543e-4` | `1.370e-3` |

Pure $L^2$ projection is already within 1.3% of the best-possible `J0` approximation floor of `order=2` `H(Curl)`. Thus reducing noise further requires either higher $n_\theta$, `xmhd_lag`, or higher FE order (`order=3`).

---

## 7. Lagrange-Only (`xmhd_lag`) Comparison

`xmhd_lag` represents $\mathbf{B}$ in $C^0$ vector Lagrange elements (matching NIMROD) with diffusive divergence cleaning `k_db`, eliminating the `order+1` `Grad(H^1)` block (30% fewer total DOFs at `order=2`, ~2× faster MUMPS solve, ~25–30% less memory).

- **`k_db` scaling:** Must be scaled to $O(0.1\text{--}1 \times h V_A)$ (here $h V_A \approx 3 \times 10^4\text{ m}^2/\text{s}$). `k_db = 154` allowed an $m = 4$ instability at the 3-valence O-grid corners (`gtA = 2.62e-2`), whereas `k_db = 2e3–3e4` is completely clean and insensitive (`k_db = 3e3` vs `3e4` at `order=3` changed $\gamma\tau_A$ by only 0.25%: `2.370e-3` vs `2.376e-3`, with `Div Error = 7.1e-15`).
- **Axial dispersion (`order=2` vs `order=3`):** At `order=2, nz=2` (4 quadratic elements per wavelength), axial dispersion shifts $B_r(0)/\max B_r$ from the exact Newcomb value `0.489` down to `0.39` in `xmhd` (`gtA = 2.25e-3`, shifting +3% at `nz=3`). At `order=3, nz=2` (4 cubic elements per wavelength), both `xmhd_lag` and fixed `xmhd` match Newcomb's $B_r(r)$ (`0.49–0.50`) and `nz=2` vs `nz=3` agrees to 4 digits (`2.3702e-3` vs `2.3701e-3`, 0.004% difference).

---

## 8. Root Cause & Fix of the `order=3` `H(Curl)+Grad(H^1)` Core Instability

### 8.1 Initial Reproduction & Ruling Out Core FEM Bugs

Running `MUG_cyl_tearing` (`xmhd`, `order=3`, `minlev=4`) on `ogrid_32_smooth_nz2` (`nz=2`, `rc=0.25`) reproduced the exact instability from `HANDOFF.md` (`gtA = 4.79e-3`, `Kfrac = 0.9999`, localized in the core), proving it was **not** specific to `nz=1` or the tiny `rc = 0.08` Cubit core.

A standalone diagnostic (`diag_o3` / `check_o3_cause`) on `ogrid_32_smooth_nz2` at `order=2` and `order=3` ruled out all four core FEM hypotheses:

1. **Analytic curl (`oft_hcurl_ceval_all`) vs finite-difference curl of `oft_hcurl_eval_all`:** `max rel err = 3.63e-8` across all 88 local DOFs (`order=3`).
2. **Analytic H1 gradient (`oft_h1_geval_all`) vs finite-difference gradient (`order=4`):** `max rel err = 1.56e-10` across all 125 local DOFs.
3. **Inter-element tangential continuity across all interior faces (core and rings):** `H(Curl)` max jump `1.56e-6` (core) / `6.79e-6` (rings), `nbad = 0`; `Grad(H^1)` max jump `3.59e-6` (core) / `1.45e-5` (rings), `nbad = 0`.
4. **Quadrature order:** `hc%quad%order = 7` uses 8×8×8 = 512 Gauss points (`h1%quad%order = 9` uses 729). Single-cell `H(Curl)+Grad(H^1)` mass matrix eigenvalues were identical to 4 digits for `qord = 5, 7, 9, 11`.

### 8.2 Smoking Gun: Ill-Conditioned `H(Curl)+Grad(H^1)` Mass Matrix + Premature CG Exit (`its = -2`)

Measuring the `B0` projection error at `order=2` vs `order=3` revealed the smoking gun immediately:

- `order=2` (`cg_its = -2`): `rel |dB0| = 3.44e-5`, `rel |dJ0| = 1.40e-3`, `rel |J0xB0| = 6.14e-4`
- `order=3` (`cg_its = -2`): `rel |dB0| = 1.06e-5`, `rel |dJ0| = 1.54e-3` *(worse!)*, `rel |J0xB0| = 1.60e-3` *(2.6× worse!)*

Two facts explain why:

1. **Extreme mass-matrix conditioning at `order=3`:** The single-cell `H(Curl)+Grad(H^1)` mass matrix (`hc%nce = 88`, `h1%nce - 8 = 117`) has `min_eig = 9.19e-9`, `max_eig = 0.483` ($\kappa_{\text{cell}} \approx 5.3 \times 10^7$) in a core cell (vs `min_eig = 2.35e-7`, `max_eig = 0.833`, $\kappa_{\text{cell}} \approx 3.5 \times 10^6$ in a ring cell), and even higher global conditioning.
2. **Premature CG termination (`its = -2`):** In `src/lin_alg/native_solvers.F90:538`:
   ```fortran
   if(its==-2.and.f>=fold)exit
   ```
   When $\kappa(M) \sim 10^8$, the CG energy functional $f = \frac{1}{2} u^T M u - u^T b$ hits FP64 round-off stagnation (`f >= fold`) around iteration 1000–1323 while the residual is still $\|r\|/\|u\| \approx 7 \times 10^{-8}$. With $\sqrt{\kappa} \sim 10^4$, the unconverged small-eigenvalue modes in the core leave a massive pointwise error in $\mathbf{J}_0 = \nabla \times \mathbf{B}_0$:
   - On `ogrid_32_smooth` (`cg_its = -2`, 1323 iters): `core_max |dJ0| = 0.403` (~13% of $|\mathbf{J}_0| = 3$!), `core_rms = 2.62e-3`.
   - Removing `f >= fold` (`cg_its = -3, rtol = 1e-10`) caused CG+ILU to grind for >4 minutes without converging on the $\kappa \sim 10^8$ matrix.

### 8.3 Verification of the Fix on Both Meshes

Replacing CG with a distributed MUMPS LU solve for the `B0` and `dB` projections completely eliminated the `order=3` core instability on **both** the new smooth O-grid and the **original Cubit 32×32 mesh**:

| Mesh (`order=3`, `xmhd`) | `B0` solver | `rel \|dB0\|` | `rel \|dJ0\|` | `rel \|J0 x B0\|` | Run result |
|---|---|---|---|---|---|
| Original Cubit 32×32 (`nz=2`) | CG `its=-2` | `4.08e-5` | `5.92e-3` | `5.47e-3` | Unstable: `Kfrac = 0.465` by step 40, climbing rapidly |
| Original Cubit 32×32 (`nz=2`) | **MUMPS LU** | **`1.24e-6`** (33×) | **`6.37e-5`** (93×) | **`5.06e-5`** (**108×**) | **Clean:** `Kfrac = 0.077`, $\gamma\tau_A = 2.313 \times 10^{-3}$ (40 steps) |
| `ogrid_32_smooth` (`nz=2`) | CG `its=-2` | `1.06e-5` | `1.54e-3` | `1.60e-3` | Unstable: `Kfrac = 0.9999`, $\gamma\tau_A = 4.79 \times 10^{-3}$ |
| `ogrid_32_smooth` (`nz=2`) | **MUMPS LU** | **`1.26e-6`** (8.5×) | **`6.43e-5`** (24×) | **`4.97e-5`** (**32×**) | **Clean:** `Kfrac = 0.090`, $\gamma\tau_A = 2.344 \times 10^{-3}$, `ring_m1 = 0.999` |
| `ogrid_32_opt` (`nz=2`) | **MUMPS LU** | **`1.23e-6`** | **`5.83e-5`** | **`4.95e-5`** | **Clean:** `Kfrac = 0.084`, $\gamma\tau_A = 2.339 \times 10^{-3}$, `ring_m1 = 1.000`, sidebands **`0.000/0.000/0.000`** |

---

## 9. Mode Structure Progression

### Baseline: Old Cubit 32×32 (`xmhd`, `order=2`, unaliased probes)
![Baseline 32x32](figures/mode_base32.png)

### Shared `nth=96` Smooth O-Grid (`order=2`): `xmhd` vs `xmhd_lag` (currently committed on `claude/mug-cyl-tearing-mode-180c00`)
![O-grid 96 H(Curl) order=2](figures/mode_ogrid96_hcurl_o2.png)
![O-grid 96 Lagrange order=2](figures/mode_ogrid96_lag_o2.png)

### Compact `nth=32` Layer-Refined Smooth O-Grid (`ogrid_32_opt_nz2`, `order=3`): `xmhd` (exact LU `B0`) vs `xmhd_lag`
![O-grid 32 opt H(Curl) order=3](figures/mode_ogrid32_opt_hcurl_o3.png)
![O-grid 32 opt Lagrange order=3](figures/mode_ogrid32_opt_lag_o3.png)

---

## 10. Recommendations / Follow-ups

1. **Consider switching the `Cyl_tearing` examples to `order=3` on `ogrid_32_opt_nz2` (4,608 full cells, ~840 KB mesh):**
   - Requires using a direct LU (or multigrid-preconditioned) solve for the `B0`/`dB` `hcurl_grad_getmop` projections in `MUG_cyl_tearing.F90` instead of `bjacobi+ilu` CG with `its = -2`.
   - Compared to the committed `order=2, nth=96` mesh (15,360 cells, 2.8 MB):
     - Both `xmhd` and `xmhd_lag` run in **6–10 min** (6.8–7.7 GB/rank on 16 ranks; ~3.5–5.8 min and ~3.9 GB/rank on the slightly smaller 2,688-cell `ogrid_32_smooth_nz2`),
     - Both agree on $\gamma\tau_A$ to **0.12%** (`2.339e-3` vs `2.342e-3`, matching NIMROD's `~2.3e-3` and axially converged at `nz=2`),
     - Both match the exact Newcomb $B_r(r)$ profile (`0.49–0.50` vs `0.489`),
     - Both eliminate azimuthal sidebands (`ring_m1 = 1.000`, sideband/$m_1$ $\le 0.001$) and drop `Vpar_frac` by **2,200×–12,400×**.
2. **Audit `hcurl_grad_getmop` projection solvers across MUG examples/drivers:** Any `H(Curl)+Grad(H^1)` code using `minv%its = -2` with `bjacobi+ilu` at `order >= 3` is vulnerable to silent early exit from `f >= fold` due to the $\kappa \sim 10^8$ condition number of the coupled `H(Curl)`/`Grad(H^1)` mass matrix (especially when `minlev` disables MG). Using `hcurl_grad_getmop_pre` (multigrid) or direct LU avoids this failure mode.
3. **Host Cubit setup:** Installing `libglu1-mesa` on this machine should resolve the missing `libGLU.so.1` if Cubit CLI/Python execution is needed later.
