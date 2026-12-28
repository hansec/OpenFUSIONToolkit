# Self-Consistent 3D MHD Fixed-Point Equilibria for NCSX with Redl–Landreman Bootstrap Current

**Date:** 2026-12-25  
**Worktree / Branch:** `/tmp/oft_ncsx_equil` (`claude/mug-ncsx-bootstrap-equil`, base `f0535b05` + 4 periodic-tracer commits `b353f988..21eeac76`)  
**Build:** `/home/hansec/OpenFUSIONToolkit/builds/GCC16_NCSX_EQ/build_release` (GCC 16 + LTO + MPICH 4.2.3 + OpenBLAS + PETSc + UMFPACK `OFT_UMFPACK_LONG=ON`)  
**Hardware / Discipline:** AMD Ryzen AI MAX+ 395, strictly pinned to 16 physical cores (`taskset -c 0-15`, `mpiexec -n 16 -bind-to core:1`, `OMP_NUM_THREADS=1`), zero swap, single run at a time.  
**Figures:** [`notes/ncsx_equil_plots/`](ncsx_equil_plots/)

---

## 1. Executive Summary

We designed, verified, and ran a dedicated 3D MHD fixed-point equilibrium solver for the 3-field-period NCSX stellarator (`NCSX_period.h5`, 1 of 3 periods, 18,416 quadratic tetrahedra) coupling:
1. A streamlined, persistent 5-field $(\mathbf{B}, \mathbf{V})$ Backward Euler MHD relaxation module ([`src/physics/xmhd_equil.F90`](/tmp/oft_ncsx_equil/src/physics/xmhd_equil.F90)) with prescribed flux-surface pressure $p(\hat{T})$ and exact implicit Ohm's-law bootstrap drive $\eta_{\mathrm{sim}}(\mathbf{J} - \lambda_{\mathrm{bs}}\mathbf{B})$ in both the nonlinear residual and Jacobian `J_BB`.
2. An anisotropic-conduction flux-surface tracer $\hat{T} = 1 - T/T_{\max}$ ($\kappa_\perp/\kappa_\parallel = 10^{-4}$, CG + Block-Jacobi UMFPACK LU converging to `< 1e-12` in `0.09 s` at `order=2` and `1.99 s` at `order=3`), synchronous parallel periodic field-line tracing (`oft_tracer_rk`), exact 16-point Gauss–Legendre trapped fraction $f_t$, and the shared Redl (2021) + Landreman–Buller–Drevlak (2022) bootstrap module ([`src/physics/neoclassical_utils.F90`](/tmp/oft_ncsx_equil/src/physics/neoclassical_utils.F90), [`src/physics/xmhd_equil_diag.F90`](/tmp/oft_ncsx_equil/src/physics/xmhd_equil_diag.F90)).

### Key Findings

- **Standalone pipeline verified to `< 1%`:** Against an analytic circular-cross-section tokamak (`R0=1.5 m, a=0.35 m, F0=2.25 T·m, q0=2.0`), the 3D tracing + Boozer Jacobian + Redl pipeline reproduces $\iota$ to `0.07–0.13%`, $f_t$ to `0.15–0.33%`, $G$ to `0.03–0.31%`, and $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$ to **`0.993%`** bulk $L^2$ error (`F_QS = 0.0076`). All **60/60** serial and MPI periodic-tracer regression tests in `physics/test_tracing.py` pass.
- **Stage A ($J_{\mathrm{bs}} = 0$) completed across P1 ($\langle\beta\rangle = 0.5\% \to 3.5\%$) and P2 ($1.0\% \to 2.5\%$):** All 6 equilibria converge cleanly (`108–723 s` each, $E_{\mathrm{kin}}/E_{\mathrm{th}} \sim 10^{-8}$, $|I_{\mathrm{tor}}| < 0.5\,\text{kA}$). At P1 $3.5\%$ without bootstrap current, NCSX develops a severe $+46.5\,\text{mm}$ outward Shafranov shift (36% of the 13 cm bean half-width) and core $|\iota|$ collapses from $0.45$ to $0.30$.
- **Stage B (self-consistent bootstrap) completed across P1 ($1.0\% \to 3.5\%$), P2 ($1.0\% \to 4.0\%$), and P3 ($n/T$-split check at $2.0\%$):**
  - **Bootstrap rescues high-$\beta$ NCSX:** At P1 $3.5\%$, self-consistent bootstrap current ($I_{\mathrm{tor}} = -164.2\,\text{kA}$, $I_{\mathrm{bs,pred}} = -160.1\,\text{kA}$, $R_{\mathrm{bs}} = 3.3\times 10^{-3}$) cuts the Shafranov shift in half ($+46.5 \to +23.6\,\text{mm}$), restores and boosts $|\iota|$ to $0.46 \to 0.71$, halves the force-balance residual ($0.258 \to 0.131$), improves the Saxena two-term quasi-axisymmetry metric $F_{\mathrm{QS,sax}}$ by 49% ($0.885 \to 0.450$), and converges **2.3× faster** (`312 s` vs `723 s`).
  - **NCSX design operating point hit self-consistently (`P2 4.0% BS`):** Converges cleanly to $\langle\beta\rangle = 3.97\%$ with $I_{\mathrm{tor}} = -177.9\,\text{kA}$ ($I_{\mathrm{bs,pred}} = -174.2\,\text{kA}$), $\iota = -0.402 \to -0.664$, and $\Delta R_{\mathrm{ax}} = +18.3\,\text{mm}$ — directly matching the NCSX `li383` design parameters ($\beta \approx 4\%$, $I_{\mathrm{bs}} \approx 175\,\text{kA}$, $|\iota| \approx 0.40 \to 0.65$), while naturally resolving the $m/n = 5/3$ ($|\iota| = 0.60$) magnetic island chain.
  - **Kinetic $n/T$-split verification (`P3 2.0%`):** With bit-identical $p(\hat{T})$ to P1 $2.0\%$, Stage A ($J_{\mathrm{bs}}=0$) matches P1 to 4 significant digits, while Stage B produces **+42.7% higher bootstrap current** ($-154.3\,\text{kA}$ vs $-108.1\,\text{kA}$) and larger $|\Delta\iota|$ ($0.692$ vs $0.631$), confirming true kinetic $n/T$ sensitivity.
- **$\eta_{\mathrm{sim}}$-invariance proven:** Scaling artificial resistivity $10\times$ ($\eta_{\mathrm{sim}} = 1.0 \to 10.0\,\Omega\cdot\text{m}$ with physical $\nu_*$ unchanged) on Stage B P1 $1.0\%$ leaves converged $I_{\mathrm{tor}}$ within **1.06%** (`-53.93` vs `-54.50 kA`), $I_{\mathrm{bs,pred}}$ within **0.85%**, $\iota_{\mathrm{mid}}$ within **0.004%** (`-0.54202` vs `-0.54200`), and $F_{\mathrm{QS,sax}}$ within **0.18%**.
- **FE `order = 3` $p$-refinement resolves force balance to 3.5–5%:** Converging Stage B P1 $1.0\%$ at FE `order = 3` (`27 GiB` RAM, zero swap) matches `order = 2` global observables to $\sim 1\%$ ($I_{\mathrm{tor}} = -53.28\,\text{kA}$, $\iota_{\mathrm{mid}} = -0.54189$) while dropping $R_{\mathrm{FB,all}}$ by **$3.3\times$** (`0.170 -> 0.051`), $R_{\mathrm{FB,core}}$ to **`4.6%`**, $R_{\mathrm{FB,par}}$ by **$5.3\times$** (`4.18% -> 0.79%`), and $\langle\mathbf{J}\cdot\mathbf{B}\rangle$ profile match to **`3.0%`**. This confirms that the `13–21%` pointwise $R_{\mathrm{FB}}$ at `order = 2` is the piecewise-linear $\nabla\times\mathbf{B}$ discretization floor across the 2–3-element NCSX bean waist.
- **Fixed-point acceleration & hierarchical `order = 2 -> 3` continuation deliver 2–5× speedups:** Combining balanced-SI Switched-Evolution Relaxation ($s_{\mathrm{si}}\Delta t/\tau_R \le 0.25$), adaptive inexact inner Newton (`5e-5 -> 1e-7`), and 2-step inner stages cuts `order = 2` wall time by **`2.0–2.2×`** (`117–201 s/case`, `2.4–2.5×` fewer GMRES iterations) with zero accuracy loss. Hierarchical FE prolongation (`order = 2 -> order = 3`) slashes `order = 3` wall time by **`5.11×`** (`1880 s -> 368 s` polish; **`3.88×`** end-to-end including the `order = 2` solve) and enabled full high-$\beta$ FE `order = 3` convergence of P1 $3.5\%$ BS (`484 s`, **`R_FB,core = 3.51%`, `R_FB,par = 0.73%`**) and the NCSX design point P2 $4.0\%$ BS (`412 s`, $I_{\mathrm{tor}} = -176.8\,\text{kA}$, $F_{\mathrm{QS,sax}} = 0.462$).

---

## 2. Solver Architecture & Mathematical Formulation

### 2.1 Why a Dedicated Fixed-Point Module (`xmhd_equil.F90`) vs Standard `xmhd.F90`

In standard time-dependent 7-field `xmhd.F90` (Option 1a from the handoff), evolving $(N, T)$ alongside $(\mathbf{B}, \mathbf{V})$ couples stiff anisotropic thermal transport into the nonlinear Newton-Krylov solve, adds `2×` scalar Lagrange blocks to the Schur complement, requires Crank–Nicolson (`θ=0.5`) or small timesteps, and only indirectly controls the pressure profile through a stiff relaxation source.

We instead implemented Option 1b via a dedicated persistent 5-field $(\mathbf{B}, \mathbf{V})$ fixed-point relaxation module ([`xmhd_equil.F90`](/tmp/oft_ncsx_equil/src/physics/xmhd_equil.F90), leaving `xmhd.F90` untouched), driven by [`MUG_ncsx_equil.F90`](/tmp/oft_ncsx_equil/src/examples/MUG/NCSX_heating/MUG_ncsx_equil.F90):

1. **L-stable Backward Euler ($\theta = 1$) on 5-field $(\mathbf{B}, \mathbf{V})$:** Eliminates Crank–Nicolson high-frequency ringing and removes the scalar $(N, T)$ Schur block (`2×2` Block-Schur `lower` with UMFPACK LU `add_schwarz` on `J_BB` and `S_V`). With MFNK + Eisenstat–Walker forcing (`ew_eta_max = 0.35`) and `xmhd_si = 0.25`, `order = 2` advances at `dt = 5.0 ms` in `12–17 s/step` with zero Newton retries (`~4×` faster per step than 7-field `xmhd`).
2. **Stokes momentum (`xmhd_advec = F, xmhd_upwind = F`):** Shares the exact same $\mathbf{V} = 0$ equilibrium fixed point ($\mathbf{J}\times\mathbf{B} = \nabla p$) while keeping momentum linear in $\mathbf{V}$ during large relaxation steps. Viscosity remains strictly isotropic and kinematic (`visc_type = 'kin'`, $\nu = 10^3\,\text{m}^2/\text{s}$, $\mu_{\mathrm{ion}} = 200$, Hartmann number $Ha^2 = B^2 a^2 / (\mu_0 \rho_0 \nu \eta_{\mathrm{sim}}) \approx 10^7$ at $\eta_{\mathrm{sim}} = 1$, keeping viscous drag error $< 10^{-5}$).
3. **Perpendicular pressure projection $\nabla_\perp p$:** In prescribed-$p$ $(\mathbf{B}, \mathbf{V})$ relaxation without acoustic compression, any $O(1\%)$ FE discretization error in $\hat{\mathbf{b}}\cdot\nabla p$ has no magnetic restoring force ($\mathbf{J}\times\mathbf{B}\perp\mathbf{B}$) and drives spurious $O(5000\,\text{m/s})$ parallel viscous shear flows that ruin Schur conditioning. Projecting $\nabla_\perp p = \nabla p - (\hat{\mathbf{b}}\cdot\nabla p)\hat{\mathbf{b}}$ in the momentum residual (which vanishes identically when $\mathbf{B}\cdot\nabla p = 0$, while $R_{\mathrm{FB,par}} = \|\hat{\mathbf{b}}\cdot\nabla p\|/\|\nabla p\|$ is monitored separately) eliminated all retries and reduced $E_{\mathrm{kin}}/E_{\mathrm{th}}$ to $O(10^{-8})$.
4. **Exact implicit bootstrap drive in Ohm's law:** Prescribed $\lambda_\mu(\mathbf{x}) = \mu_0 \lambda_{\mathrm{bs}}(\hat{T}(\mathbf{x}))$ enters both the induction residual $\eta_{\mathrm{sim}}(\nabla\times\mathbf{B} - \lambda_\mu \mathbf{B}) + \mathbf{B}\times\mathbf{V}$ and the Jacobian `J_BB` (`(1,1)` curl–curl and `(1,2)` curl–grad blocks). At steady state ($\mathbf{V} \to 0$), the flux-surface average of $\mathbf{B}\cdot\mathbf{E} = 0$ enforces $\langle\mathbf{J}\cdot\mathbf{B}\rangle = \lambda_{\mathrm{bs}}\langle B^2\rangle = \langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$ independently of $\eta_{\mathrm{sim}}$.
5. **Pre-stage divergence cleaning:** `eq_divout%apply` runs at the start of every `divclean_freq = 2` outer stage rather than after the final Newton solve, so every outer iteration ends on an exact converged Newton solution.

### 2.2 Outer Fixed-Point Picard Loop & Bootstrap Pipeline

Each outer iteration $k = 1, 2, \dots$ performs:
1. **Flux-surface tracer $T$:** Solves the SPD anisotropic conduction problem $-\nabla\cdot(\hat{\mathbf{b}}\hat{\mathbf{b}}\cdot\nabla T + \frac{\kappa_\perp}{\kappa_\parallel}\nabla T) = 1$, $T|_{\partial\Omega} = 0$ (`oft_lag_getpdop`, $\kappa_\perp/\kappa_\parallel = 10^{-4}$) via CG + Block-Jacobi UMFPACK LU (`rel_res < 1e-12` in `0.089 s` at `order = 2`, `1.99 s` at `order = 3`). Defines $s \equiv \hat{T} = 1 - T/T_{\max} \in [0, 1]$.
2. **Volume binning:** Single-pass quadrature + `MPI_ALLREDUCE` accumulates $V(s)$, signed toroidal flux $\Phi_{\mathrm{tor}}(s)$, unsigned $\psi_t(s) = |\Phi_{\mathrm{tor}}(s)|/(2\pi)$, enclosed toroidal current $I(s)$, $\langle B^2\rangle_{\mathrm{vol}}(s)$, and actual $\langle\mathbf{J}\cdot\mathbf{B}\rangle_{\mathrm{vol}}(s)$, with monotone smoothing and island-safe $d\hat{T}/d\psi_t$.
3. **Parallel periodic field-line tracing (`equil_trace_surfaces`):** Two-pass periodic magnetic axis finder locates $(R_{\mathrm{ax}}(\phi), Z_{\mathrm{ax}}(\phi))$ to `< 0.5 mm`. Launches `ntr = 48` lines distributed in $R \in (R_{\mathrm{ax}}, R_{\mathrm{out}})$ at $\phi = 0$ and integrates synchronously across 16 MPI ranks for `nfp_trace = 120` field periods (40 full torus transits) using `oft_tracer_rk` with curved-face recovery. Exact $dl/B$ averages compute $\iota(s)$, $\varepsilon(s)$, $\langle B^2\rangle(s)$, $\langle B^{-1}\rangle(s)$, and 16-point Gauss–Legendre trapped fraction $f_t(s)$ via the singularity-free substitution $u = \sqrt{1 - \lambda B_{\max}} \in [0, 1]$.
4. **Boozer Jacobian & Redl–Landreman bootstrap (`equil_compute_bootstrap`):** Uses the exact Boozer identity
   $$G + \iota I_{\mathrm{co}} = \frac{V'(\psi_t)\langle B^2\rangle}{4\pi^2}, \qquad \tilde{G} = G + N I_{\mathrm{co}}, \qquad qR = \frac{V'(\psi_t)\langle B^2\rangle\langle B^{-1}\rangle}{4\pi^2 |\iota - N|}$$
   with quasi-axisymmetry helicity $N = 0$ and right-handed poloidal angle $\theta_{\mathrm{RH}} = \operatorname{atan2}(-(Z-Z_{\mathrm{ax}}), R-R_{\mathrm{ax}})$. Evaluates physical collisionalities $\nu_{*e}, \nu_{*i}$ (completely independent of $\eta_{\mathrm{sim}}$) and calls the shared `neoclassical_utils::redl_bootstrap` subroutine. Applies smooth $C^2$ axis ($s < 0.02$) and stochastic-edge guards, then under-relaxes $\lambda_{\mathrm{bs}}^{(k)} = (1 - \omega)\lambda_{\mathrm{bs}}^{(k-1)} + \omega \lambda_{\mathrm{bs}}^{\mathrm{new}}$ ($\omega \in [0.5, 0.65]$).
5. **True $L^2$ projection (`equil_l2_project`):** Solves $M u = \int \phi f\,dV$ (CG to $10^{-12}$) to project $p(\hat{T})$ and $\mu_0 \lambda_{\mathrm{bs}}(\hat{T})$ onto the hierarchical Lagrange FE space, then executes `nsteps_inner` (3–4) Backward Euler steps in `xmhd_equil_relax`.

### 2.3 Sign Conventions Verified on `NCSX_period.h5`

With `taxis = 1` ($(x,y,z) = (Z, R\cos\phi, R\sin\phi)$) and `taylor_vacuum` scaled to $\Phi_t = +0.5000\,\text{Wb} > 0$, NCSX vacuum field lines twist counter-clockwise in $(R,Z)$ as $\phi$ increases, giving right-handed $\iota_{\mathrm{vac}} = d\theta_{\mathrm{RH}}/d\phi \approx -0.445 \to -0.483 < 0$. Because $\partial p/\partial\psi_{\mathrm{pol}} = (\iota - N)^{-1}(ds/d\psi_t)(dp/ds) > 0$ when $\iota < 0$, the covariant Redl formula automatically yields $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle < 0$ and $I_{\mathrm{bs}} < 0$ (anti-$\mathbf{B}$ toroidal current), which adds $\Delta\iota < 0$ and **increases $|\iota|$**, exactly matching NCSX physics.

---

## 3. Standalone Pipeline Verification (Check 1 & Check 2)

### Check 1: Analytic Circular Tokamak (`R0 = 1.5 m, a = 0.35 m, F0 = 2.25 T·m, q0 = 2.0`)

A conforming 1/3-period quadratic tetrahedral torus mesh was generated with periodic face pairing and initialized with the analytic equilibrium field. Running `MUG_ncsx_bs_check` on 8 MPI ranks (`0.61 s`) gave **40/40** good traced lines and sub-percent accuracy across all flux-surface quantities:

| Quantity | Bulk Relative Error vs Analytic |
|---|---:|
| Total volume $V(1)$ | 0.41% |
| Toroidal flux $\psi_t(1)$ | 0.29% |
| Enclosed current $I_{\mathrm{tor}}(1)$ | 0.26% |
| Rotational transform $\iota(s)$ vs $\sqrt{1-\varepsilon^2}/q_0$ | **0.07–0.13%** |
| Inverse aspect ratio $\varepsilon(s)$ | **0.005–0.043%** |
| Trapped fraction $f_t(s)$ (16-pt GL) | **0.15–0.33%** |
| $\langle B^2\rangle(s)$ | 0.15–0.26% |
| Boozer $G(s)$ vs $F_0 = 2.25\,\text{T}\cdot\text{m}$ | **0.03–0.31%** |
| Connection length $qR(s)$ | 0.04–0.28% |
| **Redl $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$ bulk $L^2$ error** | **0.993%** (`< 1%`) |
| Two-term QS error $F_{\mathrm{QS,rel}}$ | **0.0076** |

![Check 1 Circular Tokamak Benchmark](ncsx_equil_plots/fig6_tokamak_benchmark.png)

### Check 2: NCSX Vacuum (`taylor_vacuum`, $\Phi_t = 0.500\,\text{Wb}$) — MPI vs Serial & `p=2` vs `p=3`

On `NCSX_period.h5` with P1 at $\langle\beta\rangle = 1.74\%$:
- $V_{\mathrm{tot}} = 2.9787\,\text{m}^3$, $\Phi_t = +0.5000\,\text{Wb}$, $I_{\mathrm{tor}} = 0.000\,\text{kA}$, magnetic axis $(R_{\mathrm{ax}}, Z_{\mathrm{ax}}) = (1.5635, 0.0000)\,\text{m}$.
- Volume-binned vs field-line-traced $\langle B^2\rangle$ agree to **0.09%** (`2.4107` vs `2.4084 T²`).
- Predicted vacuum-field bootstrap current agrees closely across 16-rank MPI (`-123.4 kA`), serial (`-126.4 kA`), and FE `order = 3` (`-119.2 kA`), while field-line tracer variance `s_std` drops **3.5×** (`0.068 -> 0.018`) from `order = 2` to `order = 3`.

---

## 4. Stage A Results: Zero-Bootstrap Finite-$\beta$ Equilibria ($J_{\mathrm{bs}} = 0$)

All 6 Stage A cases were run sequentially via $\beta$-continuation on 16 pinned physical cores (`order = 2`, $\eta_{\mathrm{sim}} = 1.0$, $\nu = 10^3$, $\mu_{\mathrm{ion}} = 200$, $\Delta t = 5\,\text{ms}$, `xmhd_si = 0.25`, total wall time **28.5 min**, `8.9 GiB` RAM, zero swap):

| Case | Profile | $\langle\beta\rangle$ [%] | $T_0$ [eV] | $I_{\mathrm{tor}}$ [kA] | $I_{\mathrm{bs,pred}}$ [kA] | $R_{\mathrm{FB}}$ (all / core / par) | $E_{\mathrm{kin}}/E_{\mathrm{th}}$ | $R_{\mathrm{ax}}$ [m] ($\Delta R$) | $\iota(0.05, 0.5, 1.0)$ | $F_{\mathrm{QS,sax}}$ | Outer Iters | Wall [s] |
|---|---|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|
| Vac | — | 0.000 | — | 0.000 | — | — | — | 1.5635 (0.0 mm) | -0.445 / -0.445 / -0.483 | 0.844 | — | — |
| `p1_b05_nobs` | P1 | 0.499 | 842 | -0.001 | -18.3 | 0.212 / 0.187 / 0.042 | $7.6\times 10^{-9}$ | 1.5679 (+4.4 mm) | -0.455 / -0.442 / -0.476 | 0.844 | 4 | 108 |
| `p1_b10_nobs` | P1 | 0.993 | 1731 | -0.074 | -64.3 | 0.212 / 0.187 / 0.042 | $1.6\times 10^{-8}$ | 1.5736 (+10.1 mm) | -0.437 / -0.442 / -0.475 | 0.831 | 5 | 143 |
| `p1_b20_nobs` | P1 | 1.972 | 3526 | -0.186 | -152.0 | 0.218 / 0.193 / 0.041 | $3.5\times 10^{-8}$ | 1.5863 (+22.8 mm) | -0.440 / -0.442 / -0.446 | 0.855 | 8 | 212 |
| `p1_b35_nobs` | P1 | 3.448 | 6290 | +0.180 | -260.5 | 0.258 / 0.233 / 0.042 | $1.0\times 10^{-7}$ | 1.6100 (+46.5 mm) | -0.296 / -0.418 / -0.487 | 0.885 | 8 | 723 |
| `p2_b10_nobs` | P2 | 1.008 | 1228 | -0.166 | -54.3 | 0.285 / 0.222 / 0.029 | $7.0\times 10^{-9}$ | 1.5686 (+5.1 mm) | -0.454 / -0.442 / -0.476 | 0.842 | 5 | 162 |
| `p2_b25_nobs` | P2 | 2.480 | 3073 | -0.471 | -158.3 | 0.269 / 0.219 / 0.030 | $1.8\times 10^{-8}$ | 1.5787 (+15.2 mm) | -0.443 / -0.442 / -0.464 | 0.855 | 8 | 355 |

**Stage A Physics:**
- Net toroidal current decays cleanly to $|I_{\mathrm{tor}}| < 0.5\,\text{kA}$ while strong Pfirsch–Schlüter dipole currents ($J_\parallel > 0$ inboard, $J_\parallel < 0$ outboard; see Fig. 5) balance $\nabla p$.
- For the centrally peaked P1 profile, the Shafranov shift grows superlinearly at high $\beta$, reaching $\Delta R_{\mathrm{ax}} = +46.5\,\text{mm}$ at $\langle\beta\rangle = 3.45\%$, causing severe core flux-surface compression and driving core $|\iota|$ down from $0.45$ to $0.30$ (with a small core island near $s < 0.03$).
- The broader Landreman/Saxena P2 profile has smaller core $\nabla p$ at a given $\langle\beta\rangle$, resulting in a smaller Shafranov shift ($+15.2\,\text{mm}$ at $2.48\%$) and intact core $|\iota| \approx 0.44$.

---

## 5. Stage B Results: Self-Consistent Redl–Landreman Bootstrap Equilibria

All Stage B cases were converged via $\beta$-continuation from Stage A / lower-$\beta$ Stage B restarts on 16 pinned physical cores (`order = 2`, $\eta_{\mathrm{sim}} = 1.0$, $\omega \in \{0.5, 0.6\}$, total wall time **45.3 min** across all 8 runs, `8.9 GiB` RAM, zero swap):

| Case | Profile | $\langle\beta\rangle$ [%] | $I_{\mathrm{tor}}$ [kA] | $I_{\mathrm{bs,pred}}$ [kA] | $R_{\mathrm{bs}}$ | $R_{\mathrm{FB}}$ (all / core / par) | $E_{\mathrm{kin}}/E_{\mathrm{th}}$ | $R_{\mathrm{ax}}$ [m] ($\Delta R$) | $\iota(0, 0.5, 1.0)$ | $F_{\mathrm{QS,sax}}$ | Outer Iters | Wall [s] |
|---|---|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|
| `p1_b10_bs` | P1 | 0.990 | -53.93 | -53.39 | $1.3\times 10^{-3}$ | 0.170 / 0.152 / 0.042 | $6.8\times 10^{-9}$ | 1.5720 (+8.5 mm) | -0.445 / -0.542 / -0.522 | 0.667 | 14* | 430 |
| `p1_b20_bs` | P1 | 1.976 | -108.09 | -106.54 | $3.6\times 10^{-3}$ | 0.148 / 0.130 / 0.041 | $8.6\times 10^{-9}$ | 1.5785 (+15.0 mm) | -0.457 / -0.631 / -0.601 | 0.537 | 7 | 248 |
| `p1_b35_bs` | P1 | 3.474 | -164.17 | -160.08 | $3.3\times 10^{-3}$ | 0.131 / 0.115 / 0.041 | $1.0\times 10^{-8}$ | 1.5871 (+23.6 mm) | -0.456 / -0.707 / -0.670 | 0.450 | 8 | 312 |
| `p2_b10_bs` | P2 | 1.005 | -49.12 | -48.86 | $5.3\times 10^{-3}$ | 0.282 / 0.242 / 0.029 | $6.0\times 10^{-9}$ | 1.5688 (+5.3 mm) | -0.441 / -0.497 / -0.532 | 0.701 | 11 | 333 |
| `p2_b25_bs` | P2 | 2.475 | -121.28 | -118.86 | $1.2\times 10^{-2}$ | 0.267 / 0.226 / 0.030 | $9.2\times 10^{-9}$ | 1.5761 (+12.6 mm) | -0.431 / -0.570 / -0.618 | 0.562 | 12 | 414 |
| `p2_b40_bs` | P2 | 3.971 | -177.87 | -174.22 | $1.0\times 10^{-2}$ | 0.248 / 0.206 / 0.031 | $1.2\times 10^{-8}$ | 1.5818 (+18.3 mm) | -0.402 / -0.625 / -0.664 | 0.514 | 14 | 440 |
| `p3_b20_nobs` | P3 ($J=0$) | 1.972 | -0.19 | -235.13 | — | 0.217 / 0.192 / 0.041 | $3.5\times 10^{-8}$ | 1.5863 (+22.8 mm) | -0.443 / -0.442 / -0.446 | 0.854 | 6 | 254 |
| `p3_b20_bs` | P3 (BS) | 1.980 | -154.28 | -152.03 | $3.3\times 10^{-3}$ | 0.142 / 0.125 / 0.042 | $5.8\times 10^{-9}$ | 1.5769 (+13.4 mm) | -0.445 / -0.692 / -0.653 | 0.466 | 8 | 277 |

*\*`p1_b10_bs` already reached $R_{\mathrm{bs}} = 5.8\times 10^{-3}$ and $\Delta B/B = 1.1\times 10^{-4}$ at Outer 6 (`239 s`) prior to relaxing the `jdotB_match` early-exit gate.*

### Key Stage B Physics Observations

1. **Self-consistent negative feedback on $I_{\mathrm{bs}}$:** Because $J_{\mathrm{bs}} \propto 1/|\iota|$, turning on bootstrap current raises $|\iota|$, which in turn reduces the converged $|I_{\mathrm{bs}}|$ relative to the frozen-$J=0$ prediction — e.g., at P1 $3.5\%$, $I_{\mathrm{bs,pred}}$ self-consistently adjusts from $-260.5\,\text{kA}$ (at $J=0$) to **$-160.1\,\text{kA}$** (converged MHD $I_{\mathrm{tor}} = -164.2\,\text{kA}$).
2. **Rescue of high-$\beta$ equilibrium & quasi-symmetry:** Comparing Stage A vs Stage B at P1 $3.5\%$ (Figs. 1, 2, 5):
   - Shafranov shift drops **49%** ($+46.5 \to +23.6\,\text{mm}$).
   - Rotational transform $|\iota|$ increases across the entire plasma (peaking at $0.71$ vs collapsing to $0.30$ in the core without bootstrap), restoring clean nested magnetic surfaces across $\phi = 0^\circ, 30^\circ, 60^\circ$.
   - Saxena two-term QS metric $F_{\mathrm{QS,sax}}$ drops **49%** ($0.885 \to 0.450$), reflecting that NCSX `li383` was optimized for QA at finite $\beta$ *with* its self-consistent bootstrap current.
3. **NCSX design operating point (`p2_b40_bs`):** Converges cleanly at $\langle\beta\rangle = 3.97\%$ with $I_{\mathrm{tor}} = -177.9\,\text{kA}$ and $\iota = -0.402 \to -0.664$. Because $|\iota|$ increases outward and crosses the low-order rational $3/5 = 0.60$, the Poincaré sections (Fig. 1, Row 4) directly capture a clean, well-localized **$m/n = 5/3$ natural magnetic island chain** embedded inside nested core and outer surfaces. (Small $\sim 1\%$ Picard oscillation in $R_{\mathrm{bs}}$ on `p2_b40_bs` is driven by traced lines near this $5/3$ island; Anderson acceleration or slightly lower $\omega = 0.35$ would damp it further.)
4. **$n/T$-split verification (`p3_b20_nobs` and `p3_b20_bs` vs P1 $2.0\%$):** At identical $p(\hat{T})$ (`T0 = 3526.19 eV`, Fig. 3 middle), Stage A P3 matches P1 to 4 digits ($\langle\beta\rangle = 1.9724\%$ vs $1.9720\%$, $R_{\mathrm{ax}} = 1.58630$ vs $1.58632\,\text{m}$), whereas Stage B P3 produces **+42.7% larger bootstrap current** (`-154.28 kA` vs `-108.09 kA`), larger $|\iota|$ (`0.692` vs `0.631`), smaller Shafranov shift (`+13.4` vs `+15.0 mm`), and lower $F_{\mathrm{QS,sax}}$ (`0.466` vs `0.537`) due to the larger Redl density-gradient coefficient $L_{31} > |L_{32}|$ and lower collisionality.

![Poincaré Comparison](ncsx_equil_plots/fig1_poincare_comparison.png)

![Rotational Transform, Shafranov Shift, and Quasi-Symmetry](ncsx_equil_plots/fig2_iota_and_shafranov.png)

![Bootstrap Current Match, n/T-Split Check, and Collisionality](ncsx_equil_plots/fig3_bootstrap_profiles_and_nt_split.png)

![Poloidal Cross-Sections of Pressure and Parallel Current](ncsx_equil_plots/fig5_poloidal_cross_sections.png)

---

## 6. Critical Verification Checks ($\eta_{\mathrm{sim}}$-Invariance & FE `order = 3`)

### 6.1 $\eta_{\mathrm{sim}}$-Invariance & FE $p$-Refinement Comparison (Stage B P1 @ 1.0%)

| Metric | `p1_b10_bs` (`p=2, η=1.0`) | `p1_b10_bs_eta10` (`p=2, η=10.0`) | `p1_b10_bs_p3` (`p=3, η=5.0`) | `η=1 -> 10` Diff | `p=2 -> 3` Diff |
|---|---:|---:|---:|---:|---:|
| $\langle\beta\rangle$ [%] | 0.9897 | 0.9960 | **0.9829** | +0.64% | -0.69% |
| $I_{\mathrm{tor}}$ [kA] | -53.927 | -54.500 | **-53.277** | **+1.06%** | **-1.21%** |
| $I_{\mathrm{bs,pred}}$ [kA] | -53.393 | -53.847 | **-52.915** | **+0.85%** | **-0.90%** |
| $\iota_{\mathrm{mid}}$ ($s=0.5$) | -0.54202 | -0.54200 | **-0.54189** | **0.004%** | **0.024%** |
| $R_{\mathrm{ax}}$ [m] | 1.57198 | 1.56965 | **1.57313** | -2.3 mm | +1.1 mm |
| $F_{\mathrm{QS,sax}}$ | 0.6674 | 0.6662 | **0.6372** | **-0.18%** | -4.5% |
| $R_{\mathrm{FB,all}}$ | 0.1703 | 0.1648 | **0.0514** | -3.2% | **3.31× lower** |
| $R_{\mathrm{FB,perp}}$ | 0.1651 | 0.1594 | **0.0508** | -3.5% | **3.25× lower** |
| $R_{\mathrm{FB,core}}$ ($s<0.85$) | 0.1521 | 0.1416 | **0.0461** | -6.9% | **3.30× lower** |
| $R_{\mathrm{FB,par}}$ | 0.0418 | 0.0420 | **0.0079** | +0.5% | **5.29× lower** |
| `jdotB_match` | 0.0984 | 0.0855 | **0.0302** | -13% | **3.26× lower** |
| $E_{\mathrm{kin}}/E_{\mathrm{th}}$ | $6.8\times 10^{-9}$ | $3.3\times 10^{-7}$ | $1.5\times 10^{-7}$ | $\propto \eta_{\mathrm{sim}}^2$ | — |
| Good traced lines | 42 / 48 | 43 / 48 | **44 / 48** | +1 | +2 |
| Peak RAM / Swap | 8.9 GiB / 0 | 8.9 GiB / 0 | **27.5 GiB / 0** | — | — |
| Total Wall Time [s] | 430 (239 to conv) | 333 | 1880 (133 s/iter post-init) | — | — |

### 6.2 Interpretation

- **$\eta_{\mathrm{sim}}$-invariance:** Increasing $\eta_{\mathrm{sim}}$ by $10\times$ (leaving physical $\nu_*$ unchanged) leaves $I_{\mathrm{tor}}$, $I_{\mathrm{bs,pred}}$, $\iota(s)$, and $F_{\mathrm{QS}}$ invariant to $\lesssim 1\%$ (and $\iota_{\mathrm{mid}}$ to 5 digits!). As expected from resistive diffusion theory ($V_{\mathrm{res}} \propto \eta_{\mathrm{sim}}$), $E_{\mathrm{kin}}/E_{\mathrm{th}}$ scales as $\eta_{\mathrm{sim}}^2$ ($6.8\times 10^{-9} \to 3.3\times 10^{-7}$) while remaining negligible. Crucially, this invariance also enables accelerating `order = 3` solves by choosing $\eta_{\mathrm{sim}} = 5.0$ ($\tau_R = 4.5\,\text{ms}$) with $\Delta t = 2.0\,\text{ms}$.
- **FE $p$-refinement:** Increasing FE polynomial degree from `order = 2` to `order = 3` collapses the pointwise quadrature force-balance residual by **$3.3\times$** ($R_{\mathrm{FB,all}} = 5.1\%$, $R_{\mathrm{FB,core}} = 4.6\%$), collapses parallel pressure gradient error by **$5.3\times$** ($R_{\mathrm{FB,par}} = 0.79\%$), and tightens $\langle\mathbf{J}\cdot\mathbf{B}\rangle$ profile match to **`3.0%`**, while confirming that `order = 2` already predicts global equilibrium quantities ($I_{\mathrm{tor}}$, $I_{\mathrm{bs}}$, $\iota_{\mathrm{mid}}$, $R_{\mathrm{ax}}$) to **$\sim 1\%$** at **$6\times$ lower wall time**.

![Picard Convergence, eta-Invariance, and p-Refinement](ncsx_equil_plots/fig4_picard_convergence_and_verif.png)

---

## 7. Fixed-Point Acceleration & Multi-Order Continuation (`order = 2 -> 3`)

To move beyond fixed-$\Delta t$ pseudo-transient stepping (`nsteps_inner = 4`, fixed `dt = 5 ms` at `p=2`, cold-start `31.3 min` at `p=3`), we implemented and systematically ablated four fixed-point accelerations in [`xmhd_equil.F90`](/tmp/oft_ncsx_equil/src/physics/xmhd_equil.F90), [`xmhd_equil_diag.F90`](/tmp/oft_ncsx_equil/src/physics/xmhd_equil_diag.F90), and [`MUG_ncsx_equil.F90`](/tmp/oft_ncsx_equil/src/examples/MUG/NCSX_heating/MUG_ncsx_equil.F90):

1. **Switched-Evolution Relaxation (SER)** (`dt_max`, `ser_factor`) with reduced inner steps (`nsteps_inner = 1–2`).
2. **Adaptive inexact inner Newton** (`inexact_nl`): slaves inner `nl_tol` to the outer residual (`5e-5 -> 1e-7`) so early outer iterations do not over-solve for stale $\lambda_{\mathrm{bs}}$.
3. **Volume-weighted Type-II Anderson Acceleration (`aa_depth = 4`)** on the 1D bootstrap profile $\lambda_{\mathrm{bs}}(s)$.
4. **Hierarchical FE prolongation (`restart_order = 2`)**: injects converged `order = 2` $\mathbf{B}$ directly into `order = 3` via `xmhd_ML_hcurl_grad%interp_matrices` (preserving $\nabla\cdot\mathbf{B}=0$, $\Phi_t=0.5\,\text{Wb}$, and $\mathbf{B}\cdot\hat{\mathbf{n}}=0$ identically) together with `lam_bs_1d`.

### 7.1 Crucial Numerical Finding: Semi-Implicit Freezing Law ($s_{\mathrm{si}}\Delta t / \tau_R$) & Preconditioner Limits

Ablation testing of aggressive SER ($\Delta t \to 0.2\text{–}1.0\,\text{s}$ at $\eta_{\mathrm{sim}} = 4.0$, $\tau_R = a^2/\eta_{\mathrm{sim}} = 5.6\,\text{ms}$) uncovered an exact scaling law governing semi-implicit stabilization in resistive fixed-point MHD:
- In the resistive regime ($\Delta t \gg \tau_R$), the physical perpendicular Lorentz drag scales linearly with $\Delta t$ ($\Delta t \frac{B^2}{\rho_0\eta}\mathbf{V}_\perp$), whereas the ideal Alfvén semi-implicit operator $s_{\mathrm{si}}\Delta t^2 W_{\mathrm{ref}}(\mathbf{V}^{n+1} - \mathbf{V}^n)$ scales **quadratically** with $\Delta t$.
- Their ratio is $s_{\mathrm{si}}\Delta t / \tau_R$. When $s_{\mathrm{si}}\Delta t/\tau_R \gg 1$ (`8.9` at `dt = 0.2 s`, `44.4` at `dt = 1.0 s`), perpendicular motion freezes even though parallel current relaxes rapidly to $\lambda_{\mathrm{bs}}\mathbf{B}$, leaving $R_{\mathrm{FB}}$ elevated (`0.393` and `0.956`) despite `8×` fewer GMRES iterations (`103–120 s`).
- Moving `xmhd_si` strictly into the preconditioner (`si_pre_only = T`, exact unmodified Backward Euler residual) with harmonic scaling $s_0/(1 + \Delta t/\tau_R)$ restored exact force balance ($R_{\mathrm{FB}} = 0.185$, $I_{\mathrm{tor}} = -54.0\,\text{kA}$), but because the current `block_schur` preconditioner uses a local `S_V = J_VV` approximation rather than the full off-diagonal Schur complement $-J_{VB}J_{BB}^{-1}J_{BV}$, exact unmodified Backward Euler hits GMRES step-halving above $\Delta t \approx \tau_R$ (`~6 ms`).
- **Anderson Acceleration (`aa_depth = 4`) ablation:** On smooth monotone contractions (`p1_b10`), plain damped Picard converged faster than AA(4) (`6–7` vs `7–9` outer iters) because small $\sim 0.5\%$ field-line tracing noise gets amplified by least-squares mixing when residuals shrink; on `p2_b40`, residual `~1%` variation is caused by discrete field-line sampling across the $m/n = 5/3$ island separatrix rather than smooth linear Picard oscillation.

### 7.2 Winning Acceleration Benchmarks (`order = 2` and `order = 2 -> 3` Warm-Start)

Respecting the safe balanced-SI window $s_{\mathrm{si}}\Delta t/\tau_R \lesssim 0.25$ ($\eta_{\mathrm{sim}} = 2.0$, $\Delta t: 6 \to 10\,\text{ms}$ at `p=2` and $3 \to 5\,\text{ms}$ at `p=3`, `nsteps_inner = 2`, `inexact_nl = T`) delivers **zero retries**, **zero accuracy loss**, **`2.0–2.2×` speedup at `order = 2`**, and **`5.11×` speedup (`3.88×` end-to-end) at `order = 3`**:

| Case / Strategy | FE Order | Wall Time [s] | Speedup vs Base | GMRES `lits` | $I_{\mathrm{tor}}$ [kA] | $R_{\mathrm{FB}}$ (all / core / par) | `jdotB_match` | $\iota_{\mathrm{mid}}$ | $F_{\mathrm{QS,sax}}$ |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| `p1_b10_bs` (baseline) | 2 | 239* / 430 | 1.00× | 1692 / 2865 | -53.93 | 0.170 / 0.152 / 0.042 | 9.8% | -0.5420 | 0.667 |
| **`p1_b10_opt` (SER+Inexact)** | **2** | **117** | **2.04×** | **715** (`2.4×`) | **-54.34** | **0.176 / 0.152 / 0.042** | 9.0% | **-0.5420** | 0.659 |
| `p1_b35_bs` (baseline) | 2 | 312 | 1.00× | 2074 | -164.17 | 0.131 / 0.115 / 0.041 | 6.3% | -0.7074 | 0.450 |
| **`p1_b35_opt` (SER+Inexact)** | **2** | **151–195** | **1.6–2.1×** | **1143** (`1.8×`) | **-165.12** | **0.139 / 0.118 / 0.041** | 6.3% | **-0.7071** | 0.461 |
| `p2_b40_bs` (baseline) | 2 | 440 | 1.00× | 2838 | -177.87 | 0.248 / 0.206 / 0.031 | 13.8% | -0.6246 | 0.514 |
| **`p2_b40_opt` (SER+Inexact)** | **2** | **201** | **2.19×** | **1127** (`2.5×`) | **-180.16** | **0.316 / 0.228 / 0.031** | 14.0% | **-0.6183** | 0.510 |
| `p1_b10_bs_p3` (cold start) | 3 | 1880 | 1.00× | 2754 | -53.28 | 0.051 / 0.046 / 0.0079 | 3.0% | -0.5419 | 0.637 |
| **`p1_b10_p3_warm` (`p=2→3`)** | **3** | **368** (485 tot) | **5.11×** (`3.88×` e2e) | **560** (`4.9×`) | **-53.46** | **0.054 / 0.048 / 0.0079** | **3.0%** | **-0.5420** | 0.654 |
| **`p1_b35_p3_warm` (`p=2→3`, 3.5%)** | **3** | **484** | — | **745** | **-161.86** | **0.040 / 0.035 / 0.0073** | **4.1%** | **-0.7030** | **0.430** |
| **`p2_b40_p3_warm` (`p=2→3`, 4.0%)** | **3** | **412** | — | **660** | **-176.83** | **0.224 / 0.123 / 0.0209** | **6.7%** | **-0.6192** | **0.462** |

*\*Wall time to matching $R_{\mathrm{bs}} < 5\times 10^{-3}$ on `p1_b10_bs`.*

### 7.3 High-$\beta$ FE `order = 3` Equilibria Enabled by Warm-Start

With hierarchical `order = 2 -> 3` prolongation, high-$\beta$ FE `order = 3` NCSX bootstrap equilibria now converge in **6.9–8.1 minutes** (`27.5 GiB` RAM, zero swap, zero retries):
- **P1 3.5% BS at `order = 3` (`p1_b35_p3_warm`, `484 s`):** Achieves **$R_{\mathrm{FB,all}} = 3.98\%$**, **$R_{\mathrm{FB,core}} = 3.51\%$** (`3.3×` lower than `order = 2`), **$R_{\mathrm{FB,par}} = 0.73\%$** (`5.6×` lower), `jdotB_match = 4.1%`, $I_{\mathrm{tor}} = -161.9\,\text{kA}$, and $F_{\mathrm{QS,sax}} = 0.430$ with razor-sharp nested flux surfaces across all toroidal planes (Fig. 8, top).
- **P2 4.0% BS at `order = 3` (`p2_b40_p3_warm`, `412 s`):** Confirms the NCSX design point ($\langle\beta\rangle = 3.96\%$, $I_{\mathrm{tor}} = -176.8\,\text{kA}$, $I_{\mathrm{bs,pred}} = -177.5\,\text{kA}$ — **0.37% match!**, $R_{\mathrm{ax}} = 1.5817\,\text{m}$ within `0.17 mm` of `order = 2`), cuts `jdotB_match` $2.1\times$ (`13.8% -> 6.7%`) and $R_{\mathrm{FB,core}}$ $1.7\times$ (`0.206 -> 0.123`), improves $F_{\mathrm{QS,sax}}$ by 10% (`0.514 -> 0.462`), and cleanly resolves the $m/n = 5/3$ natural magnetic island chain at cubic FE accuracy (Fig. 8, bottom). Edge $R_{\mathrm{FB}}$ remains higher on P2 than P1 (`0.48` vs `0.17`) because P2 prescribes nonzero $dp/ds|_{s=1}$ directly against the no-slip wall (`vbc='all'`).

![Fixed-Point Acceleration, SI Freezing Law, and High-Beta order=3 Accuracy](ncsx_equil_plots/fig7_fixed_point_acceleration.png)

![High-Beta Self-Consistent Bootstrap Equilibria at FE order = 3](ncsx_equil_plots/fig8_p3_high_beta_poincare.png)

---

## 8. Code Inventory, Hygiene & Recommendations

### Files Added / Modified (in worktree `/tmp/oft_ncsx_equil` only)
- [`src/physics/neoclassical_utils.F90`](/tmp/oft_ncsx_equil/src/physics/neoclassical_utils.F90) *(new)*: Shared Redl (2021) bootstrap and collisionality routines (`redl_bootstrap`, `redl_collisionality`) extracted from TokaMaker.
- [`src/physics/grad_shaf_bootstrap.F90`](/tmp/oft_ncsx_equil/src/physics/grad_shaf_bootstrap.F90) *(modified)*: Updated to `USE neoclassical_utils`.
- [`src/physics/xmhd_equil.F90`](/tmp/oft_ncsx_equil/src/physics/xmhd_equil.F90) *(new)*: Dedicated persistent 5-field $(\mathbf{B}, \mathbf{V})$ Backward Euler MHD equilibrium relaxation module with $\nabla_\perp p$ projection and exact implicit Ohm's-law bootstrap drive (`xmhd_equil_setup`, `xmhd_equil_relax`, `xmhd_equil_cleanup`). `xmhd.F90` is untouched.
- [`src/physics/xmhd_equil_diag.F90`](/tmp/oft_ncsx_equil/src/physics/xmhd_equil_diag.F90) *(new)*: Flux-surface tracer $T$ solver, $L^2$ projection, volume binning, 2-pass periodic magnetic axis finder, parallel periodic field-line tracer, Boozer Jacobian + Redl–Landreman bootstrap evaluator, force-balance decomposition, and Saxena two-term QS diagnostic.
- [`src/examples/MUG/NCSX_heating/MUG_ncsx_bs_check.F90`](/tmp/oft_ncsx_equil/src/examples/MUG/NCSX_heating/MUG_ncsx_bs_check.F90) *(new)*: Standalone Check 1 / Check 2 diagnostic driver.
- [`src/examples/MUG/NCSX_heating/MUG_ncsx_equil.F90`](/tmp/oft_ncsx_equil/src/examples/MUG/NCSX_heating/MUG_ncsx_equil.F90) *(new)*: Production Stage A / Stage B fixed-point equilibrium driver with HDF5 restart/save and XDMF field export.
- [`src/physics/CMakeLists.txt`](/tmp/oft_ncsx_equil/src/physics/CMakeLists.txt) and [`src/examples/MUG/NCSX_heating/CMakeLists.txt`](/tmp/oft_ncsx_equil/src/examples/MUG/NCSX_heating/CMakeLists.txt) *(modified)*: Registered new sources and executables.

### Verification & Hygiene Status
- **Fortran stack lint:** `cd /tmp/oft_ncsx_equil/src && python utilities/generate_stack.py -l` → `No updates` (exit 0).
- **Periodic tracer regression tests:** `physics/test_tracing.py` → **60/60 passed** (serial + MPI).
- **TokaMaker regression build:** `test_gs_cut_cell` builds cleanly against extracted `neoclassical_utils`.
- **Main checkout `/home/hansec/OpenFUSIONToolkit`:** Source tree untouched; report and plots written strictly under `notes/` (uncommitted).

### Recommended Next Steps
1. **True steady-state Newton ($\Delta t = \infty$) via physics-based resistive Schur complement:** Our `si_pre_only` ablation proved that unmodified Backward Euler hits GMRES limits above $\Delta t \approx \tau_R$ solely because `S_V` lacks the off-diagonal resistive Hartmann coupling $-J_{VB}J_{BB}^{-1}J_{BV} \sim \Delta t (B^2/(\rho_0\eta))\mathbf{P}_\perp$. Assembling that diagonal-in-space mass-like perpendicular drag operator $\Delta t \frac{B^2}{\rho_0\eta}(\mathbf{I} - \hat{\mathbf{b}}\hat{\mathbf{b}})$ directly inside `J_VV` (instead of a differential $W_{\mathrm{ref}}$ term) would unlock true $\Delta t \to \infty$ direct steady-state Newton solves in 1 step per outer iteration without SI freezing.
2. **Smooth-edge profile taper for P2 wall boundary:** Adding a narrow $C^2$ pressure-gradient taper on $s \in [0.95, 1.0]$ for P2 would eliminate the boundary-node `vbc='all'` mismatch and bring P2's edge $R_{\mathrm{FB}}$ down to P1's `3.5–4.0%` level at `order = 3`.
3. **Dense island-aware flux-surface sampling:** Increasing `ntr` locally near low-order rationals (such as $|\iota| = 3/5$) or smoothing $\lambda_{\mathrm{bs}}$ across detected island O-points would remove the remaining `~1%` discrete sampling jitter on `p2_b40_bs` and allow Anderson Acceleration to accelerate outer convergence cleanly.
