# Handoff: NCSX Fixed-Point 3D MHD Equilibria (With & Without Bootstrap Current) in MUG

**Starting Branch:** `origin/claude/mug-ncsx-heating-6076b6` (head `f0535b05`, rebased on PR #548 `stage5-pr8-xmhd-lag-schur`)  
**Sibling Branch (Periodic Tracer):** `origin/claude/tracer-periodic-boundaries-kthe92` (`06452216` — adds periodic boundary continuation to `oft_tracer_rk`, `oft_tracer_lsode`, and `oft_tracer_euler`)  
**Target Machine:** Moderate workstation (~16 physical cores, ~128 GB RAM, Linux/GCC + MPI)  
**Predecessor Working Note:** `handoff_ncsx/HANDOFF.md` on `origin/claude/mug-ncsx-heating-6076b6` (read it first for baseline preconditioner benchmarks, memory usage, and `xmhd` vs. `xmhd_lag` notes)  
**Deliverable:** Write findings and benchmark/verification results to `notes/mug_ncsx_bootstrap_equil_report.md` (do **not** commit/push handoff notes or reports, and do **not** push or open PRs without permission).

---

## 1. Objective & Scope

Compute **converged end-state 3D MHD equilibria (fixed points)** for NCSX (`NCSX_period.h5`, 1 of 3 field periods) using accelerated, damped MUG solves:

1. **Stage A (Baseline — No Bootstrap Current, $J_{\mathrm{bs}} = 0$):** Establish fast, robust convergence to finite-$\beta$ equilibria ($\langle\beta\rangle \approx 0.5\% \to 4\%$) for simple, realistic pressure profiles using the temperature field as an approximate flux coordinate ($\hat{T} = 1 - T/T_{\max}$) to control/replace $p(\hat{T})$ separately from exact thermal evolution.
2. **Stage B (Self-Consistent Bootstrap Current):** Add an **outer-loop fixed-point Redl–Landreman bootstrap current** coupled to MUG through $\hat{T}$ and OFT's existing `tracing.F90` + `redl_bootstrap`, and converge self-consistent finite-$\beta$ NCSX equilibria where $\mathbf{J}\times\mathbf{B} = \nabla p$ and $\langle\mathbf{J}\cdot\mathbf{B}\rangle = \langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$.

**Key scoping relaxation from the user:**
- The immediate target is the **end-state equilibrium fixed point**, *not* transient startup fidelity. It is acceptable if the bootstrap current is inaccurate (or off) early in time while $T$ is flat/cold, provided the coupled system converges smoothly to the accurate self-consistent equilibrium at steady state.
- Pressure profiles may be adjusted/replaced independently of exact thermal transport (e.g., treating MUG's anisotropic-conduction $T$ field as a flux-surface tracer $\hat{T}$ and prescribing $p(\hat{T})$).

**Standing user preferences (from `handoff_ncsx/HANDOFF.md` — keep unless updated):**
- Viscosity stays isotropic and kinematic (`visc_type='kin'`, `nu_visc=1.E3`). Do **not** add parallel viscosity (`nu_par`) unasked.
- Propose before making large changes to core solver code (`xmhd.F90` / `xmhd_lag.F90` residual + Jacobian). Small, clearly needed fixes and `oft_xmhd_driver`-based prototypes are fine.
- Commit locally on a working branch; do **not** push or open a PR without permission.
- Stop after short tests and report before launching long multi-hour runs unless approved.

---

## 2. Geometry, Coordinates, and Existing Code Assets

### 2.1 NCSX Mesh & Coordinate Conventions (`src/examples/MUG/NCSX_heating/`)
- **Mesh:** `NCSX_period.h5` (REGCOIL `li383` boundary, $N_{\mathrm{fp}} = 3$, 18,416 quadratic tets, `grid_order=2`, 4,801 vertices, 116 periodic point pairs).
- **Volume:** $V_1 = 0.9929\,\text{m}^3$ per field period ($V_{\mathrm{tot}} = 3 V_1 = 2.9787\,\text{m}^3$).
- **Toroidal flux & field scale:** $\Phi_t = 0.5\,\text{Wb}$ ($\psi_{t,\mathrm{LCFS}} = \Phi_t/(2\pi) = 0.07958\,\text{Wb/rad}$), $B_{\mathrm{rms}} \approx 1.55\,\text{T}$, magnetic pressure $B_{\mathrm{rms}}^2/(2\mu_0) \approx 9.56\times 10^5\,\text{Pa}$.
  *(Note: at $n_0 = 5\times 10^{19}\,\text{m}^{-3}$ and $T_e = T_i = 200\,\text{eV}$, $p_0 = 2 n_0 e T_0 = 3.20\,\text{kPa} \Rightarrow \beta_0 \approx 0.34\%$. Realistic NCSX $\langle\beta\rangle = 1\text{–}4\%$ requires $p_0 \sim 19\text{–}80\,\text{kPa}$, i.e., $T_0 \sim 1\text{–}3\,\text{keV}$ at $n_0 \sim 5\text{–}8\times 10^{19}\,\text{m}^{-3}$.)*
- **CRITICAL coordinate permutation:** Rotational periodicity in OFT is about the **x-axis** ($-\pi/3 \le \phi \le \pi/3$), so mesh coordinates $(x, y, z)$ map to device coordinates $(X, Y, Z)$ as:
  $$(x, y, z) = (Z, X, Y), \qquad R = \sqrt{y^2 + z^2}, \qquad \phi = \operatorname{atan2}(z, y)$$
  Therefore, the exact contravariant toroidal angle gradient in **mesh coordinates** is:
  $$\nabla\phi = \left(0,\; \frac{-z}{y^2 + z^2},\; \frac{+y}{y^2 + z^2}\right)$$
  Check right-handedness: $(\hat{\mathbf{R}}, \hat{\boldsymbol{\phi}}, \hat{\mathbf{Z}}) = (\hat{\mathbf{y}}, \hat{\mathbf{z}}, \hat{\mathbf{x}})$ at $\phi = 0$ ($y>0, z=0$), so $\hat{\mathbf{R}}\times\hat{\boldsymbol{\phi}} = +\hat{\mathbf{Z}}$.
- **Order-2 DOFs (`xmhd`):** ~2.04e5 $B$, 9.3e4 $V$, 3.1e4 $n$, 3.1e4 $T$. For MPI runs, set `nlevels=2, nbase=1` in `mesh_options` and `xmhd_nparts >= nranks`.

### 2.2 Existing OFT Code to Reuse
1. **Redl (2021) bootstrap routine already in Fortran:** `redl_bootstrap` in `src/physics/grad_shaf_bootstrap.F90` (lines ~2092–2205) implements Redl et al., *Phys. Plasmas* **28**, 022502 (2021) (`jboot1` form, $L_{34} = L_{31}$, pre-computed $\nu_{*e}, \nu_{*i}$). Extract it to a shared physics module (e.g., `mhd_utils.F90` or a new `neoclassical_utils.F90`) so TokaMaker and MUG share one implementation.
2. **Parallel 3D field-line tracer:** `src/physics/tracing.F90` (`oft_tracer_rk` with cell-clipping and MPI domain transfer).
   - **Important:** On `claude/mug-ncsx-heating-6076b6`, `tracing.F90` stops at periodic faces (`IF(mesh%periodic%nper==0)` near line 1817). **Either** cherry-pick/merge `origin/claude/tracer-periodic-boundaries-kthe92` (`30d04237`–`06452216`, which adds native periodic continuation to `oft_tracer_rk`/`lsode`/`euler` with tests) **or** wrap rotationally into $[-\pi/3, \pi/3]$ as done in `src/examples/Marklin/NCSX/NCSX_vac_ex.ipynb`. Using `tracer-periodic-boundaries-kthe92` is strongly preferred if it merges cleanly.
3. **MUG driver & Ohm's law hooks:**
   - `src/examples/MUG/NCSX_heating/MUG_ncsx_heat.F90` shows `oft_xmhd_driver` modifying RHS block 7 (`T`) in scaled units.
   - `src/physics/xmhd.F90` (`xmhd_errmatrix_apply`, ~line 3500) assembles Ohm's law `uvec = eta_curr*u0%J + cross_product(u0%B,u0%V)` directly into $\int (\nabla\times\mathbf{w})\cdot \mathbf{E}\,dV$.
   - `handoff_ncsx/ncsx_render.py` generates cross-sections ($\phi = 0, 30, 60^\circ$), 3D views, and history plots.

---

## 3. Literature Synthesis & Recommended Bootstrap Formulation

### 3.1 Why Outer-Loop Fixed-Point Redl–Landreman Beats Purely Local Closures Here
Literature survey summary (papers available in user's Zotero library):
- **Saxena, Ferraro, Martin & Wright (2025), *J. Plasma Phys.* 91, E141** (M3D-C1): Incorporates bootstrap current via
  $$\frac{\partial \mathbf{B}}{\partial t} = \nabla\times\left[\mathbf{v}\times\mathbf{B} - \eta(\mathbf{J} - \mathbf{J}_{\mathrm{bs}})\right], \qquad \mathbf{J}_{\mathrm{bs}} = \frac{\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle}{\langle B^2\rangle}\,\mathbf{B}, \qquad Q_\eta = \eta\,\mathbf{J}\cdot(\mathbf{J} - \mathbf{J}_{\mathrm{bs}})$$
  using Redl (2021) + the Landreman, Buller & Drevlak (2022, *Phys. Plasmas* **29**, 082501) quasi-symmetry isomorphism, indexed on $\hat{T}_e = 1 - T_e/T_{e,\max}$. Benchmarked to **~1–2% vs. SFINCS** on QA equilibria, and verified to sustain equilibrium current even with artificially scaled resistivity $\eta_0 = 10^4$ (while keeping physical $\nu_*$ unscaled).
  - *M3D-C1's limitation:* M3D-C1 computes all geometry profiles externally **once at $t=0$** via `Fusion-IO` and freezes them. Starting from vacuum in NCSX requires refreshing $\iota, \psi_t, G, I, f_t, \varepsilon, qR$ as $\beta$ and $I_{\mathrm{bs}}$ grow.
- **Helander, Geiger & Maaßberg (2011, *Phys. Plasmas* 18, 092505) & Helander, Parra & Newton (2017, *J. Plasma Phys.* 83, 905830206):** Collisionless $1/\nu$ asymptotic formulas (Shaing & Callen 1983 / BOOTSJ) converge slowly in collisionality ($\propto \sqrt{\nu}$ or $\nu^{2/5}$) and are singular at rational surfaces. Redl's all-collisionality formulas avoid both problems; in well-optimized QA/QH stellarators intrinsic ambipolarity makes $J_{\mathrm{bs}}$ independent of $E_r$.
- **Purely local closures (Gianakon, Kruger & Hegna 2002; local CGL / $\mathcal{D}_f$):** Tokamak poloidal-flow closures fail in 3D stellarators. A coordinate-free CGL/PDE drive $\mathcal{D}_f = \overline{(\mathbf{B}\cdot\nabla B)[(\mathbf{B}\times\nabla f)\cdot\nabla B] B^{-4}} / \overline{(\mathbf{B}\cdot\nabla B)^2 B^{-4}}$ gets the exact QA/QH/QI signs without tracing, but weights non-QS harmonics by $(m\iota-n)^2$, biasing end-state $J_{\mathrm{bs}}$ if high-$n$ ripple is present. Keep it only as a fallback if global $\hat{T}$ surfaces break down severely.

### 3.2 Exact Formulation to Implement in MUG

#### Inner MHD relaxation (MUG time-stepping stage)
Given a 1D spline/table $\lambda_{\mathrm{bs}}(\hat{T})$ held fixed over an inner relaxation stage:
$$\mathbf{J}_{\mathrm{bs}}(\mathbf{x}) = \lambda_{\mathrm{bs}}\!\left(\hat{T}(\mathbf{x})\right)\mathbf{B}(\mathbf{x}), \qquad \hat{T}(\mathbf{x}) = \operatorname{clip}\!\left(1 - \frac{T(\mathbf{x}) - T_{\mathrm{wall}}}{T_{\max} - T_{\mathrm{wall}}},\; 0,\; 1\right)$$
- Inject $-\eta_{\mathrm{sim}}\mu_0 \mathbf{J}_{\mathrm{bs}}$ into Ohm's law (normalized MUG units: $\eta_{\mathrm{curr}} (\mathbf{J}_\mu - \mu_0 \mathbf{J}_{\mathrm{bs}})$).
- **Important:** When `xmhd_ohmic=T`, modify Ohmic heating to $Q_\eta = \eta_{\mathrm{curr}}\,\mathbf{J}_\mu\cdot(\mathbf{J}_\mu - \mu_0\mathbf{J}_{\mathrm{bs}})/\mu_0$ (Saxena Eq. C3). When $p(\hat{T})$ is prescribed directly in equilibrium mode, setting `xmhd_ohmic=F` and `xmhd_visc_heat=F` is even cleaner.
- Because $\kappa_\parallel \gg \kappa_\perp$ forces $\mathbf{B}\cdot\nabla\hat{T} \approx 0$, $\nabla\cdot\mathbf{J}_{\mathrm{bs}} = \lambda'_{\mathrm{bs}}(\hat{T})(\mathbf{B}\cdot\nabla\hat{T}) \approx 0$ automatically, avoiding spurious $\eta_{\mathrm{sim}}$-scaled $\mathbf{E}\times\mathbf{B}$ flows.

#### Outer fixed-point update (run ~3–6 times to converge $\lambda_{\mathrm{bs}}(\hat{T})$)
At the end of each inner MHD relaxation stage, compute all Landreman–Redl quantities directly from MUG's $(\mathbf{B}, T)$ — **no `Fusion-IO`, no 2D surface meshing, no Boozer transform**:

1. **Step 1 — 3D Volume Binning (one quadrature pass over all cells):**
   Define $N_s$ monotonic bins $0 = \hat{T}_0 < \hat{T}_1 < \dots < \hat{T}_{N_s} = 1$ (e.g., $N_s = 60\text{–}100$, slightly denser near edge if needed). Accumulate cumulative integrals over quadrature points with $\hat{T}(\mathbf{x}) \le \hat{T}_j$ (using `MPI_ALLREDUCE` across ranks, scaled by $N_{\mathrm{fp}} = 3$ for full-device volume, and $\Delta\phi = 2\pi / N_{\mathrm{fp}} = 2\pi/3$):
   $$V(\hat{T}_j) = N_{\mathrm{fp}} \int_{\hat{T} \le \hat{T}_j} dV, \qquad \Psi_t(\hat{T}_j) = \frac{1}{\Delta\phi}\int_{\hat{T} \le \hat{T}_j} \mathbf{B}\cdot\nabla\phi\,dV, \qquad I(\hat{T}_j) = \frac{1}{2\pi\Delta\phi}\int_{\hat{T} \le \hat{T}_j} \mathbf{J}_\mu\cdot\nabla\phi\,dV$$
   where $\psi_t(\hat{T}_j) = \Psi_t(\hat{T}_j)/(2\pi)$ [Wb/rad] and $I(\hat{T}_j) = \frac{\mu_0}{2\pi} I_{\mathrm{tor}}(\hat{T}_j)$ [T·m]. Smooth/fit monotone splines for $V(\hat{T}), \psi_t(\hat{T}), I(\hat{T})$ and compute $V'(\psi_t) = \frac{dV/d\hat{T}}{d\psi_t/d\hat{T}}$ and the **island-safe** derivative $\frac{d\hat{T}}{d\psi_t}$ (bounded, smoothly $\to 0$ across any flat-$\hat{T}$ island or stochastic zone).
   *Sanity check at $\hat{T}=1$:* $V(1) \approx 2.9787\,\text{m}^3$, $\Psi_t(1) \approx 0.500\,\text{Wb}$, and $2\pi I(1)/\mu_0 = I_{\mathrm{tor,total}}$.

2. **Step 2 — Parallel Field-Line Tracing (`oft_tracer_rk`):**
   Locate the magnetic axis ($T_{\max}$ at $\phi = 0$, i.e. $z = 0$ in mesh coords) and launch $N_{\mathrm{tr}} \sim 30\text{–}60$ field lines along a radial chord to the outboard wall (plus a few on the inboard side if large islands appear). Integrate each line for ~100–200 field periods (~33–67 full toroidal turns) and accumulate $dl/B$-weighted averages along the trace:
   $$\langle Q \rangle = \frac{\int (Q/B)\,dl}{\int (1/B)\,dl}$$
   recording on each closed trace:
   - $\bar{\hat{T}} = \langle \hat{T} \rangle$ (maps the traced surface to the $\hat{T}$ grid; flag traces with large $\operatorname{std}(\hat{T})$ or wall hits as open/stochastic!),
   - $\iota$ (total poloidal winding angle divided by total toroidal angle $\Delta\phi_{\mathrm{tot}}$, checking sign convention so $\iota > 0$ for NCSX),
   - $B_{\min}, B_{\max} \implies \varepsilon = (B_{\max} - B_{\min}) / (B_{\max} + B_{\min})$,
   - $\langle B^2 \rangle$, $\langle B^{-1} \rangle$,
   - Trapped-particle fraction $f_t = 1 - \frac{3}{4}\langle B^2 \rangle \sum_{q=1}^{N_q} w_q \frac{\lambda_q}{\langle\sqrt{1-\lambda_q B}\rangle}$ using $N_q = 12\text{–}16$ Gauss–Legendre (or $\sqrt{1 - \lambda B_{\max}}$ clustered) quadrature nodes on $[0, 1/B_{\max}]$ evaluated in a **single pass** during/after the trace!

3. **Step 3 — Exact Geometry Factors via Boozer Jacobian Identity:**
   Since $\sqrt{g}_{\mathrm{Boozer}} = (G + \iota I)/B^2 \implies V'(\psi_t)\langle B^2\rangle = 4\pi^2(G + \iota I)$, for quasi-symmetry helicity $N$ ($N = 0$ for NCSX QA; $N = N_{\mathrm{fp}}$ for QH):
   $$G + \iota I = \frac{V'(\psi_t)\,\langle B^2\rangle}{4\pi^2}, \qquad \tilde{G} = G + N I = \frac{V'(\psi_t)\,\langle B^2\rangle}{4\pi^2} + (N - \iota) I, \qquad qR = \frac{V'(\psi_t)\,\langle B^2\rangle\,\langle B^{-1}\rangle}{4\pi^2\,|\iota - N|}$$

4. **Step 4 — Evaluate `redl_bootstrap` & Under-Relax:**
   Using the **physical** target profiles $(n_e(\hat{T}), n_i(\hat{T}), T_e(\hat{T}), T_i(\hat{T}), Z_{\mathrm{eff}})$ — completely decoupled from any artificially scaled $\eta_{\mathrm{sim}}$ or `mu_ion` — compute physical collisionalities (Saxena Eqs. A4–A5 / Landreman Eq. 8):
   $$\nu_{*e} = 6.921\times 10^{-18}\,\frac{qR\, n_e\, Z_{\mathrm{eff}}\, \ln\Lambda_e}{T_e^2\,\varepsilon^{3/2}}, \qquad \nu_{*i} = 4.90\times 10^{-18}\,\frac{qR\, n_i\, Z^4\, \ln\Lambda_{ii}}{T_i^2\,\varepsilon^{3/2}}$$
   with $\ln\Lambda_e = 31.3 - \ln(\sqrt{n_e}/T_e)$, $\ln\Lambda_{ii} = 30 - \ln(Z^3\sqrt{n_i}/T_i^{3/2})$ ($T$ in eV, $n$ in $\text{m}^{-3}$). Pass into `redl_bootstrap` with:
   - `I_psi` $= \tilde{G}$,
   - `dT_e_dpsi` $= \frac{1}{\iota - N}\,\frac{dT_e}{d\hat{T}}\,\frac{d\hat{T}}{d\psi_t}$ (and likewise for $T_i, n_e, n_i$).
   - **Sign verification (DO NOT SKIP):** Check whether `avg_j_bootstrap_times_B` returned by `redl_bootstrap` gives **positive** $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$ (co-$\mathbf{B}$, **increasing** $|\iota|$) for NCSX QA ($N=0$) when $dp/d\psi_t < 0$! Remember `redl_bootstrap` has a leading minus sign (`-I_psi * pe * (bra1+bra2+bra3)`), so with $\tilde{G} > 0$, $\iota > 0$, and $dp/d\psi_t < 0$, $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle > 0$ — verify sign consistency with the orientation of $\mathbf{B}$ from `taylor_vacuum` ($\mathbf{B}\cdot\nabla\phi > 0$ or $< 0$)!
   - Compute $\lambda_{\mathrm{bs}}^{\mathrm{new}}(\hat{T}) = \langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle / \langle B^2\rangle$ (tapered smoothly to 0 in any stochastic/open edge region and clamped smoothly near $\hat{T}=0$ where $\varepsilon \to 0$ and $f_t \to 0$), then under-relax:
     $$\lambda_{\mathrm{bs}}^{(k+1)}(\hat{T}) = (1 - \omega)\,\lambda_{\mathrm{bs}}^{(k)}(\hat{T}) + \omega\,\lambda_{\mathrm{bs}}^{\mathrm{new}}(\hat{T}), \qquad \omega \in [0.5, 0.7]$$

---

## 4. Simple, Realistic NCSX Pressure & Profile Suite

Use a **clean progression** of profiles parameterized on $\hat{T} \in [0, 1]$ (with finite edge pedestal/floor $T_{\mathrm{edge}} = 10\text{–}50\,\text{eV}$, $n_{\mathrm{edge}} = 0.1\text{–}0.2\,n_0$ so $\eta(T)$ and $\nu_*$ stay smooth at the boundary):

| Case | Profile Shape in $s \approx \hat{T}$ | Target $\langle\beta\rangle$ | Purpose |
|---|---|---|---|
| **P0** | Natural uniform-heating steady state (`p_heat = 1 MW` or scaled) | ~0.2% (1 MW), ~1% (5 MW) | Baseline validation against `handoff_ncsx/HANDOFF.md` |
| **P1 (Smooth edge)** | $T_e = T_i = T_{\mathrm{edge}} + (T_0 - T_{\mathrm{edge}})(1 - s)^2$, $n = n_0$ (flat) | **0.5%**, **1.0%**, **2.0%**, **3.5%** | Cleanest first equilibrium + bootstrap test: $dp/ds \to 0$ at wall eliminates edge bootstrap spikes and wall current sheets |
| **P2 (Landreman 2022 style)** | $n = n_{\mathrm{edge}} + (n_0 - n_{\mathrm{edge}})(1 - s^5)$, $T_e = T_i = T_{\mathrm{edge}} + (T_0 - T_{\mathrm{edge}})(1 - s)$ | **1.0%**, **2.5%**, **4.0%** | Realistic reactor/NCSX-like broad density + linear temperature (matches Landreman et al. 2022 Eq. 12 & Saxena 2025 `QA_Case2`) |
| **P3 ($n$/$T$ split check)** | Same total $p(s)$ as P1 @ 2.0%, but $n \propto (1-s)^{1.2}$, $T \propto (1-s)^{0.8}$ vs. flat-$n$/peaked-$T$ | **2.0%** | Isolates bootstrap physics: identical $\nabla p$ (same $J_{\mathrm{bs}}=0$ equilibrium!) but **~30–50% larger $I_{\mathrm{bs}}$** with steeper $\nabla n$ (since $L_{32} < 0$ opposes $L_{31}$) |

Reference scaling for NCSX ($B_{\mathrm{rms}} = 1.55\,\text{T}$, $p = 2 n e T$ for $T_e = T_i$):
- **$\langle\beta\rangle \approx 1.0\%$:** e.g. $n_0 = 5\times 10^{19}\,\text{m}^{-3}$, $T_0 \approx 1.2\text{–}1.8\,\text{keV}$ (depending on profile peaking factor $\langle p\rangle/p_0 \in [1/3, 1/2]$).
- **$\langle\beta\rangle \approx 2.0\text{–}2.5\%$:** e.g. $n_0 = 6\times 10^{19}\,\text{m}^{-3}$, $T_0 \approx 2.0\text{–}2.8\,\text{keV}$ (expected $I_{\mathrm{bs}} \sim 70\text{–}120\,\text{kA}$, $\Delta\iota \sim +0.10\text{–}0.18$).
- **$\langle\beta\rangle \approx 3.5\text{–}4.0\%$:** e.g. $n_0 = 8\times 10^{19}\,\text{m}^{-3}$, $T_0 \approx 2.6\text{–}3.5\,\text{keV}$ (near NCSX `li383` design point, expected $I_{\mathrm{bs}} \sim 140\text{–}180\,\text{kA}$).

---

## 5. Step-by-Step Execution Plan

### Phase 0: Setup, Build & Fast Relaxation Tuning (No Bootstrap Yet)
1. Create a detached worktree from `origin/claude/mug-ncsx-heating-6076b6` (do not pollute the main checkout).
2. Inspect `git diff main..origin/claude/tracer-periodic-boundaries-kthe92` and test whether its 4 commits cherry-pick cleanly onto this branch (if so, run its periodic tracer test to confirm).
3. Build Release with MPI (`OFT_UMFPACK_LONG=ON` if needed; reuse workstation external libs).
4. Execute the fast-convergence tuning from `handoff_ncsx/HANDOFF.md` on `MUG_ncsx_heat` (and optionally a Lagrange-only `MUG_ncsx_heat_lag` comparison):
   - Compare `16×1` vs `8×2` MPI/OpenMP split (`xmhd_nparts = 16,16,16`).
   - Tune `<pre type="block_schur">` + `xmhd_si=1`, `xmhd_si_sound=1`, `ew_forcing=T` at large `dt` (`1e-4` to `1e-3 s`) and check `mu_ion` = 2000, 200, 20.
   - **Check resistive relaxation speed:** For fixed-point equilibrium finding, test raising `eta` (or using constant `eta_temp=-1` with moderate $\eta_{\mathrm{sim}}$) during the damped relaxation phase so both force balance and parallel currents relax on a ~1–10 ms timescale rather than seconds.
5. **Gate 0 (Report & pause before long runs):** Report s/step, iterations/step, memory, and converged P0 baseline state.

### Phase 1: Realistic Pressure Profiles & Fixed-Point Convergence *Without* Bootstrap ($J_{\mathrm{bs}} = 0$)
1. **Implement $\hat{T}$-based pressure control** (in the NCSX driver, no core `xmhd.F90` changes required initially):
   - **Option 1a (Continuous profile-restoring source — recommended first):** Add a gentle relaxation source to the temperature equation in `oft_xmhd_driver`:
     $$S_T(\mathbf{x}) = \frac{T_{\mathrm{target}}\!\left(\hat{T}(\mathbf{x})\right) - T(\mathbf{x})}{\tau_{\mathrm{prof}}}$$
     with $\tau_{\mathrm{prof}}$ chosen slow enough not to shock force balance ($\tau_{\mathrm{prof}} \sim 5\text{–}20\,\Delta t$ or ramped smoothly) while $\kappa_\parallel \gg \kappa_\perp$ keeps $T$ equilibrated along $\mathbf{B}$ (and automatically flat inside islands!). Keep density fixed (`xmhd_adv_den=F` or high $D$ with target $n(\hat{T})$) if prescribing $p(\hat{T}) = 2 n(\hat{T}) e T(\hat{T})$ cleanly.
   - **Option 1b (Staged outer replacement — HINT-like):** Solve a frozen-$\mathbf{B}$ steady anisotropic heat equation (or short MUG heating phase) to get clean $\hat{T}(\mathbf{x})$, directly replace $T(\mathbf{x}) \leftarrow T_{\mathrm{target}}(\hat{T}(\mathbf{x}))$ (and $n(\mathbf{x}) \leftarrow n_{\mathrm{target}}(\hat{T}(\mathbf{x}))$), then run damped MUG with `xmhd_adv_temp=F` (or weak restoring) to relax $\mathbf{B}, \mathbf{V}$ to force balance, and iterate.
   - Compare 1a vs. 1b on P1 @ $\langle\beta\rangle = 1\%$ for convergence speed, smoothness of force balance, and final state agreement!
2. **Run $\beta$-continuation ladder (no bootstrap):** Converge P1 at $\langle\beta\rangle = 0.5\% \to 1.0\% \to 2.0\% \to 3.5\%$ (restarting each step from the previous converged equilibrium), plus P2 at $1.0\%, 2.5\%$.
3. **Define & verify equilibrium convergence metrics** (log every stage):
   - Force-balance residual: $R_{\mathrm{FB}} = \|\mathbf{J}\times\mathbf{B} - \nabla p\|_{L^2} / \|\nabla p\|_{L^2}$ (target $< 1\text{–}2\%$, check pointwise near bean tips too),
   - Velocity / kinetic energy decay: $\max|\mathbf{V}|$ and $E_{\mathrm{kin}} / E_{\mathrm{th}} \ll 10^{-4}$,
   - Profile & field stationarity: $|\Delta \langle\beta\rangle|/\langle\beta\rangle < 10^{-3}$, $\|\Delta \mathbf{B}\|/\|\mathbf{B}\| < 10^{-4}$ over a relaxation window,
   - Magnetic topology: Poincaré sections at $\phi = 0, 30, 60^\circ$ and $\iota(\psi_t)$ profile (checking Shafranov shift, Pfirsch–Schlüter current, and whether any low-order islands open as $\beta$ rises).
   - If testing `xmhd_lag`, verify no Costabel–Dauge corner artifacts near NCSX bean tips by comparing against `xmhd` on P1 @ $1\%$.
4. **Gate 1 (Report & pause):** Report $J_{\mathrm{bs}} = 0$ convergence rates, wall times, force-balance residuals, and Poincaré/$\iota$ diagnostics across P1/P2.

### Phase 2: Implement & Unit-Test the Outer-Loop Bootstrap Module
1. Extract `redl_bootstrap` from `src/physics/grad_shaf_bootstrap.F90` into a reusable shared module (keep TokaMaker tests passing!).
2. Implement the 3D equilibrium-analysis / bootstrap-update module:
   - 3D volume binning for $V(\hat{T}), \Psi_t(\hat{T}), I(\hat{T})$ using mesh-coordinate $\nabla\phi = (0,-z,y)/(y^2+z^2)$.
   - Parallel `oft_tracer_rk` chord tracing for $\iota, \varepsilon, f_t, \langle B^2\rangle, \langle B^{-1}\rangle, \bar{\hat{T}}$ + open/stochastic line flagging.
   - Boozer-identity calculation of $G, \tilde{G}, qR$ + island-safe $\frac{d\hat{T}}{d\psi_t}$ + `redl_bootstrap` call.
3. **Standalone verification BEFORE coupling into MUG evolution:**
   - **Check 1 (Axisymmetric tokamak benchmark):** Run the 3D volume-binning + tracing + `redl_bootstrap` pipeline on a simple axisymmetric tokamak field (or compare against TokaMaker's `jphi_bs_update`) — verify $V, \Psi_t, I, G, \iota, f_t, \varepsilon, \langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$ to $< 1\%$.
   - **Check 2 (NCSX vacuum + P1/P2 profiles):** Evaluate $\iota_{\mathrm{vac}}(\psi_t)$ (verify against `NCSX_vac_ex.ipynb` / expected NCSX $\iota_{\mathrm{vac}} \approx 0.39 \to 0.65$), $V(1) = 2.979\,\text{m}^3$, $\Psi_t(1) = 0.5\,\text{Wb}$, and verify the sign and magnitude of the predicted $I_{\mathrm{bs}}$ on the Phase 1 P1/P2 equilibria.
4. Wire $\mathbf{J}_{\mathrm{bs}}(\mathbf{x}) = \lambda_{\mathrm{bs}}(\hat{T}(\mathbf{x}))\,\mathbf{B}(\mathbf{x})$ into MUG:
   - Start with `oft_xmhd_driver` injection (explicit per step, adding $-\Delta t\,\eta_{\mathrm{curr}}\mu_0 \mathbf{J}_{\mathrm{bs}}$ in weak form to the $B$ RHS — note `oft_xmhd_driver` operates on the RHS vector directly, so project/assemble $\int (\nabla\times\mathbf{w})\cdot \eta_{\mathrm{curr}}\mu_0\mathbf{J}_{\mathrm{bs}}\,dV$ consistently!).
   - If large $\Delta t \sim \tau_R$ makes explicit driver injection unstable, **propose** adding a lagged $\mathbf{J}_{\mathrm{bs}}$ field directly to `xmhd_errmatrix_apply` (plus the Saxena Eq. C3 Ohmic heating fix) to the user before editing `xmhd.F90`.

### Phase 3: Fixed-Point Equilibria *With* Bootstrap Current & Verification
1. **First self-consistent test (P1 @ $\langle\beta\rangle = 1\%$):**
   - Restart from the converged Phase 1 ($J_{\mathrm{bs}} = 0$) equilibrium.
   - Run outer Picard iterations with under-relaxation $\omega = 0.5$ (also test $\omega = 0.7, 1.0$). Track:
     - Outer bootstrap residual: $R_{\mathrm{bs}}^{(k)} = \|\lambda_{\mathrm{bs}}^{\mathrm{new}} - \lambda_{\mathrm{bs}}^{(k)}\|_{L^2} / \|\lambda_{\mathrm{bs}}^{\mathrm{new}}\|_{L^2}$ (target $< 1\%$),
     - Total toroidal current $I_{\mathrm{tor}}^{(k)}$, $\iota^{(k)}(\psi_t)$, force-balance residual $R_{\mathrm{FB}}^{(k)}$, and Poincaré sections.
2. **$\beta$ & profile scan with bootstrap:**
   - Converge P1 at $\langle\beta\rangle = 1.0\% \to 2.0\% \to 3.5\%$ (using continuation from the previous converged bootstrap equilibrium).
   - Converge P2 at $\langle\beta\rangle = 1.0\%, 2.5\%$ (and $4.0\%$ if MHD-stable/well-confined).
   - Run **P3 ($n$/$T$ split check at $\langle\beta\rangle = 2.0\%$):** Confirm identical $J_{\mathrm{bs}}=0$ equilibrium, and ~30–50% higher $I_{\mathrm{bs}}$ & larger $\Delta\iota$ when $\nabla n$ carries more of $\nabla p$.
3. **Critical verification checks:**
   - **$\eta_{\mathrm{sim}}$-invariance test:** Re-converge P1 @ $1\%$ with $\eta_{\mathrm{sim}}$ scaled by $10\times$ (keeping physical $\nu_*$ unchanged). Confirm the converged end-state $I_{\mathrm{tor}}, \iota(\psi_t), R_{\mathrm{FB}}$ agree closely and spurious $\mathbf{E}\times\mathbf{B}$ flow stays negligible.
   - **Quasi-symmetry check:** Compute Saxena's two-term QS error $F_{\mathrm{QS}}$ (Eq. 3.3 of Saxena et al. 2025) on the converged $2.0\text{–}3.5\%$ equilibria to verify that QA symmetry stays well-preserved (confirming validity of the Redl–Landreman isomorphism).
   - **Resolution check:** Verify converged P1 @ $1\text{–}2\%$ global quantities ($\langle\beta\rangle, I_{\mathrm{tor}}, \iota_0, \iota_{\mathrm{edge}}, R_{\mathrm{FB}}$) against FE order 3 (and `xmhd_lag` if used).
   - **Optional gold-standard cross-check:** If SFINCS or MONKES is available on the workstation (or via VMEC/Boozer post-processing), compare the converged MUG $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$ profile against a kinetic run.

---

## 6. Known Pitfalls & Guardrails

1. **Resistivity decoupling:** Never feed MUG's artificially enhanced $\eta_{\mathrm{sim}}$ into $\nu_{*e}, \nu_{*i}$. Always compute $\nu_*$ from the physical $(n, T_e, T_i, Z_{\mathrm{eff}})$ profiles.
2. **Magnetic axis / $\hat{T}=0$ behavior:** Near the axis, $\varepsilon \to 0$, $f_t \to 0$, $V'(\psi_t)$ is finite, and $dp/d\psi_t$ is finite, so $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle \to 0$ cleanly — avoid dividing by $\varepsilon^{3/2}$ when $\varepsilon < 10^{-4}$ (clamp $\varepsilon \ge 10^{-4}$ or zero out $\lambda_{\mathrm{bs}}$ inside $\hat{T} < 0.01$).
3. **Islands & stochastic edges:** Always evaluate $\frac{df}{d\psi_t} = \frac{df}{d\hat{T}}\,\frac{d\hat{T}}{d\psi_t}$ (never $1/(d\psi_t/d\hat{T})$), and taper $\lambda_{\mathrm{bs}}(\hat{T})$ smoothly to zero in open/stochastic boundary layers detected by `oft_tracer_rk`.
4. **Island hysteresis during $\beta$/$I_{\mathrm{bs}}$ ramp:** In 3-period NCSX, watch for $\iota$ crossing low-order rationals ($\iota = 3/6 = 1/2$, $3/5$, $3/4$). Ramping $\beta$ via continuation and using $\omega \le 0.5\text{–}0.7$ avoids overshooting $\iota$ and opening spurious islands.
5. **Conducting wall BC (`bbc='bc'`):** With a fixed perfectly conducting boundary (`NCSX_period.h5`), the total toroidal flux $\Phi_t$ is conserved and the plasma boundary is fixed (fixed-boundary equilibrium). Ensure `p` and `J_bs` taper smoothly near the wall (`P1` first!) to avoid artificial edge current sheets.
6. **Crank–Nicolson & large $\Delta t$:** Nonlinear `xmhd_run` uses $\theta = 1/2$ (not L-stable); monitor kinetic energy and $\max|\mathbf{V}|$ for undamped high-frequency oscillations at large $\Delta t$, and use `xmhd_si` / moderate `mu_ion` / gentle drag if needed.
7. **Single-period factor of $N_{\mathrm{fp}} = 3$:** Double-check $N_{\mathrm{fp}}$ factors in $V(\hat{T})$ (multiply single-period volume by 3) vs. $\Psi_t(\hat{T})$ and $I(\hat{T})$ (divide single-period integral of $\mathbf{B}\cdot\nabla\phi$ or $\mathbf{J}_\mu\cdot\nabla\phi$ by $\Delta\phi = 2\pi/3$, do **not** multiply by 3 again!).
