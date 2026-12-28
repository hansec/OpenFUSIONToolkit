# Handoff (Campaign 2): Free-Boundary & Non-Quasisymmetric 3D MHD Equilibria with Self-Consistent Bootstrap Current in MUG

**Starting Branch:** `claude/mug-ncsx-bootstrap-equil` (worktree `/tmp/oft_ncsx_equil`, built on `origin/claude/mug-ncsx-heating-6076b6` `f0535b05` + periodic tracer `b353f988..21eeac76`; see Campaign 1 report `notes/mug_ncsx_bootstrap_equil_report.md`)  
**Target Machine:** Moderate workstation (~16 physical cores, ~128 GB RAM, Linux/GCC 16 + MPICH + PETSc + UMFPACK)  
**Network & Reference Policy:** You have network access to fetch publicly archived data files (Zenodo, GitHub) and open-source neoclassical solvers (SFINCS, MONKES, `booz_xform`). You do **not** have access to the user's Zotero library; all required literature equations, benchmark numbers, and design lessons from Zotero are distilled directly into Section 2 below.  
**Deliverable:** Write findings, verification tables, and plots to `notes/mug_freeb_nonqs_equil_report.md` and `notes/freeb_nonqs_plots/` (do **not** commit/push handoff notes or reports, and do **not** push branches or open PRs without explicit user permission).

---

## 1. Objective, Scope & Carry-Over Guardrails

Campaign 1 established a fast, verified **fixed-boundary, quasi-symmetric (QA)** 3D MHD fixed-point equilibrium solver in OFT (`xmhd_equil.F90` + `xmhd_equil_diag.F90` + `neoclassical_utils.F90`), converging NCSX up to the design point ($\langle\beta\rangle = 4.0\%$, $I_{\mathrm{tor}} = -176.8\,\text{kA}$, $m/n=5/3$ islands) in **7–8 min at FE `order = 3`** via balanced-SI SER and `p=2 -> p=3` prolongation (`R_FB,core = 3.5%`, `R_FB,par = 0.7%`).

**Campaign 2 shifts focus to the two capabilities needed for general, realistic stellarators:**
1. **Non-Quasisymmetric (Non-QS) Bootstrap Current:** Move beyond the Redl–Landreman QS isomorphism ($N=0$ QA / $N=N_{\mathrm{fp}}$ QH) by extracting **Boozer magnetic spectra $B_{mn}(s)$ directly from MUG's 3D field-line traces** (no VMEC required) and coupling an outer-loop finite-collisionality drift-kinetic solver (**SFINCS** and/or **MONKES**, parallelized across radial surfaces).
2. **Free-Boundary 3D MHD Equilibria:** Move beyond fixed conducting plasma-boundary meshes (`NCSX_period.h5`) to an **extended plasma + SOL/vacuum domain** initialized from **external coil fields** $\mathbf{B}_{\mathrm{coil}}$, with:
   - **Level 1 (Expanded Conducting Shell / Vacuum Vessel):** Inhomogeneous normal field $\mathbf{B}\cdot\hat{\mathbf{n}}|_{\partial\Omega_{\mathrm{out}}} = \mathbf{B}_{\mathrm{coil}}\cdot\hat{\mathbf{n}}$, evolving LCFS detection, $p,\lambda_{\mathrm{bs}} \to 0$ on open field lines, and elevated SOL/vacuum resistivity $\eta_{\mathrm{vac}} \gg \eta_{\mathrm{plasma}}$.
   - **Level 2 (Exact Open Free-Boundary):** Outer-loop 3D Biot–Savart update of $\mathbf{B}_{\mathrm{plasma}}\cdot\hat{\mathbf{n}}|_{\partial\Omega_{\mathrm{out}}}$ so outer-shell image currents vanish completely and equilibria become independent of outer shell radius $r_w/a$.

*(Deferred scope: Physical startup/heating accessibility dynamics will be revisited in a future campaign. Keep the new components modular and restart-compatible so Campaign 3 can run time-dependent `xmhd` on the same free-boundary meshes and kinetic bootstrap interface.)*

### Standing User Preferences & Technical Guardrails
- **Hardware discipline:** Same as Campaign 1 — strictly pin to 16 physical cores (`taskset -c 0-15`, `mpiexec -n 16 -bind-to core:1`, `OMP_NUM_THREADS=1`), zero swap, single run at a time, stop and report at each Gate before launching long multi-hour campaigns.
- **Viscosity:** Keep strictly isotropic and kinematic (`visc_type='kin'`). Do **not** add parallel viscosity (`nu_par`) unasked.
- **Core solver boundary:** Keep time-dependent `src/physics/xmhd.F90` untouched; put fixed-point equilibrium extensions in `xmhd_equil.F90`, `xmhd_equil_diag.F90`, and shared utilities (`neoclassical_utils.F90`).
- **CRITICAL WARNING on Campaign 1 Report Recommendation #1 (Hartmann Drag Preconditioner):**
  Do **NOT** blindly add an unprojected mass-like perpendicular drag $\Delta t \frac{B^2}{\rho_0\eta}(\mathbf{I} - \hat{\mathbf{b}}\hat{\mathbf{b}})$ into `S_V` to chase $\Delta t \to \infty$! In resistive MHD, the true Schur complement $-J_{VB}J_{BB}^{-1}J_{BV}$ has a **near-nullspace** on electrostatic $\mathbf{E}\times\mathbf{B}$ flows ($\mathbf{V}_\perp = \mathbf{B}\times\nabla\phi/B^2$, where $\nabla\times(\mathbf{V}\times\mathbf{B}) \approx 0$). An unprojected $\mathbf{P}_\perp$ mass term penalizes that near-nullspace by $O(\Delta t/\tau_R) \gg 1$ and wrecks GMRES convergence. **Stick with the proven Campaign 1 acceleration workhorse** — balanced-SI SER ($s_{\mathrm{si}}\Delta t/\tau_R \lesssim 0.25$) + adaptive inexact inner Newton + hierarchical `order = 2 -> 3` warm-start — throughout Campaign 2.

---

## 2. Distilled Literature Reference (Self-Contained Summary of Key Papers)

### 2.1 Free-Boundary 3D MHD Equilibria Without Nested-Surface Assumptions

#### A. HINT / HINT2 Method (Harafuji–Hayashi–Sato 1989; Suzuki et al. 2006; Suzuki, *PPCF* **59**, 054008, 2017; Civit-Bertran, Suzuki & Futatani 2026)
- **Field decomposition & relaxation:** Splits $\mathbf{B} = \mathbf{B}_0 + \mathbf{B}_1$, where $\mathbf{B}_0 = \mathbf{B}_{\mathrm{coil}}$ is fixed and $\mathbf{B}_1$ is the plasma response. Alternates:
  - **Step A (Pressure relaxation along field lines):** Enforces $\mathbf{B}\cdot\nabla p = 0$ by averaging $p$ along field lines of prescribed trace length $L_{\mathrm{in}}$ inside the first wall, setting $p = 0$ wherever a field line hits the wall within connection length $L_c < L_{\mathrm{in}}$:
    $$p^{i+1} = \frac{\int_{-L_{\mathrm{in}}}^{L_{\mathrm{in}}} F p^i (dl/B)}{\int_{-L_{\mathrm{in}}}^{L_{\mathrm{in}}} (dl/B)}, \qquad F = \begin{cases} 1, & L_c \ge L_{\mathrm{in}} \\ 0, & L_c < L_{\mathrm{in}} \end{cases}$$
    *Mapping to MUG:* Our anisotropic conduction tracer $-\nabla\cdot(\hat{\mathbf{b}}\hat{\mathbf{b}}\cdot\nabla T + (\kappa_\perp/\kappa_\parallel)\nabla T) = S$ with $T|_{\partial\Omega_{\mathrm{out}}} = 0$ and $\kappa_\perp/\kappa_\parallel = 10^{-5}\text{–}10^{-6}$ naturally flattens $T$ across islands and drops $T$ toward $0$ on short-connection-length open field lines! Combining $\hat{T}$ with `oft_tracer_rk` wall-hit / connection-length flagging gives a clean, continuous LCFS mask without noisy point-by-point grid tracing.
  - **Step B (Dissipative MHD relaxation):** Advances $\partial_t \mathbf{v} = -\nabla p + \mathbf{j}_1\times(\mathbf{B}_0+\mathbf{B}_1)$ and $\partial_t \mathbf{B}_1 = \nabla\times[\mathbf{v}\times(\mathbf{B}_0+\mathbf{B}_1) - \eta(\mathbf{j}_1 - \mathbf{j}_{\mathrm{net}})]$ with $\mathbf{j}_{\mathrm{net}} = (\langle\mathbf{j}_{\mathrm{net}}\cdot\mathbf{B}\rangle/\langle B^2\rangle)\mathbf{B}$.
- **Outer boundary condition:** In basic HINT (Suzuki 2017, Eqs. 19–21), the outer computational box uses a conducting wall $\partial_t(\mathbf{B}\cdot\hat{\mathbf{n}}) = 0$, $\mathbf{v}=0$ placed well outside the first wall; in full free-boundary HINT/PIES, $\mathbf{B}_1|_{\partial\Omega_{\mathrm{out}}}$ is updated iteratively from $\mathbf{j}_1$ via the 3D Biot–Savart integral so wall image currents vanish.
- **VMEC vs. HINT LHD Benchmark (Civit-Bertran, Suzuki & Futatani 2026):**
  - LHD ($M = 10$, $L = 2$, $\gamma = 1.254$, $B_q = 100\%$, $a \approx 0.6\,\text{m}$, $B_0 \le 3\,\text{T}$), three vacuum axis positions $R_{\mathrm{ax},V} = 3.53\,\text{m}$ (inward), $3.60\,\text{m}$ (standard), $3.85\,\text{m}$ (outward), $\beta_0 \in [0\%, 5\%]$ with $p(s) = p_0(1-s)$.
  - **Key physics result:** At low $\beta_0$, VMEC and HINT agree closely on $\langle R_{\mathrm{ax}}\rangle$, $\iota_0$, and $V_{\mathrm{LCFS}}$. Above a configuration-dependent critical $\beta_0$ (lowest for outward-shifted $3.85\,\text{m}$, highest for inward-shifted $3.53\,\text{m}$), Pfirsch–Schlüter currents drive edge island overlap and stochastization, **shrinking $V_{\mathrm{LCFS}}$** in HINT while VMEC (constrained to nested surfaces) diverges.

#### B. PIES Free-Boundary NCSX & Island Healing (Reiman et al., *Fusion Sci. Technol.* **51**, 145–165, 2007)
- Solves $\mathbf{J} = \mu\mathbf{B} + \mathbf{J}_\perp$ with $\mathbf{B}\cdot\nabla\mu = -\nabla\cdot\mathbf{J}_\perp$ via Picard iteration with strong under-relaxation ($\alpha \approx 0.98\text{–}0.99$), flattening $p$ and $J_\parallel$ across islands and stochastic regions, and matching to exterior vacuum fields via Biot–Savart/virtual casing.
- **Key NCSX findings:** At $\langle\beta\rangle \approx 4\%$ with $I_{\mathrm{bs}} \approx 175\,\text{kA}$, resonant Pfirsch–Schlüter and bootstrap currents open natural islands at $|\iota| = 3/5 = 0.60$ ($m/n=5/3$) and $|\iota| = 3/6 = 0.50$. Free-boundary coil perturbation harmonics strongly influence edge island widths and LCFS position; bootstrap current shifts $\iota$ upward and can either heal or enlarge specific island chains depending on shear sign.

#### C. NTEC Free-Boundary CFQS $\beta$-Limit Study (Zhang et al., 2026)
- Uses $C^1$ Bell finite elements (M3D-C1-like) in an extended domain with external modular/TF/PF coils.
- **Key finding on bootstrap vs. $J_{\mathrm{bs}}=0$ in free-boundary QA:** With bootstrap current, $\iota$ rises through low-order rationals ($2/5$, $2/4$) and edge islands open into **open field lines** much earlier than in fixed-boundary or $J_{\mathrm{bs}}=0$ runs, causing rapid shrinkage of the regular/nested volume and growth of the open-field-line volume $V_{\mathrm{open}}$ where $\nabla_\parallel p = 0$ can no longer be maintained.

---

### 2.2 Non-Quasisymmetric Bootstrap Current Theory & Practical Options

#### Why the Redl–Landreman Isomorphism Fails Outside QA/QH
The Redl–Landreman formula (Landreman, Buller & Drevlak, *Phys. Plasmas* **29**, 082501, 2022) relies on exact quasisymmetry $B = B(\psi, M\theta_B - N\zeta_B)$ in Boozer coordinates, where all neoclassical drives collapse to a single helicity $N$ ($N=0$ for QA, $N=\pm N_{\mathrm{fp}}$ for QH) and intrinsic ambipolarity makes $J_{\mathrm{bs}}$ independent of $E_r$.

In **general non-QS stellarators** (e.g., quasi-isodynamic W7-X, heliotrons like LHD, or NCSX with non-negligible symmetry-breaking ripple):
1. Multiple $(m, n)$ Boozer harmonics compete with **opposite signs** — toroidal curvature ($n=0$) drives positive tokamak-like $J_{\mathrm{bs}}$, while helical curvature ($n \neq 0$) drives opposite-sign $J_{\mathrm{bs}}$. In W7-X (quasi-isodynamic, QI), these **nearly cancel** ($I_{\mathrm{bs}} \sim 10\text{–}50\,\text{kA}$ instead of hundreds of kA), whereas Redl with $N=0$ predicts a completely wrong, massive tokamak-like current.
2. Outside exact QS, ambipolarity $\Gamma_i(E_r) = \Gamma_e(E_r)$ determines a finite radial electric field $E_r$, which modifies the finite-collisionality ($\sqrt{\nu}$ / $\nu$-regime) bootstrap current.

#### Option N1 — Analytic Low-Collisionality $1/\nu$ Formula (Shaing & Callen 1983; Helander, Parra & Newton, *J. Plasma Phys.* **83**, 905830206, 2017) — *Diagnostic / Reference Only!*
For completeness, HPN (2017, Eq. 5.25) gives the general-3D $1/\nu$-regime bootstrap current (3-Sonine collision operator, $Z_{\mathrm{eff}}=1$):
$$\langle J_\parallel B\rangle = n\,(f_s + \langle u B^2\rangle)\,\frac{1.66 - 1.55 f_t + 0.30 f_t^2}{1 - 0.32 f_t - 0.36 f_t^2 + 0.09 f_t^3}\left[T_e A_{1e} - \frac{(0.73 - 0.42 f_t)f_c}{1 - 0.94 f_t + 0.18 f_t^2}T_e A_{2e} + T_i A_{1i} - \frac{(1.17 - 0.89 f_t)f_c}{1 - 1.27 f_t + 0.37 f_t^2}T_i A_{2i}\right]$$
where $f_c = 1 - f_t$, $A_{1a} = \frac{d\ln p_a}{d\psi} + \frac{e_a}{T_a}\frac{d\Phi}{d\psi}$ ($E_r$ cancels in pure $1/\nu$), $A_{2a} = \frac{d\ln T_a}{d\psi}$, and the geometry factor $f_s + \langle u B^2\rangle$ is defined by:
$$f_s = \frac{3\langle B^2\rangle}{4}\int_0^{1/B_{\max}} \frac{\langle g_4\rangle \lambda\,d\lambda}{\langle\sqrt{1-\lambda B}\rangle}, \qquad g_4(\lambda, l) = \xi \int_{l_{\max}}^l (\hat{\mathbf{b}}\times\nabla\psi)\cdot\nabla(\xi^{-1})\,dl', \qquad \mathbf{B}\cdot\nabla u = -\nabla\cdot\!\left(\frac{\mathbf{B}\times\nabla\psi}{B^2}\right)$$
with $u(B_{\max}) = 0$ and $\xi = \sqrt{1 - \lambda B}$.
- **Why NOT to use Option N1 (or BOOTSJ) as the production model:**
  1. **Rational-surface singularities:** Solving $\mathbf{B}\cdot\nabla u = \text{RHS}$ in Fourier space divides by $m\iota - n$, producing huge unphysical spikes near every rational surface (demonstrated in Landreman et al. 2022, Sec. VII, Fig. 16: BOOTSJ is severely noisy without ad-hoc `damp_bs`, and inaccurate even with smoothing).
  2. **Slow collisionality convergence:** HPN (2017, Sec. 7, Eq. 7.12) proves that finite-collisionality corrections scale as $\Delta\xi \sim \nu_*^{2/5}$ (or $\nu_*^{1/2}$), so the collisionless $1/\nu$ asymptote is rarely reached at realistic stellarator collisionalities!

#### Option N2 (RECOMMENDED PRODUCTION PATH) — Finite-Collisionality Drift-Kinetic Coupling (SFINCS and/or MONKES) via Field-Line Boozer Spectra
Because our outer Picard loop only evaluates the bootstrap profile **5–10 times** per equilibrium across **~15–25 radial surfaces** — and every radial surface is **completely independent** — we can run a true finite-collisionality drift-kinetic solver in parallel across our 16 pinned cores with ~10–60 s wall time per outer update!

1. **SFINCS** (Landreman et al., *Phys. Plasmas* **21**, 042503, 2014; [`https://github.com/landreman/sfincs`](https://github.com/landreman/sfincs)):
   - Solves the radially local 4D drift-kinetic equation in Boozer coordinates $(\theta_B, \zeta_B, v, \xi)$ with the full linearized **momentum-conserving Fokker–Planck** collision operator, arbitrary species ($e, i$, impurities), finite collisionality, and finite $E_r$ (can solve ambipolarity $\Gamma_i(E_r) = \Gamma_e(E_r)$ directly!).
   - Directly outputs $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$ with **no** momentum-correction post-processing and **no** rational-surface singularities.
   - Built on **Fortran + PETSc** (already installed on this workstation!). Running 16 single-core SFINCS surface jobs concurrently takes ~5–30 s per outer update at moderate resolution ($N_\theta = 13\text{–}17, N_\zeta = 15\text{–}21, N_\xi = 24\text{–}36, N_x = 5$).
2. **MONKES** (Escoto, Velasco, Calvo, Landreman & Parra, *Nucl. Fusion* **64**, 076030, 2024; [`https://github.com/JavierEscoto/MONKES`](https://github.com/JavierEscoto/MONKES)):
   - Fast spectral monoenergetic drift-kinetic solver (same pitch-angle equation as DKES, Eq. 1 of Escoto 2024) computing $(\hat{D}_{11}, \hat{D}_{31}, \hat{D}_{33})$ across $\hat{\nu} \in [10^{-5}, 300]\,\text{m}^{-1}$ and $\hat{E}_r$ in $\le 1\,\text{min}$ on 1 core; benchmarked to $< 3\%$ against DKES and SFINCS on **W7-X EIM**, **W7-X KJM**, and **CIEMAT-QI** (Escoto 2024 Figs. 8–10).
   - Requires thermal energy convolution + momentum correction (e.g., Sugama–Nishimura / Taguchi / Maasberg) to turn monoenergetic $D_{31}(\hat{\nu}, \hat{E}_r)$ into $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$, which makes **SFINCS simpler and higher-fidelity for direct $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$**, while **MONKES** is ideal as an ultra-fast cross-check (and ships W7-X EIM/KJM reference data in its GitHub repo!).
3. **Practical Hybrid Acceleration (Landreman 2022 Pattern):**
   - For QA/QH or weakly non-QS devices, you can run initial outer iterations with Redl (or frozen kinetic $L_{31}^{\mathrm{eff}}$) and polish the final 2–4 outer iterations with full SFINCS! For strongly non-QS devices (W7-X, LHD), run SFINCS from Outer 1, reusing $E_r(s)$ and recomputing SFINCS every 1–2 outer MHD updates (with $\omega = 0.5$ under-relaxation on $\lambda_{\mathrm{bs}}(s)$).

---

### 2.3 Exact Field-Line Boozer Spectrum Extractor (No VMEC Needed!)

Both SFINCS and MONKES take a tiny per-surface input: $(\iota, G, I, \psi_t)$ plus the Boozer Fourier harmonics $B_{mn}$ of $B(\theta_B, \zeta_B) = \sum_{m,n} B_{mn}\cos(m\theta_B - n N_{\mathrm{fp}}\zeta_B)$ (plus $\sin$ terms if stellarator symmetry is broken).

**Exact identity for extracting $B_{mn}$ directly from `oft_tracer_rk` trajectories:**
In Boozer coordinates, $\sqrt{g}_B = (G + \iota I)/B^2$ and $\mathbf{B}\cdot\nabla\zeta_B = 1/\sqrt{g}_B$, $\mathbf{B}\cdot\nabla\theta_B = \iota/\sqrt{g}_B$. Therefore, along any magnetic field line ($d\mathbf{r}/dl = \mathbf{B}/B$):
$$\frac{d\zeta_B}{dl} = \frac{B}{G + \iota I}, \qquad \frac{d\theta_B}{dl} = \frac{\iota B}{G + \iota I} \implies \theta_B(l) = \theta_{B,0} + \iota\,\zeta_B(l)$$
where $G + \iota I = V'(\psi_t)\langle B^2\rangle/(4\pi^2)$ is **already computed** in `xmhd_equil_diag.F90`!
- For stellarator-symmetric fields, launching the trace on the outboard midplane symmetry line ($\phi = 0, Z = 0$) sets $\theta_{B,0} = 0, \zeta_{B,0} = 0$ **identically**.
- **Uniform Boozer-angle measure:** Because $d\zeta_B \propto B\,dl$ whereas the flux-surface average weight is $dl/B$, for any function $F(\theta_B, \zeta_B)$:
  $$\frac{1}{4\pi^2}\iint F(\theta_B,\zeta_B)\,d\theta_B\,d\zeta_B = \frac{\langle F B^2\rangle}{\langle B^2\rangle} = \frac{\int F(l)\,B(l)\,dl}{\int B(l)\,dl} = \frac{\int F(\zeta_B)\,d\zeta_B}{\int d\zeta_B}$$
- **Recommended numerical extraction (avoids $O(1/L)$ finite-trace spectral leakage!):**
  Rather than raw trapezoidal Fourier projection (which leaks $O(1/L)$ near rationals), sample $N_{\mathrm{samp}} \sim 2000\text{–}4000$ points uniformly in $\zeta_B$ along a trace of `nfp_trace = 150–300` field periods, and solve a small linear least-squares fit (e.g. $m \in [0, 6]$, $n \in [-6, 6]$, $\sim 50\text{–}85$ cosine modes for stellarator-symmetric fields, QR/SVD via LAPACK `DGELSS` with tiny ridge $\epsilon \sim 10^{-10}$):
  $$B(\zeta_{B,k}) \approx \sum_{(m,n)} B_{mn}\cos\!\left((m\iota - n N_{\mathrm{fp}})\zeta_{B,k}\right)$$
  Check the residual $\|B - B_{\mathrm{fit}}\|_{L^2}/\|B\|_{L^2}$ (typically $< 10^{-3}$ on good flux surfaces — this simultaneously provides an **exact, VMEC-free flux-surface quality & Boozer-spectrum diagnostic**!).
- **Sign check:** Verify that $\zeta_B$ increases in the same toroidal direction as $\mathbf{B}\cdot\nabla\phi$ (or standard right-handed $\phi$), and cross-check the sign of $\iota$, $G$, $I$, and $n$ against `booz_xform` on a known VMEC `wout_*.nc` file before connecting to SFINCS/MONKES!

---

## 3. Public Data Files & Open-Source Tools (Fetchable Over Network)

| Resource | URL / DOI | What to fetch & how to use it |
|---|---|---|
| **Landreman, Buller & Drevlak (2022) finite-$\beta$ QA & QH** | [`https://doi.org/10.5281/zenodo.6520103`](https://doi.org/10.5281/zenodo.6520103) | VMEC `input.*` / `wout_*.nc` + SFINCS reference files for **QH $\beta=2.5\%$** (Sec. VI.A, $N_{\mathrm{fp}}=4, N=4, n_0=2.2\times 10^{20}\,\text{m}^{-3}, T_0=10\,\text{keV}, I_p\approx 1.2\,\text{MA}$), **QH $\beta=5.0\%$** (Sec. VI.B, $n_0=3\times 10^{20}, T_0=15\,\text{keV}$), and **QA $\beta=2.5\%$** (Sec. VI.C / `QA_Case2`, $N_{\mathrm{fp}}=2, N=0, n_0=2.38\times 10^{20}, T_0=9.45\,\text{keV}, I_p=2.72\,\text{MA}$). Common scaling: $a=1.70\,\text{m}, \bar{B}=5.86\,\text{T}$, $n(s)=n_0(1-s^5), T(s)=T_0(1-s), Z_{\mathrm{eff}}=1$. |
| **W7-X Coils & Configurations** | SIMSOPT (`pip install simsopt` or clone [`https://github.com/hiddenSymmetries/simsopt`](https://github.com/hiddenSymmetries/simsopt)): `simsopt.configs.get_w7x_data()`, plus `w7x-twin` / `coils.w7x` | 5-field-period ($N_{\mathrm{fp}}=5$) W7-X non-planar modular coils (5 unique types $\times 10 = 50$ coils) + planar A/B coils (20 coils). Gives **Standard / EIM** (planar currents = 0, edge $5/5$ island divertor) and **High-Mirror KJM** configurations! |
| **NCSX `li383` Winding Surface / Coils** | Already in repo: `src/examples/ThinCurr/REGCOIL/regcoil_out.li383.nc`; also `landreman/regcoil` & `hiddenSymmetries/simsopt` NCSX examples | `regcoil_out.li383.nc` contains both `plasma` boundary and `coil` winding surface + REGCOIL surface current potential $\Phi_{\mathrm{coil}}$ (contours of $\Phi_{\mathrm{coil}}$ give discrete modular coils, or evaluate Biot–Savart directly from the surface current!). Also check `hiddenSymmetries/simsopt` for filament `coils.ncsx` / `li383`. |
| **Wiedman, Buller & Landreman (2024) QH Modular Coils** | [`https://doi.org/10.5281/zenodo.10211349`](https://doi.org/10.5281/zenodo.10211349) | VMEC equilibria + modular filament coils for QH ($N_{\mathrm{fp}}=4, N=4$) configurations — optional free-boundary QH test. |
| **SFINCS** | [`https://github.com/landreman/sfincs`](https://github.com/landreman/sfincs) | Compile Fortran version v3 against the workstation's existing MPICH + PETSc + OpenBLAS. |
| **MONKES** | [`https://github.com/JavierEscoto/MONKES`](https://github.com/JavierEscoto/MONKES) | Fast monoenergetic solver + **includes W7-X EIM, W7-X KJM, and CIEMAT-QI reference datasets and benchmarks**! |
| **`booz_xform`** | `pip install booz_xform` ([`https://github.com/hiddenSymmetries/booz_xform`](https://github.com/hiddenSymmetries/booz_xform)) | Ground-truth Boozer transform on VMEC `wout_*.nc` files for unit-testing our MUG field-line Boozer spectrum extractor. |

---

## 4. Free-Boundary Architecture in OFT / MUG

### 4.1 Existing OFT Hooks to Leverage
- **Inhomogeneous normal-$\mathbf{B}$ preservation (`divout%bnorm`):** OFT's `hcurl_grad_divout` (`src/fem/hcurl_grad_operators.F90:1366`) already supports an arbitrary boundary normal flux source `divout%bnorm` (see `xmhd.F90:785–791` when `xmhd_bnorm_force = .FALSE.`). When `bbc = 'bc'` and `divout%bnorm` is populated from the initial $\mathbf{B}_{\mathrm{coil}}$ (and updated in Level 2), `eq_divout%apply` cleans $\nabla\cdot\mathbf{B} = 0$ in the interior **without** forcing $\mathbf{B}\cdot\hat{\mathbf{n}} = 0$ on the outer shell!
- **Coil Biot–Savart evaluation:** `ThinCurr` (`src/physics/thin_wall.F90`, `tw_coil_set`) already represents 3D piecewise-linear filament coils and ring coils, or a short dedicated Biot–Savart Fortran/OpenMP subroutine can evaluate $\mathbf{B}_{\mathrm{coil}}(\mathbf{x})$ at all mesh quadrature/projection points in $< 1\,\text{s}$ (summing over all $N_{\mathrm{fp}}$ field periods of the full coil set so the single-period mesh gets the exact total 3D vacuum field!).
- **Single-period mesh coordinate convention:** Remember OFT revolves periodic meshes around the **x-axis**:
  $$(x, y, z)_{\mathrm{mesh}} = (Z, X, Y)_{\mathrm{device}}, \qquad R = \sqrt{y^2 + z^2}, \qquad \phi = \operatorname{atan2}(z, y) \in [-\pi/N_{\mathrm{fp}}, +\pi/N_{\mathrm{fp}}]$$
  Always transform coil coordinates and Biot–Savart vectors `(Bx, By, Bz)_mesh = (BZ, BX, BY)_device` consistently!
- **Projecting $\mathbf{B}_{\mathrm{coil}}$ into `H(curl) + grad(H^1)`:** Solve the $L^2$ projection $\int \mathbf{w}\cdot\mathbf{B}\,dV = \int \mathbf{w}\cdot\mathbf{B}_{\mathrm{coil}}\,dV$ on `xmhd_ML_hcurl_grad` (or directly set the `H(curl)` edge DOFs via edge-tangent quadrature of $\mathbf{A}_{\mathrm{coil}}$ so $\mathbf{B}_{\mathrm{coil}} = \nabla\times\mathbf{A}_{\mathrm{coil}}$ is **identically divergence-free** on the mesh!).
  *Tip:* Initializing via the coil **vector potential** $\mathbf{A}_{\mathrm{coil}}(\mathbf{x}) = \frac{\mu_0}{4\pi}\sum_c I_c \oint \frac{d\mathbf{l}'}{|\mathbf{x}-\mathbf{x}'|}$ projected onto `oft_hcurl` (so `B_curl = curl(A)` or `L2`-projecting $\mathbf{B}_{\mathrm{coil}}$ then applying `divout` with `divout%bnorm` set from $\mathbf{B}_{\mathrm{coil}}\cdot\hat{\mathbf{n}}$) guarantees exact $\nabla\cdot\mathbf{B} = 0$ and exact $\mathbf{B}\cdot\hat{\mathbf{n}}$ at machine precision! Verify $\nabla\times\mathbf{B}_{\mathrm{coil}} \approx 0$ and compare vacuum Poincaré sections + $\iota_{\mathrm{vac}}(s)$ against direct Biot–Savart tracing before running any finite-$\beta$ step.

### 4.2 Level 1 (Expanded Conducting Shell) vs. Level 2 (Exact Open Free-Boundary)

#### Level 1: Expanded Shell + Evolving LCFS + Spatially Varying $\eta(\mathbf{x})$
1. **Extended mesh:** Generate a smooth single-period conformal outer shell $\partial\Omega_{\mathrm{out}}$ enclosing the vacuum LCFS with generous clearance (e.g., expanded radially by factor $1.35\text{–}1.60$ around the magnetic axis, or the actual vacuum vessel/first wall, staying cleanly inside the coil winding surface so no coil intersects the mesh!).
2. **Evolving LCFS identification & profile mapping:**
   - Solve the anisotropic conduction tracer $T$ on the full extended mesh with $T|_{\partial\Omega_{\mathrm{out}}} = 0$ and $\kappa_\perp/\kappa_\parallel = 10^{-5}\text{–}10^{-6}$ (test `1e-5` vs `1e-6` so open field lines stay sharply separated from closed surfaces while CG+UMFPACK stays fast).
   - Trace `ntr = 48–64` lines from the magnetic axis out to $\partial\Omega_{\mathrm{out}}$; find the outermost closed surface (longest trace surviving `nfp_trace` periods without hitting $\partial\Omega_{\mathrm{out}}$), recording $\hat{T}_{\mathrm{LCFS}} = \langle\hat{T}\rangle_{\mathrm{LCFS}}$.
   - Define the **plasma-normalized flux label** $s_p = \operatorname{clip}(\hat{T}/\hat{T}_{\mathrm{LCFS}},\, 0,\, 1)$, and apply a smooth $C^2$ transition across $s_p \in [1-\delta_s, 1]$ ($\delta_s \approx 0.03\text{–}0.05$) so $p(s_p) \to 0$ and $\lambda_{\mathrm{bs}}(s_p) \to 0$ cleanly outside the LCFS!
   - *(Bonus check: monitor the open-field-line volume $V_{\mathrm{open}}$, LCFS volume $V_{\mathrm{LCFS}}$, and any edge island chains — e.g., W7-X's $5/5$ divertor islands!)*
3. **Spatially varying resistivity $\eta(\mathbf{x})$ in `xmhd_equil.F90`:**
   - Replace scalar `eta_sim` with a smooth FE field $\eta(\mathbf{x})$ equal to $\eta_{\mathrm{plasma}}$ inside the LCFS ($s_p < 1$) and $\eta_{\mathrm{vac}} = R_\eta\,\eta_{\mathrm{plasma}}$ ($R_\eta \in [10, 100]$) in the open-field-line SOL/vacuum region, transitioning smoothly across $s_p \in [0.98, 1.05]$.
   - High $\eta_{\mathrm{vac}}$ forces $\mathbf{J}_{\mathrm{SOL}} \to 0$ rapidly on the fast timescale $\tau_{R,\mathrm{vac}} = \tau_R / R_\eta$ while preserving $\nabla\cdot\mathbf{B} = 0$ everywhere!
   - *Conditioning check:* Verify how $R_\eta = 1, 10, 30, 100$ affects `J_BB` GMRES iterations and the balanced-SI window (keep `xmhd_si` weighted appropriately so the vacuum region isn't frozen by SI!). Also check setting $\mathbf{V}$ damping or zeroing $\nabla p$ strictly in the vacuum region so $\mathbf{V}_{\mathrm{vac}} \approx 0$.

#### Level 2: Exact Open Free-Boundary via Outer Biot–Savart Normal-Field Update
An expanded conducting shell at $r_w/a = 1.5$ is a great first step, but when the plasma carries significant net current $I_{\mathrm{bs}}$ (NCSX, QA, QH) or shifts outward at high $\beta$, the conducting shell carries **image currents** that exert a stabilizing restoring force absent in a true free-boundary equilibrium.
- **Exact outer Picard update (eliminates wall image currents):**
  1. At the end of outer iteration $k$, compute the plasma-induced magnetic field at the boundary faces/vertices of $\partial\Omega_{\mathrm{out}}$ via 3D Biot–Savart over the interior current $\mathbf{J}(\mathbf{x}') = \frac{1}{\mu_0}\nabla\times\mathbf{B}$:
     $$\mathbf{B}_{\mathrm{pl}}^{\mathrm{BS}}(\mathbf{x}_b) = \frac{\mu_0}{4\pi}\sum_{m=0}^{N_{\mathrm{fp}}-1}\int_{\Omega_1,\, |\mathbf{J}|>\epsilon} \frac{\left(\mathbf{R}_m\mathbf{J}(\mathbf{x}')\right)\times(\mathbf{x}_b - \mathbf{R}_m\mathbf{x}')}{|\mathbf{x}_b - \mathbf{R}_m\mathbf{x}'|^3}\,dV'$$
     where $\mathbf{R}_m$ is rotation by $2\pi m / N_{\mathrm{fp}}$ about the mesh $x$-axis! (Since $\mathbf{J} \approx 0$ outside the LCFS, every source point $\mathbf{x}'$ is separated from $\mathbf{x}_b \in \partial\Omega_{\mathrm{out}}$ by the vacuum gap $\Delta r \ge 0.3\,a$ — **completely nonsingular, smooth, and trivially MPI-parallel!** For ~10k plasma cells and ~2k boundary nodes, this takes `< 1–2 s` on 16 cores!)
  2. Under-relax the target normal boundary field:
     $$B_{n,\mathrm{target}}^{(k+1)} = \mathbf{B}_{\mathrm{coil}}\cdot\hat{\mathbf{n}} + (1 - \omega_b)\,B_{n,\mathrm{pl}}^{(k)} + \omega_b\,\mathbf{B}_{\mathrm{pl}}^{\mathrm{BS}}\cdot\hat{\mathbf{n}} \qquad (\omega_b \in [0.3, 0.6])$$
  3. Apply the boundary normal-field increment $\Delta B_n = B_{n,\mathrm{target}}^{(k+1)} - \mathbf{B}^{(k)}\cdot\hat{\mathbf{n}}|_{\partial\Omega_{\mathrm{out}}}$ cleanly **without introducing interior current** by solving the scalar Laplace Neumann problem on $\Omega_1$:
     $$\nabla^2 \phi_b = 0 \text{ in } \Omega_1, \qquad \frac{\partial\phi_b}{\partial n}\Big|_{\partial\Omega_{\mathrm{out}}} = \Delta B_n \quad (\text{periodic across }\phi = \pm\pi/N_{\mathrm{fp}})$$
     (exact same SPD CG + UMFPACK solver as the tracer, takes `< 0.1 s`!), then update $\mathbf{B}^{(k)} \leftarrow \mathbf{B}^{(k)} + \nabla\phi_b$ (which enters purely in the `H^1`-gradient subspace of `xmhd_ML_hcurl_grad`, so $\nabla\times(\nabla\phi_b) \equiv 0$ and $\nabla\cdot(\nabla\phi_b) \equiv 0$!) and refresh `divout%bnorm` to $B_{n,\mathrm{target}}^{(k+1)}$!
  4. **Exact convergence check:** At convergence, $\mathbf{B}^{(k)}\cdot\hat{\mathbf{n}}|_{\partial\Omega_{\mathrm{out}}} = (\mathbf{B}_{\mathrm{coil}} + \mathbf{B}_{\mathrm{pl}}^{\mathrm{BS}})\cdot\hat{\mathbf{n}}$ and the **exterior** harmonic field is uniquely determined — meaning the converged interior equilibrium is **100% independent of the outer shell radius $r_w/a$**! *(Important nuance: if $\partial\Omega_{\mathrm{out}}$ encloses net toroidal current $I_{\mathrm{tor}}$, check that the net toroidal flux $\Phi_t$ through the outer shell cross-section also adjusts consistently with the plasma's diamagnetic/paramagnetic poloidal current, or verify whether the exterior flux linkage across $\phi$-cuts needs a harmonic toroidal-loop mode $\nabla\phi$ update when $I_{\mathrm{pol,wall}} \neq 0$ — test this explicitly on the TokaMaker free-boundary tokamak benchmark in Phase 2!)*

---

## 5. Step-by-Step Execution Plan & Gates *(Updated Post-Gate 1)*

> **Status (2026-12-25):** **Phases 0 and 1 are COMPLETE (Gates 0 & 1 Passed)** — see `notes/mug_freeb_nonqs_equil_report.md` (Sections 1–5). Key Phase 1 outcomes adopted for Phases 2–3:
> - **SFINCS v3 only (skip MONKES compilation/wrapping):** 16-core parallel ambipolar SFINCS v3 runs in `16–34 s/iter` (`3.0–3.7 s` at $E_r=0$) with `useDKESExBDrift = .true.` and full momentum-conserving collisions — no MONKES wrapper needed.
> - **Reuse the decoupled Python outer coupler + bit-continuous `(B, V)` HDF5 restart** (`run_phase1_coupled.py`, which cut W7-X inner wall time `2.3×` with zero MPI contention) to orchestrate both SFINCS and Level 2 outer Biot–Savart updates in Phases 2–3.
> - **True no-wall BC note:** Because free-boundary equilibria always require a vacuum/SOL buffer so the LCFS and edge islands can move freely, Level 2 outer Biot–Savart + harmonic $\nabla\phi_b$ lift already provides a true no-wall equilibrium BC without Duffy/singular quadrature (see `notes/mug_nowall_magnetic_bc_design_note.md` for future dynamical-MUG options).

### Phase 0–1 Status & Quick Pre-Phase-2 Polish (~15 min)
- ~~**Phase 0 & Phase 1 core work:**~~ Complete (`vmec_period_mesh.py`, `qs_N`, QH/QA $\beta=2.5\%$, Hanning-windowed $O(1/L^3)$ field-line Boozer extractor verified to `0.01–0.19%`, 16-core ambipolar SFINCS v3 coupled to NCSX P1/P2 and W7-X KJM).
- **Quick Polish A (7 min — apples-to-apples paper benchmark):** Re-run fixed-boundary **`qh_b25_bs`** once with **`use_psi_profile = .TRUE.`** (added in Phase 1, fixing the $\hat{T}$ vs. $s_\psi$ elongation offset that gave $\langle\beta\rangle = 1.93\%$ instead of `2.47%`) plus a 1-shot SFINCS check against the Zenodo `6520103` SFINCS reference.
- **Quick Polish B (needed directly for Phase 3 W7-X):** Add configurable trace launch plane `phi_launch` (supporting the **wide half-period symmetry plane** $\phi = \pi/N_{\mathrm{fp}}$, e.g. $36^\circ$ for W7-X) so traced lines cover $s_\psi \to 0.95$ instead of clipping the thin $\phi=0^\circ$ bean waist at $s_\psi \approx 0.70$.
  - **CRITICAL Boozer phase guardrail:** On $\phi = \pi/N_{\mathrm{fp}}$, $\zeta_{B,0} = \pi/N_{\mathrm{fp}}$ shifts $\cos(m\theta_B - n N_{\mathrm{fp}}\zeta_B)$ by $(-1)^n$. Immediately verify `.bc` mode signs against VMEC `boozmn` on W7-X KJM and confirm whether extending $s_\psi \to 0.95$ closes the small `1.7 kA` gap between `I_tor = -16.5 kA` and `I_SF = -14.8 kA`!

### Phase 2: Free-Boundary 3D MHD Infrastructure & TokaMaker Benchmark
1. **Implement Free-Boundary Support in `xmhd_equil.F90`, `xmhd_equil_diag.F90`, and the Decoupled Outer Coupler:**
   - **Mesh clearance guard:** Add an automatic minimum coil-to-shell clearance check to `vmec_period_mesh.py --expand-factor` (warn/abort if minimum distance to any filament coil is `< 2 * h_edge`). Support a non-uniform or vessel-conformal outer shell if uniform radial expansion clips W7-X's inboard bean coils.
   - **Coil vacuum initialization:** 3D Biot–Savart coil field initializer (from `coils.*` filaments or REGCOIL surface current potential) with `xmhd_bnorm_force = .FALSE.` (`divout%bnorm` preserving $\mathbf{B}_{\mathrm{coil}}\cdot\hat{\mathbf{n}}$).
   - **Evolving LCFS & LCFS-normalized profiles:** Detect the evolving LCFS via `oft_tracer_rk` wall-hit / connection length (using `phi_launch` on the wide plane!) + $\hat{T}_{\mathrm{LCFS}}$. Keep **`use_psi_profile = .TRUE.`**, normalized strictly to the **evolving LCFS toroidal flux** $s_\psi = \psi_t / \psi_{t,\mathrm{LCFS}}$ (NOT total mesh $\psi_{t,\mathrm{wall}}$!), combined with a smooth $C^2$ mask driving $p \to 0$ and $\lambda_{\mathrm{bs}} \to 0$ cleanly across the LCFS/open-field-line SOL.
   - **Spatially varying resistivity $\eta(\mathbf{x})$:** $\eta_{\mathrm{vac}} = R_\eta\,\eta_{\mathrm{plasma}}$ in the open-field-line SOL/vacuum region (test $R_\eta = 10, 30, 100$ for vacuum-current decay vs. GMRES conditioning and balanced-SI scaling).
   - **Level 2 outer Biot–Savart normal-field update:** Plug into the decoupled outer Python/Fortran coupler (preserving bit-continuous `(B, V)` restarts!) — compute $\mathbf{B}_{\mathrm{pl}}^{\mathrm{BS}}\cdot\hat{\mathbf{n}}|_{\partial\Omega_{\mathrm{out}}}$, apply under-relaxed harmonic $\nabla\phi_b$ lift (`divout%bnorm` refreshed), and **explicitly check toroidal-flux / diamagnetic consistency** (whether a harmonic $\nabla\phi$ toroidal-flux adjustment is needed alongside $\nabla\phi_b$ when net $I_{\mathrm{tor}} \neq 0$ and $\beta > 0$).
2. **Gold-Standard Axisymmetric Free-Boundary Verification (vs. TokaMaker):**
   - Construct an axisymmetric circular/D-shaped tokamak equilibrium with external TF + PF coils in **TokaMaker** (already in OFT), run the exact same coil set and profiles in 3D free-boundary `xmhd_equil` (1/3-period torus mesh) at two outer shell radii ($r_w/a = 1.4$ and $r_w/a = 1.8$), both at $J_{\mathrm{bs}} = 0$ and with bootstrap current.
   - **Verify:**
     - Vacuum field matches Biot–Savart to `< 0.1%` and $\|\mathbf{J}_{\mathrm{vac}}\|/\|\mathbf{J}_{\mathrm{core}}\| < 10^{-2}$.
     - Level 1 shows expected image-current sensitivity to $r_w/a$; **Level 2 eliminates $r_w/a$ dependence** and matches TokaMaker's LCFS $(R, Z)$, magnetic axis shift, $\Phi_t$, $\iota(s)$, and $I_{\mathrm{tor}}$ to **`< 1–2%`**!
3. **Gate 2 (Report & pause):** Append Phase 2 results (plus Quick Polish A/B) to `notes/mug_freeb_nonqs_equil_report.md` and report TokaMaker free-boundary validation (Level 1 vs. Level 2, shell-radius convergence, $\eta_{\mathrm{vac}}/\eta_{\mathrm{plasma}}$ conditioning, and `order = 2` wall times).

### Phase 3: Production Free-Boundary + Non-QS Stellarator Benchmarks
1. **Case FB-1 — Free-Boundary NCSX (`li383` coils/REGCOIL, $N_{\mathrm{fp}}=3$, $\langle\beta\rangle = 0\%, 1\%, 2.5\%, 4\%$):**
   - Compare (a) Campaign 1 fixed-boundary vs. free-boundary Level 1 vs. Level 2, and (b) Redl vs. ambipolar SFINCS kinetic bootstrap.
   - Track LCFS deformation/shift, evolution of $m/n = 5/3$ and $3/6 = 1/2$ islands, SOL current decay, and $I_{\mathrm{tor}}(\beta)$, comparing against Reiman et al. (2007) PIES findings.
2. **Case FB-2 — Free-Boundary W7-X Standard/EIM & High-Mirror KJM ($N_{\mathrm{fp}}=5$, QI non-QS, $\langle\beta\rangle = 0\%, 1\%, 2\%, 3.5\%$):**
   - Build single-period extended mesh from W7-X coils (`simsopt.configs.get_w7x_data()` / `coils.w7x`), passing the coil-clearance check while enclosing the natural **$5/5$ edge island divertor** inside $\partial\Omega_{\mathrm{out}}$!
   - Trace on the wide triangular plane (`phi_launch = pi/5`) so closed surfaces up to the separatrix and the $5/5$ edge divertor islands are cleanly sampled.
   - Run both $J_{\mathrm{bs}} = 0$ and **self-consistent ambipolar SFINCS kinetic bootstrap** (`useDKESExBDrift = .true.`).
   - Track: Shafranov shift, $\iota(s)$, small QI $I_{\mathrm{bs}}$ (EIM vs. KJM, contrasted with naive Redl failure!), and **shift/healing/stochastization of the $5/5$ edge divertor islands** as $\beta$ and $I_{\mathrm{bs}}$ evolve!
   - Polish at least one flagship W7-X (and one NCSX) free-boundary case to **FE `order = 3`** via `p=2 -> p=3` warm-start to confirm force-balance convergence (`R_FB,core < 5%`) and clean $5/5$ island resolution.
3. **Case FB-3 (Strictly Optional Stretch — Only if Time/Budget Permits) — Free-Boundary LHD ($N_{\mathrm{fp}}=10$, $R_{\mathrm{ax},V} = 3.60\,\text{m}$ vs. $3.85\,\text{m}$, $J_{\mathrm{bs}}=0$ & SFINCS BS):**
   - Direct quantitative comparison against Civit-Bertran, Suzuki & Futatani (2026) VMEC-vs-HINT benchmarks ($\langle R_{\mathrm{ax}}\rangle(\beta_0)$, $\iota_0(\beta_0)$, and stochastic LCFS volume shrinkage $V_{\mathrm{LCFS}}(\beta_0)$). Skip if FB-1 + FB-2 already provide a complete JCP/CPC dataset.
4. **Gate 3 (Final Report):** Complete `notes/mug_freeb_nonqs_equil_report.md` (appending Sections 6–7) and `notes/freeb_nonqs_plots/` covering all verification checks, Poincaré + connection-length plots, Boozer spectrum checks, Redl-vs-SFINCS comparisons, and free-boundary shell-independence studies.

---

## 6. Known Pitfalls & Guardrails for Free-Boundary + Non-QS

1. **Toroidal-flux conservation vs. free-boundary diamagnetism:** With `bbc = 'bc'` and a pure $\nabla\phi_b$ boundary lift, the net toroidal flux $\Phi_t = \int_{\phi=0} \mathbf{B}\cdot\hat{\boldsymbol{\phi}}\,dS$ inside $\partial\Omega_{\mathrm{out}}$ is constrained by the tangential electric field BC unless the harmonic toroidal-loop mode ($\propto \nabla\phi$) is also updated to match $\mathbf{B}_{\mathrm{coil}} + \mathbf{B}_{\mathrm{pl}}^{\mathrm{BS}}$. Explicitly check total $\Phi_t$ inside $\partial\Omega_{\mathrm{out}}$ on the Phase 2 TokaMaker benchmark (a diamagnetic plasma reduces $\Phi_t$ inside the plasma while leaving $\mathbf{B}_{\mathrm{tor}}$ outside equal to $B_{\mathrm{coil,tor}}$!).
2. **Coil proximity & mesh clearance:** Never let a filament coil intersect or sit within $< 2$ element widths of $\partial\Omega_{\mathrm{out}}$, or Biot–Savart projection errors will create spurious boundary curl. Check $\max|\nabla\times\mathbf{B}_{\mathrm{coil}}|/(\|\mathbf{B}_{\mathrm{coil}}\|/a)$ on the mesh before running MHD.
3. **Vacuum-region resistivity ratio $R_\eta = \eta_{\mathrm{vac}}/\eta_{\mathrm{plasma}}$:** Too small ($R_\eta = 1$) leaves slow-decaying eddy currents in the SOL; too large ($R_\eta > 10^3$) can degrade `J_BB` conditioning or violate the balanced-SI ratio $s_{\mathrm{si}}\Delta t/\tau_{R,\mathrm{vac}}$. Start with $R_\eta = 10\text{–}30$ and check both $\|\mathbf{J}_{\mathrm{SOL}}\|/\|\mathbf{J}_{\mathrm{core}}\|$ and GMRES iteration count.
4. **SFINCS convergence & ambipolarity roots (W7-X):** In non-QS stellarators at low collisionality, $\Gamma_i(E_r) = \Gamma_e(E_r)$ can have an ion root ($E_r < 0$) and an electron root ($E_r > 0$). Start in the standard high-density **ion-root** regime ($T_e \approx T_i$, $n_0 \sim 1\times 10^{20}\,\text{m}^{-3}$, $T_0 \sim 2\text{–}5\,\text{keV}$) where the ambipolar root is unique and smooth, and verify SFINCS convergence in $(N_\theta, N_\zeta, N_\xi, N_x)$ on one surface before running full Picard loops!
5. **Boozer spectrum sign conventions:** VMEC/SFINCS/MONKES differ subtly on right-handed vs. left-handed Boozer angles and whether $B_{mn}\cos(m\theta - n N_{\mathrm{fp}}\zeta)$ uses $-n$ or $+n$. Always validate the sign of $\iota$, $G$, $I$, $n$, and $\langle\mathbf{J}_{\mathrm{bs}}\cdot\mathbf{B}\rangle$ on **both** QA ($N=0$, co-$\iota$ boost) and QH ($N=4$, counter-$\iota$ unwinding) before running W7-X!
6. **Keep Campaign 3 (Startup / Accessibility) Clean:** Save $\mathbf{B}_{\mathrm{coil}}$, `divout%bnorm`, $\hat{T}_{\mathrm{LCFS}}$, and $\lambda_{\mathrm{bs}}(s)$ in HDF5 checkpoints, and keep the Boozer/SFINCS interface decoupled from `xmhd_equil.F90` so time-dependent `xmhd.F90` can later call the exact same bootstrap & free-boundary modules.
