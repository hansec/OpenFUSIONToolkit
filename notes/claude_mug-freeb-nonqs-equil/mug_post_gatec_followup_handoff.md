# Follow-Up Handoff (Post-Gate-C): Solver Acceleration, Multigrid, Metric Parity, & RF Current Drive

**Status:** **READY TO EXECUTE — Campaign 2B All Gates (A, B, C) Complete (Revised Post-Gate-C Review)**  
**Starting Branch:** `claude/mug-freeb-nonqs-equil` (worktree `/tmp/oft_ncsx_equil`, after Gate C `WP2.1`/`WP4.2`/`WP5`/`WP6.2` completion)  
**Target Machine:** Moderate AMD workstation (16 pinned physical cores, `taskset -c 0-15`, zero swap, single benchmark at a time; threaded MPI×OMP splits allowed specifically in `FU-1` while keeping `n_ranks * OMP_NUM_THREADS = 16`)  
**Deliverable:** `notes/mug_post_gatec_followup_report.md` and `notes/followup_plots/` (do **not** commit/push notes or reports, and do **not** push branches or open PRs without explicit user permission).

---

## 1. Purpose & Execution Tiers

This follow-up campaign addresses six high-leverage questions surfaced during the Gate B/C review and OFT GPU-session coordination (paired with a companion solver/preconditioner acceleration study in `notes/mug_solver_precond_acceleration_handoff.md`):
1. **CPU Direct Solver Scaling & GPU Matrix Handoff (`FU-1`):** `WP6.2` confirmed that direct UMFPACK LU backsolves account for **`71.1–73.5%`** of Tet solve time (`188–265` applies/LU, factorization only `0.3–0.5%`). Test **STRUMPACK** (which scales cleanly across threads on AMD CPUs) against **UMFPACK**—and optionally **MKL-PARDISO** if already installed—to gauge whether faster LU/backsolves materially improve our paper's headline CPU timing estimates, while exporting one single-rank `p = 3` `J_BB` and `S_V` matrix for the OFT GPU session (`cuDSS verbose`).
2. **Force-Balance Metric Parity — Weak Numerical vs. Strong Cross-Check (`FU-2`):** `WP2.1` already broke straight through `< 2%` (`R_FB,core = 1.82%`, `R_FB,edge = 2.71%`, `R_FB,par = 0.286%`, zero $O(1)$ floor). Run a fast multi-norm post-processing pass reporting **both** discrete weak-form $L^2$-projected force residuals (numerical solver metric, directly comparable to MRX's `1e-8` / VMEC's `fsqr`) **and** unprojected strong-form continuum quadrature norms ($R_{\mathrm{FB,core}}$ normalized by $\|\nabla p\|$ and $R_{\mathrm{FB,mag}}$ normalized by $\|\nabla(|\mathbf{B}|^2/2)\|$).
3. **Multigrid Acceleration (`FU-3`):** Quantify nonlinear `p = 1 -> 2 -> 3` FMG prolongation and linear hierarchical $p$-multigrid (starting with the `10,000`-iteration anisotropic tracer CG solve, and conditionally 2-level $p$-MG for `J_BB`/`S_V` at `p = 3`).
4. **General Force-Free RF/ECCD Current Drive (`FU-4`):** Demonstrate $\lambda_{\mathrm{tot}}(s_\psi) = \lambda_{\mathrm{bs}}(s_\psi) + \lambda_{\mathrm{CD}}(s_\psi)$ on a physically high-impact W7-X counter-ECCD $5/5$-island re-anchoring test.
5. **Direct 1-to-1 Benchmark Against Open-Source MRX (`FU-5`):** Reproduce the finite-$\beta$ NCSX magnetic-island case from Blickhan, Stratton & Kaptanoglu (2026, arXiv:2510.26986, Figs. 15–16) directly from `https://github.com/ToBlick/mrx` on matched geometry, profiles, weak & strong force-balance norms, and hardware.
6. **Fixed-$I_p$ Free-Boundary Tokamak Re-Visit & 3D $n = 3$ RMP Benchmark (`FU-6`):** Implement explicit $I_p = I_{p,\mathrm{target}}$ control (mirroring TokaMaker `set_targets(Ip=...)` and accounting for Pentland et al. *Nucl. Fusion* **65**, 086053, 2025 multiple-branch bifurcations) to close the deferred `WP3.1`/`WP0b` tokamak tests, then execute a published 3D tokamak $n = 3$ RMP free-boundary benchmark (DIII-D I-coil RMP) against 3D free-boundary VMEC++.

**Tier 1 (`FU-1`–`FU-6`, ~4–5 hr total)** directly informs final *JCP*/*CPC* manuscript timings, peer comparisons, and capabilities. **Tier 2 (`FU-7`–`FU-10`)** is queued for post-submission / Campaign 3 work (and deep preconditioner/relaxation acceleration is split out into `notes/mug_solver_precond_acceleration_handoff.md`).

---

## 2. Tier 1 Work Packages (Immediate Post-Gate-C Execution)

### FU-1 — Threaded Direct Solver Study (`STRUMPACK` vs. `UMFPACK` vs. Optional `MKL-PARDISO`) & `p = 3` Matrix Export
*Determines whether headline Tet/Hex timings in `tab:wp62_profile` should be refreshed and closes the GPU team's #1 evidence gap.*

1. **Controlled 16-Core Solver Matrix (Fixed Total Cores `n_ranks × n_threads = 16`):**
   - Benchmark on **W7-X FB Tet `p = 2` (`12,600` tets)** and **W7-X FB Tet `p = 3` (`12,600` tets)** (from Gate A/B converged checkpoints, running 5 identical warm-start outer iterations so every solver sees the exact same Newton/GMRES workload), plus **W7-X Hex `p = 3` (`720` hexes)**:
     - **Baseline (`UMFPACK`):** `16` MPI ranks × `1` thread (`<nlocal>1</nlocal>`).
     - **`STRUMPACK` (exact LU, `compression = none`):** Sweep MPI×OMP splits across `16×1`, `4×4`, `2×8`, and `1×16` (note: fewer MPI ranks reduces additive-Schwarz subdomain count and GMRES iterations while increasing per-block fill-in—finding the sweet spot on AMD is the goal!).
     - **`STRUMPACK` (low-rank BLR/HSS preconditioner probe):** On `4×4` and `1×16` at `p = 3`, test mild preconditioner compression (e.g., `blr` / `hss` at `rel_tol = 1e-2` and `1e-3`, keeping outer GMRES/Newton strictly exact FP64) to measure factor-memory reduction vs. GMRES iteration count.
     - **Optional `MKL-PARDISO` check (only if MKL is already built/available on this host):** Run `16×1` and `4×4` on W7-X FB Tet `p = 2` with `row_perm` off (per OFT GPU session warning on 2D MUG) and verify exact residual agreement against UMFPACK. Note any AMD MKL dispatch caveats explicitly; do **not** spend time installing MKL if absent.
   - **Metrics to log:** Exact 7-way `EQUIL_PROFILE` breakdown (`t_eval`, `t_eval_1`, `t_lu_factor`, direct `t_lu_solve`, `t_gmres_other`, `t_biotsavart`, `t_trace`), total `lits` and `nlits`, GMRES backsolves per preconditioner rebuild, peak aggregate & rank-0 RSS [GiB], and final `R_FB,core` parity.
   - **Paper decision rule:** If `STRUMPACK` (or `PARDISO`) delivers a clean `>= 2×` speedup on W7-X FB Tet with identical physics/residuals, recommend refreshing the paper's `WP6.2` timing table and headline runtime numbers (keeping UMFPACK as the reference baseline row).
2. **GPU-Team Matrix Export (`p = 3` Coupled `H(curl)+Grad(H^1)`):**
   - From the `1×16` single-rank W7-X FB Tet `p = 3` (and `720`-Hex `p = 3`) run, export one assembled `J_BB` and one `S_V` matrix in CSR/MatrixMarket (or HDF5) format alongside summary metadata (`nrow`, `nnz`, `STRUMPACK` exact LU factor memory & fill ratio) under `notes/followup_data/gpu_matrices/` so the OFT GPU session can immediately benchmark `cuDSS verbose` on our exact `p = 3` blocks.

---

### FU-2 — Force-Balance Metric Parity: Weak Numerical vs. Strong Cross-Check Norms
*`WP2.1` already proved zero $O(1)$ formulation floor down to `R_FB,core = 1.82%` / `R_FB,par = 0.286%`. This fast diagnostic pass reports BOTH weak-form numerical residuals (apples-to-apples with MRX's `1e-8` and VMEC's `fsqr`) and unprojected strong-form cross-check residuals for direct inclusion in the paper.*

1. **Multi-Norm Post-Processing (Zero-Solve / Cheap Diagnostic Pass):**
   - On the finalized Gate C `WP2.1` curved-$Q_2$ Hex convergence series (`h_1 = 720`, `h_2 = 2,520`; `p = 2, 3`; $\eta\nu = 6000 \to 18.75$, ending at `1.82%`) and the flagship free-boundary W7-X `p = 3` (`wp0a_w7x_eim_p3_polish`) checkpoint, evaluate and tabulate:
     - **Numerical (weak-form $L^2$-projected) force residual — MRX/GVEC parity:** Compute $\mathbf{F}_h \in [H_h^{(p)}]^3$ solving $M_V \mathbf{F}_h = \int_\Omega \mathbf{w}_i \cdot (\mathbf{J}_h\times\mathbf{B}_h - \nabla p_h)\,dV$ (exact weak momentum residual in the velocity FE test space!) and report both $\|\mathbf{F}_h\|_{L^2} / \|\nabla p\|_{L^2}$ and the exact MRX/GVEC normalization $\|\mathbf{F}_h\|_{L^2} / \|\nabla(|\mathbf{B}|^2/2)\|_{L^2}$ (and its square, matching VMEC `fsqr`), alongside the Newton nonlinear residual `nl_res`;
     - **Cross-check (strong-form unprojected quadrature) residual — pressure-normalized:** $R_{\mathrm{FB,core}} = \|\mathbf{J}_h\times\mathbf{B}_h - \nabla p_h\|_{L^2} / \|\nabla p_h\|_{L^2}$;
     - **Cross-check (strong-form unprojected quadrature) residual — magnetic-pressure-normalized:** $R_{\mathrm{FB,mag}} = \|\mathbf{J}_h\times\mathbf{B}_h - \nabla p_h\|_{L^2} / \|\nabla(|\mathbf{B}_h|^2/2)\|_{L^2}$ (and $/\|B^2/(\mu_0 a_{\mathrm{eff}})\|$ for HINT/SIESTA parity);
     - Optional: $L^2$-projected continuous current residual $\|\mathbf{J}_{\mathrm{proj}}\times\mathbf{B} - \nabla p\|_{L^2} / \|\nabla p\|_{L^2}$ to separate inter-element curl jump from PDE error.

---

### FU-3 — Multigrid Acceleration Probes (Nonlinear FMG & Linear $p$-MG)
*Tests the two highest-ROI multigrid opportunities using OFT's existing hierarchical FE infrastructure.*

1. **FU-3a — Nonlinear Full Multigrid (`p = 1 -> 2 -> 3`) Free-Boundary Continuation:**
   - On cold-start free-boundary **W7-X EIM $\beta = 2.0\%$** ($J_{\mathrm{bs}} = 0$ or fixed SFINCS $\lambda_{\mathrm{bs}}$), compare:
     - Baseline cold-start `p = 2` $\to$ `p = 3` polish, vs.
     - 3-level nested iteration: cheap **`p = 1`** (`4–6` outer steps to absorb initial Shafranov shift & LCFS movement) $\to$ hierarchical prolongation to **`p = 2`** (`4–6` outer steps) $\to$ **`p = 3`** low-$\eta\nu$ polish.
   - Measure total wall time, `lits`, `nl_retries`, and final $R_{\mathrm{ax}}, V_{\mathrm{LCFS}}, R_{\mathrm{FB,core}}$ parity.
2. **FU-3b — Linear $p$-Multigrid for Anisotropic Tracer CG (`equil_solve_tracer_T`):**
   - Currently `equil_solve_tracer_T` uses single-level Block-Jacobi UMFPACK and required bumping `cg_sol%its` to `10,000` on refined / `p = 3` meshes.
   - Prototype OFT's built-in multilevel FE $p$-multigrid preconditioner (`p = 3 -> 2 -> 1`, exact `p = 1` coarse LU + block-Schwarz/Jacobi fine smoothers) on `equil_solve_tracer_T` for W7-X `p = 3` (`58.6k` scalar DOFs) and `tok_rw18_nr6` (`17.3k` tets).
   - **Acceptance check:** Confirm residual `< 1e-10` with sharp iteration reduction (`1000s -> < 50–100` CG iterations) and wall-time speedup, verifying stability at $\kappa_\perp/\kappa_\parallel = 10^{-4}\text{–}10^{-6}$.
3. **FU-3c (Conditional) — 2-Level Linear $p$-MG for `J_BB` / `S_V` at `p = 3`:**
   - Trigger **only if** `WP6.2` / `FU-1` shows either (a) single-level Schwarz GMRES iterations growing strongly with mesh refinement or MPI rank count, or (b) single-rank `p = 3` LU fill-in exceeding `~20 GiB` (too large for single-GPU FP64 `cuDSS`).
   - Prototype a 2-level $p$-MG preconditioner (fine `p = 3` block-Schwarz/Jacobi smoother + exact `p = 1` or `p = 2` coarse LU) on `J_BB` and `S_V` and measure GMRES iterations, memory, and wall time vs. single-level `STRUMPACK`/`UMFPACK`.

---

### FU-4 — General Force-Free Current Drive Demo: W7-X Bootstrap + Counter-ECCD Island Re-Anchoring
*Demonstrates general RF/ECCD current drive alongside self-consistent ambipolar SFINCS bootstrap with minimal code changes.*

- **Implementation (`MUG_ncsx_equil.F90` / `xmhd_equil_diag.F90`, ~15 lines):**
  - Add an optional prescribed force-free current-drive profile $\lambda_{\mathrm{CD}}(s_\psi)$ summed directly into $\lambda_{\mathrm{tot}}(s_\psi) = \lambda_{\mathrm{bs}}(s_\psi) + \lambda_{\mathrm{CD}}(s_\psi)$ (parameterized as a Gaussian $A_{\mathrm{CD}}\exp(-(s_\psi - s_0)^2/(2\sigma^2))$ normalized to a target driven current $I_{\mathrm{CD}}$, or read from a 1D table).
- **Physics Demonstration (W7-X EIM $\beta = 3.5\%$ + SFINCS + Counter-ECCD):**
  - Start from converged Phase 3 free-boundary **W7-X EIM $\beta = 3.5\%$ + ambipolar SFINCS** (`I_tor = -69.0 kA`, where bootstrap pushed the $5/5$ divertor islands inward to $s_\psi \approx 0.41$).
  - Apply localized off-axis counter-ECCD ($s_0 = 0.25$, $\sigma = 0.08$, $I_{\mathrm{CD}} = +65\text{–}69\,\text{kA}$, mimicking W7-X ECCD strike-point control) and re-converge self-consistently with SFINCS.
  - **Acceptance criteria:** Zero retries, net $I_{\mathrm{tor}} \approx 0$ (within `< 3 kA`), $|\iota(s_\psi)|$ drops back below `1.0` across the core, and the $\phi = 36^\circ$ Poincaré section confirms the $5/5$ divertor island chain shifts cleanly back to the edge (generating a crisp 2-panel comparison plot `figFU_w7x_eccd_control.png` suitable for the paper's Results/Discussion or a follow-up physics letter!).

---

### FU-5 — Direct 1-to-1 Benchmark Against Open-Source MRX (Blickhan et al. 2026, arXiv:2510.26986, Figs. 15–16)
*Direct, same-case, same-norm, same-CPU comparison against the newest open-source non-nested 3D FEEC equilibrium solver.*

1. **Retrieve Exact MRX Figure 15/16 Case (`https://github.com/ToBlick/mrx`):**
   - Clone `https://github.com/ToBlick/mrx` into a scratch directory (not inside the OFT repo) and locate the exact finite-$\beta$ NCSX island benchmark script under `scripts/paper_scripts/` corresponding to Figures 15–16 of Blickhan, Stratton & Kaptanoglu (2026, arXiv:2510.26986 v3: relaxed finite-$\beta$ NCSX with seeded magnetic islands/chaos, field-line pressure spread in Fig. 15, and $\zeta = 0.5$ Poincaré / $\iota$ coloring in Fig. 16).
   - Inspect and record the exact problem definition: fixed-boundary Fourier surface $(R_{mn}, Z_{mn})$, initial/relaxed $\beta$, pressure profile $p$, current/transform profile, spline resolution & total DOFs, exact force-balance residual norm definition, and published GPU wall time/hardware.
   - If JAX-CPU installs cleanly in an isolated temporary venv (`python -m venv /tmp/mrx_venv`), run the exact MRX Fig. 15/16 script on the same 16 pinned CPU cores (or a shorter matched-DOF diagnostic run if full CPU runtime exceeds `~30 min`) to record true same-hardware CPU wall time and extract MRX's converged $(p(s_\psi), \lambda(s_\psi) = \langle\mathbf{J}\cdot\mathbf{B}\rangle/\langle B^2\rangle)$ profiles.
2. **Apples-to-Apples Formulation Alignment (Ideal Relaxation vs. Resistive Fixed-Point):**
   - Because MRX uses *ideal* magnetic relaxation (advecting frozen-in $\mathbf{B}, p$ from an initial VMEC/GVEC state and applying an explicit relax–seed–relax perturbation to open islands), whereas `xmhd_equil` enforces prescribed target $(p(s_\psi), \lambda(s_\psi))$ resistively and opens resonant islands spontaneously:
     - Build a matched fixed-boundary curved-$Q_2$ Hex mesh (using `vmec_period_mesh.py`) on the **exact** MRX NCSX boundary $(R_{mn}, Z_{mn})$ at matched DOF count (`p = 2` and `p = 3`, using the fastest CPU solver from `FU-1`).
     - Match MRX's converged $p(s_\psi)$ and $\lambda(s_\psi)$ (or $I_{\mathrm{tor}} = 0$ if zero-current; verify directly from the MRX script!).
3. **1-to-1 Quantitative Comparison & Figure (`figFU_mrx_benchmark.png`):**
   - Compare directly on **identical metrics**:
     - Poincaré topology at $\zeta = 0$ and $\zeta = 0.5$ (period half-plane): magnetic axis $(R_{\mathrm{ax}}, Z_{\mathrm{ax}})$, rotational transform $\iota(s_\psi)$, and resonant island locations/widths/stochastic regions (explicitly contrasting spontaneous resistive island opening in OFT/MUG vs. MRX's relax–seed–relax sequence);
     - Pressure alignment along field lines ($R_{\mathrm{FB,par}}$ and field-line pressure spread $\Delta p$ vs. radius, directly mirroring MRX Fig. 15);
     - Force-balance residual evaluated under **both** MRX's exact published norm and our $R_{\mathrm{FB,core}}$ / $R_{\mathrm{FB,mag}}$ norms (polished at low $\eta\nu_{\mathrm{visc}}$);
     - **Wall time, DOF count, and peak RAM** on the same 16 CPU cores alongside MRX's published single-GPU runtime.

---

### FU-6 — Fixed-$I_p$ Free-Boundary Tokamak Re-Visit & Published 3D $n = 3$ RMP Benchmark
*Addresses the deferred `WP3.1` / `WP0b` tokamak radial drift by fixing $I_p$ (mirroring TokaMaker `set_targets(Ip=...)` and Pentland et al. *Nucl. Fusion* **65**, 086053, 2025) and extends free-boundary 3D verification to a 3D tokamak RMP benchmark.*

1. **Part A — Fixed-$I_p$ Constraint & Re-Visit of Deferred TokaMaker Benchmarks (`WP3.1` & `WP0b` Hex):**
   - **Root cause from Gate A/B:** Without holding $I_p = I_{p,\mathrm{target}}$ fixed against fixed PF vertical-field coils, a `-13%` current deficit (`188 vs 216.3 kA` in `WP3.1`) or edge-current sag (`WP0b` Hex $R_\eta = 15$) breaks hoop-force balance and slips onto an inward-collapsed branch—consistent with the multiple forward free-boundary GS equilibrium branches identified by Pentland, Amorisco, Farrell & Ham (*Nucl. Fusion* **65**, 086053, 2025) and why TokaMaker enforces `set_targets(Ip=...)` (scaling inductive $J_{\mathrm{ind}}$ at every iteration so $I_p(\alpha J_{\mathrm{ind}} + J_{\mathrm{bs}}) = I_{p,\mathrm{target}}$; see `src/python/OpenFUSIONToolkit/TokaMaker/bootstrap.py`).
   - **Implementation (`MUG_ncsx_equil.F90` / `xmhd_equil_diag.F90`):** Add an explicit closed-loop `fix_Ip_target = .TRUE.` mode that solves for the scalar inductive multiplier $\alpha_{\mathrm{ind}}$ (or loop-voltage drive) so $\int_{\mathrm{LCFS}} (\alpha_{\mathrm{ind}}\lambda_{\mathrm{ind}} + \lambda_{\mathrm{bs}})\,B_\phi / R\,dV = \mu_0 I_{p,\mathrm{target}}$ (with tight damping/verification on actual converged $I_{\mathrm{tor}}$) at each outer iteration.
   - **Verification:**
     - Re-run `WP3.1` (`L2_rw14_bs` vs. `L2_rw18_bs` on `tok_rw18_nr6.h5`) with `fix_Ip_target = .TRUE.` (`Ip_target = 216.3 kA`) and verify `< 2–3%` shell-independent agreement on $R_{\mathrm{ax}}$, $I_{\mathrm{bs}}$, $V_{\mathrm{LCFS}}$, and $\iota(s_\psi)$ (regenerating `fig5_phase2_freeb_bootstrap.png`!).
     - Re-test `WP0b` TokaMaker Hex (`tok_rw14_hex_360_curved.h5`, $R_\eta = 15$) with `fix_Ip_target = .TRUE.` to check whether holding $I_p$ fixed eliminates the secular $I_{\mathrm{tor}}$ sag and inward collapse.
2. **Part B — Published 3D Tokamak $n = 3$ RMP Benchmark (vs. 3D Free-Boundary VMEC++ / Literature):**
   - **Case selection (preferring a published open benchmark first):** Check public repositories (`ORNL-Fusion/MAFOT`, `PrincetonUniversity/STELLOPT`, `SPEC`, Zenodo) for a published 3D DIII-D $n = 3$ I-coil RMP benchmark (e.g., DIII-D #147170 / #142603 / #158103 from Lazerson et al. *Nucl. Fusion* 2013, Wingen et al. *Nucl. Fusion* 2015, Turnbull et al. *Phys. Plasmas* 2013) or ITER $n = 3$ ELM-control coil benchmark.
   - **Turnkey repo-native fallback (if raw public `gEQDSK`+I-coil files aren't directly downloadable):** Start from OFT's built-in **DIII-D TokaMaker equilibrium** (`src/examples/TokaMaker/DIIID/g192185.02440` + `DIIID_geom.json`, or the vertically stable TokaMaker benchmark with `nfp = 3` periodicity) and add standard **DIII-D upper/lower I-coil filaments** (6 upper + 6 lower window-frame coils at $R \approx 2.16\text{–}2.37\,\text{m}, Z \approx \pm 0.5\text{–}1.0\,\text{m}$, $n = 3$ even/odd parity, $I_{\mathrm{I\text{-}coil}} = 2\text{–}6\,\text{kA}$) on a `1/3`-torus (`nfp = 3`) periodic free-boundary mesh.
   - **Benchmark comparisons (`figFU_tokamak_rmp.png`):** Run **fixed-$I_p$ 3D free-boundary MUG** alongside **3D free-boundary VMEC++** (`nfp = 3`, identical PF + I-coil `mgrid` and $p(s), I(s)$ profiles), comparing: (a) 3D non-axisymmetric boundary corrugation $\delta R(\phi, \theta)$ and magnetic axis shift, (b) core $q(\Phi)$ / $\iota(\Phi)$ parity, and (c) self-consistent edge resonant $m/n = 9/3, 12/3$ magnetic island / homoclinic tangle opening (which nested-surface VMEC++ cannot resolve) and plasma screening vs. vacuum RMP islands.

---

## 3. Tier 2 Work Packages (Post-Paper / Campaign 3 Roadmap)

Queued after the *JCP*/*CPC* manuscript is submitted (and see companion `notes/mug_solver_precond_acceleration_handoff.md` for dedicated high-Hartmann / low-$\eta\nu$ solver & preconditioner acceleration):

- **FU-7 — Experimental Profile Reconstruction Prototype (Thomson + Magnetics):**
  - Prototype mapping synthetic 3D Thomson scattering chords $(R_i, \phi_i, Z_i)$ directly onto $\hat{T}(\mathbf{x}_i) \to s_\psi(\mathbf{x}_i)$ across W7-X $5/5$ islands and pairing with synthetic external magnetic signals (flux loops, saddle coils, Rogowski, diamagnetic loop) computed from `freeb_level2_update`'s Biot–Savart kernel. Because `WP2.3`'s fixed-$\Phi$ post-check proved that discrete `s_lcfs` line flips feed back into interior $\iota(\Phi)$ (`106–207%` FD asymmetry via $p(\Phi/\Phi_{\mathrm{LCFS}})$ and $\eta(s - s_{\mathrm{LCFS}})$), implement smooth PDE `profile_mode = 'transport_target'` *first* before gradient-based V3FIT-style inversion.
- **FU-8 — High-$\beta$ Stochastic-Edge Robustness Stress Test vs. HINT2:**
  - Run high-$\beta$ free-boundary W7-X ($\beta = 4.5\text{–}5.0\%$) or inward-shifted LHD and compare edge stochastization and $V_{\mathrm{LCFS}}(\beta)$ shrinkage directly against published HINT2 benchmarks (Suzuki 2017; Civit-Bertrán et al. 2026).
- **FU-9 — Early GPU Pathfinder (`xmhd_equil` / `xmhd_freeb` on `claude/gpu-stage1`) & Hex Performance:**
  - **Tet LU path:** Pair Tet solves (`71.1–73.5%` direct UMFPACK backsolves, `188–265` applies/LU) with `cuDSS` LU (following the FP64 → FP32 `single_prec` → field-split escalation ladder if `p = 3` VRAM is tight).
  - **Hex eval & tracing path:** `WP6.2` revealed that non-sum-factorized cubic Hex evaluation takes `855.7 ms` vs. `47.3 ms` on Tet at matched `~310k` DOFs (`18.1×` slower) and `hexmesh_phys2log` field-line tracing takes `64%` (`111.6 s`) of `720`-Hex FB `p = 2` wall time. Add **tensor-product sum-factorization** alongside **PR 457** quadrature-cached `oft_local`-only OpenMP `target` kernels (parallelized across cells × quadrature points, covering curved Tet & Hex ahead of `xmhd.F90`), enable **PR 561** (`J_update_fval`), and accelerate `hexmesh_phys2log` tracing (cached affine initial guess / lower intermediate `ntr`).
  - **3D Biot–Savart GPU path (updated per `WP6.2` `FREEB_GPU_METRICS`):** Full FP64 dense matrix storage (`dense_K_MB`) requires `31.0 GB` on `12.6k` Tet `p = 2` and `48.4 GB` on `12.6k` Tet `p = 3` (exceeding a 40 GB A100!), vs. `13.6 GB` on `720` Hex `p = 2`. Implement a **tiled on-the-fly OpenMP `target` GPU Biot–Savart kernel (`O(10 MB)` VRAM)** as the primary Tet/general path, reserving `oft_native_dense_matrix::apply_multi` for `720` Hex or FP32/ACA+ compressed kernels. Maintain strict native-backend (`borrow_local`/`borrow_vals`) and NVHPC conventions (PR 549, PR 558).
- **FU-10 — Optimization & Dynamical Campaign 3:**
  - Smooth PDE `transport_target` followed by linearized IFT adjoints around $\mathbf{u}^*$ (informed by `WP2.3` fixed-$\Phi$ feedback & `WP5` 32-iter tangent GMRES conditioning), unified `I_target` / `iota_target` input contracts, implicit no-wall magnetic BCs for dynamical free-boundary stability (`notes/mug_nowall_magnetic_bc_design_note.md`), and time-dependent 7-field startup/accessibility ramps in `xmhd.F90`.

---

## 4. Guardrails & Hygiene
- Start directly from the finalized Campaign 2B Gate C branch state (`claude/mug-freeb-nonqs-equil`, `notes/mug_gap_closure_report.md` complete).
- Keep `src/physics/xmhd.F90` and `src/physics/xmhd_lag.F90` untouched.
- Run `cd src && python utilities/generate_stack.py -l` after any Fortran edits.
- Keep total allocated cores strictly pinned to `16` (`taskset -c 0-15`, zero swap, single benchmark at a time) across all `MPI × OMP` thread splits in `FU-1`.
- Archive all raw outputs, JSON summaries, GPU-team matrices, and plots under `notes/followup_data/` and `notes/followup_plots/`.
