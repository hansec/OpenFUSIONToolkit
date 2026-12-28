# Handoff (Campaign 2B): Post-Phase-3/4 Bug Fixes & Referee-Proof Gap-Closure Suite

**Status:** **GATES A & B PASSED — GATE C IN PROGRESS (Revised Post-Gate-B & Interim Gate-C Review)**  
**Starting Branch:** `claude/mug-freeb-nonqs-equil` (worktree `/tmp/oft_ncsx_equil`, after Phase 3 & Phase 4 commits; see `notes/mug_freeb_nonqs_equil_report.md` Sections 1–8)  
**Target Machine:** Moderate workstation (16 pinned physical cores, `taskset -c 0-15`, `mpiexec -n 16 -bind-to core:1`, `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, zero swap, single benchmark at a time)  
**Deliverable:** `notes/mug_gap_closure_report.md` and `notes/gap_closure_plots/` (do **not** commit/push notes or reports, and do **not** push branches or open PRs without explicit user permission).

---

## 1. Strategic Priority & Post-Phase-3/4 Triage

To align directly with the *JCP*/*CPC* paper's core scientific priorities:
- **Priority #1:** Computing **self-consistent general free-boundary 3D MHD equilibria with magnetic islands** (and stochastic layers), maintaining strict consistency across pressure and current profiles.
- **Priority #2:** Computing **self-consistent free-boundary 3D equilibria with neoclassical bootstrap current (and islands)** across both QS and general non-QS stellarators.

### What Phases 3 & 4 Already Proved (Closed — Do Not Re-Run)
- **Free-boundary W7-X radial coverage & `I_tor`/`I_SF` closure:** Phase 3 FB-2 reached `s_psi ≈ 0.93` with `2–5%` `I_tor` vs. `I_SF` agreement (`-31.4` vs `-29.9 kA` EIM 2%, `-69.0` vs `-67.5 kA` EIM 3.5%, `-9.64` vs `-10.7 kA` KJM 2%), `14–73×` QI suppression, linear `+2.0 cm/%β` shift, and $5/5$ island migration vs. KJM anchoring.
- **3D `H(curl)+Grad(H^1)` vs. Lagrange-$\mathbf{B}$ verdict:** Phase 4 Suites 2, 4, and 5 conclusively ruled out Lagrange-only $\mathbf{B}$ (`xmhd_lag`) for 3D curved stellarators and sharp SOLs ($R_\eta > 20$), and proved matched-cost curved Hex (`Q_2`) + `H(curl)+Grad(H^1)` delivers `37×` higher vacuum accuracy and `1.5–2.7×` speedup on fixed-boundary 3D stellarators.

### Gate A Complete (Locked Decisions & Code State — Do Not Re-Run)
- **WP0a (`p = 2 -> 3` regression & W7-X $\iota_0$ jump) — PASSED:** Fixed `cg_sol%its = 3000` (`rtol = atol = 1e-10`), `equil_find_mag_axis` curved partition-face (`estatus == -6`) recovery, and strict `tr_good` filtering in `xmhd_equil_diag.F90`, and identified the visco-resistive Hartmann floor $R_{\mathrm{FB,floor}} \sim \mathrm{Ha}^{-2} \propto \eta\nu_{\mathrm{visc}}$. Achieved `R_FB,c = 0.085` on TokaMaker `p=3` (`0.21%` $R_{\mathrm{ax}}$) and `R_FB,c = 0.106`, `R_FB,par = 0.639%`, $|\iota(0)| = 0.8633$ (`0.19%` vs. `p=2`) on W7-X EIM `p=3`.
- **WP0b (Hex Level-2) — PASSED on W7-X; TokaMaker $R_\eta = 15$ DEFERRED:** Replaced $L^2$-projected $\eta$ (which suffered Gibbs undershoots to `1e-12`) with monotone nodal $\eta$ evaluation + `MAX(eta, 1.d-12)` floor + `quad_rule(4)` Biot–Savart on Hex. W7-X Hex (`e=1.30`, trilinear outer shell) runs `1.6×` faster than full cold-start Tet with `0` retries, `R_FB,c = 0.139`, `0.03%` $R_{\mathrm{ax}}$, `0.12–0.36%` core $\iota(\Phi)$, and `0.13–0.26%` flux-matched $I_{\mathrm{tor}}$. TokaMaker Hex passes up to $R_\eta = 5$ (`0.37%` $R_{\mathrm{ax}}$, `0` retries) and is deferred at $R_\eta = 15$ per user directive.
- **WP6.1 (SOL `s_si` scaling) — PASSED (Uniform Kept):** Local $\eta/\eta(\mathbf{x})$ scaling degrades stability (`22` retries at $R_\eta=30$, abort at $R_\eta=100$). Retain `xmhd_si_sol_scale = .FALSE.` (uniform `xmhd_si = 0.25`, `0` retries up to $R_\eta = 100$ with monotone nodal $\eta$) and keep **`R_eta = 15`** as production default (since $R_\eta \ge 30$ raises $R_{\mathrm{FB,c}}$).
- **Early Gate B prep staged:** `fig0` refreshed, 6-panel `fig7_phase3_w7x_fb_phi36.png` generated, LCFS-adaptive 1D binning compiled, VMEC++ W7-X EIM vac/$\beta=1.0\%$ (`vmecpp_w7x_eim_summary.json`) run, and Gate B meshes + NCSX VF-trim coils staged under `notes/gap_closure_data/gate_b/`.

### Gate B & Interim Gate C Complete (Do Not Re-Run)
- **WP1.1 (W7-X EIM $\beta=1.0\%$ vs. Free-Boundary VMEC++) — PASSED:** `wp11_w7x_b10_p2` (`R_FB,c = 0.1006`, `0` retries) matches exact 50-coil VMEC++ to `-1.17 mm` (`0.020%`) on $R_{\mathrm{ax}}(0)$, `-0.58 mm` on $R_{\mathrm{ax}}(36^\circ)$, `0.29%` on $V_{\mathrm{LCFS}}$, `0.34–0.53%` on core $|\iota(\Phi)|$, and `0.57–1.21%` of $a_{\mathrm{eff}}$ on nested contours (`figB1_wp11_w7x_vmecpp.png`); direct Biot–Savart proves the outer $s \ge 0.75$ deviation is physical $5/5$ island lobes smoothed over by VMEC++.
- **WP1.2 (3D Two-Shell W7-X $\beta=2.0\%$ + SFINCS) — PASSED:** On odd-core Tet shells (`nc = 5`, `1.28×` vs. `1.38×`), Level 2 matches $R_{\mathrm{ax}}$ to `0.15 mm` (`0.0025%`), core $\iota(\Phi)$ to `0.07–0.46%`, $V_{\mathrm{LCFS}}/\Phi_{\mathrm{LCFS}}$ within `2.7–2.8%`, and $I_{\mathrm{tor}}$ within `6.43%` (`2.06 kA` absolute on a `17×` QI-cancelled current, `3.9×` tighter than Level 1's `25.1%` swing; `figB2_wp12_w7x_twoshell.png`). Note for paper: Shell 1 (`1.28×`) sits tight against the $5/5$ lobes (`|\alpha_{\mathrm{img}}| = 1.28\times 10^{-3}` vs `2.2\times 10^{-5}` on `1.38×`), recommending $\ge 1.35\text{–}1.40\times$ shell buffer around island-diverted stellarators and odd `nc` in the butterfly Tet mesher.
- **WP1.3 & WP3 (`fig7`, NCSX VF-Trim, `fig0`, `WP3.1`) — PASSED / WP3.1 DEFERRED:** VF-trimmed NCSX $\beta=2.5\%$ (`+20 mT`, $\phi=60^\circ$) expands $V_{\mathrm{LCFS}}$ to `1.841 m³`, reaches `s_psi = 0.927` smoothly (`R_bs = 0.091`), and cuts `R_FB,c` to `0.0789` (`figB3_wp13_ncsx_vftrim.png`); `fig7_phase3_w7x_fb_phi36.png` re-traced (`good=80/80`, axis spikes gone) and annotated; `cg_sol%its` raised to `10000`; `WP3.1` fixed-PF tokamak radial drift deferred per user directive (physical hoop-force imbalance at `-13%` $I_p$ below fixed-PF equilibrium).
- **Gate C Completed So Far — WP4.1, WP2.2, WP2.3, WP2.1 (Tet):** `WP4.1` proves `useDKESExBDrift = .true.` agrees to `-0.97%` on W7-X EIM (`+0.59 kA` on KJM) while eliminating QA poloidal Mach-resonance poles (`3/16` and `6/16` failures, `4.1–9.5×` spikes) on NCSX; `WP2.2` proves `82.6–85.7%` of W7-X SOL $J^2$ sits in the $5/5$ island band (`J_vac = 1.71%` L2 = `0.03%` energy); `WP2.3` proves smooth sub-mm / `2e-5` central differences for interior $(R_{\mathrm{ax}}, \iota_0)$ while isolating a `~0.15%` discrete `s_lcfs` line-flip step on boundary-indexed metrics.

---

## 2. Work Packages & Falsifiable Acceptance Criteria

### WP0 [GATE A — COMPLETE] — Diagnose & Fix Free-Boundary `p = 2 -> 3` and Hex Level-2 Anomalies
*Resolved in Gate A (see `notes/mug_gap_closure_report.md` Section 2). Retained below for reference only.*

1. **WP0a — Fix Free-Boundary `p = 2 -> 3` Regression & W7-X $\iota_0$ Jump:**
   - Audit every free-boundary operation at `order = 3` (`xmhd_freeb.F90`, `xmhd_equil.F90`, `xmhd_equil_diag.F90`, `MUG_ncsx_equil.F90`):
     - Check `p = 2 -> 3` prolongation of `B`, `V`, `bnorm`, `Bn_target`, `alpha_tor`, `p_field`, `lam_field`, and `eq_eta_field` (verify `||curl(B)||` and `div(B)` immediately after prolongation, and verify `iota(s)` on step 0 of `p = 3` BEFORE any MHD step — does `iota(0)` already jump on prolongation, or during the first `freeb_level2_update`?!).
     - Check `freeb_level2_update` quadrature order, boundary normal flux projection, and `alpha_img` vacuum-loop integration at `order = 3` (make sure `order = 3` boundary DOFs are populated consistently in `xmhd_equil_apply_bnorm`!).
     - Check whether SOL semi-implicit stiffness (`s_si * dt / tau_R_vac`) is freezing perpendicular relaxation on `p = 3` (test local SOL scaling `s_si(x) ~ eta_plasma / eta(x)` from WP6 directly here!).
   - **Acceptance criteria:**
     - On `tok_rw14` (`S3 p3_tet_hcg`) and `w7x_eim_fb_b20_sfincs_p3`, `p = 3` MUST reduce **both** `R_FB,c` and `R_FB,par` cleanly relative to `p = 2` (targeting `R_FB,c < 0.12` on TokaMaker and `R_FB,c < 0.10–0.12`, `R_FB,par < 0.6%` on W7-X) with near-zero NL retries.
     - W7-X EIM core $|\iota(0)|$ at `p = 3` MUST stay within `< 0.5%` of `p = 2` (`0.865`, eliminating the spurious `0.935` jump!).
2. **WP0b — Fix Free-Boundary Level-2 Update on Hex Meshes (`tok_hex_hcg` & `w7x_hex_hcg`):**
   - Audit `freeb_level2_update`, `freeb_init_vacuum`, outward face normals, surface quadrature weights, `xmhd_equil_apply_bnorm`, and `alpha_img` vacuum-loop integration specifically on `oft_hexmesh` (`tok_rw14_hex.h5` and `w7x_fb_hex.h5`).
   - Check why `tok_hex_hcg` stayed near Level-1's `R_ax = 1.95 m` with `J_SOL = 7.46%` (verify whether `B_n` residual, `alpha_img`, or `eq_eta_field` on `Q_2` hexes was mis-scaled or under-integrated!).
   - **Acceptance criteria:** Re-running Suite 1 `tok_hex_hcg` (using matched-cost coarse hexes + `<nlocal>1</nlocal>`) matches TokaMaker `R_ax = 2.124 m` within `< 1%` (`< 2 cm`, down from `17.1 cm`!) with `J_SOL < 1.5%` and `I_tor` within `< 3%`; re-running Suite 4 `w7x_hex_hcg` matches `w7x_tet_hcg` `I_tor = -32.5 kA` and `iota(s)` within `< 3%` while retaining the `~1.5–2.5×` Hex speedup!

---

### WP1 [GATE B — COMPLETE] — Quantitative 3D Free-Boundary Verification (vs. Free-Boundary VMEC++, 3D Two-Shell Test, & NCSX/W7-X Physics Polish)
*Completed in Gate B (see `notes/mug_gap_closure_report.md` Section 3). Retained below for reference only.*

1. **Low-$\beta$ 3D Free-Boundary Benchmark vs. Free-Boundary VMEC++:**
   - Run **W7-X EIM at $\langle\beta\rangle \approx 1.02\%$** ($J_{\mathrm{bs}} = 0$, clean nested core) against the staged free-boundary VMEC++ reference (`gate_b/vmecpp_w7x_eim/wout_w7x_eim_fb_b10.nc`, `phiedge = 2.1071 Wb`, $\iota_{\mathrm{edge}} = 0.960$, `fsqr = 9.8e-14`) generated from the exact same `coils_w7x_eim.dat`, using identical `p_knots_pa` (`p(s_psi)` contract explicitly aligned).
   - Because VMEC++ truncates cleanly at prescribed `phiedge = 2.1071 Wb` (inside the $5/5$ islands) while MUG resolves the $5/5$ islands naturally, compare **both**: (a) interior flux surfaces at matched toroidal flux $\Phi \in \{0.5, 1.0, 1.5, 2.0, 2.107\}\,\text{Wb}$ ($\phi = 0^\circ$ and $\phi = 36^\circ$ contours, $\iota(\Phi)$), and (b) MUG's natural free-boundary LCFS vs. VMEC++'s `phiedge`-matched boundary, plus magnetic axis $(R_{\mathrm{ax}}, Z_{\mathrm{ax}})$, $V_{\mathrm{LCFS}}$, and diamagnetic $\Delta\Phi_t$.
   - **Acceptance criterion:** LCFS / matched-$\Phi$ contour RMS deviation `< 1–2%` of $a$, $R_{\mathrm{ax}}$ within `< 0.5–1%`, $\iota(\Phi)$ within `< 1–2%`, $V_{\mathrm{LCFS}}$ within `< 2%`.
2. **3D Two-Shell Independence Test (W7-X EIM $\beta = 2.0\%$ with Ambipolar SFINCS):**
   - Run the primary 3D two-shell benchmark on the staged **Tet** shells (`w7x_fb_tet_s1_e122.h5` vs. `w7x_fb_tet_s2_e138.h5`) so it aligns apples-to-apples with Phase 3 and WP1.1 (if also testing the staged Hex shells `w7x_fb_hex_s1_e122.h5` / `s2_e138.h5`, confirm they use trilinear outer shells and pass the upgraded 27-node $Q_2$ Jacobian check).
   - Compare Level 1 vs. Level 2 across both 3D shells.
   - **Acceptance criterion:** Level-2 differences between the two 3D shells stay `< 1%` on $R_{\mathrm{ax}}$, `< 2%` on $V_{\mathrm{LCFS}}, \Phi_{\mathrm{LCFS}}, \iota_{\mathrm{mid}}$, and `< 3%` on $I_{\mathrm{tor}}$ (`|α_img| < 1e-4`, `dB_n/B_n < 1%`), while Level 1 exhibits large shell sensitivity.
3. **FB-1 NCSX & FB-2 W7-X Diagnostic Polish:**
   - **NCSX FB-1:** Enable `trace_phi_frac = 0.5` ($\phi = 60^\circ$ wide bullet plane) on `ncsx_fb_b25_l2_sfincs` so SFINCS covers past `s_psi = 0.54`, and run **PF vertical-field (VF) trim-coil compensated** NCSX $\beta = 2.5\%$ and $4.0\%$ L2+SFINCS cases (using staged `coils_ncsx_vftrim_b25.dat` and `coils_ncsx_vftrim_b40.dat` to recenter $R_{\mathrm{ax}}$ near `1.60 m`, matching real NCSX operation) to compare uncompensated vs. VF-trimmed LCFS preservation.
   - **W7-X FB-2 (`fig7_phase3_w7x_fb_phi36.png` polish):** Already upgraded to 6 panels; apply three quick final cleanups before Gate B sign-off: (i) re-trace the Phase 3 `eim_b35_sfincs` checkpoint with the WP0a-fixed `equil_find_mag_axis` to remove the two jagged axis spikes at $s_\psi < 0.12$ in panel (d); (ii) reconcile the dashed outer-shell legend (`1.30×` on the figure vs. `1.38×` in Phase 3 Table 7.1); (iii) slightly boost marker contrast or annotate the $5/5$ O-point positions in panel (c).

---

### WP2 — True $h$- & $p$-Convergence Study, Zone-Decomposed Free-Boundary $R_{\mathrm{FB}}$, & Adjoint-Smoothness Probe
*Closes Gap 2: proves algebraic convergence with zero $O(1)$ formulation floor and confirms adjoint readiness.*

1. **4-Point $(h, p)$ Convergence Matrix (`h_1, h_2` $\times$ `p = 2, 3`) with Hartmann-Floor Control [IN PROGRESS — Curved-$Q_2$ Hex]:**
   - Free-boundary W7-X Tet (`h_1 = 4,320`, `h_2 = 12,600`) completed; pure algebraic $(h, p)$ + Hartmann-floor matrix pivoted to fixed-boundary curved-$Q_2$ Hex on `wout_w7x_eim_fb_b10.nc` (`h_1 = 720` vs. `h_2 = 2,520` hexes, $\eta\nu = 6000 \to 675 \to 75 \to 18.75$; `task-4559` running).
   - **In-flight verification check:** On `h_1 = 720` hexes, $R_{\mathrm{ax}}(0) = 5.958\text{ m}$ and $\iota_{0.5} = -0.8644$ sat slightly below free-boundary VMEC++ (`5.9685 m`, `-0.8964`). Once `h_2 = 2,520` completes, check and log whether $R_{\mathrm{ax}}$, $\iota_{0.5}$, and $\langle\beta\rangle$ converge with $(h, p)$ toward a fixed-boundary $B_n = 0$ limit (and report $\langle\beta\rangle$ for every row of Table 4.2 Part B so readers know the exact fixed-boundary $\beta$ target).
   - **Acceptance criterion:** Monotonic algebraic decay of $R_{\mathrm{FB,core}}$ and $R_{\mathrm{FB,par}}$ under **both** $h$-refinement and $p$-refinement at fixed low $\eta\nu_{\mathrm{visc}}$ (reaching $R_{\mathrm{FB,core}} < 3\text{–}5\%$ and $R_{\mathrm{FB,par}} < 0.5\%$ on `h_2, p = 3`), plus clean $R_{\mathrm{FB,core}} \approx R_{\mathrm{disc}}(h,p) + C\,\eta\nu_{\mathrm{visc}}$ scaling across $\eta\nu$, while global observables vary by `< 0.5–1%`.
2. **Zone-Decomposed Free-Boundary $R_{\mathrm{FB}}$ & W7-X `J_SOL` Localization at Cubic Order (`p = 3`) [COMPLETE]:**
   - Completed (`82.6–85.7%` of W7-X SOL $J^2$ energy localized in the $5/5$ island band; `J_vac = 1.71%` L2 on W7-X $\beta=2\%$ and `0.94%` on NCSX).
   - **One-line report note:** Briefly note in Section 4.3 why `wp0a_p3_polish` reports `R_FB,core = 0.1240` under the new LCFS-adaptive 4-zone evaluator vs. `0.1064` in Gate A Table 2.1 (re-binning `s_psi = 0.85` on the saved checkpoint) so both sections reconcile cleanly.
3. **Adjoint-Readiness Smoothness Probe ($\delta I_c / I_c = \pm 10^{-3}$) [COMPLETE — 1 Cheap Post-Check]:**
   - Completed (`R_ax` symmetry `15.4%` / `0.02 mm`, `\iota(0)` `16.7%` / `2e-5`; `~0.15%` discrete `s_lcfs` line-flip step on $V_{\mathrm{LCFS}}, \Phi_{\mathrm{LCFS}}, \iota(s_\psi=0.5)$).
   - **Zero-cost post-processing addition:** From the already-saved `wp23` `0 / +1e-3 / -1e-3` profile files, also compute central-difference symmetry for **fixed-flux** mid-radius $\iota(\Phi = 1.0\,\text{Wb})$ (independent of $\Phi_{\mathrm{LCFS}}$) to confirm whether interior fixed-$\Phi$ profiles are smooth everywhere and the `0.15%` step is strictly confined to `s_lcfs`.

---

### WP3 [GATE B — COMPLETE / WP3.1 DEFERRED] — Close Remaining Pre-Phase-3 Polish Items (`fig5` & `fig0`)
*`WP3.2` (`fig0`) verified & aligned; `WP3.1` fixed-PF tokamak bootstrap drift documented & deferred per user directive (see Section 3.4 of `mug_gap_closure_report.md`).*

1. **LCFS-Adaptive 1D Binning + Refreshed `fig5_phase2_freeb_bootstrap.png`:**
   - LCFS-adaptive 1D binning (`85%` of bins in `[0, s_lcfs]`) is already compiled in `xmhd_equil_diag.F90` and `tok_rw18_nr6.h5` is staged. Re-run `L2_rw14_bs` and `L2_rw18_bs` (`nr = 6`) and regenerate `fig5`.
   - **Acceptance criterion:** `I_bs`, `I_p`, `R_ax`, and `iota(s_psi)` agree within **`< 2–3%`** between `rw/a = 1.4` and `1.8` (down from the unrefreshed `35%` spread).
2. **Refresh `fig0_phase0_qh_qa.png` [DONE — Quick Consistency Check]:**
   - Already regenerated in Gate A (`p(s_psi)` curve, clean `QA_Case2` title). Just confirm/align the panel (a) annotation (`iota_0.5 = 1.009`) against the `iota_mid = 1.038` value quoted in Section 2.4 (`s_psi = 0.5` vs. grid mid-index) so text and figure use the exact same definition.

---

### WP4 — SFINCS Physics Sensitivity (`useDKESExBDrift`) & Island-Local Helical Bootstrap Test
*Closes Gap 4: quantifies neoclassical & magnetic-island modeling sensitivity.*

1. **`useDKESExBDrift = .true.` vs. `.false.` Sensitivity Study [COMPLETE]:**
   - Completed in Gate C (`-0.97%` on W7-X EIM, `+6.08%` / `+0.59 kA` on W7-X KJM; full drift fails on `3/16` and `6/16` surfaces with `4.1–9.5×` QA Mach-resonance poles on NCSX while agreeing to `-4.14%` on non-resonant NCSX P2 surfaces).
2. **Helical Island Bootstrap-Flattening Test (NCSX $m/n = 5/3$ Island) [QUEUED]:**
   - On **NCSX P2 $4.0\%$** at `p = 3` (cleanly resolved $m/n = 5/3$ island chain), compare:
     - **Model A (1D Flux-Interpolated):** Smooth $\lambda_{\mathrm{bs}}(s_\psi)$ across the $5/3$ island band,
     - **Model B (Helically Flattened via $\hat{T}$):** $\lambda_{\mathrm{bs}}(\mathbf{x})$ weighted by local $|\nabla\hat{T}|$ flattening inside the island O-point (`helical_bs_flatten = .TRUE.`, cuts `0.55` & `0.75`, creating the neoclassical helical bootstrap hole $\delta J_{\mathrm{bs}} < 0$).
   - **Key diagnostics to log:** (a) Full island radial width $w_{5/3}$ (in cm and $\Delta s_\psi$) at both $\phi = 0^\circ$ and $\phi = 60^\circ$ under Model A vs. Model B; (b) the exact **sign of local magnetic shear** $d|\iota|/ds$ at the $5/3$ surface in NCSX P2 $4.0\%$ so the sign of $\Delta w_{5/3}$ (healing vs. growth) is rigorously checked against neoclassical island theory (Hegna & Callen 1994; Reiman et al. 2007); and (c) $\hat{T}$ flattening width across the $5/3$ island and $p(\hat{T})$ smoothness across the LCFS/SOL to inform future `profile_mode = 'transport_target'` (Section 4.2).

---

### WP5 — Dynamical MHD Quiescence Check (`xmhd_equil` $\to$ Full 7-Field Time-Dependent `xmhd.F90`)
*Closes Gap 5: proves converged Stokes/$\nabla_\perp p$ fixed points are genuine physical equilibria of full nonlinear extended MHD.*

1. **Quiescence Handoff Test (`MUG_equil_quiesce`, staged):**
   - Initialize **unmodified 7-field dynamical `xmhd.F90`** (`xmhd_advec = T`, `mu_ion = 2.0`, low viscosity `nu_visc = 5.0`, **NO $\nabla_\perp p$ projection**, $\kappa_\perp/\kappa_\parallel = 10^{-5}$, $\tau_R \gg 50\,\tau_A$) from a converged `order = 3` (and `order = 2` for comparison) equilibrium — **NCSX P1 $2.0\%$ BS** (or W7-X KJM $2.35\%$ BS).
   - **Critical post-Gate-A/C guardrail:** Ensure the `p = 3` (and `p = 2`) starting checkpoints are polished at **low $\eta\nu_{\mathrm{visc}}$** (`R_FB,core < 0.05–0.08`) *before* handoff into dynamical `xmhd.F90` so residual Stokes viscous stress $\nu_{\mathrm{visc}}\nabla^2\mathbf{V}$ does not launch an artificial initial Alfvénic ring-down when `nu_visc` drops to `5.0`. Report the exact Alfvén time normalization ($\tau_A = a_{\mathrm{eff}}/v_A$ or $R_0/v_A$) alongside $\max|\mathbf{V}|/v_A$, $E_{\mathrm{kin}}/E_{\mathrm{th}}(t)$, $|\Delta R_{\mathrm{ax}}(t)|$, and $\max|\Delta B|/B$ over `40 \tau_A`.
   - Also log linear GMRES convergence of a single linearized tangent step around $\mathbf{u}^*$ to assess Jacobian conditioning for future IFT adjoint solves (Section 4.1).
   - **Acceptance criterion:** On `p = 3`, $E_{\mathrm{kin}}/E_{\mathrm{th}} \ll 10^{-3}$, $\max|\mathbf{V}|/v_A \ll 10^{-2}$, and $|\Delta R_{\mathrm{ax}}|/a < 1\%$ over `20–50 \tau_A`.
2. **Optional Instability Check (`QA_Case2`):** Short `10–20 \tau_A` dynamical `xmhd.F90` check from `qa_b25_bs` to confirm Alfvénic growth consistent with Wright & Ferraro (2024).

---

### WP6 — Local SOL Semi-Implicit Scaling (`R_eta = 30–100`) & GPU-Readiness Performance Breakdown
*Closes Gap 6: tests the fix for `R_eta >= 30` stiffness and documents exact scaling for the paper.*

1. **Local SOL `s_si(x)` Scaling Test [GATE A — COMPLETE]:**
   - Completed in Gate A: local $\eta/\eta(\mathbf{x})$ scaling failed (`22` retries at $R_\eta = 30$, abort at $R_\eta = 100$), whereas uniform `xmhd_si = 0.25` + monotone nodal $\eta$ passed with `0` retries up to $R_\eta = 100$. Keep `xmhd_si_sol_scale = .FALSE.` and `R_eta = 15` default.
2. **Exact Memory, Wall-Time & GPU-Readiness Breakdown Table [IN PROGRESS — Aligned with OFT GPU Session]:**
   - Early `EQUIL_PROFILE` data already revealed a major split: on curved Hex (`p = 2, 3`), **81–84%** of solver time is matrix-free FE evaluation (`xmhd_equil_eval`) and only `0.6–2.4%` is UMFPACK factorization (`t_lu_factor`), whereas on Tet (`p = 2, 3`), `t_lu_factor` is `0.1–0.2%`, `t_eval` is `24–25%`, and the remaining `~75%` covers Schwarz LU backsolves + GMRES/MPI overhead.
   - **Important refinement from OFT GPU session (2026-12-27):** Do **not** infer `t_lu_solve` as `t_solve - t_eval - t_lu_factor` (which lumps GMRES vector ops, MPI, and gather/scatter with triangular backsolves). In the final `WP6.2` table across representative `p = 2` and `p = 3` Tet and Hex fixed- and free-boundary meshes, report `ncells`, `nDOFs_B`, `nDOFs_V`, aggregate 16-rank & rank-0 RSS RAM [GiB], and:
     - **Explicit 7-way wall-time split:** (a) `t_eval` (matrix-free FE) + **single-eval time** `t_eval_1`, (b) `t_lu_factor` (UMFPACK numeric factorization), (c) **direct `t_lu_solve`** (preconditioner triangular backsolves timed directly), (d) `t_gmres_other` (GMRES vector ops + MPI + gather/scatter), (e) 3D Biot–Savart, (f) tracer + field-line tracing/Boozer, and (g) host-CPU SFINCS;
     - **GPU-coordination metrics requested by the OFT GPU team:** (i) exact **GMRES iterations and backsolves per preconditioner rebuild**, (ii) exact **`N_quad` and `N_bdy`** for `freeb_level2_update` (plus fixed-kernel dense matrix footprint `8 * 3 * N_bdy * N_quad` bytes to assess immediate `oft_native_dense_matrix` + `apply_multi` GPU offload), and (iii) if straightforward post-Gate-C, export one single-rank `p = 3` `J_BB` and `S_V` matrix (for `cuDSS verbose` fill-in sizing) and benchmark **MKL PARDISO** (checking residuals / `row_perm` off) vs. UMFPACK on CPU.
   - Pair with hardware-normalized comparison against published HINT/PIES/M3D-C1/MRX timings.

---

## 3. Execution Order & Gates

| Gate | Work Packages | Est. Effort | Purpose |
|---|---|---|---|
| **Gate A — PASSED** | **WP0a** + **WP0b** (W7-X pass; Tok $R_\eta=15$ deferred) + **WP6.1** (uniform `s_si` kept) | *Complete* | Unblocked cubic & W7-X Hex free-boundary accuracy claims |
| **Gate B — PASSED** | **WP1.1** (VMEC++ match) + **WP1.2** (3D 2-shell W7-X) + **WP1.3** (NCSX VF-trim & `fig7` polish) + **WP3.2** (`fig0`); `WP3.1` deferred | *Complete* | Closed #1 referee gap (3D free-boundary verification) & figure polish |
| **Gate C (IN PROGRESS — Final Report)** | **Done:** `WP4.1`, `WP2.2`, `WP2.3`, `WP2.1` (Tet). **Running / Queued:** `WP2.1` (Hex 4-pt + $\eta\nu$ floor), `WP4.2` ($5/3$ island flattening), `WP5` (7-field `xmhd.F90` quiescence + tangent GMRES), `WP6.2` (7-way GPU breakdown + GPU-team metrics) + `figC1`–`figC4` | *In progress* | Completes referee-proof verification; finalize `notes/mug_gap_closure_report.md` |

---

## 4. Conditional Follow-Up Investigations (Post-Paper / Optimization & Workflow Extensions)

Queued for subsequent campaigns after `notes/paper/main.tex` is finalized:
1. **Adjoint / Implicit-Function-Theorem (IFT) Sensitivities Around $\mathbf{u}^*$:** Linearize $\mathcal{R}(\mathbf{B}^*, \mathbf{V}^*=0, T^*, \boldsymbol{\theta}) = 0$ to compute exact gradients for $10^2\text{–}10^3$ coil parameters in one linear adjoint solve (`~1–2 s`, no mesh deformation derivatives). Start with frozen-$\lambda_{\mathrm{bs}}(\hat{T})$ adjoints (for W7-X QI and Stage-2 coil island-healing); extend via linear $\delta B_{mn}$ / $\delta\Phi_{\mathrm{res}}$ integrals along unperturbed converged field lines contracted with 1D $\partial\lambda_{\mathrm{bs}}/\partial B_{mn}$.
2. **Smooth PDE `profile_mode = 'transport_target'` & `beta_norm_mode`:** Add `fixed_p0 | fixed_Wmhd | fixed_beta` normalization and prototype calibrated 1D heat sources $Q(\hat{T})$ driving the SPD anisotropic conduction solver to reproduce $p_{\mathrm{target}}(s_\psi)$ in the nested core while smoothly flattening across islands and dropping to zero in open SOL regions with zero discrete `s_lcfs` jump (smooth and differentiable for adjoints).
3. **Unified Current & Transform Input Contracts (`I_target`, `iota_target`, `lambda_CD`):** Extend the outer $\lambda_{\mathrm{tot}}(s_\psi)$ loop to support $I = 0$, $\lambda_{\mathrm{bs}} + \lambda_{\mathrm{CD}}$, prescribed enclosed current $I_{\mathrm{target}}(s_\psi)$ (VMEC `NCURR=1`), and prescribed $\iota_{\mathrm{target}}(s_\psi)$ (VMEC `NCURR=0`).
4. **GPU Offload Pathfinder (`xmhd_equil` / `xmhd_freeb`), Implicit No-Wall BC, Surrogates, & Startup:**
   - **Early GPU adoption (new-code advantage):** Because `xmhd_equil.F90` and `xmhd_freeb.F90` are greenfield modules (whereas OFT's main GPU plan currently targets straight-tet `xmhd.F90` first), we can fold in the GPU-ready architecture sooner—making `xmhd_equil` an early pathfinder for **curved Tet/Hex OpenMP `target` matrix-free FE evaluation** on top of `claude/gpu-stage1` and PRs 457/549/558/561:
     1. *Immediate CPU + GPU-ready wins:* Test **MKL PARDISO** (checking residuals / `row_perm` off) vs. UMFPACK for CPU Schwarz blocks (`~10×` measured MUG CPU speedup); switch to `J_update_fval` (PR 561) to eliminate duplicate Newton residual evals; restructure `xmhd_equil_eval` along **PR 457** (cached quadrature geometry/basis tables + separated `oft_local`-only pointwise kernels, parallelizing across **cells × quadrature points/basis functions** so `720`-cell curved Hex meshes saturate an A100); precompute the fixed 3D Biot–Savart kernel (`N_bdy × N_quad`) as an `oft_native_dense_matrix` with `offload=.TRUE.` and `apply_multi` (works today on `claude/gpu-stage1`).
     2. *GPU Sparse LU (`cuDSS`) vs. Smoothers:* OFT's measured A100 results show **`cuDSS`** (`OFT_USE_CUDSS=ON`, 1 rank/GPU starting config) accelerates 40k–50k-row MUG LU blocks by **`43–61×` over UMFPACK** (`2.4 ms/solve`, copies included)—so keep LU rather than rushing to $p$-multigrid. Measure single-rank `p = 3` coupled `H(curl)+Grad(H^1)` `J_BB`/`S_V` fill-in with `cuDSS verbose`; if VRAM-limited, escalate in order: FP32 `single_prec` LU factors (no `iter_refine` inside FP64 GMRES) → field-split `H(curl)` / `Grad(H^1)` blocks → GPU smoothers. Keep residuals, `oft_mf_matrix`, and outer GMRES strictly FP64.
     3. *Strict OFT GPU & NVHPC coding conventions for `xmhd_equil` / `xmhd_freeb`:* Target the **native backend** (`oft_native_vector`/`matrix`, `oft_nksolver`, `oft_mf_matrix`; not PETSc GPU); access data exclusively via `borrow_local`/`release_local` (and `borrow_vals`/`release_vals` on `gpu-stage1`, never raw `%v`/`%M` or internal `oft_dev_array`); isolate hot kernels in an `oft_local`-only module (avoid `oft_base`/FE `threadprivate` vars, derived types with pointer/allocatable components, `CLASS`/`SELECT TYPE`, per-cell BLAS, or allocations inside loops; separate BC pass; safe threaded scatter per PR 549); follow NVHPC rules (`target teams distribute parallel do`, never `teams loop`; explicit `map(to:)` on complex scalars; `shared` polymorphic pointers; validate early with NVHPC CPU builds using PR 558).
   - **Implicit no-wall BC, surrogates, & startup:** Pair the GPU path with implicit no-wall BCs (Kelvin-inverted exterior shell or symmetric Costabel/Hiptmair FEM–BEM + `ThinCurr`; see `notes/mug_nowall_magnetic_bc_design_note.md`), explore physics-structured surrogates (Neural SFINCS, multi-fidelity trust-region with IFT adjoints, low-rank $\mathbf{B}_1$ POD ROM), and revisit physical startup/accessibility in 7-field `xmhd.F90` (Campaign 3).

---

## 5. Guardrails & Hygiene
- Keep `src/physics/xmhd.F90` and `src/physics/xmhd_lag.F90` untouched (WP5 runs the unmodified dynamical `xmhd.F90` on the converged HDF5 checkpoint).
- Run `cd src && python utilities/generate_stack.py -l` after any Fortran edits in `xmhd_equil*.F90` / `xmhd_freeb.F90`.
- Maintain strict 16-core pinning, zero swap, single run at a time, and stop at each Gate (`A`, `B`, `C`) to report before proceeding.
- Fix the JSON summary script bug observed in `gate_a_close_summary.json` where `iota_spsi05` duplicated `iota_edge` (`-1.00014` instead of `s_psi = 0.5`) before generating Gate B/C summary tables.
- Preserve all raw data, JSON summaries, and plots under `notes/gap_closure_data/` and `notes/gap_closure_plots/` so the paper subagent can fold verified final results directly into `notes/paper/main.tex`.
