StellaMaker: 3D Non-Nested MHD Equilibrium Solver     {#doc_stellamaker_main}
================

[TOC]

StellaMaker computes three-dimensional (3D) fixed- and free-boundary magnetohydrodynamic (MHD)
equilibria on unstructured curved high-order finite-element meshes without assuming nested flux
surfaces. Built on the OFT finite-element and linear-algebra stack shared with \ref doc_mhd_main "MUG",
it resolves magnetic islands, stochastic layers, open scrape-off layers (SOL), external 3D coil
fields, self-consistent neoclassical bootstrap currents, and linearized equilibrium sensitivities.

Key Fortran modules:
 - \ref xmhd_equil : Persistent 5-field \f$ (\mathbf{B}, \mathbf{V}) \f$ visco-resistive Stokes-MHD
   relaxation core and forward-mode implicit-function-theorem (IFT) tangent solver
 - \ref xmhd_equil_diag : Decoupled \f$ p_T = p + 1 \f$ anisotropic-conduction marker \f$ T \f$ solver,
   SPD pressure-flattening closures, volume binning, periodic field-line tracing, Hanning-windowed
   Boozer extraction, and Redl-Landreman bootstrap evaluation
 - \ref xmhd_freeb : Level-1/Level-2 open free-boundary Biot-Savart and poloidal image-current removal,
   monotone nodal SOL resistivity mapping, and 3D VMEC / 2D TokaMaker initialization
 - \ref xmhd_schur : Physics-based Block-Schur preconditioner for low-order, free-boundary, and
   memory-constrained solves

\section doc_stellamaker_main_ex StellaMaker Examples
The following documented examples illustrate usage of StellaMaker for fixed-boundary W7-X
verification, island-bearing NCSX `li383` pressure flattening, and Level-2 open free-boundary
50-coil W7-X equilibria on curved quadratic hexahedral meshes:

**Python interface**
 - \subpage doc_stellamaker_mrx_py_ex
 - \subpage doc_stellamaker_w7x_fixb_ex
 - \subpage doc_stellamaker_w7x_freeb_ex

**Fortran interface**
 - \subpage doc_stellamaker_mrx_ex1

An additional research driver exercising free-boundary Level-2 open boundaries, self-consistent
bootstrap coupling, and forward-mode IFT tangent scans is located in
`src/examples/MUG/NCSX_heating/MUG_ncsx_equil.F90`.

\section doc_stellamaker_main_eqns Formulation and Pressure Closures

StellaMaker separates static 3D equilibrium relaxation into an inner 5-field \f$ (\mathbf{B}, \mathbf{V}) \f$
visco-resistive Stokes-MHD solve in curl-conforming \f$ \mathbf{B} \in H_h^{(p)}(\mathrm{curl}) \oplus \nabla H_h^{(p+1)} \f$
(preserving exact \f$ \nabla\cdot\mathbf{B} = 0 \f$) and vector Lagrange \f$ \mathbf{V} \in [H_h^{(p)}]^3 \f$
with perpendicular pressure-gradient projection \f$ \nabla_\perp p \f$, paired with an outer Picard
topology and profile loop:

1. **Decoupled marker \f$ T \f$ solve (`equil_solve_marker_T`):** Solves the SPD anisotropic conduction
   equation \f$ -\nabla\cdot(\hat{\mathbf{b}}\hat{\mathbf{b}} + \epsilon\,\mathbf{I})\nabla T = S \f$
   on an independently enriched scalar Lagrange space \f$ H_h^{(p_T)} \f$ (`marker_order`, typically
   \f$ p_T = p + 1 \f$, e.g., \f$ p_T = 4 \f$ with \f$ p = 3 \f$ MHD). Raising \f$ p_T \f$ suppresses
   non-field-aligned numerical cross-field diffusion by \f$ 28\text{--}37\times \f$ down to
   \f$ \kappa_{\perp,\mathrm{num}}/\kappa_\parallel \approx 8.5\times 10^{-8} \f$ without enlarging the
   5-field MHD Jacobian. On diverted or RMP equilibria with an X-point null ring, enabling
   `marker_core_cut = 0.65` runs a second core-localized solve reusing the factored operator.
2. **Pressure projection and island flattening (`profile_mode`):**
   - `'kperp_matched'` *(production default)*: Solves a 3D SPD anisotropic conduction PDE on \f$ H_h^{(p_T)} \f$
     with fixed-anisotropy scalar scaling \f$ \mathbf{K}(\mathbf{x}) = \alpha(s_\Phi)(\hat{\mathbf{b}}\hat{\mathbf{b}} + \epsilon\,\mathbf{I}_\perp) \f$
     (`kperp_fixed_aniso = T`), uniform nested heating (`kperp_uniform_q = T`), floating gradient-matched
     peak pressure (`kperp_hold_p0 = F`, reducing identically to \f$ p_0/p_{\mathrm{ref}}(0) = 1 \f$ when
     nested), volumetric SPD LCFS pinning (`kperp_lcfs_clamp = T`), and traced interior island masking
     (`kperp_mask_islands = T`), followed by Galerkin \f$ L^2 \f$ projection onto \f$ H_h^{(p)} \f$.
   - Source-free SOL masking (`profile_mode = 'kperp_matched'`, `kperp_mask_sol = T`): Replaces the
     volumetric SOL sink with a source-free anisotropic conduction bridge to \f$ p|_{\partial\Omega} = 0 \f$.
   - `'direct_transport'` (or `kperp_direct_transport = T`): Single-pass SPD conduction solve with
     prescribed diffusivity \f$ \kappa_\perp/\kappa_\parallel \f$ (`perp_ratio` or `kperp_prof_file`)
     and heating source (`q_prof_file`), without iterative \f$ \alpha \f$ calibration.
   - `'transport_target'` / `'fixed_conduction'`: Smooth trace-free fixed-source PDE closures with no
     discrete ray-trace boundary switches, suitable for finite-difference and IFT tangent sensitivities.
   - `'standard'` / `'marker_lcfs'` *(legacy / strictly nested benchmarks only)*: Algebraic quantile
     mapping \f$ p(\mathbf{x}) = p_{\mathrm{ref}}(s_\psi(\hat{T}(\mathbf{x}))) \f$.
3. **Guarded periodic field-line tracing (`equil_trace_surfaces`):** Never runs inside inner MHD steps.
   In the outer loop, a `topo_fresh` guard ensures at most one parallel RK trace (`trace_tol = 1e-7`) per
   updated \f$ \mathbf{B} \f$: every 2nd outer step (frozen over the final 2 iterations via `freeze_topo`)
   for `kperp_matched` LCFS/island masks, each outer step when self-consistent bootstrap (`enable_bootstrap = T`)
   or free-boundary LCFS tracking (`freeb_mode > 0`) is active, and zero in-loop traces for fixed-boundary
   `direct_transport` (unmasked), `transport_target`, or `marker_lcfs` runs without bootstrap.
4. **Open free-boundary coupling (`freeb_mode = 2`):** Multi-period 3D Biot-Savart evaluation on an outer
   conformal shell, poloidal wall image-current removal, divergence-free \f$ \nabla H^1 \f$ harmonic lift,
   and monotone nodal SOL resistivity interpolation (`eta_vac_ratio`).

\section doc_stellamaker_main_params Key Runtime Options and Defaults

| Parameter | Default | Description |
|-----------|---------|-------------|
| `order` | `2` | MHD FE polynomial order \f$ p \f$ (`3` recommended for production on curved-\f$ Q_2 \f$ hexes) |
| `marker_order` | `0` (matches `order`) | Decoupled scalar FE order \f$ p_T \f$ for marker \f$ T \f$ and \f$ p \f$ (set `4` with `order = 3`) |
| `profile_mode` | `'kperp_matched'` | Pressure closure: `'kperp_matched'`, `'direct_transport'`, `'transport_target'`, `'marker_lcfs'` |
| `kperp_fixed_aniso` | `.TRUE.` | Fixed-anisotropy scalar scaling \f$ \alpha(s_\Phi)(\hat{\mathbf{b}}\hat{\mathbf{b}} + \epsilon\,\mathbf{I}_\perp) \f$ |
| `kperp_hold_p0` | `.FALSE.` | Floating gradient-matched \f$ p_0 \f$ (exact \f$ p_0/p_{\mathrm{ref}}(0) = 1 \f$ on nested equilibria) |
| `kperp_uniform_q` | `.TRUE.` | Uniform nested heating source, zero inside traced islands and SOL |
| `kperp_lcfs_clamp` | `.TRUE.` | Volumetric SPD \f$ p = 0 \f$ sink past traced \f$ T_{\mathrm{LCFS}} \f$ (auto `.FALSE.` if `kperp_mask_sol = T`) |
| `kperp_mask_islands` | `.TRUE.` | Zero heating source across traced interior rational islands (auto `.FALSE.` in `direct_transport`) |
| `kperp_mask_sol` | `.FALSE.` | Use source-free SOL masking instead of volumetric LCFS pinning |
| `perp_ratio` | `1.0e-5` | Anisotropy ratio \f$ \kappa_\perp/\kappa_\parallel \f$ (`1e-5` nested W7-X; `1e-6`--`1e-7` island/SOL at \f$ p_T = 4 \f$) |
| `marker_core_cut` | `0.0` | Optional two-pass core-localized marker source cutoff (`0.65` on diverted/RMP equilibria) |
| `adaptive_nl_tol` | `.TRUE.` | Relaxed inner Newton tolerance on early outer steps, exact `nl_tol` on final 2 steps |
| `xmhd_v_subgrid` | `0.0` (in `xmhd_options`) | Cell-local perpendicular subgrid Hartmann stabilization (`1.5e-3` recommended on curved hexes) |

\section doc_stellamaker_main_perf Solver and Performance Notes

- **Production preconditioner at \f$ p = 3 \f$:** Monolithic coupled \f$ (\mathbf{B}, \mathbf{V}) \f$
  single-precision (`FP32`) STRUMPACK LU (`row_perm = F`, `comp_type = none`) inside `FP64` GMRES/MFNK
  with `xmhd_si = 0.0`, `eta = 1.0`, `nu_visc = 10.0`, `xmhd_drag = 10.0`, `xmhd_v_subgrid = 1.5e-3`,
  and constant `dt = 5.0e-3` (reusing the LU factorization across outer iterations with adaptive refactor
  trigger).
- **Low-order (\f$ p = 1, 2 \f$), free-boundary, and low-RAM fallback:** Physics-based Block-Schur
  (`<pre type="block_schur">`, `<schur_type>lower</schur_type>`, `<sv_scale>1.0</sv_scale>`) with
  `xmhd_si = 0.25`, `nu_visc = 150.0`, `dt = 2.0e-3`. Cuts peak RAM by ~42% relative to Monolithic
  `FP32` at \f$ p = 3 \f$.
- **Scalar \f$ p_T = 4 \f$ marker \f$ T \f$ and \f$ p \f$ solves:** Use batched BLAS `DSYRK` cell-matrix
  assembly, `FP32` STRUMPACK LU (`row_perm = F`) inside `FP64` PCG, and SPD diagonally scaled LU reuse
  for iterative \f$ \alpha(s_\Phi) \f$ passes.
- **Avoid 1-level Additive Schwarz on single-node OpenMP runs:** Keep `xmhd_nparts = 1, 1, 1` and
  `marker_use_mg = F`. Always prevent nested BLAS threading via `OPENBLAS_NUM_THREADS=1`,
  `MKL_NUM_THREADS=1`, and `VECLIB_MAXIMUM_THREADS=1` (macOS Accelerate).
- **Timing conventions:** Production drivers report itemized `TIMING_PROD` (`setup`, `mhd`, `freeb`,
  `marker_T`, `topo_tr`, `p_solve`, `boot_bin`) separately from excluded post-processing and plotting
  I/O (`TIMING_NONPROD`).
