# Survey: n=0 linear stability with incompressible poloidal-flow inertia (model A)

Status: **recommendation only; nothing implemented.** Written 2026-12-17 against `main` at
`c5d67aa95`, on branch `claude/rmhd-inertia-survey-20c453`.

## Recommendation

Implement model A **next to TokaMaker's linear stability**, as a new module
`src/physics/grad_shaf_rmhd.F90` (`MODULE oft_gs_rmhd`). It should `USE oft_gs_td` and reuse
`build_linearized` unchanged for K and M_σ. Expose it through the existing
`compute_linear_stability()` Python entry point with an `inertia=` keyword shared with model B.
**Do not build it in 2D MUG.** Use MUG (through `MUGToksim`) only as an independent nonlinear
cross-check of the vertical growth rate.

In short, every operator the formulation reuses lives in TokaMaker (`oft_gs`/`oft_gs_td`): K,
M_σ, the plasma-region test, the cut-cell quadrature, the free-boundary block, the region
conductivities, and the δψ FE space. 2D MUG offers none of the new pieces either: no eigen
capability, a different velocity representation and incompressibility constraint, and no LCFS
tracking.

## 1. What "2D MUG" is in this codebase

| File | What it is |
|---|---|
| `src/physics/xmhd_2d.F90` (`MODULE xmhd_2d`, `oft_xmhd_2d_sim`) | **2D MUG proper.** Fortran only, with no Python bindings of its own. It is driven by Fortran tests and examples (`tests/physics/MUG/test_*_2d.*`, `examples/MUG/rayleigh_taylor_2d`, `harris_sheet`). |
| `src/physics/mugtok_td.F90` (`oft_mugtok_td`) | **MUG–TokaMaker coupling.** It holds an `oft_xmhd_2d_sim` in the MHD regions and TokaMaker's `oft_tmaker_td_mfop` (walls, coils, free boundary) elsewhere, solved together by JFNK. |
| `src/python/wrappers/mugtok_f.F90`, `src/python/OpenFUSIONToolkit/TokaMaker/mug_tok.py` (`MUGToksim`) | The C/Python face of `mugtok_td`. This is the only way to run 2D MUG from Python. |

## 2. What 2D MUG provides, and why it does not fit

| Need of model A | 2D MUG (`xmhd_2d` / `mugtok_td`) | TokaMaker (`oft_gs`, `oft_gs_td`) |
|---|---|---|
| Unknowns | Primitive fields n, v_R, v_φ, v_Z, T/p, ψ, F (7-field `oft_fem_comp_type`) | ψ on `gs_device%fe_rep`, the same space model A uses for δψ |
| Incompressibility | ∇·v = 0 (R-weighted 3D divergence) on primitive v, with a pressure multiplier on an order-1 space (`incomp`, `jac_add_incomp`). **Not** ∇·(v/R²) = 0, and no stream function. | n/a, so U is new code either way |
| Linear capability | `run_lin_simulation` time-steps the linearized system only. It **aborts in cylindrical geometry** (`"Cylindrical mode not currently supported for linear solve"`). The Jacobian is documented as "approximate" and assembled as M + dt·L, not as separate mass and stiffness. | `eig_gs_td`: ARPACK shift-invert on (K − σM_σ)⁻¹M_σ via `eig_wrapper`/`apply_wrap` and `oft_lusolver` |
| Equilibrium coupling | `mugtok_td` initializes ψ and coil currents from a `gs_equil`. Pressure is a multiplier (incompressible only; compressible aborts). F is constrained to F0 on plasma DOFs, with an F0 flux constraint. | Native |
| Wall/coils | Only through `mugtok_td` reusing TokaMaker's td operator. I-coils only (V-coils abort). | Native: `eta_reg` conductors, non-axisymmetric region blocks, free-boundary dense block (`set_bcmat`), all inside `build_linearized` |
| Plasma region | **By mesh region** (`mhd_flag`): all of region 1 out to the limiter, SOL included. The LCFS appears only in the F0 constraint. | `gs_test_bounds` + `plasma_bounds`, with cut-cell quadrature `gs_plasma_cell_quad` / `gs_plasma_cell_lcfs_quad` |
| Density | Uniform per region (`dens_reg` → `m_i`, n ≡ 1) | `gs_equil%ni` / `%ne` flux functions already exist (`set_kinetic_profiles`) |
| Dissipation | Requires ν ≥ 0 and η > 0 in every MHD region (`check_settings`) | Ideal plasma is fine |
| Tests | `mugtok_td` has **no regression tests** under `src/tests` | `test_TokaMaker_ITER.py`, `_LTX`, `_cut_cells`, `_limiter_points` all exercise `compute_linear_stability` |

Placing model A in MUG would mean writing a new field set (ψ, U, λ), a new constraint, new
LCFS-restricted assembly, and a new eigen driver anyway. It would then have to import K and
M_σ back from TokaMaker. The only thing MUG would add is its time-stepping, which an
eigenproblem does not need.

A general MUG eigen capability (assembling M and L separately in `xmhd_2d`, then ARPACK) would
be a separate project with wider value: resistive and viscous n=0 spectra of the full model.
It is not a route to model A.

## 3. Proposed module and API

### Fortran: `src/physics/grad_shaf_rmhd.F90`, `MODULE oft_gs_rmhd`

Unknown vector x = (δψ, U, λ). Each block lives on the full `lag_rep` space, built with
`create_vector` from three copies of `lag_rep%linkage`/`lag_rep%map`, following the
`stitch_tmp`/`map_tmp` pattern in `setup_mugtok_td`. U and λ DOFs outside the plasma set get
identity rows in A and zero rows in M, so they decouple. That avoids sub-maps and keeps the
standard vector and plot machinery.

```
SUBROUTINE eig_gs_rmhd(eq_in,neigs,eigs,eig_vecs,omega,include_bounds,rho_floor)
  !< eigs(2,neigs) complex growth rates; eig_vecs(3*np,neigs) packed (dpsi,U,lambda), complex pairs as (Re,Im) columns
```

Steps:
1. `CALL eig_mfop%setup(eq_in)`, then `build_linearized(eig_mfop,K_mat,Ms_mat,psi,0.d0,include_bounds,0.d0)`.
   This gives K and M_σ. Ignore `eta_plasma`: the plasma is ideal here, so warn if one is set.
2. **Plasma DOF set.** A cell is in P if it is in region 1 and `gs_plasma_cell_quad` returns
   nq > 0 (with the point test, any quadrature point passing `gs_test_bounds` and ψ > ψ_LCFS).
   Plasma DOFs are the DOFs of those cells. Pin one U DOF (the one nearest `o_point`) to fix
   the U = const gauge.
3. **Assemble B, C, M_U** in one cell loop over P with `gs_plasma_cell_quad` points: the same
   loop skeleton as the cut-cell branch of `build_linearized`. ψ0 gradients come from
   `pol_vals`, and ρ(ψ̂) from the shared density helper (§5).
   - B_ij = ∫_P φ_i φ_j / R dA
   - C_ij = ∫_P φ_i [ψ0, φ_j] dA, where [a,b] = ∂_Z a ∂_R b − ∂_R a ∂_Z b
   - M_U,ij = μ0 ∫_P ρ R³ ∇φ_i·∇φ_j dA
4. **Block matrix.** Write the system as A x = −γ M x with

   ```
   A = [ K    0    -Bᵀ ]      M = [ M_σ  0    0 ]
       [ 0    0    -Cᵀ ]          [ 0    M_U  0 ]
       [ 0    C     0  ]          [ B    0    0 ]
   ```

   Build the 3×3 block graph: (1,1) is K's own graph (`kr`/`lc` from the native matrix,
   which already carries the free-boundary dense and bounds full-column additions), and the
   other blocks use `lag_rep%kee`/`lee`. Create it with `create_matrix(graphs,...)`.
   **Copy K and M_σ CSR entries into block (1,1)** with `add_values(...,iblock=1,jblock=1)`.
   This leaves `build_linearized` untouched, which matters because the parent session is
   editing it.
5. **Shift-invert.** Use `oft_lusolver` on A + σM. This is a saddle-type matrix with a zero
   (λ,λ) block, so it needs a pivoting LU (§4). Then use `oft_iram_eigsolver` with mode 1 on
   `eig_wrapper` (rhs = M, lhs_inv = LU). M is singular in the λ rows, so those eigenvalues
   are infinite and map to μ = 0, which is harmless with `which='LM'`. Apply one purification
   step (x ← OP·x) to the returned vectors.
6. **Convert eigenvalues as complex numbers:** γ = σ − 1/μ. Stable Alfvénic modes are
   γ ≈ ±iω, so complex output is needed, not optional.

### C wrapper and Python

- A new `tokamaker_eig_rmhd` in `src/python/wrappers/tokamaker_f.F90` (same checks as
  `tokamaker_eig_td`: mirror limiter, no V-coils, ARPACK), plus its `_interface.py` binding.
- In Python, `TokaMaker_equilibrium.compute_linear_stability(omega, nmodes, include_bounds, pm, damping_scale, inertia=None, density=None, ion_mass=...)`:
  - `inertia=None`: the current massless model.
  - `inertia='normal'`: model B (parent session).
  - `inertia='incompressible'`: model A.
  - It returns complex γ. Eigenvectors return the δψ block by default, with U (and λ)
    optional. U is useful for plotting the flow pattern.

## 4. Reused infrastructure

| Piece | Where | Use |
|---|---|---|
| K, M_σ (walls, free boundary, non-axisymmetric regions, bounds terms, LCFS cut-cell term) | `oft_gs_td::build_linearized` | Unchanged; copied into block (1,1) |
| Plasma test and cut-cell quadrature | `oft_gs::gs_test_bounds`, `gs_plasma_rule_setup`, `gs_plasma_cell_quad` | B, C, M_U assembly and the plasma DOF set (the `mugtok_td::add_f_terms` F0 integral is a compact example) |
| Block vectors/graphs/matrices | `create_vector(stitch,map)`, `create_matrix(graphs,...)`, `graph_add_dense_blocks`, `add_values(iblock,jblock)` | As in `setup_mugtok_td` (8-block augmented Jacobian) and TokaMaker's coil-augmented `aug_vec` |
| Shift-invert wrapper | `oft_gs_td::eig_wrapper`/`apply_wrap` | Reused as is (make it PUBLIC) |
| ARPACK | `oft_arpack::oft_iram_eigsolver` (`dnaupd`/`dneupd`; returns `eig_val(2,:)` = Re/Im) | Mode 1 on the wrapper |
| Density | `gs_equil%ni` flux function (from `set_kinetic_profiles`) | ρ = m_i·n_i(ψ̂), shared with model B |

**LU backends and the zero diagonal block** (`DEF_LU_PACK` priority: mkl > strumpack > umfpack > mumps > super > superd):

- **Safe:** `umfpack` (threshold partial pivoting), `super` (SuperLU `dgssv`;
  `set_default_options` gives `DiagPivotThresh = 1.0`, i.e. partial pivoting) and `mumps`
  (threshold pivoting).
- **Risky:** `mkl` (PARDISO static pivoting with perturbation plus weighted matching, which
  needs `iparm(13)` matching on and iterative refinement), `superd` (static pivoting, only as
  good as MC64 with `row_perm=.TRUE.`) and `strumpack` (pivots only within fronts, plus MC64).

Recommendation: default to `umfpack`, then `super`, for this solve, independent of
`DEF_LU_PACK`. Check the LU residual ‖(A+σM)y − b‖ once after factorization and abort with a
clear message if it is large.

## 5. Shared with the parent's model B (quadratic EVP in `grad_shaf_td.F90`)

Agree these with the parent session before either lands:

1. **Density input.** Use one helper, e.g. `gs_mass_density(eq, psi, ion_mass, rho_floor) RESULT(rho)`
   in `oft_gs_td`. It returns ρ = m_i·n_i(ψ̂) from `gs_equil%ni`, or a uniform value if no
   profile is set, floored at `rho_floor` near the LCFS. Model B evaluates it with 1/|∇ψ0|²
   and model A with R³|∇φ|².
2. **Complex eigenvalue API.** The current code is real-only:
   - `eig_gs_td` inverts component-wise (`eigs(:,i)=1/eig_val(:,j)+omega`), which is wrong
     for complex μ.
   - `tokamaker_eig_td` negates both parts, with a comment that the imaginary part "should be
     zero".
   - Python returns only `eig_vals[:,0]`.

   Both inertia models produce ±iω pairs, so fix this once in a shared post-processing routine
   (complex γ = σ − 1/μ, sorted by Re γ, eigenvector pairs handled) and use it from both
   drivers.
3. **Python signature.** The same `compute_linear_stability(..., inertia=, density=, ion_mass=)`
   for both models, so users can switch models without other changes.
4. **Validation cases.** The ITER test equilibrium and the rigid-shift mass ratio. Model B
   sees 0.42 of the mass; model A must see exactly 1.0, since U = V ln R gives
   M_U = μ0∫ρR dA, the true mass over 2π.

Because the parent session is modifying `grad_shaf_td.F90` now, model A should **land after
model B** and live in its own file. Then the only touch points are `PUBLIC` exports
(`eig_wrapper`, the density helper, the complex post-processing) and a one-line CMake addition
(`grad_shaf_rmhd.F90` after `grad_shaf_td.F90` in `src/physics/CMakeLists.txt`).

## 6. Risks

1. **Which K, and is it symmetric.** Discrete energy conservation needs K symmetric, and the
   ideal model wants a specific closure.
   - In the ideal model, ψ is frozen into the fluid and p and F are carried per element, so
     the right K uses profiles in **absolute** ψ (no axis or limiter bound columns). It must
     still include the **LCFS motion term** with δψ_LCFS = 0 (vertex columns only).
   - Today `build_linearized` offers either `include_bounds=.TRUE.`, which adds non-symmetric
     full columns for the limiter and axis, or `.FALSE.`, which drops the LCFS term entirely
     (see the comment on X-points).
   - The free-boundary Green's block (`set_bcmat`) is not exactly symmetric either.

   Plan: start with `include_bounds=.FALSE.` on equilibria with J_φ → 0 at the LCFS, where
   the missing term vanishes. Then add a "frozen" variant of the LCFS term (vertex columns, no
   limiter column) in a second step coordinated with the parent. Report the asymmetry
   ‖K − Kᵀ‖/‖K‖ in `pm` output.
2. **X-point.** With the boundary label frozen, the LCFS term contains 1/|∇ψ| at the X-point.
   This is genuine ideal n=0 physics, not a bug, but it makes diverted cases mesh-sensitive.
   Expect to need refinement studies, and possibly a small cut-off near X-points.
3. **Cut cells.** DOFs whose support barely touches P give near-empty rows in B, C and M_U, so
   the λ rows become ill-conditioned. Mitigations, in order:
   - drop DOFs whose P-support area is below a fraction (~1e-3) of their full support;
   - add a small ghost-penalty-like ε·(full-support mass) to M_U and to the λ diagonal for
     edge DOFs;
   - fall back to the point-test rule.
4. **Discrete continuum and null family.** U = f(ψ0) gives γ = 0 only in the continuous
   limit. Discretely this becomes a dense cluster of small |γ| that can pollute the spectrum,
   including spurious small positive γ. Mitigations: choose σ near the physical growth rate,
   report ARPACK residuals, and check mesh convergence of the reported modes.
5. **Density at the edge.** ρ → 0 at the LCFS makes M_U singular there. Floor it, and report
   sensitivity to the floor.
6. **Model gap.** As ρ → 0, model A becomes an *ideal-constrained* massless model, not
   TokaMaker's current one: plasma δψ is slaved to U, rather than diffusing with `eta_plasma`
   or following fixed-normalized-profile closure. Results agree with today's model only where
   the mode is wall-limited and close to rigid. That is a validation target, not a bug.
7. **Cost.** The system is three times the size of today's with saddle fill-in. For TokaMaker
   meshes (~1e4–1e5 DOFs) a direct LU is still cheap.
8. **Coils.** Like today, coil currents are not perturbed (δI = 0) and V-coils are rejected.
   This is consistent across all three models.

## 7. Validation plan

1. **Operator unit checks** (Fortran test program under `src/tests/physics/`):
   - Rigid shift: U = ln R gives v = Ẑ.
   - Check C·U against −B·δψ for δψ = −∂_Z ψ0 on interior plasma DOFs.
   - M_U(ln R, ln R) = μ0∫_P ρR dA to quadrature accuracy.
   - With mass applied, M_U(1, ·) = 0 (the gauge).
2. **Spectral structure:** fixed boundary, `include_bounds=.FALSE.`, M_σ = 0. γ² should be
   real (γ purely real or purely imaginary) to discretization and symmetry tolerance.
3. **Analytic benchmark:** a uniform-current elliptic plasma (Solov'ev) with a resistive wall.
   Use the Haney & Freidberg-type n=0 vertical-instability growth rate with inertia and wall
   time, checking the regime from γτ_w ≫ 1 (Alfvénic) to γτ_w ~ 1. Verify the exact
   reference formula before use.
4. **Limits against the existing model:**
   - In the wall-time-dominated regime, model A, model B and today's massless model should
     agree on the vertical mode to a few percent on the ITER test equilibrium.
   - As wall conductivity grows or the wall moves away, model A's γ should fall below model
     B's by about √0.42 (≈ 0.65), matching the 1.5x overestimate seen in the parent session.
5. **Nonlinear cross-check with `MUGToksim`** on the same equilibrium, uniform density,
   low ν/η.
   - The rigid shift satisfies both ∇·v = 0 and ∇·(v/R²) = 0, so the early VDE growth rate
     should match model A's to within MUG's dissipation and SOL-mass differences.
   - This is the main use of 2D MUG here. Note that `mugtok_td` itself has no regression
     tests yet.
6. **Convergence:** order-2 and order-3 Lagrange, two mesh refinements, and cut cells against
   the point test. Run the limited case (LTX test equilibrium) and the diverted case (ITER)
   separately because of risk 2.
7. **Regression test:** `src/tests/physics/TokaMaker/test_TokaMaker_ITER.py`-style pytest with
   the γ of the leading mode and the rigid-shift mass, run through the Python API.

## 8. Effort estimate

| Phase | Content | Estimate |
|---|---|---|
| 0 (shared, parent session) | Complex eigenvalue post-processing, density helper, Python `inertia=` plumbing | 1–2 days |
| 1 | `oft_gs_rmhd`: plasma DOF set, B/C/M_U assembly with cut-cell quadrature, block matrix from K/M_σ copy, gauge pin, pivoting LU, ARPACK driver, operator unit checks | 4–6 days |
| 2 | C wrapper, Python, docs (Doxygen and a short note in the TokaMaker docs), pytest regression | 2–3 days |
| 3 (research risk) | "Frozen" LCFS term in K, X-point behavior, Solov'ev/Haney–Freidberg benchmark, MUGToksim cross-check | 3–6 days |

**Total: about 2–3 weeks.** Phases 1 and 2 give a working, tested model on limited and
low-edge-current equilibria. Phase 3 is what makes diverted, finite-edge-current cases
trustworthy.

## 9. Open questions for review

1. Do you agree to place model A in TokaMaker (`oft_gs_rmhd`) rather than MUG, with MUG kept
   as the nonlinear cross-check?
2. For the ideal model, should K use absolute-ψ ("frozen") profiles as argued in risk 1, or
   keep `include_bounds` as a user choice? The answer decides whether `build_linearized` needs
   a third mode.
3. Density source: is `gs_equil%ni` × ion mass, with a uniform fallback, acceptable for both
   inertia models?
4. Is it acceptable for model A to land after model B, sharing its complex-eigenvalue API?
