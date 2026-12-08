# Handoff: MUG cylindrical tearing-mode example (`src/examples/MUG/Cyl_tearing`)

This folder is a work log for continuing this example on another machine. **Delete it before opening a PR.**
It holds the findings so far, the debugging tools, and the mesh journals. The example itself lives in
`src/examples/MUG/Cyl_tearing/`, which also holds the doc page source, `MUG_cyl_tearing.F90`.

## Goal for the next machine

The direct LU preconditioner (SuperLU-DIST) caps the mesh size today. The 48×48 mesh with nz=3 already needs 75 GB.
The time step was chosen as dt = 20 τ_A, set by the slow growth rate (γτ_A ≈ 2.3e-3).
That is many orders of magnitude above the fast-wave CFL limit, so iterative preconditioners have not worked.

1. **Smaller time steps** (for example 5, 2, 1 and 0.5 τ_A), so that lower-memory preconditioners converge.
   Candidates are additive Schwarz with overlap ≥ 1, block Jacobi with ILU or LU blocks, and h-multigrid.
   Halving dt from 20 τ_A changes γ by less than 0.1%, so accuracy is not the constraint.
   The trade is more steps against cheaper steps.
2. **Larger meshes**, made possible by (1). Two parts:
   - **More poloidal (azimuthal) resolution.** The mesh-scale flow noise is set by n_θ (see below).
     Try n_θ = 64, 96 and 128.
   - **Uniform interior resolution.** Replace the small unstructured core (r < 0.08) plus the radial packing at r_s
     with a roughly uniform cross-section in the interior, so the cells are close to isotropic.
     Today Δr ≈ 0.005 at r_s while rΔθ ≈ 0.05 (n_θ = 48), an aspect ratio of about 10.
     That anisotropy also hurts iterative preconditioners.

The growth rate matters less than getting a **smoother perturbed mode structure**: δV without m = n_θ ± 1 sidebands,
comparable to Sovinec et al. (2004), Fig. 4.

## Current state of the example (committed on this branch)

- **Physics:** Bickerton pinch, λ0a = 3, a = 1, R0 = 5/9 (L = 2πR0 = 3.4907 m), r_s = 0.3859, S = 1e5,
  Pm = 1e-3 (η = 15.423, ν = 1.5423e-2 m²/s). The run is pressureless (no density or temperature advance), with
  τ_A = 6.4836e-7 s and dt = 1.3e-5 s = 20 τ_A. Theory gives Δ'a = 6.722 and CGJ γτ_A = 2.778e-3; NIMROD gives about 2.3e-3.
- **Viscosity:** `visc_type='kin'` (ν∇²V), matching the paper. `iso` gives the same γ to 4 digits.
  Keep viscosity isotropic or `kin`; do not add `nu_par` (the user's decision).
- **Mesh:** `MUG-cyl_tearing.h5` from `cyl_tearing.jou`: n_θ = 32, nr_core = 2, nr_in = 12, nr_out = 9,
  nr_edge = 9, nz = 2 (half length, reflected), bias_in = 2.0, bias_out = -1.6, hex27.
  The mapping is quadratic with `cyl_mesh=T` and `cyl_rmin=0.07`. See `mesh/mesh_32x32.png`.
- **Fields:** FE order 2; no multigrid (`minlev=3`, `nlevels=2`).
- **Solver:** native GMRES (`lin_tol=1e-9`) preconditioned by a distributed SuperLU-DIST LU (`oft_in.xml`).
  It is factored once (`xmhd_prefreq=1000`) and takes 1 iteration per step. 150 steps.
- **Doc figures:** `src/docs/images/MUG_cyl_tearing_ex-{Growth,Mode}.png` come from the 32×32 nz=2 `iso` run.
  It gave γτ_A = 2.25e-3, used about 30 GB on 2 ranks, and took about 35 min.
  Regenerate them with `kin` and with fixed probes (see "Known issues") once a final mesh is chosen.
- **Doc text:** says the mesh-scale V_z variations come from J0 not being parallel to B0 (no restoring force at β = 0),
  and that they decrease with azimuthal resolution.

## Results so far

All runs use order 2 unless noted, 150 steps at dt = 20 τ_A, and SuperLU-DIST LU.

| Run | γτ_A | V∥ energy fraction | ring m=1 share of V_z | sideband/m1 at r=0.42 (V_r / V_θ / V_z) | cost |
|---|---|---|---|---|---|
| 32×32, nz2, `iso` (doc figures) | 2.2519e-3 | 0.68 | 0.36 | 3.75 / 0.70 / 0.98 | ~30 GB, 2 ranks |
| 32×32, nz3, `iso` | 2.3158e-3 | | | | |
| 48×48, nz2, `kin`, NOROWPERM | 2.2527e-3 | 0.39 | 0.74 | 1.50 / 0.30 / 0.43 | 69 GB, 19 min, 6 ranks |
| 48×48, nz3, `kin`, FP64, NOROWPERM | 2.3158e-3 | 0.38 | 0.73 | 1.47 / 0.31 / 0.43 | 75 GB (12.6 GB/rank), 37 min, 6 ranks; factorization ~523 s, 8.8 s/step |
| 32×32 (merged nz=1), `kin`, order 2 | 1.30e-3 | | | 8.2 / 1.28 / 1.77 | |
| 32×32 (merged nz=1), `kin`, **order 3** | 6.6e-3 (spurious) | | | | 65 GB, 13 min |

Notes:
- **γ depends on nz only.** It does not depend on the cross-section (32 vs 48) or on the viscosity form.
  nz=1 is too coarse along z.
- **Order 3 with nz=1** shows a spurious instability confined to the core (r < 0.1): KE fraction 0.9998.
  The order-2 control run on the same mesh is clean, so the instability is specific to order 3, possibly a
  core-cell or mapping issue.
- **The sideband ratio** is the amplitude of the largest m ≥ 2 harmonic divided by the m=1 amplitude, on the 180-point ring
  at r = 0.42 (`tools/sideband.py`). Going from n_θ = 32 to 48 cut it by about 2.5×.
  The dominant sidebands sit at m = n_θ ± 1.

## Diagnosis of the noisy velocity

- B is clean; the noise is in V.
- **Cause:** element-periodic equilibrium error. B0 is L2-projected and J0 = ∇×B0_h, so J0 is not exactly parallel to B0.
  The resulting J0×B0 residual repeats with the element period in θ.
- **Why V responds so strongly:** at β = 0 with Pm = 1e-3 the flow is weakly constrained, and the mode grows slowly.
  So this residual drives flow at m = n_θ ± 1, which beats with the n = 1 perturbation.
  Most of it is parallel flow (the V∥ fraction column).
- **What helps:** more azimuthal resolution, and per Sovinec also higher order.
- **What does not help:** a smaller dt. Larger isotropic Pm (1e-2) lowers γ by 6% and does little for the noise.
- **`nu_par`:** it removes the noise, but it is excluded on purpose (see above).

## Known issues and to-dos

1. **`plot_mode.py` probe aliasing (fix this first).**
   - The polar probe grid in `MUG_cyl_tearing.F90` (`cyl_probe`, `nth = 8`) puts the probes on vertex spokes
     (θ = j·2π/8 is a multiple of the element angle).
   - So the m = n_θ ± 1 sidebands alias exactly into m = 1, and the V_r m = 1 profile in the current doc figure is
     mostly sideband. See `m1_alias_check_48z3.png`.
   - Fix: use about 180 angles in the polar grid, offset from the mesh nodes (for example a half-step offset), and
     project m = 1 from those.
   - The 180-point ring is fine.
2. **SuperLU-DIST row permutation.**
   - The 48×48 runs used `RowPerm = NOROWPERM`, hardwired in `superlu_dist_bridge.c` and `superlu_dist_s_bridge.c`.
     The patch is `superlu_dist_norowperm.patch`; it is **not** applied on this branch.
   - It reduces fill and memory, and GMRES absorbs the loss of accuracy (still about 1 iteration per step).
   - Upstream PR 508 adds a proper `row_perm` option. Use that if it has merged; otherwise apply the patch locally.
3. **32-bit SuperLU-DIST index overflow.**
   - Order 3 at 32×32 nz=2 fails in symbolic factorization with "Not enough memory to perform factorization"
     and then segfaults, on both 6 and 12 ranks. More ranks do not help.
   - The cause is that `XSDK_INDEX_SIZE` is not 64 in our build.
   - Large LU cases need a 64-bit-index SuperLU-DIST, plus checks of the OFT bridge `int_t` usage, or a different
     preconditioner (the main goal above).
4. **Additive Schwarz at dt = 20 τ_A fails.**
   - Setup: `oft_in_asm_ov0.xml` (native, `overlap_mode=cell`, `overlap=0`, LU sub-solves), 4 ranks, order 3.
   - GMRES stalled at a residual of 9.3277e-5 from iteration 20 on (`gmres_ninner=20` restarts). It used 59 GB and
     about 17 GB of swap.
   - Try again at smaller dt and overlap ≥ 1 on order 2 first. Also consider a larger `gmres_ninner`.
5. **FP32 LU (`<single_prec>T</single_prec>`).** At 48×48 nz3 it stayed on step 1 for more than 20 minutes, presumably
   because of many GMRES iterations. Not pursued.
6. **`cyl_mesh=T` is required.**
   - CUBIT hex27 places interior face and cell centre nodes at straight averages.
   - `native_add_quad` with `cyl_mesh=T` puts every edge, face and cell node on the exact polar map
     (scaled to the average vertex radius when that radius > `cyl_rmin`).
   - Checked with `tools/geomchk`: the interior map error is 1.75e-5 at 48 and 5.9e-5 at 32 (scales as Δθ³).
     Without `cyl_mesh=T`, or with grid_order=1, the error is about 2e-3. Minimum Jacobian ratio ≥ 0.61 (48) and 0.44 (32).
   - Hex `cell_is_curved` is always TRUE, so every cell gets the quadratic map.
   - `ho_curve_all` only matters when refining.
   - A uniform-interior mesh will need `cyl_rmin` adjusted, or the core handled differently.
7. **`multigrid_check_ho` hex sampling bug.** It is fixed on branch `claude/sad-sutherland-a2b1bf` (commits d1432205a and
   022b5f356; the second changes the hex sphere test mesh and the Marklin reference eigenvalues).
   That branch is not merged here. Bring it in if using h-MG with curved hexes.
8. **Semi-implicit (`xmhd_si`) on the stage3 SI branch underestimates γ by 20–35%.** Do not use it for this example.

## Suggested mesh direction

- **Today's cross-section** has three parts: a small "circle"-scheme core (r < 0.08), annuli packed toward r_s
  (bias 2.0 / -1.6), and a coarse edge.
- **Suggested replacement:** a roughly uniform interior instead.
  - Option A: an O-grid/butterfly, with a square-ish core block up to about r ≈ 0.3 and uniform annuli outward, with
    Δr ≈ rΔθ at r_s.
  - Option B: a paved/"circle" scheme over a larger core with uniform radial intervals.
- **Packing near r_s:** keep only mild packing, if any, once n_θ is large enough. Check γ against the nz=3 value
  (2.316e-3) to confirm the inner layer is still resolved.
- **Axial resolution:** keep nz ≥ 2 per half length (nz=3 changed γ by 3%), similar to the kink example.
- **Tooling:**
  - `mesh/build48.sh` builds a variant of `cyl_tearing.jou` (set `CUBIT`, `OFT_INSTALL`, `PYTHON`).
  - `mesh/rings.py` prints the radial spacing.
  - `tools/plot_mesh.py <mesh.h5> <out.png>` plots the z = 0 cross-section with the quadratic edges and the spacing.
  - On the original machine, Coreform Cubit 2024.8 had no license, so Cubit 16.18 was used. It gives an identical mesh.
  - Sweeping with one z interval in Cubit gives a different, unstructured cross-section. `mesh/merge_layers.py`
    builds a one-layer mesh from the nz=2 file instead.

## Tools in this folder

| File | Purpose |
|---|---|
| `tools/run48.sh <dir> <nranks>` | Runs the time advance and then the plot pass in `<dir>`. Peak memory comes from `/usr/bin/time -l` (macOS; use `-v` on Linux). Set `MPIEXEC` and `MUG_EXE`. |
| `tools/compare.py <dirs>` | Prints γτ_A (last step and mid-run, from the escale-normalised energy), KE fraction, V∥ energy fraction on the polar grid, and the ring m=1 share of V_z. |
| `tools/sideband.py <dirs>` | Largest m ≥ 2 harmonic over m=1 on the probe ring, for V_r, V_θ and V_z. |
| `tools/plot_mesh.py` | Mesh cross-section plot (needs `ho_info` in the h5). |
| `tools/geomchk/` | Standalone mapping check: volume, ∫r²dV, wall-radius error, interior polar-map error, full-cell Jacobian. `build.sh` reuses the example's compile and link flags (set `OFT_BUILD`); `run.sh <mesh> <grid_order> <cyl_mesh>`. |
| `mesh/` | 48×48 nz2 and nz3 journals, `build48.sh`, `rings.py`, `merge_layers.py`, and mesh plots. |
| `oft_in_lu_fp64.xml`, `oft_in_asm_ov0.xml` | Preconditioner XML used for the 48×48 LU runs and for the stalled additive Schwarz run. |
| `superlu_dist_norowperm.patch` | Temporary NOROWPERM hardwire (see issue 2). |

**Run hygiene:**
- Each run directory needs `oft.in`, `oft_in.xml`, the mesh h5 and `tearing_eq.dat`.
- Before reusing a directory, delete the old `xMHD_*.rst` files. Use `find . -name 'xMHD_*.rst' -delete`, because a zsh glob
  with no match aborts the rest of the command.
- Set `OMP_NUM_THREADS=1` when using one MPI rank per core.
- Set `plot_run=T` for the post-processing pass, which writes the probes and the XDMF output.
