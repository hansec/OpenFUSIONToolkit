# Handoff: NCSX heating to equilibrium with MUG

This folder is a working note for the next session. It is not part of the example; drop the
`handoff_ncsx/` commit before this branch becomes a pull request.

## Goal

Compute the **final (steady) state** of the NCSX heating example **as quickly as possible**, with
enough accuracy to describe the final equilibrium (temperature/pressure profile, flows, currents,
force balance). Target machine: a modest workstation (16 cores, 128 GB RAM).

The user's guidance:
- Use the new MUG features from PR 548 (and the PRs it stacks on: 544, 545, 546): the Block-Schur
  preconditioner, the semi-implicit operators (`xmhd_si`, `xmhd_si_sound`, `xmhd_si_full`) and
  Eisenstat-Walker forcing (`ew_forcing`).
- With the semi-implicit terms, the ion mass may be lowered toward reality (deuterium,
  `mu_ion=2`). Desirable, not required.
- A velocity drag term could be added to damp oscillations and help converge to the equilibrium.
- Other ways of reaching the fixed point (equilibrium) faster are at the session's discretion.
- Check both 3-D MUG implementations: the standard H(curl) + grad(H1) model (`xmhd`, used by the
  example now) and the Lagrange-only model (`xmhd_lag`), which may be beneficial here. See
  "Lagrange-only variant" below.

Standing preferences from the user (keep unless they say otherwise):
- Viscosity stays isotropic and kinematic (`visc_type='kin'`, `nu_visc=1.E3`). Do not add a
  parallel viscosity (`nu_par`) unasked.
- Ask before any larger change to solver code (small, clearly needed fixes are fine). Adding a drag
  term inside `xmhd.F90` (residual + Jacobian) counts as a larger change: propose it first.
- Commit locally; do not push or open a PR without permission.
- Stop after short tests and report before launching long runs, unless the user has approved them.

## Branch and code

- Branch `claude/mug-ncsx-heating-6076b6` on the user's fork (`hansec/OpenFUSIONToolkit`), rebased
  onto PR 548 (`stage5-pr8-xmhd-lag-schur`). Commits on top of PR 548:
  1. Marklin: Use a single field period with a Gmsh mesh in the NCSX example
  2. Marklin: Refine NCSX example mesh at sharp corners and use cubic elements
  3. MUG: Add NCSX heating example
  4. MUG: Use cell-based Schwarz preconditioner and 1 MW heating in NCSX example
  5. (this handoff note)
- Example: `src/examples/MUG/NCSX_heating/` (`MUG_ncsx_heat.F90`, `oft.in`, `oft_in.xml`). The
  mesh `NCSX_period.h5` is shared with `src/examples/Marklin/NCSX/` (copied by CMake).
- The example uses the mixed H(curl) + grad(H1) model (`xmhd`), not `xmhd_lag`.
- Heating: MUG has no volumetric source, so the example adds one through an `oft_xmhd_driver`
  (`heat_driver` in the example). Each step it adds `dt*S/temp_scale` to RHS block 7
  (temperature), with `S = (gamma-1) Q / ((1+f_Te) n e)` and the density from the start of the
  step. Wall rows are skipped when T is fixed there (`fixed_temp`, must match `tbc`).
- The driver can only modify the RHS (`v`) and initial guess (`u`) of the nonlinear solve; it
  cannot add Jacobian terms. A drag added there is explicit (`v_V -= dt*nu_d*V^n`), which is fine
  for `nu_d*dt` below about 1 but becomes unstable for large steps. An implicit drag needs a
  change to `xmhd.F90` (residual and Jacobian), so ask first.
- Nonlinear `xmhd_run` is Crank-Nicolson only (theta = 1/2). CN is not L-stable: at very large
  `dt` it barely damps the fastest modes. That matters for "big steps to steady state" strategies.

### Geometry and mesh

- One field period of NCSX (3 periods in the device), periodic by rotation about the **x-axis**
  from -60 to +60 degrees. Mesh coordinates are a cyclic permutation of device coordinates:
  `(x, y, z) = (Z, X, Y)`. Toroidal angle `phi = atan2(z, y)`.
- 18416 quadratic tets (`grid_order=2`), 4801 points; volume 0.9929 m^3; 116 periodic point pairs.
- Order 2: 2.04e5 B DOFs, 9.3e4 V, 3.1e4 n, 3.1e4 T.
- MPI requires `nlevels=2, nbase=1` in `mesh_options` (adds a distributed level without
  refinement); serial runs use `nlevels=1`.

### Physics settings (in `oft.in`)

| Item | Value | Note |
|---|---|---|
| Model | single-fluid MHD, no Hall, Te = Ti | `xmhd_hall=F` |
| Ion mass | `mu_ion=2000` (1000x deuterium) | user's choice for damping; lowering it is a goal |
| Viscosity | `nu_visc=1.E3` m^2/s, `visc_type='kin'` | isotropic, kinematic |
| Thermal diffusivity | `kappa_par=1.E3`, `kappa_perp=1.` m^2/s | chi in q = -n k chi grad T, so T diffuses at 2/3 of these |
| Resistivity | `eta=12` m^2/s at `eta_temp=10` eV, Spitzer-like T^-1.5 | |
| Density diffusion | `d_dens=1` m^2/s | |
| Heating | `p_heat=1.E6` W in the full device (333 kW per period, 3.36e5 W/m^3) | raised from 100 kW by the user |
| Initial state | vacuum field, 0.5 Wb toroidal flux (1.55 T RMS), n = 5e19, T = 10 eV, V = 0 | |
| BCs | `bbc='bc'`, `vbc='all'`, `nbc='n'`, `tbc='d'` (T = 10 eV at the wall) | |
| Ohmic, viscous heating | on | negligible so far |
| Tolerances | `lin_tol=1.E-12`, `nl_tol=1.E-11` (absolute, scaled units) | heating residual per 1 us step ~1e-7 at 1 MW |

Heating rate with no losses: d<T>/dt = 13970 eV/s at 1 MW.

## Results so far

### Initial field and checks

- Vacuum energy matches Marklin (9.5566 per Wb^2 at orders 2 and 3). RMS div B 0.077 T/m,
  normal jump error 6.3e-4; B continuous across the periodic faces (1e-7 T).
- Heating rate verified: with an insulated wall the temperature rises at the expected rate to 1e-5.
- MPI runs (4 ranks) reproduce the serial history to file precision.

### Preconditioner comparison (order 2, 4 MPI ranks x 1 thread, 100 kW, 10 steps)

| Preconditioner | its/step at 1 us | its/step at 10 us | s/step at 10 us | memory |
|---|---|---|---|---|
| block Jacobi by field (`nlocal=-1`), ILU, in GMRES(8) | 3-6 | 19-22 | 3.4-3.7 | 3 GB |
| cell Schwarz `overlap=0`, by field (`nlocal=-1`), ILU | 3-6 | 18-21 | 3.2-3.9 | 7 GB |
| **cell Schwarz `overlap=0`, B / V / n,T (`nlocal=-3`), LU** (current example) | 2-3 | 9-11 | 4.7 | 11 GB |
| cell Schwarz `overlap=0`, `nlocal=1`, LU (no GMRES wrapper) | 5-6 | 16 | 3.4 + 30 s per setup | 28 GB |
| cell Schwarz / block Jacobi with `nlocal=1`, ILU | 60-145 | - | 14-35 | - |

Lessons:
- ILU(0) on a block that couples all fields (`nlocal=1`) is very poor here; split by field.
- 32-bit UMFPACK cannot factor large coupled blocks ("Out of Memory", ~16 GB factor limit). Build
  with `-DOFT_UMFPACK_LONG=ON` for those, or keep blocks smaller.
- `xmhd_nparts` is per level and divided across MPI ranks: it must be >= the number of ranks
  (the example sets `4,4,4`; use e.g. `16,16,16` for 16 ranks). In serial it also keeps the LU
  blocks small enough for 32-bit UMFPACK.

### Long run at 1 MW (cell Schwarz `nlocal=-3` LU, dt = 10 us, 4 ranks), stopped at 17.4 ms

- One Newton iteration per step throughout; GMRES iterations fell from 12 to 5-6; 2.7-3.4 s/step.
- Volume-averaged T and the fraction of the heating that still goes into raising it:

| t [ms] | <T> [eV] | T max [eV] | d<T>/dt / heating | kinetic energy [J] |
|---|---|---|---|---|
| 1 | 21.3 | | 0.74 | 4.9e-6 |
| 5 | 54.7 | 84 | 0.50 | 5.5e-5 |
| 10 | 83.0 | 143 | 0.33 | 6.9e-5 |
| 15 | 102.2 | 186 | 0.23 | 1.0e-4 |
| 17 | 108 | 198 | 0.19 | 1.1e-4 |

- The heating fraction decays roughly exponentially with a time constant of about 13 ms, which
  extrapolates to <T> of about 140 eV at steady state (estimate only). Reaching it with the
  current approach would take ~50-70 ms of simulated time.
- Snapshot at 17 ms: T peaked in the core with smooth nested contours; two counter-rotating
  poloidal flow cells above and below the midplane, |V| up to ~2.5 m/s (steady since ~3 ms);
  density redistributed by about +-2%; current up to ~30 kA/m^2 with an up-down (dipole-like)
  pattern, consistent with pressure-driven (Pfirsch-Schlueter-like) currents. No instability seen;
  kinetic energy grows slowly with the pressure. Up-down symmetry holds at phi = 0 and 60 deg.
- beta is still small (~1% at 200 eV), so the field changes little (max dB 8e-4 T at 5 ms).

### First look at PR 548 options on this mesh (4 ranks, 1 MW, 3 steps, untuned)

| Setup | its/step | Newton its | s/step | s per 10 us simulated |
|---|---|---|---|---|
| current example (cell Schwarz LU), dt = 10 us | 21, 15, 14 | 2, 1, 1 | 14, 12, 6.7 | ~3-6 |
| `<pre type="block_schur">` defaults, dt = 10 us | 64, 44, 44 | 2, 1, 1 | 10, 8.4, 7.6 | ~8 |
| `block_schur` + `xmhd_si=1`, `xmhd_si_sound=1`, dt = 100 us | 84, 78, 72 | 2 | 20, 20, 16.5 | ~1.6-2 |

Both new options run on the revolved periodic mesh with MPI. Even untuned, Block-Schur with the
semi-implicit terms is 2-3x faster per unit of simulated time. Note the adaptive step trimmed dt
slightly (`ittarget=60` with 70-80 iterations): raise `ittarget` or set `dt_max` to hold dt.

## Lagrange-only variant (`xmhd_lag`)

The user asked for both implementations to be checked. `xmhd_lag` represents B with vector
Lagrange (nodal) elements plus parabolic divergence cleaning (`k_db`, floored at the local
resistivity in PR 548) instead of H(curl) + grad(H1). PR 548 ports Block-Schur, the semi-implicit
terms and EW forcing to it (default `b_pre` there is coupled block-Jacobi ILU, `nlocal=1`).
Possible benefits: fewer and simpler DOFs, cheaper operators, and the same multigrid/Schur
machinery for all fields.

What is needed:
- A second program, e.g. `MUG_ncsx_heat_lag.F90`, using module `xmhd_lag`. Templates:
  `src/examples/MUG/gyro_gravitational/MUG_gyro_grav_lag.F90` (Lagrange example) and
  `src/tests/physics/MUG/test_MUG_revolved_lag.F90` (revolved periodic mesh with `xmhd_lag`).
- Initial B: compute the vacuum field with `taylor_vacuum` as now (H(curl) spaces), then project it
  onto the vector Lagrange space. Check the projected field energy against 9.5566 per Wb^2, and its
  divergence, before running.
- Heating driver: `xmhd_lag` defines its own `oft_xmhd_driver`; check its field ordering for the
  temperature block (it is block 7 in `xmhd`) and the scaling variables before porting
  `heat_driver`.
- Known caveat: nodal B with grad-div cleaning converges to the wrong field at re-entrant boundary
  edges (interior angle > 180 deg) for any constant `k_db` (Costabel & Dauge 2002); `xmhd` is
  unaffected. The NCSX boundary is smooth, and its sharp corners (bean tips) appear convex, so this
  should not apply, but verify it: compare the projected-then-relaxed field (e.g. a short run with
  no heating) and the final state against the `xmhd` results, especially near those corners.
- Compare `xmhd` and `xmhd_lag` on: time to solution per simulated ms, linear/Newton iterations with
  `block_schur` + semi-implicit terms, memory, div B, and the final state (<T>, T max, flows,
  currents).

## Suggested plan

1. **Build and baseline on the workstation.** Configure with MPI (and `OFT_UMFPACK_LONG=ON` if large
   LU blocks are used). Reproduce the 3-step runs above, then pick the rank/thread split
   (e.g. 8-16 ranks; set `xmhd_nparts` >= ranks). Record its/step and s/step.
2. **Large time steps.** With `block_schur` + `xmhd_si`/`xmhd_si_sound` (try `xmhd_si_full`), scan
   dt (1e-4, 3e-4, 1e-3 s) for ~10 steps each. Tune: `sv_scale` (try < 1, since strong viscous and
   parallel-conduction damping weakens wave coupling), sub-block solvers (`b_pre`, `v_pre`,
   `s_pre`; e.g. cell Schwarz LU per block), `ew_forcing=T`, `ittarget`/`dt_max`. Watch Newton
   iteration counts and the T-equation stiffness (parallel conduction, `s_pre`).
3. **Lower the ion mass.** Try `mu_ion` = 200, 20, 2 with the semi-implicit settings. Check whether
   the flows and oscillations stay controlled with `nu_visc=1.E3`, and whether the final state
   depends on the mass (it should not at steady state, apart from flows).
4. **Damping / drag.** If oscillations slow convergence at low mass: first try an explicit drag in
   the driver (check `nu_d*dt` stability), then propose an implicit `xmhd` drag option to the user.
5. **Fixed-point acceleration** (session's discretion), for example:
   - Extrapolate the exponential approach of the T profile (Aitken/Richardson on successive
     restart files) and restart from the extrapolated state.
   - Solve the steady anisotropic heat equation with B frozen (heating = conduction), then start the
     MHD run from that T. The field barely changes at this beta, so the MHD run should only need to
     relax flows and currents.
   - Continuation: converge on a coarser setup (order 1, or larger dt) first, then refine.
   - Reduce the stiffness that sets the 13 ms time scale only if the final state is unaffected
     (it is set by kappa_perp and the wall).
6. **Compare `xmhd` and `xmhd_lag`** as described above, and continue with whichever reaches the
   final state faster with acceptable accuracy (ideally confirming the final state with both).
7. **Define "converged".** For example d<T>/dt below 1% of the heating rate, kinetic energy and
   max|V| flat, and a small force-balance residual (J x B - grad p compared to grad p). Report the
   final T/p profiles, beta, flows, currents and how the field and flux surfaces changed.
8. **Accuracy.** Check the final state against order 3 (or a refined mesh) and a smaller dt, at least
   for global quantities (<T>, T max, beta, KE).

## Practical notes

- Run commands: `mpiexec -n 4 ./MUG_ncsx_heat oft.in oft_in.xml` (set `OMP_NUM_THREADS=1` for pure
  MPI). Inputs read `NCSX_period.h5` from the run folder.
- Restart: `rst_ind=<step>` restarts from `xMHD_<step>.rst`. Restart files are 2.9 MB at order 2.
- History: `xmhd.hist` (read with `OpenFUSIONToolkit.io.histfile`); `ti` is the volume-averaged
  ion temperature [eV], `ven` the kinetic energy [J] of one period. Values are single precision.
- Plots: rerun with `plot_run=T` (set `rst_start`, `rst_end` in `xmhd_plot_options`); a serial
  build can post-process restart files from MPI runs (set `nlevels=1`). The plotted `J` is curl B
  (mu0 J in T/m).
- `handoff_ncsx/ncsx_render.py <run dir> <output dir>` makes cross-sections (T, |V| with poloidal
  flow arrows, n/n0-1, |J|) at phi = 0, 30, 60 deg, a 3-D view of T in all three periods
  (pyvista, off-screen), and time histories. It needs `OpenFUSIONToolkit`, pyvista and matplotlib;
  edit the `sys.path` line and the 1 MW constants at the top for other runs.
- Memory: 4 ranks with full LU per rank (`nlocal=1`) used 28 GB; the `nlocal=-3` LU setup 11 GB;
  serial with `xmhd_nparts=4` and `nlocal=-3` LU 9.3 GB.
