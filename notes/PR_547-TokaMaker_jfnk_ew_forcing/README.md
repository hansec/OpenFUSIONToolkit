# PR #547: Eisenstat-Walker linear tolerances for the TokaMaker static JFNK solve (evaluation)

- **PR:** [OpenFUSIONToolkit/OpenFUSIONToolkit#547](https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/547),
  "TokaMaker: Add static JFNK solve, iron regions, and driven spheromak and JET examples" (draft when this was written)
- **Head branch:** `claude/tokamaker-jfnk-static-iron` on the fork (`hansec/OpenFUSIONToolkit`), evaluated at `158f2dbbb`
- **Related:** #486 (added the forcing to `oft_nksolver`, merged as `42ea83b30`),
  [#546](https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/pull/546) (exposes it as MUG options, draft)
- **Date:** 2026-12-24
- **Status:** evaluation only. Nothing was adopted and #547 is unchanged.

## Summary

Eisenstat-Walker (EW) forcing sets the relative tolerance of each GMRES solve from the convergence of the Newton
iteration, instead of solving every linear system to a tight fixed tolerance. The question was whether it speeds up
`TokaMaker.solve_jfnk()`.

- **Without iron regions it helps.** About 35% fewer residual evaluations at similar accuracy, and about a third less
  wall time at the same `nl_tol`.
- **With iron regions it should not be used as is.** It stalls or fails in the JET iron-core example. A fixed relative
  GMRES tolerance of 1e-4 is safer there, but saves only about 10% of the time.
- **Time-dependent steps** (`step_td`) show no consistent gain.
- **#546 is not needed for this.** The forcing is already on `main` through #486 (`ew_forcing`, `ew_gamma`, `ew_alpha`,
  `ew_eta0` and `ew_eta_max` of `oft_nksolver`). TokaMaker does not turn it on.

## Method

`setup_gs_td` (`src/physics/grad_shaf_td.F90`) gives the GMRES solver an absolute tolerance (`lin_tol`) and leaves its
relative tolerance at 1e-14. A temporary environment-variable switch either turned on the EW forcing or set a fixed
relative tolerance, with counters for residual evaluations (including Jacobian products). It was not committed.

- Hardware and build: Apple M5 Max, macOS 27.2, GCC 16.2, OpenMP without MPI, 2 threads per run
- Tolerances are `lin_tol=1e-10`, `nl_tol=1e-9` unless noted (1e-13 and 1e-12 for the spheromak)
- Errors are the maximum relative difference in psi from a solve with tighter tolerances
- Several runs shared the machine, so times are less reliable than evaluation counts. Compare times only within a table row.
- "EW" settings are written as (gamma, alpha, eta0, eta_max). `main` defaults are (0.9, 1.5, 0.5, 0.8). #546 uses eta0 = 0.1.

## Results without iron

Geometric means relative to the present solver for ten cases, all at the same `nl_tol`: ITER with shape, `Dflux`,
`estore`, `R0`, fixed-coil `R0`+`Z0`, fixed-coil and soft targets (order 2), shape and `Dflux` targets (order 3), and
the driven spheromak above resonance.

| Setting | GMRES iterations | Residual evaluations | Wall time | Slowest case (time) |
|---|---|---|---|---|
| Fixed 1e-1 | 0.57 | 0.76 | 0.78 | 1.07 |
| Fixed 1e-2 | 0.53 | 0.63 | 0.69 | 1.00 |
| Fixed 1e-3 | 0.55 | 0.63 | 0.71 | 1.03 |
| Fixed 1e-4 | 0.63 | 0.69 | 0.74 | 0.89 |
| EW, `main` defaults | 0.50 | 0.66 | 0.73 | 0.95 |
| EW, #546 defaults | 0.52 | 0.66 | 0.72 | 0.95 |
| EW (0.9, 2, 0.1, 0.8) | 0.48 | 0.59 | 0.67 | 0.86 |
| EW (0.9, 2, 0.01, 0.1) | 0.48 | 0.57 | 0.66 | 0.81 |

The fixed 1e-4 row is from a separate batch, relative to the present solver in that batch.

**Similar accuracy.** The present solver ends further below `nl_tol` than EW does (final residuals of about 7e-11 and
5e-10 to 6e-10 in the ITER runs that were inspected), so the table slightly favors EW. With `nl_tol` 10 times
smaller for EW, the seven order 2 ITER cases still need about 35% fewer evaluations:

| Case | Present, `nl_tol=1e-9` | Error | EW (0.9, 2, 0.1, 0.8), `nl_tol=1e-10` | Error |
|---|---|---|---|---|
| Shape targets | 100 | 4.9e-10 | 62 | 2.5e-11 |
| `Dflux` | 157 | 1.2e-10 | 82 | 7.9e-11 |
| `estore` | 96 | 3.6e-10 | 56 | 1.8e-10 |
| `R0` | 90 | 4.6e-11 | 54 | 1.1e-10 |
| `R0`+`Z0`, fixed coils | 71 | 3.8e-12 | 61 | 4.8e-12 |
| Fixed coils, lower `Ip` | 68 | 1.4e-10 | 52 | 3.8e-12 |
| Soft targets | 61 | 2.8e-12 | 39 | 2.4e-12 |

**Robustness.** From 27 initial guesses (`init_psi` with varied position, size and elongation), the number that converged was:

| Targets | Present | EW, `main` | EW, #546 | EW (0.9, 2, 0.1, 0.8) | EW (0.9, 2, 0.01, 0.1) |
|---|---|---|---|---|---|
| Shape | 25 | 25 | 25 | 25 | 25 |
| `Dflux` | 22 | 22 | 23 | 23 | 21 |

**`pre_plasma=True`.** Four of these cases were repeated with plasma terms in the preconditioner. The relative gain
is similar or larger, but the solves are still slower than with `pre_plasma=False`.

## Results with iron

Times are for the Newton solve only, after one shared `solve_iron` warm-up.

JET (setup of `JET_baseline_ex`):

| Setting | Newton | GMRES | Evaluations | Time [s] | Result |
|---|---|---|---|---|---|
| Present | 6 | 317 | 419 | 39 | converged |
| Fixed 1e-6 | 6 | 231 | 329 | 37 | converged |
| Fixed 1e-4 | 6 | 156 | 251 | 36 | converged |
| Fixed 1e-3 | 8 | 138 | 259 | 47 | converged |
| Fixed 1e-2 | 27 | 429 | 914 | 114 | converged on the third attempt |
| EW (0.9, 2, 1e-4, 1e-3) | 7 | 150 | 258 | 42 | converged |
| EW (0.9, 2, 1e-3, 1e-2) | 10 | 144 | 296 | 58 | converged |
| EW (0.9, 2, 0.01, 0.1), run 1 | 18 | 229 | 512 | 74 | converged |
| EW (0.9, 2, 0.01, 0.1), run 2 | 63 | 925 | 2117 | 393 | failed after all attempts |
| EW, `main` defaults | - | - | - | > 420 | stopped during the fourth and last attempt |
| EW, #546 defaults | - | - | - | > 420 | stopped during the fourth and last attempt |
| EW (0.9, 2, 0.1, 0.8) | - | - | - | > 420 | stopped during the fourth and last attempt |

"Attempts" are the time-step halvings in `step_gs_td`; the counts are totals over all attempts. The 1e-2 row and
EW run 1 are from a separate batch with a different load, where the present solver took 56 s.

ITER with an iron core in the central solenoid: all settings converged. EW needed 13-26% fewer evaluations with
eta0 <= 0.1, but the time was between 5% shorter and 26% longer because of extra Newton iterations.

Two things limit the gain with iron:

- Each Newton iteration rebuilds the vacuum operator and coil fluxes once per iron region (`static_iron_rebase`), which
  dominates the time. Fewer GMRES iterations save little, and one extra Newton iteration costs more than they save.
- In JET a small linear residual does not imply an accurate step. For the first Newton step, the norm of the update
  was about 44 when solved to 1e-2 and 30 when converged. This is probably poor conditioning from the saturated iron,
  but that was not studied further.

## Time-dependent solver

Ten `step_td` steps of ITER after a 2% change of one coil current (`lin_tol=1e-13`, `nl_tol=1e-11`). EW reduced GMRES
iterations by 20-32% but added Newton iterations (12 to 21-32 for a step of 1 ms, 21 to 31-51 for 10 ms). The time
changed by between -12% and +27%. Only this case was tried.

## If this is picked up again

Suggested change, limited to static solves in `setup_gs_td`:

- Without iron: `ew_forcing=.TRUE.` with `ew_gamma=0.9`, `ew_alpha=2.0`, `ew_eta0=0.1`, `ew_eta_max=0.8`
- With iron: keep fixed tolerances and set the GMRES `rtol` to 1e-4

Existing tests in `test_TokaMaker_ITER.py` that then need changes (run with these settings on):

- `test_ITER_jfnk` (both cases) and `test_ITER_jfnk_iron`: the JFNK solves converge, but the `solve()` check with fixed
  coils that follows drifts vertically and loses the plasma, as it starts slightly further from the solution. They pass
  with `solve_jfnk(1.E-12,1.E-11)`.
- `test_ITER_jfnk_targets[R0Z0_fixed]`: 9 Newton iterations, the limit is 8
- `test_ITER_jfnk_failure[dflux_low]`: still fails as intended, but the error reports singular target equations instead of
  the `Dflux` target

Open items:

- `lin_tol` has little effect with EW, as the forcing sets the absolute GMRES tolerance to zero. The `solve_jfnk()`
  documentation would need to say so.
- Always re-run `JET_baseline_ex` after changing the linear tolerances. The ITER iron test does not show the problem.
- A better preconditioner or residual scaling for iron may be needed before inexact Newton steps can work there.
- Reducing the cost of `static_iron_rebase` would help iron cases more than looser linear tolerances.
