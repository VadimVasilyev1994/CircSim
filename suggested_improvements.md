# CircSim — port notes and suggestions

Built from `Relogio_model.R` and `Relogio_simulate.R`. The original logic is
preserved; the changes below were the ones you approved.

## Fixes applied

1. **`relogio_ode()` omega-scaling bug.**
   The original built parameters at `omega = 500` (so `k_t1 = 1500`,
   `V_1max = 500`, ...) but divided the state down to concentration scale
   (`~1.5`). The Hill terms then evaluated `(1.5/1500)^5 ≈ 0`, so the ODE did
   not sit on the limit cycle. Fixed by scaling state and parameters with the
   same `omega` (default now `omega = 1`, concentration units). Verified: the
   propensities are scale-invariant to machine precision and the ODE free-runs
   with a ~25.3 h period (the old config blew Per up to ~1750 instead of ~1.8).
   This is pinned by `tests/testthat/test-ode-scaling.R`.

2. **Continuous ODE initial conditions.**
   `relogio_initial_state()` gained `discretize`. The ODE uses continuous
   values; the SSA path uses `round()` instead of `as.integer()` truncation.

3. **`estimate_period()` namespaces.**
   Repointed from `nlts::` (which has neither function) to
   `cosinor::cosinor.lm()` and `cosinor2::cosinor.PR()`.

## Improvements added

- `relogio_ssa()`: selects mRNA outputs by **species name** (not magic column
  indices), plus `seed` and `full` arguments.
- `generate_synthetic_dataset()`: optional `seed`.
- `prepare_tt_data()`: now a package function with parameterised `genes`, a
  `pseudocount` so `log2(0)` stays finite, and an adjustable `phase_period`.
- Plot helpers `plot_simulation()` / `plot_dy1_distribution()` (your two ggplots).
- `RELOGIO_PERIOD` constant replaces the literal `25.276`; `relogio_species_names()`
  exposes the state ordering and labels all simulation output columns.
- Stoichiometry is built once per ODE integration rather than at every step.

## Things to decide / confirm

- **`prepare_tt_data()` folds on a 24 h axis** (`time %% 24`), matching your
  script. The model period is ~25.3 h, so peaks drift ~1.3 h/cycle against a
  24 h grid across the 30–100 h window. If `time_1st_peak` is meant as a stable
  circadian phase, set `phase_period = 25.276`. Left at 24 by default.
- The `.hill_bmal` denominator (`1 + inh + act`) is deliberately different from
  the other genes; kept as-is with a comment.

## Next steps (standard package finishing)

```r
# from the CircSim/ directory, with deSolve, adaptivetau, cosinor, cosinor2,
# dplyr, tidyr, tidyselect, ggplot2, roxygen2, devtools installed:
devtools::document()   # generates man/*.Rd from the roxygen comments + NAMESPACE
devtools::check()      # aim for 0 errors / 0 warnings
devtools::test()       # runs tests/testthat
devtools::install()
```

`man/` was intentionally left to `document()` so the help pages stay in sync
with the roxygen blocks in `R/*.R` (the NAMESPACE here already matches them, so
the package installs and loads before you run `document()`).
```
