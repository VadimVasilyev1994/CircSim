# CircSim 0.1.0

Initial release: packaged from standalone `Relogio_model.R` /
`Relogio_simulate.R` scripts.

## Behaviour changes / fixes relative to the original scripts
* **`relogio_ode()` scaling fix.** Parameters and initial state now share the
  same `omega` scaling, so the deterministic ODE produces the correct limit
  cycle (period ~25.3 h). Previously parameters were `omega`-scaled while the
  state was at concentration scale, which broke the dynamics. The default is
  now `omega = 1` (concentration units).
* **Continuous ODE initial conditions.** `relogio_initial_state()` gains a
  `discretize` argument; the ODE uses continuous values instead of truncated
  integers. Stochastic counts now use `round()` rather than truncation.
* **`estimate_period()`** now calls `cosinor::cosinor.lm()` and
  `cosinor2::cosinor.PR()` (the original referenced `nlts::`, which does not
  provide these functions).
* **`relogio_ssa()`** selects mRNA outputs by species name rather than by
  numeric column index, and gains `seed` and `full` arguments.
* **`generate_synthetic_dataset()`** gains an optional `seed` argument.
* **`prepare_tt_data()`** added: parameterised genes, a `pseudocount` to keep
  `log2(0)` finite, and an adjustable `phase_period` for folding.
* **Plot helpers** `plot_simulation()` and `plot_dy1_distribution()` added.
* Intrinsic period exposed internally as `RELOGIO_PERIOD` (was the literal
  `25.276`); the 19 species names are available via `relogio_species_names()`.
