# CircSim

Stochastic and deterministic simulation of the **Relogio** 19-species mammalian
circadian transcription–translation feedback loop (TTFL), with tools for
generating synthetic populations of differing clock quality, estimating period,
and preparing trajectories for continuous circadian phase analysis.

## Installation

```r
# install.packages("remotes")
remotes::install_github("vvasilyev/CircSim")
```

Or from a local checkout:

```r
remotes::install_local("CircSim")
# or: R CMD INSTALL CircSim
```

Runtime dependencies (from CRAN): `deSolve`, `adaptivetau`, `cosinor`,
`cosinor2`, `dplyr`, `tidyr`, `tidyselect`, `ggplot2`.

## Quick start

```r
library(CircSim)
library(ggplot2)

set.seed(42)
synth_data <- generate_synthetic_dataset(
  n_individuals = 20,
  prob_vec      = c(0.8, 0.1, 0.1),
  n_timepoints  = 20,
  t_min = 30, t_max = 100,
  omega = 500, cycles = 5,
  d_y1_mean = 0.30, d_y1_sd = 0.04
)

plot_simulation(synth_data)        # faceted expression by clock quality
plot_dy1_distribution(synth_data)  # per-individual Per degradation rates

# Prepare for continuous phase ("TimeTeller") analysis
tt <- prepare_tt_data(synth_data)  # folds time, log2-transforms genes
```

`generate_synthetic_dataset()` also accepts `seed = 42` directly if you prefer
not to set the global RNG.

## Deterministic limit cycle

```r
sol <- relogio_ode(t_end = 300, dt = 0.5)   # omega = 1 (concentration units)
plot(sol[, "time"], sol[, "Per_mRNA"], type = "l",
     xlab = "time (h)", ylab = "Per mRNA")
```

The deterministic model free-runs with a period of ~25.3 h at the default
parameters.

## Period estimation

```r
sim <- relogio_ssa(V5max = 1, cycles = 6, seed = 1)
est <- estimate_period(sim[, "time"], sim[, "Per"])
est$best_period
```

## Clock quality

`V5max` (Bmal transcription strength) sets clock quality: `1` = good,
`0.6` = average, `0.1` = bad. `generate_synthetic_dataset()` mixes the three
levels according to `prob_vec`.

## Notes on the port from the original scripts

This package was built from the original `Relogio_model.R` /
`Relogio_simulate.R` scripts, with a few correctness fixes — most importantly a
scaling fix in `relogio_ode()` and repointing `estimate_period()` to the
`cosinor` / `cosinor2` packages. See `NEWS.md` for the full list.

## Development

```r
# regenerate man/ and NAMESPACE from the roxygen comments
devtools::document()
# run checks and tests
devtools::check()
devtools::test()
```

## Reference

Relogio A, Westermark PO, Wallach T, Schellenberg K, Kramer A, Herzel H (2011).
Tuning the mammalian circadian clock: robust synergy of two loops.
*PLoS Computational Biology*, 7(12), e1002309.
