#' CircSim: Simulation of the Relogio Circadian Clock
#'
#' CircSim implements the 19-species mammalian circadian
#' transcription-translation feedback loop (TTFL) of Relogio et al. (2011) and
#' provides both deterministic (ODE) and stochastic (SSA) simulation, a
#' synthetic-dataset generator mixing individuals of differing clock quality,
#' cosinor-based period estimation, and helpers for preparing simulated data
#' for circadian phase analysis.
#'
#' @section Core entry points:
#' \describe{
#'   \item{[relogio_ssa()]}{Stochastic simulation (tau-leaping or exact SSA).}
#'   \item{[relogio_ode()]}{Deterministic ODE integration.}
#'   \item{[generate_synthetic_dataset()]}{Population of simulated individuals.}
#'   \item{[estimate_period()]}{Dominant period by cosinor fitting.}
#'   \item{[prepare_tt_data()]}{Format trajectories for phase analysis.}
#' }
#'
#' @references
#' Relogio A, Westermark PO, Wallach T, Schellenberg K, Kramer A, Herzel H
#' (2011). Tuning the mammalian circadian clock: robust synergy of two loops.
#' *PLoS Computational Biology*, 7(12), e1002309.
#'
#' @keywords internal
"_PACKAGE"
