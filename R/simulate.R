# =============================================================================
# Relogio Circadian Clock — simulation drivers
# =============================================================================


#' Deterministic ODE simulation of the Relogio model
#'
#' Integrates the model deterministically with [deSolve::ode()]. State and
#' parameters share the same `omega` scaling, so the dynamics are independent of
#' `omega` (the default `omega = 1` gives concentration units). The trajectory
#' is a sustained limit cycle with a free-running period of ~25.3 h at the
#' default parameters.
#'
#' @param omega System size parameter (default 1, concentration units). Any
#'   positive value yields the same dynamics, rescaled by `omega`.
#' @param V5max Bmal transcription strength (default 1; see [relogio_params()]).
#' @param d_y1_override Per mRNA degradation rate override (default `NULL` = 0.3).
#' @param t_end End time in hours (default 500).
#' @param dt Output time step in hours (default 0.5).
#' @param method ODE solver method passed to [deSolve::ode()] (default "ode45").
#'
#' @return A matrix with a `time` column followed by the 19 state variables,
#'   named per [relogio_species_names()].
#' @export
#' @examples
#' \donttest{
#' sol <- relogio_ode(t_end = 200, dt = 0.5)
#' plot(sol[, "time"], sol[, "Per_mRNA"], type = "l")
#' }
relogio_ode <- function(omega = 1, V5max = 1, d_y1_override = NULL,
                        t_end = 500, dt = 0.5, method = "ode45") {
  params <- relogio_params(omega = omega, V5max = V5max,
                           d_y1_override = d_y1_override)
  x0     <- relogio_initial_state(omega = omega, discretize = FALSE)
  times  <- seq(0, t_end, by = dt)
  S      <- relogio_stoichiometry()  # built once, reused every step

  deSolve::ode(y = x0, times = times, func = relogio_rates_ode,
               parms = params, method = method, S = S)
}


#' Stochastic simulation of the Relogio model
#'
#' Simulates the model stochastically using tau-leaping or exact SSA via
#' \pkg{adaptivetau}. Higher `omega` means larger molecule counts and less
#' relative noise.
#'
#' @param omega System size (default 500). Higher = less noise.
#' @param V5max Bmal transcription strength: `1` = good, `0.6` = average,
#'   `0.1` = bad (default 1).
#' @param d_y1_override Per mRNA degradation rate override (default `NULL` = 0.3).
#' @param cycles Number of circadian cycles to simulate (default 5). Simulation
#'   length is `cycles` times the intrinsic period (~25.3 h).
#' @param method `"adaptive"` for tau-leaping or `"exact"` for exact SSA
#'   (default "adaptive").
#' @param seed Optional integer seed for reproducibility (default `NULL`).
#' @param full Logical; if `TRUE`, return all 19 species. If `FALSE` (default),
#'   return only the five mRNA outputs renamed to gene names.
#'
#' @return If `full = FALSE`, a matrix with columns `time`, `Per`, `Cry`,
#'   `Rev-erb`, `Ror`, `Bmal`. If `full = TRUE`, the full \pkg{adaptivetau}
#'   output (`time` plus 19 named species).
#' @export
#' @examples
#' \donttest{
#' sim <- relogio_ssa(V5max = 1, cycles = 3, seed = 1)
#' head(sim)
#' }
relogio_ssa <- function(omega = 500, V5max = 1, d_y1_override = NULL,
                        cycles = 5, method = c("adaptive", "exact"),
                        seed = NULL, full = FALSE) {
  method <- match.arg(method)
  if (!is.null(seed)) set.seed(seed)

  x0     <- relogio_initial_state(omega)            # integer counts, named
  V      <- relogio_stoichiometry()
  params <- relogio_params(omega, V5max, d_y1_override)
  t_end  <- RELOGIO_PERIOD * cycles

  sim_fn <- switch(method,
                   adaptive = adaptivetau::ssa.adaptivetau,
                   exact    = adaptivetau::ssa.exact)

  res <- sim_fn(x0, V, relogio_rates_stochastic, params, tf = t_end)

  if (isTRUE(full)) return(res)

  # Select the five mRNA species by name (robust to column order) and relabel.
  gene_species <- c(Per = "Per_mRNA", Cry = "Cry_mRNA", `Rev-erb` = "Reverb_mRNA",
                    Ror = "Ror_mRNA", Bmal = "Bmal_mRNA")
  out <- res[, c("time", unname(gene_species)), drop = FALSE]
  colnames(out) <- c("time", names(gene_species))
  out
}
