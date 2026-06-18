# =============================================================================
# Relogio Circadian Clock — synthetic dataset generation
# =============================================================================


#' Subsample a simulation trajectory at random time points
#'
#' Draws `n` random times in `[t_min, t_max]` and returns, for each, the first
#' trajectory row at or after that time.
#'
#' @param sim_mat Simulation output matrix (must have a `time` column).
#' @param n Number of random samples to draw.
#' @param t_min Minimum time to sample from (default: trajectory minimum).
#' @param t_max Maximum time to sample from (default: trajectory maximum).
#'
#' @return The subset matrix with `n` rows at the sampled time points.
#' @export
#' @examples
#' \donttest{
#' sim <- relogio_ssa(cycles = 4, seed = 1)
#' subsample_trajectory(sim, n = 10, t_min = 30, t_max = 100)
#' }
subsample_trajectory <- function(sim_mat, n, t_min = NULL, t_max = NULL) {
  times <- sim_mat[, "time"]
  t_min <- t_min %||% min(times)
  t_max <- t_max %||% max(times)

  target_times <- stats::runif(n, min = t_min, max = t_max)
  idx <- vapply(target_times, function(t) which(times >= t)[1], integer(1))
  sim_mat[idx, , drop = FALSE]
}


#' Generate a synthetic dataset of mixed clock quality
#'
#' Simulates multiple individuals with Good / Average / Bad clocks, subsamples
#' each trajectory, and returns a tidy data frame. Each individual draws a Per
#' mRNA degradation rate from a (truncated) normal distribution to introduce
#' natural period variation.
#'
#' @param n_individuals Total number of individuals to simulate (default 20).
#' @param prob_vec Sampling probabilities for Good / Average / Bad
#'   (default `c(0.8, 0.1, 0.1)`).
#' @param n_timepoints Random time points per individual (default 20).
#' @param t_min Start of the sampling window in hours (default 30).
#' @param t_max End of the sampling window in hours (default 100).
#' @param omega System size (default 500).
#' @param cycles Number of cycles to simulate (default 5).
#' @param method SSA method (default "adaptive").
#' @param d_y1_mean Mean of the Per mRNA degradation rate distribution
#'   (default 0.30).
#' @param d_y1_sd SD of the Per mRNA degradation rate distribution
#'   (default 0.04).
#' @param seed Optional integer seed for the whole generation (default `NULL`).
#'
#' @return A data frame with columns `time`, `Per`, `Cry`, `Rev-erb`, `Ror`,
#'   `Bmal`, `clock_status`, `individual`, `d_y1`.
#' @export
#' @examples
#' \donttest{
#' df <- generate_synthetic_dataset(n_individuals = 4, n_timepoints = 10, seed = 42)
#' str(df)
#' }
generate_synthetic_dataset <- function(n_individuals = 20,
                                       prob_vec = c(0.8, 0.1, 0.1),
                                       n_timepoints = 20,
                                       t_min = 30, t_max = 100,
                                       omega = 500, cycles = 5,
                                       method = "adaptive",
                                       d_y1_mean = 0.30,
                                       d_y1_sd = 0.04,
                                       seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  v5max_levels <- c(Good = 1, Average = 0.6, Bad = 0.1)
  v5max_draws  <- sample(names(v5max_levels), n_individuals,
                         prob = prob_vec, replace = TRUE)

  # Individual Per degradation rates (truncated below at 0.01).
  d_y1_draws <- pmax(stats::rnorm(n_individuals, mean = d_y1_mean, sd = d_y1_sd),
                     0.01)

  results <- lapply(seq_len(n_individuals), function(i) {
    sim <- relogio_ssa(omega = omega, V5max = v5max_levels[v5max_draws[i]],
                       d_y1_override = d_y1_draws[i],
                       cycles = cycles, method = method)
    sub <- subsample_trajectory(sim, n = n_timepoints,
                                t_min = t_min, t_max = t_max)
    df <- as.data.frame(sub, check.names = FALSE)
    df$clock_status <- v5max_draws[i]
    df$individual   <- i
    df$d_y1         <- d_y1_draws[i]
    df
  })

  do.call(rbind, results)
}
