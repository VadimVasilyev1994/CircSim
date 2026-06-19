# =============================================================================
# Relogio Circadian Clock — additional visualisations
# =============================================================================
#
# Extra ggplot2 helpers, beyond plot_simulation() / plot_dy1_distribution().
# Every function returns a ggplot2 object, so it composes further and saves with
# ggplot2::ggsave(). No new package dependencies: deSolve, adaptivetau, cosinor,
# cosinor2, tidyr, tidyselect and ggplot2 are already in Imports.
# =============================================================================

# Bare column names used in non-standard evaluation below. Declared here (in
# addition to the set in utils.R) so R CMD check stays free of "no visible
# binding for global variable" notes — no need to edit any other file.
utils::globalVariables(c("expression", "gene", "value", "quality",
                         "period", "pr", "xval", "yval"))

# Internal: gene label -> deterministic ODE species column name.
.gene_mrna <- c(Per = "Per_mRNA", Cry = "Cry_mRNA", `Rev-erb` = "Reverb_mRNA",
                Ror = "Ror_mRNA", Bmal = "Bmal_mRNA")


#' Plot all clock mRNAs from a single simulation
#'
#' Line plot of the five clock mRNAs against time for one trajectory (e.g. the
#' output of [relogio_ssa()]). For the faceted view of a whole synthetic dataset
#' coloured by clock quality, use [plot_simulation()] instead.
#'
#' @param sim A matrix or data frame with a `time` column and gene columns;
#'   accepts [relogio_ssa()] output (`Per`, `Cry`, `Rev-erb`, `Ror`, `Bmal`).
#' @param genes Gene columns to plot (default the five clock genes).
#' @param title Plot title.
#'
#' @return A \pkg{ggplot2} object.
#' @export
#' @examples
#' \donttest{
#' sim <- relogio_ssa(cycles = 4, seed = 1)
#' plot_trajectory(sim)
#' }
plot_trajectory <- function(sim,
                            genes = c("Per", "Cry", "Rev-erb", "Ror", "Bmal"),
                            title = "Relogio clock mRNA trajectories") {
  df <- as.data.frame(sim, check.names = FALSE)
  genes <- intersect(genes, colnames(df))
  long <- tidyr::pivot_longer(df, cols = tidyselect::all_of(genes),
                              names_to = "gene", values_to = "expression")
  long[["gene"]] <- factor(long[["gene"]], levels = genes)
  ggplot2::ggplot(long, ggplot2::aes(x = time, y = expression, colour = gene)) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::labs(x = "Time (h)", y = "Abundance", colour = NULL,
                  title = title) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}


#' Overlay the deterministic limit cycle on a stochastic realisation
#'
#' Plots one gene's deterministic ODE trajectory (concentration units, red) with
#' a single stochastic SSA realisation rescaled to the same units (grey), so the
#' effect of intrinsic noise at a chosen system size is visible directly. Use a
#' small `omega` (e.g. 50-150) for a visibly noisy trace.
#'
#' @param gene One of `"Per"`, `"Cry"`, `"Rev-erb"`, `"Ror"`, `"Bmal"`.
#' @param omega System size for the stochastic run (smaller = noisier; SSA counts
#'   are divided by `omega` to match the deterministic a.u. scale). Default 100.
#' @param V5max Bmal transcription strength (clock quality). Default 1.
#' @param cycles Number of cycles to simulate (default 6).
#' @param seed Optional seed for the stochastic run.
#'
#' @return A \pkg{ggplot2} object.
#' @export
#' @examples
#' \donttest{
#' plot_det_vs_stoch("Per", omega = 100, seed = 1)
#' }
plot_det_vs_stoch <- function(gene = "Per", omega = 100, V5max = 1,
                              cycles = 6, seed = NULL) {
  gene  <- match.arg(gene, c("Per", "Cry", "Rev-erb", "Ror", "Bmal"))
  mrna  <- .gene_mrna[[gene]]
  t_end <- RELOGIO_PERIOD * cycles
  
  ode <- as.data.frame(relogio_ode(omega = 1, V5max = V5max, t_end = t_end,
                                   dt = 0.1), check.names = FALSE)
  det <- data.frame(time = ode[["time"]], value = ode[[mrna]])
  
  ss  <- as.data.frame(relogio_ssa(omega = omega, V5max = V5max,
                                   cycles = cycles, seed = seed),
                       check.names = FALSE)
  sto <- data.frame(time = ss[["time"]], value = ss[[gene]] / omega)
  
  ggplot2::ggplot(mapping = ggplot2::aes(x = time, y = value)) +
    ggplot2::geom_line(data = sto, colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_line(data = det, colour = "firebrick", linewidth = 0.9) +
    ggplot2::labs(x = "Time (h)", y = paste(gene, "(a.u.)"),
                  title = sprintf("%s: deterministic (red) vs SSA at omega = %g",
                                  gene, omega)) +
    ggplot2::theme_minimal(base_size = 12)
}


#' Compare clock quality (Good / Average / Bad)
#'
#' Stochastic trajectories of one gene at the three standard `V5max` levels,
#' faceted vertically, showing how rhythmicity degrades as Bmal transcription
#' strength falls.
#'
#' @param gene One of the five clock genes (default `"Per"`).
#' @param omega System size (default 200).
#' @param cycles Number of cycles (default 6).
#' @param seed Optional seed (applied to each level's run).
#'
#' @return A \pkg{ggplot2} object.
#' @export
#' @examples
#' \donttest{
#' plot_quality_comparison("Bmal", seed = 1)
#' }
plot_quality_comparison <- function(gene = "Per", omega = 200, cycles = 6,
                                    seed = NULL) {
  gene     <- match.arg(gene, c("Per", "Cry", "Rev-erb", "Ror", "Bmal"))
  levels_v <- c(Good = 1, Average = 0.6, Bad = 0.1)
  d <- do.call(rbind, lapply(names(levels_v), function(q) {
    s <- as.data.frame(relogio_ssa(omega = omega, V5max = levels_v[[q]],
                                   cycles = cycles, seed = seed),
                       check.names = FALSE)
    data.frame(time = s[["time"]], value = s[[gene]], quality = q)
  }))
  d[["quality"]] <- factor(d[["quality"]], levels = names(levels_v))
  ggplot2::ggplot(d, ggplot2::aes(x = time, y = value)) +
    ggplot2::geom_line(linewidth = 0.5, colour = "steelblue") +
    ggplot2::facet_wrap(~quality, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = "Time (h)", y = paste(gene, "(molecules)"),
                  title = "Clock quality set by Bmal strength (V5max)") +
    ggplot2::theme_minimal(base_size = 12)
}


#' Plot the cosinor period scan
#'
#' Visualises [estimate_period()]: percent rhythm (cosinor R-squared) across the
#' grid of candidate periods, with the best-fitting period marked.
#'
#' @param times Numeric vector of time points.
#' @param expression Numeric vector of expression values.
#' @param period_range Two-element range of candidate periods (default `c(20, 28)`).
#' @param period_step Grid step in hours (default 0.05).
#'
#' @return A \pkg{ggplot2} object.
#' @export
#' @examples
#' \donttest{
#' sim <- relogio_ssa(cycles = 6, seed = 1)
#' plot_period_scan(sim[, "time"], sim[, "Per"])
#' }
plot_period_scan <- function(times, expression, period_range = c(20, 28),
                             period_step = 0.05) {
  est  <- estimate_period(times, expression, period_range = period_range,
                          period_step = period_step)
  d    <- data.frame(period = as.numeric(names(est$r_squared)),
                     pr = unname(est$r_squared))
  best <- est$best_period
  ggplot2::ggplot(d, ggplot2::aes(x = period, y = pr)) +
    ggplot2::geom_line(colour = "steelblue") +
    ggplot2::geom_vline(xintercept = best, linetype = 2, colour = "firebrick") +
    ggplot2::annotate("text", x = best, y = max(d$pr, na.rm = TRUE),
                      label = sprintf(" %.2f h", best), hjust = 0,
                      colour = "firebrick") +
    ggplot2::labs(x = "Candidate period (h)", y = "Percent rhythm (R^2)",
                  title = "Cosinor period scan") +
    ggplot2::theme_minimal(base_size = 12)
}


#' Plot the deterministic limit cycle as a phase portrait
#'
#' Trajectory of one gene against another from the deterministic ODE, after
#' discarding the initial transient — a compact view of the limit cycle.
#'
#' @param x_gene,y_gene Genes for the two axes (defaults `"Per"` and `"Bmal"`).
#' @param V5max Bmal transcription strength (clock quality). Default 1.
#' @param t_end Integration length in hours (default 400).
#' @param transient Hours of initial transient to drop (default 150).
#'
#' @return A \pkg{ggplot2} object.
#' @export
#' @examples
#' \donttest{
#' plot_phase_portrait("Per", "Bmal")
#' }
plot_phase_portrait <- function(x_gene = "Per", y_gene = "Bmal", V5max = 1,
                                t_end = 400, transient = 150) {
  x_gene <- match.arg(x_gene, c("Per", "Cry", "Rev-erb", "Ror", "Bmal"))
  y_gene <- match.arg(y_gene, c("Per", "Cry", "Rev-erb", "Ror", "Bmal"))
  ode <- as.data.frame(relogio_ode(omega = 1, V5max = V5max, t_end = t_end,
                                   dt = 0.05), check.names = FALSE)
  keep <- ode[["time"]] > transient
  d <- data.frame(xval = ode[[.gene_mrna[[x_gene]]]][keep],
                  yval = ode[[.gene_mrna[[y_gene]]]][keep])
  ggplot2::ggplot(d, ggplot2::aes(x = xval, y = yval)) +
    ggplot2::geom_path(colour = "darkorchid", linewidth = 0.6) +
    ggplot2::labs(x = paste(x_gene, "(a.u.)"), y = paste(y_gene, "(a.u.)"),
                  title = "Deterministic limit cycle") +
    ggplot2::theme_minimal(base_size = 12)
}