# =============================================================================
# Relogio Circadian Clock — phase-analysis prep and plotting helpers
# =============================================================================


#' Prepare simulated trajectories for continuous phase ("TimeTeller") analysis
#'
#' Folds sampling times onto a circadian phase axis and log2-transforms the
#' gene columns. A pseudocount is added before the log to keep zero counts
#' finite (stochastic outputs can hit 0, especially Bmal under a Bad clock);
#' any remaining non-finite rows are dropped.
#'
#' @param df A data frame from [generate_synthetic_dataset()] (or compatible),
#'   containing a `time` column and the gene columns named by `genes`.
#' @param genes Character vector of gene columns to transform (default
#'   `c("Per", "Cry", "Rev-erb", "Ror", "Bmal")`).
#' @param phase_period Period in hours used to fold `time` into a phase
#'   (default 24). Use ~25.3 to fold by the model's intrinsic period instead.
#' @param pseudocount Added to gene values before `log2` (default 1).
#'
#' @return A data frame with an added `time_1st_peak` column (folded phase) and
#'   log2-transformed gene columns, with non-finite rows removed.
#' @export
#' @examples
#' \donttest{
#' df <- generate_synthetic_dataset(n_individuals = 4, n_timepoints = 10, seed = 42)
#' prepped <- prepare_tt_data(df)
#' head(prepped)
#' }
prepare_tt_data <- function(df,
                            genes = c("Per", "Cry", "Rev-erb", "Ror", "Bmal"),
                            phase_period = 24, pseudocount = 1) {
  out <- df
  out[["time_1st_peak"]] <- out[["time"]] %% phase_period
  for (g in genes) {
    out[[g]] <- log2(out[[g]] + pseudocount)
  }
  out <- tidyr::drop_na(out, tidyselect::all_of("time_1st_peak"))
  finite_rows <- Reduce(`&`, lapply(out[genes], is.finite))
  out[finite_rows, , drop = FALSE]
}


#' Plot raw simulated gene expression by clock quality
#'
#' Faceted scatter of expression vs. time, coloured by clock status, mirroring
#' the standard quick-look plot for a synthetic dataset.
#'
#' @param df A data frame from [generate_synthetic_dataset()].
#' @param genes Gene columns to display (default
#'   `c("Per", "Cry", "Rev-erb", "Ror", "Bmal")`).
#' @param title Plot title (default "Relogio stochastic simulation").
#'
#' @return A \pkg{ggplot2} object.
#' @export
#' @examples
#' \donttest{
#' df <- generate_synthetic_dataset(n_individuals = 6, n_timepoints = 15, seed = 42)
#' plot_simulation(df)
#' }
plot_simulation <- function(df,
                            genes = c("Per", "Cry", "Rev-erb", "Ror", "Bmal"),
                            title = "Relogio stochastic simulation") {
  long <- tidyr::pivot_longer(df, cols = tidyselect::all_of(genes),
                              names_to = "gene", values_to = "expression")
  ggplot2::ggplot(
    long,
    ggplot2::aes(x = time, y = expression, colour = clock_status)
  ) +
    ggplot2::geom_point(alpha = 0.5, size = 0.8) +
    ggplot2::facet_wrap(~gene, scales = "free_y") +
    ggplot2::scale_colour_manual(
      values = c(Average = "grey50", Bad = "red", Good = "#0CB702")
    ) +
    ggplot2::labs(title = title, colour = "Clock")
}


#' Plot the distribution of individual Per degradation rates
#'
#' Histogram of the per-individual `d_y1` draws, filled by clock status.
#'
#' @param df A data frame from [generate_synthetic_dataset()] containing
#'   `individual`, `d_y1` and `clock_status` columns.
#' @param bins Number of histogram bins (default 15).
#'
#' @return A \pkg{ggplot2} object.
#' @export
#' @examples
#' \donttest{
#' df <- generate_synthetic_dataset(n_individuals = 20, seed = 42)
#' plot_dy1_distribution(df)
#' }
plot_dy1_distribution <- function(df, bins = 15) {
  per_ind <- dplyr::distinct(df, individual, d_y1, clock_status)
  ggplot2::ggplot(per_ind, ggplot2::aes(x = d_y1, fill = clock_status)) +
    ggplot2::geom_histogram(bins = bins, alpha = 0.7) +
    ggplot2::scale_fill_manual(
      values = c(Average = "grey50", Bad = "red", Good = "#0CB702")
    ) +
    ggplot2::labs(
      title = "Per degradation rate (d_y1) distribution across individuals",
      x = "d_y1", fill = "Clock"
    )
}
