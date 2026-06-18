# =============================================================================
# Relogio Circadian Clock — period estimation
# =============================================================================


#' Estimate the dominant period of a time series by cosinor fitting
#'
#' Fits a cosinor model across a grid of candidate periods and returns the
#' period maximising the percent rhythm (R-squared of observed vs. fitted).
#' Uses [cosinor::cosinor.lm()] for fitting and [cosinor2::cosinor.PR()] for the
#' percent-rhythm statistic.
#'
#' @param times Numeric vector of time points.
#' @param expression Numeric vector of expression values.
#' @param period_range Two-element range of periods to test (default
#'   `c(20, 28)`).
#' @param period_step Step size for the period grid (default 0.1).
#'
#' @return A list with `best_period` (numeric) and `r_squared` (named numeric
#'   vector of percent rhythm indexed by candidate period).
#' @export
#' @examples
#' \donttest{
#' t <- seq(0, 96, by = 2)
#' y <- cos(2 * pi * t / 24) + rnorm(length(t), sd = 0.1)
#' estimate_period(t, y)$best_period
#' }
estimate_period <- function(times, expression,
                            period_range = c(20, 28), period_step = 0.1) {
  periods <- seq(period_range[1], period_range[2], by = period_step)
  cosinor_data <- data.frame(Expression = expression, Time = times)

  r2 <- vapply(periods, function(per) {
    fit <- cosinor::cosinor.lm(Expression ~ time(Time), period = per,
                               data = cosinor_data)
    cosinor2::cosinor.PR(fit)$`Percent rhythm`
  }, numeric(1))

  list(best_period = periods[which.max(r2)],
       r_squared   = stats::setNames(r2, periods))
}
