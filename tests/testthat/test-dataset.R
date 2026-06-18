test_that("relogio_ssa() returns the expected columns and is reproducible", {
  skip_if_not_installed("adaptivetau")

  sim <- relogio_ssa(cycles = 2, seed = 123)
  expect_true(all(c("time", "Per", "Cry", "Rev-erb", "Ror", "Bmal") %in%
                    colnames(sim)))
  expect_gt(nrow(sim), 1)

  sim2 <- relogio_ssa(cycles = 2, seed = 123)
  expect_equal(sim, sim2)               # same seed -> same trajectory

  full <- relogio_ssa(cycles = 2, seed = 123, full = TRUE)
  expect_true(all(relogio_species_names() %in% colnames(full)))
})

test_that("subsample_trajectory() draws the requested number of rows", {
  sim_mat <- cbind(time = seq(0, 100, by = 0.5),
                   Per  = stats::rnorm(201))
  sub <- subsample_trajectory(sim_mat, n = 12, t_min = 30, t_max = 90)
  expect_equal(nrow(sub), 12L)
  expect_true(all(sub[, "time"] >= 30))
})

test_that("generate_synthetic_dataset() returns a tidy data frame", {
  skip_if_not_installed("adaptivetau")

  df <- generate_synthetic_dataset(n_individuals = 3, n_timepoints = 8,
                                   cycles = 2, seed = 42)
  expect_s3_class(df, "data.frame")
  expect_true(all(c("time", "Per", "Cry", "Rev-erb", "Ror", "Bmal",
                    "clock_status", "individual", "d_y1") %in% names(df)))
  expect_equal(nrow(df), 3 * 8)
  expect_setequal(unique(df$individual), 1:3)
})

test_that("prepare_tt_data() folds time and log2-transforms genes", {
  df <- data.frame(
    time = c(0, 12, 26, 50),
    Per = c(1, 2, 4, 0), Cry = c(1, 1, 1, 1), `Rev-erb` = c(2, 2, 2, 2),
    Ror = c(3, 3, 3, 3), Bmal = c(0, 0, 0, 0),
    clock_status = "Good", individual = 1L, d_y1 = 0.3,
    check.names = FALSE
  )
  out <- prepare_tt_data(df)
  expect_true("time_1st_peak" %in% names(out))
  expect_true(all(out$time_1st_peak < 24))
  expect_true(all(is.finite(out$Bmal)))   # pseudocount keeps log2(0) finite
})

test_that("estimate_period() recovers a ~24 h period from a clean cosine", {
  skip_if_not_installed("cosinor")
  skip_if_not_installed("cosinor2")

  set.seed(1)
  t <- seq(0, 96, by = 2)
  y <- cos(2 * pi * t / 24) + stats::rnorm(length(t), sd = 0.05)
  est <- estimate_period(t, y, period_range = c(20, 28))
  expect_gt(est$best_period, 23)
  expect_lt(est$best_period, 25)
})
