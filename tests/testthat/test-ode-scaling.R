# Regression tests for the relogio_ode() omega-scaling fix.
#
# The original relogio_ode() scaled parameters by omega while leaving the state
# at concentration scale, which broke the dynamics. With consistent scaling,
# every reaction propensity is "extensive": scaling state and constants by the
# same omega multiplies all propensities by omega. These tests pin that down
# (no external solver needed) plus an integration check guarded by deSolve.

test_that("initial state scales linearly with omega", {
  x1   <- relogio_initial_state(omega = 1,   discretize = FALSE)
  x500 <- relogio_initial_state(omega = 500, discretize = FALSE)
  expect_equal(unname(x500), unname(x1 * 500), tolerance = 1e-9)
})

test_that("propensities are scale-invariant under consistent omega scaling", {
  x1   <- relogio_initial_state(omega = 1,   discretize = FALSE)
  x500 <- relogio_initial_state(omega = 500, discretize = FALSE)

  r1   <- relogio_rates_stochastic(x1,   relogio_params(omega = 1),   0)
  r500 <- relogio_rates_stochastic(x500, relogio_params(omega = 500), 0)

  # Every propensity should scale by exactly omega (= 500).
  expect_equal(r500, r1 * 500, tolerance = 1e-8)
})

test_that("ODE derivative also scales linearly with omega", {
  x1   <- relogio_initial_state(omega = 1,   discretize = FALSE)
  x500 <- relogio_initial_state(omega = 500, discretize = FALSE)

  d1   <- relogio_rates_ode(0, x1,   relogio_params(omega = 1))[[1]]
  d500 <- relogio_rates_ode(0, x500, relogio_params(omega = 500))[[1]]

  expect_equal(d500, d1 * 500, tolerance = 1e-8)
})

test_that("relogio_ode() produces a sustained ~circadian oscillation", {
  skip_if_not_installed("deSolve")

  sol <- relogio_ode(omega = 1, t_end = 300, dt = 0.1)
  expect_true(all(is.finite(sol)))

  keep <- sol[, "time"] >= 100            # drop transient
  t    <- sol[keep, "time"]
  per  <- sol[keep, "Per_mRNA"]

  # Genuine oscillation, not a fixed point.
  expect_gt(diff(range(per)), 0.05)

  # Period from peak-to-peak spacing should be circadian.
  pk <- which(diff(sign(diff(per))) == -2) + 1
  skip_if(length(pk) < 2, "not enough peaks to estimate period")
  period <- mean(diff(t[pk]))
  expect_gt(period, 20)
  expect_lt(period, 30)
})
