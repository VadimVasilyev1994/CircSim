test_that("stoichiometry has the expected shape", {
  S <- relogio_stoichiometry()
  expect_equal(dim(S), c(19L, 44L))
})

test_that("initial state and species names are length 19 and aligned", {
  expect_length(relogio_species_names(), 19L)
  x_int  <- relogio_initial_state(omega = 500)
  x_cont <- relogio_initial_state(omega = 1, discretize = FALSE)
  expect_length(x_int, 19L)
  expect_length(x_cont, 19L)
  expect_named(x_int, relogio_species_names())
  expect_true(is.integer(x_int))
  expect_false(is.integer(x_cont))
})

test_that("rate function returns 44 finite, non-negative propensities", {
  x <- relogio_initial_state(omega = 1, discretize = FALSE)
  r <- relogio_rates_stochastic(x, relogio_params(omega = 1), 0)
  expect_length(r, 44L)
  expect_true(all(is.finite(r)))
  expect_true(all(r >= 0))
})

test_that("V5max maps to clock quality in parameters", {
  expect_equal(relogio_params(omega = 1, V5max = 0.6)$V_5max, 0.6)
  expect_equal(relogio_params(omega = 1, V5max = 0.1)$V_5max, 0.1)
})

test_that("d_y1_override changes the Per mRNA degradation rate", {
  expect_equal(relogio_params(omega = 1)$d_y1, 0.3)
  expect_equal(relogio_params(omega = 1, d_y1_override = 0.5)$d_y1, 0.5)
})
