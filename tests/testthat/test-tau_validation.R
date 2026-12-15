# A step size of zero or less never reaches the final time, so the simulation would not end.
test_that("ssa_etl() rejects step sizes that are not positive numbers", {
  expect_error(ssa_etl(tau = 0), "`tau` must be a single number larger than 0")
  expect_error(ssa_etl(tau = -.1), "`tau` must be a single number larger than 0")
  expect_error(ssa_etl(tau = NA_real_), "`tau` must be a single number larger than 0")
  expect_error(ssa_etl(tau = Inf), "`tau` must be a single number larger than 0")
  expect_error(ssa_etl(tau = c(.1, .2)), "`tau` must be a single number larger than 0")
  expect_error(ssa_etl(tau = "0.1"), "`tau` must be a single number larger than 0")

  expect_equal(ssa_etl(tau = .1)$params, list(tau = .1))
  expect_equal(ssa_etl(tau = 1L)$params, list(tau = 1L))
  expect_equal(ssa_etl()$params, list(tau = .3))
})

test_that("ode_em() rejects step sizes that are not positive numbers", {
  expect_error(ode_em(tau = 0), "`tau` must be a single number larger than 0")
  expect_error(ode_em(tau = -.1), "`tau` must be a single number larger than 0")
  expect_error(ode_em(tau = NA_real_), "`tau` must be a single number larger than 0")
  expect_error(ode_em(tau = Inf), "`tau` must be a single number larger than 0")
  expect_error(ode_em(tau = c(.1, .2)), "`tau` must be a single number larger than 0")

  expect_equal(ode_em(tau = .1, noise_strength = 0)$params, list(tau = .1, noise_strength = 0))
  expect_equal(ode_em()$params, list(tau = .01, noise_strength = 2))
})
