# max_walltime keeps these tests from running forever if a simulation does not stop
simulate <- function(initial_state, reactions, params = c(k = 1), method = ssa_exact(), final_time = 100) {
  set.seed(1)
  ssa(
    initial_state = initial_state,
    reactions = reactions,
    params = params,
    method = method,
    final_time = final_time,
    max_walltime = 2
  )
}

methods <- list(ssa_exact(), ssa_etl(tau = .1), ssa_btl(), ode_em(noise_strength = 0))

test_that("a propensity that is not a number stops the simulation", {
  # 0 / 0
  reactions <- list(reaction("k * x / x", c(x = +1)))

  for (method in methods) {
    expect_warning(
      out <- simulate(c(x = 0), reactions, method = method),
      "stopped at time 0 instead of 100 because a propensity was not a finite number"
    )
    expect_true(out$stats$nonfinite_propensity)
    expect_false(out$stats$all_zero_propensity)
    expect_equal(out$stats$num_steps, 0)
    expect_equal(unname(out$state[, "x"]), 0)
  }
})

test_that("an infinite propensity stops the simulation", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  # 1 / 0
  reactions <- list(reaction("k / x", c(x = +1)))

  for (method in methods) {
    expect_warning(
      out <- simulate(c(x = 0), reactions, method = method),
      "stopped at time 0 instead of 100 because a propensity was not a finite number"
    )
    expect_true(out$stats$nonfinite_propensity)
    expect_equal(out$stats$num_steps, 0)
  }
})

test_that("a propensity that stops being finite during the simulation ends it there", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  # x decays to 0, after which y / x is infinite
  reactions <- list(
    reaction("k * x", c(x = -1)),
    reaction("y / x", c(y = +1))
  )

  expect_warning(
    out <- simulate(c(x = 5, y = 1), reactions),
    "because a propensity was not a finite number"
  )
  expect_true(out$stats$nonfinite_propensity)
  expect_gt(out$stats$num_steps, 4)
  expect_lt(max(out$time), 100)
  expect_equal(unname(out$state[nrow(out$state), "x"]), 0)
})

test_that("finite propensities are not reported", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  expect_warning(
    out <- simulate(c(x = 5), list(reaction("k * x", c(x = +1))), final_time = 1),
    NA
  )
  expect_false(out$stats$nonfinite_propensity)

  # an infinite parameter is fine as long as the propensities are finite
  expect_warning(
    out <- simulate(c(x = 5), list(reaction("x / k", c(x = +1))), params = c(k = Inf), final_time = 1),
    NA
  )
  expect_false(out$stats$nonfinite_propensity)
  expect_true(out$stats$all_zero_propensity)
})

test_that("missing values in the initial state and the parameters are rejected", {
  reactions <- list(reaction("k * x", c(x = +1)))

  expect_error(simulate(c(x = NA_real_), reactions), "`initial_state` may not contain missing or infinite values")
  expect_error(simulate(c(x = NaN), reactions), "`initial_state` may not contain missing or infinite values")
  expect_error(simulate(c(x = Inf), reactions), "`initial_state` may not contain missing or infinite values")
  expect_error(simulate(c(x = 1), reactions, params = c(k = NA_real_)), "`params` may not contain missing values")
  expect_error(simulate(c(x = 1), reactions, params = c(k = NaN)), "`params` may not contain missing values")
})
