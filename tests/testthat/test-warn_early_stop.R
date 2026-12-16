test_that("a simulation that reaches its final time gives no warning", {
  set.seed(1)
  expect_warning(
    out <- ssa(
      initial_state = c(x = 10),
      reactions = list(reaction("k", c(x = +1))),
      final_time = 2,
      params = c(k = 5)
    ),
    NA
  )
  expect_gte(max(out$time), 2)
})

test_that("a simulation that runs out of reactions gives no warning", {
  set.seed(1)
  expect_warning(
    out <- ssa(
      initial_state = c(x = 10),
      reactions = list(reaction("k * x", c(x = -1))),
      final_time = 1e6,
      params = c(k = 5)
    ),
    NA
  )
  expect_lt(max(out$time), 1e6)
  expect_true(out$stats$all_zero_propensity)
})

test_that("a negative propensity gives a warning", {
  # the propensity is 5.5 - x, which is negative from x = 6 onwards
  set.seed(1)
  expect_warning(
    out <- ssa(
      initial_state = c(x = 0),
      reactions = list(reaction("k - x", c(x = +1))),
      final_time = 1000,
      params = c(k = 5.5)
    ),
    "stopped at time .* instead of 1000 because a propensity became negative"
  )
  expect_true(out$stats$negative_propensity)
  expect_lt(max(out$time), 1000)
  expect_equal(max(out$state), 6)
})

test_that("a negative state gives a warning when the simulation stops on negative states", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  # one step fires the decay about 100 times, with only 5 molecules to remove
  simulate <- function(stop_on_neg_state) {
    set.seed(1)
    ssa(
      initial_state = c(x = 5),
      reactions = list(
        reaction("decay", c(x = -1)),
        reaction("production", c(x = +1))
      ),
      final_time = 10,
      params = c(decay = 100, production = 1),
      method = ssa_etl(tau = 1),
      stop_on_neg_state = stop_on_neg_state
    )
  }

  expect_warning(
    out <- simulate(stop_on_neg_state = TRUE),
    "stopped at time 1 instead of 10 because a state became negative"
  )
  expect_true(out$stats$negative_state)
  expect_equal(max(out$time), 1)

  # without stopping, negative states are set to 0 and the simulation carries on
  expect_warning(out <- simulate(stop_on_neg_state = FALSE), NA)
  expect_true(out$stats$negative_state)
  expect_gte(max(out$time), 10)
  expect_true(all(out$state >= 0))
})

test_that("a negative state is reported as the reason when it also makes a propensity negative", {
  set.seed(1)
  expect_warning(
    out <- ssa(
      initial_state = c(x = 5),
      reactions = list(
        reaction("decay", c(x = -1)),
        reaction("growth * x", c(x = +1))
      ),
      final_time = 10,
      params = c(decay = 100, growth = 1),
      method = ssa_etl(tau = 1)
    ),
    "because a state became negative"
  )
  expect_true(out$stats$negative_state)
  expect_true(out$stats$negative_propensity)
})

test_that("reaching the maximum wall time gives a warning", {
  skip_on_cran()

  set.seed(1)
  expect_warning(
    out <- ssa(
      initial_state = c(x = 50),
      reactions = list(
        reaction("birth", c(x = +1)),
        reaction("death * x", c(x = -1))
      ),
      final_time = 1e9,
      params = c(birth = 100, death = 1),
      census_interval = Inf,
      max_walltime = 1
    ),
    "instead of 1e\\+09 because the maximum wall time \\(`max_walltime`\\) of 1 seconds was reached"
  )
  expect_lt(max(out$time), 1e9)
})

test_that("a simulator that has not run gives no warning", {
  expect_warning(
    sim <- ssa(
      initial_state = c(x = 0),
      reactions = list(reaction("k - x", c(x = +1))),
      final_time = 1000,
      params = c(k = 5.5),
      return_simulator = TRUE
    ),
    NA
  )
  expect_equal(sim$sim_time, 0)
})
