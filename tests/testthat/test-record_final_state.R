decay <- function(initial_x = 20, ..., return_simulator = FALSE) {
  ssa(
    initial_state = c(x = initial_x),
    reactions = list(reaction("k * x", c(x = -1), name = "decay")),
    params = c(k = 1),
    ...,
    return_simulator = return_simulator
  )
}

test_that("the last row is the state in which the simulation ended", {
  # all molecules are gone long before the first census
  set.seed(1)
  out <- decay(final_time = 1e6, census_interval = 1e5)

  expect_equal(nrow(out$state), 2)
  expect_equal(unname(out$state[, "x"]), c(20, 0))
  expect_gt(out$time[[2]], 0)
  expect_lt(out$time[[2]], 100)
})

test_that("a fixed-step simulation that does not end on a census records its end state", {
  set.seed(1)
  sim <- decay(
    initial_x = 1000,
    final_time = 2.5,
    census_interval = 1,
    method = ssa_etl(tau = .125),
    return_simulator = TRUE
  )
  sim$run()

  expect_equal(sim$output_time, c(0, 1, 2, 2.5))
  expect_equal(sim$output_state[4, ], sim$state)
  expect_lt(sim$output_state[4, 1], sim$output_state[3, 1])
})

test_that("the end state is not recorded twice", {
  # every step is a census
  set.seed(1)
  out <- decay(final_time = 1e6, census_interval = 0)
  expect_equal(nrow(out$state), out$stats$num_steps + 1)
  expect_equal(unname(out$state[, "x"]), 20:0)

  # the simulation ends on a census
  set.seed(1)
  out <- decay(initial_x = 1000, final_time = 2, census_interval = 1, method = ssa_etl(tau = .125))
  expect_equal(out$time, c(0, 1, 2))

  # only the start and the end are recorded
  set.seed(1)
  out <- decay(final_time = 1e6, census_interval = Inf)
  expect_equal(unname(out$state[, "x"]), c(20, 0))

  # nothing happens, so the start is the end
  out <- decay(initial_x = 0, final_time = 10, census_interval = Inf)
  expect_equal(out$stats$num_steps, 0)
  expect_equal(out$time, 0)
  expect_equal(unname(out$state[, "x"]), 0)
})

test_that("firings after the last census are recorded", {
  # each of the 20 molecules decays once, whatever the census interval is
  for (census_interval in c(0, .5, 1e5, Inf)) {
    set.seed(1)
    out <- decay(final_time = 1e6, census_interval = census_interval, log_firings = TRUE)

    expect_equal(sum(out$firings), 20)
    expect_equal(unname(out$state[nrow(out$state), "x"]), 0)
  }
})
