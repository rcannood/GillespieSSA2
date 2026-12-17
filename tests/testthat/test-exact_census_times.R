# With the exact method the state only changes when a reaction takes place. The state at a census
# time, and at the final time, is the state after the last reaction before that time. It is not
# the state after the first reaction that follows it.

birth_death <- function(census_interval, final_time = 2, seed = 1, ...) {
  set.seed(seed)
  ssa(
    initial_state = c(x = 10),
    reactions = list(
      reaction("birth", c(x = +1)),
      reaction("death * x", c(x = -1))
    ),
    params = c(birth = 20, death = 1),
    final_time = final_time,
    census_interval = census_interval,
    ...
  )
}

# the state at given times, according to a simulation in which every reaction is recorded
state_at <- function(events, times) {
  events$state[findInterval(times, events$time), , drop = FALSE]
}

test_that("the states at the end of a simulation are not biased towards states just after a reaction", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  # a gene that switches on at rate 1 and off at rate 100 is on 1 % of the time
  reactions <- compile_reactions(
    list(
      reaction("k_on * (1 - on)", c(on = +1)),
      reaction("k_off * on", c(on = -1))
    ),
    state_ids = "on",
    params = c(k_on = 1, k_off = 100)
  )

  num_runs <- 300
  end_state <- vapply(seq_len(num_runs), function(i) {
    set.seed(i)
    out <- ssa(
      initial_state = c(on = 0),
      reactions = reactions,
      params = c(k_on = 1, k_off = 100),
      final_time = 5,
      census_interval = 1
    )
    c(out$state[nrow(out$state), "on"], mean(out$state[-1, "on"]))
  }, numeric(2))

  # at the final time, and at all census times.
  # It used to be 1 in practically every run: the first reaction after any time switches the gene on
  expect_lt(mean(end_state[1, ]), .1)
  expect_lt(mean(end_state[2, ]), .1)
})

test_that("a census of the exact method is taken at the census time", {
  out <- birth_death(census_interval = .25, final_time = 2)
  expect_equal(out$time, seq(0, 2, by = .25))

  # the final time is recorded as well when it is not a census time
  out <- birth_death(census_interval = .3, final_time = 2)
  expect_equal(out$time, c(seq(0, 1.8, by = .3), 2))
})

test_that("the last census of the exact method is at the final time exactly", {
  # final times that are multiples of the census interval, up to rounding errors
  for (census_interval in c(.05, .1, .7, 1 / 3)) {
    for (final_time in c(.3, .6, .7, 2.1)) {
      out <- birth_death(census_interval = census_interval, final_time = final_time)
      n <- length(out$time)

      # not 0.6000000000000001, and no separate row for it after 0.6
      expect_identical(out$time[[n]], final_time)
      expect_gt(min(diff(out$time)), 1e-6)
    }
  }

  # a final time just after a census time is not that census time, also after many censuses
  out <- birth_death(census_interval = .5, final_time = 100 + 1e-8)
  expect_identical(tail(out$time, 2), c(100, 100 + 1e-8))
})

test_that("a census of the exact method holds the state at the census time", {
  events <- birth_death(census_interval = 0, final_time = 2)
  expect_gt(nrow(events$state), 50)

  for (census_interval in c(.25, .3, 1.5, Inf)) {
    # the same seed, so the same reactions at the same times
    out <- birth_death(census_interval = census_interval, final_time = 2)

    expect_equal(out$state, state_at(events, out$time))
    expect_equal(out$stats$num_steps, events$stats$num_steps)
  }
})

test_that("the exact method ends at the final time", {
  # every reaction is recorded, followed by the state at the final time
  out <- birth_death(census_interval = 0, final_time = 2, log_firings = TRUE)
  n <- nrow(out$state)

  expect_equal(out$time[[n]], 2)
  expect_true(all(out$time[-n] < 2))
  expect_true(all(diff(out$time) > 0))
  expect_equal(out$state[n, ], out$state[n - 1, ])
  expect_equal(unname(rowSums(out$firings)), c(0, rep(1, n - 2), 0))
  expect_equal(out$stats$num_steps, n - 2)
  expect_true(out$stats$sim_time_exceeded)

  # only the start and the end
  out <- birth_death(census_interval = Inf, final_time = 2, log_firings = TRUE)
  expect_equal(out$time, c(0, 2))
  expect_equal(sum(out$firings), out$stats$num_steps)
})

test_that("a simulation without any reaction before the final time returns the initial state", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  set.seed(1)
  expect_warning(
    out <- ssa(
      initial_state = c(x = 3),
      reactions = list(reaction("k", c(x = +1))),
      params = c(k = 1e-6),
      final_time = 1,
      census_interval = .5
    ),
    NA
  )

  expect_equal(out$time, c(0, .5, 1))
  expect_equal(unname(out$state[, "x"]), c(3, 3, 3))
  expect_equal(out$stats$num_steps, 0)
})

test_that("a simulation that runs out of reactions ends at its last reaction", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  set.seed(1)
  out <- ssa(
    initial_state = c(x = 5),
    reactions = list(reaction("k * x", c(x = -1))),
    params = c(k = 10),
    final_time = 100,
    census_interval = .05
  )
  n <- nrow(out$state)

  expect_equal(unname(out$state[n, "x"]), 0)
  expect_lt(out$time[[n]], 100)
  expect_true(out$stats$all_zero_propensity)

  # the rows before it are censuses
  census_times <- out$time[-n]
  expect_equal(census_times, seq(0, by = .05, length.out = n - 1))
  expect_true(all(diff(out$state[, "x"]) <= 0))
})

test_that("methods with a fixed step size record the time of their steps", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  set.seed(1)
  out <- ssa(
    initial_state = c(x = 10),
    reactions = list(reaction("birth", c(x = +1))),
    params = c(birth = 20),
    final_time = 2,
    method = ssa_etl(tau = .125),
    census_interval = .5
  )
  expect_equal(out$time, seq(0, 2, by = .5))
})
