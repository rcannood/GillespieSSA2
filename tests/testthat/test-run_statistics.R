# a birth-death process with a varying number of firings per step
birth_death <- function(method, final_time = 5, ...) {
  ssa(
    initial_state = c(x = 50),
    reactions = list(
      reaction("birth", c(x = +1)),
      reaction("death * x", c(x = -1))
    ),
    final_time = final_time,
    params = c(birth = 100, death = 1),
    method = method,
    census_interval = 0,
    log_firings = TRUE,
    ...
  )
}

test_that("the statistics of the step size match the recorded steps", {
  set.seed(1)
  out <- birth_death(ssa_exact())

  # with a census interval of 0, every step is recorded, followed by the state at the final time
  dtime <- diff(out$time[-length(out$time)])
  expect_equal(out$stats$num_steps, length(dtime))
  expect_gt(length(dtime), 100)
  expect_equal(out$stats$dtime_mean, mean(dtime))
  expect_equal(out$stats$dtime_sd, sd(dtime))

  # the exact method fires one reaction per step
  expect_equal(out$stats$firings_mean, 1)
  expect_equal(out$stats$firings_sd, 0)
})

test_that("the statistics of the number of firings match the recorded firings", {
  set.seed(1)
  out <- birth_death(ssa_etl(tau = .05))

  firings <- rowSums(out$firings)[-1]
  expect_equal(out$stats$num_steps, length(firings))
  expect_gt(sd(firings), 1)
  expect_equal(out$stats$firings_mean, mean(firings))
  expect_equal(out$stats$firings_sd, sd(firings))

  expect_equal(out$stats$dtime_mean, .05)
  expect_equal(out$stats$dtime_sd, 0)
})

test_that("the statistics count fractional firings", {
  out <- birth_death(ode_em(tau = .01, noise_strength = 0))

  firings <- rowSums(out$firings)[-1]
  expect_false(all(firings == round(firings)))
  expect_equal(out$stats$firings_mean, mean(firings))
  expect_equal(out$stats$firings_sd, sd(firings))
})

test_that("reaching the final time is reported", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  # a fixed step that lands exactly on the final time
  out <- birth_death(ode_em(tau = .25, noise_strength = 0), final_time = 1)
  expect_equal(max(out$time), 1)
  expect_true(out$stats$sim_time_exceeded)

  # the exact method stops at the final time
  set.seed(1)
  out <- birth_death(ssa_exact(), final_time = 1)
  expect_true(out$stats$sim_time_exceeded)

  # a simulation that runs out of reactions before the final time
  set.seed(1)
  out <- ssa(
    initial_state = c(x = 5),
    reactions = list(reaction("x", c(x = -1))),
    final_time = 1e6,
    params = numeric(0)
  )
  expect_true(out$stats$all_zero_propensity)
  expect_false(out$stats$sim_time_exceeded)
})

test_that("the wall time limit is only reported when it was reached", {
  set.seed(1)
  out <- birth_death(ssa_exact(), final_time = 1, max_walltime = 3600)

  expect_true(out$stats$sim_time_exceeded)
  expect_false(out$stats$walltime_exceeded)
  expect_lt(out$stats$walltime_elapsed, 3600)
})

test_that("a wall time limit below one second is respected", {
  skip_on_cran()

  # this simulation would take hours.
  # suppressWarnings(): ssa() may warn that a simulation was cut short, which is the point here
  set.seed(1)
  out <- suppressWarnings(ssa(
    initial_state = c(x = 50),
    reactions = list(
      reaction("birth", c(x = +1)),
      reaction("death * x", c(x = -1))
    ),
    final_time = 1e9,
    params = c(birth = 100, death = 1),
    census_interval = Inf,
    max_walltime = .2
  ))

  expect_true(out$stats$walltime_exceeded)
  expect_false(out$stats$sim_time_exceeded)
  expect_gte(out$stats$walltime_elapsed, .2)
  # it used to stop after a whole second
  expect_lt(out$stats$walltime_elapsed, .9)
})
