test_that("ssa() runs without parameters", {
  set.seed(1)
  out <- ssa(
    initial_state = c(x = 20),
    reactions = list(reaction("2 * x", c(x = -1), name = "decay")),
    final_time = 100
  )

  expect_equal(unname(out$state[1, "x"]), 20)
  expect_equal(unname(out$state[nrow(out$state), "x"]), 0)
  expect_equal(nrow(out$state), 21)

  # the same simulation with an empty parameter vector
  set.seed(1)
  out2 <- ssa(
    initial_state = c(x = 20),
    reactions = list(reaction("2 * x", c(x = -1), name = "decay")),
    params = numeric(0),
    final_time = 100
  )
  expect_equal(out2$time, out$time)
  expect_equal(out2$state, out$state)
})

test_that("ssa() still rejects parameters that are not numeric", {
  expect_error(
    ssa(
      initial_state = c(x = 20),
      reactions = list(reaction("k * x", c(x = -1))),
      params = list(k = "a"),
      final_time = 1
    ),
    "params"
  )
})
