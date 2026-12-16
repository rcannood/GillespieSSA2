test_that("comparison operators are not mistaken for assignments", {
  state <- c(x = 3, y = 3)
  params <- c(k = 2)
  reactions <- list(
    reaction("x >= 2 ? k * x : 0", c(x = -1), name = "greater_or_equal"),
    reaction("x == y ? k : 0", c(x = -1), name = "equal"),
    reaction("x != 2 ? k : 0", c(x = -1), name = "not_equal"),
    reaction("x <= 3 ? k : 0", c(x = -1), name = "less_or_equal"),
    reaction("x>=4||y==3 ? k : 0", c(x = -1), name = "no_spaces")
  )

  comp_reac <- compile_reactions(reactions, state_ids = names(state), params = params)

  expect_equal(
    comp_reac$reaction_ids,
    c("greater_or_equal", "equal", "not_equal", "less_or_equal", "no_spaces")
  )
  expect_equal(comp_reac$buffer_size, 0)

  out <- test_propensity_calculation(comp_reac, params, state, 0)
  expect_equal(out$propensity, c(6, 2, 2, 2, 2))

  # the conditions also switch the propensities off
  out <- test_propensity_calculation(comp_reac, params, c(x = 1, y = 2), 0)
  expect_equal(out$propensity, c(0, 0, 2, 2, 0))
})

test_that("comparison operators can be combined with buffers", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  state <- c(x = 3)
  params <- c(k = 2)
  reactions <- list(
    reaction("enough = x >= 2; rate = k * x; enough == 1 ? rate : 0", c(x = -1), name = "decay")
  )

  comp_reac <- compile_reactions(reactions, state_ids = names(state), params = params)

  expect_equal(comp_reac$reaction_ids, "decay")
  expect_equal(comp_reac$buffer_ids, c("enough", "rate"))

  out <- test_propensity_calculation(comp_reac, params, state, 0)
  expect_equal(out$propensity, 6)
  expect_equal(out$buffer, c(1, 6))
})

test_that("comparison operators work in formulas", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  state <- c(x = 3)
  params <- c(k = 2)
  reactions <- list(
    reaction(~ (x >= 2) * k * x, c(x = -1)),
    reaction(~ (x == 2) * k * x, c(x = -1))
  )

  comp_reac <- compile_reactions(reactions, state_ids = names(state), params = params)

  expect_equal(comp_reac$reaction_ids, c("reaction1", "reaction2"))

  out <- test_propensity_calculation(comp_reac, params, state, 0)
  expect_equal(out$propensity, c(6, 0))
})

test_that("a reaction with a comparison in its propensity fires during a simulation", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  # x decays until only 2 molecules are left
  set.seed(1)
  out <- ssa(
    initial_state = c(x = 10),
    reactions = list(reaction("x > 2 ? k * x : 0", c(x = -1))),
    params = c(k = 1),
    final_time = 1000
  )
  expect_equal(unname(out$state[nrow(out$state), "x"]), 2)

  set.seed(1)
  out <- ssa(
    initial_state = c(x = 10),
    reactions = list(reaction("x >= 2 ? k * x : 0", c(x = -1))),
    params = c(k = 1),
    final_time = 1000
  )
  expect_equal(unname(out$state[nrow(out$state), "x"]), 1)
})
