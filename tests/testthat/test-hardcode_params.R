propensities <- function(reactions, state, params, hardcode_params) {
  comp_reac <- compile_reactions(
    reactions = reactions,
    state_ids = names(state),
    params = params,
    hardcode_params = hardcode_params
  )
  test_propensity_calculation(comp_reac, params, state, 0)$propensity
}

test_that("hardcoded parameters are written as floating point numbers", {
  expect_equal(define_params(numeric(0)), character())
  expect_equal(
    define_params(c(k = 1, K = -2.5, n = 3L)),
    paste0(
      "#define CONST_k (1.0000000000000000e+00)\n",
      "#define CONST_K (-2.5000000000000000e+00)\n",
      "#define CONST_n (3.0000000000000000e+00)\n"
    )
  )
  expect_equal(
    define_params(c(a = Inf, b = -Inf, c = NaN, d = NA)),
    "#define CONST_a (R_PosInf)\n#define CONST_b (R_NegInf)\n#define CONST_c (R_NaN)\n#define CONST_d (NA_REAL)\n"
  )
})

test_that("hardcoding parameters does not change the propensities", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  state <- c(x = 10)
  params <- c(k = 1, K = 2, third = 1 / 3, negative = -2, big = 123456789, tiny = 1.5e-300, whole = 100000)
  reactions <- list(
    # with integer literals, 1 / 2 would be 0
    reaction("k / K * x", c(x = +1), name = "whole_numbers"),
    reaction("(k + 2) / (K + 2)", c(x = +1), name = "more_whole_numbers"),
    reaction("big / whole", c(x = +1), name = "large_whole_numbers"),
    reaction("third * x", c(x = +1), name = "all_digits"),
    reaction("tiny * x", c(x = +1), name = "small_number"),
    reaction("x-negative", c(x = +1), name = "negative_number"),
    reaction("x - negative * negative", c(x = +1), name = "negative_numbers")
  )

  hardcoded <- propensities(reactions, state, params, hardcode_params = TRUE)

  expect_equal(hardcoded[1:3], c(5, 0.75, 1234.56789))
  expect_identical(hardcoded, propensities(reactions, state, params, hardcode_params = FALSE))
})

test_that("parameters that are not finite can be hardcoded", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  state <- c(x = 10)
  params <- c(infinite = Inf, minus_infinite = -Inf, not_a_number = NaN)
  reactions <- list(
    reaction("x / infinite", c(x = +1)),
    reaction("x - minus_infinite", c(x = +1)),
    reaction("not_a_number * x", c(x = +1))
  )

  hardcoded <- propensities(reactions, state, params, hardcode_params = TRUE)

  expect_equal(hardcoded[1:2], c(0, Inf))
  expect_true(is.nan(hardcoded[[3]]))
})

test_that("a simulation gives the same result with and without hardcoded parameters", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  simulate <- function(hardcode_params) {
    initial_state <- c(x = 100)
    params <- c(k = 1, K = 2)
    reactions <- compile_reactions(
      reactions = list(reaction("k / K * x", c(x = -1))),
      state_ids = names(initial_state),
      params = params,
      hardcode_params = hardcode_params
    )
    set.seed(1)
    ssa(initial_state, reactions, final_time = 2, params = params)
  }

  hardcoded <- simulate(TRUE)
  expect_gt(nrow(hardcoded$state), 10)
  expect_equal(hardcoded$state, simulate(FALSE)$state)
  expect_equal(hardcoded$time, simulate(FALSE)$time)
})
