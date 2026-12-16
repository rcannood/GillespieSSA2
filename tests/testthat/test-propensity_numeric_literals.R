test_that("numbers in a propensity function are left intact", {
  state <- c(x = 2)
  params <- c(k = 3)
  reactions <- list(
    reaction("1e-3 * x", c(x = +1), name = "exponent"),
    reaction("2.5E3 * x", c(x = +1), name = "capital_exponent"),
    reaction("x*1.5e+2", c(x = +1), name = "signed_exponent"),
    reaction(".5e1 * x + 1.e1", c(x = +1), name = "leading_and_trailing_dot"),
    reaction("x * 10L", c(x = +1), name = "integer_suffix"),
    reaction("0x10 * x", c(x = +1), name = "hexadecimal"),
    reaction("k * 2 * x / 4.0", c(x = +1), name = "plain")
  )

  comp_reac <- compile_reactions(reactions, state_ids = names(state), params = params)
  out <- test_propensity_calculation(comp_reac, params, state, 0)

  expect_equal(out$propensity, c(0.002, 5000, 300, 20, 20, 32, 3))
})

test_that("a large number in a formula compiles", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  # R writes 100000 as 1e+05 when it turns the formula into text
  state <- c(x = 2)
  reac <- reaction(~ 100000 * x, c(x = +1))
  expect_equal(reac$propensity, "1e+05 * x")

  comp_reac <- compile_reactions(list(reac), state_ids = names(state), params = numeric(0))
  out <- test_propensity_calculation(comp_reac, numeric(0), state, 0)

  expect_equal(out$propensity, 200000)
})

test_that("names can contain digits and letters that also occur in numbers", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  state <- c(e = 2, x1e3 = 5, E_1 = 7)
  params <- c(L = 3, e2 = 11)
  reactions <- list(
    reaction("e * L", c(e = +1), name = "r1e3"),
    reaction("buf1e = x1e3 * e2; buf1e + E_1", c(e = +1), name = "E2")
  )

  comp_reac <- compile_reactions(reactions, state_ids = names(state), params = params)

  expect_equal(comp_reac$reaction_ids, c("r1e3", "E2"))
  expect_equal(comp_reac$buffer_ids, "buf1e")

  out <- test_propensity_calculation(comp_reac, params, state, 0)
  expect_equal(out$propensity, c(6, 62))
  expect_equal(out$buffer, 55)
})

test_that("names can start with an underscore", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  state <- c("_x" = 2)
  params <- c("_k" = 3)
  reactions <- list(
    reaction("_buf = _k * _x; _buf * 2", c("_x" = +1), name = "_reaction")
  )

  comp_reac <- compile_reactions(reactions, state_ids = names(state), params = params)

  expect_equal(comp_reac$reaction_ids, "_reaction")
  expect_equal(comp_reac$buffer_ids, "_buf")

  out <- test_propensity_calculation(comp_reac, params, state, 0)
  expect_equal(out$propensity, 12)
  expect_equal(out$buffer, 6)
})

test_that("names that start with a digit are rejected", {
  # a state or parameter called "2" would replace every 2 in the propensity functions
  expect_error(reaction("k * x", c(x = +1), name = "1st"), "may not start with a digit")
  expect_error(reaction("k * x", c("2" = +1)), "may not start with a digit")
  expect_error(reaction("k * x", c(x = +1, "2x" = -1)), "may not start with a digit")

  reactions <- list(reaction("k * 2 * x", c(x = +1)))
  expect_error(
    compile_reactions(reactions, state_ids = c("x", "2"), params = c(k = 1)),
    "may not start with a digit: '2'"
  )
  expect_error(
    compile_reactions(reactions, state_ids = "x", params = c(k = 1, "2" = 5, "3rd" = 1)),
    "may not start with a digit: '2', '3rd'"
  )
  expect_error(
    compile_reactions(reactions, state_ids = "x", params = c(k = 1), buffer_ids = "1buf"),
    "may not start with a digit: '1buf'"
  )

  # digits elsewhere in a name are fine
  expect_s3_class(reaction("k1 * x2", c(x2 = +1), name = "r_1"), "SSA_reaction")
})
