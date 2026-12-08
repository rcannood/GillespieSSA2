# the libraries that were loaded since `before`. The total number of loaded libraries cannot be
# used for this, because libraries that are no longer in use are unloaded.
dll_paths <- function() {
  vapply(getLoadedDLLs(), function(dll) dll[["path"]], character(1), USE.NAMES = FALSE)
}
num_new_dlls <- function(before) length(setdiff(dll_paths(), before))

# the names are unusual on purpose, so that no other test compiles the same code
state <- c(compile_once_x = 1, compile_once_y = 2)
params <- c(compile_once_a = 3, compile_once_b = 5)
reactions <- list(
  reaction("compile_once_a * compile_once_x", c(compile_once_x = +1)),
  reaction("compile_once_b * compile_once_y", c(compile_once_y = +1)),
  reaction("buf = compile_once_a + compile_once_b; buf * buf", c(compile_once_x = -1)),
  reaction("compile_once_x + compile_once_y", c(compile_once_y = -1)),
  reaction("compile_once_a / compile_once_b", c(compile_once_x = +1))
)
expected <- c(3, 10, 64, 3, .6)

test_that("several propensity functions are compiled into one shared library", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  before <- dll_paths()

  # six lines of code in functions of at most two lines
  comp_reac <- compile_reactions(reactions, names(state), params, fun_by = 2L)

  expect_length(comp_reac$function_pointers, 3)
  expect_equal(num_new_dlls(before), 1)
  expect_equal(test_propensity_calculation(comp_reac, params, state, 0)$propensity, expected)
})

test_that("compiling the same reactions again does not load another shared library", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  first <- compile_reactions(reactions, names(state), params)
  before <- dll_paths()

  second <- compile_reactions(reactions, names(state), params)

  expect_equal(num_new_dlls(before), 0)
  expect_equal(test_propensity_calculation(second, params, state, 0)$propensity, expected)

  # parameters are passed when the simulation runs, so other values need no new code either
  other_params <- params * 2
  third <- compile_reactions(reactions, names(state), other_params)

  expect_equal(num_new_dlls(before), 0)
  expect_equal(
    test_propensity_calculation(third, other_params, state, 0)$propensity,
    c(6, 20, 256, 3, .6)
  )
})

test_that("hardcoded parameters are compiled again when their values change", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  before <- dll_paths()

  first <- compile_reactions(reactions, names(state), params, hardcode_params = TRUE)
  again <- compile_reactions(reactions, names(state), params, hardcode_params = TRUE)
  expect_equal(num_new_dlls(before), 1)

  other_params <- params * 2
  second <- compile_reactions(reactions, names(state), other_params, hardcode_params = TRUE)
  expect_equal(num_new_dlls(before), 2)

  # each one uses the values it was compiled with
  expect_equal(test_propensity_calculation(first, params, state, 0)$propensity, expected)
  expect_equal(test_propensity_calculation(again, params, state, 0)$propensity, expected)
  expect_equal(
    test_propensity_calculation(second, other_params, state, 0)$propensity,
    c(6, 20, 256, 3, .6)
  )
})

test_that("ssa() can be called repeatedly with reactions that were not precompiled", {
  simulate <- function() {
    ssa(
      initial_state = c(compile_once_z = 10),
      reactions = list(reaction("compile_once_k * compile_once_z", c(compile_once_z = -1))),
      params = c(compile_once_k = 1),
      final_time = 1
    )
  }

  set.seed(1)
  first <- simulate()
  before <- dll_paths()

  for (i in 1:5) {
    set.seed(1)
    out <- simulate()
    expect_equal(out$state, first$state)
  }
  expect_equal(num_new_dlls(before), 0)
})
