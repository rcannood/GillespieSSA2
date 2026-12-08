context("ssa btl")

for (i in seq_len(10)) {
  test_that(paste0("ssa btl produces good results, seed ", i), {
    set.seed(i)
    mean_firings <- rnorm(1, mean = 10, sd = 2) %>% pmax(1)

    meth <- ssa_btl(mean_firings = mean_firings)
    expect_equal(meth$name, "BTL")
    expect_equal(meth$params, list(mean_firings = mean_firings))

    M <- sample.int(100, 1)
    N <- sample.int(26, 1)
    state <- sample.int(100, N) %>% set_names(sample(letters, N))
    propensity <- sample.int(1000, M) %>% pmax(20)
    nu <- Matrix::Matrix(
      rbinom(M * N, 100, .001) * sample(c(-1, +1), M * N, replace = TRUE, prob = c(.05, .95)),
      nrow = N,
      sparse = TRUE
    )

    out <- test_ssa_method_step(
      meth,
      state,
      propensity,
      nu
    )

    expect_length(out$firings, length(propensity))
    expect_is(out$firings, "numeric")
    expect_true(all(out$firings >= 0))

    expect_length(out$dstate, length(state))
    expect_is(out$dstate, "numeric")
    expected_dstate <- (nu %*% out$firings)[,1]
    expect_equal(out$dstate, expected_dstate)

    expect_length(out$dtime, 1)
    expect_is(out$dtime, "numeric")
    expected_tau <- mean_firings / sum(propensity)
    expect_equal(out$dtime, expected_tau)

    firings <- lapply(seq_len(1000), function(i) {
      out <- test_ssa_method_step(
        meth,
        state,
        propensity,
        nu
      )
      out$firings
    })

    avg_firings <- Reduce(`+`, firings) / length(firings)
    exp_firings <- propensity * expected_tau
    expect_equivalent(avg_firings, exp_firings, tolerance = 1)

    expect_true(all(out$dstate + state >= 0))
  })
}

test_that("ssa btl never fires a reaction more often than its reactants allow", {
  # one reaction X -> 0 with X = 5 and an expected number of firings of 10:
  # the binomial limit is 5 and its probability is capped at 1
  nu <- Matrix::sparseMatrix(i = 1, j = 1, x = -1, dims = c(1, 1))
  meth <- ssa_btl(mean_firings = 10)

  set.seed(1)
  firings <- suppressWarnings(vapply(
    seq_len(200),
    function(i) test_ssa_method_step(meth, 5, 100, nu)$firings,
    numeric(1)
  ))
  expect_true(all(firings == 5))

  expect_warning(test_ssa_method_step(meth, 5, 100, nu), "mean_firings")
})

test_that("ssa btl draws binomial firings when a reactant is limiting", {
  # X = 20 and an expected number of firings of 10: Binomial(20, 0.5),
  # which has variance 5 (an unbounded Poisson draw has variance 10)
  nu <- Matrix::sparseMatrix(i = 1, j = 1, x = -1, dims = c(1, 1))
  meth <- ssa_btl(mean_firings = 10)

  set.seed(1)
  firings <- vapply(
    seq_len(4000),
    function(i) test_ssa_method_step(meth, 20, 20, nu)$firings,
    numeric(1)
  )
  expect_true(all(firings <= 20))
  expect_lt(abs(mean(firings) - 10), 0.3)
  expect_gt(var(firings), 4)
  expect_lt(var(firings), 6.5)
})

test_that("ssa btl shares a reactant between the reactions that consume it", {
  # X -> 0 and 2 X -> 0 compete for X = 7
  nu <- Matrix::sparseMatrix(i = c(1, 1), j = c(1, 2), x = c(-1, -2), dims = c(1, 2))
  meth <- ssa_btl(mean_firings = 10)

  set.seed(1)
  dstate <- suppressWarnings(vapply(
    seq_len(500),
    function(i) test_ssa_method_step(meth, 7, c(30, 30), nu)$dstate,
    numeric(1)
  ))
  expect_true(all(7 + dstate >= 0))
})

test_that("ssa btl does not bound reactions that consume nothing", {
  # 0 -> X with an expected number of firings of 10: Poisson(10)
  nu <- Matrix::sparseMatrix(i = 1, j = 1, x = 1, dims = c(1, 1))
  meth <- ssa_btl(mean_firings = 10)

  set.seed(1)
  firings <- vapply(
    seq_len(4000),
    function(i) test_ssa_method_step(meth, 0, 20, nu)$firings,
    numeric(1)
  )
  expect_lt(abs(mean(firings) - 10), 0.3)
  expect_gt(var(firings), 8.5)
  expect_lt(var(firings), 11.5)
})

test_that("a simulation with ssa btl does not reach negative states", {
  set.seed(1)
  for (i in seq_len(20)) {
    out <- suppressWarnings(ssa(
      initial_state = c(X = 5),
      reactions = list(reaction("k", c(X = -1), "decay")),
      params = c(k = 100),
      final_time = 0.5,
      method = ssa_btl(mean_firings = 10),
      stop_on_neg_state = TRUE
    ))
    expect_true(all(out$state >= 0))
    expect_false(out$stats$negative_state)
    expect_equal(unname(out$state[nrow(out$state), "X"]), 0)
  }
})

test_that("ssa btl warns only once per simulation", {
  set.seed(1)
  warnings <- character()
  withCallingHandlers(
    ssa(
      initial_state = c(X = 5),
      reactions = list(reaction("k", c(X = -1), "decay")),
      params = c(k = 100),
      final_time = 0.5,
      method = ssa_btl(mean_firings = 10)
    ),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(warnings, 1)
  expect_match(warnings, "mean_firings")
})
