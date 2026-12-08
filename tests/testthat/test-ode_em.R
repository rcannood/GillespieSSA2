context("ode em")

for (i in seq_len(10)) {
  test_that(paste0("ode em produces good results, seed ", i), {
    set.seed(i)

    tau <- runif(1, .001, .2)
    noise_strength <- rbinom(1, 10, .1)

    meth <- ode_em(tau = tau, noise_strength = noise_strength)
    expect_equal(meth$name, "EM")
    expect_equal(meth$params, list(tau = tau, noise_strength = noise_strength))

    M <- sample.int(100, 1)
    N <- sample.int(26, 1)
    state <- sample.int(1000, N) %>% set_names(sample(letters, N))
    propensity <- rnorm(M, mean = 50, sd = 10) %>% pmax(0)
    nu <- Matrix::Matrix(
      sample(-5L:5L, M * N, replace = TRUE),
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
    expect_lte(sum(abs(out$firings - propensity * tau)), .01)

    expect_length(out$dstate, length(state))
    expect_is(out$dstate, "numeric")
    expected_dstate <- (nu %*% out$firings)[,1]
    if (noise_strength > 0) {
      expect_true(any(abs(out$dstate - expected_dstate) > .1))
    } else {
      expect_true(sum(abs(out$dstate - expected_dstate)) < .1)
    }

    expect_length(out$dtime, 1)
    expect_is(out$dtime, "numeric")
    expect_equal(out$dtime, tau)

    if (noise_strength > 0) {
      # the noise added to a species with abundance x is noise_strength * sqrt(x) * dW,
      # where the Wiener increment dW has mean 0 and standard deviation sqrt(tau)
      increments <- sapply(seq_len(5000), function(i) {
        out <- test_ssa_method_step(
          meth,
          state,
          propensity,
          nu
        )
        (out$dstate - expected_dstate) / noise_strength / sqrt(abs(state))
      })
      standardised <- increments / sqrt(tau)
      expect_lt(abs(mean(standardised)), .1)
      expect_equal(sd(standardised), 1, tolerance = .05)
    }
  })
}

test_that("the spread of an ode em simulation does not depend on tau", {
  # Two reactions that cancel each other out, so only the noise changes the state:
  # dx = noise_strength * sqrt(x) * dW, for which Var[x(t)] = noise_strength^2 * x(0) * t.
  initial_state <- c(x = 10000)
  noise_strength <- 2
  params <- c(k = 1)
  reactions <- compile_reactions(
    reactions = list(
      reaction("k", c(x = +1), "up"),
      reaction("k", c(x = -1), "down")
    ),
    state_ids = names(initial_state),
    params = params
  )

  set.seed(1)
  for (tau in c(.1, .01)) {
    standardised <- sapply(seq_len(400), function(i) {
      out <- ssa(
        initial_state = initial_state,
        reactions = reactions,
        params = params,
        final_time = 1,
        method = ode_em(tau = tau, noise_strength = noise_strength),
        census_interval = 0
      )
      end <- nrow(out$state)
      change <- out$state[end, "x"] - initial_state[["x"]]
      change / (noise_strength * sqrt(initial_state[["x"]] * out$time[end]))
    })
    expect_lt(abs(mean(standardised)), .25)
    expect_equal(sd(standardised), 1, tolerance = .2)
  }
})

test_that("ode em without noise is deterministic", {
  meth <- ode_em(tau = .05, noise_strength = 0)
  state <- c(x = 100, y = 50)
  propensity <- c(4, 10)
  nu <- Matrix::sparseMatrix(i = c(1, 1, 2), j = c(1, 2, 2), x = c(1L, -1L, 1L), dims = c(2, 2))

  out <- test_ssa_method_step(meth, state, propensity, nu)

  expect_equal(out$firings, propensity * .05)
  expect_equal(out$dstate, c((4 - 10) * .05, 10 * .05))
  expect_equal(out$dtime, .05)
})

