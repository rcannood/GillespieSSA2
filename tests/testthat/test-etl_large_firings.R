test_that("ssa_etl() can fire a reaction more often than fits in an integer", {
  set.seed(1)

  # one reaction that is expected to fire 1e12 times in this step,
  # which is more than the largest integer (about 2.1e9)
  out <- test_ssa_method_step(
    ssa_etl(tau = 1),
    state = c(a = 0, b = 0),
    propensity = 1e12,
    nu = Matrix::Matrix(c(2L, -1L), nrow = 2, sparse = TRUE)
  )

  # a Poisson distribution with this mean has a standard deviation of 1e6
  expect_equal(out$firings, 1e12, tolerance = 1e-4)
  expect_equal(out$firings, round(out$firings))
  expect_equal(out$dstate, c(2, -1) * out$firings)
  expect_equal(out$dtime, 1)
})

test_that("ssa_etl() gives the same firings as before for small numbers", {
  propensity <- c(5, 0, 120)
  nu <- Matrix::Matrix(c(1L, 0L, -1L, 1L, 0L, -2L), nrow = 2, sparse = TRUE)

  set.seed(42)
  out <- test_ssa_method_step(ssa_etl(tau = .1), c(a = 10, b = 10), propensity, nu)

  set.seed(42)
  expected <- rpois(3, propensity * .1)

  expect_equal(out$firings, expected)
  expect_equal(out$dstate, (nu %*% expected)[, 1])
})
