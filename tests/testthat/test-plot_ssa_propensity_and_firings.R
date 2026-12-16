test_that("plot_ssa() can plot propensities and firings in the same figure", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN
  skip_if_not_installed("ggplot2")

  set.seed(1)
  out <- ssa(
    initial_state = c(prey = 100, predators = 100),
    reactions = list(
      reaction("buf = c1 * prey; buf", c(prey = +1), name = "prey_up"),
      reaction("c2 * prey * predators", c(prey = -1, predators = +1), name = "predation"),
      reaction("c3 * predators", c(predators = -1), name = "pred_down")
    ),
    params = c(c1 = 10, c2 = 0.01, c3 = 10),
    final_time = 0.5,
    method = ssa_etl(tau = .05),
    log_propensity = TRUE,
    log_firings = TRUE,
    log_buffer = TRUE,
    verbose = FALSE
  )

  # the columns of the propensities and of the firings have the same names
  expect_equal(colnames(out$propensity), colnames(out$firings))

  g <- plot_ssa(out, propensity = TRUE, firings = TRUE, buffer = TRUE)
  expect_s3_class(g, "ggplot")

  df <- g$data
  expect_equal(nrow(df), length(out$time) * (2 + 3 + 3 + 1))
  expect_equal(
    levels(df$var),
    c("prey", "predators", "prey_up", "predation", "pred_down", "buf")
  )

  # a reaction has its own values in each of the two panels
  propensity <- df[df$type == "propensity" & df$var == "predation", ]
  firings <- df[df$type == "firings" & df$var == "predation", ]
  expect_equal(propensity$value[order(propensity$time)], unname(out$propensity[, "predation"]))
  expect_equal(firings$value[order(firings$time)], unname(out$firings[, "predation"]))

  # and it can be drawn
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_error(print(g), NA)
})
