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

test_that("plot_ssa() does not use deprecated functions", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  # a call to a deprecated function is an error with this option, instead of a warning that is
  # only given once in a while
  old <- options(lifecycle_verbosity = "error")
  on.exit(options(old))

  expect_error(plot_ssa(out, propensity = TRUE, buffer = TRUE), NA)
  expect_error(plot_ssa(out, state = FALSE, firings = TRUE, geom = "step"), NA)
})

test_that("plot_ssa() plots one value per variable and time point", {
  skip_if_not_installed("ggplot2")

  g <- plot_ssa(out, propensity = TRUE, buffer = TRUE)
  df <- g$data

  expect_equal(nrow(df), length(out$time) * (2 + 3 + 1))
  expect_equal(levels(df$type), c("state", "propensity", "firings", "buffer"))
  expect_equal(
    levels(df$var),
    c("prey", "predators", "prey_up", "predation", "pred_down", "buf")
  )

  prey <- df[df$type == "state" & df$var == "prey", ]
  expect_equal(prey$value[order(prey$time)], unname(out$state[, "prey"]))

  predation <- df[df$type == "propensity" & df$var == "predation", ]
  expect_equal(predation$value[order(predation$time)], unname(out$propensity[, "predation"]))

  # only the requested panels are drawn
  g <- plot_ssa(out, state = FALSE, firings = TRUE)
  expect_equal(as.character(unique(g$data$type)), "firings")
  expect_equal(nrow(g$data), length(out$time) * 3)
})
