# boilerplate function but allows for parameter name auto completion
#' @importFrom methods new
create_simulation <- function(
  compiled_reactions,
  params = numeric(0),
  method_ptr = ssa_exact()$factory(),
  initial_state,
  census_interval = 0,
  log_propensity = FALSE,
  log_firings = FALSE,
  log_buffer = FALSE,
  stop_on_neg_state = TRUE,
  final_time,
  max_walltime = Inf,
  sim_name = NA_character_,
  verbose = FALSE,
  console_interval = 1
) {
  # create new simulation object
  sim <- new(SSA_simulation)

  # set propensity functions
  sim$initialise(
    compiled_reactions$function_pointers,
    params,
    compiled_reactions$buffer_size,
    method_ptr,
    initial_state,
    compiled_reactions$state_change@i,
    compiled_reactions$state_change@p,
    compiled_reactions$state_change@x,
    census_interval,
    log_propensity,
    log_firings,
    log_buffer,
    stop_on_neg_state,
    final_time,
    max_walltime,
    sim_name,
    verbose,
    console_interval
  )
  # make sure these pointers do not get GCed
  attr(sim, "prop_ptr") <- compiled_reactions$function_pointers
  attr(sim, "method_ptr") <- method_ptr

  sim$reset()

  sim
}


#' Invoking the stochastic simulation algorithm
#'
#' Main interface function to the implemented \acronym{SSA} methods. Runs a
#' single realization of a predefined system. For a detailed explanation
#' on how to set up your first \acronym{SSA} system, check the introduction
#' vignette: `vignette("an_introduction", package = "GillespieSSA2")`.
#' If you're transitioning from \pkg{GillespieSSA} to \pkg{GillespieSSA2},
#' check out the corresponding vignette:
#' `vignette("converting_from_GillespieSSA", package = "GillespieSSA2")`.
#'
#' Substantial improvements in speed and accuracy can be obtained by
#' adjusting the additional (and optional) `ssa` arguments. By default
#' `ssa` uses conservative parameters (o.a. [ssa_exact()]) which prioritise
#' computational accuracy over computational speed.
#'
#' Approximate methods ([ssa_etl()] and [ssa_btl()]) are not fool proof!
#' Some tweaking might be required for a stochastic model to run appropriately.
#'
#' @section Limitations:
#'
#' * **Negative states.** A step of an approximate method can remove more individuals than there are.
#'   With `stop_on_neg_state = TRUE` (the default) the simulation stops when that happens.
#'   With `stop_on_neg_state = FALSE` the negative values are set to 0 and the simulation continues.
#'   Individuals are then created out of nothing, so quantities that the reactions should conserve
#'   are no longer conserved. `out$stats$negative_state` tells whether this happened.
#'   A smaller step size makes it less likely.
#' * **Zero propensities.** The simulation stops as soon as all propensities are zero, because no
#'   reaction can fire any more. This also happens when the propensity functions depend on `time`
#'   and would have become positive again later on.
#' * **Propensities that depend on time.** The propensities are calculated after each step and are
#'   kept constant until the next one. With [ssa_exact()], the waiting time until the next reaction
#'   is therefore drawn with the propensities at the time of the previous reaction, which is an
#'   approximation when they change over time.
#' * **Recorded times.** With [ssa_exact()], a census records the state at the census time, and the
#'   simulation ends at `final_time`. With the other methods, a census records the state after the
#'   first step that reaches or passes the census time, together with the time of that step. Their
#'   recorded times are only multiples of `census_interval` when the step size divides it, and
#'   their last step can end after `final_time`.
#'
#' @param initial_state `[named numeric vector]` The initial state to start the simulation with.
#' @param reactions A list of reactions, see [reaction()].
#' @param final_time `[numeric]` The final simulation time.
#' @param params `[named numeric vector]` Constant parameters to be used in the propensity functions.
#'   Can be left out if the propensity functions do not use any parameters.
#' @param method `[ssa_method]`] Which SSA algorithm to use. Must be one of: [ssa_exact()],
#'   [ssa_btl()], or [ssa_etl()].
#' @param census_interval `[numeric]` The approximate interval between recording the state of the system.
#'   Setting this parameter to `0` will cause each state to be recorded, and
#'   to `Inf` will cause only the end state to be recorded.
#' @param stop_on_neg_state `[logical]` Whether or not to stop the simulation when
#'   the a negative value in the state has occured. This can occur, for instance, in the [ssa_etl()]
#'   method.
#' @param max_walltime `[numeric]` The maximum duration (in seconds) that the
#'   simulation is allowed to run for before terminated.
#' @param log_propensity `[logical]` Whether or not to store the propensity values at each census.
#' @param log_firings `[logical]` Whether or not to store number of firings of each reaction between censuses.
#' @param log_buffer `[logical]` Whether or not to store the buffer at each census.
#' @param verbose `[logical]` If `TRUE`, intermediary information pertaining to the simulation will be displayed.
#' @param console_interval `[numeric]` The approximate interval between intermediary information outputs.
#' @param sim_name `[character]` An optional name for the simulation.
#' @param return_simulator Whether to return the simulator itself, instead of the output.
#'
#' @seealso [GillespieSSA2] for a high level explanation of the package
#'
#' @return Returns a list containing the output of the simulation:
#'
#' * `out[["time"]]`: `[numeric]` The simulation time at which a census was performed.
#' * `out[["state"]]`: `[numeric matrix]` The number of individuals at those time points.
#' * `out[["propensity"]]`: `[numeric matrix]` If `log_propensity` is `TRUE`, the propensity value of each reaction at each time point.
#' * `out[["firings"]]`: `[numeric matrix]` If `log_firings` is `TRUE`, the number of firings between two time points.
#' * `out[["buffer"]]`: `[numeric matrix]` If `log_buffer` is `TRUE`, the buffer values at each time point.
#' * `out[["stats"]]`: `[data frame]` Various stats:
#'   - `$method`: The name of the SSA method used.
#'   - `$sim_name`: The name of the simulation, if provided.
#'   - `$sim_time_exceeded`: Whether the simulation stopped because the final simulation time was reached.
#'   - `$all_zero_state`: Whether an extinction has occurred.
#'   - `$negative_state`: Whether a negative state has occurred. If an SSA method other than `ssa_etl()` is used, this indicates a mistake in the provided reaction effects.
#'   - `$all_zero_propensity`: Whether the simulation stopped because all propensity values are zero.
#'   - `$nonfinite_propensity`: Whether the simulation stopped because a propensity value was infinite or not a number. If so, there is likely a mistake in the provided reaction propensity functions, such as a division by zero.
#'   - `$negative_propensity`: Whether a negative propensity value has occurred. If so, there is likely a mistake in the provided reaction propensity functions.
#'   - `$walltime_exceeded`: Whether the simulation stopped because the maximum execution time has been reached.
#'   - `$walltime_elapsed`: The duration of the simulation.
#'   - `$num_steps`: The number of steps performed.
#'   - `$dtime_mean`: The mean time increment per step.
#'   - `$dtime_sd`: THe standard deviation of time increments.
#'   - `$firings_mean`: The mean number of firings per step.
#'   - `$firings_sd`: The standard deviation of the number of firings.
#'
#' A warning is given when the simulation ends before `final_time` because a propensity became negative
#' or was not a finite number, because a state became negative while `stop_on_neg_state` is `TRUE`,
#' or because `max_walltime` was reached.
#' The output then only covers the time up to that point. There is no warning when the simulation ends
#' early because none of the reactions can fire any more.
#'
#' @examples
#' \donttest{
#' initial_state <- c(prey = 1000, predators = 1000)
#' params <- c(c1 = 10, c2 = 0.01, c3 = 10)
#' reactions <- list(
#'   #        propensity function     effects                       name for reaction
#'   reaction(~c1 * prey,             c(prey = +1),                 "prey_up"),
#'   reaction(~c2 * prey * predators, c(prey = -1, predators = +1), "predation"),
#'   reaction(~c3 * predators,        c(predators = -1),            "pred_down")
#' )
#'
#' out <-
#'   ssa(
#'     initial_state = initial_state,
#'     reactions = reactions,
#'     params = params,
#'     method = ssa_exact(),
#'     final_time = 5,
#'     census_interval = .001,
#'     verbose = TRUE
#'   )
#'
#' plot_ssa(out)
#' }
#'
#' @export
#'
#' @importFrom methods is
#' @importFrom dynutils is_sparse inherit_default_params
#' @importFrom purrr is_scalar_double is_scalar_logical is_scalar_integer is_scalar_character
ssa <- dynutils::inherit_default_params(
  list(create_simulation),
  function(
    initial_state,
    reactions,
    final_time,
    params,
    method = ssa_exact(),
    census_interval,
    stop_on_neg_state,
    max_walltime,
    log_propensity,
    log_firings,
    log_buffer,
    verbose,
    console_interval,
    sim_name,
    return_simulator = FALSE
  ) {

    # check parameters
    assert_that(
      # initial state
      is.numeric(initial_state),
      !is.null(names(initial_state)),
      !any(c("state", "time", "params") %in% names(initial_state)),

      # params
      is.numeric(params),
      length(params) == 0 || !is.null(names(params)),
      !any(c("state", "time", "params") %in% names(params)),
      !any(duplicated(c(names(initial_state), names(params)))),

      # method
      is(method, "SSA_method"),

      # vector arguments
      is_scalar_double(final_time), final_time >= 0,
      is_scalar_double(census_interval), census_interval >= 0,
      is_scalar_double(max_walltime), max_walltime >= 0,
      is_scalar_double(console_interval), console_interval >= 0,
      is_scalar_logical(log_propensity),
      is_scalar_logical(log_firings),
      is_scalar_logical(log_buffer),
      is_scalar_logical(verbose),
      is_scalar_character(sim_name)
    )

    assert_that(
      all(is.finite(initial_state)),
      msg = "`initial_state` may not contain missing or infinite values"
    )
    assert_that(
      !anyNA(params),
      msg = "`params` may not contain missing values"
    )

    # compile propensity functions if this has not been done already
    compiled_reactions <-
      if (is.list(reactions) && !is(reactions, "SSA_reactions")) {
        compile_reactions(
          reactions = reactions,
          state_ids = names(initial_state),
          params = params
        )
      } else {
        reactions
      }

    assert_that(is(compiled_reactions, "SSA_reactions"))

    # create new simulation object
    sim <- create_simulation(
      compiled_reactions = compiled_reactions,
      params = params,
      method_ptr = method$factory(),
      initial_state = initial_state,
      census_interval = census_interval,
      log_propensity = log_propensity,
      log_firings = log_firings,
      log_buffer = log_buffer,
      stop_on_neg_state = stop_on_neg_state,
      final_time = final_time,
      max_walltime = max_walltime,
      sim_name = sim_name,
      verbose = verbose,
      console_interval = console_interval
    )

    if (!return_simulator) {
      # run simulation
      sim$run()
      warn_early_stop(sim)

      return_output(sim, initial_state, compiled_reactions)
    } else {
      sim
    }
  }
)

# Warn if the simulation ended before its final time for a reason that makes the output
# incomplete. Running out of reactions that can fire is not such a reason.
warn_early_stop <- function(sim) {
  if (sim$sim_time >= sim$final_time) {
    return(invisible(FALSE))
  }

  # a negative state comes first: it usually makes a propensity negative as well
  reason <-
    if (sim$negative_state && sim$stop_on_neg_state) {
      paste0(
        "a state became negative. Use a smaller step, or set `stop_on_neg_state = FALSE` ",
        "to replace negative values by 0 and continue."
      )
    } else if (sim$nonfinite_propensity) {
      paste0(
        "a propensity was not a finite number, for instance because of a division by zero. ",
        "This points to a mistake in the propensity functions."
      )
    } else if (sim$negative_propensity) {
      "a propensity became negative. This points to a mistake in the propensity functions."
    } else if (!sim$all_zero_propensity) {
      paste0("the maximum wall time (`max_walltime`) of ", sim$max_walltime, " seconds was reached.")
    } else {
      NULL
    }

  if (is.null(reason)) {
    return(invisible(FALSE))
  }

  warning(
    "The simulation stopped at time ", signif(sim$sim_time, 6), " instead of ", sim$final_time,
    " because ", reason,
    call. = FALSE
  )
  invisible(TRUE)
}

return_output <- function(sim, initial_state, compiled_reactions) {
  output <- list(
    time = sim$output_time,
    state = sim$output_state,
    propensity = sim$output_propensity,
    firings = sim$output_firings,
    buffer = sim$output_buffer,
    stats = sim$get_statistics()
  )

  # set colnames of objects
  colnames(output$state) <- names(initial_state)
  if (sim$log_propensity) {
    colnames(output$propensity) <- compiled_reactions$reaction_ids
  }
  if (sim$log_buffer) {
    colnames(output$buffer) <- compiled_reactions$buffer_ids
  }
  if (sim$log_firings) {
    colnames(output$firings) <- compiled_reactions$reaction_ids
  }

  class(output) <- "ssa"#c("ssa", "list")

  output
}
