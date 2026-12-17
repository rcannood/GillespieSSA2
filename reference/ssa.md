# Invoking the stochastic simulation algorithm

Main interface function to the implemented SSA methods. Runs a single
realization of a predefined system. For a detailed explanation on how to
set up your first SSA system, check the introduction vignette:
[`vignette("an_introduction", package = "GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/an_introduction.md).
If you're transitioning from GillespieSSA to GillespieSSA2, check out
the corresponding vignette:
[`vignette("converting_from_GillespieSSA", package = "GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/converting_from_GillespieSSA.md).

## Usage

``` r
ssa(
  initial_state,
  reactions,
  final_time,
  params = numeric(0),
  method = ssa_exact(),
  census_interval = 0,
  stop_on_neg_state = TRUE,
  max_walltime = Inf,
  log_propensity = FALSE,
  log_firings = FALSE,
  log_buffer = FALSE,
  verbose = FALSE,
  console_interval = 1,
  sim_name = NA_character_,
  return_simulator = FALSE
)
```

## Arguments

- initial_state:

  `[named numeric vector]` The initial state to start the simulation
  with.

- reactions:

  A list of reactions, see
  [`reaction()`](https://rcannood.github.io/GillespieSSA2/reference/reaction.md).

- final_time:

  `[numeric]` The final simulation time.

- params:

  `[named numeric vector]` Constant parameters to be used in the
  propensity functions. Can be left out if the propensity functions do
  not use any parameters.

- method:

  `[ssa_method]`\] Which SSA algorithm to use. Must be one of:
  [`ssa_exact()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_exact.md),
  [`ssa_btl()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_btl.md),
  or
  [`ssa_etl()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_etl.md).

- census_interval:

  `[numeric]` The approximate interval between recording the state of
  the system. Setting this parameter to `0` will cause each state to be
  recorded, and to `Inf` will cause only the end state to be recorded.

- stop_on_neg_state:

  `[logical]` Whether or not to stop the simulation when the a negative
  value in the state has occured. This can occur, for instance, in the
  [`ssa_etl()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_etl.md)
  method.

- max_walltime:

  `[numeric]` The maximum duration (in seconds) that the simulation is
  allowed to run for before terminated.

- log_propensity:

  `[logical]` Whether or not to store the propensity values at each
  census.

- log_firings:

  `[logical]` Whether or not to store number of firings of each reaction
  between censuses.

- log_buffer:

  `[logical]` Whether or not to store the buffer at each census.

- verbose:

  `[logical]` If `TRUE`, intermediary information pertaining to the
  simulation will be displayed.

- console_interval:

  `[numeric]` The approximate interval between intermediary information
  outputs.

- sim_name:

  `[character]` An optional name for the simulation.

- return_simulator:

  Whether to return the simulator itself, instead of the output.

## Value

Returns a list containing the output of the simulation:

- `out[["time"]]`: `[numeric]` The simulation time at which a census was
  performed.

- `out[["state"]]`: `[numeric matrix]` The number of individuals at
  those time points.

- `out[["propensity"]]`: `[numeric matrix]` If `log_propensity` is
  `TRUE`, the propensity value of each reaction at each time point.

- `out[["firings"]]`: `[numeric matrix]` If `log_firings` is `TRUE`, the
  number of firings between two time points.

- `out[["buffer"]]`: `[numeric matrix]` If `log_buffer` is `TRUE`, the
  buffer values at each time point.

- `out[["stats"]]`: `[data frame]` Various stats:

  - `$method`: The name of the SSA method used.

  - `$sim_name`: The name of the simulation, if provided.

  - `$sim_time_exceeded`: Whether the simulation stopped because the
    final simulation time was reached.

  - `$all_zero_state`: Whether an extinction has occurred.

  - `$negative_state`: Whether a negative state has occurred. If an SSA
    method other than
    [`ssa_etl()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_etl.md)
    is used, this indicates a mistake in the provided reaction effects.

  - `$all_zero_propensity`: Whether the simulation stopped because all
    propensity values are zero.

  - `$nonfinite_propensity`: Whether the simulation stopped because a
    propensity value was infinite or not a number. If so, there is
    likely a mistake in the provided reaction propensity functions, such
    as a division by zero.

  - `$negative_propensity`: Whether a negative propensity value has
    occurred. If so, there is likely a mistake in the provided reaction
    propensity functions.

  - `$walltime_exceeded`: Whether the simulation stopped because the
    maximum execution time has been reached.

  - `$walltime_elapsed`: The duration of the simulation.

  - `$num_steps`: The number of steps performed.

  - `$dtime_mean`: The mean time increment per step.

  - `$dtime_sd`: THe standard deviation of time increments.

  - `$firings_mean`: The mean number of firings per step.

  - `$firings_sd`: The standard deviation of the number of firings.

A warning is given when the simulation ends before `final_time` because
a propensity became negative or was not a finite number, because a state
became negative while `stop_on_neg_state` is `TRUE`, or because
`max_walltime` was reached. The output then only covers the time up to
that point. There is no warning when the simulation ends early because
none of the reactions can fire any more.

## Details

Substantial improvements in speed and accuracy can be obtained by
adjusting the additional (and optional) `ssa` arguments. By default
`ssa` uses conservative parameters (o.a.
[`ssa_exact()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_exact.md))
which prioritise computational accuracy over computational speed.

Approximate methods
([`ssa_etl()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_etl.md)
and
[`ssa_btl()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_btl.md))
are not fool proof! Some tweaking might be required for a stochastic
model to run appropriately.

## Limitations

- **Negative states.** A step of an approximate method can remove more
  individuals than there are. With `stop_on_neg_state = TRUE` (the
  default) the simulation stops when that happens. With
  `stop_on_neg_state = FALSE` the negative values are set to 0 and the
  simulation continues. Individuals are then created out of nothing, so
  quantities that the reactions should conserve are no longer conserved.
  `out$stats$negative_state` tells whether this happened. A smaller step
  size makes it less likely.

- **Zero propensities.** The simulation stops as soon as all
  propensities are zero, because no reaction can fire any more. This
  also happens when the propensity functions depend on `time` and would
  have become positive again later on.

- **Propensities that depend on time.** The propensities are calculated
  after each step and are kept constant until the next one. With
  [`ssa_exact()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_exact.md),
  the waiting time until the next reaction is therefore drawn with the
  propensities at the time of the previous reaction, which is an
  approximation when they change over time.

- **Recorded times.** With
  [`ssa_exact()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_exact.md),
  a census records the state at the census time, and the simulation ends
  at `final_time`. With the other methods, a census records the state
  after the first step that reaches or passes the census time, together
  with the time of that step. Their recorded times are only multiples of
  `census_interval` when the step size divides it, and their last step
  can end after `final_time`.

## See also

[GillespieSSA2](https://rcannood.github.io/GillespieSSA2/reference/GillespieSSA2.md)
for a high level explanation of the package

## Examples

``` r
# \donttest{
initial_state <- c(prey = 1000, predators = 1000)
params <- c(c1 = 10, c2 = 0.01, c3 = 10)
reactions <- list(
  #        propensity function     effects                       name for reaction
  reaction(~c1 * prey,             c(prey = +1),                 "prey_up"),
  reaction(~c2 * prey * predators, c(prey = -1, predators = +1), "predation"),
  reaction(~c3 * predators,        c(predators = -1),            "pred_down")
)

out <-
  ssa(
    initial_state = initial_state,
    reactions = reactions,
    params = params,
    method = ssa_exact(),
    final_time = 5,
    census_interval = .001,
    verbose = TRUE
  )
#> Running SSA exact with console output every 1 seconds
#> walltime: 0, sim_time: 0
#> SSA finished!

plot_ssa(out)

# }
```
