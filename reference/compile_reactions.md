# Precompile the reactions

By precompiling the reactions, you can run multiple SSA simulations
repeatedly without having to recompile the reactions every time.

## Usage

``` r
compile_reactions(
  reactions,
  state_ids,
  params,
  buffer_ids = NULL,
  hardcode_params = FALSE,
  fun_by = 10000L,
  debug = FALSE
)
```

## Arguments

- reactions:

  '[reaction](https://rcannood.github.io/GillespieSSA2/reference/reaction.md)'
  A list of multiple
  [`reaction()`](https://rcannood.github.io/GillespieSSA2/reference/reaction.md)
  objects.

- state_ids:

  `[character]` The names of the states in the correct order.

- params:

  `[named numeric]` Constants that are used in the propensity functions.

- buffer_ids:

  `[character]` The order of any buffer calculations that are made as
  part of the propensity functions.

- hardcode_params:

  `[logical]` Whether or not to hardcode the values of `params` in the
  compilation of the propensity functions. Setting this to `TRUE` will
  result in a minor increase in performance. The values are then fixed
  when the reactions are compiled: passing other values of `params` to
  [`ssa()`](https://rcannood.github.io/GillespieSSA2/reference/ssa.md)
  afterwards has no effect on these reactions.

- fun_by:

  `[integer]` Combine this number of propensity functions into one
  function.

- debug:

  `[logical]` Whether to print the resulting C++ code before compiling.

## Value

A list of objects solely to be used by
[`ssa()`](https://rcannood.github.io/GillespieSSA2/reference/ssa.md).

- `x[["state_change"]]`: A sparse matrix of reaction effects.

- `x[["reaction_ids"]]`: The names of the reactions.

- `x[["buffer_ids"]]`: A set of buffer variables found in the propensity
  functions.

- `x[["buffer_size"]]`: The minimum size of the buffer required.

- `x[["function_pointers"]]`: A list of compiled propensity functions.

- `x[["hardcode_params"]]`: Whether the parameters were hard coded into
  the source code.\`

## Details

The propensity functions are compiled into a shared library, which stays
loaded until the end of the R session. R can only load a limited number
of shared libraries (see
[`dyn.load()`](https://rdrr.io/r/base/dynload.html)), so reactions that
were already compiled during the session are not compiled again:
compiling the same reactions a second time, or passing them to
[`ssa()`](https://rcannood.github.io/GillespieSSA2/reference/ssa.md)
without precompiling them, reuses the first result. With
`hardcode_params = TRUE` the values of the parameters are part of the
compiled code, and every new set of values needs a shared library of its
own.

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

compiled_reactions <- compile_reactions(
  reactions = reactions,
  state_ids = names(initial_state),
  params = params
)

out <-
  ssa(
    initial_state = initial_state,
    reactions = compiled_reactions,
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
#> Loading required namespace: ggplot2
#> Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
#> ℹ Please use tidy evaluation idioms with `aes()`.
#> ℹ See also `vignette("ggplot2-in-packages")` for more information.
#> ℹ The deprecated feature was likely used in the GillespieSSA2 package.
#>   Please report the issue at
#>   <https://github.com/rcannood/GillespieSSA2/issues>.

# }
```
