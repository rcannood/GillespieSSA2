# Kermack-McKendrick SIR model

The Kermack-McKendrick SIR model (Brown et al. 1993) is defined as

    dS/dt = -beta*N*S
    dI/dt = beta*N*S - gamma*I
    dR/dt = gamma*I

Note that simulations of this model can generate in all zero propensity,
if the first reaction is a recovery of the single ‘Infected’ individual.

Define parameters

``` r

library(GillespieSSA2)
sim_name <- "Kermack-McKendrick SIR model"
params <- c(beta = .001, gamma = .1)
final_time <- 100
initial_state <- c(S = 500, I = 1, R = 0)
```

Define reactions

``` r

reactions <- list(
  reaction("beta * S * I", c(S = -1, I = +1), name = "transmission"),
  reaction("gamma * I", c(I = -1, R = +1), name = "recovery")
)
```

Run simulations with the Exact method

``` r

set.seed(1)
out <- ssa(
  initial_state = initial_state,
  reactions = reactions,
  params = params,
  final_time = final_time,
  method = ssa_exact(),
  sim_name = sim_name
) 
plot_ssa(out)
```

    ## Loading required namespace: ggplot2

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the GillespieSSA2 package.
    ##   Please report the issue at
    ##   <https://github.com/rcannood/GillespieSSA2/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](sir_files/figure-html/exact-1.png)

Run simulations with the Explict tau-leap method

``` r

set.seed(1)
out <- ssa(
  initial_state = initial_state,
  reactions = reactions,
  params = params,
  final_time = final_time,
  method = ssa_etl(),
  sim_name = sim_name
) 
plot_ssa(out)
```

![](sir_files/figure-html/etl-1.png)

Run simulations with the Binomial tau-leap method

``` r

set.seed(2)
out <- ssa(
  initial_state = initial_state,
  reactions = reactions,
  params = params,
  final_time = final_time,
  method = ssa_btl(),
  sim_name = sim_name
) 
plot_ssa(out)
```

![](sir_files/figure-html/btl-1.png)

## References

Brown, David, Peter Rothery, et al. 1993. *Models in Biology:
Mathematics, Statistics and Computing.* John Wiley & Sons Ltd.
