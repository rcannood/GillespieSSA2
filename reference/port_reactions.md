# Port GillespieSSA parameters to GillespieSSA2

This is a helper function to tranform GillesieSSA-style paramters to
GillespieSSA2.

## Usage

``` r
port_reactions(x0, a, nu)
```

## Arguments

- x0:

  The `x0` parameter of
  [`GillespieSSA::ssa()`](https://rdrr.io/pkg/GillespieSSA/man/ssa.html).

- a:

  The `a` parameter of
  [`GillespieSSA::ssa()`](https://rdrr.io/pkg/GillespieSSA/man/ssa.html).

- nu:

  The `nu` parameter of
  [`GillespieSSA::ssa()`](https://rdrr.io/pkg/GillespieSSA/man/ssa.html).

## Value

A set of
[`reaction()`](https://rcannood.github.io/GillespieSSA2/reference/reaction.md)s
to be used by
[`ssa()`](https://rcannood.github.io/GillespieSSA2/reference/ssa.md).

## Examples

``` r
x0  <- c(Y1 = 1000, Y2 = 1000)
a   <- c("c1*Y1","c2*Y1*Y2","c3*Y2")
nu  <- matrix(c(+1,-1,0,0,+1,-1),nrow=2,byrow=TRUE)
port_reactions(x0, a, nu)
#> [[1]]
#> Reaction: 
#>  - Propensity: c1*Y1
#>  - Effects: Y1: +1
#> 
#> [[2]]
#> Reaction: 
#>  - Propensity: c2*Y1*Y2
#>  - Effects: Y1: -1, Y2: +1
#> 
#> [[3]]
#> Reaction: 
#>  - Propensity: c3*Y2
#>  - Effects: Y2: -1
#> 
```
