# Exact method

Exact method implementation of the SSA as described by Gillespie (1977).

## Usage

``` r
ssa_exact()
```

## Value

an object of to be used by
[`ssa()`](https://rcannood.github.io/GillespieSSA2/reference/ssa.md).

## Details

Every reaction is simulated separately: the method draws the waiting
time until the next reaction and which reaction it is from the current
propensities. It is exact for propensities that only depend on the
state. Propensities that depend on `time` are kept constant between two
reactions, see the limitations in
[`ssa()`](https://rcannood.github.io/GillespieSSA2/reference/ssa.md).

The state only changes when a reaction takes place. A census therefore
records the state at the census time itself, which is the state after
the last reaction before it. The simulation ends at the final time: a
reaction that would take place after it is not carried out.

## References

Gillespie D.T. 1977. Exact stochastic simulation of coupled chemical
reactions. J. Phys. Chem. 81:2340.
[doi:10.1021/j100540a008](https://doi.org/10.1021/j100540a008)
