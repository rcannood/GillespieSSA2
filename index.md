# `GillespieSSA2`: Gillespie’s Stochastic Simulation Algorithm for impatient people.

**GillespieSSA2** is a fast, scalable, and versatile framework for
simulating large systems with Gillespie’s Stochastic Simulation
Algorithm (SSA) (Cannoodt et al. 2021). This package is the spiritual
successor to the GillespieSSA package originally written by Mario
Pineda-Krch (Pineda-Krch 2008).

GillespieSSA2 has the following added benefits:

- The whole algorithm is run in Rcpp which results in major speed
  improvements (\>100x). Even your propensity functions (reactions) are
  being compiled to Rcpp!
- Parameters and variables have been renamed to make them easier to
  understand.
- Many unit tests try to ensure that the code works as intended.

The SSA methods currently implemented are: Exact
([`ssa_exact()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_exact.md)),
Explicit tau-leaping
([`ssa_etl()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_etl.md)),
and the Binomial tau-leaping
([`ssa_btl()`](https://rcannood.github.io/GillespieSSA2/reference/ssa_btl.md)).

## Install

You can install:

- the latest released version from CRAN with

  ``` r

  install.packages("GillespieSSA2")
  ```

- the latest development version from github with

  ``` r

  devtools::install_github("rcannood/GillespieSSA2", build_vignettes = TRUE)
  ```

If you encounter a bug, please file a minimal reproducible example on
the [issues](https://github.com/rcannood/GillespieSSA2/issues) page.

## Examples

The following example models are available:

- Introduction to GillespieSSA2:  
  [`vignette("an_introduction", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/an_introduction.md)
- Converting from GillespieSSA to GillespieSSA2:  
  [`vignette("converting_from_GillespieSSA", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/converting_from_GillespieSSA.md)
- Decaying-Dimerization Reaction Set:  
  [`vignette("decaying_dimer", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/decaying_dimer.md)
- SIRS metapopulation model:  
  [`vignette("epi_chain", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/epi_chain.md)
- Linear Chain System:  
  [`vignette("linear_chain", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/linear_chain.md)
- Pearl-Verhulst Logistic Growth model:  
  [`vignette("logistic_growth", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/logistic_growth.md)
- Lotka Predator-Prey model:  
  [`vignette("lotka_predator_prey", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/lotka_predator_prey.md)
- Radioactive Decay model:  
  [`vignette("radioactive_decay", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/radioactive_decay.md)
- Rosenzweig-MacArthur Predator-Prey model:  
  [`vignette("rm_predator_prey", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/rm_predator_prey.md)
- Kermack-McKendrick SIR model:  
  [`vignette("sir", package="GillespieSSA2")`](https://rcannood.github.io/GillespieSSA2/articles/sir.md)

## References

Cannoodt, Robrecht, Wouter Saelens, Louise Deconinck, and Yvan Saeys.
2021. “Spearheading Future Omics Analyses Using Dyngen, a Multi-Modal
Simulator of Single Cells.” *Nature Communications* 12 (1).
<https://doi.org/10.1038/s41467-021-24152-2>.

Pineda-Krch, Mario. 2008. “GillespieSSA: Implementing the Stochastic
Simulation Algorithm in r.” *Journal of Statistical Software* 25 (12).
<https://doi.org/10.18637/jss.v025.i12>.
