#' Euler-Maruyama method (EM)
#'
#' Euler-Maruyama method implementation of the \acronym{ODE}.
#'
#' Each step of length `tau` changes the abundance `x` of a species by the sum of
#' `state_change * propensity * tau` over all reactions, plus the noise term
#' `noise_strength * sqrt(abs(x)) * rnorm(1, sd = sqrt(tau))`.
#' The noise is a Wiener increment, so the spread of the trajectories after a given
#' amount of simulation time does not depend on `tau`.
#' With `noise_strength = 0` this is the forward Euler method.
#'
#' Up to GillespieSSA2 0.3.0 the noise had standard deviation `tau` instead of `sqrt(tau)`,
#' which made it vanish for small step sizes. To reproduce those results,
#' multiply `noise_strength` by `sqrt(tau)`.
#'
#' @param tau The step size, in simulation time.
#' @param noise_strength The amount of noise added to each species: the standard deviation
#'   of the noise accumulated over one unit of simulation time is `noise_strength * sqrt(abs(x))`.
#'   Use 0 for a deterministic simulation.
#'
#' @return an object of to be used by [ssa()].
#'
#' @export
ode_em <- function(tau = 0.01, noise_strength = 2) {
  assert_that(
    is.numeric(tau), length(tau) == 1, is.finite(tau), tau > 0,
    msg = "`tau` must be a single number larger than 0"
  )
  ssa_method(
    name = "EM",
    class = "ODE_EM",
    params = list(tau = tau, noise_strength = noise_strength),
    factory = make_ode_em
  )
}
