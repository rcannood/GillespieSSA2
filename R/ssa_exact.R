#' Exact method
#'
#' Exact method implementation of the \acronym{SSA} as described by Gillespie (1977).
#'
#' Every reaction is simulated separately: the method draws the waiting time until the next
#' reaction and which reaction it is from the current propensities. It is exact for propensities
#' that only depend on the state. Propensities that depend on `time` are kept constant between
#' two reactions, see the limitations in [ssa()].
#'
#' The state only changes when a reaction takes place. A census therefore records the state at the
#' census time itself, which is the state after the last reaction before it. The simulation ends
#' at the final time: a reaction that would take place after it is not carried out.
#'
#' @return an object of to be used by [ssa()].
#'
#' @references Gillespie D.T. 1977. Exact stochastic simulation of coupled chemical reactions. J. Phys. Chem. 81:2340. \doi{10.1021/j100540a008}
#'
#' @export
ssa_exact <- function() {
  ssa_method(
    name = "exact",
    params = list(),
    factory = make_ssa_exact
  )
}
