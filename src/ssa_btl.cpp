#include <Rcpp.h>
#include "ssa_method.h"

using namespace Rcpp;

class SSA_BTL : public SSA_method {
public:
  SSA_BTL(double mean_firings_) : SSA_method("BTL"), mean_firings(mean_firings_), warned(false) {}

  double mean_firings;
  bool warned;

  void step(
      const NumericVector& state,
      const NumericVector& propensity,
      const IntegerVector& nu_i,
      const IntegerVector& nu_p,
      const IntegerVector& nu_x,
      double* dtime,
      NumericVector& dstate,
      NumericVector& firings
  ) {
    RNGScope rngScope;
    // TODO: could split up nu into positive and negative nus

    int M = propensity.size();

    // Calculate tau
    double tau = mean_firings / sum(propensity);
    if (tau > 1.0) tau = 1.0; // tau cannot be larger than one

    bool coercing = false;

    // Loop over all reaction channels having propensity fun>0
    double prob, limiting, limiting_test, k;
    bool has_reactant;

    int i, j;
    for (j = 0; j < M; j++) {
      if (propensity[j] > 0) {
        // A reaction cannot fire more often than its reactants allow. The limit takes
        // into account what earlier reactions already consumed during this step.
        has_reactant = false;
        limiting = R_PosInf;
        for (i = nu_p[j]; i < nu_p[j+1]; i++) {
          if (nu_x[i] < 0) {
            has_reactant = true;
            limiting_test = std::floor((state[nu_i[i]] + dstate[nu_i[i]]) / -nu_x[i]);
            if (limiting_test < limiting) {
              limiting = limiting_test;
            }
          }
        }

        if (!has_reactant) {
          // nothing is consumed, so the number of firings is not bounded
          k = R::rpois(propensity[j] * tau);
        } else {
          if (propensity[j] * tau > limiting) {
            coercing = true;
            prob = 1;
          } else {
            prob = propensity[j] * tau / limiting;
          }
          k = limiting < 1 ? 0 : R::rbinom(limiting, prob);
        }

        firings[j] += k;

        // TODO: Could determine firings first,
        // if prob > 1, mean_firings could be set to 1 for this iteration only

        // determine firing effect
        for (i = nu_p[j]; i < nu_p[j+1]; i++) {
          dstate[nu_i[i]] += nu_x[i] * k;
        }
      }
    }

    // warn only once per simulation
    if (coercing && !warned) {
      warned = true;
      warning("ssa_btl: a reaction was expected to fire more often than its reactants allow, so the binomial probability was capped at 1. Consider lowering `mean_firings`.");
    }

    *dtime = tau;
  }
} ;

// [[Rcpp::export]]
SEXP make_ssa_btl(double mean_firings) {
  SSA_BTL *ssa = new SSA_BTL(mean_firings);
  XPtr<SSA_BTL> ptr(ssa);
  return ptr;
}
