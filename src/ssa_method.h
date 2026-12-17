#pragma once

#include <Rcpp.h>

using namespace Rcpp;

class SSA_method {
public:
  SSA_method(std::string name_, bool event_driven_ = false) : name(name_), event_driven(event_driven_) {}
  std::string name;

  // Whether a step is a single event: the state stays as it is for the duration of the step
  // and changes at the end of it. For other methods the state changes throughout the step.
  bool event_driven;

  virtual ~SSA_method() {}

  virtual void step(
      const NumericVector& state,
      const NumericVector& propensity,
      const IntegerVector& nu_i,
      const IntegerVector& nu_p,
      const IntegerVector& nu_x,
      double* dtime,
      NumericVector& dstate,
      NumericVector& firings
  );
} ;
