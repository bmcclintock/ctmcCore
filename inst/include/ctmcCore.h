#ifndef CTMCCORE_H
#define CTMCCORE_H

// ctmcCore: shared header-only numerics for continuous-time Markov chain movement models
// (used by walk and moveMMPP). Add `LinkingTo: ctmcCore` to DESCRIPTION and
//   #include <ctmcCore.h>
// or include the individual headers. Everything lives in namespace ctmc and depends only on
// the C++ standard library and R's C API (no Rcpp / Armadillo), so the headers can be included
// before or after RcppArmadillo.h.

#define CTMCCORE_VERSION_MAJOR 0
#define CTMCCORE_VERSION_MINOR 1
#define CTMCCORE_VERSION_PATCH 0
// API version: bumped whenever a header changes in a way that can change results.
#define CTMCCORE_API_VERSION 1

#include "ctmcCore/constants.h"
#include "ctmcCore/poisson.h"
#include "ctmcCore/links.h"
#include "ctmcCore/control.h"

#endif  // CTMCCORE_H
