#ifndef CTMCCORE_CONSTANTS_H
#define CTMCCORE_CONSTANTS_H

// Relative-accuracy thresholds shared by the likelihood, gradient and prediction engines so
// that all of them describe exactly the same numerical approximation.

namespace ctmc {

// Poisson truncation: the truncated series misses at most O(tol) of probability mass, which
// can change an observation's predictive probability u by at most trunc_fac * tol * max_j L_ij.
// If that exceeds kTruncRelTol * u (an observation in the tail of the prediction), the step is
// recomputed with all terms from n = 0 and a tail bound of
// kTruncRelTol * u / (10 * trunc_fac * max_j L_ij), floored at exp(kTruncMinLogTol).
const double kTruncRelTol = 1e-6;
const double kTruncMinLogTol = -690.0;  // ~ log(1e-300): give up beyond this (u underflows)

// Mass dropping: a step is recomputed without dropping if the dropped mass could change its
// observation's predictive probability by more than kDropRelTol (relative).
const double kDropRelTol = 1e-6;

// Carried dropping error: the error carried from mass dropped at the previous kLookback steps
// must stay below kCarryRelTol * u; otherwise the steps are recomputed without dropping.
const int kLookback = 4;
const double kCarryRelTol = 1e-4;

// Default cap on alpha * dt (expected uniformized jumps per time step); see Ctl::cap().
const double kDefaultMaxUnif = 1e6;

}  // namespace ctmc

#endif  // CTMCCORE_CONSTANTS_H
