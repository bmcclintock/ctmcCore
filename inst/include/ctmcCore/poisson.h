#ifndef CTMCCORE_POISSON_H
#define CTMCCORE_POISSON_H

// Poisson weights and truncation points for uniformization:
//
//   v exp(Q t) = sum_n Pois(n; alpha) v P^n,   P = I + Q / alpha_0,   alpha = alpha_0 t.
//
// Used by the likelihood, gradient and prediction engines of walk and moveMMPP, so all of
// them describe the same numerical approximation.

#include <algorithm>
#include <cmath>

namespace ctmc {

// Poisson truncation window [m_lower, m] for rate alpha at tolerance tol.
// Starts at mode = floor(alpha) and expands outward with exact geometric tail bounds on both
// sides (per-tail tolerance tw = max(0.25 * tol, 1e-15)):
//   right tail  sum_{n>m} p_n <= p_{m+1} / (1 - alpha / (m + 2))
//   left tail   sum_{n<L} p_n <= p_{L-1} / (1 - (L - 1) / alpha)
// Costs one lgamma + one exp call and O(sqrt(alpha)) multiplications, instead of summing the
// series from n = 0 (which loses the lower tail to cancellation for large alpha).
// The window is then widened by one term on each side (see the end of the function).
// alpha <= 0 (or NaN) gives [0, 0].
inline void poisson_window(double alpha, double tol, int& m_lower, int& m) {
  if (!(alpha > 0.0)) {
    m_lower = 0;
    m = 0;
    return;
  }
  const double tw = std::max(0.25 * tol, 1e-15);
  const int mode = (int)std::floor(alpha);
  const double la = std::log(alpha);
  const double p_mode = std::exp(mode * la - alpha - std::lgamma(mode + 1.0));

  // Right tail: m >= mode
  m = mode;
  double p_cur = p_mode;
  while (m < 10000000) {
    const double p_next = p_cur * (alpha / (double)(m + 1));
    const double r = alpha / (double)(m + 2);
    if (p_next <= tw * (1.0 - r)) break;
    p_cur = p_next;
    ++m;
  }

  // Left tail: m_lower <= mode
  m_lower = 0;
  if (mode > 0) {
    p_cur = p_mode;
    for (int L = mode; L > 0; --L) {
      const double p_prev = p_cur * ((double)L / alpha);
      const double r = (double)(L - 1) / alpha;
      if (r < 1.0 && p_prev <= tw * (1.0 - r)) {
        m_lower = L;
        break;
      }
      p_cur = p_prev;
    }
  }

  // One extra term on each side. The loops above stop at the first index whose tail BOUND
  // meets tw, so the actual missed mass is often close to tw. The cost is two more terms per step.
  ++m;
  if (m_lower > 0) --m_lower;
}

// Upper truncation point for a RELATIVE accuracy requirement: the smallest m >= floor(alpha)
// whose upper tail sum_{n>m} p_n is below exp(log_tol), using the bound
// sum_{n>m} p_n <= p_{m+1} / (1 - alpha / (m + 2)) (valid for m + 2 > alpha). Works for any
// log_tol (e.g. log(1e-250)), unlike poisson_window(), whose test needs tol >~ 1e-15.
inline int poisson_m_upper(double alpha, double log_tol) {
  if (!(alpha > 0.0)) return 0;
  const double la = std::log(alpha);
  int m = (int)std::floor(alpha);
  for (;; ++m) {
    const double lp = (m + 1) * la - alpha - std::lgamma(m + 2.0);
    const double lb = lp - std::log1p(-alpha / (double)(m + 2));
    if (lb < log_tol || m > 10000000) return m;
  }
}

// Exact Poisson log-weight log p_n = n log(alpha) - alpha - lgamma(n + 1), la = log(alpha).
inline double poisson_weight(int n, double alpha, double la) {
  return std::exp(n * la - alpha - std::lgamma(n + 1.0));
}

// Poisson weight p_n for the propagation loops, computed incrementally
// (p_n = p_{n-1} * alpha / n) with an exact exp/lgamma refresh at the first term (n == m_lower)
// and every 128 terms to bound round-off. `pn` carries the previous weight.
inline double poisson_weight_next(int n, int m_lower, double alpha, double la, double pn) {
  if (n == m_lower || ((n - m_lower) & 127) == 0)
    return poisson_weight(n, alpha, la);
  return pn * (alpha / (double)n);
}

}  // namespace ctmc

#endif  // CTMCCORE_POISSON_H
