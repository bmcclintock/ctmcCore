#ifndef CTMCCORE_LINKS_H
#define CTMCCORE_LINKS_H

// Numerically stable inverse link functions (value and derivative) for CTMC rate models.
//
// Link codes (ctmc::Link):
//   1  soft_plus  f(x) = max(0, x) + log1p(exp(-|a x|)) / a,  f'(x) = logistic(a x)
//   2  log        f(x) = trunc_exp(x) (exp(x) capped at DBL_MAX), f' = f
//   3  logit      f(x) = L + (U - L) logistic(x),             f'(x) = (U - L) s (1 - s)
//   4  logistic   f(x) = logistic(x) = 1 / (1 + exp(-x)),      f'(x) = s (1 - s)
// moveMMPP uses these codes directly. In walk, link_r uses codes 1-3 and the "logistic"
// movement link is link_m = 3 in load_Q(); it maps to ctmc::kLogistic (4).
//
// logistic() is evaluated sign-split, so it never overflows; trunc_exp() matches
// arma::trunc_exp() exactly (x >= log(DBL_MAX) -> DBL_MAX), so results are bit-identical to
// the code these functions replace.

#include <algorithm>
#include <cmath>
#include <limits>

namespace ctmc {

enum Link { kSoftPlus = 1, kLog = 2, kLogit = 3, kLogistic = 4 };

inline double trunc_exp(double x) {
  static const double log_max = std::log(std::numeric_limits<double>::max());
  if (x >= log_max) return std::numeric_limits<double>::max();
  return std::exp(x);
}

inline double logistic(double x) {
  return (x >= 0.0) ? 1.0 / (1.0 + std::exp(-x)) : std::exp(x) / (1.0 + std::exp(x));
}

inline double soft_plus(double x, double a) {
  return std::max(0.0, x) + std::log1p(std::exp(-std::abs(a * x))) / a;
}

// Inverse link value f = g^{-1}(x). Codes other than 1-3 give the logistic link.
inline void link_val(int link, double x, double a, double L, double U, double& f) {
  if (link == kSoftPlus) {
    f = soft_plus(x, a);
  } else if (link == kLog) {
    f = trunc_exp(x);
  } else if (link == kLogit) {
    f = L + (U - L) * logistic(x);
  } else {
    f = logistic(x);
  }
}

inline double link_val(int link, double x, double a, double L, double U) {
  double f;
  link_val(link, x, a, L, U, f);
  return f;
}

// Inverse link value f and derivative df = d f / d x.
inline void link_val_deriv(int link, double x, double a, double L, double U,
                           double& f, double& df) {
  if (link == kSoftPlus) {
    f = soft_plus(x, a);
    df = logistic(a * x);
  } else if (link == kLog) {
    f = trunc_exp(x);
    df = f;
  } else if (link == kLogit) {
    const double s = logistic(x);
    f = L + (U - L) * s;
    df = (U - L) * s * (1.0 - s);
  } else {
    const double s = logistic(x);
    f = s;
    df = s * (1.0 - s);
  }
}

}  // namespace ctmc

#endif  // CTMCCORE_LINKS_H
