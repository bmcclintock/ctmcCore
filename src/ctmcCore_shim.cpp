// R entry points for the header-only ctmcCore code, so the headers can be tested (and used
// interactively) from R. Plain .Call interface: ctmcCore itself needs no Rcpp.

#include <ctmcCore.h>

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern "C" {

// poisson_window(alpha, tol) for vectors alpha: 2-column integer matrix (m_lower, m)
SEXP ctmcCore_poisson_window(SEXP alpha_, SEXP tol_) {
  const R_xlen_t n = XLENGTH(alpha_);
  const double* alpha = REAL(alpha_);
  const double tol = Rf_asReal(tol_);
  SEXP out = PROTECT(Rf_allocMatrix(INTSXP, (int)n, 2));
  int* o = INTEGER(out);
  for (R_xlen_t i = 0; i < n; ++i) {
    int ml, m;
    ctmc::poisson_window(alpha[i], tol, ml, m);
    o[i] = ml;
    o[i + n] = m;
  }
  UNPROTECT(1);
  return out;
}

SEXP ctmcCore_poisson_m_upper(SEXP alpha_, SEXP log_tol_) {
  const R_xlen_t n = XLENGTH(alpha_);
  const double* alpha = REAL(alpha_);
  const double lt = Rf_asReal(log_tol_);
  SEXP out = PROTECT(Rf_allocVector(INTSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) INTEGER(out)[i] = ctmc::poisson_m_upper(alpha[i], lt);
  UNPROTECT(1);
  return out;
}

// Poisson weights p_n, n = m_lower..m, as computed by the propagation loops
SEXP ctmcCore_poisson_weights(SEXP alpha_, SEXP m_lower_, SEXP m_) {
  const double alpha = Rf_asReal(alpha_);
  const int ml = Rf_asInteger(m_lower_), m = Rf_asInteger(m_);
  const int len = (m >= ml) ? m - ml + 1 : 0;
  SEXP out = PROTECT(Rf_allocVector(REALSXP, len));
  const double la = std::log(alpha);
  double pn = 0.0;
  for (int n = ml; n <= m; ++n) {
    pn = ctmc::poisson_weight_next(n, ml, alpha, la, pn);
    REAL(out)[n - ml] = pn;
  }
  UNPROTECT(1);
  return out;
}

// link_val_deriv for vectors x: list(f, df)
SEXP ctmcCore_link(SEXP link_, SEXP x_, SEXP a_, SEXP L_, SEXP U_) {
  const int link = Rf_asInteger(link_);
  const double a = Rf_asReal(a_), L = Rf_asReal(L_), U = Rf_asReal(U_);
  const R_xlen_t n = XLENGTH(x_);
  const double* x = REAL(x_);
  SEXP f = PROTECT(Rf_allocVector(REALSXP, n));
  SEXP df = PROTECT(Rf_allocVector(REALSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) {
    double fi, dfi, fv;
    ctmc::link_val_deriv(link, x[i], a, L, U, fi, dfi);
    ctmc::link_val(link, x[i], a, L, U, fv);
    if (!(fv == fi) && !(std::isnan(fv) && std::isnan(fi)))
      Rf_error("ctmcCore: link_val and link_val_deriv disagree");
    REAL(f)[i] = fi;
    REAL(df)[i] = dfi;
  }
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, f);
  SET_VECTOR_ELT(out, 1, df);
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(nm, 0, Rf_mkChar("f"));
  SET_STRING_ELT(nm, 1, Rf_mkChar("df"));
  Rf_setAttrib(out, R_NamesSymbol, nm);
  UNPROTECT(4);
  return out;
}

// Exercise Ctl::cap(): returns c(capped, over, over_at, abort) after cap(alpha) calls
SEXP ctmcCore_ctl_cap(SEXP alpha_, SEXP max_at_) {
  volatile int abort = 0, over = 0;
  double over_at = 0.0;
  ctmc::Ctl ctl{&abort, true, Rf_asReal(max_at_), &over, &over_at};
  int ncap = 0;
  for (R_xlen_t i = 0; i < XLENGTH(alpha_); ++i) ncap += ctl.cap(REAL(alpha_)[i]) ? 1 : 0;
  SEXP out = PROTECT(Rf_allocVector(REALSXP, 4));
  REAL(out)[0] = ncap;
  REAL(out)[1] = over;
  REAL(out)[2] = over_at;
  REAL(out)[3] = abort;
  UNPROTECT(1);
  return out;
}

SEXP ctmcCore_constants(void) {
  SEXP out = PROTECT(Rf_allocVector(REALSXP, 7));
  REAL(out)[0] = ctmc::kTruncRelTol;
  REAL(out)[1] = ctmc::kTruncMinLogTol;
  REAL(out)[2] = ctmc::kDropRelTol;
  REAL(out)[3] = ctmc::kLookback;
  REAL(out)[4] = ctmc::kCarryRelTol;
  REAL(out)[5] = ctmc::kDefaultMaxUnif;
  REAL(out)[6] = CTMCCORE_API_VERSION;
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, 7));
  const char* names[] = {"kTruncRelTol", "kTruncMinLogTol", "kDropRelTol", "kLookback",
                         "kCarryRelTol", "kDefaultMaxUnif", "api_version"};
  for (int i = 0; i < 7; ++i) SET_STRING_ELT(nm, i, Rf_mkChar(names[i]));
  Rf_setAttrib(out, R_NamesSymbol, nm);
  UNPROTECT(2);
  return out;
}

static const R_CallMethodDef CallEntries[] = {
  {"ctmcCore_poisson_window", (DL_FUNC)&ctmcCore_poisson_window, 2},
  {"ctmcCore_poisson_m_upper", (DL_FUNC)&ctmcCore_poisson_m_upper, 2},
  {"ctmcCore_poisson_weights", (DL_FUNC)&ctmcCore_poisson_weights, 3},
  {"ctmcCore_link", (DL_FUNC)&ctmcCore_link, 5},
  {"ctmcCore_ctl_cap", (DL_FUNC)&ctmcCore_ctl_cap, 2},
  {"ctmcCore_constants", (DL_FUNC)&ctmcCore_constants, 0},
  {NULL, NULL, 0}
};

void R_init_ctmcCore(DllInfo* dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}

}  // extern "C"
