#' @title R access to the ctmcCore C++ headers
#' @description Thin wrappers around the header-only C++ code in `inst/include/ctmcCore`, the
#'   code walk and moveMMPP compile into their likelihood, gradient and prediction engines.
#'   They are mainly for testing and for inspecting the numerical settings.
#' @param alpha Uniformization rate(s) `alpha = alpha_0 * dt`.
#' @param tol Two-sided truncation tolerance of [poisson_window()].
#' @param log_tol Log upper-tail tolerance of [poisson_m_upper()].
#' @param m_lower,m Window (as from `poisson_window()`).
#' @param x Linear predictor.
#' @param link Link name or code (see [link_eval()]).
#' @param a,L,U Link parameters (see [link_eval()]).
#' @param max_at Cap on `alpha` (`<= 0`: none).
#' @return
#'   - `poisson_window()`: integer matrix with columns `m_lower`, `m`.
#'   - `poisson_m_upper()`: integer vector.
#'   - `poisson_weights()`: the weights `p_n`, `n = m_lower, ..., m`, computed incrementally as in
#'     the propagation loops.
#'   - `ctmc_link()`: list with `f` and `df`.
#'   - `ctl_cap()`: named vector (`n_capped`, `over`, `over_at`, `abort`) after calling
#'     `Ctl::cap()` on every element of `alpha`.
#'   - `ctmc_constants()`: the shared numerical constants and the header API version.
#' @examples
#' poisson_window(c(0.5, 10, 1e4), 1e-8)
#' w <- poisson_window(50, 1e-8)
#' sum(poisson_weights(50, w[1], w[2]))
#' ctmc_link(c(-1, 0, 1), "logit", L = 0, U = 5)
#' ctmc_constants()
#' @name ctmc_cpp
NULL

#' @rdname ctmc_cpp
#' @export
poisson_window <- function(alpha, tol) {
  out <- .Call(ctmcCore_poisson_window, as.double(alpha), as.double(tol))
  colnames(out) <- c("m_lower", "m")
  out
}

#' @rdname ctmc_cpp
#' @export
poisson_m_upper <- function(alpha, log_tol) {
  .Call(ctmcCore_poisson_m_upper, as.double(alpha), as.double(log_tol))
}

#' @rdname ctmc_cpp
#' @export
poisson_weights <- function(alpha, m_lower, m) {
  .Call(ctmcCore_poisson_weights, as.double(alpha), as.integer(m_lower), as.integer(m))
}

#' @rdname ctmc_cpp
#' @export
ctmc_link <- function(x, link, a = 1, L = 0, U = 1) {
  if (is.character(link)) {
    code <- match(link, c("soft_plus", "log", "logit", "logistic"))
    if (is.na(code)) stop("Unknown link '", link, "'.")
    link <- code
  }
  .Call(ctmcCore_link, as.integer(link), as.double(x), as.double(a), as.double(L), as.double(U))
}

#' @rdname ctmc_cpp
#' @export
ctl_cap <- function(alpha, max_at) {
  out <- .Call(ctmcCore_ctl_cap, as.double(alpha), as.double(max_at))
  names(out) <- c("n_capped", "over", "over_at", "abort")
  out
}

#' @rdname ctmc_cpp
#' @export
ctmc_constants <- function() .Call(ctmcCore_constants)
