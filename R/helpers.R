#' @title Hessian from an exact gradient
#' @description Central differences of a gradient function, symmetrised. The step for
#'   parameter `k` is `eps * max(|x_k|, 1)`.
#' @param gfun Function returning the gradient vector at a parameter vector.
#' @param x Parameter vector.
#' @param eps Relative step size.
#' @return A symmetric `length(x) x length(x)` matrix.
#' @examples
#' f_grad <- function(b) c(2 * b[1] + b[2], b[1] + 6 * b[2])
#' hess_from_grad(f_grad, c(1, 2))
#' @export
hess_from_grad <- function(gfun, x, eps = 1e-4) {
  n <- length(x)
  H <- matrix(0, n, n)
  for (k in seq_len(n)) {
    h <- eps * max(abs(x[k]), 1)
    e <- numeric(n)
    e[k] <- h
    H[, k] <- (gfun(x + e) - gfun(x - e)) / (2 * h)
  }
  (H + t(H)) / 2
}

#' @title Constant columns of a design matrix
#' @description Exact test (`all(x == x[1])`) for constant columns. Unlike
#'   `apply(X, 2, sd) == 0` it cannot miss a constant column through round-off in `sd()`,
#'   and it does not return `NA` for a single-row `X` (a single row is never treated as
#'   constant, so its columns are kept).
#' @param X A matrix.
#' @return A logical vector with one element per column.
#' @examples
#' is_col_const(cbind(1, 1:3, 0.1))
#' @export
is_col_const <- function(X) {
  nc <- ncol(X)
  if (nc == 0L) return(logical(0L))
  if (nrow(X) <= 1L) return(rep(FALSE, nc))
  vapply(seq_len(nc), function(j) {
    x <- X[, j]
    all(x == x[1L])
  }, logical(1L))
}

#' @title Inverse link functions for CTMC rates
#' @description Value and derivative of the inverse link functions used for CTMC rate models.
#'   They match the C++ versions in `ctmcCore/links.h` (see [ctmc_link()]).
#' @param eta Linear predictor.
#' @param link `"soft_plus"`, `"log"`, `"logit"` or `"logistic"`, or the codes 1-4 of
#'   `ctmc::Link`.
#' @param a Soft-plus scale.
#' @param L,U Lower and upper bounds of the `"logit"` link.
#' @return A list with `f` (the rate) and `df` (its derivative with respect to `eta`).
#' @details
#'   - `soft_plus`: `f = max(0, eta) + log1p(exp(-|a eta|)) / a`, `df = plogis(a eta)`
#'   - `log`: `f = exp(eta)` (capped at `.Machine$double.xmax`), `df = f`
#'   - `logit`: `f = L + (U - L) plogis(eta)`, `df = (U - L) s (1 - s)`
#'   - `logistic`: `f = plogis(eta)`, `df = f (1 - f)`
#' @examples
#' link_eval(c(-1, 0, 1), "soft_plus", a = 2)
#' @export
link_eval <- function(eta, link, a = 1, L = 0, U = 1) {
  if (is.numeric(link)) link <- c("soft_plus", "log", "logit", "logistic")[link]
  switch(
    link,
    soft_plus = list(
      f = pmax(0, eta) + log1p(exp(-abs(a * eta))) / a,
      df = stats::plogis(a * eta)
    ),
    log = {
      f <- exp(pmin(eta, log(.Machine$double.xmax)))
      list(f = f, df = f)
    },
    logit = {
      s <- stats::plogis(eta)
      d <- U - L
      list(f = L + d * s, df = d * s * (1 - s))
    },
    logistic = {
      s <- stats::plogis(eta)
      list(f = s, df = s * (1 - s))
    },
    stop("Unknown link '", link, "'.")
  )
}

#' @title Cap on the uniformization series length
#' @description The cost of a uniformization step is linear in `alpha * dt`, the expected
#'   number of uniformized jumps. Parameters implying a much faster process than the data can
#'   support (e.g. bad starting values) would otherwise make one likelihood evaluation run for
#'   hours; with the cap the C++ engines stop with a `"<pkg>_unif_cap: ..."` error instead.
#'   `unif_cap()` returns the cap stored in a `data_list` (`max_unif`); objects made before
#'   `max_unif` existed get the default.
#' @param data_list A list, possibly with element `max_unif`.
#' @param default Cap used when `data_list$max_unif` is `NULL`.
#' @return `unif_cap()`: a number (`0` = no cap).
#' @examples
#' unif_cap(list())
#' unif_cap(list(max_unif = 0))
#' e <- simpleError("walk_unif_cap: a time step needs ...")
#' is_unif_cap_error(e)
#' is_unif_cap_error(e, "mmpp")
#' @export
unif_cap <- function(data_list, default = 1e6) {
  mu <- data_list$max_unif
  if (is.null(mu)) default else as.numeric(mu)
}

#' @rdname unif_cap
#' @param e A condition (or any object).
#' @param prefix Error-message prefix (e.g. `"walk"` or `"mmpp"`). `NULL` accepts any
#'   `"<prefix>_unif_cap"` error.
#' @return `is_unif_cap_error()`: `TRUE` if `e` is the error raised by the cap.
#' @export
is_unif_cap_error <- function(e, prefix = NULL) {
  pat <- if (is.null(prefix)) "^[[:alnum:]._]+_unif_cap" else paste0("^", prefix, "_unif_cap")
  inherits(e, "error") && grepl(pat, conditionMessage(e))
}
