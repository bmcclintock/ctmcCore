#' @title Stationary distribution of a CTMC generator
#' @description Solves \eqn{\pi Q = 0}, \eqn{\sum \pi = 1} for an irreducible generator `Q` by
#'   deflation. The state \eqn{k} with the largest exit rate gets \eqn{\pi_k = 1}, the remaining
#'   sparse system \eqn{Q^T_{-k,-k}\pi_{-k} = -Q^T_{-k,k}} is solved (the \eqn{(n-1)\times(n-1)}
#'   principal submatrix of an irreducible generator is nonsingular), and the result is
#'   normalised. Small negative round-off is set to 0.
#' @param Q A generator (rate) matrix: a `Matrix` sparse matrix or a base matrix.
#' @return A numeric vector of length `nrow(Q)`.
#' @examples
#' Q <- Matrix::Matrix(c(-1,  1,  0,
#'                        2, -3,  1,
#'                        0,  3, -3), 3, 3, byrow = TRUE, sparse = TRUE)
#' stat_dist_deflate(Q)
#' @export
stat_dist_deflate <- function(Q) {
  tQ <- methods::as(Matrix::t(Q), "CsparseMatrix")
  k <- which.max(abs(Matrix::diag(tQ)))
  ud <- numeric(nrow(tQ))
  ud[-k] <- as.numeric(Matrix::solve(tQ[-k, -k, drop = FALSE], -as.numeric(tQ[-k, k])))
  ud[k] <- 1
  ud <- ud / sum(ud)
  ud <- pmax(0, ud)
  ud / sum(ud)
}

#' @title Closed-form limiting distribution of a "logistic" CTMC
#' @description With rates \eqn{q_{ij} = \lambda_i\,\mathrm{logistic}(\phi_j - \phi_i)} on a
#'   graph whose edges all have their reverse, the CTMC is reversible and its limiting
#'   distribution is \eqn{u_i \propto \exp(\phi_i) / \lambda_i}. With `clip > 0`, a row whose
#'   total exit rate \eqn{q_i = \lambda_i S_i}, \eqn{S_i = \sum_j \mathrm{logistic}(d_{ij})},
#'   exceeds `clip` is scaled by `clip / q_i`, i.e. its \eqn{\lambda_i} is replaced by
#'   `clip / S_i`.
#' @param pot Log potential \eqn{\phi_i} (length `ns`).
#' @param lambda Residency rates \eqn{\lambda_i} (length `ns`).
#' @param from 1-based origin cell of every edge (needed when `clip > 0`).
#' @param d Movement linear predictor of every edge (\eqn{\phi_j - \phi_i}; needed when
#'   `clip > 0`).
#' @param clip Clip threshold; `0` = none.
#' @return A list with `ud`, the effective `lambda`, the logical vector `clipped`, and (when
#'   `clip > 0`) the edge logistic values `sg` and row sums `S` (used for derivatives).
#' @examples
#' ud_logistic(pot = c(0, 1, 0.5), lambda = c(1, 2, 1))
#' @export
ud_logistic <- function(pot, lambda, from = NULL, d = NULL, clip = 0) {
  ns <- length(pot)
  lam <- lambda
  clipped <- rep(FALSE, ns)
  out <- list()
  if (clip > 0) {
    if (is.null(from) || is.null(d)) stop("'from' and 'd' are needed when clip > 0.")
    sg <- stats::plogis(d)
    S <- as.numeric(tapply(sg, factor(from, levels = seq_len(ns)), sum))
    S[is.na(S)] <- 0
    clipped <- lam * S > clip
    lam[clipped] <- clip / S[clipped]
    out$sg <- sg
    out$S <- S
  }
  lu <- pot - log(lam)
  u <- exp(lu - max(lu))
  u <- u / sum(u)
  c(list(ud = u, lambda = lam, clipped = clipped), out)
}

#' @title Utilization distribution table with HPD columns
#' @description Attaches a cell map to a utilization distribution and optionally adds
#'   highest-probability-density columns.
#' @param ud Vector of probabilities over cells (in `cell_map` row order).
#' @param cell_map A `data.frame` with one row per cell (must contain `cellx`, the cell order).
#' @param hpd Optional vector of probabilities, e.g. `c(0.5, 0.95)`: adds columns `hpd_50`,
#'   `hpd_95` equal to `ud` inside the HPD region and `NA` outside.
#' @param class Class vector of the result (before `"data.frame"`).
#' @return A `data.frame` of class `c(class, "data.frame")`.
#' @examples
#' ud_table(c(0.1, 0.6, 0.3), data.frame(cellx = 1:3), hpd = 0.5, class = "my_ud")
#' @export
ud_table <- function(ud, cell_map, hpd = NULL, class = NULL) {
  ud <- cbind(cell_map, ud = ud)
  if (!is.null(hpd)) {
    hpd <- round(hpd * 100, 0)
    ud <- ud[order(ud$ud, decreasing = TRUE), ]
    val <- cumsum(ud$ud)
    hpd_df <- NULL
    for (i in seq_along(hpd)) {
      col_i <- ud$ud
      col_i[val > hpd[i] / 100] <- NA
      hpd_df <- cbind(hpd_df, col_i)
    }
    colnames(hpd_df) <- paste0("hpd_", hpd)
    ud <- cbind(ud, hpd_df)
    ud <- ud[order(ud$cellx), ]
  }
  rownames(ud) <- NULL
  class(ud) <- c(class, "data.frame")
  ud
}
