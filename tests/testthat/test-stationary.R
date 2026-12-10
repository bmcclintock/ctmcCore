ring_Q <- function(ns, rate_fun) {
  from <- c(seq_len(ns), seq_len(ns))
  to <- c(seq_len(ns) %% ns + 1L, (seq_len(ns) - 2L) %% ns + 1L)
  q <- rate_fun(from, to)
  Q <- Matrix::sparseMatrix(i = from, j = to, x = q, dims = c(ns, ns))
  Matrix::diag(Q) <- -Matrix::rowSums(Q)
  list(Q = Q, from = from, to = to)
}

test_that("stat_dist_deflate() solves pi Q = 0", {
  set.seed(1)
  g <- ring_Q(12, function(i, j) stats::rexp(length(i)))
  p <- stat_dist_deflate(g$Q)
  expect_equal(sum(p), 1)
  expect_true(all(p >= 0))
  expect_lt(max(abs(as.numeric(p %*% g$Q))), 1e-12)
  expect_equal(stat_dist_deflate(as.matrix(g$Q)), p)
})

test_that("ud_logistic() matches the stationary distribution of the logistic CTMC", {
  set.seed(2)
  ns <- 15
  pot <- stats::rnorm(ns)
  lam <- stats::rexp(ns) + 0.5
  for (clip in c(0, 0.8)) {
    g <- ring_Q(ns, function(i, j) lam[i] * stats::plogis(pot[j] - pot[i]))
    Q <- g$Q
    if (clip > 0) {
      qi <- -Matrix::diag(Q)
      Q <- Matrix::Diagonal(x = pmin(clip, qi) / qi) %*% Q
    }
    u <- ud_logistic(pot, lam, from = g$from, d = pot[g$to] - pot[g$from], clip = clip)
    expect_equal(u$ud, stat_dist_deflate(Q), tolerance = 1e-10)
    if (clip > 0) expect_true(any(u$clipped)) else expect_false(any(u$clipped))
  }
  expect_error(ud_logistic(pot, lam, clip = 1), "'from' and 'd'")
})

test_that("ud_table() adds HPD columns in cell order", {
  ud <- c(0.1, 0.5, 0.15, 0.25)
  tb <- ud_table(ud, data.frame(cell = 11:14, cellx = 1:4), hpd = c(0.5, 0.9), class = "my_ud")
  expect_s3_class(tb, c("my_ud", "data.frame"), exact = TRUE)
  expect_identical(tb$ud, ud)
  expect_identical(tb$hpd_50, c(NA, 0.5, NA, NA))
  expect_identical(tb$hpd_90, c(NA, 0.5, 0.15, 0.25))
  expect_identical(class(ud_table(ud, data.frame(cellx = 1:4))), "data.frame")
})
