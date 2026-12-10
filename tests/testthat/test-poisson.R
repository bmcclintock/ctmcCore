test_that("poisson_window() bounds both tails by tol / 4 and is tight", {
  alphas <- c(1e-3, 0.3, 1, 2.5, 10, 47.3, 300, 5e3, 1e5)
  for (tol in c(1e-6, 1e-8, 1e-12)) {
    w <- poisson_window(alphas, tol)
    for (i in seq_along(alphas)) {
      a <- alphas[i]
      ml <- w[i, "m_lower"]
      m <- w[i, "m"]
      expect_lte(ml, floor(a))
      expect_gte(m, floor(a))
      tw <- max(tol / 4, 1e-15)
      lo <- if (ml > 0) stats::ppois(ml - 1, a) else 0
      hi <- stats::ppois(m, a, lower.tail = FALSE)
      expect_lte(lo, tw * (1 + 1e-8))
      expect_lte(hi, tw * (1 + 1e-8))
      # not much wider than needed (the window has one deliberate extra term on each side):
      # two terms less on the right misses more than tw / 100
      if (m - 1 > floor(a)) expect_gt(stats::ppois(m - 2, a, lower.tail = FALSE), tw / 100)
    }
  }
  expect_equal(unname(poisson_window(c(0, -1, NaN), 1e-8)), matrix(0L, 3, 2))
})

test_that("poisson_m_upper() meets very small log tolerances", {
  for (a in c(0.5, 10, 200, 3000)) {
    for (lt in log(c(1e-10, 1e-100, 1e-250))) {
      m <- poisson_m_upper(a, lt)
      expect_gte(m, floor(a))
      expect_lte(stats::ppois(m, a, lower.tail = FALSE, log.p = TRUE), lt + 1e-6)
    }
  }
  expect_identical(poisson_m_upper(0, -20), 0L)
})

test_that("incremental Poisson weights match dpois() and refresh every 128 terms", {
  for (a in c(0.7, 25, 1000, 2.5e4)) {
    w <- poisson_window(a, 1e-10)
    p <- poisson_weights(a, w[1], w[2])
    n <- w[1]:w[2]
    # exp(n log a - a - lgamma(n + 1)) loses ~ a * eps to cancellation for large a
    expect_lt(max(abs(p / stats::dpois(n, a) - 1)), max(1e-13, 1e-14 * a))
    expect_gt(sum(p), 1 - 1e-9)
    # refresh points are exact (the incremental product drifts in between)
    k <- which(((n - w[1]) %% 128) == 0)
    expect_equal(p[k], exp(n[k] * log(a) - a - lgamma(n[k] + 1)), tolerance = 1e-14 * a)
  }
})
