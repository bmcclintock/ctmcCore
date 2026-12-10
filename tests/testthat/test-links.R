x <- c(-800, -40, -3.2, -1e-12, 0, 1e-12, 0.7, 5, 40, 709, 709.8, 800)

test_that("C++ links match R reference formulas", {
  for (a in c(1, 3.5)) {
    r <- ctmc_link(x, "soft_plus", a = a)
    expect_equal(r$f, pmax(0, x) + log1p(exp(-abs(a * x))) / a, tolerance = 1e-15)
    expect_equal(r$df, stats::plogis(a * x), tolerance = 1e-15)
  }
  r <- ctmc_link(x, "log")
  big <- x >= log(.Machine$double.xmax)
  expect_identical(r$f[!big], exp(x[!big]))
  expect_identical(r$f[big], rep(.Machine$double.xmax, sum(big)))  # as arma::trunc_exp()
  expect_identical(r$df, r$f)
  r <- ctmc_link(x, "logit", L = 0.5, U = 4)
  s <- stats::plogis(x)
  expect_equal(r$f, 0.5 + 3.5 * s, tolerance = 1e-15)
  expect_equal(r$df, 3.5 * s * (1 - s), tolerance = 1e-15)
  r <- ctmc_link(x, "logistic")
  expect_equal(r$f, s, tolerance = 1e-15)
  expect_equal(r$df, s * (1 - s), tolerance = 1e-15)
  expect_false(any(is.nan(unlist(r))))
})

test_that("link_eval() (R) agrees with ctmc_link() (C++) and codes work", {
  for (lk in c("soft_plus", "log", "logit", "logistic")) {
    a <- if (lk == "soft_plus") 2 else 1
    cpp <- ctmc_link(x, lk, a = a, L = 0.1, U = 3)
    rr <- link_eval(x, lk, a = a, L = 0.1, U = 3)
    # (the R log link caps at exp(log(DBL_MAX)), 2e-14 below DBL_MAX)
    expect_equal(rr$f, cpp$f, tolerance = 1e-13)
    expect_equal(rr$df, cpp$df, tolerance = 1e-13)
    code <- match(lk, c("soft_plus", "log", "logit", "logistic"))
    expect_identical(ctmc_link(x, code, a = a, L = 0.1, U = 3), cpp)
    expect_identical(link_eval(x, code, a = a, L = 0.1, U = 3), rr)
  }
  expect_error(ctmc_link(1, "probit"), "Unknown link")
  expect_error(link_eval(1, "probit"), "Unknown link")
})

test_that("derivatives are consistent with finite differences", {
  xx <- c(-3, -0.4, 0.3, 2)
  h <- 1e-6
  for (lk in c("soft_plus", "log", "logit", "logistic")) {
    num <- (ctmc_link(xx + h, lk, a = 2, U = 2)$f - ctmc_link(xx - h, lk, a = 2, U = 2)$f) / (2 * h)
    expect_equal(ctmc_link(xx, lk, a = 2, U = 2)$df, num, tolerance = 1e-7)
  }
})
