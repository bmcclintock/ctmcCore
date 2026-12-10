test_that("Ctl::cap() flags the first offending alpha and aborts", {
  expect_identical(ctl_cap(c(1, 10, 100), 1e6),
                   c(n_capped = 0, over = 0, over_at = 0, abort = 0))
  expect_identical(ctl_cap(c(1, 2e6, 5e6), 1e6),
                   c(n_capped = 2, over = 1, over_at = 2e6, abort = 1))
  expect_identical(ctl_cap(c(1e9, 1e12), 0)[["n_capped"]], 0)   # 0 = no cap
  expect_identical(ctl_cap(1e6, 1e6)[["over"]], 0)              # strictly greater
})

test_that("shared constants", {
  k <- ctmc_constants()
  expect_identical(k[["kTruncRelTol"]], 1e-6)
  expect_identical(k[["kTruncMinLogTol"]], -690)
  expect_identical(k[["kDropRelTol"]], 1e-6)
  expect_identical(k[["kLookback"]], 4)
  expect_identical(k[["kCarryRelTol"]], 1e-4)
  expect_identical(k[["kDefaultMaxUnif"]], 1e6)
  expect_identical(k[["api_version"]], 1)
})

test_that("unif_cap() / is_unif_cap_error()", {
  expect_identical(unif_cap(list()), 1e6)
  expect_identical(unif_cap(list(max_unif = 0)), 0)
  expect_identical(unif_cap(list(max_unif = 5L)), 5)
  expect_identical(unif_cap(list(), default = 10), 10)
  e1 <- simpleError("walk_unif_cap: too many")
  e2 <- simpleError("mmpp_unif_cap: too many")
  expect_true(is_unif_cap_error(e1))
  expect_true(is_unif_cap_error(e2))
  expect_true(is_unif_cap_error(e1, "walk"))
  expect_false(is_unif_cap_error(e1, "mmpp"))
  expect_false(is_unif_cap_error(simpleError("other: walk_unif_cap")))
  expect_false(is_unif_cap_error("walk_unif_cap"))
})

test_that("hess_from_grad() and is_col_const()", {
  A <- matrix(c(2, 1, 1, 6), 2)
  expect_equal(hess_from_grad(function(b) as.vector(A %*% b), c(1, -2)), A, tolerance = 1e-10)
  H <- hess_from_grad(function(b) c(cos(b[1]) * b[2], sin(b[1]) + 2 * b[2]), c(0.3, 2))
  expect_true(isSymmetric(H))
  expect_identical(is_col_const(cbind(1, 1:3, 0.1, c(0.3, 0.1 + 0.2, 0.3))),
                   c(TRUE, FALSE, TRUE, FALSE))
  expect_identical(is_col_const(matrix(1, 1, 2)), c(FALSE, FALSE))
  expect_identical(is_col_const(matrix(0, 3, 0)), logical(0))
})
