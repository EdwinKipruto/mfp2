# Regression tests for automatic RCS knots with a frequent extreme value,
# the exact linear RCS tail, and the B-spline extrapolation warning.

test_that("automatic RCS knots handle few values beyond a frequent extreme", {
  x <- c(rep(0, 40), 1:5)
  knots <- mfp2:::rcs_knot_locations(x, 2L)
  expect_equal(knots, c(1, 3.5, 4.7))
  # The mirror case: a frequent maximum.
  expect_equal(mfp2:::rcs_knot_locations(c(1:5, rep(10, 40)), 2L),
               c(2.5, 3.7, 5))
  d <- data.frame(x = x, y = sin(seq_along(x)) + x)
  fit <- expect_no_error(mfp2(y ~ rcs(x, df = 2), data = d, verbose = FALSE))
  expect_equal(fit$spline_specs$x$knots, c(1, 3.5, 4.7))
  expect_true(all(is.finite(predict(fit, newdata = data.frame(x = c(0, 2.5, 5))))))
})

test_that("automatic RCS knots are unchanged where the usual rule applies", {
  x <- c(rep(0, 40), 1:7)
  expect_equal(mfp2:::rcs_knot_locations(x, 2L), c(1, 3, 4.5))
  if (requireNamespace("Hmisc", quietly = TRUE)) {
    for (df in 2:4) {
      expect_equal(
        mfp2:::rcs_knot_locations(x, df),
        as.numeric(suppressWarnings(
          Hmisc::rcspline.eval(x, nk = df + 1L, knots.only = TRUE)
        ))
      )
    }
  }
})

test_that("RCS columns are exactly linear far beyond the last knot", {
  x <- 1e8 + 0:2
  basis <- mfp2:::rcs_basis(x, c(1, 2, 3))
  expect_equal(basis[, 2L], 1.5 * (x - 2))
  # Very large knot locations must not overflow.
  huge <- mfp2:::rcs_basis(4e105, c(1, 2, 3) * 1e105)
  expect_true(all(is.finite(huge)))
  expect_equal(unname(huge[, 2L]), 3e105, tolerance = 1e-12)
  # Missing values stay missing on both sides of the last knot.
  expect_equal(is.na(mfp2:::rcs_basis(c(NA, 2, 4), c(1, 2, 3))[, 2L]),
               c(TRUE, FALSE, FALSE))
  # Unchanged inside and just beyond the knots.
  knots <- c(10, 25, 40, 60, 90)
  z <- c(seq(0, 90, length.out = 50), 90 + c(1e-8, 0.5, 5, 50))
  scale <- (90 - 10)^(2 / 3)
  cubic <- function(j) {
    pmax((z - knots[j]) / scale, 0)^3 +
      ((knots[4] - knots[j]) * pmax((z - knots[5]) / scale, 0)^3 -
         (knots[5] - knots[j]) * pmax((z - knots[4]) / scale, 0)^3) /
      (knots[5] - knots[4])
  }
  reference <- sapply(1:3, cubic)
  expect_equal(unname(mfp2:::rcs_basis(z, knots)[, -1L]), reference,
               tolerance = 1e-12)
  # Predictions from a fitted model are linear far out.
  set.seed(11)
  d <- data.frame(x = runif(200, 0, 10))
  d$y <- log1p(d$x) + rnorm(200, sd = 0.1)
  fit <- mfp2(y ~ rcs(x, df = 4, select = 1, alpha = 1), data = d,
              verbose = FALSE)
  expect_gt(fit$spline_selected_df[["x"]], 1L)
  p <- predict(fit, newdata = data.frame(x = 1e8 + c(0, 1e6, 2e6)))
  expect_equal(diff(diff(unname(p))), 0, tolerance = 1e-6)
})

test_that("B-spline extrapolation warning depends on the selected form", {
  outside_warning <- "outside the fitted boundary knots"
  x <- seq(1, 5, length.out = 100)
  d <- data.frame(x = x, y = 10 * x + sin(seq_along(x)))
  linear <- mfp2(y ~ bs(x, alpha = 0), data = d, keep = "x", verbose = FALSE)
  expect_equal(linear$spline_selected_df[["x"]], 1L)
  expect_no_warning(predict(linear, data.frame(x = -1)))

  set.seed(2)
  z <- c(rep(0, 60), runif(140, 1, 5))
  dz <- data.frame(x = z, y = 5 * (z == 0) + rnorm(200, sd = 0.1))
  indicator_only <- mfp2(y ~ bs(x, spike = TRUE), data = dz, verbose = FALSE)
  expect_equal(indicator_only$spline_selected_df[["x"]], 0L)
  expect_no_warning(predict(indicator_only, data.frame(x = 8)))

  Z <- matrix(z, dimnames = list(NULL, "x"))
  matrix_fit <- mfp2(Z, dz$y, splines = list(x = bs_spec()), spike_vars = "x",
                     verbose = FALSE)
  expect_equal(matrix_fit$spline_selected_df[["x"]], 0L)
  expect_no_warning(predict(matrix_fit, newdata = data.frame(x = 8)))

  set.seed(5)
  xn <- runif(200, 1, 5)
  dn <- data.frame(x = xn, y = sin(2 * xn) + rnorm(200, sd = 0.05))
  nonlinear <- mfp2(y ~ bs(x), data = dn, verbose = FALSE)
  expect_gt(nonlinear$spline_selected_df[["x"]], 1L)
  expect_warning(predict(nonlinear, data.frame(x = 8)), outside_warning)
})
