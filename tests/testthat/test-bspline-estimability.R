test_that("automatic knots retry a smaller estimable B-spline", {
  x <- rep(0:6, c(61, 74, 3, 4, 21, 34, 47))
  original <- c(0.75, 1, 5)
  original_design <- cbind(1, mfp2:::bspline_basis(x, original, c(0, 6)))
  expect_lt(qr(original_design)$rank, ncol(original_design))

  knots <- mfp2:::bspline_default_knots(x, 6L, c(0, 6))
  expect_equal(as.vector(knots), c(1, 4))
  expect_match(attr(knots, "reduction_reason"), "not estimable")
  design <- cbind(1, mfp2:::bspline_basis(x, knots, c(0, 6)))
  expect_equal(qr(design)$rank, ncol(design))

  regular <- seq(0, 6, length.out = 100)
  expect_equal(mfp2:::bspline_default_knots(regular, 6L, c(0, 6)),
               as.numeric(stats::quantile(regular, c(0.25, 0.5, 0.75))))
})

test_that("formula and matrix fits reduce knots using only fitting rows", {
  x <- rep(0:6, c(61, 74, 3, 4, 21, 34, 47))
  rows <- seq_along(x)
  # The extra rows make the full-data design estimable. They must not mask
  # the rank deficiency of the rows actually used for fitting.
  dat <- data.frame(x = c(x, seq(0, 6, length.out = 100)))
  dat$y <- sin(dat$x) + 0.1 * cos(seq_len(nrow(dat)) * sqrt(2))
  expect_warning(
    formula_fit <- mfp2(y ~ bs(x, df = 6, center = FALSE, select = 1, alpha = 1), data = dat, subset = rows,
         select = 1, alpha = 1, verbose = FALSE),
    "maximum df reduced from 6 to 5"
  )
  expect_warning(
    matrix_fit <- mfp2(cbind(x = dat$x), dat$y, subset = rows,
         splines = list(x = bs_spec(df = 6)), center = FALSE,
         select = 1, alpha = 1, verbose = FALSE),
    "maximum df reduced from 6 to 5"
  )
  reference <- stats::lm(
    y ~ splines::bs(x, knots = c(1, 4), Boundary.knots = c(0, 6)),
    data = dat[rows, ]
  )
  query <- data.frame(x = seq(0, 6, length.out = 31))
  expected <- as.numeric(predict(reference, newdata = query))
  for (fit in list(formula_fit, matrix_fit)) {
    expect_equal(fit$bspline_specs$x$knots, c(1, 4))
    expect_equal(fit$bspline_specs$x$df, 5L)
    expect_equal(fit$bspline_specs$x$candidate_df, c(4L, 5L))
    expect_equal(fit$bspline_selected_df[["x"]], 5L)
    expect_equal(fit$fp_terms["x", "df_initial"], 5)
    expect_equal(fit$fp_terms["x", "df_final"], 5)
    expect_equal(as.numeric(predict(fit, newdata = query)), expected,
                 tolerance = 1e-7)
  }
})

test_that("automatic knot rank checks include a retained zero indicator", {
  x <- rep(0:6, c(61, 74, 3, 4, 21, 34, 47))
  dat <- data.frame(x = x,
                    y = sin(x) + 2 * (x == 0) + 0.1 * cos(seq_along(x)))
  knots <- mfp2:::bspline_default_knots(x[x > 0], 6L, c(0, 6),
                                       fitted_values = x, indicator = TRUE)
  expect_equal(as.vector(knots), 4)
  design <- cbind(1, mfp2:::bspline_basis(x, knots, c(0, 6), indicator = TRUE))
  expect_equal(qr(design)$rank, ncol(design))

  expect_warning(
    formula_fit <- mfp2(y ~ bs(x, df = 6, catzero = TRUE, center = FALSE, select = 1, alpha = 1), data = dat,
         select = 1, alpha = 1, verbose = FALSE),
    "maximum df reduced from 6 to 4"
  )
  expect_warning(
    matrix_fit <- mfp2(cbind(x = x), dat$y, splines = list(x = bs_spec(df = 6)),
         catzero_vars = "x", center = FALSE, select = 1, alpha = 1,
         verbose = FALSE), "maximum df reduced from 6 to 4"
  )
  # With zero handling the spline describes the positive values only: its
  # default boundaries span them and its columns are zero at x = 0.
  positive_basis <- function(v, knots) {
    b <- matrix(0, length(v), length(knots) + 3L)
    b[v > 0, ] <- splines::bs(v[v > 0], knots = knots,
                              Boundary.knots = range(x[x > 0]))
    b
  }
  query <- data.frame(x = c(0, 1, 3, 5, 6))
  for (fit in list(formula_fit, matrix_fit)) {
    fitted_knots <- fit$bspline_specs$x$knots
    expect_equal(fit$bspline_specs$x$boundary_knots, range(x[x > 0]))
    reference_basis <- positive_basis(x, fitted_knots)
    reference <- stats::lm(dat$y ~ reference_basis + I(x == 0))
    reference_query <- cbind(1, positive_basis(query$x, fitted_knots),
                             query$x == 0) %*% stats::coef(reference)
    expect_true(fit$bspline_specs$x$indicator)
    expect_true(fit$catzero[["x"]])
    expect_equal(fit$bspline_specs$x$df, 4L)
    expect_equal(fit$fp_terms["x", "df_final"], 5)
    expect_equal(as.numeric(predict(fit, newdata = query)),
                 as.numeric(reference_query), tolerance = 1e-7)
  }
})

test_that("supplied B-spline knots are never silently reduced", {
  x <- rep(0:6, c(61, 74, 3, 4, 21, 34, 47))
  dat <- data.frame(x = x, y = sin(x) + 0.1 * cos(seq_along(x)))
  expect_error(
    mfp2(y ~ bs(x, knots = c(0.75, 1, 5)), data = dat, verbose = FALSE),
    "rank-deficient|constant or non-informative"
  )
  expect_error(
    mfp2(cbind(x = x), dat$y,
         splines = list(x = bs_spec(knots = c(0.75, 1, 5))), verbose = FALSE),
    "rank-deficient|constant or non-informative"
  )
})

test_that("unsupported indicator designs give a clear automatic-knot error", {
  x <- c(rep(0, 30), rep(1, 70), 2:5)
  dat <- data.frame(x = x, y = sin(x) + 0.1 * cos(seq_along(x)))
  expect_error(
    mfp2(y ~ bs(x, catzero = TRUE), data = dat, verbose = FALSE),
    "do not yield an estimable spline on the fitting rows|no distinct interior location"
  )
})
