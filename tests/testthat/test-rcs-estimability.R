test_that("estimable automatic RCS knots retain the existing placement rules", {
  x <- seq(0, 6, length.out = 200)
  for (df in 2:6) {
    expect_identical(mfp2:::rcs_default_knots(x, df),
                     mfp2:::rcs_knot_locations(x, df))
  }
  expect_identical(mfp2:::rcs_default_knots(c(NA_real_, Inf, x), 4L),
                   mfp2:::rcs_knot_locations(x, 4L))
  expect_error(mfp2:::rcs_default_knots(1:4, 4L), "six observations")
  expect_error(mfp2:::rcs_default_knots(rep(1:4, 2), 4L), "5 distinct values")
  dat <- data.frame(x = x, y = sin(x) + 0.1 * cos(seq_along(x)))
  knots <- mfp2:::rcs_knot_locations(x, 4L)
  automatic <- mfp2(y ~ rcs(x, select = 1, alpha = 1), data = dat, select = 1, alpha = 1,
                    verbose = FALSE)
  supplied <- mfp2(y ~ rcs(x, knots = knots, select = 1, alpha = 1), data = dat,
                   select = 1, alpha = 1, verbose = FALSE)
  query <- data.frame(x = c(-1, 0, 2, 4, 6, 7))
  expect_equal(automatic$rcs_specs$x$knots, knots)
  expect_equal(automatic$rcs_selected_df[["x"]], 4L)
  expect_equal(as.numeric(predict(automatic, newdata = query)),
               as.numeric(predict(supplied, newdata = query)), tolerance = 1e-8)
})

test_that("RCS retries unestimable proposals and keeps only retained warnings", {
  x <- rep(0:6, c(61, 74, 3, 4, 21, 34, 47))
  bad <- c(0, 0.25, 0.5, 0.75, 6)
  good <- c(0, 2, 4, 6)
  # Controlled proposals isolate the rank policy from the placement algorithm.
  # The first proposal is a valid knot vector with an aliased observed basis.
  testthat::local_mocked_bindings(
    rcs_knot_locations = function(x, df) {
      warning(if (df == 4L) "discarded proposal" else "retained proposal",
              call. = FALSE)
      if (df == 4L) bad else good
    }, .package = "mfp2"
  )
  bad_basis <- mfp2:::rcs_basis(x, bad, terms = mfp2:::rcs_basis_terms(bad))
  expect_lt(qr(cbind(1, bad_basis))$rank, ncol(bad_basis) + 1L)
  expect_warning(knots <- mfp2:::rcs_default_knots(x, 4L), "retained proposal")
  expect_equal(knots, good)
})

test_that("formula and matrix RCS adaptation uses fitting rows and saved knots", {
  x <- rep(0:6, c(61, 74, 3, 4, 21, 34, 47))
  rows <- seq_along(x)
  dat <- data.frame(x = c(x, seq(0, 6, length.out = 100)))
  dat$y <- sin(dat$x) + 0.1 * cos(seq_len(nrow(dat)) * sqrt(2))
  bad <- c(0, 0.25, 0.5, 0.75, 6)
  good <- c(0, 2, 4, 6)
  testthat::local_mocked_bindings(
    rcs_knot_locations = function(x, df) if (df == 4L) bad else good,
    .package = "mfp2"
  )
  expect_warning(
    formula_fit <- mfp2(y ~ rcs(x, center = FALSE, select = 1, alpha = 1), data = dat, subset = rows,
         select = 1, alpha = 1, verbose = FALSE),
    "maximum df reduced from 4 to 3"
  )
  expect_warning(
    matrix_fit <- mfp2(cbind(x = dat$x), dat$y, subset = rows,
         splines = list(x = rcs_spec()), center = FALSE,
         select = 1, alpha = 1, verbose = FALSE),
    "maximum df reduced from 4 to 3"
  )
  reference <- stats::lm(
    y ~ splines::ns(x, knots = c(2, 4), Boundary.knots = c(0, 6)),
    data = dat[rows, ]
  )
  query <- data.frame(x = c(-1, seq(0, 6, length.out = 31), 7))
  expected <- as.numeric(predict(reference, newdata = query))
  for (fit in list(formula_fit, matrix_fit)) {
    expect_equal(fit$rcs_specs$x$knots, good)
    expect_equal(fit$rcs_specs$x$df, 3L)
    expect_equal(fit$rcs_specs$x$candidate_df, c(2L, 3L))
    expect_equal(fit$rcs_selected_df[["x"]], 3L)
    expect_equal(fit$fp_terms["x", "df_initial"], 3)
    expect_equal(fit$fp_terms["x", "df_final"], 3)
    expect_equal(as.numeric(predict(fit, newdata = query)), expected,
                 tolerance = 1e-7)
  }
  # Prediction must use fitted metadata even when automatic placement fails.
  testthat::local_mocked_bindings(
    rcs_knot_locations = function(...) stop("unexpected knot placement"),
    .package = "mfp2"
  )
  restored <- unserialize(serialize(formula_fit, NULL))
  expect_equal(as.numeric(predict(restored, newdata = query)), expected,
               tolerance = 1e-7)
})

test_that("RCS rank checks include a retained zero indicator", {
  x <- rep(0:6, c(61, 74, 3, 4, 21, 34, 47))
  dat <- data.frame(x = x,
                    y = sin(x) + 2 * (x == 0) + 0.1 * cos(seq_along(x)))
  bad <- c(1, 1.25, 1.5, 1.75, 6)
  good <- c(1, 2.5, 4, 6)
  testthat::local_mocked_bindings(
    rcs_knot_locations = function(x, df) if (df == 4L) bad else good,
    .package = "mfp2"
  )
  # The four-df spline is estimable on all rows by itself, but aliases the
  # indicator. Including the indicator therefore changes the resolved maximum.
  expect_equal(mfp2:::rcs_default_knots(x[x > 0], 4L, fitted_values = x), bad)
  expect_equal(mfp2:::rcs_default_knots(x[x > 0], 4L, fitted_values = x,
                                      indicator = TRUE), good)
  expect_warning(
    formula_fit <- mfp2(y ~ rcs(x, catzero = TRUE, center = FALSE, select = 1, alpha = 1), data = dat,
         select = 1, alpha = 1, verbose = FALSE),
    "maximum df reduced from 4 to 3"
  )
  expect_warning(
    matrix_fit <- mfp2(cbind(x = x), dat$y, splines = list(x = rcs_spec()),
         catzero_vars = "x", center = FALSE, select = 1, alpha = 1,
         verbose = FALSE), "maximum df reduced from 4 to 3"
  )
  reference <- stats::lm(
    y ~ splines::ns(x, knots = c(2.5, 4), Boundary.knots = c(1, 6)) + I(x == 0),
    data = dat
  )
  query <- data.frame(x = c(0, 0.5, 1, 3, 5, 6, 7))
  for (fit in list(formula_fit, matrix_fit)) {
    expect_true(fit$catzero[["x"]])
    expect_equal(fit$rcs_specs$x$df, 3L)
    expect_equal(fit$fp_terms["x", "df_final"], 4)
    expect_equal(as.numeric(predict(fit, newdata = query)),
                 as.numeric(predict(reference, newdata = query)), tolerance = 1e-7)
  }
})

test_that("automatic RCS retries down to two df and reports unsupported designs", {
  x <- rep(0:6, each = 10)
  supported <- TRUE
  testthat::local_mocked_bindings(
    rcs_knot_locations = function(x, df) {
      if (df == 2L && supported) c(0, 3, 6) else seq(10, length.out = df + 1L)
    }, .package = "mfp2"
  )
  expect_equal(mfp2:::rcs_default_knots(x, 4L), c(0, 3, 6))
  supported <- FALSE
  expect_error(mfp2:::rcs_default_knots(x, 4L),
                "do not yield an estimable spline on the fitting rows")
})

test_that("missing RCS knot proposals are retried with a clear terminal error", {
  x <- seq(0, 6, length.out = 100)
  good <- c(0, 2, 4, 6)
  testthat::local_mocked_bindings(
    rcs_knot_locations = function(x, df) if (df == 3L) good else NULL,
    .package = "mfp2"
  )
  expect_equal(mfp2:::rcs_default_knots(x, 4L), good)
  expect_error(mfp2:::rcs_default_knots(x, 2L), "fewer than three distinct")
})

test_that("supplied RCS knots bypass automatic adaptation", {
  x <- rep(0:6, c(61, 74, 3, 4, 21, 34, 47))
  dat <- data.frame(x = x, y = sin(x) + 0.1 * cos(seq_along(x)))
  testthat::local_mocked_bindings(
    rcs_knot_locations = function(...) stop("unexpected automatic placement"),
    .package = "mfp2"
  )
  fit <- mfp2(y ~ rcs(x, knots = c(0, 2, 4, 6), select = 1, alpha = 1), data = dat,
               select = 1, alpha = 1, verbose = FALSE)
  expect_equal(fit$rcs_specs$x$knots, c(0, 2, 4, 6))
  expect_error(
    mfp2(y ~ rcs(x, knots = c(0, 0.25, 0.5, 0.75, 6)), data = dat,
         verbose = FALSE), "rank-deficient|constant or non-informative"
  )
  expect_error(
    mfp2(cbind(x = x), dat$y,
         splines = list(x = rcs_spec(knots = c(0, 0.25, 0.5, 0.75, 6))),
         verbose = FALSE), "rank-deficient|constant or non-informative"
  )
})
