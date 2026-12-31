# Spline prediction inputs: result columns, rebuilt spline columns, contrast
# references, and clear checks of spline arguments.

value_named_spline_data <- function() {
  set.seed(1)
  value <- runif(200, 0, 10)
  list(value = value, y = 2 + sin(value) + value + rnorm(200, sd = 0.2))
}

test_that("term results are correct for a predictor named `value`", {
  d <- value_named_spline_data()
  fit <- mfp2(cbind(value = d$value), d$y,
              splines = list(value = rcs_spec(df = 4)),
              force_max_fp_vars = "value", verbose = FALSE)
  nd <- data.frame(value = 8)
  term <- predict(fit, newdata = nd, type = "terms", terms = "value",
                  terms_seq = "data")$value
  full <- predict(fit, newdata = nd)
  expect_equal(term$value, unname(full))
  expect_true(term$lower < term$value && term$value < term$upper)
  expect_named(term, c("variable", "variable_pre", "value", "se",
                       "lower", "upper"))
  contrast <- predict(fit, newdata = nd, type = "contrasts", terms = "value",
                      terms_seq = "data", ref = list(value = 8))$value
  expect_equal(c(contrast$value, contrast$se, contrast$lower, contrast$upper),
               c(0, 0, 0, 0))
})

test_that("spline columns are always rebuilt from the original predictor", {
  set.seed(2)
  z <- c(rep(0, 40), runif(160, 1, 10))
  d <- data.frame(x = z, y = 1 + log1p(z) + rnorm(200, sd = 0.1))
  fit <- mfp2(y ~ rcs(x, df = 3, force_max = TRUE), data = d, verbose = FALSE)
  # Basis columns with the values for x = 0, which must be ignored.
  basis_names <- grep("^rcs", colnames(fit$x_original), value = TRUE)
  expect_gt(length(basis_names), 0L)
  at_zero <- as.data.frame(fit$x_original[which(d$x == 0)[1], basis_names,
                                          drop = FALSE], check.names = FALSE)
  stale <- cbind(data.frame(x = 8), at_zero)
  expect_equal(predict(fit, newdata = stale),
               predict(fit, newdata = data.frame(x = 8)))
  expect_error(predict(fit, newdata = at_zero[, basis_names, drop = FALSE]),
               "Missing required variable\\(s\\) in `newdata`: x")

  mfit <- mfp2(cbind(x = z), d$y, splines = list(x = rcs_spec(df = 3)),
               force_max_fp_vars = "x", verbose = FALSE)
  stale_matrix <- data.frame(x = 8, x__spline2 = 0, x__spline3 = 0)
  expect_equal(predict(mfit, newdata = stale_matrix),
               predict(mfit, newdata = data.frame(x = 8)))

  y0 <- 2 * (z == 0) + rnorm(200, sd = 0.05)
  indicator_only <- mfp2(cbind(x = z), y0, splines = list(x = rcs_spec(df = 3)),
                         spike_vars = "x", verbose = FALSE)
  expect_equal(indicator_only$spline_selected_df[["x"]], 0L)
  expect_error(predict(indicator_only, newdata = data.frame(x__zero = 2)),
               "`newdata` must contain `x`")
})

test_that("indicator-only spline contrasts follow the FP reference rule", {
  set.seed(1)
  z <- c(rep(0, 80), runif(120, 1, 10))
  d <- data.frame(x = z, y = 2 * (z == 0) + rnorm(200, sd = 0.05))
  spline_fit <- mfp2(y ~ rcs(x, df = 3, spike = TRUE), data = d, verbose = FALSE)
  fp_fit <- mfp2(y ~ fp(x, spike = TRUE), data = d, verbose = FALSE)
  expect_equal(spline_fit$spline_selected_df[["x"]], 0L)
  nd <- data.frame(x = c(0, 1, 2))
  s <- predict(spline_fit, nd, type = "contrasts", terms = "x", terms_seq = "data")$x
  f <- predict(fp_fit, nd, type = "contrasts", terms = "x", terms_seq = "data")$x
  expect_equal(s$value, f$value)
  expect_equal(s$variable, c(0, 1, 2))
  expect_equal(f$variable, c(0, 1, 2))
  expect_equal(s$variable_pre, c(1, 0, 0))
  # Without newdata the fitting values give the reference and the display.
  s_fit <- predict(spline_fit, type = "terms", terms = "x", terms_seq = "data")$x
  expect_equal(s_fit$variable, z)
})

test_that("a B-spline contrast reference outside the boundaries warns", {
  x <- seq(0, 10, length.out = 200)
  set.seed(3)
  d <- data.frame(x = x, y = sin(x) + rnorm(200, sd = 0.1))
  fit <- mfp2(y ~ bs(x, df = 6, force_max = TRUE), data = d, verbose = FALSE)
  expect_warning(
    predict(fit, data.frame(x = c(2, 5)), type = "contrasts", terms = "x",
            terms_seq = "data", ref = list(x = 50)),
    "contrast reference 50 lies outside the fitted boundary knots"
  )
  expect_no_warning(
    predict(fit, data.frame(x = c(2, 5)), type = "contrasts", terms = "x",
            terms_seq = "data", ref = list(x = 5))
  )
  linear <- mfp2(y ~ bs(x, df = 6), data = data.frame(x = x, y = x + rnorm(200)),
                 verbose = FALSE)
  if (identical(linear$spline_selected_df[["x"]], 1L)) {
    expect_no_warning(predict(linear, data.frame(x = 2), type = "contrasts",
                              terms = "x", ref = list(x = 50)))
  }
})

test_that("an all-zero equidistant request gives one zero row", {
  set.seed(4)
  z <- c(rep(0, 60), runif(140, 1, 10))
  d <- data.frame(x = z, y = (z == 0) + log1p(z) + rnorm(200, sd = 0.05))
  fit <- mfp2(y ~ rcs(x, df = 3, spike = TRUE), data = d, verbose = FALSE)
  expect_gt(fit$spline_selected_df[["x"]], 0L)
  res <- predict(fit, data.frame(x = 0), type = "terms", terms = "x",
                 terms_seq = "equidistant", nseq = 5)$x
  expect_equal(nrow(res), 1L)
  expect_equal(res$variable, 0)
})

test_that("a one-column matrix is accepted as the spline predictor", {
  set.seed(5)
  x <- runif(200, 1, 10)
  d <- data.frame(x = x, y = log(x) + rnorm(200, sd = 0.1))
  nd_vector <- data.frame(x = c(2, 5))
  nd_matrix <- data.frame(x = I(matrix(c(2, 5), ncol = 1)))
  formula_fit <- mfp2(y ~ rcs(x, df = 3, force_max = TRUE), data = d,
                      verbose = FALSE)
  matrix_fit <- mfp2(cbind(x = x), d$y, splines = list(x = rcs_spec(df = 3)),
                     force_max_fp_vars = "x", verbose = FALSE)
  expect_equal(predict(formula_fit, nd_matrix), predict(formula_fit, nd_vector))
  expect_equal(predict(matrix_fit, nd_matrix), predict(matrix_fit, nd_vector))
})

test_that("an aliased maximum spline suggests a lower df", {
  set.seed(6)
  x <- runif(200, 0, 10)
  knots <- c(1, 3, 5, 7, 9)
  basis <- mfp2:::rcs_basis(x, knots, terms = mfp2:::rcs_basis_terms(knots))
  d <- data.frame(x = x, z = basis[, 4L], y = sin(x) + rnorm(200, sd = 0.2))
  expect_error(mfp2(y ~ rcs(x, knots = knots) + z, data = d, verbose = FALSE),
               "lower maximum `df`")
  expect_s3_class(mfp2(y ~ rcs(x, knots = knots[c(1, 3, 5)]) + z, data = d,
                       verbose = FALSE), "mfp2")
})

test_that("automatic B-spline knots use the values inside the boundary knots", {
  x <- c(rep(4, 30), rep(4.8, 10), rep(5, 10), rep(5.2, 10), rep(6, 30))
  set.seed(7)
  d <- data.frame(x = x, y = x^2 + rnorm(90, sd = 0.1))
  fit <- suppressWarnings(mfp2(
    y ~ bs(x, df = 4, boundary_knots = c(4.6, 5.4), force_max = TRUE),
    data = d, verbose = FALSE
  ))
  expect_equal(fit$spline_specs$x$knots, 5)
  messages <- character(0L)
  withCallingHandlers(
    mfp2(y ~ bs(x, df = 6, boundary_knots = c(4.6, 5.4)), data = d,
         verbose = FALSE),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl(
    "maximum df reduced from 6 to 4: the larger spline is not estimable",
    messages, fixed = TRUE
  )))

  x3 <- c(rep(4, 30), 4.5, 4.75, 5, 5.25, 5.5, rep(4.75, 5), rep(5, 5),
          rep(5.25, 5), rep(6, 30))
  d3 <- data.frame(x = x3, y = x3^3 + rnorm(length(x3), sd = 0.1))
  fit3 <- suppressWarnings(mfp2(
    y ~ bs(x, df = 6, boundary_knots = c(4.4, 5.6), force_max = TRUE),
    data = d3, verbose = FALSE
  ))
  expect_equal(fit3$spline_specs$x$df, 6L)
  expect_equal(fit3$spline_specs$x$knots,
               as.numeric(attr(suppressWarnings(splines::bs(
                 x3, df = 6, Boundary.knots = c(4.4, 5.6))), "knots")))

  few <- data.frame(x = rep(1:3, 20), y = rnorm(60))
  expect_warning(fit_few <- mfp2(y ~ bs(x), data = few, verbose = FALSE),
                 "only 3 distinct values; .* modelled as linear")
  expect_equal(fit_few$spline_specs$x$df, 1L)
})

test_that("spline calls are found in parsed terms, not in text", {
  set.seed(8)
  d <- data.frame(x = runif(100, 1, 10),
                  group = sample(c("bs(", "other"), 100, TRUE))
  d$y <- log(d$x) + (d$group == "bs(") + rnorm(100, sd = 0.1)
  expect_s3_class(mfp2(y ~ rcs(x, df = 3) + I(group == "bs("), data = d,
                       verbose = FALSE), "mfp2")
  expect_true(mfp2:::contains_spline_call("I(rcs(x))"))
  expect_false(mfp2:::contains_spline_call('I(group == "rcs(")'))
  expect_error(mfp2(y ~ splines::bs(x, degree = 1), data = d, verbose = FALSE),
               "cannot be used in an `mfp2\\(\\)` formula")
})

test_that("powers cannot target generated spline columns", {
  set.seed(9)
  x <- runif(100, 1, 10)
  y <- log(x) + rnorm(100, sd = 0.1)
  expect_error(mfp2(cbind(x = x), y, splines = list(x = rcs_spec(df = 3)),
                    powers = list(x__spline2 = c(1, 2)), verbose = FALSE),
               "`powers` cannot be specified for a spline column")
})

test_that("knot matrices and very large df are checked clearly", {
  x <- 1:20
  expect_equal(unclass(rcs(x, knots = matrix(c(2, 5, 9), nrow = 1)))[, 1:2],
               unclass(rcs(x, knots = c(2, 5, 9)))[, 1:2])
  expect_equal(unclass(rcs(x, knots = matrix(c(2, 5, 9), ncol = 1)))[, 1:2],
               unclass(rcs(x, knots = c(2, 5, 9)))[, 1:2])
  expect_error(rcs(x, knots = matrix(c(9, 5, 1), nrow = 1)),
               "strictly increasing")
  expect_error(rcs(x, knots = matrix(1:6, nrow = 2)), "must be a vector")
  expect_error(rcs(x, df = 2^31), "`df` in rcs\\(x\\) must be a whole number of at least 1")
  expect_error(bs(x, df = 2.5), "`df` in bs\\(x\\) must be a whole number of at least 4")
  expect_no_warning(expect_error(
    mfp2(cbind(x = x), log(x), splines = list(x = rcs_spec(df = 2^31)),
         verbose = FALSE),
    "`df` in rcs_spec\\(\\) for `x` must be a whole number of at least 1"
  ))
})

test_that("bs() rejects Boundary.knots and points to boundary_knots", {
  set.seed(11)
  d <- data.frame(x = runif(60), y = rnorm(60))
  expect_error(bs(d$x, Boundary.knots = c(0, 1)), "Use `boundary_knots` instead")
  expect_error(mfp2(y ~ bs(x, Boundary.knots = c(0, 1)), data = d, verbose = FALSE),
               "boundary_knots")
  expect_error(bs(d$x, foo = 1), "Unused argument")
  fit <- mfp2(y ~ bs(x, boundary_knots = c(-0.1, 1.1), select = 1), data = d,
              verbose = FALSE)
  expect_equal(fit$spline_specs$x$boundary_knots, c(-0.1, 1.1))
})

test_that("FP and spline terms return the same columns", {
  set.seed(5)
  d <- data.frame(x = runif(150, 1, 5), z = runif(150, 1, 5))
  d$y <- sin(d$x) + log(d$z) + rnorm(150, sd = 0.3)
  d$cat <- factor(sample(letters[1:3], 150, replace = TRUE))
  columns <- c("variable", "variable_pre", "value", "se", "lower", "upper")
  for (form in list(y ~ rcs(x, select = 1) + fp(z, select = 1),
                    y ~ bs(x, select = 1) + fp(z, select = 1))) {
    fit <- mfp2(form, data = d, verbose = FALSE)
    for (type in c("terms", "contrasts")) {
      res <- predict(fit, type = type)
      expect_named(res$x, columns)
      expect_named(res$z, columns)
    }
  }
  fit <- mfp2(cat ~ rcs(x, select = 1, alpha = 1), data = d,
              family = "multinomial", verbose = FALSE)
  for (type in c("terms", "contrasts")) {
    expect_setequal(names(predict(fit, type = type)$x), c(columns, "logit"))
  }
})
