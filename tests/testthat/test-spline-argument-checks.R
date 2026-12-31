# Named spline arguments in any order, FP df validation with matrix splines,
# and the error for predictors with a very large offset.

test_that("rcs() and bs() accept the predictor as a named argument anywhere", {
  set.seed(1)
  d <- data.frame(age = runif(60, 40, 80))
  d$y <- log(d$age) + rnorm(60, sd = 0.01)
  ref_rcs <- mfp2(y ~ rcs(age, df = 3, force_max = TRUE), data = d,
                  verbose = FALSE)
  for (fm in list(y ~ rcs(df = 3, x = age, force_max = TRUE),
                  y ~ rcs(df = 3, age, force_max = TRUE),
                  y ~ mfp2::rcs(force_max = TRUE, df = 3, x = age))) {
    fit <- mfp2(fm, data = d, verbose = FALSE)
    expect_equal(unname(fitted(fit)), unname(fitted(ref_rcs)))
    expect_equal(unname(predict(fit, newdata = d[1:5, , drop = FALSE])),
                 unname(predict(ref_rcs, newdata = d[1:5, , drop = FALSE])))
  }
  ref_bs <- mfp2(y ~ bs(age, df = 4, force_max = TRUE), data = d,
                 verbose = FALSE)
  fit <- mfp2(y ~ bs(df = 4, x = age, force_max = TRUE), data = d,
              verbose = FALSE)
  expect_equal(unname(fitted(fit)), unname(fitted(ref_bs)))
  expect_equal(unname(predict(fit, newdata = d[1:5, , drop = FALSE])),
               unname(predict(ref_bs, newdata = d[1:5, , drop = FALSE])))
  fit1 <- mfp2(y ~ rcs(df = 1, x = age), data = d, verbose = FALSE)
  expect_equal(fit1$spline_selected_df[["age"]], 1L)
})

test_that("an invalid FP df is rejected with or without matrix splines", {
  X <- cbind(x = 1:30, z = (1:30)^2 + sin(1:30))
  y <- log(X[, "z"]) + 0.1 * cos(X[, "x"])
  expect_error(mfp2(X, y, df = 2.5, verbose = FALSE), "integer values")
  expect_error(mfp2(X, y, df = 2.5, verbose = FALSE,
                    splines = list(x = rcs_spec(df = 1))), "integer values")
  expect_error(mfp2(X, y, df = c(z = 3), verbose = FALSE,
                    splines = list(x = rcs_spec(df = 3))), "must be even")
  # Valid settings still work.
  fit <- mfp2(X, y, df = 2, verbose = FALSE,
              splines = list(x = rcs_spec(df = 3)))
  expect_s3_class(fit, "mfp2")
})

test_that("a very large offset gives an explanatory spline error", {
  x <- 1e10 + 1:100
  d <- data.frame(x = x, y = sin((1:100) / 10))
  expect_error(mfp2(y ~ rcs(x, df = 4), data = d, verbose = FALSE),
               "very large relative to their spread")
  expect_error(mfp2(y ~ bs(x, df = 6), data = d, verbose = FALSE),
               "very large relative to their spread")
  # Subtracting a constant solves it.
  d$x0 <- d$x - min(d$x)
  expect_s3_class(mfp2(y ~ rcs(x0, df = 4), data = d, verbose = FALSE), "mfp2")
})
