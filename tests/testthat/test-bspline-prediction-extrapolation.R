test_that("predict() warns when formula bs() newdata lie outside the boundary knots", {
  set.seed(11)
  d <- data.frame(x = runif(150, 1, 5), w = rnorm(150))
  d$y <- sin(d$x) + 0.3 * d$w + rnorm(150, sd = 0.2)
  fit <- mfp2(y ~ bs(x, df = 5, select = 1, alpha = 1) + fp(w, df = 1), data = d, select = 1, alpha = 1,
              verbose = FALSE)
  bounds <- fit$spline_specs$x$boundary_knots
  inside <- data.frame(x = c(2, 3, 4), w = 0)
  outside <- data.frame(x = c(bounds[[1L]] - 1, 3, bounds[[2L]] + 1), w = 0)
  expect_no_warning(predict(fit, newdata = inside))
  expect_no_warning(predict(fit, newdata = d))
  expect_warning(p_out <- predict(fit, newdata = outside),
                 "bs\\(x\\): 2 newdata value\\(s\\) lie outside the fitted boundary knots")
  expect_warning(predict(fit, newdata = outside),
                 format(bounds[[1L]], digits = 6), fixed = TRUE)
  # Predicted values are unchanged by the warning: the in-range row matches.
  expect_equal(unname(p_out[[2L]]),
               unname(predict(fit, newdata = inside)[[2L]]))
  # The extrapolated values are still those of the selected cubic spline.
  selected <- fit$spline_selected_df[["x"]]
  expect_gte(selected, 4L)
  selected_knots <- mfp2:::bspline_knot_sets(fit$spline_specs$x$knots)[[selected - 3L]]
  manual <- lm(y ~ splines::bs(x, knots = selected_knots,
                               Boundary.knots = bounds) + w, data = d)
  expect_equal(unname(p_out), unname(suppressWarnings(
    predict(manual, newdata = outside))), tolerance = 1e-8)
})

test_that("predict() does not warn for rcs() terms outside the outer knots", {
  set.seed(12)
  d <- data.frame(x = runif(150, 1, 5))
  d$y <- sin(d$x) + rnorm(150, sd = 0.2)
  fit <- mfp2(y ~ rcs(x, df = 4, select = 1, alpha = 1), data = d, select = 1, alpha = 1,
              verbose = FALSE)
  expect_no_warning(predict(fit, newdata = data.frame(x = c(-10, 3, 20))))
})

test_that("predict() warns for matrix bs_spec() newdata outside the boundary knots", {
  set.seed(13)
  age <- seq(0, 1, length.out = 121)
  z <- 2 + cos(6 * pi * age)
  x <- cbind(age = age, z = z)
  y <- sin(8 * age) + 0.2 * z + rnorm(121, sd = 0.05)
  fit <- mfp2(x, y, splines = list(age = bs_spec(df = 6)),
              df = c(z = 1), select = 1, alpha = 1, verbose = FALSE)
  expect_no_warning(predict(fit, newdata = data.frame(age = c(0.2, 0.8), z = 2)))
  expect_warning(predict(fit, newdata = data.frame(age = c(-0.5, 0.5), z = 2)),
                 "bs\\(age\\): 1 newdata value\\(s\\) lie outside")
})
