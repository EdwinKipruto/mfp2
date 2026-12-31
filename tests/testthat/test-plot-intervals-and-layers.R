# plot(): confidence intervals at single x values are drawn without caps on
# continuous axes, so they do not stretch the x axis; the confidence band is
# drawn beneath the residual points and the fitted curve; and a matrix
# spline named `value` can be plotted.

plot_test_geoms <- function(p) {
  # ggplot2 4.0 names the layers; compare the geom classes only.
  unname(vapply(p$layers, function(l) class(l$geom)[1L], character(1L)))
}

plot_test_x_range <- function(p) {
  ggplot2::ggplot_build(p)$layout$panel_params[[1L]]$x.range
}

plot_test_as_plot <- function(p) {
  if (inherits(p, "ggplot")) p else p[[1L]]
}

plot_test_zero_data <- function(n = 300) {
  set.seed(1)
  x <- c(rep(0, n / 2), runif(n / 2, 0, 0.001))
  data.frame(x = x, y = 1 + 2000 * x + 0.5 * (x == 0) + rnorm(n, sd = 0.1))
}

plot_test_curve_data <- function() {
  set.seed(4)
  x <- runif(400, 0.013, 1.007)
  data.frame(x = x, y = 4 * (x - 0.5)^2 + rnorm(400, sd = 0.05))
}

plot_test_multinomial_data <- function() {
  set.seed(1)
  n <- 600
  x <- c(rep(0, n / 2), runif(n / 2, 0, 0.001))
  lp <- 1500 * x - 0.5 * (x == 0)
  g <- ifelse(runif(n) < stats::plogis(lp), "b",
              ifelse(runif(n) < 0.5, "a", "c"))
  data.frame(x = x, g = factor(g))
}

test_that("a zero-point interval keeps the x axis on the data range", {
  d <- plot_test_zero_data()
  data_span <- c(0, max(d$x))
  fits <- list(
    rcs = mfp2(y ~ rcs(x, df = 3, catzero = TRUE), data = d, verbose = FALSE),
    bs = mfp2(y ~ bs(x, df = 5, catzero = TRUE), data = d, verbose = FALSE),
    fp_catzero = mfp2(y ~ fp(x, catzero = TRUE), data = d, verbose = FALSE),
    fp_zero = mfp2(y ~ fp(x, zero = TRUE), data = d, verbose = FALSE)
  )
  for (nm in names(fits)) {
    p <- plot(fits[[nm]])
    geoms <- plot_test_geoms(p)
    expect_true("GeomLinerange" %in% geoms, info = nm)
    expect_false("GeomErrorbar" %in% geoms, info = nm)
    r <- plot_test_x_range(p)
    # ggplot2 pads the data range by 5% on each side.
    expect_equal(r, data_span + c(-1, 1) * 0.05 * diff(data_span),
                 tolerance = 1e-8, info = nm)
  }
})

test_that("a numeric binary predictor on a continuous axis is uncapped", {
  d <- plot_test_zero_data()
  d$b <- ifelse(d$x > 0, 0.001, 0)
  p <- plot(mfp2(y ~ b, data = d, verbose = FALSE))
  expect_true("GeomLinerange" %in% plot_test_geoms(p))
  expect_equal(plot_test_x_range(p), c(-0.00005, 0.00105), tolerance = 1e-8)
})

test_that("discrete axes keep capped intervals", {
  set.seed(3)
  d <- data.frame(g = factor(sample(c("u", "v", "w"), 200, TRUE)),
                  x = runif(200, 1, 10))
  d$y <- as.integer(d$g) + d$x + rnorm(200)
  fit <- mfp2(y ~ g + fp(x), data = d, verbose = FALSE)
  p <- plot(fit, terms = "g")
  expect_true("GeomErrorbar" %in% plot_test_geoms(p))
  expect_false("GeomLinerange" %in% plot_test_geoms(p))
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("multinomial facets use the same layers", {
  m <- plot_test_multinomial_data()
  fits <- list(
    rcs = mfp2(g ~ rcs(x, df = 3, catzero = TRUE, select = 1), data = m,
               family = "multinomial", verbose = FALSE),
    fp = mfp2(g ~ fp(x, catzero = TRUE, select = 1), data = m,
              family = "multinomial", verbose = FALSE)
  )
  for (nm in names(fits)) {
    p <- plot_test_as_plot(plot(fits[[nm]]))
    expect_identical(plot_test_geoms(p),
                     c("GeomRibbon", "GeomPoint", "GeomLine", "GeomPoint",
                       "GeomLinerange"), info = nm)
    expect_equal(plot_test_x_range(p), c(0, max(m$x)) +
                   c(-1, 1) * 0.05 * max(m$x), tolerance = 1e-8, info = nm)
  }
})

test_that("the band is drawn before the points and the fitted line", {
  d <- plot_test_curve_data()
  rcs_fit <- mfp2(y ~ rcs(x, df = 4, force_max = TRUE), data = d,
                  verbose = FALSE)
  fp_fit <- mfp2(y ~ fp(x), data = d, verbose = FALSE)
  for (fit in list(rcs_fit, fp_fit)) {
    expect_identical(plot_test_geoms(plot(fit)),
                     c("GeomRibbon", "GeomPoint", "GeomLine"))
    expect_identical(plot_test_geoms(plot(fit, partial_only = TRUE)),
                     c("GeomRibbon", "GeomLine"))
  }
  z <- plot_test_zero_data()
  zero_fit <- mfp2(y ~ rcs(x, df = 3, catzero = TRUE), data = z,
                   verbose = FALSE)
  expect_identical(plot_test_geoms(plot(zero_fit)),
                   c("GeomRibbon", "GeomPoint", "GeomLine", "GeomPoint",
                     "GeomLinerange"))
})

test_that("a matrix spline named `value` can be plotted", {
  set.seed(5)
  value <- runif(200, 0, 10)
  y <- 2 + sin(value) + value + rnorm(200, sd = 0.2)
  for (spec in list(rcs_spec(df = 4), bs_spec(df = 5))) {
    fit <- mfp2(cbind(value = value), y, splines = list(value = spec),
                verbose = FALSE)
    expect_no_error(ggplot2::ggplot_build(plot(fit)))
    expect_no_error(ggplot2::ggplot_build(plot(fit, type = "contrasts")))
  }
})
