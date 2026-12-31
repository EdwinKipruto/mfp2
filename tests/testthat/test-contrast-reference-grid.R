# Equidistant contrasts include the reference value when it lies inside the
# range, so predict() and plot() give a contrast of exactly zero there.

plot_test_geoms <- function(p) {
  # ggplot2 4.0 names the layers; compare the geom classes only.
  unname(vapply(p$layers, function(l) class(l$geom)[1L], character(1L)))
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

test_that("equidistant contrasts are exactly zero at the reference", {
  d <- plot_test_curve_data()
  fits <- list(
    rcs = mfp2(y ~ rcs(x, df = 4, force_max = TRUE), data = d, verbose = FALSE),
    bs = mfp2(y ~ bs(x, df = 5, force_max = TRUE), data = d, verbose = FALSE),
    fp = mfp2(y ~ fp(x), data = d, verbose = FALSE)
  )
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    pr <- predict(fit, type = "contrasts", ref = list(x = 0.5), terms = "x",
                  terms_seq = "equidistant")$x
    expect_identical(nrow(pr), 101L, info = nm)
    expect_false(is.unsorted(pr$variable), info = nm)
    at_ref <- pr[pr$variable == 0.5, ]
    expect_identical(nrow(at_ref), 1L, info = nm)
    expect_identical(at_ref$value, 0, info = nm)
    expect_identical(at_ref$se, 0, info = nm)

    # Default reference: the mean of the fitting values.
    pr_default <- predict(fit, type = "contrasts", terms = "x",
                          terms_seq = "equidistant")$x
    expect_identical(sum(pr_default$value == 0), 1L, info = nm)
    expect_equal(pr_default$variable[pr_default$value == 0], mean(d$x),
                 info = nm)

    # A reference outside the range, and term predictions, keep nseq values.
    expect_identical(nrow(suppressWarnings(
      predict(fit, type = "contrasts", ref = list(x = 2), terms = "x",
              terms_seq = "equidistant")$x)), 100L, info = nm)
    expect_identical(nrow(predict(fit, type = "terms", terms = "x",
                                  terms_seq = "equidistant")$x), 100L,
                     info = nm)

    # The plotted curve passes through zero at the reference.
    p <- plot(fit, type = "contrasts", ref = list(x = 0.5))
    line <- ggplot2::ggplot_build(p)$data[[which(plot_test_geoms(p) ==
                                                    "GeomLine")]]
    expect_identical(line$y[line$x == 0.5], 0, info = nm)
  }
})

test_that("a zero-handled spline adds a positive reference once", {
  d <- plot_test_zero_data()
  fit <- mfp2(y ~ rcs(x, df = 3, catzero = TRUE), data = d, verbose = FALSE)
  ref <- 0.0005
  pr <- predict(fit, type = "contrasts", ref = list(x = ref), terms = "x",
                terms_seq = "equidistant")$x
  expect_identical(nrow(pr), 102L)
  expect_identical(sum(pr$variable == 0), 1L)
  expect_identical(pr$value[pr$variable == ref], 0)
  # A zero reference is already the separate zero point.
  pr0 <- predict(fit, type = "contrasts", ref = list(x = 0), terms = "x",
                 terms_seq = "equidistant")$x
  expect_identical(nrow(pr0), 101L)
  expect_identical(pr0$value[pr0$variable == 0], 0)
})

test_that("multinomial contrasts are zero at the reference", {
  m <- plot_test_multinomial_data()
  m$z <- runif(nrow(m), 1, 10)
  fits <- list(
    rcs = mfp2(g ~ rcs(z, df = 3, select = 1), data = m,
               family = "multinomial", verbose = FALSE),
    fp = mfp2(g ~ fp(z, select = 1), data = m, family = "multinomial",
              verbose = FALSE)
  )
  for (nm in names(fits)) {
    pr <- predict(fits[[nm]], type = "contrasts", ref = list(z = 5),
                  terms = "z", terms_seq = "equidistant")$z
    at_ref <- pr[pr$variable == 5, ]
    expect_identical(nrow(at_ref), 2L, info = nm)
    expect_identical(at_ref$value, c(0, 0), info = nm)
    expect_identical(nrow(pr), 2L * 101L, info = nm)
  }
})
