test_that("one plotted term is returned directly and supports ggplot additions", {
  skip_if_not_installed("ggplot2")
  i <- seq_len(80)
  dat <- data.frame(x = seq(1, 5, length.out = 80), z = 2 + cos(i / 5))
  dat$y <- log(dat$x) + 0.7 * dat$z + 0.1 * sin(i)
  fit <- mfp2(y ~ fp(x, df = 1) + fp(z, df = 1), data = dat,
               keep = c("x", "z"), verbose = FALSE)

  p <- plot(fit, terms = "x", partial_only = TRUE)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p + ggplot2::theme_bw()))
  contrast <- plot(fit, terms = "x", type = "contrasts", ref = list(x = 2))
  expect_s3_class(contrast, "ggplot")
  expect_warning(old <- fracplot(fit, terms = "x", partial_only = TRUE),
                  "deprecated")
  expect_s3_class(old, "ggplot")

  one <- mfp2(y ~ fp(x, df = 1), data = dat, keep = "x", verbose = FALSE)
  expect_s3_class(plot(one), "ggplot")
})

test_that("two or more plotted terms remain a named list", {
  skip_if_not_installed("ggplot2")
  i <- seq_len(80)
  dat <- data.frame(x = seq(1, 5, length.out = 80), z = 2 + cos(i / 5))
  dat$y <- log(dat$x) + 0.7 * dat$z + 0.1 * sin(i)
  fit <- mfp2(y ~ fp(x, df = 1) + fp(z, df = 1), data = dat,
               keep = c("x", "z"), verbose = FALSE)

  for (terms in list(NULL, c("x", "z"))) {
    plots <- plot(fit, terms = terms, partial_only = TRUE)
    expect_type(plots, "list")
    expect_setequal(names(plots), c("x", "z"))
    expect_true(all(vapply(plots, inherits, logical(1L), what = "ggplot")))
  }
})

test_that("plot return type follows the number of plots actually produced", {
  skip_if_not_installed("ggplot2")
  i <- seq_len(80)
  dat <- data.frame(x = seq(1, 5, length.out = 80), z = 2 + cos(i / 5))
  dat$y <- log(dat$x) + 0.7 * dat$z + 0.1 * sin(i)
  fit <- mfp2(y ~ fp(x, df = 1) + fp(z, df = 1), data = dat,
               keep = c("x", "z"), verbose = FALSE)

  expect_warning(p <- plot(fit, terms = c("x", "absent"), partial_only = TRUE),
                  "absent")
  expect_s3_class(p, "ggplot")
  expect_identical(plot(fit, terms = character()), list())
  expect_warning(empty <- plot(fit, terms = "absent"), "absent")
  expect_identical(empty, list())
})
