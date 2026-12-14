gee_interleaved_data <- function() {
  set.seed(11)
  d <- data.frame(
    id = rep(seq_len(15), each = 4),
    wave = rep(seq_len(4), times = 15),
    x1 = runif(60, 1, 5),
    off = runif(60, -0.2, 0.2),
    wt = runif(60, 0.7, 1.3)
  )
  d$y <- 0.5 + 0.7 * log(d$x1) + d$off + rnorm(60, sd = 0.4)
  # Interleave clusters: every cluster's rows are separated by other clusters.
  d <- d[order(d$wave, d$id), ]
  rownames(d) <- NULL
  d
}

fit_gee_interleaved <- function(d, interface, subset = NULL) {
  if (identical(interface, "formula")) {
    mfp2(y ~ x1, data = d, subset = subset,
         family = gee_family(corstr = "exchangeable"), id = id, waves = wave,
         offset = off, weights = wt, df = 2, select = 1, verbose = FALSE)
  } else {
    mfp2(x = as.matrix(d["x1"]), y = d$y, subset = subset,
         family = gee_family(corstr = "exchangeable"), id = d$id,
         waves = d$wave, offset = d$off, weights = d$wt,
         df = 2, select = 1, verbose = FALSE)
  }
}

for (interface in c("formula", "matrix")) {
  test_that(paste("GEE", interface, "fit returns fitted values and residuals in input order"), {
    skip_if_not_installed("geepack")
    d <- gee_interleaved_data()
    fit <- fit_gee_interleaved(d, interface)

    # Predicting the training rows in input order must equal fitted().
    newdata <- if (interface == "formula") d else as.matrix(d["x1"])
    expected <- predict(fit, newdata = newdata, newoffset = d$off,
                        type = "response")
    expect_equal(as.numeric(fitted(fit)), unname(expected), tolerance = 1e-8)
    expect_equal(unname(residuals(fit, type = "response")),
                 d$y - unname(expected), tolerance = 1e-8)
    expect_equal(unname(fit$y_original), d$y)
    expect_equal(unname(fit$offset), d$off)
    expect_equal(unname(fit$prior.weights), d$wt)
    expect_equal(unname(fit$x_original[, "x1"]), d$x1)
    expect_equal(unname(fit$id), d$id)
  })

  test_that(paste("GEE", interface, "fit predicts without newdata in input order"), {
    skip_if_not_installed("geepack")
    d <- gee_interleaved_data()
    fit <- fit_gee_interleaved(d, interface)
    newdata <- if (interface == "formula") d else as.matrix(d["x1"])

    for (type in c("link", "response")) {
      stored <- predict(fit, type = type, se.fit = TRUE)
      fresh <- predict(fit, newdata = newdata, newoffset = d$off, type = type,
                       se.fit = TRUE)
      expect_equal(unname(stored$fit), unname(fresh$fit), tolerance = 1e-8)
      expect_equal(unname(stored$se.fit), unname(fresh$se.fit), tolerance = 1e-8)
    }

    stored_terms <- predict(fit, type = "terms", terms = "x1",
                            terms_seq = "data")$x1
    fresh_terms <- predict(fit, newdata = newdata, type = "terms", terms = "x1",
                           terms_seq = "data")$x1
    expect_equal(stored_terms$variable, d$x1)
    expect_equal(unname(stored_terms$value), unname(fresh_terms$value),
                 tolerance = 1e-8)
  })

  test_that(paste("GEE", interface, "fit keeps plot residuals with their predictor values"), {
    skip_if_not_installed("geepack")
    d <- gee_interleaved_data()
    fit <- fit_gee_interleaved(d, interface)
    terms_data <- predict(fit, type = "terms", terms = "x1", terms_seq = "data")
    resid <- residuals(fit, type = "deviance")
    attached <- mfp2:::mfp2_plot_attach_residuals(terms_data, resid, fit)$x1

    newdata <- if (interface == "formula") d else as.matrix(d["x1"])
    mu <- predict(fit, newdata = newdata, newoffset = d$off, type = "response")
    # Gaussian deviance residuals are sqrt(w) * (y - mu).
    expect_equal(attached$variable, d$x1)
    expect_equal(unname(attached$resid), unname(sqrt(d$wt) * (d$y - mu)),
                 tolerance = 1e-8)
  })

  test_that(paste("GEE", interface, "fit with subset returns the retained rows in input order"), {
    skip_if_not_installed("geepack")
    d <- gee_interleaved_data()
    use <- d$wave != 2
    fit <- fit_gee_interleaved(d, interface, subset = use)
    kept <- d[use, ]

    expect_identical(fit$gee_input_row_order, order(kept$id, kept$wave))
    newdata <- if (interface == "formula") kept else as.matrix(kept["x1"])
    expected <- predict(fit, newdata = newdata, newoffset = kept$off,
                        type = "response")
    expect_equal(as.numeric(fitted(fit)), unname(expected), tolerance = 1e-8)
    expect_equal(unname(fit$y_original), kept$y)
    expect_equal(unname(residuals(fit, type = "response")),
                 kept$y - unname(expected), tolerance = 1e-8)
  })
}

test_that("GEE coefficients match geepack on cluster-grouped rows", {
  skip_if_not_installed("geepack")
  d <- gee_interleaved_data()
  fit <- mfp2(y ~ x1, data = d, family = gee_family(corstr = "exchangeable"),
              id = id, waves = wave, offset = off, weights = wt,
              df = 1, select = 1, center = FALSE, verbose = FALSE)
  grouped_order <- order(d$id, d$wave)
  reference <- geepack::geeglm(
    y ~ x1 + offset(off), data = d[grouped_order, ], family = gaussian(),
    id = id, waves = wave, weights = wt, corstr = "exchangeable"
  )
  expect_equal(unname(coef(fit)), unname(coef(reference)), tolerance = 1e-5)
  expect_equal(as.numeric(fitted(fit)),
               as.numeric(fitted(reference))[order(grouped_order)],
               tolerance = 1e-5)
  expect_equal(as.numeric(fitted(fit))[fit$gee_input_row_order],
               as.numeric(fitted(reference)), tolerance = 1e-5)
})
