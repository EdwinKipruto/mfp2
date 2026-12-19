# Regression tests for the spline review fixes: nested RCS knot subsets,
# multinomial formula splines, convergence, metadata, printing, the matrix
# `df` scope, and the tied-knot fallback.

span_residual <- function(a, b) {
  max(abs(qr.resid(qr(a), b))) / max(1, max(abs(b)))
}

test_that("RCS candidates keep both boundaries and grow from the middle", {
  knots <- c(5, 27.5, 50, 72.5, 95)
  sets <- mfp2:::rcs_knot_sets(knots)
  expect_equal(sets, list(c(5, 50, 95), c(5, 27.5, 50, 95), knots))

  six <- 1:6
  expect_equal(mfp2:::rcs_knot_sets(six),
               list(c(1, 3, 6), c(1, 3, 4, 6), c(1, 2, 3, 4, 6), six))

  for (k in 3:10) {
    sets <- mfp2:::rcs_knot_sets(seq_len(k))
    expect_length(sets, k - 2L)
    for (j in seq_along(sets)) {
      expect_equal(length(sets[[j]]), j + 2L)
      expect_equal(range(sets[[j]]), c(1, k))
      if (j > 1L) expect_true(all(sets[[j - 1L]] %in% sets[[j]]))
    }
  }
})

test_that("each nested RCS prefix spans the RCS on that candidate's knots", {
  set.seed(101)
  for (df in 2:8) {
    for (offset in c(0, 5000)) {
      x <- rexp(400) * (1 + offset / 100) + offset
      knots <- mfp2:::rcs_default_knots(x, df)
      terms <- mfp2:::rcs_basis_terms(knots)
      basis <- mfp2:::rcs_basis(x, knots, terms = terms)
      expect_equal(ncol(basis), length(knots) - 1L)
      for (subset in mfp2:::rcs_knot_sets(knots)) {
        p <- length(subset) - 1L
        own <- cbind(1, basis[, seq_len(p), drop = FALSE])
        reference <- cbind(1, mfp2:::rcs_basis(x, subset))
        expect_lt(span_residual(own, reference), 1e-8)
        expect_lt(span_residual(reference, own), 1e-8)
      }
    }
  }
})

test_that("RCS selection scores candidates on their own knot subsets", {
  set.seed(102)
  n <- 250
  x <- runif(n, 0, 4)
  z <- rnorm(n)
  y <- sin(1.5 * x) + 0.5 * z + rnorm(n, sd = 0.5)
  dat <- data.frame(x = x, y = y, z = z)
  fit <- mfp2(y ~ rcs(x, df = 4) + fp(z, df = 1), data = dat,
              criterion = "aic", verbose = FALSE)
  knots <- fit$rcs_specs$x$knots
  candidate_aic <- c(
    AIC(stats::lm(y ~ x + z)),
    vapply(mfp2:::rcs_knot_sets(knots), function(subset) {
      AIC(stats::lm(y ~ mfp2:::rcs_basis(x, subset) + z))
    }, numeric(1L))
  )
  expect_equal(fit$rcs_selected_df[["x"]], which.min(candidate_aic))

  # Fitted values of the selected model equal an lm on the selected knots.
  selected <- fit$rcs_selected_df[["x"]]
  reference <- if (selected == 1L) stats::lm(y ~ x + z) else
    stats::lm(y ~ mfp2:::rcs_basis(x, mfp2:::rcs_knot_sets(knots)[[selected - 1L]]) + z)
  expect_equal(unname(fitted(fit)), unname(fitted(reference)), tolerance = 1e-8)

  # p-value selection: the maximum-versus-df tests use the same subsets.
  fit_p <- mfp2(y ~ rcs(x, df = 4, select = 1, alpha = 1) + fp(z, df = 1), data = dat,
                select = 1, alpha = 1, verbose = FALSE)
  expect_equal(unname(fitted(fit_p)),
               unname(fitted(stats::lm(y ~ mfp2:::rcs_basis(x, knots) + z))),
               tolerance = 1e-8)
})

test_that("fits without nested RCS descriptors keep the original basis", {
  x <- seq(0, 3, length.out = 50)
  knots <- c(0.2, 1, 2, 2.8)
  old_spec <- list(type = "rcs", knots = knots, indicator = FALSE,
                   basis_terms = NULL)
  expect_equal(mfp2:::spline_basis_from_spec(x, old_spec),
               mfp2:::rcs_basis(x, knots))
})

test_that("formula splines fit and predict in multinomial models", {
  skip_if_not_installed("nnet")
  set.seed(103)
  n <- 300
  x <- runif(n, 0, 4)
  z <- rnorm(n)
  yc <- factor(cut(sin(1.5 * x) + rnorm(n), 3, labels = c("a", "b", "c")))
  dat <- data.frame(x = x, yc = yc, z = z)
  for (form in list(yc ~ rcs(x, df = 3, select = 1, alpha = 1) + fp(z, df = 1, select = 1),
                    yc ~ bs(x, df = 5, select = 1, alpha = 1) + fp(z, df = 1, select = 1))) {
    # p-value selection requires every candidate to converge; the default
    # iteration cap (1000) is enough for these designs.
    fit <- suppressWarnings(mfp2(form, data = dat,
                                 family = multinomial_family(),
                                 select = 1, alpha = 1, verbose = FALSE))
    spec <- fit$spline_specs$x
    basis <- mfp2:::spline_basis_from_spec(x, spec)[
      , seq_len(fit$spline_selected_df[["x"]]), drop = FALSE]
    reference <- nnet::multinom(yc ~ basis + z, trace = FALSE, maxit = 1000L)
    # Both optimizers stop at slightly different points on these
    # ill-conditioned bases; mfp2 must fit at least as well as nnet.
    expect_gt(as.numeric(logLik(fit)), as.numeric(logLik(reference)) - 1e-3)
    predicted <- as.matrix(predict(fit, newdata = dat, type = "response"))
    expect_equal(unname(predicted), unname(predict(reference, type = "probs")),
                 tolerance = 1e-2)
    # Predictions from the stored design (no newdata), standard errors, and
    # plots use the quoted coefficient names of the spline basis columns.
    expect_equal(as.matrix(predict(fit, type = "response")), predicted,
                 tolerance = 1e-10, ignore_attr = TRUE)
    expect_equal(dim(predict(fit, type = "response", se.fit = TRUE)$se.fit),
                 dim(predicted))
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(plot(fit))
  }
})

test_that("spline models converge without a spurious extra cycle", {
  set.seed(104)
  n <- 200
  x <- runif(n, 0, 4)
  z <- rnorm(n)
  dat <- data.frame(x = x, z = z, y = x + z + rnorm(n))
  for (form in list(y ~ rcs(x, df = 4) + z, y ~ bs(x) + z)) {
    fit <- mfp2(form, data = dat, verbose = FALSE)
    expect_identical(fit$spline_selected_df[["x"]], 1L)
    # The convergence message needs verbose = TRUE; keep the output quiet.
    msgs <- character(0)
    withCallingHandlers(
      utils::capture.output(mfp2(form, data = dat)),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_true(any(grepl("MFP algorithm converged after 1 cycle", msgs)))
    expect_no_warning(one <- mfp2(form, data = dat, cycles = 1, verbose = FALSE))
    expect_true(one$convergence_mfp)
  }
  expect_identical(
    mfp2:::normalize_powers_for_convergence(list(x = 1L), c(x = 1L)),
    mfp2:::normalize_powers_for_convergence(list(x = 1), c(x = 1L))
  )
})

test_that("spline zero handling is reported and printed as nonlinear", {
  set.seed(105)
  n <- 300
  w <- ifelse(runif(n) < 0.3, 0, rexp(n))
  z <- rnorm(n)
  y <- 1 * (w == 0) + sin(2 * w) + 0.5 * z + rnorm(n, sd = 0.3)
  dat <- data.frame(w = w, y = y, z = z)
  fit <- mfp2(y ~ rcs(w, df = 4, spike = TRUE) + z, data = dat, verbose = FALSE)
  expect_gt(fit$spline_selected_df[["w"]], 1L)
  expect_true(fit$fp_terms["w", "catzero"])
  expect_true(fit$fp_terms["w", "spike"])
  expect_equal(fit$fp_terms["w", "prop_zero"], mean(w == 0))
  printed <- capture.output(print(fit))
  expect_true(any(grepl("Selected variables \\(nonlinear\\):.*\\bw\\b", printed)))
  expect_false(any(grepl("Selected variables \\(linear\\):.*\\bw\\b", printed)))

  catzero_fit <- mfp2(y ~ rcs(w, df = 4, catzero = TRUE) + z, data = dat,
                      verbose = FALSE)
  expect_true(catzero_fit$fp_terms["w", "catzero"])
  expect_false(catzero_fit$fp_terms["w", "spike"])
  expect_true(is.na(catzero_fit$fp_terms["w", "prop_zero"]))
})

test_that("matrix df applies to FP columns only", {
  set.seed(106)
  n <- 150
  x <- cbind(age = runif(n, 20, 70), bmi = rnorm(n, 25, 3))
  y <- sin(x[, "age"] / 10) + 0.1 * x[, "bmi"] + rnorm(n, sd = 0.3)
  fit_bs <- mfp2(x, y, df = 2, splines = c(age = "bspline"), verbose = FALSE)
  expect_equal(fit_bs$spline_specs$age$df, 6L)
  expect_equal(fit_bs$fp_terms["bmi", "df_setting"], 2)
  fit_rcs <- mfp2(x, y, df = 2, splines = c(age = "rcs"), verbose = FALSE)
  expect_equal(fit_rcs$spline_specs$age$df, 4L)
  fit_spec <- mfp2(x, y, df = 2, splines = list(age = rcs_spec(df = 5)),
                   verbose = FALSE)
  expect_equal(fit_spec$spline_specs$age$df, 5L)
  expect_error(mfp2(x, y, df = c(age = 8), splines = c(age = "rcs"),
                    verbose = FALSE),
               "rcs_spec\\(df = \\.\\.\\.\\)")
  expect_error(mfp2(x, y, df = c(age = 8), splines = c(age = "bspline"),
                    verbose = FALSE),
               "bs_spec\\(df = \\.\\.\\.\\)")
})

test_that("the tied-knot fallback never exceeds the requested df", {
  x <- rep(c(1, 2, 3, 4, 5, 6, 8, 11, 12, 13),
           c(1, 5, 2, 3, 11, 17, 1, 11, 22, 77))
  expect_warning(knots <- mfp2:::rcs_default_knots(x, 2L),
                 "alternative rule")
  expect_length(knots, 3L)
  expect_equal(knots, c(5, 12, 13))
  skip_if_not_installed("Hmisc")
  hmisc <- suppressWarnings(Hmisc::rcspline.eval(x, nk = 3, knots.only = TRUE))
  expect_true(all(knots %in% hmisc))
})

test_that("B-spline candidates add interior knots one at a time from the middle", {
  expect_equal(mfp2:::bspline_knot_sets(c(25, 50, 75)),
               list(50, c(25, 50), c(25, 50, 75)))
  expect_equal(mfp2:::bspline_knot_sets(c(20, 40, 60, 80)),
               list(40, c(40, 60), c(20, 40, 60), c(20, 40, 60, 80)))
  expect_equal(mfp2:::bspline_knot_sets(c(1, 2)), list(1, c(1, 2)))

  set.seed(107)
  for (df in 4:9) {
    x <- runif(400, 0, 10)
    boundaries <- range(x)
    knots <- mfp2:::bspline_default_knots(x, df, boundaries)
    basis <- mfp2:::bspline_basis(x, knots, boundaries)
    sets <- mfp2:::bspline_knot_sets(knots)
    expect_equal(lengths(sets) + 3L, seq.int(4L, df))
    for (j in seq_along(sets)) {
      if (j > 1L) expect_true(all(sets[[j - 1L]] %in% sets[[j]]))
      p <- length(sets[[j]]) + 3L
      own <- cbind(1, basis[, seq_len(p)])
      reference <- cbind(1, splines::bs(x, knots = sets[[j]],
                                        Boundary.knots = boundaries))
      expect_lt(span_residual(own, reference), 1e-8)
      expect_lt(span_residual(reference, own), 1e-8)
    }
  }
})

test_that("B-spline selection scores every middle-out candidate", {
  set.seed(108)
  n <- 250
  x <- runif(n, 0, 4)
  z <- rnorm(n)
  y <- sin(1.5 * x) + 0.5 * z + rnorm(n, sd = 0.5)
  dat <- data.frame(x = x, y = y, z = z)
  fit <- mfp2(y ~ bs(x, df = 7) + fp(z, df = 1), data = dat,
              criterion = "aic", verbose = FALSE)
  spec <- fit$bspline_specs$x
  expect_equal(spec$candidate_df, 4:7)
  candidate_aic <- c(
    AIC(stats::lm(y ~ x + z)),
    vapply(mfp2:::bspline_knot_sets(spec$knots), function(subset) {
      AIC(stats::lm(y ~ splines::bs(x, knots = subset,
                                    Boundary.knots = spec$boundary_knots) + z))
    }, numeric(1L))
  )
  expected_df <- c(1L, spec$candidate_df)[which.min(candidate_aic)]
  expect_equal(fit$bspline_selected_df[["x"]], expected_df)
})

test_that("mfpi() rejects spline terms with a clear error", {
  set.seed(109)
  n <- 120
  dat <- data.frame(x = runif(n, 0, 4), z = rnorm(n),
                    g = factor(sample(0:1, n, TRUE)))
  dat$y <- sin(dat$x) + dat$z + rnorm(n)
  expect_error(mfpi(y ~ rcs(x) + fp(z) + g, data = dat, group_var = "g",
                    interaction_vars = "z", verbose = FALSE),
               "does not support spline terms: rcs\\(x\\)")
  expect_error(mfpi(y ~ bs(x) + fp(z) + g, data = dat, group_var = "g",
                    interaction_vars = "x", verbose = FALSE),
               "does not support spline terms: bs\\(x\\)")
})

test_that("splines on predictors with few distinct values become linear or shrink", {
  set.seed(110)
  n <- 200
  z <- rnorm(n)
  for (k in 2:4) {
    dat <- data.frame(x = sample(seq_len(k), n, TRUE), z = z)
    dat$y <- dat$x + z + rnorm(n)
    expect_warning(fit_bs <- mfp2(y ~ bs(x) + z, data = dat, verbose = FALSE),
                   "bs\\(x\\) has only [0-9] distinct values; .* modelled as linear")
    expect_equal(fit_bs$spline_specs$x$df, 1L)
    expect_warning(fit_rcs <- mfp2(y ~ rcs(x) + z, data = dat, verbose = FALSE),
                   "rcs\\(x\\) has only [0-9] distinct values; .* modelled as linear")
    expect_equal(fit_rcs$spline_specs$x$df, 1L)
  }
  dat <- data.frame(x = sample(1:6, n, TRUE), z = z)
  dat$y <- sin(dat$x) + z + rnorm(n)
  expect_warning(fit <- mfp2(y ~ bs(x, df = 6) + z, data = dat, verbose = FALSE),
                 "maximum df reduced from 6 to 5")
  expect_equal(fit$spline_specs$x$df, 5L)
  x <- cbind(x = sample(1:3, n, TRUE), z = z)
  expect_warning(fit_matrix <- mfp2(x, dat$y, splines = c(x = "bspline"),
                                    verbose = FALSE),
                 "bs\\(x\\) has only 3 distinct values; .* modelled as linear")
  expect_equal(fit_matrix$spline_specs$x$df, 1L)
})

test_that("B-spline knots come from observations inside the boundary knots", {
  set.seed(111)
  n <- 200
  dat <- data.frame(x = runif(n, 0, 4), z = rnorm(n))
  dat$y <- sin(dat$x) + dat$z + rnorm(n)
  expect_warning(fit <- mfp2(y ~ bs(x, boundary_knots = c(1, 3)) + z,
                             data = dat, verbose = FALSE),
                 "lie outside the boundary knots")
  inside <- dat$x[dat$x >= 1 & dat$x <= 3]
  expect_equal(fit$spline_specs$x$df, 6L)
  expect_equal(fit$spline_specs$x$knots,
               as.numeric(stats::quantile(inside, 1:3 / 4)))
  expect_no_warning(mfp2(y ~ bs(x, boundary_knots = c(-1, 5)) + z,
                         data = dat, verbose = FALSE))
})

test_that("formula spline df is inferred from supplied knots", {
  set.seed(112)
  n <- 200
  dat <- data.frame(x = runif(n, 0, 4), z = rnorm(n))
  dat$y <- sin(dat$x) + dat$z + rnorm(n)
  fit <- mfp2(y ~ rcs(x, knots = c(0.5, 1.5, 2.5, 3.5)) + z, data = dat,
              verbose = FALSE)
  expect_equal(fit$spline_specs$x$df, 3L)
  expect_equal(mfp2(y ~ bs(x, knots = c(1, 2)) + z, data = dat,
                    verbose = FALSE)$spline_specs$x$df, 5L)
  expect_equal(mfp2(y ~ bs(x, knots = c(1, 2, 3)) + z, data = dat,
                    verbose = FALSE)$spline_specs$x$df, 6L)
  expect_length(predict(fit, newdata = data.frame(x = c(1, 3), z = 0)), 2L)
  expect_error(mfp2(y ~ rcs(x, df = 4, knots = c(0.5, 1.5, 2.5, 3.5)) + z,
                    data = dat, verbose = FALSE), "df \\+ 1")
})

test_that("spline terms accept non-syntactic variable names", {
  set.seed(113)
  n <- 200
  x <- runif(n, 0, 4)
  z <- rnorm(n)
  y <- sin(1.5 * x) + 0.4 * z + rnorm(n, sd = 0.5)
  quoted <- data.frame(`my x` = x, z = z, y = y, check.names = FALSE)
  plain <- data.frame(x = x, z = z, y = y)
  for (type in c("rcs", "bs")) {
    fit_q <- mfp2(as.formula(paste0("y ~ ", type, "(`my x`) + z")),
                  data = quoted, verbose = FALSE)
    fit_p <- mfp2(as.formula(paste0("y ~ ", type, "(x) + z")),
                  data = plain, verbose = FALSE)
    expect_named(fit_q$spline_selected_df, "my x")
    expect_equal(unname(fit_q$spline_selected_df), unname(fit_p$spline_selected_df))
    expect_equal(unname(predict(fit_q, newdata = quoted[1:5, ])),
                 unname(predict(fit_p, newdata = plain[1:5, ])), tolerance = 1e-10)
    expect_false(any(grepl("`", unlist(fit_q$term_to_columns), fixed = TRUE)))
  }
  expect_error(mfp2(y ~ rcs(log(x)) + z, data = plain, verbose = FALSE),
               "simple source variable name")
})

test_that("spline calls inside interactions are rejected clearly", {
  set.seed(114)
  n <- 100
  dat <- data.frame(x = runif(n, 0, 4), z = rnorm(n))
  dat$y <- dat$x + dat$z + rnorm(n)
  for (form in list(y ~ rcs(x) + rcs(x):z, y ~ bs(x) * z)) {
    expect_error(mfp2(form, data = dat, verbose = FALSE),
                 "formulas take no interaction terms")
  }
  expect_error(mfp2(y ~ I(rcs(x)) + z, data = dat, verbose = FALSE),
               "must appear as standalone formula terms")
})

test_that("matrix shift and scale cannot target spline columns", {
  set.seed(115)
  n <- 150
  x <- cbind(x = runif(n, 0, 4), z = rnorm(n))
  y <- sin(x[, "x"]) + x[, "z"] + rnorm(n)
  expect_error(mfp2(x, y, splines = c(x = "rcs"), shift = c(x = 5),
                    verbose = FALSE), "`shift` cannot be set for spline")
  expect_error(mfp2(x, y, splines = c(x = "rcs"), scale = c(x = 10),
                    verbose = FALSE), "`scale` cannot be set for spline")
  fit <- mfp2(x, y, splines = c(x = "rcs"), shift = 5, verbose = FALSE)
  expect_equal(unname(fit$transformations[c("x", "z"), "shift"]), c(0, 5))
})

test_that("only mfp2 spline calls are detected in formula terms", {
  labels <- c("rcs(x)", "bs(x)", "mfp2::rcs(x)", "mfp2:::bs(x)",
              "rcs(x):z", "x:rcs(z)", "I(rcs(x))", "splines::bs(x, df = 3)",
              "rms::rcs(x, 4)", "abs(x)", "fp(x)", "x:splines::bs(z)",
              "bspline(x)")
  expect_equal(mfp2:::contains_spline_call(labels),
               c(rep(TRUE, 7), rep(FALSE, 6)))
  expect_false("bspline" %in% getNamespaceExports("mfp2"))
  set.seed(116)
  n <- 120
  dat <- data.frame(x = runif(n, 0, 4), z = rnorm(n))
  dat$y <- sin(dat$x) + dat$z + rnorm(n)
  # Another package's spline is not an mfp2 spline term; it is rejected
  # rather than split into separate predictors.
  expect_error(mfp2(y ~ splines::bs(x, df = 4) + z, data = dat,
                    verbose = FALSE), "cannot be used in an `mfp2\\(\\)` formula")
})


test_that("on-demand spline fits and the spline step memo leave results unchanged", {
  set.seed(117)
  n <- 600
  dat <- data.frame(x1 = runif(n, 0, 4), x2 = rnorm(n), z = rnorm(n),
                    w = ifelse(runif(n) < 0.3, 0, rexp(n)))
  dat$y <- sin(dat$x1) + dat$x2^2 / 3 + 0.5 * (dat$w == 0) + dat$z + rnorm(n)
  dat$yb <- rbinom(n, 1, plogis(sin(dat$x1) - 0.5))
  count_fits <- function(expr) {
    calls <- 0L
    original <- mfp2:::fit_linear_step
    testthat::local_mocked_bindings(fit_linear_step = function(...) {
      calls <<- calls + 1L
      original(...)
    }, .package = "mfp2")
    fit <- force(expr)
    list(fit = fit, calls = calls)
  }
  fit_with <- function(lazy, memo, form, family, criterion) {
    old <- options(mfp2.spline_lazy_fits = lazy, mfp2.spline_step_memo = memo)
    on.exit(options(old), add = TRUE)
    count_fits(mfp2(form, data = dat, family = family, criterion = criterion,
                    verbose = FALSE))
  }
  forms <- list(y ~ rcs(x1) + bs(x2) + rcs(w, spike = TRUE) + fp(z, df = 1),
                yb ~ bs(x1) + rcs(x2) + bs(w, spike = TRUE) + fp(z, df = 1))
  families <- c("gaussian", "binomial")
  for (i in seq_along(forms)) for (criterion in c("pvalue", "aic")) {
    reference <- fit_with(FALSE, FALSE, forms[[i]], families[[i]], criterion)
    optimised <- fit_with(TRUE, TRUE, forms[[i]], families[[i]], criterion)
    expect_identical(optimised$fit$spline_selected_df, reference$fit$spline_selected_df)
    expect_identical(optimised$fit$spike_dec, reference$fit$spike_dec)
    expect_identical(optimised$fit$iter, reference$fit$iter)
    expect_equal(coef(optimised$fit), coef(reference$fit), tolerance = 1e-10)
    expect_equal(predict(optimised$fit, newdata = dat[1:10, ]),
                 predict(reference$fit, newdata = dat[1:10, ]), tolerance = 1e-10)
    # AIC/BIC must fit every candidate, so savings there come only from the
    # memo and may be zero; p-value selection always skips some fits here.
    expect_lte(optimised$calls, reference$calls)
    if (criterion == "pvalue") expect_lt(optimised$calls, reference$calls)
  }
})
