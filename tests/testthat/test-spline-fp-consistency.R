# Term-level `select` and `alpha` in rcs()/bs(), as in fp(): the term-level
# value (default 0.05) always takes precedence over the global mfp2() value.

spline_level_data <- function() {
  set.seed(101)
  n <- 150
  data.frame(
    x = seq(0.5, 5, length.out = n),
    z = rnorm(n),
    noise = runif(n, 0, 10)
  ) |> transform(y = z + sin(2 * x) + 0.3 * x + rnorm(n, sd = 0.3))
}

test_that("term-level select in rcs() and bs() overrides the global select", {
  dat <- spline_level_data()
  for (term in c("rcs(noise, df = 4", "bs(noise, df = 5")) {
    drop <- stats::as.formula(paste0("y ~ z + ", term, ", select = 1e-8)"))
    keep <- stats::as.formula(paste0("y ~ z + ", term, ", select = 1)"))

    # The term-level select = 1e-8 wins over the global select = 1.
    fit_drop <- mfp2(drop, data = dat, select = 1, alpha = 0.05,
                     verbose = FALSE)
    expect_true(is.na(fit_drop$spline_selected_df[["noise"]]))

    # The term-level select = 1 wins over a strict global select.
    fit_keep <- mfp2(keep, data = dat, select = 1e-8, alpha = 0.05,
                     verbose = FALSE)
    expect_false(is.na(fit_keep$spline_selected_df[["noise"]]))
  }
})

test_that("omitted term-level levels use the 0.05 defaults, as fp() does", {
  dat <- spline_level_data()
  for (fn in c("rcs", "bs")) {
    omitted <- stats::as.formula(paste0("y ~ z + ", fn, "(noise)"))
    explicit <- stats::as.formula(
      paste0("y ~ z + ", fn, "(noise, select = 0.05, alpha = 0.05)")
    )
    fit_omitted <- mfp2(omitted, data = dat, select = 1, alpha = 1,
                        verbose = FALSE)
    fit_explicit <- mfp2(explicit, data = dat, select = 0.5, alpha = 0.5,
                         verbose = FALSE)
    expect_equal(fit_omitted$spline_selected_df[["noise"]],
                 fit_explicit$spline_selected_df[["noise"]])
  }
})

test_that("term-level select and alpha reproduce the same global settings", {
  dat <- spline_level_data()
  for (term in c("rcs(x, df = 4", "bs(x, df = 6")) {
    term_level <- stats::as.formula(
      paste0("y ~ z + ", term, ", select = 1, alpha = 1)")
    )
    global <- stats::as.formula(paste0("y ~ z + ", term, ")"))
    fit_term <- mfp2(term_level, data = dat, select = 0.05, alpha = 0.05,
                     verbose = FALSE)
    fit_global <- mfp2(global, data = dat, select = 1, alpha = 1,
                       verbose = FALSE)
    expect_equal(fit_term$spline_selected_df[["x"]],
                 fit_global$spline_selected_df[["x"]])
    expect_equal(coef(fit_term)[grepl("^x", names(coef(fit_term)))],
                 coef(fit_global)[grepl("^x", names(coef(fit_global)))])
  }
})

test_that("term-level alpha in rcs() controls the form tests", {
  dat <- spline_level_data()
  # alpha = 1 keeps the maximum spline; alpha = 0 always accepts linear.
  fit_max <- mfp2(y ~ z + rcs(x, df = 4, alpha = 1), data = dat,
                  select = 1, alpha = 0, verbose = FALSE)
  fit_lin <- mfp2(y ~ z + rcs(x, df = 4, alpha = 0), data = dat,
                  select = 1, alpha = 1, verbose = FALSE)
  expect_equal(fit_max$spline_selected_df[["x"]], 4L)
  expect_equal(fit_lin$spline_selected_df[["x"]], 1L)
})

test_that("rcs() and bs() store alpha and select like fp()", {
  x <- seq(1, 10, length.out = 30)
  expect_equal(attr(rcs(x), "rcs_alpha"), 0.05)
  expect_equal(attr(rcs(x), "rcs_select"), 0.05)
  expect_equal(attr(bs(x), "bspline_alpha"), 0.05)
  expect_equal(attr(bs(x), "bspline_select"), 0.05)
  expect_equal(attr(rcs(x, alpha = 0.01), "rcs_alpha"), 0.01)
  expect_equal(attr(rcs(x, select = 0.2), "rcs_select"), 0.2)
  expect_equal(attr(bs(x, alpha = 0.1), "bspline_alpha"), 0.1)
  expect_equal(attr(bs(x, select = 1), "bspline_select"), 1)
})

test_that("invalid term-level levels are rejected", {
  x <- seq(1, 10, length.out = 30)
  expect_error(rcs(x, select = NA), "`select` argument inside rcs\\(x\\)")
  expect_error(bs(x, select = c(0.1, 0.2)), "`select` argument inside bs\\(x\\)")
  expect_error(bs(x, alpha = "0.05"), "`alpha` argument inside bs\\(x\\)")
  # As for fp() terms, the range is checked by mfp2().
  dat <- spline_level_data()
  expect_error(mfp2(y ~ z + rcs(x, alpha = 1.5), data = dat, verbose = FALSE),
               "alpha")
})

# Zero handling for spline catzero/spike terms follows FP: the spline part is
# zero at exact zeros and describes the positive values only.

test_that("spline columns are zero at exact zeros with an indicator", {
  x <- c(0, 0, 0.5, 1, 2, 3, 4, 6, 8, 10)
  # Knots below zero would make the raw RCS columns nonzero at x = 0.
  rcs_b <- mfp2:::rcs_basis(x, c(-1, 2, 4, 6, 9), indicator = TRUE)
  expect_true(all(rcs_b[x == 0, colnames(rcs_b) != "catzero"] == 0))
  expect_equal(unname(rcs_b[, "catzero"]), as.integer(x == 0))
  expect_equal(rcs_b[x > 0, colnames(rcs_b) != "catzero"],
               mfp2:::rcs_basis(x, c(-1, 2, 4, 6, 9))[x > 0, ])
  # A lower boundary above zero would extrapolate the B-spline at x = 0.
  bs_b <- mfp2:::bspline_basis(x, c(3, 6), c(0.5, 10), indicator = TRUE)
  expect_true(all(bs_b[x == 0, colnames(bs_b) != "catzero"] == 0))
  expect_equal(bs_b[x > 0, colnames(bs_b) != "catzero"],
               mfp2:::bspline_basis(x, c(3, 6), c(0.5, 10))[x > 0, ])
})

spline_zero_data <- function() {
  set.seed(7)
  n <- 200
  x <- ifelse(runif(n) < 0.3, 0, rgamma(n, 2, 0.5))
  data.frame(x = x, y = 1 + 0.8 * (x == 0) + log1p(x) + rnorm(n, sd = 0.4))
}

test_that("default B-spline boundaries span positive values with catzero", {
  dat <- spline_zero_data()
  fit <- mfp2(y ~ bs(x, df = 5, catzero = TRUE), data = dat,
              select = 1, alpha = 1, verbose = FALSE)
  expect_equal(fit$spline_specs$x$boundary_knots, range(dat$x[dat$x > 0]))
  fit_plain <- mfp2(y ~ bs(x, df = 5), data = dat,
                    select = 1, alpha = 1, verbose = FALSE)
  expect_equal(fit_plain$spline_specs$x$boundary_knots, range(dat$x))

  xm <- cbind(x = dat$x)
  fit_m <- mfp2(xm, dat$y, splines = list(x = bs_spec(df = 5)),
                catzero_vars = "x", select = 1, alpha = 1, verbose = FALSE)
  expect_equal(fit_m$spline_specs$x$boundary_knots, range(dat$x[dat$x > 0]))
})

test_that("predictions at zero use the indicator only, with user knots too", {
  dat <- spline_zero_data()
  for (term in c("rcs(x, knots = c(-1, 1, 3, 6), catzero = TRUE)",
                 "bs(x, knots = c(2, 5), Boundary.knots = c(1, 20), catzero = TRUE)")) {
    fit <- suppressWarnings(mfp2(stats::as.formula(paste("y ~", term)),
                                 data = dat, select = 1, alpha = 1,
                                 verbose = FALSE))
    eta <- predict(fit, newdata = data.frame(x = c(0, 0)))
    expect_equal(eta[[1L]], eta[[2L]])
    # The prediction at zero equals intercept + indicator effect + centring
    # constant, so it is identical to the fitted value of any zero row.
    expect_equal(unname(eta[[1L]]), unname(fitted(fit)[which(dat$x == 0)[[1L]]]))
  }
})

test_that("exact AIC/BIC ties between spline candidates follow FP rules", {
  win <- function(scores, df, cols, comp) {
    mfp2:::select_spline_ic_winner(scores, df, cols, comp)
  }
  keys <- c("null", "4B", "1B", "2C", "binary", "1C")
  df <- c(0, 5, 2, 2, 1, 1)
  cols <- c(0L, 4L, 1L, 2L, 0L, 1L)
  comp <- c(0L, 2L, 2L, 1L, 1L, 1L)
  score <- function(values) stats::setNames(values, keys)
  # Fewer df beats fitting order (4B was fitted first).
  expect_equal(win(score(c(10, 5, 5, 9, 9, 9)), df, cols, comp), "1B")
  # Equal df: fewer spline columns (linear + indicator before 2C).
  expect_equal(win(score(c(10, 9, 5, 5, 9, 9)), df, cols, comp), "1B")
  # Equal df: indicator only before linear only.
  expect_equal(win(score(c(10, 9, 9, 9, 5, 5)), df, cols, comp), "binary")
  # A tie with removal keeps removal; Inf is ineligible.
  expect_equal(win(score(c(5, 5, 9, 9, 9, 9)), df, cols, comp), "null")
  expect_equal(win(score(c(Inf, 9, 9, 9, 7, 9)), df, cols, comp), "binary")
})
