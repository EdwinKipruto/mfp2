# force_max for spline terms keeps the maximum spline under every criterion,
# as fp(force_max_fp = TRUE) does for FP terms.

force_max_data <- function() {
  set.seed(11)
  n <- 150
  data.frame(x = runif(n, 0, 4), z = rnorm(n),
             noise = runif(n, 0, 4)) |>
    transform(y = z + rnorm(n))
}

test_that("force_max keeps the maximum spline under p-value, AIC and BIC", {
  dat <- force_max_data()
  for (term in c("rcs(noise, df = 4, force_max = TRUE)",
                 "bs(noise, df = 6, force_max = TRUE)")) {
    form <- stats::as.formula(paste("y ~ z +", term))
    for (crit in c("pvalue", "aic", "bic")) {
      fit <- mfp2(form, data = dat, criterion = crit, verbose = FALSE)
      max_df <- fit$spline_specs$noise$df
      expect_equal(fit$spline_selected_df[["noise"]], max_df)
      expect_length(fit$term_to_columns$noise, max_df)
    }
    # Without force_max the pure-noise spline is not kept at its maximum.
    plain <- mfp2(stats::as.formula(sub(", force_max = TRUE", "", deparse(form))),
                  data = dat, criterion = "bic", verbose = FALSE)
    expect_true(is.na(plain$spline_selected_df[["noise"]]) ||
                  plain$spline_selected_df[["noise"]] < plain$spline_specs$noise$df)
  }
})

test_that("force_max with spike keeps the spline and the zero indicator", {
  for (crit in c("pvalue", "aic", "bic")) {
    fit <- mfp2(lpsa ~ rcs(pgg45, df = 4, spike = TRUE, force_max = TRUE),
                data = prostate, criterion = crit, verbose = FALSE)
    expect_equal(fit$spline_selected_df[["pgg45"]], fit$spline_specs$pgg45$df)
    expect_equal(fit$fp_terms["pgg45", "spike_dec"],
                 mfp2:::saz_decision_codes[["cont_binary"]])
    expect_length(fit$term_to_columns$pgg45, fit$spline_specs$pgg45$df + 1L)
  }
})

test_that("force_max_fp_vars applies to matrix spline columns", {
  dat <- force_max_data()
  x <- as.matrix(dat[c("z", "noise")])
  for (spec in list(rcs_spec(df = 4), bs_spec(df = 6))) {
    fit <- mfp2(x, dat$y, splines = list(noise = spec),
                force_max_fp_vars = "noise", criterion = "aic", verbose = FALSE)
    expect_equal(fit$spline_selected_df[["noise"]], spec$df)
  }
  formula_fit <- mfp2(y ~ z + rcs(noise, df = 4, force_max = TRUE), data = dat,
                      criterion = "aic", verbose = FALSE)
  matrix_fit <- mfp2(x, dat$y, splines = list(noise = rcs_spec(df = 4)),
                     force_max_fp_vars = "noise", criterion = "aic",
                     verbose = FALSE)
  expect_equal(unname(fitted(formula_fit)), unname(fitted(matrix_fit)))
  expect_error(mfp2(x, dat$y, splines = list(noise = rcs_spec()),
                    zero_vars = "noise", verbose = FALSE),
               "cannot use `zero_vars` or `acd_vars`")
})

test_that("force_max is stored and validated like other spline options", {
  x <- seq(1, 10, length.out = 30)
  expect_false(attr(rcs(x), "rcs_force_max"))
  expect_true(attr(rcs(x, force_max = TRUE), "rcs_force_max"))
  expect_true(attr(bs(x, force_max = TRUE), "bspline_force_max"))
  expect_error(rcs(x, force_max = NA), "force_max")
  expect_error(bs(x, force_max = "yes"), "force_max")
})
