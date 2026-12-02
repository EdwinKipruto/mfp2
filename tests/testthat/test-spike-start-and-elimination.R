test_that("spike terms start the cycles with their zero indicator", {
  # Before its first visit, a spike term enters every other term's
  # adjustment model as in the ordering reference: continuous part plus
  # I(x == 0). This holds for FP and spline spike terms alike.
  original_step <- mfp2:::find_best_fp_step
  first_decision <- NULL
  testthat::local_mocked_bindings(
    find_best_fp_step = function(...) {
      if (is.null(first_decision)) first_decision <<- list(...)$spike_decision
      original_step(...)
    }, .package = "mfp2"
  )
  for (form in list(
    lpsa ~ fp(cavol) + fp(age) + fp(pgg45, spike = TRUE) + svi,
    lpsa ~ fp(cavol) + fp(age) + rcs(pgg45, df = 3, spike = TRUE) + svi
  )) {
    first_decision <- NULL
    mfp2(form, data = prostate, xorder = "original", verbose = FALSE)
    expect_identical(
      as.integer(first_decision[["pgg45"]]),
      mfp2:::saz_decision_codes[["cont_binary"]]
    )
    expect_identical(
      as.integer(first_decision[["cavol"]]),
      mfp2:::saz_decision_codes[["continuous_only"]]
    )
  }
})

test_that("an eliminated spike spline records continuous_only under every criterion", {
  for (criterion in c("pvalue", "aic", "bic")) {
    fit <- mfp2(lpsa ~ rcs(pgg45, df = 3, spike = TRUE) + fp(cavol) +
                  fp(age) + svi,
                data = prostate, criterion = criterion, verbose = FALSE)
    if (is.na(fit$spline_selected_df[["pgg45"]])) {
      expect_identical(
        as.integer(fit$spike_dec[["pgg45"]]),
        mfp2:::saz_decision_codes[["continuous_only"]]
      )
    }
  }
  # The p-value fit above eliminates pgg45, so the check is not vacuous.
  fit <- mfp2(lpsa ~ rcs(pgg45, df = 3, spike = TRUE) + fp(cavol) +
                fp(age) + svi, data = prostate, verbose = FALSE)
  expect_true(is.na(fit$spline_selected_df[["pgg45"]]))
  # Same decision as the equivalent eliminated FP spike term.
  fit_fp <- mfp2(lpsa ~ fp(pgg45, spike = TRUE) + fp(cavol) + fp(age) + svi,
                 data = prostate, verbose = FALSE)
  expect_true(all(is.na(fit_fp$fp_powers[["pgg45"]])))
  expect_identical(as.integer(fit$spike_dec[["pgg45"]]),
                   as.integer(fit_fp$spike_dec[["pgg45"]]))
})

test_that("automatic knots retry a lower df when the nested basis cannot be built", {
  x <- seq(1, 100, length.out = 200)
  original_rcs_terms <- mfp2:::rcs_basis_terms
  testthat::local_mocked_bindings(
    rcs_basis_terms = function(knots) {
      if (length(knots) == 5L) stop("Unable to construct a nested RCS basis from these knots.")
      original_rcs_terms(knots)
    }, .package = "mfp2"
  )
  expect_length(mfp2:::rcs_default_knots(x, 4L), 4L)

  original_bs_terms <- mfp2:::bspline_basis_terms
  testthat::local_mocked_bindings(
    bspline_basis_terms = function(knots, boundaries) {
      if (length(knots) == 3L) stop("Unable to construct a nested B-spline basis from these knots.")
      original_bs_terms(knots, boundaries)
    }, .package = "mfp2"
  )
  expect_length(mfp2:::bspline_default_knots(x, 6L, range(x)), 2L)
})
