# The spline verbose heading flags active settings as FP terms do.

test_that("spline verbose heading shows spike and keep like fp()", {
  heading <- function(formula, ...) {
    out <- utils::capture.output(
      suppressMessages(mfp2(formula, data = prostate, verbose = TRUE, ...))
    )
    unique(grep("^Variable: pgg45", out, value = TRUE))
  }
  expect_equal(heading(lpsa ~ rcs(pgg45, spike = TRUE), criterion = "aic"),
               "Variable: pgg45 (spike = TRUE)")
  expect_equal(heading(lpsa ~ bs(pgg45, spike = TRUE), criterion = "aic"),
               "Variable: pgg45 (spike = TRUE)")
  expect_equal(heading(lpsa ~ fp(pgg45, spike = TRUE), criterion = "aic"),
               "Variable: pgg45 (spike = TRUE)")
  expect_equal(heading(lpsa ~ rcs(pgg45, spike = TRUE), keep = "pgg45"),
               "Variable: pgg45 (keep = TRUE, spike = TRUE)")
  # catzero is not flagged, as for fp().
  expect_equal(heading(lpsa ~ rcs(pgg45, catzero = TRUE)), "Variable: pgg45")
})
