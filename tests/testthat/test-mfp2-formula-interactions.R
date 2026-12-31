formula_interaction_data <- function() {
  set.seed(101)
  d <- data.frame(x = runif(120, 1, 4), z = runif(120, 1, 3),
                  w = runif(120, 1, 7))
  d$y <- 1 + 3 * d$x - 2 * d$w + 0.4 * d$z + rnorm(120, sd = 0.1)
  d
}

test_that("mfp2() formulas reject every interaction term and point to mfpi()", {
  d <- formula_interaction_data()
  formulas <- list(
    y ~ fp(x):z,
    y ~ fp(x) * z,
    y ~ (fp(x) + z)^2,
    y ~ z:w,
    y ~ w + fp(z):w,
    y ~ fp(x):z + fp(w) + fp(x) + z
  )
  for (formula in formulas) {
    expect_error(
      mfp2(formula, data = d, df = 1, verbose = FALSE),
      "formulas take no interaction terms.*Use `mfpi\\(\\)`"
    )
  }
})

test_that("the interaction error names the rejected terms", {
  d <- formula_interaction_data()
  expect_error(mfp2(y ~ fp(x) * z, data = d, verbose = FALSE),
               "Found: fp(x):z", fixed = TRUE)
})

test_that("mfp2() formulas without interactions still fit", {
  d <- formula_interaction_data()
  fit <- mfp2(y ~ fp(x) + z, data = d, df = 1, select = 1, verbose = FALSE)
  expect_s3_class(fit, "mfp2")
  expect_setequal(colnames(fit$x_original), c("x", "z"))
  expect_equal(unname(fit$x_original[, "x"]), d$x)
})
