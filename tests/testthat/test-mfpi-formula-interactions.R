mfpi_interaction_data <- function() {
  set.seed(31)
  n <- 200
  d <- data.frame(x = runif(n, 1, 5), z = runif(n, 1, 3), w = runif(n, 1, 7),
                  g = rep(0:1, n / 2))
  d$y <- log(d$x) + 0.3 * d$w + 0.5 * d$g + 0.4 * d$g * d$w + 0.2 * d$z +
    rnorm(n, sd = 0.3)
  d
}

fit_mfpi_formula <- function(formula, d) {
  mfpi(formula, data = d, group_var = "g", interaction_vars = "w",
       interaction_forms = c(w = "linear"), flex = "flex1", df = 1,
       select = 1, verbose = FALSE)
}

test_that("mfpi() formulas reject every interaction term and point to interaction_vars", {
  d <- mfpi_interaction_data()
  formulas <- list(
    y ~ fp(x):z + fp(x) + z + w + g,
    y ~ z:w + z + w + x + g,
    y ~ fp(x) * z + w + g,
    y ~ w + fp(x):z + g,
    y ~ (x + z)^2 + w + g
  )
  for (formula in formulas) {
    expect_error(fit_mfpi_formula(formula, d),
                 "formulas take no interaction terms.*interaction_vars")
  }
})

test_that("the mfpi() interaction error names the rejected terms", {
  d <- mfpi_interaction_data()
  expect_error(fit_mfpi_formula(y ~ fp(x) * z + w + g, d),
               "Found: fp(x):z", fixed = TRUE)
})

test_that("mfpi() formulas without interactions still fit", {
  d <- mfpi_interaction_data()
  fit <- fit_mfpi_formula(y ~ fp(x) + z + w + g, d)
  expect_s3_class(fit, "mfpi")
  expect_identical(fit$interaction_vars, "w")
  expect_equal(unname(fit$x_train_internal[, "x"]), d$x)
})

test_that("mfpi() rejects an interaction term in interaction_vars", {
  d <- mfpi_interaction_data()
  d$`z:w` <- d$z * d$w
  for (vars in list("z:w", c("w", "z:w"), "z*w")) {
    expect_error(
      mfpi(d[c("g", "z", "w", "z:w")], d$y, group_var = "g",
           interaction_vars = vars, flex = "flex1", df = 1, select = 1,
           verbose = FALSE),
      "takes single variables, not interaction terms"
    )
  }
  expect_error(
    mfpi(y ~ z + w + g, data = d, group_var = "g", interaction_vars = "z:w",
         flex = "flex1", df = 1, select = 1, verbose = FALSE),
    "takes single variables, not interaction terms"
  )
})
