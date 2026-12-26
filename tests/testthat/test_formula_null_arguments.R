# Arguments set to NULL inside formula terms are kept, wherever they appear.

make_null_data <- function(n = 120) {
  set.seed(1)
  d <- data.frame(x = runif(n, 1, 5), z = rnorm(n), g = rep(0:1, length.out = n))
  d$y <- d$x^2 + rnorm(n)
  d
}

test_that("fp() and rcs() accept NULL before another argument", {
  d <- make_null_data()
  fit <- function(formula) mfp2(formula, data = d, verbose = FALSE)

  reference <- coef(fit(y ~ fp(x, df = 2) + z))
  expect_equal(coef(fit(y ~ fp(x, shift = NULL, df = 2) + z)), reference)
  expect_equal(coef(fit(y ~ fp(x, shift = NULL, scale = NULL, df = 2) + z)),
               reference)
  expect_equal(coef(fit(y ~ fp(x, powers = NULL, df = 2) + z)), reference)

  # Spline coefficients are named after the term as written.
  expect_equal(
    unname(coef(fit(y ~ rcs(x, knots = NULL, df = 4) + z))),
    unname(coef(fit(y ~ rcs(x, df = 4) + z)))
  )
})

test_that("mfpi() accepts NULL before another argument", {
  d <- make_null_data()
  fit <- function(formula) {
    mfpi(formula, data = d, family = "gaussian", group_var = "g",
         interaction_vars = "x", verbose = FALSE)
  }
  expect_equal(
    coef(fit(y ~ g + fp(x, shift = NULL, df = 2)), model = "all"),
    coef(fit(y ~ g + fp(x, df = 2)), model = "all")
  )
})

test_that("special terms are still found next to NULL arguments", {
  f <- y ~ fp(x, shift = NULL, df = 2) + stats::offset(z) + survival::strata(g)
  out <- normalize_formula_special_namespaces(f)
  expect_equal(
    out, y ~ fp(x, shift = NULL, df = 2) + offset(z) + strata(g),
    ignore_formula_env = TRUE
  )
})
