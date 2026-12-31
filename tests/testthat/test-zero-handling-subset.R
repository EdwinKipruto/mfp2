# With `subset`, zero, catzero and spike handling for FP terms is decided on
# the rows used for fitting.

zero_subset_data <- function() {
  set.seed(4)
  x <- c(rep(0, 10), runif(30, 1, 5))
  data.frame(x = x, y = 1 + x + rnorm(40, sd = 0.3))
}

test_that("catzero is reset when the fitted rows have no zeros", {
  d <- zero_subset_data()
  rows <- which(d$x > 0)
  reference <- lm(y ~ x, data = d[rows, ])
  expect_warning(
    formula_fit <- mfp2(y ~ fp(x, catzero = TRUE, df = 1), data = d,
                        subset = rows, verbose = FALSE),
    "no exact zeros in the rows used for fitting"
  )
  expect_warning(
    matrix_fit <- mfp2(cbind(x = d$x), d$y, catzero_vars = "x", df = 1,
                       subset = rows, verbose = FALSE),
    "no exact zeros in the rows used for fitting"
  )
  fits <- list(formula = formula_fit, matrix = matrix_fit)
  for (nm in names(fits)) {
    f <- fits[[nm]]
    expect_false(f$fp_terms["x", "catzero"], info = nm)
    expect_false(anyNA(coef(f)), info = nm)
    expect_equal(unname(fitted(f)), unname(fitted(reference)), info = nm)
  }
  expect_warning(
    zero_fit <- mfp2(y ~ fp(x, zero = TRUE, df = 1), data = d,
                     subset = rows, verbose = FALSE),
    "no exact zeros in the rows used for fitting"
  )
  expect_false(zero_fit$fp_terms["x", "zero"])
})

test_that("spike is reset when the fitted rows have no zeros", {
  d <- zero_subset_data()
  rows <- which(d$x > 0)
  expect_warning(
    fit <- mfp2(y ~ fp(x, spike = TRUE, df = 1), data = d, subset = rows,
                verbose = FALSE),
    "spike-at-zero option has been reset"
  )
  expect_false(fit$fp_terms["x", "spike"])
  expect_false(anyNA(coef(fit)))
  expect_equal(unname(fitted(fit)),
               unname(fitted(lm(y ~ x, data = d[rows, ]))))
})

test_that("zeros in the fitted rows keep catzero", {
  d <- zero_subset_data()
  rows <- 6:40
  fit <- mfp2(cbind(x = d$x), d$y, catzero_vars = "x", df = 1,
              subset = rows, verbose = FALSE)
  expect_true(fit$fp_terms["x", "catzero"])
  expect_false(anyNA(coef(fit)))
})
