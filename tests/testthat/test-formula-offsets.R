# Formula offsets: an offset() term anywhere in the formula keeps every
# predictor, and multinomial offset matrices are accepted by the formula
# interface as by the matrix interface.

offset_position_data <- function() {
  set.seed(1)
  n <- 100
  d <- data.frame(x = runif(n, 1, 5), z = runif(n, 1, 5), o = rnorm(n))
  d$y <- d$o + d$x + 3 * d$z + rnorm(n, sd = 0.03)
  d
}

test_that("an offset anywhere in the formula keeps every predictor", {
  d <- offset_position_data()
  formulas <- list(
    first = y ~ offset(o) + x + z,
    middle = y ~ x + offset(o) + z,
    last = y ~ x + z + offset(o)
  )
  fits <- lapply(formulas, mfp2, data = d, df = 1, select = 1,
                 xorder = "original", verbose = FALSE)
  reference <- lm(y ~ offset(o) + x + z, data = d)
  for (nm in names(fits)) {
    f <- fits[[nm]]
    expect_setequal(rownames(f$fp_terms), c("x", "z"))
    expect_true(all(f$fp_terms$selected), info = nm)
    expect_equal(unname(fitted(f)), unname(fitted(reference)), info = nm)
    expect_identical(f$term_to_columns, fits$last$term_to_columns, info = nm)
    expect_equal(unname(predict(f, newdata = d[1:5, ])),
                 unname(predict(reference, newdata = d[1:5, ])), info = nm)
  }
})

test_that("an offset before strata keeps the Cox predictors", {
  skip_if_not_installed("survival")
  set.seed(9)
  n <- 200
  d <- data.frame(x = runif(n, 1, 5), z = runif(n, 1, 5),
                  o = rnorm(n, sd = 0.2), s = sample(1:2, n, TRUE))
  d$time <- stats::rexp(n, exp(0.3 * d$x + 0.5 * d$z + d$o))
  d$status <- 1
  fit <- mfp2(survival::Surv(time, status) ~ offset(o) + strata(s) +
                fp(x, df = 1) + fp(z, df = 1),
              data = d, family = "cox", select = 1, verbose = FALSE)
  reference <- survival::coxph(survival::Surv(time, status) ~ offset(o) +
                                 strata(s) + x + z, data = d)
  expect_setequal(rownames(fit$fp_terms), c("x", "z"))
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(reference)))
})

test_that("the formula interface accepts multinomial offset matrices", {
  set.seed(2)
  m <- data.frame(x = runif(150),
                  group = factor(sample(c("a", "b", "c"), 150, TRUE)))
  for (k in 2:3) {
    off <- matrix(rnorm(150 * k, sd = 0.1), 150, k)
    formula_fit <- mfp2(group ~ fp(x, df = 1), data = m, offset = off,
                        family = "multinomial", verbose = FALSE)
    matrix_fit <- mfp2(cbind(x = m$x), m$group, offset = off, df = 1,
                       family = "multinomial", verbose = FALSE)
    expect_equal(fitted(formula_fit), fitted(matrix_fit), info = k)
  }
  expect_error(
    mfp2(group ~ x, data = m, offset = matrix(0, 149, 2),
         family = "multinomial", verbose = FALSE),
    "149 rows, but `data` has 150 rows", fixed = TRUE
  )
  expect_error(
    mfp2(group ~ x, data = m, offset = rep(0, 149),
         family = "multinomial", verbose = FALSE),
    "has length 149", fixed = TRUE
  )
  expect_error(
    mfp2(group ~ x, data = m, offset = matrix(0, 150, 4),
         family = "multinomial", verbose = FALSE),
    "Multinomial `offset`", fixed = TRUE
  )
})
