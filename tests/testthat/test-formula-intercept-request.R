test_that("formula intercept omission is rejected before fitting", {
  dat <- data.frame(x = seq(1, 5, length.out = 60), y = sin(seq_len(60)))
  formulas <- list(
    y ~ 0 + rcs(x), y ~ rcs(x) - 1,
    y ~ 0 + bs(x), y ~ bs(x) - 1,
    y ~ 0 + fp(x), y ~ fp(x) - 1,
    y ~ 0 + x, y ~ x - 1
  )
  for (formula in formulas) {
    expect_error(mfp2(formula, data = dat, verbose = FALSE),
                 "Formulas without an intercept")
  }

  dat$y <- rep(c(0, 1), 30)
  expect_error(mfp2(y ~ 0 + rcs(x), data = dat, family = binomial(),
                    verbose = FALSE), "Formulas without an intercept")
})

test_that("an intercept explicitly restored in the formula is accepted", {
  dat <- data.frame(x = seq(1, 5, length.out = 80))
  dat$y <- sin(dat$x) + 0.1 * cos(seq_len(nrow(dat)))
  standard <- mfp2(y ~ rcs(x, select = 1, alpha = 1), data = dat, select = 1, alpha = 1,
                   verbose = FALSE)
  restored <- mfp2(y ~ 0 + rcs(x, select = 1, alpha = 1) + 1, data = dat, select = 1, alpha = 1,
                   verbose = FALSE)
  expect_equal(as.numeric(predict(restored)), as.numeric(predict(standard)),
               tolerance = 1e-8)
})

test_that("Cox formulas may still omit their unused ordinary intercept", {
  set.seed(1403)
  dat <- data.frame(x = seq(1, 5, length.out = 100))
  dat$time <- stats::rexp(nrow(dat), rate = exp(0.2 * dat$x))
  dat$status <- stats::rbinom(nrow(dat), 1, 0.8)
  standard <- mfp2(survival::Surv(time, status) ~ rcs(x, select = 1, alpha = 1), data = dat,
                   family = "cox", select = 1, alpha = 1, verbose = FALSE)
  omitted <- mfp2(survival::Surv(time, status) ~ rcs(x, select = 1, alpha = 1) - 1, data = dat,
                  family = "cox", select = 1, alpha = 1, verbose = FALSE)
  expect_equal(as.numeric(predict(omitted)), as.numeric(predict(standard)),
               tolerance = 1e-8)
})
