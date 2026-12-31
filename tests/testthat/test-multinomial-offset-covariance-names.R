multinomial_named_fit <- function(name) {
  set.seed(106)
  x <- matrix(runif(210, 1, 5), ncol = 1, dimnames = list(NULL, name))
  y <- factor(rep(c("A", "B", "C"), each = 70))
  off <- cbind(A = 0, B = rnorm(210, sd = 0.1), C = rnorm(210, sd = 0.1))
  mfp2(x, y, family = "multinomial", offset = off, df = 1, select = 1,
       verbose = FALSE)
}

test_that("multinomial covariance names match coefficients with an offset and a non-syntactic column", {
  fit <- multinomial_named_fit("dose level")
  b <- coef(fit)
  keys <- unlist(lapply(rownames(b), function(q) paste0(q, ":", colnames(b))))
  expect_setequal(colnames(vcov(fit)), keys)

  plain <- multinomial_named_fit("dose_level")
  quoted_pred <- predict(fit, type = "link", se.fit = TRUE)
  plain_pred <- predict(plain, type = "link", se.fit = TRUE)
  expect_equal(unname(quoted_pred$fit), unname(plain_pred$fit))
  expect_equal(unname(quoted_pred$se.fit), unname(plain_pred$se.fit))
})
