# Binomial GEE models with a two-level factor response: the first level is
# coded 0 and the second 1, as in glm().

test_that("a binomial GEE factor outcome equals its 0/1 coding", {
  skip_if_not_installed("geepack")
  set.seed(3)
  n <- 200
  d <- data.frame(id = rep(1:50, each = 4), x = runif(n, 1, 5))
  d$y01 <- stats::rbinom(n, 1, stats::plogis(-2 + 0.7 * d$x))
  d$yf <- factor(d$y01, labels = c("no", "yes"))
  fam <- gee_family(stats::binomial(), corstr = "exchangeable")

  numeric_fit <- mfp2(y01 ~ fp(x), data = d, family = fam, id = id,
                      verbose = FALSE)
  factor_fit <- mfp2(yf ~ fp(x), data = d, family = fam, id = id,
                     verbose = FALSE)
  matrix_fit <- mfp2(cbind(x = d$x), d$yf, family = fam, id = d$id,
                     verbose = FALSE)
  for (f in list(factor_fit, matrix_fit)) {
    expect_equal(coef(f), coef(numeric_fit))
    expect_equal(fitted(f), fitted(numeric_fit))
    expect_equal(residuals(f), residuals(numeric_fit))
    expect_equal(vcov(f), vcov(numeric_fit))
  }
  reference <- geepack::geeglm(y01 ~ x, data = d, family = stats::binomial,
                               id = id, corstr = "exchangeable")
  expect_equal(unname(fitted(factor_fit)), unname(fitted(reference)),
               tolerance = 1e-6)
})
