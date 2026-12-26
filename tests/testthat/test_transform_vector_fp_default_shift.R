# transform_vector_fp() shifts non-positive values by default

test_that("the default shift makes all values positive", {
  x <- c(-2, 0, 1, 3)
  for (power in list(0, -1, 0.5, c(-2, 0), c(1, 1))) {
    result <- transform_vector_fp(x, power = power)
    expect_true(all(is.finite(result)))
    expect_equal(result, transform_vector_fp(x + 3, power = power, shift = 0))
  }
})

test_that("positive data and an explicit zero shift are not shifted", {
  expect_equal(transform_vector_fp(1:5, power = 2)[, 1], (1:5)^2)
  expect_equal(transform_vector_fp(c(-2, 0, 1, 3), power = 2, shift = 0)[, 1], c(4, 0, 1, 9))
})

test_that("mfp2() does not shift its data a second time", {
  set.seed(1)
  d <- data.frame(x = round(rnorm(200), 2))
  d$y <- 1 + 2 * d$x + rnorm(200, 0, 0.1)
  reference <- lm(y ~ x, data = d)
  new <- data.frame(x = c(-4, -1, 1))

  fit <- suppressMessages(mfp2(y ~ x, data = d, verbose = FALSE))
  expect_equal(unname(predict(fit, new)), unname(predict(reference, new)))

  unshifted <- suppressMessages(mfp2(as.matrix(d["x"]), d$y, shift = 0, scale = 1,
                                     df = 1, center = FALSE, verbose = FALSE))
  expect_equal(unname(coef(unshifted)), unname(coef(reference)))
})
