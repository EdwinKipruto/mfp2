test_that("prediction rejects newdata with two columns for the same predictor", {
  set.seed(104)
  d <- data.frame(x = runif(100, 1, 9))
  d$y <- 2 * d$x + rnorm(100, sd = 0.1)
  repeated <- matrix(c(2, 8), nrow = 1, dimnames = list(NULL, c("x", "x")))

  fit_formula <- mfp2(y ~ x, data = d, df = 1, select = 1, verbose = FALSE)
  expect_error(predict(fit_formula, newdata = repeated), "more than one column named: x")
  expect_error(predict(fit_formula, newdata = as.data.frame(repeated)),
               "more than one column named: x")

  fit_matrix <- mfp2(as.matrix(d["x"]), d$y, df = 1, select = 1, verbose = FALSE)
  expect_error(predict(fit_matrix, newdata = repeated), "more than one column named: x")

  # A repeated column that prediction does not use is still ignored.
  extra <- cbind(x = 2, other = 1, other = 3)
  expect_equal(predict(fit_matrix, newdata = extra),
               predict(fit_matrix, newdata = cbind(x = 2)))
})

test_that("mfpi() prediction rejects newdata with two columns for the tested variable", {
  set.seed(102)
  d <- data.frame(g = rep(0:1, each = 90), x = runif(180, 1, 5))
  d$y <- 0.6 * d$x + 0.2 * d$x * d$g + rnorm(180)
  fit <- mfpi(d[c("g", "x")], d$y, group_var = "g", interaction_vars = "x",
              interaction_forms = c(x = "linear"), flex = "flex1", df = 1,
              select = 1, verbose = FALSE)
  repeated <- cbind(g = c(0, 1), x = c(2, 3), x = c(8, 9))
  expect_error(
    predict(fit, newdata = repeated, terms = "x", model = "all", type = "link"),
    "more than one column named: x"
  )
})
