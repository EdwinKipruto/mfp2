test_that("fp() with the predictor passed by name gives the same prediction metadata", {
  set.seed(107)
  d <- data.frame(age = runif(120, 25, 70), g = rep(1:3, 40))
  d$y <- 0.3 * d$age + c(0, 1, -0.5)[d$g] + rnorm(120, sd = 0.1)
  positional <- mfp2(y ~ fp(age, df = 1) + factor(g), data = d,
                     select = 1, verbose = FALSE)
  named <- mfp2(y ~ fp(df = 1, x = age) + factor(g), data = d,
                select = 1, verbose = FALSE)
  named_fp2 <- mfp2(y ~ fp2(df = 1, x = age) + factor(g), data = d,
                    select = 1, verbose = FALSE)
  expect_identical(unname(named$formula_prediction_term_names),
                   unname(positional$formula_prediction_term_names))
  expect_identical(unname(named_fp2$formula_prediction_term_names),
                   unname(positional$formula_prediction_term_names))
  nd <- d[1:3, c("age", "g")]
  expect_equal(predict(named, newdata = nd), predict(positional, newdata = nd))
})

test_that("mfpi() fp() with the predictor passed by name gives the same prediction metadata", {
  set.seed(107)
  d <- data.frame(age = runif(120, 25, 70), g = rep(0:1, 60), k = rep(1:3, 40))
  d$y <- 0.3 * d$age + 0.5 * d$g + c(0, 1, -0.5)[d$k] + rnorm(120, sd = 0.1)
  fit_mfpi <- function(formula) {
    mfpi(formula, data = d, group_var = "g", interaction_vars = "age",
         interaction_forms = c(age = "linear"), flex = "flex1", select = 1,
         verbose = FALSE)
  }
  positional <- fit_mfpi(y ~ fp(age, df = 1) + factor(k) + g)
  named <- fit_mfpi(y ~ fp(df = 1, x = age) + factor(k) + g)
  expect_identical(unname(named$formula_prediction_term_names),
                   unname(positional$formula_prediction_term_names))
  nd <- d[1:3, c("age", "k", "g")]
  expect_equal(
    predict(named, newdata = nd, terms = "age", model = "all", type = "link",
            se.fit = FALSE)$predictions,
    predict(positional, newdata = nd, terms = "age", model = "all",
            type = "link", se.fit = FALSE)$predictions
  )
})
