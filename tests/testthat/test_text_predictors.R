# Predictors stored as text are treated as factors in formulas: their
# indicator columns form one term and are selected or removed together.

make_text_data <- function(n = 200) {
  set.seed(12)
  d <- data.frame(
    age = runif(n, 30, 70),
    stage = sample(c("I", "II", "III"), n, replace = TRUE),
    arm = rep(c("control", "treated"), length.out = n)
  )
  d$y <- 0.03 * d$age + 0.8 * (d$stage == "III") + rnorm(n)
  d
}

as_factors <- function(d) {
  d$stage <- factor(d$stage)
  d$arm <- factor(d$arm)
  d
}

test_that("a text predictor is selected as one term, as a factor is", {
  d <- make_text_data()
  fit <- function(data, ...) {
    mfp2(y ~ fp(age) + stage + arm, data = data, verbose = FALSE, ...)
  }
  text <- fit(d)
  reference <- fit(as_factors(d))

  expect_setequal(rownames(text$fp_terms), c("age", "stage", "arm"))
  expect_equal(text$fp_terms["stage", "df_initial"], 2)
  expect_equal(text$fp_terms, reference$fp_terms)
  expect_equal(coef(text), coef(reference))

  kept <- fit(d, keep = "stage", criterion = "bic")
  expect_true(kept$fp_terms["stage", "selected"])

  text_subset <- fit(d, subset = stage != "II", keep = "stage")
  factor_subset <- fit(as_factors(d), subset = stage != "II", keep = "stage")
  expect_equal(coef(text_subset), coef(factor_subset))
})

test_that("predictions work for text predictors", {
  d <- make_text_data()
  text <- mfp2(y ~ fp(age) + stage, data = d, verbose = FALSE)
  reference <- mfp2(y ~ fp(age) + stage, data = as_factors(d), verbose = FALSE)

  one <- data.frame(age = 50, stage = "III")
  expect_equal(predict(text, newdata = one), predict(reference, newdata = one))
  expect_equal(
    predict(text, type = "contrasts", terms = "stage", ref = list(stage = "II")),
    predict(reference, type = "contrasts", terms = "stage",
            ref = list(stage = "II"))
  )
  expect_error(
    predict(text, newdata = data.frame(age = 50, stage = "IV")), "new level"
  )
})

test_that("mfpi() treats text predictors as factors", {
  d <- make_text_data()
  fit <- function(data) {
    mfpi(y ~ arm + fp(age) + stage, data = data, family = "gaussian",
         group_var = "arm", interaction_vars = "age", keep = "stage",
         verbose = FALSE)
  }
  text <- fit(d)
  reference <- fit(as_factors(d))
  expect_equal(coef(text, model = "all"), coef(reference, model = "all"))
  expect_equal(
    predict(text, terms = "age", model = "all"),
    predict(reference, terms = "age", model = "all")
  )
})

test_that("a text response is left unchanged", {
  frame <- model.frame(cls ~ g, data = data.frame(
    cls = c("a", "b", "a"), g = c("u", "v", "u")
  ))
  out <- formula_characters_to_factors(frame)
  expect_type(out$cls, "character")
  expect_s3_class(out$g, "factor")
})
