# Binomial prior weights must be whole numbers

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

make_binomial_data <- function(n = 200) {
  set.seed(2)
  d <- data.frame(g = rbinom(n, 1, 0.5), x = runif(n, 1, 5))
  d$y <- rbinom(n, 1, plogis(d$x - 3))
  d$s <- rbinom(n, 10, plogis(d$x - 3))
  d$f <- 10 - d$s
  d$p <- d$s / 10
  d$trials <- 10
  d$w <- runif(n, 0.2, 1.8)
  d$w_whole <- sample(1:3, n, TRUE)
  d$w_part <- ifelse(seq_len(n) <= 150, 1, 0.5)
  d
}

test_that("non-integer binomial weights are rejected", {
  d <- make_binomial_data()
  msg <- "must be whole numbers for binomial models"
  expect_error(mfp2(y ~ fp(x), data = d, family = binomial(), weights = w,
                    verbose = FALSE), msg)
  expect_error(mfp2(as.matrix(d["x"]), d$y, family = "binomial", weights = d$w,
                    verbose = FALSE), msg)
  expect_error(mfpi(y ~ g + fp(x), data = d, family = binomial(), weights = w,
                    group_var = "g", interaction_vars = "x", verbose = FALSE), msg)
})

test_that("proportions need the number of trials", {
  d <- make_binomial_data()
  msg <- "give the number of trials"
  expect_error(mfp2(p ~ fp(x), data = d, family = binomial(), verbose = FALSE), msg)
  expect_error(mfpi(p ~ g + fp(x), data = d, family = binomial(), group_var = "g",
                    interaction_vars = "x", verbose = FALSE), msg)
})

test_that("whole-number binomial weights still work", {
  d <- make_binomial_data()
  fit <- function(formula, ...) {
    quiet(mfp2(formula, data = d, family = binomial(), verbose = FALSE, ...))
  }
  by_trials <- fit(p ~ fp(x), weights = trials)
  by_counts <- fit(cbind(s, f) ~ fp(x))
  expect_equal(as.numeric(logLik(by_trials)), as.numeric(logLik(by_counts)))
  expect_equal(unname(coef(by_trials)), unname(coef(by_counts)))

  d$yf <- factor(d$y)
  expect_equal(unname(coef(fit(yf ~ fp(x)))), unname(coef(fit(y ~ fp(x)))))

  weighted <- fit(y ~ fp(x), weights = w_whole)
  mu <- fitted(weighted)
  expect_equal(as.numeric(logLik(weighted)),
               sum(d$w_whole * (d$y * log(mu) + (1 - d$y) * log(1 - mu))))
})

test_that("only fitted rows and binomial models are checked", {
  d <- make_binomial_data()
  expect_s3_class(quiet(mfp2(y ~ fp(x), data = d, family = binomial(),
                             weights = w_part, subset = 1:150, verbose = FALSE)), "mfp2")
  expect_s3_class(quiet(mfp2(as.matrix(d["x"]), d$y, family = "binomial",
                             weights = d$w_part, subset = 1:150, verbose = FALSE)), "mfp2")
  expect_s3_class(quiet(mfp2(y ~ fp(x), data = d, weights = w, verbose = FALSE)), "mfp2")
})
