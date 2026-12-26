# summary() says "ACD" only when the function of A(x) is kept in the model

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

labels_in_summary <- function(fit) {
  out <- capture.output(summary(fit))
  rows <- grep("^ *x +", out, value = TRUE)
  unique(regmatches(rows, regexpr("(ACD )?(FP\\([^)]*\\)|linear)", rows)))
}

set.seed(54)
n <- 300
x <- rnorm(n)
shift <- min(diff(sort(x))) - min(x)
rank_score <- qnorm((rank(x) - 0.5) / n)
fit_acd <- function(y) {
  quiet(mfp2(y ~ fp(x, acd = TRUE), data = data.frame(x, y), verbose = FALSE))
}

test_that("a function of x only is not labelled ACD", {
  fit <- fit_acd(2 * sqrt(x + shift) + rnorm(n, 0, 0.2))
  expect_equal(unname(fit$fp_powers$x), c(0.5, NA))
  expect_identical(labels_in_summary(fit), "FP(0.5)")

  fit <- fit_acd(2 * x + rnorm(n))
  expect_equal(unname(fit$fp_powers$x), c(1, NA))
  expect_false(any(grepl("ACD", labels_in_summary(fit))))
})

test_that("a kept function of A(x) is labelled ACD", {
  powers <- c(-2, -1, -0.5, 0, 0.5, 1, 2, 3)
  basis <- function(p) if (p == 0) log(x + shift) else (x + shift)^p
  rss <- vapply(powers, function(p) deviance(lm(rank_score ~ basis(p))), numeric(1))
  a <- pnorm(fitted(lm(rank_score ~ basis(powers[which.min(rss)]))))

  fit <- fit_acd(3 * sqrt(a) + rnorm(n, 0, 0.05))
  expect_equal(unname(fit$fp_powers$x), c(NA, 0.5))
  expect_identical(labels_in_summary(fit), "ACD FP(0.5)")

  fit <- fit_acd(x + 3 * sqrt(a) + rnorm(n, 0, 0.05))
  expect_false(anyNA(fit$fp_powers$x))
  expect_match(labels_in_summary(fit), "^ACD FP\\(.*, .*\\)$")
})
