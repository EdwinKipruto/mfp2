# The df limit for few distinct values is based on the rows selected by `subset`

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

set.seed(1)
d <- data.frame(x = sample(1:8, 400, TRUE), z = runif(400, 1, 5),
                g = rbinom(400, 1, 0.5))
d$y <- d$z + 0.4 * d$x + rnorm(400)
low <- d$x <= 3
d$y[low] <- d$z[low] + 0.2 * d$x[low] + rnorm(sum(low))
as_x <- function(data) as.matrix(data[c("x", "z", "g")])

# Three distinct values allow df = 1; five allow df = 2; eight allow df = 4.
limits <- c("3" = 1, "5" = 2, "8" = 4)

test_that("mfp2() uses the same df with `subset` and with the same rows as data", {
  for (top in names(limits)) {
    rows <- d$x <= as.numeric(top)
    s <- d[rows, ]
    d$rows <- rows
    by_formula <- quiet(mfp2(y ~ fp(x) + z, data = d, subset = rows, verbose = FALSE))
    by_matrix <- quiet(mfp2(as_x(d), d$y, subset = rows, verbose = FALSE))
    expect_equal(by_formula$fp_terms["x", "df_setting"], limits[[top]])
    expect_equal(by_matrix$fp_terms["x", "df_setting"], limits[[top]])

    same_rows <- quiet(mfp2(y ~ fp(x) + z, data = s, verbose = FALSE))
    expect_equal(by_formula$fp_terms["x", "selected"], same_rows$fp_terms["x", "selected"])
    expect_equal(deviance(by_formula), deviance(same_rows))
  }
})

test_that("mfpi() selects the same adjustment model with `subset`", {
  s <- d[low, ]
  metrics <- function(fit) {
    fit$all_model_metrics[c("deviance_int", "deviance_diff", "pvalue", "df_total")]
  }
  by_formula <- function(...) {
    quiet(mfpi(y ~ g + fp(z) + fp(x), group_var = "g", interaction_vars = "z",
               verbose = FALSE, ...))
  }
  expect_equal(metrics(by_formula(data = d, subset = x <= 3)), metrics(by_formula(data = s)))

  by_matrix <- function(data, ...) {
    quiet(mfpi(as_x(data), data$y, group_var = "g", interaction_vars = "z",
               verbose = FALSE, ...))
  }
  expect_equal(metrics(by_matrix(d, subset = low)), metrics(by_matrix(s)))
})
