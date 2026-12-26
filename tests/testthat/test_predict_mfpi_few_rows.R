# predict.mfpi() must not depend on the number of rows in `newdata`

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

set.seed(1)
n <- 300
d <- data.frame(g = rbinom(n, 1, 0.5), x = runif(n, 1, 5), z = runif(n, 0.2, 6),
                b = rbinom(n, 1, 0.4))
d$y_fp1 <- d$g + d$x + d$b + 3 * log(d$z) + rnorm(n, 0, 0.3)
d$y_fp2 <- d$g + d$x + d$b + 3 * log(d$z)^2 - d$z + rnorm(n, 0, 0.3)

predict_rows <- function(fit, rows) {
  quiet(predict(fit, d[rows, ], terms = "x", model = "all",
                type = "response"))$predictions$fit
}

for (response in c("y_fp1", "y_fp2")) {
  test_that(paste("few rows give the batch predictions:", response), {
    fit <- quiet(mfpi(
      stats::reformulate(c("g", "fp(x)", "fp(z)", "b"), response),
      data = d, group_var = "g", interaction_vars = "x", verbose = FALSE
    ))
    batch <- predict_rows(fit, 1:10)
    expect_equal(predict_rows(fit, 1), batch[1])
    expect_equal(predict_rows(fit, 1:2), batch[1:2])
    # Many rows that share one value of the adjustment variable
    same_z <- d[1:10, ]
    same_z$z <- d$z[1]
    all_rows <- quiet(predict(fit, same_z, terms = "x", model = "all",
                              type = "response"))$predictions$fit
    expect_equal(all_rows[1], batch[1])
  })
}
