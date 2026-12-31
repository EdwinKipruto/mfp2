test_that("mfpi() prediction keeps numeric groups whose labels print alike apart", {
  set.seed(105)
  keys <- c(1, 1 + .Machine$double.eps)
  d <- data.frame(g = rep(keys, each = 90), x = runif(180, 1, 5))
  second <- d$g == keys[2]
  d$y <- 0.5 * d$x + 2 * second + 1.4 * d$x * second + rnorm(180, sd = 0.1)
  fit_with <- function(data) {
    mfpi(data[c("g", "x")], data$y, group_var = "g", interaction_vars = "x",
         interaction_forms = c(x = "linear"), flex = "flex1", df = 1,
         select = 1, include_group_var = TRUE, verbose = FALSE)
  }
  fit_numeric <- fit_with(d)
  numeric_pred <- predict(fit_numeric, newdata = data.frame(g = keys, x = c(3, 3)),
                          terms = "x", model = "all", type = "link",
                          se.fit = FALSE)$predictions

  labelled <- transform(d, g = factor(ifelse(second, "second", "first"),
                                      levels = c("first", "second")))
  fit_factor <- fit_with(labelled)
  factor_pred <- predict(fit_factor,
                         newdata = data.frame(g = factor(c("first", "second"),
                                                         levels = c("first", "second")),
                                              x = c(3, 3)),
                         terms = "x", model = "all", type = "link",
                         se.fit = FALSE)$predictions

  expect_false(isTRUE(all.equal(numeric_pred$fit[1], numeric_pred$fit[2])))
  expect_equal(numeric_pred$fit, factor_pred$fit, tolerance = 1e-8)
})
