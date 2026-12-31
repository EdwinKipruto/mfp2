test_that("mfpi() rejects a repeated interaction variable", {
  set.seed(102)
  d <- data.frame(g = rep(0:1, each = 90), x = runif(180, 1, 5))
  d$y <- 0.6 * d$x + 0.2 * d$x * d$g + rnorm(180)
  fit_with <- function(vars) {
    mfpi(d[c("g", "x")], d$y, group_var = "g", interaction_vars = vars,
         interaction_forms = c(x = "linear"), flex = "flex1", df = 1,
         select = 1, criterion = "pvalue", p_adjust_method = "bonferroni",
         verbose = FALSE)
  }
  expect_error(fit_with(c("x", "x")), "must not repeat a variable")
  one <- fit_with("x")
  expect_identical(nrow(one$all_model_metrics), 1L)
  expect_equal(one$all_model_metrics$p_adjusted, one$all_model_metrics$pvalue)
})
