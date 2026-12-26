# Very strong effects must still be visited in order of significance

test_that("effects whose p-values underflow to zero are ordered by strength", {
  set.seed(4)
  n <- 3000
  x <- matrix(rnorm(3 * n), n, dimnames = list(NULL, c("a", "b", "c")))
  y <- drop(x %*% 1:3) + rnorm(n, 0, 0.3)
  visited <- function(xorder) {
    fit <- suppressMessages(mfp2(x, y, df = 1, xorder = xorder, verbose = FALSE))
    rownames(fit$fp_terms)
  }
  expect_identical(visited("ascending"), c("c", "b", "a"))
  expect_identical(visited("descending"), c("a", "b", "c"))
  expect_identical(visited("original"), c("a", "b", "c"))
})
