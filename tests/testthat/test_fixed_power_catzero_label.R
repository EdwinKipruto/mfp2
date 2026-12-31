# The candidate table marks fixed-power terms that include a zero indicator

test_that("fixed-power catzero terms are labelled '+ Binary'", {
  set.seed(6)
  x <- ifelse(runif(300) < 0.3, 0, runif(300, 1, 5))
  d <- data.frame(x = x, y = (x == 0) + x + rnorm(300))
  printed <- function(...) {
    capture.output(suppressMessages(suppressWarnings(
      mfp2(y ~ fp(x, powers = 1, fixed_powers = TRUE, ...), data = d)
    )))
  }
  expect_true(any(grepl("FP1(1) fixed + Binary", printed(catzero = TRUE), fixed = TRUE)))
  expect_false(any(grepl("+ Binary", printed(zero = TRUE), fixed = TRUE)))
})
