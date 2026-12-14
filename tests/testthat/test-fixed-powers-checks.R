# Fixed-power terms: a fixed function that duplicates another column stops
# with a clear error, and a retained fixed term reports its coefficient df.

test_that("a fixed power that duplicates another column stops clearly", {
  set.seed(5)
  x <- runif(80, 1, 5)
  d <- data.frame(x = x, z = x^2)
  d$y <- d$x + rnorm(80)
  message <- "The fixed powers for `x` give a column that duplicates a combination of `z`"
  expect_error(
    mfp2(y ~ fp(x, powers = 2, fixed_powers = TRUE) + z, data = d,
         verbose = FALSE),
    message, fixed = TRUE
  )
  expect_error(
    mfp2(cbind(x = d$x, z = d$z), d$y, powers = list(x = 2),
         fixed_powers_vars = "x", verbose = FALSE),
    message, fixed = TRUE
  )
  # A searched FP term still skips the duplicate candidate.
  expect_no_error(mfp2(y ~ fp(x) + z, data = d, verbose = FALSE))
  # A fixed power that does not duplicate a column still fits.
  expect_no_error(mfp2(y ~ fp(x, powers = 1, fixed_powers = TRUE) + z,
                       data = d, verbose = FALSE))
})

test_that("a retained fixed term reports its coefficient df", {
  set.seed(6)
  d <- data.frame(x = runif(150, 1, 5))
  d$y <- 2 * d$x + rnorm(150)
  d$x0 <- ifelse(runif(150) < 0.3, 0, d$x)
  d$g <- factor(sample(c("a", "b", "c"), 150, TRUE))
  df_final <- function(f) f$fp_terms[1L, "df_final"]

  linear <- mfp2(y ~ fp(x, powers = 1, fixed_powers = TRUE), data = d,
                 verbose = FALSE)
  expect_identical(as.numeric(df_final(linear)), 1)
  expect_equal(unname(fitted(linear)), unname(fitted(lm(y ~ x, data = d))))
  matrix_linear <- mfp2(cbind(x = d$x), d$y, powers = list(x = 1),
                        fixed_powers_vars = "x", verbose = FALSE)
  expect_identical(as.numeric(df_final(matrix_linear)), 1)

  expect_identical(as.numeric(df_final(mfp2(
    y ~ fp(x, powers = 2, fixed_powers = TRUE), data = d, verbose = FALSE))), 1)
  expect_identical(as.numeric(df_final(mfp2(
    y ~ fp(x, powers = c(1, 2), fixed_powers = TRUE), data = d,
    verbose = FALSE))), 2)
  expect_identical(as.numeric(df_final(mfp2(
    y ~ fp(x0, powers = 1, fixed_powers = TRUE, catzero = TRUE), data = d,
    verbose = FALSE))), 2)
  expect_identical(as.numeric(df_final(mfp2(
    g ~ fp(x, powers = 1, fixed_powers = TRUE, select = 1), data = d,
    family = "multinomial", verbose = FALSE))), 2)
})
