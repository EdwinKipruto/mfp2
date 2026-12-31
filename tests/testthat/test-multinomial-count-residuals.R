multinomial_count_fit <- function(reference = NULL) {
  set.seed(103)
  x <- cbind(x = runif(180, 1, 5))
  counts <- t(replicate(180, drop(rmultinom(1, size = 12,
                                            prob = c(0.35, 0.4, 0.25)))))
  colnames(counts) <- c("A", "B", "C")
  family <- if (is.null(reference)) "multinomial" else
    multinomial_family(reference = reference)
  fit <- mfp2(x, counts, family = family, df = 1, select = 1, verbose = FALSE)
  list(fit = fit, counts = counts)
}

expected_count_residuals <- function(fit, counts, type) {
  p <- predict(fit, type = "response")
  logits <- rownames(coef(fit))
  n <- rowSums(counts)
  y <- (counts / n)[, logits, drop = FALSE]
  p <- p[, logits, drop = FALSE]
  r <- y - p
  dev_part <- function(a, b) ifelse(a > 0, a * log(a / b), 0)
  switch(type,
    response = r,
    pearson = r * sqrt(n / (p * (1 - p))),
    working = r / (p * (1 - p)),
    deviance = sign(r) * sqrt(2 * n * (dev_part(y, p) + dev_part(1 - y, 1 - p)))
  )
}

test_that("multinomial count responses give one residual per row and non-reference class", {
  s <- multinomial_count_fit()
  for (type in c("response", "pearson", "working", "deviance")) {
    got <- residuals(s$fit, type = type)
    expect_identical(dim(got), c(180L, 2L))
    expect_identical(colnames(got), rownames(coef(s$fit)))
    expect_equal(unname(got), unname(expected_count_residuals(s$fit, s$counts, type)))
  }
})

test_that("multinomial count residuals use class names with a non-default reference", {
  s <- multinomial_count_fit(reference = "B")
  expect_setequal(colnames(residuals(s$fit, type = "response")), c("A", "C"))
  for (type in c("response", "deviance")) {
    expect_equal(unname(residuals(s$fit, type = type)),
                 unname(expected_count_residuals(s$fit, s$counts, type)))
  }
})

test_that("multinomial count residuals with one trial per row match factor residuals", {
  set.seed(108)
  x <- cbind(x = runif(150, 1, 5))
  y <- factor(sample(c("A", "B", "C"), 150, replace = TRUE))
  counts <- unclass(table(seq_along(y), y))
  dimnames(counts) <- list(NULL, levels(y))
  fit_factor <- mfp2(x, y, family = "multinomial", df = 1, select = 1, verbose = FALSE)
  fit_counts <- mfp2(x, counts, family = "multinomial", df = 1, select = 1, verbose = FALSE)
  for (type in c("response", "pearson", "deviance")) {
    expect_equal(unname(residuals(fit_counts, type = type)),
                 unname(residuals(fit_factor, type = type)), tolerance = 1e-6)
  }
})

test_that("multinomial count fits draw component-plus-residual plots", {
  s <- multinomial_count_fit()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(s$fit))
})
