# Confidence intervals of models with an estimated dispersion use the t
# distribution, as their p-values do. All other models use the normal one.

make_ci_data <- function(n = 24) {
  set.seed(42)
  d <- data.frame(x = runif(n, 1, 5), z = rnorm(n), g = rep(0:1, length.out = n))
  d$y <- 1 + 0.4 * d$x * (1 + d$g) + 0.3 * d$z + rnorm(n)
  d$pos <- rgamma(n, shape = 5, rate = 5 / exp(0.2 + 0.2 * d$x))
  d$count <- rpois(n, exp(0.3 + 0.2 * d$x))
  d
}

fit_linear <- function(d, outcome, family) {
  mfp2(
    stats::reformulate(c("x", "z"), outcome),
    data = d, family = family, df = 1, select = 1, verbose = FALSE
  )
}

test_that("Gaussian confint() and summary() agree with lm()", {
  d <- make_ci_data()
  fit <- fit_linear(d, "y", "gaussian")
  reference <- lm(y ~ x + z, data = d)

  slopes <- grep("^[xz]", names(coef(fit)), value = TRUE)
  slopes <- slopes[order(slopes)]
  for (level in c(0.90, 0.95)) {
    expect_equal(
      unname(confint(fit, level = level)[slopes, ]),
      unname(confint(reference, level = level)[c("x", "z"), ]),
      tolerance = 1e-6
    )
  }

  tab <- summary(fit)$linear_terms
  tab <- tab[tab$term %in% slopes, ]
  tab <- tab[order(tab$term), ]
  expect_equal(
    unname(as.matrix(tab[, c("ci_lower", "ci_upper")])),
    unname(confint(reference)[c("x", "z"), ]),
    tolerance = 1e-6, ignore_attr = TRUE
  )
  # The interval excludes zero exactly when p < 0.05.
  expect_equal(tab$ci_lower > 0 | tab$ci_upper < 0, tab$p < 0.05)
})

test_that("predict() uses t only for families with an estimated dispersion", {
  d <- make_ci_data()
  cases <- list(c("y", "gaussian"), c("pos", "Gamma"), c("count", "poisson"))
  for (case in cases) {
    fit <- fit_linear(d, case[1], case[2])
    crit <- if (case[2] == "poisson") {
      qnorm(0.95)
    } else {
      qt(0.95, df = fit$df.residual)
    }
    for (type in c("terms", "contrasts")) {
      res <- predict(fit, type = type, terms = "x", alpha = 0.10)[["x"]]
      expect_equal(res$upper - res$value, crit * res$se, tolerance = 1e-8)
      expect_equal(res$value - res$lower, crit * res$se, tolerance = 1e-8)
    }
  }
})

test_that("mfpi() intervals use t for Gaussian models", {
  d <- make_ci_data(40)
  fit <- mfpi(
    y ~ g + fp(x) + z, data = d, family = "gaussian",
    group_var = "g", interaction_vars = "x", verbose = FALSE
  )
  results <- fit$var_winners$x$fit$test_results
  crit <- qt(0.975, df = results$interaction_model$fit$df.residual)

  ci <- confint(fit, term = "x", model = "all")
  se <- sqrt(diag(vcov(fit, term = "x", model = "all")))
  expect_equal(unname(ci[, 2] - ci[, 1]), unname(2 * crit * se), tolerance = 1e-8)

  pred <- predict(fit, terms = "x", model = "all",
                  type = "difference", se.fit = TRUE)
  d1 <- pred$differences
  expect_equal(d1$upper - d1$fit, crit * d1$se.fit, tolerance = 1e-8)

  main <- mfpi_plot_maineffect_alpha(fit, "x", "g", "1")
  expect_equal(main$crit, qt(0.975, df = results$main_model$fit$df.residual))
})
