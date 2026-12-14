# Tests for standard model methods of "mfp2" and "mfpi" objects.

fit_mfpi_cox <- function(interaction_vars = "age", ...) {
  data("advanced_prostate_cancer", package = "mfp2", envir = environment())
  mfpi(
    survival::Surv(survtime, cens) ~ rx + fp(age) + fp(wt) + fp(ap),
    data = advanced_prostate_cancer,
    family = "cox",
    group_var = "rx",
    interaction_vars = interaction_vars,
    flex = "flex1",
    ties = "breslow",
    verbose = FALSE,
    ...
  )
}

test_that("confint.mfpi() matches coef() and vcov() for one model", {
  fit <- fit_mfpi_cox("age")
  ci <- confint(fit)
  b <- unclass(coef(fit))
  se <- sqrt(diag(vcov(fit)))
  expect_equal(rownames(ci), names(b))
  expect_equal(unname(ci[, 1]), unname(as.numeric(b) - qnorm(0.975) * se))
  expect_equal(unname(ci[, 2]), unname(as.numeric(b) + qnorm(0.975) * se))
  expect_equal(colnames(confint(fit, level = 0.9)), c("5 %", "95 %"))
  expect_equal(nrow(confint(fit, parm = 1:2)), 2L)
})

test_that("confint.mfpi() returns one matrix per interaction model", {
  fit <- fit_mfpi_cox(c("age", "wt", "ap"))
  ci <- confint(fit, model = "all")
  expect_type(ci, "list")
  expect_named(ci, c("age", "wt", "ap"))
  expect_true(all(vapply(ci, is.matrix, logical(1))))
  expect_error(confint(fit, parm = 1, model = "all"), "one interaction model")
  expect_error(confint(fit, level = 2), "level")
})

test_that("anova.mfpi() returns the interaction tests", {
  fit <- fit_mfpi_cox(c("age", "wt", "ap"), p_adjust_method = "holm")
  tab <- anova(fit)
  expect_s3_class(tab, "anova")
  expect_equal(nrow(tab), 3L)
  m <- fit$all_model_metrics
  expect_equal(tab[["P value"]], m$pvalue)
  expect_equal(tab[["Adj. P"]], m$p_adjusted)
  expect_equal(tab[["Dev. diff"]], m$deviance_diff)
  expect_output(print(tab), "Selected interactions")
  expect_error(anova(fit, fit), "single fitted object")
})

test_that("update.mfpi() repeats the MFPI procedure", {
  fit <- fit_mfpi_cox(c("age", "wt"))
  fit2 <- update(fit, interaction_vars = "age")
  expect_s3_class(fit2, "mfpi")
  expect_equal(fit2$interaction_vars, "age")
  expect_equal(anova(fit2)[1, "Dev. diff"], anova(fit)[1, "Dev. diff"])
})

test_that("mfpi() and mfp2() accept a formula supplied by name", {
  data("prostate", package = "mfp2", envir = environment())
  fit1 <- mfp2(lpsa ~ fp(cavol) + svi, data = prostate, verbose = FALSE)
  fit2 <- mfp2(formula = lpsa ~ fp(cavol) + svi, data = prostate,
               verbose = FALSE)
  expect_equal(coef(fit1), coef(fit2))
  expect_identical(getCall(fit2)[[1L]], quote(mfp2))
})

test_that("generics needing a single model give informative errors for mfpi", {
  fit <- fit_mfpi_cox("age")
  for (f in list(fitted, residuals, deviance, df.residual, sigma, logLik,
                 AIC, BIC, terms, model.matrix, model.frame)) {
    expect_error(f(fit), "not available for \"mfpi\" objects")
  }
  expect_error(drop1(fit), "not available for \"mfpi\" objects")
  expect_identical(family(fit), "cox")
})

test_that("sigma() and cooks.distance() work for mfp2 GLMs", {
  data("prostate", package = "mfp2", envir = environment())
  prostate$high <- as.integer(prostate$lpsa > median(prostate$lpsa))
  fit <- mfp2(high ~ fp(cavol) + svi, data = prostate, family = "poisson",
              verbose = FALSE)
  X <- model.matrix(fit)
  ref <- glm(fit$y ~ X - 1, family = poisson())
  expect_equal(sigma(fit), 1)
  expect_equal(summary(fit)$dispersion, 1)
  expect_equal(unname(cooks.distance(fit)), unname(cooks.distance(ref)))

  fit_g <- mfp2(lpsa ~ fp(cavol) + svi, data = prostate, verbose = FALSE)
  Xg <- model.matrix(fit_g)
  ref_g <- glm(fit_g$y ~ Xg - 1)
  expect_equal(sigma(fit_g), sigma(ref_g))
})

test_that("logLik.mfp2() counts estimated FP powers in its df", {
  data("prostate", package = "mfp2", envir = environment())
  fit <- mfp2(lpsa ~ fp(cavol) + fp(weight) + svi, data = prostate,
              verbose = FALSE)
  X <- model.matrix(fit)
  ref <- glm(fit$y ~ X - 1)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)))
  expect_equal(attr(logLik(fit), "df"),
               attr(logLik(ref), "df") + mfp2:::mfp2_estimated_power_df(fit))
  expect_equal(AIC(fit), AIC(ref) + 2 * mfp2:::mfp2_estimated_power_df(fit))

  linear <- mfp2(lpsa ~ fp(cavol, df = 1) + svi, data = prostate,
                 verbose = FALSE)
  expect_equal(mfp2:::mfp2_estimated_power_df(linear), 0L)
})

test_that("update.mfp2() repeats the MFP procedure", {
  data("prostate", package = "mfp2", envir = environment())
  fit <- mfp2(lpsa ~ fp(cavol) + svi, data = prostate, verbose = FALSE)
  fit2 <- update(fit, . ~ . + fp(weight))
  expect_s3_class(fit2, "mfp2")
  expect_true("weight" %in% rownames(fit2$fp_terms))
  fit3 <- update(fit, select = 1)
  expect_true(all(fit3$fp_terms$selected))

  x <- as.matrix(prostate[, c("cavol", "weight")])
  fit_x <- mfp2(x, prostate$lpsa, verbose = FALSE)
  expect_s3_class(update(fit_x, select = 1), "mfp2")
  expect_error(update(fit_x, . ~ .), "formula interface")
})

test_that("anova(), drop1() and add1() give informative errors for mfp2", {
  data("prostate", package = "mfp2", envir = environment())
  fit <- mfp2(lpsa ~ fp(cavol) + svi, data = prostate, verbose = FALSE)
  expect_error(anova(fit), "not available for \"mfp2\" objects")
  expect_error(drop1(fit), "not available for \"mfp2\" objects")
  expect_error(add1(fit, ~ . + age), "not available for \"mfp2\" objects")
})

test_that("family specifications have a print method", {
  expect_output(print(finegray_family()), "Fine-Gray")
  expect_output(print(negbin_family()), "Negative binomial")
  expect_output(print(survreg_family()), "survreg")
  expect_output(expect_invisible(print(multinomial_family())),
                "Multinomial logistic")
})
