# -----------------------------------------------------------------------------
# Shared help topics -------------------------------------------------------------
# -----------------------------------------------------------------------------
# These blocks define the titles and shared arguments of help pages that
# collect several related functions. The individual functions add their own
# sections with @rdname.

#' Methods for `mfp2` Objects
#'
#' Methods for printing a model fitted by [mfp2()] and for extracting
#' information from it. [summary.mfp2()], [predict.mfp2()] and
#' [plot.mfp2()] have their own pages.
#'
#' @details
#' An `"mfp2"` object also inherits from the class of its final fitted
#' model, for example `"glm"`, `"coxph"` or `"survreg"`. Functions without
#' an `mfp2` method, such as [fitted()], [nobs()], [sigma()],
#' [model.matrix()] and [cooks.distance()], therefore use the method for
#' that class.
#'
#' All results describe the final model and treat the selected variables,
#' FP powers and spline df as fixed. They do not account for the
#' uncertainty from selection.
#'
#' @param object,x A fitted [mfp2()] object. For `print.mfp2_family()`, a
#'   family specification.
#' @param parm Coefficients to include in `confint()`, given as names or
#'   positions. By default, all are included.
#' @param level Confidence level for `confint()`. Default `0.95`.
#' @param detailed_settings Whether `print()` shows the Detailed Settings
#'   table. Default `TRUE`. Use `FALSE` for a shorter report.
#' @param notes Whether `print()` shows explanatory notes. Default `TRUE`.
#' @param intercepts Whether `print()` shows the intercepts of an ordinal
#'   model. By default (`NULL`), they are shown when there are fewer than
#'   10. Has no effect for other models.
#' @param formula. For `update()`, changes to the model formula, as in
#'   [stats::update.formula()]. Only for models fitted with a formula.
#' @param evaluate For `update()`, whether to fit the updated model
#'   (`TRUE`, the default) or return the updated call.
#' @param scope Not used.
#' @param ... For `residuals()`, `type` chooses the residual type; see
#'   **Residuals**. For `print()`, `digits` sets the number of decimal
#'   places (default 3). For `update()`, arguments of [mfp2()] to change.
#'   For `confint()` with multinomial and ordinal models, arguments passed
#'   to the interval method of the underlying fit.
#'
#' @section Coefficients:
#' `coef()` returns the coefficients of the final model. For multinomial
#' models it returns a matrix with one row per non-reference category.
#'
#' An FP or spline term has one coefficient per column of its basis, plus
#' one for a retained zero indicator. Spline coefficients are named after
#' the formula term, for example `rcs(age, df = 4)linear.1`. These
#' coefficients describe the curve only together and have no meaning on
#' their own. To describe the fitted function, use
#' `predict(type = "terms")` or `predict(type = "contrasts")`.
#'
#' @section Confidence intervals:
#' `confint()` gives Wald intervals, the estimate plus or minus a quantile
#' times its standard error, using the standard errors of the final model.
#' The quantile is from the t distribution for Gaussian, Gamma and inverse
#' Gaussian models and from the normal distribution for all other models.
#' For GEE models the standard errors are the robust standard errors. For
#' multinomial and ordinal models, the interval method of the underlying
#' fit is used.
#'
#' @section Residuals:
#' For GEE and multinomial models, `type` can be `"deviance"` (the
#' default), `"pearson"`, `"working"` or `"response"`. GEE residuals use
#' the fitted marginal means. Multinomial residuals treat each
#' non-reference category as a binary outcome and give one column per
#' category.
#'
#' For all other models, `residuals()` uses the method of the underlying
#' fit, with its default type. For example, Cox models give martingale
#' residuals by default.
#'
#' @section Printing:
#' `print()` shows the call, the selected and removed variables, any shift
#' and scale applied, the selected function for each predictor, the final
#' coefficients with standard errors, and the model fit. Functions are
#' listed in separate tables for standard terms, ACD terms and
#' spike-at-zero terms. Set `detailed_settings = FALSE` for a shorter
#' report. For a full table of tests, use [summary.mfp2()].
#'
#' @section Log-likelihood, AIC and BIC:
#' `logLik()` gives the log-likelihood of the final model. Its `df` count
#' every estimated coefficient plus one for each estimated FP power, so an
#' FP1 term counts 2 df and an FP2 term 4 df. [AIC()] and [BIC()] use these
#' df, so they account for the power search. Fixed powers and spline terms
#' add no extra df.
#'
#' @section Updating a model:
#' `update()` changes the call and runs [mfp2()] again, repeating the whole
#' procedure, including selection. `getCall()` returns the original call
#' to [mfp2()].
#'
#' @section Tests not available:
#' `anova()`, `drop1()` and `add1()` give an error. They would test the
#' final model as if its variables and FP powers had been chosen in
#' advance, rather than selected from the data. The tests used during
#' selection are printed while the model is fitted, unless `verbose = FALSE`.
#' The tests in [summary.mfp2()] describe the final model.
#'
#' @section Family specifications:
#' `print()` also shows a family specification created by
#' [negbin_family()], [multinomial_family()], [ordinal_family()],
#' [survreg_family()], [finegray_family()] or [gee_family()], with its
#' settings.
#'
#' @return
#' `coef()`: a named vector, or a matrix for multinomial models.
#'
#' `confint()`: a matrix with one row per coefficient and columns for the
#' lower and upper limits. For multinomial models, an array with one such
#' matrix per non-reference category.
#'
#' `residuals()`: a vector, or for multinomial models a matrix with one
#' column per non-reference category.
#'
#' `print()`: `x`, invisibly.
#'
#' `logLik()`: an object of class `"logLik"`.
#'
#' `update()`: a new fitted `mfp2` object, or the updated call if
#' `evaluate = FALSE`.
#'
#' `getCall()`: the call to [mfp2()].
#'
#' @seealso [mfp2()], [summary.mfp2()], [predict.mfp2()], [plot.mfp2()]
#'
#' @examples
#' data("prostate")
#' fit <- mfp2(lpsa ~ fp(age) + fp(cavol) + fp(weight) + svi,
#'             data = prostate, verbose = FALSE)
#'
#' # Printed report, without the Detailed Settings table.
#' print(fit, detailed_settings = FALSE)
#'
#' # Coefficients and Wald confidence intervals.
#' coef(fit)
#' confint(fit)
#' confint(fit, parm = "svi.1", level = 0.9)
#'
#' head(residuals(fit))
#'
#' # The df of logLik() include the estimated FP powers,
#' # so AIC() and BIC() account for them.
#' logLik(fit)
#' AIC(fit)
#' BIC(fit)
#'
#' # A spline term has one coefficient per basis column.
#' fit_rcs <- mfp2(lpsa ~ rcs(cavol, df = 4) + svi, data = prostate,
#'                 verbose = FALSE)
#' coef(fit_rcs)
#'
#' # update() repeats the complete MFP procedure.
#' fit_aic <- update(fit, criterion = "aic")
#' fit_more <- update(fit, . ~ . + fp(pgg45))
#'
#' # Print a family specification.
#' gee_family(binomial(), corstr = "ar1")
#' @name mfp2-methods
NULL

#' Methods for `mfpi` Objects
#'
#' Methods for printing, summarising, and extracting information from a model
#' fitted by [mfpi()]. Prediction and plotting are documented in
#' [predict.mfpi()] and [plot.mfpi()].
#'
#' An `"mfpi"` object is not a single fitted model. For each variable in
#' `interaction_vars` it holds a model without and a model with the
#' interaction, both containing the adjustment model selected in Stage 1.
#' Accordingly, `coef()`, `vcov()`, `confint()`, and `predict()` return one
#' result per interaction model (a named list when several are requested),
#' `anova()` returns the table of interaction tests, and `print()` and
#' `summary()` report the deviance, AIC, and BIC of every model compared.
#'
#' Generics that require one fitted model, namely `fitted()`, `residuals()`,
#' `deviance()`, `df.residual()`, `sigma()`, `logLik()` (and hence `AIC()` and
#' `BIC()`), `drop1()`, `add1()`, `terms()`, `model.matrix()`, and
#' `model.frame()`, give an informative error that names the method to use
#' instead. [update()] repeats the complete MFPI procedure. All estimates and
#' intervals are conditional on the selected adjustment model and FP powers.
#'
#' @param object,x A fitted [mfpi()] object, or an object returned by one of
#'   its methods, as indicated in each section.
#' @param digits Optional number of digits used for printing: decimal places for
#'   `print.mfpi()`, `print.summary.mfpi()`, and the prediction print methods,
#'   and significant digits for coefficients.
#' @param scope Not used.
#' @param ... Not used, except where stated.
#'
#' @seealso [mfpi()], [predict.mfpi()], [plot.mfpi()]
#' @name mfpi-methods
NULL
