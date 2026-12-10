# -----------------------------------------------------------------------------
# Shared help topics -------------------------------------------------------------
# -----------------------------------------------------------------------------
# These blocks define the titles and shared arguments of help pages that
# collect several related functions. The individual functions add their own
# sections with @rdname.

#' Methods for `mfp2` Objects
#'
#' Methods for printing, summarising, and extracting information from a model
#' fitted by [mfp2()]. Prediction and plotting are documented in
#' [predict.mfp2()] and [plot.mfp2()].
#'
#' An `"mfp2"` object also inherits from the class of its final fitted model
#' (for example `"glm"`, `"coxph"`, or `"survreg"`), so standard extractors
#' such as [fitted()], [nobs()], [deviance()], [model.matrix()], [sigma()], and
#' [cooks.distance()] use the methods for that class. All of these results
#' are conditional on the selected variables and FP powers.
#'
#' `anova()`, `drop1()`, and `add1()` are not available and give an
#' informative error: sequential or term-deletion tests on the final model
#' would treat the FP powers and variables selected from the data as if they
#' had been fixed in advance. The tests used in variable and function
#' selection are reported by `summary()`. [update()] repeats the complete MFP
#' procedure, including selection.
#'
#' @param object,x A fitted [mfp2()] object, or for `print.summary.mfp2()` an
#'   object returned by `summary()`.
#' @param ... Further arguments. For `residuals()`, use `type` to choose the
#'   residual type; for GEE and multinomial models `"deviance"` (the default),
#'   `"pearson"`, `"working"`, or `"response"`, and for other models the types
#'   of the residual method of the underlying fit, for example
#'   [stats::residuals.glm()]. For `print()`, `digits` sets the number of
#'   decimal places. For `confint()` with multinomial and ordinal models,
#'   arguments are passed to the interval method of the underlying fit.
#' @param digits For `summary()`, the number of decimal places used when
#'   printing numeric output.
#'
#' @seealso [mfp2()], [predict.mfp2()], [plot.mfp2()]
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

#' Additional Model Families for `mfp2` and `mfpi`
#'
#' Constructors for model families that are not covered by [stats::family()]
#' objects: parametric survival models (`survreg_family()`), Fine--Gray
#' competing-risks models (`finegray_family()`), generalized estimating
#' equations (`gee_family()`), multinomial logistic models
#' (`multinomial_family()`), ordinal cumulative-link models
#' (`ordinal_family()`), and negative-binomial models (`negbin_family()`).
#' Each returns a validated family specification, an object of class
#' `"mfp2_family"`, to be supplied as the `family` argument of [mfp2()] or, where
#' supported, [mfpi()]. The model is fitted according to the family name; the
#' specification stores the settings for that fit.
#'
#' @param ... Not used.
#'
#' @seealso [mfp2()], [mfpi()]
#' @name mfp2_families
NULL

#' Spline Terms in `mfp2` Models
#'
#' Restricted cubic spline (`rcs()`) and cubic B-spline (`bs()`) terms for the
#' formula interface of [mfp2()], and the corresponding specifications
#' (`rcs_spec()`, `bs_spec()`) for the matrix interface. For each spline term
#' `mfp2()` selects among exclusion, a linear function, and nested spline
#' bases of increasing complexity.
#'
#' @seealso [mfp2()] (section **Spline terms**), [fp()]
#' @name spline_terms
NULL
