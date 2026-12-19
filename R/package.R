#' mfp2: Multivariable Fractional Polynomial Models and Extensions
#'
#' `mfp2` builds regression models that select the predictors and, for each
#' continuous predictor, its functional form, in one procedure. The form can
#' be a fractional polynomial (FP), a restricted cubic spline or a cubic
#' B-spline.
#'
#' @section Main functions:
#' \itemize{
#'   \item [mfp2()] fits a model and selects predictors and functions.
#'   \item [fp()], [rcs()] and [bs()] set the options for an FP or spline
#'     term in a formula. [rcs_spec()] and [bs_spec()] do the same in the
#'     matrix interface.
#'   \item [mfpi()] tests interactions between a categorical grouping
#'     variable and other predictors.
#'   \item [transform_vector_fp()] creates the FP columns of a variable for
#'     given powers.
#' }
#'
#' A fitted model is examined with `print()`, `coef()` and `confint()` (see
#' [mfp2-methods]), [summary.mfp2()], [predict.mfp2()] and [plot.mfp2()].
#'
#' @section Supported models:
#' \itemize{
#'   \item Generalized linear models: Gaussian, binomial, Poisson, Gamma and
#'     inverse Gaussian, with any link their family allows. Quasi families
#'     are not supported, because selection needs a likelihood.
#'   \item Negative-binomial models with [negbin_family()] (needs the
#'     fastglm package).
#'   \item Multinomial models with [multinomial_family()] and ordinal models
#'     with [ordinal_family()] (needs the rms package).
#'   \item Survival models: `family = "cox"` for Cox models,
#'     [survreg_family()] for parametric models, and [finegray_family()] for
#'     competing risks.
#'   \item Repeated measurements with GEE, using [gee_family()] (needs the
#'     geepack package).
#' }
#' [mfpi()] supports the same models except Fine-Gray and GEE. See the
#' `family` argument of [mfp2()] for details.
#'
#' @section Other features:
#' \itemize{
#'   \item Approximate cumulative distribution (ACD) transformations, set
#'     with `fp(x, acd = TRUE)`.
#'   \item Predictors with many zeros: a zero indicator (`catzero`) or
#'     spike-at-zero selection (`spike`), which decides whether to keep the
#'     positive component, the zero indicator, both or neither. These
#'     predictors must not be negative.
#'   \item Selection by p-values, AIC or BIC, set with `criterion`.
#' }
#'
#' @section Getting started:
#' Start with `vignette("mfp2-user-guide", package = "mfp2")`. More detail
#' is in these vignettes:
#' \itemize{
#'   \item `vignette("mfp-methodology", package = "mfp2")`: the MFP
#'     procedure.
#'   \item `vignette("splines", package = "mfp2")`: spline terms.
#'   \item `vignette("acd-transformations", package = "mfp2")`: ACD
#'     transformations.
#'   \item `vignette("spike-at-zero", package = "mfp2")`: predictors with
#'     many zeros.
#'   \item `vignette("interactions", package = "mfp2")`: interactions with
#'     [mfpi()].
#' }
#'
#' The package includes the data sets [prostate], [gbsg], [art] and
#' [advanced_prostate_cancer].
#'
#' @seealso [mfp2()], [fp()], [rcs()], [bs()], [mfpi()]
#'
#' @useDynLib mfp2, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom utils tail
#' @keywords package
"_PACKAGE"
