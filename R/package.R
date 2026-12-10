#' mfp2: Multivariable Fractional Polynomial Models and Extensions
#'
#' The `mfp2` package fits multivariable fractional polynomial models with
#' simultaneous selection of variables and functional forms for continuous
#' predictors. Continuous predictors can also be modelled with restricted
#' cubic splines or cubic B-splines, whose complexity is selected in the same
#' procedure.
#'
#' @section Main functions:
#' - [mfp2()] fits multivariable fractional polynomial models.
#' - [fp()] specifies fractional-polynomial and related modelling options
#'   within a formula.
#' - [rcs()] and [bs()] specify restricted cubic spline and cubic B-spline
#'   terms within a formula; [rcs_spec()] and [bs_spec()] do the same for the
#'   matrix interface.
#' - [mfpi()] investigates interactions between a categorical grouping
#'   variable and continuous, binary, or categorical variables.
#'
#' Fitted models can be examined using `print()`, `summary()`, and `coef()`,
#' used for prediction with `predict()`, and visualised with `plot()`. These
#' and the other methods are documented in [mfp2-methods] and [mfpi-methods].
#'
#' @section Supported models:
#' [mfp2()] and [mfpi()] support every likelihood-based family supplied by base
#' [stats::glm()]: Gaussian, binomial, Poisson, Gamma, and inverse-Gaussian
#' regression, including the links accepted by their family objects. Quasi
#' families are not supported because MFP selection requires a likelihood.
#' Optional negative-binomial fitting requires the `fastglm` package
#' (version 0.1.5 or later).
#' Multinomial logistic models use [multinomial_family()] and the `nnet`
#' package. Their selected FP transformations are common across logits and
#' their regression coefficients are logit specific.
#' Proportional-odds ordinal models use [ordinal_family()] and the optional
#' `rms` package. They estimate a common predictor effect across response
#' cut-points.
#'
#' Survival models are specified as separate families: `family = "cox"` for
#' Cox proportional hazards and [survreg_family()] for the parametric
#' distributions implemented by [survival::survreg()] are supported by both
#' [mfp2()] and [mfpi()]. [finegray_family()] provides Fine--Gray proportional
#' subdistribution hazards for [mfp2()] only.
#'
#' @section Modelling extensions:
#' In addition to standard fractional-polynomial modelling, `mfp2` provides:
#'
#' - approximate cumulative distribution (ACD) transformations for selected
#'   continuous predictors;
#' - spike-at-zero (SAZ) modelling for semi-continuous predictors that contain
#'   a distinct zero component and a positive continuous component;
#' - restricted cubic spline and cubic B-spline terms with fixed knots and
#'   nested candidate forms, selected alongside fractional polynomials and
#'   compatible with exact-zero indicators and spike-at-zero selection;
#' - interaction analysis between continuous, binary, or categorical predictors
#'   and categorical groups through [mfpi()].
#'
#' Spike-at-zero modelling can be requested in the formula interface with
#' `fp(x, spike = TRUE)` or in the matrix interface with
#' `spike_vars = "x"`. The procedure assesses whether the final model should
#' retain both the zero-component indicator and the positive continuous
#' component, or only one of them.
#' Covariates requested through `zero`, `catzero`, or `spike` must be
#' nonnegative: `x = 0` defines the zero component and `x > 0` defines the
#' positive component. Negative values are rejected and must be explicitly
#' recoded if they should represent the zero group.
#'
#' @section Getting started:
#' See `vignette("mfp2-user-guide", package = "mfp2")` for an introduction
#' to model fitting, interpretation, prediction, and plotting.
#'
#' Further guidance is available in:
#'
#' - `vignette("mfp-methodology", package = "mfp2")` for MFP methodology;
#' - `vignette("acd-transformations", package = "mfp2")` for ACD transformations;
#' - `vignette("spike-at-zero", package = "mfp2")` for spike-at-zero;
#' - `vignette("interactions", package = "mfp2")` for interaction analysis.
#'
#' @seealso
#' [mfp2()], [fp()], [rcs()], [bs()], [mfpi()], [multinomial_family()], [ordinal_family()],
#' [survreg_family()], [finegray_family()], [predict.mfp2()], [plot.mfp2()]
#'
#' @useDynLib mfp2, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom utils tail
#' @keywords package
"_PACKAGE"
