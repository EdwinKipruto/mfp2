#' Plot Fitted Functions and Contrasts from an `mfp2` Model
#'
#' Plot the fitted function of each selected variable in an [mfp2()]
#' model, with confidence intervals. Binary and categorical variables are
#' shown as points with intervals.
#'
#' With `type = "terms"` (the default), each plot shows the variable's
#' contribution to the linear predictor. Component-plus-residual points are
#' added by default, to help judge whether the fitted function suits the
#' data; set `partial_only = TRUE` to show only the fitted function. With
#' `type = "contrasts"`, each plot shows the difference from a chosen
#' reference value. Contrast plots never show component-plus-residual
#' points, so `partial_only` has no effect there.
#'
#' @param x A fitted `mfp2` model.
#' @param terms Names of the variables to plot, for example
#'   `c("age", "cavol")`. The default, `NULL`, plots all variables kept in
#'   the final model. See **Choosing terms**.
#' @param partial_only If `TRUE`, term plots show only the fitted function
#'   and its confidence interval, without component-plus-residual points.
#'   Default `FALSE`. Contrast plots never show these points. See
#'   **Component-plus-residual plots**.
#' @param type Either `"terms"` (default) or `"contrasts"`. See **Choosing
#'   the plot type**.
#' @param ref Named list of reference values for contrast plots, for example
#'   `list(age = 50)`. See **Contrasts and reference values**.
#' @param terms_seq Either `"data"` or `"equidistant"`. The default is
#'   `"data"` for term plots and `"equidistant"` for contrast plots. See
#'   **Evaluation values**.
#' @param alpha Significance level for the confidence intervals. The
#'   default, `0.05`, gives 95 percent intervals. See **Confidence
#'   intervals**.
#' @param show_titles If `TRUE` (default), show a title above each plot
#'   describing the fitted form, for example `FP(0)`, `Categorical` or
#'   `rcs(df=3)`.
#' @param show_grid If `TRUE`, show the major and minor grid lines of
#'   [ggplot2::theme_bw()]. Default `FALSE`, which draws plots without grid
#'   lines.
#' @param show_knots If `TRUE`, mark the spline knots with thin grey
#'   vertical lines on the original scale of the predictor. Default `FALSE`.
#'   For `rcs()` terms, all knots of the selected spline are drawn as dashed
#'   lines, including the two outer knots. For `bs()` terms, the interior
#'   knots of the selected spline are dashed, and the two boundary knots are
#'   dotted and lighter. Terms without knots (FP, linear and categorical
#'   terms, and splines selected as linear or excluded) are drawn as usual.
#' @param color_points Colour of the component-plus-residual points. Default
#'   `"#AAAAAA"` (grey). All colour arguments accept ggplot2 colour names,
#'   such as `"blue"`, or hexadecimal codes. See
#'   [ggplot2::aes_colour_fill_alpha].
#' @param color_line Colour of fitted curves, and of fitted points for
#'   binary predictors and factors. Default `"black"`. Also used for the zero
#'   point of a term fitted with `zero = TRUE` alone.
#' @param color_line_spike Colour of the separate zero point of a `catzero`
#'   or spike-at-zero term with a continuous part. Default `"black"`.
#' @param color_fill Fill colour of the confidence bands. Default
#'   `"#000000"` (black), made light by `alpha_fill`.
#' @param shape Shape of the component-plus-residual points. Common ggplot2
#'   codes are `1` for open circles and `16` (default) for solid circles.
#'   See [ggplot2::scale_shape()].
#' @param size_points Size of the component-plus-residual points, in
#'   millimetres. Default `1`. See [ggplot2::geom_point()].
#' @param size_points_spike Size of the fitted points for binary predictors,
#'   factors and zero points. Default `2`. See [ggplot2::geom_point()].
#' @param linetype Line style of fitted curves, for example `"solid"`
#'   (default), `"dashed"` or `"dotted"`. See [ggplot2::scale_linetype()].
#' @param linewidth Width of fitted curves. Larger values give thicker
#'   lines. Default `1`. See [ggplot2::geom_line()].
#' @param alpha_fill Transparency of the confidence bands, from `0`
#'   (transparent) to `1` (opaque). Default `0.1`.
#' @param ... Not used. Supplying `newdata` gives an error; other arguments
#'   are ignored with a warning.
#'
#' @section Choosing the plot type:
#' Use `type` to choose what the fitted curve or points show:
#'
#' - `"terms"` (default) shows a variable's fitted contribution, using the
#'   function selected during fitting.
#' - `"contrasts"` shows the difference from a reference value. See
#'   **Contrasts and reference values**.
#'
#' Fitted contributions are shown on the following scales:
#'
#' - Gaussian with an identity link: the mean response, in the units of the
#'   response used for fitting. For example, fitting log-PSA gives
#'   contributions to mean log-PSA.
#' - Binomial with a logit link: log-odds.
#' - Poisson and negative-binomial with a log link: log mean.
#' - Negative-binomial with a square-root link: square root of the mean;
#'   with an identity link: the mean.
#' - Other GLM and GEE models: the scale of the fitted link function.
#' - Cox: log relative hazard.
#' - Fine--Gray: log relative subdistribution hazard.
#' - `survreg`: the fitted location scale, such as log time for Weibull
#'   models.
#'
#' Term plots include the intercept for GLM, negative-binomial, GEE and
#' `survreg` models. Cox and Fine--Gray terms have no intercept. Offsets are
#' not included in term contributions. See **Multinomial and ordinal
#' models** for their scales, panels and intercepts.
#'
#' @section Choosing terms:
#' Use `terms` to choose which variables of the final model to plot. Use
#' their original names: `"age"` rather than `"fp(age)"`, and `"race"`
#' rather than column names such as `"raceB"` and `"raceC"`.
#'
#' For example, for a model containing age, cancer volume and the factor
#' race:
#'
#' ```r
#' # Plot age only.
#' age_plots <- plot(fit, terms = "age")
#' age_plots
#'
#' # Create separate plots and combine them using patchwork, if installed.
#' plots <- plot(fit, terms = c("age", "cavol"))
#' patchwork::wrap_plots(plots, ncol = 2)
#'
#' # Show all fitted race levels together.
#' race_plots <- plot(fit, terms = "race")
#' race_plots
#' ```
#'
#' @section Evaluation values:
#' Use `terms_seq` to choose the values at which a numeric variable's fitted
#' effect is calculated:
#'
#' - `"data"` uses the observed values in the fitting data.
#' - `"equidistant"` uses equally spaced values between the smallest and
#'   largest observed values.
#'
#' The default is `"data"` for term plots and `"equidistant"` for contrast
#' plots. Both use the same fitted model. An equidistant contrast plot also
#' includes the reference value when it lies inside the range, so the curve
#' passes through zero there.
#'
#' ```r
#' # Evaluate the curve at the observed ages.
#' plots <- plot(fit, terms = "age", terms_seq = "data")
#'
#' # Evaluate it at equally spaced ages over the same range.
#' curves <- plot(
#'   fit, terms = "age", terms_seq = "equidistant", partial_only = TRUE
#' )
#' curves
#' ```
#'
#' See **Binary and categorical predictors** for discrete variables. To get
#' estimates at specific new values, use [predict.mfp2()] with `newdata` and
#' `terms_seq = "data"`, then plot its output. The examples below include
#' one.
#'
#' @section Contrasts and reference values:
#' A contrast is the variable's contribution at the plotted value minus its
#' contribution at the reference value. For example, to compare each age
#' with age 50:
#'
#' ```r
#' plots <- plot(
#'   fit, terms = "age", type = "contrasts", ref = list(age = 50)
#' )
#' plots
#' ```
#'
#' The contrast is zero at age 50. Above zero, the fitted contribution is
#' larger than at age 50; below zero, it is smaller. The intercept cancels.
#'
#' The meaning depends on the model scale. A Gaussian identity-link
#' contrast is a difference in mean response, a binomial logit contrast is
#' a log odds ratio, and a log-link count-model contrast is a log ratio of
#' mean counts. Cox and Fine--Gray contrasts are log hazard ratios and log
#' subdistribution hazard ratios. These comparisons hold the other
#' predictors and any offset fixed and, where relevant, use the same
#' stratum.
#'
#' Give references on the original scale of the variable. The fitted shift,
#' transformation and centering are applied automatically. For example, if
#' age was fitted using `log(age + 10)`, supply `ref = list(age = 50)`, not
#' `list(age = 60)` or `list(age = log(60))`.
#'
#' For a formula factor, use a category label from the fitting data. For
#' example, if race has categories A, B and C, compare each with A:
#'
#' ```r
#' plots <- plot(
#'   fit, terms = "race", type = "contrasts", ref = list(race = "A")
#' )
#' plots
#' ```
#'
#' If no reference is given, `plot()` uses:
#'
#' - the smaller value for a numeric variable with two distinct values;
#' - the mean in the fitting data for any other numeric variable;
#' - the first level of a formula factor, as fitted.
#'
#' See **Contrasts and reference values** in [predict.mfp2()] for more
#' details.
#'
#' @section Component-plus-residual plots:
#' By default, term plots add one component-plus-residual point for each
#' observation used to fit the model. Each point is the fitted contribution
#' of the predictor at the observation's value plus that observation's
#' residual from the complete model, plotted against the predictor.
#'
#' The points therefore leave out the contributions of the other
#' predictors. This helps judge the fitted function while allowing for the
#' other predictors. Residuals come from the complete fitted model,
#' including any offsets.
#'
#' Cox and Fine--Gray models use martingale residuals; all other models use
#' deviance residuals. For multinomial models, the residuals compare each
#' category with all others, not with the reference category.
#'
#' For non-Gaussian models, the points are a diagnostic display, not an
#' exact adjustment of the observed response for the other predictors. The
#' points always use the observed predictor values, even when the fitted
#' curve uses `terms_seq = "equidistant"`.
#'
#' Set `partial_only = TRUE` to hide the points:
#'
#' ```r
#' curves <- plot(fit, terms = "age", partial_only = TRUE)
#' curves
#' ```
#'
#' Contrast plots never show component-plus-residual points.
#'
#' @section Confidence intervals:
#' The confidence intervals, shown as bands around curves and as error bars
#' for binary and categorical variables, describe the uncertainty in the
#' fitted contribution or contrast, not the spread of the
#' component-plus-residual points. They are based on the estimated
#' uncertainty of the final model's coefficients and apply to each plotted
#' value separately. They are not prediction intervals for future outcomes.
#'
#' The intervals treat the selected model as fixed. They do not account for
#' the selection of variables, FP powers, spline df or spike-at-zero
#' components, and may therefore underestimate the true uncertainty. For
#' GEE models, they use the covariance chosen for the fit.
#'
#' @section Multinomial and ordinal models:
#' Multinomial models give one plot per variable, with a panel for each
#' non-reference category. A panel labelled `"B vs A"` shows the fitted
#' contribution to the log-odds of category B versus the reference
#' category A, including that comparison's intercept in term plots. The
#' fitted function has the same form in every panel, but the coefficients
#' differ. Contrasts are shown separately for each comparison.
#'
#' Ordinal term plots have one panel per cutoff. For ordered categories
#' low, medium and high, the panels compare medium/high with low, and high
#' with low/medium. Each curve and its confidence interval include the
#' cutoff intercept. With the default logistic link, the scale is the
#' cumulative log-odds; other links use their own scale. Ordinal contrast
#' plots show the effect common to all cutoffs, without the intercepts, in
#' a single panel.
#'
#' @section Binary and categorical predictors:
#' Binary predictors and formula factors are shown as fitted points with
#' error bars rather than as a curve. Numeric binary predictors use their
#' observed values on the axis, and formula factors use their category
#' labels. For numeric predictors with only two values in multinomial or
#' ordinal models, use `terms_seq = "data"` to avoid showing values in
#' between.
#'
#' @section Predictors containing zeros:
#' A predictor with exact zeros can be split into two components: a binary
#' indicator for the zero group (x = 0) and a positive component, the
#' fitted function of the positive values (x > 0), which is zero in the
#' zero group. The plot follows the components kept in the final model.
#'
#' - Binary indicator and positive component (`catzero`, or the
#'   spike-at-zero outcome "continuous + binary"): the curve for the
#'   positive group is drawn with a separate point and error bar for the
#'   zero group, which has its own estimated effect. The two are not joined.
#' - Positive component only (`zero = TRUE`, or the spike-at-zero outcome
#'   "continuous only"): the curve for the positive group is drawn with a
#'   separate point at zero. Because the positive component is zero there,
#'   this point is the model's value at zero, not a separately estimated
#'   effect, and centering can make it nonzero.
#' - Binary indicator only (the spike-at-zero outcome "binary only"): the
#'   plot shows two fitted values with error bars, labelled for example
#'   `"exposure = 0"` and `"exposure > 0"`.
#'
#' The zero point uses `color_line_spike` for `catzero` and spike-at-zero
#' terms, and `color_line` for `zero = TRUE` alone.
#'
#' @return A plot object when one variable is plotted, or a named list of
#'   plot objects when two or more are plotted. If no variables are
#'   plotted, an empty list is returned. Plots in a list can be taken out by
#'   name or position, and every plot can be changed further with ggplot2.
#'
#' @examples
#' ## Gaussian models: terms and contrasts
#' data("prostate")
#' fit_gaussian <- mfp2(
#'   lpsa ~ fp(age) + fp(cavol) + fp(weight) + svi,
#'   data = prostate,
#'   keep = c("age", "cavol"),
#'   verbose = FALSE
#' )
#'
#' # Plotting requires ggplot2.
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   # Term contributions with component-plus-residual points.
#'   plots <- plot(fit_gaussian, terms = c("age", "cavol"))
#'   print(plots[["age"]])
#'
#'   # Show only the fitted contribution and its confidence band.
#'   curves <- plot(fit_gaussian, terms = "age", partial_only = TRUE)
#'   print(curves)
#'
#'   # Compare each plotted age with age 50, on the original age scale.
#'   contrasts <- plot(
#'     fit_gaussian,
#'     terms = "age",
#'     type = "contrasts",
#'     ref = list(age = 50)
#'   )
#'   print(contrasts)
#'
#'   # A single plot can be modified directly.
#'   print(curves + ggplot2::labs(x = "Age (years)"))
#'
#'   # Estimates at chosen new values: use predict(), then plot its output.
#'   est <- predict(
#'     fit_gaussian,
#'     newdata = data.frame(age = c(45, 55, 65, 75)),
#'     type = "contrasts",
#'     terms = "age",
#'     terms_seq = "data",
#'     ref = list(age = 55)
#'   )$age
#'   print(
#'     ggplot2::ggplot(est, ggplot2::aes(variable, value)) +
#'       ggplot2::geom_pointrange(ggplot2::aes(ymin = lower, ymax = upper)) +
#'       ggplot2::labs(x = "Age (years)", y = "Contrast with age 55")
#'   )
#' }
#'
#' ## Spline terms: mark the knots
#' fit_spline <- mfp2(
#'   lpsa ~ rcs(cavol, df = 4, select = 1) + svi,
#'   data = prostate,
#'   verbose = FALSE
#' )
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot(fit_spline, terms = "cavol", show_knots = TRUE)
#' }
#'
#' ## Categorical predictors: use the factor name
#' fit_factor <- mfp2(
#'   Sepal.Length ~ Species,
#'   data = iris,
#'   keep = "Species",
#'   verbose = FALSE
#' )
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot(fit_factor, terms = "Species", partial_only = TRUE)
#' }
#'
#' ## A predictor with a spike at zero
#' set.seed(1)
#' d_spike <- data.frame(exposure = c(rep(0, 35), runif(85, 0.1, 8)))
#' d_spike$y <- 2 * (d_spike$exposure > 0) + log1p(d_spike$exposure) +
#'   rnorm(120)
#' fit_spike <- mfp2(
#'   y ~ fp(exposure, spike = TRUE),
#'   data = d_spike,
#'   keep = "exposure",
#'   verbose = FALSE
#' )
#' # The zero group is shown separately from the curve for positive values.
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot(fit_spike, terms = "exposure", partial_only = TRUE)
#' }
#'
#' ## Cox models: contributions to the log relative hazard
#' data("gbsg")
#' fit_cox <- mfp2(
#'   survival::Surv(rectime, censrec) ~ fp(age) + fp(nodes),
#'   data = gbsg,
#'   family = "cox",
#'   verbose = FALSE
#' )
#' # Points add martingale residuals to the fitted contribution.
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot(fit_cox, terms = "nodes")
#' }
#'
#' @seealso [predict.mfp2()], [mfp2()]
#' @method plot mfp2
#' @export
plot.mfp2 <- function(x,
                      terms = NULL,
                      partial_only = FALSE,
                      type = c("terms", "contrasts"),
                      ref = NULL,
                      terms_seq = c("data", "equidistant"),
                      alpha = 0.05,
                      show_titles = TRUE,
                      show_grid = FALSE,
                      show_knots = FALSE,
                      color_points = "#AAAAAA",
                      color_line = "black",
                      color_line_spike = "black",
                      color_fill = "#000000",
                      shape = 16,
                      size_points = 1,
                      size_points_spike = 2,
                      linetype = "solid",
                      linewidth = 1,
                      alpha_fill = 0.1,
                      ...) {
  # Fail clearly, before any other work, if ggplot2 is unavailable.
  mfp2_require_ggplot2()
  terms_seq_missing <- missing(terms_seq)

  # `...` exists only for the plot() generic. Do not let a supplied argument
  # disappear silently: plots are always drawn for the fitted data.
  dot_names <- names(match.call(expand.dots = FALSE)[["..."]])
  n_dots <- ...length()
  if (n_dots > 0L) {
    if (is.null(dot_names)) dot_names <- rep("", n_dots)
    if ("newdata" %in% dot_names) {
      stop(
        "`plot()` for mfp2 models draws the fitted data and has no ",
        "`newdata` argument. Use `predict(x, type = \"terms\", newdata = ...)` ",
        "or `type = \"contrasts\"` to evaluate terms at new values.",
        call. = FALSE
      )
    }
    warning(
      "Ignoring argument(s) not used by `plot()` for mfp2 models: ",
      paste(ifelse(nzchar(dot_names), dot_names, "<unnamed>"), collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  plots <- plot_mfp2_impl(
    model = x,
    terms = terms,
    partial_only = partial_only,
    type = type,
    ref = ref,
    terms_seq = terms_seq,
    alpha = alpha,
    show_titles = show_titles,
    show_grid = show_grid,
    show_knots = show_knots,
    color_points = color_points,
    color_line = color_line,
    color_line_spike = color_line_spike,
    color_fill = color_fill,
    shape = shape,
    size_points = size_points,
    size_points_spike = size_points_spike,
    linetype = linetype,
    linewidth = linewidth,
    alpha_fill = alpha_fill,
    terms_seq_missing = terms_seq_missing
  )
  if (length(plots) == 1L) plots[[1L]] else plots
}

#' Choose a Scale Label for a Fitted-Only Term Plot
#'
#' Uses the fitted link or survival distribution. Component-plus-residual and
#' contrast plots keep their existing labels and do not call this helper.
#'
#' @param model A fitted `mfp2` model.
#' @return A character value for the vertical axis.
#' @keywords internal
#' @noRd
mfp2_plot_partial_ylabel <- function(model) {
  family <- model$family_string
  if (identical(family, "cox")) return("Contribution to log hazard")
  if (identical(family, "finegray")) return("Contribution to log subhazard")
  if (identical(family, "multinomial")) return("Contribution to log odds")
  if (identical(family, "negbin") &&
      !(is.list(model$family) && is.character(model$family$link))) {
    # Negative-binomial fits store their link in the fastglm family; a fit
    # without that metadata can only have used the original log link.
    return("Contribution to log mean")
  }

  if (identical(family, "survreg")) {
    distribution <- model$dist
    if (is.null(distribution) && is.list(model$family)) {
      distribution <- model$family$dist
    }
    log_time <- c("weibull", "exponential", "lognormal", "loggaussian",
                  "loglogistic")
    if (is.character(distribution) && length(distribution) == 1L &&
        !is.na(distribution) && tolower(distribution) %in% log_time) {
      return("Contribution to log time")
    }
    # Custom or other distributions need not model log time.
    return("Contribution to fitted location")
  }

  response_family <- model$family
  if (identical(family, "gee") && !inherits(response_family, "family")) {
    response_family <- if (is.list(response_family)) {
      response_family$response_family
    } else {
      NULL
    }
    if (is.null(response_family) && is.list(model$mfp2_family)) {
      response_family <- model$mfp2_family$response_family
    }
  }
  link <- if (is.list(response_family)) response_family$link else NULL
  if (identical(family, "ordinal")) {
    if (!is.null(model$mfp2_ordinal_link)) link <- model$mfp2_ordinal_link
    if (is.null(link) && is.list(model$mfp2_family)) {
      link <- model$mfp2_family$link
    }
    if (identical(link, "logistic") || identical(link, "logit")) {
      return("Contribution to cumulative log odds")
    }
  }
  if (!is.character(link) || length(link) != 1L || is.na(link) ||
      !nzchar(link)) return("Fitted contribution")

  switch(link,
    identity = "Contribution to mean response",
    log = "Contribution to log mean",
    logit = "Contribution to log odds",
    inverse = "Contribution to inverse mean",
    "1/mu^2" = "Contribution to 1/mean\u00b2",
    sqrt = "Contribution to sqrt(mean)",
    probit = "Probit contribution",
    cloglog = "Cloglog contribution",
    loglog = "Log-log contribution",
    cauchit = "Cauchit contribution",
    paste0("Contribution (", link, " scale)")
  )
}


#' Is a Model Term Binary for Plotting Purposes?
#'
#' Identifies fitted terms that should be displayed as two-level effects
#' rather than as continuous curves. A formula factor with exactly two levels
#' is treated as binary; a singleton numeric term is treated as binary when
#' its fitted raw design values contain only two distinct non-missing values.
#'
#' @param model An `"mfp2"` model object.
#' @param term Character scalar naming a model term.
#'
#' @return `TRUE` when the term should be displayed as a two-level effect,
#'   `FALSE` otherwise.
#'
#' @keywords internal
#' @noRd
mfp2_plot_term_is_binary <- function(model, term) {
  factor_info <- if (!is.null(model$formula_factor_info)) {
    model$formula_factor_info[[term]]
  } else {
    NULL
  }

  if (!is.null(factor_info) && length(factor_info$levels) == 2L) {
    return(TRUE)
  }

  term_columns <- if (!is.null(model$term_to_columns) &&
                      term %in% names(model$term_to_columns)) {
    model$term_to_columns[[term]]
  } else {
    term
  }

  if (length(term_columns) != 1L ||
      is.null(model$x_original) ||
      is.null(colnames(model$x_original)) ||
      !term_columns %in% colnames(model$x_original)) {
    return(FALSE)
  }

  values <- model$x_original[, term_columns, drop = TRUE]
  values <- values[!is.na(values)]

  length(unique(values)) == 2L
}

#' Is a Model Term a Formula-Factor Effect for Plotting?
#'
#' Reports whether a term was created from a formula factor and should
#' therefore be plotted with discrete-level geoms regardless of the number of
#' fitted levels. Kept separate from binary detection so that factors with
#' three or more levels are never routed through the continuous line/ribbon
#' plotting path.
#'
#' @param model An `"mfp2"` model object.
#' @param term Character scalar naming a model term.
#'
#' @return `TRUE` when the term originated from a formula factor, `FALSE`
#'   otherwise.
#'
#' @keywords internal
#' @noRd
mfp2_plot_term_is_factor <- function(model, term) {
  !is.null(model$formula_factor_info) &&
    !is.null(model$formula_factor_info[[term]])
}

#' Predictions on the Observed Levels of a Discrete Term
#'
#' Re-evaluates one discrete model term on its fitted observations. This
#' preserves the general [predict.mfp2()] API while ensuring that
#' `plot(..., terms_seq = "equidistant")` does not display artificial
#' intermediate binary or factor-level values.
#'
#' @param model An `"mfp2"` model object.
#' @param term Character scalar naming the term to be plotted.
#' @param type Prediction type passed to [predict.mfp2()], e.g. `"terms"` or
#'   `"contrasts"`.
#' @param ref Named list of reference values used by
#'   `predict(type = "contrasts")`; may be `NULL`.
#' @param alpha Numeric confidence level for prediction intervals passed to
#'   [predict.mfp2()].
#'
#' @return A data frame of predictions on the fitted observations for
#'   `term`.
#'
#' @keywords internal
#' @noRd
mfp2_plot_binary_prediction <- function(model, term, type, ref, alpha) {
  term_ref <- NULL
  if (identical(type, "contrasts") &&
      !is.null(ref) &&
      term %in% names(ref) &&
      !is.null(ref[[term]])) {
    term_ref <- stats::setNames(list(ref[[term]]), term)
  }

  out <- predict(
    model,
    type = type,
    terms = term,
    ref = term_ref,
    terms_seq = "data",
    alpha = alpha
  )

  out[[term]]
}

#' Prepare Prediction Data for a Discrete-Term Plot
#'
#' Collapses repeated observed-value predictions to one fitted estimate per
#' level, preserving the fitted factor-level order for discrete axes,
#' including factors with more than two levels. For a spike-at-zero
#' binary-only term, translates the internal indicator `I(x == 0)` into
#' semantic labels on the original covariate scale (`"x = 0"` and
#' `"x > 0"`).
#'
#' @param model An `"mfp2"` model object.
#' @param term Character scalar naming the term to be plotted.
#' @param df Data frame of per-observation predictions for `term`.
#' @param residual_df Optional data frame of partial residuals matched to the
#'   original observations, used to overlay per-level residuals.
#'
#' @return A data frame with one row per fitted level of `term`, in fitted
#'   order, plus optional residual annotations.
#'
#' @keywords internal
#' @noRd
mfp2_plot_prepare_binary_data <- function(model, term, df, residual_df = NULL) {
  is_saz_binary_only <- FALSE
  if (!is.null(model$spike_dec) &&
      term %in% names(model$spike_dec) &&
      !is.na(model$spike_dec[[term]])) {
    is_saz_binary_only <- identical(
      as.integer(model$spike_dec[[term]]),
      as.integer(saz_decision_codes[["binary_only"]])
    )
  }

  # An indicator-only spike term reports the original x in `variable` and its
  # zero indicator in `variable_pre`; the groups are defined by the indicator.
  if (is_saz_binary_only && !is.null(df$variable_pre)) {
    df$variable <- df$variable_pre
  }
  binary_df <- df[!duplicated(df$variable), , drop = FALSE]

  if (is_saz_binary_only) {
    zero_label <- paste0(term, " = 0")
    positive_label <- paste0(term, " > 0")
    level_order <- c(zero_label, positive_label)

    saz_label <- function(x) {
      indicator <- suppressWarnings(as.numeric(as.character(x)))
      out <- rep(NA_character_, length(indicator))
      out[indicator == 1] <- zero_label
      out[indicator == 0] <- positive_label
      out
    }

    binary_df$variable <- factor(
      saz_label(binary_df$variable),
      levels = level_order
    )
    binary_df <- binary_df[order(binary_df$variable), , drop = FALSE]

    if (!is.null(residual_df)) {
      residual_df$variable <- factor(
        saz_label(if (!is.null(residual_df$variable_pre))
          residual_df$variable_pre else residual_df$variable),
        levels = level_order
      )
    }

    return(list(
      fitted = binary_df,
      residual = residual_df,
      continuous_axis = FALSE,
      breaks = level_order
    ))
  }

  if (is.numeric(binary_df$variable)) {
    binary_df <- binary_df[order(binary_df$variable), , drop = FALSE]
    return(list(
      fitted = binary_df,
      residual = residual_df,
      continuous_axis = TRUE,
      breaks = as.numeric(binary_df$variable)
    ))
  }

  factor_info <- if (!is.null(model$formula_factor_info)) {
    model$formula_factor_info[[term]]
  } else {
    NULL
  }

  level_order <- if (!is.null(factor_info) &&
                     length(factor_info$levels) > 0L) {
    # Use the fitted factor metadata rather than observed ordering so the
    # reference and non-reference levels appear in their original order.
    as.character(factor_info$levels)
  } else {
    unique(as.character(binary_df$variable))
  }

  binary_df$variable <- factor(
    as.character(binary_df$variable),
    levels = level_order
  )
  binary_df <- binary_df[order(binary_df$variable), , drop = FALSE]

  if (!is.null(residual_df)) {
    residual_df$variable <- factor(
      as.character(residual_df$variable),
      levels = level_order
    )
  }

  list(
    fitted = binary_df,
    residual = residual_df,
    continuous_axis = FALSE,
    breaks = level_order
  )
}


#' Confidence-Interval Layer for Point Estimates
#'
#' On a discrete axis the interval is drawn with short caps. On a continuous
#' axis it is drawn as an uncapped vertical segment: ggplot2 expresses cap
#' width in data units and trains the x scale on the cap ends, so a fixed
#' width would stretch the axis whenever the observed range is narrow.
#'
#' @param data Data frame with `variable`, `lower` and `upper` columns.
#' @param continuous_axis Logical; whether the x axis is continuous.
#' @param color Interval colour.
#'
#' @return A ggplot2 layer.
#'
#' @keywords internal
#' @noRd
mfp2_plot_interval_layer <- function(data, continuous_axis, color) {

  .data <- ggplot2::.data
  interval_aes <- ggplot2::aes(ymin = .data$lower, ymax = .data$upper)
  if (isTRUE(continuous_axis)) {
    ggplot2::geom_linerange(data = data, interval_aes, color = color)
  } else {
    ggplot2::geom_errorbar(data = data, interval_aes, width = 0.2,
                           color = color)
  }
}


#' Attach Model Residuals to an Observed-Value Prediction Frame
#'
#' Attaches fitted-model residuals to the observed-value prediction frame
#' produced by `predict(model, terms_seq = "data")` for each requested term.
#' Those predictions are constructed from `model$x_original`, so
#' fitted-observation order is the governing invariant. Row-count agreement
#' is validated explicitly to prevent R from recycling a shorter residual
#' vector when its length happens to divide the number of rows.
#'
#' @param pred_data Data frame of observed-value predictions for one term.
#' @param resid Numeric vector of fitted-model residuals aligned with the
#'   original fitting rows.
#' @param model An `"mfp2"` model object.
#'
#' @return `pred_data` with a `residual` column appended.
#'
#' @keywords internal
#' @noRd
mfp2_plot_attach_residuals <- function(pred_data, resid, model) {
  if (is.null(model$x_original) || is.null(nrow(model$x_original))) {
    stop(
      "Cannot construct component-plus-residual plots: the fitted object ",
      "does not contain its original predictor rows.",
      call. = FALSE
    )
  }

  if (!is.atomic(resid) || !is.null(dim(resid))) {
    stop(
      "Cannot construct component-plus-residual plots: model residuals must ",
      "be a vector.",
      call. = FALSE
    )
  }

  expected_n <- nrow(model$x_original)
  if (length(resid) != expected_n) {
    stop(
      "Cannot construct component-plus-residual plots: the model contains ",
      expected_n, " fitted observations but ", length(resid), " residuals.",
      call. = FALSE
    )
  }

  observation_ids <- rownames(model$x_original)
  residual_ids <- names(resid)

  if (!is.null(observation_ids) && !is.null(residual_ids)) {
    # When identifiers are available, use them rather than assuming the
    # residual method retained fitted-data order. Duplicate, missing, or
    # different identifiers make a one-to-one alignment impossible.
    invalid_ids <- anyNA(observation_ids) || anyNA(residual_ids) ||
      anyDuplicated(observation_ids) > 0L ||
      anyDuplicated(residual_ids) > 0L ||
      !setequal(observation_ids, residual_ids)

    if (invalid_ids) {
      stop(
        "Cannot align model residuals with the fitted observations: their ",
        "row identifiers are missing, duplicated, or different.",
        call. = FALSE
      )
    }

    resid <- resid[match(observation_ids, residual_ids)]
  }

  for (term in names(pred_data)) {
    term_data <- pred_data[[term]]
    term_n <- if (is.data.frame(term_data)) nrow(term_data) else NA_integer_

    if (is.na(term_n) || term_n != expected_n) {
      term_n_label <- if (is.na(term_n)) "a non-data-frame result" else term_n
      stop(
        "Cannot attach residuals for term `", term, "`: its prediction ",
        "frame contains ", term_n_label, " but ", expected_n,
        " fitted observations were expected.",
        call. = FALSE
      )
    }

    term_resid <- resid
    term_ids <- rownames(term_data)
    default_term_ids <- as.character(seq_len(expected_n))

    if (!is.null(observation_ids) && !is.null(term_ids) &&
        !identical(term_ids, observation_ids)) {
      if (!anyNA(term_ids) && !anyDuplicated(term_ids) &&
          setequal(term_ids, observation_ids)) {
        # Some grouped prediction frames preserve source row names. If such a
        # frame has been reordered, align residuals to that frame explicitly.
        term_resid <- resid[match(term_ids, observation_ids)]
      } else if (!identical(term_ids, default_term_ids)) {
        # Default sequential row names carry no observation identity and use
        # the documented x_original order. Non-default incompatible names,
        # however, are evidence that positional attachment is unsafe.
        stop(
          "Cannot attach residuals for term `", term, "`: its prediction ",
          "row identifiers do not match the fitted observations.",
          call. = FALSE
        )
      }
    }

    # Remove residual names after alignment. The prediction frame already
    # carries the row order, and retaining unrelated names on this column can
    # obscure that the assignment is deliberately positional at this point.
    term_data$resid <- unname(term_resid)
    pred_data[[term]] <- term_data
  }

  pred_data
}

#' Internal Implementation for `plot.mfp2()` and `fracplot()`
#'
#' Shared implementation of the diagnostic-plot output built by both
#' [plot.mfp2()] and the deprecated [fracplot()] wrapper. Keeping the
#' plotting logic here allows the preferred `plot()` method to run without
#' passing through the deprecated wrapper and its deprecation warning.
#'
#' @param model An `"mfp2"` model object.
#' @param terms Character vector of term names to plot, or `NULL` for all.
#' @param partial_only Logical. If `TRUE`, plot only partial residuals
#'   without the fitted curve.
#' @param ... Additional graphical parameters forwarded to the plotting
#'   layer.
#'
#' @return A list of `ggplot` objects, one per plotted term.
#'
#' @keywords internal
#' @noRd
plot_mfp2_impl <- function(model,
                           terms = NULL,
                           partial_only = FALSE,
                           type = c("terms", "contrasts"),
                           ref = NULL,
                           terms_seq = c("data", "equidistant"),
                           alpha = 0.05,
                           show_titles = TRUE,
                           show_grid = FALSE,
                           show_knots = FALSE,
                           color_points = "#AAAAAA",
                           color_line = "red",
                           color_line_spike = "red",
                           color_fill = "#000000",
                           shape = 1,
                           size_points = 1,
                           size_points_spike = 2,
                           linetype = "solid",
                           linewidth = 1,
                           alpha_fill = 0.1,
                           terms_seq_missing = FALSE) {


  # Fail clearly if ggplot2 is unavailable at runtime.
  mfp2_require_ggplot2()
  # ggplot2 is in Suggests, so its `.data` pronoun cannot be imported.
  .data <- ggplot2::.data
  # Validate the fitted object before prediction.
  if (!inherits(model, "mfp2"))
    stop("The model entered is not an mfp2 object.", call. = FALSE)

  # Contrast references must be supplied as a named list.
  if (!is.null(ref) && !is.list(ref))
    stop("`ref` must be a list or NULL.", call. = FALSE)

  if (!is.logical(show_titles) || length(show_titles) != 1L || is.na(show_titles)) {
    stop("show_titles must be a single non-missing logical value.", call. = FALSE)
  }
  if (!is.logical(show_grid) || length(show_grid) != 1L || is.na(show_grid)) {
    stop("show_grid must be a single non-missing logical value.", call. = FALSE)
  }
  if (!is.logical(show_knots) || length(show_knots) != 1L || is.na(show_knots)) {
    stop("show_knots must be a single non-missing logical value.", call. = FALSE)
  }

  # set defaults depending on type
  type <- match.arg(type)
  if (type == "contrasts") {
    partial_only <- TRUE
    if (terms_seq_missing)
      terms_seq <- "equidistant"
  }

  terms_seq <- match.arg(terms_seq)

  # Select once before repeated prediction calls (grids, observed values,
  # or ordinal cutoffs), and let this warning identify every omitted term.
  retained_terms <- get_selected_variable_names(model)
  terms <- if (is.null(terms)) retained_terms else terms
  terms <- mfp2_select_prediction_terms(terms, retained_terms, caller = "plot()")
  if (length(terms) == 0L) return(list())

  # Multinomial fits carry a separate coefficient row per non-reference logit,
  # so each term yields one partial predictor per logit. These are shown in a
  # single faceted plot per predictor (one facet per logit) rather than the
  # single-curve layout used for scalar-response families.
  if (identical(model$family_string, "multinomial") ||
      (identical(model$family_string, "ordinal") && type == "terms")) {
    return(mfp2_plot_multinomial_impl(
      model = model,
      terms = terms,
      partial_only = partial_only,
      type = type,
      ref = ref,
      terms_seq = terms_seq,
      alpha = alpha,
      show_titles = show_titles,
      show_grid = show_grid,
      show_knots = show_knots,
      color_points = color_points,
      color_line = color_line,
      color_line_spike = color_line_spike,
      color_fill = color_fill,
      shape = shape,
      size_points = size_points,
      size_points_spike = size_points_spike,
      linetype = linetype,
      linewidth = linewidth,
      alpha_fill = alpha_fill,
      ordinal = identical(model$family_string, "ordinal")
    ))
  }

  pred <- predict(model,
                  type = type,
                  terms = terms,
                  ref = ref,
                  terms_seq = terms_seq,
                  alpha = alpha)
  # for points also need the data point predictions
  pred_data <- pred
  if (!partial_only && terms_seq != "data") {
    pred_data <- predict(model,
                         type = "terms",
                         terms = terms,
                         terms_seq = "data")
  }

  if (length(pred) == 0L) return(list())

  ylab <- if (isTRUE(partial_only) && identical(type, "terms")) {
    mfp2_plot_partial_ylabel(model)
  } else {
    "Partial Predictor"
  }

  if (!partial_only) {
    # compute residuals to plot points
    # for glm, deviance residuals are required
    # while for cox martingale residuals
    resid <- if (mfp2_family_is_ph(model$family_string)) {
      model$residuals
    } else {
      # Deviance residuals for the component-plus-residual overlay, matching
      # Stata's `fracplot`. GEE uses the same convention: residuals.mfp2()
      # computes deviance residuals for GEE from the marginal fitted mean even
      # though geepack does not expose them directly.
      stats::residuals(model, type = "deviance")
    }
    if (identical(model$family_string, "finegray") &&
        !is.null(model$mfp2_finegray_row_map) &&
        length(resid) == length(model$mfp2_finegray_row_map)) {
      row_map <- model$mfp2_finegray_row_map
      aggregated <- rowsum(
        resid,
        row_map,
        reorder = FALSE
      )
      n_original <- if (is.null(model$nobs)) max(row_map) else model$nobs
      resid_original <- rep(NA_real_, n_original)
      resid_original[unique(row_map)] <- as.numeric(aggregated)
      resid <- resid_original
    }
    # Prediction frames and residuals must describe the same fitted rows.
    # The helper checks counts and uses observation names for alignment when
    # both the stored predictors and residual vector provide them.
    pred_data <- mfp2_plot_attach_residuals(pred_data, resid, model)

    # y label for the plot
    ylab <- "Partial Predictor + residuals"
  }

  # Preallocate the list for plots
  plots <- setNames(vector("list", length(names(pred))), names(pred))

  # in the calls to ggplot2::aes use the .data pronoun to avoid notes
  # generated by R CMD CHECK about missing bindings of global variables
  for (v in names(pred)) {
    df <- pred[[v]]
    spline_spec <- spline_specs_from_fit(model)[[v]]
    # Check if variable was assessed by the spike-at-zero algorithm.
    # Use stored spike metadata rather than catzero_list: for positive-part-only
    # spike terms, the binary indicator is intentionally suppressed, but the
    # variable is still a spike-at-zero covariate and must be plotted as a
    # positive-value function.
    is_spike <- FALSE
    if (!is.null(model$spike) && v %in% names(model$spike)) {
      is_spike <- isTRUE(model$spike[[v]])
    } else if (!is.null(model$fp_terms) &&
               v %in% rownames(model$fp_terms) &&
               "spike" %in% colnames(model$fp_terms)) {
      is_spike <- isTRUE(model$fp_terms[v, "spike"])
    }
    if (!is.null(spline_spec)) is_spike <- isTRUE(spline_spec$spike)

    spike_dec_v <- saz_decision_codes[["continuous_only"]]
    if (is_spike &&
        !is.null(model$spike_dec) &&
        v %in% names(model$spike_dec) &&
        !is.na(model$spike_dec[[v]])) {
      spike_dec_v <- as.integer(model$spike_dec[[v]])
    }

    is_acd <- !is.null(model$fp_terms) &&
      v %in% rownames(model$fp_terms) &&
      "acd" %in% colnames(model$fp_terms) &&
      isTRUE(model$fp_terms[v, "acd"])

    # zero = TRUE defines the uncentered continuous basis only on x > 0 and
    # assigns zero to that basis at x = 0. Ordinary centering may subsequently
    # move the zero-row design value away from zero. This is distinct from
    # catzero/spike modelling, which can include a separately estimated zero
    # indicator, but every zero-handled continuous curve must avoid drawing an
    # interpolating segment through the exact-zero point.
    has_zero_indicator <- !is.null(model$catzero) &&
      v %in% names(model$catzero) &&
      isTRUE(model$catzero[[v]])
    if (!is.null(spline_spec)) {
      has_zero_indicator <- isTRUE(spline_spec$indicator) &&
        tail(model$formula_term_to_columns[[v]], 1L) %in% model$term_to_columns[[v]]
    }

    is_zero_handled <- (!is.null(model$zero) &&
      v %in% names(model$zero) &&
      isTRUE(model$zero[[v]])) || is_spike || has_zero_indicator

    is_binary <- (!is.null(spline_spec) &&
                    identical(spline_selected_df_from_fit(model)[[v]], 0L)) ||
      (is_spike &&
                    spike_dec_v == saz_decision_codes[["binary_only"]]) ||
      mfp2_plot_term_is_binary(model, v)

    # A formula factor is discrete even when it has more than two levels.
    # Treat it like a binary effect for plotting purposes: predict only at the
    # fitted levels and display estimates with confidence intervals, rather
    # than drawing a continuous curve between category labels.
    is_factor <- mfp2_plot_term_is_factor(model, v)
    is_discrete <- is_binary || is_factor

    binary_plot_data <- NULL
    if (is_discrete) {
      binary_df <- mfp2_plot_binary_prediction(
        model = model,
        term = v,
        type = type,
        ref = ref,
        alpha = alpha
      )

      if (!is.null(binary_df)) {
        binary_plot_data <- mfp2_plot_prepare_binary_data(
          model = model,
          term = v,
          df = binary_df,
          residual_df = if (!partial_only) pred_data[[v]] else NULL
        )
        df <- binary_plot_data$fitted
        if (!partial_only) {
          pred_data[[v]] <- binary_plot_data$residual
        }
      }
    }

    power_label <- paste0(model$fp_powers[[v]], collapse = ", ")
    continuous_label <- if (is_acd) {
      sprintf("ACD FP(%s)", power_label)
    } else if (!is.null(spline_spec)) {
      spline_plot_form(spline_spec, spline_selected_df_from_fit(model)[[v]])
    } else {
      sprintf("FP(%s)", power_label)
    }
    continuous_label <- mark_fixed_power_labels(continuous_label, v, model)

    # Title with FP/ACD powers and explicit spike-at-zero representation.
    # The internal spike_dec code is not exposed in the plot title.
    # Factor variables get "Categorical" instead of a misleading FP label.
    plot_title <- if (is_factor) {
      "Categorical"
    } else if (is_spike) {
      saz_decision_label(
        spike_dec_v,
        style = "plot_title",
        continuous_label = continuous_label
      )
    } else if (is_zero_handled && has_zero_indicator) {
      if (!is.null(spline_spec)) paste0(continuous_label, " + zero indicator") else
        paste0(continuous_label, " (x > 0) + zero indicator")
    } else if (is_zero_handled) {
      paste0(continuous_label, " (positive part; no zero indicator)")
    } else {
      continuous_label
    }

    p <- ggplot2::ggplot(data = df, ggplot2::aes(x = .data$variable, y = .data$value)) +
      ggplot2::xlab(v) + ggplot2::ylab(ylab) +
      ggplot2::theme_bw()
    if (!show_grid) {
      p <- p + ggplot2::theme(panel.grid = ggplot2::element_blank())
    }

    if (show_titles) {
      p <- p + ggplot2::ggtitle(plot_title)
    }
    # Knot lines go beneath the points and the fitted curve.
    if (show_knots) p <- mfp2_plot_add_knots(p, model, v)

    # Layer order: confidence band, then residual points, then the fitted
    # line or estimates, so an opaque band hides neither points nor curve.
    add_residual_points <- function(p) {
      if (partial_only) return(p)
      p + ggplot2::geom_point(data = pred_data[[v]],
                              ggplot2::aes(y = .data$value + .data$resid),
                              color = color_points,
                              size = size_points,
                              shape = shape)
    }

    # A zero-handled positive-value FP/ACD curve must not extend through x = 0.
    # Binary-only SAZ terms were handled by the discrete branch above. All
    # remaining zero-handled terms have a continuous positive component; only
    # catzero or spike models use the special zero-component styling.
    if (is_discrete && !is.null(binary_plot_data)) {
      # Discrete terms (binary variables and formula factors of any size) use
      # one estimate and confidence interval per fitted level. Do not imply
      # values between unordered/ordered factor levels with a continuous line.
      bin_df <- binary_plot_data$fitted

      p <- add_residual_points(p)
      p <- p + ggplot2::geom_point(
        data = bin_df,
        ggplot2::aes(x = .data$variable, y = .data$value),
        color = color_line,
        size = size_points_spike
      ) +
        mfp2_plot_interval_layer(
          data = bin_df,
          continuous_axis = isTRUE(binary_plot_data$continuous_axis),
          color = color_line
        )

      if (isTRUE(binary_plot_data$continuous_axis)) {
        p <- p + ggplot2::scale_x_continuous(
          breaks = binary_plot_data$breaks,
          labels = format(binary_plot_data$breaks, trim = TRUE),
          minor_breaks = NULL
        )
      } else {
        p <- p + ggplot2::scale_x_discrete(
          breaks = binary_plot_data$breaks,
          limits = binary_plot_data$breaks
        )
      }

    } else if (is_zero_handled) {
      # The continuous transformation is defined only for x > 0. At x = 0,
      # zero-only handling shows the endpoint from the same centered continuous
      # term with ordinary styling; catzero and spike models retain
      # zero-component styling.
      pos_df <- df[df$variable > 0, , drop = FALSE]
      pos_df <- pos_df[order(pos_df$variable), , drop = FALSE]
      zero_df <- df[df$variable == 0, , drop = FALSE]
      if (nrow(zero_df) > 1L) {
        zero_df <- zero_df[1L, , drop = FALSE]
      }

      p <- p + ggplot2::geom_ribbon(data = pos_df,
                                    ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                                    alpha = alpha_fill, fill = color_fill)
      p <- add_residual_points(p)
      p <- p + ggplot2::geom_line(data = pos_df,
                                  ggplot2::aes(x = .data$variable, y = .data$value),
                                  linewidth = linewidth,
                                  linetype = linetype,
                                  color = color_line)

      if (nrow(zero_df) > 0) {
        zero_color <- if (is_spike || has_zero_indicator) {
          color_line_spike
        } else {
          color_line
        }

        p <- p + ggplot2::geom_point(data = zero_df,
                                     ggplot2::aes(y = .data$value),
                                     color = zero_color,
                                     size = size_points_spike) +
          mfp2_plot_interval_layer(data = zero_df,
                                   continuous_axis = TRUE,
                                   color = zero_color)
      }

    } else {
      # Regular continuous plot (non-spike variable)
      p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                                    alpha = alpha_fill, fill = color_fill)
      p <- add_residual_points(p)
      p <- p + ggplot2::geom_line(linewidth = linewidth,
                                  linetype = linetype,
                                  color = color_line)
    }

    # Add residual points if needed
    # if (!partial_only) {
    #   p <- p + ggplot2::geom_point(data = pred_data[[v]],
    #                                ggplot2::aes(y = .data$value + .data$resid),
    #                                color = color_points,
    #                                size = size_points,
    #                                shape = shape)
    # }
    plots[[v]] <- p
  }

  plots
}

#' Faceted Partial-Predictor Plots for Categorical `mfp2` Models
#'
#' A baseline-category multinomial model shares the fractional-polynomial powers
#' across logits but estimates a separate coefficient for each non-reference
#' logit, so every predictor has one partial predictor per logit. Ordinal
#' models have a separate intercept for every cumulative-response cutoff.
#' This helper draws a single \pkg{ggplot2} object per predictor, faceted by
#' logit or cutoff.
#'
#' Component-plus-residual plots use a deviance residual for each logit or
#' ordinal cutoff. Each ordinal facet includes its fitted cutoff intercept,
#' the corresponding term coefficient covariance, and the matching residual.
#'
#' @param model,terms,partial_only,type,ref,terms_seq,alpha,show_titles,show_grid Plot
#'   inputs forwarded from [plot.mfp2()] with the same meaning.
#' @param ordinal Logical; facet by ordinal cutoff instead of multinomial logit.
#' @param color_points,color_line,color_line_spike,color_fill,shape,size_points,size_points_spike,linetype,linewidth,alpha_fill
#'   Styling controls forwarded from [plot.mfp2()].
#'
#' @return A named list of \pkg{ggplot2} objects, one per plotted term.
#'
#' @keywords internal
#' @noRd
mfp2_plot_multinomial_impl <- function(model,
                                       terms,
                                       partial_only,
                                       type,
                                       ref,
                                       terms_seq,
                                       alpha,
                                       show_titles,
                                       show_grid,
                                       show_knots = FALSE,
                                       color_points,
                                       color_line,
                                       color_line_spike,
                                       color_fill,
                                       shape,
                                       size_points,
                                       size_points_spike,
                                       linetype,
                                       linewidth,
                                       alpha_fill,
                                       ordinal = FALSE) {
  # Fail clearly if ggplot2 is unavailable at runtime.
  mfp2_require_ggplot2()
  # ggplot2 is in Suggests, so its `.data` pronoun cannot be imported.
  .data <- ggplot2::.data
  cutoff_ids <- if (ordinal) seq_along(model$mfp2_ordinal_intercepts) else NULL
  predict_facets <- function(sequence) {
    if (!ordinal) {
      return(predict(model, type = type, terms = terms, ref = ref,
                     terms_seq = sequence, alpha = alpha))
    }
    per_cutoff <- lapply(cutoff_ids, function(j) {
      predict(model, type = "terms", terms = terms, terms_seq = sequence,
              alpha = alpha, ordinal_cutoff = j)
    })
    if (length(per_cutoff[[1L]]) == 0L) return(list())
    lapply(names(per_cutoff[[1L]]), function(term) {
      do.call(rbind, lapply(seq_along(cutoff_ids), function(j) {
        df <- per_cutoff[[j]][[term]]
        df$logit <- as.character(j)
        df
      }))
    }) |> stats::setNames(names(per_cutoff[[1L]]))
  }
  pred <- predict_facets(terms_seq)
  if (length(pred) == 0L) return(list())

  ylab <- if (!partial_only) {
    "Partial Predictor + residuals"
  } else if (identical(type, "terms")) {
    mfp2_plot_partial_ylabel(model)
  } else {
    "Partial Predictor"
  }

  # Facet strips read "<non-reference class> vs <reference class>".
  if (ordinal) {
    logit_levels <- as.character(cutoff_ids)
    levels <- model$mfp2_ordinal_levels
    facet_labels <- stats::setNames(vapply(cutoff_ids, function(j) {
      paste0(paste(levels[seq.int(j + 1L, length(levels))], collapse = "/"),
             " vs ", paste(levels[seq_len(j)], collapse = "/"))
    }, character(1L)), logit_levels)
  } else {
    reference <- model$reference_class
    logit_levels <- rownames(model$mfp2_coefficient_matrix)
    facet_labels <- stats::setNames(
      paste0(logit_levels, " vs ", reference), logit_levels
    )
  }

  # Component-plus-residual overlays need data-scale per-logit predictions and
  # the per-logit deviance residuals. Both are ordered by fitted observation.
  resid_matrix <- NULL
  pred_data <- NULL
  if (!partial_only) {
    pred_data <- if (terms_seq == "data") {
      pred
    } else {
      predict_facets("data")
    }
    resid_matrix <- if (ordinal) {
      values <- lapply(cutoff_ids, function(j) {
        stats::residuals(model, type = "deviance", kint = j)
      })
      if (any(lengths(values) != model$nobs)) {
        stop("Ordinal cutoff residuals do not align with fitted observations.",
             call. = FALSE)
      }
      matrix(unlist(values, use.names = FALSE), ncol = length(cutoff_ids),
             dimnames = list(NULL, logit_levels))
    } else {
      stats::residuals(model, type = "deviance")
    }
  }

  plots <- stats::setNames(vector("list", length(names(pred))), names(pred))

  for (v in names(pred)) {
    df <- pred[[v]]
    df$logit <- factor(df$logit, levels = logit_levels)
    spline_spec <- spline_specs_from_fit(model)[[v]]

    is_spike <- FALSE
    if (!is.null(model$spike) && v %in% names(model$spike)) {
      is_spike <- isTRUE(model$spike[[v]])
    } else if (!is.null(model$fp_terms) &&
               v %in% rownames(model$fp_terms) &&
               "spike" %in% colnames(model$fp_terms)) {
      is_spike <- isTRUE(model$fp_terms[v, "spike"])
    }
    if (!is.null(spline_spec)) is_spike <- isTRUE(spline_spec$spike)
    spike_dec_v <- if (is_spike && !is.null(model$spike_dec) &&
                       v %in% names(model$spike_dec) &&
                       !is.na(model$spike_dec[[v]])) {
      as.integer(model$spike_dec[[v]])
    } else {
      saz_decision_codes[["continuous_only"]]
    }
    is_binary_only <- (!is.null(spline_spec) &&
                        identical(spline_selected_df_from_fit(model)[[v]], 0L)) ||
      (is_spike && spike_dec_v == saz_decision_codes[["binary_only"]])
    is_factor <- mfp2_plot_term_is_factor(model, v)
    is_discrete <- is_binary_only || is_factor ||
      mfp2_plot_term_is_binary(model, v)
    has_zero_indicator <- !is.null(model$catzero) &&
      isTRUE(model$catzero[[v]])
    if (!is.null(spline_spec)) {
      has_zero_indicator <- isTRUE(spline_spec$indicator) &&
        tail(model$formula_term_to_columns[[v]], 1L) %in% model$term_to_columns[[v]]
    }
    is_zero_handled <- (!is.null(model$zero) &&
      isTRUE(model$zero[[v]])) || is_spike || has_zero_indicator
    is_acd <- !is.null(model$fp_terms) &&
      v %in% rownames(model$fp_terms) &&
      "acd" %in% colnames(model$fp_terms) &&
      isTRUE(model$fp_terms[v, "acd"])

    power_label <- paste0(model$fp_powers[[v]], collapse = ", ")
    continuous_label <- if (is_acd) {
      sprintf("ACD FP(%s)", power_label)
    } else if (!is.null(spline_spec)) {
      spline_plot_form(spline_spec, spline_selected_df_from_fit(model)[[v]])
    } else {
      sprintf("FP(%s)", power_label)
    }
    continuous_label <- mark_fixed_power_labels(continuous_label, v, model)
    plot_title <- if (is_factor) {
      "Categorical"
    } else if (is_spike) {
      saz_decision_label(spike_dec_v, style = "plot_title",
                         continuous_label = continuous_label)
    } else if (is_zero_handled && has_zero_indicator) {
      if (!is.null(spline_spec)) paste0(continuous_label, " + zero indicator") else
        paste0(continuous_label, " (x > 0) + zero indicator")
    } else if (is_zero_handled) {
      paste0(continuous_label, " (positive part; no zero indicator)")
    } else {
      continuous_label
    }

    # A binary-only spike is predicted on the internal indicator scale:
    # 1 means x = 0 and 0 means x > 0. Keep the original-scale labels in
    # every facet and in the observed residual layer.
    if (is_binary_only) {
      zero_label <- paste0(v, " = 0")
      positive_label <- paste0(v, " > 0")
      spike_levels <- c(zero_label, positive_label)
      label_spike <- function(indicator) {
        factor(ifelse(indicator == 1, zero_label, positive_label),
               levels = spike_levels)
      }
      df$variable <- label_spike(
        if (!is.null(df$variable_pre)) df$variable_pre else df$variable
      )
    } else if (is_factor) {
      factor_levels <- model$formula_factor_info[[v]]$levels
      df$variable <- factor(as.character(df$variable), levels = factor_levels)
    }

    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$variable, y = .data$value)) +
      ggplot2::xlab(v) + ggplot2::ylab(ylab) +
      ggplot2::theme_bw() +
      ggplot2::facet_wrap(
        ggplot2::vars(.data$logit), nrow = 1L,
        labeller = ggplot2::as_labeller(facet_labels)
      )
    if (!show_grid) {
      p <- p + ggplot2::theme(panel.grid = ggplot2::element_blank())
    }
    if (show_titles) {
      p <- p + ggplot2::ggtitle(plot_title)
    }
    # Knot lines go beneath the points and the fitted curve.
    if (show_knots) p <- mfp2_plot_add_knots(p, model, v)

    # Layer order: confidence band, then residual points, then the fitted
    # line or estimates, so an opaque band hides neither points nor curve.
    resid_df <- NULL
    if (!partial_only && !is.null(resid_matrix)) {
      resid_df <- do.call(rbind, lapply(logit_levels, function(q) {
        pd <- pred_data[[v]]
        pd <- pd[as.character(pd$logit) == q, , drop = FALSE]
        if (nrow(pd) != nrow(resid_matrix)) {
          stop("Cutoff predictions and residuals have different row counts.",
               call. = FALSE)
        }
        if (is_binary_only) {
          pd$variable <- label_spike(
            if (!is.null(pd$variable_pre)) pd$variable_pre else pd$variable
          )
        }
        if (is_factor) {
          pd$variable <- factor(as.character(pd$variable),
                                levels = factor_levels)
        }
        pd$resid <- as.numeric(resid_matrix[, q])
        pd$logit <- factor(q, levels = logit_levels)
        pd
      }))
    }
    add_residual_points <- function(p) {
      if (is.null(resid_df)) return(p)
      p + ggplot2::geom_point(
        data = resid_df,
        ggplot2::aes(y = .data$value + .data$resid),
        color = color_points, size = size_points, shape = shape
      )
    }

    if (is_discrete) {
      # One estimate and interval per fitted level; no interpolating line.
      level_df <- df[!duplicated(df[c("variable", "logit")]), , drop = FALSE]
      if (is_binary_only) {
        level_df$variable <- factor(as.character(level_df$variable),
                                    levels = spike_levels)
      }
      p <- add_residual_points(p)
      p <- p + ggplot2::geom_point(
        data = level_df,
        ggplot2::aes(x = .data$variable, y = .data$value),
        color = color_line, size = size_points_spike
      ) +
        mfp2_plot_interval_layer(
          data = level_df,
          continuous_axis = is.numeric(level_df$variable),
          color = color_line
        )
      if (is_binary_only) {
        p <- p + ggplot2::scale_x_discrete(breaks = spike_levels,
                                           limits = spike_levels)
      } else if (is_factor) {
        p <- p + ggplot2::scale_x_discrete(breaks = factor_levels,
                                           limits = factor_levels)
      }
    } else if (is_zero_handled) {
      # The continuous basis is defined for x > 0. Its value at exactly zero
      # is a separate endpoint, potentially with an estimated zero indicator.
      pos_df <- df[df$variable > 0, , drop = FALSE]
      pos_df <- pos_df[order(pos_df$logit, pos_df$variable), , drop = FALSE]
      zero_df <- df[df$variable == 0, , drop = FALSE]
      zero_df <- zero_df[!duplicated(zero_df$logit), , drop = FALSE]
      p <- p + ggplot2::geom_ribbon(
        data = pos_df,
        ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
        alpha = alpha_fill, fill = color_fill
      )
      p <- add_residual_points(p)
      p <- p + ggplot2::geom_line(
        data = pos_df, linewidth = linewidth, linetype = linetype,
        color = color_line
      )
      if (nrow(zero_df) > 0L) {
        zero_color <- if (is_spike || has_zero_indicator) {
          color_line_spike
        } else {
          color_line
        }
        p <- p + ggplot2::geom_point(
          data = zero_df, color = zero_color, size = size_points_spike
        ) + mfp2_plot_interval_layer(
          data = zero_df, continuous_axis = TRUE, color = zero_color
        )
      }
    } else {
      ord <- order(df$logit, df$variable)
      df_line <- df[ord, , drop = FALSE]
      p <- p + ggplot2::geom_ribbon(
        data = df_line,
        ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
        alpha = alpha_fill, fill = color_fill
      )
      p <- add_residual_points(p)
      p <- p + ggplot2::geom_line(
        data = df_line, linewidth = linewidth, linetype = linetype,
        color = color_line
      )
    }

    plots[[v]] <- p
  }

  plots
}

#' Deprecated Fractional-Polynomial Plotting Function
#'
#' `fracplot()` is retained temporarily for compatibility with code written
#' for earlier versions of `mfp2`. Use [plot.mfp2()] or `plot()` instead.
#'
#' The function forwards its arguments to [plot.mfp2()] and returns the same
#' plot objects, except that its own defaults for `color_line` and
#' `color_line_spike` are `"red"`, whereas [plot.mfp2()] uses `"black"`.
#' The sections referred to in the argument
#' descriptions, such as **Choosing terms**, are on the help page of
#' [plot.mfp2()].
#'
#' @inheritParams plot.mfp2
#' @param model A fitted object of class `"mfp2"`.
#'
#' @return
#' A `ggplot2` object for one plotted term, or a named list for two or more
#' plotted terms. An empty list is returned when there are no plots. This is
#' identical to [plot.mfp2()] called with the same arguments (including colours).
#'
#' @seealso [plot.mfp2()]
#'
#' @examples
#' data("prostate")
#'
#' fit <- mfp2(
#'   lpsa ~ fp(age) + fp(cavol) + fp(weight) + svi,
#'   data = prostate,
#'   verbose = FALSE
#' )
#'
#' # Plotting requires ggplot2.
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   # Recommended interface
#'   plots <- plot(fit, terms = "cavol")
#'   print(plots)
#' }
#'
#' \donttest{
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   # Deprecated compatibility interface
#'   old_plots <- fracplot(fit, terms = "cavol")
#' }
#' }
#'
#' @export
fracplot <- function(model,
                     terms = NULL,
                     partial_only = FALSE,
                     type = c("terms", "contrasts"),
                     ref = NULL,
                     terms_seq = c("data", "equidistant"),
                     alpha = 0.05,
                     show_titles = TRUE,
                     show_grid = FALSE,
                     color_points = "#AAAAAA",
                     color_line = "red",
                     color_line_spike = "red",
                     color_fill = "#000000",
                     shape = 16,
                     size_points = 1,
                     size_points_spike = 2,
                     linetype = "solid",
                     linewidth = 1,
                     alpha_fill = 0.1) {
  # Fail clearly, before any other work, if ggplot2 is unavailable.
  mfp2_require_ggplot2()
  terms_seq_missing <- missing(terms_seq)

  .Deprecated(
    new = "plot",
    package = "mfp2",
    old = "fracplot",
    msg = paste0(
      "`fracplot()` is deprecated and will be removed in a future version ",
      "of mfp2. Use `plot()` with a fitted `mfp2` object instead, for example ",
      "`plot(fit)`."
    )
  )

  plot_args <- list(
    x = model,
    terms = terms,
    partial_only = partial_only,
    type = type,
    ref = ref,
    alpha = alpha,
    show_titles = show_titles,
    show_grid = show_grid,
    color_points = color_points,
    color_line = color_line,
    color_line_spike = color_line_spike,
    color_fill = color_fill,
    shape = shape,
    size_points = size_points,
    size_points_spike = size_points_spike,
    linetype = linetype,
    linewidth = linewidth,
    alpha_fill = alpha_fill
  )

  # Preserve plot.mfp2()'s type-dependent default when terms_seq was omitted.
  if (!terms_seq_missing) {
    plot_args$terms_seq <- terms_seq
  }

  do.call(plot.mfp2, plot_args)
}
