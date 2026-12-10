# -----------------------------------------------------------------------------
# Standard model methods for "mfp2" and "mfpi" objects --------------------------
# -----------------------------------------------------------------------------
#
# "mfp2" objects inherit from the class of the final fitted model (for example
# "glm" or "coxph"). The methods below cover generics whose inherited methods
# would either re-evaluate the internal fitting call, which refers to mfp2's
# transformed design, or treat the selected FP functions as if their powers
# were fixed in advance.
#
# "mfpi" objects are collections of term-specific model comparisons. Generics
# that require one fitted model either return a list with one element per
# interaction variable (for example confint()) or stop with an informative
# message that points to the method that answers the question.

# mfp2 ------------------------------------------------------------------------

#' Number of FP Powers Estimated in an `mfp2` Model
#'
#' Counts the FP powers estimated by the function selection procedure in the
#' final model. A selected FP function of degree \eqn{m} has \eqn{m} estimated
#' powers. A linear function counts zero powers, unless the FP search was
#' carried out and linearity was selected, in which case the power 1 counts as
#' estimated, as in the df convention of `df_final`. Fixed powers, spline terms,
#' and binary-only spike-at-zero terms estimate no powers.
#'
#' @param object An `"mfp2"` object.
#'
#' @return A non-negative integer.
#'
#' @keywords internal
#' @noRd
mfp2_estimated_power_df <- function(object) {
  fp_terms <- object$fp_terms
  if (!is.data.frame(fp_terms) || nrow(fp_terms) == 0L) return(0L)
  power_cols <- grep("^power[0-9]+$", names(fp_terms), value = TRUE)
  if (length(power_cols) == 0L) return(0L)

  col_or <- function(name, default) {
    if (name %in% names(fp_terms)) fp_terms[[name]] else rep(default, nrow(fp_terms))
  }
  selected <- as.logical(col_or("selected", TRUE))
  fixed <- as.logical(col_or("fixed_powers", FALSE))
  searched <- as.logical(col_or("searched_fp", FALSE))
  spike_dec <- suppressWarnings(as.integer(col_or("spike_dec", NA_integer_)))

  total <- 0L
  for (i in seq_len(nrow(fp_terms))) {
    if (!isTRUE(selected[i]) || isTRUE(fixed[i])) next
    if (isTRUE(spike_dec[i] == saz_decision_codes[["binary_only"]])) next
    p <- suppressWarnings(as.numeric(unlist(fp_terms[i, power_cols])))
    p <- p[!is.na(p)]
    m <- length(p)
    if (m == 0L) next
    if (m == 1L && p == 1 && !isTRUE(searched[i])) next
    total <- total + m
  }
  as.integer(total)
}

#' @rdname mfp2-methods
#' @section Log-likelihood, AIC and BIC:
#' Log-likelihood of the final model. The `df`
#' attribute adds the number of estimated FP powers to the number of
#' estimated model parameters, following the FP convention used in variable
#' and function selection (an FP function of degree \eqn{m} has \eqn{2m}
#' df). [AIC()] and [BIC()] therefore penalise the estimated powers. The
#' value remains conditional on the selected model.
#' @examples
#' data("prostate", package = "mfp2")
#' fit <- mfp2(lpsa ~ fp(cavol) + fp(weight) + svi, data = prostate,
#'             verbose = FALSE)
#'
#' # Residual standard deviation of the final model.
#' sigma(fit)
#'
#' # The df of the log-likelihood include the estimated FP powers,
#' # so AIC() and BIC() penalise them.
#' logLik(fit)
#' AIC(fit)
#' BIC(fit)
#'
#' # update() repeats the complete MFP procedure with modified arguments.
#' fit_aic <- update(fit, criterion = "aic")
#' fit_more <- update(fit, . ~ . + fp(age))
#' get_selected_variable_names(fit_more)
#' @export
logLik.mfp2 <- function(object, ...) {
  ll <- NextMethod()
  if (!inherits(ll, "logLik")) return(ll)
  attr(ll, "df") <- attr(ll, "df") + mfp2_estimated_power_df(object)
  ll
}

#' @rdname mfp2-methods
#' @section Updating a model:
#' Returns the call to [mfp2()], so that [update()]
#' repeats the complete MFP procedure, including variable and function
#' selection.
#' @export
getCall.mfp2 <- function(x, ...) {
  if (!is.null(x$call_mfp)) x$call_mfp else NextMethod()
}

#' @rdname mfp2-methods
#' @param formula. For the formula interface, changes to the model formula
#'   supplied to [mfp2()], as in [stats::update.formula()].
#' @param evaluate If `TRUE` (default), the updated call is evaluated;
#'   otherwise it is returned.
#' @export
update.mfp2 <- function(object, formula., ..., evaluate = TRUE) {
  call <- getCall(object)
  if (is.null(call)) {
    stop("! The \"mfp2\" object does not contain its call.", call. = FALSE)
  }
  extras <- match.call(expand.dots = FALSE)$...
  if (!missing(formula.)) {
    if (!isTRUE(object$formula_interface)) {
      stop(
        "! `formula.` can only be used with models fitted by the formula ",
        "interface of `mfp2()`.",
        call. = FALSE
      )
    }
    nms <- names(call)
    pos <- if ("formula" %in% nms) "formula" else {
      unnamed <- which(is.null(nms) | nms == "")
      unnamed[unnamed > 1L][1L]
    }
    old <- stats::as.formula(eval(call[[pos]], parent.frame()))
    call[[pos]] <- stats::update.formula(old, formula.)
  }
  if (length(extras) > 0L) {
    existing <- !is.na(match(names(extras), names(call)))
    for (a in names(extras)[existing]) call[[a]] <- extras[[a]]
    if (any(!existing)) {
      call <- c(as.list(call), extras[!existing])
      call <- as.call(call)
    }
  }
  if (evaluate) eval(call, parent.frame()) else call
}

mfp2_selection_error <- function(generic) {
  stop(
    sprintf(
      paste0(
        "! `%s()` is not available for \"mfp2\" objects.\n",
        "i The final model's variables and FP functions were selected from ",
        "the data, and `%s()` would test the individual FP basis terms as if ",
        "their powers had been fixed in advance.\n",
        "i The tests used in variable and function selection are reported by ",
        "`summary()`; use `update()` to repeat the whole MFP procedure with ",
        "different settings."
      ),
      generic, generic
    ),
    call. = FALSE
  )
}

#' @rdname mfp2-methods
#' @export
anova.mfp2 <- function(object, ...) mfp2_selection_error("anova")

#' @rdname mfp2-methods
#' @param scope Not used.
#' @export
drop1.mfp2 <- function(object, scope, ...) mfp2_selection_error("drop1")

#' @rdname mfp2-methods
#' @export
add1.mfp2 <- function(object, scope, ...) mfp2_selection_error("add1")

# mfpi ------------------------------------------------------------------------

#' @rdname mfpi-methods
#' @section Confidence intervals:
#' Wald confidence intervals for the coefficients of
#' the term-specific interaction models, computed from [coef.mfpi()] and
#' [vcov.mfpi()] with the same `term` and `model` arguments. Returns a matrix
#' for one interaction model and a named list of matrices for several. The
#' intervals are conditional on the selected FP powers and adjustment model.
#' Individual FP coefficients are rarely of direct interest; use
#' [predict.mfpi()] with `se.fit = TRUE`, or [plot.mfpi()], for confidence
#' intervals of the fitted functions and of the differences between groups.
#' @param parm Optional coefficient names or positions. Only used when a single
#'   interaction model is requested.
#' @param level The confidence level. Default `0.95`.
#' @examples
#' data("prostate", package = "mfp2")
#' prostate$svi <- factor(prostate$svi, labels = c("no", "yes"))
#' fit <- mfpi(
#'   lpsa ~ svi + fp(cavol) + fp(age) + fp(weight),
#'   data = prostate,
#'   group_var = "svi",
#'   interaction_vars = c("cavol", "age"),
#'   p_adjust_method = "holm",
#'   verbose = FALSE
#' )
#'
#' # Interaction tests as an "anova" table.
#' anova(fit)
#'
#' # Coefficients and Wald intervals of each interaction model.
#' confint(fit, model = "all")
#' confint(fit, term = "cavol", model = "all", level = 0.9)
#'
#' # Fitted functions and group differences with confidence intervals.
#' pred <- predict(fit, terms = "cavol", model = "all", type = "difference",
#'                 newdata = data.frame(cavol = c(1, 5, 20)))
#' pred
#'
#' # Repeat the MFPI procedure with modified arguments.
#' fit_aic <- update(fit, criterion = "aic")
#' anova(fit_aic)
#'
#' # Generics that require a single fitted model give an informative error.
#' try(AIC(fit))
#'
#' \donttest{
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("patchwork", quietly = TRUE)) {
#'   plot(fit, terms = "cavol")
#' }
#' }
#' @export
confint.mfpi <- function(object, parm, level = 0.95, term = NULL,
                         model = c("best", "all"), ...) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  }
  model <- match.arg(model)
  beta <- coef(object, term = term, model = model, ...)
  V <- vcov(object, term = term, model = model, ...)

  a <- (1 - level) / 2
  probs <- c(a, 1 - a)
  pct <- paste(format(100 * probs, trim = TRUE, scientific = FALSE, digits = 3), "%")

  one <- function(b, v) {
    b <- unclass(b)
    nm <- names(b)
    se <- sqrt(diag(as.matrix(v)))
    ci <- as.numeric(b) + outer(as.numeric(se), stats::qnorm(probs))
    dimnames(ci) <- list(nm, pct)
    ci
  }

  if (inherits(beta, "mfpi_coef_list")) {
    if (!missing(parm)) {
      stop(
        "! `parm` can only be used when one interaction model is requested.\n",
        "i Use `term` to choose the interaction model.",
        call. = FALSE
      )
    }
    out <- Map(one, beta, V)
    names(out) <- names(beta)
    return(out)
  }

  ci <- one(beta, V)
  if (!missing(parm)) {
    if (is.character(parm)) {
      unknown <- setdiff(parm, rownames(ci))
      if (length(unknown) > 0L) {
        stop(
          "! Unknown parameter name(s) in `parm`: ",
          paste(unknown, collapse = ", "), ".",
          call. = FALSE
        )
      }
    }
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @rdname mfpi-methods
#' @section Interaction tests:
#' The interaction tests (Step 2 of the printed
#' output) as an `"anova"` table, with one row per evaluated interaction
#' variable: the deviance of the interaction model, the deviance difference
#' from the model without interaction, its df, the information-criterion
#' difference when `criterion` is `"aic"` or `"bic"`, the p value, and the
#' adjusted p value when `p_adjust_method` is used. Row names give the
#' variable and its interaction form; the heading lists the selected
#' interactions.
#' @export
anova.mfpi <- function(object, ...) {
  if (...length() > 0L) {
    stop(
      "! `anova()` for \"mfpi\" objects takes a single fitted object.\n",
      "i Each interaction is compared with the model without it within one ",
      "`mfpi()` fit.",
      call. = FALSE
    )
  }
  m <- object$all_model_metrics
  if (!is.data.frame(m) || nrow(m) == 0L) {
    stop("! No interaction tests are stored in this object.", call. = FALSE)
  }
  selected_vars <- if (is.data.frame(object$best_model_metrics)) {
    object$best_model_metrics$variable
  } else {
    character(0)
  }
  out <- data.frame(
    Deviance = as.numeric(m$deviance_int),
    `Dev. diff` = as.numeric(m$deviance_diff),
    Df = as.integer(m$df_int),
    check.names = FALSE,
    row.names = paste0(m$variable, " (", toupper(as.character(m$type)), ")")
  )
  criterion <- if (is.null(object$criterion)) "pvalue" else object$criterion
  if (identical(criterion, "aic")) {
    out$`AIC diff` <- as.numeric(m$AIC_main_minus_int)
  } else if (identical(criterion, "bic")) {
    out$`BIC diff` <- as.numeric(m$BIC_main_minus_int)
  }
  out$`P value` <- as.numeric(m$pvalue)
  if ("p_adjusted" %in% names(m)) {
    out$`Adj. P` <- as.numeric(m$p_adjusted)
  }

  heading <- c(
    "Interaction tests for MFPI models\n",
    paste0(
      "Group variable: ", object$group_var,
      "   flex: ", object$flex,
      "   criterion: ", switch(criterion, pvalue = "p-value",
                               aic = "AIC", bic = "BIC", criterion),
      if (identical(criterion, "pvalue") &&
          !is.null(object$p_adjust_method) &&
          !identical(object$p_adjust_method, "none")) {
        paste0("   p-value adjustment: ", object$p_adjust_method)
      } else "",
      "\n"
    ),
    paste0(
      "Dev. diff: deviance of the model without interaction minus that of ",
      "the interaction model.\n",
      "Selected interactions: ",
      if (length(selected_vars) > 0L) paste(selected_vars, collapse = ", ") else "none",
      "\n"
    )
  )
  structure(out, heading = heading, class = c("anova", "data.frame"))
}

#' @rdname mfpi-methods
#' @section Model family:
#' The model family used by all models in the fit.
#' @export
family.mfpi <- function(object, ...) {
  object$family
}

mfpi_not_applicable <- function(generic, hint) {
  stop(
    sprintf(
      paste0(
        "! `%s()` is not available for \"mfpi\" objects.\n",
        "i An \"mfpi\" object holds a separate pair of models (without and ",
        "with interaction) for each variable in `interaction_vars`, so ",
        "there is no single model to which `%s()` applies.\n",
        "i %s"
      ),
      generic, generic, hint
    ),
    call. = FALSE
  )
}

#' @rdname mfpi-methods
#' @export
fitted.mfpi <- function(object, ...) {
  mfpi_not_applicable("fitted", "Use `predict()` with `terms` to obtain fitted functions for one interaction model.")
}

#' @rdname mfpi-methods
#' @export
residuals.mfpi <- function(object, ...) {
  mfpi_not_applicable("residuals", "Fit the selected interaction model with `mfp2()` to obtain residuals and diagnostics.")
}

#' @rdname mfpi-methods
#' @export
deviance.mfpi <- function(object, ...) {
  mfpi_not_applicable("deviance", "The deviances of all models are reported by `anova()` and `summary()`.")
}

#' @rdname mfpi-methods
#' @export
df.residual.mfpi <- function(object, ...) {
  mfpi_not_applicable("df.residual", "The df of all models are reported by `summary()`.")
}

#' @rdname mfpi-methods
#' @export
sigma.mfpi <- function(object, ...) {
  mfpi_not_applicable("sigma", "Fit the selected interaction model with `mfp2()` to obtain its residual scale.")
}

#' @rdname mfpi-methods
#' @export
logLik.mfpi <- function(object, ...) {
  mfpi_not_applicable("logLik", "The AIC and BIC of each model, counting the estimated FP powers, are reported by `summary()`; `anova()` gives the interaction tests.")
}

#' @rdname mfpi-methods
#' @export
drop1.mfpi <- function(object, scope, ...) {
  mfpi_not_applicable("drop1", "The interaction tests are given by `anova()`.")
}

#' @rdname mfpi-methods
#' @export
add1.mfpi <- function(object, scope, ...) {
  mfpi_not_applicable("add1", "The interaction tests are given by `anova()`.")
}

#' @rdname mfpi-methods
#' @export
terms.mfpi <- function(x, ...) {
  mfpi_not_applicable("terms", "Use `formula()` for the model formula supplied to `mfpi()`.")
}

#' @rdname mfpi-methods
#' @export
model.matrix.mfpi <- function(object, ...) {
  mfpi_not_applicable("model.matrix", "Use `coef()` and `vcov()` for the coefficients of each interaction model.")
}

#' @rdname mfpi-methods
#' @param formula An `"mfpi"` object.
#' @export
model.frame.mfpi <- function(formula, ...) {
  mfpi_not_applicable("model.frame", "The data are those supplied to `mfpi()`.")
}

# Family specifications ----------------------------------------------------------

#' @rdname mfp2_families
#' @section Printing:
#' Print a family specification and its settings.
#' @param x A family specification created by one of the constructors.
#' @export
print.mfp2_family <- function(x, ...) {
  label <- switch(
    x$family,
    survreg = "Parametric survival (survreg)",
    finegray = "Fine-Gray competing risks",
    gee = "Generalized estimating equations (GEE)",
    multinomial = "Multinomial logistic",
    ordinal = "Ordinal (cumulative link)",
    negbin = "Negative binomial",
    x$family
  )
  cat("mfp2 family specification:", label, "\n")
  internal <- c("family", "prepared", "response_family_string", "scale_supplied")
  settings <- x[setdiff(names(x), internal)]
  for (nm in names(settings)) {
    value <- settings[[nm]]
    txt <- if (is.null(value)) {
      "NULL"
    } else if (inherits(value, "family")) {
      paste0(value$family, "(link = \"", value$link, "\")")
    } else if (is.atomic(value) && length(value) <= 10L) {
      paste(format(value), collapse = ", ")
    } else {
      paste0("<", class(value)[1L], ">")
    }
    cat(sprintf("  %-22s %s\n", paste0(nm, ":"), txt))
  }
  invisible(x)
}
