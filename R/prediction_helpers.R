# Shared prediction helpers ---------------------------------------------------

#' Select Retained Prediction Terms and Identify Omitted Terms
#'
#' Reports missing terms by their requested names. Plotting selects terms once
#' before generating curves, residual points, or cutoff panels so the same
#' omission does not produce several warnings.
#'
#' @param terms Requested term names.
#' @param retained_terms Names of terms retained in the fitted model.
#' @param caller Name of the calling method used in the warning.
#'
#' @return Requested terms that occur in `retained_terms`, in request order.
#'
#' @keywords internal
#' @noRd
mfp2_select_prediction_terms <- function(terms, retained_terms,
                                         caller = "predict()") {
  selected <- terms %in% retained_terms
  omitted <- unique(terms[!selected])
  if (length(omitted) > 0L) {
    action <- if (any(selected)) {
      "Omitting these terms."
    } else {
      "Returning an empty list."
    }
    warning(
      caller, ": requested term(s) not retained in the final model: ",
      paste(paste0("`", omitted, "`"), collapse = ", "), ".\n",
      action,
      call. = FALSE
    )
  }
  terms[selected]
}

#' Identify Formula-Level Survival Strata Stored on a Fitted Object
#'
#' Formula-level strata must be reconstructed from their original variables in
#' prediction data. This helper distinguishes those terms from strata supplied
#' through a matrix interface or through the deprecated external
#' `mfp2.formula(strata = ...)` compatibility path.
#'
#' @param object A fitted `mfp2` or `mfpi` object.
#'
#' @return A single logical value.
#'
#' @keywords internal
#' @noRd
prediction_has_formula_strata <- function(object) {
  isTRUE(object$formula_interface) &&
    !is.null(object$formula_strata_terms)
}

#' Normalize Linear-Predictor Type Names Across Model Families
#'
#' GLM and Cox prediction methods use different names for the same
#' linear-predictor scale: `predict.glm()` uses `"link"`, whereas
#' `predict.coxph()` uses `"lp"`. `predict.survreg()` additionally accepts
#' `"linear"`. This helper accepts the applicable aliases and returns the
#' family-native name. Response-scale names are not translated, because a GLM
#' response and a Cox risk score are not generally equivalent.
#'
#' @param type Character scalar.
#' @param family_string Character scalar identifying the fitted family.
#'
#' @return Family-native prediction type.
#'
#' @keywords internal
#' @noRd
normalize_prediction_type <- function(type, family_string) {
  if (!is.character(type) || length(type) != 1L || is.na(type) || !nzchar(type)) {
    stop("`type` must be a single non-missing character value.", call. = FALSE)
  }

  # Prediction types occasionally arrive as named scalar character vectors
  # (for example when selected from a named lookup in user code or tests).
  # Names are irrelevant to dispatch but make identical(type, "link") false,
  # so normalize both inputs to unclassed, unnamed scalar strings first.
  type <- unname(as.character(type)[1L])
  family_string <- unname(as.character(family_string)[1L])

  if (mfp2_family_is_ph(family_string) && identical(type, "link")) {
    return("lp")
  }

  if (identical(family_string, "survreg") && identical(type, "linear")) {
    return("link")
  }

  if (!mfp2_family_is_ph(family_string) && identical(type, "lp")) {
    return("link")
  }

  type
}


#' Collapse Fine--Gray Pseudo-Observation Predictions to Original Rows
#'
#' Reduces repeated predictions produced on the expanded Fine--Gray
#' pseudo-observation data set back to one value per original input row.
#' Linear predictors and risk scores are constant within each pseudo-row
#' block because all copies of an original row share identical covariates
#' and offset, so the first value in every block is returned unchanged.
#'
#' @param prediction Numeric vector or matrix of predictions on the
#'   expanded pseudo-observation data.
#' @param row_map Integer vector mapping each expanded row to its original
#'   input row.
#' @param n_original Optional integer giving the number of original rows;
#'   used to preallocate output when supplied.
#'
#' @return A prediction object of the same shape as `prediction` but with
#'   one entry per original input row.
#'
#' @keywords internal
#' @noRd
collapse_finegray_training_prediction <- function(prediction, row_map,
                                                  n_original = NULL) {
  if (is.null(row_map)) return(prediction)
  n_expanded <- length(row_map)

  if (is.null(n_original)) {
    n_original <- if (n_expanded > 0L) max(row_map) else 0L
  }
  if (!is.numeric(n_original) || length(n_original) != 1L ||
      is.na(n_original) || !is.finite(n_original) || n_original < 0L) {
    stop("Internal error: invalid original Fine--Gray row count.", call. = FALSE)
  }
  n_original <- as.integer(n_original)

  keep <- !duplicated(row_map)
  original_rows <- row_map[keep]

  collapse_component <- function(value) {
    if (!is.atomic(value) || length(value) != n_expanded) return(value)

    # finegray() groups output by censoring stratum and may omit a stratum with
    # no target events. Restore original input-row order and retain an explicit
    # NA for any row that did not contribute to the weighted Cox fit.
    out <- rep(NA_real_, n_original)
    out[original_rows] <- as.numeric(value[keep])
    out
  }

  if (is.list(prediction)) {
    prediction$fit <- collapse_component(prediction$fit)
    prediction$se.fit <- collapse_component(prediction$se.fit)
    return(prediction)
  }
  collapse_component(prediction)
}


#' Normalize Cox Strata for Prediction Against the Fitted Levels
#'
#' Cox fitting normalizes external strata to a single factor before the final
#' `coxph` model is stored. Prediction must use the same categorical labels and,
#' crucially, the same complete set of fitted levels. Passing a raw numeric or
#' character vector into the stored formula would cause `survival::strata()` to
#' construct labels that can differ from the fit-time labels. Prediction also
#' reuses the collision-safe internal strata-column name stored by the final
#' formula-based Cox refit.
#'
#' @param strata User-supplied prediction strata. The accepted forms are the
#'   same as for fitting: a vector/factor for one stratification variable, or a
#'   matrix/data frame for several variables.
#' @param fit_obj Stored fitted `coxph` object.
#' @param nobs Number of prediction rows.
#'
#' @return A factor whose values represent the requested prediction strata and
#'   whose levels exactly match the strata levels stored by the fitted Cox
#'   model.
#'
#' @keywords internal
#' @noRd
normalize_cox_prediction_strata <- function(strata, fit_obj, nobs) {
  if (is.null(strata)) {
    return(NULL)
  }

  # Validate row alignment at the prediction boundary before delegating to the
  # shared fit-time normalizer.  This keeps public prediction errors expressed
  # in terms of prediction rows rather than leaking the more generic fitting
  # message ("one value per observation").
  if (is.matrix(strata) || is.data.frame(strata)) {
    if (NROW(strata) != nobs) {
      stop(
        sprintf(
          "`strata` must have one value or row per prediction row; got %d rows for %d prediction rows.",
          NROW(strata), nobs
        ),
        call. = FALSE
      )
    }
  } else if (length(strata) != nobs) {
    stop(
      sprintf(
        "`strata` must have one value or row per prediction row; got length %d for %d prediction rows.",
        length(strata), nobs
      ),
      call. = FALSE
    )
  }

  # Reuse the fit-time normalization so vectors and multi-column strata have
  # identical label construction in fitting and prediction.
  normalized <- normalize_cox_strata(strata, nobs = nobs)
  labels <- as.character(normalized)

  # The final Cox formula uses the exact collision-safe strata column allocated
  # at fit time. Prediction requires this metadata and never guesses a helper
  # name from historical conventions.
  strata_name <- mfp2_internal_fit_name(
    fit_obj,
    component = "strata"
  )
  strata_term <- paste0("strata(", strata_name, ")")

  # coxph stores the accepted prediction levels under the exact strata term in
  # xlevels. Prefer that metadata; fit$strata is a defensive fallback for
  # unusual but otherwise valid fitted objects.
  fitted_levels <- NULL
  if (!is.null(fit_obj$xlevels)) {
    fitted_levels <- fit_obj$xlevels[[strata_term]]
  }
  if (is.null(fitted_levels) && is.factor(fit_obj$strata)) {
    fitted_levels <- levels(fit_obj$strata)
  }
  if (is.null(fitted_levels) && !is.null(fit_obj$mfp2_strata_levels)) {
    fitted_levels <- fit_obj$mfp2_strata_levels
  }

  if (is.null(fitted_levels) || length(fitted_levels) < 1L) {
    stop(
      "The fitted stratified Cox model lacks stored strata levels needed for prediction. ",
      "Refit the model with the current package version.",
      call. = FALSE
    )
  }
  fitted_levels <- as.character(fitted_levels)

  mapped_labels <- labels
  unseen <- unique(mapped_labels[!mapped_labels %in% fitted_levels])
  if (length(unseen) > 0L) {
    stop(
      "`strata` contains level(s) not present in the fitted Cox model: ",
      paste(unseen, collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  # Do not drop unused levels here. predict.coxph()/model.frame() need the full
  # training level set even when the supplied newdata occupies only a subset of
  # the fitted strata.
  factor(mapped_labels, levels = fitted_levels)
}


#' Match a Cox Covariate Reference
#'
#' Validates the covariate-centering reference understood by
#' `predict.coxph()` for linear-predictor and risk-score predictions.
#'
#' @param value Character scalar or `NULL`.
#' @param default Character scalar returned when `value` is `NULL`.
#' @param argument Character scalar used in error messages.
#'
#' @return One of `"zero"`, `"sample"`, or `"strata"`.
#'
#' @keywords internal
#' @noRd
match_cox_reference <- function(value,
                                default = "zero",
                                argument = "reference") {
  choices <- c("zero", "sample", "strata")

  if (is.null(value)) {
    value <- default
  }

  choice_text <- "'zero', 'sample', or 'strata'"

  if (!is.character(value) || length(value) != 1L ||
      is.na(value) || !nzchar(value)) {
    stop(
      "`", argument, "` must be one of ", choice_text, ".",
      call. = FALSE
    )
  }

  value <- unname(as.character(value)[1L])

  tryCatch(
    match.arg(value, choices),
    error = function(e) {
      stop(
        "`", argument, "` must be one of ", choice_text, ".",
        call. = FALSE
      )
    }
  )
}


#' Recover the Response Symbol Used by a Stored Cox Model
#'
#' @param fit_obj Fitted `coxph` object.
#'
#' @return Character scalar naming the response variable expected in
#'   prediction data.
#'
#' @keywords internal
#' @noRd
cox_internal_response_name <- function(fit_obj) {
  terms_object <- fit_obj$terms
  response_index <- attr(terms_object, "response")
  variables <- attr(terms_object, "variables")

  if (is.null(terms_object) ||
      is.null(response_index) ||
      length(response_index) != 1L ||
      response_index < 1L ||
      is.null(variables) ||
      length(variables) < response_index + 1L) {
    stop(
      "The fitted Cox model lacks response-term metadata needed for ",
      "absolute prediction. Refit the model with the current package version.",
      call. = FALSE
    )
  }

  response_expression <- variables[[response_index + 1L]]
  if (!is.symbol(response_expression)) {
    stop(
      "The stored Cox response is not a simple internal variable. ",
      "Refit the model with the current package version.",
      call. = FALSE
    )
  }

  as.character(response_expression)
}


#' Derive and Validate a Cox Prediction Response
#'
#' Absolute Cox predictions require a `Surv` response in the prediction model
#' frame. The response is taken from exactly one `Surv` column in `newdata`, or
#' reconstructed by evaluating the left-hand side of the original formula for
#' formula-interface fits.
#'
#' @param object Fitted package object containing formula-interface metadata.
#' @param fit_obj Stored fitted `coxph` object whose response type is required.
#' @param newdata Raw prediction data, before predictor reconstruction.
#'
#' @return Validated `Surv` object aligned with `newdata`.
#'
#' @keywords internal
#' @noRd
reconstruct_cox_prediction_response <- function(object, fit_obj, newdata) {
  newdata_df <- as.data.frame(newdata, check.names = FALSE)

  surv_columns <- names(newdata_df)[vapply(
    newdata_df,
    function(column) inherits(column, "Surv"),
    logical(1L)
  )]

  if (length(surv_columns) > 1L) {
    stop(
      "Cox predictions of type 'expected' or 'survival' found more than ",
      "one Surv column in `newdata`: ", paste(surv_columns, collapse = ", "),
      ". Supply exactly one prediction response.",
      call. = FALSE
    )
  }

  response <- if (length(surv_columns) == 1L) {
    newdata_df[[surv_columns]]
  } else {
    NULL
  }

  if (is.null(response) && isTRUE(object$formula_interface)) {
    if (!inherits(object$formula, "formula")) {
      stop(
        "The fitted formula-interface Cox model lacks its original formula ",
        "and cannot derive the prediction response from `newdata`. Refit the ",
        "model with the current package version.",
        call. = FALSE
      )
    }

    response_formula <- object$formula
    response_formula[[3L]] <- 1

    # Validate raw response inputs only when absolute Cox prediction uses them.
    # A formula expression can otherwise hide an infinite input (e.g. 1 / time).
    source_columns <- intersect(all.vars(response_formula), names(newdata_df))
    mfp2_validate_prediction_newdata(newdata_df[, source_columns, drop = FALSE])

    formula_environment <- environment(response_formula)
    if (is.null(formula_environment)) {
      formula_environment <- parent.frame()
    }
    if (!exists("Surv", envir = formula_environment, inherits = TRUE)) {
      response_environment <- new.env(parent = formula_environment)
      response_environment$Surv <- survival::Surv
      environment(response_formula) <- response_environment
    }

    response <- tryCatch(
      stats::model.response(
        stats::model.frame(
          response_formula,
          data = newdata_df,
          na.action = stats::na.pass
        )
      ),
      error = function(e) {
        stop(
          "Cox predictions of type 'expected' or 'survival' require the ",
          "follow-up response information in `newdata`. Include the variables ",
          "used on the left-hand side of the fitted formula, or include exactly one ",
          "Surv column in `newdata`.\nOriginal error: ", conditionMessage(e),
          call. = FALSE
        )
      }
    )
  }

  if (is.null(response)) {
    stop(
      "Cox predictions of type 'expected' or 'survival' require the follow-up ",
      "response information in `newdata`. For a formula fit, include the ",
      "original response variables. Otherwise include exactly one Surv column, ",
      "for example `data.frame(x = xnew, y = I(Surv(time, status)))`.",
      call. = FALSE
    )
  }

  if (!inherits(response, "Surv")) {
    stop(
      "The Cox prediction response derived from `newdata` is not a ",
      "survival::Surv object.",
      call. = FALSE
    )
  }

  if (NROW(response) != NROW(newdata_df)) {
    stop(
      "The Cox prediction response must have one row per row of `newdata`.",
      call. = FALSE
    )
  }

  response_matrix <- unclass(response)
  if (anyNA(response_matrix) || any(!is.finite(response_matrix))) {
    stop(
      "The Cox prediction response in `newdata` must contain only finite, ",
      "non-missing values.",
      call. = FALSE
    )
  }

  fitted_response <- fit_obj$y
  if (is.null(fitted_response)) {
    fitted_response <- object$y_original
  }

  if (!inherits(fitted_response, "Surv")) {
    stop(
      "The fitted Cox model lacks a valid stored Surv response. Refit the ",
      "model with the current package version.",
      call. = FALSE
    )
  }

  if (!identical(attr(response, "type"), attr(fitted_response, "type")) ||
      NCOL(response) != NCOL(fitted_response)) {
    stop(
      "The Cox prediction response in `newdata` has a different survival ",
      "type from the fitted model.",
      call. = FALSE
    )
  }

  response
}


#' Attach a Cox Prediction Response to Reconstructed New Data
#'
#' @param fit_obj Stored fitted `coxph` object.
#' @param newdata Reconstructed formula-compatible prediction data.
#' @param response Validated `Surv` response.
#'
#' @return `newdata` with the internal Cox response column appended.
#'
#' @keywords internal
#' @noRd
attach_cox_prediction_response <- function(fit_obj, newdata, response) {
  newdata <- as.data.frame(newdata, check.names = FALSE)
  response_name <- cox_internal_response_name(fit_obj)

  if (response_name %in% names(newdata)) {
    stop(
      "The reconstructed prediction data already contain the internal Cox ",
      "response column '", response_name, "'.",
      call. = FALSE
    )
  }

  if (!inherits(response, "Surv") || NROW(response) != nrow(newdata)) {
    stop("Internal error: invalid or misaligned Cox prediction response.",
         call. = FALSE)
  }

  # Keep the Surv class intact. As in the final Cox refit, I(response) would
  # add an AsIs layer and can make model.frame()/coxph prediction reject the
  # response as non-survival data.
  newdata[[response_name]] <- response
  newdata
}

#' Detect Stratification in a Stored Cox Model
#'
#' Centralizes the fitted-model metadata check used by both prediction methods.
#' A model is treated as stratified when the retained `coxph` object records
#' strata directly or its terms object contains a `strata()` special.
#'
#' @param fit_obj Fitted model object.
#'
#' @return Logical scalar.
#'
#' @keywords internal
#' @noRd
prediction_fit_has_strata <- function(fit_obj) {
  if (!inherits(fit_obj, c("coxph", "survreg"))) {
    return(FALSE)
  }

  if (!is.null(fit_obj$strata) && length(fit_obj$strata) > 0L) {
    return(TRUE)
  }

  trm <- fit_obj$terms
  if (is.null(trm)) {
    trm <- try(stats::terms(fit_obj), silent = TRUE)
    if (inherits(trm, "try-error")) {
      return(FALSE)
    }
  }

  specials <- attr(trm, "specials")
  if (!is.null(specials$strata) && length(specials$strata) > 0L) {
    return(TRUE)
  }

  labels <- attr(trm, "term.labels")
  if (is.null(labels)) {
    return(FALSE)
  }
  any(grepl("(^|:)strata\\(", labels))
}


#' Validate and Compute Prediction Standard Errors
#'
#' Shared by scalar and multinomial term predictions and the GEE/fastglm
#' full-model paths. Callers select and align the required covariance block,
#' including any intercept or dispersion adjustment, before calling this helper.
#' Undefined covariances for unrelated coefficients are therefore ignored.
#'
#' @param X Numeric prediction design matrix, already differenced for contrasts.
#' @param covariance Required coefficient covariance block, in `X` column order.
#'
#' @return Numeric vector of standard errors. Only negative variances within a
#'   scale-aware roundoff tolerance are clamped to zero; non-finite or materially
#'   negative variances cause an error instead of misleading uncertainty output.
#'
#' @keywords internal
#' @noRd
mfp2_prediction_standard_error <- function(X, covariance) {
  if (anyNA(covariance) || any(!is.finite(covariance))) {
    stop(
      "Cannot compute standard errors: the covariance matrix contains ",
      "non-finite entries for the required coefficients.",
      call. = FALSE
    )
  }

  # Compute diag(X V X') without allocating an n-by-n prediction covariance.
  quadratic_terms <- (X %*% covariance) * X
  v <- rowSums(quadratic_terms)
  if (anyNA(v) || any(!is.finite(v))) {
    stop(
      "Cannot compute standard errors: the prediction variance contains ",
      "non-finite values.",
      call. = FALSE
    )
  }

  # Keep the scalar term predictor's existing tolerance for all prediction
  # paths. An unconditional pmax(v, 0) would hide invalid covariance estimates.
  variance_scale <- rowSums(abs(quadratic_terms))
  tolerance <- 100 * .Machine$double.eps * pmax(1, variance_scale)
  materially_negative <- v < -tolerance
  if (any(materially_negative)) {
    stop(
      "Cannot compute standard errors: the prediction variance is materially ",
      "negative for ", sum(materially_negative), " row(s). The fitted ",
      "covariance matrix may not be positive semidefinite.",
      call. = FALSE
    )
  }

  v[v < 0] <- 0
  sqrt(v)
}


#' Predict from a GEE (geeglm) Fit Using Its Selected Covariance
#'
#' Computes linear-predictor and response predictions for a retained GEE model
#' together with correct standard errors. `geepack` supplies no `predict`
#' method, and the base `stats::predict.glm()` standard-error path is invalid
#' for GEE: it would use a model-based (naive) covariance derived from the
#' independence starting fit, not the covariance estimator requested for GEE
#' inference. This helper instead propagates the object's selected covariance,
#' `vcov(object)` (which honours the fitted `std.err` type), through
#' the usual quadratic form
#' \eqn{\mathrm{Var}(x_0^\top\hat\beta) = x_0^\top V x_0} and
#' applies the delta method for the response scale.
#'
#' Point predictions (`se.fit = FALSE`) are identical to the base delegation
#' path; this helper is used for the `se.fit = TRUE` case so the standard errors
#' use the selected GEE covariance estimator.
#'
#' @param object The fitted `mfp2` GEE object (still carrying its `geeglm`
#'   class, so `vcov()` returns the covariance selected by `std.err`).
#' @param newx Optional numeric design matrix (an intercept column is added when
#'   the coefficients include one). `NULL` uses the stored fitting design.
#' @param offset Optional finite numeric offset for `newx`.
#' @param type Prediction scale, either `"link"` or `"response"`.
#' @param se.fit Logical scalar; return prediction standard errors.
#'
#' @return A numeric vector, or a list with `fit`, `se.fit`, and
#'   `residual.scale` when `se.fit = TRUE`.
#'
#' @keywords internal
#' @noRd
mfp2_predict_gee_matrix <- function(object,
                                    newx = NULL,
                                    offset = NULL,
                                    type = c("link", "response"),
                                    se.fit = FALSE) {
  type <- match.arg(type)

  beta <- object$coefficients
  if (!is.numeric(beta) || is.null(names(beta)) || anyDuplicated(names(beta))) {
    stop("The fitted GEE object lacks valid named coefficients.", call. = FALSE)
  }

  family <- object$family$response_family
  if (!is.list(family) || !is.function(family$linkinv) ||
      !is.function(family$mu.eta)) {
    stop("The fitted GEE object lacks a valid response family.", call. = FALSE)
  }

  if (is.null(newx)) {
    # `object$x` follows the same retained input order as
    # `object$linear.predictors`; `object$geese$X` stays in grouped order.
    X <- if (is.null(object$x)) object$geese$X else object$x
    if (is.null(X)) {
      stop("The fitted GEE object does not store its design matrix.",
           call. = FALSE)
    }
    X <- as.matrix(X)
    storage.mode(X) <- "double"
    eta <- object$linear.predictors
    if (is.null(eta)) eta <- drop(X %*% beta)
  } else {
    X <- as.matrix(newx)
    storage.mode(X) <- "double"
    if (is.null(colnames(X)) || anyNA(colnames(X)) ||
        any(!nzchar(colnames(X))) || anyDuplicated(colnames(X))) {
      stop("`newx` must have unique, non-missing column names.", call. = FALSE)
    }
    if (anyNA(X) || any(!is.finite(X))) {
      stop("`newx` must contain only finite, non-missing values.", call. = FALSE)
    }
    if ("(Intercept)" %in% names(beta) && !"(Intercept)" %in% colnames(X)) {
      X <- cbind("(Intercept)" = 1, X)
    }
    missing_columns <- setdiff(names(beta), colnames(X))
    if (length(missing_columns) > 0L) {
      stop("Prediction data are missing fitted-model column(s): ",
           paste(missing_columns, collapse = ", "), ".", call. = FALSE)
    }
    X <- X[, names(beta), drop = FALSE]
    if (is.null(offset)) offset <- rep(0, nrow(X))
    if (!is.numeric(offset) || length(offset) != nrow(X) || anyNA(offset) ||
        any(!is.finite(offset))) {
      stop("`offset` must be finite numeric with one value per prediction row.",
           call. = FALSE)
    }
    eta <- drop(X %*% beta) + as.numeric(offset)
  }

  eta <- as.numeric(eta)
  if (length(eta) != nrow(X) || anyNA(eta) || any(!is.finite(eta))) {
    stop("The GEE prediction produced non-finite linear predictors.",
         call. = FALSE)
  }

  if (!isTRUE(se.fit)) {
    return(if (identical(type, "response")) family$linkinv(eta) else eta)
  }

  # Covariance selected by std.err, aligned to the coefficient order.
  V <- as.matrix(stats::vcov(object))
  V <- V[names(beta), names(beta), drop = FALSE]
  se_link <- mfp2_prediction_standard_error(X, V)

  # Estimated scale (dispersion) for `residual.scale`, mirroring predict.glm's
  # reporting; the prediction SEs above do not depend on it.
  gee_scale <- tryCatch(as.numeric(object$geese$gamma[1L]), error = function(e) NA_real_)
  if (length(gee_scale) != 1L || !is.finite(gee_scale) || gee_scale <= 0) {
    gee_scale <- 1
  }

  if (identical(type, "response")) {
    list(
      fit = family$linkinv(eta),
      se.fit = se_link * abs(family$mu.eta(eta)),
      residual.scale = sqrt(gee_scale)
    )
  } else {
    list(
      fit = eta,
      se.fit = se_link,
      residual.scale = sqrt(gee_scale)
    )
  }
}


#' Predict from a Matrix-Based fastglm Fit
#'
#' Reconstructs the small amount of prediction logic needed for final
#' matrix-based fits. This is used by negative-binomial models because
#' `fastglm` has no formula interface and its prediction method neither adds an
#' intercept column nor applies an offset to supplied prediction rows.
#'
#' @param object A fitted object inheriting from `"fastglm"`.
#' @param newx Optional numeric design matrix without an intercept column.
#'   `NULL` uses the stored fitting design and linear predictors.
#' @param offset Optional finite numeric offset for `newx`. Ignored when
#'   `newx = NULL` because the stored linear predictors already contain the
#'   fitting offset.
#' @param type Prediction scale, either `"link"` or `"response"`.
#' @param se.fit Logical scalar indicating whether prediction standard errors
#'   should be returned.
#' @param dispersion Optional finite positive dispersion multiplier. The fitted
#'   object's value is used by default; negative-binomial fits store 1.
#'
#' @return A numeric vector, or a list with `fit`, `se.fit`, and
#'   `residual.scale` when `se.fit = TRUE`.
#'
#' @keywords internal
#' @noRd
mfp2_predict_fastglm_matrix <- function(object,
                                        newx = NULL,
                                        offset = NULL,
                                        type = c("link", "response"),
                                        se.fit = FALSE,
                                        dispersion = NULL) {
  type <- match.arg(type)

  if (!inherits(object, "fastglm")) {
    stop("`object` must inherit from class 'fastglm'.", call. = FALSE)
  }

  beta <- object$coefficients
  if (!is.numeric(beta) || is.null(names(beta)) || anyDuplicated(names(beta))) {
    stop("The fitted fastglm object lacks valid named coefficients.",
         call. = FALSE)
  }

  if (is.null(dispersion)) {
    dispersion <- object$dispersion
    if (is.null(dispersion) || is.nan(dispersion)) dispersion <- 1
  }
  if (!is.numeric(dispersion) || length(dispersion) != 1L ||
      is.na(dispersion) || !is.finite(dispersion) || dispersion <= 0) {
    stop("`dispersion` must be a positive finite numeric scalar.",
         call. = FALSE)
  }

  if (is.null(newx)) {
    X <- object$x
    eta <- object$linear.predictors
    if (is.null(X)) {
      stop("The fitted fastglm object does not store its design matrix.",
           call. = FALSE)
    }
    X <- as.matrix(X)
    storage.mode(X) <- "double"
    if (is.null(eta)) {
      keep <- !is.na(beta)
      eta <- drop(X[, keep, drop = FALSE] %*% beta[keep])
    }
  } else {
    X <- as.matrix(newx)
    if (!is.numeric(X)) {
      stop("`newx` must be a numeric matrix.", call. = FALSE)
    }
    storage.mode(X) <- "double"
    if (is.null(colnames(X)) || anyNA(colnames(X)) ||
        any(!nzchar(colnames(X))) || anyDuplicated(colnames(X))) {
      stop("`newx` must have unique, non-missing column names.",
           call. = FALSE)
    }
    if (anyNA(X) || any(!is.finite(X))) {
      stop("`newx` must contain only finite, non-missing values.",
           call. = FALSE)
    }

    if ("(Intercept)" %in% names(beta) &&
        !"(Intercept)" %in% colnames(X)) {
      X <- cbind("(Intercept)" = 1, X)
    }

    missing_columns <- setdiff(names(beta), colnames(X))
    if (length(missing_columns) > 0L) {
      stop(
        "Prediction data are missing fitted-model column(s): ",
        paste(missing_columns, collapse = ", "),
        ".",
        call. = FALSE
      )
    }
    X <- X[, names(beta), drop = FALSE]

    if (is.null(offset)) offset <- rep(0, nrow(X))
    if (!is.numeric(offset) || length(offset) != nrow(X) || anyNA(offset) ||
        any(!is.finite(offset))) {
      stop("`offset` must be finite numeric with one value per prediction row.",
           call. = FALSE)
    }

    keep <- !is.na(beta)
    eta <- drop(X[, keep, drop = FALSE] %*% beta[keep]) + as.numeric(offset)
  }

  eta <- as.numeric(eta)
  if (length(eta) != nrow(X) || anyNA(eta) || any(!is.finite(eta))) {
    stop("The fastglm prediction produced non-finite linear predictors.",
         call. = FALSE)
  }

  result <- eta
  if (isTRUE(se.fit)) {
    covariance <- object$cov.unscaled
    if (is.null(covariance)) {
      stop(
        "Standard errors of prediction require `cov.unscaled` in the fitted fastglm object.",
        call. = FALSE
      )
    }
    covariance <- as.matrix(covariance)
    keep <- !is.na(beta)
    covariance <- covariance[keep, keep, drop = FALSE] * dispersion
    X_estimable <- X[, keep, drop = FALSE]
    se_link <- mfp2_prediction_standard_error(X_estimable, covariance)
    result <- list(
      fit = eta,
      se.fit = se_link,
      residual.scale = sqrt(dispersion)
    )
  }

  if (identical(type, "response")) {
    family <- object$family
    if (!is.list(family) || !is.function(family$linkinv) ||
        !is.function(family$mu.eta)) {
      stop("The fitted fastglm object lacks a valid family object.",
           call. = FALSE)
    }
    if (isTRUE(se.fit)) {
      result$se.fit <- result$se.fit * abs(family$mu.eta(result$fit))
      result$fit <- family$linkinv(result$fit)
    } else {
      result <- family$linkinv(result)
    }
  }

  result
}
