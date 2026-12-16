#' Evaluate a fitted spline specification at original-scale values
#' @param x Numeric predictor values.
#' @param spec Fitted RCS or cubic B-spline specification.
#' @return A complete spline matrix including the optional zero indicator.
#' @keywords internal
#' @noRd
spline_basis_from_spec <- function(x, spec) {
  if (identical(spec$type, "bspline")) {
    return(bspline_basis(x, spec$knots, spec$boundary_knots,
                         indicator = spec$indicator, terms = spec$basis_terms))
  }
  rcs_basis(x, spec$knots, indicator = spec$indicator, terms = spec$basis_terms)
}

#' Validate the maximum df of a spline term
#'
#' The range is checked before any integer conversion, so very large values
#' give the same clear error as other invalid values.
#' @param df Supplied `df`.
#' @param min_df Smallest allowed value (1 for RCS, 4 for B-splines).
#' @param where Term description used in the message, such as `rcs(age)`.
#' @return `df` as an integer.
#' @keywords internal
#' @noRd
validate_spline_df <- function(df, min_df, where) {
  valid <- is.numeric(df) && length(df) == 1L && !is.na(df) &&
    is.finite(df) && df >= min_df && df <= .Machine$integer.max - 3L &&
    df == round(df)
  if (!valid) {
    supplied <- if (is.null(df)) "NULL" else
      paste(format(df, digits = 15), collapse = ", ")
    cross <- if (isTRUE(l10n_info()[["UTF-8"]])) "\u2716" else "x"
    stop("`df` in ", where, " must be a whole number of at least ", min_df,
         ".\n", cross, " You supplied ", supplied, ".", call. = FALSE)
  }
  as.integer(df)
}

#' Convert supplied spline knots to a plain vector
#'
#' A one-row or one-column matrix is accepted as a vector; its values are
#' never sorted. A genuine two-dimensional matrix is an error.
#' @param knots Supplied knots or `NULL`.
#' @param where Term description used in the message.
#' @return `knots` as a plain numeric vector, or `NULL`.
#' @keywords internal
#' @noRd
spline_knots_vector <- function(knots, where) {
  if (is.null(knots)) return(NULL)
  dims <- dim(knots)
  if (!is.null(dims)) {
    if (length(dims) > 2L || all(dims > 1L)) {
      stop("`knots` in ", where, " must be a vector of knot locations, ",
           "not a matrix with several rows and columns.", call. = FALSE)
    }
    knots <- as.vector(knots)
  }
  knots
}

#' Warn when a B-spline contrast reference lies outside the boundary knots
#' @param reference Original-scale reference value.
#' @param spec Fitted spline specification.
#' @param term Predictor name used in the message.
#' @param selected_df Selected spline df (see
#'   `warn_bspline_prediction_outside()`).
#' @return `NULL`, invisibly.
#' @keywords internal
#' @noRd
warn_bspline_reference_outside <- function(reference, spec, term,
                                           selected_df = NULL) {
  if (!identical(spec$type, "bspline") || is.null(spec$boundary_knots)) {
    return(invisible(NULL))
  }
  if (length(selected_df) == 1L &&
      (is.na(selected_df) || selected_df < 2L)) {
    return(invisible(NULL))
  }
  if (isTRUE(spec$indicator) && reference == 0) return(invisible(NULL))
  boundaries <- spec$boundary_knots
  if (reference < boundaries[[1L]] || reference > boundaries[[2L]]) {
    warning("bs(", term, "): the contrast reference ", format(reference, digits = 6),
            " lies outside the fitted boundary knots [",
            format(boundaries[[1L]], digits = 6), ", ",
            format(boundaries[[2L]], digits = 6), "]; the reference value is ",
            "a cubic extrapolation and may be unstable.", call. = FALSE)
  }
  invisible(NULL)
}

#' Original predictor values for a spline term from raw prediction data
#'
#' A one-column numeric matrix (for example a column created with `I()`) is
#' treated as a vector.
#' @param newdata Prediction data as supplied, or `NULL`.
#' @param term Predictor name.
#' @return Numeric vector, or `NULL` when the data or column are absent.
#' @keywords internal
#' @noRd
prediction_raw_spline_values <- function(newdata, term) {
  if (is.null(newdata)) return(NULL)
  column <- if (is.data.frame(newdata)) {
    if (term %in% names(newdata)) newdata[[term]] else NULL
  } else if (!is.null(colnames(newdata)) && term %in% colnames(newdata)) {
    newdata[, term]
  } else NULL
  if (is.null(column)) return(NULL)
  spline_prediction_vector(column, term)
}

#' Convert a spline predictor column from prediction data to a vector
#'
#' Accepts a numeric vector or a one-column numeric matrix; anything else is
#' an error, in both fitting interfaces.
#' @param values The column as supplied.
#' @param term Predictor name used in the message.
#' @return A plain numeric vector.
#' @keywords internal
#' @noRd
spline_prediction_vector <- function(values, term) {
  if (is.matrix(values) && ncol(values) == 1L) {
    values <- values[, 1L]
  }
  if (!is.numeric(values) || !is.null(dim(values)) || is.factor(values)) {
    stop("Spline `", term, "` requires a numeric vector (or a one-column ",
         "numeric matrix) in newdata.", call. = FALSE)
  }
  as.numeric(unclass(values))
}

#' Explain a non-estimable automatic spline caused by a large offset
#'
#' When the predictor's values are huge relative to their spread, the linear
#' column cannot be distinguished numerically from the intercept, whatever
#' the knots. Report that instead of suggesting different knots.
#' @param values Fitting values of the predictor.
#' @param indicator Whether exact zeros are handled by an indicator.
#' @param display Spline label used in the message.
#' @return `NULL`, invisibly, when the offset is not the cause.
#' @keywords internal
#' @noRd
stop_if_spline_offset_too_large <- function(values, indicator, display) {
  values <- values[is.finite(values)]
  if (indicator) values <- values[values != 0]
  if (length(unique(values)) >= 2L && qr(cbind(1, values))$rank < 2L) {
    stop("Automatic ", display, " knots do not yield an estimable spline: ",
         "the predictor's values are very large relative to their spread, so ",
         "they cannot be distinguished numerically from a constant. Subtract ",
         "a constant (for example, the minimum or the mean) from the ",
         "predictor before modelling.", call. = FALSE)
  }
  invisible(NULL)
}

#' Apply exact-zero handling to a spline basis
#'
#' As for fractional polynomials with zero handling, the spline describes
#' the positive values only: rows with `x == 0` get value zero in every
#' spline column, so the spline part does not contribute for the zero group,
#' and the exact-zero indicator is appended. Centering later subtracts the
#' full-sample column means from every row, as for FP terms.
#' @param basis Spline basis evaluated at `x`.
#' @param x Predictor values.
#' @return `basis` with zero rows set to zero and a `catzero` column added.
#' @keywords internal
#' @noRd
spline_add_zero_indicator <- function(basis, x) {
  zero_rows <- !is.na(x) & x == 0
  basis[zero_rows, ] <- 0
  cbind(basis, catzero = as.integer(x == 0))
}

#' Describe either selected spline form
#' @param df Selected coefficient count, or `NA` for exclusion.
#' @param indicator Whether the zero indicator is present.
#' @param spec Fitted spline specification.
#' @return A human-readable model label.
#' @keywords internal
#' @noRd
spline_form_label <- function(df, indicator, spec) {
  if (identical(spec$type, "bspline")) {
    bspline_form_label(df, indicator)
  } else {
    rcs_form_label(df, indicator)
  }
}

#' Describe a fitted spline basis column
#' @param term Original predictor name.
#' @param position One-based position in the full spline design.
#' @param spec Fitted spline specification.
#' @param details Whether to include knots and B-spline column indices.
#' @return A human-readable coefficient label.
#' @keywords internal
#' @noRd
spline_column_label <- function(term, position, spec, details = TRUE) {
  if (identical(spec$type, "bspline")) {
    bspline_column_label(term, position, spec, details = details)
  } else {
    rcs_column_label(term, position, spec$knots, spec$basis_terms, details = details)
  }
}

#' Retrieve spline metadata, including from older RCS-only fits
#' @param object A fitted `mfp2` object.
#' @param term Original predictor name.
#' @return Fitted term specification or `NULL`.
#' @keywords internal
#' @noRd
prediction_spline_spec <- function(object, term) {
  spline_specs_from_fit(object)[[term]]
}

#' Retrieve selected spline complexity
#' @param object A fitted `mfp2` object.
#' @param term Original predictor name.
#' @return Selected coefficient count, or `NA` when excluded.
#' @keywords internal
#' @noRd
prediction_spline_selected_df <- function(object, term) {
  spline_selected_df_from_fit(object)[[term]]
}

#' Retrieve all spline specifications from current and older fits
#' @param object A fitted `mfp2` object.
#' @return Named list of spline specifications.
#' @keywords internal
#' @noRd
spline_specs_from_fit <- function(object) {
  if (!is.null(object$spline_specs)) object$spline_specs else object$rcs_specs
}

#' Retrieve all selected spline coefficient counts
#' @param object A fitted `mfp2` object.
#' @return Named integer vector; missing values indicate exclusion.
#' @keywords internal
#' @noRd
spline_selected_df_from_fit <- function(object) {
  if (!is.null(object$spline_selected_df)) {
    object$spline_selected_df
  } else object$rcs_selected_df
}

#' Label the selected continuous spline form for a plot title
#'
#' Selection can reduce a spline to a linear term or a zero indicator. In
#' those cases, a title naming the requested maximum spline would misstate
#' what was fitted.
#' @param spec Fitted spline specification, including its type.
#' @param selected_df Number of continuous basis columns retained.
#' @return A concise label for the selected continuous form.
#' @keywords internal
#' @noRd
spline_plot_form <- function(spec, selected_df) {
  if (selected_df == 0L) return("zero indicator")
  if (selected_df == 1L) return("linear")
  form <- if (identical(spec$type, "bspline")) "bs" else "rcs"
  sprintf("%s(df=%d)", form, selected_df)
}

#' Detect spline calls anywhere in formula term labels
#' @param labels Formula term labels.
#' @return Logical vector: whether each label contains `rcs()` or `bs()`,
#'   with or without an `mfp2::` prefix.
#' @keywords internal
#' @noRd
contains_spline_call <- function(labels) {
  # Look at the calls in the parsed term, so text such as "bs(" inside a
  # string is not mistaken for a call; `pkg::bs()` from another package is
  # not ours.
  vapply(labels, function(label) {
    any(formula_label_call_names(label) %in%
          c("rcs", "bs", "mfp2::rcs", "mfp2::bs", "mfp2:::rcs", "mfp2:::bs"))
  }, logical(1L), USE.NAMES = FALSE)
}

#' Names of all functions called in a formula term label
#' @param label One formula term label.
#' @return Character vector of called function names, written as in the
#'   label (for example `"rcs"` or `"splines::bs"`).
#' @keywords internal
#' @noRd
formula_label_call_names <- function(label) {
  expr <- tryCatch(str2lang(label), error = function(e) NULL)
  found <- character(0L)
  walk <- function(e) {
    if (!is.call(e)) return(invisible(NULL))
    head <- e[[1L]]
    if (is.symbol(head)) {
      found <<- c(found, as.character(head))
    } else if (is.call(head) && length(head) == 3L &&
               as.character(head[[1L]]) %in% c("::", ":::")) {
      found <<- c(found, paste0(as.character(head[[2L]]),
                                as.character(head[[1L]]),
                                as.character(head[[3L]])))
    } else {
      walk(head)
    }
    arguments <- as.list(e)[-1L]
    for (i in seq_along(arguments)) {
      if (!identical(arguments[[i]], quote(expr = ))) walk(arguments[[i]])
    }
    invisible(NULL)
  }
  walk(expr)
  found
}

#' Prefix spline knot-placement errors with the term they concern
#' @param expr Expression that places knots.
#' @param term_call Label such as `rcs(age)` used in the error message.
#' @return The value of `expr`.
#' @keywords internal
#' @noRd
with_spline_label <- function(expr, term_call) {
  tryCatch(expr, error = function(e) {
    stop(term_call, ": ", conditionMessage(e), call. = FALSE)
  })
}

#' Warn when fitting values lie outside B-spline boundary knots
#' @param values Fitting values of the predictor.
#' @param boundaries Boundary knot pair.
#' @param term_call Label used in the warning.
#' @return `NULL`, invisibly.
#' @keywords internal
#' @noRd
warn_bspline_outside_boundaries <- function(values, boundaries, term_call) {
  outside <- sum(values < boundaries[[1L]] | values > boundaries[[2L]], na.rm = TRUE)
  if (outside > 0L) {
    warning(term_call, ": ", outside, " fitting value(s) lie outside the boundary ",
            "knots; the spline is extrapolated as a cubic polynomial there.",
            call. = FALSE)
  }
  invisible(NULL)
}

#' Warn when prediction values fall outside B-spline boundary knots
#'
#' A cubic B-spline is extrapolated beyond its boundary knots as the cubic
#' polynomial of the outermost segment, which can change quickly. Predicted
#' values are left unchanged; only a warning naming the term and its fitted
#' boundary range is issued. Restricted cubic splines are linear beyond their
#' boundary knots and are not checked. No warning is issued when the selected
#' model uses no cubic B-spline column (linear or zero-indicator only).
#' @param values Numeric predictor values in `newdata`.
#' @param spec Fitted spline specification.
#' @param term Predictor name used in the message.
#' @param selected_df Selected spline df: `NA` for exclusion, 0 for the zero
#'   indicator only, 1 for linear. `NULL` (older fits) keeps the warning.
#' @return `NULL`, invisibly.
#' @keywords internal
#' @noRd
warn_bspline_prediction_outside <- function(values, spec, term,
                                            selected_df = NULL) {
  if (!identical(spec$type, "bspline") || is.null(spec$boundary_knots)) {
    return(invisible(NULL))
  }
  # Linear and indicator-only selections are not cubic outside the knots.
  if (length(selected_df) == 1L &&
      (is.na(selected_df) || selected_df < 2L)) {
    return(invisible(NULL))
  }
  boundaries <- spec$boundary_knots
  # Exact zeros of a zero-handled term use the indicator, not the spline.
  if (isTRUE(spec$indicator)) values <- values[!is.na(values) & values != 0]
  outside <- sum(values < boundaries[[1L]] | values > boundaries[[2L]],
                 na.rm = TRUE)
  if (outside > 0L) {
    warning("bs(", term, "): ", outside, " newdata value(s) lie outside the ",
            "fitted boundary knots [", format(boundaries[[1L]], digits = 6),
            ", ", format(boundaries[[2L]], digits = 6), "]; predictions there ",
            "are cubic extrapolations and may be unstable.", call. = FALSE)
  }
  invisible(NULL)
}

#' Knots of the selected spline for one term
#'
#' Returns the knots that define the basis of the selected spline candidate,
#' on the original scale of the predictor. For `rcs()` these are all knots of
#' the selected nested set, including the two outer knots. For `bs()` they are
#' the interior knots of the selected set and the two boundary knots. Knots
#' are stored on the original scale because spline terms are fitted with
#' shift 0 and scale 1; the stored shift and scale are still undone here so
#' the result stays on the original scale if that changes.
#' @param fit A fitted `mfp2` object.
#' @param var Name of the predictor.
#' @return `NULL` when `var` is not a spline term, or when it was excluded or
#'   selected as a linear or zero-indicator-only term. Otherwise a data frame
#'   with columns `position` (knot location), `kind` (`"interior"` or
#'   `"boundary"`) and `type` (`"rcs"` or `"bspline"`).
#' @keywords internal
#' @noRd
get_knots <- function(fit, var) {
  spec <- spline_specs_from_fit(fit)[[var]]
  if (is.null(spec)) return(NULL)
  selected_df <- spline_selected_df_from_fit(fit)
  if (!var %in% names(selected_df)) return(NULL)
  selected <- selected_df[[var]]
  is_bspline <- identical(spec$type, "bspline")
  minimum_df <- if (is_bspline) 4L else 2L
  if (is.na(selected) || selected < minimum_df) return(NULL)
  if (is_bspline) {
    interior <- bspline_knot_sets(spec$knots)[[selected - 3L]]
    position <- c(spec$boundary_knots[[1L]], interior, spec$boundary_knots[[2L]])
  } else {
    position <- rcs_knot_sets(spec$knots)[[selected - 1L]]
  }
  kind <- rep("interior", length(position))
  kind[c(1L, length(position))] <- "boundary"
  transformations <- fit$transformations
  if (!is.null(transformations) && var %in% rownames(transformations)) {
    shift <- as.numeric(transformations[var, "shift"])
    scale <- as.numeric(transformations[var, "scale"])
    if (is.finite(shift) && is.finite(scale)) position <- position * scale - shift
  }
  data.frame(position = as.numeric(position), kind = kind,
             type = if (is_bspline) "bspline" else "rcs",
             stringsAsFactors = FALSE)
}

#' Add the selected spline knots to a term plot
#'
#' Draws thin grey vertical lines at the knots returned by `get_knots()`,
#' beneath the fitted curve. `rcs()` knots, and `bs()` interior knots, are
#' dashed; `bs()` boundary knots are dotted and lighter. Terms without knots
#' (FP, linear, factor, or spline terms selected as linear) are unchanged.
#' @param p A ggplot object.
#' @param model A fitted `mfp2` object.
#' @param term Name of the predictor.
#' @return The plot, with knot layers when the term has knots.
#' @keywords internal
#' @noRd
mfp2_plot_add_knots <- function(p, model, term) {
  knots <- get_knots(model, term)
  if (is.null(knots)) return(p)
  .data <- ggplot2::.data
  dashed <- knots[knots$type == "rcs" | knots$kind == "interior", , drop = FALSE]
  dotted <- knots[knots$type == "bspline" & knots$kind == "boundary", , drop = FALSE]
  if (nrow(dashed)) {
    p <- p + ggplot2::geom_vline(
      data = dashed, ggplot2::aes(xintercept = .data$position),
      colour = "grey55", linewidth = 0.3, linetype = "dashed"
    )
  }
  if (nrow(dotted)) {
    p <- p + ggplot2::geom_vline(
      data = dotted, ggplot2::aes(xintercept = .data$position),
      colour = "grey75", linewidth = 0.3, linetype = "dotted"
    )
  }
  p
}
