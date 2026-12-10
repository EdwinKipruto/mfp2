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
#' @return A human-readable coefficient label.
#' @keywords internal
#' @noRd
spline_column_label <- function(term, position, spec) {
  if (identical(spec$type, "bspline")) {
    bspline_column_label(term, position, spec)
  } else {
    rcs_column_label(term, position, spec$knots, spec$basis_terms)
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
  # The call must start the label or follow an operator, space, bracket, or a
  # single `:` (interaction); `pkg::bs(` from another package is not ours.
  grepl("(^|[^[:alnum:]._:]|[^:]:)(mfp2:::?)?(rcs|bs)\\(", labels)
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
#' boundary knots and are not checked.
#' @param values Numeric predictor values in `newdata`.
#' @param spec Fitted spline specification.
#' @param term Predictor name used in the message.
#' @return `NULL`, invisibly.
#' @keywords internal
#' @noRd
warn_bspline_prediction_outside <- function(values, spec, term) {
  if (!identical(spec$type, "bspline") || is.null(spec$boundary_knots)) {
    return(invisible(NULL))
  }
  boundaries <- spec$boundary_knots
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
