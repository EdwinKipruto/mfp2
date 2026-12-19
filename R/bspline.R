#' Build a provisional cubic B-spline formula term
#'
#' Internal constructor behind [bs()]. It validates the arguments, evaluates
#' a provisional basis and stores the settings as attributes; `mfp2()` then
#' places the fitted knots and rebuilds the basis. The user-facing rules are
#' documented in [bs()].
#' @param x Numeric predictor.
#' @param df Maximum number of spline coefficients, at least 4.
#' @param knots Optional vector of `df - 3` increasing interior knots.
#' @param boundary_knots Optional two increasing boundary knots.
#' @param catzero,spike,center Settings as in [bs()].
#' @return A provisional basis matrix carrying the `bspline_*` attributes.
#' @keywords internal
#' @noRd
bspline_term <- function(x, df = 6L, knots = NULL, boundary_knots = NULL,
                    catzero = FALSE, spike = FALSE, center = TRUE) {
  predictor_expr <- substitute(x)
  predictor_name <- if (is.symbol(predictor_expr)) as.character(predictor_expr) else
    paste(deparse(predictor_expr), collapse = " ")
  where <- paste0("bs(", predictor_name, ")")
  knots <- spline_knots_vector(knots, where)
  if (missing(df) && !is.null(knots)) df <- length(knots) + 3L
  if (!is.numeric(x) || !is.null(dim(x)) || is.factor(x)) {
    stop("`bs()` requires a numeric vector.", call. = FALSE)
  }
  df <- validate_spline_df(df, 4L, where)
  if (!is.logical(catzero) || length(catzero) != 1L || is.na(catzero) ||
      !is.logical(spike) || length(spike) != 1L || is.na(spike)) {
    stop("`catzero` and `spike` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("`center` must be TRUE or FALSE.", call. = FALSE)
  }
  if ((catzero || spike) && any(x < 0, na.rm = TRUE)) {
    stop("`catzero` and `spike` require a nonnegative predictor.", call. = FALSE)
  }
  if (!is.null(boundary_knots)) bspline_validate_boundaries(boundary_knots)
  if (!is.null(knots)) bspline_validate_knots(knots, df, boundary_knots)
  finite_x <- x[is.finite(x)]
  fitted_boundaries <- if (is.null(boundary_knots)) {
    if (!is.null(knots)) {
      # Provisional evaluation on one prediction row must also accommodate
      # supplied knots; fitted boundaries are resolved from the training rows.
      limits <- range(c(finite_x, knots))
      margin <- max(diff(limits), 1)
      limits + c(-margin, margin)
    } else if (length(finite_x) && min(finite_x) < max(finite_x)) {
      range(finite_x)
    } else {
      centre <- if (length(finite_x)) finite_x[[1L]] else 0
      c(centre - 1, centre + 1)
    }
  } else boundary_knots
  knot_observations <- if (catzero || spike) finite_x[finite_x > 0] else finite_x
  provisional_knots <- if (is.null(knots)) {
    tryCatch(bspline_default_knots(knot_observations, df, fitted_boundaries),
             error = function(e) {
               seq(fitted_boundaries[[1L]], fitted_boundaries[[2L]],
                   length.out = df - 1L)[-c(1L, df - 1L)]
             })
  } else knots
  basis <- bspline_basis(x, provisional_knots, fitted_boundaries,
                         indicator = catzero || spike)
  attr(basis, "bspline_name") <- predictor_name
  attr(basis, "bspline_is_symbol") <- is.symbol(predictor_expr)
  attr(basis, "bspline_df") <- as.integer(df)
  attr(basis, "bspline_supplied_knots") <- knots
  attr(basis, "bspline_boundary_knots") <- boundary_knots
  attr(basis, "bspline_catzero") <- catzero
  attr(basis, "bspline_spike") <- spike
  attr(basis, "bspline_center") <- center
  basis
}

#' Specify a Cubic B-Spline Term
#'
#' Use `bs()` inside an [mfp2()] formula to model a continuous predictor
#' with a cubic B-spline. `mfp2()` then selects among exclusion of the
#' predictor, a linear effect, and B-splines of increasing df, up to the
#' maximum set by `df`. In the matrix interface, use `bs_spec()` to describe
#' the same term as an entry of the `splines` argument.
#'
#' Each predictor can appear in only one of [fp()], [rcs()] or `bs()`.
#' Spline terms cannot be used in interactions and are not supported by
#' [mfpi()]. Inside an `mfp2()` formula, `bs()` always means this function,
#' even when the splines package is attached; see **Compatibility with the
#' `mfp`, `splines` and `rms` packages** in [mfp2()].
#'
#' @details
#' **Knots and df.** The spline is always cubic, and the model supplies its
#' own intercept. A cubic curve without knots therefore uses 3 degrees of
#' freedom (for x, x^2 and x^3), and each interior knot adds one more. A
#' B-spline with m interior knots thus uses m + 3 degrees of freedom, and
#' `bs()` takes this value as `df`. For example, `df = 6` allows at most 3
#' interior knots. With this default, `mfp2()` chooses among exclusion, a
#' linear effect, and B-splines with df 4, 5 or 6 (1, 2 or 3 interior
#' knots). There is no cubic candidate without knots, so the minimum is
#' `df = 4`. The global `df` argument of `mfp2()` does not apply to spline
#' terms.
#'
#' **Knot placement.** When knots are not given, the boundary knots are the
#' smallest and largest fitting values, and the interior knots are placed at
#' equally spaced quantiles of the values between them. The knots are placed
#' once, for the maximum `df`, and then held fixed. Simpler candidates use
#' subsets of these knots: interior knots are added from the middle
#' outwards, one at a time and on alternating sides. For example, with
#' `df = 6` and knots at the 25th, 50th and 75th percentiles, the `df = 4`
#' candidate uses the 50th percentile, the `df = 5` candidate adds the
#' 25th, and the `df = 6` candidate uses all three. Because each candidate
#' contains the knots of the simpler ones, the candidate models are nested
#' and the tests between them are valid.
#'
#' **Few distinct values.** With automatic knots, a predictor with fewer
#' than five distinct values (positive values with `catzero` or `spike`) is
#' modelled as linear, with a warning. Quantile knots that coincide are
#' merged, and a quantile knot that falls on a boundary knot is dropped.
#' This is common when many observations share the smallest or largest
#' value, such as many exact zeros. If the spline cannot be estimated on the
#' fitting rows, fewer knots are placed. In both cases the maximum `df` is
#' lowered, with a warning that gives the reason. Knots that you supply are
#' never changed; if they do not give a spline that can be estimated,
#' `mfp2()` stops with an error.
#'
#' **Zero values.** With `catzero` or `spike`, the predictor must be
#' nonnegative, and the spline describes the positive values only. The
#' automatic knots, including the boundary knots, are placed on the
#' positive values, and the spline is zero at exact zeros, so the zero group
#' is described by the indicator alone. With `spike = TRUE`, the candidate
#' without the indicator gives the zeros the value at which all spline
#' columns are zero. For a B-spline this value is generally not on the
#' fitted curve. Whether a predictor is eligible for spike-at-zero depends
#' on `min_saz_prop` in `mfp2()`. If it is not eligible, `spike` is turned
#' off with a warning, and the indicator is kept only if `catzero = TRUE`
#' was set.
#'
#' **Beyond the boundary knots.** Outside the boundary knots, the fitted
#' curve continues as the cubic polynomial of the outermost interval. Its
#' predictions beyond the range of the fitting data, including rows left
#' out by `subset`, can therefore change rapidly. [rcs()] is linear beyond
#' its boundary knots and may be preferable when you need to predict
#' outside the data. `predict()` gives a warning, naming the term and its
#' boundary knots, when `newdata` has values outside the boundary knots and
#' the selected function includes the spline. The predicted values are not
#' changed. There is no warning when the selected function is linear or only
#' the zero indicator.
#'
#' **Other points.** Spline terms are not shifted or scaled. If a predictor
#' has very large values but a small spread, the spline cannot be told apart
#' from the intercept and `mfp2()` stops with an error. In that case,
#' subtract a constant, such as the minimum, before modelling.
#'
#' **Matrix interface.** `bs_spec()` describes a column of `x` in
#' `mfp2(x, y, splines = ...)`. The short form `splines = c(age = "bspline")`
#' uses automatic knots and `df = 6`. A spline column can also be named in
#' `catzero_vars`, `spike_vars` and `force_max_fp_vars`, and in named
#' `select`, `alpha`, `center` and `keep` settings. It cannot be named in
#' `df`, `shift`, `scale`, `powers`, `zero_vars`, `acd_vars`,
#' `fixed_powers_vars` or `term_groups`.
#'
#' @param x A numeric predictor.
#' @param df Maximum degrees of freedom: 3 for the cubic curve plus one for
#'   each interior knot. The default is 6 (3 interior knots), or
#'   `length(knots) + 3` when `knots` are given. The minimum is 4 (one
#'   interior knot). In the matrix interface, set the maximum df of a spline
#'   column here, in `bs_spec()`; the global `df` argument of `mfp2()` does
#'   not apply to it.
#' @param knots Optional interior knots, given as a strictly increasing
#'   vector of `df - 3` values. A one-row or one-column matrix is used as a
#'   vector, without sorting; any other matrix gives an error.
#' @param boundary_knots Optional pair of increasing boundary knots. The
#'   default is the range of the fitting values, or of the positive fitting
#'   values with `catzero` or `spike`.
#' @param catzero If `TRUE`, add an indicator for `x = 0` whenever the term
#'   is kept in the model. Default `FALSE`.
#' @param spike If `TRUE`, request spike-at-zero selection, in which the
#'   spline and the zero indicator are selected separately. Default `FALSE`.
#' @param center If `TRUE` (the default), center the spline columns, as for
#'   [fp()]. Centering changes the intercept but not the fitted values.
#' @param alpha Significance level for comparing spline forms under p-value
#'   selection. Default `0.05`. This value overrides the global `alpha` of
#'   `mfp2()`.
#' @param select Significance level for keeping the predictor under p-value
#'   selection. Default `0.05`; use `1` to force inclusion. This value
#'   overrides the global `select` of `mfp2()`.
#' @param force_max If `TRUE`, keep the most complex spline allowed by `df`,
#'   together with its zero indicator if there is one, under every selection
#'   criterion. In the matrix interface, name the column in
#'   `force_max_fp_vars` instead.
#' @param ... Not used. Any other argument gives an error.
#'
#' @return For `bs()`, a matrix of B-spline columns for use as a formula
#'   term. `mfp2()` rebuilds it with the knots chosen for the fit and saves
#'   those knots for prediction. For `bs_spec()`, a specification for one
#'   entry of the `splines` argument of [mfp2()].
#'
#' @seealso [mfp2()] (section **Spline terms**), [rcs()], [fp()],
#'   [predict.mfp2()], [plot.mfp2()]
#'
#' @examples
#' # Select among exclusion, a linear effect, and B-splines with df 4, 5 or 6
#' # (1, 2 or 3 interior knots) for age.
#' fit <- mfp2(lpsa ~ bs(age, df = 6) + fp(cavol), data = prostate,
#'             verbose = FALSE)
#' fit$spline_selected_df
#' fit$spline_specs$age[c("knots", "boundary_knots")]
#'
#' # Interior knots supplied by the user; df is length(knots) + 3 = 5.
#' fit_knots <- mfp2(lpsa ~ bs(age, knots = c(60, 68)) + fp(cavol),
#'                   data = prostate, verbose = FALSE)
#' predict(fit_knots, newdata = prostate[1:3, ])
#'
#' # Matrix interface.
#' x <- as.matrix(prostate[c("age", "cavol", "weight")])
#' fit_matrix <- mfp2(x, prostate$lpsa,
#'                    splines = list(age = bs_spec(df = 5)),
#'                    verbose = FALSE)
#' fit_matrix$spline_selected_df
#' @export
bs <- function(x, df = 6L, knots = NULL, boundary_knots = NULL,
               catzero = FALSE, spike = FALSE, center = TRUE,
               alpha = 0.05, select = 0.05, force_max = FALSE, ...) {
  if (...length()) {
    extra <- names(match.call(expand.dots = FALSE)$...)
    if (is.null(extra)) extra <- rep("", ...length())
    if ("Boundary.knots" %in% extra) {
      stop("`bs()` has no argument `Boundary.knots`. Use `boundary_knots` ",
           "instead.", call. = FALSE)
    }
    extra[!nzchar(extra)] <- "(unnamed)"
    stop("Unused argument(s) in `bs()`: ", paste0("`", extra, "`", collapse = ", "),
         ".", call. = FALSE)
  }
  predictor_expr <- substitute(x)
  predictor_name <- if (is.symbol(predictor_expr)) as.character(predictor_expr) else
    paste(deparse(predictor_expr), collapse = " ")
  knots <- spline_knots_vector(knots, paste0("bs(", predictor_name, ")"))
  if (missing(df)) df <- if (is.null(knots)) 6L else length(knots) + 3L
  # As in fp(), the term-level levels are always stored and take precedence
  # over the global mfp2() values.
  alpha <- validate_spline_level(alpha, "alpha", "bs", predictor_name)
  select <- validate_spline_level(select, "select", "bs", predictor_name)
  validate_spline_force_max(force_max, "bs", predictor_name)
  basis <- bspline_term(x, df = df, knots = knots,
                   boundary_knots = boundary_knots,
                   catzero = catzero, spike = spike, center = center)
  attr(basis, "bspline_name") <- predictor_name
  attr(basis, "bspline_is_symbol") <- is.symbol(predictor_expr)
  attr(basis, "bspline_alpha") <- alpha
  attr(basis, "bspline_select") <- select
  attr(basis, "bspline_force_max") <- force_max
  basis
}

#' Validate B-spline boundary knots
#' @param boundaries Pair of boundary values.
#' @return The pair, invisibly; invalid pairs raise an error.
#' @keywords internal
#' @noRd
bspline_validate_boundaries <- function(boundaries) {
  if (!is.numeric(boundaries) || length(boundaries) != 2L ||
      anyNA(boundaries) || any(!is.finite(boundaries)) ||
      boundaries[[1L]] >= boundaries[[2L]]) {
    stop("`bs()` requires two finite, increasing boundary knots.", call. = FALSE)
  }
  invisible(boundaries)
}

#' Validate B-spline interior knots
#' @param knots Interior knot values.
#' @param df Requested number of spline coefficients.
#' @param boundaries Optional boundary knot pair.
#' @return The knots, invisibly; invalid locations raise an error.
#' @keywords internal
#' @noRd
bspline_validate_knots <- function(knots, df, boundaries = NULL) {
  if (!is.numeric(knots) || !is.null(dim(knots)) || length(knots) != df - 3L ||
      anyNA(knots) ||
      any(!is.finite(knots)) || any(diff(knots) <= 0) ||
      (!is.null(boundaries) &&
       (knots[[1L]] <= boundaries[[1L]] ||
        tail(knots, 1L) >= boundaries[[2L]]))) {
    stop("`bs()` needs `df - 3` increasing interior knots inside the boundaries.",
         call. = FALSE)
  }
  invisible(knots)
}

#' Choose fixed interior knots from fitting observations
#'
#' Knots are placed at equally spaced quantiles, `j / (K + 1)` for
#' `j = 1, ..., K` with `K = df - 3`, of the observations inside the
#' boundary knots; duplicate and boundary locations are dropped. Fewer than
#' five distinct fitting values is an error. Whether the spline is estimable
#' is decided on all fitting rows (including any outside the boundary knots)
#' with the intercept and any zero indicator; if not, equally spaced
#' quantiles with fewer interior knots are tried. The returned knots carry a
#' `reduction_reason` attribute when fewer were placed than requested.
#' Supplied knots do not use this function.
#' @param x Finite observations eligible to place interior knots.
#' @param df Requested maximum number of spline coefficients.
#' @param boundaries Boundary knot pair, based on all fitting values.
#' @param fitted_values All fitting values, including exact zeros when an
#'   indicator is used. Defaults to the knot-placement observations.
#' @param indicator Whether the fitted design includes an exact-zero indicator.
#' @return Sorted, distinct interior knots (possibly fewer than requested).
#' @keywords internal
#' @noRd
bspline_default_knots <- function(x, df, boundaries, fitted_values = x,
                                  indicator = FALSE) {
  # Force before filtering x: fitted_values must retain observations outside
  # the boundaries, since their extrapolated values also contribute to rank.
  fitted_values <- as.numeric(fitted_values)
  bspline_validate_boundaries(boundaries)
  # A spline needs at least five distinct fitting values (positive values
  # when exact zeros have their own indicator).
  spline_values <- fitted_values[is.finite(fitted_values)]
  if (indicator) spline_values <- spline_values[spline_values != 0]
  distinct_count <- length(unique(spline_values))
  if (distinct_count < 5L) {
    stop("Automatic B-spline knots need at least 5 distinct values; found ",
         distinct_count, ". Use a linear or categorical term instead.",
         call. = FALSE)
  }
  boundary_text <- paste0("[", format(boundaries[[1L]], digits = 6), ", ",
                          format(boundaries[[2L]], digits = 6), "]")
  x <- x[is.finite(x) & x >= boundaries[[1L]] & x <= boundaries[[2L]]]
  inside_distinct <- length(unique(x))
  if (!inside_distinct) {
    stop("No fitting values lie inside the boundary knots ", boundary_text,
         "; automatic knots cannot be placed. Supply `knots` or wider ",
         "boundary knots.", call. = FALSE)
  }
  # Interior knots are quantiles of the values inside the boundary knots, as
  # for splines::bs(). The largest estimable set is kept; the nested
  # candidates are subsets of it, so every candidate is estimable as well.
  found_interior <- FALSE
  reason <- NULL
  for (n in seq.int(df - 3L, 1L)) {
    probs <- seq_len(n) / (n + 1L)
    knots <- sort(unique(as.numeric(stats::quantile(x, probs, names = FALSE))))
    knots <- knots[knots > boundaries[[1L]] & knots < boundaries[[2L]]]
    if (!length(knots)) next
    found_interior <- TRUE
    if (length(knots) < n && is.null(reason)) {
      # Tied quantiles are merged, which lowers the maximum df.
      reason <- paste0("tied values inside the boundary knots ", boundary_text,
                       " give fewer distinct knot locations (", inside_distinct,
                       " distinct values inside)")
    }
    bspline_validate_knots(knots, length(knots) + 3L, boundaries)
    # A nested basis that cannot be constructed (numerically, for nearly
    # coincident knots) is treated like a rank-deficient design: retry with
    # fewer interior knots.
    terms <- tryCatch(bspline_basis_terms(knots, boundaries),
                      error = function(e) NULL)
    if (!is.null(terms)) {
      design <- cbind(1, bspline_basis(fitted_values, knots, boundaries,
                                      indicator = indicator, terms = terms))
      if (qr(design)$rank == ncol(design)) {
        if (!is.null(reason)) attr(knots, "reduction_reason") <- reason
        return(knots)
      }
    }
    if (is.null(reason)) {
      reason <- paste0("the larger spline is not estimable on the fitting rows (",
                       distinct_count, " distinct values, ", inside_distinct,
                       " inside the boundary knots ", boundary_text, ")")
    }
  }
  if (!found_interior) {
    stop("Automatic B-spline knots yielded no distinct interior location inside ",
         "the boundary knots ", boundary_text, ". Supply `knots` instead.",
         call. = FALSE)
  }
  stop_if_spline_offset_too_large(fitted_values, indicator, "B-spline")
  stop("Automatic B-spline knots do not yield an estimable spline on the fitting ",
       "rows, even with one interior knot (df = 4): ", distinct_count,
       " distinct values, ", inside_distinct, " inside the boundary knots ",
       boundary_text, ". Use a linear or categorical term, or supply different ",
       "knots.", call. = FALSE)
}

#' Specify the nested interior-knot sets
#'
#' A centred window grows by one knot per candidate; when it cannot be
#' centred exactly it sits one position lower. This is the same rule as
#' `rcs_knot_sets()` applied to interior knots, so every coefficient count
#' from 4 to the maximum is a candidate and each set contains the previous.
#' @param knots Sorted vector of fixed interior knots.
#' @return A list of knot subsets, smallest first, ending in all knots.
#' @keywords internal
#' @noRd
bspline_knot_sets <- function(knots) {
  count <- length(knots)
  sizes <- seq_len(count)
  lapply(sizes, function(size) {
    start <- (count - size) %/% 2L + 1L
    knots[seq.int(start, length.out = size)]
  })
}

#' Find B-spline columns that extend each smaller spline space
#'
#' Knot insertion makes the smaller spline space a subspace of the larger
#' one. On a dense fixed grid, choose independent B-spline columns after
#' the intercept and linear term. This yields one prefix per candidate without
#' treating raw `bs()` column prefixes as smaller-knot spline models.
#' @param knots Full set of fixed interior knots.
#' @param boundaries Fixed boundary knot pair.
#' @return A list of selected knot-set and column pairs.
#' @keywords internal
#' @noRd
bspline_basis_terms <- function(knots, boundaries) {
  knot_positions <- c(boundaries[[1L]], knots, boundaries[[2L]])
  # Sample every knot interval, including intervals too narrow to be hit by
  # a regular grid over the full range.
  grid <- sort(unique(c(
    seq(boundaries[[1L]], boundaries[[2L]], length.out = 101L),
    unlist(lapply(seq_len(length(knot_positions) - 1L), function(i) {
      seq(knot_positions[[i]], knot_positions[[i + 1L]], length.out = 7L)
    }))
  )))
  # Rescaling the linear column keeps rank checks stable when x is far from 0.
  independent <- cbind(1, (grid - boundaries[[1L]]) /
                           (boundaries[[2L]] - boundaries[[1L]]))
  rank <- qr(independent, tol = 1e-10)$rank
  terms <- list()
  for (subset in bspline_knot_sets(knots)) {
    candidate <- splines::bs(grid, knots = subset, degree = 3L,
                             Boundary.knots = boundaries, intercept = FALSE)
    for (column in seq_len(ncol(candidate))) {
      extended <- cbind(independent, candidate[, column])
      next_rank <- qr(extended, tol = 1e-10)$rank
      if (next_rank > rank) {
        independent <- extended
        rank <- next_rank
        terms[[length(terms) + 1L]] <- list(knots = subset, column = column)
      }
    }
    if (length(terms) != length(subset) + 2L) {
      stop("Unable to construct a nested B-spline basis from these knots.",
           call. = FALSE)
    }
  }
  terms
}

#' Evaluate the nested cubic B-spline basis
#' @param x Numeric predictor values.
#' @param knots Fixed full interior-knot vector.
#' @param boundaries Fixed boundary knots.
#' @param indicator Whether to append an exact-zero indicator.
#' @param terms Optional preselected basis-column descriptors.
#' @return A matrix with a linear column, hierarchical spline columns, and
#'   optionally a zero-indicator column.
#' @keywords internal
#' @noRd
bspline_basis <- function(x, knots, boundaries, indicator = FALSE, terms = NULL) {
  bspline_validate_boundaries(boundaries)
  bspline_validate_knots(knots, length(knots) + 3L, boundaries)
  if (is.null(terms)) terms <- bspline_basis_terms(knots, boundaries)
  basis <- matrix(NA_real_, length(x), length(terms) + 1L)
  basis[, 1L] <- x
  # Descriptors sharing a knot set select columns of the same full basis.
  # Evaluate that basis once, then release it before the next knot set.
  pending <- seq_along(terms)
  while (length(pending)) {
    knots_j <- terms[[pending[[1L]]]]$knots
    same <- vapply(terms[pending], function(term) identical(term$knots, knots_j),
                   logical(1L))
    positions <- pending[same]
    columns <- vapply(terms[positions], function(term) term$column, integer(1L))
    evaluated <- splines::bs(x, knots = knots_j, degree = 3L,
                             Boundary.knots = boundaries, intercept = FALSE,
                             warn.outside = FALSE)
    basis[, positions + 1L] <- evaluated[, columns, drop = FALSE]
    pending <- pending[!same]
  }
  colnames(basis) <- c("linear", paste0("nonlinear", seq_along(terms)))
  if (indicator) basis <- spline_add_zero_indicator(basis, x)
  basis
}

#' Recognize a standalone B-spline formula term
#' @param z Formula term labels.
#' @return A logical vector of matches.
#' @keywords internal
#' @noRd
is_bspline_term <- function(z) grepl("^(mfp2:::?)?bs\\(.*\\)$", z)

#' Label the selected B-spline form
#' @param df Selected coefficient count, or `NA` for exclusion.
#' @param indicator Whether the form includes a zero indicator.
#' @return A human-readable form label.
#' @keywords internal
#' @noRd
bspline_form_label <- function(df, indicator = FALSE) {
  if (is.na(df)) return("excluded")
  if (df == 0L) return("zero indicator only")
  label <- if (df == 1L) "linear" else sprintf("B-spline(df=%d)", df)
  if (indicator) paste0(label, " + zero indicator") else label
}

#' Label a fitted B-spline design column
#' @param term Original predictor name.
#' @param position Position in the full spline basis.
#' @param spec Fitted B-spline specification.
#' @param details Whether to include the fitted knots and B-spline column index.
#' @return A human-readable column label.
#' @keywords internal
#' @noRd
bspline_column_label <- function(term, position, spec, details = TRUE) {
  if (position == spec$df + 1L) return(sprintf("I(%s = 0)", term))
  if (position == 1L) return(term)
  label <- sprintf("BS_%d(%s", position - 1L, term)
  if (!details) return(paste0(label, ")"))
  basis_term <- spec$basis_terms[[position - 1L]]
  sprintf("%s; knots = c(%s); column = %d)", label,
          paste(format(basis_term$knots, digits = 15, trim = TRUE), collapse = ", "),
          basis_term$column)
}
