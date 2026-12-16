#' @rdname spline_terms
#' @section Restricted cubic spline terms:
#' `rcs()` specifies a nested restricted cubic spline in an `mfp2()` formula.
#' `df` is the maximum number of coefficients, including the linear term.
#' Knots include both boundary knots; hence `length(knots) == df + 1`.
#' `df = 1` is the linear term without knots: as for `fp(x, df = 1)`, only
#' its inclusion is tested, and `catzero`, `spike`, `select`, `alpha` and
#' `force_max` apply as for larger `df`.
#' When knots are omitted, knots follow the placement rules used by
#' `rms::rcs()`, without requiring rms or Hmisc, including its handling of
#' frequent extreme values (`options(fractied)`). One difference: if heavily
#' tied values force the alternative rule and it gives more knots than
#' requested, the two outer knots and the interior knots nearest the
#' standard quantiles are kept, so `df` is never exceeded. As in `rms`, with
#' fewer than 100 observations the outer knots move to the fifth smallest
#' and fifth largest values; when a frequent extreme value leaves fewer than
#' five other observations, `rms` stops with an error, whereas `mfp2()`
#' keeps the quantile knots. Knots are placed once for
#' the maximum `df` and held fixed. Simpler candidates use subsets of those
#' knots: both boundary knots are always kept and interior knots are added
#' from the middle outwards, one at a time, alternating sides. With an even
#' number of interior knots, the first set is the lower of the two middle
#' knots and the next adds the upper one. For `df = 4` with knots at the
#' 5th, 27.5th, 50th, 72.5th and 95th
#' percentiles, the `df = 2` candidate uses the 5th, 50th and 95th, and the
#' `df = 3` candidate adds the 27.5th. Each candidate's knots are a subset of
#' the next larger candidate's, so the candidate models are nested and the
#' closed-test comparisons are valid. The knots depend only on the predictor.
#' Because the design columns are arranged so each candidate is a column
#' prefix, individual spline coefficients are a reparameterisation of the
#' `rms::rcs()` basis; fitted values and predictions are unaffected.
#' Beyond the boundary knots the fitted function is a straight line, and
#' predictions there stay exactly linear however far they are from the data.
#' For `catzero` or `spike`, the predictor must be nonnegative and, as for
#' FP terms, the spline describes the positive values only: automatic knots
#' are calculated from positive fitting observations, and every spline column
#' is zero at exact-zero rows (before centering), whatever the knots, so the
#' zero group is described by the indicator alone.
#' With `spike = TRUE`, the candidate without the indicator gives the zero
#' group the value at which every spline column is zero, as for FP
#' spike-at-zero terms. For a restricted cubic spline this is the linear
#' lower tail of the curve extended to zero; for a B-spline it is generally
#' not a point on the curve. The comparison with that candidate therefore
#' depends on the spline type, whereas the model with the indicator treats
#' the zeros and the positive values as two separate subpopulations.
#' Spike eligibility
#' follows `min_saz_prop` in `mfp2()`; an ineligible spike request retains
#' `catzero` only if it was explicitly set.
#' If tied values yield fewer knots or the automatic basis is not estimable,
#' the effective maximum `df` is reduced with a warning, so the fitted `df`
#' can be lower than requested. Tied quantile knots are merged; this is
#' common when many observations share one value, such as many exact zeros.
#' For a predictor with many exact zeros, `catzero = TRUE` or `spike = TRUE`
#' places the knots on the positive values instead. Lower complexities
#' are retried down to `df = 2`. Supplied knots are never changed; if they do
#' not give an estimable spline on the fitting rows, `mfp2()` stops with an
#' error.
#' Automatic knots require at least five distinct values. Spline terms are
#' not shifted or scaled, so a predictor whose values are very large relative
#' to their spread (such as dates stored as seconds) cannot be separated from
#' the intercept; subtract a constant, such as the minimum, before modelling.
#' The predictor can be given by name in any position, as in
#' `rcs(df = 3, x = age)`. Spline terms must
#' appear as standalone formula terms (not in interactions) and are not
#' supported by [mfpi()].
#' The returned matrix also stores the predictor expression, requested `df`,
#' original knot argument, and zero-handling options as attributes so `mfp2()`
#' can resolve the fitted representation.
#' @param x A numeric predictor.
#' @param df Maximum number of spline coefficients.
#'   For `rcs()` and `rcs_spec()`: at least 1; defaults to 4, or to
#'   `length(knots) - 1` when `knots` are supplied. `df = 1` is linear in `x`
#'   (one column, no knots), so only inclusion is tested, as for
#'   `fp(x, df = 1)`.
#'   For `bs()` and `bs_spec()`: at least 4; defaults to 6, or to
#'   `length(knots) + 3` when `knots` are supplied.
#'   In the matrix interface this is the only way to set a spline's maximum
#'   df; the `df` argument of `mfp2()` applies to FP columns only.
#' @param knots Optional knots.
#'   For `rcs()` and `rcs_spec()`: the strictly increasing knot vector,
#'   including both boundary knots (`df + 1` knots); not used with `df = 1`.
#'   For `bs()` and `bs_spec()`: `df - 3` strictly increasing interior knots.
#'   A one-row or one-column matrix is used as a vector (its values are not
#'   sorted); a matrix with several rows and columns is an error.
#' @param center Center retained spline basis columns using the fitted-sample
#'   mean for continuous columns and the minimum for binary columns. Defaults
#'   to `TRUE`, as for `fp()`. Set to `FALSE` to leave the basis uncentered.
#'   Centering changes the intercept, not fitted values.
#' @param catzero Add an exact-zero indicator whenever the term is retained.
#'   The spline columns are then zero at exact zeros.
#' @param spike Select the spline and zero-indicator components separately.
#' @param alpha Significance level for comparisons between spline forms
#'   under p-value selection, as in [fp()]. Default `0.05`. For eligible
#'   spike-at-zero terms, also controls tests that remove components. As in
#'   [fp()], this term-level value takes precedence over the global `alpha`
#'   of `mfp2()`.
#' @param select Significance level for variable inclusion under p-value
#'   selection, as in [fp()]. Default `0.05`; use `1` to force inclusion.
#'   As in [fp()], this term-level value takes precedence over the global
#'   `select` of `mfp2()`. It does not control inclusion under AIC or BIC
#'   selection.
#' @param force_max If `TRUE`, keep the maximum spline (`df` columns), and
#'   its zero indicator with `catzero` or an eligible `spike`, under every
#'   selection criterion, as `fp(x, force_max_fp = TRUE)` does for FP terms.
#'   In the matrix interface, name the column in `force_max_fp_vars`.
#' @return For \code{rcs()}: A matrix with one row per observation, a linear column followed by
#'   nonlinear columns (up to `df - 1`), and an optional `catzero` column. The
#'   formula interface may rebuild it using the knots selected for the fit.
#' @references
#' Harrell, F. E., 2015. \emph{Regression Modeling Strategies}. 2nd edition.
#' Springer.
#' @seealso [mfp2()] (section **Spline terms**) for how the spline form is
#'   selected; [bs()] for cubic B-splines; [rcs_spec()] for the matrix
#'   interface; [predict.mfp2()] and [plot.mfp2()] for fitted curves.
#' @examples
#' # Select among removal, linear, and RCS with 3, 4, or 5 knots for age.
#' fit <- mfp2(lpsa ~ rcs(age, df = 4) + fp(cavol), data = prostate,
#'             verbose = FALSE)
#' fit$spline_selected_df
#' fit$spline_specs$age$knots
#'
#' # User-supplied knots; df is inferred as length(knots) - 1 = 4.
#' fit_knots <- mfp2(lpsa ~ rcs(age, knots = c(50, 60, 65, 70, 75)) +
#'                     fp(cavol), data = prostate, verbose = FALSE)
#' predict(fit_knots, newdata = prostate[1:3, ])
#'
#' # Contrast of the age effect against age 65, with confidence limits.
#' head(predict(fit, type = "contrasts", terms = "age",
#'              ref = list(age = 65))$age[, c("variable", "value", "lower", "upper")])
#' @export
rcs <- function(x, df = 4L, knots = NULL, catzero = FALSE, spike = FALSE,
                center = TRUE, alpha = 0.05, select = 0.05,
                force_max = FALSE) {
  predictor_expr <- substitute(x)
  # A symbol keeps its exact name, including non-syntactic names such as
  # `my x`; any other expression is recorded as text and rejected by mfp2().
  predictor_name <- if (is.symbol(predictor_expr)) as.character(predictor_expr) else
    paste(deparse(predictor_expr), collapse = " ")
  where <- paste0("rcs(", predictor_name, ")")
  knots <- spline_knots_vector(knots, where)
  if (missing(df) && !is.null(knots)) df <- length(knots) - 1L
  if (!is.numeric(x) || !is.null(dim(x)) || is.factor(x)) {
    stop("`rcs()` requires a numeric vector.", call. = FALSE)
  }
  df <- validate_spline_df(df, 1L, where)
  if (df == 1L && !is.null(knots)) {
    stop("`rcs()` with `df = 1` is linear in `", predictor_name,
         "` and takes no `knots`.", call. = FALSE)
  }
  if (!is.logical(catzero) || length(catzero) != 1L || is.na(catzero) ||
      !is.logical(spike) || length(spike) != 1L || is.na(spike)) {
    stop("`catzero` and `spike` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("`center` must be TRUE or FALSE.", call. = FALSE)
  }
  # As in fp(), the term-level levels are always stored and take precedence
  # over the global mfp2() values.
  alpha <- validate_spline_level(alpha, "alpha", "rcs", predictor_name)
  select <- validate_spline_level(select, "select", "rcs", predictor_name)
  validate_spline_force_max(force_max, "rcs", predictor_name)
  if ((catzero || spike) && any(x < 0, na.rm = TRUE)) {
    stop("`catzero` and `spike` require a nonnegative predictor.", call. = FALSE)
  }
  supplied_knots <- knots
  # Zero is handled by its own indicator, so it does not influence the
  # automatically chosen spline knots when either zero option is requested.
  knot_observations <- if (catzero || spike) x[x > 0 & !is.na(x)] else x
  if (df == 1L) {
    # df = 1 is the linear term, as fp(x, df = 1): one column and no knots.
    knots <- NULL
  } else if (is.null(knots)) {
    # model.frame() evaluates this wrapper on prediction rows too. If those
    # rows cannot support automatic knots, make a provisional valid basis;
    # predict.mfp2() replaces its columns using the knots saved at fitting.
    # Warnings are left to the fitted-row knot resolution in mfp2().
    knots <- tryCatch(suppressWarnings(rcs_default_knots(knot_observations, df)), error = function(e) {
      finite_observations <- x[is.finite(x)]
      fallback_centre <- if (length(finite_observations)) {
        finite_observations[[1L]]
      } else 0
      seq(fallback_centre - 1, fallback_centre + 1, length.out = df + 1L)
    })
  } else {
    rcs_validate_knots(knots, df)
  }
  basis <- rcs_basis(x, knots, indicator = catzero || spike)
  attr(basis, "rcs_name") <- predictor_name
  attr(basis, "rcs_is_symbol") <- is.symbol(predictor_expr)
  attr(basis, "rcs_df") <- as.integer(df)
  attr(basis, "rcs_supplied_knots") <- supplied_knots
  attr(basis, "rcs_catzero") <- catzero
  attr(basis, "rcs_spike") <- spike
  attr(basis, "rcs_center") <- center
  attr(basis, "rcs_alpha") <- alpha
  attr(basis, "rcs_select") <- select
  attr(basis, "rcs_force_max") <- force_max
  basis
}

#' Validate the force_max argument of rcs() or bs()
#'
#' @param value Supplied `force_max`.
#' @param display Constructor name used in the error hint.
#' @param var_name Predictor name used in the error hint.
#' @return `value`, invisibly.
#' @keywords internal
#' @noRd
validate_spline_force_max <- function(value, display, var_name) {
  validate_logical_vector(
    arg = value, name = "force_max", allowed_lengths = 1L, allow_null = FALSE,
    hint = sprintf("i This is the `force_max` argument inside %s(%s).",
                   display, var_name)
  )
  invisible(value)
}

#' Validate a term-level significance level of rcs() or bs()
#'
#' Mirrors the shape check that fp() applies to its `alpha` and `select`
#' (validate_scalar_fp()); the range is checked later by mfp2.default(), as
#' for fp() terms.
#' @param value Supplied `alpha` or `select`.
#' @param name Argument name.
#' @param display Constructor name used in the error hint.
#' @param var_name Predictor name used in the error hint.
#' @return `value`, invisibly validated.
#' @keywords internal
#' @noRd
validate_spline_level <- function(value, name, display, var_name) {
  validate_numeric_vector(
    arg = value, name = name, nvars = 1L, allow_null = FALSE, allow_na = FALSE,
    hint = sprintf("i This is the `%s` argument inside %s(%s).", name, display, var_name)
  )
  value
}

#' Check knot count, ordering, and finiteness
#'
#' The vector contains both boundary knots and must have one more entry than
#' the number of spline basis columns. An invalid vector raises an error.
#'
#' @param knots Numeric knot locations, including both boundary knots.
#' @param df Number of spline basis columns, including the linear column.
#' @return The validated knot vector, invisibly.
#' @keywords internal
#' @noRd
rcs_validate_knots <- function(knots, df) {
  if (!is.numeric(knots) || !is.null(dim(knots)) || length(knots) != df + 1L ||
      anyNA(knots) || any(!is.finite(knots)) ||
      any(diff(knots) <= 0)) {
    stop("`rcs()` needs `df + 1` finite, strictly increasing knots, including boundaries.",
         call. = FALSE)
  }
  invisible(knots)
}

#' Resolve estimable automatic restricted cubic spline knots
#'
#' Retains the usual knot-placement rules when the resulting fitted design is
#' estimable. Otherwise, retries lower maximum degrees of freedom down to two.
#' The rank check uses the same nested basis as fitting, together with the
#' intercept and any zero indicator, and depends only on predictor values.
#' @param x Observations eligible to place knots.
#' @param df Requested maximum number of spline basis columns.
#' @param fitted_values All fitting values, including zeros when an indicator
#'   is used. Defaults to the knot-placement observations.
#' @param indicator Whether to include an exact-zero indicator in the check.
#' @return A strictly increasing numeric knot vector, including boundaries.
#' @keywords internal
#' @noRd
rcs_default_knots <- function(x, df, fitted_values = x, indicator = FALSE) {
  fitted_values <- as.numeric(fitted_values)
  fitted_values <- fitted_values[is.finite(fitted_values)]
  found_knots <- FALSE
  for (candidate_df in seq.int(df, 2L)) {
    placement_warnings <- character(0L)
    knots <- withCallingHandlers(
      rcs_knot_locations(x, candidate_df),
      warning = function(w) {
        placement_warnings <<- c(placement_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    if (is.null(knots)) next
    found_knots <- TRUE
    # A nested basis that cannot be constructed (numerically, for nearly
    # coincident knots) is treated like a rank-deficient design: retry with
    # a lower maximum df.
    terms <- tryCatch(rcs_basis_terms(knots), error = function(e) NULL)
    if (is.null(terms)) next
    design <- cbind(1, rcs_basis(
      fitted_values, knots, indicator = indicator, terms = terms
    ))
    if (qr(design)$rank == ncol(design)) {
      # Report placement warnings only for the knots that will actually be
      # fitted. Callers report any reduction in the effective maximum df.
      for (text in placement_warnings) warning(text, call. = FALSE)
      return(knots)
    }
  }
  if (!found_knots) {
    stop("Automatic knots yielded fewer than three distinct locations.",
         call. = FALSE)
  }
  stop_if_spline_offset_too_large(fitted_values, indicator, "RCS")
  stop("Automatic RCS knots do not yield an estimable spline on the fitting rows. ",
       "Use a linear or categorical term, or supply different knots.", call. = FALSE)
}

#' Choose restricted cubic spline knot locations
#'
#' Uses finite observations and follows the knot-placement rules used by
#' `rms::rcs()`: choose inner distinct values when there are few, otherwise
#' use quantiles. The `fractied` option controls special handling of frequent
#' extreme values. After duplicate knots are removed, there may be fewer than
#' the requested `df + 1` knots; fewer than three returns `NULL` for retry.
#' If heavy ties
#' force Hmisc's alternative rule, a warning is issued; when that rule yields
#' more than `df + 1` knots, the outer knots and the interior knots nearest
#' the standard quantile positions are kept, so `df` is never exceeded.
#'
#' @param x Observations used to place knots; callers exclude zero when a
#'   separate zero indicator is requested.
#' @param df Requested maximum number of spline basis columns.
#' @return A strictly increasing numeric knot vector, including boundaries,
#'   or `NULL` when fewer than three distinct locations can be placed.
#' @keywords internal
#' @noRd
rcs_knot_locations <- function(x, df) {
  placement_observations <- x[is.finite(x)]
  observation_count <- length(placement_observations)
  requested_knot_count <- df + 1L
  if (observation_count < 6L) {
    stop("At least six observations are required for automatic RCS knots.",
         call. = FALSE)
  }
  distinct_observations <- sort(unique(placement_observations))
  if (length(distinct_observations) < 5L) {
    stop("Automatic RCS knots need at least 5 distinct values; found ",
         length(distinct_observations), ". Use a linear or categorical term instead.",
         call. = FALSE)
  }
  used_fallback <- FALSE
  standard_probabilities <- NULL
  # When few distinct values are available, use every interior value and
  # leave the observed minimum and maximum outside the knot vector.
  if (length(distinct_observations) - 2L <= requested_knot_count) {
    knots <- distinct_observations[-c(1L, length(distinct_observations))]
  } else {
    outer_probability <- if (requested_knot_count > 6L) {
      0.025
    } else if (requested_knot_count > 3L) {
      0.05
    } else 0.10
    standard_probabilities <- seq(outer_probability, 1 - outer_probability,
                                  length.out = requested_knot_count)
    fractied <- getOption("fractied", 0.05)
    if (!is.numeric(fractied) || length(fractied) != 1L ||
        is.na(fractied) || !is.finite(fractied)) {
      stop("`fractied` must be one finite numeric option.", call. = FALSE)
    }
    lower_reserved_knot <- upper_reserved_knot <- numeric(0L)
    remaining_knot_count <- requested_knot_count
    # When an extreme value is common but interior values are not, reserve
    # a knot just inside that extreme and exclude it from quantile placement.
    if (fractied > 0 && fractied < 1) {
      value_proportions <- as.numeric(table(placement_observations)) / observation_count
      if (max(value_proportions[-c(1L, length(value_proportions))]) < fractied) {
        if (value_proportions[[1L]] >= fractied) {
          lower_reserved_knot <- min(placement_observations[
            placement_observations > min(placement_observations)
          ])
          placement_observations <- placement_observations[
            placement_observations > lower_reserved_knot
          ]
          remaining_knot_count <- remaining_knot_count - 1L
        }
        if (value_proportions[[length(value_proportions)]] >= fractied) {
          upper_reserved_knot <- max(placement_observations[
            placement_observations < max(placement_observations)
          ])
          placement_observations <- placement_observations[
            placement_observations < upper_reserved_knot
          ]
          remaining_knot_count <- remaining_knot_count - 1L
        }
      }
    }
    if (remaining_knot_count == 1L) {
      knots <- stats::median(placement_observations)
    } else {
      # Quantiles place the remaining knots across the observations left
      # after any extreme-tie adjustment.
      quantile_probs <- if (remaining_knot_count == 2L) {
        seq(0.5, 1 - outer_probability, length.out = remaining_knot_count)
      } else {
        seq(outer_probability, 1 - outer_probability,
            length.out = remaining_knot_count)
      }
      knots <- as.numeric(stats::quantile(
        placement_observations, probs = quantile_probs, names = FALSE
      ))
      # Tied quantiles can leave too few locations. Try a finer grid; if
      # that still fails with a reserved lower knot, construct three knots.
      if (length(unique(knots)) < min(remaining_knot_count, 3L)) {
        used_fallback <- TRUE
        knots <- as.numeric(stats::quantile(
          placement_observations,
          probs = seq(outer_probability, 1 - outer_probability,
                      length.out = 2L * remaining_knot_count),
          names = FALSE
        ))
        if (length(lower_reserved_knot) && length(unique(knots)) < 3L) {
          midpoint <- if (length(upper_reserved_knot)) {
            (lower_reserved_knot + upper_reserved_knot) / 2
          } else stats::median(placement_observations)
          knots <- c(lower_reserved_knot, midpoint,
                     if (length(upper_reserved_knot)) upper_reserved_knot else
                       as.numeric(stats::quantile(placement_observations,
                                                  1 - outer_probability)))
        }
      }
      # For fewer than 100 remaining observations, use the
      # fifth values from the ends unless an extreme-tie knot was reserved.
      # Hmisc applies this rule without a lower limit and fails when an
      # extreme-tie knot leaves fewer than five values; keep the quantile
      # knots in that case.
      if (length(placement_observations) >= 5L &&
          length(placement_observations) < 100L) {
        sorted_observations <- sort(placement_observations)
        if (!length(lower_reserved_knot)) knots[[1L]] <- sorted_observations[[5L]]
        if (!length(upper_reserved_knot)) {
          knots[[remaining_knot_count]] <- sorted_observations[[
            length(sorted_observations) - 4L
          ]]
        }
      }
    }
    knots <- c(lower_reserved_knot, knots, upper_reserved_knot)
  }
  # Ties can lower the effective df; validation uses the number that remains.
  knots <- sort(unique(as.numeric(knots)))
  if (length(knots) < 3L) {
    return(NULL)
  }
  if (length(knots) > df + 1L) {
    # Hmisc's tie fallback can return more knots than requested; Hmisc then
    # uses them all. Honour the requested maximum instead: keep both outer
    # knots and, for each standard interior quantile position, the nearest
    # unused fallback knot. The choice depends only on x.
    targets <- as.numeric(stats::quantile(
      x[is.finite(x)], probs = standard_probabilities, names = FALSE
    ))[-c(1L, requested_knot_count)]
    pool <- knots[-c(1L, length(knots))]
    chosen <- numeric(0L)
    for (target in targets) {
      pick <- which.min(abs(pool - target))
      chosen <- c(chosen, pool[[pick]])
      pool <- pool[-pick]
    }
    knots <- sort(c(knots[[1L]], chosen, knots[[length(knots)]]))
  }
  if (used_fallback) {
    warning("Heavily tied values: the default knot rule could not place ",
            requested_knot_count, " knots, so an alternative rule was used. ",
            "Knots: ", paste(format(knots, digits = 6), collapse = ", "), ".",
            call. = FALSE)
  }
  rcs_validate_knots(knots, length(knots) - 1L)
  knots
}

#' Construct the restricted cubic spline design matrix
#'
#' The first column is the original predictor. Each subsequent column uses a
#' truncated cubic at one knot, adjusted with the final two knots so the
#' resulting spline is linear beyond the boundary knots. Columns use the same
#' normalization as the `rms`/`Hmisc` basis. With `terms` from
#' `rcs_basis_terms()`, the first `k` columns span the RCS on the `k`-th
#' nested knot set, so each candidate model is a column prefix; without
#' `terms`, prefixes of the ordinary basis are not nested candidates.
#'
#' @param x Numeric predictor values, with one matrix row per value.
#' @param knots Strictly increasing knots, including both boundary knots.
#' @param indicator Whether to append a column for exact zeros.
#' @param terms Optional nested column descriptors from `rcs_basis_terms()`.
#'   When supplied, nonlinear column `j` is column `terms[[j]]$column` of the
#'   restricted cubic basis on knots `terms[[j]]$knots`, so the first `k`
#'   columns span the RCS with that candidate's knots. When `NULL`, the
#'   ordinary `rms`/`Hmisc` columns on `knots` are returned (used by fits
#'   created before nested knot sets were introduced).
#' @return A numeric matrix with `length(knots) - 1` spline columns named
#'   `linear`, `nonlinear1`, and so on; when `indicator` is true, a final
#'   `catzero` column is appended. Missing predictor values yield missing rows.
#' @keywords internal
#' @noRd
rcs_basis <- function(x, knots, indicator = FALSE, terms = NULL) {
  if (!length(knots)) {
    # df = 1: the linear column only.
    basis <- matrix(x, ncol = 1L, dimnames = list(NULL, "linear"))
    if (indicator) basis <- spline_add_zero_indicator(basis, x)
    return(basis)
  }
  df <- length(knots) - 1L
  rcs_validate_knots(knots, df)
  if (!is.null(terms)) {
    if (length(terms) != df - 1L) {
      stop("Nested RCS column descriptors do not match the knots.", call. = FALSE)
    }
    basis <- matrix(NA_real_, length(x), df)
    basis[, 1L] <- x
    for (j in seq_along(terms)) {
      evaluated <- rcs_basis(x, terms[[j]]$knots)
      basis[, j + 1L] <- evaluated[, terms[[j]]$column + 1L]
    }
    colnames(basis) <- c("linear", paste0("nonlinear", seq_len(df - 1L)))
    if (indicator) basis <- spline_add_zero_indicator(basis, x)
    return(basis)
  }
  # The last two knots anchor the correction that makes each nonlinear
  # component linear beyond the boundary knots. The scale normalizes its
  # cubed distances to match the rms/Hmisc basis.
  last_knot <- knots[[length(knots)]]
  penultimate_knot <- knots[[length(knots) - 1L]]
  knot_width <- last_knot - knots[[1L]]
  knot_scale <- knot_width^(2 / 3)
  last_gap <- last_knot - penultimate_knot
  basis <- matrix(NA_real_, length(x), df)
  basis[, 1L] <- x

  beyond <- !is.na(x) & x > last_knot
  inside <- !is.na(x) & !beyond
  x_inside <- x[inside]
  tail_distance <- x[beyond] - last_knot
  for (j in seq_len(df - 1L)) {
    basis[inside, j + 1L] <- pmax((x_inside - knots[[j]]) / knot_scale, 0)^3 +
      ((penultimate_knot - knots[[j]]) * pmax((x_inside - last_knot) / knot_scale, 0)^3 -
       (last_knot - knots[[j]]) * pmax((x_inside - penultimate_knot) / knot_scale, 0)^3) /
      last_gap

    if (length(tail_distance)) {
      # Normalize distances before multiplying. The cubic normalization is
      # knot_width^2, so the boundary value keeps one factor of knot_width
      # and the derivative is already on the original x scale.
      to_last <- (last_knot - knots[[j]]) / knot_width
      to_penultimate <- (penultimate_knot - knots[[j]]) / knot_width
      relative_gap <- last_gap / knot_width
      value_at_last <- knot_width * (to_last * to_penultimate * (to_last + relative_gap))
      slope_at_last <- 3 * to_last * to_penultimate
      basis[beyond, j + 1L] <- value_at_last + slope_at_last * tail_distance
    }
  }
  colnames(basis) <- c("linear", paste0("nonlinear", seq_len(df - 1L)))
  if (indicator) basis <- spline_add_zero_indicator(basis, x)
  basis
}

#' Specify nested RCS knot sets for the candidate models
#'
#' Both boundary knots are always kept. Interior knots are taken as a
#' centred window that grows by one knot per candidate; when the window
#' cannot be centred exactly it sits one position lower. Each set therefore
#' contains the previous one, which makes the candidate spline spaces nested.
#' @param knots Full, strictly increasing knot vector including boundaries.
#' @return A list of knot vectors with 3, 4, ..., `length(knots)` knots.
#' @keywords internal
#' @noRd
rcs_knot_sets <- function(knots) {
  interior <- knots[-c(1L, length(knots))]
  count <- length(interior)
  lapply(seq_len(count), function(size) {
    start <- (count - size) %/% 2L + 1L
    c(knots[[1L]], interior[seq.int(start, length.out = size)],
      knots[[length(knots)]])
  })
}

#' Find RCS columns whose prefixes span each nested candidate
#'
#' For each candidate knot set (smallest first), choose one column of its
#' restricted cubic basis that is not already spanned by the intercept, the
#' linear term and earlier choices. Rank is assessed on a fixed grid that
#' samples every knot interval. Candidate `k` (with `k + 1` knots) is then the
#' first `k` columns of the assembled basis.
#' @param knots Full, strictly increasing knot vector including boundaries.
#' @return A list of `list(knots, column)` descriptors, one per nonlinear
#'   column, where `column` indexes the nonlinear columns of `rcs_basis()`.
#' @keywords internal
#' @noRd
rcs_basis_terms <- function(knots) {
  if (!length(knots)) return(list())
  rcs_validate_knots(knots, length(knots) - 1L)
  lower <- knots[[1L]]
  upper <- knots[[length(knots)]]
  width <- upper - lower
  grid <- sort(unique(c(
    seq(lower - 0.1 * width, upper + 0.1 * width, length.out = 101L),
    unlist(lapply(seq_len(length(knots) - 1L), function(i) {
      seq(knots[[i]], knots[[i + 1L]], length.out = 7L)
    }))
  )))
  # Rescale so rank decisions do not depend on the units of x.
  standardise <- function(v) {
    scale <- max(abs(v))
    if (scale > 0) v / scale else v
  }
  independent <- cbind(1, (grid - lower) / width)
  rank <- qr(independent, tol = 1e-10)$rank
  terms <- list()
  for (subset in rcs_knot_sets(knots)) {
    candidate <- rcs_basis(grid, subset)[, -1L, drop = FALSE]
    added <- FALSE
    for (column in seq_len(ncol(candidate))) {
      extended <- cbind(independent, standardise(candidate[, column]))
      next_rank <- qr(extended, tol = 1e-10)$rank
      if (next_rank > rank) {
        independent <- extended
        rank <- next_rank
        terms[[length(terms) + 1L]] <- list(knots = subset, column = column)
        added <- TRUE
        break
      }
    }
    if (!added) {
      stop("Unable to construct a nested RCS basis from these knots.",
           call. = FALSE)
    }
  }
  terms
}

#' Identify an RCS call in a formula term label
#'
#' Matches a whole `rcs(...)` label with an optional `mfp2::` or `mfp2:::`
#' prefix. This checks the label's shape; it does not parse its arguments.
#'
#' @param z Character vector of formula term labels.
#' @return A logical vector indicating which labels match.
#' @keywords internal
#' @noRd
is_rcs_term <- function(z) {
  grepl("^(mfp2:::?)?rcs\\(.*\\)$", z)
}

#' Describe the selected spline and zero-indicator components
#'
#' A missing `df` means the term was excluded; zero means only its zero
#' indicator was retained; one means a linear predictor. Larger values
#' describe a restricted cubic spline with that many columns.
#'
#' @param df Selected spline column count; `NA` for exclusion and zero for
#'   the zero-indicator-only form.
#' @param indicator Whether to add the zero-indicator suffix when `df > 0`.
#' @return A human-readable label for the selected form.
#' @keywords internal
#' @noRd
rcs_form_label <- function(df, indicator = FALSE) {
  if (is.na(df)) return("excluded")
  if (df == 0L) return("zero indicator only")
  spline_label <- if (df == 1L) "linear" else sprintf("RCS(df=%d)", df)
  if (indicator) paste0(spline_label, " + zero indicator") else spline_label
}

#' Label a fitted spline coefficient by its basis column
#'
#' The linear column keeps the predictor name. Nonlinear columns include
#' their position and the fitted knots; the optional final column denotes
#' the exact-zero indicator.
#'
#' @param term Original predictor name.
#' @param position One-based column position in the fitted design matrix.
#' @param knots Full knot vector used in the fit; position `length(knots)`
#'   identifies the optional zero-indicator column.
#' @param terms Optional nested column descriptors; when supplied, the label
#'   shows the knots of the candidate that introduced the column.
#' @param details Whether to include the fitted knots.
#' @return A human-readable column label.
#' @keywords internal
#' @noRd
rcs_column_label <- function(term, position, knots, terms = NULL, details = TRUE) {
  # The indicator follows the df spline columns; df = 1 has no knots.
  if (position == max(length(knots), 2L)) return(sprintf("I(%s = 0)", term))
  if (position == 1L) return(term)
  label <- sprintf("RCS_%d(%s", position - 1L, term)
  if (!details) return(paste0(label, ")"))
  column_knots <- if (is.null(terms)) knots else terms[[position - 1L]]$knots
  sprintf("%s; knots = c(%s))", label,
          paste(format(column_knots, digits = 15, trim = TRUE), collapse = ", "))
}
