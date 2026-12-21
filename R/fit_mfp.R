#' Function for fitting a model using the MFP, MFPA or spike-at-zero algorithm
#'
#' This internal function implements the Multivariable Fractional Polynomial (MFP),
#' MFP with Approximate Cumulative Distribution (MFPA), and spike-at-zero (SAZ)
#' algorithms. It is not exported and is intended to be called from \code{mfp2()}.
#' While most parameters are documented in \code{mfp2()}, their form may differ here.
#' The function does not perform argument checks and expects that all inputs
#' have been properly prepared by \code{mfp2()}.
#'
#' @param x A numeric design matrix with one row per observation and one or
#'   more raw columns per conceptual term. It excludes the intercept; categorical
#'   terms may already be expanded into dummy columns. Ordinary FP variables are
#'   assumed to be shifted and scaled; active ACD variables are shifted but use
#'   scale 1.
#' @param term_to_columns Named list mapping every conceptual term to the raw
#'   columns of \code{x} that represent it. Explicitly mapped entries are fixed
#'   linear design blocks, including a one-column mapping whose raw column name
#'   differs from the conceptual term. Identity singleton entries retain
#'   ordinary MFP behavior.
#' @param y A vector for the response variable or a \code{Surv} object.
#' @param weights A vector of observation weights of length nobs.
#' @param offset A vector of length nobs of offsets.
#' @param cycles An integer representing the maximum number of iteration cycles
#'   during which FP powers for all predictors are updated.
#' @param scale Named numeric vector with one scaling factor per conceptual
#'   term. For ordinary FP terms it is used to backscale the corresponding raw
#'   column or column block before the final fit. Active ACD terms use scale 1.
#' @param shift Named numeric vector with one shift per conceptual term. Shifting
#'   has already been applied upstream; the values are reordered to conform to
#'   \code{xorder} and stored in the returned object.
#' @param df Named numeric vector with one degrees-of-freedom setting per
#'   conceptual term. Explicitly mapped terms must have \code{df = 1}.
#' @param center Named logical vector with one centering setting per conceptual
#'   term.
#' @param center_method Optional named character vector with source-column
#'   centering rules. It is used by formula callers to distinguish factor
#'   contrasts from ordinary two-valued numeric predictors. Unspecified columns
#'   retain automatic centering.
#' @param family Resolved likelihood-GLM, negative-binomial, Cox, `survreg`, or
#'   Fine--Gray family specification supplied by the public interface.
#' @param family_string A character string representing the selected family,
#'   e.g., \code{"gaussian"}.
#' @param criterion One character value defining the selection criterion:
#'   \code{"pvalue"}, \code{"aic"}, or \code{"bic"}. It is validated and
#'   normalized at the fitting-engine boundary because \code{fit_mfp()} is also
#'   called directly by MFPI internals rather than exclusively through the
#'   public \code{mfp2()} methods.
#' @param select Named numeric vector with one significance threshold per
#'   conceptual term, used during backfitting to decide whether the term is
#'   retained.
#' @param alpha Named numeric vector with one functional-form significance
#'   threshold per conceptual term.
#' @param keep A character vector with names of variables to be kept in the
#'   model regardless of selection criteria.
#' @param xorder A string determining the visiting order of conceptual terms.
#'   For significance-based ordering, terms are ranked by leave-one-term-out
#'   likelihood-ratio tests from the resolved full linear reference model. A
#'   zero term contributes its positive-part column, while a catzero or retained
#'   spike term contributes the positive-part column plus its binary indicator.
#' @param powers Named list of permitted FP powers, one element per conceptual
#'   term. Explicitly mapped terms use the fixed linear power \code{1}.
#' @param method A character string specifying tie handling for Cox and
#'   Fine--Gray regression.
#' @param strata Optional normalized survival stratum. For Fine--Gray this has
#'   already been consumed during response expansion.
#' @param nocenter A numeric vector with values whose Cox/Fine--Gray design
#'   columns are not internally centered. See \code{survival::coxph()}.
#' @param acdx Named logical vector with one value per conceptual term,
#'   indicating which singleton continuous terms undergo the approximate
#'   cumulative distribution (ACD) transformation.
#' @param ftest Logical. If \code{TRUE} and \code{family = "gaussian"}, use an
#'   F-test rather than a chi-square likelihood-ratio test.
#' @param control A list with parameters for model fitting. See
#'   \code{survival::coxph()}, \code{survival::survreg()}, or \code{stats::glm()}.
#' @param zero Named logical vector with one value per conceptual term,
#'   indicating which singleton nonnegative terms treat exact-zero values as zero before
#'   FP transformation.
#' @param catzero Named logical vector with one value per conceptual term,
#'   indicating which nonnegative singleton terms also receive a binary
#'   exact-zero indicator.
#'   Internally, the structural-zero indicator is \code{I(x == 0)}; negative
#'   values are invalid.
#' @param spike Named logical vector with one value per conceptual term,
#'   indicating which nonnegative singleton terms are assessed using the SAZ
#'   algorithm, with `x == 0` defining the zero component and `x > 0` the
#'   positive component.
#' @param min_saz_prop Numeric in \eqn{(0, 0.5)}. Minimum required
#'   proportion in each component of a spike-at-zero covariate: the
#'   zero component and the positive component. A requested
#'   spike-at-zero variable is retained for SAZ modelling only if both component
#'   proportions are at least this value.
#' @param saz_pre_resolved Logical. If \code{TRUE}, spike-at-zero eligibility
#'   has already been resolved before shift/scale preprocessing by the caller.
#'   In that case, \code{fit_mfp()} does not call \code{reset_spike()} again.
#'   If \code{FALSE}, \code{fit_mfp()} performs a defensive late eligibility
#'   reset for internal callers that have not yet been updated.
#' @param force_max_fp Named logical vector with one value per conceptual term.
#'   If \code{TRUE}, forces selection of the most complex
#'   functional form allowed by \code{df} under p-value, AIC, or BIC selection,
#'   including the linear form when \code{df = 1}, and bypassing variable
#'   elimination and simpler-form comparisons. For an
#'   eligible spike-at-zero term, the forced result is the complete maximum SAZ
#'   representation (maximum positive-component form plus binary zero indicator),
#'   so the reduced-component comparisons in SAZ Stage 2 are not run.
#' @param has_offset logical indicating whether an offset was specified before
#' missing offsets were replaced by zeros internally.
#' @param verbose Logical. If \code{TRUE}, progress information is printed
#'   during fitting. Default \code{FALSE}.
#' @section Algorithm:
#' \enumerate{
#'   \item \strong{Pre-processing and structural-zero resolution.} ACD
#'     eligibility is resolved on the unre-coded design. The
#'     spike-to-catzero-to-zero hierarchy and any defensive SAZ reset are then
#'     applied, followed by SAZ df capping.
#'   \item \strong{Reference representation.} Final zero terms retain exact
#'     zeros and their positive values, and catzero/retained spike indicators
#'     are built once from \code{x == 0}. No negative-to-zero recoding occurs.
#'     These same objects are reused by the reference fit and backfitting.
#'   \item \strong{Full linear reference and variable ordering.} The full
#'     reference contains each conceptual term in its resolved linear starting
#'     form: ordinary x, positive-part x for zero terms, and positive-part x plus
#'     the structural-zero indicator for catzero/retained spike terms. Its fit
#'     statistics are retained as \code{linear_deviance},
#'     \code{linear_logl}, and \code{linear_df}. The family-specific
#'     \code{null_deviance} is taken from the retained final fit, whose null
#'     model uses the same response, weights, offset, and strata. For
#'     ascending/descending ordering, each conceptual term is removed as one
#'     block and compared with the full reference by a likelihood-ratio test.
#'     With \code{xorder = "original"} or one term, no reduced ordering fits
#'     are required.
#'   \item \strong{MFP backfitting cycles.} FP powers and spike decisions are
#'     updated iteratively via \code{find_best_fp_cycle()} until convergence or
#'     the maximum number of cycles is reached. Previously computed adjustment
#'     transformations are cached in \code{prev_adj_params} to avoid
#'     recomputation across cycles.
#'   \item \strong{Final transformation.} After convergence, \code{x} is
#'     backscaled (if \code{scale != 1}) to restore the shifted-but-not-scaled
#'     variable, then FP-transformed using the selected powers. Centering is
#'     applied and the already-built catzero indicators are retained or removed
#'     according to the final SAZ decision.
#'   \item \strong{Model fitting.} The final model is fitted on the transformed
#'     design matrix and returned as an \code{mfp2} object.
#' }
#'
#' @section Spike-at-zero handling:
#' In normal public calls, spike-at-zero eligibility should already have been
#' resolved before shift/scale preprocessing. This is necessary because variables
#' reset from SAZ to ordinary FP may need ordinary FP shifting rather than the
#' shift-to-zero behaviour used for active zero/catzero/spike variables.
#'
#' Inside \code{fit_mfp()}, the following operations are applied:
#' \enumerate{
#'   \item The cascade is enforced: \code{catzero[spike] <- TRUE} and
#'     \code{zero[catzero] <- TRUE}.
#'   \item If \code{saz_pre_resolved = FALSE}, \code{reset_spike()} is called as
#'     a defensive fallback for internal callers that have not resolved SAZ
#'     eligibility before preprocessing.
#'   \item Spike-specific proportions and positive-part df capping are evaluated
#'     directly with \code{x == 0} / \code{x > 0} predicates before model-matrix
#'     construction.
#'   \item For retained spike variables, the maximum FP degrees of freedom may
#'     be reduced according to the number of distinct positive values. This
#'     mirrors the ordinary MFP df-capping rule, but applies it to the positive
#'     continuous component rather than to the full variable including zeros.
#' }
#'
#' @return An object of class \code{"mfp2"} built from the final fitted
#'   GLM or survival model and augmented with MFP-specific metadata. In addition to
#'   the selected powers, transformation settings, and convergence information,
#'   the returned object contains three family-specific deviance values:
#'   \code{null_deviance}, \code{linear_deviance}, and
#'   \code{mfp_deviance}. For GLMs these are the null and residual deviances
#'   returned by the fitted GLM objects. For survival models they are minus
#'   twice the corresponding likelihoods. See \code{mfp2()}
#'   for the remaining components.
#'
#' @references
#' Sauerbrei, W. and Royston, P. (1999). Building multivariable prognostic
#' and diagnostic models: transformation of the predictors by using fractional
#' polynomials. \emph{Journal of the Royal Statistical Society: Series A},
#' 162, 71--94.
#'
#' Royston, P. and Sauerbrei, W. (2016). mfpa: Extension of mfp using the ACD
#' covariate transformation for enhanced parametric multivariable modeling.
#' \emph{The Stata Journal}, 16(1), 72--87.
#'
#' Lorenz, E., Jenkner, C., Sauerbrei, W., and Becher, H. (2017). Modeling
#' variables with a spike at zero: examples and practical recommendations.
#' \emph{American Journal of Epidemiology}, 185(8), 650--660.
#'
#' Lorenz, E., Jenkner, C., Sauerbrei, W., and Becher, H. (2019). Modeling
#' exposures with a spike at zero: simulation study and practical application
#' to survival data. \emph{Biostatistics & Epidemiology}, 3(1), 23--37.
#'
#' @seealso \code{mfp2()}, \code{find_best_fp_cycle()}, \code{reset_spike()}
#' @importFrom utils modifyList
#' @keywords internal
#' @noRd
fit_mfp <- function(x,
                    y,
                    weights,
                    offset,
                    cycles,
                    scale,
                    shift,
                    df,
                    center,
                    family,
                    family_string,
                    criterion,
                    select,
                    alpha,
                    keep,
                    xorder,
                    powers,
                    method,
                    strata,
                    nocenter,
                    acdx,
                    ftest,
                    control,
                    zero,
                    catzero,
                    spike,
                    min_saz_prop,
                    saz_pre_resolved = FALSE,
                    force_max_fp,
                    has_offset,
                    verbose,
                    term_to_columns = NULL,
                    fitter = "base",
                    center_method = NULL) {

  # fit_mfp() is the boundary of the reusable fitting engine. Public mfp2()
  # methods already use match.arg(), but MFPI and future internal callers can
  # invoke this function directly. Validate before touching any other required
  # argument so an invalid criterion cannot fall through a downstream switch()
  # to NULL and cause an unrelated indexing failure.
  if (!is.character(criterion) ||
      length(criterion) != 1L ||
      is.na(criterion) ||
      !nzchar(criterion)) {
    stop(
      "`criterion` must be one character value: 'pvalue', 'aic', or 'bic'.",
      call. = FALSE
    )
  }

  criterion <- tolower(criterion)

  if (!criterion %in% c("pvalue", "aic", "bic")) {
    stop(
      "`criterion` must be one of 'pvalue', 'aic', or 'bic'.",
      call. = FALSE
    )
  }

  # fit_mfp() implements the full MFP/MFPA/SAZ algorithm described in the
  # "Algorithm" section above: resolve ACD/zero/catzero/spike settings, build
  # the linear reference and visiting order, run backfitting cycles, then transform
  # and fit the final model. mfp2.default()/mfp2.formula() are expected to have
  # already validated and preprocessed all inputs: ordinary FP variables are
  # shifted/scaled, whereas active ACD variables are shifted with scale 1.

  if (is.null(term_to_columns)) {
    term_to_columns <- stats::setNames(as.list(colnames(x)), colnames(x))
  }

  variables_x <- names(term_to_columns)

  # A non-trivial mapping exists when a conceptual term either spans multiple
  # raw columns or maps to a single raw column with a different name. The latter
  # occurs for two-level factors and binary group dummies (for example,
  # `treatment` -> `treatment1`). Both cases require raw-column expansion.
  has_mapped_terms <- any(vapply(
    variables_x,
    function(term) {
      cols <- term_to_columns[[term]]
      length(cols) != 1L || !identical(cols[[1L]], term)
    },
    logical(1L)
  ))

  # Step 1: Resolve the family object -----------------------------------------
  # Resolve GLM family objects once for all repeated internal model fits.
  # Public mfp2.default() already does this, but keeping it here makes direct
  # internal calls to fit_mfp() avoid repeated stats::gaussian()/binomial()/
  # poisson() construction as well. Cox remains the character string "cox".
  family_fit <- resolve_fit_model_family(family)
  reference_dispersion <- if (identical(family_string, "gee"))
    family_fit$reference_dispersion else NULL
  qbic_penalty <- if (identical(family_string, "gee")) {
    if (is.null(family_fit$qbic_penalty)) "clusters" else
      match.arg(family_fit$qbic_penalty, c("clusters", "observations"))
  } else NULL
  if (identical(criterion, "pvalue") && !is.null(reference_dispersion)) {
    stop("`reference_dispersion` requires GEE AIC or BIC selection.",
         call. = FALSE)
  }

  # Initial df are reported after the reference model and visiting order have
  # been resolved. Before that point, keep all per-variable settings aligned to
  # `variables_x`, the conceptual-term order supplied to fit_mfp().

  # Step 2: Align settings and configure ACD on the unre-coded design ---------
  # Ordering is intentionally deferred until the structural-zero representation
  # is final. ACD eligibility must be resolved first because reset_acd() inspects
  # the unre-coded covariate values. Naming these vectors here is alignment only;
  # it does not change their conceptual-term order.
  df           <- stats::setNames(df,      variables_x)
  scale        <- if (!is.null(names(scale))) {
    scale[variables_x]
  } else {
    stats::setNames(scale, variables_x)
  }
  acdx         <- stats::setNames(acdx,    variables_x)
  zero         <- stats::setNames(zero,    variables_x)
  catzero      <- stats::setNames(catzero, variables_x)
  spike        <- stats::setNames(spike,   variables_x)
  force_max_fp <- stats::setNames(force_max_fp, variables_x)
  powers       <- powers[variables_x]

  variables_acd <- character(0L)

  # Requesting ACD forces df = 4 because FSPA evaluates the full FP1(p1, p2)
  # model space. Keep x unre-coded here so reset_acd() sees the same values used
  # to determine ACD eligibility.
  if (any(acdx)) {
    acdx          <- reset_acd(x, acdx)
    variables_acd <- names(acdx)[acdx]

    # Public mfp2() callers set active ACD variables to scale 1 before entering
    # fit_mfp(). Keep a defensive path for direct internal callers that supplied
    # a scaled working matrix: restore shifted, unscaled values before any
    # FP/ACD candidate or linear reference term is generated.
    # ACD should not be scaled but can be shifted, see mfpa paper
    acd_scaled <- variables_acd[scale[variables_acd] != 1]
    if (length(acd_scaled) > 0L) {
      x[, acd_scaled] <- sweep(
        x[, acd_scaled, drop = FALSE],
        2,
        scale[acd_scaled],
        "*"
      )
      scale[acd_scaled] <- 1
    }

    df[variables_acd] <- 4
  }

  # Step 3: Resolve spike/catzero/zero hierarchy and SAZ eligibility ----------
  # Preserve explicit user intent before applying the hierarchy. reset_spike()
  # uses these copies to restore zero/catzero settings when a requested spike
  # term is ineligible.
  user_catzero <- catzero
  user_zero    <- zero

  catzero[spike] <- TRUE    # spike implies catzero
  zero[catzero]  <- TRUE    # catzero implies zero

  # Public callers normally resolve SAZ eligibility before shift/scale
  # preprocessing. Keep the defensive reset for direct internal callers.
  if (!isTRUE(saz_pre_resolved) && any(spike)) {
    result <- reset_spike(
      x                      = x,
      spike                  = spike,
      user_catzero           = user_catzero,
      user_zero              = user_zero,
      min_saz_prop           = min_saz_prop
    )

    spike   <- result$spike
    catzero <- result$catzero
    zero    <- result$zero
  }

  # Retain the structural-zero share before x is physically recoded. This is
  # descriptive SAZ metadata, not a model-selection result.
  prop_zero <- calculate_saz_prop_zero(
    x = x,
    spike = spike,
    term_to_columns = term_to_columns
  )

  # For retained spike-at-zero variables, cap the maximum FP df using only the
  # positive component. The exact-zero/positive split must also be evaluated
  # before physical recoding.
  df <- cap_spike_df(
    x     = x,
    df    = df,
    spike = spike
  )

  # Step 4: Normalize exact-zero components in x once -------------------------
  # Apply the final zero flags after cascade/reset. The same nonnegative x is used
  # by the full linear reference, variable ordering, and all backfitting cycles;
  # no negative-to-zero recoding or ordering-specific copy is created.
  zero_x       <- zero
  zero_aligned <- if (has_mapped_terms) {
    stats::setNames(
      rep(unname(zero[names(term_to_columns)]), lengths(term_to_columns)),
      unlist(term_to_columns, use.names = FALSE)
    )[colnames(x)]
  } else {
    zero[colnames(x)]
  }
  cols_to_zero <- which(zero_aligned)

  if (length(cols_to_zero) > 0L) {
    for (j in cols_to_zero) {
      x[x[, j] == 0, j] <- 0
    }
  }

  # zero_x remains TRUE for zero-component terms. The cycle-level
  # transformation code still needs this flag to leave
  # structural zeros untouched when FP transformations are evaluated.

  # Step 5: Build catzero indicators once -------------------------------------
  # Build the binary structural-zero columns from exact-zero values, then reuse the
  # same matrices in the full linear reference and in backfitting. This avoids
  # calculating the indicator twice. Each active catzero term is a conceptual
  # two-component block: positive-part x plus I(original x == 0).
  catzero_mat_list <- stats::setNames(
    vector("list", length(catzero)),
    names(catzero)
  )

  catzero_terms <- names(catzero)[catzero]
  if (length(catzero_terms) > 0L) {
    for (v in catzero_terms) {
      columns <- term_to_columns[[v]]
      if (length(columns) != 1L) {
        stop(
          sprintf(
            "Internal error: catzero term '%s' must map to one design column.",
            v
          ),
          call. = FALSE
        )
      }

      column <- columns[[1L]]
      catzero_mat_list[[v]] <- matrix(
        as.integer(x[, column] == 0),
        ncol = 1L,
        dimnames = list(rownames(x), "catzero")
      )
    }
  }

  # Step 6: Fit the full linear reference and determine visiting order --------
  # The reference model now matches the resolved starting representation:
  #   ordinary term        -> x
  #   zero term            -> x+ (exact zero retained in Step 4)
  #   catzero/spike term   -> x+ + I(x == 0)
  # catzero indicators are passed as already-built blocks; order_variables()
  # only assembles the fit matrix and never recreates zero/catzero data.
  #
  # The full reference is fitted for every xorder because its linear-model fit
  # statistics are retained in the mfp2 object. Reduced leave-one-term-out fits
  # are needed only for ascending/descending significance ordering with more
  # than one term.
  ordering_result <- order_variables(
    xorder          = xorder,
    x               = x,
    term_to_columns = term_to_columns,
    catzero_blocks  = if (length(catzero_terms) > 0L) {
      catzero_mat_list
    } else {
      NULL
    },
    y               = y,
    family          = family_fit,
    family_string   = family_string,
    fitter          = fitter,
    weights         = weights,
    offset          = offset,
    strata          = strata,
    method          = method,
    control         = control,
    nocenter        = nocenter
  )

  variables_ordered <- ordering_result$variables_ordered
  linear_deviance   <- ordering_result$linear_deviance
  linear_logl       <- ordering_result$linear_logl
  linear_df         <- ordering_result$linear_df
  null_logl         <- ordering_result$null_logl

  # Step 7: Initialize powers and align all working objects to visiting order --
  # Only now is the visiting order known. Reorder every per-variable object and
  # the raw design columns together so subsequent code can index consistently.
  powers_current <- stats::setNames(
    as.list(rep(1, length(variables_ordered))),
    variables_ordered
  )

  alpha        <- stats::setNames(alpha,  variables_x)[variables_ordered]
  select       <- stats::setNames(select, variables_x)[variables_ordered]
  df           <- df[variables_ordered]
  center       <- stats::setNames(center, variables_x)[variables_ordered]
  shift        <- if (!is.null(names(shift))) {
    shift[variables_ordered]
  } else {
    stats::setNames(shift, variables_x)[variables_ordered]
  }
  scale        <- scale[variables_ordered]
  acdx         <- acdx[variables_ordered]
  zero         <- zero[variables_ordered]
  zero_x       <- zero_x[variables_ordered]
  catzero      <- catzero[variables_ordered]
  spike        <- spike[variables_ordered]
  force_max_fp <- force_max_fp[variables_ordered]
  powers       <- powers[variables_ordered]
  prop_zero    <- prop_zero[variables_ordered]
  catzero_mat_list <- catzero_mat_list[variables_ordered]

  spline_specs <- attr(term_to_columns, "spline_specs", exact = TRUE)
  term_to_columns <- term_to_columns[variables_ordered]
  attr(term_to_columns, "spline_specs") <- spline_specs
  raw_columns_ordered <- unlist(term_to_columns, use.names = FALSE)
  if (!identical(colnames(x), raw_columns_ordered)) {
    x <- x[, raw_columns_ordered, drop = FALSE]
  }
  if (!identical(colnames(x), raw_columns_ordered)) {
    stop(
      "Internal error: x column order does not match term_to_columns.",
      call. = FALSE
    )
  }

  # Active ACD terms start as a linear x component with no ACD component yet.
  # Their df was already forced to 4 in Step 2.
  if (any(acdx)) {
    variables_acd <- names(acdx)[acdx]
    powers_current[variables_acd] <- rep(
      list(c(1, NA_real_)),
      length(variables_acd)
    )
  }

  # `keep` forces variables into the final model regardless of their
  # backfitting significance level under the p-value criterion.
  if (!is.null(keep)) {
    select[names(select) %in% keep] <- 1
  }

  if (isTRUE(verbose)) {
    # `df` is the effective continuous FP/ACD search setting after all early
    # capping. For display, convert it to the df represented when selection
    # starts. Mapped fixed terms contribute one df per raw design column, and a
    # retained SAZ term contributes one additional structural-zero indicator df.
    n_logits <- mfp2_family_n_logits(family_fit, family_string)
    df_initial_display <- ifelse(
      df == 1L,
      n_logits,
      (df / 2L) * n_logits + df / 2L
    )

    mapped_display <- mapped_term_flags(term_to_columns)
    if (any(mapped_display)) {
      df_initial_display[mapped_display] <- lengths(
        term_to_columns[mapped_display]
      ) * n_logits
    }

    # Fixed-power terms estimate no powers: show their coefficient count.
    for (v in intersect(names(powers), variables_ordered)) {
      if (isTRUE(attr(powers[[v]], "mfp2_fixed", exact = TRUE))) {
        df_initial_display[[v]] <- length(powers[[v]]) * n_logits
      }
    }

    if (any(spike)) {
      df_initial_display[spike] <- df_initial_display[spike] + n_logits
    }

    message(sprintf(
      "Visiting order: %s",
      paste0(variables_ordered, collapse = ", ")
    ))

    df_text <- utils::capture.output(
      print(
        matrix(
          df_initial_display,
          nrow = 1,
          dimnames = list("df", variables_ordered)
        ),
        quote = FALSE
      )
    )

    message(
      "Initial degrees of freedom:\n",
      paste(df_text, collapse = "\n")
    )
  }

  # Spike decision initialisation. A spike term starts in the form used by the
  # full linear reference model that set the visiting order (Step 6) and by
  # stage 1 of the spike procedure: its continuous part plus I(x == 0)
  # (cont_binary). Until the term is first visited, the other terms are thus
  # adjusted for the zero group. Other terms use continuous_only, which means
  # standard handling without a spike decision.
  spike_decision <- stats::setNames(
    rep(saz_decision_codes[["continuous_only"]], length(variables_ordered)),
    variables_ordered
  )
  spike_decision[vapply(spike, isTRUE, logical(1L))] <-
    saz_decision_codes[["cont_binary"]]
  if (length(spline_specs) > 0L) {
    for (term in names(spline_specs)) {
      if (isTRUE(spline_specs[[term]]$spike)) {
        spike_decision[[term]] <- saz_decision_codes[["cont_binary"]]
      }
    }
  }
  searched_fp_current <- stats::setNames(
    rep(FALSE, length(variables_ordered)),
    variables_ordered
  )

  # Step 8: Cache ACD parameters and selection sample size --------------------
  # ACD parameters are estimated once per active variable and reused throughout
  # the backfitting cycles.
  acd_parameter <- lapply(names(acdx), function(v) {
    if (isTRUE(acdx[[v]])) {
      fit_acd(
        x      = x[, v],
        powers = powers[[v]],
        zero   = zero[[v]],
        fitter = fitter
      )
    } else {
      NULL
    }
  })
  names(acd_parameter) <- names(acdx)

  # Reference scale is a property of the full selection problem, not a focal
  # variable or cycle. The prepared family carries it to every GEE candidate.
  reference_info <- NULL
  if (identical(family_string, "gee")) {
    family_fit$prepared$qbic_n <- if (identical(qbic_penalty, "clusters"))
      family_fit$prepared$n_clusters else family_fit$prepared$nobs
    if (criterion %in% c("aic", "bic")) {
      reference_info <- if (is.null(reference_dispersion)) {
        estimate_reference_dispersion(
          x = x, y = y, family = family_fit, df = df, powers = powers,
          term_to_columns = term_to_columns, center = center, acdx = acdx,
          zero = zero_x, catzero = catzero, spike = spike,
          acd_parameter = acd_parameter, center_method = center_method,
          control = control
        )
      } else {
        list(dispersion = unname(reference_dispersion), powers = NULL)
      }
      family_fit$prepared$reference_dispersion <- reference_info$dispersion
    }
  }

  # Number of target events (Cox/Fine--Gray) or observations (other families),
  # used for AIC/BIC. Fine--Gray counts only the selected endpoint, not every
  # cause present in the original multi-state response.
  if (family_string == "cox") {
    status <- y[, ncol(y)]
    n_obs <- sum(!is.na(status) & status > 0)

    if (!is.finite(n_obs) || n_obs <= 0L) {
      stop(
        "Cox selection requires at least one observed event.",
        call. = FALSE
      )
    }
  } else if (family_string == "finegray") {
    n_obs <- family_fit$prepared$nevents
    if (!is.finite(n_obs) || n_obs <= 0L) {
      stop(
        "Fine-Gray selection requires at least one event of the selected type.",
        call. = FALSE
      )
    }
  } else if (family_string == "multinomial") {
    n_obs <- family_fit$prepared$effective_n
  } else if (family_string == "gee") {
    # QBIC penalises by the effective GEE sample size, i.e. the number of
    # independent clusters, not the number of observations.
    n_obs <- family_fit$prepared$n_clusters
    if (is.null(n_obs) || !is.finite(n_obs) || n_obs <= 1L) {
      stop("GEE selection requires at least two clusters.", call. = FALSE)
    }
  } else {
    n_obs <- dim(x)[1L]
  }

  # Step 9: Run MFP backfitting cycles until convergence ----------------------
  # A cycle is one complete pass through all variables (see find_best_fp_cycle()
  # documentation); convergence means neither the selected powers nor the SAZ
  # stage-2 decisions changed compared to the previous cycle.
  j         <- 1L
  converged <- FALSE

  prev_adj_params        <- vector("list", length = length(variables_ordered))
  names(prev_adj_params) <- variables_ordered

  # Reuse transformed predictor blocks across backfitting steps. Each
  # transform_cache[[v]] stores the transformed block for predictor v
  # and the power setting and spike decision used to create it. A later
  # step reuses the block if those settings have not changed.
  #
  # prev_adj_params is a fallback organized by the predictor currently
  # being updated. Neither cache saves a complete adjustment matrix for
  # every predictor; that would use roughly O(n * p^2) memory.
  # transform_cache is discarded when this fit_mfp() call ends.
  transform_cache <- setNames(
    vector("list", length(variables_ordered)),
    variables_ordered
  )

  # GEE fits are expensive and deterministic. When a later cycle revisits a
  # term with exactly the same adjustment state as its previous visit, the
  # whole FP search would be repeated with identical inputs and results.
  # find_best_fp_step() reuses the previous selector result in that case.
  # Restricted to GEE: some other fitters (e.g. nnet for multinomial models)
  # consume random numbers, so skipping a refit could change later results.
  # Spline steps use the same memo for every family except multinomial,
  # whose random starting weights make skipped refits change later results.
  fp_memo <- mfp2_family_is_gee(family_string) &&
    isTRUE(getOption("mfp2.gee_step_memo", TRUE))
  spline_memo <- length(spline_specs) > 0L &&
    !identical(family_string, "multinomial") &&
    isTRUE(getOption("mfp2.spline_step_memo", TRUE))
  step_memo <- if (fp_memo || spline_memo) {
    memo <- new.env(parent = emptyenv())
    memo$.fp_enabled <- fp_memo
    memo$.spline_enabled <- spline_memo
    memo
  } else {
    NULL
  }

  # The same candidates usually fail in every cycle. Show each distinct
  # skipped-candidate warning once per fit rather than once per cycle.
  seen_skip_warnings <- character(0L)
  muffle_repeated_skip_warning <- function(w) {
    msg <- conditionMessage(w)
    if (msg %in% seen_skip_warnings) {
      invokeRestart("muffleWarning")
    }
    seen_skip_warnings <<- c(seen_skip_warnings, msg)
  }

  while (!converged && j <= cycles) {
    if (verbose) {
      message(sprintf(
        "%s\nRunning MFP Cycle %d\n%s",
        strrep("-", 21), j, strrep("-", 21)
      ))
    }

    fit_best_cycle <- withCallingHandlers(find_best_fp_cycle(
      x               = x,
      term_to_columns = term_to_columns,
      y               = y,
      powers_current  = powers_current,
      searched_fp_current = searched_fp_current,
      df              = df,
      weights         = weights,
      offset          = offset,
      family          = family_fit,
      family_string   = family_string,
      fitter          = fitter,
      criterion       = criterion,
      select          = select,
      alpha           = alpha,
      keep            = keep,
      powers          = powers,
      ftest           = ftest,
      control         = control,
      rownames        = rownames(x),
      strata          = strata,
      nocenter        = nocenter,
      method          = method,
      acdx            = acdx,
      zero            = zero_x,
      catzero         = catzero_mat_list,  # named list of binary indicators
      spike           = spike,
      spike_decision  = spike_decision,
      acd_parameter   = acd_parameter,
      prev_adj_params = prev_adj_params,
      transform_cache = transform_cache,
      step_memo       = step_memo,
      force_max_fp    = force_max_fp,
      has_offset      = has_offset,
      n_obs           = n_obs,
      verbose         = verbose
    ), mfp2_skipped_candidates = muffle_repeated_skip_warning)

    powers_updated         <- fit_best_cycle$powers_current
    searched_fp_updated    <- fit_best_cycle$searched_fp_current
    spike_decision_updated <- fit_best_cycle$spike_decision
    prev_adj_params        <- fit_best_cycle$prev_adj_params
    transform_cache        <- fit_best_cycle$transform_cache

    # Compare powers after normalizing away the stored-but-inactive continuous
    # power of binary-only spike variables (spike_decision = 3), since that
    # power does not affect the fitted adjustment matrix and would otherwise
    # cause spurious non-convergence.
    powers_same <- identical(
      normalize_powers_for_convergence(
        powers_current,
        spike_decision
      ),
      normalize_powers_for_convergence(
        powers_updated,
        spike_decision_updated
      )
    )

    spike_same <- identical(
      spike_decision,
      spike_decision_updated
    )

    # Power 1 can come from either the fixed linear candidate or a searched
    # FP1 candidate. Check this flag too, so a change between those forms
    # does not count as convergence when the stored powers are unchanged.
    searched_fp_same <- identical(
      searched_fp_current,
      searched_fp_updated
    )

    # Store the results from the completed cycle before deciding whether another
    # cycle is required. This also ensures that the final cycle's results are
    # retained when the maximum number of cycles is reached.
    powers_current <- powers_updated
    searched_fp_current <- searched_fp_updated
    spike_decision <- spike_decision_updated

    converged <- powers_same && spike_same && searched_fp_same

    if (converged) {
      if (verbose) {
        message(sprintf(
          "MFP algorithm converged after %d cycle(s).",
          j
        ))
      }
    } else {
      j <- j + 1L
    }
  }

  if (!converged) {
    warning(
      sprintf("i No convergence after %d cycles.", cycles),
      " Results of the last iteration are reported.",
      call. = FALSE
    )
  }

  # Step 10: Apply the final FP/ACD transformation and centering --------------
  # Backscale x before final FP transformation so that coefficients are on
  # the phi(x + shift) scale, matching what a user would expect from mfp2().
  # Scaling was applied upstream for numerical stability during power selection
  # and has no effect on power selection itself.
  if (any(scale != 1)) {
    scale_for_columns <- if (has_mapped_terms) {
      stats::setNames(
        rep(unname(scale[names(term_to_columns)]), lengths(term_to_columns)),
        unlist(term_to_columns, use.names = FALSE)
      )
    } else {
      scale
    }
    x <- backscale_matrix(x, scale_for_columns)
  }

  # ACD parameters are estimated on shifted, unscaled predictors. New fits
  # therefore store scale = 1. The field is retained for compatibility with the
  # existing transformation and prediction helpers and with legacy model objects.
  acd_parameter_final <- acd_parameter

  for (v in names(acd_parameter_final)) {
    if (!is.null(acd_parameter_final[[v]])) {
      # Remove training-data ACD values. fit_acd() returns $acd as the
      # transformed training vector, but only beta0/beta1/power/shift/scale
      # are needed for apply_acd() during prediction. Keeping $acd wastes
      # memory and can cause confusion.
      acd_parameter_final[[v]]$acd <- NULL
      acd_parameter_final[[v]]$log_acd <- NULL
      acd_parameter_final[[v]]$shift <- 0
      acd_parameter_final[[v]]$scale <- 1
    }
  }

  # Retain only the selected prefix of each nested spline basis. Keep the
  # selected spline count separate from the named FP df settings: those
  # settings are still needed when assembling the final fit's metadata.
  spline_full_columns <- term_to_columns[names(spline_specs)]
  if (length(spline_specs) > 0L) {
    for (term in names(spline_specs)) {
      state <- powers_current[[term]]
      if (!all(is.na(state))) {
        spec <- spline_specs[[term]]
        spline_df <- as.integer(state[[1L]])
        cols <- if (spline_df == 0L) character(0L) else
          term_to_columns[[term]][seq_len(spline_df)]
        if (isTRUE(spec$indicator) &&
            (spline_df == 0L || !isTRUE(spec$spike) ||
             spike_decision[[term]] == saz_decision_codes[["cont_binary"]])) {
          cols <- c(cols, term_to_columns[[term]][[spec$df + 1L]])
        }
        term_to_columns[[term]] <- cols
      }
    }
  }
  if (has_mapped_terms) {
    expanded_final <- expand_term_metadata_to_columns(
      term_to_columns = term_to_columns,
      powers = powers_current,
      center = center,
      acdx = acdx,
      zero = zero,
      catzero = catzero,
      spike = spike,
      spike_decision = spike_decision,
      acd_parameter = acd_parameter_final
    )
    power_list_final <- expanded_final$powers
    center_final <- expanded_final$center
    acdx_final <- expanded_final$acdx
    zero_final <- expanded_final$zero
    catzero_final <- expanded_final$catzero
    spike_final <- expanded_final$spike
    spike_decision_final <- expanded_final$spike_decision
    acd_parameter_final_columns <- expanded_final$acd_parameter
  } else {
    power_list_final <- powers_current
    center_final <- center
    acdx_final <- acdx
    zero_final <- zero
    catzero_final <- catzero
    spike_final <- spike
    spike_decision_final <- spike_decision
    acd_parameter_final_columns <- acd_parameter_final
  }

  data_transformed <- transform_matrix(
    x                  = x,
    power_list         = power_list_final,
    center             = center_final,
    acdx               = acdx_final,
    acd_parameter_list = acd_parameter_final_columns,
    zero               = zero_final,
    catzero            = catzero_final,
    spike              = spike_final,
    reset_zero         = FALSE,
    spike_decision     = spike_decision_final,
    center_method      = center_method[names(power_list_final)]
  )

  # Update catzero for final metadata.
  # Final-time `catzero` is logical metadata. It should reflect whether a
  # *_bin column is present in the final design matrix.
  catzero_effective <- catzero

  for (v in names(catzero_effective)) {
    if (isTRUE(spike[[v]])) {
      if (as.integer(spike_decision[[v]]) ==
          saz_decision_codes[["continuous_only"]]) {
        # Spike continuous-only or null: no spike *_bin column.
        catzero_effective[[v]] <- FALSE
      } else if (as.integer(spike_decision[[v]]) ==
                 saz_decision_codes[["binary_only"]]) {
        # Spike binary-only: *_bin is the selected term.
        catzero_effective[[v]] <- TRUE
      }
    } else if (all(is.na(powers_current[[v]]))) {
      # Ordinary catzero is tied to the parent variable.
      # If the parent is eliminated, its ordinary *_bin column is absent too.
      catzero_effective[[v]] <- FALSE
    }
  }

  # Update catzero_list to match final effective catzero status
  for (v in names(catzero_effective)) {
    if (!isTRUE(catzero_effective[[v]])) {
      catzero_mat_list[[v]] <- NULL
    }
  }

  # Binary-only spike variables (spike_decision = 3) contribute no continuous
  # FP/ACD term to the final model, only the *_bin indicator handled above.
  # Their stored continuous power is no longer meaningful past this point, so
  # it is set to NA here to keep fp_powers/fp_terms metadata consistent with
  # the actual final design matrix.
  for (v in names(spike_decision)) {
    if (spike[v] && spike_decision[v] == saz_decision_codes[["binary_only"]]) {
      powers_current[[v]] <- NA
    }
  }

  # Step 11: Fit the final model and assemble the returned mfp2 object --------
  modelfit <- fit_model(
    x             = data_transformed$x_transformed,
    y             = y,
    family        = family_fit,
    family_string = family_string,
    fitter        = fitter,
    weights       = weights,
    offset        = offset,
    method        = method,
    strata        = strata,
    control       = control,
    rownames      = rownames(data_transformed$x_transformed),
    nocenter      = nocenter,
    fast          = FALSE,
    calculate_fit_statistics = TRUE,
    keep_fit      = TRUE,
    has_offset    = has_offset,
    # Reserve original predictor names in addition to transformed final-model
    # columns so package-created response/offset/strata helpers cannot reuse a
    # user-facing name such as y, offset_, or strata_.
    reserved_names = colnames(x)
  )

  # predict.coxph() expresses prediction offsets relative to the mean training
  # offset, independently of the covariate reference. This is final-model
  # metadata, so calculate it once here after the MFP backfitting cycles have
  # terminated and the final Cox model has been fitted. Internal candidate fits
  # do not need to calculate or store it.
  cox_offset_reference <- if (family_string %in% c("cox", "finegray")) {
    if (!isTRUE(has_offset)) {
      0
    } else if (identical(family_string, "finegray")) {
      unname(mean(offset[family_fit$prepared$row_map]))
    } else {
      unname(mean(offset))
    }
  } else {
    NULL
  }

  # fit_model() stores the exact relationship between transformed source
  # columns and fitted coefficient names for every full formula-based fit.
  transformed_to_model_columns <- modelfit$transformed_to_model_columns
  if (is.null(transformed_to_model_columns)) {
    stop(
      "Internal error: final model lacks transformed-to-model column metadata.",
      call. = FALSE
    )
  }

  # Use the retained final fit as the authoritative source of null deviance.
  # A fast GLM reference fit uses glm.fit(), whose provisional null.deviance
  # does not perform glm()'s required intercept-plus-offset null refit. The null
  # model depends on the response, weights, offset, and strata rather than the
  # selected predictor representation, so the final fit supplies the same
  # baseline without an additional diagnostic refit.
  null_deviance <- modelfit$null_deviance

  # The final fit also supplies the family-specific deviance for the selected
  # MFP model. For GLMs this is the residual deviance; for Cox models it is
  # minus twice the fitted partial log-likelihood.
  mfp_deviance <- modelfit$model_deviance

  # The full linear reference likelihood was computed once in Step 6 by order_variables().
  # Cox also supplies its null partial likelihood from that same fit.
  mfp_logl <- modelfit$logl
  mfp_df   <- modelfit$df

  # Assemble the mfp2 object: start from the glm/coxph fit object returned by
  # fit_model() and layer on MFP-specific metadata (selected powers, shift/
  # scale/center, zero/catzero/spike status, convergence, etc.) expected by
  # print.mfp2()/summary.mfp2()/predict.mfp2().
  metadata <- list(
    centers         = data_transformed$centers,
    acd_parameter   = data_transformed$acd_parameter,
    convergence_mfp = converged,
    null_deviance   = null_deviance,
    linear_deviance = linear_deviance,
    mfp_deviance    = mfp_deviance,
    null_logl       = null_logl,
    linear_logl     = linear_logl,
    linear_df       = linear_df,
    mfp_logl        = mfp_logl,
    mfp_df          = mfp_df,
    family_string   = family_string,
    criterion_mfp   = criterion,
    class_levels = if (identical(family_string, "multinomial")) {
      family_fit$prepared$levels
    } else NULL,
    reference_class = if (identical(family_string, "multinomial")) {
      family_fit$prepared$reference
    } else NULL,
    n_logits = mfp2_family_n_logits(family_fit, family_string),
    x_original = if (has_mapped_terms) {
      selected_terms <- names(powers_current)[
        !vapply(powers_current, function(p) all(is.na(p)), logical(1L)) |
          (spike & spike_decision == saz_decision_codes[["binary_only"]])
      ]
      x[
        , unlist(term_to_columns[selected_terms], use.names = FALSE),
        drop = FALSE
      ]
    } else {
      x[
        , names(powers_current[
          !sapply(powers_current, function(p) all(is.na(p))) |
            (spike & spike_decision == saz_decision_codes[["binary_only"]])
        ]),
        drop = FALSE
      ]
    },
    y_original = y,
    fp_terms = create_fp_terms(
      powers_current, acdx, df, select, alpha, criterion, zero,
      catzero_effective, spike, spike_decision,
      searched_fp = searched_fp_current,
      prop_zero = prop_zero,
      term_to_columns = term_to_columns,
      transformed_to_model_columns = transformed_to_model_columns,
      coefficients = modelfit$fit$coefficients,
      n_logits = mfp2_family_n_logits(family_fit, family_string)
    ),
    transformations = data.frame(
      shift = shift, scale = scale, center = center
    ),
    spline_specs       = spline_specs,
    spline_selected_df = vapply(names(spline_specs), function(term) {
      state <- powers_current[[term]]
      if (all(is.na(state))) NA_integer_ else as.integer(state[[1L]])
    }, integer(1L)),
    fp_powers       = powers_current,
    acd             = acdx,
    zero            = zero,
    catzero         = catzero_effective,
    catzero_list    = catzero_mat_list,
    spike           = spike,
    spike_dec       = spike_decision,
    transformed_to_model_columns =
      transformed_to_model_columns,
    transformed_column_to_source =
      data_transformed$transformed_column_to_source,
    transformed_column_component =
      data_transformed$transformed_column_component,
    transformed_column_zero_handled =
      data_transformed$transformed_column_zero_handled,
    transformed_column_centered =
      data_transformed$transformed_column_centered,
    cox_offset_reference = cox_offset_reference,
    fitter          = fitter,
    mfp2_control    = control,
    mfp2_nocenter   = list(value = nocenter)
  )

  fit <- modelfit$fit
  fit[names(metadata)] <- metadata
  fit$rcs_specs <- Filter(function(spec) identical(spec$type, "rcs"), spline_specs)
  fit$bspline_specs <- Filter(function(spec) identical(spec$type, "bspline"), spline_specs)
  fit$rcs_selected_df <- fit$spline_selected_df[names(fit$rcs_specs)]
  fit$bspline_selected_df <- fit$spline_selected_df[names(fit$bspline_specs)]
  if (length(spline_specs) > 0L) {
    fit$fp_terms$spline_df <- rep(NA_integer_, nrow(fit$fp_terms))
    for (term in names(spline_specs)) {
      fit$fp_terms[term, "df_setting"] <- spline_specs[[term]]$df
      fit$fp_terms[term, "df_initial"] <-
        (spline_specs[[term]]$df + as.integer(spline_specs[[term]]$indicator)) * fit$n_logits
      fit$fp_terms[term, "spline_df"] <- fit$spline_selected_df[[term]]
      # Public zero-indicator metadata describes the selected design, while
      # the spline spec retains the eligible candidate components. Record spike
      # eligibility separately, as for FP terms, even if a component was dropped.
      spec <- spline_specs[[term]]
      indicator_selected <- isTRUE(fit$fp_terms[term, "selected"]) &&
        isTRUE(spec$indicator) &&
        spline_full_columns[[term]][[spec$df + 1L]] %in% term_to_columns[[term]]
      fit$fp_terms[term, "catzero"] <- indicator_selected
      fit$catzero[[term]] <- indicator_selected
      fit$fp_terms[term, "spike"] <- isTRUE(spec$spike)
      fit$spike[[term]] <- isTRUE(spec$spike)
      if ("prop_zero" %in% names(fit$fp_terms)) {
        fit$fp_terms[term, "prop_zero"] <- if (isTRUE(spline_specs[[term]]$spike) &&
                                               !is.null(spline_specs[[term]]$prop_zero)) {
          spline_specs[[term]]$prop_zero
        } else NA_real_
      }
      power_cols <- grep("^power[0-9]+$", names(fit$fp_terms), value = TRUE)
      fit$fp_terms[term, power_cols] <- NA_real_
    }
  }

  # Fixed-power terms estimate no powers: report the coefficient df only.
  fixed_terms <- names(Filter(function(p) isTRUE(attr(p, "mfp2_fixed", exact = TRUE)), powers))
  fit$fp_terms$fixed_powers <- rownames(fit$fp_terms) %in% fixed_terms
  for (term in intersect(fixed_terms, rownames(fit$fp_terms))) {
    m <- length(powers[[term]])
    indicator <- isTRUE(fit$fp_terms[term, "catzero"]) || isTRUE(fit$fp_terms[term, "spike"])
    fit$fp_terms[term, "df_initial"] <- (m + as.integer(indicator)) * fit$n_logits
    # A retained fixed term counts its fitted coefficients: one per kept
    # power plus a retained zero indicator, per logit. (Subtracting the power
    # df from calculate_df() double-counted a fixed power of 1, which has no
    # search df there.) Binary-only and dropped terms keep calculate_df().
    if (isTRUE(fit$fp_terms[term, "selected"]) && !is.na(fit$fp_terms[term, "power1"])) {
      power_cols <- grep("^power[0-9]+$", names(fit$fp_terms), value = TRUE)
      m_kept <- sum(!is.na(unlist(fit$fp_terms[term, power_cols])))
      indicator_kept <- isTRUE(fit$fp_terms[term, "catzero"])
      fit$fp_terms[term, "df_final"] <- (m_kept + as.integer(indicator_kept)) * fit$n_logits
    }
  }

  # Store the complete conceptual-term lookup for every fit. Identity mappings
  # are required by prediction just as explicit categorical mappings are, and
  # keeping one invariant avoids reconstructing term structure downstream.
  fit$term_to_columns <- term_to_columns
  fit$nobs <- NROW(y)
  if (identical(family_string, "gee")) {
    fit$reference_dispersion <- if (!is.null(reference_info))
      reference_info$dispersion else NULL
    fit$reference_dispersion_source <- if (is.null(reference_info)) NULL else
      if (is.null(reference_dispersion)) "estimated" else "supplied"
    fit$reference_powers <- if (!is.null(reference_info))
      reference_info$powers else NULL
    fit$qbic_penalty <- qbic_penalty
    search_df <- mfp2_fp_search_df(powers_current, searched_fp_current)
    fit$mfp_selection_df <- mfp_df + search_df
    fit$mfp_selection_score <- gee_final_selection_score(
      modelfit,
      criterion = criterion,
      n_clusters = n_obs,
      df_additional = search_df
    )
    if (criterion %in% c("aic", "bic")) {
      fit$linear_selection_score <- -2 * linear_logl /
        reference_info$dispersion + if (identical(criterion, "aic"))
          2 * linear_df else log(family_fit$prepared$qbic_n) * linear_df
    }
  }
  if (identical(family_string, "cox")) {
    fit$nevents <- sum(y[, NCOL(y)] > 0, na.rm = TRUE)
  } else if (identical(family_string, "finegray")) {
    fit$nevents <- family_fit$prepared$nevents
  }

  class(fit) <- c("mfp2", class(fit))
  fit
}

#' Run one MFP cycle
#'
#' Visits each term once. A term may use one or more columns of `x`.
#'
#' @details
#' Each step selects a form for one term while adjusting for the current forms
#' of the other terms. The selected form is updated right away, so later steps
#' use it. Terms removed in an earlier cycle are checked again.
#'
#' The selection method depends on `criterion` and `force_max_fp`. P-value
#' selection can use closed tests; AIC and BIC compare model scores.
#'
#' `fit_mfp()` creates exact-zero indicators before the cycle. A `catzero` term
#' is assessed with its continuous component and indicator together.
#' Spike-at-zero selection may keep either component or both.
#'
#' @inheritParams fit_mfp
#' @param powers_current Named list of current power states for all terms,
#'   including the term being assessed. Updated after each step.
#' @param searched_fp_current Named logical vector showing whether each form
#'   came from an FP search rather than the fixed linear candidate.
#' @param catzero Named list with one entry per term. Each entry is an
#'   exact-zero indicator matrix or `NULL`.
#' @param acd_parameter Named list of ACD parameters. Terms without an ACD
#'   transformation have `NULL` entries.
#' @param spike_decision Named vector giving each term's spike-at-zero choice:
#'   `1` keeps both components, `2` keeps the continuous component, and
#'   `3` keeps the binary indicator.
#' @param rownames Row names passed to model fitting when needed.
#' @param prev_adj_params Cache of adjustment data from earlier steps.
#' @param transform_cache Cache of transformed term data shared across steps.
#' @param has_offset Whether the caller supplied an offset.
#' @param n_obs Sample size used for selection. This is usually the number of
#'   rows; it is the event count for Cox and Fine-Gray models, the effective
#'   observation count for multinomial models, and the cluster count for GEE.
#'
#' @return A list with updated `powers_current`, `searched_fp_current`,
#'   `spike_decision`, `prev_adj_params`, and `transform_cache`.
#' @keywords internal
#' @noRd
find_best_fp_cycle <- function(x,
                               y,
                               powers_current,
                               df,
                               weights,
                               offset,
                               family,
                               family_string,
                               criterion,
                               select,
                               alpha,
                               keep,
                               powers,
                               method,
                               strata,
                               verbose,
                               ftest,
                               control,
                               rownames,
                               nocenter,
                               zero,
                               catzero,
                               spike,
                               spike_decision,
                               acd_parameter,
                               acdx,
                               prev_adj_params,
                               transform_cache = NULL,
                               step_memo = NULL,
                               force_max_fp,
                               searched_fp_current,
                               has_offset,
                               n_obs,
                               term_to_columns = NULL,
                               fitter = "base"
) {

  if (is.null(term_to_columns)) {
    term_to_columns <- stats::setNames(as.list(colnames(x)), colnames(x))
  }

  # Visit terms in the order of names(powers_current). fit_mfp() sets this
  # order from xorder, and it stays the same across cycles.
  x_names <- names(powers_current)

  # Visit each term once, adjusting for the current forms of all other terms.
  # After each step, update its selected powers and spike decision. Later steps
  # in this cycle therefore use the new results from earlier terms
  # (Gauss–Seidel backfitting).
  for (xi in x_names) {
    # Select xi's form using the chosen criterion, while adjusting for the
    # current forms of all other terms. Their forms stay fixed during this step.
    fit_best_fp_step <- find_best_fp_step(
      x = x, # raw columns are resolved through term_to_columns
      term_to_columns = term_to_columns,
      y = y,
      xi = xi,
      powers_current = powers_current,
      weights = weights,
      offset = offset,
      df = df[xi],
      select = select[xi],
      alpha = alpha[xi],
      keep = keep,
      family = family,
      family_string = family_string,
      fitter = fitter,
      criterion = criterion,
      powers = powers,
      method = method,
      strata = strata,
      ftest = ftest,
      control = control,
      rownames = rownames,
      nocenter = nocenter,
      acdx = acdx,
      zero = zero,
      catzero = catzero,
      spike = spike,
      spike_decision = spike_decision,
      acd_parameter = acd_parameter,
      prev_adj_params = prev_adj_params,
      transform_cache = transform_cache,
      step_memo = step_memo,
      force_max_fp = force_max_fp,
      has_offset   = has_offset,
      n_obs        = n_obs,
      verbose = verbose
    )
    # Explicitly mapped terms have one conceptual linear/null state even when
    # a binary factor contributes only one non-identity dummy column.
    power_best <- fit_best_fp_step$power_best
    if (term_uses_column_mapping(xi, term_to_columns[[xi]]) &&
        !xi %in% names(attr(term_to_columns, "spline_specs", exact = TRUE))) {
      power_best <- if (all(is.na(power_best))) NA_real_ else 1
      fit_best_fp_step$searched_fp <- FALSE
    }

    # Update powers_current and spike_decision in place so that the next
    # variable in this loop (and the next cycle) sees xi's latest result.
    powers_current[[xi]] <- power_best
    searched_fp_current[[xi]] <- isTRUE(fit_best_fp_step$searched_fp)
    spike_decision       <- fit_best_fp_step$spike_decision
    # Carry the run-scoped per-variable cache forward immediately so later
    # focal variables in this same cycle can reuse unchanged transformations.
    transform_cache      <- fit_best_fp_step$transform_cache
    # Cache xi's adjustment-variable transformations, keyed by xi, so the next
    # cycle can reuse unchanged per-variable blocks instead of recomputing them.
    #
    # Important memory rule: current_adj_params must contain data_adj/data_xi
    # while find_best_fp_step() is running because SAZ stage 2 reuses those
    # matrices. Once the focal-variable step is complete they are disposable.
    # Persisting the complete n x adjustment matrix for every xi makes
    # prev_adj_params scale approximately as O(n * p^2), so strip those two
    # focal-step matrices before carrying the cache into the next cycle.
    prev_adj_params[[xi]] <- compact_prev_adj_cache_entry(
      fit_best_fp_step$current_adj_params[[xi]]
    )
  }

  list(powers_current  = powers_current,
       searched_fp_current = searched_fp_current,
       spike_decision  = spike_decision,
       prev_adj_params = prev_adj_params,
       transform_cache = transform_cache)
}

#' Compact a focal-variable adjustment cache entry
#'
#' The active focal-variable step temporarily needs the assembled adjustment
#' matrix (`data_adj`) and, for SAZ stage 2, the selected focal design (`data_xi`).
#' Neither matrix is needed after that step has finished. Keeping them inside
#' `prev_adj_params` for every focal variable retains an n-by-p-scale matrix p
#' times and can therefore make cache memory grow approximately as O(n * p^2).
#'
#' This helper releases only those disposable whole-step matrices. The smaller
#' metadata and `data_adj_list` blocks are retained so the historical per-focal
#' fallback cache remains available when the shared `transform_cache` does not
#' contain a reusable entry.
#'
#' @param params_xi Adjustment-cache entry for one focal variable.
#' @return `params_xi` with `data_adj` and `data_xi` retained as explicit
#'   named `NULL` entries, so their large matrix payloads are released without
#'   exposing the cache to R's partial `$` matching.
#' @keywords internal
#' @noRd
compact_prev_adj_cache_entry <- function(params_xi) {
  if (is.null(params_xi)) {
    return(NULL)
  }

  # Keep explicit named NULL slots rather than removing the elements.
  #
  # This is important because `$` performs partial matching on lists. If the
  # `data_adj` element were removed while `data_adj_list` remained, an access
  # such as `params_xi$data_adj` could silently resolve to `data_adj_list` and
  # leak a list into code that requires a numeric matrix. Single-bracket list
  # assignment preserves the exact names while releasing the large matrices.
  params_xi["data_adj"] <- list(NULL)
  params_xi["data_xi"] <- list(NULL)
  params_xi
}

#' Normalize selected powers for comparison
#'
#' `fit_mfp()` uses this function to check convergence between cycles.
#' `build_adjustment_step()` uses it to decide whether cached transformations
#' can be reused.
#'
#' When a spike-at-zero term uses only its binary indicator
#' (`spike_decision = 3`), its continuous power does not affect the model.
#' This function replaces that power with `NA_real_` for comparison. It also
#' removes names from individual power vectors so they do not affect
#' `identical()`. The original `powers` list is unchanged.
#'
#' @param powers Named list of selected powers, keyed by term.
#' @param spike_decision Named vector or list of spike-at-zero decisions,
#'   keyed by term.
#' @return Named list with binary-only powers replaced by `NA_real_`
#'   and names removed from all other power vectors.
#' @keywords internal
#' @noRd
normalize_powers_for_convergence <- function(powers, spike_decision) {
  # For each variable, replace the stored power with NA if it is binary-only
  # spike (decision 3, where the continuous power is inert metadata), and
  # strip names from the power vector otherwise so that comparisons via
  # identical() aren't tripped up by incidental name differences.
  out <- Map(
    function(power, decision) {
      if (identical(
        as.integer(decision),
        saz_decision_codes[["binary_only"]]
      )) {
        NA_real_
      } else {
        # Spline steps store an integer df while FP powers are doubles;
        # compare values, not storage types.
        as.numeric(unname(power))
      }
    },
    powers,
    spike_decision[names(powers)]
  )

  names(out) <- names(powers)
  out
}

#' Count Extra Degrees of Freedom for FP Searches
#'
#' `fit_mfp()` uses this function when calculating the final GEE selection
#' score and storing `mfp_selection_df`.
#'
#' Counts one extra degree of freedom for each non-missing power in a term
#' selected from an FP search. This includes a searched FP1 with power 1.
#' Fixed linear and excluded terms add nothing. Binary-only spike terms
#' also add nothing because the caller marks them `searched_fp = FALSE`.
#'
#' @param powers Named list of selected powers, one entry per term.
#' @param searched_fp Named logical vector indicating which terms were
#'   selected from an FP search. Binary-only spike terms must be `FALSE`.
#' @return A single non-negative integer: the extra search degrees of freedom.
#' @keywords internal
#' @noRd
mfp2_fp_search_df <- function(powers, searched_fp) {
  if (is.null(names(powers)) || is.null(names(searched_fp)) ||
      anyDuplicated(names(powers)) || anyDuplicated(names(searched_fp)) ||
      !setequal(names(powers), names(searched_fp))) {
    stop(
      "Internal error: FP powers and search indicators must name the same terms.",
      call. = FALSE
    )
  }

  sum(vapply(names(powers), function(term) {
    if (!isTRUE(searched_fp[[term]])) return(0L)
    as.integer(sum(!is.na(powers[[term]])))
  }, integer(1L)))
}

#' Calculate Degrees of Freedom for a Selected Term
#'
#' `create_fp_terms()` uses this function to calculate each term's final
#' degrees of freedom (df). It later replaces the result for selected
#' multi-column terms with their fitted coefficient count.
#'
#' @param powers Numeric vector of selected powers. `NA` entries are ignored.
#' @param spike_decision One of `1` (continuous and binary), `2` (continuous
#'   only), or `3` (binary only).
#' @param catzero Whether a binary exact-zero indicator is included in the
#'   final term.
#' @param n_logits Number of outcome logits. Defaults to `1`.
#' @param searched_fp Whether the term came from an FP candidate search
#'   rather than the fixed linear candidate.
#'
#' @details
#' A binary-only term contributes `n_logits` df. Otherwise, a term with no
#' selected powers contributes zero df. A fixed linear term with power 1
#' contributes `n_logits` df.
#'
#' For other selected forms, each non-missing power contributes `n_logits`
#' coefficient df plus one search df. If `catzero` is `TRUE`, add `n_logits`
#' df for the binary indicator.
#'
#' @return A single non-negative integer giving the term's df.
#'
#' @examples
#' \dontrun{
#' calculate_df(c(1, 2), 2, FALSE)              # 4: two FP powers
#' calculate_df(1, 1, TRUE)                     # 2: linear + indicator
#' calculate_df(c(NA, NA), 2, FALSE)            # 0: excluded term
#' calculate_df(2, 3, TRUE)                     # 1: binary only
#' calculate_df(0.5, 2, TRUE)                   # 3: FP1 + indicator
#'
#' calculate_df(1, 2, FALSE, n_logits = 3)      # 3: fixed linear
#' calculate_df(1, 2, FALSE, n_logits = 3,
#'              searched_fp = TRUE)             # 4: searched FP1
#' calculate_df(c(1, 2), 2, FALSE,
#'              n_logits = 3, searched_fp = TRUE)# 8: 6 coefficients + 2 searches
#' calculate_df(1, 1, TRUE, n_logits = 3)       # 6: linear + indicator
#' calculate_df(2, 3, TRUE, n_logits = 3)       # 3: binary only
#' }
#' @keywords internal
#' @noRd
calculate_df <- function(powers, spike_decision, catzero = FALSE,
                         n_logits = 1L, searched_fp = FALSE) {

  # Step 1: Validate scalar inputs -----------------------------------------
  if (length(spike_decision) != 1L ||
      is.na(spike_decision) ||
      !(as.integer(spike_decision) %in% unname(saz_decision_codes))) {
    stop("`spike_decision` must be a single integer 1, 2, or 3.")
  }

  if (length(catzero) != 1L || is.na(catzero) || !is.logical(catzero)) {
    stop("`catzero` must be a single TRUE/FALSE value.")
  }

  spike_decision <- as.integer(spike_decision)
  if (!is.numeric(n_logits) || length(n_logits) != 1L || anyNA(n_logits) ||
      n_logits < 1L || n_logits != as.integer(n_logits)) {
    stop("`n_logits` must be a positive integer.", call. = FALSE)
  }
  q <- as.integer(n_logits)

  # Step 2: Apply the df rules in the order documented above --------------
  # Binary-only spike: exactly one binary indicator column.
  if (spike_decision == saz_decision_codes[["binary_only"]]) {
    return(q)
  }

  if (length(searched_fp) != 1L || is.na(searched_fp) ||
      !is.logical(searched_fp)) {
    stop("`searched_fp` must be a single TRUE/FALSE value.")
  }
  powers <- as.numeric(powers)

  # Unselected variable.
  if (all(is.na(powers))) {
    return(0L)
  }

  # Linear model contributes 1 df; an FP of degree m (m non-NA powers)
  # contributes 2*m df, regardless of whether any powers are repeated.
  p <- as.numeric(powers[!is.na(powers)])

  df <- if (length(p) == 1L && p == 1 && !searched_fp) {
    q
  } else {
    q * length(p) + length(p)
  }

  # `catzero` is the final/effective binary-indicator flag.
  # It already covers ordinary catzero variables and spike_decision == 1.
  if (isTRUE(catzero)) {
    df <- df + q
  }

  df
}

#' Put Selected Powers into a Matrix
#'
#' `create_fp_terms()` uses this function to add `power1`, `power2`, and
#' later power columns to the final term table built by `fit_mfp()`.
#'
#' @param power_list Named list of non-empty numeric power vectors, one per
#'   term. Terms may have different numbers of powers; an excluded term can
#'   contain `NA_real_`.
#' @return Numeric matrix with one row per term, in the input order, and one
#'   column per power slot up to the longest vector. Shorter vectors are
#'   padded with `NA`. Row names come from `power_list`; columns are named
#'   `power1`, `power2`, and so on.
#' @keywords internal
#' @noRd
convert_powers_list_to_matrix <- function(power_list) {
  if (!is.list(power_list) || length(power_list) == 0L) {
    stop("Internal error: `power_list` must contain at least one variable.",
         call. = FALSE)
  }

  sizes <- lengths(power_list)
  if (any(sizes == 0L)) {
    stop("Internal error: every element of `power_list` must contain at least one power.",
         call. = FALSE)
  }

  maxp <- max(sizes)
  result <- matrix(
    NA_real_, length(power_list), maxp,
    dimnames = list(names(power_list), paste0("power", seq_len(maxp)))
  )

  for (i in seq_along(power_list)) {
    result[i, seq_len(sizes[[i]])] <- power_list[[i]]
  }
  result
}

#' Build the Final MFP Term Table
#'
#' `fit_mfp()` calls this function to build `fit$fp_terms`, with one row per
#' conceptual term.
#'
#' @inheritParams fit_mfp
#' @param fp_powers Named list of final power vectors. An all-`NA` vector
#'   usually means the term was excluded, but a binary-only spike term can
#'   still be selected.
#' @param catzero Named logical vector showing which exact-zero indicators
#'   are included in the final model, after spike-at-zero selection.
#' @param spike_decision Named vector of final spike-at-zero decisions:
#'   `1` for continuous and binary, `2` for continuous only, and `3` for
#'   binary only.
#' @param prop_zero Optional named vector of zero proportions for eligible
#'   spike-at-zero terms. Other terms have `NA`.
#' @param searched_fp Optional named logical vector showing which final
#'   continuous forms came from an FP search.
#' @param term_to_columns Optional mapping from conceptual terms to raw
#'   design columns.
#' @param transformed_to_model_columns Optional mapping from transformed
#'   columns to fitted coefficient names.
#' @param coefficients Optional fitted coefficients, used to count estimable
#'   coefficients for selected multi-column terms.
#' @param n_logits Number of outcome logits. Powers are shared across logits;
#'   coefficient df are counted for each logit.
#'
#' @return A data frame with one row per term and these columns:
#' * `df_setting`: complexity setting used for selection.
#' * `df_initial`: df derived from that setting, with the width of mapped
#'   terms and eligible spike indicators added where applicable.
#' * `select`, `alpha`: selection thresholds for p-value selection, or the
#'   criterion name for AIC/BIC selection.
#' * `acd`, `zero`, `catzero`, `spike`: term settings and final indicator status.
#' * `prop_zero`: zero proportion for eligible spike terms, or `NA`.
#' * `spike_dec`: final spike-at-zero decision code.
#' * `selected`: whether the final model includes the continuous term or
#'   its binary-only spike indicator.
#' * `searched_fp`: whether the final continuous form came from an FP search.
#' * `df_final`: final MFP df; selected multi-column terms instead use their
#'   estimable coefficient count.
#' * `power1`, `power2`, ...: selected powers, padded with `NA` as needed.
#' @keywords internal
#' @noRd
create_fp_terms <- function(fp_powers,
                            acdx,
                            df,
                            select,
                            alpha,
                            criterion,
                            zero,
                            catzero,
                            spike,
                            spike_decision,
                            searched_fp = NULL,
                            prop_zero = NULL,
                            term_to_columns = NULL,
                            transformed_to_model_columns = NULL,
                            coefficients = NULL,
                            n_logits = 1L) {

  # Step 1: Align every input vector/list to the same variable order/subset
  # as fp_powers, since callers may pass vectors covering a different (e.g.
  # unordered) set of variable names.
  vars <- names(fp_powers)

  acdx <- acdx[vars]
  df <- df[vars]
  df_setting <- df
  select <- select[vars]
  alpha <- alpha[vars]
  zero <- zero[vars]
  catzero <- catzero[vars]
  spike <- spike[vars]
  spike_decision <- spike_decision[vars]
  if (is.null(searched_fp)) {
    searched_fp <- stats::setNames(rep(FALSE, length(vars)), vars)
  } else {
    searched_fp <- as.logical(searched_fp[vars])
    searched_fp[is.na(searched_fp)] <- FALSE
  }
  if (is.null(prop_zero)) {
    prop_zero <- stats::setNames(rep(NA_real_, length(vars)), vars)
  } else {
    prop_zero <- prop_zero[vars]
  }
  prop_zero[!spike] <- NA_real_

  # Step 2: Separate the MFP search setting from the initial model degrees of
  # freedom. For ordinary continuous terms these values coincide. Explicitly
  # mapped terms are fixed linear blocks (`df_setting = 1`) but can represent
  # several raw design columns, all of which contribute to `df_initial`. The
  # package validates grouped design rank before fitting, so the member-column
  # count is the initial rank contribution for fitted package objects.
  q <- as.integer(n_logits)
  df_initial <- ifelse(
    df_setting == 1L,
    q,
    (df_setting / 2L) * q + df_setting / 2L
  )
  mapped <- stats::setNames(rep(FALSE, length(vars)), vars)

  if (!is.null(term_to_columns)) {
    missing_terms <- setdiff(vars, names(term_to_columns))
    if (length(missing_terms) > 0L) {
      stop(
        sprintf(
          "Internal error: term-to-column metadata is missing term(s): %s.",
          paste(missing_terms, collapse = ", ")
        ),
        call. = FALSE
      )
    }

    mapped <- mapped_term_flags(term_to_columns[vars])
    if (any(mapped)) {
      df_initial[mapped] <- lengths(term_to_columns[vars][mapped]) * q
    }
  }

  # Every eligible SAZ term enters the MFP procedure with the structural-zero
  # binary indicator in addition to its continuous FP/ACD component. `spike`
  # has already been eligibility-resolved upstream, whereas `catzero` here is
  # final/effective metadata and may be FALSE after Stage 2 removes the binary
  # component. Count the indicator from `spike` so `df_initial` describes the
  # model that was actually entered into selection (for example, df = 4 starts
  # as 5 df: FP2 contributes 4 df and the zero indicator contributes 1 df).
  if (any(spike)) {
    df_initial[spike] <- df_initial[spike] + q
  }

  # Step 3: Calculate final degrees of freedom. Continuous terms use the MFP
  # convention implemented by calculate_df(). Explicitly mapped fixed-linear
  # terms are different: one conceptual term can represent several fitted
  # design columns, so its final df is the number of estimable coefficients in
  # that block rather than the single power value stored for selection.
  df_final <- mapply(
    function(p, sd, cz, sf) {
      calculate_df(
        p, sd, cz,
        n_logits = q,
        searched_fp = sf
      )
    },
    fp_powers,
    spike_decision,
    catzero,
    searched_fp,
    SIMPLIFY = TRUE
  )
  names(df_final) <- vars

  if (!is.null(term_to_columns)) {
    mapped_selected <- mapped & !vapply(
      fp_powers,
      function(p) all(is.na(p)),
      logical(1L)
    )

    if (any(mapped_selected)) {
      if (is.null(transformed_to_model_columns) || is.null(coefficients)) {
        stop(
          paste0(
            "Internal error: fitted column and coefficient metadata are ",
            "required to calculate grouped-term degrees of freedom."
          ),
          call. = FALSE
        )
      }

      coefficient_names <- if (is.matrix(coefficients)) {
        colnames(coefficients)
      } else {
        names(coefficients)
      }
      if (is.null(coefficient_names)) {
        stop(
          "Internal error: final fitted coefficients must have names.",
          call. = FALSE
        )
      }

      for (term in vars[mapped_selected]) {
        raw_columns <- term_to_columns[[term]]
        transformed_columns <- paste0(raw_columns, ".1")

        missing_transformed <- setdiff(
          transformed_columns,
          names(transformed_to_model_columns)
        )
        if (length(missing_transformed) > 0L) {
          stop(
            sprintf(
              paste0(
                "Internal error: transformed-column metadata for grouped ",
                "term '%s' is missing: %s."
              ),
              term,
              paste(missing_transformed, collapse = ", ")
            ),
            call. = FALSE
          )
        }

        model_columns <- unname(
          transformed_to_model_columns[transformed_columns]
        )
        missing_coefficients <- setdiff(model_columns, coefficient_names)
        if (length(missing_coefficients) > 0L) {
          stop(
            sprintf(
              paste0(
                "Internal error: coefficient metadata for grouped term '%s' ",
                "is missing: %s."
              ),
              term,
              paste(missing_coefficients, collapse = ", ")
            ),
            call. = FALSE
          )
        }

        df_final[[term]] <- if (is.matrix(coefficients)) {
          sum(!is.na(coefficients[, model_columns, drop = FALSE]))
        } else {
          sum(!is.na(coefficients[model_columns]))
        }
      }
    }
  }

  # Step 4: Assemble the one-row-per-variable overview table.
  fp_terms <- data.frame(
    # MFP search setting and initial model degrees of freedom
    df_setting = unname(df_setting),
    df_initial = unname(df_initial),
    select = select,
    alpha = alpha,
    acd = acdx,
    zero = zero,
    catzero = catzero,
    spike = spike,
    prop_zero = unname(prop_zero),
    # Spike decision
    spike_dec = spike_decision,

    # A variable is "selected" if it has a non-NA continuous power, or if it
    # is a binary-only spike variable (spike_decision = 3): such variables
    # have fp_powers all NA by design (see calculate_df()), yet still
    # contribute a term (the binary indicator) to the final model.
    selected = mapply(function(p, sd) {
      if (sd == saz_decision_codes[["binary_only"]]) TRUE  # binary-only spike is still selected
      else !all(is.na(p))
    }, fp_powers, spike_decision),
    searched_fp = unname(searched_fp),
    df_final = unname(df_final),
    # Adds power1, power2, ... columns (NA-padded to the largest selected FP
    # degree across all variables).
    convert_powers_list_to_matrix(fp_powers)
  )

  rownames(fp_terms) <- names(fp_powers)

  # Step 5: For non-p-value criteria, `select`/`alpha` no longer represent
  # significance levels, so replace them with the criterion name (e.g. "AIC")
  # for a clearer summary/print display.
  if (criterion != "pvalue") {
    fp_terms$select <- toupper(criterion)
    fp_terms$alpha <- toupper(criterion)
  }

  fp_terms
}

#' Backscale Design-Matrix Columns
#'
#' `fit_mfp()` calls this once after selection, before fitting the final
#' transformed model. It reverses the temporary division by each column's
#' scale factor.
#'
#' @param x Numeric matrix with column names, or `NULL`.
#' @param scalex Named numeric vector of scale factors. It must contain a
#'   value for every column of `x`; its order need not match `x`.
#' @return A matrix with each column multiplied by its matching scale factor,
#'   preserving row and column names. Returns `NULL` when `x` is `NULL`.
#' @keywords internal
#' @noRd
backscale_matrix <- function(x, scalex) {
  if (is.null(x)) return(NULL)
  if (!is.matrix(x)) stop("`x` must be a matrix.", call. = FALSE)
  if (!is.numeric(x)) stop("`x` must be a numeric matrix.", call. = FALSE)

  vnames <- colnames(x)
  if (is.null(vnames)) stop("`x` must have column names.", call. = FALSE)
  if (!is.numeric(scalex) || is.null(names(scalex))) {
    stop("`scalex` must be a named numeric vector.", call. = FALSE)
  }

  scale_index <- match(vnames, names(scalex))
  if (anyNA(scale_index)) {
    stop(
      "Missing scaling values for column(s): ",
      paste(unique(vnames[is.na(scale_index)]), collapse = ", "),
      call. = FALSE
    )
  }
  if (nrow(x) == 0L || ncol(x) == 0L) return(x)

  #unscale_x <- sweep(x, 2, scalex[vnames], FUN = "*")

  # Matrix columns are contiguous; repeat each factor once per row.
  x * rep(unname(scalex[scale_index]), each = nrow(x))
}
