# TODO
High — zero-handled scaling may change the fitted model. Explicit 
scaling can make selection score a different log-transformed model from
the final refit. Confirmed by source and an algebraic counterexample. Preserve 
the selected design or reject affected non-unit scales. 
(preprocessing.R:77, fit_mfp.R:847).
The simplest safe solution is to require scale = 1 for zero-handled predictors
that can use log terms without a retained zero indicator

# mfp2 (development)

* Spike-at-zero FP terms now enter the backfitting cycles as a linear term
  plus the zero indicator, the form used to determine the visiting order,
  until their first spike decision. Previously they started without the
  indicator, unlike spike spline terms. This can change the results of
  multivariable fits with `spike` terms that are not visited first.

* A spike spline term eliminated under p-value selection now records the
  spike decision "continuous only", as FP terms and AIC/BIC selection do.
  Only the stored `spike_dec` metadata changes, not the fitted model.

* Formula terms that create several columns, other than factors, `rcs()`
  and `bs()` (for example `poly(x, 3)`, `splines::bs(x)` or
  `splines::ns(x)`), now give an error. Previously each basis column was
  silently treated as a separate predictor and FP-transformed and selected
  on its own, which has no meaning as a function of `x`.

* Automatic spline knots: a nested basis that cannot be constructed
  numerically now leads to a retry with a lower maximum df instead of an
  error.

* New vignette `vignette("splines")` describing the spline methodology:
  spline types, nested candidate models, the function selection
  procedure, spike-at-zero handling, and user-supplied knots.

* Added user-specified fixed FP powers: `fp(x, powers = c(0, 1),
  fixed_powers = TRUE)` in formulas and `fixed_powers_vars` with `powers`
  in `mfp2.default()`. The given function is only tested for inclusion and
  counts one df per coefficient (no power df). Works with `zero`,
  `catzero` and `spike`; not with `acd`, splines or `term_groups`. In
  `mfpi()`, adjustment variables can use fixed powers (also via
  `fixed_powers_vars`); the group and interaction variables cannot.
  `fp_terms` gains a `fixed_powers` column and labels show "FP(...) fixed".

* Added RCS and nested cubic B-splines to the numeric matrix interface, so
  spline terms can be selected alongside fractional polynomials. Use the new
  `splines` argument with named spline types for automatic knots or `bs_spec()`
  and `rcs_spec()` for user-supplied knots. Existing `catzero_vars` and
  `spike_vars` apply; prediction and plotting use the fitted knots.
* Added cubic B-spline formula terms with fixed boundary knots and nested
  interior-knot subsets. Selection compares exclusion and linearity with
  spline candidates; fitted knots are reused for prediction.
* Added B-spline support to term predictions, plots, printed results, and
  summaries, including separate exact-zero indicators and spike selection.
* Added per-cycle RCS and B-spline progress tables for verbose fitting, with
  total model DF, deviance, and the active selection criterion. Spline plot
  titles now identify the variable and selected form.
* Expanded RCS and spline documentation, examples, and tests.
* Simpler RCS candidates now use evenly spread subsets of the fixed knots:
  both boundary knots are kept and interior knots are added from the middle
  outwards, one at a time (for `df = 4`, the `df = 2` candidate uses the 5th,
  50th and 95th percentile knots instead of the 5th, 72.5th and 95th). The
  candidates remain nested, so the closed tests are unchanged in validity,
  but selected RCS models can differ from earlier development versions.
  Individual RCS coefficients are a reparameterisation of the `rms::rcs()`
  basis; fitted values and predictions are unaffected. Fits saved before this
  change still predict with their original basis.
* B-spline candidates now use the same middle-out rule, adding one interior
  knot at a time instead of two, so every coefficient count from 4 to the
  maximum is a candidate (for `df = 6`: the 50th-percentile knot, then the
  25th and 50th, then all three). Selected B-spline models can differ from
  earlier development versions.
* Fixed formula `rcs()` and `bs()` terms in multinomial models, which failed
  with "coefficient metadata for grouped term ... is missing".
* Spline models no longer need an extra backfitting cycle to converge, and
  `cycles = 1` no longer reports non-convergence when nothing changed.
* In the matrix interface, `df` now sets FP degrees of freedom only. A spline's
  maximum df is set with `bs_spec(df = )` or `rcs_spec(df = )`; a named `df`
  entry for a spline column is an error.
* Automatic RCS knots never exceed the requested `df`: when heavy ties force
  the alternative Hmisc rule and it yields extra knots, the outer knots and
  the interior knots nearest the standard quantiles are kept, with a warning.
* `print()` now lists spline terms with a zero indicator as nonlinear when
  more than one spline column is selected, and `fp_terms` reports `catzero`,
  `spike`, and `prop_zero` for spline terms.
* The default multinomial iteration cap (`control$maxit`) is raised from 300
  to 1000, so slow but well-behaved candidate fits converge instead of
  stopping p-value selection. Fits that already converged are unchanged;
  under AIC/BIC, candidates that previously failed to converge may now be
  compared.
* `mfpi()` now stops with a clear error for `rcs()` and `bs()`
  terms. Previously their basis columns were silently selected as unrelated
  FP terms, which did not give a spline model.
* Automatic B-spline knots are limited by the number of distinct values (a
  spline with `df` coefficients needs at least `df + 1`), with a warning when
  `df` is reduced. Predictors with fewer than five distinct values now give a
  clear error for both spline types instead of a rank-deficiency error.
* With `Boundary.knots` narrower than the data, automatic B-spline knots are
  placed from observations inside the boundaries, and a warning reports
  fitting values outside them.
* `rcs()` and `bs()` infer `df` from supplied `knots` when `df`
  is not given, as the matrix interface already did.
* Spline terms accept non-syntactic variable names, such as `` rcs(`my x`) ``.
* Spline calls inside interactions or other expressions (for example
  `rcs(x):z` or `I(rcs(x))`) now give a clear error.
* In the matrix interface, a named `shift` or `scale` entry for a spline column
  is an error; a single value applies to FP columns only.
* Fixed `plot()` and `predict()` without `newdata` for multinomial models with
  spline terms.
* Spline selection is faster. Under p-value selection, candidate spline models
  are fitted only when a test needs them, and a spline step whose adjustment
  model is unchanged since its previous visit (for example in the cycle that
  confirms convergence) reuses its earlier result. Selected models are
  unchanged; with `verbose = TRUE`, p-value candidate tables list only the
  fitted candidates. Multinomial models, whose fits use random starting
  weights, fit every candidate as before. Set
  `options(mfp2.spline_lazy_fits = FALSE)` or
  `options(mfp2.spline_step_memo = FALSE)` to turn either off.
* The convergence message now reads "MFP algorithm converged after N
  cycle(s)".
* Documented that `bs()` extrapolates as a cubic polynomial
  beyond the boundary knots.

# mfp2 1.1.1

* Restored the mfp2 vignette (mfp2-user-guide.Rmd), which was inadvertently omitted from version 1.1.0.

# mfp2 1.1.0

## New functionality

* Added Gamma, inverse-Gaussian, and negative-binomial regression. GLM families can now be supplied as names, functions, or family objects, including alternative links.

* Added ordinal regression through `ordinal_family()` and multinomial regression through `multinomial_family()`, with prediction and plotting support.

* Added parametric survival regression through `survreg_family()` and Fine–Gray competing-risks regression through `finegray_family()`.

* Added generalized estimating equations through `gee_family()`, with cluster identifiers supplied through `id` and optional measurement order through `waves`. GEE models default to QICu-based selection.

* Added `mfpi()` for interaction analysis with a categorical grouping variable, including prediction and plotting methods for group-specific functions and differences.

* Added spike-at-zero modelling and options for modelling positive predictor values with or without a separate zero indicator.

* Added support for assessing categorical predictors as complete terms, with `term_groups` available in the default interface.

* Added `force_max_fp_vars` to retain specified predictors at their maximum permitted FP degree.

* Added `plot.mfp2()`. `fracplot()` is deprecated and will be removed in a future
  release; use `plot()` with a fitted `mfp2` object instead.

* Added the `fitter` argument to choose between `stats::glm.fit()` (`"base"`)
  and the optional `fastglm` backend for GLM families.

## Interface changes

* The following low-level helper functions are no longer exported and are now internal: `apply_shift_scale()`, `assign_df()`, `center_matrix()`, `create_dummy_variables()`, `find_scale_factor()`, `find_shift_factor()`, `fit_acd()`, `generate_powers_acd()`, `generate_powers_fp()`, `transform_matrix()`, and `transform_vector_acd()`. Shifting, scaling, centring, and ACD transformations are controlled through the `shift`, `scale`, `center`, and `acd_vars` arguments of `mfp2()`, or through `shift`, `scale`, `center`, and `acd` in `fp()` and `fp2()`. `transform_vector_fp()` remains exported.

* `mfp2()` now warns when it is given arguments it does not use, such as a misspelled argument name.

* In the formula interface, named values for top-level `df`, `alpha`, `select`, `shift`, `scale`, or `center` are now an error; previously a value such as `shift = c(age = 5)` was silently applied to every predictor.

* Variable-specific `df`, `select`, `alpha`, `shift`, and `scale` settings in the default methods now use named vectors matched to predictor columns. Partial named vectors are supported; unnamed vectors containing more than one value are rejected.

* Cox models now default to `ties = "efron"` rather than `"breslow"`, and to `nocenter = c(-1, 0, 1)` rather than `NULL`. The `"exact"` tie option is no longer accepted.

* Observation weights must be finite and strictly positive; zero weights are no longer accepted.

* ACD settings now use `acd_vars` in the default interface and `acd = TRUE` within `fp()` or `fp2()`. The former `acdx` spelling remains available as a deprecated alias.

* The direct `strata` argument to `mfp2.formula()` is deprecated in favour of `strata(...)` in the formula. For formula-stratified models, prediction data must contain the original stratification variables.

## Fixes and improvements

* Fixed binomial response predictions for new observations.

* Corrected formula evaluation during subsetting and improved handling of unused factor levels. Removing levels from a factor with custom contrasts now produces an informative error.

* Improved support for namespace-qualified terms such as `mfp2::fp()` and `mfp2::fp2()`.


# mfp2 1.0.1

## Changes and improvements

* Updated the final regression coefficients so that they are reported on the original scale of the data.

* Added the `nseq` argument to `predict.mfp2()`.

* Improved the package documentation and added references concerning the influence of influential observations on fractional polynomial functions.

## Bug fixes

* Fixed an issue in `predict.mfp2()` when `type = "terms"` was used.

* Fixed an issue in `mfp2()` where the `keep` argument was not applied when `criterion = "aic"` or `criterion = "bic"`.

* Corrected the BIC calculation for Cox models so that the effective sample size is based on the number of observed events rather than the total number of observations.

# mfp2 1.0.0

* Initial CRAN release.
