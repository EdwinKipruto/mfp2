# TODO
High — zero-handled scaling may change the fitted model. Explicit 
scaling can make selection score a different log-transformed model from
the final refit. Confirmed by source and an algebraic counterexample. Preserve 
the selected design or reject affected non-unit scales. 
(preprocessing.R:77, fit_mfp.R:847).
The simplest safe solution is to require scale = 1 for zero-handled predictors
that can use log terms without a retained zero indicator

# mfp2 1.1.2

## New features

* Spline terms: restricted cubic splines (`rcs()`) and cubic B-splines
  (`bs()`) in formulas, and `rcs_spec()`/`bs_spec()` with the new `splines`
  argument in the matrix interface. Nested candidates are selected alongside
  FP terms and support `catzero` and `spike`. See `vignette("splines")`.
* Fixed FP powers: `fp(x, powers = c(0, 1), fixed_powers = TRUE)` (or
  `fixed_powers_vars`) keeps a given function and tests it for inclusion only.
* `plot(show_knots = TRUE)` marks the selected spline knots.
* `rcs()` and `bs()` gain `alpha` and `select` arguments that work as in
  `fp()`: the term-level values (default 0.05) take precedence over the
  global `mfp2()` values.
* `rcs()` and `bs()` gain `force_max`, and spline columns can be named in
  `force_max_fp_vars`: the maximum spline (with its zero indicator, when
  present) is kept under every criterion, as for `fp(force_max_fp = TRUE)`.
* `rcs()` and `rcs_spec()` accept `df = 1`: a linear term without knots whose
  inclusion alone is tested, as for `fp(x, df = 1)`. `bs()` keeps a minimum
  `df` of 4.
* Spline `catzero` and `spike` terms now treat zeros as FP terms do: the
  spline columns are zero at exact zeros, also with user-supplied knots,
  and default B-spline boundary knots span the positive values.
* Exact AIC/BIC ties between spline candidates are resolved as for FP
  spike-at-zero terms (fewer df, then fewer spline columns, then fewer
  components) instead of by fitting order.
* `update()` now reruns the full selection for `mfp2` and `mfpi` objects.
* New `confint()`, `anova()`, and `family()` methods for `mfpi` objects, and
  a `print()` method for family specifications.


## Negative-binomial models

* Negative-binomial models now require fastglm 0.1.5 or later.
* Data without overdispersion no longer stop the run: the Poisson-limit fit
  (`theta = Inf`) is accepted, reported once, and printed as `Theta: Inf`.

## Changes in behaviour

* The distinct-value limit on FP `df` is now applied in the same way to every
  predictor, whether `df` is the global value, the `fp()` default, a value set
  in `fp(x, df = )`, or a named entry in the matrix interface: two or three
  distinct values allow `df = 1`, and four or five allow at most `df = 2`.
  Previously, `fp(x)` and named `df` entries kept `df = 4` for predictors with
  four or five distinct values. A warning is given only when a `df` you set
  for a predictor is lowered. `force_max_fp` keeps the most complex form
  allowed after this limit.
* `rcs()`, `bs()`, `rcs_spec()` and `bs_spec()` with automatic knots now model
  a predictor with fewer than five distinct values (positive values with
  `catzero` or `spike`) as linear, with a warning, instead of stopping with an
  error. Supplied knots that cannot be estimated still give an error.
* `logLik()` for `mfp2` objects counts the estimated FP powers in its df, so
  `AIC()` and `BIC()` penalise them.
* `anova()`, `drop1()`, and `add1()` for `mfp2` objects, and single-model
  methods such as `fitted()` and `residuals()` for `mfpi` objects, now give
  an informative error instead of misleading results.
* Formulas without an intercept, multi-column terms such as `poly(x, 3)`,
  and spline terms in `mfpi()` now give a clear error.
* Spike-at-zero FP terms start the backfitting cycles with their zero
  indicator, which can change results when they are not visited first, so
  selected models can differ from mfp2 1.1.1.
* The default multinomial `control$maxit` is raised from 300 to 1000.
* Equidistant contrasts from `predict()` and `plot()` now include the
  reference value when it lies inside the range, so the contrast is exactly
  zero there. The result can then have `nseq + 1` rows.
* With `subset`, zero handling (`zero`, `catzero`, `spike`) for FP terms is
  decided on the selected observations, as for spline terms. Without exact
  zeros there, the option is turned off with a warning instead of adding a
  zero indicator that cannot be estimated. Shifts and scales still use the
  full data.

## Fixes, documentation, and data

* A formula `offset()` written before the predictors (for example
  `y ~ offset(o) + x + z`) no longer removes a predictor from the model.
* The formula interface now accepts multinomial offset matrices, as the
  matrix interface does.
* Binomial GEE models accept a two-level factor response (first level 0,
  second level 1); it previously failed with a convergence error.
* A fixed-power term whose function duplicates another column now gives a
  clear error naming that column, instead of an internal error.
* A retained fixed-power term reports its coefficient count as `df_final`;
  a fixed power of 1 was shown with 0 df.
* `plot()`: the confidence interval at x = 0, and for a numeric binary
  predictor, is drawn as a vertical line without caps. The caps could stretch
  the x axis far beyond the data when the predictor's range is narrow.
  Factor levels keep capped intervals.
* `plot()`: the confidence band is drawn beneath the residual points and the
  fitted curve, so an opaque band (`alpha_fill = 1`) no longer hides them.
* `plot()`: spline plot titles no longer repeat the variable name, which is
  already on the x axis. For example, `age: bs(df=4)` is now `bs(df=4)`.
* `sigma()`, `cooks.distance()`, and `rstandard()` now work for binomial,
  Poisson, and negative-binomial models.
* Help pages are consolidated in `?"mfp2-methods"` and `?"mfpi-methods"`,
  and `summary()` has its own page, `?summary.mfp2`.
  Each model family has its own page, such as `?gee_family` and
  `?negbin_family`. Spline terms are documented in `?rcs` and `?bs`.
* The `pima` dataset has been removed at the request of the data collectors.
* Automatic `rcs()` knots no longer fail for small samples in which a
  frequent extreme value, such as many zeros, leaves fewer than five other
  observations; the quantile knots are kept (`rms` stops with an error here).
* Restricted cubic spline predictions far beyond the boundary knots are now
  exactly linear; previously rounding error could distort them at extreme
  distances. Fits and predictions within a realistic range are unchanged.
* `predict()` no longer warns about cubic extrapolation for a B-spline term
  whose selected function is linear or only the zero indicator.
* The spline help pages and `vignette("splines")` explain how the zero group
  is placed in the spike candidate without the indicator.
* `rcs()` and `bs()` accept the predictor as a named argument in any
  position, such as `rcs(df = 3, x = age)`; previously this stopped with an
  internal error.
* In the matrix interface, an invalid FP `df` (such as 2.5) is now rejected
  when spline columns are present, as it already was without them.
* Automatic spline knots for a predictor whose values are very large relative
  to their spread now give an error that explains the cause and suggests
  subtracting a constant.
* `predict()` always rebuilds spline columns from the original predictor in
  `newdata` (a numeric vector or a one-column matrix, in both interfaces);
  spline basis columns supplied in `newdata` are ignored, and a missing
  predictor is an error.
* Term and contrast predictions no longer mix up result columns with a design
  column of the same name (for example a matrix spline on a predictor named
  `value`); such a design column is returned with the suffix `_column`.
* Default contrast references for spline terms follow the FP rule (the mean,
  or the smaller of two values), also when only the zero indicator was
  selected. For indicator-only spike terms, `variable` now shows the original
  value and `variable_pre` the zero indicator, for FP and spline terms alike.
* A B-spline contrast reference outside the boundary knots now gives a
  warning. An equidistant term prediction for new data with only zeros
  returns a single zero row.
* Automatic B-spline knots are quantiles of the values inside the boundary
  knots, and whether the spline can be estimated is judged on all fitting
  rows. The maximum `df` is no longer capped by the number of distinct values
  inside the boundary knots; when it must be reduced, one warning gives the
  reason. At least five distinct fitting values are still required.
* An aliased initial design with spline terms now suggests a lower maximum
  spline `df`.
* Spline calls in formulas are detected from the parsed terms, so text such
  as `"bs("` inside a string is no longer mistaken for a spline.
  `splines::bs()` and `splines::ns()` are rejected in any form.
* `powers` for a generated spline column (such as `x__spline2`) is rejected,
  as for the raw spline column.
* Spline `knots` given as a one-row or one-column matrix are used as a
  vector; other matrices are rejected. An invalid or very large spline `df`
  gives the same clear error in both interfaces.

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
