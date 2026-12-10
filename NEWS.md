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
* `update()` now reruns the full selection for `mfp2` and `mfpi` objects.
* New `confint()`, `anova()`, and `family()` methods for `mfpi` objects, and
  a `print()` method for family specifications.

## Negative-binomial models

* Negative-binomial models now require fastglm 0.1.5 or later.
* Data without overdispersion no longer stop the run: the Poisson-limit fit
  (`theta = Inf`) is accepted, reported once, and printed as `Theta: Inf`.

## Changes in behaviour

* `logLik()` for `mfp2` objects counts the estimated FP powers in its df, so
  `AIC()` and `BIC()` penalise them.
* `anova()`, `drop1()`, and `add1()` for `mfp2` objects, and single-model
  methods such as `fitted()` and `residuals()` for `mfpi` objects, now give
  an informative error instead of misleading results.
* Formulas without an intercept, multi-column terms such as `poly(x, 3)`,
  and spline terms in `mfpi()` now give a clear error.
* Spike-at-zero FP terms start the backfitting cycles with their zero
  indicator, which can change results when they are not visited first.
* The default multinomial `control$maxit` is raised from 300 to 1000.

## Fixes, documentation, and data

* `sigma()`, `cooks.distance()`, and `rstandard()` now work for binomial,
  Poisson, and negative-binomial models.
* Help pages are consolidated in `?"mfp2-methods"`, `?"mfpi-methods"`,
  `?mfp2_families`, and `?spline_terms`.
* The `pima` dataset has been removed at the request of the data collectors.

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
