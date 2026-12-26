# mfp2 1.1.2

## New features

* Regression splines: restricted cubic splines (`rcs()`) and cubic B-splines
  (`bs()`) are now supported and can be combined with FP terms in the same
  model. In the matrix interface, they are specified with the new `splines`
  argument. See `vignette("splines")`.
* Fixed FP powers: `fp(x, powers = c(1, 2), fixed_powers = TRUE)` (or
  `fixed_powers_vars`) keeps a given function and tests it for inclusion only.
* `update()` now reruns the full selection for `mfp2` and `mfpi` objects.
* New `confint()`, `anova()`, and `family()` methods for `mfpi` objects, and
  a `print()` method for family specifications.

## Negative-binomial models

* Negative-binomial models now require fastglm 0.1.5 or later.
* Data without overdispersion no longer stop the run: the Poisson-limit fit
  (`theta = Inf`) is accepted.

## Changes in behaviour

* Binomial models no longer support weights that are not whole numbers.
  Previously, selection could use a wrong log-likelihood.
* `transform_vector_fp()` now shifts non-positive values automatically by
  default. Use `shift = 0` for the previous behaviour.
* Confidence intervals for Gaussian, Gamma and inverse Gaussian models now
  use the t distribution, as the p-values already did.
* The distinct-value limit on FP `df` is now applied in the same way to every
  predictor, whether `df` is the global value, the `fp()` default, a value set
  in `fp(x, df = )`, or a named entry in the matrix interface: two or three
  distinct values allow `df = 1`, and four or five allow at most `df = 2`.
  Previously, `fp(x)` and named `df` entries kept `df = 4` for predictors with
  four or five distinct values. A warning is given only when a `df` you set
  for a predictor is lowered. `force_max_fp` keeps the most complex form
  allowed after this limit.
* `logLik()` for `mfp2` objects counts the estimated FP powers in its df, so
  `AIC()` and `BIC()` penalise them.
* `anova()`, `drop1()`, and `add1()` for `mfp2` objects, and single-model
  methods such as `fitted()` and `residuals()` for `mfpi` objects, now give
  an informative error.
* In `mfp2()`, formulas without an intercept and multi-column terms such as
  `poly(x, 3)` now give a clear error.
* Spike-at-zero FP terms start the backfitting cycles with their zero
  indicator.
* Equidistant contrasts from `predict()` and `plot()` now include the
  reference value when it lies inside the range, so the contrast is exactly
  zero there. The result can then have `nseq + 1` rows.
* With `subset`, zero handling (`zero`, `catzero`, `spike`) for FP terms is
  decided on the selected observations. Without exact zeros there, the option
  is turned off with a warning instead of adding a zero indicator that cannot
  be estimated. Shifts and scales still use the full data.
* For predictors with exact zeros handled by `zero` or `spike`, a supplied
  `scale` other than 1 is now ignored with a warning, because it could change
  the model being compared during selection.

## Fixes, documentation, and data

* A formula `offset()` written before the predictors (for example
  `y ~ offset(o) + x + z`) no longer discards a predictor from the model.
* `fp()` and `rcs()` terms with an argument set to `NULL`, such as
  `fp(x, shift = NULL, df = 2)`, no longer give an error.
* The formula interface now accepts multinomial offset matrices, as the
  matrix interface does.
* Binomial GEE models accept a two-level factor response (first level 0,
  second level 1); it previously failed with a convergence error.
* `plot()`: the confidence interval at x = 0, and for a numeric binary
  predictor, is drawn as a vertical line without caps. The caps could stretch
  the x axis far beyond the data when the predictor's range is narrow.
  Factor levels keep capped intervals.
* `plot()`: the confidence band is drawn beneath the residual points and the
  fitted curve, so an opaque band (`alpha_fill = 1`) no longer hides them.
* `sigma()`, `cooks.distance()`, and `rstandard()` now work for binomial,
  Poisson, and negative-binomial models.
* Help pages are consolidated in `?"mfp2-methods"` and `?"mfpi-methods"`.
* The `pima` dataset has been removed at the request of the data collectors.
* For indicator-only spike terms in term and contrast predictions, `variable`
  now shows the original value and `variable_pre` the zero indicator.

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
