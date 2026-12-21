# `mfp2`

<!-- badges: start -->
[![R-CMD-check](https://github.com/EdwinKipruto/mfp2/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EdwinKipruto/mfp2/actions/workflows/R-CMD-check.yaml)
[![CRAN version](https://www.r-pkg.org/badges/version/mfp2)](https://cran.r-project.org/package=mfp2)
[![CRAN downloads last month](https://cranlogs.r-pkg.org/badges/mfp2?color=brightgreen)](https://cran.r-project.org/package=mfp2)
[![Total CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/mfp2?color=blue)](https://cran.r-project.org/package=mfp2)
<!-- badges: end -->

## Overview

`mfp2` implements multivariable fractional polynomial (MFP) models and related
extensions. It performs variable selection and functional-form selection for
continuous covariates. Supported responses include Gaussian, binomial,
Poisson, Gamma, inverse Gaussian, and negative-binomial outcomes; unordered
multinomial and ordinal outcomes; Cox, parametric survival, and Fine–Gray
competing-risks models; and clustered marginal models fitted by generalized
estimating equations (GEE). Multinomial fitting uses `nnet`; one FP
transformation is selected per predictor and shared across logits, with
logit-specific coefficients. Negative-binomial models, specified with
`negbin_family()` and a log, square-root, or identity link, require the
suggested `fastglm` package (version 0.1.5 or later). Ordinal models require the suggested `rms` package (version 7.0-0 or later). GEE models use `geepack` and
require a cluster identifier supplied through `id` (with optional `waves`).

In addition to standard MFP modelling, `mfp2` provides:

- restricted cubic spline (`rcs()`) and cubic B-spline (`bs()`) terms,
  which can be fitted alongside FP terms. With p-value selection, the
  largest spline is compared with omission, then with successively simpler
  nested forms. Because knots are fixed, the test df are the differences in
  the number of coefficients. With AIC or BIC, all of these candidates,
  from omission up to the largest spline, are compared at once and the one
  with the lowest value is selected;
- user-specified fixed FP powers, for functions known in advance, with
  only the inclusion of the term selected;
- approximate cumulative distribution (ACD) transformations for selected
  sigmoid-shaped covariate effects;
- spike-at-zero modelling for semi-continuous covariates with a distinct zero
  component and a positive continuous component; and
- `mfpi()` for investigating interactions between a categorical grouping
  variable, such as treatment group, and continuous covariates using
  fractional polynomial submodels.

Both formula and matrix interfaces are available.

## Compatibility with existing software packages

The `mfp2` package provides functionality similar to Stata's `mfp` and
`mfpa` commands. It extends the functionality available in the `mfp`
package in R by providing:

- both formula and matrix interfaces;
- approximate cumulative distribution (ACD) transformations for modelling
  sigmoid relationships;
- support for covariates with a spike at zero;
- variable and function selection using p-values, AIC, or BIC;
- fractional polynomials of any degree, with the maximum degree specified
  by the user;
- predictor-specific sets of candidate FP powers, or fixed FP powers;
- restricted cubic spline and cubic B-spline terms with selection of
  their complexity, alongside or instead of FP terms;
- support for additional model families, including multinomial and
  ordinal regression, generalised estimating equations, parametric
  survival models, and Fine–Gray competing-risks models;
- interaction analyses between a categorical grouping variable and
  continuous, binary, or categorical predictors;
- a dedicated ggplot2 interface for plotting fitted functions, contrasts,
  and component-plus-residual plots with pointwise confidence intervals;
- control over the order in which predictors are evaluated during
  backfitting;
- an option to retain a predictor at its maximum permitted FP complexity
  under any selection criterion;
- a choice between F-tests and chi-square tests for selection: set
  `ftest = TRUE` to use F-tests in identity-link Gaussian models with
  estimated dispersion and `criterion = "pvalue"`; and
- computational optimisations and usability improvements.

## Installation

```r
# Install the released version from CRAN
install.packages("mfp2")

# Install the development version from GitHub with pak
# install.packages("pak")
pak::pak("EdwinKipruto/mfp2")

# Alternatively, install it with remotes
# install.packages("remotes")
remotes::install_github("EdwinKipruto/mfp2")
```

## Quick start

### Fit an MFP model

For most users, the formula interface is the simplest way to fit an MFP model.
The `fp()` terms identify continuous covariates for functional-form selection.

```r
library(mfp2)

data("prostate")

fit <- mfp2(
  lpsa ~ fp(age) + fp(cavol) + fp(weight) + svi,
  data = prostate,
  family = "gaussian",
  verbose = FALSE
)
```

Use the standard model methods to inspect and use the fitted model.

```r
fit
summary(fit)
coef(fit)
get_selected_variable_names(fit)

predict(
  fit,
  newdata = prostate[1:5, ]
)

plots <- plot(fit)
plots[[1]]
```

Use `confint()` and `logLik()` to inspect the fitted model and `update()` to
refit with different settings. The `anova()`, `drop1()` and `add1()` methods
for `mfp2` objects report an error because those procedures would treat
selected basis columns as fixed in advance. See `?"mfp2-methods"`.

To keep a known functional form instead of selecting one, give the powers
and set `fixed_powers = TRUE`, for example `fp(age, powers = c(0, 1),
fixed_powers = TRUE)`. The term is then only tested for inclusion.

### Restricted cubic splines

Splines can be mixed with fractional polynomials in one model:

```r
fit_splines <- mfp2(
  lpsa ~ rcs(age, df = 4, select = 1) + mfp2::bs(cavol, df = 6, select = 1) +
    fp(weight),
  data = prostate, verbose = FALSE
)
summary(fit_splines)
predict(fit_splines, newdata = prostate[1:5, ])
spline_plots <- plot(fit_splines, terms = c("age", "cavol"),
                      partial_only = TRUE)
print(spline_plots[["age"]])
print(spline_plots[["cavol"]])
```

`select = 1` retains each predictor while allowing its functional form to
simplify. See the **Restricted cubic and B-spline terms** section in
`vignette("mfp2-user-guide", package = "mfp2")` for a reproducible worked
example with RCS, B-spline, and matrix-interface plots.

Use `rcs()` in a formula to select a spline with up to `df` coefficients.
Knots are chosen from the fitting observations once and reused for every
candidate model and prediction. The optional `catzero` and `spike` arguments
handle an exact-zero category; both require a nonnegative predictor.
Spline basis columns are centered by default, as with `fp()`; set
`rcs(x, df = 4, center = FALSE)` to leave this term uncentered.

```r
fit_rcs <- mfp2(
  lpsa ~ rcs(age, df = 4, select = 1) + rcs(cavol, df = 3, select = 1),
  data = prostate, verbose = FALSE
)
predict(fit_rcs, newdata = prostate[1:3, ], type = "response")
predict(fit_rcs, type = "terms", terms = "age", nseq = 50)
plot(fit_rcs, terms = "age", show_knots = TRUE)
```

For `spike = TRUE`, selection can retain the spline, the zero indicator,
both components, or neither. `catzero = TRUE` keeps the indicator whenever
the spline term remains in the model. If tied values reduce the usable number
of knots, `mfp2()` warns and lowers the maximum spline `df`.

### Cubic B-splines

Use `bs()` for cubic B-splines with fixed interior and boundary knots.
For `df = 6`, selection compares exclusion, a linear effect, and splines with
the middle knot (four coefficients), the lower and middle knots (five), and all
three interior knots (six); knots are added from the middle outwards, as for
`rcs()`. The spline candidates use nested knot sets; no knotless cubic
polynomial is fitted. Knot locations are resolved from the fitting rows and
reused for prediction.

```r
fit_bs <- mfp2(lpsa ~ bs(age, df = 6, select = 1),
               data = prostate, verbose = FALSE)
predict(fit_bs, newdata = prostate[1:3, ])
summary(fit_bs, basis = TRUE)
plot(fit_bs, terms = "age", partial_only = TRUE)
```

As with `rcs()`, `catzero` and `spike` can model exact zeros separately.
Use `bs(x, df = 6, center = FALSE)` to turn off the default centering
for this term. Centering changes the intercept but not fitted predictions.
`mfp2::bs()` selects
among nested models; `splines::bs()` constructs a basis directly.
With `verbose = TRUE`, each cycle prints spline candidates and their total
model degrees of freedom; plot titles show the selected form, for example
`bs(df=4)`.

The numeric matrix interface can select splines alongside ordinary fractional
polynomials. Give the raw columns in `x`; knots are chosen on the fitting rows
and reused for prediction and plots.
Use the existing `center` argument to control spline columns individually,
for example `center = c(age = FALSE, cavol = TRUE)`; unspecified columns
remain centered by default. For example:

```r
x <- as.matrix(prostate[c("age", "cavol", "weight")])
fit_matrix <- mfp2(x, prostate$lpsa,
                   splines = list(age = bs_spec(df = 6),
                                  cavol = rcs_spec(df = 3)),
                   center = c(age = FALSE, cavol = TRUE),
                   select = 1, verbose = FALSE)
predict(fit_matrix, newdata = x[1:3, , drop = FALSE])
plot(fit_matrix, terms = "age", partial_only = TRUE)
```

For fixed knots, pass `splines = list(age = bs_spec(knots = c(45, 55, 65),
boundary_knots = c(30, 80)))`. `rcs_spec(knots = ...)` accepts the full knot
vector including boundaries. The existing `catzero_vars` and `spike_vars`
arguments apply to these raw columns.

The matrix interface is available when the predictors have already been
prepared as a numeric matrix.

```r
x <- as.matrix(prostate[, c("age", "cavol", "weight", "svi")])
y <- prostate$lpsa

fit_matrix <- mfp2(
  x = x,
  y = y,
  family = "gaussian",
  verbose = FALSE
)

fit_matrix
```

### Supported model families

Choose `family` according to the response. The table shows each family
with its default settings; to use another option, change the value of the
argument shown, for example `binomial(link = "probit")`,
`negbin_family(link = "sqrt")`, or `survreg_family(dist = "lognormal")`.

| Response or model | Family (default settings) | Other supported options | Requirement |
| --- | --- | --- | --- |
| Continuous Gaussian | `gaussian(link = "identity")` | `link`: `"log"`, `"inverse"` | Numeric response |
| Binary or grouped binomial | `binomial(link = "logit")` | `link`: `"probit"`, `"cauchit"`, `"log"`, `"cloglog"` | Binary response or successes/failures |
| Counts | `poisson(link = "log")` | `link`: `"identity"`, `"sqrt"` | Nonnegative integer response |
| Positive continuous | `Gamma(link = "inverse")` | `link`: `"identity"`, `"log"` | Positive response |
| Positive continuous | `inverse.gaussian(link = "1/mu^2")` | `link`: `"inverse"`, `"identity"`, `"log"` | Positive response |
| Overdispersed counts | `negbin_family(link = "log")` | `link`: `"sqrt"`, `"identity"` | Nonnegative integer counts; requires `fastglm` |
| Unordered classes | `multinomial_family()` | None (baseline-category logit) | At least three classes; uses `nnet` |
| Ordered categories | `ordinal_family(link = "logistic")` | `link`: `"probit"`, `"loglog"`, `"cloglog"`, `"cauchit"` | At least three ordered categories; requires `rms` (>= 7.0-0) |
| Right-censored survival | `"cox"`¹ | Not applicable | `survival::Surv(time, status)` |
| Parametric survival | `survreg_family(dist = "weibull")` | `dist`: `"exponential"`, `"lognormal"`, `"loglogistic"`, `"gaussian"`, `"logistic"`, `"extreme"`, `"rayleigh"`, `"t"` | `survival::Surv()` response |
| Competing risks | `finegray_family(etype = "cause1")`² | Not applicable | Multi-state `survival::Surv()` response |
| Clustered marginal mean | `gee_family(gaussian(link = "identity"))` | Response: `binomial()`, `poisson()`, `Gamma()`; links limited³ | Cluster identifier through `id` |

¹ Cox models are specified by name; there is no family function.
² `etype` has no default. It names the event of interest, here `"cause1"`.
³ The `geepack` backend accepts only the identity, logit, probit, cloglog,
log, and inverse links. Negative-binomial responses are not supported with
`gee_family()`.

Quasi families are not supported by the likelihood-based GLM selection.

### Fit binomial, Poisson, Gamma, and inverse-Gaussian models

This reproducible data set illustrates each GLM response. The two
positive-response fits use different variance assumptions for the same
illustrative outcome.

```r
set.seed(2026)
n_family <- 240L
family_data <- data.frame(
  x = runif(n_family, 0.5, 3),
  z = rnorm(n_family)
)
eta <- with(family_data, 0.2 + 0.5 * log(x) + 0.25 * z)
mu <- exp(eta)
family_data$binary <- rbinom(n_family, 1, plogis(eta - 0.7))
family_data$count <- rpois(n_family, mu)
family_data$positive <- rgamma(n_family, shape = 5, scale = mu / 5)

fit_binomial <- mfp2(
  binary ~ fp(x, df = 2) + z, data = family_data,
  family = "binomial", verbose = FALSE
)
fit_poisson <- mfp2(
  count ~ fp(x, df = 2) + z, data = family_data,
  family = "poisson", verbose = FALSE
)
fit_gamma <- mfp2(
  positive ~ fp(x, df = 2) + z, data = family_data,
  family = stats::Gamma(link = "log"), verbose = FALSE
)
fit_inverse_gaussian <- mfp2(
  positive ~ fp(x, df = 2) + z, data = family_data,
  family = stats::inverse.gaussian(link = "log"), verbose = FALSE
)
```

### Fit a negative-binomial model

Negative-binomial models require the suggested `fastglm` package (version
0.1.5 or later). When the data show no overdispersion, the fit is the Poisson
limit and theta is reported as `Inf`. Use
`negbin_family()` to choose the link: `"log"` (the default), `"sqrt"`, or
`"identity"`. `family = "negbin"` is shorthand for
`negbin_family(link = "log")` and gives the same model.

Coefficients, fitted functions, and `type = "link"` predictions are on the
chosen link scale; `type = "response"` predictions are expected counts.
The square-root link requires a positive linear predictor and the identity
link a positive mean for every observation. FP candidates that violate
this are skipped with a warning; the link is never changed and fitted
values are never adjusted to make a fit succeed.

```r
if (requireNamespace("fastglm", quietly = TRUE) &&
    packageVersion("fastglm") >= "0.1.5") {
  family_data$overdispersed_count <- rnbinom(n_family, mu = mu, size = 2)

  # Log link: these two specifications are equivalent.
  fit_negbin <- mfp2(
    overdispersed_count ~ fp(x, df = 2) + fp(z, df = 1),
    data = family_data, family = "negbin", verbose = FALSE
  )
  fit_negbin_log <- mfp2(
    overdispersed_count ~ fp(x, df = 2) + fp(z, df = 1),
    data = family_data, family = negbin_family(link = "log"),
    verbose = FALSE
  )

  # Square-root link
  fit_negbin_sqrt <- mfp2(
    overdispersed_count ~ fp(x, df = 2) + fp(z, df = 1),
    data = family_data, family = negbin_family(link = "sqrt"),
    verbose = FALSE
  )
  predict(fit_negbin_sqrt, family_data[1:3, ], type = "response")
}
```

### Fit a multinomial MFP model

Use a factor response with at least three levels, or a matrix of class counts.
The first level is the reference by default; choose another with
`multinomial_family()`.

```r
multinomial_data <- family_data[, c("x", "z")]
linear_b <- with(multinomial_data, 0.3 + log(x) + 0.4 * z)
linear_c <- with(multinomial_data, -0.2 + 0.8 * log(x) - 0.3 * z)
class_probabilities <- cbind(1, exp(linear_b), exp(linear_c))
class_probabilities <- class_probabilities / rowSums(class_probabilities)
multinomial_data$class <- factor(
  apply(class_probabilities, 1, function(p) {
    sample(c("A", "B", "C"), 1, prob = p)
  }),
  levels = c("A", "B", "C")
)

fit_multinomial <- mfp2(
  class ~ fp(x, df = 2) + fp(z, df = 1),
  data = multinomial_data,
  family = multinomial_family(reference = "A"),
  verbose = FALSE
)

# One row per non-reference logit; the selected powers are shared.
coef(fit_multinomial)

# Class probabilities and predicted classes.
predict(fit_multinomial, multinomial_data[1:6, ], type = "response")
predict(fit_multinomial, multinomial_data[1:6, ], type = "class")
```

### Fit an ordinal MFP model

For an ordered response, `ordinal_family()` fits a proportional-odds
model. It requires the suggested `rms` package (version 7.0-0 or later). Supplying an ordered
factor makes the category order explicit.

```r
if (requireNamespace("rms", quietly = TRUE) &&
    utils::packageVersion("rms") >= "7.0-0") {
  ordinal_data <- family_data[, c("x", "z")]
  ordinal_data$rating <- ordered(cut(
    eta + rlogis(n_family),
    breaks = c(-Inf, 0.3, 1.3, Inf),
    labels = c("low", "middle", "high")
  ))
  fit_ordinal <- mfp2(
    rating ~ fp(x, df = 2) + z,
    data = ordinal_data, family = ordinal_family(),
    verbose = FALSE
  )
  predict(fit_ordinal, ordinal_data[1:3, ], type = "response")
}
```

### Fit Cox and parametric survival models

Cox models use `family = "cox"`. For an accelerated failure-time model,
use `survreg_family()`; Weibull is its default distribution. Both accept a
`survival::Surv()` response.

```r
event_time <- rexp(n_family, rate = 0.12 * exp(0.3 * eta))
censor_time <- rexp(n_family, rate = 0.08)
survival_data <- family_data[, c("x", "z")]
survival_data$time <- pmin(event_time, censor_time)
survival_data$status <- as.integer(event_time <= censor_time)

fit_cox <- mfp2(
  survival::Surv(time, status) ~ fp(x, df = 2) + z,
  data = survival_data, family = "cox", verbose = FALSE
)
fit_weibull <- mfp2(
  survival::Surv(time, status) ~ fp(x, df = 2) + z,
  data = survival_data,
  family = survreg_family(dist = "weibull"),
  verbose = FALSE
)
```

### Fit a Fine–Gray competing-risks model

The event response must be a multi-state `Surv()` object: the first
factor level represents censoring, and `etype` identifies the event of
interest. With `strata_action = "both"` (the default), the formula stratum
affects both censoring weights and the baseline subdistribution hazard.

```r
competing_data <- family_data[, c("x", "z")]
competing_data$time <- rexp(n_family, rate = 0.12 * exp(0.2 * eta))
competing_data$event <- factor(
  sample(c("censor", "cause1", "cause2"), n_family, replace = TRUE,
         prob = c(0.35, 0.40, 0.25)),
  levels = c("censor", "cause1", "cause2")
)
competing_data$site <- factor(rep(c("A", "B"), length.out = n_family))

fit_finegray <- mfp2(
  survival::Surv(time, event) ~ fp(x, df = 2) +
    survival::strata(site),
  data = competing_data,
  family = finegray_family(etype = "cause1", strata_action = "both"),
  verbose = FALSE
)
```

### Fit a GEE MFP model for clustered data

Supply a cluster identifier through `id`. Rows from the same cluster need
not be adjacent: `mfp2()` groups them by `id` before fitting. `gee_family()` defaults to an exchangeable working correlation and the
robust sandwich covariance; `std.err` also accepts `"jack"`, `"j1s"`, and
`"fij"`. The retained model is a native `geepack::geeglm` object.

```r
set.seed(2027)
clustered_data <- data.frame(
  id = rep(seq_len(50), each = 4),
  x1 = runif(200, 1, 4),
  x2 = rnorm(200)
)
cluster_effect <- rnorm(50, sd = 0.7)
clustered_data$y <- with(clustered_data, 1 + log(x1) + 0.3 * x2) +
  cluster_effect[clustered_data$id] + rnorm(nrow(clustered_data), sd = 0.4)

fit_gee <- mfp2(
  y ~ fp(x1, df = 2) + fp(x2, df = 1),
  data = clustered_data,
  family = gee_family(gaussian(), corstr = "exchangeable"),
  id = clustered_data$id,
  verbose = FALSE
)

# Robust (sandwich) covariance and coefficients.
coef(fit_gee)
vcov(fit_gee)
```

### Model a spike-at-zero covariate

A spike-at-zero covariate has a distinct group of zero observations and a
positive continuous component. Request spike-at-zero modelling with
`spike = TRUE` inside `fp()`.

```r
set.seed(1)

n <- 200
exposure <- numeric(n)
positive_rows <- sample(seq_len(n), size = 150)
exposure[positive_rows] <- rgamma(length(positive_rows), shape = 2, rate = 0.5)
age <- runif(n, 20, 80)
outcome <-
  1.5 * (exposure == 0) +
  2 * log(ifelse(exposure > 0, exposure, 1)) +
  0.02 * age +
  rnorm(n)

spike_data <- data.frame(outcome, exposure, age)

fit_spike <- mfp2(
  outcome ~ fp(exposure, spike = TRUE) + fp(age),
  data = spike_data,
  family = "gaussian",
  verbose = FALSE
)

fit_spike
plot(fit_spike, terms = "exposure")
```

With the matrix interface, identify spike-at-zero variables by name through
`spike_vars`.

```r
x_spike <- as.matrix(spike_data[, c("exposure", "age")])

fit_spike_matrix <- mfp2(
  x = x_spike,
  y = spike_data$outcome,
  spike_vars = "exposure",
  family = "gaussian",
  verbose = FALSE
)
```

### Investigate interactions with MFPI

`mfpi()` investigates whether the effects of selected continuous covariates
differ across the levels of a categorical grouping variable. In this example,
the effects of `cavol` and `age` are evaluated across the two `svi` groups.

```r
fit_interaction <- mfpi(
  lpsa ~ fp(age) + svi + fp(pgg45) + fp(cavol) + fp(weight) +
    fp(bph) + fp(cp),
  data = prostate,
  group_var = "svi",
  interaction_vars = c("cavol", "age"),
  flex = "flex1",
  center = FALSE,
  include_group_var = TRUE,
  show_models = FALSE,
  verbose = FALSE
)

fit_interaction
summary(fit_interaction)
```

Plot group-specific fitted functions and their differences. Difference curves
are shown on the model's linear-predictor scale.

```r
if (requireNamespace("patchwork", quietly = TRUE)) {
  plot(
    fit_interaction,
    terms = "cavol",
    plot_type = "both"
  )
}
```

## Documentation

The package vignettes provide detailed guidance:

```r
# Practical introduction to fitting, prediction, and plotting
vignette("mfp2-user-guide", package = "mfp2")

# MFP methodology and practical considerations
vignette("mfp-methodology", package = "mfp2")

# Approximate cumulative distribution transformations
vignette("acd-transformations", package = "mfp2")

# Spike-at-zero modelling
vignette("spike-at-zero", package = "mfp2")

# Restricted cubic and B-spline terms
vignette("splines", package = "mfp2")

# MFPI interaction analysis
vignette("interactions", package = "mfp2")
```

Function-level help is available through:

```r
?mfp2
?fp
?rcs
?bs
?mfpi
?"mfp2-methods"
?summary.mfp2
?multinomial_family
?ordinal_family
?survreg_family
?finegray_family
?gee_family
?negbin_family
?predict.mfp2
?plot.mfp2
```

## References

For an introduction to the MFP algorithm, see Royston and Sauerbrei
(2008), *Multivariable Model-Building: A Pragmatic Approach to Regression
Analysis Based on Fractional Polynomials for Modelling Continuous
Variables*. John Wiley & Sons.

For the ACD transformation and its integration into MFP modelling, see:

- Royston (2014). *A smooth covariate rank transformation for use in
  regression models with a sigmoid dose-response function*. The Stata
  Journal, 14(2), 329–341.
  doi: [10.1177/1536867X1401400206](https://doi.org/10.1177/1536867X1401400206)

- Royston and Sauerbrei (2016). *mfpa: Extension of mfp using the ACD
  covariate transformation for enhanced parametric multivariable
  modeling*. The Stata Journal, 16(1), 72–87.
  doi: [10.1177/1536867X1601600109](https://doi.org/10.1177/1536867X1601600109)

For spike-at-zero modelling in `mfp2`, including model selection,
prediction, and plotting, see Kipruto and Sauerbrei (2026),
*Modelling Spike-at-Zero Covariates with Fractional Polynomials in R*.

For the underlying spike-at-zero methodology, see Becher et al. (2012),
*Analysing covariates with spike at zero: a modified FP procedure and
conceptual issues*. Biometrical Journal, 54(5), 686–700.
doi: [10.1002/bimj.201100263](https://doi.org/10.1002/bimj.201100263)

For interaction analyses using `mfpi()`, see Kipruto, Royston, and
Sauerbrei (2026), *Multivariable Fractional Polynomial Interaction
Models in R*. The underlying methods and simulation studies are
described in:

- Royston and Sauerbrei (2004). *A new approach to modelling interactions
  between treatment and continuous covariates in clinical trials by
  using fractional polynomial submodels*. Statistics in Medicine,
  23(16), 2509–2525.
  doi: [10.1002/sim.1815](https://doi.org/10.1002/sim.1815)

- Royston and Sauerbrei (2013). *Interaction of treatment with a
  continuous variable: simulation study of significance level for
  several methods of analysis*. Statistics in Medicine, 32(22),
  3788–3803.
  doi: [10.1002/sim.5813](https://doi.org/10.1002/sim.5813)

- Royston and Sauerbrei (2014). *Interaction of treatment with a
  continuous variable: simulation study of power for several methods
  of analysis*. Statistics in Medicine, 33(27), 4695–4708.
  doi: [10.1002/sim.6308](https://doi.org/10.1002/sim.6308)
