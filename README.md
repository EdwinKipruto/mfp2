# `mfp2`

<!-- badges: start -->
[![R-CMD-check](https://github.com/EdwinKipruto/mfp2/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EdwinKipruto/mfp2/actions/workflows/R-CMD-check.yaml)
[![CRAN version](https://www.r-pkg.org/badges/version/mfp2)](https://cran.r-project.org/package=mfp2)
[![Total CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/mfp2?color=blue)](https://cran.r-project.org/package=mfp2)
<!-- badges: end -->

## Overview

`mfp2` fits multivariable regression models in which the functional forms of
continuous covariates are selected together with the variables. The effect of
a continuous covariate can be modelled by a fractional polynomial (FP), a
restricted cubic spline, or a cubic B-spline, and these can be combined in
the same model, for example `fp(x1) + rcs(x2) + bs(x3)`. The user chooses the
type of function for each covariate. The multivariable fractional polynomial
(MFP) algorithm then selects the variables and the complexity of each
function, using p-values, AIC, or BIC.

Supported responses include Gaussian, binomial, Poisson, Gamma, inverse
Gaussian, and negative-binomial outcomes; unordered multinomial and ordinal
outcomes; Cox, parametric survival, and Fine–Gray competing-risks models; and
clustered marginal models fitted by generalized estimating equations (GEE).
Some model families require additional packages; see
[Supported model families](#supported-model-families).

The main features are:

- **fractional polynomials** (`fp()`), with powers selected from a set of
  candidates or fixed in advance by the user;
- **splines** (`rcs()` and `bs()`), with selection among omission, a linear
  effect, and nested splines up to a maximum number of degrees of freedom;
- **approximate cumulative distribution (ACD) transformations** for
  sigmoid-shaped effects;
- **spike-at-zero modelling** for covariates with a distinct group of zeros
  and otherwise positive values, with FP or spline terms; and
- **interaction analysis** (`mfpi()`) between a categorical grouping variable,
  such as treatment group, and continuous, binary, or categorical predictors.
  Spline terms are not available in `mfpi()`.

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

plot(fit, terms = "cavol")
```

Use `confint()` and `logLik()` to inspect the fitted model and `update()` to
refit with different settings, for example `update(fit, criterion = "aic")`.
The `anova()`, `drop1()` and `add1()` methods for `mfp2` objects report an
error because those procedures would treat selected basis columns as fixed in
advance. See `?"mfp2-methods"`.

To keep a known functional form instead of selecting one, give the powers
and set `fixed_powers = TRUE`, for example `fp(age, powers = c(0, 1),
fixed_powers = TRUE)`. The term is then only tested for inclusion.

### Fit a model with spline terms

Use `rcs()` for a restricted cubic spline and `bs()` for a cubic B-spline.
Spline and FP terms can be combined in the same model. The example uses the
simulated `art` data:

```r
data("art")

fit_splines <- mfp2(
  y ~ rcs(x5, df = 4) + bs(x6, df = 6) + fp(x1) + fp(x3) + fp(x7) +
    fp(x10) + x2 + x8,
  data = art,
  criterion = "aic",
  verbose = FALSE
)
summary(fit_splines)
plot(fit_splines, terms = "x1")
plot(fit_splines, terms = "x5", show_knots = TRUE)
plot(fit_splines, terms = "x6", show_knots = TRUE)
```

The `df` argument sets the maximum number of spline coefficients; the default
is 4 for `rcs()` and 6 for `bs()`. In this example, AIC selects a restricted
cubic spline with 3 df for `x5`, a B-spline with 6 df for `x6`, and an FP1
function with power 3 for `x1`. The effects of `x3`, `x7`, `x8`, and `x10` are
linear, and `x2` is omitted.

By default, the knots are placed at quantiles of the covariate; they can also
be supplied with the `knots` argument. For covariates with a spike at zero,
both functions accept `catzero` and `spike`. For the selection procedure, the
choice of knots, and extrapolation, see
`vignette("splines", package = "mfp2")`.

### Use the matrix interface

The covariates can also be supplied as a numeric matrix and the outcome as a
separate argument. By default, continuous covariates are modelled by FPs. To
model a covariate by a spline, name it in the `splines` argument:

```r
x <- as.matrix(prostate[, c("age", "cavol", "weight", "svi")])
y <- prostate$lpsa

fit_matrix <- mfp2(x, y, splines = c(cavol = "rcs"), verbose = FALSE)
```

To set the df or the knots, use `rcs_spec()` or `bs_spec()`, for example
`splines = list(cavol = rcs_spec(df = 3))`.

### Supported model families

Choose `family` according to the response. The table below shows each family
with its default settings; to use another option, change the value of the
argument shown, for example `binomial(link = "probit")`,
`negbin_family(link = "sqrt")`, or `survreg_family(dist = "lognormal")`.

| Response or model | Family (default settings) | Other supported options | Requirement |
| --- | --- | --- | --- |
| Continuous | `gaussian(link = "identity")` | `link`: `"log"`, `"inverse"` | Numeric response |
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
| Clustered marginal mean | `gee_family(gaussian(link = "identity"))` | Response: `binomial()`, `poisson()`, `Gamma()`; links limited³ | Cluster identifier through `id`; requires `geepack` |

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
  family = binomial(link = "logit"), verbose = FALSE
)
fit_poisson <- mfp2(
  count ~ fp(x, df = 2) + z, data = family_data,
  family = poisson(link = "log"), verbose = FALSE
)
fit_gamma <- mfp2(
  positive ~ fp(x, df = 2) + z, data = family_data,
  family = Gamma(link = "log"), verbose = FALSE
)
fit_inverse_gaussian <- mfp2(
  positive ~ fp(x, df = 2) + z, data = family_data,
  family = inverse.gaussian(link = "log"), verbose = FALSE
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
link a positive mean for every observation.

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
not be adjacent: `mfp2()` groups them by `id` before fitting. In
`gee_family()`, the main options are:

- `corstr`, the working correlation: `"exchangeable"` (the default),
  `"independence"`, or `"ar1"`;
- `std.err`, the method for standard errors: `"san.se"` (the default, robust
  sandwich) or the jackknife estimators `"jack"`, `"j1s"`, and `"fij"`.

The retained model is a native `geepack::geeglm` object.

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
  family = gee_family(gaussian(), corstr = "exchangeable", std.err = "san.se"),
  id = clustered_data$id,
  verbose = FALSE
)

# Coefficients and robust (sandwich) covariance.
coef(fit_gee)
vcov(fit_gee)

# The same model with jackknife standard errors.
fit_gee_jack <- update(
  fit_gee,
  family = gee_family(gaussian(), corstr = "exchangeable", std.err = "jack")
)
vcov(fit_gee_jack)
```

### Model a spike-at-zero covariate

A spike-at-zero covariate has a distinct group of zeros and otherwise positive
values. An example is smoking measured in pack-years, which is zero for people
who have never smoked. With `spike = TRUE`, a zero indicator is added, and the
selection procedure decides whether the function of the positive values, the
indicator, or both are retained. The option is available for FP terms
(`fp()`) and spline terms (`rcs()` and `bs()`):

```r
set.seed(1)

n <- 200
pack_years <- numeric(n)
smokers <- sample(seq_len(n), size = 150)
pack_years[smokers] <- rgamma(length(smokers), shape = 2, rate = 0.1)
age <- runif(n, 20, 80)
outcome <-
  1.5 * (pack_years == 0) +
  log(ifelse(pack_years > 0, pack_years, 1)) +
  0.02 * age +
  rnorm(n)

spike_data <- data.frame(outcome, pack_years, age)

# FP function for the positive values
fit_spike <- mfp2(
  outcome ~ fp(pack_years, spike = TRUE) + fp(age),
  data = spike_data,
  family = gaussian(),
  verbose = FALSE
)
fit_spike
plot(fit_spike, terms = "pack_years")

# Restricted cubic spline for the positive values
fit_spike_rcs <- mfp2(
  outcome ~ rcs(pack_years, df = 4, spike = TRUE) + fp(age),
  data = spike_data,
  family = gaussian(),
  verbose = FALSE
)
fit_spike_rcs
plot(fit_spike_rcs, terms = "pack_years")

# Cubic B-spline for the positive values
fit_spike_bs <- mfp2(
  outcome ~ bs(pack_years, df = 6, spike = TRUE) + fp(age),
  data = spike_data,
  family = gaussian(),
  verbose = FALSE
)
fit_spike_bs
plot(fit_spike_bs, terms = "pack_years")
```

In all three models, the function of pack-years and the zero indicator are
retained. The selected functions are `log(pack_years)`, a restricted cubic
spline with 3 df, and a B-spline with 4 df.

In the matrix interface, name the spike-at-zero covariates in `spike_vars`. For
a spline, also name the covariate in `splines`:

```r
x_spike <- as.matrix(spike_data[, c("pack_years", "age")])

fit_spike_matrix <- mfp2(
  x = x_spike,
  y = spike_data$outcome,
  splines = c(pack_years = "rcs"),
  spike_vars = "pack_years",
  family = gaussian(),
  verbose = FALSE
)
```

For details, see `vignette("spike-at-zero", package = "mfp2")`.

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
?"mfpi-methods"
?predict.mfpi
?plot.mfpi
```

## References

For an introduction to the MFP algorithm, see Royston and Sauerbrei
(2008), *Multivariable Model-Building: A Pragmatic Approach to Regression
Analysis Based on Fractional Polynomials for Modelling Continuous
Variables*. John Wiley & Sons.

For spline terms, see:

- Harrell (2015). *Regression Modeling Strategies: With Applications to
  Linear Models, Logistic and Ordinal Regression, and Survival Analysis*,
  2nd edition. Springer, for restricted cubic splines.

- de Boor (2001). *A Practical Guide to Splines*, revised edition. Springer,
  for B-splines.

- Royston and Sauerbrei (2007). *Multivariable modeling with cubic
  regression splines: a principled approach*. The Stata Journal, 7(1), 45–70,
  for the selection of splines within the MFP approach.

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
