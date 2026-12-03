# G2Gcov

[![License: Apache
2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://www.apache.org/licenses/LICENSE-2.0)

**G2Gcov** implements the Grassia(II)-Geometric (G2G) distribution for
discrete-time survival analysis with both time-varying and
time-invariant covariates, following the methodology of Fader et
al. (2019) and Fader and Hardie (2020).

It also updates a subject’s estimates given how long they have survived:
posterior event probabilities and conditional survival forecasts.

## Installation

Install the released version from CRAN:

``` r

install.packages("G2Gcov")
```

Or install the development version from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("kaloklee/G2Gcov")
```

------------------------------------------------------------------------

## Quick Start

### 1. Primary Focus: Time-Varying Covariates (`survival::heart`)

For dynamic marketing interventions, subscription tracking, or clinical
regimes where covariates evolve over time, data must be structured in
**person-period (long) format**.

Here we convert
[`survival::heart`](https://rdrr.io/pkg/survival/man/heart.html)
(Stanford Heart Transplant Study) from `(start, stop]` daily intervals
into monthly person-period format where `transplant` varies across both
individuals and time:

``` r

library(G2Gcov)

# Convert survival::heart into monthly person-period format
h <- survival::heart
heart_pp <- do.call(rbind, lapply(unique(h$id), function(pid) {
  sub  <- h[h$id == pid, ]
  n_mo <- max(1L, as.integer(ceiling(max(sub$stop) / 30)))
  tr   <- if (any(sub$transplant == "1")) min(sub$start[sub$transplant == "1"]) else Inf
  m    <- seq_len(n_mo)
  data.frame(
    id         = pid,
    month      = m,
    status     = as.integer(any(sub$event == 1) & m == n_mo),
    transplant = if (is.finite(tr)) pmin(1, pmax(0, (m * 30 - tr) / 30)) else 0,
    age        = sub$age[1],
    surgery    = sub$surgery[1]
  )
}))

# Estimate the discrete-time model with an individual time-varying covariate
fit_varying <- G2G_varying_MLE(
  Surv(month, status) ~ transplant + age + surgery,
  data    = heart_pp,
  subject = "id"
)

# Print parameter estimates, standard errors, and Wald confidence intervals
print(fit_varying)

# Plot baseline event probability (p0) and baseline rate (lambda0) densities
plot_p0(fit_varying)
plot_lambda0(fit_varying)

# Predict individual survival curve S(t) along a specific trajectory (Patient 78)
path <- heart_pp[heart_pp$id == 78, c("transplant", "age", "surgery")]
G2G_varying_survival(solution = fit_varying, X_mat = path)

# Posterior update given the first 9 survived months, and conditional survival
# over the next 9 months
hist_path   <- path[1:9, , drop = FALSE]
future_path <- path[10:18, , drop = FALSE]

G2G_varying_posterior_p0(fit_varying, hist_path)
G2G_varying_cond_survival(fit_varying, hist_path, future_path)
```

------------------------------------------------------------------------

### 2. Secondary: Time-Invariant (Static) Covariates (`survival::rotterdam`)

When covariates remain fixed throughout observation (such as baseline
demographics or treatment arms), standard single-record survival
datasets can be modeled directly, including both numeric and
categorical/factor variables:

``` r

library(G2Gcov)

# Bin recurrence time (days) into discrete years
rt <- survival::rotterdam
rt$yr <- pmax(1L, as.integer(ceiling(rt$rtime / 365)))

# Estimate the static model with numeric and factor covariates
fit_static <- G2G_static_MLE(
  Surv(yr, recur) ~ hormon + size + nodes,
  data = rt
)

# Inspect model summary
print(fit_static)

# Plot baseline probability and rate distributions (at reference covariate levels)
plot_p0(fit_static)
plot_lambda0(fit_static)

# Predict survival over 10 years for a specific baseline covariate profile
patient <- data.frame(hormon = 0, size = "20-50", nodes = 2)
G2G_static_survival(fit_static, patient, 10)

# Update for a patient who has survived 5 years (hist = number of survived periods)
G2G_static_posterior_p(fit_static, patient, hist = 5)

# Probability of surviving each of the next 5 years, given survival through year 5
G2G_static_cond_survival(fit_static, patient, hist = 5, future = 5)
```

> **Note on the posterior functions:** with time-varying covariates,
> [`G2G_varying_posterior_p0()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_posterior_p0.md)
> returns the posterior mean of the *baseline* probability $`p_0`$,
> while
> [`G2G_varying_cond_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_cond_survival.md)
> forecasts ahead using the full posterior distribution of $`\lambda`$
> under any planned covariate path (which is especially natural in
> marketing/subscription settings). With time-invariant covariates there
> is no later choice of covariates, so
> [`G2G_static_posterior_p()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_posterior_p.md)
> returns the subject’s *own* probability, hence the name without the
> `0`. The vignette explains the difference in detail.

------------------------------------------------------------------------

## Vignettes

For a more comprehensive demonstration of the package’s functionality,
including the underlying model and the derivation of the posterior
quantities, read the [introductory
vignette](https://kaloklee.github.io/G2Gcov/articles/introduction_to_g2gcov_vignette.html)
online, or build it locally:

``` r

remotes::install_github("kaloklee/G2Gcov", build_vignettes = TRUE)
vignette("introduction_to_g2gcov_vignette", package = "G2Gcov")
```

------------------------------------------------------------------------

## References

- Fader, P. S., Hardie, B. G. S., McCarthy, D., & Vaidyanathan, R.
  (2019). Exploring the equivalence of two common mixture models for
  duration data. *The American Statistician*, 73(3), 288–295.
- Fader, P. S. & Hardie, B. G. S. (2020). *Incorporating Time-Varying
  Covariates in a Simple Mixture Model for Discrete-Time Duration Data*.
  [Research Note](https://brucehardie.com/notes/037/).

------------------------------------------------------------------------

## License & Contact

Licensed under the [Apache License
2.0](https://www.apache.org/licenses/LICENSE-2.0).  
Questions, issues, or contributions: Ka Lok Lee (<kaloklee@gmail.com>).
