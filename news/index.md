# Changelog

## G2Gcov 0.1.0

- Initial CRAN release.
- [`G2G_varying_MLE()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_MLE.md):
  maximum likelihood estimation for G2G models with time-varying
  covariates in person-period format. Supports inline right-hand side
  formula transformations and interactions, input validation, automatic
  covariate standardization with back-transformation of both
  coefficients and `alpha`, and Delta-method standard errors and Wald
  confidence intervals.
- [`G2G_static_MLE()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_MLE.md):
  maximum likelihood estimation for G2G models with time-invariant
  covariates in standard single-record survival format.
- [`G2G_varying_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_survival.md),
  [`G2G_varying_retention()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_retention.md),
  [`G2G_static_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_survival.md),
  and
  [`G2G_static_retention()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_retention.md):
  compute discrete-time survival curves and period-to-period retention
  rates.
- [`G2G_varying_posterior_p0()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_posterior_p0.md),
  [`G2G_varying_cond_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_cond_survival.md),
  [`G2G_static_posterior_p()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_posterior_p.md),
  and
  [`G2G_static_cond_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_cond_survival.md):
  posterior mean event probabilities and conditional survival forecasts
  given a subject’s observed survival history.
- [`print.G2Gcov()`](https://kaloklee.github.io/G2Gcov/reference/print.G2Gcov.md):
  S3 print method displaying convergence status, log-likelihood, AIC,
  and a formatted parameter table with standard errors and Wald
  confidence intervals.
- [`plot_p0()`](https://kaloklee.github.io/G2Gcov/reference/plot_p0.md)
  and
  [`plot_lambda0()`](https://kaloklee.github.io/G2Gcov/reference/plot_lambda0.md):
  visualize the implied baseline event probability density (`p0`) and
  latent Gamma baseline rate density (`lambda0`).
- Re-exports
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) so
  users do not need to attach `survival` separately.
