# G2Gcov 0.1.0

* Initial CRAN release.
* `G2G_varying_MLE()`: maximum likelihood estimation for G2G models with
  time-varying covariates in person-period format. Supports inline right-hand
  side formula transformations and interactions, input validation, automatic
  covariate standardization with back-transformation of both coefficients and
  `alpha`, and Delta-method standard errors and Wald confidence intervals.
* `G2G_static_MLE()`: maximum likelihood estimation for G2G models with
  time-invariant covariates in standard single-record survival format.
* `G2G_varying_survival()`, `G2G_varying_retention()`, `G2G_static_survival()`,
  and `G2G_static_retention()`: compute discrete-time survival curves and
  period-to-period retention rates.
* `G2G_varying_posterior_p0()`, `G2G_varying_cond_survival()`,
  `G2G_static_posterior_p()`, and `G2G_static_cond_survival()`: posterior mean
  event probabilities and conditional survival forecasts given a subject's
  observed survival history.
* `print.G2Gcov()`: S3 print method displaying convergence status,
  log-likelihood, AIC, and a formatted parameter table with standard errors and
  Wald confidence intervals.
* `plot_p0()` and `plot_lambda0()`: visualize the implied baseline event
  probability density (`p0`) and latent Gamma baseline rate density (`lambda0`).
* Re-exports `survival::Surv` so users do not need to attach `survival`
  separately.
