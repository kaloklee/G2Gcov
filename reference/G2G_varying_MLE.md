# Fit G2G Model with Time-Varying Covariates

Fits a Grassia(II)-Geometric (G2G) survival model with time-varying
covariates using maximum likelihood estimation. Covariates are centered
and scaled internally to keep the likelihood numerically stable, and the
results are converted back to the original covariate scale.

## Usage

``` r
G2G_varying_MLE(fo, data, subject, level = 0.95)
```

## Arguments

- fo:

  Formula object specifying the model in the format
  `Surv(time, status) ~ x1 + x2 + ...` where time is the observation
  time, status is the event indicator, and x1, x2, etc. are time-varying
  covariates. Transformations (such as `I(x - 60)`, `log(x)`, or
  `factor(x)`) and interactions are supported on the right-hand side,
  but the intercept must be kept (no `- 1` or `+ 0`): the intercept
  column is always dropped because \\\alpha\\ plays its role.

- data:

  Data frame containing all variables specified in the formula. Data
  should be in long format with one row per time point per subject
  (person-period format). Rows are sorted by subject and time
  internally. Within each subject, the time variable must run 1, 2, 3,
  ... with no gaps or duplicates. A subject counts as having had an
  event if the status variable is 1 on any of their rows, and the event
  is placed in the subject's last period.

- subject:

  Character string specifying the name of the subject ID column in the
  data frame. This column identifies which observations belong to the
  same subject over time.

- level:

  Confidence level for the Wald confidence intervals, a single number
  strictly between 0 and 1. Default is 0.95.

## Value

A list of class `"G2Gcov"` containing the optimization results from
[`optim`](https://rdrr.io/r/stats/optim.html) with additional elements.
All estimates, standard errors and confidence bounds are reported on the
original covariate scale (only `hessian` is on the internal
parameterization):

- par:

  Parameter estimates. First two are r and alpha (shape and rate
  parameters), remaining are covariate coefficients in original units.

- par_stderr:

  Standard errors of parameter estimates (named like `par`). For r and
  alpha these come from the delta method, e.g. SE(r) is approximately r
  \* SE(log r). If the Hessian is not positive definite (or cannot be
  inverted) a warning is issued and these are `NA`.

- par_upper:

  Upper bounds of the Wald confidence intervals at the requested
  `level`. For r and alpha the interval is formed on the log scale and
  exponentiated.

- par_lower:

  Lower bounds of the Wald confidence intervals at the requested `level`

- level:

  The confidence level used for `par_lower` and `par_upper`

- value:

  Negative log-likelihood at the optimum

- convergence:

  Convergence code (0 indicates successful convergence; a warning is
  issued for any other code)

- hessian:

  Hessian matrix at the optimum, on the internal parameterization (log
  r, log alpha, standardized coefficients), with row and column names

- center:

  Covariate means used internally for centering

- scale:

  Covariate standard deviations used internally for scaling

- terms:

  The `terms` object for the covariates, used to code new data in
  [`G2G_varying_survival`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_survival.md)

- xlevels:

  Factor levels of the covariates at fitting time, also used to code new
  data

## Examples

``` r
# \donttest{
  # Convert survival::heart into monthly person-period format
  h <- survival::heart
  heart_pp <- do.call(rbind, lapply(unique(h$id), function(pid) {
    sub  <- h[h$id == pid, ]
    n_mo <- max(1L, as.integer(ceiling(max(sub$stop) / 30)))
    tr   <- if (any(sub$transplant == "1")) min(sub$start[sub$transplant == "1"]) else Inf
    m    <- seq_len(n_mo)
    data.frame(id = pid, month = m,
               status = as.integer(any(sub$event == 1) & m == n_mo),
               transplant = if (is.finite(tr)) pmin(1, pmax(0, (m * 30 - tr) / 30)) else 0,
               age = sub$age[1], surgery = sub$surgery[1])
  }))
  fit <- G2G_varying_MLE(
    Surv(month, status) ~ transplant + age + surgery,
    data    = heart_pp,
    subject = "id"
  )
  print(fit)
#> G2G Model Fit
#> ---------------------------------------------------- 
#> Convergence:       Converged (code 0)
#> Log-likelihood:    -235.776
#> AIC:               481.5519
#> Parameters:        5
#> 
#> Coefficients:
#>              Estimate Std.Error Lower.95 Upper.95
#> r (shape)      0.6069    0.1689   0.3518   1.0472
#> alpha (rate)   1.3366    0.5988   0.5555   3.2160
#> transplant    -0.2541    0.4126  -1.0627   0.5545
#> age            0.0371    0.0209  -0.0039   0.0781
#> surgery       -1.7075    0.6160  -2.9149  -0.5001

  # 90% confidence intervals instead of the default 95%
  fit90 <- G2G_varying_MLE(
    Surv(month, status) ~ transplant + age + surgery,
    data    = heart_pp,
    subject = "id",
    level   = 0.90
  )
# }
```
