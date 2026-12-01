# Survival Curve for the G2G Model with Time-Varying Covariates

Computes the survival curve implied by a fitted G2G model for one
covariate path: `S(t) = (1 + C(t) / alpha)^(-r)`, where `C(t)` is the
cumulative sum, over periods 1 to t, of the exponentiated linear
predictor (covariates times coefficients), and `S(0) = 1`.

## Usage

``` r
G2G_varying_survival(solution, X_mat)
```

## Arguments

- solution:

  A fitted model of class `"G2Gcov"` returned by
  [`G2G_varying_MLE`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_MLE.md).
  Its `par` holds r, alpha and the coefficients on the original
  covariate scale (alpha already absorbs the centering used in fitting),
  so `X_mat` needs no centering or scaling.

- X_mat:

  Covariate values for each period, one row per period (t = 1, ..., T).
  Either a data frame containing the original covariate variables
  (factors and dummy variables are coded as in the fit, using the stored
  terms and factor levels; missing values are an error), or a matrix
  whose columns are named like the model coefficients (any order) or, if
  unnamed, already in the same order as the coefficients.

## Value

Numeric vector of length T + 1 with the survival probabilities S(0) = 1,
S(1), ..., S(T).

## Examples

``` r
# \donttest{
  h <- survival::heart
  heart_pp <- do.call(rbind, lapply(unique(h$id), function(pid) {
    sub  <- h[h$id == pid, ]
    n_mo <- max(1L, as.integer(ceiling(max(sub$stop) / 30)))
    tr   <- if (any(sub$transplant == "1")) min(sub$start[sub$transplant == "1"]) else Inf
    m    <- seq_len(n_mo)
    data.frame(id = pid, month = m,
               status = as.integer(any(sub$event == 1) & m == n_mo),
               transplant = as.integer(tr < m * 30),
               age = sub$age[1], surgery = sub$surgery[1])
  }))
  fit <- G2G_varying_MLE(
    Surv(month, status) ~ transplant + age + surgery,
    data    = heart_pp,
    subject = "id"
  )
  # Survival curve for the covariate path of Patient 78
  path <- heart_pp[heart_pp$id == 78, c("transplant", "age", "surgery")]
  G2G_varying_survival(fit, path)
#>  [1] 1.0000000 0.6617632 0.5130084 0.4265327 0.3689955 0.3275007 0.2959228
#>  [8] 0.2709491 0.2603603 0.2507407 0.2419559 0.2338960 0.2264699 0.2196017
#> [15] 0.2132273 0.2072924 0.2017505 0.1965617 0.1916913
# }
```
