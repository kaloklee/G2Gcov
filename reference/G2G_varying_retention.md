# Retention Rates for the G2G Model with Time-Varying Covariates

Computes the period-by-period retention rate implied by a fitted G2G
model for one covariate path: the probability of surviving period t
given survival through period t - 1, `S(t) / S(t - 1)`, where `S` is the
curve from
[`G2G_varying_survival`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_survival.md).

## Usage

``` r
G2G_varying_retention(solution, X_mat)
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

Numeric vector of length T + 1: a leading 1 (for time 0), then
S(1)/S(0), S(2)/S(1), ..., S(T)/S(T-1).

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
  path <- heart_pp[heart_pp$id == 78, c("transplant", "age", "surgery")]
  G2G_varying_retention(fit, path)
#>  [1] 1.0000000 0.6617632 0.7752144 0.8314342 0.8651049 0.8875465 0.9035791
#>  [8] 0.9156074 0.9609198 0.9630526 0.9649646 0.9666884 0.9682506 0.9696728
#> [15] 0.9709730 0.9721663 0.9732654 0.9742809 0.9752221
# }
```
