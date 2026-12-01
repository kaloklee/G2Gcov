# Conditional Survival Over Planned Future Periods Given History

For a customer who has survived the periods in a covariate history,
computes the probability of surviving each of the next `s` periods under
a planned covariate path: \\P(T \> t + k \mid T \> t)\\ for \\k = 1,
\dots, s\\.

## Usage

``` r
G2G_varying_cond_survival(solution, X_hist, X_future)
```

## Arguments

- solution:

  A fitted model of class `"G2Gcov"` returned by
  [`G2G_varying_MLE`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_MLE.md).
  Its `par` holds r, alpha and the coefficients on the original
  covariate scale (alpha already absorbs the centering used in fitting),
  so `X_mat` needs no centering or scaling.

- X_hist:

  Covariate values for each period the customer has survived, one row
  per period, in any of the forms accepted by `X_mat` in
  [`G2G_varying_survival`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_survival.md).
  The history must contain only event-free periods. `NULL` (no history)
  gives the unconditional survival curve for the planned path.

- X_future:

  Planned covariate values for the periods to forecast, one row per
  future period (periods t + 1, ..., t + s), in the same form as
  `X_hist`. At least one row is required.

## Value

Numeric vector of length s + 1: a leading 1 (no additional periods),
then the probability of surviving 1, 2, ..., s additional periods given
survival through the history.

## Details

The customer's history updates the distribution of the baseline rate to
\\\mathrm{Gamma}(r, \alpha + C(t))\\, and averaging the future survival
over that posterior gives \$\$P(T \> t + k \mid T \> t) =
\left(\frac{\alpha + C(t)}{\alpha + C(t + k)}\right)^r,\$\$ where \\C(m)
= \sum\_{j=1}^{m} e^{z(j)\beta'}\\ accumulates the history and then the
planned covariates. This equals \\S(t + k) / S(t)\\ from
[`G2G_varying_survival`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_survival.md)
for the combined path. The history length \\t\\ and the horizon \\s\\
are taken from the number of rows of `X_hist` and `X_future`.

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
               transplant = if (is.finite(tr)) pmin(1, pmax(0, (m * 30 - tr) / 30)) else 0,
               age = sub$age[1], surgery = sub$surgery[1])
  }))
  fit <- G2G_varying_MLE(
    Surv(month, status) ~ transplant + age + surgery,
    data    = heart_pp,
    subject = "id"
  )
  # Survived 6 months; forecast the next 6 months along the remaining path
  path   <- heart_pp[heart_pp$id == 78, c("transplant", "age", "surgery")]
  hist   <- path[1:6, , drop = FALSE]
  future <- path[7:12, , drop = FALSE]
  G2G_varying_cond_survival(fit, hist, future)
#> [1] 1.0000000 0.9250585 0.8762463 0.8337093 0.7962355 0.7629144 0.7330475
# }
```
