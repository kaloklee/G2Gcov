# Print a Fitted G2Gcov Model

Displays a formatted summary of a G2G model fit returned by
[`G2G_static_MLE`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_MLE.md)
(time-invariant covariates) or
[`G2G_varying_MLE`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_MLE.md)
(time-varying covariates), including convergence status, log-likelihood,
AIC, and a parameter table with standard errors and Wald confidence
intervals at the fitted confidence level.

## Usage

``` r
# S3 method for class 'G2Gcov'
print(x, digits = 4, ...)
```

## Arguments

- x:

  A fitted model object of class `"G2Gcov"`.

- digits:

  Integer. Number of decimal places to print. Default 4.

- ...:

  Further arguments passed to or from other methods (unused).

## Value

Invisibly returns `x`.

## Details

Both fitting functions return an object of class `"G2Gcov"`, and this
one method prints either. It only relies on the elements the two have in
common: `par`, `par_stderr`, `par_lower`, `par_upper`, `value`,
`convergence`, and optional `level`. If any of the standard errors or
confidence limits are missing or `NA` (the fitting functions return `NA`
when the Hessian at the optimum is singular or not positive definite),
they print as `NA` and a note is added below the table.

## See also

[`G2G_static_MLE`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_MLE.md),
[`G2G_varying_MLE`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_MLE.md)

## Examples

``` r
# \donttest{
  fit <- G2G_static_MLE(Surv(time, status) ~ age + celltype,
                        data = survival::veteran)
  print(fit)
#> G2G Model Fit
#> ---------------------------------------------------- 
#> Convergence:       Converged (code 0)
#> Log-likelihood:    -733.1773
#> AIC:               1478.3546
#> Parameters:        6
#> 
#> Coefficients:
#>                    Estimate  Std.Error Lower.95     Upper.95
#> r (shape)           24.4605    65.4851   0.1287    4648.1721
#> alpha (rate)      8031.0071 23544.1149  25.6651 2513022.5107
#> age                  0.0074     0.0097  -0.0115       0.0264
#> celltypesmallcell    1.0711     0.2450   0.5910       1.5513
#> celltypeadeno        1.2015     0.2819   0.6489       1.7541
#> celltypelarge        0.2415     0.2840  -0.3151       0.7981
#> 
#> Note: Wide confidence intervals for r and alpha reflect a flat likelihood ridge (common with small samples, few observed events, or very low unobserved heterogeneity). Interpret r and alpha jointly (e.g., via plot_p0() or plot_lambda0()).
# }
```
