# Introduction to G2Gcov: Discrete-Time Duration Models with Time-Varying Covariates

## Package Overview

`G2Gcov` implements maximum likelihood estimation, diagnostic plotting,
and survival/retention trajectory forecasting of the
Grassia(II)-Geometric (G2G) distribution for discrete-time duration data
with both time-varying and time-invariant covariates and unobserved
cross-sectional heterogeneity, following the methodology of Fader et
al. (2019) and Fader and Hardie (2020). It also provides posterior
updating given a subject’s survival history, with posterior mean event
probabilities and conditional survival forecasts.

| Function | Purpose |
|:---|:---|
| [`G2G_varying_MLE()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_MLE.md) | Maximum likelihood estimation with time-varying covariates |
| [`G2G_static_MLE()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_MLE.md) | Maximum likelihood estimation with time-invariant covariates |
| [`print()`](https://rdrr.io/r/base/print.html) | S3 print method displaying estimates, SEs, Wald confidence intervals, and AIC |
| [`plot_p0()`](https://kaloklee.github.io/G2Gcov/reference/plot_p0.md) | Plot baseline per-period event probability density $`p_0`$ across the cohort |
| [`plot_lambda0()`](https://kaloklee.github.io/G2Gcov/reference/plot_lambda0.md) | Plot baseline rate density $`\lambda_0`$ across the cohort |
| [`G2G_varying_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_survival.md) | Compute discrete-time survival function $`S(t)`$ along dynamic covariate paths |
| [`G2G_varying_retention()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_retention.md) | Compute period-to-period retention function $`R(t)`$ along dynamic covariate paths |
| [`G2G_static_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_survival.md) | Compute discrete-time survival function $`S(t)`$ under static covariates |
| [`G2G_static_retention()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_retention.md) | Compute period-to-period retention function $`R(t)`$ under static covariates |
| [`G2G_varying_posterior_p0()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_posterior_p0.md) | Posterior mean of the baseline per-period event probability $`p_0`$ given a subject’s survived covariate history |
| [`G2G_varying_cond_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_cond_survival.md) | Conditional survival over planned future periods given a survived covariate history |
| [`G2G_static_posterior_p()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_posterior_p.md) | Posterior mean of a subject’s per-period event probability given `hist` survived periods |
| [`G2G_static_cond_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_cond_survival.md) | Conditional survival over `future` periods given `hist` survived periods |

------------------------------------------------------------------------

## Time-Varying Covariates in the G2G Model

The G2G model is a discrete-time duration model in which the
individual-level per-period event probability is reparameterized as
$`p_0 = 1 - e^{-\lambda}`$, with
$`\lambda \sim \text{Gamma}(r, \alpha)`$ across subjects to capture
unobserved heterogeneity. Time-varying covariates in period $`j`$,
$`z(j)`$, enter via a complementary log-log link with coefficients
$`\beta`$,

``` math
p_j = 1 - \exp\left(-\lambda e^{z(j)'\beta}\right),
```

which yields the closed-form survivor function

``` math
S(t) = \left(\frac{\alpha}{\alpha + C(t)}\right)^r, \quad C(t) = \sum_{j=1}^{t} e^{z(j)'\beta}.
```

The probability mass function (PMF) is:

``` math
P(t) = \left(\frac{\alpha}{\alpha + C(t-1)}\right)^r - \left(\frac{\alpha}{\alpha + C(t)}\right)^r
```

The likelihood function simply consists of the PMF and $`S(t)`$ for
uncensored and censored subjects, respectively.

### Required Format for Time-Varying Covariates Data

Data must be in **person-period (long) format**:

- One row per subject per time period.
- A subject identifier column linking rows to the same individual.
- A duration-time index (`month` or `time`) measuring periods since the
  subject started observation. Every subject must begin at period `1`
  and run sequentially (`1, 2, 3, ...`) with no gaps or duplicates; late
  entry (left truncation) is not supported.
- An event indicator equaling 1 in the period the event occurred, and 0
  in all preceding periods. All 0s through the last observed period for
  censored subjects.

| Column | Type | Description |
|:---|:---|:---|
| `id` | Identifier | Unique subject identifier (numeric, character, or factor) |
| `month` (or `time`) | Integer | Sequential discrete duration-time index starting at 1 ($`1, 2, 3, \dots`$) with no gaps |
| `status` | Binary (0/1) | 1 if the event occurred in that specific period; 0 in the preceding periods; all 0s through the last observed period for censored subjects |
| `transplant, age, ...` | Numeric / Factor | Dynamic or static covariates (continuous, binary, or multi-level) |

Factor and character covariates are expanded into dummy variables
through standard R formula mechanics (`model.matrix`, treatment
contrasts).

------------------------------------------------------------------------

## Example 1: Time-Varying Covariates (`survival::heart`)

To demonstrate an **individual- and time-varying** covariate, we use the
Stanford Heart Transplant dataset
([`survival::heart`](https://rdrr.io/pkg/survival/man/heart.html), 103
patients). Because
[`survival::heart`](https://rdrr.io/pkg/survival/man/heart.html) is
stored in continuous `(start, stop]` daily intervals, we first convert
it into discrete 30-day months so that it is in the **person-period
format** required by
[`G2G_varying_MLE()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_MLE.md).
In the resulting `heart_pp` data frame, `transplant` switches from `0`
to `1` in each patient’s own transplant month, while `age` (already
centered around age 48 in
[`survival::heart`](https://rdrr.io/pkg/survival/man/heart.html)) and
`surgery` (prior bypass surgery) remain fixed per patient.

``` r

library(G2Gcov)

# Convert survival::heart from (start, stop] daily intervals to monthly person-period format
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
    transplant = as.integer(tr < m * 30),
    age        = sub$age[1],
    surgery    = sub$surgery[1]
  )
}))

# Inspect the person-period structure (notice Patient 4 switching transplant from 0 to 1)
round(head(heart_pp, 10), 2)
#>    id month status transplant    age surgery
#> 1   1     1      0          0 -17.16       0
#> 2   1     2      1          0 -17.16       0
#> 3   2     1      1          0   3.84       0
#> 4   3     1      1          1   6.30       0
#> 5   4     1      0          0  -7.74       0
#> 6   4     2      1          1  -7.74       0
#> 7   5     1      1          0 -27.21       0
#> 8   6     1      1          0   6.60       0
#> 9   7     1      0          0   2.87       0
#> 10  7     2      0          1   2.87       0
```

With the data in person-period format, we estimate the model by
supplying the formula and the subject identifier. Please note that both
estimation functions require at least one covariate on the right-hand
side of the formula.

``` r

# Estimate the discrete-time model with an individual time-varying covariate
fit_varying <- G2G_varying_MLE(
  Surv(month, status) ~ transplant + age + surgery,
  data    = heart_pp,
  subject = "id"
)

# View parameter estimates, standard errors, and Wald confidence intervals
print(fit_varying)
#> G2G Model Fit
#> ---------------------------------------------------- 
#> Convergence:       Converged (code 0)
#> Log-likelihood:    -234.2438
#> AIC:               478.4877
#> Parameters:        5
#> 
#> Coefficients:
#>              Estimate Std.Error Lower.95 Upper.95
#> r (shape)      0.6771    0.1839   0.3976   1.1530
#> alpha (rate)   1.2259    0.5593   0.5013   2.9979
#> transplant    -0.6998    0.3635  -1.4123   0.0127
#> age            0.0416    0.0202   0.0020   0.0812
#> surgery       -1.6220    0.5783  -2.7555  -0.4885
```

### Interpreting the Coefficients

Each coefficient $`\beta_k`$ acts on the complementary log-log scale, so
$`e^{\beta_k}`$ is a hazard ratio: a one-unit increase in a numeric
covariate, or a switch from the reference level to a given factor level,
multiplies the latent per-period rate $`\lambda`$ by $`e^{\beta_k}`$ (it
does not multiply the per-period event probability $`p`$ directly). A
positive $`\beta_k`$ raises the per-period event probability (shorter
durations); a negative $`\beta_k`$ lowers it (longer durations).

The baseline per-period event probability, $`p_0 = 1 - e^{-\lambda}`$
with $`\lambda \sim \text{Gamma}(r, \alpha)`$, describes subjects at
zero for numeric covariates and at the reference level of each factor
(here, a 48-year-old patient without prior bypass surgery and prior to
transplant).

Hazard ratios are expressed per unit of each covariate, so raw
coefficients are not comparable across covariates measured on different
scales, such as binary `transplant` and continuous `age`. To make an
effect concrete, compute the hazard ratio for a meaningful change
$`\Delta`$, $`e^{\beta_k \Delta}`$. An effect is distinguishable from
zero when the confidence interval for $`\beta_k`$ excludes $`0`$
(equivalently, when the interval for the hazard ratio excludes $`1`$).

### Estimation Details

Internally,
[`G2G_varying_MLE()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_MLE.md)
applies several techniques to ensure robust numerical optimization:

- **Automatic Standardization:** To improve numerical stability and
  convergence of the BFGS algorithm, all covariates are automatically
  standardized (centered and scaled) prior to maximizing the likelihood.
  Upon convergence, both the covariate coefficients and the baseline
  rate parameter $`\alpha`$ (along with its Delta-method standard error,
  accounting for covariances with $`\beta`$) are rescaled back to the
  original covariate metric, ensuring the output is immediately
  interpretable on the scale of the original data.
- **Delta Method for Standard Errors:** The optimization routines
  estimate baseline parameters in an unconstrained space (e.g., using
  $`\log(r)`$ and $`\log(\alpha)`$ to enforce strict positivity
  constraints). The package computes the inverse Hessian matrix and
  applies the multivariate Delta method to derive standard errors on
  their original scale.
- **Wald Confidence Limits:** Using Delta method standard errors, the
  package automatically calculates and reports Wald confidence
  intervals: symmetric for the covariate coefficients, and computed on
  the log scale for $`r`$ and $`\alpha`$ so they remain strictly
  positive. By default, it reports 95% confidence limits, which can be
  modified via the `level` argument (e.g., `level = 0.99`).
- [`G2G_static_MLE()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_MLE.md)
  applies these same optimization and standardization techniques.

### Visualizations and Projections

We can visualize the implied population heterogeneity either on the
baseline monthly event probability scale ($`p_0`$) or directly on the
underlying Gamma baseline rate scale ($`\lambda_0`$):

``` r

plot_p0(fit_varying)
```

![](introduction_to_g2gcov_vignette_files/figure-html/plot-p0-1.png)

``` r

plot_lambda0(fit_varying)
```

![](introduction_to_g2gcov_vignette_files/figure-html/plot-lambda0-1.png)

> **A note on $`r`$ and $`\alpha`$:** In both examples in this vignette,
> $`r`$ and $`\alpha`$ are well-identified with tight confidence
> intervals. In small samples or datasets with very little unobserved
> heterogeneity, the standard errors of $`r`$ and $`\alpha`$ can be
> several times larger than the estimates themselves (flagged by a note
> from [`print()`](https://rdrr.io/r/base/print.html)). That reflects a
> flat likelihood ridge where $`r`$ and $`\alpha`$ trade off — many
> $`(r, \alpha)`$ combinations imply very similar mixing distributions.
> In such cases, interpret them jointly through
> [`plot_p0()`](https://kaloklee.github.io/G2Gcov/reference/plot_p0.md)
> and
> [`plot_lambda0()`](https://kaloklee.github.io/G2Gcov/reference/plot_lambda0.md),
> rather than one at a time.

Next, we extract the survival curve explicitly using
[`G2G_varying_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_survival.md)
by passing a specific subject’s covariate path, and plot the predicted
step-function. The returned vector has length $`T + 1`$ (where $`T`$ is
the number of rows in the covariate path), starting at $`t = 0`$ with
$`S(0) = 1`$, followed by $`S(1), \dots, S(T)`$:

``` r

# Predict individual survival curve S(t) along a specific trajectory
# (Patient 78 is a censored patient observed for 18 months who received a transplant)
patient_path <- heart_pp[heart_pp$id == 78, c("transplant", "age", "surgery")]

# Compute the survival curve predictions explicitly (t = 0, 1, ..., T)
surv_est <- G2G_varying_survival(solution = fit_varying, X_mat = patient_path)

# Plot the predicted survival curve using base R graphics
plot(
  seq_along(surv_est) - 1,
  surv_est,
  type = "s",  # Step function for discrete time
  col  = "blue",
  lwd  = 2,
  xlab = "Month",
  ylab = "Survival Probability",
  main = "G2G Predicted Survival Curve (Patient 78)",
  ylim = c(0, 1)
)
```

![](introduction_to_g2gcov_vignette_files/figure-html/plot-survival-varying-1.png)

We can also project the conditional period-to-period retention function,
defined as $`R(t) = S(t)/S(t-1)`$ for $`t = 1, \dots, T`$, along that
same dynamic path using
[`G2G_varying_retention()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_retention.md).
Like
[`G2G_varying_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_survival.md),
it returns a vector of length $`T + 1`$ with a leading `1` at $`t = 0`$
so the two vectors align:

``` r

# Compute period-to-period retention R(t) = S(t)/S(t-1) (t = 0, 1, ..., T)
ret_est <- G2G_varying_retention(solution = fit_varying, X_mat = patient_path)

# Display the first few periods
head(data.frame(Month = seq_along(ret_est) - 1, Retention = round(ret_est, 4)))
#>   Month Retention
#> 1     0    1.0000
#> 2     1    0.6618
#> 3     2    0.7752
#> 4     3    0.8314
#> 5     4    0.8651
#> 6     5    0.8875
```

------------------------------------------------------------------------

## Example 2: Time-Invariant Covariates (`survival::rotterdam`)

If covariates are fixed for each subject, the cumulative hazard
simplifies.
[`G2G_static_MLE()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_MLE.md)
handles data in traditional cross-sectional format (one row per subject)
and automatically manages factor variables like tumor `size` (`<=20`,
`20-50`, `>50`). We demonstrate this using the Rotterdam breast cancer
dataset
([`survival::rotterdam`](https://rdrr.io/pkg/survival/man/rotterdam.html),
2,982 patients), binning recurrence time (`rtime`, in days) into
discrete years:

``` r

rt <- survival::rotterdam
rt$yr <- pmax(1L, as.integer(ceiling(rt$rtime / 365)))
```

``` r

# Using 99% confidence limits in this example
fit_static <- G2G_static_MLE(
  Surv(yr, recur) ~ hormon + size + nodes,
  data  = rt,
  level = 0.99
)

# View parameter estimates and model convergence for the static model
print(fit_static)
#> G2G Model Fit
#> ---------------------------------------------------- 
#> Convergence:       Converged (code 0)
#> Log-likelihood:    -4973.352
#> AIC:               9958.7039
#> Parameters:        6
#> 
#> Coefficients:
#>              Estimate Std.Error Lower.99 Upper.99
#> r (shape)      1.3000    0.1511   0.9636   1.7539
#> alpha (rate)  20.8318    2.9707  14.4278  30.0783
#> hormon        -0.2253    0.1054  -0.4969   0.0463
#> size20-50      0.4962    0.0718   0.3114   0.6810
#> size>50        0.7532    0.1167   0.4527   1.0537
#> nodes          0.1216    0.0084   0.1000   0.1432
```

We plot the baseline annual recurrence probability and baseline rate
distributions at reference covariate values (`hormon = 0`, tumor
`size = "<=20"`, and `nodes = 0`). The first level of a factor is its
reference category (here `<=20`). For `character` vectors, the first
level is the first value in sorted order; use
[`relevel()`](https://rdrr.io/r/stats/relevel.html) or
`factor(x, levels = ...)` to choose a different reference. Notice that
unlike Example 1 (where $`r < 1`$ gave an L-shaped density unbounded at
0), here $`r > 1`$ produces a smooth, unimodal mixing distribution:

``` r

plot_p0(fit_static)
```

![](introduction_to_g2gcov_vignette_files/figure-html/plot-p0-static-1.png)

``` r

plot_lambda0(fit_static)
```

![](introduction_to_g2gcov_vignette_files/figure-html/plot-lambda0-static-1.png)

Just like the time-varying model, we can project survival and period
retention for a specific profile (passing original factor levels) using
[`G2G_static_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_survival.md)
and
[`G2G_static_retention()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_retention.md).
Here we specify the forecast horizon `timeperiod` ($`T`$), and each
function returns a vector of length $`T + 1`$ covering
$`t = 0, 1, \dots, T`$:

``` r

# Predict recurrence-free survival up to t = 15 years for a patient with
# hormon = 0, tumor size 20-50 mm, and 2 positive lymph nodes
surv_static <- G2G_static_survival(
  fit_static,
  data.frame(hormon = 0, size = "20-50", nodes = 2),
  15
)

plot(
  seq_along(surv_static) - 1,
  surv_static,
  type = "s",
  col  = "red",
  lwd  = 2,
  xlab = "Years",
  ylab = "Recurrence-Free Survival Probability",
  main = "G2G Predicted Survival Curve (Static Profile)",
  ylim = c(0, 1)
)
```

![](introduction_to_g2gcov_vignette_files/figure-html/plot-survival-static-1.png)

``` r

# Predict annual retention across the first 10 years (t = 0 to 10)
ret_static <- G2G_static_retention(
  fit_static,
  data.frame(hormon = 0, size = "20-50", nodes = 2),
  10
)

data.frame(Year = seq_along(ret_static) - 1, Retention = round(ret_static, 4))
#>    Year Retention
#> 1     0    1.0000
#> 2     1    0.8829
#> 3     2    0.8926
#> 4     3    0.9008
#> 5     4    0.9078
#> 6     5    0.9139
#> 7     6    0.9192
#> 8     7    0.9240
#> 9     8    0.9282
#> 10    9    0.9319
#> 11   10    0.9353
```

### Assessing Cohort Fit: Population-Averaged G2G vs. Kaplan–Meier

Because static covariates remain fixed over time (future covariates are
identical to historical covariates), we can evaluate
[`G2G_static_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_survival.md)
for every subject in the cohort over a common horizon, average the
individual curves, and compare the resulting population-averaged G2G
curve directly against the empirical Kaplan–Meier estimate:

``` r

# Compute G2G survival curve for every patient up to t = 15 years and average
T_max  <- 15L
cov_df <- rt[, c("hormon", "size", "nodes")]
S_mat  <- vapply(seq_len(nrow(rt)), function(i) {
  G2G_static_survival(fit_static, cov_df[i, , drop = FALSE], T_max)
}, numeric(T_max + 1L))
S_g2g_avg <- rowMeans(S_mat)

# Empirical Kaplan-Meier curve on the same discrete yearly grid
km <- survival::survfit(Surv(yr, recur) ~ 1, data = rt)

plot(
  km, xlim = c(0, T_max), ylim = c(0, 1),
  col = "black", lwd = 2, conf.int = TRUE,
  xlab = "Years", ylab = "Recurrence-Free Survival Probability",
  main = "Rotterdam Cohort: Kaplan-Meier vs. Population-Averaged G2G"
)
lines(0:T_max, S_g2g_avg, type = "s", col = "red3", lwd = 2, lty = 2)
legend(
  "topright",
  legend = c("Kaplan-Meier (95% CI)", "G2G population average"),
  col = c("black", "red3"), lwd = 2, lty = c(1, 2), bty = "n"
)
```

![](introduction_to_g2gcov_vignette_files/figure-html/km-vs-g2g-static-1.png)

> **Note on time-varying models:** This direct cohort-averaging check is
> generally not possible with
> [`G2G_varying_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_survival.md),
> because a subject’s time-varying covariate data are no longer
> available after their event occurs (or after censoring). In the static
> case, future covariates are the same as historical covariates, so
> every subject’s full survival curve can be projected over the entire
> horizon and averaged.

------------------------------------------------------------------------

## Posterior Quantities Given Survival History

A subject who has gone several periods without the event has told us
something about their own baseline rate $`\lambda`$: subjects with a
high $`\lambda`$ are less likely to still be around. `G2Gcov` turns this
into two kinds of answers, for both the time-varying and the
time-invariant model:

- the **posterior mean of the per-period event probability** after the
  observed survival history, and
- the **conditional survival probabilities** for the periods ahead,
  given survival through the history.

Throughout, the subject has survived (no event) through period $`t`$
with covariates $`z(1), \dots, z(t)`$, and
$`C(t) = \sum_{j=1}^{t} e^{z(j)'\beta}`$ as before. The fitted $`r`$,
$`\alpha`$ and $`\beta`$ are treated as known, and the covariates are
assumed to be exogenous. The history supplied to the functions must
therefore contain only event-free periods.

### Step 1: The posterior of $`\lambda`$

Given $`\lambda`$, the periods are independent, and the probability of
surviving period $`j`$ is $`\exp\{-\lambda e^{z(j)'\beta}\}`$. Surviving
the whole history therefore has probability

``` math
P(T > t \mid \lambda, Z(t)) = \prod_{j=1}^{t} \exp\left\{-\lambda e^{z(j)'\beta}\right\} = e^{-\lambda C(t)}.
```

Multiplying by the gamma prior density and dropping constants, the
posterior of $`\lambda`$ satisfies

``` math
\pi\big(\lambda \mid T > t, Z(t)\big) \;\propto\; \lambda^{r-1} e^{-\alpha\lambda} \cdot e^{-\lambda C(t)} \;=\; \lambda^{r-1} e^{-b\lambda}, \qquad b = \alpha + C(t),
```

which is the kernel of a gamma density. Hence

``` math
\lambda \mid T > t, Z(t) \;\sim\; \text{Gamma}\big(r,\; b\big), \qquad b = \alpha + C(t).
```

The shape stays at $`r`$ and only the rate moves. The whole covariate
history enters through the single number $`C(t)`$: a longer history, or
a history under higher-hazard covariates, raises $`b`$ and shifts the
posterior toward smaller values of $`\lambda`$.

### Step 2: A Laplace transform

For $`\lambda \sim \text{Gamma}(r, b)`$ and any $`u > -b`$,

``` math
E\left[e^{-u\lambda}\right] = \int_0^\infty e^{-u\lambda}\,\frac{b^r}{\Gamma(r)}\,\lambda^{r-1} e^{-b\lambda}\, d\lambda = \frac{b^r}{\Gamma(r)} \int_0^\infty \lambda^{r-1} e^{-(b+u)\lambda}\, d\lambda = \left(\frac{b}{b+u}\right)^r .
```

Both posterior quantities below are this expression evaluated at
different values of $`u`$.

### Step 3: Posterior mean of the per-period event probability

If a covariate effect $`m`$ multiplies $`\lambda`$, the per-period event
probability is $`p = 1 - e^{-\lambda m}`$. Its posterior mean is
$`1 - E[e^{-m\lambda}\mid \cdot\,]`$, which is Step 2 with $`u = m`$:

``` math
E\left[p \mid T > t, Z(t)\right] = 1 - \left(\frac{\alpha + C(t)}{\alpha + C(t) + m}\right)^r .
```

For the **baseline** probability $`p_0 = 1 - e^{-\lambda}`$, the
probability at covariate value zero, $`m = 1`$:

``` math
E\left[p_0 \mid T > t, Z(t)\right] = 1 - \left(\frac{\alpha + C(t)}{\alpha + C(t) + 1}\right)^r .
```

Two checks. With no history, $`C(0) = 0`$ and this reduces to the prior
mean $`1 - \left(\alpha/(1+\alpha)\right)^r`$, the mean marked by
[`plot_p0()`](https://kaloklee.github.io/G2Gcov/reference/plot_p0.md).
And the estimate falls as $`C(t)`$ grows, because surviving longer, or
surviving under higher-hazard covariates, is evidence of a lower
baseline rate.

### Step 4: Conditional survival over the periods ahead

Suppose the planned covariates for the next $`s`$ periods are
$`z(t+1), \dots, z(t+s)`$, and let

``` math
\Delta_k = C(t+k) - C(t) = \sum_{j=t+1}^{t+k} e^{z(j)'\beta}, \qquad k = 1, \dots, s.
```

Given $`\lambda`$, surviving the next $`k`$ periods has probability
$`e^{-\lambda \Delta_k}`$. Averaging over the posterior of Step 1 and
using Step 2 with $`u = \Delta_k`$,

``` math
P(T > t+k \mid T > t) = E\left[e^{-\Delta_k \lambda} \mid \cdot\,\right] = \left(\frac{\alpha + C(t)}{\alpha + C(t+k)}\right)^r, \qquad k = 1, \dots, s.
```

This equals $`S(t+k)/S(t)`$ computed from the unconditional survival
function, as it must. Taking $`k = 1`$ shows how the two quantities are
related: one minus the first step is the posterior mean of the event
probability in period $`t+1`$, namely Step 3 with
$`m = e^{z(t+1)'\beta}`$.

### Why the Function Names Differ Between the Varying and Static Cases

The two cases ask the same question but not the same quantity, and the
names reflect that.

|  | Time-varying | Time-invariant |
|:---|:---|:---|
| Posterior mean function | [`G2G_varying_posterior_p0()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_posterior_p0.md) | [`G2G_static_posterior_p()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_posterior_p.md) |
| Probability returned | Baseline $`p_0`$ (before applying covariates) | The subject’s own $`p`$ |
| Value of $`m`$ in Step 3 | $`1`$ | $`c = e^{z'\beta}`$ |
| History input | Covariate path, one row per survived period | Number of survived periods, `hist` |
| Conditional survival function | [`G2G_varying_cond_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_cond_survival.md) | [`G2G_static_cond_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_cond_survival.md) |

**Time-varying case.** The covariates keep changing, and the covariates
in force in the next period are a planning choice. The function
therefore returns the baseline probability $`p_0`$, which is the same
$`p_0`$ that
[`plot_p0()`](https://kaloklee.github.io/G2Gcov/reference/plot_p0.md)
draws and which does not depend on what happens next. Forecasting ahead
under a planned covariate path requires the full posterior distribution
of $`\lambda`$, $`\text{Gamma}(r, \alpha + C(t))`$, rather than just the
posterior mean of $`p_0`$ — which is what
[`G2G_varying_cond_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_varying_cond_survival.md)
uses. The history still matters: it shapes the posterior of $`\lambda`$
through $`C(t)`$, but the probability returned carries no covariate
effect for the periods ahead. The `0` in `p0` marks this.

**Time-invariant case.** The covariates are fixed, so there is no later
choice of covariate values to leave open. A probability with the
covariate effect stripped out would describe a subject who does not
exist, and it could not be combined with anything else. The function
therefore returns the subject’s own per-period probability,
$`1 - e^{-\lambda c}`$ with $`c = e^{z'\beta}`$. Because it is not a
baseline quantity, the name drops the `0`. For a subject whose
covariates are all zero ($`c = 1`$) the two coincide, and the static
function returns the baseline probability. With a static history,
$`C(\texttt{hist}) = \texttt{hist}\cdot c`$, so the posterior mean is

``` math
E\left[p \mid T > h\right] = 1 - \left(\frac{\alpha + h c}{\alpha + (h+1) c}\right)^r, \qquad h = \texttt{hist}.
```

This is also the probability that the subject has the event in the next
period given survival through $`h`$ periods, which is one minus the
first step of
[`G2G_static_cond_survival()`](https://kaloklee.github.io/G2Gcov/reference/G2G_static_cond_survival.md).

> **Note:** The functions condition on the fitted $`r`$, $`\alpha`$ and
> $`\beta`$ and ignore the uncertainty in those estimates. The values
> should be read as updates of the fitted model for one subject, not as
> intervals.

### Example: Time-Varying Covariates

> **Marketing vs. clinical context:** Forecasting conditional survival
> over a *planned* future covariate path — and leveraging the posterior
> baseline $`p_0`$ — is especially natural in **marketing and
> subscription settings** (for example, evaluating how a planned
> schedule of future promotions, discounts, or outreach campaigns will
> affect retention for a customer who has already survived $`t`$
> periods). In those settings, future covariates are genuinely exogenous
> and under the decision-maker’s control, unlike clinical events such as
> transplants. We reuse `fit_varying` and `patient_path` (Patient 78,
> observed event-free for 18 months) from Example 1 here simply to
> illustrate the mechanics.

Treating the first half of the observed path (months 1–9) as the
survived history and the second half (months 10–18) as the planned
covariates for the periods ahead:

``` r

# First half of the observed path = survived history; second half = planned path
n_hist      <- max(1L, floor(nrow(patient_path) / 2))
hist_path   <- patient_path[seq_len(n_hist), , drop = FALSE]
future_path <- patient_path[-seq_len(n_hist), , drop = FALSE]

# Posterior mean of the baseline p0 after the history, versus the prior mean
c(prior     = G2G_varying_posterior_p0(fit_varying),
  posterior = G2G_varying_posterior_p0(fit_varying, hist_path))
#>      prior  posterior 
#> 0.33227042 0.06579711
```

The posterior mean of $`p_0`$ is below the prior mean because the
subject has survived. The conditional survival function then gives the
probability of surviving each of the next periods under the planned
covariates, given survival through the history:

``` r

cond_surv <- G2G_varying_cond_survival(fit_varying, hist_path, future_path)

data.frame(AdditionalMonths = seq_along(cond_surv) - 1,
           Probability      = round(cond_surv, 4))
#>    AdditionalMonths Probability
#> 1                 0      1.0000
#> 2                 1      0.9650
#> 3                 2      0.9328
#> 4                 3      0.9032
#> 5                 4      0.8758
#> 6                 5      0.8504
#> 7                 6      0.8267
#> 8                 7      0.8046
#> 9                 8      0.7839
#> 10                9      0.7645
```

### Example: Time-Invariant Covariates

We reuse `fit_static` from Example 2 for a patient with `hormon = 0`,
tumor `size = "20-50"`, and `nodes = 2` who has remained recurrence-free
through the first 5 years:

``` r

patient <- data.frame(hormon = 0, size = "20-50", nodes = 2)

# Posterior mean of the patient's own annual recurrence probability
c(prior     = G2G_static_posterior_p(fit_static, patient, hist = 0),
  posterior = G2G_static_posterior_p(fit_static, patient, hist = 5))
#>      prior  posterior 
#> 0.11711560 0.08075408
```

Probability of remaining recurrence-free over each of the next 5 years,
given survival through year 5:

``` r

cond_static <- G2G_static_cond_survival(fit_static, patient, hist = 5, future = 5)

data.frame(AdditionalYears = seq_along(cond_static) - 1,
           Probability     = round(cond_static, 4))
#>   AdditionalYears Probability
#> 1               0      1.0000
#> 2               1      0.9192
#> 3               2      0.8494
#> 4               3      0.7883
#> 5               4      0.7347
#> 6               5      0.6872

# One minus the first step is the posterior mean event probability for year 6
all.equal(G2G_static_posterior_p(fit_static, patient, hist = 5),
          1 - cond_static[2])
#> [1] TRUE
```

------------------------------------------------------------------------

## References

- Fader, P. S., Hardie, B. G. S., McCarthy, D., & Vaidyanathan, R.
  (2019). Exploring the equivalence of two common mixture models for
  duration data. *The American Statistician*, 73(3), 288–295.
- Fader, P. S., & Hardie, B. G. S. (2020). *Incorporating time-varying
  covariates in a simple mixture model for discrete-time duration data*
  (Research Note No. 037).
  <https://brucehardie.com/notes/037/time-varying_covariates_in_BG.pdf>

------------------------------------------------------------------------

## Session Information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] G2Gcov_0.1.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] cli_3.6.6         knitr_1.52        rlang_1.3.0       xfun_0.62        
#>  [5] otel_0.3.0        textshaping_1.1.0 jsonlite_2.0.0    htmltools_0.5.9  
#>  [9] ragg_1.5.2        sass_0.5.0        rmarkdown_2.32    grid_4.6.2       
#> [13] evaluate_1.0.5    jquerylib_0.1.4   fastmap_1.2.0     yaml_2.3.12      
#> [17] lifecycle_1.0.5   compiler_4.6.2    fs_2.1.0          lattice_0.23-1   
#> [21] systemfonts_1.3.4 digest_0.6.39     R6_2.6.1          splines_4.6.2    
#> [25] bslib_0.12.0      Matrix_1.7-6      tools_4.6.2       survival_3.8-12  
#> [29] pkgdown_2.2.1     cachem_1.1.0      desc_1.4.3
```
