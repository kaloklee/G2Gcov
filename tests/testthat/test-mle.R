# Helper: convert survival::heart into monthly person-period format
make_heart_pp <- function() {
  h <- survival::heart
  do.call(rbind, lapply(unique(h$id), function(pid) {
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
}

heart_pp <- make_heart_pp()

# -------------------------------------------------------------------------
# 1. G2G_varying_MLE Tests (survival::heart in person-period format)
# -------------------------------------------------------------------------

test_that("G2G_varying_MLE fits on heart_pp and returns correct G2Gcov structure", {
  fit <- G2G_varying_MLE(
    Surv(month, status) ~ transplant,
    data = heart_pp,
    subject = "id"
  )

  # S3 class inheritance
  expect_s3_class(fit, "G2Gcov")

  # Verified top-level components
  expected_slots <- c("par", "value", "counts", "convergence", "hessian",
                      "par_stderr", "par_lower", "par_upper", "center", "scale", "level")
  expect_true(all(expected_slots %in% names(fit)))

  # Optimization converged
  expect_equal(fit$convergence, 0)

  # Check parameter vector lengths and standard errors
  expect_equal(length(fit$par), length(fit$par_stderr))
  expect_equal(length(fit$par), length(fit$par_lower))
  expect_equal(length(fit$par), length(fit$par_upper))

  # Shape parameters r and alpha must be strictly positive (positional 1 and 2)
  expect_gt(unname(fit$par[1]), 0)
  expect_gt(unname(fit$par[2]), 0)

  # Parameter estimates and standard errors are finite and non-NA
  expect_false(any(is.na(fit$par)))
  expect_true(all(fit$par_stderr > 0, na.rm = TRUE))
})

test_that("G2G_varying_MLE S3 print method executes cleanly", {
  fit <- G2G_varying_MLE(
    Surv(month, status) ~ transplant,
    data = heart_pp,
    subject = "id"
  )

  expect_output(print(fit))
})

test_that("G2G_varying_MLE fits multiple covariates (transplant + age + surgery)", {
  expect_no_error({
    fit_multi <- G2G_varying_MLE(
      Surv(month, status) ~ transplant + age + surgery,
      data = heart_pp,
      subject = "id"
    )
  })
})

test_that("G2G_varying_MLE supports inline RHS transformations like I()", {
  fit_raw <- G2G_varying_MLE(
    Surv(month, status) ~ transplant + age,
    data = heart_pp,
    subject = "id"
  )
  fit_shifted <- G2G_varying_MLE(
    Surv(month, status) ~ transplant + I(age + 48),
    data = heart_pp,
    subject = "id"
  )
  expect_equal(fit_shifted$value, fit_raw$value, tolerance = 1e-4)
  path <- heart_pp[heart_pp$id == 78, c("transplant", "age")]
  expect_equal(
    G2G_varying_survival(fit_shifted, path),
    G2G_varying_survival(fit_raw, path),
    tolerance = 1e-4
  )
})

test_that("G2G_varying_MLE respects custom Wald confidence level", {
  fit_90 <- G2G_varying_MLE(
    Surv(month, status) ~ transplant,
    data = heart_pp,
    subject = "id",
    level = 0.90
  )

  fit_99 <- G2G_varying_MLE(
    Surv(month, status) ~ transplant,
    data = heart_pp,
    subject = "id",
    level = 0.99
  )

  # 99% interval width must be strictly wider than 90% interval width
  width_90 <- fit_90$par_upper - fit_90$par_lower
  width_99 <- fit_99$par_upper - fit_99$par_lower
  expect_true(all(width_99 > width_90))
})

# -------------------------------------------------------------------------
# 2. G2G_static_MLE Tests (survival::veteran)
# -------------------------------------------------------------------------

test_that("G2G_static_MLE fits and returns correct G2Gcov structure", {
  fit_static <- G2G_static_MLE(
    Surv(time, status) ~ age + celltype,
    data = survival::veteran
  )

  # S3 class inheritance
  expect_s3_class(fit_static, "G2Gcov")

  # Structure and convergence
  expect_true(all(c("par", "value", "convergence", "par_stderr", "par_lower", "par_upper") %in% names(fit_static)))
  expect_equal(fit_static$convergence, 0)
  expect_equal(length(fit_static$par), length(fit_static$par_stderr))

  # Shape parameters r and alpha must be strictly positive (positional 1 and 2)
  expect_gt(unname(fit_static$par[1]), 0)
  expect_gt(unname(fit_static$par[2]), 0)

  expect_false(any(is.na(fit_static$par)))
  expect_true(all(fit_static$par_stderr > 0, na.rm = TRUE))
})

test_that("G2G_static_MLE S3 print method executes cleanly", {
  fit_static <- G2G_static_MLE(
    Surv(time, status) ~ age + celltype,
    data = survival::veteran
  )

  expect_output(print(fit_static))
})

test_that("G2G_static_MLE stops on invalid discrete time values", {
  vet <- survival::veteran
  # Discrete-time duration models require time >= 1
  vet$time[1] <- 0

  expect_error(
    G2G_static_MLE(
      Surv(time, status) ~ age + celltype,
      data = vet
    )
  )
})
