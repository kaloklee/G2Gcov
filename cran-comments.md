# CRAN submission comments — G2Gcov 0.1.0

## Resubmission

This is a resubmission addressing the feedback from CRAN review:

* Replaced the relative `LICENSE` link in `README.md` with the full URL
  `https://www.apache.org/licenses/LICENSE-2.0`.

## R CMD check results

0 errors | 0 warnings | 0 notes (local `R CMD check --as-cran`).

*(If CRAN incoming flags `Fader`, `Grassia`, or `Hardie` as possibly misspelled
words in DESCRIPTION: "Grassia" is the surname of the statistician who
introduced the Grassia(II) distribution, and "Fader" and "Hardie" are the
authors of the methodology this package implements.)*

## Notes for CRAN reviewers

* This is a new submission.
* The package implements the Grassia(II)-Geometric (G2G) discrete-time survival
  model with support for both time-varying and time-invariant covariates,
  following Fader et al. (2019) <doi:10.1080/00031305.2018.1543134> and
  Fader and Hardie (2020)
  <https://brucehardie.com/notes/037/time-varying_covariates_in_BG.pdf>.
* Examples, vignettes, and tests use standard datasets from the `survival`
  package (`survival::heart`, `survival::rotterdam`, and `survival::veteran`);
  no third-party data are bundled.
* All `\donttest{}` examples run cleanly under `--run-donttest` in ~10 seconds
  total.
* During BFGS optimization, R may internally produce "NaNs produced" warnings
  as the optimizer explores regions of the parameter space where the
  log-likelihood is undefined. These are expected, benign, and are suppressed
  within the package using `withCallingHandlers()`.
* `survival` is listed under `Imports` and `survival::Surv` is re-exported so
  users can write `Surv(time, status) ~ ...` formulas directly after loading
  `G2Gcov`.

## Downstream dependencies

None — this is a new package with no reverse dependencies.
