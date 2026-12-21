# Contributing to QBGVAR

Thanks for helping improve QBGVAR. Issues, comments and pull requests are welcome.

## Reporting a bug

Open an issue with the "Bug report" template and include a minimal reproducible example
(ideally with `testdata` or `eerData`), the output of `sessionInfo()`, and the QBGVAR version.

## Proposing a change

1. Open an issue first for anything larger than a small fix, so the design can be discussed.
2. Fork the repository and create a branch from `main`.
3. Add or update tests in `tests/testthat/`. Statistical changes need a test that checks
   the result, not only that the code runs.
4. Run `R CMD check --as-cran` locally, or rely on the GitHub Actions check on your pull request.
5. Describe in the pull request what changed and why, and link the issue.

## Rules for statistical code

- The mean model must keep reproducing BGVAR 2.7.0 with the same seed (`dev/compare_with_BGVAR.R`).
- Any speed-up must leave results unchanged within numerical tolerance, and the pull request
  must show the before and after timing.
- New samplers need parameter-recovery tests on simulated data.

## Style

R code follows the existing style of the package; C++ uses RcppArmadillo. Document exported
functions with roxygen2 and run `roxygen2::roxygenise()` before committing.
