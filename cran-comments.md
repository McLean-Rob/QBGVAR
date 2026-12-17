## Submission

This is a new submission (version 0.1.1). It replaces the earlier submission of version 0.1.0.
QBGVAR extends BGVAR 2.7.0 (GPL-3, by Boeck, Feldkircher and Huber).

Only change from 0.1.0: the authors of BGVAR were listed there with role "aut". They
have not taken part in writing QBGVAR, so they are now listed as contributors and copyright holders
("ctb", "cph") of the code taken from BGVAR, and Robert McLean is the only author. inst/CITATION cites
QBGVAR with its author only and asks users to cite the BGVAR article (Boeck, Feldkircher and Huber,
2022, JSS) separately. The copyright and licence notices of the BGVAR code are unchanged.

## Test environments

* Local: Ubuntu 24.04, R 4.3.3 (with the PDF manual)
* GitHub Actions: ubuntu-latest (R devel, release, oldrel-1), windows-latest (release), macos-latest (release)

## R CMD check results

0 errors | 0 warnings | 3 notes

* New submission.

* installed package size: the compiled code (RcppArmadillo, as in BGVAR) is large in builds with
  debugging symbols. The source tarball is about 2 MB.

* GNU make is a SystemRequirement: the Makevars use `$(shell ...)` to link RcppParallel, as the
  RcppParallel documentation recommends. BGVAR does the same.

## Examples, vignette and tests

Examples that run MCMC are wrapped in `\donttest{}`; with `--run-donttest` they take about 95 seconds in total on one core.
The vignette is precompiled (its source is `vignettes/QBGVAR.Rmd.orig`, excluded from the build), so
building it runs no estimation. Tests run on one or two cores.
