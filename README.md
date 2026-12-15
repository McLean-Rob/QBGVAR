# QBGVAR: Quantile Bayesian Global Vector Autoregressions

QBGVAR estimates Bayesian Global VARs at the mean and at the quantiles of the
conditional distribution, for multicountry Growth-at-Risk, Inflation-at-Risk and
Investment-at-Risk analysis. It is under active development (phase 1 of the plan).

## Status

| Phase | Content | State |
|---|---|---|
| 1 | Fork of BGVAR 2.7.0, bug fixes, faster global stacking, non-regression tests, CI | in progress |
| 2 | Bayesian quantile sampler (ALD, NG/HS priors), parallel by country and quantile, R-hat/ESS stopping | planned |
| 3 | Global system per quantile, fixed-quantile IRF, distributional responses, quantile GFEVD and connectedness | planned |
| 4 | Conformal calibration, quantile tests, ggplot2 graphics, Excel export | planned |
| 5 | Vignette, R Journal article, CRAN | planned |

## Changes relative to BGVAR 2.7.0 so far

- `gfevd(running = FALSE)` failed with `dimensions to drop (1) do not have length 1`, and its
  `high84` band was computed with the 16th percentile. Both are fixed.
- Global stacking converts each country's posterior once instead of once per draw, and computes
  the spectral radius (eigenvalues only) in parallel over draws using `expert = list(cores = ...)`.
  Results are bit-identical to BGVAR 2.7.0 (`dev/compare_with_BGVAR.R`); on `eerData`
  (43 countries, 230 variables, 500 draws) stacking went from 40.9 s to 10.1 s on 4 cores
  (`dev/benchmark_stacking.R`).
- A failure of the C++ sampler now raises a warning naming the country before falling back to
  the slower R sampler, instead of falling back silently.

## Installation (development version)

```r
# install.packages("remotes")
remotes::install_github("<owner>/QBGVAR")
```

Building from source needs a C++ toolchain: Rtools on Windows, Xcode command line tools on macOS.

## Credit and licence

QBGVAR is derived from [BGVAR](https://github.com/mboeck11/BGVAR) by Maximilian Boeck,
Martin Feldkircher and Florian Huber, with contributions by Darjus Hosszejni:
Boeck, M., Feldkircher, M. and Huber, F. (2022), "BGVAR: Bayesian Global Vector
Autoregressions with Shrinkage Priors in R", *Journal of Statistical Software*, 104(9),
doi:10.18637/jss.v104.i09. Like BGVAR, QBGVAR is distributed under the GPL-3.
