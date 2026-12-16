# QBGVAR: Quantile Bayesian Global Vector Autoregressions

QBGVAR estimates Bayesian Global VARs at the mean and at the quantiles of the
conditional distribution, for multicountry Growth-at-Risk, Inflation-at-Risk and
Investment-at-Risk analysis. It is under active development (phase 2 of the plan).

## Status

| Phase | Content | State |
|---|---|---|
| 1 | Fork of BGVAR 2.7.0, bug fixes, faster global stacking, non-regression tests, CI | done |
| 2 | Bayesian quantile sampler (ALD, Horseshoe prior), parallel by country and quantile, R-hat/ESS stopping | in review |
| 3 | Global system per quantile, fixed-quantile IRF, distributional responses, quantile GFEVD and connectedness | planned |
| 4 | Conformal calibration, quantile tests, ggplot2 graphics, Excel export | planned |
| 5 | Vignette, R Journal article, CRAN | planned |

## Quick start

```r
library(QBGVAR)
data(testdata)
model <- qbgvar(Data = testdata, W = W.test, plag = 1,
                tau = c(0.05, 0.25, 0.50, 0.75, 0.95),
                draws = "auto", burnin = 1000, chains = 2, cores = 4,
                mean.args = list(prior = "NG", SV = TRUE, draws = 5000, burnin = 5000))
model                 # summary and convergence
head(coef(model))     # posterior medians in long format
model$diagnostics     # R-hat, ESS and draws per country, quantile and equation
```

`qbgvar()` estimates the mean model with `bgvar()` and, with the same data, weights and lags, a
Bayesian quantile regression (asymmetric Laplace working likelihood, Kozumi-Kobayashi Gibbs sampler,
Horseshoe prior) of every country equation at each quantile level. Each country equation conditions on
the contemporaneous domestic variables ordered before it (recursive structure), on the star variables
and on the lags. Every (country, quantile, chain) is an independent chain run in parallel with its own
random-number stream, so results do not depend on the number of cores. With `draws = "auto"`, chains
are extended until R-hat <= 1.01 and ESS >= 400 for every coefficient.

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
