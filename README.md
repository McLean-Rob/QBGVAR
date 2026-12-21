# QBGVAR: Quantile Bayesian Global Vector Autoregressions

QBGVAR estimates Bayesian Global VARs at the mean and at the quantiles of the
conditional distribution, for multicountry Growth-at-Risk, Inflation-at-Risk and
Investment-at-Risk analysis. It is under active development (phase 3 of the plan).

## Status

| Phase | Content | State |
|---|---|---|
| 1 | Fork of BGVAR 2.7.0, bug fixes, faster global stacking, non-regression tests, CI | done |
| 2 | Bayesian quantile sampler (ALD, Horseshoe prior), parallel by country and quantile, R-hat/ESS stopping | done |
| 3a | Global system per quantile, fixed-quantile GIRF, quantile GFEVD and Diebold-Yilmaz connectedness | done |
| 3b | Distributional responses by simulation, quantile-on-quantile surfaces | done |
| 3c | Dynamic connectedness (TO/FROM/NET over time), tail extrapolation in simulation | done |
| 4a | Growth-at-Risk densities (skewed t), expected shortfall/longrise, entropy, PIT tests, 3D figure | done |
| 4b | GIRF and fan-chart graphics with bands, Excel export | done |
| 4c | Out-of-sample evaluation, quantile backtests, conformal calibration (split, ACI) | done |
| 4d | Generalized Bayes (Hardy-Korobilis) bands with HAC-calibrated learning rate | merged |
| 5a | Vignette: a full analysis with the package data | merged |
| 5b | CRAN preparation (version 0.1.0) | merged |
| 5c | Journal of Statistical Software article | in progress |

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

model <- qbgvar_global(model, draws = 1000)           # global system per quantile
shock <- get_shockinfo("girf"); shock$shock <- "US.stir"
responses <- irf(model, n.ahead = 12, shockinfo = shock)  # mean and every quantile
head(as.data.frame(responses))                        # long format: model, tau, response, horizon, stat
fevd <- gfevd(model, n.ahead = 12)                    # normalized GFEVD per model
spill <- connectedness(fevd, by = "country")          # Diebold-Yilmaz tables per quantile
spill$tables$q0.05                                    # pairwise, FROM, TO, NET; attr "total"

# Distributional scenario: the US short rate at its 90% conditional quantile on impact, and its effect on
# every quantile of EA output growth over 8 quarters (Growth-at-Risk response)
sim <- qsimulate(model, shock = "US.stir", theta = 0.9, n.ahead = 8, draws = 500, paths = 50)
dr  <- distributional_response(sim, probs = c(0.05, 0.5, 0.95))
qq  <- qq_surface(model, shock = "US.stir", response = "EA.y",       # quantile-on-quantile
                  theta = c(0.1, 0.5, 0.9), tau = c(0.05, 0.5, 0.95), horizon = 4)
```

The fixed-quantile responses (`irf()`) hold every equation at the same quantile level. The
distributional responses (`qsimulate()`) let each equation draw its own quantile level at every horizon,
so they describe how a scenario moves the whole predictive distribution, as in Chavleishvili and
Manganelli (2024), but for the global system with contemporaneous star variables. Baseline and
scenarios share the same random numbers, so their difference isolates the scenario. On `eerData`
(43 countries, 230 variables, 5 quantile levels, 4 cores) 10,000 paths of 9 quarters for a baseline and
3 scenarios take about 45 seconds, and a 5 x 5 quantile-on-quantile surface about 30 seconds
(`dev/benchmark_simulation.R`). Quantile levels drawn outside the estimated grid are extrapolated with
exponential tails (`tails = "exponential"`), so the simulated distribution is not truncated at the
ends of the grid.

### Growth-at-Risk densities

```r
fc <- qforecast(model, variables = c("US.y", "EA.y"), horizons = c(1, 4))  # every origin
dens <- density_fit(fc)          # skewed t per origin: GaR, ES, LR, entropy, PIT
head(as.data.frame(dens))
pit_test(dens, horizon = 1, variable = "US.y")   # Rossi-Sekhposyan (in sample)
plot_density3d(dens, "US.y", horizon = 1)        # ABG-style 3D figure
plot_density_date(dens, "2008.75", "US.y", 1)    # one date vs unconditional and mean BGVAR
```

The predictive quantiles come from simulating the whole global system from each date, so they include
spillovers and the propagation over the horizon. Use growth rates, as Adrian et al. (2019) do.

### Out-of-sample evaluation and conformal calibration

```r
oos <- qbgvar_oos(model, variables = "US.y", horizons = c(1, 4), start = 80, refit.every = 4)
evaluate_oos(oos, tau = c(0.05, 0.95), calibration = c("none", "split", "aci"))
# hit rate, Kupiec, Christoffersen, DQ, Gaglianone et al. (2011), quantile score
qs_compare(y, q_model, q_benchmark, tau = 0.05, h = 1)   # QS ratio and Diebold-Mariano
```

### Generalized Bayes bands

```r
model_gb <- qbgvar(eerData, W.trade0012, tau = c(0.05, 0.5, 0.95), inference = "gb")
model_gb$quantile$US[["q0.05"]]$eta    # calibrated learning rate of each equation
```

The asymmetric Laplace likelihood gives credible bands that are too narrow. `inference = "gb"` uses the
generalized Bayes posterior exp(-eta x check loss) x prior with eta calibrated so that posterior variances match
a HAC sandwich. In a Monte Carlo with serially dependent t(4) errors, 90% bands for the slope covered 86-97%
of the time with `"gb"` and 57-74% with `"ald"`.

### Dynamic connectedness

```r
dyn_mean <- connectedness_dynamic(model, method = "sv", horizon = 12, by = "country")
dyn_q    <- connectedness_dynamic(model, method = "rolling", window = 80, step = 1,
                                  tau = c(0.05, 0.5, 0.95), horizon = 12, by = "country")
plot(dyn_q)                     # total connectedness: mean vs quantiles
plot(dyn_q, type = "net")       # NET by country
net_pairwise(dyn_q, "q0.05", date = "2008.75")
chord_connectedness(dyn_q, "q0.05", date = "2008.75", threshold = 1)   # needs circlize
head(as.data.frame(dyn_q))      # long format: model, tau, date, unit, TO, FROM, NET, total
```

With stochastic volatility the mean model has a covariance matrix per period, so its connectedness
moves over time without re-estimation. The quantile models have no time-varying covariance, so their
series comes from rolling windows, as in Diebold and Yilmaz.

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
remotes::install_github("McLean-Rob/QBGVAR", build_vignettes = TRUE)
vignette("QBGVAR")
```

The vignette goes through a complete analysis with the package data: estimation and diagnostics,
generalized Bayes bands, impulse responses, spillovers, distributional scenarios, Growth-at-Risk
densities, out-of-sample evaluation with conformal calibration, dynamic connectedness and Excel export.

Building from source needs a C++ toolchain: Rtools on Windows, Xcode command line tools on macOS.

## Credit and licence

QBGVAR is written and maintained by Robert McLean, its only author.
QBGVAR is derived from [BGVAR](https://github.com/mboeck11/BGVAR) by Maximilian Boeck,
Martin Feldkircher and Florian Huber, with contributions by Darjus Hosszejni:
Boeck, M., Feldkircher, M. and Huber, F. (2022), "BGVAR: Bayesian Global Vector
Autoregressions with Shrinkage Priors in R", *Journal of Statistical Software*, 104(9),
doi:10.18637/jss.v104.i09. The authors of BGVAR are credited in DESCRIPTION as
contributors and copyright holders of the code taken from BGVAR; they are not authors of
QBGVAR. Like BGVAR, QBGVAR is distributed under the GPL-3.
