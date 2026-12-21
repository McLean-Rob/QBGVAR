# Replication material for the Journal of Statistical Software article

The scripts in `replication/` reproduce every table and figure of the article
"QBGVAR: Quantile Bayesian Global Vector Autoregressions in R". Run them from
inside `replication/`, in order: `00-data.R` (data and GVAR specification),
`01-estimate.R`, `02-analysis.R`, `02b-tails.R`, `02c-gb-compare.R`, `03-oos.R`,
`03a-oos-bgvar.R`, `03b-oos-direct.R`, `03b-oos-eval.R`, `04-performance.R`,
`05-figures.R`, and the validation scripts `06a-convergence.R` to `07-coverage.R`.

They need QBGVAR >= 0.1.2 (and BGVAR 2.7.0 for the timing comparisons in
`04-performance.R`) and take roughly four hours on four cores. `results/` holds
the precomputed summaries the article reads; the large posterior objects
(`results/model_*.rds`, `results/scenario.rds`) are not tracked and are recreated
by `01-estimate.R` and `02-analysis.R`. Figures are written to `figures/`.
