# Journal of Statistical Software article

`qbgvar.Rnw` is the article (knitr). It reads precomputed results from `results/`, so it compiles
without re-estimating the models:

```r
knitr::knit("qbgvar.Rnw")   # then pdflatex, bibtex, pdflatex x2
```

The scripts in `replication/` reproduce every result, in order: `00-data.R` (data and GVAR
specification), `01-estimate.R`, `02-analysis.R`, `02b-tails.R`, `02c-gb-compare.R`, `03-oos.R`,
`03a-oos-bgvar.R`, `03b-oos-eval.R`, `04-performance.R` and `05-figures.R`. They need QBGVAR >= 0.1.0
(and BGVAR 2.7.0 for the timing comparisons) and take roughly four hours on four cores. The large
posterior objects (`results/model_*.rds`, `results/scenario.rds`) are not tracked; `01-estimate.R` and
`02-analysis.R` recreate them.
