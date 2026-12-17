# Methodological paper (arXiv preprint)

`main.tex` is the methodological companion of the software article: the econometric framework, the
derivations, the algorithms and the Monte Carlo evidence behind QBGVAR. `main.pdf` is the compiled version.

## Reproducing the Monte Carlo results

From this directory, with QBGVAR installed:

```sh
Rscript mc/mc_coverage.R 1000 4 mc/results/mc_coverage.rds           # Section 9.1, about 1 hour on 4 cores
Rscript mc/mc_threshold.R 200 4 mc/results/mc_threshold.rds threshold # Sections 9.2-9.3
Rscript mc/mc_threshold.R 200 4 mc/results/mc_linear.rds linear
Rscript mc/mc_threshold.R 200 4 mc/results/mc_gar.rds gar
Rscript mc/mc_threshold.R 200 4 mc/results/mc_threshold_vol.rds threshold_vol  # Section 9.7
Rscript mc/mc_threshold.R 100 4 mc/results/mc_threshold_T500.rds threshold 500
for d in gauss t3 skew ls sv; do                                     # Section 9.6, about 15 min each
  Rscript mc/mc_robust.R 200 4 mc/results/mc_robust_$d.rds $d
done
Rscript mc/make_tables.R                                              # writes tables/ and figures/
Rscript app/oos_gar.R 4 app/results/oos_gar.rds 500                  # Section 10, out-of-sample GaR
Rscript app/oos_direct.R app/results/oos_gar.rds app/results/oos_direct.rds   # direct QR benchmark
Rscript app/make_oos_tables.R
Rscript app/oos_gar.R 4 app/results/oos_gar_small.rds 500 y,Dp,eq     # smaller specification (text of Section 10)
latexmk -pdf main.tex
```

Every replication uses a fixed seed, so the tables are reproduced exactly on the same platform. The raw
replication results (`.rds`, about 13 MB) are not committed; `mc/results/*.csv` keep the summaries behind
the tables.
