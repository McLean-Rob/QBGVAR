# Methodological paper (arXiv preprint)

`main.tex` is the methodological companion of the software article: the econometric framework, the
derivations, the algorithms and the Monte Carlo evidence behind QBGVAR. `main.pdf` is the compiled version.

## Reproducing the Monte Carlo results

From this directory, with QBGVAR installed:

```sh
Rscript mc/mc_coverage.R 1000 4 mc/results/mc_coverage.rds           # Section 9.1, about 1 hour on 4 cores
Rscript mc/mc_threshold.R 200 4 mc/results/mc_threshold.rds threshold # Sections 9.2-9.3
Rscript mc/mc_threshold.R 200 4 mc/results/mc_linear.rds linear
Rscript mc/make_tables.R                                              # writes tables/ and figures/
latexmk -pdf main.tex
```

Every replication uses a fixed seed, so the tables are reproduced exactly on the same platform. The raw
replication results (`.rds`, about 13 MB) are not committed; `mc/results/*.csv` keep the summaries behind
the tables.
