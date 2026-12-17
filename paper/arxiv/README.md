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
Rscript app/oos_h4.R 4 app/results/oos_direct.rds app/results/oos_h4.rds 500   # QGVAR-S and QGVAR-D (Section 6.3)
Rscript app/oos_direct_bayes.R 4 app/results/oos_h4.rds app/results/oos_h4_d2000.rds 2000  # QGVAR-D, longer runs
Rscript app/oos_gar.R 4 app/results/oos_gar_small.rds 500 y,Dp,eq     # smaller specification (text of Section 10)
# statistical validation (Appendix C)
Rscript audit/audit_props.R                                           # Propositions 1-3: Gibbs vs MH, closed forms, oracle simulation
Rscript audit/audit_mc.R                                              # significance of every Monte Carlo comparison
Rscript audit/audit_conv.R 4 5                                        # R-hat, ESS, Geweke for the MC and the 28-economy system
Rscript audit/audit_chainlen.R 4                                      # sensitivity of the forecasts to the run length
Rscript audit/audit_chainlen.R 4 2000 direct
Rscript audit/audit_oos.R app/results/oos_h4_d2000.rds                # pooled DM, Giacomini-White, backtests
Rscript app/make_oos_tables.R                                         # writes the Section 10 tables
for f in 0.5 0.9 0.95; do Rscript stab/mc_stab.R 300 4 stab/results/mc_stab_$f.rds $f; done   # Section 9.8, stability projection MC
Rscript stab/make_stab_tables.R                                       # writes Table 8
Rscript app/oos_proj.R 4 app/results/oos_h4_d2000.rds app/results/oos_proj.rds 200   # QGVAR-P (Section 6.4) out of sample
Rscript audit/audit_oos.R app/results/oos_proj.rds _proj              # DM/GW/backtests for QGVAR-P
Rscript audit/audit_oos.R app/results/oos_proj.rds _proj_g4 US,DE,GB,JP
Rscript audit/audit_contract.R                                        # Proposition 5, uniform contraction bound
latexmk -pdf main.tex
```

Every replication uses a fixed seed, so the tables are reproduced exactly on the same platform. The raw
replication results (`.rds`, about 13 MB) are not committed; `mc/results/*.csv` keep the summaries behind
the tables, and `audit/results/*.csv` the results of the validation tests.
