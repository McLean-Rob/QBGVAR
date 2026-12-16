# Knit the vignette once with the MCMC runs, so that building and checking the package does not repeat
# them. Run from the package root after installing the current version:
#   Rscript vignettes/precompile.R
old <- setwd("vignettes"); on.exit(setwd(old))
knitr::knit("QBGVAR.Rmd.orig", output = "QBGVAR.Rmd")
