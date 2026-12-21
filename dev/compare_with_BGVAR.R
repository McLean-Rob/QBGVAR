# Non-regression check: QBGVAR's mean model must reproduce BGVAR 2.7.0 with the same seed.
# Usage: Rscript dev/compare_with_BGVAR.R   (needs BGVAR 2.7.0 and QBGVAR installed)
suppressMessages({library(BGVAR); library(QBGVAR)})
fit <- function(pkg, ...) { set.seed(123); get("bgvar", envir = asNamespace(pkg))(..., verbose = FALSE) }
cases <- list(
  plag1_NG_SV  = list(plag = 1, prior = "NG",  SV = TRUE,  trend = FALSE),
  plag2_HS     = list(plag = 2, prior = "HS",  SV = FALSE, trend = FALSE),
  plag1_MN_tr  = list(plag = 1, prior = "MN",  SV = TRUE,  trend = TRUE),
  plag2_SSVS   = list(plag = 2, prior = "SSVS",SV = TRUE,  trend = FALSE))
data(testdata, package = "BGVAR")
ok <- TRUE
for (nm in names(cases)) {
  a <- do.call(fit, c(list("BGVAR",  Data = testdata, W = W.test, draws = 200, burnin = 200, eigen = TRUE), cases[[nm]]))
  b <- do.call(fit, c(list("QBGVAR", Data = testdata, W = W.test, draws = 200, burnin = 200, eigen = TRUE), cases[[nm]]))
  d <- sapply(c("A_large", "F_large", "S_large", "Ginv_large", "F.eigen"), function(k)
    max(abs(a$stacked.results[[k]] - b$stacked.results[[k]])))
  cat(sprintf("%-12s max abs diff: %s\n", nm, paste(sprintf("%s=%.1e", names(d), d), collapse = " ")))
  ok <- ok && all(d < 1e-10)
}
if (!ok) stop("QBGVAR differs from BGVAR 2.7.0") else cat("All cases identical to BGVAR 2.7.0 (tolerance 1e-10).\n")
