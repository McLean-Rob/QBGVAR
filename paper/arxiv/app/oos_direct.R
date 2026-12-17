# Direct quantile-regression benchmark for the out-of-sample Growth-at-Risk evaluation: for every country,
# horizon h and quantile level, a linear quantile regression of growth h quarters ahead on the domestic
# variables and their trade-weighted foreign (star) averages at the origin, re-estimated on the same
# expanding windows as oos_gar.R (every four quarters). Quantile crossing is removed by sorting.
# Run: Rscript oos_direct.R in.rds out.rds   (in.rds: output of oos_gar.R, for origins and realized values)
suppressPackageStartupMessages({library(QBGVAR); library(quantreg)})
args <- commandArgs(TRUE)
ref <- readRDS(if(length(args) >= 1) args[1] else "app/results/oos_gar.rds")
out <- if(length(args) >= 2) args[2] else "app/results/oos_direct.rds"
every <- 4L; hor <- ref$horizons; probs <- ref$tau

data(pesaranData)
growth <- lapply(pesaranData, function(x){
  x <- zoo::coredata(x); d1 <- function(v) diff(x[, v])
  cbind(y = 400 * d1("y"), Dp = 400 * x[-1, "Dp"],
        r = if("r" %in% colnames(x)) 400 * d1("r") else NA,
        lr = if("lr" %in% colnames(x)) 400 * d1("lr") else NA,
        eq = if("eq" %in% colnames(x)) 100 * d1("eq") else NA)
})
cN <- names(growth); Tx <- nrow(growth[[1]])
vars <- c("y", "Dp", "r", "lr", "eq")
# star variables: trade-weighted averages over the partners that have the variable
star <- lapply(seq_along(cN), function(i){
  sapply(vars, function(v){
    w <- W.8016[i, ]; have <- vapply(growth, function(g) !all(is.na(g[, v])), TRUE); w[!have] <- 0
    w <- w / sum(w); rowSums(sapply(seq_along(cN), function(j) if(w[j] > 0) w[j] * growth[[j]][, v] else rep(0, Tx)))
  })
})
origins <- seq_len(Tx)[-(1:(which(as.character(ref$origins[1]) == as.character(seq(1979.5, by = 0.25, length.out = Tx))) - 1))]
origins <- origins[seq_len(length(ref$origins))]
refits <- origins[seq(1, length(origins), by = every)]
q <- array(NA_real_, c(length(cN), length(hor), length(origins), length(probs)),
           dimnames = list(paste0(cN, ".y"), hor, ref$origins, probs))
for(i in seq_along(cN)){
  dom <- growth[[i]][, colSums(!is.na(growth[[i]])) > 0, drop = FALSE]
  X <- cbind(dom, s = star[[i]])
  for(j in seq_along(hor)){
    h <- hor[j]
    for(r in seq_along(refits)){
      nxt <- if(r < length(refits)) refits[r + 1] else Inf
      os <- origins[origins >= refits[r] & origins < nxt]
      est <- 1:(refits[r] - h)                              # targets observed by the refit origin
      yy <- growth[[i]][est + h, "y"]; xx <- X[est, , drop = FALSE]
      for(k in seq_along(probs)){
        fit <- suppressWarnings(rq.fit(cbind(1, xx), yy, tau = probs[k], method = "br"))
        q[i, j, match(os, origins), k] <- cbind(1, X[os, , drop = FALSE]) %*% fit$coefficients
      }
    }
  }
}
q <- aperm(apply(q, 1:3, sort), c(2, 3, 4, 1))
dimnames(q) <- dimnames(ref$qgvar)
ref$direct <- q
saveRDS(ref, out)
message("done")
