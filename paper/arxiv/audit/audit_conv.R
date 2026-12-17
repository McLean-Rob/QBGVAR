# MCMC convergence of the quantile sampler in the settings used by the paper (validation appendix).
#  (a) Monte Carlo designs of Section 9.6 (T = 200, 7 levels, ALD + Horseshoe, 1000 burn-in + 1000 draws):
#      `reps` replications per design, refitted with four chains from dispersed seeds.
#  (b) The 28-economy growth system of Section 10 (full sample, W.8016), with the run lengths of the
#      out-of-sample exercise (100 + 100 and 500 + 500) and the recommended 2000 + 2000, four chains.
# Reported per setting: share of equations with split R-hat below 1.01, 1.05 and 1.10 (worst coefficient
# of each equation), minimum and median bulk ESS, and the share of coefficients whose Geweke z-score
# (first 10% vs last 50% of chain 1) exceeds 1.96 in absolute value (5% expected under convergence).
# Run from paper/arxiv:  Rscript audit/audit_conv.R [cores] [reps]
suppressPackageStartupMessages({ library(QBGVAR); library(coda) })
args <- commandArgs(TRUE)
cores <- if(length(args) >= 1) as.integer(args[1]) else 4L
reps  <- if(length(args) >= 2) as.integer(args[2]) else 5L
probs <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
dir.create("audit/results", showWarnings = FALSE)

geweke_share <- function(m){                     # chain 1 of every coefficient of every equation
  z <- unlist(lapply(m$quantile, function(cq) lapply(cq, function(q){
    n1 <- sum(q$chain == 1)
    lapply(q$beta, function(b){
      b1 <- t(b[, seq_len(n1), drop = FALSE]); b1 <- b1[, apply(b1, 2, sd) > 0, drop = FALSE]
      geweke.diag(mcmc(b1))$z }) })))
  c(geweke_n = length(z), geweke_rej = mean(abs(z) > 1.96, na.rm = TRUE))
}
summ <- function(m, label){
  d <- m$diagnostics
  data.frame(setting = label, equations = nrow(d), draws = d$draws[1],
             rhat_lt_101 = mean(d$rhat < 1.01), rhat_lt_105 = mean(d$rhat < 1.05), rhat_lt_110 = mean(d$rhat < 1.10),
             rhat_max = max(d$rhat), ess_min = min(d$ess), ess_med = median(d$ess),
             t(geweke_share(m)), minutes = as.numeric(m$args$time))
}

# (a) Monte Carlo designs (same DGP code as mc/mc_robust.R)
mc_data <- function(design, seed, Tn = 200, burn = 200){
  set.seed(seed)
  sh <- function(){ e <- rnorm(7)
    if(design == "t3") e[1:6] <- rt(6, 3) / sqrt(3)
    if(design == "skew") e[2] <- -(rexp(1) - 1)
    e }
  S <- numeric(7); Y <- matrix(NA, Tn + burn, 6)
  for(t in 1:(Tn + burn)){
    e <- sh(); f <- S[1]; g <- S[2]; p <- S[3]; h <- S[7]
    if(design == "sv") h <- 0.95 * h + 0.3 * e[7]
    s <- if(design == "sv") exp(h / 2) else 1
    cc <- if(design == "ls") exp(0.5 * f - 0.125) else 1
    S <- c(0.7 * f + 0.5 * s * e[1], 0.3 * g - 0.2 * f + 0.5 * s * cc * e[2], 0.5 * p + 0.1 * g + 0.3 * s * e[3],
           0.5 * S[4:6] + 0.3 * S[1:3] + 0.5 * s * e[4:6], h)
    Y[t, ] <- S[1:6]
  }
  Y <- Y[-(1:burn), ]
  D <- list(AA = ts(Y[, 1:3], frequency = 4, start = c(1970, 1)), BB = ts(Y[, 4:6], frequency = 4, start = c(1970, 1)))
  colnames(D$AA) <- colnames(D$BB) <- paste0("y", 1:3)
  D
}
W2 <- matrix(c(0, 1, 1, 0), 2, 2, dimnames = list(c("AA", "BB"), c("AA", "BB")))
rows <- list()
for(design in c("gauss", "t3", "skew", "ls", "sv")) for(r in seq_len(reps)){
  seed <- 7000 + r
  m <- suppressWarnings(qbgvar(mc_data(design, seed), W2, plag = 1, tau = probs, draws = 1000, burnin = 1000, chains = 4,
                               mean.model = FALSE, cores = cores, seed = seed, verbose = FALSE))
  rows[[length(rows) + 1]] <- cbind(summ(m, paste0("MC ", design)), rep = r)
  cat(design, r, "done\n")
}
mc <- do.call(rbind, rows)
mc_agg <- aggregate(. ~ setting, mc[, setdiff(names(mc), "rep")], mean)
print(mc_agg, digits = 3)

# (b) the 28-economy growth system
data(pesaranData)
growth <- lapply(pesaranData, function(x){
  x <- zoo::coredata(x); d1 <- function(v) diff(x[, v])
  d <- cbind(y = 400 * d1("y"), Dp = 400 * x[-1, "Dp"],
             r = if("r" %in% colnames(x)) 400 * d1("r") else NULL,
             lr = if("lr" %in% colnames(x)) 400 * d1("lr") else NULL,
             eq = if("eq" %in% colnames(x)) 100 * d1("eq") else NULL)
  ts(d, start = c(1979, 3), frequency = 4)
})
emp <- list()
for(n in c(100L, 500L, 2000L)){
  m <- suppressWarnings(qbgvar(growth, W.8016, plag = 1, tau = probs, draws = n, burnin = n, chains = 4, mean.model = FALSE,
                               cores = cores, seed = 11, verbose = FALSE))
  emp[[length(emp) + 1]] <- summ(m, sprintf("pesaranData growth, %d+%d", n, n))
  if(n == 2000L) worst <- head(m$diagnostics[order(-m$diagnostics$rhat), ], 10)
  print(tail(emp, 1)[[1]], digits = 3); rm(m); gc()
}
emp <- do.call(rbind, emp)
saveRDS(list(mc = mc, mc_agg = mc_agg, emp = emp, worst = worst), "audit/results/audit_conv.rds")
write.csv(rbind(mc_agg, emp), "audit/results/audit_conv.csv", row.names = FALSE)
print(emp, digits = 3); print(worst)
