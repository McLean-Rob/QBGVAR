# Monte Carlo for the stability projection (Section 9.8). Two-country GVAR with stable truth:
#   y_t = Pi y_{t-1} + 0.5 e_t,  e_t iid standardized Student t(5), independent across all six equations,
#   Pi_AA = Pi_BB = phi I + 0.1 (sub-diagonal), Pi_BA = 0.2 I, Pi_AB = 0, so rho(Pi) = phi.
# With independent errors the true quantile coefficients are the rows of Pi at every level (contemporaneous
# terms zero), so every true fixed-quantile system has F(tau) = Pi. Compared, for phi = 0.5 and 0.9, T = 100:
#   raw       all posterior draws (eigen = FALSE)
#   trim      explosive draws discarded (the BGVAR rule, radius < 1), when at least 10 remain
#   project   the stability projection of every draw (stab_functions.R)
# Targets: dynamic multipliers F(tau)^h, h = 1..8, at tau = 0.10, 0.50, 0.90 (posterior median error and
# coverage of 90% bands, all 36 elements), and iterated predictive quantiles 1, 4, 8 steps ahead against the
# true conditional quantiles (simulated from y_T).
# Run from paper/arxiv:  Rscript stab/mc_stab.R reps cores out.rds phi [T]
source("stab/stab_functions.R")
args <- commandArgs(TRUE)
R <- as.integer(args[1]); cores <- as.integer(args[2]); out <- args[3]; phi <- as.numeric(args[4])
Tn <- if(length(args) >= 5) as.integer(args[5]) else 100L
probs <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95); taus <- c(0.10, 0.50, 0.90); H <- 8; hs <- c(1, 4, 8)
Pi <- matrix(0, 6, 6); Pi[1:3, 1:3] <- Pi[4:6, 4:6] <- diag(phi, 3)
Pi[cbind(c(2, 3, 5, 6), c(1, 2, 4, 5))] <- 0.1; Pi[4:6, 1:3] <- diag(0.2, 3)
shock <- function(n) matrix(rt(6 * n, 5) / sqrt(5 / 3), 6) * 0.5
simulate <- function(Tn, burn = 200){
  y <- numeric(6); Y <- matrix(NA, Tn + burn, 6)
  for(t in 1:(Tn + burn)){ y <- Pi %*% y + shock(1); Y[t, ] <- y }
  Y[-(1:burn), ]
}
truth_mult <- array(NA, c(6, 6, H)); P <- diag(6); for(h in 1:H){ P <- P %*% Pi; truth_mult[, , h] <- P }
mult <- function(g, nm, idx){                       # F^h for the draws idx: 6 x 6 x H x draws
  Fd <- g$global[[nm]]$stacked.results$F_large
  sapply(idx, function(s){ F1 <- Fd[, , 1, s]; P <- diag(6); a <- array(NA, c(6, 6, H))
    for(h in 1:H){ P <- P %*% F1; a[, , h] <- P }; a }, simplify = "array")
}
summ_mult <- function(a){                           # posterior median error and 90% band coverage per h
  if(is.null(a)) return(NULL)
  med <- apply(a, 1:3, median); lo <- apply(a, 1:3, quantile, 0.05); hi <- apply(a, 1:3, quantile, 0.95)
  data.frame(h = 1:H, abs_err = apply(abs(med - truth_mult), 3, mean),
             cover = apply(truth_mult >= lo & truth_mult <= hi, 3, mean))
}
one_rep <- function(seed){
  set.seed(seed); Y <- simulate(Tn)
  D <- list(AA = ts(Y[, 1:3], frequency = 4, start = c(1970, 1)), BB = ts(Y[, 4:6], frequency = 4, start = c(1970, 1)))
  colnames(D$AA) <- colnames(D$BB) <- paste0("y", 1:3)
  W <- matrix(c(0, 1, 1, 0), 2, 2, dimnames = list(c("AA", "BB"), c("AA", "BB")))
  m <- qbgvar(D, W, plag = 1, tau = probs, draws = 500, burnin = 500, chains = 1, mean.model = FALSE,
              cores = 1, seed = seed, verbose = FALSE)
  p <- project_stable(m, steps = 7L, cores = 1L)
  gr <- qbgvar_global(m, draws = 500, eigen = FALSE, tau = taus, verbose = FALSE)
  gp <- qbgvar_global(p$m, draws = ndraws(p$m), eigen = FALSE, tau = taus, verbose = FALSE)
  res <- list()
  for(t in taus){
    nm <- tau_names(m)[match(t, m$tau)]; rad <- p$radius_before[, nm]; st <- which(rad < 1)
    for(meth in c("raw", "trim", "project")){
      a <- switch(meth, raw = mult(gr, nm, seq_len(500)), project = mult(gp, nm, seq_len(ndraws(p$m))),
                  trim = if(length(st) >= 10) mult(gr, nm, st) else NULL)
      s <- summ_mult(a)
      res[[length(res) + 1]] <- if(is.null(s)) data.frame(seed = seed, tau = t, method = meth, h = NA, abs_err = NA, cover = NA, stable = mean(rad < 1))
                                else data.frame(seed = seed, tau = t, method = meth, s, stable = mean(rad < 1))
    }
  }
  # iterated predictive quantiles from y_T against the truth
  yT <- Y[Tn, ]; S <- matrix(yT, 6, 20000); tq <- array(NA, c(6, length(hs), length(probs))); hh <- 0
  for(h in 1:max(hs)){ S <- Pi %*% S + shock(20000); if(h %in% hs){ hh <- hh + 1; tq[, hh, ] <- t(apply(S, 1, quantile, probs)) } }
  pr <- list()
  for(meth in c("raw", "project")){
    mm <- if(meth == "raw") m else p$m
    q <- qforecast(mm, colnames(m$xglobal), horizons = hs, origins = nrow(m$xglobal), draws = ndraws(mm), paths = 20,
                   probs = probs, seed = seed, cores = 1, verbose = FALSE)$quantiles[, , 1, ]
    pr[[meth]] <- data.frame(seed = seed, method = meth, h = rep(hs, each = 6 * length(probs)),
                             p = rep(rep(probs, each = 6), length(hs)), err = abs(as.vector(aperm(q - tq, c(1, 3, 2)))))
  }
  list(mult = do.call(rbind, res), pred = do.call(rbind, pr),
       info = data.frame(seed = seed, tau = probs, stable = colMeans(p$radius_before < 1), kept = length(p$keep) / 500,
                         projected = colMeans(p$lambda < 1), lambda_med = apply(p$lambda, 2, median), kappa = mean(p$kappa < 1)))
}
res <- parallel::mclapply(9000 + seq_len(R), function(s) tryCatch(one_rep(s), error = function(e) conditionMessage(e)), mc.cores = cores)
ok <- sapply(res, is.list); if(any(!ok)) message("failed: ", paste(unique(unlist(res[!ok])), collapse = " | "))
saveRDS(list(phi = phi, T = Tn, mult = do.call(rbind, lapply(res[ok], `[[`, "mult")),
             pred = do.call(rbind, lapply(res[ok], `[[`, "pred")), info = do.call(rbind, lapply(res[ok], `[[`, "info"))), out)
