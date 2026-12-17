## Validation (1): convergence of the quantile samplers, recomputed independently of the stopping rule.
## For every coefficient and scale of every country-quantile-equation: rank-normalized split R-hat,
## bulk and tail ESS (posterior package), Monte Carlo standard error relative to the posterior sd,
## and Geweke's z (coda, first 10% vs last 50% of each chain).
library("posterior"); library("coda"); library("parallel")
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
one <- function(file, label) {
  m <- readRDS(file); m <- if (!is.null(m$model)) m$model else m
  jobs <- expand.grid(cc = names(m$quantile), tt = names(m$quantile[[1]]), stringsAsFactors = FALSE)
  res <- mclapply(seq_len(nrow(jobs)), function(i) {
    q <- m$quantile[[jobs$cc[i]]][[jobs$tt[i]]]; ch <- q$chain
    do.call(rbind, lapply(names(q$beta), function(eq) {
      X <- rbind(q$beta[[eq]], sigma = q$sigma[[eq]])
      X <- X[apply(X, 1, sd) > 0, , drop = FALSE]                    # sigma is fixed at 1/eta under GB
      st <- lapply(seq_len(nrow(X)), function(k) {
        arr <- sapply(sort(unique(ch)), function(c) X[k, ch == c])   # draws x chains
        g <- sapply(seq_len(ncol(arr)), function(c) tryCatch(geweke.diag(mcmc(arr[, c]))$z, error = function(e) NA))
        c(rhat = rhat(arr), ess_bulk = ess_bulk(arr), ess_tail = ess_tail(arr),
          mcse_rel = mcse_mean(arr) / sd(arr), geweke_max = max(abs(g)), geweke_share = mean(abs(g) > 1.96))
      })
      st <- do.call(rbind, st)
      data.frame(sampler = label, country = jobs$cc[i], tau = jobs$tt[i], equation = eq, params = nrow(X),
                 draws = ncol(X) / length(unique(ch)), rhat_max = max(st[, "rhat"]),
                 ess_bulk_min = min(st[, "ess_bulk"]), ess_tail_min = min(st[, "ess_tail"]),
                 mcse_rel_max = max(st[, "mcse_rel"]), geweke_share = mean(st[, "geweke_share"]),
                 geweke_max = max(st[, "geweke_max"]))
    }))
  }, mc.cores = cores)
  do.call(rbind, res)
}
conv <- rbind(one("../results/model_quantile_only.rds", "ALD"), one("../results/model_gb.rds", "GB"))
saveRDS(conv, "../results/validation_convergence.rds")
print(aggregate(cbind(rhat_max, ess_bulk_min, ess_tail_min, mcse_rel_max, geweke_share) ~ sampler + tau, conv,
                function(x) round(c(med = median(x), worst = if (all(x <= 1.5)) max(x) else min(x)), 3)))
cat("share of equations with rhat <= 1.01:", tapply(conv$rhat_max <= 1.01, conv$sampler, mean), "\n")
cat("share with bulk ESS >= 400:", tapply(conv$ess_bulk_min >= 400, conv$sampler, mean), "\n")
cat("share with tail ESS >= 400:", tapply(conv$ess_tail_min >= 400, conv$sampler, mean), "\n")
cat("mean Geweke share |z|>1.96 (nominal 0.05):", tapply(conv$geweke_share, conv$sampler, mean), "\n")
