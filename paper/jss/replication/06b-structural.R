## Validation (2b): posterior inference for the structural claims of Section 4.3.
## The fixed-quantile systems and the mean model are estimated separately, so differences between them are
## evaluated with independently paired posterior draws.
library("QBGVAR")
cores <- as.integer(Sys.getenv("QB_CORES", "2"))
## QB_SAMPLER=gb repeats the analysis with the generalized-Bayes posterior (same stable levels, same mean model)
sampler <- Sys.getenv("QB_SAMPLER", "ald")
model <- readRDS("../results/model_ald.rds")$model
if (sampler == "gb") {
  gb <- readRDS("../results/model_gb.rds")$model
  stable_tau <- as.numeric(sub("q", "", names(model$global)))
  set.seed(571)
  ## QB_STAB=project projects explosive draws onto the stable region (qbgvar_global(stability = "project"),
  ## QBGVAR >= 0.1.0.9000) instead of discarding them
  stab <- Sys.getenv("QB_STAB", "trim")
  gb <- qbgvar_global(gb, draws = 1000, tau = stable_tau, cores = cores, verbose = FALSE, stability = stab)
  model$global <- gb$global; ginfo <- gb$global_info; rm(gb); invisible(gc())
  print(ginfo)
} else ginfo <- NULL
mods <- c(list(mean = model$mean), model$global)
vn <- colnames(model$xglobal); cn <- unique(sub("\\..*", "", vn)); H <- 12
shock <- match("US.eq", vn)
set.seed(571); nd <- 1000
gd <- lapply(mods, function(m) { sr <- m$stacked.results
  d <- QBGVAR:::girf_draws(sr$A_large, sr$S_large, sr$Ginv_large, max(m$args$lags), H + 1L, shock - 1L, -10, cores)[[1]]
  d <- d[, , sample(dim(d)[3], nd, replace = dim(d)[3] < nd)]   # K x (H+1) x nd, random pairing across models
  dimnames(d) <- list(vn, 0:H, NULL); d })
ys <- paste0(cn, ".y")
cum <- lapply(gd, function(d) apply(d[ys, 1:5, ], c(1, 3), sum))       # first-year cumulated response
h1  <- lapply(gd, function(d) d[ys, 2, ])                             # one quarter after the shock
pr <- function(a, b) rowMeans(a < b)                                   # P(a < b), a more negative than b
irf_tab <- data.frame(response = ys,
  p_h1_q10_lt_mean = pr(h1$q0.10, h1$mean), p_cum_q10_lt_mean = pr(cum$q0.10, cum$mean),
  p_cum_q10_lt_q50 = pr(cum$q0.10, cum$q0.50),
  p_cum_ordered = rowMeans(cum$q0.10 < cum$q0.25 & cum$q0.25 < cum$q0.50),
  med_cum_q10 = apply(cum$q0.10, 1, median), med_cum_mean = apply(cum$mean, 1, median),
  diff_mean_q50_lo = apply(cum$q0.50 - cum$mean, 1, quantile, 0.05),
  diff_mean_q50_hi = apply(cum$q0.50 - cum$mean, 1, quantile, 0.95))
## across-country averages: the response of the average economy
avg <- function(x) colMeans(x)
agg <- c(p_h1_avg_q10_lt_mean = mean(avg(h1$q0.10) < avg(h1$mean)),
         p_cum_avg_q10_lt_mean = mean(avg(cum$q0.10) < avg(cum$mean)),
         p_cum_avg_q10_lt_q50 = mean(avg(cum$q0.10) < avg(cum$q0.50)),
         p_cum_avg_ordered = mean(avg(cum$q0.10) < avg(cum$q0.25) & avg(cum$q0.25) < avg(cum$q0.50)),
         stable_draws_q10 = dim(mods$q0.10$stacked.results$A_large)[3])
print(agg)
## connectedness: per-draw normalized GFEVD at h = 8, 200 draws per model
nd2 <- 200
conn <- do.call(rbind, lapply(names(mods), function(nm) { sr <- mods[[nm]]$stacked.results
  idx <- sample(dim(sr$A_large)[3], min(nd2, dim(sr$A_large)[3]))
  do.call(rbind, lapply(idx, function(i) {
    f <- QBGVAR:::gfevd_running(sr$A_large[, , i, drop = FALSE], sr$S_large[, , i, drop = FALSE],
                                sr$Ginv_large[, , i, drop = FALSE], max(mods[[nm]]$args$lags), 8L, 1L)
    if (f$draws_used == 0) return(NULL)
    a <- f$fevd[, , 8]; dimnames(a) <- list(vn, vn)
    tc <- QBGVAR:::.qb_spill_table(a, "country", NULL); tv <- QBGVAR:::.qb_spill_table(a, "variable", NULL)
    net <- tc["NET", seq_len(ncol(tc) - 1)]
    data.frame(model = nm, draw = i, total_country = attr(tc, "total"), total_variable = attr(tv, "total"),
               us_net = net[["US"]], us_top = names(which.max(net)) == "US")
  }))
}))
cs <- function(x) quantile(x, c(.05, .5, .95))
pair <- function(a, b) { a <- conn$total_country[conn$model == a]; b <- conn$total_country[conn$model == b]
  n <- min(length(a), length(b)); c(p_greater = mean(a[1:n] > b[1:n]), p_twice = mean(a[1:n] > 2 * b[1:n])) }
conn_sum <- list(
  total = t(sapply(split(conn$total_country, conn$model), cs)),
  us_net = t(sapply(split(conn$us_net, conn$model), cs)),
  us_top = tapply(conn$us_top, conn$model, mean),
  q10_vs_mean = pair("q0.10", "mean"), q25_vs_mean = pair("q0.25", "mean"), q50_vs_mean = pair("q0.50", "mean"),
  q10_vs_q50 = pair("q0.10", "q0.50"),
  usnet_q10_twice_mean = local({ a <- conn$us_net[conn$model == "q0.10"]; b <- conn$us_net[conn$model == "mean"]
    n <- min(length(a), length(b)); mean(a[1:n] > 2 * b[1:n]) }),
  draws = table(conn$model))
saveRDS(list(irf = irf_tab, agg = agg, global_info = ginfo, conn_draws = conn, conn = conn_sum), if (sampler == "gb" && Sys.getenv("QB_STAB", "trim") == "project") "../results/validation_structural_gbproj.rds" else if (sampler == "gb") "../results/validation_structural_gb.rds" else "../results/validation_structural.rds")
cat("IRF: countries with P >= 0.90\n")
print(colSums(irf_tab[, 2:5] >= 0.90)); print(colSums(irf_tab[, 2:5] >= 0.95))
print(irf_tab[irf_tab$response %in% c("US.y", "DE.y", "JP.y", "KR.y"), ], digits = 3)
cat("mean vs median: 90% interval of the difference covers 0 for",
    sum(irf_tab$diff_mean_q50_lo < 0 & irf_tab$diff_mean_q50_hi > 0), "of", nrow(irf_tab), "\n")
print(conn_sum)
