## Asymmetric Laplace vs generalized Bayes: agreement of posterior means and ratio of posterior sds.
a <- readRDS("../results/model_quantile_only.rds"); g <- readRDS("../results/model_gb.rds")
a <- if (!is.null(a$model)) a$model else a; g <- if (!is.null(g$model)) g$model else g
out <- NULL
for (tt in names(a$quantile)) for (eq in names(a$quantile[[tt]])) {
  ba <- a$quantile[[tt]][[eq]]$beta; bg <- g$quantile[[tt]][[eq]]$beta
  for (k in seq_along(ba)) {
    ma <- rowMeans(ba[[k]]); mg <- rowMeans(bg[[k]]); sa <- apply(ba[[k]], 1, sd)
    out <- rbind(out, data.frame(tau = tt, equation = eq, block = k, cor = cor(ma, mg),
                                 absdiff_sd = median(abs(ma - mg) / sa),
                                 sd_ratio = median(apply(bg[[k]], 1, sd) / sa)))
  }
}
saveRDS(out, "../results/gb_compare.rds")
print(sapply(out[c("cor", "absdiff_sd", "sd_ratio")], median, na.rm = TRUE))
