## Figures of Section 4 (written to ../figures as PDF).
suppressMessages({library("QBGVAR"); library("ggplot2")})
source("00-data.R")
dir.create("../figures", showWarnings = FALSE)
fig <- function(name, p, w = 7, h = 4.5) {
  pdf(file.path("../figures", paste0(name, ".pdf")), width = w, height = h)
  if (inherits(p, "ggplot")) print(p) else eval(p)
  dev.off()
}
model <- readRDS("../results/model_ald.rds")$model
stable <- model$global_info$tau

## Figure: fixed-quantile GIRFs of output growth to a 10 percent fall in US equity prices
shock <- get_shockinfo("girf"); shock$shock <- "US.eq"; shock$scale <- -10
resp <- irf(model, n.ahead = 12, shockinfo = shock, tau = stable, verbose = FALSE)
p <- plot(resp, responses = c("US.y", "DE.y", "GB.y", "JP.y", "KR.y", "CN.y"), layout = "grid")
fig("irf-grid", p, w = 7.5, h = 8)
p <- plot(resp, responses = c("US.y", "DE.y", "GB.y", "JP.y", "KR.y", "CN.y"), layout = "overlay")
fig("irf-overlay", p, w = 7.5, h = 5)
rm(model); invisible(gc())

## Figure: dynamic connectedness (SV for the mean model, rolling windows for the quantiles)
dyn <- readRDS("../results/dynamic.rds")
fig("dyn-sv", plot(dyn$sv, type = "total"), h = 3.5)
fig("dyn-rolling", plot(dyn$rolling, type = "total"), h = 3.5)

## Figure: distributional scenario and quantile-on-quantile surface
sc <- readRDS("../results/scenario.rds")
for (v in c("US.y", "DE.y", "JP.y")) fig(paste0("sim-", sub("\\.", "", v)), plot(sc$sim, response = v), w = 5, h = 3.5)
qq <- readRDS("../results/qq.rds")
fig("qq-h4", plot_qq_surface(qq, horizon = 4), w = 5.5, h = 4)

## Figure: Growth-at-Risk densities (Adrian et al. 2019, Figure 1 style) and spillover heat map
dens <- readRDS("../results/densities.rds")$dens
fig("density3d-US", quote(plot_density3d(dens, variable = "US.y", horizon = 4)), w = 7.5, h = 5.5)
fig("density3d-DE", quote(plot_density3d(dens, variable = "DE.y", horizon = 4)), w = 7.5, h = 5.5)
cn <- readRDS("../results/connectedness.rds")$country
fig("spill-q010", plot_spillover(cn, model = "q0.10"), w = 7.5, h = 6.5)
fig("spill-mean", plot_spillover(cn, model = "mean"), w = 7.5, h = 6.5)
cat("05-figures done\n")
