#' @name plot.qbgvar.irf
#' @title Plot impulse responses of the mean and the quantile models
#' @description Generalized impulse responses with posterior bands for the mean model and each quantile
#' model (ggplot2). The line is the posterior median and the bands are posterior percentiles, so the median
#' lies inside the bands but is not necessarily centred.
#' @param x A \code{qbgvar.irf} object.
#' @param responses Responses to plot (default: up to the first six).
#' @param shock Shock to plot (default: the first).
#' @param models Models to plot (e.g. \code{c("mean", "q0.10", "q0.90")}; default: all).
#' @param bands Posterior bands: \code{"68"} (16-84), \code{"90"} (5-95), both or \code{"none"}. Default: both
#' with \code{layout = "grid"}, and 68\% only when models are overlaid, to keep the panels readable.
#' @param layout \code{"overlay"} (models overlaid in each response panel) or \code{"grid"} (response x model).
#' @param ... Not used.
#' @return A \code{ggplot} object.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' model <- qbgvar_global(model, draws = 100, verbose = FALSE)
#' shock <- get_shockinfo("girf"); shock$shock <- "US.stir"
#' resp <- irf(model, n.ahead = 8, shockinfo = shock, verbose = FALSE)
#' if(requireNamespace("ggplot2", quietly = TRUE)) plot(resp, responses = "EA.y")
#' }
#' @export
plot.qbgvar.irf <- function(x, responses = NULL, shock = NULL, models = NULL, bands = NULL,
                            layout = c("overlay", "grid"), ...){
  if(!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is needed for this plot.")
  layout <- match.arg(layout)
  if(is.null(bands)) bands <- if(layout == "grid") c("68", "90") else "68"
  bands <- match.arg(bands, c("68", "90", "none"), several.ok = TRUE)
  d <- x$data
  if(is.null(shock)) shock <- d$shock[1]
  d <- d[d$shock %in% shock, ]
  if(is.null(responses)) responses <- utils::head(unique(d$response), 6)
  if(any(!responses %in% d$response)) stop("Unknown response(s).")
  d <- d[d$response %in% responses, ]
  if(!is.null(models)) d <- d[d$model %in% models, ]
  w <- stats::reshape(d[, c("model", "response", "horizon", "stat", "value")], idvar = c("model", "response", "horizon"),
                      timevar = "stat", direction = "wide")
  names(w) <- sub("^value\\.", "", names(w))
  w$model <- factor(w$model, levels = unique(d$model))
  w$response <- factor(w$response, levels = responses)
  pal <- .qb_model_palette(levels(w$model))
  p <- ggplot2::ggplot(w, ggplot2::aes(x = horizon)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3)
  if("90" %in% bands && all(c("Q5", "Q95") %in% names(w)))
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = Q5, ymax = Q95, fill = model), alpha = if(layout == "grid") 0.2 else 0.08)
  if("68" %in% bands && all(c("Q16", "Q84") %in% names(w)))
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = Q16, ymax = Q84, fill = model), alpha = if(layout == "grid") 0.35 else 0.15)
  p <- p + ggplot2::geom_line(ggplot2::aes(y = Q50, colour = model), linewidth = 0.8) +
    ggplot2::scale_colour_manual(values = pal) + ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::labs(x = "Horizon", y = paste("Response to", shock), colour = NULL) + .qb_theme()
  if(layout == "overlay") p + ggplot2::facet_wrap(~response, scales = "free_y")
  else p + ggplot2::facet_grid(response ~ model, scales = "free_y")
}

#' @name plot.qbgvar.sim
#' @title Fan chart of a distributional scenario
#' @description Quantile bands of the simulated predictive distribution of one response with and without
#' the scenario (ggplot2).
#' @param x A \code{qbgvar.sim} object.
#' @param response Response to plot (default: the first).
#' @param scenario Scenario to compare with the baseline (default: the first).
#' @param probs Band limits, from the outer to the inner band (paired symmetrically).
#' @param ... Not used.
#' @return A \code{ggplot} object.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' sim <- qsimulate(model, shock = "US.stir", theta = 0.9, n.ahead = 4, draws = 50, paths = 20)
#' if(requireNamespace("ggplot2", quietly = TRUE)) plot(sim, response = "EA.y")
#' }
#' @export
plot.qbgvar.sim <- function(x, response = NULL, scenario = NULL, probs = c(0.05, 0.16), ...){
  if(!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is needed for this plot.")
  dn <- dimnames(x$sims)
  if(is.null(response)) response <- dn$response[1]
  if(is.null(scenario)) scenario <- dn$scenario[2]
  if(!scenario %in% dn$scenario) stop("Unknown scenario.")
  rows <- list()
  for(sc in c("baseline", scenario)) for(h in seq_along(dn$horizon)){
    v <- x$sims[response, h, sc, ]
    q <- stats::quantile(v, c(probs, 0.5, rev(1 - probs)), na.rm = TRUE, names = FALSE)
    rows[[length(rows) + 1]] <- data.frame(scenario = sc, horizon = as.integer(dn$horizon[h]),
                                           lo1 = q[1], lo2 = q[2], med = q[3], hi2 = q[4], hi1 = q[5])
  }
  d <- do.call(rbind, rows); d$scenario <- factor(d$scenario, levels = c("baseline", scenario))
  b <- d[d$scenario == "baseline", ]; sc <- d[d$scenario != "baseline", ]
  # scenario as shaded bands, baseline as lines on top so both stay visible when they overlap
  ggplot2::ggplot(mapping = ggplot2::aes(x = horizon)) +
    ggplot2::geom_ribbon(data = sc, ggplot2::aes(ymin = lo1, ymax = hi1), fill = "#B2182B", alpha = 0.12) +
    ggplot2::geom_ribbon(data = sc, ggplot2::aes(ymin = lo2, ymax = hi2), fill = "#B2182B", alpha = 0.25) +
    ggplot2::geom_line(data = sc, ggplot2::aes(y = med, colour = scenario, linetype = scenario), linewidth = 0.9) +
    ggplot2::geom_line(data = b, ggplot2::aes(y = med, colour = scenario, linetype = scenario), linewidth = 0.8) +
    ggplot2::geom_line(data = b, ggplot2::aes(y = lo1), colour = "grey30", linetype = "dotted") +
    ggplot2::geom_line(data = b, ggplot2::aes(y = hi1), colour = "grey30", linetype = "dotted") +
    ggplot2::scale_colour_manual(values = stats::setNames(c("grey20", "#B2182B"), c("baseline", scenario))) +
    ggplot2::scale_linetype_manual(values = stats::setNames(c("dashed", "solid"), c("baseline", scenario))) +
    ggplot2::labs(x = "Horizon", y = response, colour = NULL, linetype = NULL,
                  subtitle = sprintf("Scenario bands: %g-%g%% and %g-%g%%; dotted: baseline %g-%g%%",
                                     100 * probs[1], 100 * (1 - probs[1]), 100 * probs[2], 100 * (1 - probs[2]),
                                     100 * probs[1], 100 * (1 - probs[1]))) +
    .qb_theme()
}

#' @name plot_qq_surface
#' @title Heat map of a quantile-on-quantile surface
#' @param q Output of \code{\link{qq_surface}}.
#' @param horizon Horizon to plot (default: the first).
#' @return A \code{ggplot} object.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' qq <- qq_surface(model, shock = "US.stir", response = "EA.y", theta = c(0.25, 0.75),
#'                  tau = c(0.25, 0.75), horizon = 2, draws = 50, paths = 20)
#' if(requireNamespace("ggplot2", quietly = TRUE)) plot_qq_surface(qq)
#' }
#' @export
plot_qq_surface <- function(q, horizon = NULL){
  if(!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is needed for this plot.")
  d <- q$data
  if(is.null(horizon)) horizon <- d$horizon[1]
  d <- d[d$horizon == horizon, ]
  lim <- max(abs(d$effect), na.rm = TRUE)
  ggplot2::ggplot(d, ggplot2::aes(x = factor(theta), y = factor(prob), fill = effect)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = formatC(effect, digits = 2, format = "g")), size = 3) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim)) +
    ggplot2::labs(x = paste("Quantile level of", q$shock), y = paste("Quantile of", q$response),
                  fill = "Effect", subtitle = paste("Horizon", horizon)) +
    .qb_theme() + ggplot2::theme(legend.position = "right")
}

#' @name plot_spillover
#' @title Heat map of a spillover table
#' @param x Output of \code{\link{connectedness}}.
#' @param model Model to plot (default: the first).
#' @return A \code{ggplot} object.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' model <- qbgvar_global(model, draws = 100, verbose = FALSE)
#' fe <- gfevd(model, n.ahead = 8, verbose = FALSE)
#' spill <- connectedness(fe, by = "country")
#' if(requireNamespace("ggplot2", quietly = TRUE)) plot_spillover(spill, model = "q0.50")
#' }
#' @export
plot_spillover <- function(x, model = NULL){
  if(!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is needed for this plot.")
  if(is.null(model)) model <- names(x$tables)[1]
  tab <- x$tables[[model]]
  if(is.null(tab)) stop("Unknown model '", model, "'.")
  n <- ncol(tab) - 1; units <- colnames(tab)[seq_len(n)]
  m <- tab[seq_len(n), seq_len(n)]
  d <- data.frame(receiver = rep(units, n), transmitter = rep(units, each = n), value = as.vector(m))
  d$receiver <- factor(d$receiver, levels = rev(units)); d$transmitter <- factor(d$transmitter, levels = units)
  ggplot2::ggplot(d, ggplot2::aes(x = transmitter, y = receiver, fill = value)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", value)), size = 3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#2166AC") +
    ggplot2::labs(x = "From (shock)", y = "To (response)", fill = "%",
                  subtitle = sprintf("%s: total connectedness %.1f%%", model, attr(tab, "total"))) +
    .qb_theme() + ggplot2::theme(legend.position = "right", axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' @name export_excel
#' @title Export results to Excel
#' @description Writes impulse responses, GFEVDs, spillover tables, dynamic connectedness, densities,
#' forecasts or plain data frames to an Excel workbook, one or more sheets per object.
#' @details GFEVDs are written in long format (model, response, response country, shock, shock country,
#' horizon, share in percent) and, in addition, aggregated by country: for every model and horizon, the
#' share of each country's forecast error variance due to shocks from each origin country (shares summed
#' over shocks and averaged over the variables of the responding country). Impulse responses are written in
#' long format and as a wide sheet of posterior medians (horizon x response) per model. Uses \pkg{openxlsx}
#' when installed (bold header, frozen first row) and \pkg{writexl} otherwise.
#' @param ... Objects to export, preferably named (names become sheet prefixes).
#' @param file Path of the \code{.xlsx} file.
#' @param overwrite Overwrite an existing file.
#' @return Invisibly, the names of the sheets written.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' model <- qbgvar_global(model, draws = 100, verbose = FALSE)
#' shock <- get_shockinfo("girf"); shock$shock <- "US.stir"
#' resp <- irf(model, n.ahead = 8, shockinfo = shock, verbose = FALSE)
#' file <- tempfile(fileext = ".xlsx")
#' if(requireNamespace("openxlsx", quietly = TRUE) || requireNamespace("writexl", quietly = TRUE))
#'   export_excel(irf = resp, file = file)
#' }
#' @export
export_excel <- function(..., file, overwrite = TRUE){
  objs <- list(...)
  if(!length(objs)) stop("Nothing to export.")
  if(missing(file) || !is.character(file) || length(file) != 1) stop("'file' must be a path to an .xlsx file.")
  if(file.exists(file) && !overwrite) stop("File exists; use overwrite = TRUE.")
  nms <- names(objs); if(is.null(nms)) nms <- rep("", length(objs))
  sheets <- list()
  for(i in seq_along(objs)){
    tabs <- .qb_as_tables(objs[[i]])
    pre <- if(nzchar(nms[i])) nms[i] else paste0("obj", i)
    for(t in names(tabs)) sheets[[.qb_sheet_name(paste(pre, t, sep = "_"), names(sheets))]] <- tabs[[t]]
  }
  if(requireNamespace("openxlsx", quietly = TRUE)){
    wb <- openxlsx::createWorkbook()
    hs <- openxlsx::createStyle(textDecoration = "bold", border = "bottom")
    for(s in names(sheets)){
      openxlsx::addWorksheet(wb, s)
      openxlsx::writeData(wb, s, sheets[[s]], headerStyle = hs)
      openxlsx::freezePane(wb, s, firstRow = TRUE)
    }
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  }else if(requireNamespace("writexl", quietly = TRUE)){
    writexl::write_xlsx(sheets, file)
  }else stop("Install 'openxlsx' or 'writexl' to export to Excel.")
  invisible(names(sheets))
}

.qb_sheet_name <- function(x, used){
  x <- substr(gsub("[][*?/\\\\:]", "_", x), 1, 31)   # characters Excel forbids in sheet names
  base <- x; k <- 1
  while(x %in% used){ k <- k + 1; x <- paste0(substr(base, 1, 28), "_", k) }
  x
}

.qb_country_of <- function(v) sapply(strsplit(v, ".", fixed = TRUE), `[`, 1)

.qb_as_tables <- function(x){
  if(is.data.frame(x)) return(list(data = x))
  if(inherits(x, "qbgvar.irf")){
    d <- x$data
    med <- d[d$stat == "Q50", ]
    out <- list(long = d)
    for(m in unique(med$model)){
      dm <- med[med$model == m, ]
      w <- stats::reshape(dm[, c("shock", "horizon", "response", "value")], idvar = c("shock", "horizon"),
                          timevar = "response", direction = "wide")
      names(w) <- sub("^value\\.", "", names(w))
      out[[paste0("median_", m)]] <- w
    }
    return(out)
  }
  if(inherits(x, "qbgvar.gfevd")){
    d <- x$data
    d$response_country <- .qb_country_of(d$response); d$shock_country <- .qb_country_of(d$shock)
    d$share <- 100 * d$value
    long <- d[, c("model", "tau", "response", "response_country", "shock", "shock_country", "horizon", "share")]
    # country aggregation: sum over shocks of the origin country, average over variables of the receiver
    agg <- stats::aggregate(share ~ model + tau + response + response_country + shock_country + horizon,
                            data = transform(long, tau = ifelse(is.na(tau), -1, tau)), FUN = sum)
    agg <- stats::aggregate(share ~ model + tau + response_country + shock_country + horizon, data = agg, FUN = mean)
    agg <- agg[order(match(agg$model, unique(long$model)), agg$horizon, agg$response_country, agg$shock_country), ]
    rownames(agg) <- NULL
    wide <- stats::reshape(agg, idvar = c("model", "tau", "horizon", "response_country"), timevar = "shock_country",
                           direction = "wide")
    names(wide) <- sub("^share\\.", "from_", names(wide))
    wide <- wide[order(match(wide$model, unique(long$model)), wide$horizon, wide$response_country), ]
    rownames(wide) <- NULL
    agg$tau[agg$tau == -1] <- NA; wide$tau[wide$tau == -1] <- NA   # NA ids would collapse in reshape()
    return(list(long = long, by_country = agg, by_country_wide = wide))
  }
  if(is.list(x) && all(c("tables", "summary") %in% names(x))){
    out <- list(summary = x$summary)
    for(m in names(x$tables)){
      tab <- x$tables[[m]]
      out[[paste0("table_", m)]] <- cbind(unit = rownames(tab), as.data.frame(tab, check.names = FALSE))
    }
    return(out)
  }
  if(inherits(x, "qbgvar.dyncon")) return(list(summary = x$summary))
  if(inherits(x, "qbgvar.density")) return(list(fit = x$fit, unconditional = x$unconditional))
  if(inherits(x, "qbgvar.forecast")){
    q <- as.data.frame.table(x$quantiles, responseName = "value", stringsAsFactors = FALSE)
    q <- q[q$prob %in% as.character(c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95)), ]
    return(list(quantiles = q))
  }
  if(inherits(x, "qbgvar.sim")) return(list(distributional = distributional_response(x)))
  stop("Don't know how to export an object of class '", class(x)[1], "'.")
}

utils::globalVariables(c("horizon", "Q5", "Q95", "Q16", "Q84", "Q50", "lo1", "lo2", "hi1", "hi2", "med",
                         "scenario", "theta", "prob", "effect", "transmitter", "receiver", "share", "tau", "model"))
