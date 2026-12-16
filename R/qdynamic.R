#' @name connectedness_dynamic
#' @title Dynamic (time-varying) Diebold-Yilmaz connectedness
#' @description Total, TO, FROM, NET and pairwise connectedness over time, for the mean model and for
#' the fixed-quantile models.
#' @details Two routes are available.
#'
#' \code{method = "sv"} (mean model only, no re-estimation): the mean model estimated with stochastic
#' volatility has a covariance matrix \eqn{\Sigma_t} for every period. The GFEVD at horizon
#' \code{horizon} is computed for each period with \eqn{\Sigma_t} (posterior median of each country's
#' covariance) and the posterior draws of the coefficients, and averaged over draws. Connectedness then
#' moves with the volatilities and their correlations while the propagation coefficients stay at their
#' full-sample posterior (as in TVP-VAR connectedness with constant coefficients).
#'
#' \code{method = "rolling"} (quantile models, and the usual Diebold-Yilmaz route): the quantile country
#' models are re-estimated on rolling windows of \code{window} observations moved by \code{step}, each
#' window is stacked into the global system and its GFEVD gives one point of the series. The windows
#' reuse the data, weights, lags, prior and control settings of \code{x}; the number of draws per window is
#' set by \code{draws} and \code{burnin} (fixed, without automatic stopping) and the windows run in
#' parallel over countries and quantiles.
#' @param x A \code{qbgvar} object.
#' @param method \code{"sv"} or \code{"rolling"}.
#' @param horizon Forecast horizon of the GFEVD.
#' @param by \code{"variable"} or \code{"country"}.
#' @param variables Optional subset of variables (applied before aggregation).
#' @param tau Quantile levels for \code{method = "rolling"} (default: all estimated levels).
#' @param window,step Window length and step (in observations) for \code{method = "rolling"}.
#' @param mean For \code{method = "rolling"}: also include the mean model computed with \code{method = "sv"}
#' if available (default \code{TRUE}).
#' @param draws Number of posterior draws used per period (\code{"sv"}) or kept per window (\code{"rolling"}).
#' @param burnin Burn-in per window (\code{"rolling"}).
#' @param cores Number of cores.
#' @param seed Seed for the rolling estimation.
#' @param verbose Print progress.
#' @return An object of class \code{qbgvar.dyncon}: \code{summary}, a long data frame with \code{model},
#' \code{tau}, \code{date}, \code{unit}, \code{TO}, \code{FROM}, \code{NET} and \code{total}; and
#' \code{pairwise}, a list per model of arrays unit x unit x date (percent; row = receiver, column =
#' transmitter) for net pairwise spillovers and chord diagrams.
#' @references
#' Diebold, F. X. and K. Yilmaz (2014) On the network topology of variance decompositions: Measuring the
#' connectedness of financial firms. \emph{Journal of Econometrics}, 182(1), 119-134.
#'
#' Ando, T., Greenwood-Nimmo, M. and Y. Shin (2022) Quantile connectedness: modeling tail behavior in the
#' topology of financial networks. \emph{Management Science}, 68(4), 2401-2431.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.args = list(draws = 200, burnin = 200, SV = TRUE), verbose = FALSE)
#' dyn <- connectedness_dynamic(model, method = "sv", horizon = 8, by = "country", verbose = FALSE)
#' head(as.data.frame(dyn))
#' }
#' @export
connectedness_dynamic <- function(x, method = c("sv", "rolling"), horizon = 12, by = c("variable", "country"),
                                  variables = NULL, tau = NULL, window = NULL, step = 1, mean = TRUE,
                                  draws = 200, burnin = 500, cores = NULL, seed = 1L, verbose = TRUE){
  if(!inherits(x, "qbgvar")) stop("'x' must be a 'qbgvar' object.")
  method <- match.arg(method); by <- match.arg(by)
  if(!.is_integer_count(horizon, 1)) stop("'horizon' must be a positive whole number.")
  if(!.is_integer_count(draws, 10)) stop("'draws' must be a whole number of at least 10.")
  cores <- .normalize_cores(cores); if(is.null(cores)) cores <- 1L
  if(method == "sv") return(.qb_dyncon_sv(x, horizon, by, variables, draws, cores))
  out <- .qb_dyncon_rolling(x, horizon, by, variables, tau, window, step, draws, burnin, cores, seed, verbose)
  if(mean && !is.null(x$mean) && isTRUE(x$mean$args$SV)){
    sv <- .qb_dyncon_sv(x, horizon, by, variables, draws, cores)
    keep <- sv$summary$date %in% unique(out$summary$date)
    out$summary <- rbind(sv$summary[keep, ], out$summary)
    out$pairwise <- c(lapply(sv$pairwise, function(a) a[, , dimnames(a)[[3]] %in% unique(out$summary$date), drop = FALSE]),
                      out$pairwise)
  }
  out
}

.qb_dates <- function(x){
  tm <- if(!is.null(x$args$dates)) x$args$dates else if(!is.null(x$mean$args$time)) x$mean$args$time else NULL
  if(is.null(tm) || length(tm) != nrow(x$xglobal)) tm <- seq_len(nrow(x$xglobal))
  as.character(tm)
}

.qb_dyncon_sv <- function(x, horizon, by, variables, draws, cores){
  m <- x$mean
  if(is.null(m)) stop("method = \"sv\" needs the mean model (qbgvar(..., mean.model = TRUE)).")
  if(!isTRUE(m$args$SV)) stop("method = \"sv\" needs the mean model estimated with SV = TRUE; use method = \"rolling\" otherwise.")
  sr <- m$stacked.results
  S <- dim(sr$A_large)[3]
  pick <- unique(round(seq(1, S, length.out = min(draws, S))))
  vn <- colnames(m$xglobal); K <- length(vn)
  sig <- m$cc.results$sig
  Tn <- dim(sig[[1]])[1]
  St <- array(0, c(K, K, Tn))
  for(cc in seq_along(sig)){
    idx <- match(dimnames(sig[[cc]])[[2]], vn)
    for(t in seq_len(Tn)) St[idx, idx, t] <- sig[[cc]][t, , ]
  }
  res <- gfevd_tv(sr$A_large[, , pick, drop = FALSE], sr$Ginv_large[, , pick, drop = FALSE], St,
                  max(m$args$lags), as.integer(horizon), as.integer(cores))
  dates <- utils::tail(.qb_dates(x), Tn)
  a <- res$fevd; dimnames(a) <- list(vn, vn, dates)
  .qb_dyncon_assemble(list(mean = a), by, variables, c(mean = NA_real_))
}

.qb_dyncon_rolling <- function(x, horizon, by, variables, tau, window, step, draws, burnin, cores, seed, verbose){
  if(!is.null(x$args$Ex)) stop("Rolling connectedness with truly exogenous variables (Ex) is not supported yet.")
  tau <- if(is.null(tau)) x$tau else .qb_check_tau(tau)
  if(any(!tau %in% x$tau)) stop("'tau' must be among the quantile levels of the model.")
  Traw <- nrow(x$xglobal); lags <- x$args$lags; pmax <- max(lags)
  if(is.null(window)) window <- max(40L, floor(Traw / 2))
  if(!.is_integer_count(window, 1) || window > Traw) stop("'window' must be a whole number no larger than the sample (", Traw, ").")
  if(!.is_integer_count(step, 1)) stop("'step' must be a positive whole number.")
  if(!.is_integer_count(burnin, 0)) stop("'burnin' must be a non-negative whole number.")
  cN <- names(x$gW)
  k_max <- max(vapply(seq_along(cN), function(cc)
    ncol(.qb_country_design(cc, cN, x$xglobal[seq_len(min(Traw, window)), , drop = FALSE], x$gW, NULL, lags, x$args$trend)$X) +
      sum(substr(colnames(x$xglobal), 1, nchar(cN[cc]) + 1) == paste0(cN[cc], ".")), numeric(1)))
  if(window - pmax < k_max + 10)
    stop("'window' is too short: each window needs more observations (", window - pmax,
         ") than regressors plus 10 (", k_max + 10, ").")
  ends <- seq(window, Traw, by = step)
  dates <- .qb_dates(x)
  ctrl <- x$args$control
  applyfun <- .qb_applyfun(cores)
  streams <- .qb_streams(length(ends) * length(cN) * length(tau), seed)
  old_seed <- if(exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if(is.null(old_seed)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  fe <- stats::setNames(lapply(tau, function(tt) list()), .qb_tau_names(tau))
  for(w in seq_along(ends)){
    rows <- (ends[w] - window + 1):ends[w]
    xs <- x$xglobal[rows, , drop = FALSE]
    designs <- lapply(seq_along(cN), function(cc) .qb_country_design(cc, cN, xs, x$gW, NULL, lags, x$args$trend))
    tasks <- expand.grid(tau = seq_along(tau), country = seq_along(cN))
    off <- (w - 1) * nrow(tasks)
    res <- applyfun(seq_len(nrow(tasks)), function(i){
      try(.qb_fit_task(designs[[tasks$country[i]]], tau[tasks$tau[i]], 1L, streams[off + i], draws, FALSE,
                       burnin, 1L, x$args$prior, ctrl,
                       if(is.null(x$args$inference)) "ald" else x$args$inference), silent = TRUE)
    })
    .qb_stop_on_errors(res, tasks, cN, tau)
    quant <- lapply(seq_along(cN), function(cc){
      o <- lapply(seq_along(tau), function(tt) res[[which(tasks$country == cc & tasks$tau == tt)]]$fit)
      names(o) <- .qb_tau_names(tau); o
    })
    names(quant) <- cN
    sub <- structure(list(mean = NULL, quantile = quant, tau = tau, xglobal = xs, gW = x$gW,
                          args = list(lags = lags, trend = x$args$trend, Ex = NULL, prior = x$args$prior)),
                     class = "qbgvar")
    sub <- qbgvar_global(sub, draws = draws, eigen = FALSE, cores = cores, verbose = FALSE)
    g <- gfevd(sub, n.ahead = horizon, mean = FALSE, cores = cores, verbose = FALSE, normalize = FALSE)
    for(nm in names(g$fevd)) fe[[nm]][[w]] <- g$fevd[[nm]][, , horizon]
    if(verbose) cat("Window", w, "of", length(ends), "(ending", dates[ends[w]], ") done.\n")
  }
  vn <- colnames(x$xglobal)
  arrs <- lapply(fe, function(l){
    a <- array(unlist(l), c(length(vn), length(vn), length(l)))
    dimnames(a) <- list(vn, vn, dates[ends]); a
  })
  .qb_dyncon_assemble(arrs, by, variables, stats::setNames(tau, names(arrs)))
}

# From arrays of (unnormalized) GFEVD at the chosen horizon, response x shock x date, to tables.
.qb_dyncon_assemble <- function(arrs, by, variables, taus){
  pairwise <- list(); rows <- list()
  for(nm in names(arrs)){
    a <- arrs[[nm]]; dts <- dimnames(a)[[3]]
    tabs <- lapply(seq_along(dts), function(t){
      th <- a[, , t]; th <- th / rowSums(th)
      .qb_spill_table(th, by, variables)
    })
    n <- ncol(tabs[[1]]) - 1; units <- colnames(tabs[[1]])[seq_len(n)]
    pw <- array(NA_real_, c(n, n, length(dts)), dimnames = list(receiver = units, transmitter = units, date = dts))
    for(t in seq_along(dts)){
      tab <- tabs[[t]]
      pw[, , t] <- tab[seq_len(n), seq_len(n)]
      rows[[length(rows) + 1]] <- data.frame(model = nm, tau = unname(taus[nm]), date = dts[t], unit = units,
                                             TO = tab["TO", seq_len(n)], FROM = tab[seq_len(n), "FROM"],
                                             NET = tab["NET", seq_len(n)], total = attr(tab, "total"),
                                             row.names = NULL, stringsAsFactors = FALSE)
    }
    pairwise[[nm]] <- pw
  }
  structure(list(summary = do.call(rbind, rows), pairwise = pairwise, by = by), class = "qbgvar.dyncon")
}

#' @method print qbgvar.dyncon
#' @export
print.qbgvar.dyncon <- function(x, ...){
  s <- x$summary
  cat("Dynamic connectedness by", x$by, "for models:", paste(unique(s$model), collapse = ", "), "\n")
  cat("Periods:", length(unique(s$date)), "(", s$date[1], "to", utils::tail(s$date, 1), ")\n")
  tot <- unique(s[, c("model", "date", "total")])
  st <- do.call(rbind, tapply(tot$total, tot$model, function(v) c(min = min(v), mean = mean(v), max = max(v)), simplify = FALSE))
  print(round(st, 2))
  invisible(x)
}

#' @method as.data.frame qbgvar.dyncon
#' @export
as.data.frame.qbgvar.dyncon <- function(x, ...) x$summary

#' @name net_pairwise
#' @title Net pairwise spillovers
#' @description Net pairwise spillovers from a static or dynamic connectedness result:
#' \eqn{NPS_{ij} = \tilde\theta_{ji} - \tilde\theta_{ij}}, positive when \eqn{i} transmits more to
#' \eqn{j} than it receives from \eqn{j}.
#' @param x A \code{qbgvar.dyncon} object, or a spillover table from \code{connectedness()$tables}.
#' @param model Model name (e.g. \code{"mean"} or \code{"q0.05"}) for dynamic results.
#' @param date Date for dynamic results (default: the last one).
#' @return A matrix transmitter x receiver of net pairwise spillovers (percent).
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.args = list(draws = 200, burnin = 200, SV = TRUE), verbose = FALSE)
#' dyn <- connectedness_dynamic(model, method = "sv", horizon = 8, by = "country", verbose = FALSE)
#' net_pairwise(dyn, model = "mean")
#' }
#' @export
net_pairwise <- function(x, model = NULL, date = NULL){
  if(inherits(x, "qbgvar.dyncon")){
    if(is.null(model)) model <- names(x$pairwise)[1]
    a <- x$pairwise[[model]]
    if(is.null(a)) stop("Unknown model '", model, "'.")
    if(is.null(date)) date <- utils::tail(dimnames(a)[[3]], 1)
    m <- a[, , as.character(date)]
  }else{
    n <- ncol(x) - 1; m <- x[seq_len(n), seq_len(n)]
  }
  out <- t(m) - m              # [i, j] = theta_ji - theta_ij: i to j minus j to i
  diag(out) <- 0
  dimnames(out) <- list(transmitter = rownames(m), receiver = colnames(m))
  out
}

#' @name plot.qbgvar.dyncon
#' @title Plot dynamic connectedness
#' @description Time series of total connectedness, or of TO, FROM or NET by unit, comparing the mean
#' model and the quantiles (ggplot2).
#' @param x A \code{qbgvar.dyncon} object.
#' @param type \code{"total"}, \code{"net"}, \code{"to"} or \code{"from"}.
#' @param units Units to show for \code{"net"}, \code{"to"} and \code{"from"} (default: all).
#' @param models Models to show (default: all).
#' @param ... Not used.
#' @return A \code{ggplot} object.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.args = list(draws = 200, burnin = 200, SV = TRUE), verbose = FALSE)
#' dyn <- connectedness_dynamic(model, method = "sv", horizon = 8, by = "country", verbose = FALSE)
#' if(requireNamespace("ggplot2", quietly = TRUE)) plot(dyn)
#' }
#' @export
plot.qbgvar.dyncon <- function(x, type = c("total", "net", "to", "from"), units = NULL, models = NULL, ...){
  if(!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is needed for this plot.")
  type <- match.arg(type)
  d <- x$summary
  if(!is.null(models)) d <- d[d$model %in% models, ]
  d$period <- .qb_date_num(d$date)
  d$model <- factor(d$model, levels = unique(d$model))
  pal <- .qb_model_palette(levels(d$model))
  if(type == "total"){
    d <- unique(d[, c("model", "period", "total")])
    p <- ggplot2::ggplot(d, ggplot2::aes(x = period, y = total, colour = model)) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::labs(x = NULL, y = "Total connectedness (%)", colour = NULL)
  }else{
    if(!is.null(units)) d <- d[d$unit %in% units, ]
    col <- toupper(type)
    d$value <- d[[col]]
    p <- ggplot2::ggplot(d, ggplot2::aes(x = period, y = value, colour = model)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
      ggplot2::geom_line(linewidth = 0.6) +
      ggplot2::facet_wrap(~unit) +
      ggplot2::labs(x = NULL, y = paste(col, "connectedness (%)"), colour = NULL)
  }
  p + ggplot2::scale_colour_manual(values = pal) + .qb_theme()
}

#' @name chord_connectedness
#' @title Chord diagram of net pairwise spillovers
#' @description Draws the net pairwise spillovers of one model and date as a chord diagram (package
#' \pkg{circlize}); each chord goes from the net transmitter to the net receiver and its width is the
#' net spillover.
#' @param x A \code{qbgvar.dyncon} object or a spillover table from \code{connectedness()$tables}.
#' @param model,date As in \code{\link{net_pairwise}}.
#' @param threshold Drop net spillovers below this value (percent) to keep the diagram readable.
#' @param ... Passed to \code{circlize::chordDiagram}.
#' @return Invisibly, the data frame of links (from, to, value).
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.args = list(draws = 200, burnin = 200, SV = TRUE), verbose = FALSE)
#' dyn <- connectedness_dynamic(model, method = "sv", horizon = 8, by = "country", verbose = FALSE)
#' if(requireNamespace("circlize", quietly = TRUE)) chord_connectedness(dyn, model = "mean")
#' }
#' @export
chord_connectedness <- function(x, model = NULL, date = NULL, threshold = 0, ...){
  if(!requireNamespace("circlize", quietly = TRUE)) stop("Package 'circlize' is needed for chord diagrams.")
  m <- net_pairwise(x, model, date)
  links <- which(m > threshold, arr.ind = TRUE)
  df <- data.frame(from = rownames(m)[links[, 1]], to = colnames(m)[links[, 2]], value = m[links], stringsAsFactors = FALSE)
  circlize::circos.clear()
  circlize::chordDiagram(df, directional = 1, direction.type = c("diffHeight", "arrows"),
                         link.arr.type = "big.arrow", ...)
  invisible(df)
}

.qb_date_num <- function(d){
  v <- suppressWarnings(as.numeric(d))
  if(!anyNA(v)) return(v)
  v <- suppressWarnings(as.Date(d))
  if(!anyNA(v)) return(v)
  match(d, unique(d))
}

# Mean in dark grey, quantiles on a blue (lower tail) to red (upper tail) scale.
.qb_model_palette <- function(models){
  q <- suppressWarnings(as.numeric(sub("^q", "", models)))
  cols <- rep("#333333", length(models))
  ramp <- grDevices::colorRampPalette(c("#2166AC", "#7FB8DA", "#BDBDBD", "#F4A582", "#B2182B"))
  ok <- !is.na(q)
  if(any(ok)) cols[ok] <- ramp(101)[round(100 * q[ok]) + 1]
  stats::setNames(cols, models)
}

.qb_theme <- function(){
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"))
}

utils::globalVariables(c("period", "total", "model", "value"))
