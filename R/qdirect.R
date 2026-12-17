#' @name qbgvar_direct
#' @title Direct Bayesian quantile projections
#' @description Forecasts the quantiles of selected variables \eqn{h} periods ahead with direct Bayesian
#' quantile regressions on the domestic and weakly exogenous (star) variables of the country model, on
#' expanding windows.
#' @details For a variable \eqn{y_{i,t}} of country \eqn{i} and horizon \eqn{h}, the \eqn{\tau}-quantile of
#' \eqn{y_{i,t+h}} is modelled as \eqn{z_{i,t}' \beta_{\tau,h}}, where \eqn{z_{i,t}} contains the domestic
#' variables of country \eqn{i} and its star variables at \eqn{t} and a constant. The coefficients are
#' estimated with the sampler and prior of \code{x} (\code{inference = "ald"} or \code{"gb"}, horseshoe or
#' Normal prior), one chain per country, horizon and quantile level, and the forecast uses the posterior mean.
#' The quantiles at each origin are sorted, which removes crossing (Chernozhukov, Fernandez-Val and
#' Galichon, 2010).
#'
#' Unlike \code{\link{qbgvar_oos}}, which iterates the global quantile system forward, the direct projection
#' needs no simulation and no stable global system; it does not deliver structural responses or joint
#' predictive distributions. Its output has the class of \code{\link{qbgvar_oos}}, so
#' \code{\link{evaluate_oos}} and \code{\link{qs_compare}} apply. With \code{start = end = nrow(x$xglobal)}
#' it gives the forecast from the last observation.
#' @param x A \code{qbgvar} object (its data, weights, prior, inference scheme and quantile grid are reused).
#' @param variables Variables to forecast.
#' @param horizons Forecast horizons.
#' @param start First forecast origin (row of the data). Default: 60\% of the sample.
#' @param end Last forecast origin (default: the last row with an observed one-step target).
#' @param refit.every Re-estimate the regressions every this many origins.
#' @param draws,burnin Posterior draws and burn-in for each regression.
#' @param tau Quantile levels (default: those of \code{x}).
#' @param cores Number of cores.
#' @param seed Seed.
#' @param verbose Print progress.
#' @return An object of class \code{qbgvar.oos} with \code{quantiles} (variable x horizon x origin x tau),
#' \code{realized} (variable x horizon x origin, \code{NA} beyond the sample), the dates and
#' \code{method = "direct"}.
#' @references
#' Chernozhukov, V., Fernandez-Val, I. and A. Galichon (2010) Quantile and probability curves without
#' crossing. \emph{Econometrica}, 78(3), 1093-1125.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' dp <- qbgvar_direct(model, variables = "US.y", horizons = c(1, 4), start = 55, refit.every = 5,
#'                     draws = 200, burnin = 200, verbose = FALSE)
#' evaluate_oos(dp, calibration = "none")
#' }
#' @export
qbgvar_direct <- function(x, variables, horizons = 1, start = NULL, end = NULL, refit.every = 1, draws = 1000,
                          burnin = 1000, tau = NULL, cores = NULL, seed = 1L, verbose = TRUE){
  if(!inherits(x, "qbgvar")) stop("'x' must be a 'qbgvar' object.")
  vn <- colnames(x$xglobal)
  if(missing(variables) || any(!variables %in% vn)) stop("'variables' must be variable names of the model.")
  if(!length(horizons) || any(!vapply(horizons, .is_integer_count, logical(1), 1)))
    stop("'horizons' must be positive whole numbers.")
  if(is.null(tau)) tau <- x$tau
  if(any(tau <= 0 | tau >= 1)) stop("'tau' must lie in (0, 1).")
  tau <- sort(tau)
  Traw <- nrow(x$xglobal); pmax <- max(x$args$lags)
  if(is.null(start)) start <- floor(0.6 * Traw)
  if(is.null(end)) end <- Traw - min(horizons)
  if(!.is_integer_count(start, pmax + 20 + max(horizons)) || !.is_integer_count(end, start) || end > Traw)
    stop("Need pmax + 20 + max(horizons) <= start <= end <= ", Traw, ".")
  if(!.is_integer_count(refit.every, 1)) stop("'refit.every' must be a positive whole number.")
  if(!.is_integer_count(draws, 1) || !.is_integer_count(burnin, 0)) stop("'draws' and 'burnin' must be whole numbers.")
  cores <- .normalize_cores(cores); if(is.null(cores)) cores <- 1L
  inference <- if(is.null(x$args$inference)) "ald" else x$args$inference
  cN <- names(x$gW)
  ctry <- match(sub("\\..*$", "", variables), cN)
  if(anyNA(ctry)) stop("Could not match every variable to a country of the model.")
  origins <- start:end
  refits <- origins[seq(1, length(origins), by = refit.every)]
  # regressors at t: domestic variables and contemporaneous star variables of the country, plus a constant
  regressors <- function(cc, rows){
    d <- .qb_country_design(cc, cN, x$xglobal[seq_len(max(rows)), , drop = FALSE], x$gW, NULL, c(1L, 1L), FALSE)
    star <- d$X[, grepl("\\*$", colnames(d$X)), drop = FALSE]
    Z <- cbind(d$Y, star)
    rbind(matrix(NA_real_, 1L, ncol(Z), dimnames = list(NULL, colnames(Z))), Z)[rows, , drop = FALSE]
  }
  tasks <- expand.grid(tau = seq_along(tau), horizon = seq_along(horizons), variable = seq_along(variables),
                       refit = seq_along(refits))
  streams <- .qb_streams(nrow(tasks), seed)
  applyfun <- .qb_applyfun(cores)
  old_seed <- if(exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if(is.null(old_seed)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  if(verbose) cat("Estimating", length(refits), "windows x", length(variables), "variables x", length(horizons),
                  "horizons x", length(tau), "quantiles...\n")
  res <- applyfun(seq_len(nrow(tasks)), function(i){
    R <- refits[tasks$refit[i]]; h <- horizons[tasks$horizon[i]]; v <- variables[tasks$variable[i]]
    rows <- 2:(R - h)                                     # regressors at t, target at t + h <= R
    Z <- regressors(ctry[tasks$variable[i]], rows)
    des <- list(Y = matrix(x$xglobal[rows + h, v], ncol = 1, dimnames = list(NULL, v)),
                X = cbind(Z, cons = 1), M = 1L)
    assign(".Random.seed", streams[[i]], envir = globalenv())
    fit <- try(.qb_country_tau(des, tau[tasks$tau[i]], as.integer(draws), as.integer(burnin), 1L, x$args$prior,
                               x$args$control, NULL, inference), silent = TRUE)
    if(inherits(fit, "try-error")) return(fit)
    list(fit = rowMeans(fit$beta[[1]]))
  })
  bad <- which(vapply(res, function(r) inherits(r, "try-error"), logical(1)))
  if(length(bad)) stop("Direct quantile regression failed for ", variables[tasks$variable[bad[1]]], ", h = ",
                       horizons[tasks$horizon[bad[1]]], ", tau = ", tau[tasks$tau[bad[1]]], ": ",
                       as.character(res[[bad[1]]]), call. = FALSE)
  dates <- .qb_dates(x)
  qarr <- array(NA_real_, c(length(variables), length(horizons), length(origins), length(tau)),
                dimnames = list(variable = variables, horizon = horizons, origin = dates[origins], tau = tau))
  real <- array(NA_real_, dim(qarr)[1:3], dimnames = dimnames(qarr)[1:3])
  for(r in seq_along(refits)){
    nxt <- if(r < length(refits)) refits[r + 1] else Inf
    os <- origins[origins >= refits[r] & origins < nxt]
    for(vv in seq_along(variables)){
      Zo <- cbind(regressors(ctry[vv], os), cons = 1)
      for(j in seq_along(horizons)) for(k in seq_along(tau)){
        b <- res[[which(tasks$refit == r & tasks$variable == vv & tasks$horizon == j & tasks$tau == k)]]$fit
        qarr[vv, j, match(os, origins), k] <- Zo %*% b
      }
    }
  }
  for(vv in seq_along(variables)) for(j in seq_along(horizons)){
    tgt <- origins + horizons[j]
    real[vv, j, tgt <= Traw] <- x$xglobal[tgt[tgt <= Traw], variables[vv]]
    for(o in seq_along(origins)) qarr[vv, j, o, ] <- sort(qarr[vv, j, o, ], na.last = TRUE)
  }
  if(verbose) cat("Done.\n")
  structure(list(quantiles = qarr, realized = real, tau = tau, horizons = horizons, variables = variables,
                 origins = origins, origin_dates = dates[origins], refit.every = refit.every, method = "direct"),
            class = "qbgvar.oos")
}
