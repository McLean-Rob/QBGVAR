#' @name qbgvar_oos
#' @title Recursive out-of-sample quantile forecasts
#' @description Re-estimates the quantile country models on expanding windows and forecasts selected
#' variables from each origin with the global quantile system, so that the forecasts at each origin use
#' only data available at that origin.
#' @details At each refit origin the country quantile models are estimated on the data up to the origin
#' with the prior and settings of \code{x} (one chain, \code{draws} and \code{burnin} fixed), stacked and
#' simulated as in \code{\link{qforecast}}. With \code{refit.every = k} the models are re-estimated every
#' \code{k} origins and the latest fit is used in between (the forecasts still start from the data at
#' each origin). The estimation of all refit origins runs in parallel over origins, countries and
#' quantiles.
#' @param x A \code{qbgvar} object (its data, weights, lags, prior and quantile grid are reused).
#' @param variables Variables to forecast.
#' @param horizons Forecast horizons.
#' @param start First forecast origin (row of the data). Default: 60\% of the sample.
#' @param end Last forecast origin (default: the last row with an observed one-step target).
#' @param refit.every Re-estimate the models every this many origins.
#' @param draws,burnin Posterior draws and burn-in for each re-estimation.
#' @param paths Simulated paths per draw.
#' @param cores Number of cores.
#' @param seed Seed.
#' @param verbose Print progress.
#' @return An object of class \code{qbgvar.oos}: \code{quantiles} (variable x horizon x origin x tau, at
#' the quantile levels of the model), \code{realized} (variable x horizon x origin), and the dates.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' oos <- qbgvar_oos(model, variables = "US.y", start = 55, refit.every = 5, draws = 100, burnin = 100,
#'                   verbose = FALSE)
#' oos
#' }
#' @export
qbgvar_oos <- function(x, variables, horizons = 1, start = NULL, end = NULL, refit.every = 1, draws = 300,
                       burnin = 300, paths = 20, cores = NULL, seed = 1L, verbose = TRUE){
  if(!inherits(x, "qbgvar")) stop("'x' must be a 'qbgvar' object.")
  if(!is.null(x$args$Ex)) stop("Out-of-sample evaluation with truly exogenous variables (Ex) is not supported yet.")
  vn <- colnames(x$xglobal)
  if(missing(variables) || any(!variables %in% vn)) stop("'variables' must be variable names of the model.")
  Traw <- nrow(x$xglobal); lags <- x$args$lags; pmax <- max(lags)
  if(is.null(start)) start <- floor(0.6 * Traw)
  if(is.null(end)) end <- Traw - min(horizons)
  if(!.is_integer_count(start, pmax + 20) || !.is_integer_count(end, start) || end > Traw)
    stop("Need pmax + 20 <= start <= end <= ", Traw, ".")
  if(!.is_integer_count(refit.every, 1)) stop("'refit.every' must be a positive whole number.")
  cores <- .normalize_cores(cores); if(is.null(cores)) cores <- 1L
  origins <- start:end
  refits <- origins[seq(1, length(origins), by = refit.every)]
  cN <- names(x$gW); tau <- x$tau
  tasks <- expand.grid(tau = seq_along(tau), country = seq_along(cN), refit = seq_along(refits))
  streams <- .qb_streams(nrow(tasks), seed)
  applyfun <- .qb_applyfun(cores)
  old_seed <- if(exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if(is.null(old_seed)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  if(verbose) cat("Estimating", length(refits), "windows x", length(cN), "countries x", length(tau), "quantiles...\n")
  res <- applyfun(seq_len(nrow(tasks)), function(i){
    xs <- x$xglobal[seq_len(refits[tasks$refit[i]]), , drop = FALSE]
    d <- .qb_country_design(tasks$country[i], cN, xs, x$gW, NULL, lags, x$args$trend)
    out <- try(.qb_fit_task(d, tau[tasks$tau[i]], 1L, streams[i], draws, FALSE, burnin, 1L, x$args$prior,
                            x$args$control, if(is.null(x$args$inference)) "ald" else x$args$inference),
                     silent = TRUE)
    if(inherits(out, "try-error")) out else list(fit = out$fit)
  })
  .qb_stop_on_errors(res, tasks, cN, tau)
  dates <- .qb_dates(x)
  qarr <- array(NA_real_, c(length(variables), length(horizons), length(origins), length(tau)),
                dimnames = list(variable = variables, horizon = horizons, origin = dates[origins], tau = tau))
  real <- array(NA_real_, dim(qarr)[1:3], dimnames = dimnames(qarr)[1:3])
  for(r in seq_along(refits)){
    quant <- lapply(seq_along(cN), function(cc){
      o <- lapply(seq_along(tau), function(tt) res[[which(tasks$country == cc & tasks$tau == tt & tasks$refit == r)]]$fit)
      names(o) <- .qb_tau_names(tau); o
    })
    names(quant) <- cN
    nxt <- if(r < length(refits)) refits[r + 1] else Inf
    os <- origins[origins >= refits[r] & origins < nxt]
    sub <- structure(list(mean = NULL, quantile = quant, tau = tau, xglobal = x$xglobal, gW = x$gW,
                          args = list(lags = lags, trend = x$args$trend, Ex = NULL, dates = dates)), class = "qbgvar")
    fc <- qforecast(sub, variables, horizons = horizons, origins = os, draws = draws, paths = paths,
                    probs = tau, seed = seed + r, cores = cores, verbose = FALSE)
    qarr[, , match(dates[os], dimnames(qarr)$origin), ] <- fc$quantiles
    real[, , match(dates[os], dimnames(real)$origin)] <- fc$realized
    if(verbose) cat("Window", r, "of", length(refits), "done.\n")
  }
  structure(list(quantiles = qarr, realized = real, tau = tau, horizons = horizons, variables = variables,
                 origins = origins, origin_dates = dates[origins], refit.every = refit.every),
            class = "qbgvar.oos")
}

#' @method print qbgvar.oos
#' @export
print.qbgvar.oos <- function(x, ...){
  cat("Out-of-sample quantile forecasts for", paste(x$variables, collapse = ", "), "\n")
  cat("Origins:", length(x$origins), "(", x$origin_dates[1], "to", utils::tail(x$origin_dates, 1), ")  Horizons:",
      paste(x$horizons, collapse = ", "), "  Quantiles:", length(x$tau), " Refit every", x$refit.every, "\n")
  invisible(x)
}

#' @name quantile_backtest
#' @title Backtests for quantile forecasts
#' @description Coverage and calibration tests for a sequence of forecasts of the \eqn{\tau}-quantile.
#' @details
#' \itemize{
#' \item Kupiec (1995) unconditional coverage: likelihood ratio of the hit rate against \eqn{\tau}.
#' \item Christoffersen (1998) independence and conditional coverage: first-order Markov test on hits.
#' \item Dynamic quantile test of Engle and Manganelli (2004): regression of \eqn{1\{y_t \le q_t\} - \tau} on a
#' constant, \code{lags} lagged hits and the forecast.
#' \item Gaglianone, Lima, Linton and Smith (2011) quantile Mincer-Zarnowitz test: quantile regression of
#' \eqn{y_t} on \eqn{(1, q_t)} at \eqn{\tau} and Wald test of intercept 0 and slope 1 (needs \pkg{quantreg}).
#' \item Quantile score (tick loss) \eqn{\rho_\tau(y_t - q_t)}.
#' }
#' For multi-step forecasts hits are serially correlated by construction, so the independence and DQ tests
#' are informative mainly for one-step forecasts.
#' @param y Realized values.
#' @param q Forecasts of the \eqn{\tau}-quantile.
#' @param tau Quantile level.
#' @param lags Lagged hits in the DQ test.
#' @return A one-row data frame with the hit rate, test statistics and p-values and the mean quantile score.
#' @references
#' Kupiec, P. (1995) Techniques for verifying the accuracy of risk measurement models. \emph{Journal of
#' Derivatives}, 3(2), 73-84.
#'
#' Christoffersen, P. (1998) Evaluating interval forecasts. \emph{International Economic Review}, 39(4), 841-862.
#'
#' Engle, R. and S. Manganelli (2004) CAViaR: Conditional autoregressive value at risk by regression quantiles.
#' \emph{Journal of Business & Economic Statistics}, 22(4), 367-381.
#'
#' Gaglianone, W., Lima, L., Linton, O. and D. Smith (2011) Evaluating value-at-risk models via quantile
#' regression. \emph{Journal of Business & Economic Statistics}, 29(1), 150-160.
#' @examples
#' set.seed(1)
#' y <- rnorm(200)
#' q <- rep(qnorm(0.05), 200)          # correct 5% quantile forecasts
#' quantile_backtest(y, q, tau = 0.05)
#' @export
quantile_backtest <- function(y, q, tau, lags = 4){
  ok <- is.finite(y) & is.finite(q); y <- y[ok]; q <- q[ok]
  n <- length(y)
  if(n < 20) stop("Too few observations (", n, ") for the backtests.")
  hit <- as.numeric(y <= q); x <- sum(hit); ph <- x / n
  ll <- function(p, k, m) (if(k > 0) k * log(p) else 0) + (if(m - k > 0) (m - k) * log(1 - p) else 0)
  lr_uc <- -2 * (ll(tau, x, n) - ll(min(max(ph, 1e-12), 1 - 1e-12), x, n))
  # Christoffersen: transitions
  h0 <- hit[-n]; h1 <- hit[-1]
  n00 <- sum(h0 == 0 & h1 == 0); n01 <- sum(h0 == 0 & h1 == 1); n10 <- sum(h0 == 1 & h1 == 0); n11 <- sum(h0 == 1 & h1 == 1)
  p01 <- if(n00 + n01 > 0) n01 / (n00 + n01) else 0; p11 <- if(n10 + n11 > 0) n11 / (n10 + n11) else 0
  p1 <- (n01 + n11) / (n - 1)
  l_ind <- ll(min(max(p01, 1e-12), 1 - 1e-12), n01, n00 + n01) + ll(min(max(p11, 1e-12), 1 - 1e-12), n11, n10 + n11)
  lr_ind <- -2 * (ll(min(max(p1, 1e-12), 1 - 1e-12), n01 + n11, n - 1) - l_ind)
  lr_cc <- lr_uc + lr_ind
  # DQ
  Hs <- hit - tau
  X <- cbind(1, sapply(seq_len(lags), function(l) c(rep(0, l), Hs[seq_len(n - l)])), q)[-seq_len(lags), , drop = FALSE]
  Y <- Hs[-seq_len(lags)]
  # Wald form of the DQ statistic, Y'X(X'X)^-X'Y / (tau(1-tau)), with a rank-revealing QR so that a
  # forecast collinear with the constant (a constant quantile) does not make it undefined
  qx <- qr(X)
  dq <- sum(qr.fitted(qx, Y)^2) / (tau * (1 - tau)); dq_df <- qx$rank
  # Gaglianone et al.
  gag <- NA_real_
  if(requireNamespace("quantreg", quietly = TRUE)){
    fit <- tryCatch(suppressWarnings(quantreg::rq(y ~ q, tau = tau)), error = function(e) NULL)
    if(!is.null(fit)){
      V <- tryCatch(suppressWarnings(summary(fit, se = "nid", covariance = TRUE)$cov), error = function(e) NULL)
      if(!is.null(V)){
        dlt <- stats::coef(fit) - c(0, 1)
        gag <- tryCatch(as.numeric(t(dlt) %*% solve(V, dlt)), error = function(e) NA_real_)
      }
    }
  }
  qs <- mean((y - q) * (tau - (y < q)))
  data.frame(tau = tau, n = n, hit_rate = ph, kupiec = lr_uc, kupiec_p = stats::pchisq(lr_uc, 1, lower.tail = FALSE),
             christoffersen_ind = lr_ind, ind_p = stats::pchisq(lr_ind, 1, lower.tail = FALSE),
             christoffersen_cc = lr_cc, cc_p = stats::pchisq(lr_cc, 2, lower.tail = FALSE),
             dq = dq, dq_p = stats::pchisq(dq, dq_df, lower.tail = FALSE),
             gaglianone = gag, gaglianone_p = stats::pchisq(gag, 2, lower.tail = FALSE), quantile_score = qs)
}

#' @name qs_compare
#' @title Compare quantile forecasts by quantile score
#' @description Ratio of mean quantile scores of two forecasts of the same quantile and a Diebold-Mariano
#' test on the loss differential (Newey-West variance with \code{h - 1} lags and the Harvey, Leybourne and
#' Newbold small-sample correction).
#' @param y Realized values.
#' @param q1 Forecasts of the model being evaluated.
#' @param q2 Forecasts of the benchmark.
#' @param tau Quantile level.
#' @param h Forecast horizon.
#' @return A one-row data frame with the ratio (below 1: \code{q1} is better), the DM statistic and its
#' two-sided p-value.
#' @examples
#' set.seed(1)
#' y <- rnorm(200)
#' q <- rep(qnorm(0.05), 200)          # correct 5% quantile forecasts
#' qs_compare(y, q, q - 0.5, tau = 0.05)
#' @export
qs_compare <- function(y, q1, q2, tau, h = 1){
  ok <- is.finite(y) & is.finite(q1) & is.finite(q2); y <- y[ok]; q1 <- q1[ok]; q2 <- q2[ok]
  l1 <- (y - q1) * (tau - (y < q1)); l2 <- (y - q2) * (tau - (y < q2))
  d <- l1 - l2; n <- length(d)
  if(n < 10) stop("Too few observations for the comparison.")
  dc <- d - mean(d)
  v <- sum(dc^2) / n
  if(h > 1) for(l in seq_len(h - 1)) v <- v + 2 * (1 - l / h) * sum(dc[-seq_len(l)] * dc[seq_len(n - l)]) / n
  dm <- mean(d) / sqrt(v / n)
  dm <- dm * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)
  data.frame(tau = tau, n = n, ratio = mean(l1) / mean(l2), dm = dm, p.value = 2 * stats::pt(-abs(dm), n - 1))
}

#' @name conformal_quantiles
#' @title Conformal calibration of quantile forecasts
#' @description Adjusts a sequence of forecasts of the \eqn{\tau}-quantile with the conformity scores
#' \eqn{s_t = y_t - q_t} of past forecasts, so that their coverage is closer to \eqn{\tau}.
#' @details At each forecast \eqn{t} only scores observed by then are used (those of forecasts made at
#' least \code{h} periods before, for \code{h}-step forecasts).
#' \itemize{
#' \item \code{"split"}: \eqn{\tilde q_t = q_t + \hat Q_\tau(s)}, the empirical \eqn{\tau}-quantile of the
#' past scores with the finite-sample correction \eqn{\lceil (n+1)\tau \rceil / n} (\eqn{\lfloor (n+1)\tau \rfloor}
#' below the median), over an expanding window or the last \code{window} scores. This is conformalized
#' quantile regression (Romano, Patterson and Candes, 2019) applied to one quantile with time-ordered
#' calibration data.
#' \item \code{"aci"}: adaptive conformal inference (Gibbs and Candes, 2021): the level used for the score
#' quantile is updated after every realized hit, \eqn{\tau_{t+1} = \tau_t + \gamma(\tau - 1\{y_t \le \tilde q_t\})},
#' which keeps long-run coverage at \eqn{\tau} even under distribution shift.
#' }
#' The first \code{min.cal} forecasts are left uncalibrated. When the ACI level leaves (0, 1), the
#' adjustment is set beyond the smallest (largest) past score by their range.
#' @param y Realized values (with \code{NA} for unobserved targets).
#' @param q Forecasts of the \eqn{\tau}-quantile.
#' @param tau Quantile level.
#' @param method \code{"split"} or \code{"aci"}.
#' @param h Forecast horizon (delay with which scores become available).
#' @param window Number of most recent scores (default: all past scores).
#' @param gamma Step size of ACI.
#' @param min.cal Minimum number of scores before calibrating.
#' @return The calibrated forecasts.
#' @references
#' Romano, Y., Patterson, E. and E. Candes (2019) Conformalized quantile regression. \emph{Advances in Neural
#' Information Processing Systems}, 32.
#'
#' Gibbs, I. and E. Candes (2021) Adaptive conformal inference under distribution shift. \emph{Advances in
#' Neural Information Processing Systems}, 34.
#' @examples
#' set.seed(1)
#' y <- rnorm(200)
#' q <- rep(qnorm(0.05), 200)          # correct 5% quantile forecasts
#' q_bad <- q + 0.5                     # too high: covers too often
#' q_aci <- conformal_quantiles(y, q_bad, tau = 0.05, method = "aci")
#' c(raw = mean(y < q_bad), aci = mean(y < q_aci, na.rm = TRUE))
#' @export
conformal_quantiles <- function(y, q, tau, method = c("split", "aci"), h = 1, window = NULL, gamma = 0.005,
                                min.cal = 10){
  method <- match.arg(method)
  n <- length(q); if(length(y) != n) stop("'y' and 'q' must have the same length.")
  out <- q; level <- tau
  sq <- function(s, lev){
    m <- length(s); lev <- min(max(lev, 0), 1)
    k <- if(lev >= 0.5) ceiling((m + 1) * lev) else floor((m + 1) * lev)
    # levels outside (0, 1), which ACI can reach, give a bound beyond every past score (the "infinite"
    # interval of Gibbs and Candes) rather than an uncalibrated forecast
    r <- diff(range(s)) + 1e-8
    if(k < 1) return(min(s) - r); if(k > m) return(max(s) + r)
    sort(s)[k]
  }
  for(t in seq_len(n)){
    av <- seq_len(max(0, t - h))
    av <- av[is.finite(y[av]) & is.finite(q[av])]
    if(!is.null(window)) av <- utils::tail(av, window)
    if(method == "aci" && t - h >= 1 && is.finite(y[t - h]) && is.finite(out[t - h]))
      level <- level + gamma * (tau - as.numeric(y[t - h] <= out[t - h]))
    if(length(av) < min.cal || !is.finite(q[t])) next
    adj <- sq(y[av] - q[av], if(method == "aci") level else tau)
    if(is.finite(adj)) out[t] <- q[t] + adj
  }
  out
}

#' @name evaluate_oos
#' @title Backtests of out-of-sample quantile forecasts, raw and conformally calibrated
#' @description Runs \code{\link{quantile_backtest}} for every variable, horizon and quantile of a
#' \code{qbgvar.oos} object, for the raw forecasts and for their conformal calibrations.
#' @param x A \code{qbgvar.oos} object.
#' @param tau Quantile levels to evaluate (default: 0.05, 0.10, 0.50, 0.90, 0.95 when available).
#' @param calibration Any of \code{"none"}, \code{"split"} and \code{"aci"}.
#' @param ... Passed to \code{\link{conformal_quantiles}}.
#' @return A data frame with one row per variable, horizon, quantile and calibration.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' oos <- qbgvar_oos(model, variables = "US.y", start = 55, refit.every = 5, draws = 100, burnin = 100,
#'                   verbose = FALSE)
#' evaluate_oos(oos, tau = c(0.25, 0.75), calibration = c("none", "aci"))
#' }
#' @export
evaluate_oos <- function(x, tau = NULL, calibration = c("none", "split", "aci"), ...){
  if(!inherits(x, "qbgvar.oos")) stop("'x' must be a 'qbgvar.oos' object.")
  if(is.null(tau)) tau <- intersect(c(0.05, 0.1, 0.5, 0.9, 0.95), x$tau)
  if(!length(tau) || any(!tau %in% x$tau)) stop("'tau' must be among the quantile levels of the model.")
  calibration <- match.arg(calibration, c("none", "split", "aci"), several.ok = TRUE)
  rows <- list()
  for(v in x$variables) for(j in seq_along(x$horizons)) for(tt in tau){
    y <- x$realized[v, j, ]; q <- x$quantiles[v, j, , match(tt, x$tau)]
    for(cal in calibration){
      qc <- if(cal == "none") q else conformal_quantiles(y, q, tt, method = cal, h = x$horizons[j], ...)
      bt <- tryCatch(quantile_backtest(y, qc, tt), error = function(e) NULL)
      if(!is.null(bt)) rows[[length(rows) + 1]] <- cbind(variable = v, horizon = x$horizons[j], calibration = cal, bt,
                                                          stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out
}
