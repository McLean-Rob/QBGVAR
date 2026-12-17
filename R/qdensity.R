#' @name qforecast
#' @title Predictive distributions from every date (Growth-at-Risk style)
#' @description Simulates the predictive distribution of selected variables from each origin in the
#' sample with the quantile BGVAR, as in \code{\link{qsimulate}} without a scenario, and summarizes it by
#' its quantiles. These are the conditional quantiles that Adrian, Boyarchenko and Giannone (2019)
#' obtain from quantile regressions, here coming from the whole global system, so they account for
#' spillovers and for the propagation over the horizon.
#' @details Horizon \eqn{h = 1} is the period after the origin. Each origin uses \code{draws} posterior
#' draws and \code{paths} paths per draw, with the same tail treatment as \code{qsimulate}. When the mean
#' model is available, the Gaussian predictive distribution of the mean BGVAR (mixture over posterior draws,
#' time-median covariance) is computed for the same origins and horizons for comparison.
#' @param x A \code{qbgvar} object.
#' @param variables Variables to forecast (e.g. \code{c("US.y", "EA.y")}).
#' @param horizons Forecast horizons (1 = one period ahead).
#' @param origins Rows of the data used as forecast origins (default: all from \code{max(lags)}).
#' @param draws,paths Posterior draws and paths per draw for each origin.
#' @param probs Quantile levels stored for every origin and horizon.
#' @param tails Treatment of quantile levels outside the grid (see \code{\link{qsimulate}}).
#' @param seed Seed.
#' @param cores Number of threads.
#' @param verbose Print progress.
#' @return An object of class \code{qbgvar.forecast} with \code{quantiles} (variable x horizon x origin x
#' prob), \code{mean} (variable x horizon x origin), \code{pit} (share of simulated paths at or below the
#' realized value, \code{NA} when it is not observed), \code{realized}, \code{gaussian} (mean and standard
#' deviation of the mean model's predictive distribution, if available) and the dates of origins and
#' targets.
#' @references Adrian, T., Boyarchenko, N. and D. Giannone (2019) Vulnerable growth. \emph{American
#' Economic Review}, 109(4), 1263-1289.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' fc <- qforecast(model, variables = "US.y", horizons = 1:2, origins = 60:74, draws = 20,
#'                 paths = 20, verbose = FALSE)
#' fc
#' }
#' @export
qforecast <- function(x, variables, horizons = 1:4, origins = NULL, draws = 50, paths = 40,
                      probs = seq(0.01, 0.99, by = 0.01), tails = c("exponential", "clamp"), seed = 1L,
                      cores = NULL, verbose = TRUE){
  if(!inherits(x, "qbgvar")) stop("'x' must be a 'qbgvar' object.")
  if(!is.null(x$args$Ex)) stop("Forecasting with truly exogenous variables (Ex) is not supported yet.")
  tails <- match.arg(tails)
  grid <- x$tau
  if(length(grid) < 2) stop("Forecasting needs at least two estimated quantile levels.")
  vn <- colnames(x$xglobal); K <- length(vn)
  if(missing(variables) || any(!variables %in% vn)) stop("'variables' must be variable names of the model.")
  if(!is.numeric(horizons) || any(horizons < 1) || any(horizons != floor(horizons))) stop("'horizons' must be positive whole numbers.")
  .validate_quantiles(probs)
  cores <- .normalize_cores(cores); if(is.null(cores)) cores <- 1L
  lags <- x$args$lags; pmax <- max(lags); Traw <- nrow(x$xglobal)
  if(is.null(origins)) origins <- pmax:Traw
  if(any(origins < pmax | origins > Traw | origins != floor(origins))) stop("'origins' must be rows between ", pmax, " and ", Traw, ".")
  cN <- names(x$quantile); tn <- .qb_tau_names(grid)
  avail <- min(unlist(lapply(x$quantile, function(q) vapply(q, function(qq) length(qq$sigma[[1]]), numeric(1)))))
  S <- min(draws, avail)
  countries <- lapply(seq_along(cN), function(cc){
    d <- .qb_country_design(cc, cN, x$xglobal, x$gW, NULL, lags, x$args$trend)
    .qb_sim_block(d, x$quantile[[cc]][tn], x$gW[[cc]], vn, S)
  })
  old_seed <- if(exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if(is.null(old_seed)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old_seed, envir = globalenv()))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")   # independent of the caller's RNG kind
  seeds <- matrix(floor(stats::runif(S * length(origins)) * 2^52), S, length(origins))
  H <- max(horizons); nv <- length(variables); no <- length(origins)
  resp <- as.integer(match(variables, vn) - 1)
  dates <- .qb_dates(x)
  qarr <- array(NA_real_, c(nv, length(horizons), no, length(probs)),
                dimnames = list(variable = variables, horizon = horizons, origin = dates[origins], prob = probs))
  marr <- pit <- real <- array(NA_real_, c(nv, length(horizons), no), dimnames = dimnames(qarr)[1:3])
  for(o in seq_len(no)){
    start <- origins[o]
    init <- matrix(as.numeric(t(x$xglobal[start - seq_len(pmax) + 1, , drop = FALSE])), K, pmax)
    out <- qsim_cpp(countries, grid, init, as.integer(pmax), as.integer(H), as.integer(paths), as.integer(S),
                    as.numeric(start - pmax + 1), 0L, numeric(0), 0L, integer(0), resp, seeds[, o],
                    as.integer(cores), tails == "exponential")
    sims <- array(out, c(nv, H, S * paths))
    for(i in seq_len(nv)) for(j in seq_along(horizons)){
      v <- sims[i, horizons[j], ]
      v <- v[is.finite(v)]
      if(!length(v)) next
      qarr[i, j, o, ] <- stats::quantile(v, probs, names = FALSE)
      marr[i, j, o] <- mean(v)
      tgt <- start + horizons[j]
      if(tgt <= Traw){
        real[i, j, o] <- x$xglobal[tgt, variables[i]]
        pit[i, j, o] <- mean(v <= real[i, j, o])
      }
    }
    if(verbose && (o %% 20 == 0 || o == no)) cat("Origin", o, "of", no, "\n")
  }
  gauss <- if(!is.null(x$mean)) .qb_mean_forecast(x$mean, variables, horizons, origins, min(draws, 100)) else NULL
  target <- lapply(horizons, function(h) ifelse(origins + h <= Traw, dates[pmin(origins + h, Traw)], NA_character_))
  names(target) <- horizons
  structure(list(quantiles = qarr, mean = marr, pit = pit, realized = real, gaussian = gauss,
                 probs = probs, horizons = horizons, origins = origins, origin_dates = dates[origins],
                 target_dates = target, variables = variables, draws = S, paths = paths,
                 data = x$xglobal[, variables, drop = FALSE]),
            class = "qbgvar.forecast")
}

# Gaussian predictive distribution of the mean BGVAR: mixture over posterior draws of the reduced form,
# with the time-median covariance used by BGVAR's impulse responses.
.qb_mean_forecast <- function(m, variables, horizons, origins, draws){
  sr <- m$stacked.results
  vn <- colnames(m$xglobal); K <- length(vn); p <- max(m$args$lags)
  S <- dim(sr$A_large)[3]; pick <- unique(round(seq(1, S, length.out = min(draws, S))))
  idx <- match(variables, vn); H <- max(horizons)
  trend <- isTRUE(m$args$trend)
  mu <- array(0, c(length(variables), length(horizons), length(origins)))
  m2 <- v <- mu
  for(s in pick){
    A <- sr$A_large[, , s]; Ginv <- sr$Ginv_large[, , s]; Sg <- sr$S_large[, , s]
    Om <- Ginv %*% Sg %*% t(Ginv)
    Fl <- lapply(seq_len(p), function(l) A[, (l - 1) * K + seq_len(K)])
    cst <- A[, K * p + 1]; ctr <- if(trend) A[, K * p + 2] else 0
    # MA coefficients for the variance
    Phi <- vector("list", H); Phi[[1]] <- diag(K)
    if(H > 1) for(h in 2:H){
      acc <- matrix(0, K, K)
      for(l in seq_len(min(p, h - 1))) acc <- acc + Fl[[l]] %*% Phi[[h - l]]
      Phi[[h]] <- acc
    }
    Vh <- matrix(0, length(variables), H); accV <- matrix(0, K, K)
    for(h in seq_len(H)){ accV <- accV + Phi[[h]] %*% Om %*% t(Phi[[h]]); Vh[, h] <- diag(accV)[idx] }
    for(o in seq_along(origins)){
      st <- lapply(seq_len(p), function(l) as.numeric(m$xglobal[origins[o] - l + 1, ]))
      path <- matrix(NA_real_, K, H)
      for(h in seq_len(H)){
        y <- cst + ctr * (origins[o] - p + h)
        for(l in seq_len(p)) y <- y + Fl[[l]] %*% st[[l]]
        path[, h] <- y
        st <- c(list(as.numeric(y)), st)[seq_len(p)]
      }
      mu[, , o] <- mu[, , o] + path[idx, horizons, drop = FALSE]
      m2[, , o] <- m2[, , o] + path[idx, horizons, drop = FALSE]^2
      v[, , o] <- v[, , o] + Vh[, horizons, drop = FALSE]
    }
  }
  n <- length(pick)
  mean <- mu / n
  sd <- sqrt(pmax(v / n + m2 / n - mean^2, 0))
  dn <- list(variable = variables, horizon = horizons, origin = NULL)
  dimnames(mean) <- dimnames(sd) <- dn
  list(mean = mean, sd = sd)
}

#' @method print qbgvar.forecast
#' @export
print.qbgvar.forecast <- function(x, ...){
  cat("Quantile BGVAR predictive distributions for", paste(x$variables, collapse = ", "), "\n")
  cat("Origins:", length(x$origins), "(", x$origin_dates[1], "to", utils::tail(x$origin_dates, 1), ")  Horizons:",
      paste(x$horizons, collapse = ", "), "  Paths per origin:", x$draws * x$paths, "\n")
  invisible(x)
}

#' @name density_fit
#' @title Skewed t densities, Growth-at-Risk, expected shortfall and longrise, and entropy
#' @description Fits the skewed t distribution of Azzalini and Capitanio (2003) to the predictive quantiles
#' of every origin and horizon, as Adrian, Boyarchenko and Giannone (2019), and computes their risk
#' measures.
#' @details For each variable, horizon and origin the four parameters (location, scale, shape and degrees
#' of freedom, bounded between 1 and 30) minimize the squared distance between the skewed t quantiles
#' and the predictive quantiles at \code{fit.probs} (by default 0.05, 0.25, 0.75 and 0.95, as in ABG).
#' The output adds:
#' \itemize{
#' \item \code{GaR}: the \code{es.level} quantile of the fitted density (Growth-at-Risk for output).
#' \item \code{ES}, \code{LR}: expected shortfall and expected longrise,
#' \eqn{\frac{1}{\pi}\int_0^{\pi} F^{-1}(\tau)d\tau} and \eqn{\frac{1}{\pi}\int_{1-\pi}^{1} F^{-1}(\tau)d\tau}.
#' \item \code{entropy_down}, \code{entropy_up}: relative entropy of the unconditional density \eqn{g}
#' with respect to the conditional density \eqn{f}, below and above the conditional median,
#' \eqn{-\int (\log g - \log f) f}. \eqn{g} is a skewed t fitted to the sample quantiles of the variable
#' \code{h} periods ahead.
#' \item \code{pit}: the fitted distribution function at the realized value (\code{NA} when not observed).
#' }
#' @param fc A \code{qbgvar.forecast} object.
#' @param fit.probs Quantile levels used in the fit.
#' @param es.level Tail probability for GaR, expected shortfall and longrise.
#' @return An object of class \code{qbgvar.density}: a data frame \code{fit} with one row per variable,
#' horizon and origin, and the unconditional fits in \code{unconditional}.
#' @references Azzalini, A. and A. Capitanio (2003) Distributions generated by perturbation of symmetry
#' with emphasis on a multivariate skew t-distribution. \emph{Journal of the Royal Statistical Society B},
#' 65(2), 367-389.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' fc <- qforecast(model, variables = "US.y", horizons = 1, origins = 50:74, draws = 20, paths = 20,
#'                 verbose = FALSE)
#' dens <- density_fit(fc)
#' head(as.data.frame(dens))
#' }
#' @export
density_fit <- function(fc, fit.probs = c(0.05, 0.25, 0.75, 0.95), es.level = 0.05){
  if(!inherits(fc, "qbgvar.forecast")) stop("'fc' must be a 'qbgvar.forecast' object.")
  .validate_quantiles(fit.probs)
  if(length(fit.probs) < 4) stop("'fit.probs' needs at least four quantile levels for four parameters.")
  if(!is.numeric(es.level) || es.level <= 0 || es.level >= 0.5) stop("'es.level' must be in (0, 0.5).")
  pi_ <- es.level
  tl <- (seq_len(50) - 0.5) / 50 * pi_; tu <- 1 - tl
  rows <- list(); unc <- list()
  for(i in seq_along(fc$variables)) for(j in seq_along(fc$horizons)){
    vname <- fc$variables[i]; h <- fc$horizons[j]
    y <- fc$data[, vname]; yh <- y[!is.na(y)]
    qu <- stats::quantile(yh, fit.probs, names = FALSE)
    gpar <- .qb_fit_skewt(qu, fit.probs)
    unc[[paste(vname, h)]] <- data.frame(variable = vname, horizon = h, location = gpar[1], scale = gpar[2],
                                         shape = gpar[3], df = gpar[4])
    prev <- NULL
    for(o in seq_along(fc$origins)){
      qv <- vapply(fit.probs, function(p) .qb_interp_q(fc$quantiles[i, j, o, ], fc$probs, p), numeric(1))
      if(anyNA(qv)) next
      par <- .qb_fit_skewt(qv, fit.probs, prev)
      prev <- par
      qt <- as.numeric(qskewt_cpp(c(pi_, 0.5, tl, tu), par[1], par[2], par[3], par[4]))
      med <- qt[2]
      ent <- .qb_entropy(par, gpar, med)
      rl <- fc$realized[i, j, o]
      rows[[length(rows) + 1]] <- data.frame(
        variable = vname, horizon = h, origin = fc$origin_dates[o], target = fc$target_dates[[j]][o],
        location = par[1], scale = par[2], shape = par[3], df = par[4],
        GaR = qt[1], median = med, ES = mean(qt[2 + seq_along(tl)]), LR = mean(qt[2 + length(tl) + seq_along(tu)]),
        entropy_down = ent[1], entropy_up = ent[2], realized = rl,
        pit = if(is.na(rl)) NA_real_ else as.numeric(pskewt_cpp(rl, par[1], par[2], par[3], par[4])),
        stringsAsFactors = FALSE)
    }
  }
  fit <- do.call(rbind, rows); rownames(fit) <- NULL
  structure(list(fit = fit, unconditional = do.call(rbind, unc), fit.probs = fit.probs, es.level = es.level,
                 forecast = fc), class = "qbgvar.density")
}

.qb_interp_q <- function(q, probs, p) if(all(is.na(q))) NA_real_ else stats::approx(probs, q, p, rule = 2)$y

# Fit by matching quantiles. Starting values: a symmetric t and both skew directions, plus the previous
# origin's solution when available (densities move smoothly over time); the best solution is kept.
.qb_fit_skewt <- function(q, probs, prev = NULL){
  iqr <- max(q[length(q)] - q[1], 1e-8)
  start <- c(stats::median(q), log(iqr / 3.3), 0, stats::qlogis((5 - 1) / 29))
  obj <- function(th){
    nu <- 1 + 29 * stats::plogis(th[4])
    qt <- qskewt_cpp(probs, th[1], exp(th[2]), th[3], nu, 401L)
    sum(((qt - q) / iqr)^2) + 1e-8 * th[3]^2
  }
  starts <- list(start, replace(start, 3, -1.5), replace(start, 3, 1.5))
  if(!is.null(prev)){
    pv <- c(prev[1], log(prev[2]), prev[3],
            stats::qlogis(min(max((prev[4] - 1) / 29, 1e-6), 1 - 1e-6)))
    starts <- c(list(pv), starts)
  }
  best <- NULL
  for(st in starts){
    r <- stats::optim(st, obj, control = list(maxit = 400, reltol = 1e-9))
    if(is.null(best) || r$value < best$value) best <- r
    if(best$value < 1e-6) break
  }
  th <- best$par
  c(th[1], exp(th[2]), th[3], 1 + 29 * stats::plogis(th[4]))
}

.qb_entropy <- function(f, g, med){
  lo <- as.numeric(qskewt_cpp(1e-4, f[1], f[2], f[3], f[4])); hi <- as.numeric(qskewt_cpp(1 - 1e-4, f[1], f[2], f[3], f[4]))
  integ <- function(a, b){
    z <- seq(a, b, length.out = 400)
    fz <- as.numeric(dskewt_cpp(z, f[1], f[2], f[3], f[4])); gz <- as.numeric(dskewt_cpp(z, g[1], g[2], g[3], g[4]))
    val <- ifelse(fz > 0, -(log(pmax(gz, 1e-300)) - log(fz)) * fz, 0)
    sum(diff(z) * (val[-1] + val[-length(val)]) / 2)
  }
  c(integ(lo, med), integ(med, hi))
}

#' @method print qbgvar.density
#' @export
print.qbgvar.density <- function(x, ...){
  cat("Skewed t densities for", length(unique(x$fit$variable)), "variable(s),", length(unique(x$fit$origin)),
      "origins, horizons", paste(unique(x$fit$horizon), collapse = ", "), "\n")
  cat("Columns:", paste(names(x$fit), collapse = ", "), "\n")
  invisible(x)
}

#' @method as.data.frame qbgvar.density
#' @export
as.data.frame.qbgvar.density <- function(x, ...) x$fit

#' @name pit_test
#' @title Uniformity tests for probability integral transforms
#' @description Kolmogorov-Smirnov and Cramer-von Mises tests that the PITs of predictive distributions are
#' uniform, in the form of Rossi and Sekhposyan (2019).
#' @details With \eqn{z_t} the PITs and \eqn{\xi(r) = P^{-1/2}\sum_t (1\{z_t \le r\} - r)}, the statistics are
#' \eqn{\sup_r |\xi(r)|} and \eqn{\int \xi(r)^2 dr}. For one-step forecasts the critical values are the
#' asymptotic ones of a Brownian bridge (KS 1.22, 1.34, 1.61 and CvM 0.35, 0.46, 0.74 at 10, 5 and 1
#' percent). For longer horizons, where PITs are serially correlated, p-values come from a moving block
#' bootstrap with block length \code{max(h, P^{1/3})}. PITs computed in sample, as those of
#' \code{\link{qforecast}} on the estimation sample, are informative about fit but are not an
#' out-of-sample evaluation.
#' @param x A \code{qbgvar.density} or \code{qbgvar.forecast} object, or a numeric vector of PITs.
#' @param horizon Horizon of the PITs (used for the bootstrap).
#' @param variable Variable to test (for objects).
#' @param boot Number of bootstrap replications for \code{horizon > 1}.
#' @param seed Seed for the bootstrap.
#' @return A data frame with the statistics, critical values or p-values.
#' @references Rossi, B. and T. Sekhposyan (2019) Alternative tests for correct specification of
#' conditional predictive densities. \emph{Journal of Econometrics}, 208(2), 638-657.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' fc <- qforecast(model, variables = "US.y", horizons = 1, origins = 50:74, draws = 20, paths = 20,
#'                 verbose = FALSE)
#' dens <- density_fit(fc)
#' pit_test(dens, horizon = 1)
#' }
#' @export
pit_test <- function(x, horizon = 1, variable = NULL, boot = 999, seed = 1L){
  if(inherits(x, "qbgvar.density")){
    f <- x$fit
    if(is.null(variable)) variable <- f$variable[1]
    z <- f$pit[f$variable == variable & f$horizon == horizon]
  }else if(inherits(x, "qbgvar.forecast")){
    if(is.null(variable)) variable <- x$variables[1]
    z <- x$pit[variable, as.character(horizon), ]
  }else z <- x
  z <- z[!is.na(z)]
  P <- length(z)
  if(P < 10) stop("Too few PITs (", P, ") for the test.")
  r <- seq(0.001, 0.999, length.out = 999)
  stat <- function(zz){
    xi <- vapply(r, function(rr) sum((zz <= rr) - rr), numeric(1)) / sqrt(length(zz))
    c(KS = max(abs(xi)), CvM = mean(xi^2))
  }
  s0 <- stat(z)
  if(horizon <= 1){
    data.frame(test = c("KS", "CvM"), statistic = unname(s0), cv10 = c(1.22, 0.35), cv05 = c(1.34, 0.46),
               cv01 = c(1.61, 0.74), reject05 = unname(s0) > c(1.34, 0.46), n = P)
  }else{
    old_seed <- if(exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if(is.null(old_seed)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old_seed, envir = globalenv()))
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")   # independent of the caller's RNG kind
    l <- max(horizon, ceiling(P^(1/3)))
    nb <- ceiling(P / l)
    # bootstrap the centred empirical process
    ind <- function(zz) outer(zz, r, "<=") - matrix(r, length(zz), length(r), byrow = TRUE)
    D <- ind(z)
    bs <- replicate(boot, {
      st <- sample.int(P - l + 1, nb, replace = TRUE)
      ii <- as.vector(outer(0:(l - 1), st, "+"))[seq_len(P)]
      xi <- (colSums(D[ii, , drop = FALSE]) - colSums(D)) / sqrt(P)   # centred at the sample process
      c(max(abs(xi)), mean(xi^2))
    })
    data.frame(test = c("KS", "CvM"), statistic = unname(s0),
               p.value = c(mean(bs[1, ] >= s0[1]), mean(bs[2, ] >= s0[2])), block = l, n = P)
  }
}

#' @name plot_density3d
#' @title Three-dimensional plot of predictive densities over time
#' @description The fitted skewed t densities of one variable and horizon over all origins, drawn like
#' Figure 1 of Adrian, Boyarchenko and Giannone (2019): a mesh with one thin line per origin and per point
#' of the value axis, coloured by height on a blue-green-yellow scale, an oblique view from above with the
#' first origin at the back, density contours projected on a plane below the surface and a light grey
#' grid on the back walls.
#' @param x A \code{qbgvar.density} object.
#' @param variable,horizon Variable and horizon to plot.
#' @param ngrid Number of points on the value axis.
#' @param relative Plot each density around its own median (\code{TRUE}), on the common value axis
#' (\code{FALSE}), or decide automatically (\code{NULL}): when the medians move much more than the
#' densities are wide, as for data in levels, a common axis would show only spikes. Adrian et al. (2019)
#' plot growth rates, for which the common axis is the natural choice.
#' @param xlim Range of the value axis. Default: from the lowest expected shortfall to the highest
#' long-rise quantile, with a margin.
#' @param theta,phi Viewing angles (as in \code{persp}): azimuth and colatitude in degrees.
#' @param colors Colour scale for the heights, from low to high. Default: a blue-green-yellow scale close to
#' MATLAB's default.
#' @param contours Draw the density contours on the plane below the surface.
#' @param date.ticks Number of date labels.
#' @param xlab,zlab Axis labels (\code{zlab} is not drawn by default, as in the original figure).
#' @param ... Further graphical parameters passed to \code{graphics::par}.
#' @return Invisibly, the list with the date index, the value grid, the density matrix, whether the
#' axis is relative to the median and the
#' projection matrix (for adding elements with \code{grDevices::trans3d}).
#' @references Adrian, T., Boyarchenko, N. and D. Giannone (2019) Vulnerable growth. \emph{American
#' Economic Review}, 109(4), 1263-1289.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' fc <- qforecast(model, variables = "US.y", horizons = 1, origins = 50:74, draws = 20, paths = 20,
#'                 verbose = FALSE)
#' dens <- density_fit(fc)
#' plot_density3d(dens)
#' }
#' @export
plot_density3d <- function(x, variable = NULL, horizon = NULL, ngrid = 160, relative = NULL, xlim = NULL,
                           theta = -18, phi = 32, colors = NULL, contours = TRUE,
                           date.ticks = 9, xlab = NULL, zlab = NULL, ...){
  f <- .qb_density_rows(x, variable, horizon)
  if(nrow(f) < 2) stop("The three-dimensional plot needs at least two origins; use plot_density_date().")
  width <- stats::median(f$LR - f$ES)
  if(is.null(relative)) relative <- diff(range(f$median)) > 10 * width
  shift <- if(relative) f$median else rep(0, nrow(f))
  if(is.null(xlim)) xlim <- c(min(f$ES - shift) - width / 2, max(f$LR - shift) + width / 2)
  yg <- seq(xlim[1], xlim[2], length.out = ngrid)
  z <- t(vapply(seq_len(nrow(f)), function(r) as.numeric(dskewt_cpp(yg + shift[r], f$location[r], f$scale[r],
                                                                    f$shape[r], f$df[r])), numeric(ngrid)))
  tt <- .qb_date_num(f$origin); dates <- tt; if(inherits(tt, "Date")) tt <- as.numeric(tt)
  if(is.null(colors)) colors <- c("#352A87", "#0363E1", "#1485D4", "#06A7C6", "#38B99E", "#92BF73",
                                  "#D9BA56", "#FCCE2E", "#F9FB0E")
  if(is.null(xlab)) xlab <- if(relative) paste(f$variable[1], "minus median") else ""
  pal <- grDevices::colorRampPalette(colors)(256)
  # geometry: value on x, time on y with the first origin at the back, density on z; the contour plane
  # sits below zero so the contours stay visible under the surface
  nt <- length(tt)
  yy <- -tt                                    # decreasing in time: early origins are further away
  o <- order(yy); yy <- yy[o]; zm <- t(z)[, o, drop = FALSE]     # ngrid x nt, both axes increasing
  zmax <- max(zm); z0 <- -0.12 * zmax
  op <- graphics::par(mar = c(1.5, 1, 0.5, 1), ...); on.exit(graphics::par(op))
  pm <- graphics::persp(yg, yy, matrix(z0, ngrid, nt), zlim = c(z0, zmax * 1.02), theta = theta, phi = phi,
                        border = NA, col = NA, box = FALSE, expand = 0.55, r = 4, d = 2)
  tr <- function(a, b, c) grDevices::trans3d(a, b, c, pm)
  seg3 <- function(a1, b1, c1, a2, b2, c2, ...){
    p1 <- tr(a1, b1, c1); p2 <- tr(a2, b2, c2); graphics::segments(p1$x, p1$y, p2$x, p2$y, ...)
  }
  grey <- "#D9D9D9"
  zt <- pretty(c(0, zmax), 4); zt <- zt[zt <= zmax * 1.02]
  xt <- pretty(xlim); xt <- xt[xt >= xlim[1] & xt <= xlim[2]]
  ylo <- min(yy); yhi <- max(yy)
  # back wall (first origin) and right wall: grid lines; floor of the contour plane: value grid
  seg3(xt, yhi, 0, xt, yhi, zmax, col = grey, lwd = 0.6)
  seg3(xlim[1], yhi, zt, xlim[2], yhi, zt, col = grey, lwd = 0.6)
  seg3(xlim[2], ylo, zt, xlim[2], yhi, zt, col = grey, lwd = 0.6)
  # date ticks
  dt <- if(inherits(dates, "Date")) pretty(dates, n = date.ticks) else pretty(tt, n = date.ticks)
  dtn <- as.numeric(dt); keep <- -dtn >= ylo & -dtn <= yhi; dt <- dt[keep]; dtn <- dtn[keep]
  seg3(xlim[2], -dtn, 0, xlim[2], -dtn, zmax, col = grey, lwd = 0.6)
  # contour lines on the lower plane, coloured by level
  if(contours){
    lev <- pretty(c(0, zmax), 10); lev <- lev[lev > 0 & lev < zmax]
    # contours of the surface interpolated (cubic spline in time) to four points per period, so that
    # the lines follow the densities between origins instead of stepping from one origin to the next
    yf <- seq(min(yy), max(yy), length.out = 4 * nt - 3)
    zf <- if(nt >= 3) pmax(t(apply(zm, 1, function(r) stats::splinefun(yy, r, method = "fmm")(yf))), 0) else zm
    if(nt < 3) yf <- yy
    cl <- grDevices::contourLines(yg, yf, zf, levels = lev)
    for(l in cl){
      p <- tr(l$x, l$y, rep(z0, length(l$x)))
      graphics::lines(p$x, p$y, col = pal[1 + floor(255 * l$level / zmax)], lwd = 0.7)
    }
  }
  # the mesh: quadrilateral facets with white faces and edges coloured by height, painted from back to
  # front (as MATLAB's mesh)
  ix <- seq_len(ngrid - 1); iy <- seq_len(nt - 1)
  g <- expand.grid(i = ix, j = iy)
  cx <- cbind(yg[g$i], yg[g$i + 1], yg[g$i + 1], yg[g$i])
  cy <- cbind(yy[g$j], yy[g$j], yy[g$j + 1], yy[g$j + 1])
  cz <- cbind(zm[cbind(g$i, g$j)], zm[cbind(g$i + 1, g$j)], zm[cbind(g$i + 1, g$j + 1)], zm[cbind(g$i, g$j + 1)])
  v <- cbind(rowMeans(cx), rowMeans(cy), rowMeans(cz), 1) %*% pm
  depth <- v[, 4]                                   # larger = further from the viewer
  ord <- order(depth, decreasing = TRUE)            # painter's algorithm: far facets first
  P <- tr(as.vector(t(cbind(cx, NA)[ord, ])), as.vector(t(cbind(cy, NA)[ord, ])), as.vector(t(cbind(cz, NA)[ord, ])))
  h <- pmax(cz[ord, 1], cz[ord, 2], cz[ord, 3], cz[ord, 4])
  ecol <- pal[1 + floor(255 * pmin(h / zmax, 1))]
  fill <- grDevices::rgb(t(0.80 * 255 + 0.20 * grDevices::col2rgb(ecol)), maxColorValue = 255)
  graphics::polygon(P$x, P$y, col = fill, border = ecol, lwd = 0.35)
  # axes: density on the back left edge, dates on the left edge, values on the front edge
  tick <- function(p1, p2, lab, pos, ...){
    graphics::segments(p1$x, p1$y, p2$x, p2$y, col = "black", lwd = 0.8)
    graphics::text(p2$x, p2$y, lab, pos = pos, cex = 0.8, xpd = NA, ...)
  }
  dx <- 0.03 * diff(xlim); dyy <- 0.03 * (yhi - ylo)
  seg3(xlim[1], yhi, 0, xlim[1], yhi, max(zt), lwd = 0.8)
  zl <- format(zt); zl[zt == 0] <- ""          # the zero sits where the first date label goes
  tick(tr(xlim[1], yhi, zt), tr(xlim[1] - dx, yhi, zt), zl, 2)
  seg3(xlim[1], ylo, 0, xlim[1], yhi, 0, lwd = 0.8)
  dlab <- if(inherits(dates, "Date")) format(dt, "%Y") else format(dt)
  tick(tr(xlim[1], -dtn, 0), tr(xlim[1] - dx, -dtn, 0), dlab, 2)
  seg3(xlim[1], ylo, z0, xlim[2], ylo, z0, lwd = 0.8)
  seg3(c(xlim[1], xlim[2]), ylo, z0, c(xlim[1], xlim[2]), ylo, 0, lwd = 0.8)   # front corners: box closed
  tick(tr(xt, ylo, z0), tr(xt, ylo - dyy, z0), format(xt), 1)
  if(nzchar(xlab)){ p <- tr(mean(xlim), ylo - 4 * dyy, z0); graphics::text(p$x, p$y, xlab, cex = 0.85, xpd = NA) }
  if(!is.null(zlab)){ p <- tr(xlim[1] - 4 * dx, yhi, zmax / 2); graphics::text(p$x, p$y, zlab, srt = 90, cex = 0.85, xpd = NA) }
  invisible(list(time = tt, grid = yg, density = z, relative = relative, pmat = pm))
}


#' @name plot_density_date
#' @title Predictive density at one date
#' @description The fitted skewed t density at one origin, against the unconditional density and the
#' Gaussian predictive density of the mean BGVAR, with GaR and the realized value marked.
#' @param x A \code{qbgvar.density} object.
#' @param date Origin date (as in \code{x$fit$origin}).
#' @param variable,horizon Variable and horizon.
#' @return A \code{ggplot} object.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' fc <- qforecast(model, variables = "US.y", horizons = 1, origins = 50:74, draws = 20, paths = 20,
#'                 verbose = FALSE)
#' dens <- density_fit(fc)
#' if(requireNamespace("ggplot2", quietly = TRUE)) plot_density_date(dens, dens$fit$origin[1])
#' }
#' @export
plot_density_date <- function(x, date, variable = NULL, horizon = NULL){
  if(!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is needed for this plot.")
  f <- .qb_density_rows(x, variable, horizon)
  r <- f[f$origin == as.character(date), ]
  if(nrow(r) != 1) stop("Date '", date, "' is not an origin of 'x'.")
  u <- x$unconditional[x$unconditional$variable == r$variable & x$unconditional$horizon == r$horizon, ]
  yg <- seq(r$GaR - 3 * r$scale, r$LR + 3 * r$scale, length.out = 300)
  d <- data.frame(value = yg, density = as.numeric(dskewt_cpp(yg, r$location, r$scale, r$shape, r$df)),
                  model = "Quantile BGVAR (skewed t)")
  d <- rbind(d, data.frame(value = yg, density = as.numeric(dskewt_cpp(yg, u$location, u$scale, u$shape, u$df)),
                           model = "Unconditional"))
  g <- x$forecast$gaussian
  if(!is.null(g)){
    o <- match(as.character(date), x$forecast$origin_dates); j <- match(r$horizon, x$forecast$horizons)
    i <- match(r$variable, x$forecast$variables)
    d <- rbind(d, data.frame(value = yg, density = stats::dnorm(yg, g$mean[i, j, o], g$sd[i, j, o]),
                             model = "Mean BGVAR (Gaussian)"))
  }
  d$model <- factor(d$model, levels = unique(d$model))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = value, y = density, colour = model, linetype = model)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_vline(xintercept = r$GaR, colour = "#B2182B", linetype = "dotted") +
    ggplot2::scale_colour_manual(values = c("#2166AC", "grey55", "#333333")) +
    ggplot2::scale_linetype_manual(values = c("solid", "dashed", "longdash")) +
    ggplot2::labs(x = r$variable, y = "Density", colour = NULL, linetype = NULL,
                  title = paste0(r$variable, ", ", r$horizon, "-step density from ", r$origin),
                  subtitle = sprintf("GaR(%g) = %.3f, ES = %.3f", x$es.level, r$GaR, r$ES)) +
    .qb_theme()
  if(!is.na(r$realized)) p <- p + ggplot2::geom_vline(xintercept = r$realized, colour = "black")
  p
}

.qb_density_rows <- function(x, variable, horizon){
  if(!inherits(x, "qbgvar.density")) stop("'x' must be a 'qbgvar.density' object.")
  f <- x$fit
  if(is.null(variable)) variable <- f$variable[1]
  if(is.null(horizon)) horizon <- f$horizon[1]
  f <- f[f$variable == variable & f$horizon == horizon, ]
  if(!nrow(f)) stop("No fitted densities for that variable and horizon.")
  f
}

utils::globalVariables(c("density"))
