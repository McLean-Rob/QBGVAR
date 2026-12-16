#' @name qsimulate
#' @title Distributional scenarios with the quantile BGVAR
#' @description Simulates the predictive distribution of the global system with random quantile levels,
#' with and without a scenario, so that the effect of the scenario on any quantile of any variable
#' (for example the 5\% quantile of output growth, Growth-at-Risk) can be read off at each horizon.
#' @details At every horizon each equation of each country draws its own quantile level
#' \eqn{u \sim U(0,1)}, and its coefficients are interpolated linearly between the two estimated
#' quantile levels around \eqn{u} (Chavleishvili and Manganelli, 2024). Levels outside the estimated grid
#' are extrapolated by default (\code{tails = "exponential"}): beyond the first (last) two grid levels the
#' conditional quantile of the equation, at the current state, is extended log-linearly in \eqn{u}
#' (\eqn{1-u}), which gives exponential tails like those of the asymmetric Laplace and avoids truncating
#' the simulated distribution at \code{min(tau)} and \code{max(tau)}. \code{tails = "clamp"} holds the
#' coefficients at the ends of the grid instead (no draw goes beyond them). Because the star variables enter contemporaneously,
#' every step solves \eqn{G(u) y_t = \sum_p H_p(u) y_{t-p} + c(u)} for the whole world.
#'
#' Two scenario types are available. \code{type = "quantile"} fixes the quantile level of the equation of
#' \code{shock} to each value in \code{theta} in the periods \code{periods} (e.g. uncertainty at its 95\%
#' conditional quantile); this is the building block of the quantile-on-quantile surface
#' (\code{\link{qq_surface}}). \code{type = "impulse"} adds \code{theta} (in units of the variable) to the
#' structural equation of \code{shock}, that is, with the recursive ordering of the variables within its
#' country (as in the estimation), so the impact on later variables of that country includes their
#' contemporaneous reaction. Baseline and scenarios use the same random numbers (common random numbers),
#' so their difference isolates the scenario.
#'
#' Paths start from the observations ending at \code{start} and integrate over parameter uncertainty
#' (\code{draws} posterior draws) and over future quantile levels (\code{paths} paths per draw).
#' Quantile crossing is not corrected inside the simulation.
#' @param x A \code{qbgvar} object with at least two quantile levels.
#' @param shock Name of the variable whose equation carries the scenario (e.g. \code{"US.epu"}).
#' @param theta Quantile level(s) in (0, 1) for \code{type = "quantile"}, or impulse size(s) for
#' \code{type = "impulse"}.
#' @param type \code{"quantile"} or \code{"impulse"}.
#' @param responses Variables to store (default: all).
#' @param n.ahead Number of horizons after the impact period (impact is horizon 0).
#' @param periods Horizons at which the scenario applies (default 0, impact only).
#' @param draws Number of posterior draws.
#' @param paths Number of simulated paths per draw.
#' @param start Row of the data where the simulation starts from (default: last observation).
#' @param tails \code{"exponential"} (default) or \code{"clamp"}: treatment of quantile levels outside the
#' estimated grid (see Details).
#' @param seed Integer seed.
#' @param cores Number of threads.
#' @return An object of class \code{qbgvar.sim} with \code{sims}, an array response x horizon x scenario x
#' simulation (scenario 1 is the baseline), and the settings.
#' @references Chavleishvili, S. and S. Manganelli (2024) Forecasting and stress testing with quantile
#' vector autoregression. \emph{Journal of Applied Econometrics}, 39(1), 66-85.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' sim <- qsimulate(model, shock = "US.stir", theta = 0.9, n.ahead = 4, draws = 50, paths = 20)
#' sim
#' }
#' @export
qsimulate <- function(x, shock, theta, type = c("quantile", "impulse"), responses = NULL, n.ahead = 12,
                      periods = 0, draws = 200, paths = 50, start = NULL, tails = c("exponential", "clamp"),
                      seed = 1L, cores = NULL){
  if(!inherits(x, "qbgvar")) stop("'x' must be a 'qbgvar' object.")
  if(!is.null(x$args$Ex)) stop("Simulation with truly exogenous variables (Ex) is not supported yet.")
  type <- match.arg(type); tails <- match.arg(tails)
  grid <- x$tau
  if(length(grid) < 2) stop("Simulation needs at least two estimated quantile levels.")
  vn <- colnames(x$xglobal); K <- length(vn)
  if(length(shock) != 1 || !shock %in% vn) stop("'shock' must be one variable name of the model.")
  if(!is.numeric(theta) || length(theta) < 1 || any(!is.finite(theta))) stop("'theta' must be numeric.")
  if(type == "quantile" && any(theta <= 0 | theta >= 1)) stop("For type = \"quantile\", 'theta' must lie in (0, 1).")
  if(type == "quantile" && any(theta < min(grid) | theta > max(grid)))
    warning("Some 'theta' lie outside the estimated quantile grid [", min(grid), ", ", max(grid),
            "]; they are ", if(tails == "clamp") "clamped to its ends." else "extrapolated (exponential tails).",
            call. = FALSE)
  if(is.null(responses)) responses <- vn
  if(any(!responses %in% vn)) stop("Unknown variable(s) in 'responses'.")
  if(!.is_integer_count(n.ahead, 0)) stop("'n.ahead' must be a non-negative whole number.")
  if(!.is_integer_count(draws, 1) || !.is_integer_count(paths, 1)) stop("'draws' and 'paths' must be positive whole numbers.")
  if(any(!periods %in% 0:n.ahead)) stop("'periods' must be horizons between 0 and n.ahead.")
  cores <- .normalize_cores(cores); if(is.null(cores)) cores <- 1L
  lags <- x$args$lags; pmax <- max(lags); Traw <- nrow(x$xglobal)
  if(is.null(start)) start <- Traw
  if(!.is_integer_count(start, pmax) || start > Traw) stop("'start' must be a row between ", pmax, " and ", Traw, ".")
  cN <- names(x$quantile)
  tn <- .qb_tau_names(grid)
  avail <- min(unlist(lapply(x$quantile, function(q) vapply(q, function(qq) length(qq$sigma[[1]]), numeric(1)))))
  S <- min(draws, avail)
  countries <- lapply(seq_along(cN), function(cc){
    d <- .qb_country_design(cc, cN, x$xglobal, x$gW, NULL, lags, x$args$trend)
    .qb_sim_block(d, x$quantile[[cc]][tn], x$gW[[cc]], vn, S)
  })
  init <- t(x$xglobal[start - seq_len(pmax) + 1, , drop = FALSE])   # column l = y_{start-l+1}
  init <- matrix(as.numeric(init), K, pmax)
  old_seed <- if(exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if(is.null(old_seed)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old_seed, envir = globalenv()))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")   # independent of the caller's RNG kind
  seeds <- floor(stats::runif(S) * 2^52)
  nh <- n.ahead + 1
  out <- qsim_cpp(countries, grid, init, as.integer(pmax), as.integer(nh), as.integer(paths), as.integer(S),
                  as.numeric(start - pmax + 1), as.integer(match(shock, vn) - 1), as.numeric(theta),
                  if(type == "quantile") 0L else 1L, as.integer(periods), as.integer(match(responses, vn) - 1),
                  seeds, as.integer(cores), tails == "exponential")
  sims <- array(out, c(length(responses), nh, length(theta) + 1, S * paths),
                dimnames = list(response = responses, horizon = 0:n.ahead,
                                scenario = c("baseline", paste0(if(type == "quantile") "theta=" else "size=", theta)),
                                NULL))
  structure(list(sims = sims, shock = shock, theta = theta, type = type, periods = periods, draws = S, tails = tails,
                 paths = paths, start = start, grid = grid,
                 share_nonfinite = mean(!is.finite(sims))), class = "qbgvar.sim")
}

#' @name distributional_response
#' @title Effect of a scenario on the quantiles of the predictive distribution
#' @description Quantiles of the simulated predictive distribution with and without the scenario, and
#' their difference, by response variable and horizon.
#' @param sim A \code{qbgvar.sim} object from \code{\link{qsimulate}}.
#' @param probs Quantile levels of the predictive distribution to report.
#' @return A data frame with \code{response}, \code{horizon}, \code{scenario}, \code{prob},
#' \code{baseline}, \code{scenario_value} and \code{effect} (scenario minus baseline), plus the effect on
#' the mean (\code{prob = NA}).
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' sim <- qsimulate(model, shock = "US.stir", theta = 0.9, n.ahead = 4, draws = 50, paths = 20)
#' head(distributional_response(sim, probs = c(0.05, 0.5, 0.95)))
#' }
#' @export
distributional_response <- function(sim, probs = c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)){
  if(!inherits(sim, "qbgvar.sim")) stop("'sim' must be a 'qbgvar.sim' object.")
  .validate_quantiles(probs)
  a <- sim$sims; dn <- dimnames(a)
  rows <- list()
  for(i in seq_len(dim(a)[1])) for(h in seq_len(dim(a)[2])){
    base <- a[i, h, 1, ]
    qb <- stats::quantile(base, probs, na.rm = TRUE, names = FALSE)
    for(sc in seq_len(dim(a)[3])[-1]){
      v <- a[i, h, sc, ]
      qs <- stats::quantile(v, probs, na.rm = TRUE, names = FALSE)
      rows[[length(rows) + 1]] <- data.frame(response = dn$response[i], horizon = as.integer(dn$horizon[h]),
                                             scenario = dn$scenario[sc], prob = c(probs, NA),
                                             baseline = c(qb, mean(base, na.rm = TRUE)),
                                             scenario_value = c(qs, mean(v, na.rm = TRUE)),
                                             stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  out$effect <- out$scenario_value - out$baseline
  out
}

#' @name qq_surface
#' @title Quantile-on-quantile surface
#' @description Effect on the \eqn{\tau}-quantile of \code{response} at horizon \code{horizon} of putting
#' the equation of \code{shock} at its \eqn{\theta}-quantile, for a grid of \eqn{\theta} and \eqn{\tau}
#' (in the spirit of Sim and Zhou, 2015, within the global system).
#' @param x A \code{qbgvar} object.
#' @param shock,response Variable names.
#' @param theta Quantile levels of the shocked equation.
#' @param tau Quantile levels of the response distribution.
#' @param horizon Horizon(s) at which to evaluate the response.
#' @param ... Passed to \code{\link{qsimulate}} (e.g. \code{draws}, \code{paths}, \code{periods}, \code{cores}).
#' @return A list with \code{surface}, an array theta x tau x horizon of effects (scenario minus baseline
#' quantile), and \code{data}, the same in long format.
#' @references Sim, N. and H. Zhou (2015) Oil prices, US stock return, and the dependence between their
#' quantiles. \emph{Journal of Banking & Finance}, 55, 1-8.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' qq <- qq_surface(model, shock = "US.stir", response = "EA.y", theta = c(0.25, 0.75),
#'                  tau = c(0.25, 0.75), horizon = 2, draws = 50, paths = 20)
#' qq
#' }
#' @export
qq_surface <- function(x, shock, response, theta = x$tau, tau = x$tau, horizon = 4, ...){
  if(length(response) != 1) stop("'response' must be one variable name.")
  sim <- qsimulate(x, shock = shock, theta = theta, type = "quantile", responses = response,
                   n.ahead = max(horizon), ...)
  d <- distributional_response(sim, probs = tau)
  d <- d[!is.na(d$prob) & d$horizon %in% horizon, ]
  d$theta <- as.numeric(sub("^theta=", "", d$scenario))
  surf <- array(NA_real_, c(length(theta), length(tau), length(horizon)),
                dimnames = list(theta = theta, tau = tau, horizon = horizon))
  for(r in seq_len(nrow(d)))
    surf[match(d$theta[r], theta), match(d$prob[r], tau), match(d$horizon[r], horizon)] <- d$effect[r]
  list(surface = surf, data = d[, c("theta", "prob", "horizon", "baseline", "scenario_value", "effect")],
       shock = shock, response = response)
}

#' @method print qbgvar.sim
#' @export
print.qbgvar.sim <- function(x, ...){
  cat("Quantile BGVAR simulation:", dim(x$sims)[4], "paths (", x$draws, "draws x", x$paths, "paths ),",
      dim(x$sims)[2] - 1, "horizons\n")
  cat("Scenario:", x$type, "on", x$shock, "with", paste(x$theta, collapse = ", "), "at horizons",
      paste(x$periods, collapse = ", "), "\n")
  if(x$share_nonfinite > 0) cat("Warning:", round(100 * x$share_nonfinite, 2), "% of simulated values are not finite (explosive draws).\n")
  invisible(x)
}

# Country block for qsim_cpp(): link matrix, global rows, coefficient draws per grid level, roles.
.qb_sim_block <- function(design, qlist, W, vn, S){
  Y <- design$Y; X <- design$X; M <- design$M
  eqs <- colnames(Y); xn <- colnames(X); k <- ncol(X)
  starnames <- rownames(W)[-seq_len(M)]
  role <- lag <- idx <- integer(k)
  for(q in seq_len(k)){
    nm <- xn[q]
    if(nm == "cons"){ role[q] <- 3L }
    else if(nm == "trend"){ role[q] <- 4L }
    else if(grepl("\\*\\.lag[0-9]+$", nm)){
      role[q] <- 2L; lag[q] <- as.integer(sub(".*\\*\\.lag", "", nm))
      idx[q] <- match(sub("\\*\\.lag[0-9]+$", "", nm), starnames) - 1L
    }else if(grepl("\\*$", nm)){
      role[q] <- 1L; idx[q] <- match(sub("\\*$", "", nm), starnames) - 1L
    }else if(grepl("\\.lag[0-9]+$", nm)){
      role[q] <- 0L; lag[q] <- as.integer(sub(".*\\.lag", "", nm))
      idx[q] <- match(sub("\\.lag[0-9]+$", "", nm), eqs) - 1L
    }else stop("Unrecognized regressor '", nm, "'.")
  }
  if(anyNA(idx)) stop("Could not map regressors to the link matrix.")
  Ng <- length(qlist)
  B <- array(0, c(k, M, Ng * S)); L <- array(0, c(M, M, Ng * S))
  for(g in seq_len(Ng)){
    q <- qlist[[g]]
    n <- length(q$sigma[[1]])
    pick <- round(seq(1, n, length.out = S))
    slices <- g + Ng * (seq_len(S) - 1)
    for(j in seq_len(M)){
      b <- q$beta[[eqs[j]]][, pick, drop = FALSE]
      B[, j, slices] <- b[xn, , drop = FALSE]
      if(j > 1) L[j, seq_len(j - 1), slices] <- b[eqs[seq_len(j - 1)], , drop = FALSE]
    }
  }
  list(W = unclass(as.matrix(W)), rows = match(eqs, vn) - 1L, B = B, L = L, role = role, lag = lag, idx = idx)
}
