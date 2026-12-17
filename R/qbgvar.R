#' @name qbgvar
#' @title Estimation of a Quantile Bayesian Global Vector Autoregression
#' @description Estimates a Bayesian GVAR at the mean (with \code{\link{bgvar}}) and, with the same data,
#' weights and lags, a Bayesian quantile regression version of every country model at each quantile
#' level in \code{tau}.
#' @details For country \eqn{i}, equation \eqn{j} and quantile level \eqn{\tau},
#' \deqn{Q_\tau(y_{ij,t} \mid x_{ij,t}) = x_{ij,t}'\beta_{ij}(\tau),}
#' where \eqn{x_{ij,t}} contains the lags of the domestic variables, the contemporaneous and lagged
#' weakly exogenous (star) variables, deterministic terms and the contemporaneous values of the domestic
#' variables ordered before \eqn{j} (a recursive structure as in Chavleishvili and Manganelli, 2024).
#' The working likelihood is the asymmetric Laplace distribution, sampled with the Gibbs sampler of
#' Kozumi and Kobayashi (2011). Coefficients, except the intercept and trend, receive a Horseshoe prior
#' (\code{prior = "HS"}) or a fixed Gaussian prior (\code{prior = "normal"}). Data are standardized
#' equation by equation for sampling and coefficients are transformed back to the original scale.
#'
#' Every (country, quantile, chain) combination is an independent Markov chain, so they are run in
#' parallel when \code{cores > 1}. Each task gets its own L'Ecuyer-CMRG random number stream derived
#' from \code{seed}, so results do not depend on the number of cores.
#'
#' With \code{draws = "auto"} the chains are extended in batches of \code{batch} draws until the
#' rank-normalized split \eqn{\hat{R}} (Vehtari et al., 2021) of every coefficient is below
#' \code{rhat.max} and the effective sample size of every coefficient is at least \code{ess.min}, or
#' until \code{max.draws} retained draws per chain are reached. A warning lists the models that did not
#' meet the criteria.
#'
#' The asymmetric Laplace likelihood is a working likelihood: posterior means are well behaved, but
#' posterior credible intervals of the coefficients can be too narrow (see, e.g., Yang, Wang and He,
#' 2016). Predictive quantiles should be checked out of sample (see \code{\link{qbgvar_oos}}).
#'
#' With \code{inference = "gb"} the working likelihood is replaced by the generalized Bayes posterior of
#' Hardy and Korobilis (2026), \eqn{\pi(\beta) \propto \exp\{-\eta \sum_t \rho_\tau(y_t - x_t'\beta)\}
#' N(\beta \mid m, V)}, with no latent variables. The learning rate \eqn{\eta} is chosen for each
#' country, equation and quantile so that the Laplace approximation of the posterior variances matches,
#' coordinate by coordinate and in logs (minimizing \eqn{\sum_j \log(d_j/t_j)^2}, which treats too wide and
#' too narrow bands alike and stays stable with collinear regressors), the sandwich variance \eqn{(J + P/n)^{-1} I (J + P/n)^{-1}}, where \eqn{J} is
#' a Gaussian-kernel version of the Powell (1991) estimate (Hall-Sheather bandwidth) of the curvature of the check loss, \eqn{I} a
#' Newey-West estimate of the covariance of the scores (lags \code{hac.lags}, default
#' \eqn{\lfloor 4 (n/100)^{2/9} \rfloor}) and \eqn{P} the prior precision. The HAC estimate keeps the
#' bands valid when the quantile errors are serially dependent, as in misspecified dynamic models. As
#' \eqn{\exp\{-\eta \rho_\tau(u)\}} is the asymmetric Laplace kernel with scale \eqn{1/\eta}, the posterior
#' is sampled with the same Gibbs sampler as \code{inference = "ald"} with the scale fixed at
#' \eqn{1/\eta}. Only the Gaussian prior is available; the calibrated \eqn{\eta} of each equation (on
#' the standardized data) is stored in \code{$quantile[[country]][[tau]]$eta}.
#' @param Data,W,plag,Ex,trend,expert Passed to \code{\link{bgvar}}; see there.
#' @param tau Numeric vector of quantile levels in (0, 1). Default: 0.05, 0.10, ..., 0.95.
#' @param prior Prior on the quantile regression coefficients: \code{"HS"} (Horseshoe, default) or \code{"normal"}.
#' @param draws Number of retained draws per chain, or \code{"auto"} for convergence-based stopping.
#' @param burnin Number of burn-in draws per chain.
#' @param thin Thinning factor.
#' @param chains Number of chains per country and quantile (at least 2 for \eqn{\hat{R}}).
#' @param mean.model If \code{TRUE} (default), also estimate the mean model with \code{\link{bgvar}}.
#' @param mean.args List of further arguments for \code{\link{bgvar}} (e.g. \code{prior}, \code{SV}, \code{draws}).
#' @param cores Number of cores. \code{NULL} uses one core.
#' @param seed Integer seed.
#' @param control List with elements \code{batch} (default 1000), \code{max.draws} (default 20000),
#' \code{rhat.max} (default 1.01), \code{ess.min} (default 400), \code{prior.var} (variance of the
#' Gaussian prior on standardized coefficients, default 10), \code{prmean} (prior mean of the first
#' own lag, default 0) and \code{hac.lags} (Newey-West lags for \code{inference = "gb"}; \code{-1}, the
#' default, picks them from the sample size).
#' @param inference \code{"ald"} (default): asymmetric Laplace working likelihood with the Gibbs sampler.
#' \code{"gb"}: generalized Bayes with a calibrated learning rate (see Details).
#' @param verbose Print progress.
#' @return An object of class \code{qbgvar} with elements \code{mean} (a \code{bgvar} object or
#' \code{NULL}), \code{quantile} (per country, per quantile: coefficient draws of each equation),
#' \code{diagnostics} (a data frame with \eqn{\hat{R}}, ESS and draws per country, quantile and equation),
#' \code{tau}, \code{xglobal}, \code{gW} and \code{args}.
#' @references
#' Boeck, M., Feldkircher, M. and F. Huber (2022) BGVAR: Bayesian Global Vector Autoregressions with
#' Shrinkage Priors in R. \emph{Journal of Statistical Software}, 104(9), 1-28.
#'
#' Hardy, N. and D. Korobilis (2026) Generalized Bayesian quantile regression with calibrated learning
#' rates. Working paper.
#'
#' Kozumi, H. and G. Kobayashi (2011) Gibbs sampling methods for Bayesian quantile regression.
#' \emph{Journal of Statistical Computation and Simulation}, 81(11), 1565-1578.
#'
#' Makalic, E. and D. F. Schmidt (2016) A simple sampler for the horseshoe estimator.
#' \emph{IEEE Signal Processing Letters}, 23(1), 179-182.
#'
#' Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and P.-C. Buerkner (2021) Rank-normalization,
#' folding, and localization: An improved R-hat for assessing convergence of MCMC.
#' \emph{Bayesian Analysis}, 16(2), 667-718.
#' @examples
#' \donttest{
#' library(QBGVAR)
#' data(testdata)
#' model <- qbgvar(Data = testdata, W = W.test, plag = 1, tau = c(.10, .50, .90),
#'                 draws = 500, burnin = 500, chains = 2,
#'                 mean.args = list(draws = 200, burnin = 200, prior = "NG", SV = FALSE))
#' model
#' }
#' @export
qbgvar <- function(Data, W, plag = 1, tau = seq(0.05, 0.95, by = 0.05), prior = "HS",
                   draws = 2000, burnin = 2000, thin = 1, chains = 2, Ex = NULL, trend = FALSE,
                   mean.model = TRUE, mean.args = list(), expert = NULL, cores = NULL, seed = 1L,
                   control = list(), inference = c("ald", "gb"), verbose = TRUE){
  start <- Sys.time()
  #------------------------------ checks ---------------------------------------------------------#
  tau <- .qb_check_tau(tau)
  inference <- match.arg(inference)
  if(inference == "gb"){
    if(!missing(prior) && !identical(prior, "normal"))
      stop("inference = \"gb\" uses the Gaussian prior; set prior = \"normal\" (or leave 'prior' unset).")
    prior <- "normal"
  }
  prior <- match.arg(prior, c("HS", "normal"))
  auto <- identical(draws, "auto")
  ctrl <- list(batch = 1000L, max.draws = 20000L, rhat.max = 1.01, ess.min = 400, prior.var = 10, prmean = 0,
               hac.lags = -1L)
  if(!is.list(control) || any(!names(control) %in% names(ctrl)))
    stop("'control' must be a list with elements among: ", paste(names(ctrl), collapse = ", "), ".")
  ctrl[names(control)] <- control
  if(!auto && !.is_integer_count(draws, 1)) stop("'draws' must be a positive whole number or \"auto\".")
  if(!.is_integer_count(burnin, 0)) stop("'burnin' must be a non-negative whole number.")
  if(!.is_integer_count(thin, 1)) stop("'thin' must be a positive whole number.")
  if(!.is_integer_count(chains, 1)) stop("'chains' must be a positive whole number.")
  if(auto && chains < 2) stop("draws = \"auto\" needs chains >= 2 to compute R-hat.")
  if(!auto && draws %% thin != 0) stop("'draws' must be a multiple of 'thin'.")
  cores <- .normalize_cores(cores); if(is.null(cores)) cores <- 1L
  #------------------------------ mean model and data preparation --------------------------------#
  # The mean model goes through bgvar(), which also validates the data and builds the global data
  # matrix and the weight matrices. The quantile models reuse exactly these objects.
  margs <- utils::modifyList(list(Data = Data, W = W, plag = plag, Ex = Ex, trend = trend, expert = expert,
                                  verbose = FALSE),
                             mean.args)
  if(!mean.model){ margs$draws <- margs$burnin <- 10; margs$eigen <- FALSE }
  if(verbose) cat("Estimating the mean model with bgvar()...\n")
  set.seed(seed)
  mean_fit <- do.call(bgvar, margs)
  xglobal <- mean_fit$xglobal
  gW      <- mean_fit$gW
  lags    <- mean_fit$args$lags
  cN      <- names(gW)
  N       <- length(cN)
  Exl     <- if(!is.null(Ex)) lapply(Ex, function(l) l[seq_len(nrow(xglobal)), , drop = FALSE]) else NULL
  .qb_warn_tail(tau, nrow(xglobal) - max(lags))
  #------------------------------ tasks and random streams ---------------------------------------#
  # One task per (country, quantile). Inside a task the chains run, are checked and, with
  # draws = "auto", extended until they converge, so tasks stop independently of each other and
  # only the final draws travel back from the worker processes.
  tasks <- expand.grid(tau = seq_along(tau), country = seq_len(N))
  streams <- .qb_streams(nrow(tasks) * chains, seed)
  designs <- lapply(seq_len(N), function(cc) .qb_country_design(cc, cN, xglobal, gW, Exl, lags, trend))
  applyfun <- .qb_applyfun(cores)
  old_seed <- if(exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if(is.null(old_seed)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  if(verbose) cat("Estimating", N, "countries x", length(tau), "quantiles x", chains, "chains on", cores, "core(s)...\n")
  res <- applyfun(seq_len(nrow(tasks)), function(i){
    try(.qb_fit_task(designs[[tasks$country[i]]], tau[tasks$tau[i]], chains,
                     streams[(i - 1) * chains + seq_len(chains)], draws, auto, burnin, thin, prior, ctrl,
                     inference), silent = TRUE)
  })
  .qb_stop_on_errors(res, tasks, cN, tau)
  diag <- do.call(rbind, lapply(seq_len(nrow(tasks)), function(i)
    cbind(data.frame(country = cN[tasks$country[i]], tau = tau[tasks$tau[i]], stringsAsFactors = FALSE), res[[i]]$diag)))
  diag <- .qb_add_converged(diag, ctrl)
  rownames(diag) <- NULL
  if(chains > 1 && any(!diag$converged)){
    bad <- diag[!diag$converged, ]
    warning(nrow(bad), " of ", nrow(diag), " country-quantile-equation models did not meet R-hat <= ",
            ctrl$rhat.max, " and ESS >= ", ctrl$ess.min, " (worst R-hat ", round(max(bad$rhat), 3),
            ", lowest ESS ", round(min(bad$ess)), "). See $diagnostics.", call. = FALSE)
  }
  #------------------------------ collect --------------------------------------------------------#
  quant <- lapply(seq_len(N), function(cc){
    out <- lapply(seq_along(tau), function(tt) res[[which(tasks$country == cc & tasks$tau == tt)]]$fit)
    names(out) <- .qb_tau_names(tau)
    out
  })
  names(quant) <- cN
  out <- structure(list(mean = if(mean.model) mean_fit else NULL,
                        quantile = quant, diagnostics = diag, tau = tau,
                        xglobal = xglobal, gW = gW,
                        args = list(lags = lags, prior = prior, inference = inference, draws = if(auto) "auto" else draws,
                                    burnin = burnin, thin = thin, chains = chains, trend = trend, Ex = Ex,
                                    seed = seed, control = ctrl, cores = cores, dates = mean_fit$args$time,
                                    time = difftime(Sys.time(), start, units = "mins"))),
                   class = "qbgvar")
  if(verbose) cat("Done in", round(as.numeric(out$args$time), 2), "minutes.\n")
  out
}

#' @method print qbgvar
#' @export
print.qbgvar <- function(x, ...){
  cat("Quantile Bayesian GVAR\n")
  cat("Countries:", length(x$quantile), " Variables:", ncol(x$xglobal),
      " Quantiles:", paste(format(x$tau), collapse = ", "), "\n")
  cat("Lags:", paste(x$args$lags, collapse = "/"), " Prior:", x$args$prior,
      " Chains:", x$args$chains, " Mean model:", if(is.null(x$mean)) "no" else "yes", "\n")
  d <- x$diagnostics
  cat(sprintf("Convergence: %d of %d equations meet the criteria; max R-hat %.3f, min ESS %.0f\n",
              sum(d$converged), nrow(d), max(d$rhat), min(d$ess)))
  invisible(x)
}

#' @name coef.qbgvar
#' @title Posterior summaries of quantile coefficients
#' @description Returns posterior summaries of the quantile regression coefficients in long format.
#' @param object A \code{qbgvar} object.
#' @param ... Not used.
#' @param stat Function applied to the draws of each coefficient (default \code{median}).
#' @return A data frame with columns \code{country}, \code{tau}, \code{equation}, \code{regressor} and \code{value}.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' head(coef(model))
#' }
#' @export
coef.qbgvar <- function(object, ..., stat = stats::median){
  rows <- list()
  for(cc in names(object$quantile)) for(tt in names(object$quantile[[cc]])){
    q <- object$quantile[[cc]][[tt]]
    for(eq in names(q$beta)){
      b <- q$beta[[eq]]
      rows[[length(rows) + 1]] <- data.frame(country = cc, tau = q$tau, equation = eq,
                                             regressor = rownames(b), value = apply(b, 1, stat),
                                             row.names = NULL, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

#------------------------------ internal helpers ------------------------------------------------#

.qb_check_tau <- function(tau){
  if(!is.numeric(tau) || length(tau) < 1 || any(!is.finite(tau)) || any(tau <= 0 | tau >= 1))
    stop("'tau' must contain quantile levels strictly between 0 and 1.")
  tau <- sort(unique(round(tau, 6)))
  tau
}

.qb_tau_names <- function(tau) paste0("q", formatC(tau, format = "f", digits = max(2, max(nchar(sub("^0\\.", "", format(tau)))))))

.qb_warn_tail <- function(tau, bigT){
  thin_tail <- tau[pmin(tau, 1 - tau) * bigT < 10]
  if(length(thin_tail))
    warning("Quantile level(s) ", paste(thin_tail, collapse = ", "), " leave fewer than 10 of ", bigT,
            " observations in the tail; those estimates rely heavily on the prior.", call. = FALSE)
}

.qb_streams <- function(n, seed){
  old_kind <- RNGkind()
  on.exit(RNGkind(old_kind[1], old_kind[2], old_kind[3]))
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  s <- get(".Random.seed", envir = globalenv())
  out <- vector("list", n)
  for(i in seq_len(n)){ out[[i]] <- s; s <- parallel::nextRNGStream(s) }
  out
}

.qb_applyfun <- function(cores){
  if(cores <= 1) return(lapply)
  if(.Platform$OS.type == "windows"){
    function(X, FUN, ...){
      cl <- parallel::makeCluster(cores)
      on.exit(parallel::stopCluster(cl))
      parallel::clusterEvalQ(cl, library(QBGVAR))
      parallel::parLapply(cl = cl, X, FUN, ...)
    }
  }else{
    function(X, FUN, ...) parallel::mclapply(X, FUN, ..., mc.cores = cores, mc.preschedule = FALSE, mc.set.seed = FALSE)
  }
}

# Build the country design: Y (domestic variables) and X (own lags, star variables and their lags,
# exogenous variables, constant, trend), with the same lag conventions as bgvar().
.qb_country_design <- function(cc, cN, xglobal, gW, Ex, lags, trend){
  Yraw <- xglobal[, substr(colnames(xglobal), 1, nchar(cN[cc]) + 1) == paste0(cN[cc], "."), drop = FALSE]
  W    <- gW[[cc]]
  all  <- t(W %*% t(xglobal))
  M    <- ncol(Yraw)
  Wraw <- if(ncol(all) > M) all[, (M + 1):ncol(all), drop = FALSE] else NULL
  if(!is.null(Wraw) && all(Wraw == 0)) Wraw <- NULL
  plag <- lags[1]; plagstar <- lags[2]; pmax <- max(lags)
  Traw <- nrow(Yraw)
  keep <- (pmax + 1):Traw
  X <- .mlag(Yraw, plag)[keep, , drop = FALSE]
  colnames(X) <- paste0(rep(colnames(Yraw), plag), ".lag", rep(seq_len(plag), each = M))
  if(!is.null(Wraw)){
    star <- Wraw[keep, , drop = FALSE]
    colnames(star) <- paste0(colnames(Wraw), "*")
    starl <- .mlag(Wraw, plagstar)[keep, , drop = FALSE]
    colnames(starl) <- paste0(rep(colnames(Wraw), plagstar), "*.lag", rep(seq_len(plagstar), each = ncol(Wraw)))
    X <- cbind(X, star, starl)
  }
  if(!is.null(Ex) && cN[cc] %in% names(Ex)){
    E <- Ex[[cN[cc]]][keep, , drop = FALSE]
    colnames(E) <- paste0(colnames(E), ".ex")
    X <- cbind(X, E)
  }
  X <- cbind(X, cons = 1)
  if(trend) X <- cbind(X, trend = seq_along(keep))
  Y <- Yraw[keep, , drop = FALSE]
  storage.mode(X) <- storage.mode(Y) <- "double"
  list(country = cN[cc], Y = Y, X = X, M = M, plag = plag)
}

# One chain for one country at one quantile level: equation-by-equation recursive QR.
.qb_country_tau <- function(design, tau, ndraws, nburn, thin, prior, ctrl, state = NULL, inference = "ald"){
  Y <- design$Y; X <- design$X; M <- design$M
  prior_code <- if(prior == "HS") 1L else 0L
  out <- list(beta = list(), sigma = list(), loglik = list(), state = list(), tau = tau, eta = numeric(0))
  for(j in seq_len(M)){
    Xj <- if(j > 1) cbind(X, Y[, seq_len(j - 1), drop = FALSE]) else X
    if(j > 1) colnames(Xj)[(ncol(X) + 1):ncol(Xj)] <- colnames(Y)[seq_len(j - 1)]
    det <- colnames(Xj) %in% c("cons", "trend")
    sx <- apply(Xj, 2, stats::sd); sx[det | sx == 0] <- 1
    sy <- stats::sd(Y[, j]); if(!is.finite(sy) || sy == 0) sy <- 1
    Xs <- sweep(Xj, 2, sx, "/"); ys <- Y[, j] / sy
    k <- ncol(Xj)
    pm <- rep(0, k)
    own1 <- which(colnames(Xj) == paste0(colnames(Y)[j], ".lag1"))
    if(length(own1)) pm[own1] <- ctrl$prmean * sx[own1] / sy
    pv <- rep(ctrl$prior.var, k); pv[det] <- 100
    if(inference == "gb"){
      # Generalized Bayes (Hardy and Korobilis): exp(-eta * check loss) x Gaussian prior with eta calibrated
      # by sandwich variance matching, sampled as the ALD posterior with the scale fixed at 1/eta. The
      # calibration is done once per equation and kept in the chain state when chains are extended.
      eta <- if(!is.null(state[[j]]$eta)) state[[j]]$eta else
        gbqr_eta(ys, Xs, tau, pm, pv, as.integer(if(is.null(ctrl$hac.lags)) -1L else ctrl$hac.lags))$eta
      fit <- bqr_sampler(ys, Xs, tau, as.integer(ndraws), as.integer(nburn), as.integer(thin), 0L,
                         pm, pv, as.integer(!det), 3, 2, state[[j]], 1 / eta)
      fit$state$eta <- eta
      out$eta[colnames(Y)[j]] <- eta
    }else{
      fit <- bqr_sampler(ys, Xs, tau, as.integer(ndraws), as.integer(nburn), as.integer(thin), prior_code,
                         pm, pv, as.integer(!det), 3, 2, state[[j]])
    }
    b <- fit$beta * sy / sx
    rownames(b) <- colnames(Xj)
    out$beta[[colnames(Y)[j]]]   <- b
    out$sigma[[colnames(Y)[j]]]  <- as.numeric(fit$sigma) * sy
    out$loglik[[colnames(Y)[j]]] <- as.numeric(fit$loglik)
    out$state[[j]] <- fit$state
  }
  out
}

.qb_append <- function(a, b){
  for(eq in names(a$beta)){
    a$beta[[eq]]   <- cbind(a$beta[[eq]], b$beta[[eq]])
    a$sigma[[eq]]  <- c(a$sigma[[eq]], b$sigma[[eq]])
    a$loglik[[eq]] <- c(a$loglik[[eq]], b$loglik[[eq]])
  }
  a$state <- b$state; a$next_seed <- b$next_seed
  a
}

.qb_merge_chains <- function(chains){
  eqs <- names(chains[[1]]$beta)
  list(tau = chains[[1]]$tau,
       beta = stats::setNames(lapply(eqs, function(eq) do.call(cbind, lapply(chains, function(ch) ch$beta[[eq]]))), eqs),
       sigma = stats::setNames(lapply(eqs, function(eq) unlist(lapply(chains, function(ch) ch$sigma[[eq]]), use.names = FALSE)), eqs),
       loglik = stats::setNames(lapply(eqs, function(eq) unlist(lapply(chains, function(ch) ch$loglik[[eq]]), use.names = FALSE)), eqs),
       chain = rep(seq_along(chains), each = length(chains[[1]]$sigma[[1]])),
       eta = if(length(chains[[1]]$eta)) chains[[1]]$eta else NULL)
}

.qb_stop_on_errors <- function(res, tasks, cN, tau){
  bad <- which(vapply(res, function(r) inherits(r, "try-error") || is.null(r$fit), logical(1)))
  if(length(bad)){
    i <- bad[1]
    msg <- if(inherits(res[[i]], "try-error")) as.character(res[[i]]) else "no output"
    stop("Quantile model failed for country '", cN[tasks$country[i]], "' at tau = ", tau[tasks$tau[i]],
         ": ", msg, call. = FALSE)
  }
}

# Run the chains of one (country, quantile) task; with auto = TRUE extend them until convergence.
.qb_fit_task <- function(design, tau, chains, streams, draws, auto, burnin, thin, prior, ctrl, inference = "ald"){
  run <- function(c, ndraws, nburn, state){
    assign(".Random.seed", streams[[c]], envir = globalenv())
    out <- .qb_country_tau(design, tau, ndraws, nburn, thin, prior, ctrl, state, inference)
    streams[[c]] <<- get(".Random.seed", envir = globalenv())
    out
  }
  ndraws <- if(auto) ctrl$batch else draws
  ch <- lapply(seq_len(chains), function(c) run(c, ndraws, burnin, NULL))
  d <- .qb_task_diag(ch)
  while(auto && any(!.qb_add_converged(d, ctrl)$converged) && d$draws[1] < ctrl$max.draws){
    add <- min(ctrl$batch, ctrl$max.draws - d$draws[1])
    add <- add - add %% thin
    if(add < thin) break
    ch <- lapply(seq_len(chains), function(c) .qb_append(ch[[c]], run(c, add, 0L, ch[[c]]$state)))
    d <- .qb_task_diag(ch)
  }
  list(fit = .qb_merge_chains(ch), diag = d)
}

# Worst R-hat and lowest bulk ESS over the coefficients and scale of each equation.
.qb_task_diag <- function(ch){
  eqs <- names(ch[[1]]$beta)
  do.call(rbind, lapply(eqs, function(eq){
    mats <- lapply(ch, function(r) rbind(r$beta[[eq]], sigma = r$sigma[[eq]]))
    n <- ncol(mats[[1]]); P <- nrow(mats[[1]]); m <- length(mats)
    arr <- array(NA_real_, c(n, m, P))
    for(c in seq_len(m)) arr[, c, ] <- t(mats[[c]])
    # parameters held fixed (the scale under inference = "gb") have no R-hat or ESS
    vary <- apply(arr, 3, function(a) diff(range(a)) > 0)
    dg <- diag_rhat_ess(arr[, , vary, drop = FALSE])
    data.frame(equation = eq, draws = n, rhat = if(m > 1) max(dg$rhat) else NA_real_, ess = min(dg$ess),
               stringsAsFactors = FALSE)
  }))
}

.qb_add_converged <- function(d, ctrl){
  d$converged <- (is.na(d$rhat) | d$rhat <= ctrl$rhat.max) & d$ess >= ctrl$ess.min
  d
}
