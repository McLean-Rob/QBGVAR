#' @name qbgvar_global
#' @title Global system of a quantile BGVAR
#' @description Stacks the country quantile models of a \code{qbgvar} object into one global system per
#' quantile level, with the same link matrices as the mean model.
#' @details For each quantile level and posterior draw, every country model is written in reduced form,
#' \eqn{y_{it} = C_i(\tau)' x_{it} + u_{it}}, where \eqn{C_i(\tau) = B_i(\tau) A_{0,i}(\tau)^{-\top}} and
#' \eqn{A_{0,i}(\tau)} collects the contemporaneous coefficients of the recursive structure. The residual
#' covariance is \eqn{\Sigma_{u,i}(\tau) = A_{0,i}^{-1} \Sigma_{e,i} A_{0,i}^{-\top}}, with
#' \eqn{\Sigma_{e,i}} the sample covariance of the quantile residuals at that draw (as in quantile
#' connectedness, Ando, Greenwood-Nimmo and Shin, 2022). The country models are then stacked exactly as
#' in \code{\link{bgvar}}: \eqn{G(\tau) x_t = \sum_p H_p(\tau) x_{t-p} + \ldots}, giving
#' \eqn{F(\tau) = G(\tau)^{-1} H(\tau)}.
#'
#' Draws of different countries come from independent chains and are combined by position. Because
#' chains can have different lengths with \code{draws = "auto"}, \code{draws} draws are taken at evenly
#' spaced positions from every country model.
#'
#' The resulting system describes the economy when every equation is at its \eqn{\tau}-quantile
#' (a "fixed-quantile" system). Impulse responses computed from it answer "how does a shock propagate
#' if the economy stays in its \eqn{\tau} tail"; for horizons beyond one they are not the
#' \eqn{\tau}-quantile of the future distribution, because quantiles do not compose linearly.
#'
#' With wide posteriors, for example under \code{inference = "gb"}, most draws of a system in the tails can
#' be explosive, and trimming then keeps a small and selected set of draws. \code{stability = "project"}
#' maps every draw onto the stable region instead (a posterior projection; it is not a prior). Draw
#' \eqn{s} of the median system is used as the anchor. With \code{median = "drop"} (default), draws
#' whose median system is explosive are discarded, the rule of \code{\link{bgvar}} applied at
#' \eqn{\tau = 0.5} only; if fewer than \code{max(10, min_keep * draws)} remain, or with
#' \code{median = "scale"}, the slope coefficients (all but the intercept and trend) of an explosive median
#' draw are instead scaled toward zero by the largest factor \eqn{\kappa_s \in [0, 1]} found by bisection
#' that gives a radius below \code{rho_bar}, and the same factor is applied to draw \eqn{s} at every level. At any other level, an explosive draw is then moved
#' toward the (projected) median draw, \eqn{\beta(\tau) \to \beta(0.5) + \lambda_s (\beta(\tau) - \beta(0.5))},
#' with the largest stable \eqn{\lambda_s \in [0, 1]} found by bisection. Stable draws are left unchanged
#' (\eqn{\lambda_s = \kappa_s = 1}). Every change of the slopes is offset in the intercept,
#' \eqn{c \to c + \sum_r (\beta_r - \tilde\beta_r) \bar x_r} with \eqn{\bar x} the sample mean of the
#' regressors, so that the fitted quantile at the mean of the data is unchanged and only the dynamics move.
#' The retained draws and the factors are stored in \code{stacked.results$stability} and
#' summarized in \code{global_info}. The model must contain the median, \eqn{\tau = 0.5}.
#' @param x A \code{qbgvar} object.
#' @param draws Number of posterior draws used for each global system (default 1000, or fewer if fewer
#' are available).
#' @param eigen Maximum modulus of the companion matrix eigenvalues; draws above it are discarded.
#' \code{FALSE} keeps all draws.
#' @param tau Quantile levels to stack (default: all in \code{x}).
#' @param stability How to handle explosive draws. \code{"trim"} (default) discards draws whose spectral
#' radius exceeds \code{eigen}. \code{"project"} applies a posterior projection onto the stable region
#' instead, so that no draw is discarded (see Details).
#' @param rho_bar,steps For \code{stability = "project"}: the radius that a projected draw must stay below
#' (default 1) and the number of bisection steps (default 8).
#' @param median,min_keep For \code{stability = "project"}: what to do with explosive median draws
#' (\code{"drop"} or \code{"scale"}, see Details) and the smallest share of stable median draws for which
#' \code{"drop"} is used.
#' @param cores Number of threads for the eigenvalue computation.
#' @param verbose Print progress.
#' @return The \code{qbgvar} object with an element \code{global}: a list with one \code{bgvar}-compatible
#' object per quantile level (usable with \code{\link{irf}}, \code{\link{gfevd}} and friends), plus the
#' share of stable draws per quantile in \code{global_info}.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' model <- qbgvar_global(model, draws = 100, verbose = FALSE)
#' names(model$global)
#' }
#' @export
qbgvar_global <- function(x, draws = 1000, eigen = 1.05, tau = x$tau, cores = NULL, verbose = TRUE,
                          stability = c("trim", "project"), rho_bar = 1, steps = 8L,
                          median = c("drop", "scale"), min_keep = 0.1){
  if(!inherits(x, "qbgvar")) stop("'x' must be a 'qbgvar' object.")
  if(!is.null(x$args$Ex)) stop("Global stacking with truly exogenous variables (Ex) is not supported yet.")
  if(!.is_integer_count(draws, 10)) stop("'draws' must be a whole number of at least 10.")
  tau <- .qb_check_tau(tau)
  if(any(!tau %in% x$tau)) stop("'tau' must be among the quantile levels of the model: ", paste(x$tau, collapse = ", "), ".")
  cores <- .normalize_cores(cores); if(is.null(cores)) cores <- 1L
  stability <- match.arg(stability); median <- match.arg(median)
  trim <- if(isFALSE(eigen)) NULL else if(isTRUE(eigen)) 1.05 else as.numeric(eigen)
  cN <- names(x$quantile); lags <- x$args$lags; pmax <- max(lags)
  designs <- lapply(seq_along(cN), function(cc) .qb_country_design(cc, cN, x$xglobal, x$gW, NULL, lags, x$args$trend))
  if(is.null(x$global)) x$global <- list()
  info <- list()
  stack <- function(qs, S) {
    gp <- lapply(seq_along(cN), function(cc) .qb_country_store(designs[[cc]], qs[[cc]], S, pmax, x$gW[[cc]], x$args$trend))
    names(gp) <- cN
    .gvar.stacking.wrapper(xglobal = x$xglobal, plag = pmax, globalpost = gp, draws = S, thin = 1,
                           trend = x$args$trend, eigen = FALSE, trim = NULL, verbose = FALSE, cores = cores)
  }
  if(stability == "project"){
    if(!is.numeric(rho_bar) || length(rho_bar) != 1 || !is.finite(rho_bar) || rho_bar <= 0)
      stop("'rho_bar' must be a positive number.")
    if(!.is_integer_count(steps, 1)) stop("'steps' must be a positive whole number.")
    med <- match(0.5, x$tau)
    if(is.na(med)) stop("stability = \"project\" needs the median (tau = 0.5) among the quantile levels of the model.")
    nms <- .qb_tau_names(x$tau)[match(unique(c(0.5, tau)), x$tau)]
    avail <- min(vapply(x$quantile, function(q) min(vapply(nms, function(n) length(q[[n]]$sigma[[1]]), numeric(1))), numeric(1)))
    Sp <- min(draws, avail)
    if(Sp < draws && verbose) message("Only ", avail, " draws available; using ", Sp, ".")
    if(!is.numeric(min_keep) || length(min_keep) != 1 || min_keep < 0 || min_keep > 1)
      stop("'min_keep' must be a share between 0 and 1.")
    radius_of <- function(qs, idx) .qb_radius_sub(qs, idx, stack)
    xbar <- lapply(designs, function(d) colMeans(cbind(d$X, d$Y)))
    shrink <- function(qs, idx, f, target = NULL)
      Map(function(q, xb, t) .qb_shrink_q(q, idx, f, t, xb), qs, xbar, if(is.null(target)) list(NULL) else target)
    thin <- function(n, keep) lapply(x$quantile, function(q) .qb_sub_q(.qb_thin_q(q[[n]], Sp), keep))
    nmed <- .qb_tau_names(x$tau)[med]
    r_all <- radius_of(thin(nmed, seq_len(Sp)), seq_len(Sp))
    keep <- seq_len(Sp); rule <- median
    if(rule == "drop"){
      keep <- which(r_all < rho_bar)
      if(length(keep) < max(10, ceiling(min_keep * Sp))){
        if(verbose) message("Only ", length(keep), " of ", Sp, " median draws are stable; scaling them instead of dropping.")
        keep <- seq_len(Sp); rule <- "scale"
      }
    }
    S <- length(keep)
    qmed <- thin(nmed, keep); r_med <- r_all[keep]
    kappa <- rep(1, S)
    if(rule == "scale"){
      kappa <- .qb_bisect(r_med >= rho_bar, function(idx, f) radius_of(shrink(qmed, idx, f), idx), rho_bar, steps)
      qmed <- shrink(qmed, which(kappa < 1), kappa[kappa < 1])
    }
  }
  for(tt in tau){
    nm <- .qb_tau_names(x$tau)[match(tt, x$tau)]
    if(stability == "project"){
      if(tt == 0.5){
        qs <- qmed; lambda <- rep(1, S); radius <- r_med
      }else{
        qs <- thin(nm, keep)
        radius <- radius_of(qs, seq_len(S))                  # before any projection
        if(any(kappa < 1)) qs <- shrink(qs, which(kappa < 1), kappa[kappa < 1])
        r_k <- if(any(kappa < 1)) radius_of(qs, seq_len(S)) else radius
        lambda <- .qb_bisect(r_k >= rho_bar, function(idx, f) radius_of(shrink(qs, idx, f, qmed), idx), rho_bar, steps)
        qs <- shrink(qs, which(lambda < 1), lambda[lambda < 1], qmed)
      }
      st <- stack(qs, S)
      st$stability <- list(keep = keep, lambda = lambda, kappa = kappa, radius_before = radius, median = rule)
      st$trim.info <- sprintf("%d of %d draws kept (median rule '%s'); projection moved %d (%.2f%%) of them.",
                              S, Sp, rule, sum(lambda < 1 | kappa < 1), 100 * mean(lambda < 1 | kappa < 1))
      x$global[[nm]] <- structure(list(args = list(lags = lags, trend = x$args$trend, thindraws = S, tau = tt),
                                       xglobal = x$xglobal, gW = x$gW, stacked.results = st), class = "bgvar")
      info[[nm]] <- data.frame(tau = tt, draws = S, stable = sum(st$F.eigen < rho_bar), kept = S / Sp,
                               share_stable = mean(radius < rho_bar), median_radius = stats::median(radius),
                               projected = mean(lambda < 1 | kappa < 1), median_lambda = stats::median(lambda[lambda < 1]),
                               kappa_share = mean(kappa < 1), median_rule = rule)
      if(verbose) cat("tau =", tt, ":", st$trim.info, "\n")
      next
    }
    avail <- min(vapply(x$quantile, function(q) length(q[[nm]]$sigma[[1]]), numeric(1)))
    S <- min(draws, avail)
    if(S < draws && verbose) message("Only ", avail, " draws available at tau = ", tt, "; using ", S, ".")
    st <- stack(lapply(x$quantile, function(q) q[[nm]]), S)
    radius <- st$F.eigen
    if(!is.null(trim)){
      keep <- which(radius < trim)
      if(length(keep) < 10)
        stop(sprintf(paste0("Only %d of %d draws at tau = %s have a companion-matrix spectral radius below %s ",
                            "(median %.3f). Fixed-quantile systems estimated on data in levels are often explosive; ",
                            "consider growth rates or other stationary transformations, a higher 'eigen', or eigen = FALSE."),
                     length(keep), S, tt, trim, stats::median(radius)), call. = FALSE)
      st$F_large <- st$F_large[, , , keep, drop = FALSE]; st$S_large <- st$S_large[, , keep, drop = FALSE]
      st$Ginv_large <- st$Ginv_large[, , keep, drop = FALSE]; st$A_large <- st$A_large[, , keep, drop = FALSE]
      st$F.eigen <- radius[keep]
      st$trim.info <- sprintf("Trimming leads to %d (%.2f%%) stable draws out of %d total draws.", length(keep), 100 * length(keep) / S, S)
    }
    x$global[[nm]] <- structure(list(args = list(lags = lags, trend = x$args$trend, thindraws = length(st$F.eigen),
                                                 tau = tt),
                                     xglobal = x$xglobal, gW = x$gW, stacked.results = st), class = "bgvar")
    info[[nm]] <- data.frame(tau = tt, draws = S, stable = length(st$F.eigen), share_stable = length(st$F.eigen) / S,
                             median_radius = stats::median(radius))
    if(verbose) cat("tau =", tt, ":", st$trim.info, "\n")
  }
  old <- x$global_info[!x$global_info$tau %in% tau, , drop = FALSE]
  cols <- unique(c(names(old), unlist(lapply(info, names))))
  fill <- function(d) { if(is.null(d)) return(NULL); for(cl in setdiff(cols, names(d))) d[[cl]] <- if(nrow(d)) NA_real_ else numeric(0); d[cols] }
  x$global_info <- do.call(rbind, lapply(c(list(old), info), fill))
  rownames(x$global_info) <- NULL
  x
}

# --- posterior projection onto the stable region (stability = "project") -----------------------------------
# Keep S evenly spaced draws of a country model at one level, so that draw s is the same in every step.
.qb_thin_q <- function(q, S){
  n <- length(q$sigma[[1]])
  pick <- unique(round(seq(1, n, length.out = S))); if(length(pick) < S) pick <- seq_len(S)
  q$beta <- lapply(q$beta, function(b) b[, pick, drop = FALSE])
  q$sigma <- lapply(q$sigma, function(v) v[pick])
  q
}
# Move the slopes (all rows but cons and trend) of draws idx to target + f (beta - target); target NULL = zero.
# The intercept absorbs the change, cons += sum_r (beta_old,r - beta_new,r) xbar_r, so that the fitted quantile
# at the sample mean of the regressors is unchanged and only the dynamics move.
.qb_shrink_q <- function(q, idx, f, target = NULL, xbar = NULL){
  if(!length(idx)) return(q)
  for(e in names(q$beta)){
    b <- q$beta[[e]]; rr <- !rownames(b) %in% c("cons", "trend")
    t0 <- if(is.null(target)) 0 * b[rr, idx, drop = FALSE] else target$beta[[e]][rr, idx, drop = FALSE]
    old <- b[rr, idx, drop = FALSE]
    new <- t0 + sweep(old - t0, 2, f, "*")
    b[rr, idx] <- new
    if(!is.null(xbar) && "cons" %in% rownames(b)){
      xb <- xbar[rownames(b)[rr]]; xb[is.na(xb)] <- 0
      b["cons", idx] <- b["cons", idx] + colSums((old - new) * xb)
    }
    q$beta[[e]] <- b
  }
  q
}
.qb_sub_q <- function(q, keep){
  q$beta <- lapply(q$beta, function(b) b[, keep, drop = FALSE]); q$sigma <- lapply(q$sigma, function(v) v[keep]); q
}
# Spectral radius of the global system for the draws idx only.
.qb_radius_sub <- function(qs, idx, stack){
  one <- length(idx) == 1L; ii <- if(one) c(idx, idx) else idx
  sub <- lapply(qs, function(q){ q$beta <- lapply(q$beta, function(b) b[, ii, drop = FALSE])
                                 q$sigma <- lapply(q$sigma, function(v) v[ii]); q })
  r <- as.numeric(stack(sub, length(ii))$F.eigen)
  if(one) r[1] else r
}
# Bisection for the largest stable factor in [0, 1] per draw; f = 0 is the (stable) target. radius(idx, f)
# returns the radii of draws idx with factors f.
.qb_bisect <- function(need, radius, rho_bar, steps){
  out <- rep(1, length(need)); idx <- which(need)
  if(!length(idx)) return(out)
  lo <- rep(0, length(idx)); hi <- rep(1, length(idx))
  for(it in seq_len(steps)){
    mid <- (lo + hi) / 2
    ok <- radius(idx, mid) < rho_bar
    lo[ok] <- mid[ok]; hi[!ok] <- mid[!ok]
  }
  out[idx] <- lo
  out
}

# Country "store" in the layout expected by gvar_stacking(), from the quantile draws.
.qb_country_store <- function(design, q, S, pmax, W, trend){
  Y <- design$Y; X <- design$X; M <- design$M
  eqs <- colnames(Y)
  n <- length(q$sigma[[1]])
  pick <- unique(round(seq(1, n, length.out = S)))
  if(length(pick) < S) pick <- seq_len(S)
  k <- ncol(X)
  B <- array(0, c(k, M, S)); L <- array(0, c(M, M, S))
  for(j in seq_len(M)){
    b <- q$beta[[eqs[j]]][, pick, drop = FALSE]
    B[, j, ] <- b[colnames(X), , drop = FALSE]
    if(j > 1) L[j, seq_len(j - 1), ] <- b[eqs[seq_len(j - 1)], , drop = FALSE]
  }
  rf <- qb_reduced_form(Y, X, B, L)
  C <- rf$C; dimnames(C) <- list(colnames(X), eqs, NULL)
  Mstar <- nrow(W) - M
  starnames <- rownames(W)[-seq_len(M)]
  get_rows <- function(rows, nr){
    out <- array(0, c(nr, M, S))
    ok <- rows %in% rownames(C)
    if(any(ok)) out[ok, , ] <- C[rows[ok], , , drop = FALSE]
    out
  }
  Phi <- lapply(seq_len(pmax), function(p) get_rows(paste0(eqs, ".lag", p), M))
  if(Mstar > 0){
    Lambda0 <- get_rows(paste0(starnames, "*"), Mstar)
    Lambda  <- lapply(seq_len(pmax), function(p) get_rows(paste0(starnames, "*.lag", p), Mstar))
  }else{
    Lambda0 <- array(0, c(0, M, S)); Lambda <- lapply(seq_len(pmax), function(p) array(0, c(0, M, S)))
  }
  store <- list(Phistore = Phi, Lambdastore = Lambda, Lambda0store = Lambda0, SIGMAmed_store = rf$Sigma,
                a0store = matrix(C["cons", , ], M, S))
  if(trend) store$a1store <- matrix(C["trend", , ], M, S)
  list(Y = Y, W = W, store = store)
}

#' @name irf.qbgvar
#' @title Impulse responses by quantile
#' @description Computes impulse responses of the mean model and of the fixed-quantile global systems,
#' with the same shocks and identification, so that they can be compared.
#' @details Generalized impulse responses (\code{get_shockinfo("girf")}) for individual variables are computed
#' in C++ for the requested shocks only, with the same definition as \code{irf.bgvar} (unit impact on the
#' shocked variable times \code{scale}); other identification schemes use \code{irf.bgvar} for each model.
#' @param x A \code{qbgvar} object. If \code{\link{qbgvar_global}} has not been run, it is run with its defaults.
#' @param n.ahead,shockinfo,quantiles,expert,verbose Passed to \code{\link{irf}} for each model.
#' @param ... Not used.
#' @param tau Quantile levels to include (default: all stacked ones; \code{numeric(0)} for the mean model only).
#' @param mean Include the mean model (default \code{TRUE} if available).
#' @return An object of class \code{qbgvar.irf}: a list with the \code{bgvar.irf} objects in \code{models}
#' (named \code{"mean"} and by quantile) and a long data frame in \code{data} with columns \code{model},
#' \code{tau}, \code{response}, \code{shock}, \code{horizon}, \code{stat} and \code{value}.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' model <- qbgvar_global(model, draws = 100, verbose = FALSE)
#' shock <- get_shockinfo("girf"); shock$shock <- "US.stir"
#' resp <- irf(model, n.ahead = 8, shockinfo = shock, verbose = FALSE)
#' head(as.data.frame(resp))
#' }
#' @export
irf.qbgvar <- function(x, n.ahead = 24, shockinfo = NULL, quantiles = NULL, expert = NULL, verbose = TRUE,
                       ..., tau = NULL, mean = TRUE){
  x <- .qb_ensure_global(x, tau, verbose)
  mods <- .qb_models(x, tau, mean)
  ident <- attr(shockinfo, "ident")
  lean <- !is.null(shockinfo) && identical(ident, "girf") && !any(shockinfo$global)
  if(lean){
    # Generalized impulse responses for the requested shocks only, in C++ (no K x K x horizon x draws store).
    if(is.null(quantiles)) quantiles <- c(.05, .10, .16, .50, .84, .90, .95)
    .validate_quantiles(quantiles)
    if(!.is_integer_count(n.ahead, 1)) stop("'n.ahead' must be a positive whole number.")
    vn <- colnames(x$xglobal)
    shockinfo <- shockinfo[!duplicated(shockinfo), , drop = FALSE]
    idx <- match(shockinfo$shock, vn)
    if(anyNA(idx)) stop("Unknown shock variable(s): ", paste(shockinfo$shock[is.na(idx)], collapse = ", "), ".")
    scale <- if(is.null(shockinfo$scale)) rep(1, length(idx)) else as.numeric(shockinfo$scale)
    scale[is.na(scale)] <- 1
    cores <- if(is.null(expert$cores)) 1L else .normalize_cores(expert$cores)
    out <- lapply(mods, function(m){
      sr <- m$stacked.results
      dr <- girf_draws(sr$A_large, sr$S_large, sr$Ginv_large, max(m$args$lags), as.integer(n.ahead + 1),
                       as.integer(idx - 1), scale, as.integer(cores))
      post <- array(NA_real_, c(length(vn), n.ahead + 1, length(idx), length(quantiles)),
                    dimnames = list(vn, 0:n.ahead, shockinfo$shock, paste0("Q", quantiles * 100)))
      for(j in seq_along(idx)) for(q in seq_along(quantiles))
        post[, , j, q] <- apply(dr[[j]], c(1, 2), stats::quantile, quantiles[q], na.rm = TRUE)
      structure(list(posterior = post, ident = "girf", shockinfo = shockinfo), class = "bgvar.irf")
    })
  }else{
    out <- lapply(mods, function(m) irf(m, n.ahead = n.ahead, shockinfo = shockinfo, quantiles = quantiles,
                                        expert = expert, verbose = FALSE))
  }
  data <- do.call(rbind, lapply(names(out), function(nm){
    post <- out[[nm]]$posterior
    d <- as.data.frame.table(post, responseName = "value", stringsAsFactors = FALSE)
    names(d)[1:4] <- c("response", "horizon", "shock", "stat")
    d$horizon <- as.integer(factor(d$horizon, levels = dimnames(post)[[2]])) - 1L
    cbind(model = nm, tau = .qb_model_tau(nm, mods), d, stringsAsFactors = FALSE)
  }))
  rownames(data) <- NULL
  structure(list(models = out, data = data), class = "qbgvar.irf")
}

#' @name gfevd.qbgvar
#' @title Generalized forecast error variance decompositions by quantile
#' @description Computes the GFEVD of the mean model and of each fixed-quantile global system.
#' @param x A \code{qbgvar} object.
#' @param n.ahead Forecast horizon.
#' @param tau Quantile levels to include (default: all stacked ones; \code{numeric(0)} for the mean model only).
#' @param mean Include the mean model.
#' @param normalize If \code{TRUE} (default), rows are normalized to sum to one, as in Diebold and Yilmaz (2012).
#' @param running Must be \code{TRUE}: the posterior mean is computed draw by draw in C++, without storing draws.
#' @param applyfun Not used (kept for compatibility with the generic).
#' @param cores Number of threads.
#' @param verbose Not used.
#' @param ... Not used.
#' @return An object of class \code{qbgvar.gfevd}: a list with one array per model in \code{fevd}
#' (response x shock x horizon, posterior mean) and a long data frame in \code{data}.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' model <- qbgvar_global(model, draws = 100, verbose = FALSE)
#' fe <- gfevd(model, n.ahead = 8, verbose = FALSE)
#' head(as.data.frame(fe))
#' }
#' @export
gfevd.qbgvar <- function(x, n.ahead = 24, running = TRUE, applyfun = NULL, cores = NULL, verbose = TRUE,
                         ..., tau = NULL, mean = TRUE, normalize = TRUE){
  x <- .qb_ensure_global(x, tau, verbose)
  mods <- .qb_models(x, tau, mean)
  if(!isTRUE(running)) stop("Only running = TRUE (posterior mean) is supported for qbgvar objects.")
  if(!.is_integer_count(n.ahead, 1)) stop("'n.ahead' must be a positive whole number.")
  cores <- .normalize_cores(cores); if(is.null(cores)) cores <- 1L
  fe <- lapply(mods, function(m){
    # C++ running mean over draws (same definition as gfevd.bgvar, without per-draw storage)
    sr <- m$stacked.results
    res <- gfevd_running(sr$A_large, sr$S_large, sr$Ginv_large, max(m$args$lags), as.integer(n.ahead), as.integer(cores))
    if(res$draws_used == 0) stop("No posterior draw gave a valid GFEVD.")
    a <- res$fevd
    vn <- colnames(m$xglobal)
    dimnames(a) <- list(response = vn, shock = vn, horizon = seq_len(dim(a)[3]))
    if(normalize) for(h in seq_len(dim(a)[3])) a[, , h] <- a[, , h] / rowSums(a[, , h])
    a
  })
  data <- do.call(rbind, lapply(names(fe), function(nm){
    d <- as.data.frame.table(fe[[nm]], responseName = "value", stringsAsFactors = FALSE)
    d$horizon <- as.integer(d$horizon)
    cbind(model = nm, tau = .qb_model_tau(nm, mods), d, stringsAsFactors = FALSE)
  }))
  rownames(data) <- NULL
  structure(list(fevd = fe, data = data, normalized = normalize), class = "qbgvar.gfevd")
}

#' @name connectedness
#' @title Diebold-Yilmaz connectedness by quantile
#' @description Spillover tables (pairwise, TO, FROM, NET and total connectedness) from a normalized GFEVD,
#' for variables or aggregated to countries.
#' @details With \eqn{\tilde\theta_{ij}(H)} the share of the \eqn{H}-step forecast error variance of
#' \eqn{i} due to shocks in \eqn{j} (rows sum to one), FROM\eqn{_i = \sum_{j\neq i}\tilde\theta_{ij}},
#' TO\eqn{_j = \sum_{i\neq j}\tilde\theta_{ij}}, NET = TO - FROM and total connectedness is the average
#' FROM, all in percent (Diebold and Yilmaz, 2012, 2014). With \code{by = "country"}, blocks are summed
#' over shocks and averaged over responses within each country, so rows still sum to 100.
#' Applied to the fixed-quantile systems this gives quantile connectedness in the sense of Ando,
#' Greenwood-Nimmo and Shin (2022).
#' @param x A \code{qbgvar.gfevd} object (normalized).
#' @param horizon Forecast horizon \eqn{H} (default: the last available).
#' @param by \code{"variable"} or \code{"country"}.
#' @param variables Optional subset of variable names (e.g. all output variables), used before aggregation.
#' @return A list with \code{tables} (one spillover table per model, in percent, with FROM, TO, NET and
#' total) and \code{summary}, a long data frame with \code{model}, \code{tau}, \code{unit}, \code{TO},
#' \code{FROM}, \code{NET} and the total connectedness index.
#' @references
#' Ando, T., Greenwood-Nimmo, M. and Y. Shin (2022) Quantile connectedness: modeling tail behavior in the
#' topology of financial networks. \emph{Management Science}, 68(4), 2401-2431.
#'
#' Diebold, F. X. and K. Yilmaz (2012) Better to give than to receive: Predictive directional measurement
#' of volatility spillovers. \emph{International Journal of Forecasting}, 28(1), 57-66.
#'
#' Diebold, F. X. and K. Yilmaz (2014) On the network topology of variance decompositions: Measuring the
#' connectedness of financial firms. \emph{Journal of Econometrics}, 182(1), 119-134.
#' @examples
#' \donttest{
#' data(testdata)
#' growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
#' model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 200, burnin = 200, chains = 1,
#'                 mean.model = FALSE, verbose = FALSE)
#' model <- qbgvar_global(model, draws = 100, verbose = FALSE)
#' fe <- gfevd(model, n.ahead = 8, verbose = FALSE)
#' spill <- connectedness(fe, by = "country")
#' spill$tables$q0.50
#' }
#' @export
connectedness <- function(x, horizon = NULL, by = c("variable", "country"), variables = NULL){
  if(!inherits(x, "qbgvar.gfevd")) stop("'x' must be a 'qbgvar.gfevd' object (from gfevd() on a qbgvar model).")
  if(!isTRUE(x$normalized)) stop("connectedness() needs a GFEVD computed with normalize = TRUE.")
  by <- match.arg(by)
  tables <- lapply(x$fevd, function(a){
    H <- if(is.null(horizon)) dim(a)[3] else horizon
    if(H < 1 || H > dim(a)[3]) stop("'horizon' must be between 1 and ", dim(a)[3], ".")
    .qb_spill_table(a[, , H], by, variables)
  })
  summ <- do.call(rbind, lapply(names(tables), function(nm){
    tab <- tables[[nm]]; n <- ncol(tab) - 1
    data.frame(model = nm, tau = .qb_tau_from_name(nm), unit = colnames(tab)[seq_len(n)],
               TO = tab["TO", seq_len(n)], FROM = tab[seq_len(n), "FROM"], NET = tab["NET", seq_len(n)],
               total = attr(tab, "total"), row.names = NULL, stringsAsFactors = FALSE)
  }))
  list(tables = tables, summary = summ)
}

#' @method as.data.frame qbgvar.irf
#' @export
as.data.frame.qbgvar.irf <- function(x, ...) x$data

#' @method as.data.frame qbgvar.gfevd
#' @export
as.data.frame.qbgvar.gfevd <- function(x, ...) x$data

#' @method print qbgvar.irf
#' @export
print.qbgvar.irf <- function(x, ...){
  cat("Impulse responses for models:", paste(names(x$models), collapse = ", "), "\n")
  cat("Long-format results in $data (", nrow(x$data), " rows); use as.data.frame().\n", sep = "")
  invisible(x)
}

#' @method print qbgvar.gfevd
#' @export
print.qbgvar.gfevd <- function(x, ...){
  cat("GFEVD for models:", paste(names(x$fevd), collapse = ", "), if(x$normalized) "(rows normalized)", "\n")
  cat("Long-format results in $data; spillover tables with connectedness().\n")
  invisible(x)
}

.qb_ensure_global <- function(x, tau, verbose){
  if(!inherits(x, "qbgvar")) stop("'x' must be a 'qbgvar' object.")
  if(!is.null(tau) && length(tau) == 0) return(x)   # mean model only
  need <- if(is.null(tau)) x$tau else .qb_check_tau(tau)
  missing <- need[!.qb_tau_names(x$tau)[match(need, x$tau)] %in% names(x$global)]
  if(length(missing)) x <- qbgvar_global(x, tau = missing, verbose = verbose)
  x
}

.qb_models <- function(x, tau, mean){
  nms <- if(is.null(tau)) names(x$global) else if(length(tau) == 0) character(0) else
    .qb_tau_names(x$tau)[match(.qb_check_tau(tau), x$tau)]
  mods <- x$global[nms]
  if(mean && !is.null(x$mean)) mods <- c(list(mean = x$mean), mods)
  mods
}

.qb_model_tau <- function(nm, mods) if(nm == "mean") NA_real_ else mods[[nm]]$args$tau

.qb_tau_from_name <- function(nm) if(nm == "mean") NA_real_ else as.numeric(sub("^q", "", nm))

# Diebold-Yilmaz table (percent) from one normalized GFEVD matrix (response x shock).
.qb_spill_table <- function(th, by = "variable", variables = NULL){
  if(!is.null(variables)){
    if(any(!variables %in% rownames(th))) stop("Unknown variable(s) in 'variables'.")
    th <- th[variables, variables, drop = FALSE]
    th <- th / rowSums(th)
  }
  if(by == "country"){
    cc <- sapply(strsplit(rownames(th), ".", fixed = TRUE), `[`, 1)
    g <- factor(cc, levels = unique(cc))
    summed <- t(rowsum(t(th), g))                  # sum over shocks within country
    th <- rowsum(summed, g) / as.vector(table(g))  # average over responses within country
  }
  th <- 100 * th
  off <- th; diag(off) <- 0
  FROM <- rowSums(off); TO <- colSums(off)
  tab <- rbind(cbind(th, FROM = FROM), TO = c(TO, sum(TO)), NET = c(TO - FROM, NA))
  attr(tab, "total") <- mean(FROM)
  tab
}
