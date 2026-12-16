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
#' @param x A \code{qbgvar} object.
#' @param draws Number of posterior draws used for each global system (default 1000, or fewer if fewer
#' are available).
#' @param eigen Maximum modulus of the companion matrix eigenvalues; draws above it are discarded.
#' \code{FALSE} keeps all draws.
#' @param tau Quantile levels to stack (default: all in \code{x}).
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
qbgvar_global <- function(x, draws = 1000, eigen = 1.05, tau = x$tau, cores = NULL, verbose = TRUE){
  if(!inherits(x, "qbgvar")) stop("'x' must be a 'qbgvar' object.")
  if(!is.null(x$args$Ex)) stop("Global stacking with truly exogenous variables (Ex) is not supported yet.")
  if(!.is_integer_count(draws, 10)) stop("'draws' must be a whole number of at least 10.")
  tau <- .qb_check_tau(tau)
  if(any(!tau %in% x$tau)) stop("'tau' must be among the quantile levels of the model: ", paste(x$tau, collapse = ", "), ".")
  cores <- .normalize_cores(cores); if(is.null(cores)) cores <- 1L
  trim <- if(isFALSE(eigen)) NULL else if(isTRUE(eigen)) 1.05 else as.numeric(eigen)
  cN <- names(x$quantile); lags <- x$args$lags; pmax <- max(lags)
  designs <- lapply(seq_along(cN), function(cc) .qb_country_design(cc, cN, x$xglobal, x$gW, NULL, lags, x$args$trend))
  if(is.null(x$global)) x$global <- list()
  info <- list()
  for(tt in tau){
    nm <- .qb_tau_names(x$tau)[match(tt, x$tau)]
    avail <- min(vapply(x$quantile, function(q) length(q[[nm]]$sigma[[1]]), numeric(1)))
    S <- min(draws, avail)
    if(S < draws && verbose) message("Only ", avail, " draws available at tau = ", tt, "; using ", S, ".")
    globalpost <- lapply(seq_along(cN), function(cc) .qb_country_store(designs[[cc]], x$quantile[[cc]][[nm]], S, pmax, x$gW[[cc]], x$args$trend))
    names(globalpost) <- cN
    st <- .gvar.stacking.wrapper(xglobal = x$xglobal, plag = pmax, globalpost = globalpost, draws = S, thin = 1,
                                 trend = x$args$trend, eigen = FALSE, trim = NULL, verbose = FALSE, cores = cores)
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
  x$global_info <- do.call(rbind, c(list(x$global_info[!x$global_info$tau %in% tau, , drop = FALSE]), info))
  rownames(x$global_info) <- NULL
  x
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
