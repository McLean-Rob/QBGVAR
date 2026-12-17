# Stability-restricted posterior of the quantile GVAR (Section 6.4): posterior projection of every draw
# onto the stable region of its fixed-quantile global system, and the uniform contraction bound rho(Mbar).
suppressPackageStartupMessages(library(QBGVAR))

tau_names <- function(m) QBGVAR:::.qb_tau_names(m$tau)
ndraws <- function(m) length(m$quantile[[1]][[1]]$sigma[[1]])

# spectral radius of the companion matrix of every fixed-quantile system, draw by draw (draws x levels)
radius <- function(m, cores = 1L, taus = m$tau){
  g <- qbgvar_global(m, draws = ndraws(m), eigen = FALSE, tau = taus, cores = cores, verbose = FALSE)
  out <- matrix(NA_real_, ndraws(m), length(m$tau), dimnames = list(NULL, tau_names(m)))
  for(nm in tau_names(m)[match(taus, m$tau)]) out[, nm] <- g$global[[nm]]$stacked.results$F.eigen
  out
}

# the model restricted to draws idx (repeated up to 10 draws, the minimum of qbgvar_global)
subset_draws <- function(m, idx){
  ii <- if(length(idx) < 10) rep(idx, length.out = 10) else idx
  for(cc in seq_along(m$quantile)) for(g in seq_along(m$tau)){
    q <- m$quantile[[cc]][[g]]
    q$beta <- lapply(q$beta, function(b) b[, ii, drop = FALSE]); q$sigma <- lapply(q$sigma, function(v) v[ii])
    q$loglik <- lapply(q$loglik, function(v) v[ii]); q$chain <- q$chain[ii]
    m$quantile[[cc]][[g]] <- q
  }
  m
}
radius_sub <- function(m, idx, cores, taus) radius(subset_draws(m, idx), cores, taus)[seq_along(idx), , drop = FALSE]

# sample means of the regressors of every equation (lags, foreign and contemporaneous domestic variables)
reg_means <- function(m){
  cN <- names(m$quantile)
  lapply(seq_along(cN), function(cc){
    d <- QBGVAR:::.qb_country_design(cc, cN, m$xglobal, m$gW, NULL, m$args$lags, m$args$trend)
    colMeans(cbind(d$X, d$Y))
  })
}
# move the slopes of level g, draw s, to target + lam[s, g] (beta - target), where target is the same draw
# at the median ("median") or zero ("zero"); the intercept is adjusted so that the fitted quantile at the
# sample mean of the regressors is unchanged (the projection changes the dynamics, not the location)
shrink_draws <- function(m0, lam, target = c("median", "zero"), xbar = reg_means(m0)){
  target <- match.arg(target); m <- m0; med <- match(0.5, m$tau)
  for(cc in seq_along(m$quantile)) for(g in seq_along(m$tau)){
    l <- lam[, g]; if(all(l == 1)) next
    q <- m0$quantile[[cc]][[g]]; q0 <- m0$quantile[[cc]][[med]]
    for(e in names(q$beta)){
      rn <- rownames(q$beta[[e]]); rr <- !rn %in% c("cons", "trend")
      B <- q$beta[[e]][rr, , drop = FALSE]
      T0 <- if(target == "median") q0$beta[[e]][rr, , drop = FALSE] else 0 * B
      Bn <- T0 + sweep(B - T0, 2, l, "*")
      q$beta[[e]][rr, ] <- Bn
      q$beta[[e]]["cons", ] <- q$beta[[e]]["cons", ] + colSums((B - Bn) * xbar[[cc]][rn[rr]])
    }
    m$quantile[[cc]][[g]] <- q
  }
  m
}

# posterior projection: returns the projected model, lambda (draws x levels; 1 = untouched), the draws kept,
# kappa (median slopes scaled toward zero, only with median = "scale") and the radii before and after.
# median = "drop": draws whose median system is explosive are discarded (as BGVAR does for the mean model);
# if fewer than min_keep of them are stable, or with median = "scale", their slopes are scaled toward zero.
project_stable <- function(m, rho_bar = 1, steps = 8L, cores = 1L, check = TRUE,
                           median = c("drop", "scale"), min_keep = 0.1){
  median <- match.arg(median)
  S <- ndraws(m); L <- length(m$tau); med <- match(0.5, m$tau); xbar <- reg_means(m)
  r0 <- radius(m, cores)
  keep <- seq_len(S); kappa <- rep(1, S); bad <- which(r0[, med] >= rho_bar)
  if(length(bad) && median == "drop" && (S - length(bad)) >= max(10, min_keep * S)){
    keep <- setdiff(seq_len(S), bad); m <- subset_draws(m, keep); r0k <- r0[keep, , drop = FALSE]; S <- length(keep)
    bad <- integer(0)
  } else r0k <- r0
  if(length(bad)){                                  # step 1 (scale): explosive median draws toward zero
    lo <- rep(0, S); hi <- rep(1, S)
    for(it in seq_len(steps)){
      lam <- matrix(1, S, L); lam[bad, med] <- (lo[bad] + hi[bad]) / 2
      r <- rep(NA_real_, S); r[bad] <- radius_sub(shrink_draws(m, lam, "zero", xbar), bad, cores, 0.5)[, med]
      ok <- r < rho_bar; lo[bad][ok[bad]] <- lam[bad, med][ok[bad]]; hi[bad][!ok[bad]] <- lam[bad, med][!ok[bad]]
    }
    kappa[bad] <- lo[bad]
    m <- shrink_draws(m, matrix(kappa, S, L), "zero", xbar)
  }
  # step 2: other levels toward the (stable) median of the same draw
  r1 <- if(length(bad)) radius(m, cores) else r0k
  lam <- matrix(1, S, L); need <- r1 >= rho_bar; need[, med] <- FALSE
  if(any(need)){
    lo <- matrix(0, S, L); hi <- matrix(1, S, L)
    for(it in seq_len(steps)){
      mid <- (lo + hi) / 2; cur <- ifelse(need, mid, 1)
      todo <- m$tau[colSums(need) > 0]; rows <- which(rowSums(need) > 0)
      r <- matrix(NA_real_, S, L); r[rows, ] <- radius_sub(shrink_draws(m, cur, "median", xbar), rows, cores, todo)
      ok <- !is.na(r) & r < rho_bar
      lo[need & ok] <- mid[need & ok]; hi[need & !ok] <- mid[need & !ok]
    }
    lam <- ifelse(need, lo, 1)
    m <- shrink_draws(m, lam, "median", xbar)
  }
  r2 <- if(check) radius(m, cores) else NULL
  list(m = m, lambda = lam, keep = keep, kappa = kappa, radius_before = r0, radius_after = r2)
}

# uniform contraction bound: rho of the entrywise max over levels of |Lambda(tau)| + |H(tau)|
# (global structural form G = I - Lambda), for a set of draws; < 1 implies a negative top Lyapunov
# exponent of the simulated process (slopes clamped beyond the grid) and stability at every level.
contraction_bound <- function(m, draws = 50, cores = 1L){
  g <- qbgvar_global(m, draws = draws, eigen = FALSE, cores = cores, verbose = FALSE)
  nm <- tau_names(m); S <- dim(g$global[[nm[1]]]$stacked.results$A_large)[3]
  sapply(seq_len(S), function(s){
    Mbar <- NULL
    for(n in nm){
      st <- g$global[[n]]$stacked.results
      G <- solve(st$Ginv_large[, , s]); K <- nrow(G)
      A <- st$A_large[, , s]; P <- (ncol(A) - 1) %/% K       # lag blocks first, deterministic terms last
      Lam <- diag(K) - G
      Mk <- abs(Lam); for(p in seq_len(P)) Mk <- Mk + abs(A[, (p - 1) * K + seq_len(K)])
      Mbar <- if(is.null(Mbar)) Mk else pmax(Mbar, Mk)
    }
    max(Mod(eigen(Mbar, only.values = TRUE)$values))
  })
}
