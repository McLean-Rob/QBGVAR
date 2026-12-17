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

# move the non-intercept coefficients of level g, draw s, to target + lam[s, g] (beta - target);
# target = the same draw at the median ("median") or zero ("zero")
shrink_draws <- function(m0, lam, target = c("median", "zero")){
  target <- match.arg(target); m <- m0; med <- match(0.5, m$tau)
  for(cc in seq_along(m$quantile)) for(g in seq_along(m$tau)){
    l <- lam[, g]; if(all(l == 1)) next
    q <- m0$quantile[[cc]][[g]]; q0 <- m0$quantile[[cc]][[med]]
    for(e in names(q$beta)){
      rr <- rownames(q$beta[[e]]) != "cons"
      B <- q$beta[[e]][rr, , drop = FALSE]
      T0 <- if(target == "median") q0$beta[[e]][rr, , drop = FALSE] else 0 * B
      q$beta[[e]][rr, ] <- T0 + sweep(B - T0, 2, l, "*")
    }
    m$quantile[[cc]][[g]] <- q
  }
  m
}

# posterior projection: returns the projected model, lambda (draws x levels; 1 = untouched),
# kappa (median draws scaled toward zero) and the radii before and after
project_stable <- function(m, rho_bar = 1, steps = 8L, cores = 1L, check = TRUE){
  S <- ndraws(m); L <- length(m$tau); med <- match(0.5, m$tau)
  r0 <- radius(m, cores)
  # step 1: explosive median draws, slopes scaled toward zero by kappa
  kappa <- rep(1, S); bad <- which(r0[, med] >= rho_bar)
  if(length(bad)){
    lo <- rep(0, S); hi <- rep(1, S)
    for(it in seq_len(steps)){
      lam <- matrix(1, S, L); lam[bad, med] <- (lo[bad] + hi[bad]) / 2
      r <- radius(shrink_draws(m, lam, "zero"), cores, 0.5)[, med]
      ok <- r < rho_bar; lo[bad][ok[bad]] <- lam[bad, med][ok[bad]]; hi[bad][!ok[bad]] <- lam[bad, med][!ok[bad]]
    }
    kappa[bad] <- lo[bad]
    lam <- matrix(1, S, L); lam[, med] <- kappa
    # scale every level's slopes by the same factor, so the median target is the scaled median
    lamall <- matrix(kappa, S, L)
    m <- shrink_draws(m, lamall, "zero")
  }
  # step 2: other levels toward the (projected) median draw
  r1 <- radius(m, cores); lam <- matrix(1, S, L)
  need <- r1 >= rho_bar; need[, med] <- FALSE
  if(any(need)){
    lo <- matrix(0, S, L); hi <- matrix(1, S, L)
    for(it in seq_len(steps)){
      mid <- (lo + hi) / 2; cur <- ifelse(need, mid, 1)
      todo <- m$tau[colSums(need) > 0]
      r <- radius(shrink_draws(m, cur, "median"), cores, todo)
      ok <- !is.na(r) & r < rho_bar
      lo[need & ok] <- mid[need & ok]; hi[need & !ok] <- mid[need & !ok]
    }
    lam <- ifelse(need, lo, 1)
    m <- shrink_draws(m, lam, "median")
  }
  r2 <- if(check) radius(m, cores) else NULL
  list(m = m, lambda = lam, kappa = kappa, radius_before = r0, radius_after = r2)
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
