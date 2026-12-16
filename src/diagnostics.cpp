// Convergence diagnostics following Vehtari, Gelman, Simpson, Carpenter and Buerkner (2021,
// Bayesian Analysis): rank-normalized split R-hat (maximum of bulk and folded versions) and
// bulk effective sample size with Geyer's initial monotone sequence estimator.

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>

using namespace arma;

// average ranks (1-based) of all elements of x
static vec average_ranks(const vec& x){
  const uword n = x.n_elem;
  uvec ord = sort_index(x);
  vec r(n);
  uword i = 0;
  while(i < n){
    uword j = i;
    while(j + 1 < n && x(ord(j + 1)) == x(ord(i))) j++;
    double avg = 0.5*((double)i + (double)j) + 1.0;
    for(uword k = i; k <= j; k++) r(ord(k)) = avg;
    i = j + 1;
  }
  return r;
}

// rank-normalize a draws x chains matrix
static mat rank_normalize(const mat& x){
  vec r = average_ranks(vectorise(x));
  const double S = x.n_elem;
  vec z(r.n_elem);
  for(uword i = 0; i < r.n_elem; i++) z(i) = R::qnorm((r(i) - 0.375)/(S + 0.25), 0.0, 1.0, 1, 0);
  return reshape(z, x.n_rows, x.n_cols);
}

static mat split_chains(const mat& x){
  const uword n = x.n_rows, half = n/2;
  return join_rows(x.rows(0, half - 1), x.rows(n - half, n - 1));
}

static double rhat_basic(const mat& s){
  const double n = s.n_rows;
  rowvec means = mean(s, 0);
  double B = n*var(means.t());
  double W = mean(var(s, 0, 0));
  if(!std::isfinite(W) || W <= 0) return 1.0;
  return std::sqrt(((n - 1.0)/n*W + B/n)/W);
}

static double ess_basic(const mat& s){
  const uword n = s.n_rows, m = s.n_cols;
  if(n < 4) return NA_REAL;
  rowvec means = mean(s, 0);
  vec chain_var(m);
  mat centered = s.each_row() - means;
  for(uword c = 0; c < m; c++) chain_var(c) = dot(centered.col(c), centered.col(c))/(n - 1.0);
  const double W = mean(chain_var);
  const double var_plus = W*(n - 1.0)/n + (m > 1 ? var(means.t()) : 0.0);
  if(!std::isfinite(var_plus) || var_plus <= 0) return (double)(n*m);
  auto rho = [&](uword t){
    double acov = 0.0;
    for(uword c = 0; c < m; c++){
      const double* x = centered.colptr(c);
      double a = 0.0;
      for(uword i = 0; i + t < n; i++) a += x[i]*x[i + t];
      acov += a/n;
    }
    acov /= m;
    return 1.0 - (W - acov)/var_plus;
  };
  // Geyer initial positive and monotone sequence
  double sum_pairs = 0.0, prev_pair = R_PosInf;
  uword t = 0;
  while(t + 1 < n){
    double pair = (t == 0 ? 1.0 : rho(t)) + rho(t + 1);
    if(pair < 0) break;
    if(pair > prev_pair) pair = prev_pair;
    sum_pairs += pair; prev_pair = pair;
    t += 2;
  }
  double tau_hat = -1.0 + 2.0*sum_pairs;
  const double S = (double)(n*m);
  tau_hat = std::max(tau_hat, 1.0/std::log10(S));
  return S/tau_hat;
}

//' @name diag_rhat_ess
//' @noRd
// [[Rcpp::export]]
Rcpp::List diag_rhat_ess(const arma::cube& draws){
  // draws: iterations x chains x parameters
  const uword P = draws.n_slices;
  vec rhat(P), ess(P);
  for(uword p = 0; p < P; p++){
    mat x = draws.slice(p);
    if(x.n_rows < 4){ rhat(p) = NA_REAL; ess(p) = NA_REAL; continue; }
    if(x.max() == x.min()){ rhat(p) = 1.0; ess(p) = x.n_elem; continue; }
    mat s = split_chains(x);
    mat z = rank_normalize(s);
    mat folded = abs(s - median(vectorise(s)));
    rhat(p) = std::max(rhat_basic(z), rhat_basic(rank_normalize(folded)));
    ess(p) = ess_basic(z);
  }
  return Rcpp::List::create(Rcpp::_["rhat"] = rhat, Rcpp::_["ess"] = ess);
}
