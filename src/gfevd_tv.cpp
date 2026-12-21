// Time-varying GFEVD of the mean model with stochastic volatility: for every period t the
// generalized FEVD at horizon H is computed with the period's covariance S_t and averaged over
// posterior draws of the coefficients. The moving-average matrices Phi_h Ginv are computed once
// per draw and reused for every period, so the cost is O(H K^3) per draw and period.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>
using namespace arma;

struct GfevdTvWorker : public RcppParallel::Worker {
  const cube& A; const cube& Ginv; const cube& St; const int K, p, H, T;
  cube sum; vec n;
  GfevdTvWorker(const cube& A_, const cube& G_, const cube& S_, int K_, int p_, int H_)
    : A(A_), Ginv(G_), St(S_), K(K_), p(p_), H(H_), T(S_.n_slices), sum(K_, K_, S_.n_slices, fill::zeros), n(S_.n_slices, fill::zeros) {}
  GfevdTvWorker(const GfevdTvWorker& o, RcppParallel::Split)
    : A(o.A), Ginv(o.Ginv), St(o.St), K(o.K), p(o.p), H(o.H), T(o.T), sum(o.K, o.K, o.T, fill::zeros), n(o.T, fill::zeros) {}
  void operator()(std::size_t begin, std::size_t end){
    for(std::size_t s = begin; s < end; s++){
      const mat& As = A.slice(s);
      std::vector<mat> Phi(H), Psi(H);
      Phi[0] = eye(K, K);
      for(int h = 1; h < H; h++){
        mat acc(K, K, fill::zeros);
        for(int l = 1; l <= p && l <= h; l++) acc += As.cols((l - 1)*K, l*K - 1)*Phi[h - l];
        Phi[h] = acc;
      }
      for(int h = 0; h < H; h++) Psi[h] = Phi[h]*Ginv.slice(s);
      for(int t = 0; t < T; t++){
        const mat& S = St.slice(t);
        vec d = (Ginv.slice(s)*S).eval().diag();
        if(any(d <= 0) || !d.is_finite()) continue;
        rowvec scale = trans(1.0/sqrt(d));
        mat num(K, K, fill::zeros);
        for(int h = 0; h < H; h++){
          mat irf = Psi[h]*S;
          irf.each_row() %= scale;
          num += square(irf);
        }
        vec den = sum_rows(num);
        mat f = num.each_col()/den;
        if(!f.is_finite()) continue;
        sum.slice(t) += f; n(t) += 1;
      }
    }
  }
  static vec sum_rows(const mat& m){ return arma::sum(m, 1); }
  void join(const GfevdTvWorker& o){ sum += o.sum; n += o.n; }
};

//' @name gfevd_tv
//' @noRd
// [[Rcpp::export]]
Rcpp::List gfevd_tv(const arma::cube& A_large, const arma::cube& Ginv_large, const arma::cube& S_t,
                    const int plag, const int n_ahead, const int ncores = 1){
  const int K = A_large.n_rows;
  if((int)S_t.n_rows != K || (int)S_t.n_cols != K) Rcpp::stop("gfevd_tv: S_t must be K x K x T.");
  GfevdTvWorker w(A_large, Ginv_large, S_t, K, plag, n_ahead);
  RcppParallel::parallelReduce(0, A_large.n_slices, w, 1, ncores);
  for(uword t = 0; t < S_t.n_slices; t++) if(w.n(t) > 0) w.sum.slice(t) /= w.n(t);
  return Rcpp::List::create(Rcpp::_["fevd"] = w.sum, Rcpp::_["draws_used"] = w.n);
}
