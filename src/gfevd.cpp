// Posterior mean of the generalized forecast error variance decomposition, computed draw by draw
// in parallel without storing per-draw results. Same definitions as BGVAR's gfevd(running = TRUE)
// (R functions .irf.girf.sims, .impulsdtrf and .mk_fevd.sims), so results agree with it.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>
using namespace arma;

static bool gfevd_one(const mat& A, const mat& S, const mat& Ginv, int K, int p, int H, cube& out){
  // impact matrix and scaling as in .irf.girf.sims
  mat invGS = Ginv*S;
  vec d = invGS.diag();
  if(any(d <= 0) || !d.is_finite()) return false;
  rowvec scale = trans(1.0/sqrt(d));
  // moving-average coefficients Phi_h (K x K), Phi_0 = I
  std::vector<mat> Phi(H);
  Phi[0] = eye(K, K);
  for(int h = 1; h < H; h++){
    mat acc(K, K, fill::zeros);
    for(int l = 1; l <= p && l <= h; l++) acc += A.cols((l - 1)*K, l*K - 1)*Phi[h - l];
    Phi[h] = acc;
  }
  mat num(K, K, fill::zeros);
  vec den(K, fill::zeros);
  for(int h = 0; h < H; h++){
    mat irf = Phi[h]*invGS;
    irf.each_row() %= scale;
    mat sq = square(irf);
    num += sq;
    den += sum(sq, 1);
    mat f = num.each_col()/den;
    if(!f.is_finite()) return false;
    out.slice(h) += f;
  }
  return true;
}

struct GfevdWorker : public RcppParallel::Worker {
  const cube& A; const cube& S; const cube& Ginv; const int K, p, H;
  cube sum; double n;
  GfevdWorker(const cube& A_, const cube& S_, const cube& G_, int K_, int p_, int H_)
    : A(A_), S(S_), Ginv(G_), K(K_), p(p_), H(H_), sum(K_, K_, H_, fill::zeros), n(0) {}
  GfevdWorker(const GfevdWorker& o, RcppParallel::Split)
    : A(o.A), S(o.S), Ginv(o.Ginv), K(o.K), p(o.p), H(o.H), sum(o.K, o.K, o.H, fill::zeros), n(0) {}
  void operator()(std::size_t begin, std::size_t end){
    cube tmp(K, K, H);
    for(std::size_t s = begin; s < end; s++){
      tmp.zeros();
      if(gfevd_one(A.slice(s), S.slice(s), Ginv.slice(s), K, p, H, tmp)){ sum += tmp; n += 1; }
    }
  }
  void join(const GfevdWorker& o){ sum += o.sum; n += o.n; }
};

//' @name gfevd_running
//' @noRd
// [[Rcpp::export]]
Rcpp::List gfevd_running(const arma::cube& A_large, const arma::cube& S_large, const arma::cube& Ginv_large,
                         const int plag, const int n_ahead, const int ncores = 1){
  const int K = A_large.n_rows;
  GfevdWorker w(A_large, S_large, Ginv_large, K, plag, n_ahead);
  RcppParallel::parallelReduce(0, A_large.n_slices, w, 1, ncores);
  if(w.n > 0) w.sum /= w.n;
  return Rcpp::List::create(Rcpp::_["fevd"] = w.sum, Rcpp::_["draws_used"] = w.n);
}

// Generalized impulse responses (unit impact on the shocked variable, as BGVAR's irf() with
// ident = "girf") for selected shocks only, draw by draw in parallel. Returns, for each shock,
// a cube responses x horizons x draws. Memory: K x (n_ahead+1) x draws per shock instead of
// BGVAR's K x K x (n_ahead+1) x draws.
struct GirfWorker : public RcppParallel::Worker {
  const cube& A; const cube& S; const cube& Ginv; const uvec& shocks; const vec& scale;
  const int K, p, H; std::vector<cube>& out;
  GirfWorker(const cube& A_, const cube& S_, const cube& G_, const uvec& sh_, const vec& sc_, int K_, int p_, int H_,
             std::vector<cube>& out_) : A(A_), S(S_), Ginv(G_), shocks(sh_), scale(sc_), K(K_), p(p_), H(H_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end){
    for(std::size_t s = begin; s < end; s++){
      mat impact = Ginv.slice(s)*S.slice(s).cols(shocks);      // K x nshock
      // propagate: R_h = sum_l A_l R_{h-l}, R_0 = impact
      std::vector<mat> R(H);
      R[0] = impact;
      for(int h = 1; h < H; h++){
        mat acc(K, shocks.n_elem, fill::zeros);
        for(int l = 1; l <= p && l <= h; l++) acc += A.slice(s).cols((l - 1)*K, l*K - 1)*R[h - l];
        R[h] = acc;
      }
      for(uword j = 0; j < shocks.n_elem; j++){
        const double norm = impact(shocks(j), j);
        for(int h = 0; h < H; h++) out[j].slice(s).col(h) = R[h].col(j)/norm*scale(j);
      }
    }
  }
};

//' @name girf_draws
//' @noRd
// [[Rcpp::export]]
Rcpp::List girf_draws(const arma::cube& A_large, const arma::cube& S_large, const arma::cube& Ginv_large,
                      const int plag, const int nhor, const arma::uvec& shocks, const arma::vec& scale,
                      const int ncores = 1){
  const int K = A_large.n_rows, Sd = A_large.n_slices;
  if(shocks.n_elem != scale.n_elem) Rcpp::stop("girf_draws: shocks and scale differ in length.");
  if(shocks.n_elem > 0 && shocks.max() >= (uword)K) Rcpp::stop("girf_draws: shock index out of range.");
  std::vector<cube> out(shocks.n_elem, cube(K, nhor, Sd, fill::zeros));
  GirfWorker w(A_large, S_large, Ginv_large, shocks, scale, K, plag, nhor, out);
  RcppParallel::parallelFor(0, Sd, w, 1, ncores);
  Rcpp::List res(shocks.n_elem);
  for(uword j = 0; j < shocks.n_elem; j++) res[j] = out[j];
  return res;
}
