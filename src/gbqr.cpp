// Generalized Bayesian quantile regression (Hardy and Korobilis, 2026, single-quantile case):
// the posterior is exp(-eta * sum_t rho_tau(y_t - x_t'b)) x N(b | m, diag(v)), with no working
// likelihood and no latent variables. The learning rate eta is calibrated so that the Laplace
// approximation of the posterior marginal variances, n[eta n J + P]^{-1}_jj, matches the penalized
// sandwich (J + P/n)^{-1} I (J + P/n)^{-1} coordinate by coordinate, with J the
// kernel estimate (Powell, 1991, with a Gaussian kernel) of the curvature and I the Newey-West estimate of the score covariance,
// both at the ridge quantile regression estimate. Since exp(-eta rho_tau(u)) is the asymmetric Laplace
// kernel with scale 1/eta, the posterior is sampled with the Kozumi-Kobayashi Gibbs sampler of
// bqr_sampler() with the scale fixed at 1/eta (no Metropolis step, so mixing is as good as with ALD).

#include <RcppArmadillo.h>
#include <Rmath.h>
using namespace arma;

// Ridge quantile regression by majorize-minimize (Hunter and Lange, 2000).
static vec ridge_qr(const vec& y, const mat& X, double tau, const vec& m, const vec& pprec){
  const uword k = X.n_cols;
  vec b = solve(X.t()*X + diagmat(pprec), X.t()*y + pprec % m);
  const double eps = 1e-6*std::max(1.0, stddev(y));
  for(int it = 0; it < 500; it++){
    vec r = y - X*b;
    vec w = 1.0/(abs(r) + eps);
    mat A = 0.5*X.t()*(X.each_col() % w);
    A.diag() += pprec;
    vec rhs = 0.5*X.t()*(w % y) + (tau - 0.5)*sum(X, 0).t() + pprec % m;
    vec bn = solve(A, rhs);
    const double ch = max(abs(bn - b));
    b = bn;
    if(ch < 1e-10*(1 + max(abs(b)))) break;
  }
  (void)k;
  return b;
}

//' @name gbqr_eta
//' @noRd
// [[Rcpp::export]]
Rcpp::List gbqr_eta(const arma::vec& y, const arma::mat& X, const double tau, const arma::vec& prior_mean,
                    const arma::vec& prior_var, int hac_lags = -1){
  const int n = X.n_rows, k = X.n_cols;
  const vec P = 1.0/prior_var;
  vec b; double eta;
  // 1. ridge quantile regression and residuals
  b = ridge_qr(y, X, tau, prior_mean, P);
  vec u = y - X*b;
  // 2. curvature by a kernel estimate (Powell, 1991) with the Hall-Sheather bandwidth
  const double z = R::qnorm(1 - 0.05/2, 0, 1, 1, 0), q = R::qnorm(tau, 0, 1, 1, 0);
  double hb = std::pow(n, -1.0/3)*std::pow(z, 2.0/3)*std::pow(1.5*std::pow(R::dnorm(q, 0, 1, 0), 2)/(2*q*q + 1), 1.0/3);
  hb = std::min(hb, std::min(tau, 1 - tau)*0.99);
  // Bandwidth in residual units as in Koenker (2005, sec. 3.4.2) and quantreg's "ker" option: the
  // probability bandwidth mapped through the normal quantile function and a robust residual scale. In
  // short samples quantile regression fits k residuals exactly to zero, which makes bandwidths read off
  // the empirical residual quantiles collapse; the scale is therefore corrected for the k fitted points.
  vec us = sort(u);
  auto qtl = [&](double p){ double pos = p*(n - 1); int i = (int)std::floor(pos); double w = pos - i;
                            return (i + 1 < n) ? (1 - w)*us(i) + w*us(i + 1) : us(n - 1); };
  double sc = std::min(stddev(u), (qtl(0.75) - qtl(0.25))/1.349);
  if(!(sc > 0)) sc = stddev(u);
  if(!(sc > 0)) sc = 1.0;
  sc *= std::sqrt((double)n/std::max(1, n - k));
  double h = (R::qnorm(tau + hb, 0, 1, 1, 0) - R::qnorm(tau - hb, 0, 1, 1, 0))*sc;
  // Gaussian kernel rather than the uniform one: every residual gets some weight, so J keeps full rank
  // in short samples at tail quantiles, where few residuals fall inside the window.
  // The k residuals that quantile regression interpolates (zero up to the MM tolerance) carry no
  // information on the density at zero and would inflate it; they are left out of the average.
  uvec nz = find(abs(u) > 1e-4*sc);
  if(nz.n_elem < (uword)k + 1) nz = regspace<uvec>(0, n - 1);
  vec un = u.elem(nz);
  mat Xn = X.rows(nz);
  vec kw = exp(-0.5*square(un/h))/(h*std::sqrt(2*M_PI));
  mat J = Xn.t()*(Xn.each_col() % kw)/nz.n_elem;
  // 3. Newey-West covariance of the scores x_i (tau - 1{u_i < 0})
  mat S = X.each_col() % (tau - conv_to<vec>::from(u < 0));
  if(hac_lags < 0) hac_lags = (int)std::floor(4*std::pow(n/100.0, 2.0/9));
  mat I = S.t()*S/n;
  for(int l = 1; l <= hac_lags; l++){
    mat G = S.rows(l, n - 1).t()*S.rows(0, n - 1 - l)/n;
    I += (1 - l/(hac_lags + 1.0))*(G + G.t());
  }
  // 4. learning rate by diagonal variance matching (log-scale golden section). The discrepancy is
  //    sum_j log(d_j / t_j)^2 rather than sum_j (d_j / t_j - 1)^2: the squared ratio penalizes too wide
  //    posteriors without bound but too narrow ones by at most one per coefficient, so with collinear
  //    regressors (near-null directions of J, where d_j is large unless eta is huge) it drives eta up until
  //    every other coefficient is far too precise. On the log scale both errors count alike; with a flat
  //    prior the solution is the geometric mean of [J^{-1}]_jj / t_j. With D = diag(P) and
  //    D^{-1/2} J D^{-1/2} = Q diag(lambda) Q', [eta n J + P]^{-1} = D^{-1/2} Q diag(1/(eta n lambda + 1)) Q' D^{-1/2},
  //    which stays well defined when J is rank deficient (few residuals near zero in short samples).
  vec Dm = 1.0/sqrt(P);
  mat K = J.each_col() % Dm; K.each_row() %= Dm.t();
  vec lam; mat Q;
  eig_sym(lam, Q, symmatu(K));
  lam = clamp(lam, 0.0, datum::inf);
  mat DQ = Q.each_col() % Dm;                          // D^{-1/2} Q
  mat DQ2 = square(DQ);
  mat Jpi = DQ*diagmat(1.0/(lam + 1.0/n))*DQ.t();       // (J + P/n)^{-1}
  vec t = diagvec(Jpi*I*Jpi);
  t = clamp(t, 1e-12*std::max(1e-300, max(t)), datum::inf);
  auto obj = [&](double le){
    vec d = n*(DQ2*(1.0/(std::exp(le)*n*lam + 1.0)));
    return accu(square(log(d/t)));
  };
  double a = -12, c = 12, gr = (std::sqrt(5.0) - 1)/2;
  double x1 = c - gr*(c - a), x2 = a + gr*(c - a), f1 = obj(x1), f2 = obj(x2);
  for(int it = 0; it < 100; it++){
    if(f1 < f2){ c = x2; x2 = x1; f2 = f1; x1 = c - gr*(c - a); f1 = obj(x1); }
    else{ a = x1; x1 = x2; f1 = f2; x2 = a + gr*(c - a); f2 = obj(x2); }
  }
  eta = std::exp(0.5*(a + c));
  return Rcpp::List::create(Rcpp::_["eta"] = eta, Rcpp::_["beta"] = b, Rcpp::_["hac_lags"] = hac_lags,
                            Rcpp::_["bandwidth"] = h);
}
