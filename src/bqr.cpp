// Bayesian quantile regression for one equation of a country model.
//
// Working likelihood: asymmetric Laplace (ALD) at quantile level tau, written as the
// normal-exponential mixture of Kozumi and Kobayashi (2011, J. Stat. Comput. Simul.):
//   y_t = x_t' beta + theta * v_t + psi * sqrt(sigma * v_t) * u_t,
//   v_t ~ Exp(mean sigma), u_t ~ N(0, 1),
//   theta = (1 - 2 tau) / (tau (1 - tau)),  psi^2 = 2 / (tau (1 - tau)).
// Gibbs steps: beta | v, sigma (Gaussian), v_t | beta, sigma (GIG(1/2, .)),
// sigma | beta, v (inverse gamma), and the shrinkage prior.
//
// Priors on beta (columns flagged in `shrink`):
//   prior = 0: Gaussian N(prior_mean, prior_var) (no shrinkage),
//   prior = 1: Horseshoe, beta_j ~ N(prior_mean_j, lambda_j^2 tau_g^2), with the
//              auxiliary-variable sampler of Makalic and Schmidt (2016, IEEE SPL).
// Columns not flagged in `shrink` (e.g. the intercept) keep N(prior_mean, prior_var).
//
// The caller is expected to pass standardized y and X; see R/qbgvar_country.R.

#include <RcppArmadillo.h>
#include "helper.h"
#include "do_rgig1.h"

using namespace Rcpp;
using namespace arma;

static inline double rinvgamma(double shape, double rate){
  // X ~ IG(shape, rate)  <=>  1/X ~ Gamma(shape, scale = 1/rate)
  return 1.0 / R::rgamma(shape, 1.0 / rate);
}

//' @name bqr_sampler
//' @noRd
// [[Rcpp::export]]
List bqr_sampler(const arma::vec& y, const arma::mat& X, const double tau,
                 const int draws, const int burnin, const int thin,
                 const int prior, const arma::vec& prior_mean, const arma::vec& prior_var,
                 const arma::uvec& shrink, const double a_sigma = 3.0, const double b_sigma = 2.0,
                 Rcpp::Nullable<Rcpp::List> init = R_NilValue, const double fixed_sigma = -1.0){
  const int T = X.n_rows, k = X.n_cols;
  if((int)y.n_elem != T) Rcpp::stop("bqr_sampler: y and X have different numbers of rows.");
  if(tau <= 0.0 || tau >= 1.0) Rcpp::stop("bqr_sampler: tau must lie strictly between 0 and 1.");
  if((int)prior_mean.n_elem != k || (int)prior_var.n_elem != k || (int)shrink.n_elem != k)
    Rcpp::stop("bqr_sampler: prior_mean, prior_var and shrink must have one entry per column of X.");
  if(thin < 1 || draws < thin) Rcpp::stop("bqr_sampler: need draws >= thin >= 1.");

  const double theta = (1.0 - 2.0*tau) / (tau*(1.0 - tau));
  const double psi2  = 2.0 / (tau*(1.0 - tau));
  const uvec idx_s   = find(shrink == 1);
  const int ks       = idx_s.n_elem;

  // initial values: least squares (ridge-stabilised), v_t = sigma = 1
  mat XtX = X.t()*X; XtX.diag() += 1e-6;
  vec beta = solve(XtX, X.t()*y, solve_opts::likely_sympd);
  vec v(T, fill::ones);
  double sigma = fixed_sigma > 0 ? fixed_sigma : 1.0;

  // prior variances actually used in the beta step
  vec V = prior_var;
  // Horseshoe state
  vec lambda2(ks, fill::ones), nu(ks, fill::ones);
  double tau2 = 1.0, xi = 1.0;
  // continue a chain from a stored state (used to extend chains until convergence)
  if(init.isNotNull()){
    Rcpp::List st(init);
    beta = Rcpp::as<arma::vec>(st["beta"]); v = Rcpp::as<arma::vec>(st["v"]); sigma = st["sigma"];
    if(prior == 1 && ks > 0){
      lambda2 = Rcpp::as<arma::vec>(st["lambda2"]); nu = Rcpp::as<arma::vec>(st["nu"]);
      tau2 = st["tau2"]; xi = st["xi"];
    }
    if((int)beta.n_elem != k || (int)v.n_elem != T) Rcpp::stop("bqr_sampler: init has wrong dimensions.");
  }
  if(prior == 1 && ks > 0) V.elem(idx_s) = lambda2 * tau2;

  const int nsave = draws / thin;
  mat beta_store(k, nsave), lambda2_store(ks, prior == 1 ? nsave : 0);
  vec sigma_store(nsave), tau2_store(prior == 1 ? nsave : 0);
  vec loglik_store(nsave);

  const int ntot = burnin + draws;
  int isave = 0;
  for(int irep = 0; irep < ntot; irep++){
    // 1) beta | v, sigma
    vec w = 1.0 / (psi2 * sigma * v);
    mat Xw = X.each_col() % sqrt(w);
    mat precision = Xw.t()*Xw;
    precision.diag() += 1.0 / V;
    vec rhs = X.t()*(w % (y - theta*v)) + prior_mean / V;
    vec z(k); for(int i = 0; i < k; i++) z(i) = R::rnorm(0.0, 1.0);
    beta = sample_gaussian_precision(precision, rhs, z);

    // 2) v_t | beta, sigma ~ GIG(1/2, chi_t, psi_v)
    vec e = y - X*beta;
    const double psi_v = theta*theta/(psi2*sigma) + 2.0/sigma;
    for(int t = 0; t < T; t++){
      double chi = e(t)*e(t)/(psi2*sigma);
      if(chi < 1e-12) chi = 1e-12;
      v(t) = do_rgig1(0.5, chi, psi_v);
      if(v(t) < 1e-12) v(t) = 1e-12;
    }

    // 3) sigma | beta, v ~ IG(a + 3T/2, b + sum v + sum (e - theta v)^2 / (2 psi2 v))
    vec r = e - theta*v;
    // with fixed_sigma > 0 the scale stays fixed: the posterior is then the generalized Bayes posterior
    // exp(-sum rho_tau / sigma) x prior, i.e. learning rate eta = 1 / sigma
    if(fixed_sigma <= 0)
      sigma = rinvgamma(a_sigma + 1.5*T, b_sigma + accu(v) + accu(square(r) / (2.0*psi2*v)));

    // 4) Horseshoe
    if(prior == 1 && ks > 0){
      vec b2 = square(beta.elem(idx_s) - prior_mean.elem(idx_s));
      for(int j = 0; j < ks; j++){
        lambda2(j) = rinvgamma(1.0, 1.0/nu(j) + b2(j)/(2.0*tau2));
        nu(j)      = rinvgamma(1.0, 1.0 + 1.0/lambda2(j));
      }
      tau2 = rinvgamma(0.5*(ks + 1.0), 1.0/xi + accu(b2 / lambda2)/2.0);
      xi   = rinvgamma(1.0, 1.0 + 1.0/tau2);
      V.elem(idx_s) = clamp(lambda2 * tau2, 1e-12, 1e12);
    }

    // store
    if(irep >= burnin && (irep - burnin) % thin == 0 && isave < nsave){
      beta_store.col(isave) = beta;
      sigma_store(isave) = sigma;
      // ALD log-likelihood (check loss), used for diagnostics and model comparison
      vec u = y - X*beta;
      vec check = u % (tau - conv_to<vec>::from(u < 0));
      loglik_store(isave) = T*std::log(tau*(1.0 - tau)/sigma) - accu(check)/sigma;
      if(prior == 1){ lambda2_store.col(isave) = lambda2; tau2_store(isave) = tau2; }
      isave++;
    }
    if(irep % 500 == 0) Rcpp::checkUserInterrupt();
  }
  return List::create(_["beta"] = beta_store, _["sigma"] = sigma_store, _["loglik"] = loglik_store,
                      _["lambda2"] = lambda2_store, _["tau2"] = tau2_store,
                      _["tau"] = tau, _["theta"] = theta, _["psi2"] = psi2,
                      _["state"] = List::create(_["beta"] = beta, _["v"] = v, _["sigma"] = sigma,
                                                _["lambda2"] = lambda2, _["nu"] = nu, _["tau2"] = tau2, _["xi"] = xi));
}
