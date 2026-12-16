// Skewed t distribution of Azzalini and Capitanio (2003), as used by Adrian, Boyarchenko and
// Giannone (2019): density, distribution function and quantiles. The distribution function has no
// closed form for non-integer degrees of freedom, so it is integrated numerically on the bounded
// variable theta = atan((x - mu)/sigma), which handles heavy tails, with the trapezoid rule on a fine
// grid; quantiles invert it by linear interpolation.

#include <RcppArmadillo.h>
#include <Rmath.h>
using namespace arma;

static inline double dst_one(double x, double mu, double sigma, double alpha, double nu){
  const double z = (x - mu)/sigma;
  return 2.0/sigma*R::dt(z, nu, 0)*R::pt(alpha*z*std::sqrt((nu + 1.0)/(nu + z*z)), nu + 1.0, 1, 0);
}

struct StGrid { vec x, cdf; };

static StGrid st_grid(double mu, double sigma, double alpha, double nu, int n){
  StGrid g; g.x.set_size(n); g.cdf.set_size(n);
  const double lo = -M_PI/2 + 1e-6, hi = M_PI/2 - 1e-6, d = (hi - lo)/(n - 1);
  vec f(n);
  for(int i = 0; i < n; i++){
    const double th = lo + i*d, c = std::cos(th);
    g.x(i) = mu + sigma*std::tan(th);
    f(i) = dst_one(g.x(i), mu, sigma, alpha, nu)*sigma/(c*c);
  }
  g.cdf(0) = 0.0;
  for(int i = 1; i < n; i++) g.cdf(i) = g.cdf(i - 1) + 0.5*(f(i) + f(i - 1))*d;
  g.cdf /= g.cdf(n - 1);
  return g;
}

//' @name skewt_cpp
//' @noRd
// [[Rcpp::export]]
arma::vec dskewt_cpp(const arma::vec& x, double mu, double sigma, double alpha, double nu){
  vec out(x.n_elem);
  for(uword i = 0; i < x.n_elem; i++) out(i) = dst_one(x(i), mu, sigma, alpha, nu);
  return out;
}

//' @name skewt_cpp
//' @noRd
// [[Rcpp::export]]
arma::vec pskewt_cpp(const arma::vec& x, double mu, double sigma, double alpha, double nu, int n = 2001){
  StGrid g = st_grid(mu, sigma, alpha, nu, n);
  vec out(x.n_elem);
  for(uword i = 0; i < x.n_elem; i++){
    if(x(i) <= g.x(0)){ out(i) = 0.0; continue; }
    if(x(i) >= g.x(n - 1)){ out(i) = 1.0; continue; }
    uword j = std::upper_bound(g.x.begin(), g.x.end(), x(i)) - g.x.begin();
    const double w = (x(i) - g.x(j - 1))/(g.x(j) - g.x(j - 1));
    out(i) = (1 - w)*g.cdf(j - 1) + w*g.cdf(j);
  }
  return out;
}

//' @name skewt_cpp
//' @noRd
// [[Rcpp::export]]
arma::vec qskewt_cpp(const arma::vec& p, double mu, double sigma, double alpha, double nu, int n = 2001){
  StGrid g = st_grid(mu, sigma, alpha, nu, n);
  vec out(p.n_elem);
  for(uword i = 0; i < p.n_elem; i++){
    uword j = std::upper_bound(g.cdf.begin(), g.cdf.end(), p(i)) - g.cdf.begin();
    if(j == 0){ out(i) = g.x(0); continue; }
    if(j >= (uword)n){ out(i) = g.x(n - 1); continue; }
    const double w = (p(i) - g.cdf(j - 1))/(g.cdf(j) - g.cdf(j - 1));
    out(i) = (1 - w)*g.x(j - 1) + w*g.x(j);
  }
  return out;
}
