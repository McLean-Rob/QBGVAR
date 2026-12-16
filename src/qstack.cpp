// Reduced form of a recursive country quantile model, draw by draw.
//
// Structural form (equation j conditions on the contemporaneous domestic variables before j):
//   A0 y_t = B' x_t + e_t,  A0 = I - L, L strictly lower triangular,
// with B (k x M) the coefficients on the predetermined and weakly exogenous regressors.
// Reduced form:  y_t = C' x_t + u_t,  C = B A0^{-T},  u_t = A0^{-1} e_t,
//   Sigma_u = A0^{-1} Sigma_e A0^{-T},  Sigma_e = sample covariance of the structural residuals.

#include <RcppArmadillo.h>
using namespace arma;

//' @name qb_reduced_form
//' @noRd
// [[Rcpp::export]]
Rcpp::List qb_reduced_form(const arma::mat& Y, const arma::mat& X, const arma::cube& B, const arma::cube& L){
  const uword M = Y.n_cols, k = X.n_cols, S = B.n_slices, T = Y.n_rows;
  if(B.n_rows != k || B.n_cols != M || L.n_rows != M || L.n_cols != M || L.n_slices != S || X.n_rows != T)
    Rcpp::stop("qb_reduced_form: dimension mismatch.");
  cube C(k, M, S), Sigma(M, M, S);
  for(uword s = 0; s < S; s++){
    mat Ls = trimatl(L.slice(s)); Ls.diag().zeros();
    mat A0 = eye(M, M) - Ls;
    mat E  = Y*A0.t() - X*B.slice(s);
    mat Se = cov(E);
    mat A0inv = inv(trimatl(A0));
    C.slice(s) = B.slice(s)*A0inv.t();
    Sigma.slice(s) = A0inv*Se*A0inv.t();
  }
  return Rcpp::List::create(Rcpp::_["C"] = C, Rcpp::_["Sigma"] = Sigma);
}
