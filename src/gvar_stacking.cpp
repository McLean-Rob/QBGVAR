// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>
#include <stdlib.h>
#include "helper.h"

using namespace Rcpp;
using namespace arma;


// QBGVAR: spectral radius of the companion matrix for each draw, computed in parallel.
// No R API is touched inside the worker, so it is safe to run on RcppParallel threads.
struct SpectralRadiusWorker : public RcppParallel::Worker {
  const arma::cube& F; const int bigK; const int plag; arma::vec& out;
  SpectralRadiusWorker(const arma::cube& F_, int bigK_, int plag_, arma::vec& out_) : F(F_), bigK(bigK_), plag(plag_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end){
    for(std::size_t irep = begin; irep < end; irep++){
      arma::mat MM(bigK*plag, bigK*plag, arma::fill::zeros);
      MM.submat(0,0,bigK-1,bigK*plag-1) = F.slice(irep);
      if(plag>1) MM.submat(bigK,0,bigK*plag-1,bigK*plag-bigK-1).eye();
      arma::cx_vec eigval = arma::eig_gen(MM);
      out(irep) = arma::abs(eigval).max();
    }
  }
};

//' @name gvar_stacking
//' @noRd
//[[Rcpp::export]]
List gvar_stacking(const arma::mat xglobal, const int plag, const Rcpp::List globalpost, const int draws, const int thin,
                   const bool trend, const bool eigen, const bool verbose, const int ncores = 1) {
  //----------------------------------------------------------------------------------------------------------------------
  // GET INPUTS
  //----------------------------------------------------------------------------------------------------------------------
  // QBGVAR: BGVAR 2.7.0 converted every country's full posterior store from R to Armadillo
  // inside the draw loop (once per draw and country) and grew G, S and H with join_* calls.
  // Here each store is converted once, before the loop, and the global matrices are filled
  // block-wise. The algebra and the order of operations are unchanged, so results are identical.
  const int bigK = xglobal.n_cols;
  const int N = globalpost.size();
  
  const int thindraws = draws/thin;
  vec F_eigen(thindraws, fill::zeros);
  
  int number_determinants = 1; // cons
  if(trend){number_determinants += 1;}
  
  arma::cube A_large(bigK,bigK*plag+number_determinants,thindraws);
  arma::cube S_large(bigK,bigK,thindraws);
  arma::cube Ginv_large(bigK,bigK,thindraws);
  arma::cube F_large(bigK,bigK*plag,thindraws);
  
  // convert country stores once
  std::vector<arma::cube> Lambda0_c(N), Sigma_c(N);
  std::vector<arma::mat> a0_c(N), a1_c(N), W_c(N);
  std::vector<std::vector<arma::cube> > Phi_c(N), Lambda_c(N);
  std::vector<int> M_c(N), row_c(N);
  int row = 0;
  for(int cc = 0; cc < N; cc++){
    Rcpp::List VAR   = globalpost[cc];
    arma::mat Y      = VAR["Y"];
    M_c[cc]          = Y.n_cols;
    row_c[cc]        = row;
    row             += M_c[cc];
    W_c[cc]          = Rcpp::as<arma::mat>(VAR["W"]);
    Rcpp::List store = VAR["store"];
    Rcpp::List Phi   = store["Phistore"];
    Rcpp::List Lambda= store["Lambdastore"];
    Lambda0_c[cc]    = Rcpp::as<arma::cube>(store["Lambda0store"]);
    Sigma_c[cc]      = Rcpp::as<arma::cube>(store["SIGMAmed_store"]);
    a0_c[cc]         = Rcpp::as<arma::mat>(store["a0store"]);
    if(trend) a1_c[cc] = Rcpp::as<arma::mat>(store["a1store"]);
    Phi_c[cc].resize(plag); Lambda_c[cc].resize(plag);
    for(int pp = 0; pp < plag; pp++){
      Phi_c[cc][pp]    = Rcpp::as<arma::cube>(Phi[pp]);
      Lambda_c[cc][pp] = Rcpp::as<arma::cube>(Lambda[pp]);
    }
  }
  if(row != bigK) Rcpp::stop("gvar_stacking: country models do not add up to the number of global variables.");
  
  arma::mat G(bigK, bigK), S(bigK, bigK);
  arma::vec a0(bigK), a1(bigK);
  std::vector<arma::mat> H(plag, arma::mat(bigK, bigK));
  //---------------------------------------------------------------------------------------------
  for(int irep = 0; irep < thindraws; irep++){
    S.zeros();
    for(int cc = 0; cc < N; cc++){
      const int M = M_c[cc], r0 = row_c[cc], r1 = row_c[cc] + M_c[cc] - 1;
      arma::mat A0 = join_rows(eye(M,M), -Lambda0_c[cc].slice(irep).t());
      G.rows(r0, r1) = A0*W_c[cc];
      a0.subvec(r0, r1) = a0_c[cc].col(irep);
      if(trend) a1.subvec(r0, r1) = a1_c[cc].col(irep);
      S.submat(r0, r0, r1, r1) = Sigma_c[cc].slice(irep);
      for(int pp = 0; pp < plag; pp++){
        H[pp].rows(r0, r1) = join_rows(Phi_c[cc][pp].slice(irep).t(), Lambda_c[cc][pp].slice(irep).t())*W_c[cc];
      }
    }
    
    mat Ginv = G.i();
    arma::mat F(bigK, bigK*plag), A(bigK, bigK*plag+number_determinants);
    for(int pp=0; pp < plag; pp++){
      arma::mat temp = Ginv*H[pp];
      F.cols(pp*bigK, (pp+1)*bigK-1) = temp;
      A.cols(pp*bigK, (pp+1)*bigK-1) = temp;
    }
    A.col(bigK*plag) = Ginv*a0;
    if(trend){A.col(bigK*plag+1) = Ginv*a1;}
    
    // save
    F_large.slice(irep) = F;
    A_large.slice(irep) = A;
    S_large.slice(irep) = S;
    Ginv_large.slice(irep) = Ginv;
  
    // check user interruption
    if(irep % 200 == 0)
      Rcpp::checkUserInterrupt();
  }
  //---------------------------------------------------------------------------------------------
  if(eigen){
    SpectralRadiusWorker worker(F_large, bigK, plag, F_eigen);
    RcppParallel::parallelFor(0, thindraws, worker, 1, ncores);
  }
  return List::create(Named("F_large")=F_large,
                      Named("S_large")=S_large,
                      Named("Ginv_large")=Ginv_large,
                      Named("A_large")=A_large,
                      Named("F_eigen")=F_eigen);
}

//' @name globalLik
//' @noRd
//[[Rcpp::export]]
List globalLik(const SEXP Y_in, const SEXP X_in, const arma::cube A_in, const arma::cube S_in, const arma::cube Ginv_in, const SEXP thindraws_in){
  //----------------------------------------------------------------------------------------------------------------------
  // GET INPUTS
  //----------------------------------------------------------------------------------------------------------------------
  NumericMatrix Yr(Y_in);
  NumericMatrix Xr(X_in);
  int bigT = Yr.nrow(), bigK = Yr.ncol(), bigKK = Xr.ncol();
  mat Y(Yr.begin(), bigT, bigK, false);
  mat X(Xr.begin(), bigT, bigKK, false);
  
  const int thindraws  = as<int>(thindraws_in);
  vec globalLik(thindraws, fill::zeros);
  //----------------------------------------------------------------------------------------------------------------------
  // Evaluate density
  //----------------------------------------------------------------------------------------------------------------------
  for(int irep = 0; irep < thindraws; irep++){
    mat A       = A_in.slice(irep);
    mat S       = S_in.slice(irep);
    mat Ginv    = Ginv_in.slice(irep);
    mat Sig     = Ginv*S*Ginv.t();
    mat mean    = X*A.t();
    vec logLik  = dmvnrm_arma_fast(Y, mean, Sig, true);
    globalLik.row(irep) = sum(logLik);
  }
  return List::create(Named("globalLik")=globalLik);
}
