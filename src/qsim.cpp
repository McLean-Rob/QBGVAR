// Simulation of the global quantile system with random quantile levels (distributional responses).
//
// At every horizon each equation draws its own quantile level u ~ U(0, 1); its coefficients are
// linearly interpolated between the two estimated quantile levels around u (clamped at the ends of
// the grid). Because the weakly exogenous (star) variables enter contemporaneously, each step solves
//   G(u) y_t = sum_p H_p(u) y_{t-p} + c(u)
// for the global vector. A scenario differs from the baseline only in the quantile level of one
// equation (type 0, "quantile scenario") or in an additive impulse to one equation (type 1); both use
// the same uniforms (common random numbers), so differences isolate the effect of the scenario.
// Each step is solved by Gauss-Seidel sweeps in the global ordering, which is exact for the recursive
// domestic block and iterates only on the contemporaneous star links (about 15-20 sweeps of O(K^2) on
// eerData to a relative tolerance of 1e-12), with a dense LU solve as fallback.
// Random numbers come from a per-draw 64-bit Mersenne Twister seeded from R, so results do not
// depend on the number of threads.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>
#include <random>
using namespace arma;

struct CountryBlock {
  mat W;              // (M + Mstar) x K link matrix
  uvec rows;          // global rows of the country's variables
  cube B;             // k x M x (Ngrid * S): coefficients on the base regressors
  cube L;             // M x M x (Ngrid * S): contemporaneous domestic coefficients (strictly lower)
  ivec role, lag, idx;// per base regressor: role (0 own lag, 1 star contemporaneous, 2 star lag, 3 cons, 4 trend)
  int M;
};

static inline double dot_raw(const double* a, const double* b, const int n){
  // four accumulators so the compiler can pipeline the loop
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0; int i = 0;
  for(; i + 3 < n; i += 4){ s0 += a[i]*b[i]; s1 += a[i+1]*b[i+1]; s2 += a[i+2]*b[i+2]; s3 += a[i+3]*b[i+3]; }
  for(; i < n; i++) s0 += a[i]*b[i];
  return (s0 + s1) + (s2 + s3);
}
static inline double unif01(std::mt19937_64& g){ return (g() >> 11) * (1.0/9007199254740992.0); }

struct SimWorker : public RcppParallel::Worker {
  const std::vector<CountryBlock>& C; const vec& grid; const mat& init; const int K, p, H, R, S;
  const double t0; const int shock; const vec& theta; const int type; const uvec& periods; const uvec& resp; const bool tails;
  const std::vector<unsigned long long>& seeds;
  cube& out;  // nresp x (H) x (nscen+1) x (S*R) stored as cube (nresp*H) x (nscen+1) x (S*R)
  SimWorker(const std::vector<CountryBlock>& C_, const vec& grid_, const mat& init_, int K_, int p_, int H_, int R_, int S_,
            double t0_, int shock_, const vec& theta_, int type_, const uvec& periods_, const uvec& resp_, bool tails_,
            const std::vector<unsigned long long>& seeds_, cube& out_)
    : C(C_), grid(grid_), init(init_), K(K_), p(p_), H(H_), R(R_), S(S_), t0(t0_), shock(shock_), theta(theta_),
      type(type_), periods(periods_), resp(resp_), tails(tails_), seeds(seeds_), out(out_) {}

  void operator()(std::size_t begin, std::size_t end){
    const int Ng = grid.n_elem, nsc = theta.n_elem;
    for(std::size_t s = begin; s < end; s++){
      // structural global matrices per grid level
      cube Gt(K, K, Ng, fill::zeros), Ht(K*p, K, Ng, fill::zeros);   // transposed: column r = row r
      mat c0(K, Ng, fill::zeros), ctr(K, Ng, fill::zeros);
      for(const CountryBlock& cb : C){
        for(int g = 0; g < Ng; g++){
          const mat& B = cb.B.slice(g + Ng*s);
          const mat& L = cb.L.slice(g + Ng*s);
          for(int j = 0; j < cb.M; j++){
            const uword r = cb.rows(j);
            rowvec grow = cb.W.row(j);
            for(int l = 0; l < j; l++) grow -= L(j, l)*cb.W.row(l);
            rowvec hrow(K*p, fill::zeros);
            for(uword q = 0; q < B.n_rows; q++){
              const double b = B(q, j);
              switch(cb.role(q)){
                case 0: hrow.subvec((cb.lag(q) - 1)*K, cb.lag(q)*K - 1) += b*cb.W.row(cb.idx(q)); break;
                case 1: grow -= b*cb.W.row(cb.M + cb.idx(q)); break;
                case 2: hrow.subvec((cb.lag(q) - 1)*K, cb.lag(q)*K - 1) += b*cb.W.row(cb.M + cb.idx(q)); break;
                case 3: c0(r, g) += b; break;
                case 4: ctr(r, g) += b; break;
              }
            }
            Gt.slice(g).col(r) = grow.t();
            Ht.slice(g).col(r) = hrow.t();
          }
        }
      }
      std::mt19937_64 rng(seeds[s]);
      vec rhs(K), lagvec(K*p), y(K), diag(K);
      uvec gl(K), gh(K); vec wl(K);
      vec ybase(K);
      for(int rpath = 0; rpath < R; rpath++){
        // lag states for baseline (0) and each scenario
        std::vector<mat> state(nsc + 1, init);   // K x p, column l = y_{t-l-1}
        ybase = init.col(0);
        for(int h = 0; h < H; h++){
          vec u(K); for(int k = 0; k < K; k++) u(k) = unif01(rng);
          const bool shock_now = any(periods == (uword)h);
          for(int sc = 0; sc <= nsc; sc++){
            // interpolation weights of every equation
            for(int k = 0; k < K; k++){
              const double uk = (sc > 0 && shock_now && type == 0 && k == shock) ? theta(sc - 1) : u(k);
              int g = 0; double w = 0.0;
              if(Ng == 1){ g = 0; w = 0.0; }
              else if(uk <= grid(0)){
                // lower tail: clamp, or log-linear (exponential-tail) extrapolation of the conditional quantile
                g = 0; w = tails ? std::log(std::max(uk, 1e-12)/grid(0))/std::log(grid(1)/grid(0)) : 0.0;
              }
              else if(uk >= grid(Ng - 1)){
                g = Ng - 2;
                w = tails ? 1.0 + std::log((1 - grid(Ng - 1))/std::max(1 - uk, 1e-12))/std::log((1 - grid(Ng - 2))/(1 - grid(Ng - 1))) : 1.0;
              }
              else { while(g < Ng - 2 && uk >= grid(g + 1)) g++; w = (uk - grid(g))/(grid(g + 1) - grid(g)); }
              gl(k) = g; gh(k) = (Ng == 1) ? 0 : g + 1; wl(k) = w;
            }
            lagvec = vectorise(state[sc]);
            const double* lv = lagvec.memptr();
            for(int k = 0; k < K; k++){
              const double w = wl(k);
              const double a = dot_raw(Ht.slice(gl(k)).colptr(k), lv, K*p);
              const double b = (w != 0) ? dot_raw(Ht.slice(gh(k)).colptr(k), lv, K*p) : 0.0;
              rhs(k) = (1 - w)*(a + c0(k, gl(k)) + ctr(k, gl(k))*(t0 + h)) + w*(b + c0(k, gh(k)) + ctr(k, gh(k))*(t0 + h));
              diag(k) = (1 - w)*Gt.slice(gl(k))(k, k) + w*Gt.slice(gh(k))(k, k);
            }
            if(sc > 0 && shock_now && type == 1) rhs(shock) += theta(sc - 1);
            // Gauss-Seidel in the global ordering: exact for the recursive domestic block, iterative only for the
            // contemporaneous star links. Warm start: the current baseline for scenarios, the last value for it.
            y = ybase;
            bool ok = false;
            double* yp = y.memptr();
            for(int it = 0; it < 100; it++){
              double dmax = 0.0, ymax = 0.0;
              for(int k = 0; k < K; k++){
                const double w = wl(k);
                const double old = yp[k];
                double gy = (1 - w)*dot_raw(Gt.slice(gl(k)).colptr(k), yp, K);
                if(w != 0) gy += w*dot_raw(Gt.slice(gh(k)).colptr(k), yp, K);
                gy -= diag(k)*old;
                const double nv = (rhs(k) - gy)/diag(k);
                yp[k] = nv;
                dmax = std::max(dmax, std::fabs(nv - old)); ymax = std::max(ymax, std::fabs(nv));
              }
              if(!std::isfinite(dmax) || dmax > 1e12*(1 + ymax)) break;
              if(dmax <= 1e-12*(1 + ymax)){ ok = true; break; }
            }
            if(!ok){
              // fall back to a dense solve
              mat Gu(K, K);
              for(int k = 0; k < K; k++) Gu.row(k) = ((1 - wl(k))*Gt.slice(gl(k)).col(k) + wl(k)*Gt.slice(gh(k)).col(k)).t();
              ok = solve(y, Gu, rhs, solve_opts::no_approx);
            }
            if(!ok || !y.is_finite()) y.fill(datum::nan);
            if(sc == 0 && y.is_finite()) ybase = y;
            for(uword i = 0; i < resp.n_elem; i++) out(i + resp.n_elem*h, sc, s*R + rpath) = y(resp(i));
            if(p > 1) state[sc].cols(1, p - 1) = state[sc].cols(0, p - 2);
            state[sc].col(0) = y;
          }
        }
      }
    }
  }
};

//' @name qsim_cpp
//' @noRd
// [[Rcpp::export]]
arma::cube qsim_cpp(const Rcpp::List& countries, const arma::vec& grid, const arma::mat& init, const int plag,
                    const int nhor, const int paths, const int ndraws, const double t0, const int shock,
                    const arma::vec& theta, const int type, const arma::uvec& periods, const arma::uvec& resp,
                    const Rcpp::NumericVector& seeds, const int ncores = 1, const bool tails = true){
  const int K = init.n_rows;
  std::vector<CountryBlock> C(countries.size());
  for(int i = 0; i < countries.size(); i++){
    Rcpp::List ci = countries[i];
    C[i].W = Rcpp::as<mat>(ci["W"]);
    C[i].rows = Rcpp::as<uvec>(ci["rows"]);
    C[i].B = Rcpp::as<cube>(ci["B"]);
    C[i].L = Rcpp::as<cube>(ci["L"]);
    C[i].role = Rcpp::as<ivec>(ci["role"]);
    C[i].lag = Rcpp::as<ivec>(ci["lag"]);
    C[i].idx = Rcpp::as<ivec>(ci["idx"]);
    C[i].M = C[i].rows.n_elem;
    if((int)C[i].W.n_cols != K) Rcpp::stop("qsim_cpp: link matrix has the wrong number of columns.");
    if((int)C[i].B.n_slices != (int)grid.n_elem*ndraws) Rcpp::stop("qsim_cpp: coefficient draws do not match grid x draws.");
  }
  if((int)init.n_cols != plag) Rcpp::stop("qsim_cpp: init must have plag columns.");
  std::vector<unsigned long long> sd(ndraws);
  for(int s = 0; s < ndraws; s++) sd[s] = (unsigned long long)seeds[s];
  cube out(resp.n_elem*nhor, theta.n_elem + 1, (uword)ndraws*paths, fill::zeros);
  SimWorker w(C, grid, init, K, plag, nhor, paths, ndraws, t0, shock, theta, type, periods, resp, tails, sd, out);
  RcppParallel::parallelFor(0, ndraws, w, 1, ncores);
  return out;
}
