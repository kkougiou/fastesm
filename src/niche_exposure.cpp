#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// Exact C++17 OpenMP Orthogonal Niche-Relative Climatic Exposure Decomposition
// Given upper-triangular Cholesky factor R of SPD metric A = R^T R (P x P) and
// reference niche centroid mu (length P):
//   d0 = || R (c_i - mu) ||_2,  d1 = || R (f_i - mu) ||_2,  D_i = || R (f_i - c_i) ||_2
//   R_i = d1 - d0               (signed niche distance shift)
//   C_i = sqrt(max(0, D_i^2 - R_i^2))  (angular residual in metric A)
//   E_i = max(0, d1 - B_q)      (niche boundary exceedance)
// [[Rcpp::export(rng = false)]]
List niche_exposure_cpp(NumericMatrix X_cur,
                        NumericMatrix X_fut,
                        NumericVector mu,
                        NumericMatrix R_chol,
                        double boundary_Bq = 0.0,
                        int n_threads = 1) {
  const int N = X_cur.nrow();
  const int P = X_cur.ncol();
  if (P < 1 || X_fut.nrow() != N || X_fut.ncol() != P || mu.size() != P ||
      R_chol.nrow() != P || R_chol.ncol() != P) {
    stop("Dimension mismatch in `niche_exposure_cpp`.");
  }
  if (!std::isfinite(boundary_Bq) || boundary_Bq < 0.0) {
    stop("`boundary_Bq` must be a non-negative finite number.");
  }

  const double* Xc = REAL(X_cur);
  const double* Xf = REAL(X_fut);
  const double* mup = REAL(mu);
  const double* Rc = REAL(R_chol);

  // Copy R_chol to row-major contiguous layout for tight inner loop cache locality
  std::vector<double> R_rm(static_cast<size_t>(P) * static_cast<size_t>(P));
  for (int r = 0; r < P; ++r) {
    for (int c = 0; c < P; ++c) {
      R_rm[static_cast<size_t>(r) * static_cast<size_t>(P) + static_cast<size_t>(c)] =
        Rc[static_cast<size_t>(c) * static_cast<size_t>(P) + static_cast<size_t>(r)];
    }
  }

  NumericVector out_D(N, NA_REAL);
  NumericVector out_R(N, NA_REAL);
  NumericVector out_C(N, NA_REAL);
  NumericVector out_E(N, NA_REAL);
  NumericVector out_Ed(N, NA_REAL);
  NumericVector out_d0(N, NA_REAL);
  NumericVector out_d1(N, NA_REAL);

  double* pD  = REAL(out_D);
  double* pR  = REAL(out_R);
  double* pC  = REAL(out_C);
  double* pE  = REAL(out_E);
  double* pEd = REAL(out_Ed);
  double* pd0 = REAL(out_d0);
  double* pd1 = REAL(out_d1);

  int nt = 1;
#ifdef _OPENMP
  if (N >= 2048) nt = std::min({std::max(1, n_threads), N, omp_get_thread_limit()});
#else
  (void)n_threads;
#endif
  const size_t stride = static_cast<size_t>(P);
  std::vector<double> scratch(static_cast<size_t>(nt) * stride * 3);

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1)
#endif
  {
    int worker = 0;
#ifdef _OPENMP
    worker = omp_get_thread_num();
#endif
    double* dc0 = scratch.data() + static_cast<size_t>(worker) * stride * 3;
    double* dc1 = dc0 + stride;
    double* dfc = dc1 + stride;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < N; ++i) {
      bool ok = true;
      for (int j = 0; j < P; ++j) {
        size_t off = static_cast<size_t>(j) * static_cast<size_t>(N) + static_cast<size_t>(i);
        double cv = Xc[off];
        double fv = Xf[off];
        if (!std::isfinite(cv) || !std::isfinite(fv)) { ok = false; break; }
        dc0[static_cast<size_t>(j)] = cv - mup[j];
        dc1[static_cast<size_t>(j)] = fv - mup[j];
        dfc[static_cast<size_t>(j)] = fv - cv;
      }
      if (!ok) continue;

      double s0 = 0.0, s1 = 0.0, sd = 0.0;
      for (int r = 0; r < P; ++r) {
        const double* row_r = R_rm.data() + static_cast<size_t>(r) * static_cast<size_t>(P);
        double a0 = 0.0, a1 = 0.0, ad = 0.0;
        for (int c = r; c < P; ++c) {
          double rv = row_r[static_cast<size_t>(c)];
          a0 += rv * dc0[static_cast<size_t>(c)];
          a1 += rv * dc1[static_cast<size_t>(c)];
          ad += rv * dfc[static_cast<size_t>(c)];
        }
        s0 += a0 * a0;
        s1 += a1 * a1;
        sd += ad * ad;
      }

      double d0 = std::sqrt(s0);
      double d1 = std::sqrt(s1);
      double D  = std::sqrt(sd);
      double R  = d1 - d0;
      double c2 = sd - R * R;
      double C  = (c2 > 0.0) ? std::sqrt(c2) : 0.0;
      double E0 = (d0 > boundary_Bq) ? (d0 - boundary_Bq) : 0.0;
      double E1 = (d1 > boundary_Bq) ? (d1 - boundary_Bq) : 0.0;

      pd0[i] = d0;
      pd1[i] = d1;
      pD[i]  = D;
      pR[i]  = R;
      pC[i]  = C;
      pE[i]  = E1;
      pEd[i] = E1 - E0;
    }
  }

  return List::create(
    _["displacement"]     = out_D,
    _["niche_shift"]      = out_R,
    _["reconfiguration"]  = out_C,
    _["exceedance"]       = out_E,
    _["exceedance_delta"] = out_Ed,
    _["dist_cur"]         = out_d0,
    _["dist_fut"]         = out_d1
  );
}
