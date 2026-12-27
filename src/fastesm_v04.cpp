#include <Rcpp.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <numeric>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace fesm4 {

struct Xoshiro256 {
  uint64_t s[4];
  static inline uint64_t splitmix64(uint64_t& x) noexcept {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  explicit Xoshiro256(uint64_t seed = 1ULL) noexcept {
    for (int i = 0; i < 4; ++i) s[i] = splitmix64(seed);
  }
  static inline uint64_t rotl(uint64_t x, int k) noexcept {
    return (x << k) | (x >> (64 - k));
  }
  inline uint64_t next_u64() noexcept {
    const uint64_t res = rotl(s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl(s[3], 45);
    return res;
  }
  inline double next_unif01() noexcept {
    return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
  }
  inline uint64_t next_below(uint64_t bound) noexcept {
    if (bound <= 1ULL) return 0ULL;
    uint64_t thr = (-bound) % bound;
    for (;;) {
      uint64_t r = next_u64();
      if (r >= thr) return r % bound;
    }
  }
};

static inline double haversine_m(double lon1, double lat1, double lon2, double lat2) noexcept {
  constexpr double D2R = 0.017453292519943295769;
  constexpr double R_M = 6371008.8;
  double dlat = (lat2 - lat1) * D2R;
  double dlon = (lon2 - lon1) * D2R;
  double s1 = std::sin(0.5 * dlat);
  double s2 = std::sin(0.5 * dlon);
  double a = s1 * s1 + std::cos(lat1 * D2R) * std::cos(lat2 * D2R) * s2 * s2;
  if (a > 1.0) a = 1.0;
  return 2.0 * R_M * std::asin(std::sqrt(a));
}

// Symmetric exact integer supercover line-of-sight strong-barrier check
// between cell centers (r0,c0) and (r1,c1).
// Guarantees hits(A, B) == hits(B, A) identically AND blocks diagonal corner-cutting
// whenever both orthogonal flanking cells at a corner crossing are strong barriers (code == 2).
static inline bool supercover_hits_strong_barrier(int r0, int c0, int r1, int c1,
                                                  const int* bar, int H, int W) noexcept {
  if (r0 < 0 || r0 >= H || c0 < 0 || c0 >= W || r1 < 0 || r1 >= H || c1 < 0 || c1 >= W) {
    return true;
  }
  const size_t W64 = static_cast<size_t>(W);
  // Canonicalize endpoint order for exact symmetry hits(A, B) == hits(B, A)
  if (r0 > r1 || (r0 == r1 && c0 > c1)) {
    std::swap(r0, r1);
    std::swap(c0, c1);
  }
  const int adR = std::abs(r1 - r0);
  const int adC = std::abs(c1 - c0);
  const int sr  = (r0 < r1) ? 1 : ((r0 > r1) ? -1 : 0);
  const int sc  = (c0 < c1) ? 1 : ((c0 > c1) ? -1 : 0);

  if (bar[static_cast<size_t>(r0) * W64 + static_cast<size_t>(c0)] == 2) return true;
  if (adR == 0 && adC == 0) return false;

  if (adR == 0) {
    for (int c = c0 + sc; ; c += sc) {
      if (bar[static_cast<size_t>(r0) * W64 + static_cast<size_t>(c)] == 2) return true;
      if (c == c1) break;
    }
    return false;
  }
  if (adC == 0) {
    for (int r = r0 + sr; ; r += sr) {
      if (bar[static_cast<size_t>(r) * W64 + static_cast<size_t>(c0)] == 2) return true;
      if (r == r1) break;
    }
    return false;
  }

  // Exact integer Amanatides-Woo grid traversal scaled by 2 * adR * adC
  int r = r0, c = c0;
  int64_t tMaxR   = static_cast<int64_t>(adC);
  int64_t tMaxC   = static_cast<int64_t>(adR);
  const int64_t tDeltaR = 2LL * static_cast<int64_t>(adC);
  const int64_t tDeltaC = 2LL * static_cast<int64_t>(adR);

  while (r != r1 || c != c1) {
    if (tMaxR < tMaxC) {
      r += sr;
      tMaxR += tDeltaR;
      if (bar[static_cast<size_t>(r) * W64 + static_cast<size_t>(c)] == 2) return true;
    } else if (tMaxC < tMaxR) {
      c += sc;
      tMaxC += tDeltaC;
      if (bar[static_cast<size_t>(r) * W64 + static_cast<size_t>(c)] == 2) return true;
    } else {
      // Exact grid-corner crossing: block diagonal squeeze if BOTH flanking cells are strong barriers!
      const int nr = r + sr;
      const int nc = c + sc;
      const bool flank1 = (bar[static_cast<size_t>(nr) * W64 + static_cast<size_t>(c)] == 2);
      const bool flank2 = (bar[static_cast<size_t>(r) * W64 + static_cast<size_t>(nc)] == 2);
      if (flank1 && flank2) return true;
      r = nr;
      c = nc;
      tMaxR += tDeltaR;
      tMaxC += tDeltaC;
      if (bar[static_cast<size_t>(r) * W64 + static_cast<size_t>(c)] == 2) return true;
    }
  }
  return false;
}

} // namespace fesm4

// ============================================================================
// 1. C++17 OpenMP A Priori MSDM Spatial Trend Rasters (min, cml, ker)
//    Matches Mendes et al. (2020) / flexsdm::msdm_priori exactly!
// ============================================================================
// [[Rcpp::export(rng = false)]]
NumericVector msdm_priori_cpp(NumericVector qx,
                              NumericVector qy,
                              NumericVector px,
                              NumericVector py,
                              int method_code,
                              bool is_lonlat,
                              double sigma_m = -1.0,
                              int n_threads = 1,
                              double coord_scale_m = 1.0) {
  if (qx.size() != qy.size()) stop("`qx` and `qy` must have equal length.");
  if (px.size() != py.size()) stop("`px` and `py` must have equal length.");
  if (method_code < 0 || method_code > 2) stop("`method_code` must be 0 ('min'), 1 ('cml'), or 2 ('ker').");
  if (!std::isfinite(coord_scale_m) || coord_scale_m <= 0.0) stop("`coord_scale_m` must be positive and finite.");

  const size_t nq = static_cast<size_t>(qx.size());
  const size_t np = static_cast<size_t>(px.size());
  if (nq == 0 || np == 0) return NumericVector(static_cast<R_xlen_t>(nq), NA_REAL);

  const double* xq = REAL(qx);
  const double* yq = REAL(qy);
  const double* xp = REAL(px);
  const double* yp = REAL(py);
  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  // If method_code == 2 ("ker") and sigma_m <= 0, compute sample SD of nearest-neighbor
  // distances among presences in O(np) bounded memory (zero O(np^2) matrix allocation!).
  double sig = sigma_m;
  if (method_code == 2 && sig <= 0.0) {
    if (np >= 2) {
      std::vector<double> nn_d(np, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && np >= 2048)
#endif
      for (int64_t ii = 0; ii < static_cast<int64_t>(np); ++ii) {
        size_t i = static_cast<size_t>(ii);
        double md = std::numeric_limits<double>::infinity();
        for (size_t j = 0; j < np; ++j) {
          if (i == j) continue;
          double d = is_lonlat ? fesm4::haversine_m(xp[i], yp[i], xp[j], yp[j])
                               : (std::hypot(xp[i] - xp[j], yp[i] - yp[j]) * coord_scale_m);
          if (d < md) md = d;
        }
        nn_d[i] = std::isfinite(md) ? md : 0.0;
      }
      double mn = 0.0;
      for (size_t i = 0; i < np; ++i) mn += nn_d[i];
      mn /= static_cast<double>(np);
      double ss = 0.0;
      for (size_t i = 0; i < np; ++i) { double dv = nn_d[i] - mn; ss += dv * dv; }
      sig = (np > 1 && ss > 0.0) ? std::sqrt(ss / static_cast<double>(np - 1)) : mn;
    }
    if (!std::isfinite(sig) || sig <= 0.0) sig = 1.0;
  }
  const double inv_2sig2 = (sig > 0.0) ? (0.5 / (sig * sig)) : 0.0;

  NumericVector out(static_cast<R_xlen_t>(nq));
  double* pout = REAL(out);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && nq >= 2048)
#endif
  for (int64_t ii = 0; ii < static_cast<int64_t>(nq); ++ii) {
    size_t i = static_cast<size_t>(ii);
    double x = xq[i], y = yq[i];
    if (std::isnan(x) || std::isnan(y)) { pout[i] = NA_REAL; continue; }
    if (method_code == 0) {
      double md = std::numeric_limits<double>::infinity();
      for (size_t j = 0; j < np; ++j) {
        double d = is_lonlat ? fesm4::haversine_m(x, y, xp[j], yp[j])
                             : (std::hypot(x - xp[j], y - yp[j]) * coord_scale_m);
        if (d < md) md = d;
      }
      pout[i] = md;
    } else if (method_code == 1) {
      double acc = 0.0;
      for (size_t j = 0; j < np; ++j) {
        acc += is_lonlat ? fesm4::haversine_m(x, y, xp[j], yp[j])
                         : (std::hypot(x - xp[j], y - yp[j]) * coord_scale_m);
      }
      pout[i] = acc;
    } else {
      double acc = 0.0;
      for (size_t j = 0; j < np; ++j) {
        double d = is_lonlat ? fesm4::haversine_m(x, y, xp[j], yp[j])
                             : (std::hypot(x - xp[j], y - yp[j]) * coord_scale_m);
        acc += std::exp(-(d * d) * inv_2sig2);
      }
      pout[i] = acc;
    }
  }
  return out;
}

// ============================================================================
// 2. Deterministic C++17 OpenMP k-means++ (for USE / mopa / flexsdm PAs)
// ============================================================================
// [[Rcpp::export(rng = false)]]
IntegerVector fast_kmeans_cpp(NumericMatrix X,
                              int K,
                              int max_iter = 50,
                              int seed = 1,
                              int n_threads = 1) {
  const int N = X.nrow();
  const int P = X.ncol();
  if (max_iter < 1) stop("`max_iter` must be >= 1.");
  if (N == 0 || P == 0 || K <= 0) return IntegerVector(N, NA_INTEGER);
  if (K >= N) {
    IntegerVector cl(N);
    for (int i = 0; i < N; ++i) cl[i] = i + 1;
    return cl;
  }

  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  // Row-major copy for cache-friendly inner distance loops (with finiteness guard)
  std::vector<double> Xr(static_cast<size_t>(N) * static_cast<size_t>(P));
  const double* Xc = REAL(X);
  for (int j = 0; j < P; ++j) {
    for (int i = 0; i < N; ++i) {
      double v = Xc[static_cast<size_t>(j) * static_cast<size_t>(N) + static_cast<size_t>(i)];
      if (!std::isfinite(v)) stop("`X` contains non-finite values in `fast_kmeans_cpp`.");
      Xr[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(j)] = v;
    }
  }

  fesm4::Xoshiro256 rng(static_cast<uint64_t>(seed) + 7919ULL);
  std::vector<double> C(static_cast<size_t>(K) * static_cast<size_t>(P), 0.0);
  std::vector<double> min_d2(static_cast<size_t>(N), std::numeric_limits<double>::infinity());

  // k-means++ initialization
  int first_i = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
  std::copy(Xr.data() + static_cast<size_t>(first_i) * static_cast<size_t>(P),
            Xr.data() + static_cast<size_t>(first_i + 1) * static_cast<size_t>(P), C.data());

  for (int c = 1; c < K; ++c) {
    const double* prev_c = C.data() + static_cast<size_t>(c - 1) * static_cast<size_t>(P);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 4096)
#endif
    for (int i = 0; i < N; ++i) {
      const double* xi = Xr.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
      double d2 = 0.0;
      for (int j = 0; j < P; ++j) { double dv = xi[j] - prev_c[j]; d2 += dv * dv; }
      if (d2 < min_d2[static_cast<size_t>(i)]) min_d2[static_cast<size_t>(i)] = d2;
    }
    // Serial deterministic sum guarantees 1T == NT bit-identity and acc_final == sum_d2 (GC-11)
    double sum_d2 = 0.0;
    for (int i = 0; i < N; ++i) sum_d2 += min_d2[static_cast<size_t>(i)];
    int chosen = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
    if (sum_d2 > 0.0) {
      double target = rng.next_unif01() * sum_d2;
      double acc = 0.0;
      for (int i = 0; i < N; ++i) {
        acc += min_d2[static_cast<size_t>(i)];
        if (acc >= target) { chosen = i; break; }
      }
    }
    std::copy(Xr.data() + static_cast<size_t>(chosen) * static_cast<size_t>(P),
              Xr.data() + static_cast<size_t>(chosen + 1) * static_cast<size_t>(P),
              C.data() + static_cast<size_t>(c) * static_cast<size_t>(P));
  }

  std::vector<int> assign(static_cast<size_t>(N), 0);
  std::vector<double> new_C(static_cast<size_t>(K) * static_cast<size_t>(P));
  std::vector<int> cnt(static_cast<size_t>(K));

  for (int it = 0; it < max_iter; ++it) {
    int changed = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:changed) schedule(static) num_threads(nt) if(nt > 1 && N >= 2048)
#endif
    for (int i = 0; i < N; ++i) {
      const double* xi = Xr.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
      int best_k = 0;
      double best_d = std::numeric_limits<double>::infinity();
      for (int k = 0; k < K; ++k) {
        const double* ck = C.data() + static_cast<size_t>(k) * static_cast<size_t>(P);
        double d2 = 0.0;
        for (int j = 0; j < P; ++j) { double dv = xi[j] - ck[j]; d2 += dv * dv; }
        if (d2 < best_d) { best_d = d2; best_k = k; }
      }
      if (assign[static_cast<size_t>(i)] != best_k) {
        assign[static_cast<size_t>(i)] = best_k;
        changed += 1;
      }
    }
    if (it > 0 && changed == 0) break;

    std::fill(new_C.begin(), new_C.end(), 0.0);
    std::fill(cnt.begin(), cnt.end(), 0);
    for (int i = 0; i < N; ++i) {
      int k = assign[static_cast<size_t>(i)];
      cnt[static_cast<size_t>(k)]++;
      const double* xi = Xr.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
      double* ck = new_C.data() + static_cast<size_t>(k) * static_cast<size_t>(P);
      for (int j = 0; j < P; ++j) ck[j] += xi[j];
    }
    for (int k = 0; k < K; ++k) {
      if (cnt[static_cast<size_t>(k)] > 0) {
        double inv = 1.0 / static_cast<double>(cnt[static_cast<size_t>(k)]);
        double* dst = C.data() + static_cast<size_t>(k) * static_cast<size_t>(P);
        const double* src = new_C.data() + static_cast<size_t>(k) * static_cast<size_t>(P);
        for (int j = 0; j < P; ++j) dst[j] = src[j] * inv;
      }
    }
  }

  IntegerVector out(N);
  for (int i = 0; i < N; ++i) out[i] = assign[static_cast<size_t>(i)] + 1;
  return out;
}

// ============================================================================
// 3. Self-Contained C++17 Coordinate-Descent Elastic-Net Binomial GLM (covsel)
//    Friedman, Hastie & Tibshirani (2010) cyclic IRLS coordinate descent!
// ============================================================================
// [[Rcpp::export(rng = false)]]
List elastic_net_binomial_cpp(NumericMatrix X_std,
                              NumericVector y01,
                              NumericVector sample_w,
                              double alpha = 0.5,
                              NumericVector lambda_seq = NumericVector::create(),
                              int max_iter = 200,
                              double tol = 1e-6) {
  const int N = X_std.nrow();
  const int P = X_std.ncol();
  if (N < 3 || P < 1) stop("Insufficient rows or columns for elastic-net GLM.");
  if (y01.size() != N) stop("`y01` length must equal `nrow(X_std)`.");
  if (sample_w.size() != N) stop("`sample_w` length must equal `nrow(X_std)`.");
  if (!std::isfinite(alpha) || alpha < 0.0 || alpha > 1.0) stop("`alpha` must be finite in [0, 1].");
  if (max_iter < 1) stop("`max_iter` must be >= 1.");
  if (!std::isfinite(tol) || tol <= 0.0) stop("`tol` must be positive and finite.");

  const double* Xc = REAL(X_std);
  const double* y  = REAL(y01);
  const double* sw = REAL(sample_w);

  for (size_t k = 0; k < static_cast<size_t>(N) * static_cast<size_t>(P); ++k) {
    if (!std::isfinite(Xc[k])) stop("`X_std` contains non-finite values.");
  }

  // Overflow-safe weight normalization to sum to 1 (matches glmnet objective convention!)
  double w_max = 0.0;
  for (int i = 0; i < N; ++i) {
    if (!std::isfinite(y[i]) || y[i] < 0.0 || y[i] > 1.0) stop("`y01` must be finite in [0, 1].");
    if (!std::isfinite(sw[i]) || sw[i] < 0.0) stop("`sample_w` must be finite and non-negative.");
    if (sw[i] > w_max) w_max = sw[i];
  }
  if (!(w_max > 0.0)) stop("Sum of sample weights must be positive.");
  long double wsum_s = 0.0L;
  for (int i = 0; i < N; ++i) {
    wsum_s += static_cast<long double>(sw[i]) / static_cast<long double>(w_max);
  }
  if (!(wsum_s > 0.0L) || !std::isfinite(static_cast<double>(wsum_s))) {
    stop("Sum of sample weights must be positive and finite.");
  }
  std::vector<double> wn(static_cast<size_t>(N));
  double ybar = 0.0;
  for (int i = 0; i < N; ++i) {
    long double wi_n = (static_cast<long double>(sw[i]) / static_cast<long double>(w_max)) / wsum_s;
    wn[static_cast<size_t>(i)] = static_cast<double>(wi_n);
    ybar += wn[static_cast<size_t>(i)] * y[i];
  }
  ybar = std::min(1.0 - 1e-6, std::max(1e-6, ybar));

  // Build lambda path automatically if empty
  std::vector<double> lambdas;
  if (lambda_seq.size() > 0) {
    lambdas.assign(lambda_seq.begin(), lambda_seq.end());
    for (double lv : lambdas) {
      if (!std::isfinite(lv) || lv < 0.0) stop("`lambda_seq` must be finite and non-negative.");
    }
  } else {
    double lmax = 0.0;
    for (int j = 0; j < P; ++j) {
      const double* col = Xc + static_cast<size_t>(j) * static_cast<size_t>(N);
      double g = 0.0;
      for (int i = 0; i < N; ++i) g += wn[static_cast<size_t>(i)] * col[i] * (y[i] - ybar);
      lmax = std::max(lmax, std::abs(g));
    }
    double a_eff = std::max(0.05, alpha);
    lmax = std::max(1e-4, lmax / a_eff);
    int n_lam = 30;
    double lmin = lmax * 0.005;
    lambdas.resize(static_cast<size_t>(n_lam));
    double r = std::log(lmin / lmax) / static_cast<double>(n_lam - 1);
    for (int l = 0; l < n_lam; ++l) lambdas[static_cast<size_t>(l)] = lmax * std::exp(r * static_cast<double>(l));
  }

  const int L = static_cast<int>(lambdas.size());
  NumericMatrix beta_mat(P, L);
  NumericVector b0_vec(L);
  NumericVector dev_vec(L);
  LogicalVector conv_vec(L);
  IntegerVector iter_vec(L);
  NumericVector kkt_vec(L);

  std::vector<double> beta(static_cast<size_t>(P), 0.0);
  double b0 = std::log(ybar / (1.0 - ybar));
  std::vector<double> eta(static_cast<size_t>(N), b0);
  std::vector<double> prob(static_cast<size_t>(N), ybar);
  std::vector<double> wt(static_cast<size_t>(N));
  std::vector<double> r_work(static_cast<size_t>(N));

  auto soft_thr = [](double z, double g) noexcept -> double {
    if (z > g) return z - g;
    if (z < -g) return z + g;
    return 0.0;
  };

  for (int li = 0; li < L; ++li) {
    const double lam = std::max(0.0, lambdas[static_cast<size_t>(li)]);
    const double l1 = lam * alpha;
    const double l2 = lam * (1.0 - alpha);

    bool conv_li = false;
    int it_used = 0;
    for (int outer = 0; outer < max_iter; ++outer) {
      it_used = outer + 1;
      double sum_wt = 0.0;
      for (int i = 0; i < N; ++i) {
        double e = std::min(15.0, std::max(-15.0, eta[static_cast<size_t>(i)]));
        double p = 1.0 / (1.0 + std::exp(-e));
        prob[static_cast<size_t>(i)] = p;
        double var_p = std::max(1e-5, p * (1.0 - p));
        double w_i = wn[static_cast<size_t>(i)] * var_p;
        wt[static_cast<size_t>(i)] = w_i;
        r_work[static_cast<size_t>(i)] = (y[i] - p) / var_p;
        sum_wt += w_i;
      }

      double max_diff = 0.0;
      // Update intercept (unpenalized) with step-size damping for separable designs
      double num0 = 0.0;
      for (int i = 0; i < N; ++i) num0 += wt[static_cast<size_t>(i)] * r_work[static_cast<size_t>(i)];
      double db0 = (sum_wt > 0.0) ? (num0 / sum_wt) : 0.0;
      if (db0 > 5.0) db0 = 5.0;
      if (db0 < -5.0) db0 = -5.0;
      if (db0 != 0.0) {
        b0 += db0;
        for (int i = 0; i < N; ++i) {
          eta[static_cast<size_t>(i)]    += db0;
          r_work[static_cast<size_t>(i)] -= db0;
        }
        max_diff = std::max(max_diff, std::abs(db0));
      }

      // Cyclic coordinate descent over predictors with step-size damping
      for (int j = 0; j < P; ++j) {
        const double* col = Xc + static_cast<size_t>(j) * static_cast<size_t>(N);
        double old_bj = beta[static_cast<size_t>(j)];
        double a_j = 0.0, c_j = 0.0;
        for (int i = 0; i < N; ++i) {
          double wx = wt[static_cast<size_t>(i)] * col[i];
          a_j += wx * col[i];
          c_j += wx * (r_work[static_cast<size_t>(i)] + old_bj * col[i]);
        }
        double new_bj = (a_j + l2 > 0.0) ? (soft_thr(c_j, l1) / (a_j + l2)) : 0.0;
        double d = new_bj - old_bj;
        if (d > 5.0) { d = 5.0; new_bj = old_bj + d; }
        if (d < -5.0) { d = -5.0; new_bj = old_bj + d; }
        if (d != 0.0) {
          beta[static_cast<size_t>(j)] = new_bj;
          for (int i = 0; i < N; ++i) {
            double dx = d * col[i];
            eta[static_cast<size_t>(i)]    += dx;
            r_work[static_cast<size_t>(i)] -= dx;
          }
          max_diff = std::max(max_diff, std::abs(d));
        }
      }
      if (max_diff < tol) { conv_li = true; break; }
    }

    // Store warm-started solution, exact KKT stationarity residual & weighted binomial deviance
    b0_vec[li] = b0;
    for (int j = 0; j < P; ++j) beta_mat(j, li) = beta[static_cast<size_t>(j)];
    double dev = 0.0;
    double g0 = 0.0;
    for (int i = 0; i < N; ++i) {
      double e = std::min(15.0, std::max(-15.0, eta[static_cast<size_t>(i)]));
      double p = 1.0 / (1.0 + std::exp(-e));
      prob[static_cast<size_t>(i)] = p;
      g0 += wn[static_cast<size_t>(i)] * (p - y[i]);
      double pc = std::min(1.0 - 1e-12, std::max(1e-12, p));
      dev -= 2.0 * wn[static_cast<size_t>(i)] * (y[i] * std::log(pc) + (1.0 - y[i]) * std::log(1.0 - pc));
    }
    double max_kkt = std::abs(g0);
    for (int j = 0; j < P; ++j) {
      const double* col = Xc + static_cast<size_t>(j) * static_cast<size_t>(N);
      double gj = 0.0;
      for (int i = 0; i < N; ++i) gj += wn[static_cast<size_t>(i)] * col[i] * (prob[static_cast<size_t>(i)] - y[i]);
      double bj = beta[static_cast<size_t>(j)];
      double res_j = 0.0;
      if (bj > 0.0) {
        res_j = std::abs(gj + l2 * bj + l1);
      } else if (bj < 0.0) {
        res_j = std::abs(gj + l2 * bj - l1);
      } else {
        res_j = std::max(0.0, std::abs(gj) - l1);
      }
      if (res_j > max_kkt) max_kkt = res_j;
    }
    dev_vec[li]  = dev;
    conv_vec[li] = conv_li;
    iter_vec[li] = it_used;
    kkt_vec[li]  = max_kkt;
  }

  return List::create(
    _["lambda"]        = NumericVector(lambdas.begin(), lambdas.end()),
    _["b0"]            = b0_vec,
    _["beta"]          = beta_mat,
    _["deviance"]      = dev_vec,
    _["converged"]     = conv_vec,
    _["n_iter"]        = iter_vec,
    _["max_kkt_resid"] = kkt_vec
  );
}

// ============================================================================
// 4. C++17 OpenMP Partial ROC (Peterson et al. 2008 / enmpa::proc_enm)
//    Exact sorted union-threshold trapezoid + bootstrap with replacement.
// ============================================================================
// [[Rcpp::export(rng = false)]]
List proc_enm_cpp(NumericVector bg_pred,
                  NumericVector test_pred,
                  double omission_E = 0.05,
                  double sample_prop = 0.5,
                  int n_iter = 500,
                  int seed = 1,
                  int n_threads = 1,
                  bool replace = true) {
  if (!std::isfinite(omission_E) || omission_E < 0.0 || omission_E >= 1.0) {
    stop("`omission_E` must be finite in [0, 1).");
  }
  if (!std::isfinite(sample_prop) || sample_prop <= 0.0 || sample_prop > 1.0) {
    stop("`sample_prop` must be finite in (0, 1].");
  }
  if (n_iter < 1) stop("`n_iter` must be >= 1.");

  std::vector<double> bg, tst;
  bg.reserve(static_cast<size_t>(bg_pred.size()));
  tst.reserve(static_cast<size_t>(test_pred.size()));
  for (R_xlen_t i = 0; i < bg_pred.size(); ++i) if (std::isfinite(bg_pred[i])) bg.push_back(bg_pred[i]);
  for (R_xlen_t i = 0; i < test_pred.size(); ++i) if (std::isfinite(test_pred[i])) tst.push_back(test_pred[i]);

  if (bg.size() < 2 || tst.size() < 2) stop("Need >= 2 finite background and test predictions for pROC.");
  std::sort(bg.begin(), bg.end());
  const size_t n_bg = bg.size();
  const size_t n_tst = tst.size();
  const int B = std::max(1, n_iter);

  // Constant background has zero area variation -> return NA cleanly (matches enmpa::proc_enm)
  if (bg.front() == bg.back()) {
    return List::create(
      _["auc_full"]   = NA_REAL,
      _["ratio_full"] = NA_REAL,
      _["mean_auc"]   = NA_REAL,
      _["mean_ratio"] = NA_REAL,
      _["sd_ratio"]   = NA_REAL,
      _["p_value"]    = NA_REAL,
      _["auc_boot"]   = NumericVector(B, NA_REAL),
      _["ratio_boot"] = NumericVector(B, NA_REAL)
    );
  }

  // Exact sorted-union threshold pROC trapezoid in O(m log n_bg):
  // Thresholds are the exact sorted union of unique background and test values
  // where sensitivity >= 1 - omission_E. Between consecutive unique test values,
  // sensitivity stays constant while proportional background area rises to
  // count(bg > thr_next) / n_bg, so inserting that step corner matches evaluating
  // every background threshold identically.
  auto calc_one_proc = [&](const std::vector<double>& sub) -> std::pair<double, double> {
    const size_t m = sub.size();
    std::vector<double> s = sub;
    std::sort(s.begin(), s.end());

    // Build unique sorted test thresholds u_val[u] with first index u_first[u]
    std::vector<double> u_val;
    std::vector<size_t> u_first;
    u_val.reserve(m);
    u_first.reserve(m);
    for (size_t k = 0; k < m; ++k) {
      if (k == 0 || s[k] != s[k - 1]) {
        u_val.push_back(s[k]);
        u_first.push_back(k);
      }
    }

    const size_t k_max = std::min(m - 1, static_cast<size_t>(std::floor(static_cast<double>(m) * omission_E + 1e-12)));
    // Largest unique test threshold with u_first[u] <= k_max (achieving sensitivity >= 1 - E)
    int64_t u_max = -1;
    for (int64_t u = static_cast<int64_t>(u_val.size()) - 1; u >= 0; --u) {
      if (u_first[static_cast<size_t>(u)] <= k_max) { u_max = u; break; }
    }
    if (u_max < 0) return {NA_REAL, NA_REAL};

    std::vector<double> xs, ys;
    xs.reserve(2 * static_cast<size_t>(u_max + 2));
    ys.reserve(2 * static_cast<size_t>(u_max + 2));

    for (int64_t u = u_max; u >= 0; --u) {
      const double thr = u_val[static_cast<size_t>(u)];
      const double sens = static_cast<double>(m - u_first[static_cast<size_t>(u)]) / static_cast<double>(m);
      auto it_ge = std::lower_bound(bg.begin(), bg.end(), thr);
      const double x_at = static_cast<double>(bg.end() - it_ge) / static_cast<double>(n_bg);
      xs.push_back(x_at);
      ys.push_back(sens);
      if (u > 0) {
        const double thr_next = u_val[static_cast<size_t>(u - 1)];
        auto it_gt = std::upper_bound(bg.begin(), bg.end(), thr_next);
        const double x_above_next = static_cast<double>(bg.end() - it_gt) / static_cast<double>(n_bg);
        if (x_above_next > x_at + 1e-15) {
          xs.push_back(x_above_next);
          ys.push_back(sens);
        }
      }
    }
    if (xs.empty() || xs.back() < 1.0) {
      xs.push_back(1.0);
      ys.push_back(1.0);
    }

    double auc_m = 0.0;
    for (size_t i = 1; i < xs.size(); ++i) {
      auc_m += 0.5 * (ys[i] + ys[i - 1]) * (xs[i] - xs[i - 1]);
    }
    const double x0 = xs.front();
    const double x1 = xs.back();
    const double auc_r = 0.5 * (x1 * x1 - x0 * x0);
    if (auc_r <= 1e-15) return {NA_REAL, NA_REAL};
    return {auc_m, auc_m / auc_r};
  };

  auto full_res = calc_one_proc(tst);

  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  size_t m_sub = std::max<size_t>(2, static_cast<size_t>(std::ceil(static_cast<double>(n_tst) * sample_prop)));
  if (m_sub > n_tst) m_sub = n_tst;

  NumericVector auc_boot(B), ratio_boot(B);
  double* pab = REAL(auc_boot);
  double* prb = REAL(ratio_boot);

  std::exception_ptr eptr = nullptr;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && B >= 32)
#endif
  for (int b = 0; b < B; ++b) {
    try {
      fesm4::Xoshiro256 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(b + 1) * 1000003ULL);
      std::vector<double> sub(m_sub);
      if (replace) {
        for (size_t i = 0; i < m_sub; ++i) {
          sub[i] = tst[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(n_tst)))];
        }
      } else {
        std::vector<size_t> idx(n_tst);
        std::iota(idx.begin(), idx.end(), 0);
        for (size_t i = 0; i < m_sub; ++i) {
          size_t j = i + static_cast<size_t>(rng.next_below(static_cast<uint64_t>(n_tst - i)));
          std::swap(idx[i], idx[j]);
          sub[i] = tst[idx[i]];
        }
      }
      auto rr = calc_one_proc(sub);
      pab[b] = rr.first;
      prb[b] = rr.second;
    } catch (...) {
#ifdef _OPENMP
#pragma omp critical
#endif
      if (!eptr) eptr = std::current_exception();
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  int n_ok = 0, n_le_1 = 0;
  double sum_r = 0.0, sum_a = 0.0;
  for (int b = 0; b < B; ++b) {
    if (std::isfinite(prb[b]) && std::isfinite(pab[b])) {
      sum_a += pab[b];
      sum_r += prb[b];
      if (prb[b] <= 1.0) ++n_le_1;
      ++n_ok;
    }
  }
  double mean_a = (n_ok > 0) ? (sum_a / static_cast<double>(n_ok)) : NA_REAL;
  double mean_r = (n_ok > 0) ? (sum_r / static_cast<double>(n_ok)) : NA_REAL;
  double sd_r = NA_REAL;
  if (n_ok > 1) {
    double ss = 0.0;
    for (int b = 0; b < B; ++b) {
      if (std::isfinite(prb[b])) { double d = prb[b] - mean_r; ss += d * d; }
    }
    sd_r = std::sqrt(ss / static_cast<double>(n_ok - 1));
  } else if (n_ok == 1) {
    sd_r = 0.0;
  }
  double p_val = (n_ok > 0) ? (static_cast<double>(n_le_1 + 1) / static_cast<double>(n_ok + 1)) : NA_REAL;

  return List::create(
    _["auc_full"]   = full_res.first,
    _["ratio_full"] = full_res.second,
    _["mean_auc"]   = mean_a,
    _["mean_ratio"] = mean_r,
    _["sd_ratio"]   = sd_r,
    _["p_value"]    = p_val,
    _["auc_boot"]   = auc_boot,
    _["ratio_boot"] = ratio_boot
  );
}

// ============================================================================
// 5. O(N*P) Exact Mahalanobis-Whitened PERMANOVA (enmpa::niche_signal)
//    Note: In Mahalanobis-whitened coordinates Z, exact Anderson (2001)
//    PERMANOVA SS_B / SS_W reduces algebraically to group centroid variance!
// ============================================================================
// [[Rcpp::export(rng = false)]]
List mahalanobis_permanova_cpp(NumericMatrix Z_white,
                               IntegerVector is_pres,
                               int n_perm = 999,
                               int seed = 1,
                               int n_threads = 1) {
  const int N = Z_white.nrow();
  const int P = Z_white.ncol();
  if (N < 4 || P < 1) stop("Need >= 4 observations for PERMANOVA.");
  if (is_pres.size() != N) stop("`is_pres` length must equal `nrow(Z_white)`.");
  if (n_perm < 1) stop("`n_perm` must be >= 1.");

  // Row-major Z & exact centered total sum of squares SS_T
  std::vector<double> Zr(static_cast<size_t>(N) * static_cast<size_t>(P));
  std::vector<double> mean_all(static_cast<size_t>(P), 0.0);
  const double* Zc = REAL(Z_white);
  for (int j = 0; j < P; ++j) {
    double s = 0.0;
    for (int i = 0; i < N; ++i) {
      double v = Zc[static_cast<size_t>(j) * static_cast<size_t>(N) + static_cast<size_t>(i)];
      if (!std::isfinite(v)) stop("`Z_white` contains non-finite values.");
      Zr[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(j)] = v;
      s += v;
    }
    mean_all[static_cast<size_t>(j)] = s / static_cast<double>(N);
  }

  double ss_t = 0.0;
  int n1 = 0;
  std::vector<double> sum1(static_cast<size_t>(P), 0.0);
  const int* ip = INTEGER(is_pres);
  for (int i = 0; i < N; ++i) {
    const double* zi = Zr.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
    for (int j = 0; j < P; ++j) {
      double dc = zi[j] - mean_all[static_cast<size_t>(j)];
      Zr[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(j)] = dc;
      ss_t += dc * dc;
      if (ip[i] == 1) sum1[static_cast<size_t>(j)] += dc;
    }
    if (ip[i] == 1) ++n1;
  }
  const int n0 = N - n1;
  if (n1 < 1 || n0 < 1) stop("Both presence and background groups must be non-empty.");

  // Algebra: Since sum_all(dc) == 0, sum0 = -sum1!
  // Therefore SS_B = n1 * ||sum1/n1||^2 + n0 * ||-sum1/n0||^2 = ||sum1||^2 * (1/n1 + 1/n0) = ||sum1||^2 * N / (n1 * n0)!
  const double scale_ssb = static_cast<double>(N) / (static_cast<double>(n1) * static_cast<double>(n0));
  auto calc_F = [&](const std::vector<double>& s1) -> std::pair<double, double> {
    double n2 = 0.0;
    for (int j = 0; j < P; ++j) n2 += s1[static_cast<size_t>(j)] * s1[static_cast<size_t>(j)];
    double ssb = n2 * scale_ssb;
    double ssw = std::max(0.0, ss_t - ssb);
    double r2  = (ss_t > 0.0) ? (ssb / ss_t) : 0.0;
    double f_v = (ss_t <= 0.0) ? 0.0
      : ((ssw > 1e-15 * ss_t) ? (ssb / (ssw / static_cast<double>(N - 2))) : std::numeric_limits<double>::infinity());
    return {f_v, r2};
  };

  auto obs = calc_F(sum1);
  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  int B = std::max(1, n_perm);
  int ge_cnt = 0;

  // Notice: to sample n1 rows without replacement cleanly, pick min(n1, n0) rows!
  const int m_pick = std::min(n1, n0);
  std::exception_ptr eptr_perm = nullptr;
  std::atomic<bool> failed_perm(false);
#ifdef _OPENMP
#pragma omp parallel for reduction(+:ge_cnt) schedule(static) num_threads(nt) if(nt > 1 && B >= 32)
#endif
  for (int b = 0; b < B; ++b) {
    if (failed_perm.load(std::memory_order_relaxed)) continue;
    try {
      fesm4::Xoshiro256 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(b + 1) * 1000003ULL);
      std::vector<double> sp(static_cast<size_t>(P), 0.0);
      // Floyd's O(m_pick) exact without-replacement sampling (ZERO O(N) vector allocation per perm!!)
      std::vector<int> chosen;
      chosen.reserve(static_cast<size_t>(m_pick));
      // For small m_pick << N, simple rejection sampling is O(m_pick); fallback to Floyd/partial shuffle when m_pick > N/4
      if (m_pick * 4 <= N) {
        for (int k = 0; k < m_pick; ++k) {
          int cand;
          for (;;) {
            cand = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
            bool dup = false;
            for (int prev : chosen) if (prev == cand) { dup = true; break; }
            if (!dup) break;
          }
          chosen.push_back(cand);
          const double* zc = Zr.data() + static_cast<size_t>(cand) * static_cast<size_t>(P);
          for (int j = 0; j < P; ++j) sp[static_cast<size_t>(j)] += zc[j];
        }
      } else {
        std::vector<int> perm(static_cast<size_t>(N));
        std::iota(perm.begin(), perm.end(), 0);
        for (int k = 0; k < m_pick; ++k) {
          int j_idx = k + static_cast<int>(rng.next_below(static_cast<uint64_t>(N - k)));
          std::swap(perm[static_cast<size_t>(k)], perm[static_cast<size_t>(j_idx)]);
          const double* zc = Zr.data() + static_cast<size_t>(perm[static_cast<size_t>(k)]) * static_cast<size_t>(P);
          for (int j = 0; j < P; ++j) sp[static_cast<size_t>(j)] += zc[j];
        }
      }
      auto pr = calc_F(sp);
      if (pr.first >= obs.first - 1e-12) ge_cnt += 1;
    } catch (...) {
      failed_perm.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical
#endif
      if (!eptr_perm) eptr_perm = std::current_exception();
    }
  }
  if (eptr_perm) std::rethrow_exception(eptr_perm);

  return List::create(
    _["pseudo_F"] = obs.first,
    _["R2"]       = obs.second,
    _["p_value"]  = static_cast<double>(ge_cnt + 1) / static_cast<double>(B + 1),
    _["n_pres"]   = n1,
    _["n_bg"]     = n0
  );
}

// ============================================================================
// 6. C++17 OpenMP CENFA Covariance Stats & Spatial Projection (Rinnan & Lawler 2019)
//    Baseline CNFA statistics use ALL valid current-climate rows (invariant to X_fut NAs);
//    Departure uses paired finite current+future rows scaled by baseline sd_g!
// ============================================================================
// [[Rcpp::export(rng = false)]]
List cenfa_cov_stats_cpp(NumericMatrix X_cur,
                         NumericVector sp_weights,
                         Nullable<NumericMatrix> X_fut_opt = R_NilValue,
                         int n_threads = 1) {
  const int N = X_cur.nrow();
  const int P = X_cur.ncol();
  if (N < 3 || P < 2) stop("CENFA requires >= 3 valid cells and >= 2 environmental layers.");
  if (sp_weights.size() != N) stop("`sp_weights` length must equal `nrow(X_cur)`.");

  const double* Xc = REAL(X_cur);
  const double* sw = REAL(sp_weights);
  bool has_fut = X_fut_opt.isNotNull();
  NumericMatrix Xfm;
  const double* Xf = nullptr;
  if (has_fut) {
    Xfm = as<NumericMatrix>(X_fut_opt);
    if (Xfm.nrow() != N || Xfm.ncol() != P) stop("`X_fut` dimensions must match `X_cur`.");
    Xf = REAL(Xfm);
  }

  // Validate X_cur finiteness and non-negative weights (accumulate Kish w2sum)
  double wsum = 0.0;
  double w2sum = 0.0;
  for (int i = 0; i < N; ++i) {
    if (!std::isfinite(sw[i]) || sw[i] < 0.0) stop("`sp_weights` must be finite and non-negative.");
    wsum += sw[i];
    w2sum += sw[i] * sw[i];
  }
  if (wsum <= 0.0) stop("Sum of species weights must be positive.");
  for (size_t k = 0; k < static_cast<size_t>(N) * static_cast<size_t>(P); ++k) {
    if (!std::isfinite(Xc[k])) stop("`X_cur` contains non-finite values.");
  }

  // Track rows with complete finite future values when has_fut == true
  std::vector<uint8_t> fut_ok;
  int n_valid_fut = 0;
  double wsum_fut = 0.0;
  if (has_fut) {
    fut_ok.assign(static_cast<size_t>(N), 1);
    for (int i = 0; i < N; ++i) {
      bool ok = true;
      for (int j = 0; j < P; ++j) {
        if (!std::isfinite(Xf[static_cast<size_t>(j) * static_cast<size_t>(N) + static_cast<size_t>(i)])) {
          ok = false; break;
        }
      }
      if (ok) {
        ++n_valid_fut;
        wsum_fut += sw[i];
      } else {
        fut_ok[static_cast<size_t>(i)] = 0;
      }
    }
  }

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  // Pass 1: exact global mean, SD, and species-weighted mean on ALL baseline valid cells
  //         (+ future departure on paired complete cells using baseline sd_g)
  std::vector<double> mu_g(static_cast<size_t>(P), 0.0);
  std::vector<double> sd_g(static_cast<size_t>(P), 1.0);
  std::vector<double> mu_s(static_cast<size_t>(P), 0.0);
  std::vector<double> dep_raw(static_cast<size_t>(P), NA_REAL);

  for (int j = 0; j < P; ++j) {
    const double* col = Xc + static_cast<size_t>(j) * static_cast<size_t>(N);
    double s_g = 0.0, s_s = 0.0;
    for (int i = 0; i < N; ++i) {
      s_g += col[i];
      s_s += sw[i] * col[i];
    }
    double mg = s_g / static_cast<double>(N);
    mu_g[static_cast<size_t>(j)] = mg;
    mu_s[static_cast<size_t>(j)] = s_s / wsum;
    double ss = 0.0;
    for (int i = 0; i < N; ++i) { double d = col[i] - mg; ss += d * d; }
    // CENFA::parScale uses sample SD sqrt(sum(d^2)/(N-1)) matching R's sd()!
    sd_g[static_cast<size_t>(j)] = (N > 1 && ss > 0.0) ? std::sqrt(ss / static_cast<double>(N - 1)) : 1.0;

    if (has_fut && wsum_fut > 0.0) {
      const double* fcol = Xf + static_cast<size_t>(j) * static_cast<size_t>(N);
      double ds = 0.0;
      double inv_sd = 1.0 / sd_g[static_cast<size_t>(j)];
      for (int i = 0; i < N; ++i) {
        if (fut_ok[static_cast<size_t>(i)] && sw[i] > 0.0) {
          ds += sw[i] * std::abs(fcol[i] - col[i]) * inv_sd;
        }
      }
      dep_raw[static_cast<size_t>(j)] = ds / wsum_fut;
    }
  }

  // Deterministic chunk-ordered covariance accumulation so 1T == 8T!
  const size_t PP = static_cast<size_t>(P) * static_cast<size_t>(P);
  const int CHUNK = 1024;
  const int n_chunks = (N + CHUNK - 1) / CHUNK;
  std::vector<std::vector<double>> chk_zg(static_cast<size_t>(n_chunks), std::vector<double>(PP, 0.0));
  std::vector<std::vector<double>> chk_zc(static_cast<size_t>(n_chunks), std::vector<double>(PP, 0.0));
  std::vector<double> m_std(static_cast<size_t>(P));
  for (int j = 0; j < P; ++j) m_std[static_cast<size_t>(j)] = (mu_s[static_cast<size_t>(j)] - mu_g[static_cast<size_t>(j)]) / sd_g[static_cast<size_t>(j)];

  int eff_nt = (nt > 1 && N >= 2048) ? nt : 1;
  std::vector<std::vector<double>> zi_pool(static_cast<size_t>(eff_nt), std::vector<double>(static_cast<size_t>(P)));
  std::vector<std::vector<double>> zci_pool(static_cast<size_t>(eff_nt), std::vector<double>(static_cast<size_t>(P)));
#ifdef _OPENMP
#pragma omp parallel num_threads(eff_nt) if(eff_nt > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double>& zi  = zi_pool[static_cast<size_t>(tid)];
    std::vector<double>& zci = zci_pool[static_cast<size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int ch = 0; ch < n_chunks; ++ch) {
      double* ag = chk_zg[static_cast<size_t>(ch)].data();
      double* ac = chk_zc[static_cast<size_t>(ch)].data();
      int i0 = ch * CHUNK;
      int i1 = std::min(N, i0 + CHUNK);
      for (int i = i0; i < i1; ++i) {
        double wi = sw[i];
        for (int j = 0; j < P; ++j) {
          double v = (Xc[static_cast<size_t>(j) * static_cast<size_t>(N) + static_cast<size_t>(i)] - mu_g[static_cast<size_t>(j)]) / sd_g[static_cast<size_t>(j)];
          zi[static_cast<size_t>(j)]  = v;
          zci[static_cast<size_t>(j)] = v - m_std[static_cast<size_t>(j)];
        }
        for (int a = 0; a < P; ++a) {
          double za = zi[static_cast<size_t>(a)];
          double zca = zci[static_cast<size_t>(a)];
          size_t off = static_cast<size_t>(a) * static_cast<size_t>(P);
          for (int b = a; b < P; ++b) {
            ag[off + static_cast<size_t>(b)] += za * zi[static_cast<size_t>(b)];
            if (wi > 0.0) ac[off + static_cast<size_t>(b)] += wi * zca * zci[static_cast<size_t>(b)];
          }
        }
      }
    }
  }

  NumericMatrix Rg(P, P), Rs_cent(P, P);
  // Kish/reliability unbiased covariance denominator: wsum - w2sum/wsum
  // Equals exact (wsum - 1) for binary 0/1 presence weights, scale-invariant for continuous weights.
  double kish_div = wsum - (w2sum / wsum);
  double rs_div = (kish_div > 1e-12 * wsum) ? kish_div : wsum;
  for (int a = 0; a < P; ++a) {
    for (int b = a; b < P; ++b) {
      double vg = 0.0, vc = 0.0;
      size_t idx = static_cast<size_t>(a) * static_cast<size_t>(P) + static_cast<size_t>(b);
      for (int ch = 0; ch < n_chunks; ++ch) {
        vg += chk_zg[static_cast<size_t>(ch)][idx];
        vc += chk_zc[static_cast<size_t>(ch)][idx];
      }
      Rg(a, b) = Rg(b, a) = vg / static_cast<double>(N - 1);
      Rs_cent(a, b) = Rs_cent(b, a) = vc / rs_div;
    }
  }

  return List::create(
    _["mu_g"]        = NumericVector(mu_g.begin(), mu_g.end()),
    _["sd_g"]        = NumericVector(sd_g.begin(), sd_g.end()),
    _["mu_s"]        = NumericVector(mu_s.begin(), mu_s.end()),
    _["m_std"]       = NumericVector(m_std.begin(), m_std.end()),
    _["Rg"]          = Rg,
    _["Rs_cent"]     = Rs_cent,
    _["dep_std"]     = NumericVector(dep_raw.begin(), dep_raw.end()),
    _["n_valid"]     = N,
    _["w_sum"]       = wsum,
    _["n_valid_fut"] = n_valid_fut,
    _["w_sum_fut"]   = wsum_fut
  );
}

// [[Rcpp::export(rng = false)]]
List cenfa_project_maps_cpp(NumericMatrix X_cur,
                            NumericVector mu_g,
                            NumericVector sd_g,
                            NumericVector m_std,
                            NumericVector s_factor,
                            Nullable<NumericMatrix> X_fut_opt = R_NilValue,
                            NumericVector d_factor = NumericVector::create(),
                            int vuln_method = 0,
                            NumericVector vuln_w = NumericVector::create(1.0, 1.0),
                            int n_threads = 1) {
  const int N = X_cur.nrow();
  const int P = X_cur.ncol();
  if (P < 1) stop("`X_cur` must have >= 1 column.");
  if (mu_g.size() != P || sd_g.size() != P || m_std.size() != P || s_factor.size() != P) {
    stop("`mu_g`, `sd_g`, `m_std`, and `s_factor` must all have length `ncol(X_cur)`.");
  }
  const double* Xc = REAL(X_cur);
  const double* mg = REAL(mu_g);
  const double* sg = REAL(sd_g);
  const double* ms = REAL(m_std);
  const double* sf = REAL(s_factor);

  bool has_fut = X_fut_opt.isNotNull();
  NumericMatrix Xfm;
  const double* Xf = nullptr;
  const double* df = nullptr;
  if (has_fut) {
    Xfm = as<NumericMatrix>(X_fut_opt);
    if (Xfm.nrow() != N || Xfm.ncol() != P) stop("`X_fut` dimensions must match `X_cur`.");
    if (d_factor.size() != P) stop("`d_factor` length must equal `ncol(X_cur)`.");
    Xf = REAL(Xfm);
    df = REAL(d_factor);
  }
  if (vuln_w.size() < 2) stop("`vuln_w` must have length >= 2.");
  const double w1 = vuln_w[0];
  const double w2 = vuln_w[1];
  if (!std::isfinite(w1) || !std::isfinite(w2) || w1 < 0.0 || w2 < 0.0 || (w1 + w2) <= 0.0) {
    stop("`vuln_w` weights must be finite, non-negative, and have positive sum.");
  }
  const double ws = w1 + w2;
  const double inv_P = 1.0 / static_cast<double>(P);

  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  NumericVector sens_v(N, NA_REAL);
  NumericVector expo_v(has_fut ? N : 0, NA_REAL);
  NumericVector vuln_v(has_fut ? N : 0, NA_REAL);
  double* ps = REAL(sens_v);
  double* pe = has_fut ? REAL(expo_v) : nullptr;
  double* pv = has_fut ? REAL(vuln_v) : nullptr;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 2048)
#endif
  for (int i = 0; i < N; ++i) {
    bool ok_cur = true;
    bool ok_fut = has_fut;
    double s_acc = 0.0, e_acc = 0.0;
    for (int j = 0; j < P; ++j) {
      double xc = Xc[static_cast<size_t>(j) * static_cast<size_t>(N) + static_cast<size_t>(i)];
      if (!std::isfinite(xc)) { ok_cur = false; ok_fut = false; break; }
      double z = (xc - mg[j]) / sg[j];
      s_acc += std::abs(z - ms[j]) * sf[j];
      if (ok_fut) {
        double xf = Xf[static_cast<size_t>(j) * static_cast<size_t>(N) + static_cast<size_t>(i)];
        if (!std::isfinite(xf)) {
          ok_fut = false;
        } else {
          double xd = std::abs(xf - xc) / sg[j];
          e_acc += xd * df[j];
        }
      }
    }
    if (ok_cur) {
      double sm = s_acc * inv_P;
      ps[i] = sm;
      if (ok_fut) {
        // Rinnan & Lawler (2019) Eq. 6: scale exposure by 1/P and combine with (d + 1)
        double em = e_acc * inv_P;
        pe[i] = em;
        double d_plus = std::max(0.0, em) + 1.0;
        if (vuln_method == 0) {
          pv[i] = std::pow(std::pow(std::max(0.0, sm), w1) * std::pow(d_plus, w2), 1.0 / ws);
        } else {
          pv[i] = (sm * w1 + d_plus * w2) / ws;
        }
      }
    }
  }

  if (has_fut) {
    return List::create(_["sensitivity_map"] = sens_v, _["exposure_map"] = expo_v,
                        _["vulnerability_map"] = vuln_v);
  }
  return List::create(_["sensitivity_map"] = sens_v);
}

// ============================================================================
// 7. C++17 OpenMP Humboldt-Inspired PNTI & Simultaneous NOT / NDT Divergence
// ============================================================================
// [[Rcpp::export(rng = false)]]
List niche_humboldt_cpp(NumericVector occ1_x, NumericVector occ1_y,
                        NumericVector occ2_x, NumericVector occ2_y,
                        NumericVector bg1_x,  NumericVector bg1_y,
                        NumericVector bg2_x,  NumericVector bg2_y,
                        double xmin, double xmax, double ymin, double ymax,
                        int R = 100,
                        double bw_x = 0.25, double bw_y = 0.25,
                        double isopleth_prob = 0.95,
                        int margin_cells = 2,
                        int n_perm = 999,
                        int seed = 123,
                        int n_threads = 1,
                        bool use_ecospat_href = false) {
  if (occ1_x.size() != occ1_y.size() || occ2_x.size() != occ2_y.size() ||
      bg1_x.size() != bg1_y.size()   || bg2_x.size() != bg2_y.size()) {
    stop("Mismatched x/y coordinate vector lengths in `niche_humboldt_cpp`.");
  }
  if (occ1_x.size() < 1 || occ2_x.size() < 1 || bg1_x.size() < 1 || bg2_x.size() < 1) {
    stop("Occurrence and background coordinate vectors must be non-empty.");
  }
  if (R < 5) stop("`R` must be >= 5.");
  if (!std::isfinite(xmin) || !std::isfinite(xmax) || xmax <= xmin ||
      !std::isfinite(ymin) || !std::isfinite(ymax) || ymax <= ymin) {
    stop("Grid bounds must be finite with `xmax > xmin` and `ymax > ymin`.");
  }
  if (!std::isfinite(bw_x) || bw_x <= 0.0 || !std::isfinite(bw_y) || bw_y <= 0.0) {
    stop("Bandwidths `bw_x` and `bw_y` must be finite and positive.");
  }
  if (!std::isfinite(isopleth_prob) || isopleth_prob <= 0.0 || isopleth_prob > 1.0) {
    stop("`isopleth_prob` must be in (0, 1].");
  }
  if (margin_cells < 0) margin_cells = 0;

  const size_t G = static_cast<size_t>(R) * static_cast<size_t>(R);
  const double dx = (xmax - xmin) / static_cast<double>(R - 1);
  const double dy = (ymax - ymin) / static_cast<double>(R - 1);
  const double BG_CUTOFF = 1e-4; // Unified cutoff for both density correction & shared analogous mask!

  auto resolve_bw = [&](const double* px, const double* py, size_t n, double& obwx, double& obwy) {
    if (!use_ecospat_href) { obwx = bw_x; obwy = bw_y; return; }
    double span_x = xmax - xmin;
    double span_y = ymax - ymin;
    if (n < 2 || !std::isfinite(span_x) || span_x <= 0.0 || !std::isfinite(span_y) || span_y <= 0.0) {
      obwx = bw_x; obwy = bw_y; return;
    }
    double mx = 0.0, my = 0.0;
    size_t nf = 0;
    for (size_t i = 0; i < n; ++i) {
      if (std::isfinite(px[i]) && std::isfinite(py[i])) { mx += px[i]; my += py[i]; ++nf; }
    }
    if (nf < 2) { obwx = bw_x; obwy = bw_y; return; }
    mx /= static_cast<double>(nf);
    my /= static_cast<double>(nf);
    double vx = 0.0, vy = 0.0;
    for (size_t i = 0; i < n; ++i) {
      if (std::isfinite(px[i]) && std::isfinite(py[i])) {
        double ddx = px[i] - mx;
        double ddy = py[i] - my;
        vx += ddx * ddx;
        vy += ddy * ddy;
      }
    }
    double denom = static_cast<double>(nf - 1);
    vx /= denom;
    vy /= denom;
    double vxr = vx / (span_x * span_x);
    double vyr = vy / (span_y * span_y);
    double sdxy_r = std::sqrt(0.5 * (vxr + vyr));
    double href_r = sdxy_r * std::pow(static_cast<double>(nf), -1.0 / 6.0);
    if (!std::isfinite(href_r) || href_r <= 0.0) { obwx = bw_x; obwy = bw_y; return; }
    obwx = std::max(1e-6, href_r * span_x);
    obwy = std::max(1e-6, href_r * span_y);
  };

  // Separable 2D Gaussian splat helper (O(N + R^2) exact, thread-safe per-entity bandwidth!)
  auto kde_grid = [&](const double* px, const double* py, size_t n, std::vector<double>& out) {
    double eff_bwx = bw_x, eff_bwy = bw_y;
    resolve_bw(px, py, n, eff_bwx, eff_bwy);
    double inv_bx = 1.0 / std::max(1e-9, eff_bwx);
    double inv_by = 1.0 / std::max(1e-9, eff_bwy);
    int rx = std::min(R - 1, std::max(1, static_cast<int>(std::ceil(4.0 * eff_bwx / std::max(1e-12, dx)))));
    int ry = std::min(R - 1, std::max(1, static_cast<int>(std::ceil(4.0 * eff_bwy / std::max(1e-12, dy)))));
    std::vector<double> kx(static_cast<size_t>(2 * rx + 1)), ky(static_cast<size_t>(2 * ry + 1));
    for (int i = -rx; i <= rx; ++i) { double u = (static_cast<double>(i) * dx) * inv_bx; kx[static_cast<size_t>(i + rx)] = std::exp(-0.5 * u * u); }
    for (int i = -ry; i <= ry; ++i) { double u = (static_cast<double>(i) * dy) * inv_by; ky[static_cast<size_t>(i + ry)] = std::exp(-0.5 * u * u); }

    std::vector<double> hist(G, 0.0), tmp(G, 0.0);
    for (size_t i = 0; i < n; ++i) {
      if (!std::isfinite(px[i]) || !std::isfinite(py[i])) continue;
      double fx = (px[i] - xmin) / dx;
      double fy = (py[i] - ymin) / dy;
      int ix = static_cast<int>(std::floor(fx + 0.5));
      int iy = static_cast<int>(std::floor(fy + 0.5));
      if (ix >= 0 && ix < R && iy >= 0 && iy < R) hist[static_cast<size_t>(iy) * static_cast<size_t>(R) + static_cast<size_t>(ix)] += 1.0;
    }
    for (int r = 0; r < R; ++r) {
      const double* src = hist.data() + static_cast<size_t>(r) * static_cast<size_t>(R);
      double* dst = tmp.data() + static_cast<size_t>(r) * static_cast<size_t>(R);
      for (int c = 0; c < R; ++c) {
        double acc = 0.0;
        int c0 = std::max(0, c - rx), c1 = std::min(R - 1, c + rx);
        for (int k = c0; k <= c1; ++k) acc += src[k] * kx[static_cast<size_t>(k - c + rx)];
        dst[c] = acc;
      }
    }
    out.assign(G, 0.0);
    double sm = 0.0;
    for (int r = 0; r < R; ++r) {
      int r0 = std::max(0, r - ry), r1 = std::min(R - 1, r + ry);
      double* dst = out.data() + static_cast<size_t>(r) * static_cast<size_t>(R);
      for (int k = r0; k <= r1; ++k) {
        const double* src = tmp.data() + static_cast<size_t>(k) * static_cast<size_t>(R);
        double w = ky[static_cast<size_t>(k - r + ry)];
        for (int c = 0; c < R; ++c) dst[c] += w * src[c];
      }
      for (int c = 0; c < R; ++c) sm += dst[c];
    }
    if (sm > 0.0) { double inv = 1.0 / sm; for (size_t i = 0; i < G; ++i) out[i] *= inv; }
  };

  std::vector<double> g_o1, g_o2, g_b1, g_b2;
  kde_grid(REAL(occ1_x), REAL(occ1_y), static_cast<size_t>(occ1_x.size()), g_o1);
  kde_grid(REAL(occ2_x), REAL(occ2_y), static_cast<size_t>(occ2_x.size()), g_o2);
  kde_grid(REAL(bg1_x),  REAL(bg1_y),  static_cast<size_t>(bg1_x.size()),  g_b1);
  kde_grid(REAL(bg2_x),  REAL(bg2_y),  static_cast<size_t>(bg2_x.size()),  g_b2);

  // Background-corrected niche density z = (occ / bg) normalized on bg > BG_CUTOFF * max(bg)
  // Returns {z, has_positive_mass} so empty restricted domains produce NA rather than D=I=1!
  auto make_z = [&](const std::vector<double>& o, const std::vector<double>& b, const std::vector<uint8_t>* mask_opt) {
    std::vector<double> z(G, 0.0);
    double max_b = 0.0;
    for (double v : b) if (v > max_b) max_b = v;
    double b_thr = max_b * BG_CUTOFF;
    double sm = 0.0;
    for (size_t i = 0; i < G; ++i) {
      if (mask_opt && !(*mask_opt)[i]) continue;
      if (b[i] > b_thr && o[i] > 0.0) { z[i] = o[i] / b[i]; sm += z[i]; }
    }
    bool ok = (sm > 0.0);
    if (ok) { double inv = 1.0 / sm; for (size_t i = 0; i < G; ++i) z[i] *= inv; }
    return std::make_pair(std::move(z), ok);
  };

  // Compute Humboldt-inspired PNTI weighted by physical cell-edge lengths (dx vs dy):
  // Horizontal exposed edges (top/bottom) have physical length dx; vertical exposed edges
  // (left/right) have physical length dy -> invariant to non-square PC1/PC2 ranges!
  auto calc_pnti = [&](const std::vector<double>& o, const std::vector<double>& b) -> double {
    auto iso_mask = [&](const std::vector<double>& d, double prob) {
      std::vector<std::pair<double, size_t>> ord;
      ord.reserve(G);
      for (size_t i = 0; i < G; ++i) if (d[i] > 0.0) ord.emplace_back(d[i], i);
      std::sort(ord.begin(), ord.end(), [](const auto& a, const auto& c) { return a.first > c.first; });
      std::vector<uint8_t> m(G, 0);
      double acc = 0.0;
      for (const auto& kv : ord) {
        m[kv.second] = 1;
        acc += kv.first;
        if (acc >= prob) break;
      }
      return m;
    };
    auto m_occ = iso_mask(o, isopleth_prob);
    auto m_bg  = iso_mask(b, 0.95);

    std::vector<uint8_t> bg_edge(G, 0);
    for (int r = 0; r < R; ++r) {
      for (int c = 0; c < R; ++c) {
        size_t idx = static_cast<size_t>(r) * static_cast<size_t>(R) + static_cast<size_t>(c);
        if (!m_bg[idx]) continue;
        bool is_b = (r == 0 || r == R - 1 || c == 0 || c == R - 1);
        if (!is_b) {
          if (!m_bg[idx - 1] || !m_bg[idx + 1] || !m_bg[idx - static_cast<size_t>(R)] || !m_bg[idx + static_cast<size_t>(R)]) is_b = true;
        }
        if (is_b) bg_edge[idx] = 1;
      }
    }

    std::vector<uint8_t> trunc_zone(G, 0);
    for (int r = 0; r < R; ++r) {
      for (int c = 0; c < R; ++c) {
        size_t idx = static_cast<size_t>(r) * static_cast<size_t>(R) + static_cast<size_t>(c);
        if (!m_bg[idx]) { trunc_zone[idx] = 1; continue; }
        if (bg_edge[idx]) {
          int r0 = std::max(0, r - margin_cells), r1 = std::min(R - 1, r + margin_cells);
          int c0 = std::max(0, c - margin_cells), c1 = std::min(R - 1, c + margin_cells);
          for (int rr = r0; rr <= r1; ++rr)
            for (int cc = c0; cc <= c1; ++cc)
              trunc_zone[static_cast<size_t>(rr) * static_cast<size_t>(R) + static_cast<size_t>(cc)] = 1;
        }
      }
    }

    double perim_tot = 0.0, perim_trunc = 0.0;
    for (int r = 0; r < R; ++r) {
      for (int c = 0; c < R; ++c) {
        size_t idx = static_cast<size_t>(r) * static_cast<size_t>(R) + static_cast<size_t>(c);
        if (!m_occ[idx]) continue;
        double edge_len = 0.0;
        // Exposed top/bottom boundaries run horizontally (physical length dx)
        if (r == 0 || !m_occ[idx - static_cast<size_t>(R)]) edge_len += dx;
        if (r == R - 1 || !m_occ[idx + static_cast<size_t>(R)]) edge_len += dx;
        // Exposed left/right boundaries run vertically (physical length dy)
        if (c == 0 || !m_occ[idx - 1]) edge_len += dy;
        if (c == R - 1 || !m_occ[idx + 1]) edge_len += dy;
        if (edge_len > 0.0) {
          perim_tot += edge_len;
          if (trunc_zone[idx]) perim_trunc += edge_len;
        }
      }
    }
    return (perim_tot > 0.0) ? (perim_trunc / perim_tot) : 0.0;
  };

  double pnti1 = calc_pnti(g_o1, g_b1);
  double pnti2 = calc_pnti(g_o2, g_b2);

  // Shared analogous E-space mask using the SAME BG_CUTOFF = 1e-4 threshold!
  double mb1 = 0.0, mb2 = 0.0;
  for (size_t i = 0; i < G; ++i) { if (g_b1[i] > mb1) mb1 = g_b1[i]; if (g_b2[i] > mb2) mb2 = g_b2[i]; }
  std::vector<uint8_t> shared_mask(G, 0);
  size_t n_shared = 0, n_union = 0;
  for (size_t i = 0; i < G; ++i) {
    bool in1 = (mb1 > 0.0) && (g_b1[i] > mb1 * BG_CUTOFF);
    bool in2 = (mb2 > 0.0) && (g_b2[i] > mb2 * BG_CUTOFF);
    if (in1 || in2) ++n_union;
    if (in1 && in2) { shared_mask[i] = 1; ++n_shared; }
  }
  double prop_analogous = (n_union > 0) ? (static_cast<double>(n_shared) / static_cast<double>(n_union)) : 0.0;

  auto calc_DI = [&](const std::vector<double>& a, const std::vector<double>& c) -> std::pair<double, double> {
    double l1 = 0.0, h2 = 0.0;
    for (size_t i = 0; i < G; ++i) {
      l1 += std::abs(a[i] - c[i]);
      double ds = std::sqrt(a[i]) - std::sqrt(c[i]);
      h2 += ds * ds;
    }
    return {std::max(0.0, 1.0 - 0.5 * l1), std::max(0.0, 1.0 - 0.5 * h2)};
  };

  auto z1_all = make_z(g_o1, g_b1, nullptr);
  auto z2_all = make_z(g_o2, g_b2, nullptr);
  auto z1_sh  = make_z(g_o1, g_b1, &shared_mask);
  auto z2_sh  = make_z(g_o2, g_b2, &shared_mask);

  const bool not_valid = z1_all.second && z2_all.second;
  const bool ndt_valid = (n_shared > 0) && z1_sh.second && z2_sh.second;

  std::pair<double, double> not_obs = not_valid ? calc_DI(z1_all.first, z2_all.first)
                                                : std::make_pair(NA_REAL, NA_REAL);
  std::pair<double, double> ndt_obs = ndt_valid ? calc_DI(z1_sh.first, z2_sh.first)
                                                : std::make_pair(NA_REAL, NA_REAL);

  // Equivalency permutation tests for BOTH NOT and NDT in OpenMP!
  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  const size_t n1 = static_cast<size_t>(occ1_x.size());
  const size_t n2 = static_cast<size_t>(occ2_x.size());
  const size_t n_tot = n1 + n2;
  std::vector<double> pool_x(n_tot), pool_y(n_tot);
  for (size_t i = 0; i < n1; ++i) { pool_x[i] = occ1_x[static_cast<R_xlen_t>(i)]; pool_y[i] = occ1_y[static_cast<R_xlen_t>(i)]; }
  for (size_t i = 0; i < n2; ++i) { pool_x[n1 + i] = occ2_x[static_cast<R_xlen_t>(i)]; pool_y[n1 + i] = occ2_y[static_cast<R_xlen_t>(i)]; }

  int le_not_D = 0, le_ndt_D = 0;
  int n_valid_not_p = 0, n_valid_ndt_p = 0;
  if (n_perm > 0 && (not_valid || ndt_valid)) {
    std::exception_ptr eptr = nullptr;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:le_not_D,le_ndt_D,n_valid_not_p,n_valid_ndt_p) schedule(static) num_threads(nt) if(nt > 1 && n_perm >= 32)
#endif
    for (int p = 0; p < n_perm; ++p) {
      try {
        fesm4::Xoshiro256 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(p + 1) * 1000003ULL);
        std::vector<size_t> idx(n_tot);
        std::iota(idx.begin(), idx.end(), 0);
        for (size_t i = n_tot - 1; i > 0; --i) {
          size_t j = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(i + 1)));
          std::swap(idx[i], idx[j]);
        }
        std::vector<double> p1x(n1), p1y(n1), p2x(n2), p2y(n2);
        for (size_t i = 0; i < n1; ++i) { p1x[i] = pool_x[idx[i]]; p1y[i] = pool_y[idx[i]]; }
        for (size_t i = 0; i < n2; ++i) { p2x[i] = pool_x[idx[n1 + i]]; p2y[i] = pool_y[idx[n1 + i]]; }
        std::vector<double> ko1, ko2;
        kde_grid(p1x.data(), p1y.data(), n1, ko1);
        kde_grid(p2x.data(), p2y.data(), n2, ko2);
        if (not_valid) {
          auto za1 = make_z(ko1, g_b1, nullptr);
          auto za2 = make_z(ko2, g_b2, nullptr);
          if (za1.second && za2.second) {
            n_valid_not_p += 1;
            if (calc_DI(za1.first, za2.first).first <= not_obs.first + 1e-12) le_not_D += 1;
          }
        }
        if (ndt_valid) {
          auto zs1 = make_z(ko1, g_b1, &shared_mask);
          auto zs2 = make_z(ko2, g_b2, &shared_mask);
          if (zs1.second && zs2.second) {
            n_valid_ndt_p += 1;
            if (calc_DI(zs1.first, zs2.first).first <= ndt_obs.first + 1e-12) le_ndt_D += 1;
          }
        }
      } catch (...) {
#ifdef _OPENMP
#pragma omp critical
#endif
        if (!eptr) eptr = std::current_exception();
      }
    }
    if (eptr) std::rethrow_exception(eptr);
  }

  return List::create(
    _["PNTI_1"]         = pnti1,
    _["PNTI_2"]         = pnti2,
    _["prop_analogous"] = prop_analogous,
    _["NOT_D"]          = not_obs.first,
    _["NOT_I"]          = not_obs.second,
    _["NDT_D"]          = ndt_obs.first,
    _["NDT_I"]          = ndt_obs.second,
    _["p_equiv_NOT_D"]  = (n_perm > 0 && not_valid && n_valid_not_p > 0)
                            ? (static_cast<double>(le_not_D + 1) / static_cast<double>(n_valid_not_p + 1)) : NA_REAL,
    _["p_equiv_NDT_D"]  = (n_perm > 0 && ndt_valid && n_valid_ndt_p > 0)
                            ? (static_cast<double>(le_ndt_D + 1) / static_cast<double>(n_valid_ndt_p + 1)) : NA_REAL
  );
}

// ============================================================================
// 8. C++17 OpenMP Cellular-Automaton Dispersal Simulator (MigClim / kissmig / megaSDM)
//    engine_code: 0 = MigClim, 1 = kissmig, 2 = megaSDM
//    barrier_grid: 0 = passable, 1 = weak barrier (no landing), 2 = strong barrier (no crossing)
//    v0.4.1: symmetric supercover + diagonal corner-blocking in ALL engines, int32_t ages,
//    engine-gated LDD, bounded O(nt * N) exact integer reduction (1T == 8T bit-exact!).
// ============================================================================
// [[Rcpp::export(rng = false)]]
List simulate_dispersal_ca_cpp(IntegerVector init_occ,
                               NumericMatrix suit_steps,
                               IntegerVector barrier_grid,
                               int H, int W,
                               int engine_code = 0,
                               NumericVector disp_kernel = NumericVector::create(1.0),
                               double ldd_freq = 0.0,
                               int ldd_min_cells = 2,
                               int ldd_max_cells = 10,
                               int ini_mat_age = 1,
                               int full_mat_age = 1,
                               double moore_p_exp = 1.0,
                               int steps_per_period = 1,
                               int n_reps = 10,
                               int seed = 123,
                               int n_threads = 1,
                               double moore_p_extinct = 0.0,
                               double moore_p_corner = 0.7071067811865475) {
  if (H < 1 || W < 1) stop("`H` and `W` must be >= 1.");
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  const int n_periods = suit_steps.ncol();
  if (n_periods < 1) stop("`suit_steps` must have >= 1 period column.");
  if (static_cast<size_t>(init_occ.size()) != N || static_cast<size_t>(suit_steps.nrow()) != N) {
    stop("Grid dimensions mismatch in `simulate_dispersal_ca_cpp`.");
  }
  if (barrier_grid.size() != 0 && static_cast<size_t>(barrier_grid.size()) != N) {
    stop("`barrier_grid` must be empty or have length `H * W`.");
  }
  if (engine_code < 0 || engine_code > 2) stop("`engine_code` must be 0, 1, or 2.");
  if (!std::isfinite(ldd_freq) || ldd_freq < 0.0 || ldd_freq > 1.0) stop("`ldd_freq` must be in [0, 1].");
  if (!std::isfinite(moore_p_extinct) || moore_p_extinct < 0.0 || moore_p_extinct > 1.0) {
    stop("`moore_p_extinct` must be in [0, 1].");
  }
  if (!std::isfinite(moore_p_corner) || moore_p_corner < 0.0 || moore_p_corner > 1.0) {
    stop("`moore_p_corner` must be in [0, 1].");
  }
  if (!std::isfinite(moore_p_exp) || moore_p_exp < 0.0) {
    stop("`moore_p_exp` must be finite and non-negative.");
  }

  const int n_steps = std::max(1, n_periods * std::max(1, steps_per_period));
  const int B = std::max(1, n_reps);
  const int* init_p = INTEGER(init_occ);
  const double* suit_p = REAL(suit_steps);
  const int* bar_p = (barrier_grid.size() > 0) ? INTEGER(barrier_grid) : nullptr;
  const int ini_mat = std::max(1, ini_mat_age);
  const int full_mat = std::max(ini_mat, full_mat_age);

  // Build local radial dispersal kernel offsets & probabilities
  struct OffProb { int dr, dc; double p; };
  std::vector<OffProb> kernel;
  if (engine_code == 1) {
    // moore_weighted 3x3 Moore neighborhood (orthogonal weight 1.0, configurable diagonal moore_p_corner)
    for (int dr = -1; dr <= 1; ++dr) {
      for (int dc = -1; dc <= 1; ++dc) {
        if (dr == 0 && dc == 0) continue;
        double w = (dr != 0 && dc != 0) ? moore_p_corner : 1.0;
        if (w > 0.0) kernel.push_back({dr, dc, w});
      }
    }
  } else {
    int max_r = static_cast<int>(disp_kernel.size());
    if (max_r < 1) stop("`disp_kernel` must have length >= 1.");
    const double* dk = REAL(disp_kernel);
    for (int i = 0; i < max_r; ++i) {
      if (!std::isfinite(dk[i]) || dk[i] < 0.0 || dk[i] > 1.0) {
        stop("`disp_kernel` probabilities must be finite in [0, 1].");
      }
    }
    for (int dr = -max_r; dr <= max_r; ++dr) {
      for (int dc = -max_r; dc <= max_r; ++dc) {
        if (dr == 0 && dc == 0) continue;
        double dist = std::hypot(static_cast<double>(dr), static_cast<double>(dc));
        // Nearest-ring integer distance (floor(dist + 0.5)) so length-1 disp_kernel includes 8-cell Moore ring!
        int d_bin = static_cast<int>(std::floor(dist + 0.5));
        if (d_bin >= 1 && d_bin <= max_r && dk[d_bin - 1] > 0.0) {
          kernel.push_back({dr, dc, std::min(1.0, dk[d_bin - 1])});
        }
      }
    }
  }

  // Bounded-memory O(nt * N) exact integer accumulators -> bit-identical 1T == 8T!
  int nt = std::max(1, std::min(n_threads, B));
#ifndef _OPENMP
  nt = 1;
#endif

  std::vector<std::vector<int32_t>> loc_occ(static_cast<size_t>(nt), std::vector<int32_t>(N, 0));
  std::vector<std::vector<int32_t>> loc_ever(static_cast<size_t>(nt), std::vector<int32_t>(N, 0));
  std::vector<std::vector<int64_t>> loc_arr_sum(static_cast<size_t>(nt), std::vector<int64_t>(N, 0));
  std::vector<std::vector<int32_t>> loc_arr_cnt(static_cast<size_t>(nt), std::vector<int32_t>(N, 0));
  std::vector<std::vector<int64_t>> loc_area(static_cast<size_t>(nt), std::vector<int64_t>(static_cast<size_t>(n_steps + 1), 0));

  // Preallocate per-thread scratch buffers outside OpenMP (zero barrier-deadlock UB!)
  std::vector<std::vector<int32_t>> age_pool(static_cast<size_t>(nt), std::vector<int32_t>(N, 0));
  std::vector<std::vector<int32_t>> next_age_pool(static_cast<size_t>(nt), std::vector<int32_t>(N, 0));
  std::vector<std::vector<int32_t>> arr_pool(static_cast<size_t>(nt), std::vector<int32_t>(N, -1));
  std::vector<std::vector<double>> p_no_col_pool(static_cast<size_t>(nt), std::vector<double>(N, 1.0));
  std::vector<std::vector<size_t>> mature_src_pool(static_cast<size_t>(nt));
  std::vector<std::vector<size_t>> touched_pool(static_cast<size_t>(nt));
  for (int t = 0; t < nt; ++t) {
    mature_src_pool[static_cast<size_t>(t)].reserve(N / 4 + 16);
    touched_pool[static_cast<size_t>(t)].reserve(N / 4 + 16);
  }

  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && B > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    int32_t* p_occ      = loc_occ[static_cast<size_t>(tid)].data();
    int32_t* p_ever     = loc_ever[static_cast<size_t>(tid)].data();
    int64_t* p_arr_sum  = loc_arr_sum[static_cast<size_t>(tid)].data();
    int32_t* p_arr_cnt  = loc_arr_cnt[static_cast<size_t>(tid)].data();
    int64_t* p_area_sum = loc_area[static_cast<size_t>(tid)].data();

    std::vector<int32_t>& age      = age_pool[static_cast<size_t>(tid)];
    std::vector<int32_t>& next_age = next_age_pool[static_cast<size_t>(tid)];
    std::vector<int32_t>& arr      = arr_pool[static_cast<size_t>(tid)];
    std::vector<size_t>& mature_src = mature_src_pool[static_cast<size_t>(tid)];
    std::vector<double>& p_no_col  = p_no_col_pool[static_cast<size_t>(tid)];
    std::vector<size_t>& touched   = touched_pool[static_cast<size_t>(tid)];

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int rep = 0; rep < B; ++rep) {
      if (failed.load(std::memory_order_relaxed)) continue;
      try {
        fesm4::Xoshiro256 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(rep + 1) * 1000003ULL);
        std::fill(age.begin(), age.end(), 0);
        std::fill(arr.begin(), arr.end(), -1);
        std::fill(p_no_col.begin(), p_no_col.end(), 1.0);

        int64_t init_n = 0;
        for (size_t i = 0; i < N; ++i) {
          if (init_p[i] == 1 && (!bar_p || bar_p[i] == 0)) {
            age[i] = full_mat;
            arr[i] = 0;
            ++init_n;
          }
        }
        p_area_sum[0] += init_n;

        for (int st = 1; st <= n_steps; ++st) {
          int per = std::min(n_periods - 1, (st - 1) / std::max(1, steps_per_period));
          const double* s_col = suit_p + static_cast<size_t>(per) * N;

          // 1. Survival & aging of existing populations + gather mature propagule sources
          mature_src.clear();
          std::fill(next_age.begin(), next_age.end(), 0);
          for (size_t i = 0; i < N; ++i) {
            if (age[i] > 0) {
              double sv = s_col[i];
              bool bar_blk = (bar_p && bar_p[i] > 0);
              bool ext_hit = (engine_code == 1 && moore_p_extinct > 0.0 && rng.next_unif01() < moore_p_extinct);
              if (std::isfinite(sv) && sv > 0.0 && !bar_blk && !ext_hit) {
                next_age[i] = (age[i] < 1000000000) ? (age[i] + 1) : 1000000000;
                if (age[i] >= ini_mat) mature_src.push_back(i);
              }
            }
          }

          // 2. Short-distance colonization from mature sources
          touched.clear();
          for (size_t src : mature_src) {
            int r0 = static_cast<int>(src / static_cast<size_t>(W));
            int c0 = static_cast<int>(src % static_cast<size_t>(W));
            double mat_mult = 1.0;
            if (full_mat > ini_mat) {
              mat_mult = std::min(1.0, static_cast<double>(age[src] - ini_mat + 1) /
                                       static_cast<double>(full_mat - ini_mat + 1));
            }

            for (const auto& op : kernel) {
              int r1 = r0 + op.dr, c1 = c0 + op.dc;
              if (r1 < 0 || r1 >= H || c1 < 0 || c1 >= W) continue;
              size_t dst = static_cast<size_t>(r1) * static_cast<size_t>(W) + static_cast<size_t>(c1);
              if (next_age[dst] > 0) continue; // already occupied
              double sv = s_col[dst];
              if (!std::isfinite(sv) || sv <= 0.0) continue;
              if (bar_p && bar_p[dst] > 0) continue; // weak or strong barrier prevents landing
              // Symmetric supercover + diagonal corner-blocking across ALL engines!
              if (bar_p && ((op.dr != 0 && op.dc != 0) || std::abs(op.dr) > 1 || std::abs(op.dc) > 1)) {
                if (fesm4::supercover_hits_strong_barrier(r0, c0, r1, c1, bar_p, H, W)) continue;
              }

              double p_event = 0.0;
              if (engine_code == 1) {
                // moore_weighted: p = w_dir * suit^alpha
                p_event = std::min(1.0, op.p * std::pow(std::min(1.0, sv), moore_p_exp));
              } else if (engine_code == 2) {
                // radial_suitability: suitability-gated radial kernel advance
                p_event = std::min(1.0, op.p * std::min(1.0, sv));
              } else {
                // radial_maturity: propagule production * kernel_prob * suitability
                p_event = std::min(1.0, mat_mult * op.p * std::min(1.0, sv));
              }

              if (p_event > 0.0) {
                if (p_no_col[dst] == 1.0) touched.push_back(dst);
                p_no_col[dst] *= (1.0 - p_event);
              }
            }

            // 3. Long-Distance Dispersal (strictly MigClim mode: engine_code == 0): can jump barriers!
            if (engine_code == 0 && ldd_freq > 0.0 && ldd_max_cells >= ldd_min_cells && ldd_max_cells > 0) {
              if (rng.next_unif01() < ldd_freq * mat_mult) {
                double ang = rng.next_unif01() * 6.283185307179586;
                double rad = static_cast<double>(ldd_min_cells) +
                             rng.next_unif01() * static_cast<double>(ldd_max_cells - ldd_min_cells);
                int r1 = r0 + static_cast<int>(std::llround(rad * std::sin(ang)));
                int c1 = c0 + static_cast<int>(std::llround(rad * std::cos(ang)));
                if (r1 >= 0 && r1 < H && c1 >= 0 && c1 < W) {
                  size_t dst = static_cast<size_t>(r1) * static_cast<size_t>(W) + static_cast<size_t>(c1);
                  double sv = s_col[dst];
                  if (next_age[dst] == 0 && !std::isnan(sv) && sv > 0.0 && (!bar_p || bar_p[dst] == 0)) {
                    if (rng.next_unif01() < std::min(1.0, sv)) {
                      next_age[dst] = 1;
                      if (arr[dst] < 0) arr[dst] = st;
                    }
                  }
                }
              }
            }
          }

          // Resolve Bernoulli colonization draws on touched candidate cells
          for (size_t dst : touched) {
            double p_col = 1.0 - p_no_col[dst];
            p_no_col[dst] = 1.0;
            if (next_age[dst] == 0 && rng.next_unif01() < p_col) {
              next_age[dst] = 1;
              if (arr[dst] < 0) arr[dst] = st;
            }
          }

          age.swap(next_age);
          int64_t cnt_st = 0;
          for (size_t i = 0; i < N; ++i) if (age[i] > 0) ++cnt_st;
          p_area_sum[st] += cnt_st;
        }

        // Accumulate exact integer replicate statistics into thread-local buffers
        for (size_t i = 0; i < N; ++i) {
          if (age[i] > 0) p_occ[i] += 1;
          if (arr[i] >= 0) {
            p_ever[i]    += 1;
            p_arr_sum[i] += static_cast<int64_t>(arr[i]);
            p_arr_cnt[i] += 1;
          }
        }
      } catch (...) {
        failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical
#endif
        if (!eptr) eptr = std::current_exception();
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  // Exact integer reduction across threads -> 100% bit-invariant to n_threads!
  std::vector<int32_t> occ_final_cnt(N, 0);
  std::vector<int32_t> ever_cnt(N, 0);
  std::vector<int64_t> arr_sum(N, 0);
  std::vector<int32_t> arr_cnt(N, 0);
  std::vector<int64_t> step_area_sum(static_cast<size_t>(n_steps + 1), 0);

  for (int t = 0; t < nt; ++t) {
    const auto& lo = loc_occ[static_cast<size_t>(t)];
    const auto& le = loc_ever[static_cast<size_t>(t)];
    const auto& ls = loc_arr_sum[static_cast<size_t>(t)];
    const auto& lc = loc_arr_cnt[static_cast<size_t>(t)];
    const auto& la = loc_area[static_cast<size_t>(t)];
    for (size_t i = 0; i < N; ++i) {
      occ_final_cnt[i] += lo[i];
      ever_cnt[i]      += le[i];
      arr_sum[i]       += ls[i];
      arr_cnt[i]       += lc[i];
    }
    for (int st = 0; st <= n_steps; ++st) step_area_sum[static_cast<size_t>(st)] += la[static_cast<size_t>(st)];
  }

  NumericVector prob_final(static_cast<R_xlen_t>(N)), ever_prob(static_cast<R_xlen_t>(N)),
                arr_mean(static_cast<R_xlen_t>(N), NA_REAL);
  const double inv_B = 1.0 / static_cast<double>(B);
  for (size_t i = 0; i < N; ++i) {
    prob_final[static_cast<R_xlen_t>(i)] = static_cast<double>(occ_final_cnt[i]) * inv_B;
    ever_prob[static_cast<R_xlen_t>(i)]  = static_cast<double>(ever_cnt[i]) * inv_B;
    if (arr_cnt[i] > 0) arr_mean[static_cast<R_xlen_t>(i)] = static_cast<double>(arr_sum[i]) / static_cast<double>(arr_cnt[i]);
  }
  NumericVector step_area_mean(n_steps + 1);
  for (int st = 0; st <= n_steps; ++st) step_area_mean[st] = static_cast<double>(step_area_sum[static_cast<size_t>(st)]) * inv_B;

  return List::create(
    _["prob_final"]          = prob_final,
    _["ever_colonized_prob"] = ever_prob,
    _["arrival_step_mean"]   = arr_mean,
    _["step_area_cells"]     = step_area_mean
  );
}
