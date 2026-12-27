#include <Rcpp.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

static constexpr double FE2_EARTH_R = 6371008.8;
static constexpr double FE2_D2R     = 3.14159265358979323846 / 180.0;

static inline double dist_2d(double x1, double y1, double x2, double y2, bool is_ll) noexcept {
  if (!is_ll) {
    double dx = x2 - x1;
    double dy = y2 - y1;
    return std::sqrt(dx * dx + dy * dy);
  }
  double dlat = (y2 - y1) * FE2_D2R;
  double dlon = (x2 - x1) * FE2_D2R;
  double s1 = std::sin(0.5 * dlat);
  double s2 = std::sin(0.5 * dlon);
  double a = s1 * s1 + std::cos(y1 * FE2_D2R) * std::cos(y2 * FE2_D2R) * s2 * s2;
  if (a > 1.0) a = 1.0;
  if (a < 0.0) a = 0.0;
  return 2.0 * FE2_EARTH_R * std::asin(std::sqrt(a));
}

struct Xoshiro256FE {
  uint64_t s[4];
  static inline uint64_t sm64(uint64_t& x) noexcept {
    uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  explicit Xoshiro256FE(uint64_t seed) noexcept {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) s[i] = sm64(x);
  }
  static inline uint64_t rotl(uint64_t x, int k) noexcept { return (x << k) | (x >> (64 - k)); }
  inline uint64_t next_u64() noexcept {
    const uint64_t r = rotl(s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
  }
  inline uint64_t next_below(uint64_t bound) noexcept {
    if (bound <= 1ULL) return 0ULL;
    uint64_t th = (-bound) % bound;
    for (;;) { uint64_t r = next_u64(); if (r >= th) return r % bound; }
  }
};

// Exact 1-Wasserstein distance between two sorted empirical distributions a[na], b[nb]
static double wasserstein_1d_sorted(const std::vector<double>& a, const std::vector<double>& b) {
  size_t na = a.size(), nb = b.size();
  if (na == 0 || nb == 0) return std::numeric_limits<double>::infinity();
  size_t ia = 0, ib = 0;
  double ca = 0.0, cb = 0.0;
  double inv_a = 1.0 / static_cast<double>(na);
  double inv_b = 1.0 / static_cast<double>(nb);
  double prev_x = std::min(a[0], b[0]);
  double w1 = 0.0;
  while (ia < na || ib < nb) {
    double xa = (ia < na) ? a[ia] : std::numeric_limits<double>::infinity();
    double xb = (ib < nb) ? b[ib] : std::numeric_limits<double>::infinity();
    double cur_x = std::min(xa, xb);
    w1 += std::abs(ca - cb) * (cur_x - prev_x);
    prev_x = cur_x;
    while (ia < na && a[ia] <= cur_x) { ca += inv_a; ++ia; }
    while (ib < nb && b[ib] <= cur_x) { cb += inv_b; ++ib; }
  }
  return w1;
}

// 1D squared Euclidean Distance Transform (Felzenszwalb & Huttenlocher 2012)
static void edt_1d_fe(const double* f, double* d, int n, double step_sq,
                      std::vector<int>& v, std::vector<double>& z) {
  int k = 0;
  v[0] = 0;
  z[0] = -std::numeric_limits<double>::infinity();
  z[1] =  std::numeric_limits<double>::infinity();
  for (int q = 1; q < n; ++q) {
    double fq = f[q];
    if (!std::isfinite(fq)) continue;
    double s = 0.0;
    for (;;) {
      int vk = v[static_cast<size_t>(k)];
      double fv = f[vk];
      if (!std::isfinite(fv)) { k = -1; break; }
      double dq = static_cast<double>(q), dv = static_cast<double>(vk);
      s = ((fq + step_sq * dq * dq) - (fv + step_sq * dv * dv)) / (2.0 * step_sq * (dq - dv));
      if (s <= z[static_cast<size_t>(k)]) { --k; if (k < 0) break; } else break;
    }
    ++k;
    v[static_cast<size_t>(k)] = q;
    z[static_cast<size_t>(k)] = (k == 0) ? -std::numeric_limits<double>::infinity() : s;
    z[static_cast<size_t>(k + 1)] = std::numeric_limits<double>::infinity();
  }
  int cur = 0;
  for (int q = 0; q < n; ++q) {
    while (z[static_cast<size_t>(cur + 1)] < static_cast<double>(q)) ++cur;
    int vk = v[static_cast<size_t>(cur)];
    double fv = f[vk];
    if (!std::isfinite(fv)) d[q] = std::numeric_limits<double>::infinity();
    else { double df = static_cast<double>(q - vk); d[q] = step_sq * df * df + fv; }
  }
}

struct DSU2 {
  std::vector<int32_t> p, r;
  void init(size_t n) { p.resize(n); r.assign(n, 0); for (size_t i = 0; i < n; ++i) p[i] = static_cast<int32_t>(i); }
  int32_t find(int32_t x) noexcept {
    while (p[static_cast<size_t>(x)] != x) {
      p[static_cast<size_t>(x)] = p[static_cast<size_t>(p[static_cast<size_t>(x)])];
      x = p[static_cast<size_t>(x)];
    }
    return x;
  }
  void unite(int32_t a, int32_t b) noexcept {
    a = find(a); b = find(b);
    if (a == b) return;
    if (r[static_cast<size_t>(a)] < r[static_cast<size_t>(b)]) std::swap(a, b);
    p[static_cast<size_t>(b)] = a;
    if (r[static_cast<size_t>(a)] == r[static_cast<size_t>(b)]) r[static_cast<size_t>(a)]++;
  }
};

struct KdeScratch2 {
  std::vector<double> og, tmp, kx, ky;
};

// Fast 2D separable Gaussian blur on R x R grid with transposed Pass-1 buffer (unit-stride Pass-2, 0.0 ULP)
static void gaussian_kde_2d_scratch(const double* x, const double* y, int n_pts,
                                    double xmin, double xmax, double ymin, double ymax,
                                    int R, double bw_x, double bw_y,
                                    std::vector<double>& out_grid,
                                    std::vector<double>& tmp,
                                    std::vector<double>& kx,
                                    std::vector<double>& ky) {
  if (R < 2) { out_grid.clear(); return; }
  size_t RR = static_cast<size_t>(R) * static_cast<size_t>(R);
  out_grid.assign(RR, 0.0);
  if (n_pts <= 0 || !std::isfinite(xmin) || !std::isfinite(xmax) ||
      !std::isfinite(ymin) || !std::isfinite(ymax) ||
      xmax <= xmin || ymax <= ymin) return;

  double dx = (xmax - xmin) / static_cast<double>(R - 1);
  double dy = (ymax - ymin) / static_cast<double>(R - 1);
  double sx = std::max(0.5, bw_x / dx);
  double sy = std::max(0.5, bw_y / dy);

  // Bin points onto R x R grid via bilinear splatting
  for (int i = 0; i < n_pts; ++i) {
    if (!std::isfinite(x[i]) || !std::isfinite(y[i])) continue;
    double fx = (x[i] - xmin) / dx;
    double fy = (y[i] - ymin) / dy;
    if (!std::isfinite(fx) || !std::isfinite(fy) ||
        fx < 0.0 || fx > static_cast<double>(R - 1) ||
        fy < 0.0 || fy > static_cast<double>(R - 1)) continue;
    int ix = static_cast<int>(std::floor(fx));
    int iy = static_cast<int>(std::floor(fy));
    if (ix < 0) ix = 0;
    if (iy < 0) iy = 0;
    if (ix >= R - 1) ix = R - 2;
    if (iy >= R - 1) iy = R - 2;
    double tx = fx - ix, ty = fy - iy;
    out_grid[static_cast<size_t>(iy) * static_cast<size_t>(R) + static_cast<size_t>(ix)]             += (1.0 - tx) * (1.0 - ty);
    out_grid[static_cast<size_t>(iy) * static_cast<size_t>(R) + static_cast<size_t>(ix + 1)]         += tx * (1.0 - ty);
    out_grid[static_cast<size_t>(iy + 1) * static_cast<size_t>(R) + static_cast<size_t>(ix)]         += (1.0 - tx) * ty;
    out_grid[static_cast<size_t>(iy + 1) * static_cast<size_t>(R) + static_cast<size_t>(ix + 1)]     += tx * ty;
  }

  // Separable 1D Gaussian convolution along X (transposed output) then Y (unit-stride reads)
  int rx = std::min(R - 1, std::max(1, static_cast<int>(std::ceil(4.0 * sx))));
  int ry = std::min(R - 1, std::max(1, static_cast<int>(std::ceil(4.0 * sy))));
  kx.resize(static_cast<size_t>(2 * rx + 1));
  ky.resize(static_cast<size_t>(2 * ry + 1));
  double skx = 0.0, sky = 0.0;
  for (int d = -rx; d <= rx; ++d) { kx[static_cast<size_t>(d + rx)] = std::exp(-0.5 * (d * d) / (sx * sx)); skx += kx[static_cast<size_t>(d + rx)]; }
  for (int d = -ry; d <= ry; ++d) { ky[static_cast<size_t>(d + ry)] = std::exp(-0.5 * (d * d) / (sy * sy)); sky += ky[static_cast<size_t>(d + ry)]; }
  for (double& v : kx) v /= skx;
  for (double& v : ky) v /= sky;

  tmp.assign(RR, 0.0);
  const size_t Ru = static_cast<size_t>(R);
  for (int r = 0; r < R; ++r) {
    const double* row_in = out_grid.data() + static_cast<size_t>(r) * Ru;
    for (int c = 0; c < R; ++c) {
      double acc = 0.0;
      for (int d = -rx; d <= rx; ++d) {
        int cc = c + d;
        if (cc >= 0 && cc < R) acc += row_in[static_cast<size_t>(cc)] * kx[static_cast<size_t>(d + rx)];
      }
      tmp[static_cast<size_t>(c) * Ru + static_cast<size_t>(r)] = acc;
    }
  }
  for (int c = 0; c < R; ++c) {
    const double* col_t = tmp.data() + static_cast<size_t>(c) * Ru;
    for (int r = 0; r < R; ++r) {
      double acc = 0.0;
      for (int d = -ry; d <= ry; ++d) {
        int rr = r + d;
        if (rr >= 0 && rr < R) acc += col_t[static_cast<size_t>(rr)] * ky[static_cast<size_t>(d + ry)];
      }
      out_grid[static_cast<size_t>(r) * Ru + static_cast<size_t>(c)] = acc;
    }
  }
}

static void gaussian_kde_2d(const double* x, const double* y, int n_pts,
                            double xmin, double xmax, double ymin, double ymax,
                            int R, double bw_x, double bw_y,
                            std::vector<double>& out_grid) {
  std::vector<double> tmp, kx, ky;
  gaussian_kde_2d_scratch(x, y, n_pts, xmin, xmax, ymin, ymax, R, bw_x, bw_y, out_grid, tmp, kx, ky);
}

static inline void ecospat_href_bw(const double* x, const double* y, int n,
                                   double xmin, double xmax, double ymin, double ymax,
                                   double fb_x, double fb_y,
                                   double& out_bwx, double& out_bwy) noexcept {
  double rx = xmax - xmin;
  double ry = ymax - ymin;
  if (n < 2 || !std::isfinite(rx) || rx <= 0.0 || !std::isfinite(ry) || ry <= 0.0) {
    out_bwx = fb_x; out_bwy = fb_y; return;
  }
  double mx = 0.0, my = 0.0;
  int nf = 0;
  for (int i = 0; i < n; ++i) {
    if (std::isfinite(x[i]) && std::isfinite(y[i])) {
      mx += x[i]; my += y[i]; ++nf;
    }
  }
  if (nf < 2) { out_bwx = fb_x; out_bwy = fb_y; return; }
  mx /= static_cast<double>(nf);
  my /= static_cast<double>(nf);
  double vx = 0.0, vy = 0.0;
  for (int i = 0; i < n; ++i) {
    if (std::isfinite(x[i]) && std::isfinite(y[i])) {
      double dx = x[i] - mx;
      double dy = y[i] - my;
      vx += dx * dx;
      vy += dy * dy;
    }
  }
  double denom = static_cast<double>(nf - 1);
  vx /= denom;
  vy /= denom;
  double vxr = vx / (rx * rx);
  double vyr = vy / (ry * ry);
  double sdxy_r = std::sqrt(0.5 * (vxr + vyr));
  double href_r = sdxy_r * std::pow(static_cast<double>(nf), -1.0 / 6.0);
  if (!std::isfinite(href_r) || href_r <= 0.0) {
    out_bwx = fb_x; out_bwy = fb_y; return;
  }
  out_bwx = std::max(1e-6, href_r * rx);
  out_bwy = std::max(1e-6, href_r * ry);
}

static inline void calc_di_from_grids(const std::vector<double>& z1, const std::vector<double>& z2,
                                      double& D_out, double& I_out) noexcept {
  double sum_abs = 0.0, sum_sq_sqrt = 0.0;
  for (size_t i = 0; i < z1.size(); ++i) {
    double a = z1[i], b = z2[i];
    sum_abs += std::abs(a - b);
    double ds = std::sqrt(a) - std::sqrt(b);
    sum_sq_sqrt += ds * ds;
  }
  D_out = std::max(0.0, std::min(1.0, 1.0 - 0.5 * sum_abs));
  I_out = std::max(0.0, std::min(1.0, 1.0 - 0.5 * sum_sq_sqrt));
}

} // namespace

// 1. C++17 kNNDM exact pairwise distance + candidate Wasserstein-1 scoring
// [[Rcpp::export(rng = false)]]
List knndm_score_candidates_cpp(NumericVector tr_x, NumericVector tr_y,
                                NumericVector pred_x, NumericVector pred_y,
                                IntegerMatrix cand_folds,
                                bool is_lonlat,
                                int n_threads = 1) {
  int n_tr = tr_x.size();
  int n_pr = pred_x.size();
  int n_cand = cand_folds.ncol();
  if (n_tr < 1 || n_pr < 1) stop("`tr_x` and `pred_x` must be non-empty.");
  if (tr_y.size() != n_tr) stop("`tr_y` length must equal length(tr_x).");
  if (pred_y.size() != n_pr) stop("`pred_y` length must equal length(pred_x).");
  if (cand_folds.nrow() != n_tr) stop("`cand_folds` nrow must equal length(tr_x).");

  const double* tx = REAL(tr_x);
  const double* ty = REAL(tr_y);
  const double* px = REAL(pred_x);
  const double* py = REAL(pred_y);

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  // Full N x N training distance matrix
  std::vector<double> D_tr(static_cast<size_t>(n_tr) * static_cast<size_t>(n_tr), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int i = 0; i < n_tr; ++i) {
    for (int j = i + 1; j < n_tr; ++j) {
      double d = dist_2d(tx[i], ty[i], tx[j], ty[j], is_lonlat);
      D_tr[static_cast<size_t>(i) * static_cast<size_t>(n_tr) + static_cast<size_t>(j)] = d;
      D_tr[static_cast<size_t>(j) * static_cast<size_t>(n_tr) + static_cast<size_t>(i)] = d;
    }
  }

  // Target prediction-to-nearest-training distance distribution G_ij
  std::vector<double> G_ij(static_cast<size_t>(n_pr));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int m = 0; m < n_pr; ++m) {
    double best = std::numeric_limits<double>::infinity();
    for (int i = 0; i < n_tr; ++i) {
      double d = dist_2d(px[m], py[m], tx[i], ty[i], is_lonlat);
      if (d < best) best = d;
    }
    G_ij[static_cast<size_t>(m)] = best;
  }
  std::sort(G_ij.begin(), G_ij.end());

  // Score each candidate fold assignment by exact Wasserstein-1 distance W1(G_ij, G_cv)
  NumericVector w1_scores(n_cand, NA_REAL);
  double* w1p = REAL(w1_scores);
  const int* cf = INTEGER(cand_folds);

  std::vector<std::vector<double>> gcv_pool(
    static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(n_tr)));
  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double>& G_cv = gcv_pool[static_cast<size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int c = 0; c < n_cand; ++c) {
      if (failed.load(std::memory_order_relaxed)) continue;
      try {
        const int* fold = cf + static_cast<size_t>(c) * static_cast<size_t>(n_tr);
        bool ok = true;
        for (int i = 0; i < n_tr; ++i) {
          int fi = fold[i];
          double best = std::numeric_limits<double>::infinity();
          const double* row_d = D_tr.data() + static_cast<size_t>(i) * static_cast<size_t>(n_tr);
          for (int j = 0; j < n_tr; ++j) {
            if (fold[j] != fi && row_d[j] < best) best = row_d[j];
          }
          if (!std::isfinite(best)) { ok = false; break; }
          G_cv[static_cast<size_t>(i)] = best;
        }
        if (ok) {
          std::sort(G_cv.begin(), G_cv.end());
          w1p[c] = wasserstein_1d_sorted(G_ij, G_cv);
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

  return List::create(_["w1"] = w1_scores, _["G_ij"] = NumericVector(G_ij.begin(), G_ij.end()));
}

// 2. C++17 OpenMP 2D Gaussian KDE Target-Group Sampling-Bias Surface
// [[Rcpp::export(rng = false)]]
NumericVector kde_bias_cpp(NumericVector qx, NumericVector qy,
                           NumericVector ox, NumericVector oy,
                           double bw_m,
                           bool is_lonlat,
                           int n_threads = 1) {
  int nq = qx.size();
  int no = ox.size();
  if (qy.size() != nq) stop("`qx` and `qy` must have equal length.");
  if (oy.size() != no) stop("`ox` and `oy` must have equal length.");
  NumericVector out(nq, 0.0);
  if (nq == 0 || no == 0 || !std::isfinite(bw_m) || bw_m <= 0.0) return out;

  const double* px = REAL(qx);
  const double* py = REAL(qy);
  const double* rx = REAL(ox);
  const double* ry = REAL(oy);
  double* op = REAL(out);

  double cut_m = 4.0 * bw_m;
  double cut_sq = cut_m * cut_m;
  double inv_2bw2 = 0.5 / (bw_m * bw_m);
  double cut_deg_lat = cut_m / 111000.0;
  double half_ang = 0.5 * cut_m / 6371008.8;
  double sin_half_cut = (half_ang < 0.5 * 3.14159265358979323846) ? std::sin(half_ang) : 1.0;

  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int i = 0; i < nq; ++i) {
    double xi = px[i], yi = py[i];
    if (!std::isfinite(xi) || !std::isfinite(yi)) { op[i] = NA_REAL; continue; }
    double acc = 0.0;
    if (!is_lonlat) {
      for (int j = 0; j < no; ++j) {
        double dx = xi - rx[j];
        if (std::abs(dx) > cut_m) continue;
        double dy = yi - ry[j];
        if (std::abs(dy) > cut_m) continue;
        double d2 = dx * dx + dy * dy;
        if (d2 <= cut_sq) acc += std::exp(-d2 * inv_2bw2);
      }
    } else {
      double max_lat = std::abs(yi) + cut_deg_lat;
      bool full_lon = (max_lat >= 89.0 || half_ang >= 0.5 * 3.14159265358979323846);
      double cut_deg_lon = 180.0;
      if (!full_lon) {
        double ratio = sin_half_cut / std::cos(max_lat * FE2_D2R);
        if (ratio < 1.0) {
          cut_deg_lon = std::min(180.0, 2.0 * std::asin(ratio) / FE2_D2R + 1e-6);
        } else {
          full_lon = true;
        }
      }
      for (int j = 0; j < no; ++j) {
        if (std::abs(yi - ry[j]) > cut_deg_lat) continue;
        if (!full_lon) {
          double dlon = std::fmod(std::abs(xi - rx[j]), 360.0);
          if (dlon > 180.0) dlon = 360.0 - dlon;
          if (dlon > cut_deg_lon) continue;
        }
        double d = dist_2d(xi, yi, rx[j], ry[j], true);
        if (d <= cut_m) acc += std::exp(-(d * d) * inv_2bw2);
      }
    }
    op[i] = acc;
  }
  return out;
}

// 3. C++17 Union-Find A Posteriori OBR Patch Filter (Mendes et al. 2020 / flexsdm::msdm_posteriori)
// [[Rcpp::export(rng = false)]]
IntegerVector msdm_obr_patches_cpp(IntegerVector bin_rowmajor,
                                   IntegerVector pres_cells_1based,
                                   int H, int W) {
  if (H < 1 || W < 1) stop("`H` and `W` must be positive integers.");
  if (static_cast<size_t>(H) > static_cast<size_t>(R_XLEN_T_MAX) / static_cast<size_t>(W)) {
    stop("Grid dimensions `H * W` exceed supported size.");
  }
  size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  if (static_cast<size_t>(bin_rowmajor.size()) != N) stop("`bin_rowmajor` length must equal H * W.");
  const int* bin = INTEGER(bin_rowmajor);

  DSU2 dsu;
  dsu.init(N);

  for (int r = 0; r < H; ++r) {
    size_t ro = static_cast<size_t>(r) * static_cast<size_t>(W);
    for (int c = 0; c < W; ++c) {
      size_t idx = ro + static_cast<size_t>(c);
      if (bin[idx] != 1) continue;
      if (c > 0 && bin[idx - 1] == 1) dsu.unite(static_cast<int32_t>(idx), static_cast<int32_t>(idx - 1));
      if (r > 0) {
        size_t up = idx - static_cast<size_t>(W);
        if (bin[up] == 1) dsu.unite(static_cast<int32_t>(idx), static_cast<int32_t>(up));
        if (c > 0 && bin[up - 1] == 1) dsu.unite(static_cast<int32_t>(idx), static_cast<int32_t>(up - 1));
        if (c + 1 < W && bin[up + 1] == 1) dsu.unite(static_cast<int32_t>(idx), static_cast<int32_t>(up + 1));
      }
    }
  }

  std::vector<uint8_t> keep_root(N, 0);
  for (int k = 0; k < pres_cells_1based.size(); ++k) {
    int c0 = pres_cells_1based[k] - 1;
    if (c0 >= 0 && static_cast<size_t>(c0) < N && bin[static_cast<size_t>(c0)] == 1) {
      keep_root[static_cast<size_t>(dsu.find(c0))] = 1;
    }
  }

  IntegerVector out(static_cast<R_xlen_t>(N));
  int* op = INTEGER(out);
  for (size_t i = 0; i < N; ++i) {
    if (bin[i] == NA_INTEGER) op[i] = NA_INTEGER;
    else if (bin[i] == 1)     op[i] = keep_root[static_cast<size_t>(dsu.find(static_cast<int32_t>(i)))] ? 1 : 0;
    else                      op[i] = 0;
  }
  return out;
}

// 4. C++17 O(H * W) Multi-Step Constrained Dispersal Engine
// [[Rcpp::export(rng = false)]]
IntegerMatrix dispersal_step_edt_cpp(IntegerMatrix slices_mat,
                                     int H, int W,
                                     NumericVector dx_row_m,
                                     double dy_m,
                                     NumericVector max_dist_m_steps,
                                     int n_threads = 1) {
  // slices_mat: [H*W x T] (0/1/NA), column 0 = baseline, columns 1..T-1 = consecutive future steps
  if (H < 1 || W < 1) stop("`H` and `W` must be positive integers.");
  const size_t hu = static_cast<size_t>(H);
  const size_t wu = static_cast<size_t>(W);
  if (hu > static_cast<size_t>(R_XLEN_T_MAX) / wu) stop("Grid dimensions `H * W` exceed supported size.");
  size_t N = hu * wu;
  int T = slices_mat.ncol();
  if (static_cast<size_t>(slices_mat.nrow()) != N) stop("`slices_mat` nrow must equal H * W.");
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal H.");
  const double* dxr = REAL(dx_row_m);
  for (int r = 0; r < H; ++r) {
    if (!std::isfinite(dxr[r]) || dxr[r] <= 0.0) stop("`dx_row_m` must contain positive finite numbers.");
  }
  if (!std::isfinite(dy_m) || dy_m <= 0.0) stop("`dy_m` must be a positive finite number.");
  if (max_dist_m_steps.size() != std::max(0, T - 1)) stop("`max_dist_m_steps` must have length T - 1.");
  for (int t = 0; t < max_dist_m_steps.size(); ++t) {
    double lim_chk = max_dist_m_steps[t];
    if (std::isnan(lim_chk) || lim_chk < 0.0) {
      stop("`max_dist_m_steps` must not contain NA, NaN, or negative values; use explicit Inf for unlimited dispersal.");
    }
  }

  IntegerMatrix out = clone(slices_mat);
  if (T <= 1) return out;

  double dy_sq = dy_m * dy_m;
  const double INF = std::numeric_limits<double>::infinity();

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  std::vector<double> tmp(N);
  std::vector<std::vector<double>> f_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(H)));
  std::vector<std::vector<double>> dh_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(H)));
  std::vector<std::vector<int>> vh_pool(static_cast<size_t>(nt), std::vector<int>(static_cast<size_t>(H)));
  std::vector<std::vector<double>> zh_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(H) + 1ULL));
  std::vector<std::vector<double>> dw_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(W)));
  std::vector<std::vector<int>> vw_pool(static_cast<size_t>(nt), std::vector<int>(static_cast<size_t>(W)));
  std::vector<std::vector<double>> zw_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(W) + 1ULL));

  for (int t = 1; t < T; ++t) {
    const int* prev_col = INTEGER(out) + static_cast<size_t>(t - 1) * N;
    int* cur_col        = INTEGER(out) + static_cast<size_t>(t) * N;
    double lim = max_dist_m_steps[t - 1];
    double lim_sq = std::isfinite(lim) ? (lim * lim) : INF;

    bool any_prev = false;
    for (size_t i = 0; i < N; ++i) if (prev_col[i] == 1) { any_prev = true; break; }
    if (!any_prev) {
      for (size_t i = 0; i < N; ++i) if (cur_col[i] != NA_INTEGER) cur_col[i] = 0;
      continue;
    }

    // Pass 1: column-wise vertical 1D EDT
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
    {
      int tid = 0;
#ifdef _OPENMP
      tid = omp_get_thread_num();
#endif
      std::vector<double>& f = f_pool[static_cast<size_t>(tid)];
      std::vector<double>& d = dh_pool[static_cast<size_t>(tid)];
      std::vector<int>& v    = vh_pool[static_cast<size_t>(tid)];
      std::vector<double>& z = zh_pool[static_cast<size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int c = 0; c < W; ++c) {
        for (int r = 0; r < H; ++r) {
          size_t idx = static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c);
          f[static_cast<size_t>(r)] = (prev_col[idx] == 1) ? 0.0 : INF;
        }
        edt_1d_fe(f.data(), d.data(), H, dy_sq, v, z);
        for (int r = 0; r < H; ++r) {
          tmp[static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c)] = d[static_cast<size_t>(r)];
        }
      }
    }

    // Pass 2: row-wise horizontal 1D EDT + constrain step t
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
    {
      int tid = 0;
#ifdef _OPENMP
      tid = omp_get_thread_num();
#endif
      std::vector<double>& d = dw_pool[static_cast<size_t>(tid)];
      std::vector<int>& v    = vw_pool[static_cast<size_t>(tid)];
      std::vector<double>& z = zw_pool[static_cast<size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int r = 0; r < H; ++r) {
        double dx_sq = dxr[r] * dxr[r];
        size_t ro = static_cast<size_t>(r) * static_cast<size_t>(W);
        edt_1d_fe(tmp.data() + ro, d.data(), W, dx_sq, v, z);
        for (int c = 0; c < W; ++c) {
          size_t idx = ro + static_cast<size_t>(c);
          if (cur_col[idx] == 1 && d[static_cast<size_t>(c)] > lim_sq + 1e-9) {
            cur_col[idx] = 0;
          }
        }
      }
    }
  }
  return out;
}

// 5. C++17 OpenMP PCA-env Niche Overlap (Schoener D, Hellinger I, COUE) & 1,000-Perm Equivalency/Similarity
// [[Rcpp::export(rng = false)]]
List niche_overlap_perm_cpp(NumericVector occ1_x, NumericVector occ1_y,
                            NumericVector occ2_x, NumericVector occ2_y,
                            NumericVector bg1_x,  NumericVector bg1_y,
                            NumericVector bg2_x,  NumericVector bg2_y,
                            double xmin, double xmax, double ymin, double ymax,
                            int R = 100,
                            double bw_x = 0.3, double bw_y = 0.3,
                            int n_perm = 999,
                            int seed = 123,
                            int n_threads = 1,
                            bool use_ecospat_href = false,
                            bool ecospat_exact_thresh = false) {
  if (R < 2 || R > 16384) stop("`R` must be >= 2 and <= 16384.");
  if (n_perm < 0) stop("`n_perm` must be >= 0.");
  if (!std::isfinite(xmin) || !std::isfinite(xmax) || !std::isfinite(ymin) || !std::isfinite(ymax)) {
    stop("Grid extents must be finite.");
  }
  if (!std::isfinite(bw_x) || bw_x <= 0.0 || !std::isfinite(bw_y) || bw_y <= 0.0) {
    stop("`bw_x` and `bw_y` must be finite and positive.");
  }
  if (occ1_y.size() != occ1_x.size() || occ2_y.size() != occ2_x.size() ||
      bg1_y.size() != bg1_x.size() || bg2_y.size() != bg2_x.size()) {
    stop("Occurrence and background coordinate vectors must have matching lengths.");
  }
  size_t RR = static_cast<size_t>(R) * static_cast<size_t>(R);
  int n1 = occ1_x.size(), n2 = occ2_x.size();

  // Compute background densities once (per-entity ecospat/adehabitatHR href when enabled)
  double bg1_bwx = bw_x, bg1_bwy = bw_y;
  double bg2_bwx = bw_x, bg2_bwy = bw_y;
  if (use_ecospat_href) {
    ecospat_href_bw(REAL(bg1_x), REAL(bg1_y), bg1_x.size(), xmin, xmax, ymin, ymax, bw_x, bw_y, bg1_bwx, bg1_bwy);
    ecospat_href_bw(REAL(bg2_x), REAL(bg2_y), bg2_x.size(), xmin, xmax, ymin, ymax, bw_x, bw_y, bg2_bwx, bg2_bwy);
  }
  std::vector<double> bg_g1, bg_g2;
  gaussian_kde_2d(REAL(bg1_x), REAL(bg1_y), bg1_x.size(), xmin, xmax, ymin, ymax, R, bg1_bwx, bg1_bwy, bg_g1);
  gaussian_kde_2d(REAL(bg2_x), REAL(bg2_y), bg2_x.size(), xmin, xmax, ymin, ymax, R, bg2_bwx, bg2_bwy, bg_g2);

  auto min_grid_at_pts = [&](const std::vector<double>& g, const double* px, const double* py, int np) -> double {
    if (np <= 0) return 0.0;
    double inv_rx = (xmax > xmin) ? (static_cast<double>(R - 1) / (xmax - xmin)) : 0.0;
    double inv_ry = (ymax > ymin) ? (static_cast<double>(R - 1) / (ymax - ymin)) : 0.0;
    double mn = std::numeric_limits<double>::infinity();
    for (int i = 0; i < np; ++i) {
      if (!std::isfinite(px[i]) || !std::isfinite(py[i])) continue;
      int c = static_cast<int>(std::llround((px[i] - xmin) * inv_rx));
      int r = static_cast<int>(std::llround((py[i] - ymin) * inv_ry));
      if (c < 0) c = 0; else if (c >= R) c = R - 1;
      if (r < 0) r = 0; else if (r >= R) r = R - 1;
      double val = g[static_cast<size_t>(r) * static_cast<size_t>(R) + static_cast<size_t>(c)];
      if (val < mn) mn = val;
    }
    return std::isfinite(mn) ? mn : 0.0;
  };

  double max_b1 = 0.0, max_b2 = 0.0;
  for (size_t i = 0; i < RR; ++i) {
    if (bg_g1[i] > max_b1) max_b1 = bg_g1[i];
    if (bg_g2[i] > max_b2) max_b2 = bg_g2[i];
  }
  double thr_b1 = ecospat_exact_thresh ? min_grid_at_pts(bg_g1, REAL(bg1_x), REAL(bg1_y), bg1_x.size()) : (max_b1 * 1e-4);
  double thr_b2 = ecospat_exact_thresh ? min_grid_at_pts(bg_g2, REAL(bg2_x), REAL(bg2_y), bg2_x.size()) : (max_b2 * 1e-4);

  auto build_z = [&](const double* ox, const double* oy, int no,
                     const std::vector<double>& bg_g, double thr_b,
                     std::vector<double>& z_out,
                     KdeScratch2& scr) -> bool {
    double obwx = bw_x, obwy = bw_y;
    if (use_ecospat_href) {
      ecospat_href_bw(ox, oy, no, xmin, xmax, ymin, ymax, bw_x, bw_y, obwx, obwy);
    }
    gaussian_kde_2d_scratch(ox, oy, no, xmin, xmax, ymin, ymax, R, obwx, obwy, scr.og, scr.tmp, scr.kx, scr.ky);
    double thr_o = ecospat_exact_thresh ? min_grid_at_pts(scr.og, ox, oy, no) : 0.0;
    z_out.assign(RR, 0.0);
    double s_z = 0.0;
    for (size_t i = 0; i < RR; ++i) {
      bool ok_b = ecospat_exact_thresh ? (bg_g[i] >= thr_b && bg_g[i] > 0.0) : (bg_g[i] > thr_b);
      bool ok_o = ecospat_exact_thresh ? (scr.og[i] >= thr_o && scr.og[i] > 0.0) : (scr.og[i] > 0.0);
      if (ok_b && ok_o) {
        double v = scr.og[i] / bg_g[i];
        z_out[i] = v;
        s_z += v;
      }
    }
    if (s_z > 0.0 && std::isfinite(s_z)) {
      double inv = 1.0 / s_z;
      for (size_t i = 0; i < RR; ++i) z_out[i] *= inv;
      return true;
    }
    return false;
  };

  KdeScratch2 obs_scr;
  std::vector<double> z1, z2;
  bool ok_z1 = build_z(REAL(occ1_x), REAL(occ1_y), n1, bg_g1, thr_b1, z1, obs_scr);
  bool ok_z2 = build_z(REAL(occ2_x), REAL(occ2_y), n2, bg_g2, thr_b2, z2, obs_scr);

  double D_obs = NA_REAL, I_obs = NA_REAL;
  if (ok_z1 && ok_z2) {
    calc_di_from_grids(z1, z2, D_obs, I_obs);
  }

  // COUE niche dynamics inside shared analogous environment (bg1 > thr_b1 & bg2 > thr_b2)
  // Apply 1% peak-density contour threshold to avoid 1e-9 Gaussian tail-bleed inflating stability
  double max_z1 = 0.0, max_z2 = 0.0;
  for (size_t i = 0; i < RR; ++i) {
    if (z1[i] > max_z1) max_z1 = z1[i];
    if (z2[i] > max_z2) max_z2 = z2[i];
  }
  double cz1 = max_z1 * 0.01;
  double cz2 = max_z2 * 0.01;

  double z1_shared = 0.0, z2_shared = 0.0;
  double z1_total = 0.0, z2_total = 0.0;
  double unfill_num = 0.0, stab_num = 0.0, expan_num = 0.0;
  double aband_num = 0.0, pion_num = 0.0;
  for (size_t i = 0; i < RR; ++i) {
    bool ok_b1 = ecospat_exact_thresh ? (bg_g1[i] >= thr_b1 && bg_g1[i] > 0.0) : (bg_g1[i] > thr_b1);
    bool ok_b2 = ecospat_exact_thresh ? (bg_g2[i] >= thr_b2 && bg_g2[i] > 0.0) : (bg_g2[i] > thr_b2);
    double a = z1[i], b = z2[i];
    bool in1 = (a >= cz1) && (a > 0.0);
    bool in2 = (b >= cz2) && (b > 0.0);
    if (ok_b1 && in1) {
      z1_total += a;
      if (!ok_b2) aband_num += a;
    }
    if (ok_b2 && in2) {
      z2_total += b;
      if (!ok_b1) pion_num += b;
    }
    if (ok_b1 && ok_b2) {
      if (in1) z1_shared += a;
      if (in2) z2_shared += b;
      if (in1 && !in2) unfill_num += a;
      if (in2 &&  in1) stab_num   += b;
      if (in2 && !in1) expan_num  += b;
    }
  }
  double coue_unfilling  = (z1_shared > 0.0) ? (unfill_num / z1_shared) : NA_REAL;
  double coue_stability  = (z2_shared > 0.0) ? (stab_num   / z2_shared) : NA_REAL;
  double coue_expansion  = (z2_shared > 0.0) ? (expan_num  / z2_shared) : NA_REAL;
  double dyn_abandonment = (z1_total  > 0.0) ? (aband_num  / z1_total)  : NA_REAL;
  double dyn_pioneering  = (z2_total  > 0.0) ? (pion_num   / z2_total)  : NA_REAL;

  // Pooled coordinates for Niche Equivalency test
  int n_pool = n1 + n2;
  std::vector<double> px_pool(static_cast<size_t>(n_pool));
  std::vector<double> py_pool(static_cast<size_t>(n_pool));
  for (int i = 0; i < n1; ++i) { px_pool[static_cast<size_t>(i)] = occ1_x[i]; py_pool[static_cast<size_t>(i)] = occ1_y[i]; }
  for (int i = 0; i < n2; ++i) { px_pool[static_cast<size_t>(n1 + i)] = occ2_x[i]; py_pool[static_cast<size_t>(n1 + i)] = occ2_y[i]; }

  NumericVector eq_D(n_perm, NA_REAL), eq_I(n_perm, NA_REAL);
  NumericVector sim_D(n_perm, NA_REAL), sim_I(n_perm, NA_REAL);

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  // Center of occ2 for background similarity random-shift test
  const double* o2x = REAL(occ2_x);
  const double* o2y = REAL(occ2_y);
  const double* b2x = REAL(bg2_x);
  const double* b2y = REAL(bg2_y);
  double* eqD_p  = REAL(eq_D);
  double* eqI_p  = REAL(eq_I);
  double* simD_p = REAL(sim_D);
  double* simI_p = REAL(sim_I);

  double m2x = 0.0, m2y = 0.0;
  for (int i = 0; i < n2; ++i) { m2x += o2x[i]; m2y += o2y[i]; }
  if (n2 > 0) { m2x /= n2; m2y /= n2; }
  int n_bg2 = bg2_x.size();

  std::vector<std::vector<int>> perm_pool(static_cast<size_t>(nt), std::vector<int>(static_cast<size_t>(n_pool)));
  std::vector<std::vector<double>> xa_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(n1)));
  std::vector<std::vector<double>> ya_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(n1)));
  std::vector<std::vector<double>> xb_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(n2)));
  std::vector<std::vector<double>> yb_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(n2)));
  std::vector<std::vector<double>> za_pool(static_cast<size_t>(nt), std::vector<double>(RR, 0.0));
  std::vector<std::vector<double>> zb_pool(static_cast<size_t>(nt), std::vector<double>(RR, 0.0));
  std::vector<KdeScratch2> kde_scr_pool(static_cast<size_t>(nt));
  std::exception_ptr eptr_perm = nullptr;
  std::atomic<bool> failed_perm(false);

#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<int>& perm_idx = perm_pool[static_cast<size_t>(tid)];
    std::vector<double>& x_a   = xa_pool[static_cast<size_t>(tid)];
    std::vector<double>& y_a   = ya_pool[static_cast<size_t>(tid)];
    std::vector<double>& x_b   = xb_pool[static_cast<size_t>(tid)];
    std::vector<double>& y_b   = yb_pool[static_cast<size_t>(tid)];
    std::vector<double>& za    = za_pool[static_cast<size_t>(tid)];
    std::vector<double>& zb    = zb_pool[static_cast<size_t>(tid)];
    KdeScratch2& kscr          = kde_scr_pool[static_cast<size_t>(tid)];

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int p = 0; p < n_perm; ++p) {
      if (failed_perm.load(std::memory_order_relaxed)) continue;
      try {
        Xoshiro256FE rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(p + 1) * 1000003ULL);

        // A. Niche Equivalency: randomly partition pooled occurrences
        for (int i = 0; i < n_pool; ++i) perm_idx[static_cast<size_t>(i)] = i;
        for (int i = 0; i < n1; ++i) {
          int j = i + static_cast<int>(rng.next_below(static_cast<uint64_t>(n_pool - i)));
          std::swap(perm_idx[static_cast<size_t>(i)], perm_idx[static_cast<size_t>(j)]);
          x_a[static_cast<size_t>(i)] = px_pool[static_cast<size_t>(perm_idx[static_cast<size_t>(i)])];
          y_a[static_cast<size_t>(i)] = py_pool[static_cast<size_t>(perm_idx[static_cast<size_t>(i)])];
        }
        for (int i = 0; i < n2; ++i) {
          int id = perm_idx[static_cast<size_t>(n1 + i)];
          x_b[static_cast<size_t>(i)] = px_pool[static_cast<size_t>(id)];
          y_b[static_cast<size_t>(i)] = py_pool[static_cast<size_t>(id)];
        }
        bool ok_a = build_z(x_a.data(), y_a.data(), n1, bg_g1, thr_b1, za, kscr);
        bool ok_b = build_z(x_b.data(), y_b.data(), n2, bg_g2, thr_b2, zb, kscr);
        if (ok_a && ok_b) {
          double d_e = 0.0, i_e = 0.0;
          calc_di_from_grids(za, zb, d_e, i_e);
          eqD_p[p] = d_e;
          eqI_p[p] = i_e;
        }

        // B. Background Similarity (1 -> 2): shift occ2 centroid to random point in bg2
        if (ok_z1 && n_bg2 > 0 && n2 > 0) {
          int bi = static_cast<int>(rng.next_below(static_cast<uint64_t>(n_bg2)));
          double sh_x = b2x[bi] - m2x;
          double sh_y = b2y[bi] - m2y;
          for (int i = 0; i < n2; ++i) {
            x_b[static_cast<size_t>(i)] = o2x[i] + sh_x;
            y_b[static_cast<size_t>(i)] = o2y[i] + sh_y;
          }
          bool ok_s = build_z(x_b.data(), y_b.data(), n2, bg_g2, thr_b2, zb, kscr);
          if (ok_s) {
            double d_s = 0.0, i_s = 0.0;
            calc_di_from_grids(z1, zb, d_s, i_s);
            simD_p[p] = d_s;
            simI_p[p] = i_s;
          }
        }
      } catch (...) {
        failed_perm.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical
#endif
        if (!eptr_perm) eptr_perm = std::current_exception();
      }
    }
  }
  if (eptr_perm) std::rethrow_exception(eptr_perm);

  return List::create(
    _["D"]           = D_obs,
    _["I"]           = I_obs,
    _["unfilling"]   = coue_unfilling,
    _["stability"]   = coue_stability,
    _["expansion"]   = coue_expansion,
    _["abandonment"] = dyn_abandonment,
    _["pioneering"]  = dyn_pioneering,
    _["z1"]          = NumericMatrix(R, R, z1.begin()),
    _["z2"]         = NumericMatrix(R, R, z2.begin()),
    _["eq_D"]       = eq_D,
    _["eq_I"]       = eq_I,
    _["sim_D"]      = sim_D,
    _["sim_I"]      = sim_I
  );
}
