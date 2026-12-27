#include <Rcpp.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && defined(__OPTIMIZE__)
#include <immintrin.h>
#define FE3_HAS_RUNTIME_SIMD 1
#else
#define FE3_HAS_RUNTIME_SIMD 0
#endif

namespace fe3 {

static constexpr double EARTH_R = 6371008.8;
static constexpr double D2R     = 3.14159265358979323846 / 180.0;
static constexpr int    KD_LEAF = 16;

static inline bool cpu_supports_avx2() noexcept {
#if FE3_HAS_RUNTIME_SIMD
  static const bool ok = []() {
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") &&
           __builtin_cpu_supports("popcnt") && __builtin_cpu_supports("bmi2");
  }();
  return ok;
#else
  return false;
#endif
}

static inline double dist_2d(double x1, double y1, double x2, double y2, bool is_ll) noexcept {
  if (!is_ll) {
    double dx = x2 - x1, dy = y2 - y1;
    return std::sqrt(dx * dx + dy * dy);
  }
  double dlat = (y2 - y1) * D2R;
  double dlon = (x2 - x1) * D2R;
  double s1 = std::sin(0.5 * dlat), s2 = std::sin(0.5 * dlon);
  double a = s1 * s1 + std::cos(y1 * D2R) * std::cos(y2 * D2R) * s2 * s2;
  if (a > 1.0) a = 1.0;
  if (a < 0.0) a = 0.0;
  return 2.0 * EARTH_R * std::asin(std::sqrt(a));
}

struct KDNode3 {
  int32_t axis;
  int32_t left;
  int32_t right;
  double  split;
};

struct CachedShapeKD {
  int D = 0;
  size_t N = 0;
  double inv_scale = 1.0;
  std::vector<double> center;
  std::vector<double> inv_sd;    // 0 if zero-SD column
  std::vector<double> ordered_pts;
  std::vector<KDNode3> nodes;

  int32_t build_rec(const std::vector<double>& raw_pts, std::vector<int32_t>& idx, int32_t start, int32_t end) {
    int32_t nid = static_cast<int32_t>(nodes.size());
    nodes.push_back(KDNode3{-1, start, end, 0.0});
    int32_t cnt = end - start;
    if (cnt <= KD_LEAF) return nid;

    int best_axis = 0;
    double best_spread = -1.0;
    const size_t stride = static_cast<size_t>(D);
    for (int d = 0; d < D; ++d) {
      double mn = std::numeric_limits<double>::infinity(), mx = -std::numeric_limits<double>::infinity();
      for (int32_t i = start; i < end; ++i) {
        double v = raw_pts[static_cast<size_t>(idx[static_cast<size_t>(i)]) * stride + static_cast<size_t>(d)];
        if (v < mn) mn = v;
        if (v > mx) mx = v;
      }
      if (mx - mn > best_spread) { best_spread = mx - mn; best_axis = d; }
    }
    if (best_spread <= 0.0) return nid;

    int32_t mid = start + cnt / 2;
    std::nth_element(idx.begin() + start, idx.begin() + mid, idx.begin() + end,
                     [&](int32_t a, int32_t b) {
                       return raw_pts[static_cast<size_t>(a) * stride + static_cast<size_t>(best_axis)] <
                              raw_pts[static_cast<size_t>(b) * stride + static_cast<size_t>(best_axis)];
                     });
    double sval = raw_pts[static_cast<size_t>(idx[static_cast<size_t>(mid)]) * stride + static_cast<size_t>(best_axis)];
    int32_t lc = build_rec(raw_pts, idx, start, mid);
    int32_t rc = build_rec(raw_pts, idx, mid, end);
    nodes[static_cast<size_t>(nid)] = KDNode3{best_axis, lc, rc, sval};
    return nid;
  }

  inline double nn1_dist_sq(const double* q) const noexcept {
    double best_sq = std::numeric_limits<double>::infinity();
    struct Frame { int32_t node; double lb_sq; };
    Frame stack[96];
    int sp = 0;
    int32_t cur = 0;
    const size_t stride = static_cast<size_t>(D);
    for (;;) {
      const KDNode3& nd = nodes[static_cast<size_t>(cur)];
      if (nd.axis < 0) {
        for (int32_t i = nd.left; i < nd.right; ++i) {
          const double* pt = ordered_pts.data() + static_cast<size_t>(i) * stride;
          double sq = 0.0;
          for (int d = 0; d < D; ++d) { double df = q[d] - pt[d]; sq += df * df; }
          if (sq < best_sq) best_sq = sq;
        }
        bool popped = false;
        while (sp > 0) {
          Frame fr = stack[--sp];
          if (fr.lb_sq < best_sq) { cur = fr.node; popped = true; break; }
        }
        if (!popped) break;
      } else {
        double diff = q[nd.axis] - nd.split;
        double diff_sq = diff * diff;
        int32_t near_c = (diff <= 0.0) ? nd.left  : nd.right;
        int32_t far_c  = (diff <= 0.0) ? nd.right : nd.left;
        if (diff_sq < best_sq && sp < 96) stack[sp++] = Frame{far_c, diff_sq};
        cur = near_c;
      }
    }
    return best_sq;
  }
};

static void gaussian_kde_2d_v3(const double* x, const double* y, int n_pts,
                               double xmin, double xmax, double ymin, double ymax,
                               int R, double bw_x, double bw_y,
                               std::vector<double>& out_grid) {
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

  for (int i = 0; i < n_pts; ++i) {
    if (!std::isfinite(x[i]) || !std::isfinite(y[i])) continue;
    double fx = (x[i] - xmin) / dx;
    double fy = (y[i] - ymin) / dy;
    if (!std::isfinite(fx) || !std::isfinite(fy) ||
        fx < 0.0 || fx > static_cast<double>(R - 1) ||
        fy < 0.0 || fy > static_cast<double>(R - 1)) continue;
    int ix = std::min(R - 2, std::max(0, static_cast<int>(std::floor(fx))));
    int iy = std::min(R - 2, std::max(0, static_cast<int>(std::floor(fy))));
    double tx = fx - ix, ty = fy - iy;
    out_grid[static_cast<size_t>(iy) * static_cast<size_t>(R) + static_cast<size_t>(ix)]         += (1.0 - tx) * (1.0 - ty);
    out_grid[static_cast<size_t>(iy) * static_cast<size_t>(R) + static_cast<size_t>(ix + 1)]     += tx * (1.0 - ty);
    out_grid[static_cast<size_t>(iy + 1) * static_cast<size_t>(R) + static_cast<size_t>(ix)]     += (1.0 - tx) * ty;
    out_grid[static_cast<size_t>(iy + 1) * static_cast<size_t>(R) + static_cast<size_t>(ix + 1)] += tx * ty;
  }

  int rx = std::min(R - 1, std::max(1, static_cast<int>(std::ceil(4.0 * sx))));
  int ry = std::min(R - 1, std::max(1, static_cast<int>(std::ceil(4.0 * sy))));
  std::vector<double> kx(static_cast<size_t>(2 * rx + 1)), ky(static_cast<size_t>(2 * ry + 1));
  double skx = 0.0, sky = 0.0;
  for (int d = -rx; d <= rx; ++d) { kx[static_cast<size_t>(d + rx)] = std::exp(-0.5 * (d * d) / (sx * sx)); skx += kx[static_cast<size_t>(d + rx)]; }
  for (int d = -ry; d <= ry; ++d) { ky[static_cast<size_t>(d + ry)] = std::exp(-0.5 * (d * d) / (sy * sy)); sky += ky[static_cast<size_t>(d + ry)]; }
  for (double& v : kx) v /= skx;
  for (double& v : ky) v /= sky;

  std::vector<double> tmp(RR, 0.0);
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

static inline void ecospat_href_bw_v3(const double* x, const double* y, int n,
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

static inline void calc_di_scalar(const double* z1, const double* z2,
                                  const double* sq1, const double* sq2,
                                  size_t n, double& D_out, double& I_out) noexcept {
  double sa = 0.0, ss = 0.0;
  for (size_t i = 0; i < n; ++i) {
    sa += std::abs(z1[i] - z2[i]);
    double ds = sq1[i] - sq2[i];
    ss += ds * ds;
  }
  D_out = std::max(0.0, std::min(1.0, 1.0 - 0.5 * sa));
  I_out = std::max(0.0, std::min(1.0, 1.0 - 0.5 * ss));
}

#if FE3_HAS_RUNTIME_SIMD
#if defined(_WIN32)
__attribute__((target("avx2"), force_align_arg_pointer, noinline))
#else
__attribute__((target("avx2"), noinline))
#endif
static void calc_di_avx2(const double* z1, const double* z2,
                         const double* sq1, const double* sq2,
                         size_t n, double& D_out, double& I_out) noexcept {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
  double sa = 0.0, ss = 0.0;
  const __m256d sign = _mm256_set1_pd(-0.0);
  size_t i = 0;
  for (; n - i >= 4; i += 4) {
    const __m256d difference = _mm256_sub_pd(_mm256_loadu_pd(z1 + i), _mm256_loadu_pd(z2 + i));
    const __m256d absolute = _mm256_andnot_pd(sign, difference);
    const __m256d roots = _mm256_sub_pd(_mm256_loadu_pd(sq1 + i), _mm256_loadu_pd(sq2 + i));
    const __m256d square = _mm256_mul_pd(roots, roots);
    const __m128d absolute_low = _mm256_castpd256_pd128(absolute);
    const __m128d absolute_high = _mm256_extractf128_pd(absolute, 1);
    const __m128d square_low = _mm256_castpd256_pd128(square);
    const __m128d square_high = _mm256_extractf128_pd(square, 1);

    // Sum lanes in the scalar input order to preserve exact D/I results.
    sa += _mm_cvtsd_f64(absolute_low);
    sa += _mm_cvtsd_f64(_mm_unpackhi_pd(absolute_low, absolute_low));
    sa += _mm_cvtsd_f64(absolute_high);
    sa += _mm_cvtsd_f64(_mm_unpackhi_pd(absolute_high, absolute_high));
    ss += _mm_cvtsd_f64(square_low);
    ss += _mm_cvtsd_f64(_mm_unpackhi_pd(square_low, square_low));
    ss += _mm_cvtsd_f64(square_high);
    ss += _mm_cvtsd_f64(_mm_unpackhi_pd(square_high, square_high));
  }
  for (; i < n; ++i) {
    sa += std::abs(z1[i] - z2[i]);
    double ds = sq1[i] - sq2[i];
    ss += ds * ds;
  }
  D_out = std::max(0.0, std::min(1.0, 1.0 - 0.5 * sa));
  I_out = std::max(0.0, std::min(1.0, 1.0 - 0.5 * ss));
}
#endif

} // namespace fe3

// [[Rcpp::export(rng = false)]]
LogicalVector fastesm_simd_info_cpp() {
  bool has_omp = false;
#ifdef _OPENMP
  has_omp = true;
#endif
  bool a = false, f = false, p = false, b = false;
#if FE3_HAS_RUNTIME_SIMD
  __builtin_cpu_init();
  a = __builtin_cpu_supports("avx2");
  f = __builtin_cpu_supports("fma");
  p = __builtin_cpu_supports("popcnt");
  b = __builtin_cpu_supports("bmi2");
#endif
  return LogicalVector::create(
    _["openmp"]        = has_omp,
    _["avx2"]          = a,
    _["fma"]           = f,
    _["popcnt"]        = p,
    _["bmi2"]          = b,
    _["simd_dispatch"] = fe3::cpu_supports_avx2()
  );
}

// 1A. O(H * W) Separable Raster Gaussian KDE (esm_kde_bias method = "grid_fast")
// [[Rcpp::export(rng = false)]]
NumericVector kde_bias_grid_fast_cpp(NumericVector ox, NumericVector oy,
                                     int H, int W,
                                     double xmin, double xmax, double ymin, double ymax,
                                     NumericVector dx_row_m, double dy_m,
                                     double bw_m,
                                     LogicalVector valid_mask,
                                     int n_threads = 1) {
  if (H < 1 || W < 1) stop("`H` and `W` must be positive integers.");
  if (ox.size() != oy.size()) stop("`ox` and `oy` must have identical lengths.");
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal H.");
  if (!std::isfinite(dy_m) || dy_m <= 0.0) stop("`dy_m` must be a positive finite number.");
  if (!std::isfinite(bw_m) || bw_m <= 0.0) stop("`bw_m` must be a positive finite number.");
  if (!std::isfinite(xmin) || !std::isfinite(xmax) || !std::isfinite(ymin) || !std::isfinite(ymax)) {
    stop("Raster extent coordinates must be finite.");
  }
  const double* dxr_chk = REAL(dx_row_m);
  for (int r = 0; r < H; ++r) {
    if (!std::isfinite(dxr_chk[r]) || dxr_chk[r] <= 0.0) {
      stop("`dx_row_m` must contain positive finite numbers.");
    }
  }
  const size_t hu = static_cast<size_t>(H);
  const size_t wu = static_cast<size_t>(W);
  if (hu > static_cast<size_t>(R_XLEN_T_MAX) / wu) stop("Grid dimensions `H * W` exceed supported size.");
  size_t N = hu * wu;
  NumericVector out(static_cast<R_xlen_t>(N), NA_REAL);
  if (ox.size() == 0) return out;

  std::vector<double> grid(N, 0.0);
  const double* px = REAL(ox);
  const double* py = REAL(oy);
  int no = ox.size();
  double dx_coord = (xmax - xmin) / static_cast<double>(W);
  double dy_coord = (ymax - ymin) / static_cast<double>(H);
  if (dx_coord <= 0.0 || dy_coord <= 0.0) return out;

  // Bilinear splat of all N_occ occurrences in O(N_occ)
  for (int i = 0; i < no; ++i) {
    if (!std::isfinite(px[i]) || !std::isfinite(py[i])) continue;
    double fc = (px[i] - xmin) / dx_coord - 0.5;
    double fr = (ymax - py[i]) / dy_coord - 0.5;
    if (!std::isfinite(fc) || !std::isfinite(fr) ||
        fc < -0.5 || fc > static_cast<double>(W) - 0.5 ||
        fr < -0.5 || fr > static_cast<double>(H) - 0.5) continue;
    int c0 = static_cast<int>(std::floor(fc));
    int r0 = static_cast<int>(std::floor(fr));
    double tc = fc - c0, tr = fr - r0;
    int c1 = c0 + 1, r1 = r0 + 1;
    if (r0 >= 0 && r0 < H) {
      if (c0 >= 0 && c0 < W) grid[static_cast<size_t>(r0) * static_cast<size_t>(W) + static_cast<size_t>(c0)] += (1.0 - tr) * (1.0 - tc);
      if (c1 >= 0 && c1 < W) grid[static_cast<size_t>(r0) * static_cast<size_t>(W) + static_cast<size_t>(c1)] += (1.0 - tr) * tc;
    }
    if (r1 >= 0 && r1 < H) {
      if (c0 >= 0 && c0 < W) grid[static_cast<size_t>(r1) * static_cast<size_t>(W) + static_cast<size_t>(c0)] += tr * (1.0 - tc);
      if (c1 >= 0 && c1 < W) grid[static_cast<size_t>(r1) * static_cast<size_t>(W) + static_cast<size_t>(c1)] += tr * tc;
    }
  }

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  const double* dxr = REAL(dx_row_m);
  std::vector<double> tmp(N, 0.0);

  // Pass 1: horizontal row-wise 1D Gaussian (latitude-scaled sigma_x per row!)
  std::vector<std::vector<double>> kx_pool(
    static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(2 * W + 1)));
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double>& kx = kx_pool[static_cast<size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int r = 0; r < H; ++r) {
      double sx = std::max(0.25, bw_m / std::max(1e-6, dxr[r]));
      int rx = std::min(W - 1, std::max(1, static_cast<int>(std::ceil(3.5 * sx))));
      double inv_2s2 = 0.5 / (sx * sx);
      for (int d = -rx; d <= rx; ++d) kx[static_cast<size_t>(d + rx)] = std::exp(-(d * d) * inv_2s2);
      size_t ro = static_cast<size_t>(r) * static_cast<size_t>(W);
      for (int c = 0; c < W; ++c) {
        int lo = std::max(0, c - rx);
        int hi = std::min(W - 1, c + rx);
        double acc = 0.0;
        for (int cc = lo; cc <= hi; ++cc) acc += grid[ro + static_cast<size_t>(cc)] * kx[static_cast<size_t>(cc - c + rx)];
        tmp[ro + static_cast<size_t>(c)] = acc;
      }
    }
  }

  // Pass 2: vertical column-wise 1D Gaussian
  double sy = std::max(0.25, bw_m / std::max(1e-6, dy_m));
  int ry = std::min(H - 1, std::max(1, static_cast<int>(std::ceil(3.5 * sy))));
  std::vector<double> ky(static_cast<size_t>(2 * ry + 1));
  double inv_2sy2 = 0.5 / (sy * sy);
  for (int d = -ry; d <= ry; ++d) ky[static_cast<size_t>(d + ry)] = std::exp(-(d * d) * inv_2sy2);

  double* op = REAL(out);
  const int* vm = LOGICAL(valid_mask);
  bool has_vm = (valid_mask.size() == static_cast<R_xlen_t>(N));

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int r = 0; r < H; ++r) {
    size_t ro = static_cast<size_t>(r) * static_cast<size_t>(W);
    double* dst = op + ro;
    std::fill(dst, dst + static_cast<size_t>(W), 0.0);
    int lo = std::max(0, r - ry);
    int hi = std::min(H - 1, r + ry);
    for (int rr = lo; rr <= hi; ++rr) {
      double kw = ky[static_cast<size_t>(rr - r + ry)];
      const double* src = tmp.data() + static_cast<size_t>(rr) * static_cast<size_t>(W);
      for (int c = 0; c < W; ++c) dst[c] += src[c] * kw;
    }
    if (has_vm) {
      const int* vrow = vm + ro;
      for (int c = 0; c < W; ++c) {
        if (vrow[c] != TRUE) dst[c] = NA_REAL;
      }
    }
  }
  return out;
}

// 1B. Exact 2D Spatial-Bucket Haversine/Euclidean KDE (100% exact to brute-force!)
// [[Rcpp::export(rng = false)]]
NumericVector kde_bias_bucket_exact_cpp(NumericVector qx, NumericVector qy,
                                        NumericVector ox, NumericVector oy,
                                        double bw_m, bool is_lonlat, int n_threads = 1) {
  int nq = qx.size(), no = ox.size();
  if (qy.size() != nq) stop("`qx` and `qy` must have identical lengths.");
  if (oy.size() != no) stop("`ox` and `oy` must have identical lengths.");
  if (!std::isfinite(bw_m) || bw_m <= 0.0) stop("`bw_m` must be a positive finite number.");
  NumericVector out(nq, 0.0);
  if (nq == 0 || no == 0) return out;

  const double* px = REAL(qx); const double* py = REAL(qy);
  const double* rx = REAL(ox); const double* ry = REAL(oy);
  double* op = REAL(out);

  double cut_m = 4.0 * bw_m;
  double cut_sq = cut_m * cut_m;
  double inv_2bw2 = 0.5 / (bw_m * bw_m);

  auto wrap_lon = [](double lon) noexcept -> double {
    double w = std::fmod(lon + 180.0, 360.0);
    if (w < 0.0) w += 360.0;
    return w - 180.0;
  };

  // Bounding box strictly over finite occurrence coordinates (GC-02)
  double ox_min = is_lonlat ? -180.0 : std::numeric_limits<double>::infinity();
  double ox_max = is_lonlat ?  180.0 : -std::numeric_limits<double>::infinity();
  double oy_min = std::numeric_limits<double>::infinity();
  double oy_max = -std::numeric_limits<double>::infinity();
  int n_fin = 0;
  for (int j = 0; j < no; ++j) {
    if (!std::isfinite(rx[j]) || !std::isfinite(ry[j])) continue;
    ++n_fin;
    if (!is_lonlat) {
      if (rx[j] < ox_min) ox_min = rx[j];
      if (rx[j] > ox_max) ox_max = rx[j];
    }
    if (ry[j] < oy_min) oy_min = ry[j];
    if (ry[j] > oy_max) oy_max = ry[j];
  }
  if (n_fin == 0) {
    for (int i = 0; i < nq; ++i) {
      if (!std::isfinite(px[i]) || !std::isfinite(py[i])) op[i] = NA_REAL;
    }
    return out;
  }

  double cell_y = is_lonlat ? (cut_m / 111000.0) : cut_m;
  double max_abs_lat = std::min(85.0, std::max(std::abs(oy_min), std::abs(oy_max)));
  double cell_x = is_lonlat ? (cell_y / std::max(0.05, std::cos(max_abs_lat * fe3::D2R))) : cut_m;
  int gx = 1;
  if (is_lonlat) {
    gx = std::max(1, std::min(1024, static_cast<int>(std::floor(360.0 / std::max(1e-6, cell_x)))));
    cell_x = 360.0 / static_cast<double>(gx);
  } else {
    double gx_f = std::floor((ox_max - ox_min) / cell_x);
    gx = (!std::isfinite(gx_f) || gx_f >= 1024.0) ? 1024 : std::max(1, static_cast<int>(gx_f) + 1);
    cell_x = std::max(cell_x, (ox_max - ox_min) / static_cast<double>(gx) + 1e-9);
  }
  double gy_f = std::floor((oy_max - oy_min) / cell_y);
  int gy = (!std::isfinite(gy_f) || gy_f >= 1024.0) ? 1024 : std::max(1, static_cast<int>(gy_f) + 1);
  cell_y = std::max(cell_y, (oy_max - oy_min) / static_cast<double>(gy) + 1e-9);

  // Flat CSR bucket index: buckets[by * gx + bx] -> contiguous range in sorted_occ
  size_t nb = static_cast<size_t>(gx) * static_cast<size_t>(gy);
  std::vector<int> b_cnt(nb + 1ULL, 0);
  std::vector<int> o_bin(static_cast<size_t>(no), -1);
  for (int j = 0; j < no; ++j) {
    if (!std::isfinite(rx[j]) || !std::isfinite(ry[j])) continue;
    double lx = is_lonlat ? wrap_lon(rx[j]) : rx[j];
    double bxf = std::floor((lx - ox_min) / cell_x);
    double byf = std::floor((ry[j] - oy_min) / cell_y);
    int bx = (!std::isfinite(bxf) || bxf <= 0.0) ? 0 : (bxf >= static_cast<double>(gx - 1) ? (gx - 1) : static_cast<int>(bxf));
    int by = (!std::isfinite(byf) || byf <= 0.0) ? 0 : (byf >= static_cast<double>(gy - 1) ? (gy - 1) : static_cast<int>(byf));
    int bid = by * gx + bx;
    o_bin[static_cast<size_t>(j)] = bid;
    b_cnt[static_cast<size_t>(bid) + 1ULL]++;
  }
  for (size_t b = 1; b <= nb; ++b) b_cnt[b] += b_cnt[b - 1ULL];
  std::vector<int> b_cur = b_cnt;
  std::vector<double> sx_occ(static_cast<size_t>(n_fin)), sy_occ(static_cast<size_t>(n_fin));
  for (int j = 0; j < no; ++j) {
    int ob = o_bin[static_cast<size_t>(j)];
    if (ob < 0) continue;
    int pos = b_cur[static_cast<size_t>(ob)]++;
    sx_occ[static_cast<size_t>(pos)] = is_lonlat ? wrap_lon(rx[j]) : rx[j];
    sy_occ[static_cast<size_t>(pos)] = ry[j];
  }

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
    double qby_f = std::floor((yi - oy_min) / cell_y);
    if (!std::isfinite(qby_f) || qby_f < -1.0 || qby_f > static_cast<double>(gy)) { op[i] = 0.0; continue; }
    int qby = static_cast<int>(qby_f);
    int by0 = std::max(0, qby - 1), by1 = std::min(gy - 1, qby + 1);

    double acc = 0.0;
    if (!is_lonlat) {
      double qbx_f = std::floor((xi - ox_min) / cell_x);
      if (!std::isfinite(qbx_f) || qbx_f < -1.0 || qbx_f > static_cast<double>(gx)) { op[i] = 0.0; continue; }
      int qbx = static_cast<int>(qbx_f);
      int bx0 = std::max(0, qbx - 1), bx1 = std::min(gx - 1, qbx + 1);
      for (int by = by0; by <= by1; ++by) {
        for (int bx = bx0; bx <= bx1; ++bx) {
          size_t bid = static_cast<size_t>(by) * static_cast<size_t>(gx) + static_cast<size_t>(bx);
          int p0 = b_cnt[bid], p1 = b_cnt[bid + 1ULL];
          for (int k = p0; k < p1; ++k) {
            double dx = xi - sx_occ[static_cast<size_t>(k)];
            if (std::abs(dx) > cut_m) continue;
            double dy = yi - sy_occ[static_cast<size_t>(k)];
            if (std::abs(dy) > cut_m) continue;
            double d2 = dx * dx + dy * dy;
            if (d2 <= cut_sq) acc += std::exp(-d2 * inv_2bw2);
          }
        }
      }
    } else {
      double lxi = wrap_lon(xi);
      double worst_lat = std::min(89.9, std::max(std::abs(yi), std::max(std::abs(oy_min), std::abs(oy_max))));
      double half_ang = 0.5 * cut_m / fe3::EARTH_R;
      bool scan_all_lon = (std::abs(yi) > 80.0 || worst_lat > 80.0 || half_ang >= 0.5 * 3.14159265358979323846);
      double qbx_f = std::floor((lxi - ox_min) / cell_x);
      int qbx = (!std::isfinite(qbx_f) || qbx_f <= 0.0) ? 0 : (qbx_f >= static_cast<double>(gx - 1) ? (gx - 1) : static_cast<int>(qbx_f));
      int dx_span = gx;
      if (!scan_all_lon) {
        double ratio = std::sin(half_ang) / std::max(0.05, std::cos(worst_lat * fe3::D2R));
        if (ratio >= 1.0) {
          scan_all_lon = true;
        } else {
          double lon_deg = 2.0 * std::asin(ratio) / fe3::D2R + 1e-6;
          dx_span = static_cast<int>(std::ceil(lon_deg / cell_x)) + 1;
          if (2 * dx_span + 1 >= gx) scan_all_lon = true;
        }
      }
      for (int by = by0; by <= by1; ++by) {
        if (scan_all_lon) {
          for (int bx = 0; bx < gx; ++bx) {
            size_t bid = static_cast<size_t>(by) * static_cast<size_t>(gx) + static_cast<size_t>(bx);
            int p0 = b_cnt[bid], p1 = b_cnt[bid + 1ULL];
            for (int k = p0; k < p1; ++k) {
              double d = fe3::dist_2d(lxi, yi, sx_occ[static_cast<size_t>(k)], sy_occ[static_cast<size_t>(k)], true);
              if (d <= cut_m) acc += std::exp(-(d * d) * inv_2bw2);
            }
          }
        } else {
          for (int off = -dx_span; off <= dx_span; ++off) {
            int bx = (qbx + off) % gx;
            if (bx < 0) bx += gx;
            size_t bid = static_cast<size_t>(by) * static_cast<size_t>(gx) + static_cast<size_t>(bx);
            int p0 = b_cnt[bid], p1 = b_cnt[bid + 1ULL];
            for (int k = p0; k < p1; ++k) {
              double d = fe3::dist_2d(lxi, yi, sx_occ[static_cast<size_t>(k)], sy_occ[static_cast<size_t>(k)], true);
              if (d <= cut_m) acc += std::exp(-(d * d) * inv_2bw2);
            }
          }
        }
      }
    }
    op[i] = acc;
  }
  return out;
}

// 2. Lazy Self-Healing XPtr<CachedShapeKD> for Shape Novelty
// [[Rcpp::export(rng = false)]]
SEXP build_shape_xptr_cpp(NumericMatrix cal_mat) {
  size_t N = static_cast<size_t>(cal_mat.nrow());
  int D    = cal_mat.ncol();
  if (N < 1ULL || D < 1) stop("`cal_mat` must have >= 1 row and >= 1 column.");
  const double* p = REAL(cal_mat);
  for (size_t k = 0; k < N * static_cast<size_t>(D); ++k) {
    if (!std::isfinite(p[k])) stop("`cal_mat` contains non-finite values in `build_shape_xptr_cpp`.");
  }
  std::unique_ptr<fe3::CachedShapeKD> kd(new fe3::CachedShapeKD());
  kd->N = N; kd->D = D;
  kd->center.assign(static_cast<size_t>(D), 0.0);
  kd->inv_sd.assign(static_cast<size_t>(D), 0.0);

  for (int d = 0; d < D; ++d) {
    const double* col = p + static_cast<size_t>(d) * N;
    double sm = 0.0;
    for (size_t i = 0; i < N; ++i) sm += col[i];
    double mu = sm / static_cast<double>(N);
    kd->center[static_cast<size_t>(d)] = mu;
    double ss = 0.0;
    for (size_t i = 0; i < N; ++i) { double df = col[i] - mu; ss += df * df; }
    double sd = (N > 1ULL) ? std::sqrt(ss / static_cast<double>(N - 1ULL)) : 0.0;
    kd->inv_sd[static_cast<size_t>(d)] = (std::isfinite(sd) && sd > 0.0) ? (1.0 / sd) : 0.0;
  }

  std::vector<double> raw_pts(N * static_cast<size_t>(D), 0.0);
  double norm_sum = 0.0;
  for (size_t i = 0; i < N; ++i) {
    double sq = 0.0;
    for (int d = 0; d < D; ++d) {
      double z = (p[static_cast<size_t>(d) * N + i] - kd->center[static_cast<size_t>(d)]) * kd->inv_sd[static_cast<size_t>(d)];
      raw_pts[i * static_cast<size_t>(D) + static_cast<size_t>(d)] = z;
      sq += z * z;
    }
    norm_sum += std::sqrt(sq);
  }
  double base_stand = (N > 0ULL) ? (norm_sum / static_cast<double>(N)) : 0.0;
  kd->inv_scale = (std::isfinite(base_stand) && base_stand > 0.0) ? (100.0 / base_stand) : NA_REAL;

  if (N <= 64ULL) {
    kd->ordered_pts.swap(raw_pts);
    kd->nodes.push_back(fe3::KDNode3{-1, 0, static_cast<int32_t>(N), 0.0});
  } else {
    std::vector<int32_t> idx(N);
    for (size_t i = 0; i < N; ++i) idx[i] = static_cast<int32_t>(i);
    kd->nodes.reserve(2ULL * (N / static_cast<size_t>(fe3::KD_LEAF)) + 16ULL);
    kd->build_rec(raw_pts, idx, 0, static_cast<int32_t>(N));
    kd->ordered_pts.resize(N * static_cast<size_t>(D));
    for (size_t i = 0; i < N; ++i) {
      std::memcpy(kd->ordered_pts.data() + i * static_cast<size_t>(D),
                  raw_pts.data() + static_cast<size_t>(idx[i]) * static_cast<size_t>(D),
                  static_cast<size_t>(D) * sizeof(double));
    }
  }
  return XPtr<fe3::CachedShapeKD>(kd.release(), true);
}

// [[Rcpp::export(rng = false)]]
bool shape_xptr_valid_cpp(SEXP xp) {
  if (TYPEOF(xp) != EXTPTRSXP) return false;
  return R_ExternalPtrAddr(xp) != nullptr;
}

// Query all unique scenarios directly from raw var_mats list in ONE fused OpenMP pass!
// [[Rcpp::export(rng = false)]]
NumericMatrix shape_query_xptr_list_cpp(SEXP xp, List var_mats, IntegerVector unique_sc_0, int n_threads = 1) {
  XPtr<fe3::CachedShapeKD> kd(xp);
  const fe3::CachedShapeKD* kd_ptr = kd.get();
  if (kd_ptr == nullptr) stop("Invalid SHAPE KD-tree external pointer.");
  int D = kd_ptr->D;
  if (var_mats.size() != D) stop("`var_mats` length must match KD-tree dimension D.");
  if (D < 1) stop("Invalid KD-tree dimension D.");
  NumericMatrix m0 = as<NumericMatrix>(var_mats[0]);
  size_t nr = static_cast<size_t>(m0.nrow());
  int n_sc_cols = m0.ncol();
  int nu = unique_sc_0.size();
  NumericMatrix out(static_cast<int>(nr), nu);
  if (!std::isfinite(kd_ptr->inv_scale) || nr == 0 || nu == 0) {
    std::fill(out.begin(), out.end(), NA_REAL);
    return out;
  }

  std::vector<NumericMatrix> kept_mats;
  kept_mats.reserve(static_cast<size_t>(D));
  std::vector<const double*> vptrs(static_cast<size_t>(D));
  for (int d = 0; d < D; ++d) {
    NumericMatrix md = (d == 0) ? m0 : as<NumericMatrix>(var_mats[d]);
    if (static_cast<size_t>(md.nrow()) != nr || md.ncol() != n_sc_cols) {
      stop("All matrices in `var_mats` must share identical dimensions.");
    }
    kept_mats.push_back(md);
    vptrs[static_cast<size_t>(d)] = REAL(kept_mats.back());
  }
  const int* usc = INTEGER(unique_sc_0);
  for (int u = 0; u < nu; ++u) {
    if (usc[u] == NA_INTEGER || usc[u] < 0 || usc[u] >= n_sc_cols) {
      stop("`unique_sc_0` contains out-of-bounds scenario column index.");
    }
  }
  double* op = REAL(out);
  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  size_t tot = nr * static_cast<size_t>(nu);
  int alloc_t = (nt > 1 && tot >= 4096) ? nt : 1;
  std::vector<std::vector<double>> qbuf_pool(
    static_cast<size_t>(alloc_t), std::vector<double>(static_cast<size_t>(D)));
#ifdef _OPENMP
#pragma omp parallel num_threads(alloc_t) if(alloc_t > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double>& qbuf = qbuf_pool[static_cast<size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(tot); ++ii) {
      size_t u_col = static_cast<size_t>(ii) / nr;
      size_t r     = static_cast<size_t>(ii) - u_col * nr;
      size_t src_c = static_cast<size_t>(usc[u_col]);
      size_t src_i = src_c * nr + r;
      bool ok = true;
      bool off_const = false;
      for (int d = 0; d < D; ++d) {
        double v = vptrs[static_cast<size_t>(d)][src_i];
        if (!std::isfinite(v)) { ok = false; break; }
        if (kd_ptr->inv_sd[static_cast<size_t>(d)] == 0.0) {
          double tol = 1e-12 * std::max(1.0, std::abs(kd_ptr->center[static_cast<size_t>(d)]));
          if (std::abs(v - kd_ptr->center[static_cast<size_t>(d)]) > tol) off_const = true;
          qbuf[static_cast<size_t>(d)] = 0.0;
        } else {
          qbuf[static_cast<size_t>(d)] = (v - kd_ptr->center[static_cast<size_t>(d)]) * kd_ptr->inv_sd[static_cast<size_t>(d)];
        }
      }
      op[static_cast<size_t>(ii)] = !ok ? NA_REAL
        : (off_const ? std::numeric_limits<double>::infinity() : (std::sqrt(kd_ptr->nn1_dist_sq(qbuf.data())) * kd_ptr->inv_scale));
    }
  }
  return out;
}

// 3. C++17 OpenMP Elith (2010) MESS + Mesgaran (2014) ExDet (NT1 + NT2) + Limiting Factor
// [[Rcpp::export(rng = false)]]
List mess_exdet_cpp(NumericMatrix cal_mat,
                    NumericMatrix proj_mat,
                    NumericMatrix sigma_inv,
                    NumericMatrix chol_inv,
                    NumericVector cal_mean,
                    double d2_max,
                    int n_threads = 1,
                    Nullable<NumericVector> cal_sd = R_NilValue,
                    Nullable<NumericMatrix> null_basis = R_NilValue) {
  size_t n_cal = static_cast<size_t>(cal_mat.nrow());
  int D        = cal_mat.ncol();
  size_t n_q   = static_cast<size_t>(proj_mat.nrow());
  if (n_cal < 1 || D < 1) stop("`cal_mat` must have >= 1 row and >= 1 column.");
  if (proj_mat.ncol() != D) stop("`proj_mat` column count must match `cal_mat`.");
  if (cal_mean.size() != D) stop("`cal_mean` length must match `ncol(cal_mat)`.");
  // Keep materialized optional vectors/matrices alive in outer scope before OpenMP.
  NumericVector cal_sd_vec;
  bool use_std = false;
  if (cal_sd.isNotNull()) {
    cal_sd_vec = NumericVector(cal_sd.get());
    if (cal_sd_vec.size() > 0) {
      if (cal_sd_vec.size() != D) stop("`cal_sd` length must match `ncol(cal_mat)`.");
      use_std = true;
    }
  }
  NumericMatrix null_basis_mat;
  int r_null = 0;
  if (null_basis.isNotNull()) {
    null_basis_mat = NumericMatrix(null_basis.get());
    r_null = null_basis_mat.ncol();
    if (r_null > 0 && null_basis_mat.nrow() != D) stop("`null_basis` nrow must match `ncol(cal_mat)`.");
  }

  // Pre-sort each calibration column once for O(log n_cal) exact empirical CDF
  std::vector<std::vector<double>> cal_s(static_cast<size_t>(D));
  std::vector<double> cmin(static_cast<size_t>(D)), cmax(static_cast<size_t>(D)), crng(static_cast<size_t>(D));
  const double* cp = REAL(cal_mat);
  for (int d = 0; d < D; ++d) {
    cal_s[static_cast<size_t>(d)].assign(cp + static_cast<size_t>(d) * n_cal, cp + static_cast<size_t>(d + 1) * n_cal);
    for (double v : cal_s[static_cast<size_t>(d)]) {
      if (!std::isfinite(v)) stop("`cal_mat` contains non-finite values in `mess_exdet_cpp`.");
    }
    std::sort(cal_s[static_cast<size_t>(d)].begin(), cal_s[static_cast<size_t>(d)].end());
    cmin[static_cast<size_t>(d)] = cal_s[static_cast<size_t>(d)].front();
    cmax[static_cast<size_t>(d)] = cal_s[static_cast<size_t>(d)].back();
    crng[static_cast<size_t>(d)] = cmax[static_cast<size_t>(d)] - cmin[static_cast<size_t>(d)];
  }

  bool has_nt2 = (sigma_inv.nrow() == D && sigma_inv.ncol() == D && std::isfinite(d2_max) && d2_max > 0.0);
  const double* sinv = has_nt2 ? REAL(sigma_inv) : nullptr;
  const double* cinv = (has_nt2 && chol_inv.nrow() == D && chol_inv.ncol() == D) ? REAL(chol_inv) : nullptr;
  const double* cmu  = REAL(cal_mean);
  const double* csd  = use_std ? REAL(cal_sd_vec) : nullptr;
  const double* nb_p = (r_null > 0) ? REAL(null_basis_mat) : nullptr;
  const double* pp   = REAL(proj_mat);

  NumericVector mess_v(static_cast<R_xlen_t>(n_q), NA_REAL);
  IntegerVector mod_mess(static_cast<R_xlen_t>(n_q), NA_INTEGER);
  NumericVector nt1_v(static_cast<R_xlen_t>(n_q), NA_REAL);
  NumericVector nt2_v(static_cast<R_xlen_t>(n_q), NA_REAL);
  NumericVector exdet_v(static_cast<R_xlen_t>(n_q), NA_REAL);
  IntegerVector mod_exdet(static_cast<R_xlen_t>(n_q), NA_INTEGER);

  double* mp = REAL(mess_v); int* mmp = INTEGER(mod_mess);
  double* n1p = REAL(nt1_v); double* n2p = REAL(nt2_v);
  double* ep = REAL(exdet_v); int* mep = INTEGER(mod_exdet);

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  double inv_ncal = 100.0 / static_cast<double>(n_cal);
  int alloc_t = (nt > 1 && n_q >= 2048) ? nt : 1;
  std::vector<std::vector<double>> dx_pool(
    static_cast<size_t>(alloc_t), std::vector<double>(static_cast<size_t>(D)));

#ifdef _OPENMP
#pragma omp parallel num_threads(alloc_t) if(alloc_t > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double>& dx = dx_pool[static_cast<size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int64_t qi = 0; qi < static_cast<int64_t>(n_q); ++qi) {
      size_t q = static_cast<size_t>(qi);
      bool ok = true;
      bool off_const = false;
      int arg_const = NA_INTEGER;
      double best_const_exc = -1.0;
      double min_s = std::numeric_limits<double>::infinity();
      int arg_mess = 1;
      double nt1_sum = 0.0;
      double min_nt1 = 0.0;
      int arg_nt1 = NA_INTEGER;

      for (int d = 0; d < D; ++d) {
        double x = pp[static_cast<size_t>(d) * n_q + q];
        if (!std::isfinite(x)) { ok = false; break; }
        double raw_diff = x - cmu[d];
        if (use_std) {
          double sd_d = csd[d];
          if (std::isfinite(sd_d) && sd_d > 0.0) {
            dx[static_cast<size_t>(d)] = raw_diff / sd_d;
          } else {
            dx[static_cast<size_t>(d)] = 0.0;
            double tol_c = 1e-12 * std::max(1.0, std::abs(cmu[d]));
            if (std::abs(raw_diff) > tol_c) {
              off_const = true;
              if (std::abs(raw_diff) > best_const_exc) {
                best_const_exc = std::abs(raw_diff);
                arg_const = d + 1;
              }
            }
          }
        } else {
          dx[static_cast<size_t>(d)] = raw_diff;
        }
        double mn = cmin[static_cast<size_t>(d)], mx = cmax[static_cast<size_t>(d)], rg = crng[static_cast<size_t>(d)];
        double sd_val;
        double nt1_d = 0.0;
        if (rg <= 0.0) {
          sd_val = (x == mn) ? 100.0 : -100.0;
          nt1_d  = (x == mn) ? 0.0 : -1.0;
        } else if (x < mn) {
          double u = (x - mn) / rg;
          sd_val = 100.0 * u;
          nt1_d  = u;
        } else if (x > mx) {
          double u = (mx - x) / rg;
          sd_val = 100.0 * u;
          nt1_d  = u;
        } else {
          // Exact empirical CDF percent f = 100 * count(cal <= x) / n_cal (Elith 2010)
          auto it = std::upper_bound(cal_s[static_cast<size_t>(d)].begin(), cal_s[static_cast<size_t>(d)].end(), x);
          double f = static_cast<double>(it - cal_s[static_cast<size_t>(d)].begin()) * inv_ncal;
          sd_val = (f <= 50.0) ? (2.0 * f) : (2.0 * (100.0 - f));
          nt1_d = 0.0;
        }
        if (sd_val < min_s) { min_s = sd_val; arg_mess = d + 1; }
        if (nt1_d < 0.0) {
          nt1_sum += nt1_d;
          if (nt1_d < min_nt1) { min_nt1 = nt1_d; arg_nt1 = d + 1; }
        }
      }
      if (!ok) continue;

      mp[q]  = min_s;
      mmp[q] = arg_mess;
      n1p[q] = nt1_sum;

      double nt2_val = NA_REAL;
      int arg_nt2 = NA_INTEGER;
      bool off_subspace = off_const;
      if (off_const) arg_nt2 = arg_const;
      if (!off_subspace && r_null > 0) {
        double z2 = 0.0;
        for (int a = 0; a < D; ++a) z2 += dx[static_cast<size_t>(a)] * dx[static_cast<size_t>(a)];
        double r2 = 0.0;
        for (int m = 0; m < r_null; ++m) {
          const double* vm = nb_p + static_cast<size_t>(m) * static_cast<size_t>(D);
          double dot = 0.0;
          for (int a = 0; a < D; ++a) dot += vm[a] * dx[static_cast<size_t>(a)];
          r2 += dot * dot;
        }
        if (r2 > 1e-16 * std::max(1.0, z2)) {
          off_subspace = true;
          double best_c = -1.0;
          for (int a = 0; a < D; ++a) {
            double c_a = 0.0;
            for (int m = 0; m < r_null; ++m) {
              const double* vm = nb_p + static_cast<size_t>(m) * static_cast<size_t>(D);
              double dot = 0.0;
              for (int b = 0; b < D; ++b) dot += vm[b] * dx[static_cast<size_t>(b)];
              double term = vm[a] * dot;
              c_a += term * term;
            }
            if (c_a > best_c) { best_c = c_a; arg_nt2 = a + 1; }
          }
        }
      }
      if (off_subspace) {
        nt2_val = std::numeric_limits<double>::infinity();
      } else if (has_nt2) {
        // Squared Mahalanobis distance d2 = dx^T * Sigma^{-1} * dx and exact
        // Mesgaran et al. (2014) leave-one-variable-out reduction:
        //   d2 - d2_{-a} = ((Sigma^{-1} * dx)_a)^2 / (Sigma^{-1})_{aa}
        // (exact Schur-complement block-matrix identity for symmetric PD Sigma^{-1}).
        double d2 = 0.0;
        double best_c = -1.0;
        for (int a = 0; a < D; ++a) {
          double z_a = 0.0;
          const double* col = sinv + static_cast<size_t>(a) * static_cast<size_t>(D);
          for (int b = 0; b < D; ++b) z_a += col[b] * dx[static_cast<size_t>(b)];
          d2 += dx[static_cast<size_t>(a)] * z_a;
          if (cinv != nullptr) {
            double diag_a = col[a];
            if (std::isfinite(diag_a) && diag_a > 0.0) {
              double contrib = (z_a * z_a) / diag_a;
              if (contrib > best_c) { best_c = contrib; arg_nt2 = a + 1; }
            }
          }
        }
        nt2_val = std::max(0.0, d2) / d2_max;
      }
      n2p[q] = nt2_val;
      if (nt1_sum < 0.0) {
        ep[q]  = nt1_sum;
        mep[q] = arg_nt1;
      } else {
        ep[q]  = nt2_val;
        mep[q] = (!std::isnan(nt2_val) && nt2_val > 1.0) ? arg_nt2 : NA_INTEGER;
      }
    }
  }

  return List::create(
    _["mess"]      = mess_v,
    _["mod_mess"]  = mod_mess,
    _["nt1"]       = nt1_v,
    _["nt2"]       = nt2_v,
    _["exdet"]     = exdet_v,
    _["mod_exdet"] = mod_exdet
  );
}

// 4. C++17 OpenMP All-Pairs PCA-env Niche Overlap Matrix (S*(S-1)/2 pairs in ONE pass!)
// [[Rcpp::export(rng = false)]]
List niche_matrix_cpp(List sp_pc1, List sp_pc2,
                      NumericVector bg_x, NumericVector bg_y,
                      double xmin, double xmax, double ymin, double ymax,
                      int R = 100, double bw_x = 0.3, double bw_y = 0.3,
                      int n_threads = 1,
                      bool use_ecospat_href = false) {
  if (R < 2 || R > 16384) stop("`R` must be >= 2 and <= 16384.");
  int S = sp_pc1.size();
  if (sp_pc2.size() != S) stop("`sp_pc1` and `sp_pc2` must have equal length.");
  if (bg_x.size() != bg_y.size()) stop("`bg_x` and `bg_y` must have equal length.");
  if (!std::isfinite(xmin) || !std::isfinite(xmax) || !std::isfinite(ymin) || !std::isfinite(ymax)) {
    stop("Grid extents must be finite.");
  }
  if (!std::isfinite(bw_x) || bw_x <= 0.0 || !std::isfinite(bw_y) || bw_y <= 0.0) {
    stop("`bw_x` and `bw_y` must be finite and positive.");
  }
  size_t RR = static_cast<size_t>(R) * static_cast<size_t>(R);
  double bg_bwx = bw_x, bg_bwy = bw_y;
  if (use_ecospat_href) {
    fe3::ecospat_href_bw_v3(REAL(bg_x), REAL(bg_y), bg_x.size(), xmin, xmax, ymin, ymax, bw_x, bw_y, bg_bwx, bg_bwy);
  }
  std::vector<double> bg_g;
  fe3::gaussian_kde_2d_v3(REAL(bg_x), REAL(bg_y), bg_x.size(), xmin, xmax, ymin, ymax, R, bg_bwx, bg_bwy, bg_g);
  double max_b = 0.0;
  for (double v : bg_g) if (v > max_b) max_b = v;
  double thr_b = max_b * 1e-4;

  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  // Extract species vectors upfront and keep coerced Rcpp wrappers alive outside OpenMP!
  std::vector<NumericVector> kept_x, kept_y;
  kept_x.reserve(static_cast<size_t>(S));
  kept_y.reserve(static_cast<size_t>(S));
  std::vector<const double*> ox_p(static_cast<size_t>(S)), oy_p(static_cast<size_t>(S));
  std::vector<int> n_p(static_cast<size_t>(S));
  for (int s = 0; s < S; ++s) {
    NumericVector vx = as<NumericVector>(sp_pc1[s]);
    NumericVector vy = as<NumericVector>(sp_pc2[s]);
    if (vx.size() != vy.size()) stop("Species coordinate vectors `sp_pc1[[s]]` and `sp_pc2[[s]]` must have equal length.");
    kept_x.push_back(vx);
    kept_y.push_back(vy);
    ox_p[static_cast<size_t>(s)] = REAL(kept_x.back());
    oy_p[static_cast<size_t>(s)] = REAL(kept_y.back());
    n_p[static_cast<size_t>(s)]  = vx.size();
  }

  // Step 1: Compute each species' background-corrected density grid AND sqrt(Z) ONCE in OpenMP!
  std::vector<std::vector<double>> Z(static_cast<size_t>(S));
  std::vector<std::vector<double>> sqrt_Z(static_cast<size_t>(S));
  std::vector<uint8_t> z_valid(static_cast<size_t>(S), 0u);
  std::exception_ptr eptr_nm = nullptr;
  std::atomic<bool> failed_nm(false);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
#endif
  for (int s = 0; s < S; ++s) {
    if (failed_nm.load(std::memory_order_relaxed)) continue;
    try {
      double sbwx = bw_x, sbwy = bw_y;
      if (use_ecospat_href) {
        fe3::ecospat_href_bw_v3(ox_p[static_cast<size_t>(s)], oy_p[static_cast<size_t>(s)], n_p[static_cast<size_t>(s)],
                                xmin, xmax, ymin, ymax, bw_x, bw_y, sbwx, sbwy);
      }
      std::vector<double> og;
      fe3::gaussian_kde_2d_v3(ox_p[static_cast<size_t>(s)], oy_p[static_cast<size_t>(s)], n_p[static_cast<size_t>(s)],
                             xmin, xmax, ymin, ymax, R, sbwx, sbwy, og);
      auto& zs = Z[static_cast<size_t>(s)];
      zs.assign(RR, 0.0);
      double sm = 0.0;
      for (size_t i = 0; i < RR; ++i) {
        if (bg_g[i] > thr_b && og[i] > 0.0) {
          double v = og[i] / bg_g[i];
          zs[i] = v;
          sm += v;
        }
      }
      if (sm > 0.0 && std::isfinite(sm)) {
        double inv = 1.0 / sm;
        auto& sqs = sqrt_Z[static_cast<size_t>(s)];
        sqs.resize(RR);
        for (size_t i = 0; i < RR; ++i) {
          zs[i] *= inv;
          sqs[i] = std::sqrt(zs[i]);
        }
        z_valid[static_cast<size_t>(s)] = 1u;
      }
    } catch (...) {
      failed_nm.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical
#endif
      if (!eptr_nm) eptr_nm = std::current_exception();
    }
  }
  if (eptr_nm) std::rethrow_exception(eptr_nm);

  // Step 2: All S*(S-1)/2 pairs in OpenMP
  NumericMatrix D_mat(S, S), I_mat(S, S);
  double* Dp = REAL(D_mat); double* Ip = REAL(I_mat);
  for (int s = 0; s < S; ++s) {
    double diag_v = z_valid[static_cast<size_t>(s)] ? 1.0 : NA_REAL;
    Dp[static_cast<size_t>(s) * static_cast<size_t>(S) + static_cast<size_t>(s)] = diag_v;
    Ip[static_cast<size_t>(s) * static_cast<size_t>(S) + static_cast<size_t>(s)] = diag_v;
  }
  const bool use_avx = fe3::cpu_supports_avx2();
#if !FE3_HAS_RUNTIME_SIMD
  (void)use_avx;
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) num_threads(nt)
#endif
  for (int a = 0; a < S - 1; ++a) {
    const double* za  = Z[static_cast<size_t>(a)].data();
    const double* sqa = sqrt_Z[static_cast<size_t>(a)].data();
    const bool va = (z_valid[static_cast<size_t>(a)] != 0u);
    for (int b = a + 1; b < S; ++b) {
      double d_v = NA_REAL, i_v = NA_REAL;
      if (va && z_valid[static_cast<size_t>(b)] != 0u) {
        const double* zb  = Z[static_cast<size_t>(b)].data();
        const double* sqb = sqrt_Z[static_cast<size_t>(b)].data();
#if FE3_HAS_RUNTIME_SIMD
        if (use_avx) fe3::calc_di_avx2(za, zb, sqa, sqb, RR, d_v, i_v);
        else fe3::calc_di_scalar(za, zb, sqa, sqb, RR, d_v, i_v);
#else
        fe3::calc_di_scalar(za, zb, sqa, sqb, RR, d_v, i_v);
#endif
      }
      Dp[static_cast<size_t>(b) * static_cast<size_t>(S) + static_cast<size_t>(a)] = d_v;
      Dp[static_cast<size_t>(a) * static_cast<size_t>(S) + static_cast<size_t>(b)] = d_v;
      Ip[static_cast<size_t>(b) * static_cast<size_t>(S) + static_cast<size_t>(a)] = i_v;
      Ip[static_cast<size_t>(a) * static_cast<size_t>(S) + static_cast<size_t>(b)] = i_v;
    }
  }

  return List::create(_["D"] = D_mat, _["I"] = I_mat);
}
