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

#include "null_rng_core.h"

using namespace Rcpp;
using namespace fesm_null;

namespace {

// Thread-safe Acklam inverse standard normal CDF (accurate to < 1.15e-9, zero R API inside OpenMP!)
static double inv_norm_cdf(double p) noexcept {
  if (p < 1e-15) p = 1e-15;
  if (p > 1.0 - 1e-15) p = 1.0 - 1e-15;
  static const double a[6] = {
    -3.969683028665376e+01,  2.209460984245205e+02, -2.759285104469687e+02,
     1.383577518672690e+02, -3.066479806614716e+01,  2.506628277459239e+00
  };
  static const double b[5] = {
    -5.447609879822406e+01,  1.615858368580409e+02, -1.556989798598866e+02,
     6.680131188771972e+01, -1.328068155288572e+01
  };
  static const double c[6] = {
    -7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
    -2.549732539343734e+00,  4.374664141464968e+00,  2.938163982698783e+00
  };
  static const double d[4] = {
     7.784695709041462e-03,  3.224671290700398e-01,
     2.445134137142996e+00,  3.754408661907416e+00
  };
  constexpr double p_low = 0.02425;
  constexpr double p_high = 1.0 - p_low;
  if (p < p_low) {
    const double q = std::sqrt(-2.0 * std::log(p));
    return (((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /
           ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0);
  }
  if (p <= p_high) {
    const double q = p - 0.5;
    const double r = q * q;
    return (((((a[0]*r + a[1])*r + a[2])*r + a[3])*r + a[4])*r + a[5]) * q /
           (((((b[0]*r + b[1])*r + b[2])*r + b[3])*r + b[4])*r + 1.0);
  }
  const double q = std::sqrt(-2.0 * std::log(1.0 - p));
  return -(((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /
          ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0);
}

static double radical_inverse(uint64_t idx, uint64_t base) noexcept {
  double inv_base = 1.0 / static_cast<double>(base);
  double f = inv_base;
  double res = 0.0;
  while (idx > 0) {
    res += f * static_cast<double>(idx % base);
    idx /= base;
    f *= inv_base;
  }
  return res;
}

static const uint64_t kPrimes[32] = {
  2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
  59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131
};

// Lower-triangular Cholesky A = L L^T (row-major d x d). Returns false if rank-deficient!
static bool chol_lower_d(const std::vector<double>& A, std::vector<double>& L, int d) {
  L.assign(static_cast<size_t>(d) * static_cast<size_t>(d), 0.0);
  double max_diag = 0.0;
  for (int i = 0; i < d; ++i) max_diag = std::max(max_diag, A[static_cast<size_t>(i * d + i)]);
  if (!std::isfinite(max_diag) || max_diag <= 1e-18) return false;
  const double piv_tol = 1e-12 * max_diag;
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = A[static_cast<size_t>(i * d + j)];
      for (int k = 0; k < j; ++k) {
        s -= L[static_cast<size_t>(i * d + k)] * L[static_cast<size_t>(j * d + k)];
      }
      if (i == j) {
        if (!std::isfinite(s) || s <= piv_tol) return false;
        L[static_cast<size_t>(i * d + j)] = std::sqrt(s);
      } else {
        L[static_cast<size_t>(i * d + j)] = s / L[static_cast<size_t>(j * d + j)];
      }
    }
  }
  return true;
}

// Compute squared Mahalanobis distance ||L^{-1}(x - mu)||^2
static double mahal_sq_from_chol(const double* x, const std::vector<double>& mu,
                                 const std::vector<double>& L, int d,
                                 std::vector<double>& y) noexcept {
  for (int i = 0; i < d; ++i) {
    double s = x[i] - mu[static_cast<size_t>(i)];
    for (int k = 0; k < i; ++k) s -= L[static_cast<size_t>(i * d + k)] * y[static_cast<size_t>(k)];
    y[static_cast<size_t>(i)] = s / L[static_cast<size_t>(i * d + i)];
  }
  double sq = 0.0;
  for (int i = 0; i < d; ++i) sq += y[static_cast<size_t>(i)] * y[static_cast<size_t>(i)];
  return sq;
}

static double log_det_from_chol(const std::vector<double>& L, int d) noexcept {
  double ld = 0.0;
  for (int i = 0; i < d; ++i) ld += 2.0 * std::log(L[static_cast<size_t>(i * d + i)]);
  return ld;
}

// Compute sample mean and covariance (n_sub - 1 denominator) on indexed subset of row-major X (n x d)
static void subset_mean_cov(const std::vector<double>& X_rm, int d,
                            const std::vector<int>& sub,
                            std::vector<double>& mu,
                            std::vector<double>& cov) {
  const int m = static_cast<int>(sub.size());
  mu.assign(static_cast<size_t>(d), 0.0);
  cov.assign(static_cast<size_t>(d) * static_cast<size_t>(d), 0.0);
  for (int idx : sub) {
    const double* row = X_rm.data() + static_cast<size_t>(idx) * static_cast<size_t>(d);
    for (int j = 0; j < d; ++j) mu[static_cast<size_t>(j)] += row[j];
  }
  for (int j = 0; j < d; ++j) mu[static_cast<size_t>(j)] /= static_cast<double>(m);
  const double inv_df = 1.0 / static_cast<double>(std::max(1, m - 1));
  for (int idx : sub) {
    const double* row = X_rm.data() + static_cast<size_t>(idx) * static_cast<size_t>(d);
    for (int i = 0; i < d; ++i) {
      const double di = row[i] - mu[static_cast<size_t>(i)];
      for (int j = 0; j <= i; ++j) {
        cov[static_cast<size_t>(i * d + j)] += di * (row[j] - mu[static_cast<size_t>(j)]);
      }
    }
  }
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j <= i; ++j) {
      const double v = cov[static_cast<size_t>(i * d + j)] * inv_df;
      cov[static_cast<size_t>(i * d + j)] = v;
      cov[static_cast<size_t>(j * d + i)] = v;
    }
  }
}

// Fast 2D Gaussian KDE on common R x R grid -> background-corrected density z normalized to sum = 1
static void kde2d_bg_corrected(const double* ox, const double* oy,
                               const std::vector<int>& idx,
                               const std::vector<double>& gx,
                               const std::vector<double>& gy,
                               double bw_x, double bw_y,
                               const std::vector<double>& bg_dens,
                               std::vector<double>& z_out) {
  const int R = static_cast<int>(gx.size());
  const size_t RR = static_cast<size_t>(R) * static_cast<size_t>(R);
  z_out.assign(RR, 0.0);
  if (idx.empty()) return;
  const double inv_bx = 1.0 / std::max(1e-9, bw_x);
  const double inv_by = 1.0 / std::max(1e-9, bw_y);
  std::vector<double> kx(static_cast<size_t>(R));
  std::vector<double> ky(static_cast<size_t>(R));
  for (int id : idx) {
    const double x0 = ox[id];
    const double y0 = oy[id];
    for (int c = 0; c < R; ++c) {
      const double u = (gx[static_cast<size_t>(c)] - x0) * inv_bx;
      kx[static_cast<size_t>(c)] = (std::fabs(u) < 6.0) ? std::exp(-0.5 * u * u) : 0.0;
    }
    for (int r = 0; r < R; ++r) {
      const double v = (gy[static_cast<size_t>(r)] - y0) * inv_by;
      ky[static_cast<size_t>(r)] = (std::fabs(v) < 6.0) ? std::exp(-0.5 * v * v) : 0.0;
    }
    for (int r = 0; r < R; ++r) {
      const double kv = ky[static_cast<size_t>(r)];
      if (kv <= 0.0) continue;
      double* row = z_out.data() + static_cast<size_t>(r) * static_cast<size_t>(R);
      for (int c = 0; c < R; ++c) row[c] += kv * kx[static_cast<size_t>(c)];
    }
  }
  double zmax = 0.0;
  for (size_t k = 0; k < RR; ++k) if (z_out[k] > zmax) zmax = z_out[k];
  if (zmax <= 0.0) return;
  double sum_z = 0.0;
  // mask ratio strictly to empirical background support (bg_dens >= 1e-3 of peak)
  // preventing extreme margin blow-up when dividing by near-zero background tails
  for (size_t k = 0; k < RR; ++k) {
    if (bg_dens[k] >= 1e-3) {
      z_out[k] = (z_out[k] / zmax) / bg_dens[k];
      sum_z += z_out[k];
    } else {
      z_out[k] = 0.0;
    }
  }
  if (sum_z > 0.0) {
    const double inv_s = 1.0 / sum_z;
    for (size_t k = 0; k < RR; ++k) z_out[k] *= inv_s;
  }
}

static std::pair<double, double> overlap_di(const std::vector<double>& za,
                                            const std::vector<double>& zb) noexcept {
  double d_sum = 0.0;
  double i_sum = 0.0;
  for (size_t k = 0; k < za.size(); ++k) {
    d_sum += std::fabs(za[k] - zb[k]);
    const double dh = std::sqrt(za[k]) - std::sqrt(zb[k]);
    i_sum += dh * dh;
  }
  return {std::max(0.0, 1.0 - 0.5 * d_sum), std::max(0.0, 1.0 - 0.5 * i_sum)};
}

}  // namespace

// =============================================================================
// 1. ENMTools-Parity Rangebreak Kernel in Shared PCA-Env Space
//    type_code: 0=linear, 1=blob, 2=ribbon (4 contrasts), 3=two_flank_gap
//    (random side labeling, observed seed, 1T == NT!)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List rangebreak_pca_cpp(const NumericVector& geo_x,
                        const NumericVector& geo_y,
                        const NumericVector& pc1,
                        const NumericVector& pc2,
                        int n1, int n2, int n_rib,
                        const NumericVector& bg_pc1,
                        const NumericVector& bg_pc2,
                        int type_code,
                        double ribbon_width,
                        bool width_is_frac,
                        int min_group_n,
                        int max_attempts,
                        int grid_res,
                        double bw_x, double bw_y,
                        bool is_lonlat,
                        int n_rep,
                        int seed,
                        int n_threads) {
  const int N_tot = geo_x.size();
  const int R = std::max(20, grid_res);
  const size_t RR = static_cast<size_t>(R) * static_cast<size_t>(R);

  // Common PCA-env grid bounds over background + occurrences (5% margin)
  double xmin = std::numeric_limits<double>::infinity(), xmax = -xmin;
  double ymin = std::numeric_limits<double>::infinity(), ymax = -ymin;
  for (int i = 0; i < bg_pc1.size(); ++i) {
    xmin = std::min(xmin, bg_pc1[i]); xmax = std::max(xmax, bg_pc1[i]);
    ymin = std::min(ymin, bg_pc2[i]); ymax = std::max(ymax, bg_pc2[i]);
  }
  for (int i = 0; i < N_tot; ++i) {
    xmin = std::min(xmin, pc1[i]); xmax = std::max(xmax, pc1[i]);
    ymin = std::min(ymin, pc2[i]); ymax = std::max(ymax, pc2[i]);
  }
  const double dx_m = std::max(1e-6, xmax - xmin) * 0.05;
  const double dy_m = std::max(1e-6, ymax - ymin) * 0.05;
  xmin -= dx_m; xmax += dx_m; ymin -= dy_m; ymax += dy_m;

  std::vector<double> gx(static_cast<size_t>(R)), gy(static_cast<size_t>(R));
  for (int i = 0; i < R; ++i) {
    gx[static_cast<size_t>(i)] = xmin + (xmax - xmin) * (static_cast<double>(i) + 0.5) / static_cast<double>(R);
    gy[static_cast<size_t>(i)] = ymin + (ymax - ymin) * (static_cast<double>(i) + 0.5) / static_cast<double>(R);
  }

  // Precompute common background KDE ONCE
  std::vector<double> bg_dens(RR, 0.0);
  {
    const double inv_bx = 1.0 / std::max(1e-9, bw_x);
    const double inv_by = 1.0 / std::max(1e-9, bw_y);
    std::vector<double> kx(static_cast<size_t>(R)), ky(static_cast<size_t>(R));
    for (int i = 0; i < bg_pc1.size(); ++i) {
      const double x0 = bg_pc1[i], y0 = bg_pc2[i];
      for (int c = 0; c < R; ++c) {
        double u = (gx[static_cast<size_t>(c)] - x0) * inv_bx;
        kx[static_cast<size_t>(c)] = (std::fabs(u) < 6.0) ? std::exp(-0.5 * u * u) : 0.0;
      }
      for (int r = 0; r < R; ++r) {
        double v = (gy[static_cast<size_t>(r)] - y0) * inv_by;
        ky[static_cast<size_t>(r)] = (std::fabs(v) < 6.0) ? std::exp(-0.5 * v * v) : 0.0;
      }
      for (int r = 0; r < R; ++r) {
        const double kv = ky[static_cast<size_t>(r)];
        if (kv <= 0.0) continue;
        double* row = bg_dens.data() + static_cast<size_t>(r) * static_cast<size_t>(R);
        for (int c = 0; c < R; ++c) row[c] += kv * kx[static_cast<size_t>(c)];
      }
    }
    double bmax = 0.0;
    for (size_t k = 0; k < RR; ++k) if (bg_dens[k] > bmax) bmax = bg_dens[k];
    if (bmax > 0.0) {
      const double inv_b = 1.0 / bmax;
      for (size_t k = 0; k < RR; ++k) bg_dens[k] *= inv_b;
    } else {
      std::fill(bg_dens.begin(), bg_dens.end(), 1.0);
    }
  }

  const double* gx_p = REAL(geo_x);
  const double* gy_p = REAL(geo_y);
  const double* p1_p = REAL(pc1);
  const double* p2_p = REAL(pc2);

  // Observed overlaps
  std::vector<int> obs1(static_cast<size_t>(n1)), obs2(static_cast<size_t>(n2));
  std::iota(obs1.begin(), obs1.end(), 0);
  std::iota(obs2.begin(), obs2.end(), n1);
  std::vector<int> obs_rib(static_cast<size_t>(n_rib));
  if (n_rib > 0) std::iota(obs_rib.begin(), obs_rib.end(), n1 + n2);
  std::vector<int> obs_out(static_cast<size_t>(n1 + n2));
  std::iota(obs_out.begin(), obs_out.end(), 0);

  std::vector<double> z1, z2, zr, zo;
  kde2d_bg_corrected(p1_p, p2_p, obs1, gx, gy, bw_x, bw_y, bg_dens, z1);
  kde2d_bg_corrected(p1_p, p2_p, obs2, gx, gy, bw_x, bw_y, bg_dens, z2);
  auto obs_12 = overlap_di(z1, z2);
  std::pair<double, double> obs_1r{NA_REAL, NA_REAL}, obs_2r{NA_REAL, NA_REAL}, obs_or{NA_REAL, NA_REAL};
  if (type_code == 2 && n_rib > 0) {
    kde2d_bg_corrected(p1_p, p2_p, obs_rib, gx, gy, bw_x, bw_y, bg_dens, zr);
    kde2d_bg_corrected(p1_p, p2_p, obs_out, gx, gy, bw_x, bw_y, bg_dens, zo);
    obs_1r = overlap_di(z1, zr);
    obs_2r = overlap_di(z2, zr);
    obs_or = overlap_di(zo, zr);
  }

  // Cosine latitude scaling for bearing projections when lon/lat
  double mean_lat = 0.0;
  for (int i = 0; i < N_tot; ++i) mean_lat += gy_p[i];
  mean_lat /= static_cast<double>(std::max(1, N_tot));
  const double lon_sc = is_lonlat ? std::max(0.05, std::cos(mean_lat * kPi / 180.0)) : 1.0;

  // Null replicate output arrays
  std::vector<double> d_12(static_cast<size_t>(n_rep), NA_REAL), i_12(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> d_1r(static_cast<size_t>(n_rep), NA_REAL), i_1r(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> d_2r(static_cast<size_t>(n_rep), NA_REAL), i_2r(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> d_or(static_cast<size_t>(n_rep), NA_REAL), i_or(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<int> ret_n1(static_cast<size_t>(n_rep), 0), ret_n2(static_cast<size_t>(n_rep), 0);
  std::vector<int> ret_nr(static_cast<size_t>(n_rep), 0), acc_v(static_cast<size_t>(n_rep), 0);
  std::vector<int> side_flip_v(static_cast<size_t>(n_rep), 0);

  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  if (n_rep == 1) nt = 1;

  std::exception_ptr eptr_rb = nullptr;
  std::atomic<bool> failed_rb(false);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
  for (int rep = 0; rep < n_rep; ++rep) {
    if (failed_rb.load(std::memory_order_relaxed)) continue;
    try {
    Xoshiro256 rng(mix_tuple_seed(static_cast<uint64_t>(seed), 0x8A7BULL,
                                  static_cast<uint64_t>(rep + 1), static_cast<uint64_t>(type_code)));
    std::vector<int> g1, g2, gr, gout;
    std::vector<double> za, zb, zc, zd;

    if (type_code == 0) {
      // ENMTools::rangebreak.linear(): bearing in [0, pi) + RANDOM sort reversal!
      const double theta = kPi * rng.next_u01();
      const double ct = std::cos(theta), st = std::sin(theta);
      const bool rev = (rng.next_u64() & 1ULL) != 0ULL;
      side_flip_v[static_cast<size_t>(rep)] = rev ? 1 : 0;
      std::vector<std::pair<double, int>> proj(static_cast<size_t>(n1 + n2));
      for (int i = 0; i < n1 + n2; ++i) {
        double u = (gx_p[i] * lon_sc) * ct + gy_p[i] * st;
        proj[static_cast<size_t>(i)] = {rev ? -u : u, i};
      }
      std::sort(proj.begin(), proj.end());
      g1.resize(static_cast<size_t>(n1));
      g2.resize(static_cast<size_t>(n2));
      for (int i = 0; i < n1; ++i) g1[static_cast<size_t>(i)] = proj[static_cast<size_t>(i)].second;
      for (int i = 0; i < n2; ++i) g2[static_cast<size_t>(i)] = proj[static_cast<size_t>(n1 + i)].second;
      kde2d_bg_corrected(p1_p, p2_p, g1, gx, gy, bw_x, bw_y, bg_dens, za);
      kde2d_bg_corrected(p1_p, p2_p, g2, gx, gy, bw_x, bw_y, bg_dens, zb);
      auto ov = overlap_di(za, zb);
      d_12[static_cast<size_t>(rep)] = ov.first;
      i_12[static_cast<size_t>(rep)] = ov.second;
      ret_n1[static_cast<size_t>(rep)] = n1;
      ret_n2[static_cast<size_t>(rep)] = n2;
      acc_v[static_cast<size_t>(rep)] = 1;

    } else if (type_code == 1) {
      // ENMTools::rangebreak.blob(): random OBSERVED pooled seed + random asc/desc!
      const int n12 = n1 + n2;
      const int seed_pt = static_cast<int>(rng.next_below(static_cast<uint64_t>(n12)));
      const bool rev = (rng.next_u64() & 1ULL) != 0ULL;
      side_flip_v[static_cast<size_t>(rep)] = rev ? 1 : 0;
      std::vector<std::pair<double, int>> dists(static_cast<size_t>(n12));
      for (int i = 0; i < n12; ++i) {
        double d = pair_dist_m(gx_p[i], gy_p[i], gx_p[seed_pt], gy_p[seed_pt], is_lonlat);
        dists[static_cast<size_t>(i)] = {rev ? -d : d, i};
      }
      std::sort(dists.begin(), dists.end());
      g1.resize(static_cast<size_t>(n1));
      g2.resize(static_cast<size_t>(n2));
      for (int i = 0; i < n1; ++i) g1[static_cast<size_t>(i)] = dists[static_cast<size_t>(i)].second;
      for (int i = 0; i < n2; ++i) g2[static_cast<size_t>(i)] = dists[static_cast<size_t>(n1 + i)].second;
      kde2d_bg_corrected(p1_p, p2_p, g1, gx, gy, bw_x, bw_y, bg_dens, za);
      kde2d_bg_corrected(p1_p, p2_p, g2, gx, gy, bw_x, bw_y, bg_dens, zb);
      auto ov = overlap_di(za, zb);
      d_12[static_cast<size_t>(rep)] = ov.first;
      i_12[static_cast<size_t>(rep)] = ov.second;
      ret_n1[static_cast<size_t>(rep)] = n1;
      ret_n2[static_cast<size_t>(rep)] = n2;
      acc_v[static_cast<size_t>(rep)] = 1;

    } else {
      // ribbon (type_code == 2, 4 contrasts with occ_ribbon) OR two_flank_gap (type_code == 3)
      // place strip at ENMTools sample-size rank boundary n1 + floor(n_rib/2)
      // (or n1 for two_flank_gap) with unbiased random direction reversal recorded in side_flip_v!
      const int n_pool = (type_code == 2) ? N_tot : (n1 + n2);
      const int min_g = std::max(2, min_group_n);
      bool ok = false;
      std::vector<double> u_proj(static_cast<size_t>(n_pool));
      std::vector<double> u_ord(static_cast<size_t>(n_pool));
      int used_flip = 0;
      for (int att = 0; att < max_attempts; ++att) {
        const double theta = kPi * rng.next_u01();
        const double ct = std::cos(theta), st = std::sin(theta);
        const bool rev = (rng.next_u64() & 1ULL) != 0ULL;
        double umin = std::numeric_limits<double>::infinity(), umax = -umin;
        for (int i = 0; i < n_pool; ++i) {
          double u = (gx_p[i] * lon_sc) * ct + gy_p[i] * st;
          if (rev) u = -u;
          u_proj[static_cast<size_t>(i)] = u;
          u_ord[static_cast<size_t>(i)] = u;
          if (u < umin) umin = u;
          if (u > umax) umax = u;
        }
        const double span = umax - umin;
        if (span <= 1e-12) continue;
        std::sort(u_ord.begin(), u_ord.end());
        const int rk_raw = (type_code == 2) ? (n1 + (n_rib / 2)) : n1;
        const int rk = std::max(1, std::min(n_pool - 1, rk_raw));
        const double u0 = 0.5 * (u_ord[static_cast<size_t>(rk - 1)] + u_ord[static_cast<size_t>(rk)]);
        const double half_w = 0.5 * (width_is_frac ? (ribbon_width * span) : ribbon_width);
        g1.clear(); g2.clear(); gr.clear();
        for (int i = 0; i < n_pool; ++i) {
          const double d = u_proj[static_cast<size_t>(i)] - u0;
          if (std::fabs(d) <= half_w) gr.push_back(i);
          else if (d < 0.0) g1.push_back(i);
          else g2.push_back(i);
        }
        if (static_cast<int>(g1.size()) >= min_g && static_cast<int>(g2.size()) >= min_g &&
            (type_code == 3 || static_cast<int>(gr.size()) >= min_g)) {
          used_flip = rev ? 1 : 0;
          ok = true;
          break;
        }
      }
      if (ok) {
        side_flip_v[static_cast<size_t>(rep)] = used_flip;
        kde2d_bg_corrected(p1_p, p2_p, g1, gx, gy, bw_x, bw_y, bg_dens, za);
        kde2d_bg_corrected(p1_p, p2_p, g2, gx, gy, bw_x, bw_y, bg_dens, zb);
        auto ov12 = overlap_di(za, zb);
        d_12[static_cast<size_t>(rep)] = ov12.first;
        i_12[static_cast<size_t>(rep)] = ov12.second;
        if (type_code == 2) {
          kde2d_bg_corrected(p1_p, p2_p, gr, gx, gy, bw_x, bw_y, bg_dens, zc);
          gout.reserve(g1.size() + g2.size());
          gout.insert(gout.end(), g1.begin(), g1.end());
          gout.insert(gout.end(), g2.begin(), g2.end());
          kde2d_bg_corrected(p1_p, p2_p, gout, gx, gy, bw_x, bw_y, bg_dens, zd);
          auto ov1r = overlap_di(za, zc);
          auto ov2r = overlap_di(zb, zc);
          auto ovor = overlap_di(zd, zc);
          d_1r[static_cast<size_t>(rep)] = ov1r.first; i_1r[static_cast<size_t>(rep)] = ov1r.second;
          d_2r[static_cast<size_t>(rep)] = ov2r.first; i_2r[static_cast<size_t>(rep)] = ov2r.second;
          d_or[static_cast<size_t>(rep)] = ovor.first; i_or[static_cast<size_t>(rep)] = ovor.second;
        }
        ret_n1[static_cast<size_t>(rep)] = static_cast<int>(g1.size());
        ret_n2[static_cast<size_t>(rep)] = static_cast<int>(g2.size());
        ret_nr[static_cast<size_t>(rep)] = static_cast<int>(gr.size());
        acc_v[static_cast<size_t>(rep)] = 1;
      }
    }
    } catch (...) {
      failed_rb.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical
#endif
      if (!eptr_rb) eptr_rb = std::current_exception();
    }
  }
  if (eptr_rb) std::rethrow_exception(eptr_rb);

  return List::create(
    Named("obs_12") = NumericVector::create(Named("D") = obs_12.first, Named("I") = obs_12.second),
    Named("obs_1r") = NumericVector::create(Named("D") = obs_1r.first, Named("I") = obs_1r.second),
    Named("obs_2r") = NumericVector::create(Named("D") = obs_2r.first, Named("I") = obs_2r.second),
    Named("obs_or") = NumericVector::create(Named("D") = obs_or.first, Named("I") = obs_or.second),
    Named("D_12") = wrap(d_12), Named("I_12") = wrap(i_12),
    Named("D_1r") = wrap(d_1r), Named("I_1r") = wrap(i_1r),
    Named("D_2r") = wrap(d_2r), Named("I_2r") = wrap(i_2r),
    Named("D_or") = wrap(d_or), Named("I_or") = wrap(i_or),
    Named("ret_n1") = wrap(ret_n1), Named("ret_n2") = wrap(ret_n2),
    Named("ret_nr") = wrap(ret_nr), Named("accepted") = wrap(acc_v),
    Named("side_flip") = wrap(side_flip_v)
  );
}

// =============================================================================
// 2. Robust h-Subset MVE / Deterministic FAST-MCD / Cov Ellipsoid Estimator
//    method_code: 0=mve (TRUE h-subset search!), 1=mcd (FAST-MCD C-steps), 2=cov
//    (immune to outlier masking on (0,1,2,9,20)!)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List ellipsoid_fit_cpp(const NumericMatrix& X,
                       int method_code,
                       int h_size,
                       double q_chi2,
                       double mcd_c_alpha,
                       int n_subsets,
                       int seed) {
  const int n = X.nrow();
  const int d = X.ncol();
  if (method_code < 0 || method_code > 2) stop("Invalid `method_code` (%d); expected 0 (mve), 1 (mcd), or 2 (cov).", method_code);
  if (d < 1) stop("Ellipsoid requires at least 1 environmental axis.");
  if (n < d + 1) stop("At least d + 1 observations are required to fit a %dD ellipsoid.", d);
  if (!std::isfinite(q_chi2) || q_chi2 <= 0.0) stop("`q_chi2` must be finite and strictly positive.");
  if (!std::isfinite(mcd_c_alpha) || mcd_c_alpha <= 0.0) stop("`mcd_c_alpha` must be finite and strictly positive.");
  const int h = std::max(d + 1, std::min(n, h_size));
  if (method_code == 0 && d >= 2 && h == n) {
    stop("Full-coverage MVE (`h == n`) in d >= 2 is unsupported (minimum-volume enclosing ellipsoid differs from sample covariance); supply `h_prop < 1` or `method = 'cov'`.",
         d);
  }

  // Copy to row-major for cache-friendly row ops (widened size_t indices)
  std::vector<double> X_rm(static_cast<size_t>(n) * static_cast<size_t>(d));
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < d; ++j) X_rm[static_cast<size_t>(i) * static_cast<size_t>(d) + static_cast<size_t>(j)] = X(i, j);
  }

  std::vector<double> best_mu(static_cast<size_t>(d), 0.0);
  std::vector<double> best_cov(static_cast<size_t>(d) * static_cast<size_t>(d), 0.0);
  std::vector<int> best_subset;

  if (method_code == 2 || (method_code == 1 && h == n)) {
    // Full empirical covariance (exact for method='cov' and full-sample MCD h==n)
    best_subset.resize(static_cast<size_t>(n));
    std::iota(best_subset.begin(), best_subset.end(), 0);
    subset_mean_cov(X_rm, d, best_subset, best_mu, best_cov);
    std::vector<double> L;
    if (!chol_lower_d(best_cov, L, d)) {
      stop("Ellipsoid covariance matrix is rank-deficient or collinear (cannot invert).");
    }
  } else if (d == 1) {
    // Exact O(n log n) globally optimal 1D h-subset for both MVE (including h == n!) and MCD
    std::vector<std::pair<double, int>> ord(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) ord[static_cast<size_t>(i)] = {X_rm[static_cast<size_t>(i)], i};
    std::sort(ord.begin(), ord.end());
    double best_score = std::numeric_limits<double>::infinity();
    int best_start = 0;
    for (int s = 0; s + h <= n; ++s) {
      double sc = 0.0;
      if (method_code == 0) {
        // MVE: minimum interval length [x_(s), x_(s+h-1)]
        sc = ord[static_cast<size_t>(s + h - 1)].first - ord[static_cast<size_t>(s)].first;
      } else {
        // MCD: minimum sample variance over contiguous h-window
        double mu = 0.0;
        for (int k = 0; k < h; ++k) mu += ord[static_cast<size_t>(s + k)].first;
        mu /= static_cast<double>(h);
        for (int k = 0; k < h; ++k) {
          double df = ord[static_cast<size_t>(s + k)].first - mu;
          sc += df * df;
        }
      }
      if (sc > 1e-18 && sc < best_score) {
        best_score = sc;
        best_start = s;
      }
    }
    if (!std::isfinite(best_score)) {
      stop("Retained 1D h-subset has zero variance (degenerate/collinear points).");
    }
    best_subset.resize(static_cast<size_t>(h));
    for (int k = 0; k < h; ++k) best_subset[static_cast<size_t>(k)] = ord[static_cast<size_t>(best_start + k)].second;
    if (method_code == 0) {
      // Exact MVE 1D interval [lo, hi] scaled so q_chi2 contour matches exact MVE span!
      const double lo = ord[static_cast<size_t>(best_start)].first;
      const double hi = ord[static_cast<size_t>(best_start + h - 1)].first;
      const double half_w = 0.5 * (hi - lo);
      best_mu[0] = 0.5 * (lo + hi);
      best_cov[0] = (half_w * half_w) / std::max(1e-12, q_chi2);
    } else {
      subset_mean_cov(X_rm, 1, best_subset, best_mu, best_cov);
      best_cov[0] *= mcd_c_alpha;
    }
  } else {
    // d >= 2: True elemental (d+1)-subset search for MVE and deterministic FAST-MCD C-steps
    Xoshiro256 rng(mix_tuple_seed(static_cast<uint64_t>(seed), 0xE11FULL, static_cast<uint64_t>(n), static_cast<uint64_t>(d)));
    const int p1 = d + 1;
    std::vector<int> perm(static_cast<size_t>(n));
    std::iota(perm.begin(), perm.end(), 0);
    std::vector<int> elem(static_cast<size_t>(p1));
    std::vector<double> mu_c, cov_c, L_c, y_tmp(static_cast<size_t>(d));
    std::vector<std::pair<double, int>> md(static_cast<size_t>(n));

    double best_obj = std::numeric_limits<double>::infinity();
    bool found = false;

    auto eval_mve_candidate = [&](const std::vector<double>& mu_cand, const std::vector<double>& cov_cand,
                                  const std::vector<double>& L_cand) {
      const double ld = log_det_from_chol(L_cand, d);
      for (int i = 0; i < n; ++i) {
        const double d2 = mahal_sq_from_chol(X_rm.data() + static_cast<size_t>(i) * static_cast<size_t>(d), mu_cand, L_cand, d, y_tmp);
        md[static_cast<size_t>(i)] = {d2, i};
      }
      std::nth_element(md.begin(), md.begin() + (h - 1), md.end());
      const double mh2 = md[static_cast<size_t>(h - 1)].first;
      if (!std::isfinite(mh2) || mh2 <= 1e-18) return;
      const double obj = 0.5 * ld + 0.5 * static_cast<double>(d) * std::log(mh2);
      if (obj < best_obj) {
        // Verify winning h-subset is full rank
        std::vector<int> h_sub(static_cast<size_t>(h));
        for (int k = 0; k < h; ++k) h_sub[static_cast<size_t>(k)] = md[static_cast<size_t>(k)].second;
        std::vector<double> mu_h, cov_h, L_h;
        subset_mean_cov(X_rm, d, h_sub, mu_h, cov_h);
        if (!chol_lower_d(cov_h, L_h, d)) return;
        best_obj = obj;
        best_mu = mu_cand;
        const double sc = mh2 / std::max(1e-12, q_chi2);
        best_cov.resize(cov_cand.size());
        for (size_t k = 0; k < cov_cand.size(); ++k) best_cov[k] = cov_cand[k] * sc;
        best_subset = std::move(h_sub);
        found = true;
      }
    };

    const int n_trials = std::max(50, n_subsets);
    for (int t = 0; t < n_trials; ++t) {
      // Partial Fisher-Yates for elemental (d+1)-subset
      for (int k = 0; k < p1; ++k) {
        int r = k + static_cast<int>(rng.next_below(static_cast<uint64_t>(n - k)));
        std::swap(perm[static_cast<size_t>(k)], perm[static_cast<size_t>(r)]);
        elem[static_cast<size_t>(k)] = perm[static_cast<size_t>(k)];
      }
      subset_mean_cov(X_rm, d, elem, mu_c, cov_c);
      if (!chol_lower_d(cov_c, L_c, d)) continue;

      if (method_code == 0) {
        // MVE direct elemental evaluation + 2 C-step tightened evaluations
        eval_mve_candidate(mu_c, cov_c, L_c);
        std::vector<int> h_sub(static_cast<size_t>(h));
        for (int cstep = 0; cstep < 3; ++cstep) {
          for (int i = 0; i < n; ++i) {
            md[static_cast<size_t>(i)] = {
              mahal_sq_from_chol(X_rm.data() + static_cast<size_t>(i) * static_cast<size_t>(d), mu_c, L_c, d, y_tmp), i
            };
          }
          std::nth_element(md.begin(), md.begin() + (h - 1), md.end());
          for (int k = 0; k < h; ++k) h_sub[static_cast<size_t>(k)] = md[static_cast<size_t>(k)].second;
          subset_mean_cov(X_rm, d, h_sub, mu_c, cov_c);
          if (!chol_lower_d(cov_c, L_c, d)) break;
          eval_mve_candidate(mu_c, cov_c, L_c);
        }
      } else {
        // FAST-MCD deterministic C-steps until determinant convergence
        double prev_ld = std::numeric_limits<double>::infinity();
        std::vector<int> h_sub(static_cast<size_t>(h));
        bool valid_chain = true;
        for (int cstep = 0; cstep < 30; ++cstep) {
          for (int i = 0; i < n; ++i) {
            md[static_cast<size_t>(i)] = {
              mahal_sq_from_chol(X_rm.data() + static_cast<size_t>(i) * static_cast<size_t>(d), mu_c, L_c, d, y_tmp), i
            };
          }
          std::nth_element(md.begin(), md.begin() + (h - 1), md.end());
          for (int k = 0; k < h; ++k) h_sub[static_cast<size_t>(k)] = md[static_cast<size_t>(k)].second;
          subset_mean_cov(X_rm, d, h_sub, mu_c, cov_c);
          if (!chol_lower_d(cov_c, L_c, d)) { valid_chain = false; break; }
          const double cur_ld = log_det_from_chol(L_c, d);
          if (std::fabs(prev_ld - cur_ld) <= 1e-12) break;
          prev_ld = cur_ld;
        }
        if (valid_chain) {
          const double cur_ld = log_det_from_chol(L_c, d);
          if (cur_ld < best_obj) {
            best_obj = cur_ld;
            best_mu = mu_c;
            best_cov = cov_c;
            for (double& v : best_cov) v *= mcd_c_alpha;
            best_subset = std::move(h_sub);
            found = true;
          }
        }
      }
    }
    if (!found) {
      stop("Could not find a full-rank h-subset ellipsoid (data are rank-deficient or collinear).");
    }
  }

  // Final Cholesky + analytical log-volume of {x : (x - mu)^T Sigma^{-1} (x - mu) <= q_chi2}
  std::vector<double> L_fin;
  if (!chol_lower_d(best_cov, L_fin, d)) {
    stop("Fitted ellipsoid covariance is rank-deficient.");
  }
  const double half_d = 0.5 * static_cast<double>(d);
  const double log_vol = half_d * std::log(kPi) - std::lgamma(half_d + 1.0) +
                         half_d * std::log(std::max(1e-18, q_chi2)) + 0.5 * log_det_from_chol(L_fin, d);

  NumericMatrix cov_out(d, d);
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j < d; ++j) cov_out(i, j) = best_cov[static_cast<size_t>(i) * static_cast<size_t>(d) + static_cast<size_t>(j)];
  }
  IntegerVector sub_out(best_subset.size());
  for (size_t k = 0; k < best_subset.size(); ++k) sub_out[static_cast<R_xlen_t>(k)] = best_subset[k] + 1;

  return List::create(
    Named("center")   = wrap(best_mu),
    Named("cov")      = cov_out,
    Named("log_vol")  = log_vol,
    Named("volume")   = std::exp(log_vol),
    Named("h_subset") = sub_out
  );
}

// =============================================================================
// 3. Inside-Smaller-Ellipsoid Scrambled QMC Overlap (1T == NT)
//    100% hit rate inside smaller ellipsoid E_s even in d = 8+ dimensions!
// =============================================================================
// [[Rcpp::export(rng = false)]]
List ellipsoid_overlap_qmc_cpp(const NumericVector& mu1, const NumericMatrix& cov1,
                               const NumericVector& mu2, const NumericMatrix& cov2,
                               double q_chi2,
                               int n_qmc,
                               int r_scr,
                               int seed,
                               int n_threads) {
  const int d = mu1.size();
  if (d < 1 || d > 31) stop("Ellipsoid QMC supports 1 <= d <= 31 dimensions.");
  if (mu2.size() != d || cov1.nrow() != d || cov1.ncol() != d || cov2.nrow() != d || cov2.ncol() != d) {
    stop("`mu1`, `mu2`, `cov1`, and `cov2` dimensions must all match d = %d.", d);
  }
  if (!std::isfinite(q_chi2) || q_chi2 <= 0.0) stop("`q_chi2` must be finite and strictly positive.");
  if (n_qmc < 1 || r_scr < 1) stop("`n_qmc` and `r_scr` must be >= 1.");
  const int R = std::max(2, r_scr);
  const int64_t m_per_64 = std::max<int64_t>(64, (static_cast<int64_t>(n_qmc) + static_cast<int64_t>(R) - 1) / static_cast<int64_t>(R));
  if (m_per_64 > static_cast<int64_t>(std::numeric_limits<int>::max())) {
    stop("`n_qmc` per scramble exceeds maximum supported 32-bit sample count.");
  }
  const int m_per = static_cast<int>(m_per_64);
  const double n_qmc_tot_d = static_cast<double>(m_per_64) * static_cast<double>(R);

  std::vector<double> c1(static_cast<size_t>(d) * static_cast<size_t>(d)), c2(static_cast<size_t>(d) * static_cast<size_t>(d));
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j < d; ++j) {
      c1[static_cast<size_t>(i) * static_cast<size_t>(d) + static_cast<size_t>(j)] = cov1(i, j) * q_chi2;
      c2[static_cast<size_t>(i) * static_cast<size_t>(d) + static_cast<size_t>(j)] = cov2(i, j) * q_chi2;
    }
  }
  std::vector<double> L1, L2;
  if (!chol_lower_d(c1, L1, d) || !chol_lower_d(c2, L2, d)) {
    stop("Ellipsoid covariance matrix is rank-deficient.");
  }

  const double half_d = 0.5 * static_cast<double>(d);
  const double c_ball = half_d * std::log(kPi) - std::lgamma(half_d + 1.0);
  const double log_v1 = c_ball + 0.5 * log_det_from_chol(L1, d);
  const double log_v2 = c_ball + 0.5 * log_det_from_chol(L2, d);
  const double v1 = std::exp(log_v1);
  const double v2 = std::exp(log_v2);

  // Sample strictly inside the SMALLER ellipsoid E_s and test membership in E_o!
  const bool s_is_1 = (log_v1 <= log_v2);
  const std::vector<double>& Ls = s_is_1 ? L1 : L2;
  const std::vector<double>& Lo = s_is_1 ? L2 : L1;
  std::vector<double> mus(static_cast<size_t>(d)), muo(static_cast<size_t>(d));
  for (int i = 0; i < d; ++i) {
    mus[static_cast<size_t>(i)] = s_is_1 ? mu1[i] : mu2[i];
    muo[static_cast<size_t>(i)] = s_is_1 ? mu2[i] : mu1[i];
  }
  const double vs = s_is_1 ? v1 : v2;

  std::vector<double> p_reps(static_cast<size_t>(R), 0.0);
  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  if (R == 1) nt = 1;

  std::vector<std::vector<double>> shift_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(d + 1)));
  std::vector<std::vector<double>> g_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(d)));
  std::vector<std::vector<double>> x_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(d)));
  std::vector<std::vector<double>> y_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(d)));

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double>& shift = shift_pool[static_cast<size_t>(tid)];
    std::vector<double>& g     = g_pool[static_cast<size_t>(tid)];
    std::vector<double>& x     = x_pool[static_cast<size_t>(tid)];
    std::vector<double>& y     = y_pool[static_cast<size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int r = 0; r < R; ++r) {
      Xoshiro256 rng(mix_tuple_seed(static_cast<uint64_t>(seed), 0xE110ULL,
                                    static_cast<uint64_t>(r + 1), static_cast<uint64_t>(d)));
      for (int k = 0; k <= d; ++k) shift[static_cast<size_t>(k)] = rng.next_u01();
      int64_t hits = 0;
      for (int i = 1; i <= m_per; ++i) {
        double u0 = radical_inverse(static_cast<uint64_t>(i), kPrimes[0]) + shift[0];
        if (u0 >= 1.0) u0 -= 1.0;
        const double rad = std::pow(std::max(1e-15, u0), 1.0 / static_cast<double>(d));

        double g2 = 0.0;
        for (int k = 0; k < d; ++k) {
          double uk = radical_inverse(static_cast<uint64_t>(i), kPrimes[k + 1]) + shift[static_cast<size_t>(k + 1)];
          if (uk >= 1.0) uk -= 1.0;
          const double gk = inv_norm_cdf(uk);
          g[static_cast<size_t>(k)] = gk;
          g2 += gk * gk;
        }
        const double inv_gn = (g2 > 1e-24) ? (rad / std::sqrt(g2)) : 0.0;
        for (int k = 0; k < d; ++k) g[static_cast<size_t>(k)] *= inv_gn;

        // x = mu_s + L_s * u
        for (int row = 0; row < d; ++row) {
          double s = mus[static_cast<size_t>(row)];
          for (int col = 0; col <= row; ++col) {
            s += Ls[static_cast<size_t>(row * d + col)] * g[static_cast<size_t>(col)];
          }
          x[static_cast<size_t>(row)] = s;
        }
        // Check membership in E_o: ||L_o^{-1} (x - mu_o)||^2 <= 1.0
        const double d2 = mahal_sq_from_chol(x.data(), muo, Lo, d, y);
        if (d2 <= 1.0 + 1e-12) ++hits;
      }
      p_reps[static_cast<size_t>(r)] = static_cast<double>(hits) / static_cast<double>(m_per);
    }
  }

  // Aggregate scrambled QMC replicates + exact integration SE
  double p_mean = 0.0;
  for (int r = 0; r < R; ++r) p_mean += p_reps[static_cast<size_t>(r)];
  p_mean /= static_cast<double>(R);

  std::vector<double> jac_reps(static_cast<size_t>(R));
  double jac_mean = 0.0;
  for (int r = 0; r < R; ++r) {
    const double vi = p_reps[static_cast<size_t>(r)] * vs;
    const double vu = v1 + v2 - vi;
    jac_reps[static_cast<size_t>(r)] = (vu > 0.0) ? (vi / vu) : 0.0;
    jac_mean += jac_reps[static_cast<size_t>(r)];
  }
  jac_mean /= static_cast<double>(R);
  double var_j = 0.0, var_p = 0.0;
  for (int r = 0; r < R; ++r) {
    double dj = jac_reps[static_cast<size_t>(r)] - jac_mean;
    double dp = p_reps[static_cast<size_t>(r)] - p_mean;
    var_j += dj * dj;
    var_p += dp * dp;
  }
  const double se_denom = static_cast<double>(R) * static_cast<double>(R - 1);
  const double se_jaccard = std::sqrt(var_j / se_denom);
  const double se_p = std::sqrt(var_p / se_denom);

  const double vol_int = p_mean * vs;
  const double vol_uni = v1 + v2 - vol_int;
  const double jaccard = (vol_uni > 0.0) ? (vol_int / vol_uni) : 0.0;
  const double sorensen = ((v1 + v2) > 0.0) ? (2.0 * vol_int / (v1 + v2)) : 0.0;

  return List::create(
    Named("vol1")              = v1,
    Named("vol2")              = v2,
    Named("vol_intersect")     = vol_int,
    Named("jaccard")           = jaccard,
    Named("sorensen")          = sorensen,
    Named("contain_1_in_2")    = (v1 > 0.0) ? (vol_int / v1) : 0.0,
    Named("contain_2_in_1")    = (v2 > 0.0) ? (vol_int / v2) : 0.0,
    Named("integration_se")    = se_jaccard,
    Named("contain_se")        = se_p,
    Named("smaller_ellipsoid") = s_is_1 ? 1L : 2L,
    Named("n_qmc_total")       = n_qmc_tot_d,
    Named("r_scr_effective")   = R
  );
}
