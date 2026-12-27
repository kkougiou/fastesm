#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "null_rng_core.h"
#include "geo_chord_util.h"

using namespace Rcpp;
using namespace fesm_null;

namespace {

static double r_quantile_type7(std::vector<double> v, double prob) {
  const size_t n = v.size();
  if (n == 0) return NA_REAL;
  if (n == 1) return v[0];
  std::sort(v.begin(), v.end());
  const double h = (static_cast<double>(n) - 1.0) * prob;
  const size_t lo = static_cast<size_t>(std::floor(h));
  const size_t hi = static_cast<size_t>(std::ceil(h));
  const double frac = h - static_cast<double>(lo);
  return v[lo] + frac * (v[hi] - v[lo]);
}

struct Pt2D {
  double x;
  double y;
};

static double cross2d(const Pt2D& o, const Pt2D& a, const Pt2D& b) noexcept {
  return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

}  // namespace

// =============================================================================
// 1. dismo::geoDist() Exact Formula: 1 / max(1, d_min / scale)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List geo_dist_predict_cpp(const NumericVector& tr_x,
                          const NumericVector& tr_y,
                          const NumericVector& q_x,
                          const NumericVector& q_y,
                          double scale,
                          bool is_lonlat,
                          double earth_radius_m,
                          int n_threads) {
  const int n_tr = tr_x.size();
  const int n_q = q_x.size();
  if (tr_y.size() != n_tr) stop("`tr_x` and `tr_y` must have equal length.");
  if (q_y.size() != n_q) stop("`q_x` and `q_y` must have equal length.");
  if (n_tr < 1) stop("At least 1 training presence is required for geo_dist.");
  if (!std::isfinite(earth_radius_m) || earth_radius_m <= 0.0) stop("`earth_radius_m` must be finite and positive.");
  const double* tx = REAL(tr_x);
  const double* ty = REAL(tr_y);
  const double* qx = REAL(q_x);
  const double* qy = REAL(q_y);
  const double sc = (scale > 0.0) ? scale : 1000.0;

  fesm_geo::GeoMinSearcher searcher;
  searcher.build(tx, ty, n_tr, is_lonlat);

  std::vector<double> pred(static_cast<size_t>(n_q), NA_REAL);
  std::vector<double> dmin(static_cast<size_t>(n_q), NA_REAL);

  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  if (n_q < 256) nt = 1;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
  for (int i = 0; i < n_q; ++i) {
    if (!std::isfinite(qx[i]) || !std::isfinite(qy[i])) continue;
    const double best = searcher.min_dist(qx[i], qy[i], earth_radius_m);
    dmin[static_cast<size_t>(i)] = best;
    const double ratio = best / sc;
    pred[static_cast<size_t>(i)] = 1.0 / std::max(1.0, ratio);
  }

  return List::create(Named("pred") = wrap(pred), Named("min_dist") = wrap(dmin));
}

// =============================================================================
// 2. dismo::geoIDW() Exact Semantics: Shepard IDW over pres (1) + abs (0),
//    max_nbrs = 7 default, presence-precedence duplicate resolution
// =============================================================================
// [[Rcpp::export(rng = false)]]
NumericVector geo_idw_predict_cpp(const NumericVector& tr_x,
                                  const NumericVector& tr_y,
                                  const IntegerVector& tr_y_bin,
                                  const NumericVector& q_x,
                                  const NumericVector& q_y,
                                  double idp,
                                  int max_nbrs,
                                  bool is_lonlat,
                                  double earth_radius_m,
                                  int n_threads) {
  const int n_tr_raw = tr_x.size();
  const int n_q = q_x.size();
  if (tr_y.size() != n_tr_raw || tr_y_bin.size() != n_tr_raw) {
    stop("`tr_x`, `tr_y`, and `tr_y_bin` must have equal length.");
  }
  if (q_y.size() != n_q) stop("`q_x` and `q_y` must have equal length.");
  if (n_tr_raw < 1) stop("At least 1 training point is required for geo_idw.");
  if (!std::isfinite(idp) || idp <= 0.0) stop("`idp` must be finite and positive.");
  if (!std::isfinite(earth_radius_m) || earth_radius_m <= 0.0) stop("`earth_radius_m` must be finite and positive.");

  // Presence-precedence deduplication of identical training coordinates (dismo::geoIDW parity)
  struct TrPt { double x; double y; int lbl; int orig; };
  std::vector<TrPt> pts;
  pts.reserve(static_cast<size_t>(n_tr_raw));
  for (int i = 0; i < n_tr_raw; ++i) {
    if (!std::isfinite(tr_x[i]) || !std::isfinite(tr_y[i])) continue;
    pts.push_back({tr_x[i], tr_y[i], (tr_y_bin[i] != 0) ? 1 : 0, i});
  }
  std::sort(pts.begin(), pts.end(), [](const TrPt& a, const TrPt& b) {
    if (a.x != b.x) return a.x < b.x;
    if (a.y != b.y) return a.y < b.y;
    return a.lbl > b.lbl;  // presence (1) takes strict precedence over absence (0)!
  });
  std::vector<TrPt> tr;
  tr.reserve(pts.size());
  for (const auto& pt : pts) {
    if (tr.empty() || std::fabs(pt.x - tr.back().x) > 1e-12 || std::fabs(pt.y - tr.back().y) > 1e-12) {
      tr.push_back(pt);
    }
  }
  const int n_tr = static_cast<int>(tr.size());
  const int k_use = (max_nbrs > 0 && max_nbrs < n_tr) ? max_nbrs : n_tr;

  const double* qx = REAL(q_x);
  const double* qy = REAL(q_y);
  std::vector<double> pred(static_cast<size_t>(n_q), NA_REAL);

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  if (n_q < 256) nt = 1;

  std::vector<std::vector<std::pair<double, int>>> nbrs_pool(
    static_cast<size_t>(nt), std::vector<std::pair<double, int>>(static_cast<size_t>(n_tr)));

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<std::pair<double, int>>& nbrs = nbrs_pool[static_cast<size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n_q; ++i) {
      if (!std::isfinite(qx[i]) || !std::isfinite(qy[i])) continue;
      bool exact_hit = false;
      int exact_lbl = 0;
      for (int j = 0; j < n_tr; ++j) {
        const double d = pair_dist_m(qx[i], qy[i], tr[static_cast<size_t>(j)].x, tr[static_cast<size_t>(j)].y,
                                     is_lonlat, earth_radius_m);
        if (d <= 1e-12) {
          exact_hit = true;
          exact_lbl = tr[static_cast<size_t>(j)].lbl;
          break;
        }
        nbrs[static_cast<size_t>(j)] = {d, j};
      }
      if (exact_hit) {
        pred[static_cast<size_t>(i)] = static_cast<double>(exact_lbl);
        continue;
      }
      if (k_use < n_tr) {
        std::nth_element(nbrs.begin(), nbrs.begin() + k_use, nbrs.end(),
                         [](const auto& a, const auto& b) {
                           if (a.first != b.first) return a.first < b.first;
                           return a.second < b.second;
                         });
      }
      double num = 0.0, den = 0.0;
      for (int t = 0; t < k_use; ++t) {
        const double d = nbrs[static_cast<size_t>(t)].first;
        const int j = nbrs[static_cast<size_t>(t)].second;
        const double w = std::pow(d, -idp);
        num += w * static_cast<double>(tr[static_cast<size_t>(j)].lbl);
        den += w;
      }
      pred[static_cast<size_t>(i)] = (den > 0.0) ? (num / den) : NA_REAL;
    }
  }
  return wrap(pred);
}

// =============================================================================
// 3. Default Circle Radius + Circles Geographic Baseline Predictor
//    Formula: half the median of within-row 10% pairwise distance quantiles
//    including the zero diagonal.
// =============================================================================
// [[Rcpp::export(rng = false)]]
double geo_circles_radius_cpp(const NumericVector& tr_x,
                              const NumericVector& tr_y,
                              bool is_lonlat,
                              double earth_radius_m) {
  if (tr_y.size() != tr_x.size()) stop("`tr_x` and `tr_y` must have equal length.");
  if (!std::isfinite(earth_radius_m) || earth_radius_m <= 0.0) stop("`earth_radius_m` must be finite and positive.");
  std::vector<Pt2D> pts;
  pts.reserve(static_cast<size_t>(tr_x.size()));
  for (int i = 0; i < tr_x.size(); ++i) {
    if (std::isfinite(tr_x[i]) && std::isfinite(tr_y[i])) pts.push_back({tr_x[i], tr_y[i]});
  }
  std::sort(pts.begin(), pts.end(), [](const Pt2D& a, const Pt2D& b) {
    if (a.x != b.x) return a.x < b.x;
    return a.y < b.y;
  });
  std::vector<Pt2D> uniq;
  for (const auto& pt : pts) {
    if (uniq.empty() || std::fabs(pt.x - uniq.back().x) > 1e-12 || std::fabs(pt.y - uniq.back().y) > 1e-12) {
      uniq.push_back(pt);
    }
  }
  const size_t m = uniq.size();
  if (m < 2) return NA_REAL;

  std::vector<double> q10(m, 0.0);
  std::vector<double> row(m, 0.0);
  for (size_t i = 0; i < m; ++i) {
    for (size_t j = 0; j < m; ++j) {
      row[j] = (i == j) ? 0.0 : pair_dist_m(uniq[i].x, uniq[i].y, uniq[j].x, uniq[j].y, is_lonlat, earth_radius_m);
    }
    q10[i] = r_quantile_type7(row, 0.1);
  }
  return 0.5 * r_quantile_type7(q10, 0.5);
}

// [[Rcpp::export(rng = false)]]
NumericVector geo_circles_predict_cpp(const NumericVector& tr_x,
                                      const NumericVector& tr_y,
                                      const NumericVector& q_x,
                                      const NumericVector& q_y,
                                      double radius_m,
                                      bool is_lonlat,
                                      double earth_radius_m,
                                      int n_threads) {
  const int n_tr = tr_x.size();
  const int n_q = q_x.size();
  if (tr_y.size() != n_tr) stop("`tr_x` and `tr_y` must have equal length.");
  if (q_y.size() != n_q) stop("`q_x` and `q_y` must have equal length.");
  if (!std::isfinite(radius_m) || radius_m <= 0.0) stop("`radius_m` must be finite and positive.");
  if (!std::isfinite(earth_radius_m) || earth_radius_m <= 0.0) stop("`earth_radius_m` must be finite and positive.");
  const double* tx = REAL(tr_x);
  const double* ty = REAL(tr_y);
  const double* qx = REAL(q_x);
  const double* qy = REAL(q_y);
  fesm_geo::GeoMinSearcher searcher;
  searcher.build(tx, ty, n_tr, is_lonlat);
  const double lim = radius_m + 1e-9;
  std::vector<double> pred(static_cast<size_t>(n_q), NA_REAL);

  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  if (n_q < 256) nt = 1;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
  for (int i = 0; i < n_q; ++i) {
    if (!std::isfinite(qx[i]) || !std::isfinite(qy[i])) continue;
    pred[static_cast<size_t>(i)] = searcher.within_radius(qx[i], qy[i], lim, earth_radius_m) ? 1.0 : 0.0;
  }
  return wrap(pred);
}

// =============================================================================
// 4. Planar Convex Hull Predictor (Andrew's Monotone Chain, Inclusive Boundary)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List geo_convhull_predict_cpp(const NumericVector& tr_x,
                              const NumericVector& tr_y,
                              const NumericVector& q_x,
                              const NumericVector& q_y,
                              int n_threads) {
  if (tr_y.size() != tr_x.size()) stop("`tr_x` and `tr_y` must have equal length.");
  if (q_y.size() != q_x.size()) stop("`q_x` and `q_y` must have equal length.");
  std::vector<Pt2D> pts;
  pts.reserve(static_cast<size_t>(tr_x.size()));
  for (int i = 0; i < tr_x.size(); ++i) {
    if (std::isfinite(tr_x[i]) && std::isfinite(tr_y[i])) pts.push_back({tr_x[i], tr_y[i]});
  }
  std::sort(pts.begin(), pts.end(), [](const Pt2D& a, const Pt2D& b) {
    if (a.x != b.x) return a.x < b.x;
    return a.y < b.y;
  });
  std::vector<Pt2D> u;
  for (const auto& pt : pts) {
    if (u.empty() || std::fabs(pt.x - u.back().x) > 1e-12 || std::fabs(pt.y - u.back().y) > 1e-12) u.push_back(pt);
  }
  const int n_q = q_x.size();
  std::vector<double> pred(static_cast<size_t>(n_q), 0.0);
  if (u.size() < 3) {
    return List::create(Named("pred") = wrap(pred), Named("degenerate") = true, Named("n_vertices") = static_cast<int>(u.size()));
  }

  std::vector<Pt2D> hull(2 * u.size());
  size_t k = 0;
  for (size_t i = 0; i < u.size(); ++i) {
    while (k >= 2 && cross2d(hull[k - 2], hull[k - 1], u[i]) <= 0.0) --k;
    hull[k++] = u[i];
  }
  for (size_t i = u.size() - 1, t = k + 1; i > 0; --i) {
    while (k >= t && cross2d(hull[k - 2], hull[k - 1], u[i - 1]) <= 0.0) --k;
    hull[k++] = u[i - 1];
  }
  hull.resize(k - 1);
  if (hull.size() < 3) {
    return List::create(Named("pred") = wrap(pred), Named("degenerate") = true, Named("n_vertices") = static_cast<int>(hull.size()));
  }

  // Scale-aware tolerance
  double minx = hull[0].x, maxx = hull[0].x, miny = hull[0].y, maxy = hull[0].y;
  for (const auto& h : hull) {
    minx = std::min(minx, h.x); maxx = std::max(maxx, h.x);
    miny = std::min(miny, h.y); maxy = std::max(maxy, h.y);
  }
  const double span2 = std::max(1.0, (maxx - minx) * (maxx - minx) + (maxy - miny) * (maxy - miny));
  const double eps = 1e-11 * span2;

  const double* qx = REAL(q_x);
  const double* qy = REAL(q_y);
  const size_t nh = hull.size();

  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  if (n_q < 256) nt = 1;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
  for (int i = 0; i < n_q; ++i) {
    if (!std::isfinite(qx[i]) || !std::isfinite(qy[i])) {
      pred[static_cast<size_t>(i)] = NA_REAL;
      continue;
    }
    Pt2D q{qx[i], qy[i]};
    bool inside = true;
    for (size_t e = 0; e < nh; ++e) {
      const Pt2D& a = hull[e];
      const Pt2D& b = hull[(e + 1) % nh];
      if (cross2d(a, b, q) < -eps) {
        inside = false;
        break;
      }
    }
    pred[static_cast<size_t>(i)] = inside ? 1.0 : 0.0;
  }

  return List::create(Named("pred") = wrap(pred), Named("degenerate") = false, Named("n_vertices") = static_cast<int>(nh));
}

// =============================================================================
// 5. dismo::pwdSample() Exact Greedy Multi-Pass Pairwise Distance Sampling
//    (strict |s_j - f_i| < tr * f_i, NO silent SSB >= 1 skip!)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List pwd_sample_cpp(const NumericVector& fp_x, const NumericVector& fp_y,
                    const NumericVector& fa_x, const NumericVector& fa_y,
                    const NumericVector& rp_x, const NumericVector& rp_y,
                    const IntegerVector& order_1b,
                    double tr,
                    bool nearest,
                    int n_pairs,
                    bool is_lonlat,
                    double earth_radius_m,
                    int seed) {
  const int np = fp_x.size();
  const int na = fa_x.size();
  const int nr = rp_x.size();
  if (fp_y.size() != np) stop("`fp_x` and `fp_y` must have equal length.");
  if (fa_y.size() != na) stop("`fa_x` and `fa_y` must have equal length.");
  if (rp_y.size() != nr) stop("`rp_x` and `rp_y` must have equal length.");
  if (order_1b.size() != np) stop("`order_1b` length must match `test_pres` length.");
  if (np < 1 || na < 1 || nr < 1) stop("test_pres, test_abs, and train_pres must each have >= 1 point.");
  if (n_pairs < 1) stop("`n_pairs` must be >= 1.");
  if (!std::isfinite(tr) || tr <= 0.0) stop("`tr` must be finite and positive.");
  if (!std::isfinite(earth_radius_m) || earth_radius_m <= 0.0) stop("`earth_radius_m` must be finite and positive.");

  const double* fpx = REAL(fp_x); const double* fpy = REAL(fp_y);
  const double* fax = REAL(fa_x); const double* fay = REAL(fa_y);
  const double* rpx = REAL(rp_x); const double* rpy = REAL(rp_y);

  fesm_geo::GeoMinSearcher rp_search;
  rp_search.build(rpx, rpy, nr, is_lonlat);

  std::vector<double> df(static_cast<size_t>(np), 0.0);
  std::vector<double> da(static_cast<size_t>(na), 0.0);
  for (int i = 0; i < np; ++i) {
    df[static_cast<size_t>(i)] = (std::isfinite(fpx[i]) && std::isfinite(fpy[i]))
      ? rp_search.min_dist(fpx[i], fpy[i], earth_radius_m)
      : std::numeric_limits<double>::infinity();
  }
  for (int j = 0; j < na; ++j) {
    da[static_cast<size_t>(j)] = (std::isfinite(fax[j]) && std::isfinite(fay[j]))
      ? rp_search.min_dist(fax[j], fay[j], earth_radius_m)
      : std::numeric_limits<double>::infinity();
  }

  Xoshiro256 rng(mix_tuple_seed(static_cast<uint64_t>(seed), 0xD150ULL, static_cast<uint64_t>(np), static_cast<uint64_t>(na)));
  IntegerMatrix matched(np, n_pairs);
  std::fill(matched.begin(), matched.end(), NA_INTEGER);
  std::vector<uint8_t> used(static_cast<size_t>(na), 0);
  std::vector<int> cand;
  cand.reserve(static_cast<size_t>(na));

  for (int pass = 0; pass < n_pairs; ++pass) {
    for (int oi = 0; oi < np; ++oi) {
      const int i = order_1b[oi] - 1;
      if (i < 0 || i >= np) continue;
      const double fi = df[static_cast<size_t>(i)];
      const double tol = tr * fi;
      if (nearest) {
        int best_j = -1;
        double best_diff = std::numeric_limits<double>::infinity();
        for (int j = 0; j < na; ++j) {
          if (used[static_cast<size_t>(j)]) continue;
          const double diff = std::fabs(da[static_cast<size_t>(j)] - fi);
          if (diff < tol) {
            if (diff < best_diff - 1e-12 || (std::fabs(diff - best_diff) <= 1e-12 && (best_j < 0 || j < best_j))) {
              best_diff = diff;
              best_j = j;
            }
          }
        }
        if (best_j >= 0) {
          used[static_cast<size_t>(best_j)] = 1;
          matched(i, pass) = best_j + 1;
        }
      } else {
        cand.clear();
        for (int j = 0; j < na; ++j) {
          if (used[static_cast<size_t>(j)]) continue;
          if (std::fabs(da[static_cast<size_t>(j)] - fi) < tol) cand.push_back(j);
        }
        if (!cand.empty()) {
          const int pick = cand[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(cand.size())))];
          used[static_cast<size_t>(pick)] = 1;
          matched(i, pass) = pick + 1;
        }
      }
    }
  }

  return List::create(
    Named("matched") = matched,
    Named("dp")      = wrap(df),
    Named("da")      = wrap(da)
  );
}
