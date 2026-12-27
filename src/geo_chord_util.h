#ifndef FASTESM_GEO_CHORD_UTIL_H
#define FASTESM_GEO_CHORD_UTIL_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "null_rng_util.h"

namespace fesm_geo {

// Strictly 0.0-ULP order-free minimum-distance and radius-hit searcher.
// Preserves src/null_rng_util.h byte-parity (Seam 6a) and never alters IDW order (CL-07).
struct GeoMinSearcher {
  bool is_lonlat = false;
  int n_tr = 0;
  std::vector<double> tx, ty;
  std::vector<uint8_t> is_fin;
  std::vector<double> cos_lat;
  std::vector<double> ux, uy, uz;

  void build(const double* x, const double* y, int n, bool lonlat) {
    is_lonlat = lonlat;
    n_tr = n;
    tx.assign(x, x + n);
    ty.assign(y, y + n);
    is_fin.assign(static_cast<std::size_t>(n), 0u);
    if (is_lonlat) {
      cos_lat.resize(static_cast<std::size_t>(n), 0.0);
      ux.resize(static_cast<std::size_t>(n), 0.0);
      uy.resize(static_cast<std::size_t>(n), 0.0);
      uz.resize(static_cast<std::size_t>(n), 0.0);
    }
    for (int j = 0; j < n; ++j) {
      const std::size_t ju = static_cast<std::size_t>(j);
      if (std::isfinite(tx[ju]) && std::isfinite(ty[ju])) {
        is_fin[ju] = 1u;
        if (is_lonlat) {
          const double rlat = ty[ju] * fesm_null::kDegToRad;
          const double rlon = tx[ju] * fesm_null::kDegToRad;
          const double cl = std::cos(rlat);
          cos_lat[ju] = cl;
          ux[ju] = cl * std::cos(rlon);
          uy[ju] = cl * std::sin(rlon);
          uz[ju] = std::sin(rlat);
        }
      }
    }
  }

  inline double min_dist(double qx, double qy, double earth_radius_m) const noexcept {
    if (is_lonlat) {
      const double rlat1 = qy * fesm_null::kDegToRad;
      const double rlon1 = qx * fesm_null::kDegToRad;
      const double cos_q = std::cos(rlat1);
      const double uqx = cos_q * std::cos(rlon1);
      const double uqy = cos_q * std::sin(rlon1);
      const double uqz = std::sin(rlat1);

      double best_a = 2.0;
      double best_c2_hi = 5.0;
      for (int j = 0; j < n_tr; ++j) {
        const std::size_t ju = static_cast<std::size_t>(j);
        if (!is_fin[ju]) continue;
        const double dux = ux[ju] - uqx;
        const double duy = uy[ju] - uqy;
        const double duz = uz[ju] - uqz;
        const double c2 = dux * dux + duy * duy + duz * duz;
        if (c2 > best_c2_hi) continue;

        const double dlat = (ty[ju] - qy) * fesm_null::kDegToRad;
        const double dlon = (tx[ju] - qx) * fesm_null::kDegToRad;
        const double s1 = std::sin(0.5 * dlat);
        const double s2 = std::sin(0.5 * dlon);
        double a = s1 * s1 + cos_q * cos_lat[ju] * s2 * s2;
        if (a < 0.0) a = 0.0;
        if (a > 1.0) a = 1.0;
        if (a < best_a) {
          best_a = a;
          best_c2_hi = 4.0 * best_a * (1.0 + 1e-8) + 1e-11;
          if (best_a == 0.0) break;
        }
      }
      if (best_a > 1.0) return std::numeric_limits<double>::infinity();
      return 2.0 * earth_radius_m * std::asin(std::sqrt(best_a));
    }

    double best = std::numeric_limits<double>::infinity();
    double best_sq_hi = std::numeric_limits<double>::infinity();
    for (int j = 0; j < n_tr; ++j) {
      const std::size_t ju = static_cast<std::size_t>(j);
      if (!is_fin[ju]) continue;
      const double dx = tx[ju] - qx;
      const double dy = ty[ju] - qy;
      const double d2 = dx * dx + dy * dy;
      if (std::isfinite(best_sq_hi) && std::isfinite(d2) && d2 > best_sq_hi) continue;
      const double d = std::hypot(dx, dy);
      if (d < best) {
        best = d;
        best_sq_hi = (best < 1e150) ? (best * best * (1.0 + 1e-9) + 1e-300)
                                    : std::numeric_limits<double>::infinity();
        if (best == 0.0) break;
      }
    }
    return best;
  }

  inline bool within_radius(double qx, double qy, double lim, double earth_radius_m) const noexcept {
    if (is_lonlat) {
      const double half_ang = lim / (2.0 * earth_radius_m);
      double c2_lim = 5.0;
      if (half_ang < 0.5 * fesm_null::kPi) {
        const double sh = std::sin(half_ang);
        c2_lim = 4.0 * sh * sh * (1.0 + 1e-8) + 1e-11;
      }
      const double rlat1 = qy * fesm_null::kDegToRad;
      const double rlon1 = qx * fesm_null::kDegToRad;
      const double cos_q = std::cos(rlat1);
      const double uqx = cos_q * std::cos(rlon1);
      const double uqy = cos_q * std::sin(rlon1);
      const double uqz = std::sin(rlat1);

      for (int j = 0; j < n_tr; ++j) {
        const std::size_t ju = static_cast<std::size_t>(j);
        if (!is_fin[ju]) continue;
        const double dux = ux[ju] - uqx;
        const double duy = uy[ju] - uqy;
        const double duz = uz[ju] - uqz;
        if (dux * dux + duy * duy + duz * duz > c2_lim) continue;

        const double dlat = (ty[ju] - qy) * fesm_null::kDegToRad;
        const double dlon = (tx[ju] - qx) * fesm_null::kDegToRad;
        const double s1 = std::sin(0.5 * dlat);
        const double s2 = std::sin(0.5 * dlon);
        double a = s1 * s1 + cos_q * cos_lat[ju] * s2 * s2;
        if (a < 0.0) a = 0.0;
        if (a > 1.0) a = 1.0;
        if (2.0 * earth_radius_m * std::asin(std::sqrt(a)) <= lim) return true;
      }
      return false;
    }

    const double sq_lim = (lim < 1e150) ? (lim * lim * (1.0 + 1e-9) + 1e-300)
                                        : std::numeric_limits<double>::infinity();
    for (int j = 0; j < n_tr; ++j) {
      const std::size_t ju = static_cast<std::size_t>(j);
      if (!is_fin[ju]) continue;
      const double dx = tx[ju] - qx;
      const double dy = ty[ju] - qy;
      const double d2 = dx * dx + dy * dy;
      if (std::isfinite(sq_lim) && std::isfinite(d2) && d2 > sq_lim) continue;
      if (std::hypot(dx, dy) <= lim) return true;
    }
    return false;
  }
};

}  // namespace fesm_geo

#endif  // FASTESM_GEO_CHORD_UTIL_H
