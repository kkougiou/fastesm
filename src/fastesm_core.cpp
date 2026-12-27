#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

static constexpr double FASTESM_EARTH_RADIUS_M = 6371008.8;
static constexpr double FASTESM_DEG2RAD        = 3.14159265358979323846 / 180.0;
static constexpr int    KD_LEAF_SIZE   = 16;

static inline std::filesystem::path fesm_utf8_path(const std::string& p) {
#if defined(__cpp_char8_t)
  return std::filesystem::path(std::u8string(p.begin(), p.end()));
#else
  return std::filesystem::u8path(p);
#endif
}

static inline int popcount64(uint64_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_popcountll(x);
#else
  x = x - ((x >> 1) & 0x5555555555555555ULL);
  x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
  return static_cast<int>((((x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL) * 0x0101010101010101ULL) >> 56);
#endif
}

static inline double haversine_m(double lon1, double lat1, double lon2, double lat2) noexcept {
  double dlat = (lat2 - lat1) * FASTESM_DEG2RAD;
  double dlon = (lon2 - lon1) * FASTESM_DEG2RAD;
  double s1 = std::sin(0.5 * dlat);
  double s2 = std::sin(0.5 * dlon);
  double a = s1 * s1 + std::cos(lat1 * FASTESM_DEG2RAD) * std::cos(lat2 * FASTESM_DEG2RAD) * s2 * s2;
  if (a > 1.0) a = 1.0;
  if (a < 0.0) a = 0.0;
  return 2.0 * FASTESM_EARTH_RADIUS_M * std::asin(std::sqrt(a));
}

} // namespace

namespace fesm_kd {

struct KDNode {
  int32_t axis;   // -1 for leaf; 0..D-1 for internal split axis
  int32_t left;   // leaf: start index in ordered_pts; internal: left child node index
  int32_t right;  // leaf: end index (exclusive); internal: right child node index
  double  split;  // internal split coordinate
};

struct ExactKDTree {
  int D = 0;
  size_t N = 0;
  std::vector<double> ordered_pts; // row-major [N x D]
  std::vector<int32_t> orig_idx;   // original 0-based row id per ordered point
  std::vector<KDNode> nodes;

  void build_from_rowmajor(const std::vector<double>& raw_pts, size_t n_rows, int dim,
                           const std::vector<int32_t>* custom_ids = nullptr) {
    N = n_rows;
    D = dim;
    nodes.clear();
    ordered_pts.clear();
    orig_idx.clear();
    if (N == 0 || D == 0) return;

    if (N <= 64) {
      ordered_pts = raw_pts;
      orig_idx.resize(N);
      for (size_t i = 0; i < N; ++i) {
        orig_idx[i] = custom_ids ? (*custom_ids)[i] : static_cast<int32_t>(i);
      }
      nodes.push_back(KDNode{-1, 0, static_cast<int32_t>(N), 0.0});
      return;
    }

    std::vector<int32_t> idx(N);
    for (size_t i = 0; i < N; ++i) idx[i] = static_cast<int32_t>(i);
    nodes.reserve(2 * (N / KD_LEAF_SIZE) + 16);

    build_rec(raw_pts, idx, 0, static_cast<int32_t>(N));

    ordered_pts.resize(N * static_cast<size_t>(D));
    orig_idx.resize(N);
    for (size_t i = 0; i < N; ++i) {
      const int32_t src_i = idx[i];
      orig_idx[i] = custom_ids ? (*custom_ids)[static_cast<size_t>(src_i)] : src_i;
      const double* src = raw_pts.data() + static_cast<size_t>(src_i) * static_cast<size_t>(D);
      double* dst       = ordered_pts.data() + i * static_cast<size_t>(D);
      std::memcpy(dst, src, static_cast<size_t>(D) * sizeof(double));
    }
  }

  void build(const NumericMatrix& cal_z) {
    const size_t n_rows = static_cast<size_t>(cal_z.nrow());
    const int dim = cal_z.ncol();
    const double* p = REAL(cal_z);

    // Transpose R column-major [N x D] -> row-major raw_pts [N x D] (guard against NaN/Inf UB in nth_element)
    std::vector<double> raw_pts(n_rows * static_cast<size_t>(dim));
    for (int j = 0; j < dim; ++j) {
      const double* col = p + static_cast<size_t>(j) * n_rows;
      for (size_t i = 0; i < n_rows; ++i) {
        double v = col[i];
        if (!std::isfinite(v)) {
          stop("Calibration/training matrix contains non-finite values in KD-tree build.");
        }
        raw_pts[i * static_cast<size_t>(dim) + static_cast<size_t>(j)] = v;
      }
    }
    build_from_rowmajor(raw_pts, n_rows, dim, nullptr);
  }

  int32_t build_rec(const std::vector<double>& raw_pts,
                    std::vector<int32_t>& idx,
                    int32_t start,
                    int32_t end) {
    int32_t node_id = static_cast<int32_t>(nodes.size());
    nodes.push_back(KDNode{-1, start, end, 0.0});
    int32_t cnt = end - start;
    if (cnt <= KD_LEAF_SIZE) return node_id;

    // Choose axis with maximum spread
    int best_axis = 0;
    double best_spread = -1.0;
    for (int d = 0; d < D; ++d) {
      double mn = std::numeric_limits<double>::infinity();
      double mx = -std::numeric_limits<double>::infinity();
      for (int32_t i = start; i < end; ++i) {
        double v = raw_pts[static_cast<size_t>(idx[i]) * static_cast<size_t>(D) + static_cast<size_t>(d)];
        if (v < mn) mn = v;
        if (v > mx) mx = v;
      }
      double sp = mx - mn;
      if (sp > best_spread) {
        best_spread = sp;
        best_axis = d;
      }
    }
    if (best_spread <= 0.0) return node_id; // identical points -> leaf

    int32_t mid = start + cnt / 2;
    const size_t stride = static_cast<size_t>(D);
    std::nth_element(
      idx.begin() + start, idx.begin() + mid, idx.begin() + end,
      [&](int32_t a, int32_t b) {
        return raw_pts[static_cast<size_t>(a) * stride + static_cast<size_t>(best_axis)] <
               raw_pts[static_cast<size_t>(b) * stride + static_cast<size_t>(best_axis)];
      }
    );

    double split_val = raw_pts[static_cast<size_t>(idx[mid]) * stride + static_cast<size_t>(best_axis)];
    int32_t lc = build_rec(raw_pts, idx, start, mid);
    int32_t rc = build_rec(raw_pts, idx, mid, end);
    nodes[node_id] = KDNode{best_axis, lc, rc, split_val};
    return node_id;
  }

  inline double nn1_dist_sq(const double* q) const noexcept {
    double best_sq = std::numeric_limits<double>::infinity();
    if (nodes.empty()) return best_sq;
    struct Frame { int32_t node; double lb_sq; };
    Frame stack[96];
    int sp = 0;
    int32_t cur = 0;
    const size_t stride = static_cast<size_t>(D);

    while (true) {
      const KDNode& nd = nodes[cur];
      if (nd.axis < 0) {
        for (int32_t i = nd.left; i < nd.right; ++i) {
          const double* pt = ordered_pts.data() + static_cast<size_t>(i) * stride;
          double sq = 0.0;
          for (int d = 0; d < D; ++d) {
            double diff = q[d] - pt[d];
            sq += diff * diff;
          }
          if (sq < best_sq) best_sq = sq;
        }
        bool popped = false;
        while (sp > 0) {
          Frame fr = stack[--sp];
          if (fr.lb_sq < best_sq) {
            cur = fr.node;
            popped = true;
            break;
          }
        }
        if (!popped) break;
      } else {
        double diff = q[nd.axis] - nd.split;
        double diff_sq = diff * diff;
        int32_t near_c = (diff <= 0.0) ? nd.left  : nd.right;
        int32_t far_c  = (diff <= 0.0) ? nd.right : nd.left;
        if (diff_sq < best_sq && sp < 96) {
          stack[sp++] = Frame{far_c, diff_sq};
        }
        cur = near_c;
      }
    }
    return best_sq;
  }

  // Exact LOO 1-NN excluding a specific original row index (handles duplicate coordinates identically to brute force)
  inline double nn1_dist_sq_excluding(const double* q, int32_t exclude_orig_id) const noexcept {
    double best_sq = std::numeric_limits<double>::infinity();
    if (nodes.empty()) return best_sq;
    struct Frame { int32_t node; double lb_sq; };
    Frame stack[96];
    int sp = 0;
    int32_t cur = 0;
    const size_t stride = static_cast<size_t>(D);

    while (true) {
      const KDNode& nd = nodes[cur];
      if (nd.axis < 0) {
        for (int32_t i = nd.left; i < nd.right; ++i) {
          if (orig_idx[static_cast<size_t>(i)] == exclude_orig_id) continue;
          const double* pt = ordered_pts.data() + static_cast<size_t>(i) * stride;
          double sq = 0.0;
          for (int d = 0; d < D; ++d) {
            double diff = q[d] - pt[d];
            sq += diff * diff;
          }
          if (sq < best_sq) best_sq = sq;
        }
        bool popped = false;
        while (sp > 0) {
          Frame fr = stack[--sp];
          if (fr.lb_sq < best_sq) {
            cur = fr.node;
            popped = true;
            break;
          }
        }
        if (!popped) break;
      } else {
        double diff = q[nd.axis] - nd.split;
        double diff_sq = diff * diff;
        int32_t near_c = (diff <= 0.0) ? nd.left  : nd.right;
        int32_t far_c  = (diff <= 0.0) ? nd.right : nd.left;
        if (diff_sq < best_sq && sp < 96) {
          stack[sp++] = Frame{far_c, diff_sq};
        }
        cur = near_c;
      }
    }
    return best_sq;
  }

  // Exact radius count strictly within rad_sq (d^2 < rad_sq), matching CAST::aoa LPD (DI < thres)
  inline int32_t count_within_sq(const double* q, double rad_sq) const noexcept {
    if (!(rad_sq > 0.0) || nodes.empty()) return 0;
    int32_t cnt = 0;
    int32_t stack[96];
    int sp = 0;
    int32_t cur = 0;
    const size_t stride = static_cast<size_t>(D);

    while (true) {
      const KDNode& nd = nodes[cur];
      if (nd.axis < 0) {
        for (int32_t i = nd.left; i < nd.right; ++i) {
          const double* pt = ordered_pts.data() + static_cast<size_t>(i) * stride;
          double sq = 0.0;
          for (int d = 0; d < D; ++d) {
            double diff = q[d] - pt[d];
            sq += diff * diff;
          }
          if (sq < rad_sq) ++cnt;
        }
        if (sp == 0) break;
        cur = stack[--sp];
      } else {
        double diff = q[nd.axis] - nd.split;
        double diff_sq = diff * diff;
        int32_t near_c = (diff <= 0.0) ? nd.left  : nd.right;
        int32_t far_c  = (diff <= 0.0) ? nd.right : nd.left;
        if (diff_sq < rad_sq && sp < 96) {
          stack[sp++] = far_c;
        }
        cur = near_c;
      }
    }
    return cnt;
  }
};

} // namespace fesm_kd

using fesm_kd::ExactKDTree;

namespace {

struct FlatGrid2D {
  struct Slot {
    uint64_t key;
    int32_t  head;
    uint8_t  used;
  };
  std::vector<Slot> tbl;
  size_t mask = 0;

  static inline uint64_t mix_key(int64_t gx, int64_t gy) noexcept {
    uint64_t a = static_cast<uint64_t>(gx) * 0x9E3779B97F4A7C15ULL;
    uint64_t b = static_cast<uint64_t>(gy) * 0xBF58476D1CE4E5B9ULL;
    uint64_t h = a ^ (b + 0x9E3779B97F4A7C15ULL + (a << 6) + (a >> 2));
    h ^= (h >> 30);
    h *= 0xBF58476D1CE4E5B9ULL;
    h ^= (h >> 27);
    h *= 0x94D049BB133111EBULL;
    return h ^ (h >> 31);
  }

  static inline uint64_t pack_key(int64_t gx, int64_t gy) noexcept {
    return (static_cast<uint64_t>(static_cast<uint32_t>(gx)) << 32) |
            static_cast<uint64_t>(static_cast<uint32_t>(gy));
  }

  void init(size_t expected) {
    size_t cap = 64;
    while (cap < expected * 2 + 16) cap <<= 1;
    tbl.assign(cap, Slot{0ULL, -1, 0u});
    mask = cap - 1;
  }

  inline int32_t find_head(int64_t gx, int64_t gy) const noexcept {
    uint64_t pk = pack_key(gx, gy);
    size_t idx = static_cast<size_t>(mix_key(gx, gy)) & mask;
    while (tbl[idx].used) {
      if (tbl[idx].key == pk) return tbl[idx].head;
      idx = (idx + 1) & mask;
    }
    return -1;
  }

  inline void insert(int64_t gx, int64_t gy, int32_t pt_idx, std::vector<int32_t>& next_pt) noexcept {
    uint64_t pk = pack_key(gx, gy);
    size_t idx = static_cast<size_t>(mix_key(gx, gy)) & mask;
    while (tbl[idx].used) {
      if (tbl[idx].key == pk) {
        next_pt[static_cast<size_t>(pt_idx)] = tbl[idx].head;
        tbl[idx].head = pt_idx;
        return;
      }
      idx = (idx + 1) & mask;
    }
    tbl[idx].used = 1u;
    tbl[idx].key  = pk;
    tbl[idx].head = pt_idx;
    next_pt[static_cast<size_t>(pt_idx)] = -1;
  }
};

} // namespace

// [[Rcpp::export(rng = false)]]
bool fastesm_has_openmp_cpp() {
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}

// Cached XPtr<ExactKDTree> lifecycle & query wrappers (reused across raster chunks & scenarios)
// [[Rcpp::export(rng = false)]]
SEXP build_exact_kdtree_xptr_cpp(NumericMatrix cal_z) {
  auto* tree = new ExactKDTree();
  try {
    tree->build(cal_z);
  } catch (...) {
    delete tree;
    throw;
  }
  return Rcpp::XPtr<ExactKDTree>(tree, true);
}

// [[Rcpp::export(rng = false)]]
bool exact_kdtree_xptr_valid_cpp(SEXP xptr) {
  if (TYPEOF(xptr) != EXTPTRSXP) return false;
  return R_ExternalPtrAddr(xptr) != nullptr;
}

// [[Rcpp::export(rng = false)]]
NumericVector shape_kdtree_xptr_query_cpp(SEXP xptr,
                                          NumericMatrix proj_z,
                                          double base_stand,
                                          int n_threads = 1) {
  if (TYPEOF(xptr) != EXTPTRSXP || R_ExternalPtrAddr(xptr) == nullptr) {
    stop("Invalid or expired ExactKDTree external pointer.");
  }
  Rcpp::XPtr<ExactKDTree> tree_ptr(xptr);
  const ExactKDTree& tree = *tree_ptr;
  const int D = tree.D;
  const size_t n_q = static_cast<size_t>(proj_z.nrow());
  if (proj_z.ncol() != D) stop("`proj_z` and cached KD-tree must have the same number of columns.");

  NumericVector out(n_q, NA_REAL);
  if (n_q == 0 || tree.N == 0 || D == 0 || !std::isfinite(base_stand) || base_stand <= 0.0) {
    return out;
  }

  const double* p_q = REAL(proj_z);
  double* p_out     = REAL(out);
  const double inv_scale = 100.0 / base_stand;
  int eff_threads = (n_threads < 1) ? 1 : n_threads;
#ifndef _OPENMP
  eff_threads = 1;
#endif
  int alloc_t = (eff_threads > 1 && n_q >= 4096) ? eff_threads : 1;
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
    for (int64_t i = 0; i < static_cast<int64_t>(n_q); ++i) {
      bool ok = true;
      for (int d = 0; d < D; ++d) {
        double v = p_q[static_cast<size_t>(d) * n_q + static_cast<size_t>(i)];
        if (!std::isfinite(v)) { ok = false; break; }
        qbuf[static_cast<size_t>(d)] = v;
      }
      if (!ok) {
        p_out[i] = NA_REAL;
      } else {
        double d_sq = tree.nn1_dist_sq(qbuf.data());
        p_out[i] = std::sqrt(d_sq) * inv_scale;
      }
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
List aoa_kdtree_xptr_query_cpp(SEXP xptr,
                               NumericMatrix query_w,
                               double d_bar,
                               double threshold_di,
                               bool compute_lpd = false,
                               int n_threads = 1) {
  if (TYPEOF(xptr) != EXTPTRSXP || R_ExternalPtrAddr(xptr) == nullptr) {
    stop("Invalid or expired ExactKDTree external pointer.");
  }
  Rcpp::XPtr<ExactKDTree> tree_ptr(xptr);
  const ExactKDTree& tree = *tree_ptr;
  const int D = tree.D;
  const size_t n_q = static_cast<size_t>(query_w.nrow());
  if (query_w.ncol() != D) stop("`query_w` and cached KD-tree must have the same number of columns.");

  NumericVector di_out(static_cast<R_xlen_t>(n_q), NA_REAL);
  IntegerVector aoa_out(static_cast<R_xlen_t>(n_q), NA_INTEGER);
  IntegerVector lpd_out(compute_lpd ? static_cast<R_xlen_t>(n_q) : 0, NA_INTEGER);

  if (n_q == 0 || tree.N == 0 || D == 0 || !std::isfinite(d_bar) || d_bar <= 0.0) {
    return List::create(_["DI"] = di_out, _["AOA"] = aoa_out, _["LPD"] = lpd_out);
  }

  const double* p_q  = REAL(query_w);
  double* p_di       = REAL(di_out);
  int*    p_aoa      = INTEGER(aoa_out);
  int*    p_lpd      = compute_lpd ? INTEGER(lpd_out) : nullptr;
  const double inv_d = 1.0 / d_bar;
  const double rad   = (std::isfinite(threshold_di) && threshold_di > 0.0) ? (threshold_di * d_bar) : 0.0;
  const double rad_sq = rad * rad;

  int eff_threads = (n_threads < 1) ? 1 : n_threads;
#ifndef _OPENMP
  eff_threads = 1;
#endif
  int alloc_t = (eff_threads > 1 && n_q >= 2048) ? eff_threads : 1;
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
    for (int64_t ii = 0; ii < static_cast<int64_t>(n_q); ++ii) {
      size_t i = static_cast<size_t>(ii);
      bool ok = true;
      for (int d = 0; d < D; ++d) {
        double v = p_q[static_cast<size_t>(d) * n_q + i];
        if (!std::isfinite(v)) { ok = false; break; }
        qbuf[static_cast<size_t>(d)] = v;
      }
      if (!ok) {
        p_di[i]  = NA_REAL;
        p_aoa[i] = NA_INTEGER;
        if (compute_lpd) p_lpd[i] = NA_INTEGER;
      } else {
        double d_sq = tree.nn1_dist_sq(qbuf.data());
        double di   = std::sqrt(d_sq) * inv_d;
        p_di[i]     = di;
        p_aoa[i]    = (std::isfinite(threshold_di) && di <= threshold_di) ? 1 : 0;
        if (compute_lpd) {
          p_lpd[i] = tree.count_within_sq(qbuf.data(), rad_sq);
        }
      }
    }
  }
  return List::create(_["DI"] = di_out, _["AOA"] = aoa_out, _["LPD"] = lpd_out);
}

// [[Rcpp::export(rng = false)]]
NumericVector shape_kdtree_cpp(NumericMatrix cal_z,
                               NumericMatrix proj_z,
                               double base_stand,
                               int n_threads = 1) {
  const size_t n_cal = static_cast<size_t>(cal_z.nrow());
  const int    D     = cal_z.ncol();
  const size_t n_q   = static_cast<size_t>(proj_z.nrow());
  if (proj_z.ncol() != D) stop("`proj_z` and `cal_z` must have the same number of columns.");

  NumericVector out(n_q, NA_REAL);
  if (n_q == 0 || n_cal == 0 || D == 0 || !std::isfinite(base_stand) || base_stand <= 0.0) {
    return out;
  }

  ExactKDTree tree;
  tree.build(cal_z);

  const double* p_q = REAL(proj_z);
  double* p_out     = REAL(out);
  const double inv_scale = 100.0 / base_stand;
  int eff_threads = (n_threads < 1) ? 1 : n_threads;
#ifndef _OPENMP
  eff_threads = 1;
#endif
  int alloc_t = (eff_threads > 1 && n_q >= 4096) ? eff_threads : 1;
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
    for (int64_t i = 0; i < static_cast<int64_t>(n_q); ++i) {
      bool ok = true;
      for (int d = 0; d < D; ++d) {
        double v = p_q[static_cast<size_t>(d) * n_q + static_cast<size_t>(i)];
        if (!std::isfinite(v)) { ok = false; break; }
        qbuf[static_cast<size_t>(d)] = v;
      }
      if (!ok) {
        p_out[i] = NA_REAL;
      } else {
        double d_sq = tree.nn1_dist_sq(qbuf.data());
        p_out[i] = std::sqrt(d_sq) * inv_scale;
      }
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
List aoa_train_stats_cpp(NumericMatrix train_w,
                         IntegerMatrix state_mat,
                         bool use_cv = true,
                         int n_threads = 1) {
  const size_t N = static_cast<size_t>(train_w.nrow());
  const int    D = train_w.ncol();
  if (N < 2 || D < 1) stop("`train_w` must have at least 2 rows and 1 column.");
  if (use_cv && static_cast<size_t>(state_mat.nrow()) != N) {
    stop("`state_mat` nrow must match `train_w` nrow.");
  }

  const double* p_tw = REAL(train_w);
  std::vector<double> pts(N * static_cast<size_t>(D));
  for (int d = 0; d < D; ++d) {
    const double* col = p_tw + static_cast<size_t>(d) * N;
    for (size_t i = 0; i < N; ++i) {
      pts[i * static_cast<size_t>(D) + static_cast<size_t>(d)] = col[i];
    }
  }

  [[maybe_unused]] int eff_threads = (n_threads < 1) ? 1 : n_threads;
#ifndef _OPENMP
  eff_threads = 1;
#endif

  // 1. Exact mean pairwise off-diagonal Euclidean distance (row-wise average -> deterministic 1T == 8T)
  std::vector<double> row_mean_d(N, 0.0);
  const double inv_nm1 = 1.0 / static_cast<double>(N - 1);
  const size_t stride = static_cast<size_t>(D);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(eff_threads) if(eff_threads > 1 && N >= 256)
#endif
  for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
    size_t i = static_cast<size_t>(ii);
    const double* pi = pts.data() + i * stride;
    double acc = 0.0;
    for (size_t j = 0; j < N; ++j) {
      if (j == i) continue;
      const double* pj = pts.data() + j * stride;
      double sq = 0.0;
      for (int d = 0; d < D; ++d) {
        double diff = pi[d] - pj[d];
        sq += diff * diff;
      }
      acc += std::sqrt(sq);
    }
    row_mean_d[i] = acc * inv_nm1;
  }

  double d_bar_sum = 0.0;
  for (size_t i = 0; i < N; ++i) d_bar_sum += row_mean_d[i];
  const double d_bar = d_bar_sum / static_cast<double>(N);

  if (!(std::isfinite(d_bar) && d_bar > 0.0)) {
    return List::create(_["d_bar"] = d_bar, _["train_di"] = NumericVector(0));
  }

  // 2. Exact CV (or LOO) minimum training distances per held-out observation (ExactKDTree, 0.0 ULP)
  std::vector<double> train_di_vec;
  if (!use_cv || state_mat.ncol() == 0) {
    train_di_vec.assign(N, NA_REAL);
    bool all_fin = true;
    for (size_t idx = 0; idx < pts.size(); ++idx) {
      if (!std::isfinite(pts[idx])) { all_fin = false; break; }
    }
    if (all_fin && N > 64) {
      ExactKDTree loo_tree;
      loo_tree.build_from_rowmajor(pts, N, D, nullptr);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(eff_threads) if(eff_threads > 1 && N >= 256)
#endif
      for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
        size_t i = static_cast<size_t>(ii);
        const double* pi = pts.data() + i * stride;
        double best_sq = loo_tree.nn1_dist_sq_excluding(pi, static_cast<int32_t>(i));
        train_di_vec[i] = std::sqrt(best_sq) / d_bar;
      }
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(eff_threads) if(eff_threads > 1 && N >= 256)
#endif
      for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
        size_t i = static_cast<size_t>(ii);
        const double* pi = pts.data() + i * stride;
        double best_sq = std::numeric_limits<double>::infinity();
        for (size_t j = 0; j < N; ++j) {
          if (j == i) continue;
          const double* pj = pts.data() + j * stride;
          double sq = 0.0;
          for (int d = 0; d < D; ++d) {
            double diff = pi[d] - pj[d];
            sq += diff * diff;
          }
          if (sq < best_sq) best_sq = sq;
        }
        train_di_vec[i] = std::sqrt(best_sq) / d_bar;
      }
    }
  } else {
    const int n_splits = state_mat.ncol();
    const int* p_st = INTEGER(state_mat);
    bool all_fin = true;
    for (size_t idx = 0; idx < pts.size(); ++idx) {
      if (!std::isfinite(pts[idx])) { all_fin = false; break; }
    }
    // Collect all (split, test_row) tasks upfront for deterministic ordered output
    std::vector<int> task_split;
    std::vector<int> task_row;
    std::vector<std::vector<int>> split_train(static_cast<size_t>(n_splits));
    std::vector<ExactKDTree> split_trees(static_cast<size_t>(n_splits));
    std::vector<uint8_t> split_use_kd(static_cast<size_t>(n_splits), 0u);
    for (int s = 0; s < n_splits; ++s) {
      const int* col = p_st + static_cast<size_t>(s) * N;
      auto& tr_v = split_train[static_cast<size_t>(s)];
      for (size_t i = 0; i < N; ++i) {
        if (col[i] == 1) tr_v.push_back(static_cast<int>(i));
      }
      if (tr_v.empty()) continue;
      if (all_fin && tr_v.size() > 64) {
        std::vector<double> sub_pts(tr_v.size() * stride);
        for (size_t k = 0; k < tr_v.size(); ++k) {
          std::memcpy(sub_pts.data() + k * stride,
                      pts.data() + static_cast<size_t>(tr_v[k]) * stride,
                      stride * sizeof(double));
        }
        split_trees[static_cast<size_t>(s)].build_from_rowmajor(sub_pts, tr_v.size(), D, nullptr);
        split_use_kd[static_cast<size_t>(s)] = 1u;
      }
      for (size_t i = 0; i < N; ++i) {
        if (col[i] == 0) {
          task_split.push_back(s);
          task_row.push_back(static_cast<int>(i));
        }
      }
    }
    const size_t n_tasks = task_row.size();
    train_di_vec.assign(n_tasks, NA_REAL);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(eff_threads) if(eff_threads > 1 && n_tasks >= 256)
#endif
    for (int64_t ti = 0; ti < static_cast<int64_t>(n_tasks); ++ti) {
      size_t t = static_cast<size_t>(ti);
      int s = task_split[t];
      size_t i = static_cast<size_t>(task_row[t]);
      const double* pi = pts.data() + i * stride;
      double best_sq;
      if (split_use_kd[static_cast<size_t>(s)]) {
        best_sq = split_trees[static_cast<size_t>(s)].nn1_dist_sq(pi);
      } else {
        const auto& tr_v = split_train[static_cast<size_t>(s)];
        best_sq = std::numeric_limits<double>::infinity();
        for (int jj : tr_v) {
          const double* pj = pts.data() + static_cast<size_t>(jj) * stride;
          double sq = 0.0;
          for (int d = 0; d < D; ++d) {
            double diff = pi[d] - pj[d];
            sq += diff * diff;
          }
          if (sq < best_sq) best_sq = sq;
        }
      }
      train_di_vec[t] = std::sqrt(best_sq) / d_bar;
    }
  }

  NumericVector train_di_out(train_di_vec.begin(), train_di_vec.end());
  return List::create(_["d_bar"] = d_bar, _["train_di"] = train_di_out);
}

// [[Rcpp::export(rng = false)]]
List aoa_kdtree_query_cpp(NumericMatrix train_w,
                          NumericMatrix query_w,
                          double d_bar,
                          double threshold_di,
                          bool compute_lpd = false,
                          int n_threads = 1) {
  const size_t n_tr = static_cast<size_t>(train_w.nrow());
  const int    D    = train_w.ncol();
  const size_t n_q  = static_cast<size_t>(query_w.nrow());
  if (query_w.ncol() != D) stop("`query_w` and `train_w` must have the same number of columns.");

  NumericVector di_out(static_cast<R_xlen_t>(n_q), NA_REAL);
  IntegerVector aoa_out(static_cast<R_xlen_t>(n_q), NA_INTEGER);
  IntegerVector lpd_out(compute_lpd ? static_cast<R_xlen_t>(n_q) : 0, NA_INTEGER);

  if (n_q == 0 || n_tr == 0 || D == 0 || !std::isfinite(d_bar) || d_bar <= 0.0) {
    return List::create(_["DI"] = di_out, _["AOA"] = aoa_out, _["LPD"] = lpd_out);
  }

  ExactKDTree tree;
  tree.build(train_w);

  const double* p_q  = REAL(query_w);
  double* p_di       = REAL(di_out);
  int*    p_aoa      = INTEGER(aoa_out);
  int*    p_lpd      = compute_lpd ? INTEGER(lpd_out) : nullptr;
  const double inv_d = 1.0 / d_bar;
  const double rad   = (std::isfinite(threshold_di) && threshold_di > 0.0) ? (threshold_di * d_bar) : 0.0;
  const double rad_sq = rad * rad;

  int eff_threads = (n_threads < 1) ? 1 : n_threads;
#ifndef _OPENMP
  eff_threads = 1;
#endif
  int alloc_t = (eff_threads > 1 && n_q >= 2048) ? eff_threads : 1;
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
    for (int64_t ii = 0; ii < static_cast<int64_t>(n_q); ++ii) {
      size_t i = static_cast<size_t>(ii);
      bool ok = true;
      for (int d = 0; d < D; ++d) {
        double v = p_q[static_cast<size_t>(d) * n_q + i];
        if (!std::isfinite(v)) { ok = false; break; }
        qbuf[static_cast<size_t>(d)] = v;
      }
      if (!ok) {
        p_di[i]  = NA_REAL;
        p_aoa[i] = NA_INTEGER;
        if (compute_lpd) p_lpd[i] = NA_INTEGER;
      } else {
        double d_sq = tree.nn1_dist_sq(qbuf.data());
        double di   = std::sqrt(d_sq) * inv_d;
        p_di[i]     = di;
        p_aoa[i]    = (std::isfinite(threshold_di) && di <= threshold_di) ? 1 : 0;
        if (compute_lpd) {
          p_lpd[i] = tree.count_within_sq(qbuf.data(), rad_sq);
        }
      }
    }
  }
  return List::create(_["DI"] = di_out, _["AOA"] = aoa_out, _["LPD"] = lpd_out);
}

// [[Rcpp::export(rng = false)]]
LogicalVector thin_points_cpp(NumericVector x,
                              NumericVector y,
                              double min_dist_m,
                              bool is_lonlat,
                              IntegerVector order_idx) {
  if (!std::isfinite(min_dist_m) || min_dist_m < 0.0) {
    stop("`min_dist_m` must be finite and non-negative.");
  }
  const int n = x.size();
  if (y.size() != n || order_idx.size() != n) stop("Input vector length mismatch in thin_points_cpp.");
  LogicalVector keep(n, false);
  if (n == 0) return keep;

  const double* px = REAL(x);
  const double* py = REAL(y);
  const int*    po = INTEGER(order_idx);
  const double min_sq = min_dist_m * min_dist_m;

  // Determine whether exact 2D spatial hash grid (3x3 cell lookup) is safe & beneficial
  bool use_grid = (n > 64 && std::isfinite(min_dist_m) && min_dist_m > 0.0);
  double h_x = min_dist_m;
  double h_y = min_dist_m;
  int64_t n_lon_bins = 0;
  if (use_grid && is_lonlat) {
    double max_abs_lat = 0.0;
    for (int i = 0; i < n; ++i) {
      if (std::isfinite(py[i])) {
        double al = std::abs(py[i]);
        if (al > max_abs_lat) max_abs_lat = al;
      }
    }
    if (max_abs_lat >= 85.0 || min_dist_m >= 1000000.0) {
      use_grid = false;
    } else {
      double dlat_deg = (min_dist_m / FASTESM_EARTH_RADIUS_M) * (180.0 / 3.14159265358979323846) * 1.0005;
      double cos_lim  = std::cos(std::min(89.0, max_abs_lat + dlat_deg) * FASTESM_DEG2RAD);
      double dlon_deg = (cos_lim > 1e-6) ? (dlat_deg / cos_lim) : 180.0;
      if (dlon_deg >= 60.0 || dlat_deg <= 0.0) {
        use_grid = false;
      } else {
        n_lon_bins = std::max<int64_t>(3, static_cast<int64_t>(std::floor(360.0 / dlon_deg)));
        h_x = 360.0 / static_cast<double>(n_lon_bins); // >= dlon_deg -> +/-1 wraps antimeridian exactly!
        h_y = dlat_deg;
      }
    }
  }

  std::vector<double> kx, ky;
  kx.reserve(static_cast<size_t>(n));
  ky.reserve(static_cast<size_t>(n));

  if (!use_grid) {
    for (int step = 0; step < n; ++step) {
      int idx = po[step] - 1; // 1-based -> 0-based
      if (idx < 0 || idx >= n) continue;
      double cx = px[idx], cy = py[idx];
      if (std::isnan(cx) || std::isnan(cy)) continue;
      bool ok = true;
      const size_t nk = kx.size();
      if (is_lonlat) {
        for (size_t j = 0; j < nk; ++j) {
          if (haversine_m(cx, cy, kx[j], ky[j]) < min_dist_m) { ok = false; break; }
        }
      } else {
        for (size_t j = 0; j < nk; ++j) {
          double dx = cx - kx[j], dy = cy - ky[j];
          if (dx * dx + dy * dy < min_sq) { ok = false; break; }
        }
      }
      if (ok) {
        keep[idx] = true;
        kx.push_back(cx);
        ky.push_back(cy);
      }
    }
    return keep;
  }

  // Exact O(n) 2D spatial hash grid (3x3 cell neighborhood; mathematically bit-identical to linear scan)
  FlatGrid2D grid;
  grid.init(static_cast<size_t>(n));
  std::vector<int32_t> next_pt(static_cast<size_t>(n), -1);

  for (int step = 0; step < n; ++step) {
    int idx = po[step] - 1;
    if (idx < 0 || idx >= n) continue;
    double cx = px[idx], cy = py[idx];
    if (std::isnan(cx) || std::isnan(cy)) continue;

    int64_t gx, gy;
    if (is_lonlat) {
      double lon_n = cx - 360.0 * std::floor((cx + 180.0) / 360.0); // [ -180, 180 )
      gx = static_cast<int64_t>(std::floor((lon_n + 180.0) / h_x));
      if (gx < 0) gx = 0;
      if (gx >= n_lon_bins) gx = n_lon_bins - 1;
      gy = static_cast<int64_t>(std::floor((cy + 90.0) / h_y));
    } else {
      gx = static_cast<int64_t>(std::floor(cx / h_x));
      gy = static_cast<int64_t>(std::floor(cy / h_y));
    }

    bool ok = true;
    for (int64_t dy = -1; dy <= 1 && ok; ++dy) {
      for (int64_t dx = -1; dx <= 1 && ok; ++dx) {
        int64_t nx = gx + dx;
        if (is_lonlat) {
          nx = (nx % n_lon_bins + n_lon_bins) % n_lon_bins;
        }
        int32_t cur = grid.find_head(nx, gy + dy);
        while (cur != -1) {
          if (is_lonlat) {
            if (haversine_m(cx, cy, kx[static_cast<size_t>(cur)], ky[static_cast<size_t>(cur)]) < min_dist_m) {
              ok = false; break;
            }
          } else {
            double ddx = cx - kx[static_cast<size_t>(cur)];
            double ddy = cy - ky[static_cast<size_t>(cur)];
            if (ddx * ddx + ddy * ddy < min_sq) {
              ok = false; break;
            }
          }
          cur = next_pt[static_cast<size_t>(cur)];
        }
      }
    }

    if (ok) {
      keep[idx] = true;
      int32_t k_id = static_cast<int32_t>(kx.size());
      kx.push_back(cx);
      ky.push_back(cy);
      grid.insert(gx, gy, k_id, next_pt);
    }
  }
  return keep;
}

// [[Rcpp::export(rng = false)]]
NumericVector min_dist_to_set_cpp(NumericVector qx,
                                  NumericVector qy,
                                  NumericVector rx,
                                  NumericVector ry,
                                  bool is_lonlat,
                                  int n_threads = 1) {
  const size_t nq = static_cast<size_t>(qx.size());
  const size_t nr = static_cast<size_t>(rx.size());
  if (static_cast<size_t>(qy.size()) != nq || static_cast<size_t>(ry.size()) != nr) {
    stop("Coordinate length mismatch in min_dist_to_set_cpp.");
  }
  NumericVector out(nq, NA_REAL);
  if (nq == 0 || nr == 0) return out;

  const double* pqx = REAL(qx);
  const double* pqy = REAL(qy);
  const double* prx = REAL(rx);
  const double* pry = REAL(ry);
  double* pout      = REAL(out);
  int eff_threads   = (n_threads < 1) ? 1 : n_threads;
#ifndef _OPENMP
  eff_threads = 1;
  (void)eff_threads;
#endif

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(eff_threads) if(eff_threads > 1 && nq >= 4096)
  #endif
  for (int64_t i = 0; i < static_cast<int64_t>(nq); ++i) {
    double x0 = pqx[i], y0 = pqy[i];
    if (std::isnan(x0) || std::isnan(y0)) { pout[i] = NA_REAL; continue; }
    double best = std::numeric_limits<double>::infinity();
    if (is_lonlat) {
      for (size_t j = 0; j < nr; ++j) {
        double d = haversine_m(x0, y0, prx[j], pry[j]);
        if (d < best) best = d;
      }
      pout[i] = best;
    } else {
      for (size_t j = 0; j < nr; ++j) {
        double dx = x0 - prx[j], dy = y0 - pry[j];
        double sq = dx * dx + dy * dy;
        if (sq < best) best = sq;
      }
      pout[i] = std::sqrt(best);
    }
  }
  return out;
}

// ==================== esm_cube v1 Bit-Packed Binary ABI ====================

// [[Rcpp::export(rng = false)]]
RawVector cube_alloc_shard_cpp(double n_valid_cells) {
  if (!std::isfinite(n_valid_cells) || n_valid_cells < 0.0 ||
      std::floor(n_valid_cells) != n_valid_cells || n_valid_cells > 9007199254740992.0) {
    stop("`n_valid_cells` must be a finite non-negative integer.");
  }
  uint64_t nc = static_cast<uint64_t>(n_valid_cells);
  uint64_t n_words = (nc == 0ULL) ? 0ULL : (((nc - 1ULL) >> 6) + 1ULL);
  if (n_words > static_cast<uint64_t>(std::numeric_limits<R_xlen_t>::max()) / sizeof(uint64_t)) {
    stop("Requested shard buffer exceeds addressable size.");
  }
  RawVector buf(static_cast<R_xlen_t>(n_words * sizeof(uint64_t)));
  if (buf.size() > 0) std::memset(RAW(buf), 0, static_cast<size_t>(buf.size()));
  return buf;
}

// [[Rcpp::export(rng = false)]]
RawVector cube_fill_shard_chunk_cpp(RawVector shard_raw,
                                    IntegerVector bin_chunk,
                                    double cell_offset_0) {
  if (!std::isfinite(cell_offset_0) || cell_offset_0 < 0.0 ||
      std::floor(cell_offset_0) != cell_offset_0 || cell_offset_0 > 9007199254740992.0) {
    stop("`cell_offset_0` must be a finite non-negative integer.");
  }
  if ((static_cast<size_t>(shard_raw.size()) % sizeof(uint64_t)) != 0ULL) {
    stop("`shard_raw` byte length must be divisible by 8.");
  }
  uint64_t off = static_cast<uint64_t>(cell_offset_0);
  uint64_t len = static_cast<uint64_t>(bin_chunk.size());
  uint64_t n_words = static_cast<uint64_t>(shard_raw.size()) / sizeof(uint64_t);
  uint64_t bit_cap = n_words * 64ULL;
  if (len > 0ULL && (off > bit_cap || len > (bit_cap - off))) {
    stop("Shard buffer too small for chunk offset + length.");
  }
  RawVector out(Rf_duplicate(shard_raw));
  unsigned char* raw_bytes = RAW(out);
  const int* pbin = INTEGER(bin_chunk);
  for (uint64_t i = 0; i < len; ++i) {
    if (pbin[i] == 1) {
      uint64_t g = off + i;
      size_t byte_off = static_cast<size_t>(g >> 6) * sizeof(uint64_t);
      uint64_t word = 0ULL;
      std::memcpy(&word, raw_bytes + byte_off, sizeof(uint64_t));
      word |= (1ULL << (g & 63ULL));
      std::memcpy(raw_bytes + byte_off, &word, sizeof(uint64_t));
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
void cube_write_raw_cpp(std::string path, RawVector raw_buf) {
  std::ofstream ofs(fesm_utf8_path(path), std::ios::binary | std::ios::trunc);
  if (!ofs) stop("Failed to open binary file for writing: " + path);
  if (raw_buf.size() > 0) {
    ofs.write(reinterpret_cast<const char*>(RAW(raw_buf)),
              static_cast<std::streamsize>(raw_buf.size()));
  }
  if (!ofs) stop("Binary write failed: " + path);
}

// Streaming transpose merge: n_species per-taxon shards -> cell_major_u64 cube file
// Output layout: cell c in 0..n_valid_cells-1 has n_sp_words consecutive uint64_t words
// [[Rcpp::export(rng = false)]]
void cube_merge_shards_cpp(CharacterVector shard_paths,
                           std::string out_path,
                           double n_valid_cells,
                           int block_words = 1024) {
  const int n_sp = shard_paths.size();
  if (n_sp <= 0) stop("`shard_paths` must be non-empty.");
  if (!std::isfinite(n_valid_cells) || n_valid_cells < 0.0 ||
      n_valid_cells != std::floor(n_valid_cells) || n_valid_cells > 9007199254740991.0) {
    stop("`n_valid_cells` must be a non-negative finite integer.");
  }
  if (block_words < 1) stop("`block_words` must be a positive integer.");
  const uint64_t nc = static_cast<uint64_t>(std::llround(n_valid_cells));
  const uint64_t in_total_words = (nc + 63ULL) >> 6;
  const size_t n_sp_words = static_cast<size_t>((n_sp + 63) / 64);

  std::vector<std::ifstream> fins(static_cast<size_t>(n_sp));
  for (int s = 0; s < n_sp; ++s) {
    std::string p = as<std::string>(shard_paths[s]);
    fins[static_cast<size_t>(s)].open(fesm_utf8_path(p), std::ios::binary);
    if (!fins[static_cast<size_t>(s)]) stop("Failed to open shard file: " + p);
  }

  std::ofstream fout(fesm_utf8_path(out_path), std::ios::binary | std::ios::trunc);
  if (!fout) stop("Failed to open output esm_cube binary: " + out_path);

  const uint64_t blk_w = static_cast<uint64_t>(std::max(1, block_words));
  std::vector<uint64_t> in_buf(static_cast<size_t>(blk_w));
  std::vector<uint64_t> out_buf;

  for (uint64_t w0 = 0; w0 < in_total_words; w0 += blk_w) {
    uint64_t w_cnt = std::min(blk_w, in_total_words - w0);
    uint64_t cell_start = w0 << 6;
    uint64_t cell_cnt   = std::min(w_cnt << 6, nc - cell_start);

    out_buf.assign(static_cast<size_t>(cell_cnt) * n_sp_words, 0ULL);

    for (int s = 0; s < n_sp; ++s) {
      fins[static_cast<size_t>(s)].read(
        reinterpret_cast<char*>(in_buf.data()),
        static_cast<std::streamsize>(w_cnt * sizeof(uint64_t))
      );
      if (!fins[static_cast<size_t>(s)]) stop("Unexpected EOF while reading shard file.");
      const size_t sw = static_cast<size_t>(s >> 6);
      const uint64_t sbit = 1ULL << (static_cast<uint64_t>(s) & 63ULL);

      for (uint64_t bw = 0; bw < w_cnt; ++bw) {
        uint64_t word = in_buf[static_cast<size_t>(bw)];
        if (word == 0ULL) continue;
        uint64_t base_c = bw << 6;
        while (word != 0ULL) {
          #if defined(__GNUC__) || defined(__clang__)
          unsigned bit_pos = static_cast<unsigned>(__builtin_ctzll(word));
          #else
          unsigned bit_pos = 0;
          uint64_t tmp = word;
          while ((tmp & 1ULL) == 0ULL) { tmp >>= 1; ++bit_pos; }
          #endif
          uint64_t local_c = base_c + static_cast<uint64_t>(bit_pos);
          if (local_c < cell_cnt) {
            out_buf[static_cast<size_t>(local_c) * n_sp_words + sw] |= sbit;
          }
          word &= (word - 1ULL);
        }
      }
    }

    fout.write(reinterpret_cast<const char*>(out_buf.data()),
               static_cast<std::streamsize>(out_buf.size() * sizeof(uint64_t)));
    if (!fout) stop("Failed writing merged esm_cube block.");
  }
}

// [[Rcpp::export(rng = false)]]
IntegerMatrix cube_read_species_cpp(std::string bin_path,
                                    double n_valid_cells,
                                    int n_species,
                                    IntegerVector sp_idx_1based) {
  if (!std::isfinite(n_valid_cells) || n_valid_cells < 0.0 ||
      n_valid_cells != std::floor(n_valid_cells) ||
      n_valid_cells > static_cast<double>(std::numeric_limits<int>::max())) {
    stop("`n_valid_cells` must be a non-negative finite integer within matrix row limits.");
  }
  if (n_species < 1) stop("`n_species` must be a positive integer.");
  const size_t nc = static_cast<size_t>(std::llround(n_valid_cells));
  const size_t n_sp_words = static_cast<size_t>((n_species + 63) / 64);
  const int k = sp_idx_1based.size();

  std::vector<size_t> sw(static_cast<size_t>(k));
  std::vector<uint64_t> smask(static_cast<size_t>(k));
  for (int j = 0; j < k; ++j) {
    if (sp_idx_1based[j] == NA_INTEGER) stop("NA species index in cube_read_species_cpp.");
    int s0 = sp_idx_1based[j] - 1;
    if (s0 < 0 || s0 >= n_species) stop("Species index out of range in cube_read_species_cpp.");
    sw[static_cast<size_t>(j)] = static_cast<size_t>(s0 >> 6);
    smask[static_cast<size_t>(j)] = 1ULL << (static_cast<uint64_t>(s0) & 63ULL);
  }

  std::ifstream fin(fesm_utf8_path(bin_path), std::ios::binary);
  if (!fin) stop("Failed to open esm_cube binary: " + bin_path);

  IntegerMatrix out(static_cast<int>(nc), k);
  int* pout = INTEGER(out);

  const size_t blk_cells = 65536;
  std::vector<uint64_t> buf(blk_cells * n_sp_words);

  for (size_t c0 = 0; c0 < nc; c0 += blk_cells) {
    size_t cnt = std::min(blk_cells, nc - c0);
    fin.read(reinterpret_cast<char*>(buf.data()),
             static_cast<std::streamsize>(cnt * n_sp_words * sizeof(uint64_t)));
    if (!fin) stop("Unexpected EOF while reading esm_cube binary: " + bin_path);

    for (int j = 0; j < k; ++j) {
      int* col = pout + static_cast<size_t>(j) * nc + c0;
      size_t wj = sw[static_cast<size_t>(j)];
      uint64_t mj = smask[static_cast<size_t>(j)];
      for (size_t i = 0; i < cnt; ++i) {
        col[i] = (buf[i * n_sp_words + wj] & mj) ? 1 : 0;
      }
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
IntegerVector cube_richness_cpp(std::string bin_path,
                                double n_valid_cells,
                                int n_species,
                                Nullable<IntegerVector> sp_idx_1based = R_NilValue) {
  if (!std::isfinite(n_valid_cells) || n_valid_cells < 0.0 ||
      n_valid_cells != std::floor(n_valid_cells) ||
      n_valid_cells > static_cast<double>(std::numeric_limits<int>::max())) {
    stop("`n_valid_cells` must be a non-negative finite integer within vector length limits.");
  }
  if (n_species < 1) stop("`n_species` must be a positive integer.");
  const size_t nc = static_cast<size_t>(std::llround(n_valid_cells));
  const size_t n_sp_words = static_cast<size_t>((n_species + 63) / 64);

  std::vector<uint64_t> word_mask(n_sp_words, 0ULL);
  if (sp_idx_1based.isNull()) {
    for (int s = 0; s < n_species; ++s) {
      word_mask[static_cast<size_t>(s >> 6)] |= (1ULL << (static_cast<uint64_t>(s) & 63ULL));
    }
  } else {
    IntegerVector sp = sp_idx_1based.get();
    for (int j = 0; j < sp.size(); ++j) {
      if (sp[j] == NA_INTEGER) stop("NA species index in cube_richness_cpp.");
      int s0 = sp[j] - 1;
      if (s0 < 0 || s0 >= n_species) stop("Species index out of range in cube_richness_cpp.");
      word_mask[static_cast<size_t>(s0 >> 6)] |= (1ULL << (static_cast<uint64_t>(s0) & 63ULL));
    }
  }

  std::ifstream fin(fesm_utf8_path(bin_path), std::ios::binary);
  if (!fin) stop("Failed to open esm_cube binary: " + bin_path);

  IntegerVector out(static_cast<int>(nc));
  int* pout = INTEGER(out);

  const size_t blk_cells = 65536;
  std::vector<uint64_t> buf(blk_cells * n_sp_words);

  for (size_t c0 = 0; c0 < nc; c0 += blk_cells) {
    size_t cnt = std::min(blk_cells, nc - c0);
    fin.read(reinterpret_cast<char*>(buf.data()),
             static_cast<std::streamsize>(cnt * n_sp_words * sizeof(uint64_t)));
    if (!fin) stop("Unexpected EOF while reading esm_cube binary: " + bin_path);

    for (size_t i = 0; i < cnt; ++i) {
      const uint64_t* row = buf.data() + i * n_sp_words;
      int sr = 0;
      for (size_t w = 0; w < n_sp_words; ++w) {
        sr += popcount64(row[w] & word_mask[w]);
      }
      pout[c0 + i] = sr;
    }
  }
  return out;
}
