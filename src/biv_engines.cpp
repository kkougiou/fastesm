#include <Rcpp.h>
#include <memory>
#include "biv_svm_gaussian.h"
#include "biv_surface.h"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <exception>
#include <vector>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

// Portable IEEE-754 double-double (~106-bit significand) for prefix-sum
// cancellation control across x86-64 (80-bit long double) and ARM64 (64-bit).
struct ImosDoubleDouble {
  double hi = 0.0;
  double lo = 0.0;

  static inline void two_sum(double a, double b, double& s, double& e) noexcept {
    s = a + b;
    const double v = s - a;
    e = (a - (s - v)) + (b - v);
  }

  ImosDoubleDouble() noexcept = default;
  explicit ImosDoubleDouble(double x) noexcept : hi(x), lo(0.0) {}

  inline ImosDoubleDouble& operator+=(double b) noexcept {
    double s = 0.0, e = 0.0;
    two_sum(hi, b, s, e);
    const double l = lo + e;
    two_sum(s, l, hi, lo);
    return *this;
  }

  inline ImosDoubleDouble& operator-=(double b) noexcept {
    return (*this += -b);
  }

  inline ImosDoubleDouble& operator+=(const ImosDoubleDouble& b) noexcept {
    double s = 0.0, e = 0.0;
    two_sum(hi, b.hi, s, e);
    double t = 0.0, f = 0.0;
    two_sum(lo, b.lo, t, f);
    e += t;
    two_sum(s, e, s, e);
    e += f;
    two_sum(s, e, hi, lo);
    return *this;
  }

  inline double to_double() const noexcept {
    return hi + lo;
  }
};

inline int resolve_omp_threads(int n_threads, std::size_t work_items, std::size_t min_items = 4096) {
#ifdef _OPENMP
  if (n_threads > 1 && work_items >= min_items) return n_threads;
#else
  (void)n_threads;
  (void)work_items;
  (void)min_items;
#endif
  return 1;
}

// Generic fused multi-pair, multi-scenario evaluator supporting:
//   agg_mode: 0 = weighted_mean, 1 = committee, 2 = median, 3 = mean (unweighted)
//   return_sd: weighted (or unweighted for agg_mode == 3) population SD across pairs
//   return_pair_mat: if true, returns (N*S) x K matrix of per-pair predictions (for hybrid factor combine)
template <typename EvalPairFn>
List eval_biv_esm_generic(const List& var_mats,
                          const IntegerVector& v1_idx0,
                          const IntegerVector& v2_idx0,
                          const NumericVector& weights,
                          const NumericVector& pair_thresholds,
                          int agg_mode,
                          bool return_sd,
                          bool return_pair_mat,
                          int n_threads,
                          EvalPairFn eval_pair) {
  const int K = v1_idx0.size();
  const int V = var_mats.size();
  if (V == 0 || K == 0) {
    stop("`var_mats` and pair indices must be non-empty.");
  }
  if (v2_idx0.size() != K || weights.size() != K) {
    stop("`v1_idx0`, `v2_idx0`, and `weights` must have identical length.");
  }
  NumericMatrix m0 = var_mats[0];
  const int N = m0.nrow();
  const int S = m0.ncol();
  const std::size_t total = static_cast<std::size_t>(N) * static_cast<std::size_t>(S);
  if (return_pair_mat && total > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    stop("`return_pair_mat = TRUE` exceeds 32-bit R matrix row limit.");
  }

  if (agg_mode < 0 || agg_mode > 3) {
    stop("`agg_mode` must be between 0 and 3.");
  }
  if (pair_thresholds.size() != 0 && pair_thresholds.size() != K) {
    stop("`pair_thresholds` must be empty or match the number of pairs.");
  }
  std::vector<NumericMatrix> kept_mats;
  kept_mats.reserve(V);
  std::vector<const double*> vptrs(V);
  for (int v = 0; v < V; ++v) {
    NumericMatrix mv = as<NumericMatrix>(var_mats[v]);
    if (mv.nrow() != N || mv.ncol() != S) {
      stop("All matrices in `var_mats` must share identical dimensions.");
    }
    kept_mats.push_back(mv);
    vptrs[v] = REAL(kept_mats.back());
  }
  const int* v1p = INTEGER(v1_idx0);
  const int* v2p = INTEGER(v2_idx0);
  for (int k = 0; k < K; ++k) {
    if (v1p[k] < 0 || v1p[k] >= V || v2p[k] < 0 || v2p[k] >= V) {
      stop("Pair variable index out of bounds for `var_mats`.");
    }
  }
  const double* wp = REAL(weights);
  const bool has_thr = (pair_thresholds.size() == K);
  const double* tp = has_thr ? REAL(pair_thresholds) : nullptr;

  std::vector<double> eff_w(K, 1.0);
  double wsum = 0.0;
  for (int k = 0; k < K; ++k) {
    double wk = (agg_mode == 3) ? 1.0 : wp[k];
    if (!std::isfinite(wk) || wk < 0.0) wk = 0.0;
    eff_w[k] = wk;
    wsum += wk;
  }
  const double inv_wsum = (wsum > 0.0) ? (1.0 / wsum) : 0.0;

  NumericMatrix pred_mat(N, S);
  double* optr = REAL(pred_mat);
  NumericMatrix sd_mat = return_sd ? NumericMatrix(N, S) : NumericMatrix(0, 0);
  double* sptr = return_sd ? REAL(sd_mat) : nullptr;
  NumericMatrix pair_mat = return_pair_mat ? NumericMatrix(static_cast<int>(total), K) : NumericMatrix(0, 0);
  double* pptr = return_pair_mat ? REAL(pair_mat) : nullptr;

  const int eff_t = resolve_omp_threads(n_threads, total, 4096);
  std::vector<std::vector<double>> vals_pool(
    static_cast<std::size_t>(eff_t), std::vector<double>(static_cast<std::size_t>(K)));
  std::vector<std::vector<std::pair<double, double>>> wvals_pool(
    static_cast<std::size_t>(eff_t),
    std::vector<std::pair<double, double>>(agg_mode == 2 ? static_cast<std::size_t>(K) : 0U));

#ifdef _OPENMP
  #pragma omp parallel num_threads(eff_t) if(eff_t > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double>& vals = vals_pool[static_cast<std::size_t>(tid)];
    std::vector<std::pair<double, double>>& wvals = wvals_pool[static_cast<std::size_t>(tid)];

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (std::ptrdiff_t idx_s = 0; idx_s < static_cast<std::ptrdiff_t>(total); ++idx_s) {
      const std::size_t idx = static_cast<std::size_t>(idx_s);
      bool any_na = false;
      for (int k = 0; k < K; ++k) {
        const double a = vptrs[v1p[k]][idx];
        const double b = vptrs[v2p[k]][idx];
        if (!std::isfinite(a) || !std::isfinite(b)) {
          any_na = true;
          break;
        }
        double pk = eval_pair(k, a, b);
        if (!std::isfinite(pk)) {
          any_na = true;
          break;
        }
        vals[k] = pk;
      }

      if (any_na || wsum <= 0.0) {
        optr[idx] = NA_REAL;
        if (return_sd) sptr[idx] = NA_REAL;
        if (return_pair_mat) {
          for (int k = 0; k < K; ++k) {
            pptr[idx + static_cast<std::size_t>(k) * total] = NA_REAL;
          }
        }
        continue;
      }

      if (return_pair_mat) {
        for (int k = 0; k < K; ++k) {
          pptr[idx + static_cast<std::size_t>(k) * total] = vals[k];
        }
      }

      if (agg_mode == 0 || agg_mode == 3) {
        double mean_val = 0.0;
        for (int k = 0; k < K; ++k) mean_val += eff_w[k] * vals[k];
        mean_val *= inv_wsum;
        optr[idx] = mean_val;
        if (return_sd) {
          double m2 = 0.0;
          for (int k = 0; k < K; ++k) {
            double d = vals[k] - mean_val;
            m2 += eff_w[k] * d * d;
          }
          sptr[idx] = std::sqrt(std::max(0.0, m2 * inv_wsum));
        }
      } else if (agg_mode == 1) {
        double comm = 0.0;
        for (int k = 0; k < K; ++k) {
          double thr = has_thr ? tp[k] : 0.5;
          double ind = (vals[k] >= thr) ? 1.0 : 0.0;
          comm += eff_w[k] * ind;
        }
        comm *= inv_wsum;
        optr[idx] = comm;
        if (return_sd) {
          double m2 = 0.0;
          for (int k = 0; k < K; ++k) {
            double thr = has_thr ? tp[k] : 0.5;
            double ind = (vals[k] >= thr) ? 1.0 : 0.0;
            double d = ind - comm;
            m2 += eff_w[k] * d * d;
          }
          sptr[idx] = std::sqrt(std::max(0.0, m2 * inv_wsum));
        }
      } else {
        // agg_mode == 2: weighted median
        for (int k = 0; k < K; ++k) wvals[k] = {vals[k], eff_w[k]};
        std::sort(wvals.begin(), wvals.end(),
                  [](const std::pair<double, double>& lhs, const std::pair<double, double>& rhs) {
                    return lhs.first < rhs.first;
                  });
        const double half_w = 0.5 * wsum;
        const double tie_tol = 1e-14 * std::max(1.0, half_w);
        double cum = 0.0;
        double med = wvals.back().first;
        for (int k = 0; k < K; ++k) {
          cum += wvals[k].second;
          if (cum >= half_w - tie_tol) {
            if (std::abs(cum - half_w) <= tie_tol && k + 1 < K) {
              int nxt = k + 1;
              while (nxt < K && wvals[nxt].second <= 0.0) ++nxt;
              med = (nxt < K) ? (0.5 * (wvals[k].first + wvals[nxt].first)) : wvals[k].first;
            } else {
              med = wvals[k].first;
            }
            break;
          }
        }
        optr[idx] = med;
        if (return_sd) {
          double mean_val = 0.0;
          for (int k = 0; k < K; ++k) mean_val += eff_w[k] * vals[k];
          mean_val *= inv_wsum;
          double m2 = 0.0;
          for (int k = 0; k < K; ++k) {
            double d = vals[k] - mean_val;
            m2 += eff_w[k] * d * d;
          }
          sptr[idx] = std::sqrt(std::max(0.0, m2 * inv_wsum));
        }
      }
    }
  }

  // Construct all requested fields together to avoid growing a named R list.
  if (return_sd && return_pair_mat) {
    return List::create(Named("predictions") = pred_mat, Named("sd") = sd_mat,
                        Named("pair_mat") = pair_mat);
  }
  if (return_sd) return List::create(Named("predictions") = pred_mat, Named("sd") = sd_mat);
  if (return_pair_mat) {
    return List::create(Named("predictions") = pred_mat, Named("pair_mat") = pair_mat);
  }
  return List::create(Named("predictions") = pred_mat);
}

bool solve_spd_small(int p, double* A, double* b) {
  for (int i = 0; i < p; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = A[i * p + j];
      for (int k = 0; k < j; ++k) s -= A[i * p + k] * A[j * p + k];
      if (i == j) {
        if (s <= 1e-14) return false;
        A[i * p + i] = std::sqrt(s);
      } else {
        A[i * p + j] = s / A[j * p + j];
      }
    }
  }
  for (int i = 0; i < p; ++i) {
    double s = b[i];
    for (int k = 0; k < i; ++k) s -= A[i * p + k] * b[k];
    b[i] = s / A[i * p + i];
  }
  for (int i = p - 1; i >= 0; --i) {
    double s = b[i];
    for (int k = i + 1; k < p; ++k) s -= A[k * p + i] * b[k];
    b[i] = s / A[i * p + i];
  }
  return true;
}

struct Smooth1D {
  std::vector<double> knots;
  std::vector<double> inv_h, c0, c1, c2, c3;
  int m = 0;

  inline double eval(double x) const {
    if (m <= 0) return c0.empty() ? 0.0 : c0[0];
    int j;
    double u;
    if (x <= knots[0]) {
      j = 0;
      u = x - knots[0];
    } else if (x >= knots[m - 1]) {
      j = m;
      u = x - knots[m - 1];
    } else {
      int lo = 0, hi = m - 1;
      while (hi - lo > 1) {
        int mid = (lo + hi) >> 1;
        if (x < knots[mid]) hi = mid; else lo = mid;
      }
      j = lo + 1;
      u = x - knots[lo];
    }
    const double t = u * inv_h[j];
    return c0[j] + t * (c1[j] + t * (c2[j] + t * c3[j]));
  }
};

struct CompiledANN {
  int H = 0;
  bool skip = false;
  bool linout = false;
  double b2 = 0.0, ws1 = 0.0, ws2 = 0.0;
  std::vector<double> b1, w11, w12, w2;

  static inline double nnet_sigmoid(double sum) {
    if (sum < -15.0) return 0.0;
    if (sum > 15.0) return 1.0;
    return 1.0 / (1.0 + std::exp(-sum));
  }

  inline double eval(double x1, double x2) const {
    double eta = b2;
    if (skip) eta += ws1 * x1 + ws2 * x2;
    for (int h = 0; h < H; ++h) {
      double z = b1[h] + w11[h] * x1 + w12[h] * x2;
      eta += w2[h] * nnet_sigmoid(z);
    }
    return linout ? eta : nnet_sigmoid(eta);
  }
};

struct CompiledGBM {
  int mode = 0; // 0 = 2D IMOS grid lookup, 1 = flat C++ tree-walk fallback
  double initF = 0.0;
  // Mode 0 (IMOS grid)
  std::vector<double> tx, ty, grid;
  int nx1 = 0, ny1 = 0;
  // Mode 1 (flat tree walk)
  int n_trees = 0;
  std::vector<int> tree_offsets, split_var, left_node, right_node;
  std::vector<double> split_pred;

  inline double eval(double x1, double x2) const {
    double eta;
    if (mode == 0) {
      if (nx1 < 1 || ny1 < 1 || grid.size() < static_cast<std::size_t>(nx1) * static_cast<std::size_t>(ny1)) {
        return NA_REAL;
      }
      int ix = static_cast<int>(std::upper_bound(tx.begin(), tx.end(), x1) - tx.begin());
      int iy = static_cast<int>(std::upper_bound(ty.begin(), ty.end(), x2) - ty.begin());
      if (ix >= nx1) ix = nx1 - 1;
      if (iy >= ny1) iy = ny1 - 1;
      eta = grid[static_cast<std::size_t>(ix) * static_cast<std::size_t>(ny1) + static_cast<std::size_t>(iy)];
    } else {
      eta = initF;
      const int total_nodes = static_cast<int>(split_var.size());
      for (int t = 0; t < n_trees; ++t) {
        int off = tree_offsets[t];
        int end_off = (t + 1 < n_trees) ? tree_offsets[t + 1] : total_nodes;
        int tree_len = end_off - off;
        if (off < 0 || tree_len < 1 || end_off > total_nodes) return NA_REAL;
        int node = 0;
        int steps = 0;
        while (true) {
          if (node < 0 || node >= tree_len || steps >= tree_len) return NA_REAL;
          ++steps;
          int sv = split_var[off + node];
          if (sv < 0) {
            eta += split_pred[off + node];
            break;
          }
          double x = (sv == 0) ? x1 : x2;
          node = (x < split_pred[off + node]) ? left_node[off + node] : right_node[off + node];
        }
      }
    }
    return 1.0 / (1.0 + std::exp(-eta));
  }
};

struct CompiledMaxnet {
  bool clamp = true;
  int out_type = 0; // 0 = cloglog, 1 = logistic, 2 = exponential, 3 = link
  double alpha = 0.0, entropy = 0.0;
  double vmin0 = 0.0, vmax0 = 0.0, vmin1 = 0.0, vmax1 = 0.0;
  int F = 0;
  std::vector<int> ftype, fvar;
  std::vector<double> beta, p1, p2, fmin, fmax;

  inline double eval(double x0, double x1) const {
    if (clamp) {
      if (x0 < vmin0) x0 = vmin0; else if (x0 > vmax0) x0 = vmax0;
      if (x1 < vmin1) x1 = vmin1; else if (x1 > vmax1) x1 = vmax1;
    }
    double link = alpha;
    for (int j = 0; j < F; ++j) {
      int ft = ftype[j];
      double x = (fvar[j] == 0) ? x0 : x1;
      double val;
      if (ft == 0) {
        val = x;
      } else if (ft == 1) {
        val = x * x;
      } else if (ft == 2) {
        val = x0 * x1;
      } else if (ft == 3) {
        double denom = p2[j] - p1[j];
        val = (denom > 0.0) ? ((x - p1[j]) / denom) : 0.0;
        if (val < 0.0) val = 0.0; else if (val > 1.0) val = 1.0;
      } else {
        val = (x >= p1[j]) ? 1.0 : 0.0;
      }
      if (clamp) {
        if (val < fmin[j]) val = fmin[j];
        else if (val > fmax[j]) val = fmax[j];
      }
      link += beta[j] * val;
    }
    if (out_type == 0) return 1.0 - std::exp(-std::exp(entropy + link));
    if (out_type == 1) return 1.0 / (1.0 + std::exp(-entropy - link));
    if (out_type == 2) return std::exp(link);
    return link;
  }
};

enum class GlmStop { not_run, converged, iteration_limit, linear_solve_failed,
                     nonfinite_step, line_search_failed };

const char* glm_stop_label(GlmStop status) {
  switch (status) {
    case GlmStop::not_run: return "not_run";
    case GlmStop::converged: return "converged";
    case GlmStop::iteration_limit: return "iteration_limit";
    case GlmStop::linear_solve_failed: return "linear_solve_failed";
    case GlmStop::nonfinite_step: return "nonfinite_step";
    case GlmStop::line_search_failed: return "line_search_failed";
  }
  return "unknown";
}

// Shared Cholesky-IRLS fitter for numeric full and cross-validation fits.
inline GlmStop fit_one_biv_glm(const double* x1,
                            const double* x2,
                            const double* yptr,
                            const double* wptr,
                            int n,
                            int poly,
                            bool inter,
                            int max_iter,
                            double tol,
                            double ridge,
                            double beta[6]) {
  const int p = (poly == 2 ? (inter ? 6 : 5) : (inter ? 4 : 3));
  for (int j = 0; j < 6; ++j) beta[j] = 0.0;

  double sw = 0.0, swy = 0.0;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(x1[i]) || !std::isfinite(x2[i]) || !std::isfinite(yptr[i]) || !std::isfinite(wptr[i])) continue;
    sw += wptr[i];
    swy += wptr[i] * yptr[i];
  }
  double p0 = std::min(1.0 - 1e-6, std::max(1e-6, swy / std::max(1e-12, sw)));
  beta[0] = std::log(p0 / (1.0 - p0));

  auto eval_nll = [&](const double* bvec) -> double {
    double nll = 0.0;
    double r_loc[6];
    for (int i = 0; i < n; ++i) {
      double a = x1[i], b = x2[i];
      if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(yptr[i]) || !std::isfinite(wptr[i])) continue;
      r_loc[0] = 1.0; r_loc[1] = a; r_loc[2] = b;
      int idx = 3;
      if (poly == 2) { r_loc[idx++] = a * a; r_loc[idx++] = b * b; }
      if (inter)     { r_loc[idx++] = a * b; }
      double eta = 0.0;
      for (int j = 0; j < p; ++j) eta += bvec[j] * r_loc[j];
      if (!std::isfinite(eta)) return std::numeric_limits<double>::infinity();
      double l1pe = (eta > 0.0) ? (eta + std::log1p(std::exp(-eta))) : std::log1p(std::exp(eta));
      nll += wptr[i] * (l1pe - yptr[i] * eta);
    }
    if (ridge > 0.0) {
      for (int j = 1; j < p; ++j) nll += 0.5 * ridge * bvec[j] * bvec[j];
    }
    return nll;
  };

  double cur_nll = eval_nll(beta);
  double H[36], g[6], row[6], cand[6];
  for (int it = 0; it < max_iter; ++it) {
    std::fill(H, H + p * p, 0.0);
    std::fill(g, g + p, 0.0);
    for (int i = 0; i < n; ++i) {
      double a = x1[i], b = x2[i];
      if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(yptr[i]) || !std::isfinite(wptr[i])) continue;
      row[0] = 1.0; row[1] = a; row[2] = b;
      int idx = 3;
      if (poly == 2) { row[idx++] = a * a; row[idx++] = b * b; }
      if (inter)     { row[idx++] = a * b; }
      double eta = 0.0;
      for (int j = 0; j < p; ++j) eta += beta[j] * row[j];
      if (eta < -35.0) eta = -35.0;
      else if (eta > 35.0) eta = 35.0;
      double mu = 1.0 / (1.0 + std::exp(-eta));
      double wi = wptr[i] * std::max(1e-12, mu * (1.0 - mu));
      double ri = wptr[i] * (yptr[i] - mu);
      for (int j = 0; j < p; ++j) {
        double rj = row[j];
        g[j] += ri * rj;
        double w_rj = wi * rj;
        for (int l = 0; l <= j; ++l) H[j * p + l] += w_rj * row[l];
      }
    }
    for (int j = 0; j < p; ++j) {
      if (j > 0 && ridge > 0.0) {
        H[j * p + j] += ridge;
        g[j] -= ridge * beta[j];
      }
      for (int l = 0; l < j; ++l) H[l * p + j] = H[j * p + l];
    }
    double H_copy[36], g_copy[6];
    std::copy(H, H + p * p, H_copy);
    std::copy(g, g + p, g_copy);
    if (!solve_spd_small(p, H, g)) {
      bool solved = false;
      for (double damp = 1e-8; damp <= 1e2; damp *= 100.0) {
        std::copy(H_copy, H_copy + p * p, H);
        std::copy(g_copy, g_copy + p, g);
        for (int j = 0; j < p; ++j) H[j * p + j] += damp;
        if (solve_spd_small(p, H, g)) { solved = true; break; }
      }
      if (!solved) return GlmStop::linear_solve_failed;
    }
    bool finite_step = true;
    for (int j = 0; j < p; ++j) {
      if (!std::isfinite(g[j])) { finite_step = false; break; }
    }
    if (!finite_step) return GlmStop::nonfinite_step;

    double alpha_ls = 1.0;
    double best_nll = cur_nll;
    bool accepted = false;
    for (int ls = 0; ls < 25; ++ls) {
      for (int j = 0; j < p; ++j) cand[j] = beta[j] + alpha_ls * g[j];
      double try_nll = eval_nll(cand);
      if (std::isfinite(try_nll) && try_nll <= cur_nll + 1e-12 * std::max(1.0, std::abs(cur_nll))) {
        best_nll = try_nll;
        accepted = true;
        break;
      }
      alpha_ls *= 0.5;
    }
    if (!accepted) return GlmStop::line_search_failed;
    double max_step = 0.0;
    for (int j = 0; j < p; ++j) {
      double delta_j = cand[j] - beta[j];
      beta[j] = cand[j];
      max_step = std::max(max_step, std::abs(delta_j));
    }
    cur_nll = best_nll;
    if (max_step < tol) return GlmStop::converged;
  }
  return GlmStop::iteration_limit;
}

inline double eval_biv_glm_point(const double* bk, double a, double b, int poly, bool inter) {
  if (!std::isfinite(a) || !std::isfinite(b)) return NA_REAL;
  double eta = bk[0] + bk[1] * a + bk[2] * b;
  int pos = 3;
  if (poly == 2) { eta += bk[pos] * a * a + bk[pos + 1] * b * b; pos += 2; }
  if (inter)     { eta += bk[pos] * a * b; }
  double pk = 1.0 / (1.0 + std::exp(-eta));
  return std::isfinite(pk) ? pk : NA_REAL;
}

// Exact R stats::quantile(x, probs = prob, na.rm = TRUE, type = 7) with R 4.4+ fuzz = 4*eps
inline double r_quantile_type7_sorted(const std::vector<double>& xs, double prob) {
  const std::size_t m = xs.size();
  if (m == 0) return NA_REAL;
  if (m == 1) return xs[0];
  double p = prob;
  if (p < 0.0) p = 0.0;
  if (p > 1.0) p = 1.0;
  const double fuzz = 4.0 * std::numeric_limits<double>::epsilon();
  const double index = 1.0 + static_cast<double>(m - 1) * p;
  const double lo_d = std::floor(index * (1.0 + fuzz));
  const double hi_d = std::ceil(index);
  std::size_t lo = (lo_d < 1.0) ? 0U : static_cast<std::size_t>(lo_d) - 1U;
  std::size_t hi = (hi_d < 1.0) ? 0U : static_cast<std::size_t>(hi_d) - 1U;
  if (lo >= m) lo = m - 1U;
  if (hi >= m) hi = m - 1U;
  double qs = xs[lo];
  if (index > lo_d && xs[hi] != qs) {
    const double h = index - lo_d;
    qs = (1.0 - h) * qs + h * xs[hi];
  }
  return qs;
}

} // anonymous namespace

// =============================================================================
// 1. Exact C++17 Bivariate GLM (Cholesky-IRLS batch fit + fused projection)
// =============================================================================

// [[Rcpp::export(rng = false)]]
NumericMatrix fit_biv_glm_batch_cpp(const NumericMatrix& X,
                                    const NumericVector& y,
                                    const NumericVector& w_case,
                                    const IntegerVector& v1_idx0,
                                    const IntegerVector& v2_idx0,
                                    int poly = 2,
                                    bool inter = true,
                                    int max_iter = 50,
                                    double tol = 1e-12,
                                    double ridge = 0.0,
                                    int n_threads = 1) {
  const int n = X.nrow();
  const int V = X.ncol();
  const int K = v1_idx0.size();
  if (y.size() != n || w_case.size() != n) stop("`y` and `w_case` lengths must match `nrow(X)`.");
  if (v2_idx0.size() != K) stop("`v1_idx0` and `v2_idx0` must have identical length.");
  if (poly != 1 && poly != 2) stop("`poly` must be 1 or 2.");
  if (max_iter < 1) stop("`max_iter` must be >= 1.");
  if (!std::isfinite(tol) || tol <= 0.0) stop("`tol` must be finite and positive.");
  if (!std::isfinite(ridge) || ridge < 0.0) stop("`ridge` must be finite and non-negative.");
  const int p = (poly == 2 ? (inter ? 6 : 5) : (inter ? 4 : 3));
  NumericMatrix beta_out(K, p);
  const double* xptr = REAL(X);
  const double* yptr = REAL(y);
  const double* wptr = REAL(w_case);
  const int* v1p = INTEGER(v1_idx0);
  const int* v2p = INTEGER(v2_idx0);
  for (int k = 0; k < K; ++k) {
    if (v1p[k] < 0 || v1p[k] >= V || v2p[k] < 0 || v2p[k] >= V) {
      stop("Pair variable index out of bounds for `X`.");
    }
  }
  double* bout = REAL(beta_out);
  std::vector<GlmStop> stop_status(static_cast<std::size_t>(K), GlmStop::not_run);

  [[maybe_unused]] const int eff_t = resolve_omp_threads(n_threads, static_cast<std::size_t>(K), 4);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(eff_t) if(eff_t > 1)
#endif
  for (int k = 0; k < K; ++k) {
    const double* x1 = xptr + static_cast<std::size_t>(v1p[k]) * static_cast<std::size_t>(n);
    const double* x2 = xptr + static_cast<std::size_t>(v2p[k]) * static_cast<std::size_t>(n);
    double beta[6];
    stop_status[static_cast<std::size_t>(k)] =
      fit_one_biv_glm(x1, x2, yptr, wptr, n, poly, inter, max_iter, tol, ridge, beta);
    for (int j = 0; j < p; ++j) {
      bout[k + static_cast<std::size_t>(j) * static_cast<std::size_t>(K)] = beta[j];
    }
  }
  CharacterVector stop_labels(K);
  for (int k = 0; k < K; ++k) stop_labels[k] = glm_stop_label(stop_status[static_cast<std::size_t>(k)]);
  beta_out.attr("stop_status") = stop_labels;
  return beta_out;
}

// [[Rcpp::export(rng = false)]]
List predict_biv_glm_esm_cpp(const List& var_mats,
                             const NumericMatrix& beta_mat,
                             const IntegerVector& v1_idx0,
                             const IntegerVector& v2_idx0,
                             const NumericVector& weights,
                             const NumericVector& pair_thresholds,
                             int poly = 2,
                             bool inter = true,
                             int agg_mode = 0,
                             bool return_sd = false,
                             bool return_pair_mat = false,
                             int n_threads = 1) {
  const int K = v1_idx0.size();
  if (beta_mat.nrow() != K || beta_mat.ncol() < 3) {
    stop("`beta_mat` dimensions are incompatible with pair count.");
  }
  const int p = beta_mat.ncol();
  const double* bptr = REAL(beta_mat);
  std::vector<double> B(static_cast<std::size_t>(K) * 6, 0.0);
  for (int k = 0; k < K; ++k) {
    for (int j = 0; j < p && j < 6; ++j) {
      B[static_cast<std::size_t>(k) * 6 + j] = bptr[k + static_cast<std::size_t>(j) * static_cast<std::size_t>(K)];
    }
  }

  return eval_biv_esm_generic(
    var_mats, v1_idx0, v2_idx0, weights, pair_thresholds,
    agg_mode, return_sd, return_pair_mat, n_threads,
    [&B, poly, inter](int k, double a, double b) -> double {
      const double* bk = &B[static_cast<std::size_t>(k) * 6];
      double eta = bk[0] + bk[1] * a + bk[2] * b;
      int pos = 3;
      if (poly == 2) { eta += bk[pos] * a * a + bk[pos + 1] * b * b; pos += 2; }
      if (inter)     { eta += bk[pos] * a * b; }
      return 1.0 / (1.0 + std::exp(-eta));
    }
  );
}

// [[Rcpp::export(rng = false)]]
List predict_biv_surface_esm_cpp(const List& var_mats,
                                const List& surfaces,
                                const IntegerVector& v1_idx0,
                                const IntegerVector& v2_idx0,
                                const NumericVector& weights,
                                const NumericVector& pair_thresholds,
                                bool link_scale = false,
                                int agg_mode = 0,
                                bool return_sd = false,
                                bool return_pair_mat = false,
                                int n_threads = 1) {
  const int pairs = v1_idx0.size();
  if (surfaces.size() != pairs) stop("The surface count must match the pair indices.");
  std::vector<fesm_surface::Model> models;
  models.reserve(static_cast<size_t>(pairs));
  for (int k = 0; k < pairs; ++k) models.push_back(fesm_surface::parse(as<List>(surfaces[k])));
  List result = eval_biv_esm_generic(var_mats, v1_idx0, v2_idx0, weights, pair_thresholds,
    agg_mode, return_sd, return_pair_mat, n_threads,
    [&models, link_scale](int k, double x, double y) {
      return models[static_cast<size_t>(k)].evaluate(x, y, link_scale);
    });
  const bool positive_response = !link_scale && agg_mode != 1 && !models.empty() &&
    std::all_of(models.begin(), models.end(), [](const fesm_surface::Model& model) {
      return !model.logit;
    });
  if (positive_response) {
    // Fractional pair weights can underflow even if each response is positive.
    NumericMatrix predictions = result["predictions"];
    for (double& value : predictions) {
      if (value == 0.0) value = std::numeric_limits<double>::denorm_min();
    }
  }
  return result;
}

namespace {

// A small Cholesky factorisation keeps the native solvers independent of
// optional linear algebra packages and supplies the Jeffreys log determinant.
bool factor_information(std::vector<double>& lower, int columns, double& log_diagonal) {
  double max_diagonal = 0.0;
  for (int j = 0; j < columns; ++j) max_diagonal = std::max(max_diagonal, lower[j * columns + j]);
  const double rank_tolerance = max_diagonal * std::numeric_limits<double>::epsilon() * 32.0 * columns;
  log_diagonal = 0.0;
  for (int row = 0; row < columns; ++row) {
    for (int col = 0; col <= row; ++col) {
      double value = lower[row * columns + col];
      for (int j = 0; j < col; ++j) value -= lower[row * columns + j] * lower[col * columns + j];
      if (row == col) {
        if (!std::isfinite(value) || value <= rank_tolerance) return false;
        value = std::sqrt(value);
        log_diagonal += std::log(value);
      } else {
        value /= lower[col * columns + col];
      }
      lower[row * columns + col] = value;
    }
  }
  return true;
}

void solve_lower(const std::vector<double>& lower, std::vector<double>& rhs, int columns) {
  for (int i = 0; i < columns; ++i) {
    for (int j = 0; j < i; ++j) rhs[i] -= lower[i * columns + j] * rhs[j];
    rhs[i] /= lower[i * columns + i];
  }
}

void solve_information(const std::vector<double>& lower, std::vector<double>& rhs, int columns) {
  solve_lower(lower, rhs, columns);
  for (int i = columns - 1; i >= 0; --i) {
    for (int j = i + 1; j < columns; ++j) rhs[i] -= lower[j * columns + i] * rhs[j];
    rhs[i] /= lower[i * columns + i];
  }
}

struct FirthFit {
  std::vector<double> beta;
  std::string status = "rank_deficient";
  double max_score = NA_REAL;
  int iterations = 0;
};

// Reuse the three 6 x 6 factors and scratch vectors within one worker.
// Larger factor-design fits still resize to their own dimensions.
struct FirthWorkspace {
  std::vector<double> lower, candidate_lower, curvature, probabilities, variances;
  std::vector<double> candidate_probabilities, candidate_variances;
  std::vector<double> score, step, row, candidate, plus_score, minus_score, design;
  FirthWorkspace() {
    lower.reserve(36);
    candidate_lower.reserve(36);
    curvature.reserve(36);
  }
};

FirthFit solve_firth_rows(const std::vector<double>& data, int rows, int columns,
                          const double* observed, const double* weights,
                          int maxit, double maxstep, double tol, FirthWorkspace* scratch = nullptr);

FirthFit fit_firth_design(const NumericMatrix& design, const NumericVector& observed,
                          const NumericVector& weights, int maxit, double maxstep, double tol) {
  const int rows = design.nrow();
  const int columns = design.ncol();
  FirthFit fit;
  fit.beta.resize(static_cast<size_t>(columns), 0.0);
  if (columns > rows) return fit;
  std::vector<double> data(static_cast<size_t>(rows) * columns);
  for (int i = 0; i < rows; ++i) {
    for (int j = 0; j < columns; ++j) {
      const double value = design(i, j);
      if (!std::isfinite(value)) stop("Firth design columns must be finite.");
      data[static_cast<size_t>(i) * columns + j] = value;
    }
  }
  return solve_firth_rows(data, rows, columns, observed.begin(), weights.begin(), maxit, maxstep, tol);
}

FirthFit solve_firth_rows(const std::vector<double>& data, int rows, int columns,
                          const double* observed, const double* weights,
                          int maxit, double maxstep, double tol, FirthWorkspace* scratch) {
  FirthFit fit;
  fit.beta.resize(static_cast<size_t>(columns), 0.0);
  if (columns > rows) return fit;
  std::unique_ptr<FirthWorkspace> local;
  if (!scratch) {
    local.reset(new FirthWorkspace());
    scratch = local.get();
  }
  auto& probabilities = scratch->probabilities;
  probabilities.resize(rows);
  auto& variances = scratch->variances;
  variances.resize(rows);
  auto& candidate_probabilities = scratch->candidate_probabilities;
  candidate_probabilities.resize(rows);
  auto& candidate_variances = scratch->candidate_variances;
  candidate_variances.resize(rows);
  auto& score = scratch->score;
  score.resize(columns);
  auto& step = scratch->step;
  step.resize(columns);
  auto& row = scratch->row;
  row.resize(columns);
  auto& candidate = scratch->candidate;
  candidate.resize(columns);
  auto& plus_score = scratch->plus_score;
  plus_score.resize(columns);
  auto& minus_score = scratch->minus_score;
  minus_score.resize(columns);
  auto& lower = scratch->lower;
  lower.resize(static_cast<size_t>(columns) * columns);
  auto& candidate_lower = scratch->candidate_lower;
  candidate_lower.resize(static_cast<size_t>(columns) * columns);
  auto& curvature = scratch->curvature;
  curvature.resize(columns <= 12 ? lower.size() : 0U);
  const auto evaluate = [&](const std::vector<double>& beta, std::vector<double>& factor,
                            std::vector<double>& probabilities_out, std::vector<double>& variances_out) {
    std::fill(factor.begin(), factor.end(), 0.0);
    double log_likelihood = 0.0;
    for (int i = 0; i < rows; ++i) {
      const double* x = data.data() + static_cast<size_t>(i) * columns;
      double eta = 0.0;
      for (int j = 0; j < columns; ++j) eta += x[j] * beta[j];
      const double tail = std::exp(-std::abs(eta));
      const double denominator = 1.0 + tail;
      const double variance = weights[i] * tail / (denominator * denominator);
      probabilities_out[i] = fesm_surface::logistic(eta);
      variances_out[i] = variance;
      const double signed_eta = observed[i] == 1.0 ? eta : -eta;
      log_likelihood -= weights[i] * (std::max(0.0, -signed_eta) + std::log1p(tail));
      for (int j = 0; j < columns; ++j) {
        for (int k = 0; k <= j; ++k) factor[j * columns + k] += variance * x[j] * x[k];
      }
    }
    double log_diagonal;
    if (!factor_information(factor, columns, log_diagonal)) {
      return -std::numeric_limits<double>::infinity();
    }
    return log_likelihood + log_diagonal;
  };
  const auto adjusted_score = [&](const std::vector<double>& factor,
                                  const std::vector<double>& fitted,
                                  const std::vector<double>& variance,
                                  std::vector<double>& result) {
    std::fill(result.begin(), result.end(), 0.0);
    for (int i = 0; i < rows; ++i) {
      const double* x = data.data() + static_cast<size_t>(i) * columns;
      std::copy(x, x + columns, row.begin());
      solve_lower(factor, row, columns);
      double leverage = 0.0;
      for (double value : row) leverage += value * value;
      leverage *= variance[i];
      const double adjusted = weights[i] * (observed[i] - fitted[i]) +
        0.5 * leverage * (1.0 - 2.0 * fitted[i]);
      for (int j = 0; j < columns; ++j) result[j] += x[j] * adjusted;
    }
    double maximum = 0.0;
    for (double value : result) maximum = std::max(maximum, std::abs(value));
    return maximum;
  };

  double objective = evaluate(fit.beta, lower, probabilities, variances);
  if (!std::isfinite(objective)) return fit;
  fit.status = "iteration_limit";
  for (int iteration = 0; iteration < maxit; ++iteration) {
    fit.max_score = adjusted_score(lower, probabilities, variances, score);
    if (fit.max_score < tol) {
      fit.status = "converged";
      return fit;
    }
    step = score;
    bool accelerated = false;
    if (iteration >= 6 && !curvature.empty()) {
      // Near a separated solution the information can differ strongly from
      // the curvature of the adjusted score. Use a central-difference Newton
      // step when that curvature is positive definite, with the same line search.
      bool valid = true;
      for (int j = 0; j < columns; ++j) {
        const double h = std::cbrt(std::numeric_limits<double>::epsilon()) * (1.0 + std::abs(fit.beta[j]));
        candidate = fit.beta;
        candidate[j] += h;
        if (!std::isfinite(evaluate(candidate, candidate_lower, candidate_probabilities, candidate_variances))) {
          valid = false;
          break;
        }
        adjusted_score(candidate_lower, candidate_probabilities, candidate_variances, plus_score);
        candidate[j] = fit.beta[j] - h;
        if (!std::isfinite(evaluate(candidate, candidate_lower, candidate_probabilities, candidate_variances))) {
          valid = false;
          break;
        }
        adjusted_score(candidate_lower, candidate_probabilities, candidate_variances, minus_score);
        for (int k = 0; k < columns; ++k) {
          curvature[k * columns + j] = (minus_score[k] - plus_score[k]) / (2.0 * h);
        }
      }
      if (valid) {
        for (int j = 0; j < columns; ++j) {
          for (int k = 0; k < j; ++k) {
            curvature[j * columns + k] = 0.5 * (curvature[j * columns + k] + curvature[k * columns + j]);
          }
        }
        double log_diagonal;
        accelerated = factor_information(curvature, columns, log_diagonal);
      }
    }
    solve_information(accelerated ? curvature : lower, step, columns);
    double step_norm = 0.0;
    for (double value : step) step_norm = std::max(step_norm, std::abs(value));
    double fraction = step_norm > maxstep ? maxstep / step_norm : 1.0;
    bool accepted = false;
    for (int halve = 0; halve < 42; ++halve) {
      for (int j = 0; j < columns; ++j) candidate[j] = fit.beta[j] + fraction * step[j];
      const double next = evaluate(candidate, candidate_lower, candidate_probabilities, candidate_variances);
      const double rounding = 8.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(objective));
      if (std::isfinite(next) && next >= objective - rounding) {
        objective = next;
        fit.beta.swap(candidate);
        lower.swap(candidate_lower);
        probabilities.swap(candidate_probabilities);
        variances.swap(candidate_variances);
        accepted = true;
        break;
      }
      fraction *= 0.5;
    }
    if (!accepted) {
      fit.status = "step_halving_limit";
      return fit;
    }
    fit.iterations = iteration + 1;
  }
  fit.max_score = adjusted_score(lower, probabilities, variances, score);
  if (fit.max_score < tol) fit.status = "converged";
  return fit;
}

void validate_firth(int rows, const NumericVector& y, const NumericVector& weights,
                    int maxit, double maxstep, double tol) {
  if (rows < 1 || y.size() != rows || weights.size() != rows || maxit < 1 ||
      !std::isfinite(maxstep) || maxstep <= 0 || !std::isfinite(tol) || tol <= 0) {
    stop("Invalid Firth sample dimensions or solver controls.");
  }
  for (int i = 0; i < rows; ++i) {
    if ((y[i] != 0.0 && y[i] != 1.0) || !std::isfinite(weights[i]) || weights[i] <= 0.0) {
      stop("Firth fitting requires binary observations and finite positive case weights.");
    }
  }
}

} // namespace

// [[Rcpp::export(rng = false)]]
List fit_biv_ppm_cpp(const NumericMatrix& X, const NumericVector& y,
                     const NumericVector& quadrature, const NumericVector& offset,
                     int poly, bool inter, double lambda) {
  const int n = X.nrow();
  if (n < 1 || X.ncol() != 2 || y.size() != n || quadrature.size() != n ||
      offset.size() != n || (poly != 1 && poly != 2) ||
      !std::isfinite(lambda) || lambda < 0.0) {
    stop("Invalid bivariate point-process inputs.");
  }
  std::vector<double> log_exposure(n);
  double events = 0.0;
  double max_exposure = -std::numeric_limits<double>::infinity();
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(y[i]) || y[i] < 0.0 || !std::isfinite(quadrature[i]) ||
        quadrature[i] <= 0.0 || !std::isfinite(offset[i])) {
      stop("Point-process observations must be finite and non-negative with positive quadrature weights and finite offsets.");
    }
    events += y[i];
    log_exposure[i] = std::log(quadrature[i]) + offset[i];
    max_exposure = std::max(max_exposure, log_exposure[i]);
  }
  if (!(events > 0.0) || !std::isfinite(events) || !std::isfinite(max_exposure)) {
    stop("The point process requires at least one event and finite total exposure.");
  }

  NumericMatrix z(n, 2);
  NumericVector center(2), scale(2);
  fesm_surface::standardise(X, z, center, scale);
  std::vector<int> terms{0, 1, 2};
  if (poly == 2) terms.insert(terms.end(), {3, 4});
  if (inter) terms.push_back(5);
  const int p = static_cast<int>(terms.size());
  std::vector<double> design(static_cast<size_t>(n) * p);
  for (int i = 0; i < n; ++i) {
    const double a = z(i, 0), b = z(i, 1);
    const std::array<double, 6> features{{1.0, a, b, a * a, b * b, a * b}};
    for (int j = 0; j < p; ++j) design[static_cast<size_t>(i) * p + j] = features[terms[j]];
  }
  double exposure = 0.0;
  for (double value : log_exposure) exposure += std::exp(value - max_exposure);
  std::vector<double> beta(p, 0.0), next_beta(beta), score(p), step(p);
  std::vector<double> information(static_cast<size_t>(p) * p);
  beta[0] = std::log(events) - max_exposure - std::log(exposure);

  const auto evaluate = [&](const std::vector<double>& coefficients, bool derivatives) {
    if (derivatives) {
      std::fill(score.begin(), score.end(), 0.0);
      std::fill(information.begin(), information.end(), 0.0);
    }
    double objective = 0.0;
    for (int i = 0; i < n; ++i) {
      const double* row = design.data() + static_cast<size_t>(i) * p;
      double eta = 0.0;
      for (int j = 0; j < p; ++j) eta += row[j] * coefficients[j];
      const double mean = std::exp(eta + log_exposure[i]);
      if (!std::isfinite(mean) || !std::isfinite(eta)) {
        return -std::numeric_limits<double>::infinity();
      }
      objective += y[i] * eta - mean;
      if (!derivatives) continue;
      for (int j = 0; j < p; ++j) {
        score[j] += row[j] * (y[i] - mean);
        for (int k = 0; k <= j; ++k) information[j * p + k] += mean * row[j] * row[k];
      }
    }
    for (int j = 1; j < p; ++j) {
      objective -= 0.5 * lambda * coefficients[j] * coefficients[j];
      if (derivatives) {
        score[j] -= lambda * coefficients[j];
        information[j * p + j] += lambda;
      }
    }
    return objective;
  };

  const double tolerance = 1e-10 * std::max(1.0, events);
  std::string status = "iteration_limit";
  for (int iteration = 0; iteration < 100; ++iteration) {
    const double objective = evaluate(beta, true);
    if (!std::isfinite(objective)) stop("The point-process likelihood is not finite.");
    double score_norm = 0.0;
    for (double value : score) score_norm = std::max(score_norm, std::abs(value));
    if (score_norm < tolerance) {
      status = "converged";
      break;
    }
    double log_diagonal;
    if (!factor_information(information, p, log_diagonal)) {
      stop("The point-process information is rank deficient. Use a positive ridge penalty.");
    }
    step = score;
    solve_information(information, step, p);
    double max_step = 0.0;
    for (double value : step) max_step = std::max(max_step, std::abs(value));
    double fraction = max_step > 5.0 ? 5.0 / max_step : 1.0;
    bool accepted = false;
    for (int half = 0; half < 42; ++half) {
      for (int j = 0; j < p; ++j) next_beta[j] = beta[j] + fraction * step[j];
      const double next = evaluate(next_beta, false);
      const double rounding = 8.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(objective));
      if (std::isfinite(next) && next >= objective - rounding) {
        beta.swap(next_beta);
        accepted = true;
        break;
      }
      fraction *= 0.5;
    }
    if (!accepted) {
      status = "step_halving_limit";
      break;
    }
  }
  NumericVector coefficients(6, 0.0);
  for (int j = 0; j < p; ++j) coefficients[terms[j]] = beta[j];
  return List::create(_["beta"] = coefficients, _["center"] = center, _["scale"] = scale,
                      _["response"] = "exp", _["status"] = status);
}

namespace {

struct QdaMoments {
  long double total_weight = 0.0, square_weight = 0.0;
  long double mean_x = 0.0, mean_y = 0.0;
  long double xx = 0.0, xy = 0.0, yy = 0.0;

  void observe(double x, double y, double weight) {
    total_weight += weight;
    square_weight += static_cast<long double>(weight) * weight;
    const long double dx = x - mean_x, dy = y - mean_y;
    const long double fraction = weight / total_weight;
    mean_x += fraction * dx;
    mean_y += fraction * dy;
    xx += weight * dx * (x - mean_x);
    xy += weight * dx * (y - mean_y);
    yy += weight * dy * (y - mean_y);
  }
};

struct QdaClass {
  std::array<double, 2> mean;
  std::array<double, 4> covariance;
  std::array<double, 2> eigenvalues;
  long double px, py, pxy, log_determinant;
};

QdaClass regularise_qda(const QdaMoments& moments, double shrink, double floor) {
  if (!(moments.total_weight > 0)) stop("QDA needs a presence sample and, in posterior mode, a background sample.");
  const long double denominator = moments.total_weight - moments.square_weight / moments.total_weight;
  const long double a0 = denominator > 0 ? std::max(0.0L, moments.xx / denominator) : 0.0L;
  const long double b0 = denominator > 0 ? moments.xy / denominator : 0.0L;
  const long double d0 = denominator > 0 ? std::max(0.0L, moments.yy / denominator) : 0.0L;
  const long double a = (1.0L - shrink) * a0 + shrink * std::max(a0, static_cast<long double>(floor));
  const long double b = (1.0L - shrink) * b0;
  const long double d = (1.0L - shrink) * d0 + shrink * std::max(d0, static_cast<long double>(floor));
  const long double middle = (a + d) / 2.0L;
  const long double radius = std::hypot((a - d) / 2.0L, b);
  const long double high = middle + radius;
  const long double low = middle - radius;
  const long double high_floored = std::max(high, static_cast<long double>(floor));
  const long double low_floored = std::max(low, static_cast<long double>(floor));
  const long double high_x = radius > 0.0L ? ((a - d) / (2.0L * radius) + 1.0L) / 2.0L : 1.0L;
  const long double high_xy = radius > 0.0L ? b / (2.0L * radius) : 0.0L;
  const long double gap = high_floored - low_floored;
  const long double regular_x = low_floored + gap * high_x;
  const long double regular_xy = gap * high_xy;
  const long double regular_y = low_floored + gap * (1.0L - high_x);
  const long double inverse_high = 1.0L / high_floored;
  const long double inverse_low = 1.0L / low_floored;
  QdaClass result;
  result.mean = {{static_cast<double>(moments.mean_x), static_cast<double>(moments.mean_y)}};
  result.covariance = {{static_cast<double>(regular_x), static_cast<double>(regular_xy),
                        static_cast<double>(regular_xy), static_cast<double>(regular_y)}};
  result.eigenvalues = {{static_cast<double>(high_floored), static_cast<double>(low_floored)}};
  result.px = high_x * inverse_high + (1.0L - high_x) * inverse_low;
  result.py = (1.0L - high_x) * inverse_high + high_x * inverse_low;
  result.pxy = high_xy * (inverse_high - inverse_low);
  result.log_determinant = std::log(high_floored) + std::log(low_floored);
  return result;
}

std::array<long double, 6> qda_log_density(const QdaClass& model,
                                          const std::array<double, 2>& center) {
  const long double x = static_cast<long double>(center[0]) - model.mean[0];
  const long double y = static_cast<long double>(center[1]) - model.mean[1];
  return {{-0.5L * (model.log_determinant + model.px * x * x + 2.0L * model.pxy * x * y + model.py * y * y),
           -model.px * x - model.pxy * y, -model.py * y - model.pxy * x,
           -0.5L * model.px, -0.5L * model.py, -model.pxy}};
}

} // namespace

// [[Rcpp::export(rng = false)]]
List fit_biv_qda_cpp(const NumericMatrix& X, const NumericVector& y, const NumericVector& weights,
                     bool posterior, double shrink, double eigen_floor) {
  const int n = X.nrow();
  if (n < 1 || X.ncol() != 2 || y.size() != n || weights.size() != n ||
      !std::isfinite(shrink) || shrink < 0.0 || shrink > 1.0 ||
      !std::isfinite(eigen_floor) || eigen_floor <= 0.0) {
    stop("Invalid bivariate QDA inputs.");
  }
  QdaMoments presence, background;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(X(i, 0)) || !std::isfinite(X(i, 1)) ||
        (y[i] != 0.0 && y[i] != 1.0) || !std::isfinite(weights[i]) || weights[i] <= 0.0) {
      stop("QDA requires finite predictors, binary observations and positive finite weights.");
    }
    if (y[i] == 1) presence.observe(X(i, 0), X(i, 1), weights[i]);
    else if (posterior) background.observe(X(i, 0), X(i, 1), weights[i]);
  }
  const QdaClass positive = regularise_qda(presence, shrink, eigen_floor);
  std::array<double, 2> center = positive.mean;
  NumericVector beta(6, 0.0), scale(2, 1.0);
  List negative_details;
  if (posterior) {
    const QdaClass negative = regularise_qda(background, shrink, eigen_floor);
    for (size_t j = 0; j < center.size(); ++j) center[j] = 0.5 * positive.mean[j] + 0.5 * negative.mean[j];
    const auto p1 = qda_log_density(positive, center);
    const auto p0 = qda_log_density(negative, center);
    beta[0] = static_cast<double>(p1[0] - p0[0] + std::log(presence.total_weight / background.total_weight));
    for (size_t j = 1; j < p1.size(); ++j) beta[j] = static_cast<double>(p1[j] - p0[j]);
    negative_details = List::create(_["mean"] = wrap(negative.mean.begin(), negative.mean.end()),
                                    _["covariance"] = NumericMatrix(2, 2, negative.covariance.begin()),
                                    _["eigenvalues"] = wrap(negative.eigenvalues.begin(), negative.eigenvalues.end()));
  } else {
    beta[3] = static_cast<double>(-0.5L * positive.px);
    beta[4] = static_cast<double>(-0.5L * positive.py);
    beta[5] = static_cast<double>(-positive.pxy);
  }
  return List::create(_["beta"] = beta, _["center"] = wrap(center.begin(), center.end()), _["scale"] = scale,
                      _["response"] = posterior ? "logit" : "proximity",
                      _["presence"] = List::create(_["mean"] = wrap(positive.mean.begin(), positive.mean.end()),
                                                   _["covariance"] = NumericMatrix(2, 2, positive.covariance.begin()),
                                                   _["eigenvalues"] = wrap(positive.eigenvalues.begin(), positive.eigenvalues.end())),
                      _["background"] = negative_details);
}

// [[Rcpp::export(rng = false)]]
List fit_firth_design_cpp(const NumericMatrix& design, const NumericVector& y,
                         const NumericVector& weights, int maxit, double maxstep, double tol) {
  validate_firth(design.nrow(), y, weights, maxit, maxstep, tol);
  if (design.ncol() < 1 || design.ncol() > 4096) stop("Invalid number of Firth design columns.");
  const auto fit = fit_firth_design(design, y, weights, maxit, maxstep, tol);
  return List::create(_["beta"] = fit.beta, _["status"] = fit.status,
                      _["iterations"] = fit.iterations, _["max_score"] = fit.max_score);
}

// The serial and parallel paths share one Jeffreys score and line search.
// No R objects or R allocation are used in worker threads.
namespace {
struct FirthPairTask {
  std::vector<double> z, y, weights;
  std::array<double, 2> center, scale;
  std::vector<int> terms;
  std::string error;
  FirthFit fit;
};

void run_firth_pair(FirthPairTask& task, int poly, bool inter,
                    int maxit, double maxstep, double tol, FirthWorkspace* scratch = nullptr) {
  const int n = static_cast<int>(task.y.size());
  auto& terms = task.terms;
  terms = {0, 1, 2};
  if (poly == 2) terms.insert(terms.end(), {3, 4});
  if (inter) terms.push_back(5);
  for (;;) {
    std::vector<double> temporary;
    auto& design = scratch ? scratch->design : temporary;
    design.resize(n * terms.size());
    for (int i = 0; i < n; ++i) {
      const double a = task.z[i], b = task.z[n + i];
      const std::array<double, 6> row{{1.0, a, b, a*a, b*b, a*b}};
      for (size_t j = 0; j < terms.size(); ++j) {
        double value = row[terms[j]];
        if (!std::isfinite(value)) throw std::invalid_argument("Non-finite Firth design");
        design[i * terms.size() + j] = value;
      }
    }
    task.fit = solve_firth_rows(design, n, terms.size(), task.y.data(),
                                task.weights.data(), maxit, maxstep, tol, scratch);
    if (task.fit.status != "rank_deficient" || terms.size() == 3U) return;
    if (terms.back() == 5) terms.pop_back();
    else terms.resize(3U);
  }
}
}

namespace {
struct FirthFold {
  std::vector<int> train, test, positive;
  int ones = 0;
  bool valid() const {
    return !test.empty() && ones > 0 && static_cast<size_t>(ones) < train.size();
  }
};

struct FirthFrame {
  int n;
  std::vector<double> x, y, eval;
  std::vector<FirthFold> folds;
  std::vector<std::array<int, 2>> pairs;
};

struct FirthColumn {
  std::vector<double> oof;
  std::vector<std::string> status;
  std::vector<std::vector<double>> test, positive, eval;
  double auc = NA_REAL, tss = NA_REAL, threshold = NA_REAL;
  std::string error;
};

// Descending tie groups reproduce average ranks and the first maximum of TSS.
void score_firth_column(FirthColumn& out, const std::vector<double>& y) {
  std::vector<int> order;
  int p = 0;
  for (size_t i = 0; i < y.size(); ++i) {
    if (!std::isfinite(out.oof[i])) continue;
    order.push_back(i);
    p += y[i] == 1;
  }
  const int count = order.size(), n = count - p;
  if (!p || !n) return;
  std::sort(order.begin(), order.end(), [&](int a, int b) { return out.oof[a] > out.oof[b]; });
  double rank_sum = 0, best = -2;
  int tp = 0;
  for (int first = 0; first < count;) {
    const double cut = out.oof[order[first]];
    int end = first, positives = 0;
    while (end < count && out.oof[order[end]] == cut) positives += y[order[end++]] == 1;
    tp += positives;
    rank_sum += positives * (count - (first + 0.0 + end - 1) / 2.0);
    const double sensitivity = static_cast<double>(tp) / p;
    const double specificity = 1.0 - static_cast<double>(end - tp) / n;
    const double score = sensitivity + specificity - 1.0;
    if (score > best) {
      best = score;
      out.threshold = cut;
    }
    first = end;
  }
  out.auc = (rank_sum - p * (p + 1.0) / 2) / (static_cast<double>(p) * n);
  out.tss = best;
}

void fit_firth_column(const FirthFrame& frame, int pair, FirthColumn& out,
                      bool balanced, bool keep, int poly, bool inter,
                      int maxit, double maxstep, double tol, FirthWorkspace& work) {
  const auto cols = frame.pairs[pair];
  const int n = frame.n, splits = frame.folds.size();
  out.status.resize(splits, "not_run");
  out.oof.resize(n, 0.0);
  std::vector<int> counts(n);
  if (keep) {
    out.test.resize(splits);
    out.positive.resize(splits);
    if (!frame.eval.empty()) out.eval.resize(splits);
  }
  FirthPairTask task;
  for (int s = 0; s < splits; ++s) {
    const auto& fold = frame.folds[s];
    if (!fold.valid()) continue;
    const int m = fold.train.size();
    task.z.resize(2ULL * m);
    task.y.resize(m);
    task.weights.resize(m);
    for (int i = 0; i < m; ++i) {
      task.y[i] = frame.y[fold.train[i]];
      const int total = task.y[i] == 1 ? fold.ones : m - fold.ones;
      task.weights[i] = balanced ? (0.5 / total) * m : 1.0;
    }
    // Same row order and arithmetic as fesm_surface::standardise, on training rows only.
    for (int j = 0; j < 2; ++j) {
      const auto* raw = frame.x.data() + static_cast<size_t>(cols[j]) * n;
      long double sum = 0, squares = 0;
      for (int i : fold.train) sum += raw[i];
      task.center[j] = static_cast<double>(sum / m);
      for (int i : fold.train) {
        const long double delta = static_cast<long double>(raw[i]) - task.center[j];
        squares += delta * delta;
      }
      const double sd = static_cast<double>(std::sqrt(squares / (m - 1)));
      task.scale[j] = std::isfinite(sd) && sd > 0 ? sd : 1.0;
      for (int i = 0; i < m; ++i) task.z[j*m+i] = (raw[fold.train[i]] - task.center[j]) / task.scale[j];
    }
    run_firth_pair(task, poly, inter, maxit, maxstep, tol, &work);
    out.status[s] = task.fit.status;
    fesm_surface::Model surface;
    surface.center = task.center;
    surface.scale = task.scale;
    for (size_t k = 0; k < task.terms.size(); ++k) surface.beta[task.terms[k]] = task.fit.beta[k];
    const auto predict = [&](const std::vector<double>& x, int i) {
      const double a = x[static_cast<size_t>(cols[0]) * n + i];
      const double b = x[static_cast<size_t>(cols[1]) * n + i];
      if (task.fit.status == "rank_deficient" || !std::isfinite(a) || !std::isfinite(b)) return NA_REAL;
      return surface.evaluate(a, b, false);
    };
    for (int i : fold.test) {
      const double value = predict(frame.x, i);
      if (std::isfinite(value)) {
        out.oof[i] += value;
        ++counts[i];
      }
      if (keep) {
        out.test[s].push_back(value);
        if (!frame.eval.empty()) out.eval[s].push_back(predict(frame.eval, i));
      }
    }
    if (keep) for (int i : fold.positive) out.positive[s].push_back(predict(frame.x, i));
  }
  for (int i = 0; i < n; ++i) out.oof[i] = counts[i] ? out.oof[i] / counts[i] : NA_REAL;
  score_firth_column(out, frame.y);
}
}

// A bank is a bounded group of draws and PA replicates. Workers never touch R objects.
// [[Rcpp::export(rng = false)]]
List firth_grid_cpp(List bank, int poly, bool inter, int maxit, double maxstep,
                    double tol, bool balanced, bool keep, int threads) {
  if (bank.size() < 1 || threads < 1 || threads > 12 || (poly != 1 && poly != 2) ||
      maxit < 1 || !std::isfinite(maxstep) || maxstep <= 0 ||
      !std::isfinite(tol) || tol <= 0) stop("Invalid Firth grid controls.");
  std::vector<FirthFrame> frames(bank.size());
  std::vector<std::pair<int,int>> jobs;
  for (int d = 0; d < bank.size(); ++d) {
    List input = bank[d];
    NumericMatrix x = as<NumericMatrix>(input["x"]);
    NumericVector y = as<NumericVector>(input["y"]);
    IntegerMatrix states = as<IntegerMatrix>(input["state"]), pairs = as<IntegerMatrix>(input["pairs"]);
    auto& frame = frames[d];
    frame.n = x.nrow();
    if (frame.n < 1 || x.ncol() < 2 || y.size() != frame.n || states.nrow() != frame.n ||
        states.ncol() < 1 || pairs.nrow() != 2 || pairs.ncol() < 1) stop("Invalid Firth grid shape.");
    frame.x.assign(x.begin(), x.end());
    frame.y.assign(y.begin(), y.end());
    for (double v : frame.x) if (!std::isfinite(v)) stop("Non-finite Firth grid predictor.");
    for (double v : frame.y) if (v != 0 && v != 1) stop("Non-binary response.");
    if (!Rf_isNull(input["eval"])) {
      NumericMatrix ev = as<NumericMatrix>(input["eval"]);
      if (ev.nrow() != frame.n || ev.ncol() != x.ncol()) stop("Invalid evaluation shape.");
      frame.eval.assign(ev.begin(), ev.end());
    }
    frame.folds.resize(states.ncol());
    for (int s = 0; s < states.ncol(); ++s) {
      auto& f = frame.folds[s];
      for (int i = 0; i < frame.n; ++i) {
        if (states(i,s) == 1) {
          f.train.push_back(i);
          if (y[i] == 1) { ++f.ones; f.positive.push_back(i); }
        } else if (states(i,s) == 0) f.test.push_back(i);
      }
    }
    for (int j = 0; j < pairs.ncol(); ++j) {
      const int a = pairs(0,j), b = pairs(1,j);
      if (a < 0 || b < 0 || a >= x.ncol() || b >= x.ncol() || a == b) stop("Invalid Firth pair.");
      frame.pairs.push_back({{a,b}});
      jobs.emplace_back(d,j);
    }
  }
  std::vector<FirthColumn> output(jobs.size());
  int actual = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if(threads > 1)
#endif
  {
    FirthWorkspace work;
#ifdef _OPENMP
#pragma omp single
    actual = omp_get_num_threads();
#pragma omp for schedule(dynamic)
#endif
    for (int j = 0; j < static_cast<int>(jobs.size()); ++j) {
      try {
        fit_firth_column(frames[jobs[j].first], jobs[j].second, output[j],
                         balanced, keep, poly, inter, maxit, maxstep, tol, work);
      } catch (const std::exception& e) { output[j].error = e.what(); }
    }
  }
  List result(bank.size());
  int offset = 0;
  for (int d = 0; d < bank.size(); ++d) {
    List columns(frames[d].pairs.size());
    for (int j = 0; j < columns.size(); ++j) {
      auto& col = output[offset++];
      if (!col.error.empty()) stop(col.error);
      columns[j] = List::create(_["oof"]=col.oof, _["status"]=col.status,
        _["auc"]=col.auc, _["tss"]=col.tss, _["thr"]=col.threshold,
        _["test"]=col.test, _["positive"]=col.positive, _["eval"]=col.eval);
    }
    result[d] = columns;
  }
  return List::create(_["results"]=result, _["threads"]=actual);
}


// [[Rcpp::export(rng = false)]]
List firth_biv_fit_batch_cpp(List tasks, int poly, bool inter, int maxit,
                             double maxstep, double tol, int n_threads) {
  const int count = tasks.size();
  if (count < 1 || n_threads < 1 || n_threads > 12 || (poly != 1 && poly != 2) ||
      maxit < 1 || !std::isfinite(maxstep) || maxstep <= 0 ||
      !std::isfinite(tol) || tol <= 0) stop("Invalid Firth batch controls.");
  std::vector<FirthPairTask> jobs(count);
  for (int k = 0; k < count; ++k) {
    auto& job = jobs[k];
    try {
      List input = tasks[k];
      NumericMatrix x = as<NumericMatrix>(input["x"]);
      NumericVector y = as<NumericVector>(input["y"]), w = as<NumericVector>(input["w"]);
      validate_firth(x.nrow(), y, w, maxit, maxstep, tol);
      if (x.ncol() != 2) stop("Two numeric predictors required.");
      if (std::count(y.begin(), y.end(), y[0]) == y.size()) stop("Both classes required.");
      NumericMatrix z(x.nrow(), 2);
      NumericVector center(2), scale(2);
      fesm_surface::standardise(x, z, center, scale);
      std::copy(center.begin(), center.end(), job.center.begin());
      std::copy(scale.begin(), scale.end(), job.scale.begin());
      job.z.assign(z.begin(), z.end());
      job.y.assign(y.begin(), y.end());
      job.weights.assign(w.begin(), w.end());
    } catch (const std::exception& e) {
      job.error = e.what();
    }
  }
  int actual_threads = 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if(n_threads > 1)
#endif
  for (int k = 0; k < count; ++k) {
#ifdef _OPENMP
    if (k == 0) actual_threads = omp_get_num_threads();
#endif
    if (!jobs[k].error.empty()) continue;
    try {
      run_firth_pair(jobs[k], poly, inter, maxit, maxstep, tol);
    } catch (const std::exception& e) {
      jobs[k].error = e.what();
    }
  }
  List fits(count);
  for (int k = 0; k < count; ++k) {
    const auto& job = jobs[k];
    if (!job.error.empty()) {
      fits[k] = List::create(_["status"]="invalid", _["error"]=job.error);
      continue;
    }
    const auto& fit = job.fit;
    const auto& terms = job.terms;
    NumericVector beta(6, 0.0);
    for (size_t j = 0; j < terms.size(); ++j) beta[terms[j]] = fit.beta[j];
    fits[k] = List::create(_["beta"]=beta, _["center"]=wrap(job.center.begin(),job.center.end()),
      _["scale"]=wrap(job.scale.begin(),job.scale.end()), _["response"]="logit",
      _["status"]=fit.status, _["iterations"]=fit.iterations, _["max_score"]=fit.max_score,
      _["poly"]=terms.size() >= 5U ? 2 : 1, _["inter"]=terms.back() == 5,
      _["fallback"]=terms.size() != static_cast<size_t>(3 + 2 * (poly == 2) + inter));
  }
  return List::create(_["fits"]=fits, _["actual_threads"]=actual_threads,
                      _["actual"]="firth_biv_fit_batch_cpp");
}

// [[Rcpp::export(rng = false)]]
List fit_biv_firth_cpp(const NumericMatrix& X, const NumericVector& y, const NumericVector& weights,
                      int poly, bool inter, int maxit, double maxstep, double tol) {
  validate_firth(X.nrow(), y, weights, maxit, maxstep, tol);
  if (X.ncol() != 2 || (poly != 1 && poly != 2)) stop("Firth fitting requires two predictors and poly 1 or 2.");
  NumericMatrix z(X.nrow(), 2);
  NumericVector center(2), scale(2);
  fesm_surface::standardise(X, z, center, scale);
  std::vector<int> terms{0, 1, 2};
  if (poly == 2) terms.insert(terms.end(), {3, 4});
  if (inter) terms.push_back(5);
  FirthFit fit;
  for (;;) {
    NumericMatrix design(X.nrow(), static_cast<int>(terms.size()));
    for (int i = 0; i < X.nrow(); ++i) {
      const double x = z(i, 0), y_coord = z(i, 1);
      const std::array<double, 6> row{{1.0, x, y_coord, x * x, y_coord * y_coord, x * y_coord}};
      for (size_t term = 0; term < terms.size(); ++term) design(i, term) = row[terms[term]];
    }
    fit = fit_firth_design(design, y, weights, maxit, maxstep, tol);
    if (fit.status != "rank_deficient" || terms.size() == 3U) break;
    if (terms.back() == 5) terms.pop_back();
    else terms.resize(3U);
  }
  NumericVector beta(6, 0.0);
  for (size_t term = 0; term < terms.size(); ++term) beta[terms[term]] = fit.beta[term];
  return List::create(_["beta"] = beta, _["center"] = center, _["scale"] = scale, _["response"] = "logit",
                      _["status"] = fit.status, _["iterations"] = fit.iterations, _["max_score"] = fit.max_score,
                      _["poly"] = terms.size() >= 5U ? 2 : 1, _["inter"] = terms.back() == 5,
                      _["fallback"] = terms.size() != static_cast<size_t>(3 + 2 * (poly == 2) + inter));
}

// =============================================================================
// 2. Exact C++17 Compiled Bivariate mgcv::gam Evaluator
// =============================================================================

// [[Rcpp::export(rng = false)]]
List predict_biv_gam_esm_cpp(const List& var_mats,
                             const List& compiled_gams,
                             const IntegerVector& v1_idx0,
                             const IntegerVector& v2_idx0,
                             const NumericVector& weights,
                             const NumericVector& pair_thresholds,
                             int agg_mode = 0,
                             bool return_sd = false,
                             bool return_pair_mat = false,
                             int n_threads = 1) {
  const int K = v1_idx0.size();
  if (compiled_gams.size() != K) stop("`compiled_gams` length must match pair count.");
  std::vector<double> b0(K);
  std::vector<Smooth1D> s1(K), s2(K);
  auto load_sm = [](const List& sm_l, Smooth1D& dst) {
    NumericVector kn = sm_l["knots"];
    NumericVector ih = sm_l["inv_h"];
    NumericVector a0 = sm_l["c0"], a1 = sm_l["c1"], a2 = sm_l["c2"], a3 = sm_l["c3"];
    dst.m = kn.size();
    const int n_seg = dst.m + 1;
    if (dst.m > 0 && (ih.size() < n_seg || a0.size() < n_seg || a1.size() < n_seg ||
                      a2.size() < n_seg || a3.size() < n_seg)) {
      stop("Compiled GAM spline coefficient lengths do not match knot count.");
    }
    dst.knots.assign(kn.begin(), kn.end());
    dst.inv_h.assign(ih.begin(), ih.end());
    dst.c0.assign(a0.begin(), a0.end());
    dst.c1.assign(a1.begin(), a1.end());
    dst.c2.assign(a2.begin(), a2.end());
    dst.c3.assign(a3.begin(), a3.end());
  };
  for (int k = 0; k < K; ++k) {
    List g = compiled_gams[k];
    b0[k] = as<double>(g["intercept"]);
    load_sm(g["s1"], s1[k]);
    load_sm(g["s2"], s2[k]);
  }

  return eval_biv_esm_generic(
    var_mats, v1_idx0, v2_idx0, weights, pair_thresholds,
    agg_mode, return_sd, return_pair_mat, n_threads,
    [&b0, &s1, &s2](int k, double a, double b) -> double {
      double eta = b0[k] + s1[k].eval(a) + s2[k].eval(b);
      return 1.0 / (1.0 + std::exp(-eta));
    }
  );
}

// =============================================================================
// 3. Exact C++17 Compiled Bivariate ANN (nnet) Evaluator
// =============================================================================

// [[Rcpp::export(rng = false)]]
List predict_biv_ann_esm_cpp(const List& var_mats,
                             const List& compiled_anns,
                             const IntegerVector& v1_idx0,
                             const IntegerVector& v2_idx0,
                             const NumericVector& weights,
                             const NumericVector& pair_thresholds,
                             int agg_mode = 0,
                             bool return_sd = false,
                             bool return_pair_mat = false,
                             int n_threads = 1) {
  const int K = v1_idx0.size();
  if (compiled_anns.size() != K) stop("`compiled_anns` length must match pair count.");
  std::vector<CompiledANN> models(K);
  for (int k = 0; k < K; ++k) {
    List g = compiled_anns[k];
    CompiledANN& m = models[k];
    m.H = as<int>(g["H"]);
    if (m.H < 0) stop("Compiled ANN hidden unit count `H` must be non-negative.");
    m.skip = as<bool>(g["skip"]);
    m.linout = as<bool>(g["linout"]);
    m.b2 = as<double>(g["b2"]);
    m.ws1 = as<double>(g["ws1"]);
    m.ws2 = as<double>(g["ws2"]);
    NumericVector b1 = g["b1"], w11 = g["w11"], w12 = g["w12"], w2 = g["w2"];
    if (b1.size() < m.H || w11.size() < m.H || w12.size() < m.H || w2.size() < m.H) {
      stop("Compiled ANN weight vector lengths must be >= `H`.");
    }
    m.b1.assign(b1.begin(), b1.end());
    m.w11.assign(w11.begin(), w11.end());
    m.w12.assign(w12.begin(), w12.end());
    m.w2.assign(w2.begin(), w2.end());
  }

  return eval_biv_esm_generic(
    var_mats, v1_idx0, v2_idx0, weights, pair_thresholds,
    agg_mode, return_sd, return_pair_mat, n_threads,
    [&models](int k, double a, double b) -> double {
      return models[k].eval(a, b);
    }
  );
}

// =============================================================================
// 4. Exact C++17 Bivariate GBM (2D IMOS Grid + Flat Tree-Walk Fallback)
// =============================================================================

// [[Rcpp::export(rng = false)]]
List compile_biv_gbm_cpp(const List& trees,
                         double initF,
                         int n_trees,
                         double max_grid_cells = 2000000.0) {
  if (n_trees < 0) stop("`n_trees` must be non-negative.");
  if (!std::isfinite(initF)) stop("`initF` must be finite.");
  if (!std::isfinite(max_grid_cells) || max_grid_cells < 0.0) {
    stop("`max_grid_cells` must be finite and non-negative.");
  }
  const int T = std::min(n_trees, static_cast<int>(trees.size()));
  std::vector<double> tx, ty;
  tx.reserve(static_cast<std::size_t>(T) * 4);
  ty.reserve(static_cast<std::size_t>(T) * 4);

  for (int t = 0; t < T; ++t) {
    List tr = trees[t];
    if (tr.size() < 4) stop("Each GBM tree must contain 4 elements (split_var, split_pred, left_node, right_node).");
    IntegerVector svar = tr[0];
    NumericVector spred = tr[1];
    IntegerVector lnode = tr[2];
    IntegerVector rnode = tr[3];
    const int nn = svar.size();
    if (nn < 1 || spred.size() != nn || lnode.size() != nn || rnode.size() != nn) {
      stop("GBM tree node arrays must be non-empty and equal length.");
    }
    for (int i = 0; i < nn; ++i) {
      int sv_i = svar[i];
      double sp_i = spred[i];
      if (!std::isfinite(sp_i)) stop("GBM tree contains non-finite split threshold or leaf prediction.");
      if (sv_i >= 0) {
        if (sv_i > 1) stop("Bivariate GBM split variable index must be < 0 (leaf), 0, or 1.");
        if (lnode[i] < 0 || lnode[i] >= nn || rnode[i] < 0 || rnode[i] >= nn) {
          stop("GBM tree child node index out of bounds.");
        }
        if (sv_i == 0) tx.push_back(sp_i);
        else ty.push_back(sp_i);
      }
    }
  }
  std::sort(tx.begin(), tx.end());
  tx.erase(std::unique(tx.begin(), tx.end()), tx.end());
  std::sort(ty.begin(), ty.end());
  ty.erase(std::unique(ty.begin(), ty.end()), ty.end());

  const int nx1 = static_cast<int>(tx.size()) + 1;
  const int ny1 = static_cast<int>(ty.size()) + 1;

  double absolute_mass = std::abs(initF);
  std::size_t leaf_count = 0;
  for (int t = 0; t < T; ++t) {
    List tree = trees[t];
    IntegerVector variables = tree[0];
    NumericVector values = tree[1];
    for (int node = 0; node < variables.size(); ++node) {
      if (variables[node] < 0) {
        absolute_mass += std::abs(values[node]);
        ++leaf_count;
      }
    }
  }
  // Use portable 106-bit double-double accumulation with an architecture-independent
  // cancellation threshold (2^-63) so x86-64 and ARM64 (64-bit long double) agree.
  constexpr double kImosGuardEps = 1.084202172485504434e-19;
  const double roundoff_bound = 8.0 * kImosGuardEps *
    (static_cast<double>(leaf_count) + nx1 + ny1 + T + 1.0) * absolute_mass;
  const bool stable_grid = std::isfinite(roundoff_bound) && roundoff_bound <= 1e-12;
  if (stable_grid && static_cast<double>(nx1) * static_cast<double>(ny1) <= max_grid_cells) {
    const int sx = nx1 + 1;
    const int sy = ny1 + 1;
    std::vector<ImosDoubleDouble> diff(static_cast<std::size_t>(sx) * static_cast<std::size_t>(sy));

    struct Frame { int node, x0, x1, y0, y1, depth; };
    std::vector<Frame> stk;
    stk.reserve(64);

    for (int t = 0; t < T; ++t) {
      List tr = trees[t];
      IntegerVector svar = tr[0];
      NumericVector spred = tr[1];
      IntegerVector lnode = tr[2];
      IntegerVector rnode = tr[3];
      const int nn = svar.size();
      const int* sv = INTEGER(svar);
      const double* sp = REAL(spred);
      const int* ln = INTEGER(lnode);
      const int* rn = INTEGER(rnode);

      stk.clear();
      stk.push_back({0, 0, nx1, 0, ny1, 0});
      while (!stk.empty()) {
        Frame f = stk.back();
        stk.pop_back();
        if (f.x0 >= f.x1 || f.y0 >= f.y1) continue;
        if (f.node < 0 || f.node >= nn || f.depth >= nn) {
          stop("Malformed or cyclic GBM tree detected during IMOS compilation.");
        }
        int v = sv[f.node];
        if (v < 0) {
          double val = sp[f.node];
          diff[static_cast<std::size_t>(f.x0) * sy + f.y0] += val;
          diff[static_cast<std::size_t>(f.x1) * sy + f.y0] -= val;
          diff[static_cast<std::size_t>(f.x0) * sy + f.y1] -= val;
          diff[static_cast<std::size_t>(f.x1) * sy + f.y1] += val;
        } else if (v == 0) {
          int pos = static_cast<int>(std::lower_bound(tx.begin(), tx.end(), sp[f.node]) - tx.begin()) + 1;
          stk.push_back({ln[f.node], f.x0, std::min(f.x1, pos), f.y0, f.y1, f.depth + 1});
          stk.push_back({rn[f.node], std::max(f.x0, pos), f.x1, f.y0, f.y1, f.depth + 1});
        } else if (v == 1) {
          int pos = static_cast<int>(std::lower_bound(ty.begin(), ty.end(), sp[f.node]) - ty.begin()) + 1;
          stk.push_back({ln[f.node], f.x0, f.x1, f.y0, std::min(f.y1, pos), f.depth + 1});
          stk.push_back({rn[f.node], f.x0, f.x1, std::max(f.y0, pos), f.y1, f.depth + 1});
        }
      }
    }

    NumericVector grid(static_cast<std::size_t>(nx1) * static_cast<std::size_t>(ny1));
    double* gptr = REAL(grid);
    for (int i = 0; i < nx1; ++i) {
      ImosDoubleDouble row_acc;
      for (int j = 0; j < ny1; ++j) {
        const std::size_t index = static_cast<std::size_t>(i) * sy + j;
        row_acc += diff[index];
        ImosDoubleDouble cell = (i > 0) ?
          diff[static_cast<std::size_t>(i - 1) * sy + j] : ImosDoubleDouble(initF);
        cell += row_acc;
        diff[index] = cell;
        gptr[static_cast<std::size_t>(i) * ny1 + j] = cell.to_double();
      }
    }

    return List::create(
      Named("mode") = 0L,
      Named("initF") = initF,
      Named("tx") = wrap(tx),
      Named("ty") = wrap(ty),
      Named("nx1") = nx1,
      Named("ny1") = ny1,
      Named("grid") = grid
    );
  }

  // Flat tree-walk fallback for oversized or numerically unsafe grids
  std::vector<int> offsets(T), split_var, left_node, right_node;
  std::vector<double> split_pred;
  int tot_nodes = 0;
  for (int t = 0; t < T; ++t) {
    List tr = trees[t];
    IntegerVector svar = tr[0];
    NumericVector spred = tr[1];
    IntegerVector lnode = tr[2];
    IntegerVector rnode = tr[3];
    const int nn = svar.size();
    // Validate tree is acyclic from root 0 before accepting flat fallback
    std::vector<uint8_t> state(static_cast<std::size_t>(nn), 0u); // 0=unvisited,1=active,2=done
    std::vector<std::pair<int, int>> dfs;
    dfs.reserve(64);
    dfs.push_back({0, 0});
    while (!dfs.empty()) {
      int u = dfs.back().first;
      int ph = dfs.back().second;
      dfs.pop_back();
      if (u < 0 || u >= nn) stop("Malformed GBM tree node index.");
      if (ph == 0) {
        if (state[static_cast<std::size_t>(u)] == 1u) stop("Cyclic GBM tree detected.");
        if (state[static_cast<std::size_t>(u)] == 2u) continue;
        state[static_cast<std::size_t>(u)] = 1u;
        dfs.push_back({u, 1});
        if (svar[u] >= 0) {
          dfs.push_back({rnode[u], 0});
          dfs.push_back({lnode[u], 0});
        }
      } else {
        state[static_cast<std::size_t>(u)] = 2u;
      }
    }
    offsets[t] = tot_nodes;
    tot_nodes += nn;
    split_var.insert(split_var.end(), svar.begin(), svar.end());
    split_pred.insert(split_pred.end(), spred.begin(), spred.end());
    left_node.insert(left_node.end(), lnode.begin(), lnode.end());
    right_node.insert(right_node.end(), rnode.begin(), rnode.end());
  }

  return List::create(
    Named("mode") = 1L,
    Named("initF") = initF,
    Named("n_trees") = T,
    Named("tree_offsets") = wrap(offsets),
    Named("split_var") = wrap(split_var),
    Named("split_pred") = wrap(split_pred),
    Named("left_node") = wrap(left_node),
    Named("right_node") = wrap(right_node)
  );
}

// [[Rcpp::export(rng = false)]]
List predict_biv_gbm_esm_cpp(const List& var_mats,
                             const List& compiled_gbms,
                             const IntegerVector& v1_idx0,
                             const IntegerVector& v2_idx0,
                             const NumericVector& weights,
                             const NumericVector& pair_thresholds,
                             int agg_mode = 0,
                             bool return_sd = false,
                             bool return_pair_mat = false,
                             int n_threads = 1) {
  const int K = v1_idx0.size();
  if (compiled_gbms.size() != K) stop("`compiled_gbms` length must match pair count.");
  std::vector<CompiledGBM> models(K);
  for (int k = 0; k < K; ++k) {
    List g = compiled_gbms[k];
    CompiledGBM& m = models[k];
    m.mode = as<int>(g["mode"]);
    m.initF = as<double>(g["initF"]);
    if (m.mode == 0) {
      NumericVector tx = g["tx"], ty = g["ty"], gr = g["grid"];
      m.tx.assign(tx.begin(), tx.end());
      m.ty.assign(ty.begin(), ty.end());
      m.nx1 = as<int>(g["nx1"]);
      m.ny1 = as<int>(g["ny1"]);
      if (m.nx1 < 1 || m.ny1 < 1 ||
          static_cast<std::size_t>(gr.size()) < static_cast<std::size_t>(m.nx1) * static_cast<std::size_t>(m.ny1)) {
        stop("Compiled GBM IMOS grid dimensions are invalid.");
      }
      m.grid.assign(gr.begin(), gr.end());
    } else if (m.mode == 1) {
      m.n_trees = as<int>(g["n_trees"]);
      IntegerVector to = g["tree_offsets"], sv = g["split_var"], ln = g["left_node"], rn = g["right_node"];
      NumericVector sp = g["split_pred"];
      const int nn = sv.size();
      if (m.n_trees < 0 || to.size() != m.n_trees || ln.size() != nn || rn.size() != nn || sp.size() != nn) {
        stop("Compiled GBM flat tree-walk arrays have mismatched dimensions.");
      }
      for (int t = 0; t < m.n_trees; ++t) {
        if (to[t] < 0 || to[t] >= nn || (t > 0 && to[t] < to[t - 1])) {
          stop("Compiled GBM `tree_offsets` are out of order or out of bounds.");
        }
      }
      m.tree_offsets.assign(to.begin(), to.end());
      m.split_var.assign(sv.begin(), sv.end());
      m.left_node.assign(ln.begin(), ln.end());
      m.right_node.assign(rn.begin(), rn.end());
      m.split_pred.assign(sp.begin(), sp.end());
    } else {
      stop("Compiled GBM `mode` must be 0 or 1.");
    }
  }

  return eval_biv_esm_generic(
    var_mats, v1_idx0, v2_idx0, weights, pair_thresholds,
    agg_mode, return_sd, return_pair_mat, n_threads,
    [&models](int k, double a, double b) -> double {
      return models[k].eval(a, b);
    }
  );
}

// =============================================================================
// 5. Exact C++17 Compiled Bivariate MaxEnt (maxnet) Evaluator
// =============================================================================

// [[Rcpp::export(rng = false)]]
List predict_biv_maxnet_esm_cpp(const List& var_mats,
                                const List& compiled_maxnets,
                                const IntegerVector& v1_idx0,
                                const IntegerVector& v2_idx0,
                                const NumericVector& weights,
                                const NumericVector& pair_thresholds,
                                int agg_mode = 0,
                                bool return_sd = false,
                                bool return_pair_mat = false,
                                int n_threads = 1) {
  const int K = v1_idx0.size();
  if (compiled_maxnets.size() != K) stop("`compiled_maxnets` length must match pair count.");
  std::vector<CompiledMaxnet> models(K);
  for (int k = 0; k < K; ++k) {
    List g = compiled_maxnets[k];
    CompiledMaxnet& m = models[k];
    m.clamp = as<bool>(g["clamp"]);
    m.out_type = as<int>(g["out_type"]);
    m.alpha = as<double>(g["alpha"]);
    m.entropy = as<double>(g["entropy"]);
    m.vmin0 = as<double>(g["vmin0"]);
    m.vmax0 = as<double>(g["vmax0"]);
    m.vmin1 = as<double>(g["vmin1"]);
    m.vmax1 = as<double>(g["vmax1"]);
    IntegerVector ft = g["ftype"], fv = g["fvar"];
    NumericVector be = g["beta"], p1 = g["p1"], p2 = g["p2"], fm = g["fmin"], fx = g["fmax"];
    m.F = ft.size();
    if (fv.size() != m.F || be.size() != m.F || p1.size() != m.F || p2.size() != m.F ||
        fm.size() != m.F || fx.size() != m.F) {
      stop("Compiled Maxnet feature arrays must have identical length.");
    }
    m.ftype.assign(ft.begin(), ft.end());
    m.fvar.assign(fv.begin(), fv.end());
    m.beta.assign(be.begin(), be.end());
    m.p1.assign(p1.begin(), p1.end());
    m.p2.assign(p2.begin(), p2.end());
    m.fmin.assign(fm.begin(), fm.end());
    m.fmax.assign(fx.begin(), fx.end());
  }

  return eval_biv_esm_generic(
    var_mats, v1_idx0, v2_idx0, weights, pair_thresholds,
    agg_mode, return_sd, return_pair_mat, n_threads,
    [&models](int k, double a, double b) -> double {
      return models[k].eval(a, b);
    }
  );
}

// =============================================================================
// 6. Exact C++17 Compiled Bivariate SRE (Surface Range Envelope) Evaluator
// =============================================================================

// [[Rcpp::export(rng = false)]]
List predict_biv_sre_esm_cpp(const List& var_mats,
                             const NumericMatrix& bounds,
                             const IntegerVector& v1_idx0,
                             const IntegerVector& v2_idx0,
                             const NumericVector& weights,
                             const NumericVector& pair_thresholds,
                             int agg_mode = 0,
                             bool return_sd = false,
                             bool return_pair_mat = false,
                             int n_threads = 1) {
  const int K = v1_idx0.size();
  if (bounds.nrow() != K || bounds.ncol() < 4) {
    stop("`bounds` must be a K x 4 matrix matching pair count.");
  }
  std::vector<double> lo1(K), hi1(K), lo2(K), hi2(K);
  for (int k = 0; k < K; ++k) {
    lo1[k] = bounds(k, 0);
    hi1[k] = bounds(k, 1);
    lo2[k] = bounds(k, 2);
    hi2[k] = bounds(k, 3);
  }

  return eval_biv_esm_generic(
    var_mats, v1_idx0, v2_idx0, weights, pair_thresholds,
    agg_mode, return_sd, return_pair_mat, n_threads,
    [&lo1, &hi1, &lo2, &hi2](int k, double a, double b) -> double {
      return (a >= lo1[k] && a <= hi1[k] && b >= lo2[k] && b <= hi2[k]) ? 1.0 : 0.0;
    }
  );
}


namespace {

void validate_new_engine_inputs(const List& models, int count, int agg_mode,
                                const NumericVector& thresholds, int n_threads) {
  if (models.size() != count) stop("Compiled model count must match pair indices.");
  if (agg_mode < 0 || agg_mode > 3) stop("`agg_mode` must be between 0 and 3.");
  if (thresholds.size() != 0 && thresholds.size() != count) {
    stop("`pair_thresholds` must be empty or have one value per pair.");
  }
  for (double value : thresholds) {
    if (!std::isfinite(value)) stop("Pair thresholds must be finite.");
  }
  if (n_threads < 1) stop("`n_threads` must be positive.");
}

std::vector<double> finite_model_vector(const List& model, const char* name) {
  if (!model.containsElementNamed(name)) stop("Missing compiled field: %s.", name);
  std::vector<double> values = as<std::vector<double>>(model[name]);
  for (double value : values) {
    if (!std::isfinite(value)) stop("Compiled field `%s` must be finite.", name);
  }
  return values;
}

double finite_model_scalar(const List& model, const char* name) {
  const std::vector<double> values = finite_model_vector(model, name);
  if (values.size() != 1) stop("Compiled field `%s` must be scalar.", name);
  return values[0];
}

struct MarsModel {
  std::vector<double> coefficients, direction, cut;
  std::size_t terms;

  double eval(double a, double b) const {
    const double values[2] = {a, b};
    double eta = 0.0;
    for (std::size_t term = 0; term < terms; ++term) {
      double basis = 1.0;
      for (int variable = 0; variable < 2; ++variable) {
        const std::size_t offset = term + terms * variable;
        const double sign = direction[offset];
        if (sign == 2.0) basis *= values[variable];
        else if (sign != 0.0) basis *= std::max(0.0, sign * (values[variable] - cut[offset]));
      }
      eta += basis * coefficients[term];
    }
    // Match the binomial GLM link inverse used by earth, including its tails.
    const double epsilon = std::numeric_limits<double>::epsilon();
    const double exp_eta = eta < -30.0 ? epsilon : (eta > 30.0 ? 1.0 / epsilon : std::exp(eta));
    return exp_eta / (1.0 + exp_eta);
  }
};

struct SvmModel {
  std::vector<double> support, coefficients, center, scale;
  double root_sigma, offset, A, B;
  std::size_t size;

  #if defined(__GNUC__) && !defined(__clang__)
  __attribute__((optimize("fp-contract=off")))
  #endif
  double eval(double x, double y) const {
    const double a = (x - center[0]) / scale[0];
    const double b = (y - center[1]) / scale[1];
    double decision = 0.0;
    for (std::size_t j = 0; j < size; ++j) {
      const double u = support[j], v = support[j + size];
      const double kernel = fesm_svm::gaussian_product(
        fesm_svm::gaussian_axis(a, u, root_sigma), fesm_svm::gaussian_axis(b, v, root_sigma));
      decision += coefficients[j] * kernel;
    }
    const double eta = (decision - offset) * A + B;
    return fesm_svm::svm_probability(eta);
  }
};
} // anonymous namespace

// [[Rcpp::export(rng = false)]]
List predict_biv_mars_esm_cpp(const List& var_mats, const List& compiled_list,
                            const IntegerVector& v1_idx0, const IntegerVector& v2_idx0,
                            const NumericVector& weights, const NumericVector& pair_thresholds,
                            int agg_mode = 0, bool return_sd = false,
                            bool return_pair_mat = false, int n_threads = 1) {
  const int count = v1_idx0.size();
  validate_new_engine_inputs(compiled_list, count, agg_mode, pair_thresholds, n_threads);
  std::vector<MarsModel> models(count);
  for (int k = 0; k < count; ++k) {
    const List input = compiled_list[k];
    MarsModel& model = models[k];
    model.coefficients = finite_model_vector(input, "coefficients");
    model.direction = finite_model_vector(input, "direction");
    model.cut = finite_model_vector(input, "cut");
    model.terms = model.coefficients.size();
    if (model.terms == 0 || model.direction.size() != 2 * model.terms ||
        model.cut.size() != 2 * model.terms) stop("Invalid MARS basis dimensions.");
    for (double sign : model.direction) {
      if (sign != -1.0 && sign != 0.0 && sign != 1.0 && sign != 2.0) {
        stop("Invalid MARS basis direction.");
      }
    }
  }
  return eval_biv_esm_generic(var_mats, v1_idx0, v2_idx0, weights, pair_thresholds,
    agg_mode, return_sd, return_pair_mat, n_threads,
    [&models](int k, double a, double b) { return models[k].eval(a, b); });
}

// [[Rcpp::export(rng = false)]]
List predict_biv_svm_esm_cpp(const List& var_mats, const List& compiled_list,
                           const IntegerVector& v1_idx0, const IntegerVector& v2_idx0,
                           const NumericVector& weights, const NumericVector& pair_thresholds,
                           int agg_mode = 0, bool return_sd = false,
                           bool return_pair_mat = false, int n_threads = 1) {
  const int count = v1_idx0.size();
  validate_new_engine_inputs(compiled_list, count, agg_mode, pair_thresholds, n_threads);
  std::vector<SvmModel> models(count);
  for (int k = 0; k < count; ++k) {
    const List input = compiled_list[k];
    SvmModel& model = models[k];
    model.support = finite_model_vector(input, "sv");
    model.coefficients = finite_model_vector(input, "coef");
    model.center = finite_model_vector(input, "center");
    model.scale = finite_model_vector(input, "scale");
    const double sigma = finite_model_scalar(input, "sigma");
    model.offset = finite_model_scalar(input, "offset");
    model.A = finite_model_scalar(input, "A");
    model.B = finite_model_scalar(input, "B");
    model.size = model.coefficients.size();
    if (model.size == 0 || model.support.size() != 2 * model.size ||
        model.center.size() != 2 || model.scale.size() != 2) stop("Invalid SVM dimensions.");
    if (sigma <= 0.0 || model.scale[0] <= 0.0 || model.scale[1] <= 0.0) {
      stop("SVM sigma and scales must be positive.");
    }
    model.root_sigma = std::sqrt(sigma);
  }
  return eval_biv_esm_generic(var_mats, v1_idx0, v2_idx0, weights, pair_thresholds,
    agg_mode, return_sd, return_pair_mat, n_threads,
    [&models](int k, double a, double b) { return models[k].eval(a, b); });
}

// =============================================================================
// 7. Exact C++17 Batch GLM/SRE CV & R-Exact Weighted Row Mean (0.0 ULP)
// =============================================================================

// [[Rcpp::export(rng = false)]]
List fit_cv_biv_glm_cpp(const NumericMatrix& X,
                        const NumericVector& y,
                        const IntegerMatrix& state_mat,
                        const IntegerVector& v1_idx0,
                        const IntegerVector& v2_idx0,
                        int class_balance_code = 0,
                        int poly = 2,
                        bool inter = true,
                        int max_iter = 50,
                        double tol = 1e-12,
                        double ridge = 0.0,
                        bool return_split_te = false,
                        bool keep_split_preds = false,
                        Rcpp::Nullable<NumericMatrix> eval_X = R_NilValue,
                        int n_threads = 1) {
  const int nr = X.nrow();
  const int V = X.ncol();
  const int S = state_mat.ncol();
  const int K = v1_idx0.size();
  if (y.size() != nr || state_mat.nrow() != nr) {
    stop("`y` length and `nrow(state_mat)` must match `nrow(X)`.");
  }
  if (v2_idx0.size() != K) stop("`v1_idx0` and `v2_idx0` must have identical length.");
  if (poly != 1 && poly != 2) stop("`poly` must be 1 or 2.");
  if (max_iter < 1) stop("`max_iter` must be >= 1.");
  if (!std::isfinite(tol) || tol <= 0.0) stop("`tol` must be finite and positive.");
  if (!std::isfinite(ridge) || ridge < 0.0) stop("`ridge` must be finite and non-negative.");
  if (n_threads < 1) stop("`n_threads` must be positive.");

  const double* xptr = REAL(X);
  const double* yptr = REAL(y);
  const int* stptr = INTEGER(state_mat);
  const int* v1p = INTEGER(v1_idx0);
  const int* v2p = INTEGER(v2_idx0);
  for (int k = 0; k < K; ++k) {
    if (v1p[k] < 0 || v1p[k] >= V || v2p[k] < 0 || v2p[k] >= V) {
      stop("Pair variable index out of bounds for `X`.");
    }
  }

  const bool has_eval = eval_X.isNotNull();
  NumericMatrix eval_mat_keep;
  const double* evptr = nullptr;
  if (has_eval) {
    eval_mat_keep = NumericMatrix(eval_X);
    if (eval_mat_keep.nrow() != nr || eval_mat_keep.ncol() != V) {
      stop("`eval_X` dimensions must match `X`.");
    }
    evptr = REAL(eval_mat_keep);
  }

  struct SplitSpec {
    bool active = false;
    std::vector<int> tr;
    std::vector<int> te;
    std::vector<int> tr_pres;
    std::vector<double> y_tr;
    std::vector<double> w_tr;
  };
  std::vector<SplitSpec> splits(static_cast<std::size_t>(S));
  for (int s = 0; s < S; ++s) {
    SplitSpec& sp = splits[static_cast<std::size_t>(s)];
    const int* col = stptr + static_cast<std::size_t>(s) * static_cast<std::size_t>(nr);
    int n1 = 0, n0 = 0;
    for (int i = 0; i < nr; ++i) {
      if (col[i] == 1) {
        sp.tr.push_back(i);
        if (yptr[i] == 1.0) {
          ++n1;
          sp.tr_pres.push_back(i);
        } else if (yptr[i] == 0.0) {
          ++n0;
        }
      } else if (col[i] == 0) {
        sp.te.push_back(i);
      }
    }
    if (sp.te.empty() || n1 < 1 || n0 < 1) continue;
    sp.active = true;
    const std::size_t n_tr = sp.tr.size();
    sp.y_tr.resize(n_tr);
    sp.w_tr.resize(n_tr);
    const double d_n = static_cast<double>(n_tr);
    const double w1 = (class_balance_code == 1) ? 1.0 : ((0.5 / static_cast<double>(n1)) * d_n);
    const double w0 = (class_balance_code == 1) ? 1.0 : ((0.5 / static_cast<double>(n0)) * d_n);
    for (std::size_t t = 0; t < n_tr; ++t) {
      const double yt = yptr[sp.tr[t]];
      sp.y_tr[t] = yt;
      sp.w_tr[t] = (yt == 1.0) ? w1 : w0;
    }
  }

  const bool need_te_store = return_split_te || keep_split_preds;
  const std::size_t KS = static_cast<std::size_t>(K) * static_cast<std::size_t>(S);
  std::vector<GlmStop> stop_status(KS, GlmStop::not_run);
  std::vector<std::vector<double>> te_preds_flat(KS);
  std::vector<std::vector<double>> tr_pres_preds_flat(keep_split_preds ? KS : 0U);
  std::vector<std::vector<double>> eval_te_preds_flat((keep_split_preds && has_eval) ? KS : 0U);

  std::size_t max_tr = 0;
  for (int s = 0; s < S; ++s) {
    const SplitSpec& sp = splits[static_cast<std::size_t>(s)];
    if (!sp.active) continue;
    max_tr = std::max(max_tr, sp.tr.size());
  }
  for (int k = 0; k < K; ++k) {
    for (int s = 0; s < S; ++s) {
      const SplitSpec& sp = splits[static_cast<std::size_t>(s)];
      if (!sp.active) continue;
      const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
      te_preds_flat[ks].resize(sp.te.size());
      if (keep_split_preds) {
        tr_pres_preds_flat[ks].resize(sp.tr_pres.size());
        if (has_eval) {
          eval_te_preds_flat[ks].resize(sp.te.size());
        }
      }
    }
  }

  const int eff_t = resolve_omp_threads(n_threads, KS, 4);
  std::vector<std::vector<double>> x1_tr_pool(
    static_cast<std::size_t>(eff_t), std::vector<double>(max_tr));
  std::vector<std::vector<double>> x2_tr_pool(
    static_cast<std::size_t>(eff_t), std::vector<double>(max_tr));
  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

#ifdef _OPENMP
  #pragma omp parallel num_threads(eff_t) if(eff_t > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    double* x1_tr = x1_tr_pool[static_cast<std::size_t>(tid)].data();
    double* x2_tr = x2_tr_pool[static_cast<std::size_t>(tid)].data();
#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (std::ptrdiff_t ks_s = 0; ks_s < static_cast<std::ptrdiff_t>(KS); ++ks_s) {
      if (failed.load(std::memory_order_relaxed)) continue;
      try {
        const std::size_t ks = static_cast<std::size_t>(ks_s);
        const int k = static_cast<int>(ks / static_cast<std::size_t>(S));
        const int s = static_cast<int>(ks % static_cast<std::size_t>(S));
        const SplitSpec& sp = splits[static_cast<std::size_t>(s)];
        if (!sp.active) continue;

        const double* col1 = xptr + static_cast<std::size_t>(v1p[k]) * static_cast<std::size_t>(nr);
        const double* col2 = xptr + static_cast<std::size_t>(v2p[k]) * static_cast<std::size_t>(nr);
        const std::size_t n_tr = sp.tr.size();
        for (std::size_t t = 0; t < n_tr; ++t) {
          const int idx = sp.tr[t];
          x1_tr[t] = col1[idx];
          x2_tr[t] = col2[idx];
        }
        double beta[6];
        stop_status[ks] = fit_one_biv_glm(x1_tr, x2_tr, sp.y_tr.data(), sp.w_tr.data(),
                                         static_cast<int>(n_tr), poly, inter, max_iter, tol, ridge, beta);

        const std::size_t n_te = sp.te.size();
        double* pte = te_preds_flat[ks].data();
        for (std::size_t t = 0; t < n_te; ++t) {
          const int idx = sp.te[t];
          pte[t] = eval_biv_glm_point(beta, col1[idx], col2[idx], poly, inter);
        }

        if (keep_split_preds) {
          const std::size_t n_tp = sp.tr_pres.size();
          double* ptp = tr_pres_preds_flat[ks].data();
          for (std::size_t t = 0; t < n_tp; ++t) {
            const int idx = sp.tr_pres[t];
            ptp[t] = eval_biv_glm_point(beta, col1[idx], col2[idx], poly, inter);
          }
          if (has_eval) {
            const double* ev1 = evptr + static_cast<std::size_t>(v1p[k]) * static_cast<std::size_t>(nr);
            const double* ev2 = evptr + static_cast<std::size_t>(v2p[k]) * static_cast<std::size_t>(nr);
            double* pev = eval_te_preds_flat[ks].data();
            for (std::size_t t = 0; t < n_te; ++t) {
              const int idx = sp.te[t];
              pev[t] = eval_biv_glm_point(beta, ev1[idx], ev2[idx], poly, inter);
            }
          }
        }
      } catch (...) {
#ifdef _OPENMP
        #pragma omp critical(fesm_biv_glm_cv_err)
#endif
        {
          if (!eptr) {
            eptr = std::current_exception();
            failed.store(true, std::memory_order_relaxed);
          }
        }
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  // Deterministic s = 0..S-1 OOF accumulation matching serial loop to 0.0 ULP
  NumericMatrix oof_mat(nr, K);
  double* oof_ptr = REAL(oof_mat);
  std::fill(oof_ptr, oof_ptr + static_cast<std::size_t>(nr) * static_cast<std::size_t>(K), NA_REAL);

  std::vector<double> oof_sum(static_cast<std::size_t>(nr));
  std::vector<int> oof_cnt(static_cast<std::size_t>(nr));
  for (int k = 0; k < K; ++k) {
    std::fill(oof_sum.begin(), oof_sum.end(), 0.0);
    std::fill(oof_cnt.begin(), oof_cnt.end(), 0);
    for (int s = 0; s < S; ++s) {
      const SplitSpec& sp = splits[static_cast<std::size_t>(s)];
      if (!sp.active) continue;
      const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
      const std::vector<double>& pte = te_preds_flat[ks];
      for (std::size_t t = 0; t < sp.te.size(); ++t) {
        const double val = pte[t];
        if (std::isfinite(val)) {
          const int idx = sp.te[t];
          oof_sum[static_cast<std::size_t>(idx)] += val;
          oof_cnt[static_cast<std::size_t>(idx)] += 1;
        }
      }
    }
    double* dst = oof_ptr + static_cast<std::size_t>(k) * static_cast<std::size_t>(nr);
    for (int i = 0; i < nr; ++i) {
      if (oof_cnt[static_cast<std::size_t>(i)] > 0) {
        dst[i] = oof_sum[static_cast<std::size_t>(i)] / static_cast<double>(oof_cnt[static_cast<std::size_t>(i)]);
      }
    }
  }

  CharacterMatrix stop_labels(S, K);
  for (int k = 0; k < K; ++k) {
    for (int s = 0; s < S; ++s) {
      stop_labels(s, k) = glm_stop_label(stop_status[static_cast<std::size_t>(k) * S + s]);
    }
  }
  // The split fields, when requested, follow the two mandatory GLM outputs.
  List out(2 + need_te_store + keep_split_preds + (keep_split_preds && has_eval));
  CharacterVector fields(out.size());
  out[0] = oof_mat;
  fields[0] = "oof_mat";
  out[1] = stop_labels;
  fields[1] = "stop_status";
  if (need_te_store) {
    List te_list(S);
    for (int s = 0; s < S; ++s) {
      const SplitSpec& sp = splits[static_cast<std::size_t>(s)];
      if (!sp.active) {
        te_list[s] = R_NilValue;
        continue;
      }
      const int n_te = static_cast<int>(sp.te.size());
      NumericMatrix M_te(n_te, K);
      double* mp = REAL(M_te);
      for (int k = 0; k < K; ++k) {
        const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
        const std::vector<double>& pte = te_preds_flat[ks];
        std::copy(pte.begin(), pte.end(), mp + static_cast<std::size_t>(k) * static_cast<std::size_t>(n_te));
      }
      te_list[s] = M_te;
    }
    out[2] = te_list;
    fields[2] = "split_te_preds";
  }
  if (keep_split_preds) {
    List tp_list(S);
    List ev_list = has_eval ? List(S) : List(0);
    for (int s = 0; s < S; ++s) {
      const SplitSpec& sp = splits[static_cast<std::size_t>(s)];
      if (!sp.active) {
        tp_list[s] = R_NilValue;
        if (has_eval) ev_list[s] = R_NilValue;
        continue;
      }
      const int n_tp = static_cast<int>(sp.tr_pres.size());
      NumericMatrix M_tp(n_tp, K);
      double* mp = REAL(M_tp);
      for (int k = 0; k < K; ++k) {
        const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
        const std::vector<double>& ptp = tr_pres_preds_flat[ks];
        std::copy(ptp.begin(), ptp.end(), mp + static_cast<std::size_t>(k) * static_cast<std::size_t>(n_tp));
      }
      tp_list[s] = M_tp;
      if (has_eval) {
        const int n_te = static_cast<int>(sp.te.size());
        NumericMatrix M_ev(n_te, K);
        double* me = REAL(M_ev);
        for (int k = 0; k < K; ++k) {
          const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
          const std::vector<double>& pev = eval_te_preds_flat[ks];
          std::copy(pev.begin(), pev.end(), me + static_cast<std::size_t>(k) * static_cast<std::size_t>(n_te));
        }
        ev_list[s] = M_ev;
      }
    }
    out[3] = tp_list;
    fields[3] = "split_tr_pres_preds";
    if (has_eval) {
      out[4] = ev_list;
      fields[4] = "split_eval_te_preds";
    }
  }
  out.names() = fields;
  return out;
}

// [[Rcpp::export(rng = false)]]
List fit_cv_biv_sre_cpp(const NumericMatrix& X,
                        const NumericVector& y,
                        const IntegerMatrix& state_mat,
                        const IntegerVector& v1_idx0,
                        const IntegerVector& v2_idx0,
                        double quant = 0.025,
                        bool return_split_te = false,
                        bool keep_split_preds = false,
                        Rcpp::Nullable<NumericMatrix> eval_X = R_NilValue,
                        int n_threads = 1) {
  const int nr = X.nrow();
  const int V = X.ncol();
  const int S = state_mat.ncol();
  const int K = v1_idx0.size();
  if (y.size() != nr || state_mat.nrow() != nr) {
    stop("`y` length and `nrow(state_mat)` must match `nrow(X)`.");
  }
  if (v2_idx0.size() != K) stop("`v1_idx0` and `v2_idx0` must have identical length.");
  if (!std::isfinite(quant) || quant < 0.0 || quant >= 0.5) {
    stop("SRE `quant` must be in [0, 0.5).");
  }
  if (n_threads < 1) stop("`n_threads` must be positive.");

  const double* xptr = REAL(X);
  const double* yptr = REAL(y);
  const int* stptr = INTEGER(state_mat);
  const int* v1p = INTEGER(v1_idx0);
  const int* v2p = INTEGER(v2_idx0);
  for (int k = 0; k < K; ++k) {
    if (v1p[k] < 0 || v1p[k] >= V || v2p[k] < 0 || v2p[k] >= V) {
      stop("Pair variable index out of bounds for `X`.");
    }
  }

  const bool has_eval = eval_X.isNotNull();
  NumericMatrix eval_mat_keep;
  const double* evptr = nullptr;
  if (has_eval) {
    eval_mat_keep = NumericMatrix(eval_X);
    if (eval_mat_keep.nrow() != nr || eval_mat_keep.ncol() != V) {
      stop("`eval_X` dimensions must match `X`.");
    }
    evptr = REAL(eval_mat_keep);
  }

  struct SreSplit {
    bool active = false;
    std::vector<int> te;
    std::vector<int> tr_pres;
    std::vector<double> q_lo;
    std::vector<double> q_hi;
  };
  std::vector<SreSplit> splits(static_cast<std::size_t>(S));
  std::vector<double> buf;
  for (int s = 0; s < S; ++s) {
    SreSplit& sp = splits[static_cast<std::size_t>(s)];
    const int* col = stptr + static_cast<std::size_t>(s) * static_cast<std::size_t>(nr);
    int n1 = 0, n0 = 0;
    for (int i = 0; i < nr; ++i) {
      if (col[i] == 1) {
        if (yptr[i] == 1.0) {
          ++n1;
          sp.tr_pres.push_back(i);
        } else if (yptr[i] == 0.0) {
          ++n0;
        }
      } else if (col[i] == 0) {
        sp.te.push_back(i);
      }
    }
    if (sp.te.empty() || n1 < 1 || n0 < 1) continue;
    sp.active = true;
    sp.q_lo.resize(static_cast<std::size_t>(V), NA_REAL);
    sp.q_hi.resize(static_cast<std::size_t>(V), NA_REAL);
    for (int v = 0; v < V; ++v) {
      const double* xv = xptr + static_cast<std::size_t>(v) * static_cast<std::size_t>(nr);
      buf.clear();
      buf.reserve(sp.tr_pres.size());
      for (int idx : sp.tr_pres) {
        const double val = xv[idx];
        if (!std::isnan(val)) buf.push_back(val);
      }
      std::sort(buf.begin(), buf.end());
      sp.q_lo[static_cast<std::size_t>(v)] = r_quantile_type7_sorted(buf, quant);
      sp.q_hi[static_cast<std::size_t>(v)] = r_quantile_type7_sorted(buf, 1.0 - quant);
    }
  }

  const bool need_te_store = return_split_te || keep_split_preds;
  const std::size_t KS = static_cast<std::size_t>(K) * static_cast<std::size_t>(S);
  std::vector<std::vector<double>> te_preds_flat(KS);
  std::vector<std::vector<double>> tr_pres_preds_flat(keep_split_preds ? KS : 0U);
  std::vector<std::vector<double>> eval_te_preds_flat((keep_split_preds && has_eval) ? KS : 0U);

  for (int k = 0; k < K; ++k) {
    for (int s = 0; s < S; ++s) {
      const SreSplit& sp = splits[static_cast<std::size_t>(s)];
      if (!sp.active) continue;
      const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
      te_preds_flat[ks].resize(sp.te.size());
      if (keep_split_preds) {
        tr_pres_preds_flat[ks].resize(sp.tr_pres.size());
        if (has_eval) {
          eval_te_preds_flat[ks].resize(sp.te.size());
        }
      }
    }
  }

  [[maybe_unused]] const int eff_t = resolve_omp_threads(n_threads, KS, 8);
  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(eff_t) if(eff_t > 1)
#endif
  for (std::ptrdiff_t ks_s = 0; ks_s < static_cast<std::ptrdiff_t>(KS); ++ks_s) {
    if (failed.load(std::memory_order_relaxed)) continue;
    try {
      const std::size_t ks = static_cast<std::size_t>(ks_s);
      const int k = static_cast<int>(ks / static_cast<std::size_t>(S));
      const int s = static_cast<int>(ks % static_cast<std::size_t>(S));
      const SreSplit& sp = splits[static_cast<std::size_t>(s)];
      if (!sp.active) continue;

      const int v1 = v1p[k], v2 = v2p[k];
      const double lo1 = sp.q_lo[static_cast<std::size_t>(v1)];
      const double hi1 = sp.q_hi[static_cast<std::size_t>(v1)];
      const double lo2 = sp.q_lo[static_cast<std::size_t>(v2)];
      const double hi2 = sp.q_hi[static_cast<std::size_t>(v2)];
      const double* col1 = xptr + static_cast<std::size_t>(v1) * static_cast<std::size_t>(nr);
      const double* col2 = xptr + static_cast<std::size_t>(v2) * static_cast<std::size_t>(nr);

      auto eval_pt = [&](double a, double b) -> double {
        if (!std::isfinite(a) || !std::isfinite(b)) return NA_REAL;
        return (a >= lo1 && a <= hi1 && b >= lo2 && b <= hi2) ? 1.0 : 0.0;
      };

      const std::size_t n_te = sp.te.size();
      double* pte = te_preds_flat[ks].data();
      for (std::size_t t = 0; t < n_te; ++t) {
        const int idx = sp.te[t];
        pte[t] = eval_pt(col1[idx], col2[idx]);
      }
      if (keep_split_preds) {
        const std::size_t n_tp = sp.tr_pres.size();
        double* ptp = tr_pres_preds_flat[ks].data();
        for (std::size_t t = 0; t < n_tp; ++t) {
          const int idx = sp.tr_pres[t];
          ptp[t] = eval_pt(col1[idx], col2[idx]);
        }
        if (has_eval) {
          const double* ev1 = evptr + static_cast<std::size_t>(v1) * static_cast<std::size_t>(nr);
          const double* ev2 = evptr + static_cast<std::size_t>(v2) * static_cast<std::size_t>(nr);
          double* pev = eval_te_preds_flat[ks].data();
          for (std::size_t t = 0; t < n_te; ++t) {
            const int idx = sp.te[t];
            pev[t] = eval_pt(ev1[idx], ev2[idx]);
          }
        }
      }
    } catch (...) {
#ifdef _OPENMP
      #pragma omp critical(fesm_biv_sre_cv_err)
#endif
      {
        if (!eptr) {
          eptr = std::current_exception();
          failed.store(true, std::memory_order_relaxed);
        }
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  NumericMatrix oof_mat(nr, K);
  double* oof_ptr = REAL(oof_mat);
  std::fill(oof_ptr, oof_ptr + static_cast<std::size_t>(nr) * static_cast<std::size_t>(K), NA_REAL);

  std::vector<double> oof_sum(static_cast<std::size_t>(nr));
  std::vector<int> oof_cnt(static_cast<std::size_t>(nr));
  for (int k = 0; k < K; ++k) {
    std::fill(oof_sum.begin(), oof_sum.end(), 0.0);
    std::fill(oof_cnt.begin(), oof_cnt.end(), 0);
    for (int s = 0; s < S; ++s) {
      const SreSplit& sp = splits[static_cast<std::size_t>(s)];
      if (!sp.active) continue;
      const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
      const std::vector<double>& pte = te_preds_flat[ks];
      for (std::size_t t = 0; t < sp.te.size(); ++t) {
        const double val = pte[t];
        if (std::isfinite(val)) {
          const int idx = sp.te[t];
          oof_sum[static_cast<std::size_t>(idx)] += val;
          oof_cnt[static_cast<std::size_t>(idx)] += 1;
        }
      }
    }
    double* dst = oof_ptr + static_cast<std::size_t>(k) * static_cast<std::size_t>(nr);
    for (int i = 0; i < nr; ++i) {
      if (oof_cnt[static_cast<std::size_t>(i)] > 0) {
        dst[i] = oof_sum[static_cast<std::size_t>(i)] / static_cast<double>(oof_cnt[static_cast<std::size_t>(i)]);
      }
    }
  }

  // SRE always returns the OOF matrix and may retain the same split fields.
  List out(1 + need_te_store + keep_split_preds + (keep_split_preds && has_eval));
  CharacterVector fields(out.size());
  out[0] = oof_mat;
  fields[0] = "oof_mat";
  if (need_te_store) {
    List te_list(S);
    for (int s = 0; s < S; ++s) {
      const SreSplit& sp = splits[static_cast<std::size_t>(s)];
      if (!sp.active) {
        te_list[s] = R_NilValue;
        continue;
      }
      const int n_te = static_cast<int>(sp.te.size());
      NumericMatrix M_te(n_te, K);
      double* mp = REAL(M_te);
      for (int k = 0; k < K; ++k) {
        const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
        const std::vector<double>& pte = te_preds_flat[ks];
        std::copy(pte.begin(), pte.end(), mp + static_cast<std::size_t>(k) * static_cast<std::size_t>(n_te));
      }
      te_list[s] = M_te;
    }
    out[1] = te_list;
    fields[1] = "split_te_preds";
  }
  if (keep_split_preds) {
    List tp_list(S);
    List ev_list = has_eval ? List(S) : List(0);
    for (int s = 0; s < S; ++s) {
      const SreSplit& sp = splits[static_cast<std::size_t>(s)];
      if (!sp.active) {
        tp_list[s] = R_NilValue;
        if (has_eval) ev_list[s] = R_NilValue;
        continue;
      }
      const int n_tp = static_cast<int>(sp.tr_pres.size());
      NumericMatrix M_tp(n_tp, K);
      double* mp = REAL(M_tp);
      for (int k = 0; k < K; ++k) {
        const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
        const std::vector<double>& ptp = tr_pres_preds_flat[ks];
        std::copy(ptp.begin(), ptp.end(), mp + static_cast<std::size_t>(k) * static_cast<std::size_t>(n_tp));
      }
      tp_list[s] = M_tp;
      if (has_eval) {
        const int n_te = static_cast<int>(sp.te.size());
        NumericMatrix M_ev(n_te, K);
        double* me = REAL(M_ev);
        for (int k = 0; k < K; ++k) {
          const std::size_t ks = static_cast<std::size_t>(k) * static_cast<std::size_t>(S) + static_cast<std::size_t>(s);
          const std::vector<double>& pev = eval_te_preds_flat[ks];
          std::copy(pev.begin(), pev.end(), me + static_cast<std::size_t>(k) * static_cast<std::size_t>(n_te));
        }
        ev_list[s] = M_ev;
      }
    }
    out[2] = tp_list;
    fields[2] = "split_tr_pres_preds";
    if (has_eval) {
      out[3] = ev_list;
      fields[3] = "split_eval_te_preds";
    }
  }
  out.names() = fields;
  return out;
}

// Exact R-parity row weighted mean ignoring non-finite entries:
// Matches R's sum(vo[ok] * w[ok]) / sum(w[ok]) using IEEE-754 double products
// and long double (R LDOUBLE) summation for 0.0 ULP bit-identity.
// [[Rcpp::export(rng = false)]]
NumericVector weighted_row_mean_na_cpp(const NumericMatrix& M,
                                       const NumericVector& w) {
  const int nr = M.nrow();
  const int nc = M.ncol();
  if (w.size() != nc) {
    stop("`length(w)` must match `ncol(M)`.");
  }
  NumericVector out(nr);
  if (nr == 0) return out;
  const double* mptr = REAL(M);
  const double* wptr = REAL(w);
  double* optr = REAL(out);

  for (int i = 0; i < nr; ++i) {
    long double s_num = 0.0L;
    long double s_den = 0.0L;
    bool any_ok = false;
    for (int j = 0; j < nc; ++j) {
      const double v = mptr[static_cast<std::size_t>(i) + static_cast<std::size_t>(j) * static_cast<std::size_t>(nr)];
      if (std::isfinite(v)) {
        const double wj = wptr[j];
        const double prod = v * wj;
        s_num += static_cast<long double>(prod);
        s_den += static_cast<long double>(wj);
        any_ok = true;
      }
    }
    optr[i] = any_ok ? (static_cast<double>(s_num) / static_cast<double>(s_den)) : NA_REAL;
  }
  return out;
}
