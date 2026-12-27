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

namespace fesm_vp {

// 2-pass Modified Gram-Schmidt extracting an orthonormal column basis Q (m x r)
// from an (m x k) column-major matrix A. Returns rank r.
static inline int orthonormal_basis_mgs(const double* A, int m, int k,
                                        std::vector<double>& Q,
                                        double rel_tol = 1e-11) {
  Q.clear();
  if (m <= 0 || k <= 0) return 0;
  Q.reserve(static_cast<size_t>(m) * static_cast<size_t>(k));
  std::vector<double> col(static_cast<size_t>(m));
  int rank = 0;

  double max_col_norm = 0.0;
  std::vector<double> init_norms(static_cast<size_t>(k), 0.0);
  for (int j = 0; j < k; ++j) {
    const double* aj = A + static_cast<size_t>(j) * static_cast<size_t>(m);
    double s = 0.0;
    for (int i = 0; i < m; ++i) s += aj[i] * aj[i];
    init_norms[static_cast<size_t>(j)] = std::sqrt(s);
    if (init_norms[static_cast<size_t>(j)] > max_col_norm) {
      max_col_norm = init_norms[static_cast<size_t>(j)];
    }
  }
  if (max_col_norm <= 0.0) return 0;
  const double abs_tol = rel_tol * max_col_norm;

  for (int j = 0; j < k; ++j) {
    if (init_norms[static_cast<size_t>(j)] <= abs_tol) continue;
    const double* aj = A + static_cast<size_t>(j) * static_cast<size_t>(m);
    for (int i = 0; i < m; ++i) col[static_cast<size_t>(i)] = aj[i];

    // Two orthogonalization passes for machine-precision orthogonality
    for (int pass = 0; pass < 2; ++pass) {
      for (int q = 0; q < rank; ++q) {
        const double* qq = Q.data() + static_cast<size_t>(q) * static_cast<size_t>(m);
        double dot = 0.0;
        for (int i = 0; i < m; ++i) dot += qq[i] * col[static_cast<size_t>(i)];
        for (int i = 0; i < m; ++i) col[static_cast<size_t>(i)] -= dot * qq[i];
      }
    }
    double norm2 = 0.0;
    for (int i = 0; i < m; ++i) norm2 += col[static_cast<size_t>(i)] * col[static_cast<size_t>(i)];
    double norm = std::sqrt(norm2);
    if (norm > abs_tol && norm > rel_tol * init_norms[static_cast<size_t>(j)]) {
      double inv = 1.0 / norm;
      Q.resize(static_cast<size_t>(rank + 1) * static_cast<size_t>(m));
      double* dst = Q.data() + static_cast<size_t>(rank) * static_cast<size_t>(m);
      for (int i = 0; i < m; ++i) dst[i] = col[static_cast<size_t>(i)] * inv;
      ++rank;
      if (rank >= m) break;
    }
  }
  return rank;
}

// Project out an existing orthonormal basis Q0 (m x r0) from A (m x k) (2-pass),
// then orthonormalize the residual columns into Q_out (m x r_out).
static inline int orthogonal_complement_basis(const double* Q0, int r0,
                                              const double* A, int m, int k,
                                              std::vector<double>& Q_out,
                                              double rel_tol = 1e-11) {
  Q_out.clear();
  if (m <= 0 || k <= 0) return 0;
  std::vector<double> rem;
  rem.reserve(static_cast<size_t>(m) * static_cast<size_t>(k));
  std::vector<double> col(static_cast<size_t>(m));
  int n_kept = 0;
  for (int j = 0; j < k; ++j) {
    const double* aj = A + static_cast<size_t>(j) * static_cast<size_t>(m);
    double orig_n2 = 0.0;
    for (int i = 0; i < m; ++i) {
      col[static_cast<size_t>(i)] = aj[i];
      orig_n2 += aj[i] * aj[i];
    }
    const double orig_norm = std::sqrt(orig_n2);
    if (orig_norm <= 0.0) continue;
    for (int pass = 0; pass < 2; ++pass) {
      for (int q = 0; q < r0; ++q) {
        const double* qq = Q0 + static_cast<size_t>(q) * static_cast<size_t>(m);
        double dot = 0.0;
        for (int i = 0; i < m; ++i) dot += qq[i] * col[static_cast<size_t>(i)];
        for (int i = 0; i < m; ++i) col[static_cast<size_t>(i)] -= dot * qq[i];
      }
    }
    double rem_n2 = 0.0;
    for (int i = 0; i < m; ++i) rem_n2 += col[static_cast<size_t>(i)] * col[static_cast<size_t>(i)];
    if (std::sqrt(rem_n2) > rel_tol * orig_norm) {
      rem.insert(rem.end(), col.begin(), col.end());
      ++n_kept;
    }
  }
  if (n_kept == 0) return 0;
  return orthonormal_basis_mgs(rem.data(), m, n_kept, Q_out, rel_tol);
}

// Small dense Gaussian elimination with partial pivoting: solves A * x = b (n x n, row-major A).
static inline bool solve_small_linear(std::vector<double> A, std::vector<double> b,
                                      int n, std::vector<double>& x) {
  x.assign(static_cast<size_t>(n), 0.0);
  if (n <= 0) return true;
  for (int col = 0; col < n; ++col) {
    int piv = col;
    double best = std::abs(A[static_cast<size_t>(col) * static_cast<size_t>(n) + static_cast<size_t>(col)]);
    for (int row = col + 1; row < n; ++row) {
      double v = std::abs(A[static_cast<size_t>(row) * static_cast<size_t>(n) + static_cast<size_t>(col)]);
      if (v > best) { best = v; piv = row; }
    }
    if (!std::isfinite(best) || best <= 1e-13) return false;
    if (piv != col) {
      for (int j = col; j < n; ++j) {
        std::swap(A[static_cast<size_t>(col) * static_cast<size_t>(n) + static_cast<size_t>(j)],
                  A[static_cast<size_t>(piv) * static_cast<size_t>(n) + static_cast<size_t>(j)]);
      }
      std::swap(b[static_cast<size_t>(col)], b[static_cast<size_t>(piv)]);
    }
    const double diag = A[static_cast<size_t>(col) * static_cast<size_t>(n) + static_cast<size_t>(col)];
    for (int row = col + 1; row < n; ++row) {
      double f = A[static_cast<size_t>(row) * static_cast<size_t>(n) + static_cast<size_t>(col)] / diag;
      A[static_cast<size_t>(row) * static_cast<size_t>(n) + static_cast<size_t>(col)] = 0.0;
      for (int j = col + 1; j < n; ++j) {
        A[static_cast<size_t>(row) * static_cast<size_t>(n) + static_cast<size_t>(j)] -=
          f * A[static_cast<size_t>(col) * static_cast<size_t>(n) + static_cast<size_t>(j)];
      }
      b[static_cast<size_t>(row)] -= f * b[static_cast<size_t>(col)];
    }
  }
  for (int row = n - 1; row >= 0; --row) {
    double s = b[static_cast<size_t>(row)];
    for (int j = row + 1; j < n; ++j) {
      s -= A[static_cast<size_t>(row) * static_cast<size_t>(n) + static_cast<size_t>(j)] * x[static_cast<size_t>(j)];
    }
    double diag = A[static_cast<size_t>(row) * static_cast<size_t>(n) + static_cast<size_t>(row)];
    if (!std::isfinite(diag) || std::abs(diag) <= 1e-13) return false;
    x[static_cast<size_t>(row)] = s / diag;
  }
  return true;
}

} // namespace fesm_vp

// ============================================================================
// Compiled C++17 OpenMP QR-Projector Per-Cell Raster Variance Partitioning (F4)
// Supports anova_type2 (0), anova_type1 (1), and Henderson vc_mom (2),
// with omit_cell (0) and cell-specific QR refit_cell (1).
// Guarantees bit-identical 1T == 8T output (cells are strictly independent).
// ============================================================================
// [[Rcpp::export(rng = false)]]
NumericMatrix varpart_raster_chunk_cpp(NumericMatrix Y,
                                       NumericMatrix Q_full,
                                       NumericMatrix Q_terms,
                                       IntegerVector term_col_start,
                                       IntegerVector term_col_len,
                                       NumericMatrix C_inv,
                                       int method_code,
                                       int na_action_code,
                                       double var_tol,
                                       NumericMatrix X_full,
                                       IntegerVector x_assign,
                                       IntegerMatrix m0_mask,
                                       NumericMatrix Z_all,
                                       IntegerVector z_col_start,
                                       IntegerVector z_col_len,
                                       int n_threads = 1) {
  const int n_cells = Y.nrow();
  const int L       = Y.ncol();
  const int n_terms = term_col_start.size();

  if (n_cells < 0 || L < 2) {
    stop("`Y` must have at least 2 layers (columns) in `varpart_raster_chunk_cpp`.");
  }
  if (n_terms < 1 || term_col_len.size() != n_terms) {
    stop("`term_col_start` and `term_col_len` must have matching length >= 1.");
  }
  if (method_code < 0 || method_code > 2) {
    stop("`method_code` must be 0 (anova_type2), 1 (anova_type1), or 2 (vc_mom).");
  }
  if (na_action_code < 0 || na_action_code > 1) {
    stop("`na_action_code` must be 0 (omit_cell) or 1 (refit_cell).");
  }
  if (!std::isfinite(var_tol) || var_tol < 0.0) {
    stop("`var_tol` must be finite and non-negative.");
  }
  if (Q_full.nrow() != L || Q_full.ncol() < 1 || Q_full.ncol() > L) {
    stop("`Q_full` dimensions are incompatible with `Y`.");
  }
  if (Q_terms.nrow() != L) {
    stop("`Q_terms` must have nrow == ncol(Y).");
  }
  const int r_full = Q_full.ncol();
  const int r_qtot = Q_terms.ncol();
  for (int k = 0; k < n_terms; ++k) {
    int st = term_col_start[k];
    int ln = term_col_len[k];
    if (st < 0 || ln < 0 || st + ln > r_qtot) {
      stop("`term_col_start`/`term_col_len` exceed `Q_terms` column bounds.");
    }
  }
  if (method_code == 2) {
    if (C_inv.nrow() != n_terms + 1 || C_inv.ncol() != n_terms + 1) {
      stop("`C_inv` must be (n_terms + 1) x (n_terms + 1) when `method_code == 2`.");
    }
  }
  const int p_full = X_full.ncol();
  if (na_action_code == 1) {
    if (X_full.nrow() != L || p_full < 2 || x_assign.size() != p_full) {
      stop("`X_full` and `x_assign` must match `Y` when `na_action_code == 1`.");
    }
    if (m0_mask.nrow() != n_terms || m0_mask.ncol() != n_terms + 1) {
      stop("`m0_mask` must be n_terms x (n_terms + 1) when `na_action_code == 1`.");
    }
    for (int j = 0; j < p_full; ++j) {
      int asg = x_assign[j];
      if (asg == NA_INTEGER || asg < 0 || asg > n_terms) {
        stop("`x_assign` entries must lie in [0, n_terms] when `na_action_code == 1`.");
      }
    }
    if (method_code == 2) {
      if (Z_all.nrow() != L || z_col_start.size() != n_terms || z_col_len.size() != n_terms) {
        stop("`Z_all`, `z_col_start`, and `z_col_len` are invalid for `vc_mom` refit.");
      }
      for (int k = 0; k < n_terms; ++k) {
        if (z_col_start[k] < 0 || z_col_len[k] < 1 || z_col_start[k] + z_col_len[k] > Z_all.ncol()) {
          stop("`z_col_start`/`z_col_len` exceed `Z_all` column bounds.");
        }
      }
    }
  }

  // Output columns: pct_1..pct_T, pct_residual, total_var, total_sd, r_squared, dominant_source
  const int n_out = n_terms + 5;
  NumericMatrix out(n_cells, n_out);
  std::fill(out.begin(), out.end(), NA_REAL);
  if (n_cells == 0) return out;

  const double* y_ptr    = REAL(Y);
  const double* qf_ptr   = REAL(Q_full);
  const double* qt_ptr   = REAL(Q_terms);
  const int*    t_st     = INTEGER(term_col_start);
  const int*    t_ln     = INTEGER(term_col_len);
  const double* cinv_ptr = (method_code == 2) ? REAL(C_inv) : nullptr;
  const double* xf_ptr   = (na_action_code == 1) ? REAL(X_full) : nullptr;
  const int*    xa_ptr   = (na_action_code == 1) ? INTEGER(x_assign) : nullptr;
  const int*    m0_ptr   = (na_action_code == 1) ? INTEGER(m0_mask) : nullptr;
  const double* z_ptr    = (na_action_code == 1 && method_code == 2) ? REAL(Z_all) : nullptr;
  const int*    z_st     = (na_action_code == 1 && method_code == 2) ? INTEGER(z_col_start) : nullptr;
  const int*    z_ln     = (na_action_code == 1 && method_code == 2) ? INTEGER(z_col_len) : nullptr;
  double*       out_ptr  = REAL(out);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
  const int eff_nt = (nt > 1 && n_cells > 1) ? nt : 1;
#else
  (void)n_threads;
  const int eff_nt = 1;
#endif
  const size_t nc_sz = static_cast<size_t>(n_cells);
  const size_t L_sz  = static_cast<size_t>(L);
  const int K1 = n_terms + 1;

  struct VpScratch {
    std::vector<double> yc, res, qf_dot, ss_vec, pct;
    std::vector<int> fin_idx, d_k_vec;
    std::vector<double> y_sub, X_sub, A_tmp, Q_full_m, Q_base, Q_delta;
    std::vector<std::vector<double>> Q_delta_all;
  };
  std::vector<VpScratch> scratch_pool(static_cast<size_t>(eff_nt));
  for (int t = 0; t < eff_nt; ++t) {
    auto& s = scratch_pool[static_cast<size_t>(t)];
    s.yc.resize(L_sz);
    s.res.resize(L_sz);
    s.qf_dot.resize(static_cast<size_t>(r_full));
    s.ss_vec.resize(static_cast<size_t>(K1));
    s.pct.resize(static_cast<size_t>(K1));
    if (na_action_code == 1) {
      s.fin_idx.reserve(L_sz);
      s.y_sub.reserve(L_sz);
      s.X_sub.reserve(L_sz * static_cast<size_t>(p_full));
      s.A_tmp.reserve(L_sz * static_cast<size_t>(p_full));
      if (method_code == 2) {
        s.Q_delta_all.resize(static_cast<size_t>(n_terms));
        s.d_k_vec.resize(static_cast<size_t>(n_terms), 0);
      }
    }
  }
  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

#ifdef _OPENMP
#pragma omp parallel num_threads(eff_nt) if(eff_nt > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    auto& sc = scratch_pool[static_cast<size_t>(tid)];
    auto& yc = sc.yc;
    auto& res = sc.res;
    auto& qf_dot = sc.qf_dot;
    auto& ss_vec = sc.ss_vec;
    auto& pct = sc.pct;
    auto& fin_idx = sc.fin_idx;
    auto& y_sub = sc.y_sub;
    auto& X_sub = sc.X_sub;
    auto& A_tmp = sc.A_tmp;
    auto& Q_full_m = sc.Q_full_m;
    auto& Q_base = sc.Q_base;
    auto& Q_delta = sc.Q_delta;
    auto& Q_delta_all = sc.Q_delta_all;
    auto& d_k_vec = sc.d_k_vec;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n_cells; ++i) {
      if (failed.load(std::memory_order_relaxed)) continue;
      try {
      const size_t idx_i = static_cast<size_t>(i);
      int n_fin = 0;
      double sum_y = 0.0;
      for (int l = 0; l < L; ++l) {
        double v = y_ptr[idx_i + static_cast<size_t>(l) * nc_sz];
        if (std::isfinite(v)) {
          sum_y += v;
          ++n_fin;
        }
      }

      if (n_fin == L) {
        // Fast path: complete finite cell using precomputed orthonormal QR projectors
        const double mean_y = sum_y / static_cast<double>(L);
        double sst = 0.0;
        for (int l = 0; l < L; ++l) {
          double d = y_ptr[idx_i + static_cast<size_t>(l) * nc_sz] - mean_y;
          yc[static_cast<size_t>(l)] = d;
          sst += d * d;
        }
        const double total_var = sst / static_cast<double>(L - 1);
        const double total_sd  = std::sqrt(std::max(0.0, total_var));
        out_ptr[idx_i + static_cast<size_t>(n_terms + 1) * nc_sz] = total_var;
        out_ptr[idx_i + static_cast<size_t>(n_terms + 2) * nc_sz] = total_sd;

        if (!std::isfinite(total_var) || total_var <= var_tol || sst <= 0.0) {
          continue;
        }

        // Residual vector r = yc - Q_full * (Q_full^T * yc)
        for (int q = 0; q < r_full; ++q) {
          const double* qq = qf_ptr + static_cast<size_t>(q) * L_sz;
          double dot = 0.0;
          for (int l = 0; l < L; ++l) dot += qq[l] * yc[static_cast<size_t>(l)];
          qf_dot[static_cast<size_t>(q)] = dot;
        }
        for (int l = 0; l < L; ++l) res[static_cast<size_t>(l)] = yc[static_cast<size_t>(l)];
        for (int q = 0; q < r_full; ++q) {
          const double* qq = qf_ptr + static_cast<size_t>(q) * L_sz;
          const double d = qf_dot[static_cast<size_t>(q)];
          for (int l = 0; l < L; ++l) res[static_cast<size_t>(l)] -= d * qq[l];
        }
        double sse = 0.0;
        for (int l = 0; l < L; ++l) sse += res[static_cast<size_t>(l)] * res[static_cast<size_t>(l)];
        if (sse < 1e-30 * sst) sse = 0.0;

        double r2 = 1.0 - sse / sst;
        if (r2 < 0.0) r2 = 0.0;
        if (r2 > 1.0) r2 = 1.0;

        for (int k = 0; k < n_terms; ++k) {
          const int st = t_st[k];
          const int ln = t_ln[k];
          double ssk = 0.0;
          for (int q = st; q < st + ln; ++q) {
            const double* qq = qt_ptr + static_cast<size_t>(q) * L_sz;
            double dot = 0.0;
            for (int l = 0; l < L; ++l) dot += qq[l] * yc[static_cast<size_t>(l)];
            ssk += dot * dot;
          }
          ss_vec[static_cast<size_t>(k)] = ssk;
        }
        ss_vec[static_cast<size_t>(n_terms)] = sse;

        bool shares_ok = false;
        if (method_code == 0 || method_code == 1) {
          double tot_ss = 0.0;
          for (int k = 0; k < K1; ++k) tot_ss += ss_vec[static_cast<size_t>(k)];
          if (tot_ss > 0.0 && std::isfinite(tot_ss)) {
            const double scale = 100.0 / tot_ss;
            for (int k = 0; k < K1; ++k) pct[static_cast<size_t>(k)] = ss_vec[static_cast<size_t>(k)] * scale;
            shares_ok = true;
          }
        } else {
          // Henderson/ANOVA Method-of-Moments variance components: vc = max(0, C_inv %*% ss_vec)
          double vc_sum = 0.0;
          for (int r = 0; r < K1; ++r) {
            double v = 0.0;
            for (int c = 0; c < K1; ++c) {
              v += cinv_ptr[static_cast<size_t>(r) + static_cast<size_t>(c) * static_cast<size_t>(K1)] *
                   ss_vec[static_cast<size_t>(c)];
            }
            if (!std::isfinite(v) || v < 0.0) v = 0.0;
            pct[static_cast<size_t>(r)] = v;
            vc_sum += v;
          }
          if (vc_sum > 0.0 && std::isfinite(vc_sum)) {
            const double scale = 100.0 / vc_sum;
            for (int r = 0; r < K1; ++r) pct[static_cast<size_t>(r)] *= scale;
            shares_ok = true;
          }
        }

        if (shares_ok) {
          int best_k = 0;
          double best_v = pct[0];
          for (int k = 0; k < K1; ++k) {
            out_ptr[idx_i + static_cast<size_t>(k) * nc_sz] = pct[static_cast<size_t>(k)];
            if (pct[static_cast<size_t>(k)] > best_v) {
              best_v = pct[static_cast<size_t>(k)];
              best_k = k;
            }
          }
          out_ptr[idx_i + static_cast<size_t>(n_terms + 3) * nc_sz] = r2;
          out_ptr[idx_i + static_cast<size_t>(n_terms + 4) * nc_sz] = static_cast<double>(best_k + 1);
        }
      } else if (na_action_code == 1 && n_fin >= 2) {
        // Cell-specific QR refit on the finite layers
        fin_idx.clear();
        y_sub.clear();
        for (int l = 0; l < L; ++l) {
          double v = y_ptr[idx_i + static_cast<size_t>(l) * nc_sz];
          if (std::isfinite(v)) {
            fin_idx.push_back(l);
            y_sub.push_back(v);
          }
        }
        const int m = n_fin;
        const double mean_y = sum_y / static_cast<double>(m);
        double sst = 0.0;
        for (int a = 0; a < m; ++a) {
          y_sub[static_cast<size_t>(a)] -= mean_y;
          sst += y_sub[static_cast<size_t>(a)] * y_sub[static_cast<size_t>(a)];
        }
        const double total_var = sst / static_cast<double>(m - 1);
        const double total_sd  = std::sqrt(std::max(0.0, total_var));
        out_ptr[idx_i + static_cast<size_t>(n_terms + 1) * nc_sz] = total_var;
        out_ptr[idx_i + static_cast<size_t>(n_terms + 2) * nc_sz] = total_sd;
        if (!std::isfinite(total_var) || total_var <= var_tol || sst <= 0.0) {
          continue;
        }

        // Extract X_sub (m x p_full)
        X_sub.resize(static_cast<size_t>(m) * static_cast<size_t>(p_full));
        for (int j = 0; j < p_full; ++j) {
          const double* xcol = xf_ptr + static_cast<size_t>(j) * L_sz;
          double* dst = X_sub.data() + static_cast<size_t>(j) * static_cast<size_t>(m);
          for (int a = 0; a < m; ++a) dst[a] = xcol[fin_idx[static_cast<size_t>(a)]];
        }

        int r_full_m = fesm_vp::orthonormal_basis_mgs(X_sub.data(), m, p_full, Q_full_m);
        if (r_full_m < 2) continue;

        // Compute SSE_m = ||y_sub - Q_full_m * (Q_full_m^T * y_sub)||^2
        std::vector<double> r_sub(y_sub);
        for (int q = 0; q < r_full_m; ++q) {
          const double* qq = Q_full_m.data() + static_cast<size_t>(q) * static_cast<size_t>(m);
          double dot = 0.0;
          for (int a = 0; a < m; ++a) dot += qq[a] * y_sub[static_cast<size_t>(a)];
          for (int a = 0; a < m; ++a) r_sub[static_cast<size_t>(a)] -= dot * qq[a];
        }
        double sse = 0.0;
        for (int a = 0; a < m; ++a) sse += r_sub[static_cast<size_t>(a)] * r_sub[static_cast<size_t>(a)];
        if (sse < 1e-30 * sst) sse = 0.0;
        double r2 = 1.0 - sse / sst;
        if (r2 < 0.0) r2 = 0.0;
        if (r2 > 1.0) r2 = 1.0;

        bool estimable = true;
        for (int k = 0; k < n_terms; ++k) {
          // Gather M0 columns and focal term (k+1) columns
          A_tmp.clear();
          int n_m0 = 0;
          for (int j = 0; j < p_full; ++j) {
            int asg = xa_ptr[j];
            bool in_m0 = (method_code == 1)
              ? (asg < k + 1)
              : (m0_ptr[k + asg * n_terms] != 0);
            if (in_m0) {
              const double* col = X_sub.data() + static_cast<size_t>(j) * static_cast<size_t>(m);
              A_tmp.insert(A_tmp.end(), col, col + m);
              ++n_m0;
            }
          }
          int r_base = fesm_vp::orthonormal_basis_mgs(A_tmp.data(), m, n_m0, Q_base);

          A_tmp.clear();
          int n_fk = 0;
          for (int j = 0; j < p_full; ++j) {
            if (xa_ptr[j] == k + 1) {
              const double* col = X_sub.data() + static_cast<size_t>(j) * static_cast<size_t>(m);
              A_tmp.insert(A_tmp.end(), col, col + m);
              ++n_fk;
            }
          }
          int r_dk = fesm_vp::orthogonal_complement_basis(Q_base.data(), r_base, A_tmp.data(), m, n_fk, Q_delta);
          if (r_dk < 1) {
            estimable = false;
            break;
          }
          double ssk = 0.0;
          for (int q = 0; q < r_dk; ++q) {
            const double* qq = Q_delta.data() + static_cast<size_t>(q) * static_cast<size_t>(m);
            double dot = 0.0;
            for (int a = 0; a < m; ++a) dot += qq[a] * y_sub[static_cast<size_t>(a)];
            ssk += dot * dot;
          }
          ss_vec[static_cast<size_t>(k)] = ssk;
          if (method_code == 2) {
            Q_delta_all[static_cast<size_t>(k)] = Q_delta;
            d_k_vec[static_cast<size_t>(k)] = r_dk;
          }
        }
        if (!estimable) continue;
        ss_vec[static_cast<size_t>(n_terms)] = sse;

        bool shares_ok = false;
        if (method_code == 0 || method_code == 1) {
          double tot_ss = 0.0;
          for (int k = 0; k < K1; ++k) tot_ss += ss_vec[static_cast<size_t>(k)];
          if (tot_ss > 0.0 && std::isfinite(tot_ss)) {
            const double scale = 100.0 / tot_ss;
            for (int k = 0; k < K1; ++k) pct[static_cast<size_t>(k)] = ss_vec[static_cast<size_t>(k)] * scale;
            shares_ok = true;
          }
        } else {
          // Cell-specific Henderson/ANOVA EMS system on finite rows
          const int de = m - r_full_m;
          std::vector<double> C_mat(static_cast<size_t>(K1) * static_cast<size_t>(K1), 0.0);
          for (int j = 0; j < n_terms; ++j) {
            const int dj = d_k_vec[static_cast<size_t>(j)];
            const double* Qj = Q_delta_all[static_cast<size_t>(j)].data();
            for (int k = 0; k < n_terms; ++k) {
              double frob2 = 0.0;
              const int z0 = z_st[k];
              const int zl = z_ln[k];
              for (int zc = z0; zc < z0 + zl; ++zc) {
                const double* zcol = z_ptr + static_cast<size_t>(zc) * L_sz;
                for (int q = 0; q < dj; ++q) {
                  const double* qq = Qj + static_cast<size_t>(q) * static_cast<size_t>(m);
                  double dot = 0.0;
                  for (int a = 0; a < m; ++a) dot += qq[a] * zcol[fin_idx[static_cast<size_t>(a)]];
                  frob2 += dot * dot;
                }
              }
              C_mat[static_cast<size_t>(j) * static_cast<size_t>(K1) + static_cast<size_t>(k)] = frob2;
            }
            C_mat[static_cast<size_t>(j) * static_cast<size_t>(K1) + static_cast<size_t>(n_terms)] = static_cast<double>(dj);
          }
          C_mat[static_cast<size_t>(n_terms) * static_cast<size_t>(K1) + static_cast<size_t>(n_terms)] = static_cast<double>(de);

          std::vector<double> vc_sol;
          bool solved = false;
          if (de > 0) {
            solved = fesm_vp::solve_small_linear(C_mat, ss_vec, K1, vc_sol);
          } else {
            // Saturated subset: sigma_e^2 = 0, solve T x T system
            std::vector<double> C_sub(static_cast<size_t>(n_terms) * static_cast<size_t>(n_terms), 0.0);
            std::vector<double> b_sub(ss_vec.begin(), ss_vec.begin() + n_terms);
            for (int j = 0; j < n_terms; ++j) {
              for (int k = 0; k < n_terms; ++k) {
                C_sub[static_cast<size_t>(j) * static_cast<size_t>(n_terms) + static_cast<size_t>(k)] =
                  C_mat[static_cast<size_t>(j) * static_cast<size_t>(K1) + static_cast<size_t>(k)];
              }
            }
            std::vector<double> sol_t;
            solved = fesm_vp::solve_small_linear(C_sub, b_sub, n_terms, sol_t);
            if (solved) {
              vc_sol.assign(static_cast<size_t>(K1), 0.0);
              for (int j = 0; j < n_terms; ++j) vc_sol[static_cast<size_t>(j)] = sol_t[static_cast<size_t>(j)];
            }
          }
          if (solved) {
            double vc_sum = 0.0;
            for (int r = 0; r < K1; ++r) {
              double v = (std::isfinite(vc_sol[static_cast<size_t>(r)]) && vc_sol[static_cast<size_t>(r)] > 0.0)
                ? vc_sol[static_cast<size_t>(r)] : 0.0;
              pct[static_cast<size_t>(r)] = v;
              vc_sum += v;
            }
            if (vc_sum > 0.0 && std::isfinite(vc_sum)) {
              const double scale = 100.0 / vc_sum;
              for (int r = 0; r < K1; ++r) pct[static_cast<size_t>(r)] *= scale;
              shares_ok = true;
            }
          }
        }

        if (shares_ok) {
          int best_k = 0;
          double best_v = pct[0];
          for (int k = 0; k < K1; ++k) {
            out_ptr[idx_i + static_cast<size_t>(k) * nc_sz] = pct[static_cast<size_t>(k)];
            if (pct[static_cast<size_t>(k)] > best_v) {
              best_v = pct[static_cast<size_t>(k)];
              best_k = k;
            }
          }
          out_ptr[idx_i + static_cast<size_t>(n_terms + 3) * nc_sz] = r2;
          out_ptr[idx_i + static_cast<size_t>(n_terms + 4) * nc_sz] = static_cast<double>(best_k + 1);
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

  return out;
}
