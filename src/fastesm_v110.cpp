#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// =============================================================================
// Compiled C++17 OpenMP Mixed-Type Uncapped Calibration-Range Gower Shape
// (Exact constant-column guard, deterministic
//  1T == NT base_stand normaliser, branch-and-bound early-exit NN search)
// =============================================================================

// [[Rcpp::export(rng = false)]]
double gower_base_stand_cpp(const NumericMatrix& cal_num,
                            const IntegerMatrix& cal_cat,
                            const NumericVector& inv_range,
                            const IntegerVector& is_const_num,
                            int max_n = 2000,
                            int n_threads = 1) {
  const int p_num = cal_num.ncol();
  const int p_cat = cal_cat.ncol();
  const int P = p_num + p_cat;
  const int n_cal = (p_num > 0) ? cal_num.nrow() : cal_cat.nrow();
  if (p_num > 0 && p_cat > 0 && cal_cat.nrow() != n_cal) {
    stop("`cal_num` and `cal_cat` must have identical row counts.");
  }
  if (inv_range.size() != p_num || is_const_num.size() != p_num) {
    stop("`inv_range` and `is_const_num` lengths must match `ncol(cal_num)`.");
  }
  if (P == 0 || n_cal < 2) return 0.0;

  // Deterministic evenly spaced index subset if n_cal > max_n
  std::vector<int> idx;
  if (n_cal <= max_n || max_n < 2) {
    idx.resize(static_cast<size_t>(n_cal));
    for (int i = 0; i < n_cal; ++i) idx[static_cast<size_t>(i)] = i;
  } else {
    idx.resize(static_cast<size_t>(max_n));
    for (int k = 0; k < max_n; ++k) {
      double pos = static_cast<double>(k) * static_cast<double>(n_cal - 1) / static_cast<double>(max_n - 1);
      idx[static_cast<size_t>(k)] = static_cast<int>(std::llround(pos));
    }
  }
  const int m = static_cast<int>(idx.size());

  // Pack row-major contiguous buffers for cache-friendly inner loops
  std::vector<double> num_rm(static_cast<size_t>(m) * static_cast<size_t>(p_num));
  std::vector<int> cat_rm(static_cast<size_t>(m) * static_cast<size_t>(p_cat));
  for (int r = 0; r < m; ++r) {
    const int src = idx[static_cast<size_t>(r)];
    for (int j = 0; j < p_num; ++j) {
      num_rm[static_cast<size_t>(r) * p_num + j] = cal_num(src, j);
    }
    for (int c = 0; c < p_cat; ++c) {
      cat_rm[static_cast<size_t>(r) * p_cat + c] = cal_cat(src, c);
    }
  }

  std::vector<int> active_num;
  for (int j = 0; j < p_num; ++j) {
    if (!is_const_num[j] && inv_range[j] > 0.0) active_num.push_back(j);
  }
  const int n_act = static_cast<int>(active_num.size());
  const double* inv_r_p = (p_num > 0) ? REAL(inv_range) : nullptr;
  const double inv_P = 1.0 / static_cast<double>(P);

  // Per-row deterministic partial sums -> strictly 1T == NT bit-identical
  std::vector<double> row_sums(static_cast<size_t>(m), 0.0);
  [[maybe_unused]] int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  if (m < 64) nt = 1;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) num_threads(nt)
#endif
  for (int i = 0; i < m; ++i) {
    const double* ni = (p_num > 0) ? (num_rm.data() + static_cast<size_t>(i) * p_num) : nullptr;
    const int* ci = (p_cat > 0) ? (cat_rm.data() + static_cast<size_t>(i) * p_cat) : nullptr;
    double acc = 0.0;
    for (int k = i + 1; k < m; ++k) {
      const double* nk = (p_num > 0) ? (num_rm.data() + static_cast<size_t>(k) * p_num) : nullptr;
      const int* ck = (p_cat > 0) ? (cat_rm.data() + static_cast<size_t>(k) * p_cat) : nullptr;
      double s = 0.0;
      for (int a = 0; a < n_act; ++a) {
        const int j = active_num[static_cast<size_t>(a)];
        s += std::fabs(ni[j] - nk[j]) * inv_r_p[j];
      }
      for (int c = 0; c < p_cat; ++c) {
        if (ci[c] != ck[c]) s += 1.0;
      }
      acc += s * inv_P;
    }
    row_sums[static_cast<size_t>(i)] = acc;
  }

  double total_sum = 0.0;
  for (int i = 0; i < m; ++i) total_sum += row_sums[static_cast<size_t>(i)];
  const double n_pairs = 0.5 * static_cast<double>(m) * static_cast<double>(m - 1);
  return (n_pairs > 0.0) ? (total_sum / n_pairs) : 0.0;
}

// [[Rcpp::export(rng = false)]]
NumericVector shape_gower_cpp(const NumericMatrix& cal_num,
                              const NumericMatrix& proj_num,
                              const IntegerMatrix& cal_cat,
                              const IntegerMatrix& proj_cat,
                              const NumericVector& inv_range,
                              const IntegerVector& is_const_num,
                              const NumericVector& const_vals,
                              double base_stand,
                              bool unseen_inf = false,
                              int n_threads = 1) {
  const int p_num = cal_num.ncol();
  const int p_cat = cal_cat.ncol();
  const int P = p_num + p_cat;
  const int n_cal = (p_num > 0) ? cal_num.nrow() : cal_cat.nrow();
  const int n_proj = (p_num > 0) ? proj_num.nrow() : proj_cat.nrow();
  if (p_num > 0 && p_cat > 0 && (cal_cat.nrow() != n_cal || proj_cat.nrow() != n_proj)) {
    stop("Numeric and categorical calibration/projection matrices must have matching row counts.");
  }
  if (proj_num.ncol() != p_num || proj_cat.ncol() != p_cat) {
    stop("Projection column counts must match calibration column counts.");
  }
  if (inv_range.size() != p_num || is_const_num.size() != p_num || const_vals.size() != p_num) {
    stop("`inv_range`, `is_const_num`, and `const_vals` lengths must match `ncol(cal_num)`.");
  }

  NumericVector out(n_proj, NA_REAL);
  if (P == 0 || n_cal == 0 || n_proj == 0) return out;

  // Pack row-major calibration tables for cache locality
  std::vector<double> cal_n_rm(static_cast<size_t>(n_cal) * static_cast<size_t>(p_num));
  std::vector<int> cal_c_rm(static_cast<size_t>(n_cal) * static_cast<size_t>(p_cat));
  for (int r = 0; r < n_cal; ++r) {
    for (int j = 0; j < p_num; ++j) cal_n_rm[static_cast<size_t>(r) * p_num + j] = cal_num(r, j);
    for (int c = 0; c < p_cat; ++c) cal_c_rm[static_cast<size_t>(r) * p_cat + c] = cal_cat(r, c);
  }

  std::vector<int> active_num;
  std::vector<int> const_num;
  for (int j = 0; j < p_num; ++j) {
    if (is_const_num[j]) const_num.push_back(j);
    else if (inv_range[j] > 0.0) active_num.push_back(j);
  }
  const int n_act = static_cast<int>(active_num.size());
  const int n_con = static_cast<int>(const_num.size());

  const double* inv_r_p = (p_num > 0) ? REAL(inv_range) : nullptr;
  const double* cval_p  = (p_num > 0) ? REAL(const_vals) : nullptr;
  const double* pn_p    = (p_num > 0) ? REAL(proj_num) : nullptr;
  const int*    pc_p    = (p_cat > 0) ? INTEGER(proj_cat) : nullptr;
  double* out_p         = REAL(out);
  const double inv_P    = 1.0 / static_cast<double>(P);
  const double scale_k  = (base_stand > 0.0 && std::isfinite(base_stand)) ? (100.0 / base_stand) : -1.0;

  // Build 1D outward-spiral index on the widest-IQR active numeric column (0.0 ULP exact lower-bound pruning)
  const bool use_spiral = (n_act > 0 && n_cal > 32);
  int seed_col = -1;
  double seed_inv_r = 0.0;
  std::vector<double> sorted_vals;
  std::vector<int> sorted_rows;
  if (use_spiral) {
    double best_iqr = -1.0;
    std::vector<double> col_buf(static_cast<size_t>(n_cal));
    seed_col = active_num[0];
    for (int a = 0; a < n_act; ++a) {
      const int j = active_num[static_cast<size_t>(a)];
      for (int r = 0; r < n_cal; ++r) {
        col_buf[static_cast<size_t>(r)] = cal_n_rm[static_cast<size_t>(r) * p_num + j];
      }
      std::sort(col_buf.begin(), col_buf.end());
      const double iqr_scaled = (col_buf[static_cast<size_t>((3 * (n_cal - 1)) / 4)] -
                                 col_buf[static_cast<size_t>((n_cal - 1) / 4)]) * inv_r_p[j];
      if (iqr_scaled > best_iqr) {
        best_iqr = iqr_scaled;
        seed_col = j;
      }
    }
    seed_inv_r = inv_r_p[seed_col];
    std::vector<std::pair<double, int>> pairs(static_cast<size_t>(n_cal));
    for (int r = 0; r < n_cal; ++r) {
      pairs[static_cast<size_t>(r)] = {cal_n_rm[static_cast<size_t>(r) * p_num + seed_col], r};
    }
    std::sort(pairs.begin(), pairs.end());
    sorted_vals.resize(static_cast<size_t>(n_cal));
    sorted_rows.resize(static_cast<size_t>(n_cal));
    for (int k = 0; k < n_cal; ++k) {
      sorted_vals[static_cast<size_t>(k)] = pairs[static_cast<size_t>(k)].first;
      sorted_rows[static_cast<size_t>(k)] = pairs[static_cast<size_t>(k)].second;
    }
  }

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif
  if (n_proj < 512) nt = 1;

  std::vector<std::vector<double>> qn_pool(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(p_num)));
  std::vector<std::vector<int>> qc_pool(static_cast<size_t>(nt), std::vector<int>(static_cast<size_t>(p_cat)));

#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double>& qn = qn_pool[static_cast<size_t>(tid)];
    std::vector<int>& qc    = qc_pool[static_cast<size_t>(tid)];

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n_proj; ++i) {
      bool any_na = false;
      for (int j = 0; j < p_num; ++j) {
        double v = pn_p[static_cast<size_t>(j) * n_proj + i];
        if (!std::isfinite(v)) { any_na = true; break; }
        qn[static_cast<size_t>(j)] = v;
      }
      if (any_na) { out_p[i] = NA_REAL; continue; }

      bool has_unseen = false;
      for (int c = 0; c < p_cat; ++c) {
        int v = pc_p[static_cast<size_t>(c) * n_proj + i];
        if (v == NA_INTEGER) { any_na = true; break; }
        if (v == -1) has_unseen = true;
        qc[static_cast<size_t>(c)] = v;
      }
      if (any_na) { out_p[i] = NA_REAL; continue; }

      // Constant numeric column departure check (0 if equal within tol, Inf otherwise)
      bool const_depart = false;
      for (int k = 0; k < n_con; ++k) {
        const int j = const_num[static_cast<size_t>(k)];
        const double cv = cval_p[j];
        const double tol_c = 1e-12 * std::max(1.0, std::fabs(cv));
        if (std::fabs(qn[static_cast<size_t>(j)] - cv) > tol_c) {
          const_depart = true;
          break;
        }
      }
      if (const_depart || (unseen_inf && has_unseen)) {
        out_p[i] = R_PosInf;
        continue;
      }

      // Nearest-neighbour Gower distance in exact original column order (p_cat then active_num -> 0.0 ULP)
      double best_sum = std::numeric_limits<double>::infinity();
      auto eval_cal_row = [&](int r) {
        const double* cn = (p_num > 0) ? (cal_n_rm.data() + static_cast<size_t>(r) * p_num) : nullptr;
        const int* cc    = (p_cat > 0) ? (cal_c_rm.data() + static_cast<size_t>(r) * p_cat) : nullptr;
        double s = 0.0;
        for (int c = 0; c < p_cat; ++c) {
          if (qc[static_cast<size_t>(c)] != cc[c]) {
            s += 1.0;
            if (s >= best_sum) return;
          }
        }
        for (int a = 0; a < n_act; ++a) {
          const int j = active_num[static_cast<size_t>(a)];
          s += std::fabs(qn[static_cast<size_t>(j)] - cn[j]) * inv_r_p[j];
          if (s >= best_sum) return;
        }
        if (s < best_sum) best_sum = s;
      };

      if (use_spiral) {
        const double qv = qn[static_cast<size_t>(seed_col)];
        const int pos = static_cast<int>(std::lower_bound(sorted_vals.begin(), sorted_vals.end(), qv) - sorted_vals.begin());
        int lo = pos - 1;
        int hi = pos;
        while (lo >= 0 || hi < n_cal) {
          const double d_lo = (lo >= 0) ? (std::fabs(qv - sorted_vals[static_cast<size_t>(lo)]) * seed_inv_r)
                                        : std::numeric_limits<double>::infinity();
          const double d_hi = (hi < n_cal) ? (std::fabs(sorted_vals[static_cast<size_t>(hi)] - qv) * seed_inv_r)
                                           : std::numeric_limits<double>::infinity();
          const bool go_lo = (d_lo <= d_hi);
          const double d_next = go_lo ? d_lo : d_hi;
          if (std::isfinite(best_sum) && d_next >= best_sum) break;
          const int r = sorted_rows[static_cast<size_t>(go_lo ? lo-- : hi++)];
          eval_cal_row(r);
          if (best_sum == 0.0) break;
        }
      } else {
        for (int r = 0; r < n_cal; ++r) {
          eval_cal_row(r);
          if (best_sum == 0.0) break;
        }
      }

      const double d_min = best_sum * inv_P;
      if (scale_k > 0.0) {
        out_p[i] = d_min * scale_k;
      } else {
        out_p[i] = (d_min == 0.0) ? 0.0 : R_PosInf;
      }
    }
  }

  return out;
}

// -----------------------------------------------------------------------------
// 3. 8-neighbour Union-Find contiguous patch labeller + boundary cell extractor
//    for Mendes et al. (2020) "LQ" a posteriori MSDM
// -----------------------------------------------------------------------------
// [[Rcpp::export(rng = false)]]
List msdm_label_patches_cpp(IntegerVector bin_rowmajor, int H, int W) {
  if (H < 1 || W < 1) stop("`H` and `W` must be positive integers.");
  if (static_cast<size_t>(H) > static_cast<size_t>(std::numeric_limits<int>::max()) / static_cast<size_t>(W)) {
    stop("Grid dimensions `H * W` exceed supported integer patch index limit.");
  }
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  if (static_cast<size_t>(bin_rowmajor.size()) != N) {
    stop("`bin_rowmajor` length must equal H * W.");
  }
  const int* bin = INTEGER(bin_rowmajor);

  std::vector<int> parent(N);
  std::vector<int> rnk(N, 0);
  for (size_t i = 0; i < N; ++i) parent[i] = static_cast<int>(i);

  auto find_root = [&](int x) {
    while (parent[static_cast<size_t>(x)] != x) {
      int p = parent[static_cast<size_t>(x)];
      parent[static_cast<size_t>(x)] = parent[static_cast<size_t>(p)];
      x = p;
    }
    return x;
  };
  auto unite = [&](int a, int b) {
    int ra = find_root(a);
    int rb = find_root(b);
    if (ra == rb) return;
    if (rnk[static_cast<size_t>(ra)] < rnk[static_cast<size_t>(rb)]) std::swap(ra, rb);
    parent[static_cast<size_t>(rb)] = ra;
    if (rnk[static_cast<size_t>(ra)] == rnk[static_cast<size_t>(rb)]) rnk[static_cast<size_t>(ra)]++;
  };

  for (int r = 0; r < H; ++r) {
    const size_t ro = static_cast<size_t>(r) * static_cast<size_t>(W);
    for (int c = 0; c < W; ++c) {
      const size_t idx = ro + static_cast<size_t>(c);
      if (bin[idx] != 1) continue;
      if (c > 0 && bin[idx - 1] == 1) unite(static_cast<int>(idx), static_cast<int>(idx - 1));
      if (r > 0) {
        const size_t up = idx - static_cast<size_t>(W);
        if (bin[up] == 1) unite(static_cast<int>(idx), static_cast<int>(up));
        if (c > 0 && bin[up - 1] == 1) unite(static_cast<int>(idx), static_cast<int>(up - 1));
        if (c + 1 < W && bin[up + 1] == 1) unite(static_cast<int>(idx), static_cast<int>(up + 1));
      }
    }
  }

  std::vector<int> root_to_id(N, 0);
  int n_patches = 0;
  IntegerVector patch_id(static_cast<R_xlen_t>(N));
  int* pid = INTEGER(patch_id);
  for (size_t i = 0; i < N; ++i) {
    if (bin[i] == NA_INTEGER) {
      pid[i] = NA_INTEGER;
    } else if (bin[i] == 1) {
      int rt = find_root(static_cast<int>(i));
      if (root_to_id[static_cast<size_t>(rt)] == 0) {
        root_to_id[static_cast<size_t>(rt)] = ++n_patches;
      }
      pid[i] = root_to_id[static_cast<size_t>(rt)];
    } else {
      pid[i] = 0;
    }
  }

  std::vector<int> b_cells;
  b_cells.reserve(std::min<size_t>(N, 4096));
  for (int r = 0; r < H; ++r) {
    const size_t ro = static_cast<size_t>(r) * static_cast<size_t>(W);
    for (int c = 0; c < W; ++c) {
      const size_t idx = ro + static_cast<size_t>(c);
      const int p = pid[idx];
      if (p <= 0 || p == NA_INTEGER) continue;
      bool is_b = (r == 0 || r == H - 1 || c == 0 || c == W - 1);
      if (!is_b) {
        if (pid[idx - 1] != p || pid[idx + 1] != p ||
            pid[idx - static_cast<size_t>(W)] != p ||
            pid[idx + static_cast<size_t>(W)] != p) {
          is_b = true;
        }
      }
      if (is_b) b_cells.push_back(static_cast<int>(idx) + 1);
    }
  }

  IntegerVector boundary_cells(static_cast<R_xlen_t>(b_cells.size()));
  for (size_t k = 0; k < b_cells.size(); ++k) boundary_cells[static_cast<R_xlen_t>(k)] = b_cells[k];

  return List::create(
    _["patch_id"]       = patch_id,
    _["n_patches"]      = n_patches,
    _["boundary_cells"] = boundary_cells
  );
}
