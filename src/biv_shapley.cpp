// Compiled non-RF interventional Shapley kernel for fastesm.
//
// The prepared XPtr stores a typed cache for Shapley queries and background
// resampling. SVM scoring shares the Gaussian kernel with the prediction engine.

#include <Rcpp.h>
#include "biv_surface.h"
#include "biv_svm_gaussian.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(__GNUC__) && !defined(__clang__)
#define FESM_FP_CONTRACT_OFF __attribute__((optimize("fp-contract=off")))
#else
#define FESM_FP_CONTRACT_OFF
#endif

// Preserve separate multiply/add rounding on the other supported compilers.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(_MSC_VER)
#pragma fp_contract(off)
#endif

using namespace Rcpp;

namespace fesm_shapley_internal {

// Implementation follows the MIT-licensed xoshiro source used by the sibling
// bivrfexact bootstrap route.  Each replicate receives the same XOR-derived
// stream seed as bivrf_bootstrap_counts_cpp; R's RNG state is never touched.
struct Xoshiro256 {
  std::uint64_t state[4];

  static std::uint64_t rotate(std::uint64_t value, int shift) {
    return (value << shift) | (value >> (64 - shift));
  }

  explicit Xoshiro256(std::uint64_t seed) {
    for (std::uint64_t& word : state) {
      seed += UINT64_C(0x9e3779b97f4a7c15);
      std::uint64_t value = seed;
      value = (value ^ (value >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
      value = (value ^ (value >> 27)) * UINT64_C(0x94d049bb133111eb);
      word = value ^ (value >> 31);
    }
  }

  std::uint64_t next() {
    const std::uint64_t result = rotate(state[1] * 5, 7) * 9;
    const std::uint64_t shifted = state[1] << 17;
    state[2] ^= state[0];
    state[3] ^= state[1];
    state[1] ^= state[2];
    state[0] ^= state[3];
    state[2] ^= shifted;
    state[3] = rotate(state[3], 45);
    return result;
  }

  double uniform() {
    return static_cast<double>(next() >> 11) * 0x1.0p-53;
  }
};

enum class ModelKind {
  glm,
  surface,
  gam,
  ann,
  gbm,
  maxnet,
  mars,
  svm,
  sre
};

inline int effective_threads(int requested, std::size_t work) {
#ifdef _OPENMP
  if (requested > 1 && work > 1) return requested;
#else
  (void) requested;
  (void) work;
#endif
  return 1;
}

inline double logistic(double eta) {
  return 1.0 / (1.0 + std::exp(-eta));
}

inline double ann_sigmoid(double value) {
  if (value < -15.0) return 0.0;
  if (value > 15.0) return 1.0;
  return 1.0 / (1.0 + std::exp(-value));
}

inline double mars_response(double eta) {
  const double epsilon = std::numeric_limits<double>::epsilon();
  const double exp_eta = eta < -30.0 ? epsilon :
    (eta > 30.0 ? 1.0 / epsilon : std::exp(eta));
  return exp_eta / (1.0 + exp_eta);
}

struct Smooth1D {
  std::vector<double> knots;
  std::vector<double> inv_h;
  std::vector<double> c0;
  std::vector<double> c1;
  std::vector<double> c2;
  std::vector<double> c3;
  int m = 0;

  double eval(double value) const {
    int interval = 0;
    double offset = 0.0;
    if (value <= knots[0]) {
      interval = 0;
      offset = value - knots[0];
    } else if (value >= knots[m - 1]) {
      interval = m;
      offset = value - knots[m - 1];
    } else {
      int low = 0;
      int high = m - 1;
      while (high - low > 1) {
        const int middle = (low + high) >> 1;
        if (value < knots[middle]) high = middle;
        else low = middle;
      }
      interval = low + 1;
      offset = value - knots[low];
    }
    const double t = offset * inv_h[interval];
    return c0[interval] + t *
      (c1[interval] + t * (c2[interval] + t * c3[interval]));
  }
};

struct CompiledANN {
  int hidden = 0;
  bool skip = false;
  bool linout = false;
  double b2 = 0.0;
  double skip_w1 = 0.0;
  double skip_w2 = 0.0;
  std::vector<double> b1;
  std::vector<double> w11;
  std::vector<double> w12;
  std::vector<double> w2;

  double link(double x1, double x2) const {
    double eta = b2;
    if (skip) eta += skip_w1 * x1 + skip_w2 * x2;
    for (int h = 0; h < hidden; ++h) {
      const double hidden_score = b1[h] + w11[h] * x1 + w12[h] * x2;
      eta += w2[h] * ann_sigmoid(hidden_score);
    }
    return eta;
  }

  double eval(double x1, double x2) const {
    const double eta = link(x1, x2);
    return linout ? eta : ann_sigmoid(eta);
  }
};

struct CompiledGBM {
  int mode = 0;
  double initF = 0.0;
  std::vector<double> tx;
  std::vector<double> ty;
  std::vector<double> grid;
  int nx1 = 0;
  int ny1 = 0;
  int n_trees = 0;
  std::vector<int> tree_offsets;
  std::vector<int> split_var;
  std::vector<int> left_node;
  std::vector<int> right_node;
  std::vector<double> split_pred;

  int x_index(double x1) const {
    return static_cast<int>(std::upper_bound(tx.begin(), tx.end(), x1) - tx.begin());
  }

  int y_index(double x2) const {
    return static_cast<int>(std::upper_bound(ty.begin(), ty.end(), x2) - ty.begin());
  }

  double link(double x1, double x2) const {
    if (mode == 0) {
      const int ix = x_index(x1);
      const int iy = y_index(x2);
      return grid[static_cast<std::size_t>(ix) * static_cast<std::size_t>(ny1) + iy];
    }

    double eta = initF;
    for (int tree = 0; tree < n_trees; ++tree) {
      const int offset = tree_offsets[tree];
      int node = 0;
      while (true) {
        const int split = split_var[offset + node];
        if (split < 0) {
          eta += split_pred[offset + node];
          break;
        }
        const double value = split == 0 ? x1 : x2;
        node = value < split_pred[offset + node] ?
          left_node[offset + node] : right_node[offset + node];
      }
    }
    return eta;
  }

  double eval(double x1, double x2) const {
    return logistic(link(x1, x2));
  }
};

struct CompiledMaxnet {
  bool clamp = true;
  int out_type = 0;
  double alpha = 0.0;
  double entropy = 0.0;
  double vmin0 = 0.0;
  double vmax0 = 0.0;
  double vmin1 = 0.0;
  double vmax1 = 0.0;
  int feature_count = 0;
  std::vector<int> feature_type;
  std::vector<int> feature_var;
  std::vector<double> beta;
  std::vector<double> p1;
  std::vector<double> p2;
  std::vector<double> feature_min;
  std::vector<double> feature_max;

  double univ_feature(int feature, double value) const {
    const int variable = feature_var[feature];
    if (clamp) {
      if (variable == 0) {
        if (value < vmin0) value = vmin0;
        else if (value > vmax0) value = vmax0;
      } else {
        if (value < vmin1) value = vmin1;
        else if (value > vmax1) value = vmax1;
      }
    }

    const int type = feature_type[feature];
    double result = 0.0;
    if (type == 0) result = value;
    else if (type == 1) result = value * value;
    else if (type == 3) {
      const double denominator = p2[feature] - p1[feature];
      result = denominator > 0.0 ?
        (value - p1[feature]) / denominator : 0.0;
      if (result < 0.0) result = 0.0;
      else if (result > 1.0) result = 1.0;
    } else if (type == 4) {
      result = value >= p1[feature] ? 1.0 : 0.0;
    }

    if (clamp) {
      if (result < feature_min[feature]) result = feature_min[feature];
      else if (result > feature_max[feature]) result = feature_max[feature];
    }
    return result;
  }

  double feature_value(int feature, double x1, double x2) const {
    if (clamp) {
      if (x1 < vmin0) x1 = vmin0;
      else if (x1 > vmax0) x1 = vmax0;
      if (x2 < vmin1) x2 = vmin1;
      else if (x2 > vmax1) x2 = vmax1;
    }

    const int type = feature_type[feature];
    const double value = feature_var[feature] == 0 ? x1 : x2;
    double result = 0.0;
    if (type == 0) result = value;
    else if (type == 1) result = value * value;
    else if (type == 2) result = x1 * x2;
    else if (type == 3) {
      const double denominator = p2[feature] - p1[feature];
      result = denominator > 0.0 ?
        (value - p1[feature]) / denominator : 0.0;
      if (result < 0.0) result = 0.0;
      else if (result > 1.0) result = 1.0;
    } else {
      result = value >= p1[feature] ? 1.0 : 0.0;
    }

    if (clamp) {
      if (result < feature_min[feature]) result = feature_min[feature];
      else if (result > feature_max[feature]) result = feature_max[feature];
    }
    return result;
  }

  double link(double x1, double x2) const {
    double result = alpha;
    for (int feature = 0; feature < feature_count; ++feature) {
      result += beta[feature] * feature_value(feature, x1, x2);
    }
    return result;
  }

  double eval(double x1, double x2) const {
    return response_from_link(link(x1, x2));
  }

  double response_from_link(double result) const {
    if (out_type == 0) return 1.0 - std::exp(-std::exp(entropy + result));
    if (out_type == 1) return 1.0 / (1.0 + std::exp(-entropy - result));
    if (out_type == 2) return std::exp(result);
    return result;
  }
};

struct CompiledMARS {
  std::vector<double> coefficients;
  std::vector<double> direction;
  std::vector<double> cut;
  std::size_t terms = 0;

  double factor(std::size_t term, int variable, double value) const {
    const std::size_t offset = term + terms * static_cast<std::size_t>(variable);
    const double sign = direction[offset];
    if (sign == 2.0) return value;
    if (sign == 0.0) return 1.0;
    return std::max(0.0, sign * (value - cut[offset]));
  }

  double link(double x1, double x2) const {
    double result = 0.0;
    for (std::size_t term = 0; term < terms; ++term) {
      const double basis = factor(term, 0, x1) * factor(term, 1, x2);
      result += basis * coefficients[term];
    }
    return result;
  }

  double eval(double x1, double x2) const {
    return mars_response(link(x1, x2));
  }
};

using fesm_svm::gaussian_axis;
using fesm_svm::gaussian_product;
using fesm_svm::svm_kernel_floor;
using fesm_svm::svm_probability;

struct CompiledSVM {
  std::vector<double> support;
  std::vector<double> coefficients;
  std::vector<double> center;
  std::vector<double> scale;
  double root_sigma = 0.0;
  double offset = 0.0;
  double A = 0.0;
  double B = 0.0;
  std::size_t support_count = 0;

  FESM_FP_CONTRACT_OFF
  double platt_eta(double x1, double x2) const {
    const double a = (x1 - center[0]) / scale[0];
    const double b = (x2 - center[1]) / scale[1];
    double decision = 0.0;
    for (std::size_t j = 0; j < support_count; ++j) {
      const double u = support[j];
      const double v = support[j + support_count];
      const double kernel = gaussian_product(
        gaussian_axis(a, u, root_sigma), gaussian_axis(b, v, root_sigma));
      decision += coefficients[j] * kernel;
    }
    return (decision - offset) * A + B;
  }

  double link(double x1, double x2) const {
    // The fastesm Shapley link contract uses -Platt eta.  This is the
    // response-logit value because the response evaluator uses
    // p = 1 / (1 + exp(eta)).
    return -platt_eta(x1, x2);
  }

  double eval(double x1, double x2) const {
    return svm_probability(platt_eta(x1, x2));
  }
};

struct CompiledModel {
  ModelKind kind = ModelKind::glm;
  int glm_poly = 1;
  bool glm_inter = false;
  std::vector<double> glm_beta;
  fesm_surface::Model surface;
  double gam_intercept = 0.0;
  Smooth1D gam_s1;
  Smooth1D gam_s2;
  CompiledANN ann;
  CompiledGBM gbm;
  CompiledMaxnet maxnet;
  CompiledMARS mars;
  CompiledSVM svm;
  double sre_lo1 = 0.0;
  double sre_hi1 = 0.0;
  double sre_lo2 = 0.0;
  double sre_hi2 = 0.0;

  double glm_link(double x1, double x2) const {
    double result = glm_beta[0] + glm_beta[1] * x1 + glm_beta[2] * x2;
    int position = 3;
    if (glm_poly == 2) {
      result += glm_beta[position] * x1 * x1;
      result += glm_beta[position + 1] * x2 * x2;
      position += 2;
    }
    if (glm_inter) result += glm_beta[position] * x1 * x2;
    return result;
  }

  double link(double x1, double x2) const {
    switch (kind) {
    case ModelKind::glm: return glm_link(x1, x2);
    case ModelKind::surface: return surface.evaluate(x1, x2, true);
    case ModelKind::gam:
      return gam_intercept + gam_s1.eval(x1) + gam_s2.eval(x2);
    case ModelKind::ann: return ann.link(x1, x2);
    case ModelKind::gbm: return gbm.link(x1, x2);
    case ModelKind::maxnet: return maxnet.link(x1, x2);
    case ModelKind::mars: return mars.link(x1, x2);
    case ModelKind::svm: return svm.link(x1, x2);
    case ModelKind::sre: return NA_REAL;
    }
    return NA_REAL;
  }

  double eval(double x1, double x2) const {
    switch (kind) {
    case ModelKind::glm: return logistic(glm_link(x1, x2));
    case ModelKind::surface: return surface.evaluate(x1, x2, false);
    case ModelKind::gam:
      return logistic(gam_intercept + gam_s1.eval(x1) + gam_s2.eval(x2));
    case ModelKind::ann: return ann.eval(x1, x2);
    case ModelKind::gbm: return gbm.eval(x1, x2);
    case ModelKind::maxnet: return maxnet.eval(x1, x2);
    case ModelKind::mars: return mars.eval(x1, x2);
    case ModelKind::svm: return svm.eval(x1, x2);
    case ModelKind::sre:
      return (x1 >= sre_lo1 && x1 <= sre_hi1 &&
              x2 >= sre_lo2 && x2 <= sre_hi2) ? 1.0 : 0.0;
    }
    return NA_REAL;
  }

  double selected(double x1, double x2, bool link_scale) const {
    return link_scale ? link(x1, x2) : eval(x1, x2);
  }
};

struct ProductAxis {
  std::vector<double> values;
  std::vector<std::size_t> order;
  std::vector<double> prefix_mass;
  std::vector<double> prefix_value;

  void build(const std::vector<double>& input, const std::vector<double>& weights) {
    values = input;
    order.resize(input.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t left, std::size_t right) {
      return values[left] < values[right];
    });
    prefix_mass.assign(order.size() + 1, 0.0);
    prefix_value.assign(order.size() + 1, 0.0);
    for (std::size_t position = 0; position < order.size(); ++position) {
      const std::size_t index = order[position];
      prefix_mass[position + 1] = prefix_mass[position] + weights[index];
      prefix_value[position + 1] = prefix_value[position] + weights[index] * values[index];
    }
  }

  double mass_before(double value) const {
    const auto position = std::lower_bound(order.begin(), order.end(), value,
      [&](std::size_t index, double threshold) { return values[index] < threshold; });
    return prefix_mass[static_cast<std::size_t>(position - order.begin())];
  }

  double mass_at_or_before(double value) const {
    const auto position = std::upper_bound(order.begin(), order.end(), value,
      [&](double threshold, std::size_t index) { return threshold < values[index]; });
    return prefix_mass[static_cast<std::size_t>(position - order.begin())];
  }

  double value_before(double value) const {
    const auto position = std::lower_bound(order.begin(), order.end(), value,
      [&](std::size_t index, double threshold) { return values[index] < threshold; });
    return prefix_value[static_cast<std::size_t>(position - order.begin())];
  }

  double value_at_or_before(double value) const {
    const auto position = std::upper_bound(order.begin(), order.end(), value,
      [&](double threshold, std::size_t index) { return threshold < values[index]; });
    return prefix_value[static_cast<std::size_t>(position - order.begin())];
  }
};

// Reimplemented from the author-owned MIT ConditionalAxis contract in
// bivrfexact::src/explain_math.h.  The implementation is kept local so that
// fastesm has no source or dependency coupling to the RF package.
struct KernelDiagnostics {
  double ess = NA_REAL;
  double bandwidth_ratio = NA_REAL;
  double log_density = NA_REAL;
};

struct ConditionalAxis {
  std::vector<double> values;
  std::vector<std::size_t> sorted;
  bool categorical = false;

  ConditionalAxis() = default;

  ConditionalAxis(const std::vector<double>& input, bool is_categorical)
    : values(input), categorical(is_categorical) {
    sorted.reserve(values.size());
    for (std::size_t index = 0; index < values.size(); ++index) {
      if (std::isfinite(values[index])) sorted.push_back(index);
    }
    std::stable_sort(sorted.begin(), sorted.end(), [&](std::size_t left, std::size_t right) {
      return values[left] < values[right];
    });
  }

  double bandwidth(const std::vector<double>& weights, double multiplier,
                   bool frequency_weights, std::size_t sample_size) const {
    double mass = 0.0;
    double mean = 0.0;
    double squares = 0.0;
    for (std::size_t index : sorted) {
      mass += weights[index];
      mean += weights[index] * values[index];
      squares += weights[index] * weights[index];
    }
    if (!(mass > 0.0)) return 0.0;
    mean /= mass;
    double variance = 0.0;
    for (std::size_t index : sorted) {
      const double delta = values[index] - mean;
      variance += (weights[index] / mass) * delta * delta;
    }
    const double effective = frequency_weights ? static_cast<double>(sample_size) :
      mass * mass / squares;
    if (effective <= 1.0 || variance == 0.0) return 0.0;
    variance /= 1.0 - 1.0 / effective;
    return multiplier * 1.06 * std::sqrt(variance) * std::pow(effective, -0.2);
  }

  void nearest_into(double query, int k, const std::vector<double>& weights,
                    const int* counts,
                    std::vector<std::pair<std::size_t, int>>& selected) const {
    selected.clear();
    const auto middle = std::lower_bound(sorted.begin(), sorted.end(), query,
      [&](std::size_t index, double value) { return values[index] < value; });
    std::int64_t left = static_cast<std::int64_t>(middle - sorted.begin()) - 1;
    std::size_t right = static_cast<std::size_t>(middle - sorted.begin());
    while (k > 0 && (left >= 0 || right < sorted.size())) {
      const bool choose_left = left >= 0 && (right == sorted.size() ||
        std::abs(query - values[sorted[static_cast<std::size_t>(left)]]) <=
        std::abs(query - values[sorted[right]]));
      const std::size_t index = choose_left ?
        sorted[static_cast<std::size_t>(left--)] : sorted[right++];
      if (!(weights[index] > 0.0)) continue;
      const int available = counts ? counts[index] : 1;
      const int used = std::min(k, available);
      if (used > 0) selected.emplace_back(index, used);
      k -= used;
    }
  }

  std::vector<std::pair<std::size_t, int>> nearest(
      double query, int k, const std::vector<double>& weights,
      const int* counts) const {
    std::vector<std::pair<std::size_t, int>> selected;
    nearest_into(query, k, weights, counts, selected);
    return selected;
  }

  double kernel(double query, const std::vector<double>& weights,
                const int* counts, double h, int k_min, int k_nn,
                bool knn, std::vector<std::pair<std::size_t, double>>& output,
                KernelDiagnostics* diag = nullptr,
                const std::vector<double>* log_weights = nullptr,
                std::vector<std::pair<std::size_t, int>>* nearest_buf = nullptr) const {
    output.clear();
    const auto marginal = [&]() {
      output.clear();
      for (std::size_t index : sorted) {
        if (weights[index] > 0.0) output.emplace_back(index, weights[index]);
      }
    };
    const auto get_log_w = [&](std::size_t idx) noexcept -> double {
      return (log_weights != nullptr) ? (*log_weights)[idx] : std::log(weights[idx]);
    };

    const double h_fixed = h;
    double bw_ratio = NA_REAL;
    double log_dens = NA_REAL;
    bool absent_level = false;
    if (categorical) {
      const auto first = std::lower_bound(sorted.begin(), sorted.end(), query,
        [&](std::size_t index, double value) { return values[index] < value; });
      double stratum_mass = 0.0;
      for (auto position = first; position != sorted.end() &&
           values[*position] == query; ++position) {
        if (weights[*position] > 0.0) {
          output.emplace_back(*position, weights[*position]);
          stratum_mass += weights[*position];
        }
      }
      absent_level = output.empty();
      if (absent_level) {
        marginal();
        bw_ratio = INFINITY;
        log_dens = -INFINITY;
      } else {
        bw_ratio = 0.0;
        log_dens = (stratum_mass > 0.0) ? std::log(stratum_mass) : -INFINITY;
      }
    } else if (!std::isfinite(query)) {
      marginal();
    } else {
      std::vector<std::pair<std::size_t, int>> local_sel;
      std::vector<std::pair<std::size_t, int>>& selected =
        (nearest_buf != nullptr) ? *nearest_buf : local_sel;
      nearest_into(query, knn ? k_nn : k_min, weights, counts, selected);
      if (diag != nullptr) {
        const double d_k = selected.empty() ? INFINITY
          : std::abs(query - values[selected.back().first]);
        bw_ratio = (h_fixed > 0.0 && std::isfinite(h_fixed))
          ? (d_k / h_fixed)
          : (d_k == 0.0 ? 0.0 : INFINITY);
        if (h_fixed > 0.0 && std::isfinite(h_fixed)) {
          if (!selected.empty()) {
            const std::size_t nearest_idx = selected.front().first;
            const double d_near = std::abs(query - values[nearest_idx]);
            const double log_w_near = get_log_w(nearest_idx);
            const double extra_term = std::max(0.0, 50.0 - std::min(0.0, log_w_near));
            const double extra = h_fixed * std::sqrt(2.0 * extra_term);
            const double radius = std::hypot(d_near, extra) * (1.0 + 1e-12) + 1e-12 * h_fixed;
            const auto f_lo = std::isfinite(radius)
              ? std::lower_bound(sorted.begin(), sorted.end(), query - radius,
                  [&](std::size_t index, double value) { return values[index] < value; })
              : sorted.begin();
            const auto f_hi = std::isfinite(radius)
              ? std::upper_bound(f_lo, sorted.end(), query + radius,
                  [&](double value, std::size_t index) { return value < values[index]; })
              : sorted.end();
            double max_lp = -INFINITY;
            for (auto pos = f_lo; pos != f_hi; ++pos) {
              const std::size_t idx = *pos;
              if (!(weights[idx] > 0.0)) continue;
              const double z = (values[idx] - query) / h_fixed;
              const double lp = get_log_w(idx) - 0.5 * z * z;
              if (lp > max_lp) max_lp = lp;
            }
            if (std::isfinite(max_lp)) {
              double sum_e = 0.0;
              for (auto pos = f_lo; pos != f_hi; ++pos) {
                const std::size_t idx = *pos;
                if (!(weights[idx] > 0.0)) continue;
                const double z = (values[idx] - query) / h_fixed;
                sum_e += std::exp(get_log_w(idx) - 0.5 * z * z - max_lp);
              }
              log_dens = (sum_e > 0.0) ? (max_lp + std::log(sum_e)) : -INFINITY;
            } else {
              log_dens = -INFINITY;
            }
          } else {
            log_dens = -INFINITY;
          }
        } else {
          double exact_mass = 0.0;
          const auto first = std::lower_bound(sorted.begin(), sorted.end(), query,
            [&](std::size_t index, double value) { return values[index] < value; });
          for (auto pos = first; pos != sorted.end() && values[*pos] == query; ++pos) {
            if (weights[*pos] > 0.0) exact_mass += weights[*pos];
          }
          log_dens = (exact_mass > 0.0) ? std::log(exact_mass) : -INFINITY;
        }
      }
      if (knn) {
        for (const auto& entry : selected) {
          output.emplace_back(entry.first, counts ?
            weights[entry.first] * entry.second / counts[entry.first] :
            weights[entry.first]);
        }
      } else {
        if (!selected.empty()) h = std::max(h,
          std::abs(query - values[selected.back().first]));
        if (!std::isfinite(h)) {
          marginal();
        } else {
          double maximum_log = -INFINITY;
          const auto first = std::lower_bound(sorted.begin(), sorted.end(), query - 4.0 * h,
            [&](std::size_t index, double value) { return values[index] < value; });
          const auto last = std::upper_bound(first, sorted.end(), query + 4.0 * h,
            [&](double value, std::size_t index) { return value < values[index]; });
          for (auto position = first; position != last; ++position) {
            const std::size_t index = *position;
            if (!(weights[index] > 0.0)) continue;
            const double z = h > 0.0 ? (values[index] - query) / h : 0.0;
            maximum_log = std::max(maximum_log,
              get_log_w(index) - 0.5 * z * z);
          }
          for (auto position = first; position != last; ++position) {
            const std::size_t index = *position;
            if (!(weights[index] > 0.0)) continue;
            const double z = h > 0.0 ? (values[index] - query) / h : 0.0;
            output.emplace_back(index, std::exp(
              get_log_w(index) - 0.5 * z * z - maximum_log));
          }
        }
      }
    }

    double mass = 0.0;
    for (const auto& entry : output) mass += entry.second;
    if (!(mass > 0.0)) {
      marginal();
      mass = 0.0;
      for (const auto& entry : output) mass += entry.second;
    }
    if (!(mass > 0.0)) {
      if (diag != nullptr) {
        diag->ess = 0.0;
        diag->bandwidth_ratio = bw_ratio;
        diag->log_density = log_dens;
      }
      return 0.0;
    }
    double squares = 0.0;
    for (auto& entry : output) {
      entry.second /= mass;
      squares += entry.second * entry.second;
    }
    const double ess_val = absent_level ? 0.0 : 1.0 / squares;
    if (diag != nullptr) {
      diag->ess = ess_val;
      diag->bandwidth_ratio = bw_ratio;
      diag->log_density = log_dens;
    }
    return ess_val;
  }
};

void normalize_max_scaled_weights(const std::vector<double>& input,
                                  const char* label,
                                  std::vector<double>& output) {
  double maximum = 0.0;
  for (double value : input) {
    if (!std::isfinite(value) || value < 0.0) {
      stop("`%s` must contain only finite non-negative numbers.", label);
    }
    if (value > maximum) maximum = value;
  }
  if (!(maximum > 0.0)) stop("Sum of `%s` must be positive.", label);
  output.resize(input.size());
  long double scaled_total = 0.0L;
  for (std::size_t index = 0; index < input.size(); ++index) {
    const long double scaled = static_cast<long double>(input[index]) /
      static_cast<long double>(maximum);
    output[index] = static_cast<double>(scaled);
    scaled_total += scaled;
  }
  if (!(scaled_total > 0.0L)) stop("Sum of `%s` must be positive.", label);
  for (double& value : output) {
    value = static_cast<double>(static_cast<long double>(value) / scaled_total);
  }
}

inline double clamp_value(double value, double lower, double upper) {
  if (value < lower) return lower;
  if (value > upper) return upper;
  return value;
}

// Exact weighted mean of clamp(query * background, lower, upper).  The sorted
// prefix representation is used only for maxnet product features; all other
// feature transformations retain the evaluator's direct operation order.
double weighted_clamped_product(const ProductAxis& axis,
                                double query,
                                double lower,
                                double upper,
                                bool clamp_feature) {
  if (!clamp_feature) {
    // The prefix total is the normalised weighted sum of the axis values.
    const double total = axis.prefix_value.back();
    return query * total;
  }
  if (query == 0.0) return clamp_value(0.0, lower, upper);

  const double total_mass = axis.prefix_mass.back();
  if (query > 0.0) {
    const double lower_threshold = lower / query;
    const double upper_threshold = upper / query;
    const double low_mass = axis.mass_before(lower_threshold);
    const double low_value = axis.value_before(lower_threshold);
    const double through_upper_mass = axis.mass_at_or_before(upper_threshold);
    const double through_upper_value = axis.value_at_or_before(upper_threshold);
    const double middle_value = through_upper_value - low_value;
    const double high_mass = total_mass - through_upper_mass;
    return lower * low_mass + query * middle_value + upper * high_mass;
  }

  const double lower_v = upper / query;
  const double upper_v = lower / query;
  const double high_output_mass = axis.mass_before(lower_v);
  const double high_output_value = axis.value_before(lower_v);
  const double through_low_output_mass = axis.mass_at_or_before(upper_v);
  const double through_low_output_value = axis.value_at_or_before(upper_v);
  const double middle_value = through_low_output_value - high_output_value;
  const double low_output_mass = total_mass - through_low_output_mass;
  return upper * high_output_mass + query * middle_value + lower * low_output_mass;
}

// Rcpp field helpers.  They run before any OpenMP region and reject malformed
// payloads before native indexing is possible.
bool has_field(const List& object, const char* name) {
  return object.containsElementNamed(name);
}

std::vector<double> finite_numeric_field(const List& object,
                                         const char* name,
                                         bool allow_empty = true) {
  if (!has_field(object, name)) stop("Missing compiled field `%s`.", name);
  NumericVector values = as<NumericVector>(object[name]);
  if (!allow_empty && values.size() == 0) {
    stop("Compiled field `%s` must be non-empty.", name);
  }
  std::vector<double> output(values.begin(), values.end());
  for (double value : output) {
    if (!std::isfinite(value)) stop("Compiled field `%s` must be finite.", name);
  }
  return output;
}

double finite_numeric_scalar(const List& object, const char* name) {
  const std::vector<double> values = finite_numeric_field(object, name, false);
  if (values.size() != 1) stop("Compiled field `%s` must be scalar.", name);
  return values[0];
}

int integer_scalar(const List& object, const char* name) {
  if (!has_field(object, name)) stop("Missing compiled field `%s`.", name);
  IntegerVector values = as<IntegerVector>(object[name]);
  if (values.size() != 1 || values[0] == NA_INTEGER) {
    stop("Compiled field `%s` must be one integer.", name);
  }
  return values[0];
}

bool logical_scalar(const List& object, const char* name) {
  if (!has_field(object, name)) stop("Missing compiled field `%s`.", name);
  LogicalVector values = as<LogicalVector>(object[name]);
  if (values.size() != 1 || values[0] == NA_LOGICAL) {
    stop("Compiled field `%s` must be one logical value.", name);
  }
  return values[0] == TRUE;
}

std::vector<int> integer_field(const List& object, const char* name, bool allow_empty = true) {
  if (!has_field(object, name)) stop("Missing compiled field `%s`.", name);
  IntegerVector values = as<IntegerVector>(object[name]);
  if (!allow_empty && values.size() == 0) {
    stop("Compiled field `%s` must be non-empty.", name);
  }
  std::vector<int> output(values.begin(), values.end());
  for (int value : output) {
    if (value == NA_INTEGER) stop("Compiled field `%s` must not contain NA.", name);
  }
  return output;
}

List list_field(const List& object, const char* name) {
  if (!has_field(object, name)) stop("Missing compiled field `%s`.", name);
  if (!Rf_isNewList(object[name])) stop("Compiled field `%s` must be a list.", name);
  return as<List>(object[name]);
}

Smooth1D parse_smooth(const List& object) {
  Smooth1D smooth;
  smooth.knots = finite_numeric_field(object, "knots", false);
  smooth.inv_h = finite_numeric_field(object, "inv_h", false);
  smooth.c0 = finite_numeric_field(object, "c0", false);
  smooth.c1 = finite_numeric_field(object, "c1", false);
  smooth.c2 = finite_numeric_field(object, "c2", false);
  smooth.c3 = finite_numeric_field(object, "c3", false);
  smooth.m = static_cast<int>(smooth.knots.size());
  if (smooth.m < 1 || smooth.inv_h.size() != smooth.knots.size() + 1 ||
      smooth.c0.size() != smooth.knots.size() + 1 ||
      smooth.c1.size() != smooth.knots.size() + 1 ||
      smooth.c2.size() != smooth.knots.size() + 1 ||
      smooth.c3.size() != smooth.knots.size() + 1) {
    stop("Invalid compiled GAM spline dimensions.");
  }
  for (std::size_t i = 1; i < smooth.knots.size(); ++i) {
    if (!(smooth.knots[i] > smooth.knots[i - 1])) {
      stop("Compiled GAM knots must be strictly increasing.");
    }
  }
  return smooth;
}

void validate_gbm_tree(const CompiledGBM& model) {
  const std::size_t node_count = model.split_var.size();
  if (node_count > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    stop("Compiled GBM node count exceeds the supported index range.");
  }
  if (model.tree_offsets.size() != static_cast<std::size_t>(model.n_trees) ||
      model.left_node.size() != node_count || model.right_node.size() != node_count ||
      model.split_pred.size() != node_count) {
    stop("Invalid compiled GBM tree dimensions.");
  }
  for (int tree = 0; tree < model.n_trees; ++tree) {
    const int begin = model.tree_offsets[tree];
    const int end = tree + 1 < model.n_trees ?
      model.tree_offsets[tree + 1] : static_cast<int>(node_count);
    if (begin < 0 || begin >= end || end > static_cast<int>(node_count)) {
      stop("Invalid compiled GBM tree offsets.");
    }
    const int tree_nodes = end - begin;
    for (int node = begin; node < end; ++node) {
      const int split = model.split_var[node];
      if (split != -1 && split != 0 && split != 1) {
        stop("Compiled GBM split variables must be -1, 0, or 1.");
      }
      if (split >= 0) {
        const int left = model.left_node[node];
        const int right = model.right_node[node];
        if (left < 0 || left >= tree_nodes || right < 0 || right >= tree_nodes) {
          stop("Compiled GBM child index is out of bounds.");
        }
      }
    }
    // Validate graph termination before any threaded tree walk.
    std::vector<unsigned char> state(static_cast<std::size_t>(tree_nodes), 0);
    std::vector<std::pair<int, bool>> pending;
    for (int root = 0; root < tree_nodes; ++root) {
      if (state[root] == 2) continue;
      pending.emplace_back(root, false);
      while (!pending.empty()) {
        const auto current = pending.back();
        pending.pop_back();
        const int node = current.first;
        if (current.second) {
          state[node] = 2;
          continue;
        }
        if (state[node] == 1) stop("Compiled GBM tree contains a cycle.");
        if (state[node] == 2) continue;
        state[node] = 1;
        pending.emplace_back(node, true);
        if (model.split_var[begin + node] >= 0) {
          pending.emplace_back(model.right_node[begin + node], false);
          pending.emplace_back(model.left_node[begin + node], false);
        }
      }
    }
  }
}

ModelKind parse_kind(const std::string& algorithm) {
  if (algorithm == "glm") return ModelKind::glm;
  if (algorithm == "firth_glm" || algorithm == "ppm" || algorithm == "qda") {
    return ModelKind::surface;
  }
  if (algorithm == "gam") return ModelKind::gam;
  if (algorithm == "ann") return ModelKind::ann;
  if (algorithm == "gbm") return ModelKind::gbm;
  if (algorithm == "maxnet") return ModelKind::maxnet;
  if (algorithm == "mars") return ModelKind::mars;
  if (algorithm == "svm") return ModelKind::svm;
  if (algorithm == "sre") return ModelKind::sre;
  if (algorithm == "rf") {
    stop("Compiled fastesm Shapley does not accept `rf`; use bivrfexact's public RF Shapley API.");
  }
  stop("Unsupported compiled Shapley algorithm: `%s`.", algorithm);
  return ModelKind::glm;
}

CompiledModel parse_model(const std::string& algorithm, List compiled, bool link_scale) {
  const ModelKind kind = parse_kind(algorithm);
  if (link_scale && kind == ModelKind::sre) {
    stop("`link_scale = TRUE` is not defined for the SRE response evaluator.");
  }

  // Accept a single fesm_biv_model payload as well as its direct `$compiled`
  // member.  Multi-model bundle dispatch remains in R and is intentionally not
  // inferred here.
  if (has_field(compiled, "compiled") && !has_field(compiled, "beta") &&
      !has_field(compiled, "intercept") && !has_field(compiled, "H") &&
      !has_field(compiled, "mode") && !has_field(compiled, "bounds") &&
      !has_field(compiled, "coefficients") && !has_field(compiled, "sv")) {
    compiled = list_field(compiled, "compiled");
  }

  CompiledModel model;
  model.kind = kind;
  if (kind == ModelKind::surface) {
    model.surface = fesm_surface::parse(compiled);
  } else if (kind == ModelKind::glm) {
    model.glm_beta = finite_numeric_field(compiled, "beta", false);
    model.glm_poly = integer_scalar(compiled, "poly");
    model.glm_inter = logical_scalar(compiled, "inter");
    const std::size_t expected = model.glm_poly == 2 ?
      (model.glm_inter ? 6U : 5U) : (model.glm_inter ? 4U : 3U);
    if ((model.glm_poly != 1 && model.glm_poly != 2) ||
        model.glm_beta.size() != expected) {
      stop("Invalid compiled GLM polynomial or coefficient dimensions.");
    }
  } else if (kind == ModelKind::gam) {
    model.gam_intercept = finite_numeric_scalar(compiled, "intercept");
    model.gam_s1 = parse_smooth(list_field(compiled, "s1"));
    model.gam_s2 = parse_smooth(list_field(compiled, "s2"));
  } else if (kind == ModelKind::ann) {
    model.ann.hidden = integer_scalar(compiled, "H");
    model.ann.skip = logical_scalar(compiled, "skip");
    model.ann.linout = logical_scalar(compiled, "linout");
    model.ann.b2 = finite_numeric_scalar(compiled, "b2");
    model.ann.skip_w1 = finite_numeric_scalar(compiled, "ws1");
    model.ann.skip_w2 = finite_numeric_scalar(compiled, "ws2");
    model.ann.b1 = finite_numeric_field(compiled, "b1");
    model.ann.w11 = finite_numeric_field(compiled, "w11");
    model.ann.w12 = finite_numeric_field(compiled, "w12");
    model.ann.w2 = finite_numeric_field(compiled, "w2");
    if (model.ann.hidden < 0 || model.ann.b1.size() != static_cast<std::size_t>(model.ann.hidden) ||
        model.ann.w11.size() != model.ann.b1.size() || model.ann.w12.size() != model.ann.b1.size() ||
        model.ann.w2.size() != model.ann.b1.size()) {
      stop("Invalid compiled ANN dimensions.");
    }
  } else if (kind == ModelKind::gbm) {
    model.gbm.mode = integer_scalar(compiled, "mode");
    model.gbm.initF = finite_numeric_scalar(compiled, "initF");
    if (model.gbm.mode == 0) {
      model.gbm.tx = finite_numeric_field(compiled, "tx");
      model.gbm.ty = finite_numeric_field(compiled, "ty");
      model.gbm.nx1 = integer_scalar(compiled, "nx1");
      model.gbm.ny1 = integer_scalar(compiled, "ny1");
      model.gbm.grid = finite_numeric_field(compiled, "grid", false);
      if (model.gbm.nx1 < 1 || model.gbm.ny1 < 1 ||
          model.gbm.tx.size() != static_cast<std::size_t>(model.gbm.nx1 - 1) ||
          model.gbm.ty.size() != static_cast<std::size_t>(model.gbm.ny1 - 1) ||
          model.gbm.grid.size() != static_cast<std::size_t>(model.gbm.nx1) *
            static_cast<std::size_t>(model.gbm.ny1)) {
        stop("Invalid compiled GBM grid dimensions.");
      }
      for (std::size_t i = 1; i < model.gbm.tx.size(); ++i) {
        if (!(model.gbm.tx[i] > model.gbm.tx[i - 1])) stop("Compiled GBM x grid must be increasing.");
      }
      for (std::size_t i = 1; i < model.gbm.ty.size(); ++i) {
        if (!(model.gbm.ty[i] > model.gbm.ty[i - 1])) stop("Compiled GBM y grid must be increasing.");
      }
    } else if (model.gbm.mode == 1) {
      model.gbm.n_trees = integer_scalar(compiled, "n_trees");
      model.gbm.tree_offsets = integer_field(compiled, "tree_offsets", false);
      model.gbm.split_var = integer_field(compiled, "split_var", false);
      model.gbm.left_node = integer_field(compiled, "left_node", false);
      model.gbm.right_node = integer_field(compiled, "right_node", false);
      model.gbm.split_pred = finite_numeric_field(compiled, "split_pred", false);
      if (model.gbm.n_trees < 1) stop("Compiled GBM must contain at least one tree.");
      validate_gbm_tree(model.gbm);
    } else {
      stop("Compiled GBM `mode` must be 0 or 1.");
    }
  } else if (kind == ModelKind::maxnet) {
    model.maxnet.clamp = logical_scalar(compiled, "clamp");
    model.maxnet.out_type = integer_scalar(compiled, "out_type");
    model.maxnet.alpha = finite_numeric_scalar(compiled, "alpha");
    model.maxnet.entropy = finite_numeric_scalar(compiled, "entropy");
    model.maxnet.vmin0 = finite_numeric_scalar(compiled, "vmin0");
    model.maxnet.vmax0 = finite_numeric_scalar(compiled, "vmax0");
    model.maxnet.vmin1 = finite_numeric_scalar(compiled, "vmin1");
    model.maxnet.vmax1 = finite_numeric_scalar(compiled, "vmax1");
    model.maxnet.feature_type = integer_field(compiled, "ftype");
    model.maxnet.feature_var = integer_field(compiled, "fvar");
    model.maxnet.beta = finite_numeric_field(compiled, "beta");
    model.maxnet.p1 = finite_numeric_field(compiled, "p1");
    model.maxnet.p2 = finite_numeric_field(compiled, "p2");
    model.maxnet.feature_min = finite_numeric_field(compiled, "fmin");
    model.maxnet.feature_max = finite_numeric_field(compiled, "fmax");
    model.maxnet.feature_count = static_cast<int>(model.maxnet.feature_type.size());
    if (model.maxnet.out_type < 0 || model.maxnet.out_type > 3 ||
        model.maxnet.vmin0 > model.maxnet.vmax0 || model.maxnet.vmin1 > model.maxnet.vmax1 ||
        model.maxnet.feature_var.size() != static_cast<std::size_t>(model.maxnet.feature_count) ||
        model.maxnet.beta.size() != static_cast<std::size_t>(model.maxnet.feature_count) ||
        model.maxnet.p1.size() != static_cast<std::size_t>(model.maxnet.feature_count) ||
        model.maxnet.p2.size() != static_cast<std::size_t>(model.maxnet.feature_count) ||
        model.maxnet.feature_min.size() != static_cast<std::size_t>(model.maxnet.feature_count) ||
        model.maxnet.feature_max.size() != static_cast<std::size_t>(model.maxnet.feature_count)) {
      stop("Invalid compiled maxnet feature dimensions.");
    }
    for (int feature = 0; feature < model.maxnet.feature_count; ++feature) {
      const int type = model.maxnet.feature_type[feature];
      const int variable = model.maxnet.feature_var[feature];
      if (type < 0 || type > 4 || variable < 0 || variable > 1 ||
          model.maxnet.feature_min[feature] > model.maxnet.feature_max[feature]) {
        stop("Invalid compiled maxnet feature definition.");
      }
    }
  } else if (kind == ModelKind::mars) {
    model.mars.coefficients = finite_numeric_field(compiled, "coefficients", false);
    model.mars.direction = finite_numeric_field(compiled, "direction", false);
    model.mars.cut = finite_numeric_field(compiled, "cut", false);
    model.mars.terms = model.mars.coefficients.size();
    if (model.mars.direction.size() != 2 * model.mars.terms ||
        model.mars.cut.size() != 2 * model.mars.terms) {
      stop("Invalid compiled MARS basis dimensions.");
    }
    for (double direction : model.mars.direction) {
      if (direction != -1.0 && direction != 0.0 && direction != 1.0 && direction != 2.0) {
        stop("Invalid compiled MARS basis direction.");
      }
    }
  } else if (kind == ModelKind::svm) {
    model.svm.support = finite_numeric_field(compiled, "sv", false);
    model.svm.coefficients = finite_numeric_field(compiled, "coef", false);
    model.svm.center = finite_numeric_field(compiled, "center", false);
    model.svm.scale = finite_numeric_field(compiled, "scale", false);
    const double sigma = finite_numeric_scalar(compiled, "sigma");
    model.svm.offset = finite_numeric_scalar(compiled, "offset");
    model.svm.A = finite_numeric_scalar(compiled, "A");
    model.svm.B = finite_numeric_scalar(compiled, "B");
    model.svm.support_count = model.svm.coefficients.size();
    if (model.svm.support_count == 0 || model.svm.support.size() != 2 * model.svm.support_count ||
        model.svm.center.size() != 2 || model.svm.scale.size() != 2 ||
        sigma <= 0.0 || model.svm.scale[0] <= 0.0 || model.svm.scale[1] <= 0.0) {
      stop("Invalid compiled SVM dimensions or scales.");
    }
    model.svm.root_sigma = std::sqrt(sigma);
  } else {
    const std::vector<double> bounds = finite_numeric_field(compiled, "bounds", false);
    if (bounds.size() != 4 || bounds[0] > bounds[1] || bounds[2] > bounds[3]) {
      stop("SRE compiled bounds must contain four ordered finite values.");
    }
    model.sre_lo1 = bounds[0];
    model.sre_hi1 = bounds[1];
    model.sre_lo2 = bounds[2];
    model.sre_hi2 = bounds[3];
  }
  return model;
}

struct SvmBackgroundAxis {
  std::vector<double> kernels;
  std::vector<double> weighted_mean;
  std::vector<double> minimum;
};

struct PreparedModel {
  CompiledModel model;
  bool link_scale = false;
  int n_background = 0;
  int n_bootstrap = 0;
  std::vector<double> background1;
  std::vector<double> background2;
  std::vector<double> point_weights;
  std::vector<int> counts;
  std::vector<double> count_totals;
  double baseline = NA_REAL;
  bool additive_link = false;

  // Conditional Shapley state is opt-in and is deliberately separate from
  // the interventional cache so the default arithmetic is unchanged.
  bool conditional_enabled = false;
  double conditional_bw_mult = 1.0;
  ConditionalAxis conditional_axis1;
  ConditionalAxis conditional_axis2;
  std::vector<std::vector<double>> conditional_weights;
  std::vector<std::vector<double>> conditional_log_weights;
  std::vector<double> conditional_bandwidth1;
  std::vector<double> conditional_bandwidth2;

  // Point-scale background terms used by exact fast paths.
  double mean_x1 = 0.0;
  double mean_x2 = 0.0;
  double mean_x1_sq = 0.0;
  double mean_x2_sq = 0.0;
  std::vector<double> glm_background1_sq;
  std::vector<double> glm_background2_sq;
  std::vector<double> gam_background1;
  std::vector<double> gam_background2;
  std::vector<double> ann_hidden_background1;
  std::vector<double> ann_hidden_background2;
  std::vector<double> maxnet_background_features;
  std::vector<double> maxnet_feature_means;
  std::vector<ProductAxis> maxnet_product_axes_first;
  std::vector<ProductAxis> maxnet_product_axes_second;
  std::vector<double> mars_background_factor1;
  std::vector<double> mars_background_factor2;
  std::vector<double> mars_factor_means1;
  std::vector<double> mars_factor_means2;
  std::vector<int> gbm_background_x;
  std::vector<int> gbm_background_y;
  std::vector<double> gbm_row_link;
  std::vector<double> gbm_col_link;
  std::vector<double> gbm_row_response;
  std::vector<double> gbm_col_response;
  double sre_background_in1 = 0.0;
  double sre_background_in2 = 0.0;
  SvmBackgroundAxis svm_first;
  SvmBackgroundAxis svm_second;

  // Small per-replicate moments keep link-scale bootstrap queries closed-form
  // for models whose link is additive or polynomial.
  std::vector<double> bootstrap_mean_x1;
  std::vector<double> bootstrap_mean_x2;
  std::vector<double> bootstrap_mean_x1_sq;
  std::vector<double> bootstrap_mean_x2_sq;
  std::vector<double> bootstrap_gam_mean1;
  std::vector<double> bootstrap_gam_mean2;
  std::vector<double> bootstrap_mars_mean1;
  std::vector<double> bootstrap_mars_mean2;
  std::vector<double> bootstrap_baseline;

  double count_weight(int replicate, int index) const {
    return counts[static_cast<std::size_t>(replicate) * n_background + index] /
      count_totals[replicate];
  }

  double weighted_mixed(double query, bool query_is_first) const {
    double result = 0.0;
    for (int i = 0; i < n_background; ++i) {
      const double value = query_is_first ?
        model.selected(query, background2[i], link_scale) :
        model.selected(background1[i], query, link_scale);
      result += point_weights[i] * value;
    }
    return result;
  }

  double bootstrap_weighted_values(int replicate,
                                   const std::vector<double>& values) const {
    double result = 0.0;
    for (int i = 0; i < n_background; ++i) {
      const double frequency = counts[static_cast<std::size_t>(replicate) * n_background + i];
      if (frequency == 0.0) continue;
      result += (frequency / count_totals[replicate]) * values[i];
    }
    return result;
  }

  double glm_mixed_link(double query, bool query_is_first,
                        double x1_mean, double x2_mean,
                        double x1_sq_mean, double x2_sq_mean) const {
    const double x1 = query_is_first ? query : x1_mean;
    const double x2 = query_is_first ? x2_mean : query;
    double result = model.glm_beta[0] + model.glm_beta[1] * x1 + model.glm_beta[2] * x2;
    int position = 3;
    if (model.glm_poly == 2) {
      const double x1_sq = query_is_first ? query * query : x1_sq_mean;
      const double x2_sq = query_is_first ? x2_sq_mean : query * query;
      result += model.glm_beta[position] * x1_sq;
      result += model.glm_beta[position + 1] * x2_sq;
      position += 2;
    }
    if (model.glm_inter) result += model.glm_beta[position] * x1 * x2;
    return result;
  }

  double glm_response_mixed_point(double query, bool query_is_first) const {
    const double query_sq = query * query;
    double result = 0.0;
    for (int i = 0; i < n_background; ++i) {
      const double x1 = query_is_first ? query : background1[i];
      const double x2 = query_is_first ? background2[i] : query;
      double eta = model.glm_beta[0] + model.glm_beta[1] * x1 + model.glm_beta[2] * x2;
      int position = 3;
      if (model.glm_poly == 2) {
        const double x1_sq = query_is_first ? query_sq : glm_background1_sq[i];
        const double x2_sq = query_is_first ? glm_background2_sq[i] : query_sq;
        eta += model.glm_beta[position] * x1_sq;
        eta += model.glm_beta[position + 1] * x2_sq;
        position += 2;
      }
      if (model.glm_inter) eta += model.glm_beta[position] * x1 * x2;
      result += point_weights[i] * logistic(eta);
    }
    return result;
  }

  double maxnet_clamped_variable(int variable, double value) const {
    if (!model.maxnet.clamp) return value;
    if (variable == 0) {
      if (value < model.maxnet.vmin0) return model.maxnet.vmin0;
      if (value > model.maxnet.vmax0) return model.maxnet.vmax0;
    } else {
      if (value < model.maxnet.vmin1) return model.maxnet.vmin1;
      if (value > model.maxnet.vmax1) return model.maxnet.vmax1;
    }
    return value;
  }

  double maxnet_link_mixed(double query, bool query_is_first,
                           const std::vector<double>& feature_means) const {
    double result = model.maxnet.alpha;
    for (int feature = 0; feature < model.maxnet.feature_count; ++feature) {
      const int type = model.maxnet.feature_type[feature];
      const int variable = model.maxnet.feature_var[feature];
      double value = 0.0;
      if (type == 2) {
        const int query_variable = query_is_first ? 0 : 1;
        const double clamped_query = maxnet_clamped_variable(query_variable, query);
        const ProductAxis& axis = query_is_first ?
          maxnet_product_axes_first[feature] : maxnet_product_axes_second[feature];
        value = weighted_clamped_product(
          axis, clamped_query, model.maxnet.feature_min[feature],
          model.maxnet.feature_max[feature], model.maxnet.clamp);
      } else if (variable == (query_is_first ? 0 : 1)) {
        value = model.maxnet.univ_feature(feature, query);
      } else {
        value = feature_means[feature];
      }
      result += model.maxnet.beta[feature] * value;
    }
    return result;
  }

  double mars_link_mixed(double query, bool query_is_first,
                         const std::vector<double>& means1,
                         const std::vector<double>& means2) const {
    return mars_link_mixed_raw(query, query_is_first, means1.data(), means2.data());
  }

  double mars_link_mixed_raw(double query, bool query_is_first,
                             const double* means1,
                             const double* means2) const {
    double result = 0.0;
    for (std::size_t term = 0; term < model.mars.terms; ++term) {
      const double first = query_is_first ?
        model.mars.factor(term, 0, query) : means1[term];
      const double second = query_is_first ?
        means2[term] : model.mars.factor(term, 1, query);
      const double basis = first * second;
      result += basis * model.mars.coefficients[term];
    }
    return result;
  }

  double ann_mixed_link_point(double query, bool query_is_first, int index) const {
    double eta = model.ann.b2;
    if (model.ann.skip) {
      eta += query_is_first ? model.ann.skip_w1 * query + model.ann.skip_w2 * background2[index] :
        model.ann.skip_w1 * background1[index] + model.ann.skip_w2 * query;
    }
    for (int h = 0; h < model.ann.hidden; ++h) {
      const std::size_t offset = static_cast<std::size_t>(h) * n_background + index;
      const double hidden_score = query_is_first ?
        ann_hidden_background2[offset] + model.ann.w11[h] * query :
        ann_hidden_background1[offset] + model.ann.w12[h] * query;
      eta += model.ann.w2[h] * ann_sigmoid(hidden_score);
    }
    return eta;
  }

  double ann_link_mixed_point(double query, bool query_is_first) const {
    double result = 0.0;
    for (int i = 0; i < n_background; ++i) {
      result += point_weights[i] * ann_mixed_link_point(query, query_is_first, i);
    }
    return result;
  }

  double ann_response_mixed_point(double query, bool query_is_first) const {
    double result = 0.0;
    for (int i = 0; i < n_background; ++i) {
      const double eta = ann_mixed_link_point(query, query_is_first, i);
      const double value = model.ann.linout ? eta : ann_sigmoid(eta);
      result += point_weights[i] * value;
    }
    return result;
  }

  FESM_FP_CONTRACT_OFF
  double svm_mixed_point(double query, bool query_is_first,
                         double* query_kernel, double* mixed_values) const {
    const std::size_t supports = model.svm.support_count;
    const int variable = query_is_first ? 0 : 1;
    const double scaled = (query - model.svm.center[variable]) / model.svm.scale[variable];
    const double* support = model.svm.support.data() + variable * supports;
    const SvmBackgroundAxis& background = query_is_first ? svm_second : svm_first;
    for (std::size_t j = 0; j < supports; ++j) {
      query_kernel[j] = gaussian_axis(scaled, support[j], model.svm.root_sigma);
    }

    if (link_scale && mixed_values == nullptr) {
      double decision = 0.0;
      for (std::size_t j = 0; j < supports; ++j) {
        const double kernel = query_kernel[j];
        if (kernel == 0.0) continue;
        double mean = kernel * background.weighted_mean[j];
        // Near the exponent floor the truncation must precede averaging.
        if (kernel * background.minimum[j] < svm_kernel_floor) {
          mean = 0.0;
          for (int i = 0; i < n_background; ++i) {
            mean += point_weights[i] *
              gaussian_product(kernel, background.kernels[i * supports + j]);
          }
        }
        decision += model.svm.coefficients[j] * mean;
      }
      return -((decision - model.svm.offset) * model.svm.A + model.svm.B);
    }

    double result = 0.0;
    for (int i = 0; i < n_background; ++i) {
      const double* background_kernel = background.kernels.data() + i * supports;
      double decision = 0.0;
      for (std::size_t j = 0; j < supports; ++j) {
        decision += model.svm.coefficients[j] *
          gaussian_product(query_kernel[j], background_kernel[j]);
      }
      const double eta = (decision - model.svm.offset) * model.svm.A + model.svm.B;
      const double value = link_scale ? -eta : svm_probability(eta);
      if (mixed_values != nullptr) mixed_values[i] = value;
      result += point_weights[i] * value;
    }
    return result;
  }

  double maxnet_response_mixed_point(double query, bool query_is_first) const {
    double result = 0.0;
    for (int i = 0; i < n_background; ++i) {
      double link = model.maxnet.alpha;
      for (int feature = 0; feature < model.maxnet.feature_count; ++feature) {
        const int type = model.maxnet.feature_type[feature];
        const int variable = model.maxnet.feature_var[feature];
        double value = 0.0;
        if (type == 2) {
          const double x1 = query_is_first ? query : background1[i];
          const double x2 = query_is_first ? background2[i] : query;
          value = model.maxnet.feature_value(feature, x1, x2);
        } else if (variable == (query_is_first ? 0 : 1)) {
          value = model.maxnet.univ_feature(feature, query);
        } else {
          value = maxnet_background_features[static_cast<std::size_t>(feature) * n_background + i];
        }
        link += model.maxnet.beta[feature] * value;
      }
      result += point_weights[i] * model.maxnet.response_from_link(link);
    }
    return result;
  }

  double gam_response_mixed_point(double query, bool query_is_first) const {
    double result = 0.0;
    const double query_smooth = query_is_first ? model.gam_s1.eval(query) : 0.0;
    const double query_smooth2 = query_is_first ? 0.0 : model.gam_s2.eval(query);
    for (int i = 0; i < n_background; ++i) {
      const double eta = model.gam_intercept +
        (query_is_first ? query_smooth : gam_background1[i]) +
        (query_is_first ? gam_background2[i] : query_smooth2);
      result += point_weights[i] * logistic(eta);
    }
    return result;
  }

  double mars_response_mixed_point(double query, bool query_is_first) const {
    double result = 0.0;
    for (int i = 0; i < n_background; ++i) {
      double eta = 0.0;
      for (std::size_t term = 0; term < model.mars.terms; ++term) {
        const double first = query_is_first ?
          model.mars.factor(term, 0, query) : mars_background_factor1[term * n_background + i];
        const double second = query_is_first ?
          mars_background_factor2[term * n_background + i] : model.mars.factor(term, 1, query);
        const double basis = first * second;
        eta += basis * model.mars.coefficients[term];
      }
      result += point_weights[i] * mars_response(eta);
    }
    return result;
  }

  FESM_FP_CONTRACT_OFF
  double conditional_mixed_value(double query, bool query_is_first,
                                 int background_index) const {
    const double x1 = query_is_first ? query : background1[background_index];
    const double x2 = query_is_first ? background2[background_index] : query;
    return model.selected(x1, x2, link_scale);
  }

  double point_mixed(double query, bool query_is_first,
                     double* svm_query, double* svm_values) const {
    if (model.kind == ModelKind::svm) {
      return svm_mixed_point(query, query_is_first, svm_query, svm_values);
    }
    if (link_scale) {
      switch (model.kind) {
      case ModelKind::surface:
        return weighted_mixed(query, query_is_first);
      case ModelKind::glm:
        return glm_mixed_link(query, query_is_first, mean_x1, mean_x2,
                              mean_x1_sq, mean_x2_sq);
      case ModelKind::gam:
        return model.gam_intercept +
          (query_is_first ? model.gam_s1.eval(query) : mean_x1) +
          (query_is_first ? mean_x2 : model.gam_s2.eval(query));
      case ModelKind::maxnet:
        return maxnet_link_mixed(query, query_is_first, maxnet_feature_means);
      case ModelKind::mars:
        return mars_link_mixed(query, query_is_first,
                               mars_factor_means1, mars_factor_means2);
      case ModelKind::gbm:
        if (model.gbm.mode == 0) {
          const int index = query_is_first ? model.gbm.x_index(query) : model.gbm.y_index(query);
          return query_is_first ? gbm_row_link[index] : gbm_col_link[index];
        }
        return weighted_mixed(query, query_is_first);
      case ModelKind::ann:
        return ann_link_mixed_point(query, query_is_first);
      case ModelKind::svm:
        break;
      case ModelKind::sre:
        return NA_REAL;
      }
    }

    switch (model.kind) {
    case ModelKind::surface:
      return weighted_mixed(query, query_is_first);
    case ModelKind::glm:
      return glm_response_mixed_point(query, query_is_first);
    case ModelKind::gam:
      return gam_response_mixed_point(query, query_is_first);
    case ModelKind::ann:
      return ann_response_mixed_point(query, query_is_first);
    case ModelKind::gbm:
      if (model.gbm.mode == 0) {
        const int index = query_is_first ? model.gbm.x_index(query) : model.gbm.y_index(query);
        return query_is_first ? gbm_row_response[index] : gbm_col_response[index];
      }
      return weighted_mixed(query, query_is_first);
    case ModelKind::maxnet:
      return maxnet_response_mixed_point(query, query_is_first);
    case ModelKind::mars:
      return mars_response_mixed_point(query, query_is_first);
    case ModelKind::svm:
      break;
    case ModelKind::sre:
      return (query_is_first ?
        ((query >= model.sre_lo1 && query <= model.sre_hi1) ? sre_background_in2 : 0.0) :
        ((query >= model.sre_lo2 && query <= model.sre_hi2) ? sre_background_in1 : 0.0));
    }
    return NA_REAL;
  }

  double bootstrap_link_mixed(int replicate, double query, bool query_is_first,
                              const std::vector<double>& mixed_values) const {
    switch (model.kind) {
    case ModelKind::glm:
      return glm_mixed_link(query, query_is_first,
                            bootstrap_mean_x1[replicate], bootstrap_mean_x2[replicate],
                            bootstrap_mean_x1_sq[replicate], bootstrap_mean_x2_sq[replicate]);
    case ModelKind::gam:
      return model.gam_intercept +
        (query_is_first ? model.gam_s1.eval(query) : bootstrap_gam_mean1[replicate]) +
        (query_is_first ? bootstrap_gam_mean2[replicate] : model.gam_s2.eval(query));
    case ModelKind::mars:
      return mars_link_mixed_raw(
        query, query_is_first,
        bootstrap_mars_mean1.data() +
          static_cast<std::size_t>(replicate) * model.mars.terms,
        bootstrap_mars_mean2.data() +
          static_cast<std::size_t>(replicate) * model.mars.terms);
    case ModelKind::maxnet:
      return bootstrap_weighted_values(replicate, mixed_values);
    default:
      return bootstrap_weighted_values(replicate, mixed_values);
    }
  }

  double bootstrap_mixed_value(int replicate, double query, bool query_is_first,
                               const std::vector<double>& mixed_values) const {
    if (link_scale) {
      return bootstrap_link_mixed(replicate, query, query_is_first, mixed_values);
    }
    return bootstrap_weighted_values(replicate, mixed_values);
  }
};

std::size_t checked_product(std::size_t left, std::size_t right, const char* label) {
  if (right != 0 && left > std::numeric_limits<std::size_t>::max() / right) {
    stop("Compiled Shapley `%s` cache is too large.", label);
  }
  return left * right;
}

void prepare_background_cache(PreparedModel& prepared) {
  const int m = prepared.n_background;
  prepared.baseline = 0.0;
  for (int i = 0; i < m; ++i) {
    prepared.baseline += prepared.point_weights[i] *
      prepared.model.selected(prepared.background1[i], prepared.background2[i], prepared.link_scale);
  }
  if (!std::isfinite(prepared.baseline)) stop("Compiled Shapley baseline is not finite.");

  if (prepared.model.kind == ModelKind::glm) {
    prepared.glm_background1_sq.resize(m);
    prepared.glm_background2_sq.resize(m);
    for (int i = 0; i < m; ++i) {
      const double x1 = prepared.background1[i];
      const double x2 = prepared.background2[i];
      prepared.glm_background1_sq[i] = x1 * x1;
      prepared.glm_background2_sq[i] = x2 * x2;
      prepared.mean_x1 += prepared.point_weights[i] * x1;
      prepared.mean_x2 += prepared.point_weights[i] * x2;
      prepared.mean_x1_sq += prepared.point_weights[i] * x1 * x1;
      prepared.mean_x2_sq += prepared.point_weights[i] * x2 * x2;
    }
    prepared.additive_link = !prepared.model.glm_inter;
  }

  if (prepared.model.kind == ModelKind::gam) {
    prepared.gam_background1.resize(m);
    prepared.gam_background2.resize(m);
    for (int i = 0; i < m; ++i) {
      prepared.gam_background1[i] = prepared.model.gam_s1.eval(prepared.background1[i]);
      prepared.gam_background2[i] = prepared.model.gam_s2.eval(prepared.background2[i]);
      prepared.mean_x1 += prepared.point_weights[i] * prepared.gam_background1[i];
      prepared.mean_x2 += prepared.point_weights[i] * prepared.gam_background2[i];
    }
    prepared.additive_link = true;
  }

  if (prepared.model.kind == ModelKind::ann) {
    const std::size_t cache_size = checked_product(
      static_cast<std::size_t>(prepared.model.ann.hidden), static_cast<std::size_t>(m), "ANN");
    prepared.ann_hidden_background1.resize(cache_size);
    prepared.ann_hidden_background2.resize(cache_size);
    for (int h = 0; h < prepared.model.ann.hidden; ++h) {
      for (int i = 0; i < m; ++i) {
        const std::size_t offset = static_cast<std::size_t>(h) * m + i;
        prepared.ann_hidden_background1[offset] = prepared.model.ann.b1[h] +
          prepared.model.ann.w11[h] * prepared.background1[i];
        prepared.ann_hidden_background2[offset] = prepared.model.ann.b1[h] +
          prepared.model.ann.w12[h] * prepared.background2[i];
      }
    }
  }

  if (prepared.model.kind == ModelKind::maxnet) {
    const int feature_count = prepared.model.maxnet.feature_count;
    prepared.maxnet_background_features.resize(checked_product(
      static_cast<std::size_t>(feature_count), static_cast<std::size_t>(m), "maxnet"));
    prepared.maxnet_feature_means.assign(feature_count, 0.0);
    prepared.maxnet_product_axes_first.resize(feature_count);
    prepared.maxnet_product_axes_second.resize(feature_count);
    bool has_product = false;
    for (int feature = 0; feature < feature_count; ++feature) {
      const int type = prepared.model.maxnet.feature_type[feature];
      if (type == 2) has_product = true;
      for (int i = 0; i < m; ++i) {
        const std::size_t offset = static_cast<std::size_t>(feature) * m + i;
        const double value = prepared.model.maxnet.feature_value(
          feature, prepared.background1[i], prepared.background2[i]);
        prepared.maxnet_background_features[offset] = value;
        prepared.maxnet_feature_means[feature] += prepared.point_weights[i] * value;
      }
      if (type == 2) {
        std::vector<double> axis_values_first(m);
        std::vector<double> axis_values_second(m);
        for (int i = 0; i < m; ++i) {
          axis_values_first[i] = prepared.maxnet_clamped_variable(1, prepared.background2[i]);
          axis_values_second[i] = prepared.maxnet_clamped_variable(0, prepared.background1[i]);
        }
        prepared.maxnet_product_axes_first[feature].build(axis_values_first, prepared.point_weights);
        prepared.maxnet_product_axes_second[feature].build(axis_values_second, prepared.point_weights);
      }
    }
    prepared.additive_link = !has_product;
  }

  if (prepared.model.kind == ModelKind::mars) {
    const std::size_t terms = prepared.model.mars.terms;
    const std::size_t cache_size = checked_product(terms, static_cast<std::size_t>(m), "MARS");
    prepared.mars_background_factor1.resize(cache_size);
    prepared.mars_background_factor2.resize(cache_size);
    prepared.mars_factor_means1.assign(terms, 0.0);
    prepared.mars_factor_means2.assign(terms, 0.0);
    bool has_interaction = false;
    for (std::size_t term = 0; term < terms; ++term) {
      const double direction1 = prepared.model.mars.direction[term];
      const double direction2 = prepared.model.mars.direction[term + terms];
      if (direction1 != 0.0 && direction2 != 0.0) has_interaction = true;
      for (int i = 0; i < m; ++i) {
        const std::size_t offset = term * m + i;
        const double first = prepared.model.mars.factor(term, 0, prepared.background1[i]);
        const double second = prepared.model.mars.factor(term, 1, prepared.background2[i]);
        prepared.mars_background_factor1[offset] = first;
        prepared.mars_background_factor2[offset] = second;
        prepared.mars_factor_means1[term] += prepared.point_weights[i] * first;
        prepared.mars_factor_means2[term] += prepared.point_weights[i] * second;
      }
    }
    prepared.additive_link = !has_interaction;
  }

  if (prepared.model.kind == ModelKind::gbm && prepared.model.gbm.mode == 0) {
    const int nx = prepared.model.gbm.nx1;
    const int ny = prepared.model.gbm.ny1;
    prepared.gbm_background_x.resize(m);
    prepared.gbm_background_y.resize(m);
    std::vector<double> mass_x(nx, 0.0);
    std::vector<double> mass_y(ny, 0.0);
    for (int i = 0; i < m; ++i) {
      const int ix = prepared.model.gbm.x_index(prepared.background1[i]);
      const int iy = prepared.model.gbm.y_index(prepared.background2[i]);
      prepared.gbm_background_x[i] = ix;
      prepared.gbm_background_y[i] = iy;
      mass_x[ix] += prepared.point_weights[i];
      mass_y[iy] += prepared.point_weights[i];
    }
    prepared.gbm_row_link.assign(nx, 0.0);
    prepared.gbm_col_link.assign(ny, 0.0);
    prepared.gbm_row_response.assign(nx, 0.0);
    prepared.gbm_col_response.assign(ny, 0.0);
    for (int ix = 0; ix < nx; ++ix) {
      for (int iy = 0; iy < ny; ++iy) {
        const double value = prepared.model.gbm.grid[
          static_cast<std::size_t>(ix) * ny + iy];
        prepared.gbm_row_link[ix] += mass_y[iy] * value;
        prepared.gbm_row_response[ix] += mass_y[iy] * logistic(value);
        prepared.gbm_col_link[iy] += mass_x[ix] * value;
        prepared.gbm_col_response[iy] += mass_x[ix] * logistic(value);
      }
    }
  }

  if (prepared.model.kind == ModelKind::sre) {
    for (int i = 0; i < m; ++i) {
      if (prepared.background1[i] >= prepared.model.sre_lo1 &&
          prepared.background1[i] <= prepared.model.sre_hi1) {
        prepared.sre_background_in1 += prepared.point_weights[i];
      }
      if (prepared.background2[i] >= prepared.model.sre_lo2 &&
          prepared.background2[i] <= prepared.model.sre_hi2) {
        prepared.sre_background_in2 += prepared.point_weights[i];
      }
    }
  }

  if (prepared.model.kind == ModelKind::svm) {
    const std::size_t supports = prepared.model.svm.support_count;
    const std::size_t size = checked_product(supports, static_cast<std::size_t>(m), "SVM");
    for (int variable = 0; variable < 2; ++variable) {
      SvmBackgroundAxis& axis = variable == 0 ? prepared.svm_first : prepared.svm_second;
      const std::vector<double>& values = variable == 0 ? prepared.background1 : prepared.background2;
      const double* support = prepared.model.svm.support.data() + variable * supports;
      axis.kernels.resize(size);
      axis.weighted_mean.assign(supports, 0.0);
      axis.minimum.assign(supports, 1.0);
      for (int i = 0; i < m; ++i) {
        const double scaled = (values[i] - prepared.model.svm.center[variable]) /
          prepared.model.svm.scale[variable];
        double* row = axis.kernels.data() + i * supports;
        for (std::size_t j = 0; j < supports; ++j) {
          const double kernel = gaussian_axis(scaled, support[j], prepared.model.svm.root_sigma);
          row[j] = kernel;
          axis.weighted_mean[j] += prepared.point_weights[i] * kernel;
          if (prepared.point_weights[i] > 0.0) {
            axis.minimum[j] = std::min(axis.minimum[j], kernel);
          }
        }
      }
    }
  }

  if (prepared.n_bootstrap > 0) {
    const int B = prepared.n_bootstrap;
    prepared.bootstrap_baseline.assign(B, 0.0);
    for (int replicate = 0; replicate < B; ++replicate) {
      for (int i = 0; i < m; ++i) {
        const double frequency = prepared.counts[static_cast<std::size_t>(replicate) * m + i];
        if (frequency == 0.0) continue;
        prepared.bootstrap_baseline[replicate] +=
          (frequency / prepared.count_totals[replicate]) *
          prepared.model.selected(prepared.background1[i], prepared.background2[i], prepared.link_scale);
      }
    }

    if (prepared.model.kind == ModelKind::glm && prepared.link_scale) {
      prepared.bootstrap_mean_x1.assign(B, 0.0);
      prepared.bootstrap_mean_x2.assign(B, 0.0);
      prepared.bootstrap_mean_x1_sq.assign(B, 0.0);
      prepared.bootstrap_mean_x2_sq.assign(B, 0.0);
      for (int replicate = 0; replicate < B; ++replicate) {
        for (int i = 0; i < m; ++i) {
          const double weight = prepared.count_weight(replicate, i);
          const double x1 = prepared.background1[i];
          const double x2 = prepared.background2[i];
          prepared.bootstrap_mean_x1[replicate] += weight * x1;
          prepared.bootstrap_mean_x2[replicate] += weight * x2;
          prepared.bootstrap_mean_x1_sq[replicate] += weight * x1 * x1;
          prepared.bootstrap_mean_x2_sq[replicate] += weight * x2 * x2;
        }
      }
    }
    if (prepared.model.kind == ModelKind::gam && prepared.link_scale) {
      prepared.bootstrap_gam_mean1.assign(B, 0.0);
      prepared.bootstrap_gam_mean2.assign(B, 0.0);
      for (int replicate = 0; replicate < B; ++replicate) {
        for (int i = 0; i < m; ++i) {
          const double weight = prepared.count_weight(replicate, i);
          prepared.bootstrap_gam_mean1[replicate] += weight * prepared.gam_background1[i];
          prepared.bootstrap_gam_mean2[replicate] += weight * prepared.gam_background2[i];
        }
      }
    }
    if (prepared.model.kind == ModelKind::mars && prepared.link_scale) {
      const std::size_t terms = prepared.model.mars.terms;
      prepared.bootstrap_mars_mean1.assign(checked_product(
        static_cast<std::size_t>(B), terms, "MARS bootstrap"), 0.0);
      prepared.bootstrap_mars_mean2.assign(prepared.bootstrap_mars_mean1.size(), 0.0);
      for (int replicate = 0; replicate < B; ++replicate) {
        for (std::size_t term = 0; term < terms; ++term) {
          for (int i = 0; i < m; ++i) {
            const double weight = prepared.count_weight(replicate, i);
            prepared.bootstrap_mars_mean1[static_cast<std::size_t>(replicate) * terms + term] +=
              weight * prepared.mars_background_factor1[term * m + i];
            prepared.bootstrap_mars_mean2[static_cast<std::size_t>(replicate) * terms + term] +=
              weight * prepared.mars_background_factor2[term * m + i];
          }
        }
      }
    }
  }
}

void prepare_conditional_cache(PreparedModel& prepared, double bw_mult) {
  if (!std::isfinite(bw_mult) || bw_mult <= 0.0) {
    stop("`bw_mult` must be a positive finite number.");
  }
  const std::vector<double> values1 = prepared.background1;
  const std::vector<double> values2 = prepared.background2;
  prepared.conditional_axis1 = ConditionalAxis(values1, false);
  prepared.conditional_axis2 = ConditionalAxis(values2, false);
  prepared.conditional_bw_mult = bw_mult;
  prepared.conditional_weights.assign(
    static_cast<std::size_t>(prepared.n_bootstrap) + 1U,
    std::vector<double>(static_cast<std::size_t>(prepared.n_background), 0.0));
  prepared.conditional_log_weights.assign(
    static_cast<std::size_t>(prepared.n_bootstrap) + 1U,
    std::vector<double>(static_cast<std::size_t>(prepared.n_background), -INFINITY));
  prepared.conditional_weights[0] = prepared.point_weights;
  for (int index = 0; index < prepared.n_background; ++index) {
    const double w = prepared.point_weights[static_cast<std::size_t>(index)];
    prepared.conditional_log_weights[0][static_cast<std::size_t>(index)] =
      (w > 0.0) ? std::log(w) : -INFINITY;
  }
  prepared.conditional_bandwidth1.assign(
    static_cast<std::size_t>(prepared.n_bootstrap) + 1U, 0.0);
  prepared.conditional_bandwidth2.assign(
    static_cast<std::size_t>(prepared.n_bootstrap) + 1U, 0.0);
  prepared.conditional_bandwidth1[0] = prepared.conditional_axis1.bandwidth(
    prepared.point_weights, bw_mult, false,
    static_cast<std::size_t>(prepared.n_background));
  prepared.conditional_bandwidth2[0] = prepared.conditional_axis2.bandwidth(
    prepared.point_weights, bw_mult, false,
    static_cast<std::size_t>(prepared.n_background));

  std::vector<double> replicate_weights(static_cast<std::size_t>(prepared.n_background));
  for (int replicate = 0; replicate < prepared.n_bootstrap; ++replicate) {
    auto& log_w = prepared.conditional_log_weights[static_cast<std::size_t>(replicate) + 1U];
    for (int index = 0; index < prepared.n_background; ++index) {
      const double w = prepared.count_weight(replicate, index);
      replicate_weights[static_cast<std::size_t>(index)] = w;
      log_w[static_cast<std::size_t>(index)] = (w > 0.0) ? std::log(w) : -INFINITY;
    }
    prepared.conditional_weights[static_cast<std::size_t>(replicate) + 1U] =
      replicate_weights;
    const std::size_t eff_n = static_cast<std::size_t>(
      std::max<long long>(1LL, std::llround(prepared.count_totals[static_cast<std::size_t>(replicate)])));
    prepared.conditional_bandwidth1[static_cast<std::size_t>(replicate) + 1U] =
      prepared.conditional_axis1.bandwidth(
        replicate_weights, bw_mult, true, eff_n);
    prepared.conditional_bandwidth2[static_cast<std::size_t>(replicate) + 1U] =
      prepared.conditional_axis2.bandwidth(
        replicate_weights, bw_mult, true, eff_n);
  }
  prepared.conditional_enabled = true;
}

struct ConditionalAxisCache {
  ConditionalAxis axis;
  int n_background = 0;
  int n_bootstrap = 0;
  std::vector<double> point_weights;
  std::vector<std::vector<double>> weights;
  std::vector<std::vector<double>> log_weights;
  std::vector<int> counts;
  std::vector<double> count_totals;
  std::vector<double> bandwidths;

  double count_weight(int replicate, int index) const {
    return counts[static_cast<std::size_t>(replicate) *
      static_cast<std::size_t>(n_background) + static_cast<std::size_t>(index)] /
      count_totals[static_cast<std::size_t>(replicate)];
  }
};

} // namespace fesm_shapley_internal

// [[Rcpp::export(rng = false)]]
NumericMatrix fesm_background_counts_cpp(NumericVector weights,
                                         int replicates,
                                         int seed) {
  if (replicates < 0 || replicates == 1) {
    stop("`replicates` must be zero or at least two.");
  }
  if (seed < 0) stop("`seed` must be a non-negative integer.");
  if (weights.size() == 0) stop("Bootstrap background must be non-empty.");
  if (weights.size() > static_cast<R_xlen_t>(std::numeric_limits<int>::max())) {
    stop("Bootstrap background is too large for an R matrix.");
  }

  std::vector<double> probabilities(weights.size());
  double maximum = 0.0;
  for (R_xlen_t i = 0; i < weights.size(); ++i) {
    const double value = weights[i];
    if (!std::isfinite(value) || value < 0.0) {
      stop("Bootstrap weights must be finite and non-negative.");
    }
    if (value > maximum) maximum = value;
  }
  if (!(maximum > 0.0)) stop("Bootstrap weights must have a positive total.");
  long double scaled_total = 0.0L;
  for (R_xlen_t i = 0; i < weights.size(); ++i) {
    const long double scaled = static_cast<long double>(weights[i]) /
      static_cast<long double>(maximum);
    probabilities[i] = static_cast<double>(scaled);
    scaled_total += scaled;
  }
  if (!(scaled_total > 0.0L)) stop("Bootstrap weights have an invalid total.");
  long double sum_sq = 0.0L;
  for (R_xlen_t i = 0; i < weights.size(); ++i) {
    const long double p_i = static_cast<long double>(probabilities[i]) / scaled_total;
    probabilities[i] = static_cast<double>(p_i);
    sum_sq += p_i * p_i;
  }
  // Draw Kish effective sample size n_eff = (sum w)^2 / sum(w^2) per replicate
  // (equalling n_bg under uniform weights) matching bivrfexact 1.0.1!
  const double sum_sq_d = static_cast<double>(sum_sq);
  const double n_eff = (sum_sq_d > 0.0) ? (1.0 / sum_sq_d) : static_cast<double>(weights.size());
  const R_xlen_t n_draws = std::max<R_xlen_t>(
    1,
    std::min<R_xlen_t>(weights.size(), static_cast<R_xlen_t>(std::llround(n_eff)))
  );
  std::partial_sum(probabilities.begin(), probabilities.end(), probabilities.begin());
  probabilities.back() = 1.0;

  NumericMatrix counts(static_cast<int>(weights.size()), replicates);
  for (int replicate = 0; replicate < replicates; ++replicate) {
    fesm_shapley_internal::Xoshiro256 stream(
      static_cast<std::uint64_t>(seed) ^
      (UINT64_C(0x9e3779b97f4a7c15) * static_cast<std::uint64_t>(replicate + 1)));
    for (R_xlen_t draw = 0; draw < n_draws; ++draw) {
      const auto position = std::upper_bound(probabilities.begin(), probabilities.end(), stream.uniform());
      const std::size_t index = std::min(
        static_cast<std::size_t>(position - probabilities.begin()), probabilities.size() - 1);
      counts(static_cast<int>(index), replicate) += 1.0;
    }
  }
  return counts;
}

// [[Rcpp::export(rng = false)]]
SEXP fesm_prepare_shapley_cpp(std::string algorithm,
                              List compiled,
                              NumericMatrix background,
                              NumericVector weights,
                              NumericMatrix counts,
                              bool link_scale) {
  if (background.ncol() != 2 || background.nrow() < 1) {
    stop("`background` must be a non-empty matrix with two columns.");
  }
  if (background.nrow() > std::numeric_limits<int>::max()) {
    stop("`background` exceeds the supported row limit.");
  }
  if (weights.size() != background.nrow()) {
    stop("`weights` must have one value per background row.");
  }
  if (counts.ncol() > 0 && counts.nrow() != background.nrow()) {
    stop("`counts` must have one row per background row.");
  }
  if (counts.ncol() == 0 && counts.nrow() != 0 && counts.nrow() != background.nrow()) {
    stop("Zero-bootstrap `counts` must have zero or background-row count.");
  }

  std::unique_ptr<fesm_shapley_internal::PreparedModel> prepared(
    new fesm_shapley_internal::PreparedModel());
  prepared->link_scale = link_scale;
  prepared->n_background = background.nrow();
  prepared->n_bootstrap = counts.ncol();
  prepared->model = fesm_shapley_internal::parse_model(algorithm, compiled, link_scale);

  prepared->background1.resize(prepared->n_background);
  prepared->background2.resize(prepared->n_background);
  prepared->point_weights.resize(prepared->n_background);
  double weight_total = 0.0;
  for (int i = 0; i < prepared->n_background; ++i) {
    const double first = background(i, 0);
    const double second = background(i, 1);
    const double weight = weights[i];
    if (!std::isfinite(first) || !std::isfinite(second)) {
      stop("`background` values must be finite.");
    }
    if (!std::isfinite(weight) || weight < 0.0) {
      stop("`weights` must be finite and non-negative.");
    }
    prepared->background1[i] = first;
    prepared->background2[i] = second;
    prepared->point_weights[i] = weight;
    weight_total += weight;
    if (!std::isfinite(weight_total)) stop("`weights` have an invalid total.");
  }
  if (!(weight_total > 0.0)) stop("`weights` must have a positive total.");
  for (double& weight : prepared->point_weights) weight /= weight_total;

  if (prepared->n_bootstrap > 0) {
    const std::size_t count_size = fesm_shapley_internal::checked_product(
      static_cast<std::size_t>(prepared->n_background),
      static_cast<std::size_t>(prepared->n_bootstrap), "bootstrap");
    prepared->counts.assign(count_size, 0);
    prepared->count_totals.assign(prepared->n_bootstrap, 0.0);
    for (int replicate = 0; replicate < prepared->n_bootstrap; ++replicate) {
      for (int i = 0; i < prepared->n_background; ++i) {
        const double count = counts(i, replicate);
        if (!std::isfinite(count) || count < 0.0 || count != std::floor(count) ||
            count > static_cast<double>(std::numeric_limits<int>::max())) {
          stop("Bootstrap counts must be non-negative finite integers.");
        }
        prepared->counts[static_cast<std::size_t>(replicate) * prepared->n_background + i] = static_cast<int>(count);
        prepared->count_totals[replicate] += count;
      }
      if (!(prepared->count_totals[replicate] > 0.0) ||
          !std::isfinite(prepared->count_totals[replicate])) {
        stop("Each bootstrap count column must have a positive finite total.");
      }
    }
  }

  fesm_shapley_internal::prepare_background_cache(*prepared);
  Rcpp::XPtr<fesm_shapley_internal::PreparedModel> pointer(prepared.release(), true,
    Rf_install("fastesm_shapley_prepared_v1"));
  return pointer;
}

// [[Rcpp::export(rng = false)]]
void fesm_enable_conditional_cpp(SEXP pointer, double bw_mult) {
  if (TYPEOF(pointer) != EXTPTRSXP || R_ExternalPtrAddr(pointer) == nullptr ||
      R_ExternalPtrTag(pointer) != Rf_install("fastesm_shapley_prepared_v1")) {
    stop("`pointer` is not a valid prepared fastesm Shapley model.");
  }
  auto* prepared = static_cast<fesm_shapley_internal::PreparedModel*>(
    R_ExternalPtrAddr(pointer));
  fesm_shapley_internal::prepare_conditional_cache(*prepared, bw_mult);
}

// [[Rcpp::export(rng = false)]]
List fesm_query_shapley_cpp(SEXP pointer,
                            NumericMatrix query,
                            bool return_interactions,
                            int n_threads) {
  if (n_threads < 1) stop("`n_threads` must be positive.");
  if (query.ncol() != 2) stop("`query` must have two columns.");
  if (TYPEOF(pointer) != EXTPTRSXP || R_ExternalPtrAddr(pointer) == nullptr ||
      R_ExternalPtrTag(pointer) != Rf_install("fastesm_shapley_prepared_v1")) {
    stop("`pointer` is not a valid prepared fastesm Shapley model.");
  }

  Rcpp::XPtr<fesm_shapley_internal::PreparedModel> prepared(pointer);
  const fesm_shapley_internal::PreparedModel* prep = prepared.get();
  if (prep == nullptr) {
    stop("`pointer` is not a valid prepared fastesm Shapley model.");
  }
  const int n_query = query.nrow();
  NumericVector predictions(n_query);
  NumericMatrix shapley(n_query, 2);
  NumericVector interactions = return_interactions ? NumericVector(n_query) : NumericVector(0);
  NumericVector bootstrap;
  if (prep->n_bootstrap > 0) {
    const long double bootstrap_size = static_cast<long double>(n_query) * 2.0L *
      static_cast<long double>(prep->n_bootstrap);
    if (bootstrap_size > static_cast<long double>(R_XLEN_T_MAX)) {
      stop("Bootstrap Shapley output exceeds the supported R vector size.");
    }
    bootstrap = NumericVector(static_cast<R_xlen_t>(bootstrap_size));
    bootstrap.attr("dim") = IntegerVector::create(
      n_query, 2, prep->n_bootstrap);
  }

  const double* query_first = query.nrow() > 0 ? REAL(query) : nullptr;
  const double* query_second = query.nrow() > 0 ? REAL(query) + n_query : nullptr;
  double* prediction_ptr = n_query > 0 ? REAL(predictions) : nullptr;
  double* shapley_ptr = n_query > 0 ? REAL(shapley) : nullptr;
  double* interaction_ptr = return_interactions && n_query > 0 ? REAL(interactions) : nullptr;
  double* bootstrap_ptr = prep->n_bootstrap > 0 ? REAL(bootstrap) : nullptr;
  const int thread_count = fesm_shapley_internal::effective_threads(
    n_threads, static_cast<std::size_t>(n_query));
  std::vector<std::vector<double>> mixed_first_pool(
    static_cast<std::size_t>(thread_count),
    std::vector<double>(prep->n_bootstrap > 0 ? static_cast<std::size_t>(prep->n_background) : 0U));
  std::vector<std::vector<double>> mixed_second_pool(
    static_cast<std::size_t>(thread_count),
    std::vector<double>(prep->n_bootstrap > 0 ? static_cast<std::size_t>(prep->n_background) : 0U));
  const bool svm = prep->model.kind == fesm_shapley_internal::ModelKind::svm;
  std::vector<std::vector<double>> svm_query_pool(
    static_cast<std::size_t>(thread_count),
    std::vector<double>(svm ? prep->model.svm.support_count : 0U));

#ifdef _OPENMP
#pragma omp parallel num_threads(thread_count) if(thread_count > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double>& mixed_first = mixed_first_pool[static_cast<std::size_t>(tid)];
    std::vector<double>& mixed_second = mixed_second_pool[static_cast<std::size_t>(tid)];
    double* svm_query = svm_query_pool[static_cast<std::size_t>(tid)].data();

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n_query; ++i) {
    const double x1 = query_first[i];
    const double x2 = query_second[i];
    const std::size_t shapley_first = static_cast<std::size_t>(i);
    const std::size_t shapley_second = static_cast<std::size_t>(n_query) + i;
    if (!std::isfinite(x1) || !std::isfinite(x2)) {
      prediction_ptr[i] = NA_REAL;
      shapley_ptr[shapley_first] = NA_REAL;
      shapley_ptr[shapley_second] = NA_REAL;
      if (return_interactions) interaction_ptr[i] = NA_REAL;
      for (int replicate = 0; replicate < prep->n_bootstrap; ++replicate) {
        const std::size_t base = static_cast<std::size_t>(replicate) *
          static_cast<std::size_t>(n_query) * 2;
        bootstrap_ptr[base + i] = NA_REAL;
        bootstrap_ptr[base + static_cast<std::size_t>(n_query) + i] = NA_REAL;
      }
      continue;
    }

    const double prediction = prep->model.selected(x1, x2, prep->link_scale);
    const double first_marginal = prep->point_mixed(
      x1, true, svm_query, prep->n_bootstrap > 0 ? mixed_first.data() : nullptr);
    const double second_marginal = prep->point_mixed(
      x2, false, svm_query, prep->n_bootstrap > 0 ? mixed_second.data() : nullptr);
    if (!std::isfinite(prediction) || !std::isfinite(first_marginal) ||
        !std::isfinite(second_marginal)) {
      prediction_ptr[i] = NA_REAL;
      shapley_ptr[shapley_first] = NA_REAL;
      shapley_ptr[shapley_second] = NA_REAL;
      if (return_interactions) interaction_ptr[i] = NA_REAL;
      for (int replicate = 0; replicate < prep->n_bootstrap; ++replicate) {
        const std::size_t base = static_cast<std::size_t>(replicate) *
          static_cast<std::size_t>(n_query) * 2;
        bootstrap_ptr[base + i] = NA_REAL;
        bootstrap_ptr[base + static_cast<std::size_t>(n_query) + i] = NA_REAL;
      }
      continue;
    }

    prediction_ptr[i] = prediction;
    shapley_ptr[shapley_first] = 0.5 *
      ((first_marginal - prep->baseline) + (prediction - second_marginal));
    shapley_ptr[shapley_second] = 0.5 *
      ((second_marginal - prep->baseline) + (prediction - first_marginal));
    if (return_interactions) {
      interaction_ptr[i] = prep->link_scale && prep->additive_link ? 0.0 :
        prediction - first_marginal - second_marginal + prep->baseline;
    }

    if (prep->n_bootstrap > 0) {
      // Skip dead 2*M mixed evaluations ONLY on analytical link-scale cases (GLM/GAM/MARS, A14)
      const bool analytical_link_boot = prep->link_scale && (
        prep->model.kind == fesm_shapley_internal::ModelKind::glm ||
        prep->model.kind == fesm_shapley_internal::ModelKind::gam ||
        prep->model.kind == fesm_shapley_internal::ModelKind::mars);
      if (!analytical_link_boot && !svm) {
        for (int background_index = 0; background_index < prep->n_background; ++background_index) {
          mixed_first[background_index] = prep->model.selected(
            x1, prep->background2[background_index], prep->link_scale);
          mixed_second[background_index] = prep->model.selected(
            prep->background1[background_index], x2, prep->link_scale);
        }
      }
      for (int replicate = 0; replicate < prep->n_bootstrap; ++replicate) {
        const double first_bootstrap = prep->bootstrap_mixed_value(
          replicate, x1, true, mixed_first);
        const double second_bootstrap = prep->bootstrap_mixed_value(
          replicate, x2, false, mixed_second);
        const std::size_t base = static_cast<std::size_t>(replicate) *
          static_cast<std::size_t>(n_query) * 2;
        if (!std::isfinite(first_bootstrap) || !std::isfinite(second_bootstrap) ||
            !std::isfinite(prep->bootstrap_baseline[replicate])) {
          bootstrap_ptr[base + i] = NA_REAL;
          bootstrap_ptr[base + static_cast<std::size_t>(n_query) + i] = NA_REAL;
        } else {
          bootstrap_ptr[base + i] = 0.5 *
            ((first_bootstrap - prep->bootstrap_baseline[replicate]) +
             (prediction - second_bootstrap));
          bootstrap_ptr[base + static_cast<std::size_t>(n_query) + i] = 0.5 *
            ((second_bootstrap - prep->bootstrap_baseline[replicate]) +
             (prediction - first_bootstrap));
        }
      }
    }
  }
  } // end parallel query block

  // Allocate the final length before assigning optional interactions and replicates.
  List result(3 + return_interactions + (prep->n_bootstrap > 0));
  CharacterVector fields(result.size());
  result[0] = prep->baseline;
  fields[0] = "baseline";
  result[1] = predictions;
  fields[1] = "pred";
  result[2] = shapley;
  fields[2] = "shapley";
  if (return_interactions) {
    result[3] = interactions;
    fields[3] = "interactions";
  }
  if (prep->n_bootstrap > 0) {
    result[3 + return_interactions] = bootstrap;
    fields[3 + return_interactions] = "bootstrap_shapley";
  }
  result.names() = fields;
  return result;
}

// [[Rcpp::export(rng = false)]]
List fesm_query_conditional_cpp(SEXP pointer,
                                NumericMatrix query,
                                bool return_interactions,
                                int k_min,
                                int k_nn,
                                bool knn,
                                int n_threads) {
  if (n_threads < 1) stop("`n_threads` must be positive.");
  if (query.ncol() != 2) stop("`query` must have two columns.");
  if (k_min < 1 || k_nn < 1) {
    stop("`k_min` and `k_nn` must be positive.");
  }
  if (TYPEOF(pointer) != EXTPTRSXP || R_ExternalPtrAddr(pointer) == nullptr ||
      R_ExternalPtrTag(pointer) != Rf_install("fastesm_shapley_prepared_v1")) {
    stop("`pointer` is not a valid prepared fastesm Shapley model.");
  }
  auto* prepared = static_cast<fesm_shapley_internal::PreparedModel*>(
    R_ExternalPtrAddr(pointer));
  if (prepared->n_background < 1 || prepared->n_bootstrap < 0 ||
      prepared->background1.size() != static_cast<std::size_t>(prepared->n_background) ||
      prepared->background2.size() != static_cast<std::size_t>(prepared->n_background) ||
      prepared->point_weights.size() != static_cast<std::size_t>(prepared->n_background) ||
      !prepared->conditional_enabled ||
      prepared->conditional_weights.size() !=
        static_cast<std::size_t>(prepared->n_bootstrap) + 1U ||
      prepared->conditional_bandwidth1.size() !=
        static_cast<std::size_t>(prepared->n_bootstrap) + 1U ||
      prepared->conditional_bandwidth2.size() !=
        static_cast<std::size_t>(prepared->n_bootstrap) + 1U) {
    stop("Conditional Shapley cache has not been enabled for this pointer.");
  }
  const std::size_t expected_background = static_cast<std::size_t>(prepared->n_background);
  for (const auto& weights : prepared->conditional_weights) {
    if (weights.size() != expected_background) {
      stop("Conditional Shapley cache is malformed.");
    }
  }
  const std::size_t expected_counts = fesm_shapley_internal::checked_product(
    expected_background, static_cast<std::size_t>(prepared->n_bootstrap),
    "conditional bootstrap");
  if (prepared->conditional_axis1.values.size() != expected_background ||
      prepared->conditional_axis2.values.size() != expected_background ||
      prepared->counts.size() != expected_counts ||
      prepared->count_totals.size() != static_cast<std::size_t>(prepared->n_bootstrap)) {
    stop("Conditional Shapley cache is malformed.");
  }

  const int n_query = query.nrow();
  NumericVector predictions(n_query);
  NumericMatrix shapley(n_query, 2);
  NumericMatrix ess(n_query, 2);
  NumericMatrix bw_ratio(n_query, 2);
  NumericMatrix log_dens(n_query, 2);
  NumericVector interactions = return_interactions ? NumericVector(n_query) : NumericVector(0);
  NumericVector bootstrap;
  if (prepared->n_bootstrap > 0) {
    const long double bootstrap_size = static_cast<long double>(n_query) * 2.0L *
      static_cast<long double>(prepared->n_bootstrap);
    if (bootstrap_size > static_cast<long double>(R_XLEN_T_MAX)) {
      stop("Bootstrap Shapley output exceeds the supported R vector size.");
    }
    bootstrap = NumericVector(static_cast<R_xlen_t>(bootstrap_size));
    bootstrap.attr("dim") = IntegerVector::create(
      n_query, 2, prepared->n_bootstrap);
  }

  const double* query_first = n_query > 0 ? REAL(query) : nullptr;
  const double* query_second = n_query > 0 ? REAL(query) + n_query : nullptr;
  double* prediction_ptr = n_query > 0 ? REAL(predictions) : nullptr;
  double* shapley_ptr = n_query > 0 ? REAL(shapley) : nullptr;
  double* ess_ptr = n_query > 0 ? REAL(ess) : nullptr;
  double* bw_ratio_ptr = n_query > 0 ? REAL(bw_ratio) : nullptr;
  double* log_dens_ptr = n_query > 0 ? REAL(log_dens) : nullptr;
  double* interaction_ptr = return_interactions && n_query > 0 ?
    REAL(interactions) : nullptr;
  double* bootstrap_ptr = prepared->n_bootstrap > 0 ? REAL(bootstrap) : nullptr;
  const int thread_count = fesm_shapley_internal::effective_threads(
    n_threads, static_cast<std::size_t>(n_query));
  std::vector<std::vector<double>> mixed_first_buffers;
  std::vector<std::vector<double>> mixed_second_buffers;
  mixed_first_buffers.resize(static_cast<std::size_t>(thread_count));
  mixed_second_buffers.resize(static_cast<std::size_t>(thread_count));
  for (int thread = 0; thread < thread_count; ++thread) {
    mixed_first_buffers[static_cast<std::size_t>(thread)].resize(
      static_cast<std::size_t>(prepared->n_background));
    mixed_second_buffers[static_cast<std::size_t>(thread)].resize(
      static_cast<std::size_t>(prepared->n_background));
  }
  const bool svm = prepared->model.kind == fesm_shapley_internal::ModelKind::svm;
  std::vector<std::vector<double>> svm_query_pool(
    static_cast<std::size_t>(thread_count),
    std::vector<double>(svm ? prepared->model.svm.support_count : 0U));
  std::exception_ptr error = nullptr;

#ifdef _OPENMP
#pragma omp parallel num_threads(thread_count) if(thread_count > 1)
#endif
  {
    // These vectors are bounded by one background and are reused for every
    // bootstrap draw of the current query.  No query-by-background-by-draw
    // cache is retained.
#ifdef _OPENMP
    const int worker = omp_get_thread_num();
#else
    const int worker = 0;
#endif
    std::vector<double>& mixed_first = mixed_first_buffers[static_cast<std::size_t>(worker)];
    std::vector<double>& mixed_second = mixed_second_buffers[static_cast<std::size_t>(worker)];
    double* svm_query = svm_query_pool[static_cast<std::size_t>(worker)].data();
    std::vector<std::pair<std::size_t, double>> first_weights;
    std::vector<std::pair<std::size_t, double>> second_weights;
    std::vector<std::pair<std::size_t, int>> nearest_scratch;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n_query; ++i) {
      try {
        const double x1 = query_first[i];
        const double x2 = query_second[i];
        const std::size_t first_offset = static_cast<std::size_t>(i);
        const std::size_t second_offset = static_cast<std::size_t>(n_query) +
          static_cast<std::size_t>(i);
        const auto mark_na = [&]() {
          prediction_ptr[i] = NA_REAL;
          shapley_ptr[first_offset] = NA_REAL;
          shapley_ptr[second_offset] = NA_REAL;
          ess_ptr[first_offset] = NA_REAL;
          ess_ptr[second_offset] = NA_REAL;
          bw_ratio_ptr[first_offset] = NA_REAL;
          bw_ratio_ptr[second_offset] = NA_REAL;
          log_dens_ptr[first_offset] = NA_REAL;
          log_dens_ptr[second_offset] = NA_REAL;
          if (return_interactions) interaction_ptr[i] = NA_REAL;
          for (int replicate = 0; replicate < prepared->n_bootstrap; ++replicate) {
            const std::size_t base = static_cast<std::size_t>(replicate) *
              static_cast<std::size_t>(n_query) * 2U;
            bootstrap_ptr[base + static_cast<std::size_t>(i)] = NA_REAL;
            bootstrap_ptr[base + static_cast<std::size_t>(n_query) +
              static_cast<std::size_t>(i)] = NA_REAL;
          }
        };

        if (!std::isfinite(x1) || !std::isfinite(x2)) {
          mark_na();
          continue;
        }

        const double prediction = prepared->model.selected(
          x1, x2, prepared->link_scale);
        if (!std::isfinite(prediction)) {
          mark_na();
          continue;
        }
        if (svm) {
          prepared->svm_mixed_point(x1, true, svm_query, mixed_first.data());
          prepared->svm_mixed_point(x2, false, svm_query, mixed_second.data());
        }
        for (int background_index = 0;
             background_index < prepared->n_background; ++background_index) {
          if (!svm) {
            mixed_first[static_cast<std::size_t>(background_index)] =
              prepared->conditional_mixed_value(x1, true, background_index);
            mixed_second[static_cast<std::size_t>(background_index)] =
              prepared->conditional_mixed_value(x2, false, background_index);
          }
          if (!std::isfinite(mixed_first[static_cast<std::size_t>(background_index)]) ||
              !std::isfinite(mixed_second[static_cast<std::size_t>(background_index)])) {
            mark_na();
            goto conditional_query_done;
          }
        }

        for (int replicate = 0; replicate <= prepared->n_bootstrap; ++replicate) {
          const std::vector<double>* weights = &prepared->conditional_weights[
            static_cast<std::size_t>(replicate)];
          const std::vector<double>* log_weights = &prepared->conditional_log_weights[
            static_cast<std::size_t>(replicate)];
          const int* counts = nullptr;
          if (replicate > 0) {
            counts = prepared->counts.data() +
              static_cast<std::size_t>(replicate - 1) *
              static_cast<std::size_t>(prepared->n_background);
          }

          const double bandwidth1 = prepared->conditional_bandwidth1[
            static_cast<std::size_t>(replicate)];
          const double bandwidth2 = prepared->conditional_bandwidth2[
            static_cast<std::size_t>(replicate)];
          fesm_shapley_internal::KernelDiagnostics diag1, diag2;
          const double ess1 = prepared->conditional_axis1.kernel(
            x1, *weights, counts, bandwidth1, k_min, k_nn, knn, first_weights,
            replicate == 0 ? &diag1 : nullptr, log_weights, &nearest_scratch);
          const double ess2 = prepared->conditional_axis2.kernel(
            x2, *weights, counts, bandwidth2, k_min, k_nn, knn, second_weights,
            replicate == 0 ? &diag2 : nullptr, log_weights, &nearest_scratch);
          double first_marginal = 0.0;
          double second_marginal = 0.0;
          for (const auto& entry : first_weights) {
            first_marginal += entry.second * mixed_first[entry.first];
          }
          for (const auto& entry : second_weights) {
            second_marginal += entry.second * mixed_second[entry.first];
          }
          const double baseline = replicate == 0 ? prepared->baseline :
            prepared->bootstrap_baseline[replicate - 1];
          const double phi1 = 0.5 *
            ((first_marginal - baseline) + (prediction - second_marginal));
          const double phi2 = 0.5 *
            ((second_marginal - baseline) + (prediction - first_marginal));
          if (!std::isfinite(first_marginal) || !std::isfinite(second_marginal) ||
              !std::isfinite(baseline) || !std::isfinite(phi1) ||
              !std::isfinite(phi2)) {
            mark_na();
            goto conditional_query_done;
          }

          if (replicate == 0) {
            prediction_ptr[i] = prediction;
            shapley_ptr[first_offset] = phi1;
            shapley_ptr[second_offset] = phi2;
            ess_ptr[first_offset] = ess1;
            ess_ptr[second_offset] = ess2;
            bw_ratio_ptr[first_offset] = diag1.bandwidth_ratio;
            bw_ratio_ptr[second_offset] = diag2.bandwidth_ratio;
            log_dens_ptr[first_offset] = diag1.log_density;
            log_dens_ptr[second_offset] = diag2.log_density;
            if (return_interactions) {
              interaction_ptr[i] = prediction - first_marginal - second_marginal + baseline;
            }
          } else {
            const std::size_t base = static_cast<std::size_t>(replicate - 1) *
              static_cast<std::size_t>(n_query) * 2U;
            bootstrap_ptr[base + static_cast<std::size_t>(i)] = phi1;
            bootstrap_ptr[base + static_cast<std::size_t>(n_query) +
              static_cast<std::size_t>(i)] = phi2;
          }
        }

conditional_query_done:
        ;
      } catch (...) {
#ifdef _OPENMP
#pragma omp critical(fesm_conditional_query_error)
#endif
        {
          if (!error) error = std::current_exception();
        }
      }
    }
  }
  if (error) std::rethrow_exception(error);

  // Keep the conditional diagnostics ahead of the optional fields.
  List result(6 + return_interactions + (prepared->n_bootstrap > 0));
  CharacterVector fields(result.size());
  result[0] = prepared->baseline;
  fields[0] = "baseline";
  result[1] = predictions;
  fields[1] = "pred";
  result[2] = shapley;
  fields[2] = "shapley";
  result[3] = ess;
  fields[3] = "ess";
  result[4] = bw_ratio;
  fields[4] = "cond_bandwidth_ratio";
  result[5] = log_dens;
  fields[5] = "cond_log_density";
  if (return_interactions) {
    result[6] = interactions;
    fields[6] = "interactions";
  }
  if (prepared->n_bootstrap > 0) {
    result[6 + return_interactions] = bootstrap;
    fields[6 + return_interactions] = "bootstrap_shapley";
  }
  result.names() = fields;
  return result;
}

// [[Rcpp::export(rng = false)]]
SEXP fesm_prepare_conditional_axis_cpp(NumericVector values,
                                       bool categorical,
                                       NumericVector weights,
                                       NumericMatrix counts,
                                       double bw_mult) {
  if (values.size() < 1) stop("Conditional axis values must be non-empty.");
  if (values.size() > static_cast<R_xlen_t>(std::numeric_limits<int>::max())) {
    stop("Conditional axis is too large for an R matrix.");
  }
  if (weights.size() != values.size()) {
    stop("Conditional axis weights must match the values length.");
  }
  if (counts.nrow() != values.size()) {
    stop("Conditional axis counts must have one row per value.");
  }
  if (counts.ncol() >= std::numeric_limits<int>::max()) {
    stop("Conditional axis bootstrap count matrix is too large.");
  }
  if (!std::isfinite(bw_mult) || bw_mult <= 0.0) {
    stop("`bw_mult` must be a positive finite number.");
  }

  std::unique_ptr<fesm_shapley_internal::ConditionalAxisCache> cache(
    new fesm_shapley_internal::ConditionalAxisCache());
  cache->n_background = static_cast<int>(values.size());
  cache->n_bootstrap = counts.ncol();
  std::vector<double> axis_values(values.begin(), values.end());
  for (double value : axis_values) {
    if (!std::isfinite(value)) stop("Conditional axis values must be finite.");
  }
  cache->axis = fesm_shapley_internal::ConditionalAxis(axis_values, categorical);
  std::vector<double> raw_weights(weights.begin(), weights.end());
  fesm_shapley_internal::normalize_max_scaled_weights(
    raw_weights, "weights", cache->point_weights);
  cache->weights.assign(static_cast<std::size_t>(cache->n_bootstrap) + 1U,
    std::vector<double>(static_cast<std::size_t>(cache->n_background), 0.0));
  cache->log_weights.assign(static_cast<std::size_t>(cache->n_bootstrap) + 1U,
    std::vector<double>(static_cast<std::size_t>(cache->n_background), -INFINITY));
  cache->weights[0] = cache->point_weights;
  for (int index = 0; index < cache->n_background; ++index) {
    const double w = cache->point_weights[static_cast<std::size_t>(index)];
    cache->log_weights[0][static_cast<std::size_t>(index)] = (w > 0.0) ? std::log(w) : -INFINITY;
  }

  const std::size_t count_size = fesm_shapley_internal::checked_product(
    static_cast<std::size_t>(cache->n_background),
    static_cast<std::size_t>(cache->n_bootstrap), "conditional axis");
  cache->counts.assign(count_size, 0);
  cache->count_totals.assign(static_cast<std::size_t>(cache->n_bootstrap), 0.0);
  for (int replicate = 0; replicate < cache->n_bootstrap; ++replicate) {
    for (int index = 0; index < cache->n_background; ++index) {
      const double count = counts(index, replicate);
      if (!std::isfinite(count) || count < 0.0 || count != std::floor(count) ||
          count > static_cast<double>(std::numeric_limits<int>::max())) {
        stop("Conditional axis counts must be non-negative finite integers.");
      }
      cache->counts[static_cast<std::size_t>(replicate) *
        static_cast<std::size_t>(cache->n_background) + static_cast<std::size_t>(index)] = static_cast<int>(count);
      cache->count_totals[static_cast<std::size_t>(replicate)] += count;
    }
    if (!(cache->count_totals[static_cast<std::size_t>(replicate)] > 0.0) ||
        !std::isfinite(cache->count_totals[static_cast<std::size_t>(replicate)])) {
      stop("Each conditional axis count column must have a positive finite total.");
    }
  }

  cache->bandwidths.assign(static_cast<std::size_t>(cache->n_bootstrap) + 1U, 0.0);
  cache->bandwidths[0] = cache->axis.bandwidth(cache->point_weights, bw_mult, false,
    static_cast<std::size_t>(cache->n_background));
  std::vector<double> replicate_weights(static_cast<std::size_t>(cache->n_background));
  for (int replicate = 0; replicate < cache->n_bootstrap; ++replicate) {
    auto& log_w = cache->log_weights[static_cast<std::size_t>(replicate) + 1U];
    for (int index = 0; index < cache->n_background; ++index) {
      const double w = cache->count_weight(replicate, index);
      replicate_weights[static_cast<std::size_t>(index)] = w;
      log_w[static_cast<std::size_t>(index)] = (w > 0.0) ? std::log(w) : -INFINITY;
    }
    cache->weights[static_cast<std::size_t>(replicate) + 1U] = replicate_weights;
    const std::size_t eff_n = static_cast<std::size_t>(
      std::max<long long>(1LL, std::llround(cache->count_totals[static_cast<std::size_t>(replicate)])));
    cache->bandwidths[static_cast<std::size_t>(replicate) + 1U] =
      cache->axis.bandwidth(replicate_weights, bw_mult, true, eff_n);
  }

  Rcpp::XPtr<fesm_shapley_internal::ConditionalAxisCache> pointer(
    cache.release(), true, Rf_install("fastesm_conditional_axis_v1"));
  return pointer;
}

// [[Rcpp::export(rng = false)]]
List fesm_query_conditional_axis_cpp(SEXP pointer,
                                     double query,
                                     int k_min,
                                     int k_nn,
                                     bool knn) {
  if (k_min < 1 || k_nn < 1) {
    stop("`k_min` and `k_nn` must be positive.");
  }
  if (TYPEOF(pointer) != EXTPTRSXP || R_ExternalPtrAddr(pointer) == nullptr ||
      R_ExternalPtrTag(pointer) != Rf_install("fastesm_conditional_axis_v1")) {
    stop("`pointer` is not a valid fastesm conditional axis cache.");
  }
  auto* cache = static_cast<fesm_shapley_internal::ConditionalAxisCache*>(
    R_ExternalPtrAddr(pointer));
  if (cache->n_background < 1 || cache->n_bootstrap < 0 ||
      cache->n_bootstrap >= std::numeric_limits<int>::max()) {
    stop("Conditional axis cache is malformed.");
  }
  const std::size_t expected_background = static_cast<std::size_t>(cache->n_background);
  const std::size_t expected_replicates = static_cast<std::size_t>(cache->n_bootstrap) + 1U;
  const std::size_t expected_counts = fesm_shapley_internal::checked_product(
    expected_background, static_cast<std::size_t>(cache->n_bootstrap),
    "conditional axis bootstrap");
  if (cache->axis.values.size() != expected_background ||
      cache->point_weights.size() != expected_background ||
      cache->bandwidths.size() != expected_replicates ||
      cache->weights.size() != expected_replicates ||
      cache->counts.size() != expected_counts ||
      cache->count_totals.size() != static_cast<std::size_t>(cache->n_bootstrap)) {
    stop("Conditional axis cache is malformed.");
  }
  for (const auto& weights : cache->weights) {
    if (weights.size() != expected_background) {
      stop("Conditional axis cache is malformed.");
    }
  }

  NumericMatrix output(cache->n_background, cache->n_bootstrap + 1);
  NumericVector ess(cache->n_bootstrap + 1);
  std::vector<std::pair<std::size_t, double>> selected;
  std::vector<std::pair<std::size_t, int>> nearest_scratch;
  fesm_shapley_internal::KernelDiagnostics point_diag;
  const double point_ess = cache->axis.kernel(query, cache->weights[0], nullptr,
    cache->bandwidths[0], k_min, k_nn, knn, selected, &point_diag,
    &cache->log_weights[0], &nearest_scratch);
  ess[0] = point_ess;
  for (const auto& entry : selected) {
    output(static_cast<int>(entry.first), 0) = entry.second;
  }

  for (int replicate = 0; replicate < cache->n_bootstrap; ++replicate) {
    const int* counts = cache->counts.data() + static_cast<std::size_t>(replicate) *
      static_cast<std::size_t>(cache->n_background);
    const double current_ess = cache->axis.kernel(query,
      cache->weights[static_cast<std::size_t>(replicate) + 1U], counts,
      cache->bandwidths[static_cast<std::size_t>(replicate) + 1U], k_min, k_nn,
      knn, selected, nullptr,
      &cache->log_weights[static_cast<std::size_t>(replicate) + 1U], &nearest_scratch);
    ess[replicate + 1] = current_ess;
    for (const auto& entry : selected) {
      output(static_cast<int>(entry.first), replicate + 1) = entry.second;
    }
  }

  return List::create(
    Named("weights") = output,
    Named("ess") = ess,
    Named("cond_bandwidth_ratio") = point_diag.bandwidth_ratio,
    Named("cond_log_density") = point_diag.log_density);
}

namespace fesm_ale_internal {

void check_edges(const NumericVector& edges) {
  if (edges.size() < 2) stop("ALE bin edges need at least two distinct values.");
  if (edges.size() - 1 >= static_cast<R_xlen_t>(std::numeric_limits<int>::max())) {
    stop("ALE bin edges exceed the supported integer index range.");
  }
  for (R_xlen_t index = 0; index < edges.size(); ++index) {
    if (!std::isfinite(edges[index]) ||
        (index > 0 && edges[index] <= edges[index - 1])) {
      stop("ALE bin edges must be finite and strictly increasing.");
    }
  }
}

inline int bin_raw(double value, const double* edges, R_xlen_t n_edges) {
  return static_cast<int>(std::lower_bound(edges + 1, edges + n_edges, value) -
    edges - 1);
}

int bin(double value, const NumericVector& edges) {
  return bin_raw(value, REAL(edges), edges.size());
}

std::size_t checked_cells(const NumericVector& edges1, const NumericVector& edges2) {
  const std::size_t rows = static_cast<std::size_t>(edges1.size() - 1);
  const std::size_t columns = static_cast<std::size_t>(edges2.size() - 1);
  if (rows >= static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
      columns >= static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    stop("ALE grid dimensions exceed the supported integer index range.");
  }
  if (columns != 0 && rows > std::numeric_limits<std::size_t>::max() / columns) {
    stop("ALE grid is too large; reduce n_bins.");
  }
  const std::size_t cells = rows * columns;
  if (cells > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    stop("ALE grid is too large; reduce n_bins.");
  }
  const std::size_t corner_rows = rows + 1U;
  const std::size_t corner_columns = columns + 1U;
  if (corner_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
      corner_columns > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    stop("ALE corner-grid dimensions exceed the supported integer index range.");
  }
  if (corner_columns != 0 &&
      corner_rows > std::numeric_limits<std::size_t>::max() / corner_columns) {
    stop("ALE corner grid is too large; reduce n_bins.");
  }
  const std::size_t corner_cells = corner_rows * corner_columns;
  if (corner_cells > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    stop("ALE corner grid is too large; reduce n_bins.");
  }
  return cells;
}

void validate_background(NumericVector first, NumericVector second,
                        NumericVector weights, NumericVector edges1,
                        NumericVector edges2, int order, int axis) {
  const R_xlen_t count = first.size();
  if (count < 1 || second.size() != count || weights.size() != count) {
    stop("ALE background dimensions do not match.");
  }
  if (count > static_cast<R_xlen_t>(std::numeric_limits<int>::max())) {
    stop("ALE background is too large for the supported integer indices.");
  }
  if (order != 1 && order != 2) stop("ALE order must be one or two.");
  if (axis < 0 || axis > 1) stop("Invalid ALE axis.");
  check_edges(edges1);
  check_edges(edges2);
  if (order == 2) checked_cells(edges1, edges2);
  for (R_xlen_t row = 0; row < count; ++row) {
    if (!std::isfinite(first[row]) || !std::isfinite(second[row])) {
      stop("ALE background must be complete and finite.");
    }
    if ((order == 2 || axis == 0) &&
        (first[row] < edges1[0] || first[row] > edges1[edges1.size() - 1])) {
      stop("ALE edges do not cover the background.");
    }
    if ((order == 2 || axis == 1) &&
        (second[row] < edges2[0] || second[row] > edges2[edges2.size() - 1])) {
      stop("ALE edges do not cover the background.");
    }
  }
}

List reduce(NumericVector first, NumericVector second, NumericVector weights,
           NumericVector edges1, NumericVector edges2,
           const std::vector<double>& differences, int order, int axis,
           bool reverse_axes) {
  validate_background(first, second, weights, edges1, edges2, order, axis);
  const std::size_t count = static_cast<std::size_t>(first.size());
  if (order == 1 && differences.size() != count) {
    stop("One-dimensional ALE differences must match the background rows.");
  }
  const std::size_t cells = order == 2 ? checked_cells(edges1, edges2) : 0U;
  if (order == 2 && differences.size() != cells) {
    stop("Two-dimensional ALE differences must match the bin grid.");
  }

  std::vector<double> raw_weights(weights.begin(), weights.end());
  std::vector<double> normalised;
  fesm_shapley_internal::normalize_max_scaled_weights(
    raw_weights, "background_weights", normalised);

  if (order == 1) {
    const NumericVector edges = axis == 0 ? edges1 : edges2;
    const int bins = static_cast<int>(edges.size() - 1);
    std::vector<double> local(static_cast<std::size_t>(bins), 0.0);
    std::vector<double> mass(static_cast<std::size_t>(bins), 0.0);
    std::vector<int> observations(static_cast<std::size_t>(bins), 0);
    for (std::size_t row = 0; row < count; ++row) {
      const double value = axis == 0 ? first[static_cast<R_xlen_t>(row)] :
        second[static_cast<R_xlen_t>(row)];
      const int current = bin(value, edges);
      if (current < 0 || current >= bins) stop("ALE background falls outside its bins.");
      if (normalised[row] > 0.0) {
        if (!std::isfinite(differences[row])) {
          stop("ALE differences must be finite on positive-weight support.");
        }
        local[static_cast<std::size_t>(current)] += normalised[row] * differences[row];
        mass[static_cast<std::size_t>(current)] += normalised[row];
        ++observations[static_cast<std::size_t>(current)];
      }
    }
    std::vector<double> accumulated(static_cast<std::size_t>(bins) + 1U, 0.0);
    double centre = 0.0;
    double total = 0.0;
    for (int current = 0; current < bins; ++current) {
      if (!(mass[static_cast<std::size_t>(current)] > 0.0)) {
        stop("Each one-dimensional ALE bin needs positive background mass.");
      }
      local[static_cast<std::size_t>(current)] /=
        mass[static_cast<std::size_t>(current)];
      accumulated[static_cast<std::size_t>(current) + 1U] =
        accumulated[static_cast<std::size_t>(current)] +
        local[static_cast<std::size_t>(current)];
      centre += mass[static_cast<std::size_t>(current)] *
        (accumulated[static_cast<std::size_t>(current)] +
         accumulated[static_cast<std::size_t>(current) + 1U]) / 2.0;
      total += mass[static_cast<std::size_t>(current)];
    }
    for (double& value : accumulated) value -= centre / total;
    NumericVector ale(static_cast<R_xlen_t>(accumulated.size()));
    NumericVector local_effect(static_cast<R_xlen_t>(local.size()));
    NumericVector bin_weight(static_cast<R_xlen_t>(mass.size()));
    IntegerVector bin_count(static_cast<R_xlen_t>(observations.size()));
    LogicalVector imputed(static_cast<R_xlen_t>(bins), false);
    for (std::size_t index = 0; index < accumulated.size(); ++index) ale[index] = accumulated[index];
    for (std::size_t index = 0; index < local.size(); ++index) {
      local_effect[index] = local[index];
      bin_weight[index] = mass[index];
      bin_count[index] = observations[index];
    }
    return List::create(Named("x") = edges,
      Named("ale") = ale, Named("local_effect") = local_effect,
      Named("bin_weight") = bin_weight, Named("bin_count") = bin_count,
      Named("imputed") = imputed);
  }

  const int rows = static_cast<int>(edges1.size() - 1);
  const int columns = static_cast<int>(edges2.size() - 1);
  const std::size_t stride = static_cast<std::size_t>(rows + 1);
  if (static_cast<std::size_t>(columns + 1) != 0 &&
      stride > std::numeric_limits<std::size_t>::max() /
        static_cast<std::size_t>(columns + 1)) {
    stop("ALE grid is too large; reduce n_bins.");
  }
  const std::size_t accumulated_cells = stride * static_cast<std::size_t>(columns + 1);
  std::vector<double> mass(cells, 0.0);
  std::vector<double> local(cells, NA_REAL);
  std::vector<int> observations(cells, 0);
  for (std::size_t index = 0; index < count; ++index) {
    const int row = bin(first[static_cast<R_xlen_t>(index)], edges1);
    const int column = bin(second[static_cast<R_xlen_t>(index)], edges2);
    if (row < 0 || row >= rows || column < 0 || column >= columns) {
      stop("ALE background falls outside its bins.");
    }
    const std::size_t cell = static_cast<std::size_t>(row) +
      static_cast<std::size_t>(column) * static_cast<std::size_t>(rows);
    mass[cell] += normalised[index];
    if (normalised[index] > 0.0) ++observations[cell];
  }
  std::vector<int> occupied;
  occupied.reserve(cells);
  for (std::size_t cell = 0; cell < cells; ++cell) {
    if (mass[cell] > 0.0) {
      if (!std::isfinite(differences[cell])) {
        stop("ALE differences must be finite on positive-weight support.");
      }
      local[cell] = differences[cell];
      occupied.push_back(static_cast<int>(cell));
    }
  }
  if (occupied.empty()) stop("ALE needs at least one positive-mass bin.");

  std::vector<unsigned char> imputed(cells, 0);
  std::vector<int> source(cells, 0);
  const double range1 = edges1[edges1.size() - 1] - edges1[0];
  const double range2 = edges2[edges2.size() - 1] - edges2[0];
  for (std::size_t cell = 0; cell < cells; ++cell) {
    source[cell] = static_cast<int>(cell) + 1;
    if (mass[cell] > 0.0) continue;
    imputed[cell] = 1;
    const int row = static_cast<int>(cell % static_cast<std::size_t>(rows));
    const int column = static_cast<int>(cell / static_cast<std::size_t>(rows));
    const double x = (edges1[row] + edges1[row + 1]) / 2.0;
    const double y = (edges2[column] + edges2[column + 1]) / 2.0;
    double closest = INFINITY;
    int selected = occupied.front();
    for (int candidate : occupied) {
      const int candidate_row = candidate % rows;
      const int candidate_column = candidate / rows;
      const double dx = (x - (edges1[candidate_row] + edges1[candidate_row + 1]) / 2.0) / range1;
      const double dy = (y - (edges2[candidate_column] + edges2[candidate_column + 1]) / 2.0) / range2;
      const double distance = dx * dx + dy * dy;
      const int candidate_order = reverse_axes ?
        candidate_column + candidate_row * columns : candidate;
      const int selected_row = selected % rows;
      const int selected_column = selected / rows;
      const int selected_order = reverse_axes ?
        selected_column + selected_row * columns : selected;
      if (distance < closest || (distance == closest && candidate_order < selected_order)) {
        closest = distance;
        selected = candidate;
      }
    }
    local[cell] = local[static_cast<std::size_t>(selected)];
    source[cell] = selected + 1;
  }

  std::vector<double> accumulated(accumulated_cells, 0.0);
  for (int column = 1; column <= columns; ++column) {
    double sum = 0.0;
    for (int row = 1; row <= rows; ++row) {
      sum += local[static_cast<std::size_t>(row - 1) +
        static_cast<std::size_t>(column - 1) * static_cast<std::size_t>(rows)];
      accumulated[static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column) * stride] = sum +
        accumulated[static_cast<std::size_t>(row) +
          static_cast<std::size_t>(column - 1) * stride];
    }
  }
  std::vector<double> remove_first(static_cast<std::size_t>(rows + 1), 0.0);
  std::vector<double> remove_second(static_cast<std::size_t>(columns + 1), 0.0);
  for (int row = 0; row < rows; ++row) {
    double difference = 0.0;
    double row_mass = 0.0;
    for (int column = 0; column < columns; ++column) {
      const std::size_t cell = static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column) * static_cast<std::size_t>(rows);
      const double lower = accumulated[static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column) * stride];
      const double upper = accumulated[static_cast<std::size_t>(row + 1) +
        static_cast<std::size_t>(column) * stride];
      const double lower_next = accumulated[static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column + 1) * stride];
      const double upper_next = accumulated[static_cast<std::size_t>(row + 1) +
        static_cast<std::size_t>(column + 1) * stride];
      difference += mass[cell] * ((upper - lower) + (upper_next - lower_next)) / 2.0;
      row_mass += mass[cell];
    }
    if (!(row_mass > 0.0)) stop("Each ALE axis bin needs positive background mass.");
    remove_first[static_cast<std::size_t>(row + 1)] =
      remove_first[static_cast<std::size_t>(row)] + difference / row_mass;
  }
  for (int column = 0; column < columns; ++column) {
    double difference = 0.0;
    double column_mass = 0.0;
    for (int row = 0; row < rows; ++row) {
      const std::size_t cell = static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column) * static_cast<std::size_t>(rows);
      const double lower = accumulated[static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column) * stride];
      const double lower_next = accumulated[static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column + 1) * stride];
      const double upper = accumulated[static_cast<std::size_t>(row + 1) +
        static_cast<std::size_t>(column) * stride];
      const double upper_next = accumulated[static_cast<std::size_t>(row + 1) +
        static_cast<std::size_t>(column + 1) * stride];
      difference += mass[cell] * ((lower_next - lower) + (upper_next - upper)) / 2.0;
      column_mass += mass[cell];
    }
    if (!(column_mass > 0.0)) stop("Each ALE axis bin needs positive background mass.");
    remove_second[static_cast<std::size_t>(column + 1)] =
      remove_second[static_cast<std::size_t>(column)] + difference / column_mass;
  }
  for (int column = 0; column <= columns; ++column) {
    for (int row = 0; row <= rows; ++row) {
      accumulated[static_cast<std::size_t>(row) + static_cast<std::size_t>(column) * stride] -=
        remove_first[static_cast<std::size_t>(row)] +
        remove_second[static_cast<std::size_t>(column)];
    }
  }
  double centre = 0.0;
  double total = 0.0;
  for (int column = 0; column < columns; ++column) {
    for (int row = 0; row < rows; ++row) {
      const std::size_t cell = static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column) * static_cast<std::size_t>(rows);
      centre += mass[cell] * (accumulated[static_cast<std::size_t>(row) +
          static_cast<std::size_t>(column) * stride] +
        accumulated[static_cast<std::size_t>(row + 1) +
          static_cast<std::size_t>(column) * stride] +
        accumulated[static_cast<std::size_t>(row) +
          static_cast<std::size_t>(column + 1) * stride] +
        accumulated[static_cast<std::size_t>(row + 1) +
          static_cast<std::size_t>(column + 1) * stride]) / 4.0;
      total += mass[cell];
    }
  }
  for (double& value : accumulated) value -= centre / total;

  NumericMatrix ale(rows + 1, columns + 1);
  NumericMatrix local_effect(rows, columns);
  NumericMatrix bin_weight(rows, columns);
  IntegerMatrix bin_count(rows, columns);
  LogicalMatrix imputed_matrix(rows, columns);
  IntegerMatrix source_matrix(rows, columns);
  for (int column = 0; column <= columns; ++column) {
    for (int row = 0; row <= rows; ++row) {
      ale(row, column) = accumulated[static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column) * stride];
    }
  }
  for (int column = 0; column < columns; ++column) {
    for (int row = 0; row < rows; ++row) {
      const std::size_t cell = static_cast<std::size_t>(row) +
        static_cast<std::size_t>(column) * static_cast<std::size_t>(rows);
      local_effect(row, column) = local[cell];
      bin_weight(row, column) = mass[cell];
      bin_count(row, column) = observations[cell];
      imputed_matrix(row, column) = imputed[cell] != 0;
      source_matrix(row, column) = source[cell];
    }
  }
  return List::create(Named("x") = List::create(edges1, edges2),
    Named("ale") = ale, Named("local_effect") = local_effect,
    Named("bin_weight") = bin_weight, Named("bin_count") = bin_count,
    Named("imputed") = imputed_matrix,
    Named("imputation_source") = source_matrix);
}

std::vector<double> compiled_differences(
    const fesm_shapley_internal::CompiledModel& model,
    NumericVector first, NumericVector second, NumericVector weights,
    NumericVector edges1, NumericVector edges2, int order, int axis, int n_threads,
    bool link_scale) {
  const R_xlen_t count = first.size();
  if (count < 1 || second.size() != count || weights.size() != count) {
    stop("ALE background dimensions do not match.");
  }
  if (count > static_cast<R_xlen_t>(std::numeric_limits<int>::max())) {
    stop("ALE background is too large for the supported integer indices.");
  }
  if (order != 1 && order != 2) stop("ALE order must be one or two.");
  if (axis < 0 || axis > 1) stop("Invalid ALE axis.");
  check_edges(edges1);
  check_edges(edges2);
  const std::size_t cells = order == 2 ? checked_cells(edges1, edges2) : 0U;
  for (R_xlen_t row = 0; row < count; ++row) {
    if (!std::isfinite(first[row]) || !std::isfinite(second[row])) {
      stop("ALE background must be complete and finite.");
    }
    if ((order == 2 || axis == 0) &&
        (first[row] < edges1[0] || first[row] > edges1[edges1.size() - 1])) {
      stop("ALE edges do not cover the background.");
    }
    if ((order == 2 || axis == 1) &&
        (second[row] < edges2[0] || second[row] > edges2[edges2.size() - 1])) {
      stop("ALE edges do not cover the background.");
    }
  }
  const std::vector<double> raw_weights(weights.begin(), weights.end());
  std::vector<double> normalised_weights;
  fesm_shapley_internal::normalize_max_scaled_weights(
    raw_weights, "background_weights", normalised_weights);

  const double* first_ptr = REAL(first);
  const double* second_ptr = REAL(second);
  const double* e1_ptr = REAL(edges1);
  const double* e2_ptr = REAL(edges2);
  const R_xlen_t n_e1 = edges1.size();
  const R_xlen_t n_e2 = edges2.size();

  if (order == 1) {
    const double* edges_ptr = axis == 0 ? e1_ptr : e2_ptr;
    const R_xlen_t n_edges = axis == 0 ? n_e1 : n_e2;
    std::vector<double> output(static_cast<std::size_t>(count));
    [[maybe_unused]] const int thread_count = fesm_shapley_internal::effective_threads(
      n_threads, static_cast<std::size_t>(count));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(thread_count) if(thread_count > 1)
#endif
    for (std::int64_t row = 0; row < static_cast<std::int64_t>(count); ++row) {
      const double f_val = first_ptr[row];
      const double s_val = second_ptr[row];
      const int current = bin_raw(axis == 0 ? f_val : s_val, edges_ptr, n_edges);
      const double lower = axis == 0 ? model.selected(
        edges_ptr[current], s_val, link_scale) : model.selected(
        f_val, edges_ptr[current], link_scale);
      const double upper = axis == 0 ? model.selected(
        edges_ptr[current + 1], s_val, link_scale) : model.selected(
        f_val, edges_ptr[current + 1], link_scale);
      output[static_cast<std::size_t>(row)] = upper - lower;
    }
    return output;
  }

  std::vector<double> output(cells, NA_REAL);
  const int rows = static_cast<int>(n_e1 - 1);
  std::vector<unsigned char> occupied(cells, 0);
  for (R_xlen_t row = 0; row < count; ++row) {
    const int current_row = bin_raw(first_ptr[row], e1_ptr, n_e1);
    const int current_column = bin_raw(second_ptr[row], e2_ptr, n_e2);
    if (current_row < 0 || current_row >= rows || current_column < 0 ||
        current_column >= static_cast<int>(n_e2 - 1)) {
      stop("ALE background falls outside its bins.");
    }
    if (normalised_weights[static_cast<std::size_t>(row)] > 0.0) {
      occupied[static_cast<std::size_t>(current_row) +
        static_cast<std::size_t>(current_column) * static_cast<std::size_t>(rows)] = 1;
    }
  }
  [[maybe_unused]] const int thread_count = fesm_shapley_internal::effective_threads(n_threads, cells);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(thread_count) if(thread_count > 1)
#endif
  for (std::int64_t cell = 0; cell < static_cast<std::int64_t>(cells); ++cell) {
    if (occupied[static_cast<std::size_t>(cell)] == 0) continue;
    const int row = static_cast<int>(cell % rows);
    const int column = static_cast<int>(cell / rows);
    const double upper_right = model.selected(e1_ptr[row + 1], e2_ptr[column + 1], link_scale);
    const double lower_right = model.selected(e1_ptr[row], e2_ptr[column + 1], link_scale);
    const double upper_left = model.selected(e1_ptr[row + 1], e2_ptr[column], link_scale);
    const double lower_left = model.selected(e1_ptr[row], e2_ptr[column], link_scale);
    output[static_cast<std::size_t>(cell)] =
      (upper_right - lower_right) - (upper_left - lower_left);
  }
  return output;
}

} // namespace fesm_ale_internal

// [[Rcpp::export(rng = false)]]
NumericVector fesm_predict_pair_cpp(std::string algorithm,
                                     List compiled,
                                     NumericMatrix query,
                                     bool link_scale,
                                     int n_threads) {
  if (n_threads < 1) stop("`n_threads` must be positive.");
  if (query.ncol() != 2) stop("`query` must have two columns.");
  const fesm_shapley_internal::CompiledModel model =
    fesm_shapley_internal::parse_model(algorithm, compiled, link_scale);
  const int n_query = query.nrow();
  NumericVector output(n_query);
  const double* query_first = n_query > 0 ? REAL(query) : nullptr;
  const double* query_second = n_query > 0 ? REAL(query) + n_query : nullptr;
  double* output_ptr = n_query > 0 ? REAL(output) : nullptr;
  [[maybe_unused]] const int thread_count = fesm_shapley_internal::effective_threads(
    n_threads, static_cast<std::size_t>(n_query));

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(thread_count) if(thread_count > 1)
#endif
  for (int i = 0; i < n_query; ++i) {
    const double x1 = query_first[i];
    const double x2 = query_second[i];
    output_ptr[i] = (!std::isfinite(x1) || !std::isfinite(x2)) ?
      NA_REAL : model.selected(x1, x2, link_scale);
  }
  return output;
}

// [[Rcpp::export(rng = false)]]
List fesm_ale_pair_cpp(std::string algorithm,
                       List compiled,
                       NumericVector first,
                       NumericVector second,
                       NumericVector weights,
                       NumericVector edges1,
                       NumericVector edges2,
                       int order,
                       int axis,
                       int n_threads,
                       bool reverse_axes,
                       bool link_scale) {
  if (n_threads < 1) stop("`n_threads` must be positive.");
  const fesm_shapley_internal::CompiledModel model =
    fesm_shapley_internal::parse_model(algorithm, compiled, link_scale);
  const std::vector<double> differences = fesm_ale_internal::compiled_differences(
    model, first, second, weights, edges1, edges2, order, axis, n_threads, link_scale);
  return fesm_ale_internal::reduce(first, second, weights, edges1, edges2,
    differences, order, axis, reverse_axes);
}

// [[Rcpp::export(rng = false)]]
List fesm_ale_differences_cpp(NumericVector first,
                              NumericVector second,
                              NumericVector weights,
                              NumericVector edges1,
                              NumericVector edges2,
                              NumericVector differences,
                              int order,
                              int axis,
                              bool reverse_axes) {
  const std::vector<double> native_differences(differences.begin(), differences.end());
  return fesm_ale_internal::reduce(first, second, weights, edges1, edges2,
    native_differences, order, axis, reverse_axes);
}

