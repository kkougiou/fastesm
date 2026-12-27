#ifndef FASTESM_BIV_SVM_GAUSSIAN_H
#define FASTESM_BIV_SVM_GAUSSIAN_H

#include <cmath>

namespace fesm_svm {

constexpr double svm_exponent_floor = -708.0;
inline const double svm_kernel_floor = std::exp(svm_exponent_floor);

inline double gaussian_axis(double value, double support, double root_sigma) {
  // Subtract before squaring to avoid cancellation in the expanded norm.
  const double difference = value - support;
  const double scaled = std::isfinite(difference) ? root_sigma * difference :
    static_cast<double>(static_cast<long double>(root_sigma) *
      (static_cast<long double>(value) - static_cast<long double>(support)));
  const double exponent = -(scaled * scaled);
  return exponent >= svm_exponent_floor ? std::exp(exponent) : 0.0;
}

inline double gaussian_product(double first, double second) {
  const double product = first * second;
  return product >= svm_kernel_floor ? product : 0.0;
}

inline double svm_probability(double eta) {
  const double exp_eta = std::exp(eta >= 0.0 ? -eta : eta);
  return eta >= 0.0 ? exp_eta / (1.0 + exp_eta) : 1.0 / (1.0 + exp_eta);
}

} // namespace fesm_svm

#endif
