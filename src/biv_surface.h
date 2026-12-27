#ifndef FASTESM_BIV_SURFACE_H
#define FASTESM_BIV_SURFACE_H

#include <Rcpp.h>
#include <array>
#include <cmath>
#include <limits>
#include <string>

namespace fesm_surface {

inline double logistic(double eta) noexcept {
  const double tail = std::exp(-std::abs(eta));
  return eta >= 0.0 ? 1.0 / (1.0 + tail) : tail / (1.0 + tail);
}

// Coefficients correspond to 1, x, y, x^2, y^2, x*y after standardisation.
struct Model {
  std::array<double, 6> beta{};
  std::array<double, 2> center{};
  std::array<double, 2> scale{{1.0, 1.0}};
  bool logit = true;
  bool proximity = false;

  double evaluate(double a, double b, bool link) const noexcept {
    const double x = (a - center[0]) / scale[0];
    const double y = (b - center[1]) / scale[1];
    double eta = beta[0] + beta[1] * x + beta[2] * y;
    if (beta[3] != 0.0) eta += beta[3] * x * x;
    if (beta[4] != 0.0) eta += beta[4] * y * y;
    if (beta[5] != 0.0) eta += beta[5] * x * y;
    if (proximity && eta > 0.0) eta = 0.0;
    if (link) return eta;
    if (logit) return logistic(eta);
    const double response = std::exp(eta);
    return response == 0.0 ? std::numeric_limits<double>::denorm_min() : response;
  }
};

inline Model parse(const Rcpp::List& payload) {
  const Rcpp::NumericVector beta = payload["beta"];
  const Rcpp::NumericVector center = payload["center"];
  const Rcpp::NumericVector scale = payload["scale"];
  const std::string response = Rcpp::as<std::string>(payload["response"]);
  if (beta.size() != 6 || center.size() != 2 || scale.size() != 2 ||
      (response != "logit" && response != "exp" && response != "proximity")) {
    Rcpp::stop("Invalid bivariate surface payload.");
  }
  Model model;
  for (size_t j = 0; j < model.beta.size(); ++j) {
    if (!std::isfinite(beta[j])) Rcpp::stop("Non-finite bivariate surface coefficient.");
    model.beta[j] = beta[j];
  }
  for (size_t j = 0; j < model.center.size(); ++j) {
    if (!std::isfinite(center[j]) || !std::isfinite(scale[j]) || scale[j] <= 0.0) {
      Rcpp::stop("Invalid bivariate surface standardisation.");
    }
    model.center[j] = center[j];
    model.scale[j] = scale[j];
  }
  model.logit = response == "logit";
  model.proximity = response == "proximity";
  return model;
}

inline void standardise(const Rcpp::NumericMatrix& raw, Rcpp::NumericMatrix& z,
                        Rcpp::NumericVector& center, Rcpp::NumericVector& scale) {
  const int n = raw.nrow();
  for (int j = 0; j < 2; ++j) {
    long double total = 0.0;
    for (int i = 0; i < n; ++i) {
      const double value = raw(i, j);
      if (!std::isfinite(value)) Rcpp::stop("Bivariate predictors must be finite at fitting rows.");
      total += value;
    }
    center[j] = static_cast<double>(total / n);
    long double squares = 0.0;
    for (int i = 0; i < n; ++i) {
      const long double difference = static_cast<long double>(raw(i, j)) - center[j];
      squares += difference * difference;
    }
    const double sd = n > 1 ? static_cast<double>(std::sqrt(squares / (n - 1))) : 0.0;
    scale[j] = std::isfinite(sd) && sd > 0.0 ? sd : 1.0;
    for (int i = 0; i < n; ++i) z(i, j) = (raw(i, j) - center[j]) / scale[j];
  }
}

} // namespace fesm_surface
#endif
