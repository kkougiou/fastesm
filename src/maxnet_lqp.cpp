// C++17 numerical reimplementation of maxnet::maxnet() for numeric LQP features.
// Steven Phillips, maxnet 0.1.4 (MIT). See inst/COPYRIGHTS.
// Phillips & Dudík (2008), Ecography 31:161-175, Table 3 and p. 168:
// regularisation and addition of presences missing from the background.
// Phillips et al. (2017), Ecography 40:887-893, accepted manuscript p. 9: W = 100.
// Source conventions from maxnet 0.1.4: a 0.001 * range floor, a 200-step
// lambda path from 10^4 to 10^0 scaled by weighted prevalence, pmin = 1e-8
// (logit bound 18.42068073395), and presence-only SD with denominator n - 1.
// Numeric LQP MaxNet. The binomial path uses training rows only.
#include <Rcpp.h>
#include <array>
#include <cmath>
#include <vector>
#include <set>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace lqp {
using Five = std::array<double,5>;
using Column = std::vector<double>;
struct Result {
  Five penalty{}, lower{}, upper{}, beta{};
  double alpha = 0, entropy = 0;
  int passes = 0, background = 0;
};
double regularisation(int n) {
  const int count[] = {0,10,17,30,100};
  const double level[] = {2.6,1.6,0.9,0.55,0.05};
  for (int j=1; j<5; ++j) {
    if (n <= count[j]) {
      double f = double(n-count[j-1])/(count[j]-count[j-1]);
      return (level[j-1]+f*(level[j]-level[j-1]))/std::sqrt(double(n));
    }
  }
  return level[4]/std::sqrt(double(n));
}

Result train(std::vector<Five> rows, Column y, double multiplier) {
  Result result;
  std::set<std::pair<double,double>> background;
  int original = y.size(), present = 0;
  for (int i=0; i<original; ++i) {
    if (y[i]==0) background.emplace(rows[i][0],rows[i][1]);
    else ++present;
  }
  if (present<2 || background.empty()) throw std::invalid_argument("Insufficient classes");
  // Check membership against the original background only. Keep repetitions.
  for (int i=0; i<original; ++i) {
    if (y[i] && !background.count({rows[i][0],rows[i][1]})) {
      rows.push_back(rows[i]);
      y.push_back(0);
    }
  }
  int n = rows.size();
  result.background = n-present;
  double mass = present+100.0*result.background;
  Column weights(n), residual(n), variance(n);
  for (int i=0; i<n; ++i) weights[i] = (y[i] ? 1.0 : 100.0)/mass;
  std::array<Column,5> x;
  Five means{}, gradient{}, curvature{};
  double penalty_sum = 0;
  for (int j=0; j<5; ++j) {
    x[j].resize(n);
    result.lower[j] = result.upper[j] = rows[0][j];
    long double sum = 0, squares = 0;
    for (int i=0; i<n; ++i) {
      double value = rows[i][j];
      if (!std::isfinite(value)) throw std::invalid_argument("Non-finite LQP feature");
      result.lower[j] = std::min(result.lower[j],value);
      result.upper[j] = std::max(result.upper[j],value);
      means[j] += weights[i]*value;
      if (y[i]) sum += value;
    }
    double mu = double(sum/present);
    for (int i=0; i<n; ++i) {
      x[j][i] = rows[i][j]-means[j];
      if (y[i]) {
        long double d = (long double)rows[i][j]-mu;
        squares += d*d;
      }
    }
    double sd = std::sqrt(double(squares/(present-1)));
    result.penalty[j] = multiplier*std::max(0.001*(result.upper[j]-result.lower[j]),
                                             sd*regularisation(present));
    penalty_sum += result.penalty[j];
  }
  if (!(penalty_sum>0)) throw std::invalid_argument("Constant predictors");
  double prevalence = present/mass;
  double intercept = std::log(prevalence/(1-prevalence));
  double limit = -1e-7*(prevalence*std::log(prevalence)+(1-prevalence)*std::log1p(-prevalence));
  auto& beta = result.beta;
  std::vector<int> active;
  std::array<bool,5> strong{}, entered{};
  double total_variance = 0;
  auto update = [&]() {
    total_variance = 0;
    for (int i=0; i<n; ++i) {
      double eta = intercept;
      for (int j : active) eta += beta[j]*x[j][i];
      double p = eta>18.42068073395 ? 1 : (eta < -18.42068073395 ? 0 : 1/(1+std::exp(-eta)));
      residual[i] = weights[i]*(y[i]-p);
      variance[i] = weights[i]*p*(1-p);
      total_variance += variance[i];
    }
  };
  auto dot = [&](int j) {
    double sum = 0;
    for (int i=0; i<n; ++i) sum += x[j][i]*residual[i];
    return sum;
  };
  update();
  for (int j=0; j<5; ++j) gradient[j] = std::abs(dot(j));
  double previous = 0;

  for (int step=0; step<200; ++step) {
    double lambda = std::pow(10.0,4.0-4.0*step/199)*prevalence;
    for (int j=0; j<5; ++j)
      if (gradient[j] > (2*lambda-previous)*result.penalty[j]) strong[j]=true;
    previous = lambda;
    for (;;) {
      if (total_variance < 1e-8*(1-1e-8)) throw std::runtime_error("Incomplete path");
      Five old = beta;
      double old_intercept = intercept;
      for (int j=0; j<5; ++j) if (strong[j]) {
        curvature[j] = 0;
        for (int i=0; i<n; ++i) curvature[j] += variance[i]*x[j][i]*x[j][i];
      }
      auto sweep = [&](bool partial) {
        if (++result.passes > 100000) throw std::runtime_error("Iteration limit");
        double change = 0;
        auto coordinate = [&](int j) {
          if (!(curvature[j]>0)) return;
          double u = dot(j)+curvature[j]*beta[j];
          double b = std::copysign(std::max(0.0,std::abs(u)-lambda*result.penalty[j]),u)/curvature[j];
          double delta = b-beta[j];
          if (delta==0) return;
          if (!entered[j]) { active.push_back(j); entered[j]=true; }
          beta[j]=b;
          change=std::max(change,curvature[j]*delta*delta);
          for (int i=0; i<n; ++i) residual[i] -= delta*variance[i]*x[j][i];
        };
        if (partial) {
          for (int j : active) coordinate(j);
        } else {
          for (int j=0; j<5; ++j) if (strong[j]) coordinate(j);
        }
        double delta = 0;
        for (double r : residual) delta += r;
        delta /= total_variance;
        intercept += delta;
        for (int i=0; i<n; ++i) residual[i] -= delta*variance[i];
        return std::max(change,total_variance*delta*delta);
      };

      while (sweep(false)>=limit) {

        while (sweep(true)>=limit) {}
      }
      update();
      double d = intercept-old_intercept;
      bool done = total_variance*d*d < limit;
      for (int j : active) {
        double shift = old[j]-beta[j];
        if (curvature[j]*shift*shift>=limit) done=false;
      }
      if (!done) continue;
      for (int j=0; j<5; ++j) if (!strong[j]) {
        gradient[j] = std::abs(dot(j));
        if (gradient[j]>lambda*result.penalty[j]) { strong[j]=true; done=false; }
      }
      if (done) break;
    }
  }
  long double normaliser = 0;
  Column raw;
  for (int i=0; i<n; ++i) if (!y[i]) {
    double link = 0;
    for (int j=0; j<5; ++j) link += rows[i][j]*beta[j];
    raw.push_back(std::exp(link));
    normaliser += raw.back();
  }
  result.alpha = -std::log(double(normaliser));
  long double entropy = 0;
  for (double value : raw) {
    double p = value/double(normaliser);
    entropy -= p*std::log(p);
  }
  result.entropy = double(entropy);
  if (!std::isfinite(result.entropy)) throw std::runtime_error("Invalid entropy");
  return result;
}
}

// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]
// [[Rcpp::export(rng = false)]]
Rcpp::List maxnet_lqp_fit_cpp(Rcpp::List tasks, double multiplier, int n_threads) {
  using namespace Rcpp;
  int count=tasks.size(), team=1;
  if (count<1 || n_threads<1 || n_threads>12 || !std::isfinite(multiplier) || multiplier<=0)
    stop("Invalid LQP batch controls");
  std::vector<std::vector<lqp::Five>> features(count);
  std::vector<lqp::Column> labels(count);
  std::vector<lqp::Result> results(count);
  std::vector<std::string> errors(count);
  for (int k=0; k<count; ++k) {
    List input = tasks[k];
    NumericMatrix x = as<NumericMatrix>(input["x"]);
    NumericVector y = as<NumericVector>(input["y"]);
    if (x.nrow()!=y.size() || x.ncol()!=2) stop("Two numeric columns required");
    for (int i=0; i<x.nrow(); ++i) {
      double a=x(i,0), b=x(i,1);
      if ((y[i]!=0 && y[i]!=1) || !R_finite(a) || !R_finite(b)) {
        errors[k]="Invalid training row";
        break;
      }
      features[k].push_back({a,b,a*a,b*b,a*b});
      labels[k].push_back(y[i]);
    }
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if(n_threads>1)
#endif
  for (int k=0; k<count; ++k) {
#ifdef _OPENMP
    if (k==0) team=omp_get_num_threads();
#endif
    if (!errors[k].empty()) continue;
    try {
      results[k]=lqp::train(std::move(features[k]),std::move(labels[k]),multiplier);
    } catch (const std::exception& e) { errors[k]=e.what(); }
  }
  List fits(count);
  for (int k=0; k<count; ++k) {
    const auto& fit=results[k];
    if (!errors[k].empty()) fits[k]=List::create(_["error"]=errors[k]);
    else fits[k]=List::create(_["beta"]=wrap(fit.beta.begin(),fit.beta.end()),
      _["penalty"]=wrap(fit.penalty.begin(),fit.penalty.end()),
      _["lower"]=wrap(fit.lower.begin(),fit.lower.end()), _["upper"]=wrap(fit.upper.begin(),fit.upper.end()),
      _["alpha"]=fit.alpha,_["entropy"]=fit.entropy,_["passes"]=fit.passes,_["background"]=fit.background);
  }
  return List::create(_["actual"]="maxnet_lqp_fit_cpp",_["actual_threads"]=team,_["fits"]=fits);
}