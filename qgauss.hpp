// STATUS: [ ] STABLE  [ ] EXPERIMENTAL  [x] DRAFT

#ifndef Q_GAUSS_HPP
#define Q_GAUSS_HPP

#include <cmath>
#include <iostream>

class QGaussian {
public:
  QGaussian(double q, double beta) : q_(q), beta_(beta) {
    max_right_limit_ = 100.0;
    while (unnorm_qgauss(max_right_limit_) > 1.0e-10) {
      max_right_limit_ *= 10.0;
    }
    double integral = 2.0 * integrate(0.0, max_right_limit_, 1000);
    normalization_constant_ = 1.0 / integral;
  }

  double operator()(double x) { return normalization_constant_ * unnorm_qgauss(x); }

  double get_integrated_value(double x) {
    double integral = integrate(-max_right_limit_, x, 1000);
    return normalization_constant_ * integral;
  }

private:
  double max_right_limit_;
  double q_;
  double beta_;
  double normalization_constant_;

  double unnorm_qgauss(double x) {
    double term = 1.0 - (1.0 - q_) * beta_ * x * x;
    if (term < 0.0) {
      return 0.0;
    }
    return std::pow(term, 1.0 / (1.0 - q_));
  }

  double integrate(double a, double b, int n = 1000) {
    double h = (b - a) / n;
    double x = a;
    double sum = 0.0;

    // Using the Trapezoidal rule
    for (int i = 0; i < n; i++) {
      sum += ((unnorm_qgauss(x) + unnorm_qgauss(x + h)) * 0.5) * h;
      x += h;
    }

    return sum;
  }
};
#endif

#if 0
int main() {
  QGaussian qg(1.01, 0.1);

  for (double x = -50.0; x <= 50.0; x += 1.) {
    std::cout << x << " " << qg(x) << " " << qg.get_integrated_value(x) << std::endl;
  }

  return 0;
}
#endif