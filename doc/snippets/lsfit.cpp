#include "fittingTools.hpp"
#include <iostream>

int main() {
  std::vector<double> x, y;
  for (int i = 0; i <= 20; i++) {
    x.push_back(0.1 * i);
    y.push_back(2.0 * exp(-1.5 * x.back()));
  }

  LSfit fit;
  std::vector<double> P;
  double residual = fit.run(x, y, P, "exponential"); // a function known by its name
  std::cout << "P = " << P[0] << ", " << P[1] << ", residual < 1e-10: " << (residual < 1e-10 ? "yes" : "no") << '\n';

  // With your own function: the initial guess gives the number of parameters
  std::vector<double> Q = {1.0, 1.0};
  fit.run(x, y, Q, [](std::vector<double> &p, double X) { return p[0] / (1.0 + p[1] * X * X); });
  std::cout << "Q = " << Q[0] << ", " << Q[1] << '\n';

  auto order = fit.bestFit(x, y); // sorted, the best one is the first
  std::cout << "best function: " << order.begin()->second << '\n';
  return 0;
}
