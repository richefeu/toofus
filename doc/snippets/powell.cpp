#include "powell_nr3.hpp"
#include <iostream>

int main() {
  // Rosenbrock function: the minimum is 0, at (1, 1)
  auto f = [](std::vector<double> &p) {
    double a = 1.0 - p[0], b = p[1] - p[0] * p[0];
    return a * a + 100.0 * b * b;
  };
  std::vector<double> start = {-1.0, 2.0};
  Powell<decltype(f)> powell(f);
  std::vector<double> best = powell.minimize(start);
  std::cout << "minimum at " << best[0] << ", " << best[1] << '\n';
  std::cout << "value < 1e-12: " << (powell.fret < 1e-12 ? "yes" : "no") << '\n';
  return 0;
}
