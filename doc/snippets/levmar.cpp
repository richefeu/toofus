#include "Levenberg-Marquardt.hpp"
#include <iostream>
#include <vector>

struct Data {
  std::vector<double> x, y;
};

// Residuals of the model y = a * x / (b + x), one for each data point
int residuals(void *p, int m, int, const double *param, double *fvec, int) {
  const Data *d = static_cast<const Data *>(p);
  for (int i = 0; i < m; i++) fvec[i] = d->y[i] - param[0] * d->x[i] / (param[1] + d->x[i]);
  return 0; // a negative value stops the minimization
}

int main() {
  Data d;
  for (int i = 1; i <= 10; i++) {
    d.x.push_back(i);
    d.y.push_back(3.0 * i / (2.0 + i));
  }
  const int m = 10, n = 2;         // number of data, number of parameters
  double param[n] = {1.0, 1.0};    // initial guess
  std::vector<double> fvec(m), wa(levmar::get_lwa(m, n));
  std::vector<int> iwa(n);

  int info = levmar::lmdif1(residuals, &d, m, n, param, fvec.data(), 1e-10, iwa.data(), wa.data(), (int)wa.size());
  std::cout << "a = " << param[0] << ", b = " << param[1] << '\n';
  std::cout << "info = " << info << '\n';
  return 0;
}
