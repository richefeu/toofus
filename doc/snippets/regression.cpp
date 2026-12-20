#include "linreg.hpp"
#include "polyreg.hpp"
#include <iostream>

int main() {
  std::vector<double> x = {0, 1, 2, 3, 4}, y = {1.1, 2.9, 5.2, 7.1, 8.9};
  linreg *reg = linreg::get();
  reg->run(x, y);
  std::cout << "y = " << reg->orig << " + " << reg->slope << " x, r = " << reg->err << '\n';

  std::vector<double> z = {1, 2, 5, 10, 17}; // 1 + x^2
  std::vector<double> a;
  polyreg(x, z, 2, a); // degree 2
  std::cout << "coefficients:";
  for (double c : a) std::cout << ' ' << c;
  std::cout << '\n';
  return 0;
}
