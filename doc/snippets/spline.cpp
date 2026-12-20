#include "cubicSpline.hpp"
#include <iostream>

int main() {
  std::vector<double> x = {0, 1, 2, 3, 4}, y = {0, 1, 0, -1, 0};
  std::vector<SplineSet> s = spline(x, y);

  // On each interval: a + b h + c h^2 + d h^3, with h = X - x_i
  double h = 0.5;
  std::cout << "s(1.5) = " << s[1].a + h * (s[1].b + h * (s[1].c + h * s[1].d)) << '\n';

  std::vector<double> xs, ys;
  getSlineCurve(s, xs, ys, 10); // 10 points for each interval
  std::cout << xs.size() << " points to be plotted\n";

  std::vector<SplineSet> ds;
  derivSpline(s, ds);
  std::cout << "s'(1) = " << ds[1].a << '\n';
  return 0;
}
