#include "Mth.hpp"
#include <iostream>

int main() {
  std::cout << "90 deg        = " << 90.0 * Mth::deg2rad << " rad\n";
  std::cout << "map           = " << Mth::map(5.0, 0.0, 10.0, 100.0, 200.0) << '\n';
  std::cout << "lerp          = " << Mth::lerp(10.0, 20.0, 0.25) << '\n';
  std::cout << "constrain     = " << Mth::constrain(12.0, 0.0, 10.0) << '\n';
  std::cout << "dist          = " << Mth::dist(0.0, 0.0, 3.0, 4.0) << '\n';
  std::cout << "DiamondAngle  = " << Mth::DiamondAngle(0.0, 1.0) << " (from 0 to 4)\n";
  std::cout << "1/sqrt(16)    = " << Mth::Q_rsqrt(16.0f) << " and " << Mth::Q_accurate_rsqrt(16.0f) << '\n';

  std::vector<double> data = {2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0};
  double mean, var;
  Mth::MeanAndVariance(data, mean, var);
  std::cout << "mean, var     = " << mean << ", " << var << '\n';
  std::cout << "RSD           = " << Mth::RSD(data) << '\n';

  double x = Mth::random(-1.0, 1.0); // uses std::rand
  return (x >= -1.0 && x <= 1.0) ? 0 : 1;
}
