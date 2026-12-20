#include "stickBeam.hpp"
#include <iostream>

int main() {
  // Three-point bending: span of 1 m, force of 100 N in the middle
  beam b;
  b.radius = 0.01;
  b.addNode(0.0, 0.0, 50.0, 0.0);
  b.addNode(0.5, 0.0, -100.0, 0.0);
  b.addNode(1.0, 0.0, 50.0, 0.0);
  b.connect();
  b.computeInternalActions();
  b.computeNodeStress();

  double sigma = std::max(fabs(b.sigmaSupe[0]), fabs(b.sigmaInfe[0]));
  std::cout << "stress in the middle = " << sigma * 1e-6 << " MPa\n"; // 4 M / (pi R^3)

  std::vector<bool> broken = b.getNodeBreakageStatus(20e6, 10e6); // tensile and shear strengths
  std::cout << "broken nodes:";
  for (bool s : broken) std::cout << ' ' << s;
  std::cout << "\nlengths of the parts:";
  for (double l : b.getBrokenParts(broken)) std::cout << ' ' << l;
  std::cout << '\n';
  return 0;
}
