#include "transformation.hpp"
#include <iostream>

int main() {
  Transformation<double> T;
  T.translate(10.0, 0.0, 0.0);
  T.rotate(0.0, 0.0, 1.0, M_PI / 2.0); // axis, then angle in radians

  // The last operation added is the first one applied: rotation, then translation
  vec3r v(1.0, 0.0, 0.0);
  T.apply(v);
  std::cout << v << '\n';

  T.reset_translation();
  v.set(1.0, 0.0, 0.0);
  T.apply(v);
  std::cout << v << '\n';
  return 0;
}
