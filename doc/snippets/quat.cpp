#include "quat.hpp"
#include <iostream>

int main() {
  quat Q;
  Q.set_axis_angle(vec3r::unit_z(), M_PI / 2.0); // the axis must be a unit vector
  std::cout << "rotated   = " << Q * vec3r(1.0, 0.0, 0.0) << '\n';
  std::cout << "unrotated = " << Q.unrotate(vec3r(0.0, 1.0, 0.0)) << '\n';

  quat P;
  P.set_from_to(vec3r::unit_x(), vec3r::unit_z());
  quat C = P * Q; // Q first, then P
  std::cout << "composed  = " << C * vec3r(0.0, -1.0, 0.0) << '\n';

  mat9r R;
  Q.get_rot_matrix(R);
  std::cout << "R*ex      = " << R * vec3r::unit_x() << '\n';

  // Time integration with a constant angular velocity (rad/s, global frame)
  vec3r omega(0.0, 0.0, M_PI);
  double dt = 1e-4;
  quat ori;
  for (int i = 0; i < 5000; i++) {
    ori += ori.dot(omega) *= dt;
    ori.normalize(); // do not let the norm drift
  }
  std::cout << "angle     = " << ori.get_angle() << " rad (expected pi/2)\n";
  return 0;
}
