#include "vec3.hpp"
#include <iostream>

int main() {
  vec3r a = vec3r::unit_x(), b = vec3r::unit_y();
  std::cout << "a x b = " << cross(a, b) << '\n'; // also written a ^ b
  std::cout << "a . b = " << a * b << '\n';       // also written dot(a, b)

  // Split a contact force into its normal and tangential parts
  vec3r force(1.0, 2.0, 2.0), n(0.0, 0.0, 1.0);
  double fn = force * n;
  vec3r ft  = force - fn * n;
  std::cout << "fn = " << fn << ", ft = " << ft << ", |ft| = " << norm(ft) << '\n';

  // When the vector is already expressed in a local frame (n, t, s)
  vec3r local(0.8, 0.1, 0.0);
  std::cout << "normal component = " << local.n() << '\n'; // same as local.x

  // Volume of a parallelepiped
  std::cout << "volume = " << a * cross(b, vec3r(0.0, 0.0, 3.0)) << '\n';
  return 0;
}
