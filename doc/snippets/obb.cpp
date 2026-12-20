#include "OBB.hpp"
#include "OBB_2D.hpp"
#include <iostream>

int main() {
  std::cout << std::boolalpha;

  OBB A, B;
  A.center.set(0.0, 0.0, 0.0);
  A.extent.set(1.0, 1.0, 1.0); // half-lengths: this is a cube of side 2
  B.center.set(2.2, 0.0, 0.0);
  B.extent.set(1.0, 1.0, 1.0);
  std::cout << "aligned: " << A.intersect(B) << '\n';

  quat Q;
  Q.set_axis_angle(vec3r::unit_z(), M_PI / 4.0);
  B.rotate(Q);                 // around the origin: the center turns too
  B.center.set(2.2, 0.0, 0.0); // so it is put back in place
  std::cout << "rotated: " << A.intersect(B) << '\n';
  std::cout << "point inside: " << A.intersect(vec3r(0.5, 0.5, 0.5)) << '\n';

  // 2D version: center, full width and height, rotation angle
  OBB_2D a(0.0, 0.0, 2.0, 2.0, 0.0), b(2.2, 0.0, 2.0, 2.0, M_PI / 4.0);
  std::cout << "2D: " << a.intersects(b) << '\n';
  return 0;
}
