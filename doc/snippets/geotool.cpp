#include "geoTool.hpp"
#include <iostream>

int main() {
  vec3r A(0, 0, 0), B(1, 0, 0), C(0, 1, 0), D(0, 0, 1);

  std::cout << "ray/triangle: " << geoTool::intersectTriangle(vec3r(0.2, 0.2, 1.0), vec3r(0, 0, -1), A, B, C) << '\n';
  std::cout << "segment/box:  "
            << geoTool::isIntersectedSegmentAABB(vec3r(-1, 0.5, 0.5), vec3r(2, 0.5, 0.5), vec3r(0, 0, 0), vec3r(1, 1, 1))
            << '\n';

  double alpha; // the intersection is the point A + alpha * (D - A)
  geoTool::intersect_edge(A, D, vec3r(0, 0, 0.25), vec3r(0, 0, 1), alpha);
  std::cout << "edge/plane:   alpha = " << alpha << '\n';

  std::cout << "rotated:      " << geoTool::rotatePoint(B, A, vec3r(0, 0, 1), M_PI / 2.0) << '\n';
  std::cout << "volume:       " << geoTool::volumeTetrahedron(A, B, C, D) << '\n';
  return 0;
}
