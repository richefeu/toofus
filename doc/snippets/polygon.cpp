#include "convexHull.hpp"
#include "triangulatePolygon.hpp"
#include <iostream>

int main() {
  std::vector<vec2r> cloud = {{0, 0}, {2, 0}, {1, 0.5}, {2, 2}, {0, 2}, {1, 1}};
  std::vector<vec2r> hull  = convexHull(cloud); // the cloud gets sorted
  std::cout << "hull:";
  for (auto &p : hull) std::cout << " (" << p << ")";
  std::cout << '\n';

  std::vector<vec2r> L = {{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}}; // not convex
  std::vector<int> tri;                                                    // 3 indices per triangle
  if (TriangulatePolygon::Process(L, tri)) {
    std::cout << tri.size() / 3 << " triangles:";
    for (size_t i = 0; i < tri.size(); i += 3) std::cout << " (" << tri[i] << ' ' << tri[i + 1] << ' ' << tri[i + 2] << ")";
    std::cout << "\narea = " << TriangulatePolygon::Area(L) << '\n';
  }
  return 0;
}
