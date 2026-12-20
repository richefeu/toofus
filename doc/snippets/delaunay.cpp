#include <iostream> // needed before delaunay2D.hpp
#include "delaunay2D.hpp"

int main() {
  std::vector<Point2D> pts = {{0, 0}, {1, 0.01}, {1.02, 1}, {0, 0.98}, {0.5, 0.45}};
  std::vector<double> f;
  for (auto &p : pts) f.push_back(p.x + 2.0 * p.y);

  Delaunay D(pts);
  std::cout << D.ntri << " triangles\n";
  for (auto &t : D.thelist)
    if (t.stat > 0) std::cout << t.p[0] << ' ' << t.p[1] << ' ' << t.p[2] << '\n';

  std::cout << "interpolated: " << D.interpolate(Point2D(0.3, 0.4), f) << " (exact: 1.1)\n";
  return 0;
}
