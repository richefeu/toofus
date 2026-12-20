#include "delaunay2D.hpp" // first, to check that it compiles alone

#include "doctest.h"

#include <random>

TEST_CASE("delaunay2D::no point inside the circumcircles") {
  std::mt19937 gen(3);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  std::vector<Point2D> pts = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
  for (int i = 0; i < 60; i++) pts.push_back(Point2D(U(gen), U(gen)));
  const std::vector<Point2D> original = pts;

  Delaunay D(pts);
  int nb       = 0;
  double total = 0.0;
  for (auto &t : D.thelist) {
    if (t.stat <= 0) continue;
    nb++;
    Point2D a = original[t.p[0]], b = original[t.p[1]], c = original[t.p[2]];
    total += 0.5 * std::fabs((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x));
    Circle circle = circumcircle(a, b, c);
    for (int i = 0; i < (int)original.size(); i++) {
      if (i == t.p[0] || i == t.p[1] || i == t.p[2]) continue;
      CHECK(dist(original[i], circle.center) > circle.radius - 1e-5);
    }
  }
  CHECK(nb == D.ntri);
  CHECK(total == doctest::Approx(1.0).epsilon(1e-4));
}

TEST_CASE("delaunay2D::interpolation of a linear function") {
  std::vector<Point2D> pts = {{0, 0}, {1, 0.01}, {1.02, 1}, {0, 0.98}, {0.5, 0.45}};
  std::vector<double> f;
  for (auto &p : pts) f.push_back(p.x + 2.0 * p.y);
  Delaunay D(pts);
  CHECK(D.interpolate(Point2D(0.3, 0.4), f) == doctest::Approx(1.1).epsilon(1e-4));
  CHECK(D.interpolate(Point2D(5.0, 5.0), f, -7.0) == -7.0);
}
