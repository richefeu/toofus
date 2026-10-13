#include "doctest.h"
#include "AABB_2D.hpp"

#include <cmath>
#include <vector>

TEST_CASE("AABB_2D::constructors and assignment") {
  AABB_2D a;
  CHECK(a.min == vec2r(0, 0));
  CHECK(a.max == vec2r(0, 0));

  AABB_2D single(vec2r(1, 2));
  CHECK(single.min == vec2r(1, 2));
  CHECK(single.max == vec2r(1, 2));

  // min/max are sorted component-wise
  AABB_2D fromTwo(vec2r(3, 1), vec2r(-1, 4));
  CHECK(fromTwo.min == vec2r(-1, 1));
  CHECK(fromTwo.max == vec2r(3, 4));

  // (xmin, xmax, ymin, ymax)
  AABB_2D fromBounds(0.0, 2.0, 0.0, 4.0);
  CHECK(fromBounds.min == vec2r(0, 0));
  CHECK(fromBounds.max == vec2r(2, 4));

  AABB_2D copied(fromBounds);
  AABB_2D assigned;
  assigned = fromBounds;
  CHECK(copied.max == fromBounds.max);
  CHECK(assigned.min == fromBounds.min);
}

TEST_CASE("AABB_2D::center, radius and point cloud") {
  AABB_2D a(0.0, 2.0, 0.0, 2.0);
  CHECK(a.getCenter() == vec2r(1, 1));
  CHECK(a.getRadius() == doctest::Approx(0.25 * std::sqrt(8.0)));

  std::vector<vec2r> cloud = {vec2r(1, 1), vec2r(-2, 0), vec2r(0, 5)};
  AABB_2D b(cloud);
  CHECK(b.min == vec2r(-2, 0));
  CHECK(b.max == vec2r(1, 5));
}

TEST_CASE("AABB_2D::mutators") {
  AABB_2D a(0.0, 2.0, 0.0, 2.0);
  a.add(vec2r(3, -1));
  CHECK(a.min == vec2r(0, -1));
  CHECK(a.max == vec2r(3, 2));

  AABB_2D b(0.0, 2.0, 0.0, 2.0);
  b.enlarge(1.0);
  CHECK(b.min == vec2r(-1, -1));
  CHECK(b.max == vec2r(3, 3));

  AABB_2D c(0.0, 2.0, 0.0, 2.0);
  c.enlarge(vec2r(1, 2));
  CHECK(c.min == vec2r(-1, -2));
  CHECK(c.max == vec2r(3, 4));

  AABB_2D d(0.0, 2.0, 0.0, 2.0);
  d.translate(vec2r(1, 1));
  CHECK(d.min == vec2r(1, 1));
  CHECK(d.max == vec2r(3, 3));

  AABB_2D e(0.0, 1.0, 0.0, 1.0);
  e.merge(AABB_2D(1.0, 2.0, 1.0, 2.0));
  CHECK(e.min == vec2r(0, 0));
  CHECK(e.max == vec2r(2, 2));
}

TEST_CASE("AABB_2D::intersect") {
  AABB_2D a(0.0, 2.0, 0.0, 2.0);

  CHECK(a.intersect(AABB_2D(1.0, 3.0, 1.0, 3.0)));
  CHECK(!a.intersect(AABB_2D(3.0, 4.0, 3.0, 4.0)));

  CHECK(a.intersect(vec2r(1, 1)));
  CHECK(!a.intersect(vec2r(3, 3)));

  // overlaps along X but not Y
  AABB_2D d(1.0, 3.0, 5.0, 6.0);
  CHECK(a.intersectX(d));
  CHECK(!a.intersectY(d));
}
