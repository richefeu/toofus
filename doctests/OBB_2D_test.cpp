#include "doctest.h"
#include "OBB_2D.hpp"

TEST_CASE("OBB_2D::contains point") {
  OBB_2D o(0, 0, 4, 4, 0); // centred at origin, 4x4, no rotation => half extents = 2

  CHECK(o.contains(vec2r(1, 1)) == true);
  CHECK(o.contains(vec2r(2, 2)) == true); // on the corner (<= half extent)
  CHECK(o.contains(vec2r(2.1, 0.0)) == false);
  CHECK(o.contains(vec2r(0.0, -3.0)) == false);
}

TEST_CASE("OBB_2D::contains another OBB (tests its centre)") {
  OBB_2D o(0, 0, 4, 4, 0);
  CHECK(o.contains(OBB_2D(1, 1, 1, 1, 0)) == true);  // centre (1,1) inside
  CHECK(o.contains(OBB_2D(3, 3, 1, 1, 0)) == false); // centre (3,3) outside
}

TEST_CASE("OBB_2D::intersects") {
  OBB_2D a(0, 0, 2, 2, 0);
  CHECK(a.intersects(a) == true);
  CHECK(a.intersects(OBB_2D(1, 1, 2, 2, 0)) == true);  // overlapping
  CHECK(a.intersects(OBB_2D(5, 5, 2, 2, 0)) == false); // far apart
}

TEST_CASE("OBB_2D::enlarge") {
  OBB_2D o(0, 0, 2, 2, 0);
  o.enlarge(1.0); // width/height grow by 2*more
  CHECK(o.width == doctest::Approx(4.0));
  CHECK(o.height == doctest::Approx(4.0));
}
