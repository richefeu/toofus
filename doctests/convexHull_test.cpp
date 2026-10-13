#include "doctest.h"
#include "convexHull.hpp"

TEST_CASE("convexHull::square with interior point") {
  std::vector<vec2r> P = {vec2r(0, 0), vec2r(1, 0), vec2r(1, 1), vec2r(0, 1), vec2r(0.5, 0.5)};
  std::vector<vec2r> H = convexHull(P);

  // only the four corners survive (the interior point is dropped, no closing duplicate)
  CHECK(H.size() == size_t(4));

  auto has = [&](const vec2r &q) {
    for (const auto &p : H) {
      if (p == q) { return true; }
    }
    return false;
  };
  CHECK(has(vec2r(0, 0)));
  CHECK(has(vec2r(1, 0)));
  CHECK(has(vec2r(1, 1)));
  CHECK(has(vec2r(0, 1)));
  CHECK(!has(vec2r(0.5, 0.5)));
}

TEST_CASE("convexHull::single point") {
  std::vector<vec2r> P = {vec2r(2, 3)};
  std::vector<vec2r> H = convexHull(P);
  CHECK(H.size() == size_t(1));
  CHECK(H[0] == vec2r(2, 3));
}
