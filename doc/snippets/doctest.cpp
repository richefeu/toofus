#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN // in one .cpp only
#include "doctests/doctest/doctest.h"

#include "vec2.hpp"

TEST_CASE("vec2::norm") {
  vec2r v(3.0, 4.0);
  CHECK(norm(v) == doctest::Approx(5.0)); // goes on in case of failure
  REQUIRE(v.x == 3.0);                    // stops this test case

  SUBCASE("normalize") { // the beginning is run again for every subcase
    v.normalize();
    CHECK(norm(v) == doctest::Approx(1.0).epsilon(1e-12));
  }
  SUBCASE("turn") {
    CHECK(v * v.quarterLeftTurned() == 0.0);
  }
}
