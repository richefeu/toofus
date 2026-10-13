#include "doctest.h"
#include "polyreg.hpp"

#include <vector>

TEST_CASE("polyreg recovers a linear law") {
  std::vector<double> x = {0, 1, 2, 3, 4};
  std::vector<double> y;
  for (double xi : x) {
    y.push_back(2.0 * xi + 3.0); // y = 3 + 2x
  }

  std::vector<double> a;
  polyreg(x, y, 1, a);
  REQUIRE(a.size() == size_t(2));
  CHECK(a[0] == doctest::Approx(3.0).epsilon(1e-6)); // constant term
  CHECK(a[1] == doctest::Approx(2.0).epsilon(1e-6)); // slope
}

TEST_CASE("polyreg recovers a quadratic law") {
  std::vector<double> x = {-2, -1, 0, 1, 2, 3};
  std::vector<double> y;
  for (double xi : x) {
    y.push_back(2.0 + 3.0 * xi + 4.0 * xi * xi); // y = 2 + 3x + 4x^2
  }

  std::vector<double> a;
  polyreg(x, y, 2, a);
  REQUIRE(a.size() == size_t(3));
  CHECK(a[0] == doctest::Approx(2.0).epsilon(1e-6));
  CHECK(a[1] == doctest::Approx(3.0).epsilon(1e-6));
  CHECK(a[2] == doctest::Approx(4.0).epsilon(1e-6));
}
