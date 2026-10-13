#include "doctest.h"
#include "cubicSpline.hpp"

TEST_CASE("cubicSpline::spline interpolates the nodes") {
  std::vector<double> x = {0.0, 1.0, 2.0, 3.0};
  std::vector<double> y = {0.0, 1.0, 0.0, 1.0};

  std::vector<SplineSet> cs = spline(x, y);
  REQUIRE(cs.size() == size_t(4));

  // S(x_i) == a_i == y_i on each segment
  CHECK(cs[0].a == doctest::Approx(0.0));
  CHECK(cs[1].a == doctest::Approx(1.0));
  CHECK(cs[2].a == doctest::Approx(0.0));
  // natural spline => second derivative (proportional to c) vanishes at the left end
  CHECK(cs[0].c == doctest::Approx(0.0));
  // the trailing entry only stores the last abscissa
  CHECK(cs[3].x == doctest::Approx(3.0));
}

TEST_CASE("cubicSpline::getSlineCurve hits the endpoints") {
  std::vector<double> x = {0.0, 1.0, 2.0, 3.0};
  std::vector<double> y = {0.0, 1.0, 0.0, 1.0};
  std::vector<SplineSet> cs = spline(x, y);

  std::vector<double> xs, ys;
  getSlineCurve(cs, xs, ys, 4);

  CHECK(xs.front() == doctest::Approx(0.0));
  CHECK(ys.front() == doctest::Approx(0.0)); // y[0]
  CHECK(xs.back() == doctest::Approx(3.0));
  CHECK(ys.back() == doctest::Approx(1.0)); // y[3]
}

TEST_CASE("cubicSpline::derivSpline gives the derivative coefficients") {
  std::vector<double> x = {0.0, 1.0, 2.0, 3.0};
  std::vector<double> y = {0.0, 1.0, 0.0, 1.0};
  std::vector<SplineSet> cs = spline(x, y);

  std::vector<SplineSet> csd;
  derivSpline(cs, csd);
  REQUIRE(csd.size() == cs.size());

  // d/dx [a + b dx + c dx^2 + d dx^3] = b + 2c dx + 3d dx^2
  CHECK(csd[0].a == doctest::Approx(cs[0].b));
  CHECK(csd[0].b == doctest::Approx(2.0 * cs[0].c));
  CHECK(csd[0].c == doctest::Approx(3.0 * cs[0].d));
  CHECK(csd[0].d == doctest::Approx(0.0));
}
