#include "cubicSpline.hpp"
#include "doctest.h"
#include "histo.hpp"
#include "polyreg.hpp"

#include <random>

TEST_CASE("polyreg::exact polynomials, negative abscissas") {
  std::vector<double> x, y, a(10, 99.0);
  for (int i = -10; i <= 10; i++) {
    double t = 0.3 * i;
    x.push_back(t);
    y.push_back(1.0 - 2.0 * t + 0.5 * t * t - 0.25 * t * t * t);
  }
  polyreg(x, y, 3, a);
  REQUIRE(a.size() == 4);
  CHECK(a[0] == doctest::Approx(1.0));
  CHECK(a[1] == doctest::Approx(-2.0));
  CHECK(a[2] == doctest::Approx(0.5));
  CHECK(a[3] == doctest::Approx(-0.25));

  y.pop_back();
  polyreg(x, y, 3, a); // wrong sizes
  CHECK(a == std::vector<double>(4, 0.0));
}

TEST_CASE("histo::all the values are counted") {
  std::mt19937 gen(4);
  std::uniform_real_distribution<double> U(0.0, 0.1);
  for (size_t nbins = 1; nbins < 60; nbins++) {
    std::vector<double> v;
    for (int i = 0; i < 100; i++) v.push_back(U(gen));
    histo H    = histo::histoNumBins(v, nbins, false);
    double sum = 0.0;
    for (auto &b : H.data) sum += b.ProbDensity;
    REQUIRE(sum == 100.0); // the maximum was sometimes lost because of round-off errors
  }
}

TEST_CASE("histo::no value") {
  std::vector<double> v, xs, ys;
  CHECK(histo::histoNumBins(v, 5).data.size() == 5);
  CHECK(histo::pdfNumBins(v, 5).data.size() == 5);
  CHECK(histo::pdfMaxPerBin(v, 5).data.empty());
  CHECK(histo::pdf(v).data.empty());
  histo::pdfNumBinsSpline(v, xs, ys, 5);
  CHECK(xs.empty());
}

TEST_CASE("cubicSpline::number of points, and too few data") {
  std::vector<double> x = {0.0, 0.1, 0.3, 0.7}, y = {1.0, 2.0, 0.0, 1.0}, xs, ys;
  std::vector<SplineSet> cs = spline(x, y);
  for (int ndiv : {1, 3, 7, 10}) {
    xs.clear();
    ys.clear();
    getSlineCurve(cs, xs, ys, ndiv);
    REQUIRE(xs.size() == (size_t)(3 * ndiv + 1));
    for (size_t i = 0; i < 4; i++) {
      CHECK(xs[i * ndiv] == doctest::Approx(x[i]));
      CHECK(ys[i * ndiv] == doctest::Approx(y[i]));
    }
  }
  x.clear();
  y.clear();
  cs = spline(x, y);
  xs.clear();
  getSlineCurve(cs, xs, ys);
  CHECK(xs.empty());
}
