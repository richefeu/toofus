#include "doctest.h"
#include "histo.hpp"

#include <random>
#include <vector>

TEST_CASE("histo") {
  std::vector<double> v;
  for (size_t i = 0; i < 1000; i++)
    v.push_back((double)i / 1000.0);

  histo H = histo::pdfNumBins(v, 4);
  REQUIRE(H.data[0].Width == 0.999 / 4.0);
}

static double area(const histo &H) {
  double sum = 0.0;
  for (const bar &b : H.data) sum += b.ProbDensity * b.Width;
  return sum;
}

TEST_CASE("histo::pdfSpline") {
  std::mt19937 gen(1);
  std::normal_distribution<double> N(2.0, 0.5);
  std::vector<double> v;
  for (int i = 0; i < 100000; i++) v.push_back(N(gen));
  histo H = histo::pdfSpline(v, 50);
  REQUIRE(H.data.size() == 50);
  CHECK(area(H) == doctest::Approx(1.0));
  for (const bar &b : H.data) {
    double z = (b.X - 2.0) / 0.5;
    CHECK(b.ProbDensity >= 0.0);
    CHECK(std::fabs(b.ProbDensity - exp(-0.5 * z * z) / (0.5 * sqrt(2.0 * M_PI))) < 0.04); // the maximum is 0.8
  }

  // uniform: exact
  v.clear();
  for (int i = 0; i <= 1000; i++) v.push_back(0.002 * i);
  for (const bar &b : histo::pdfSpline(v).data) CHECK(b.ProbDensity == doctest::Approx(0.5));
}

TEST_CASE("histo::pdfSpline special cases") {
  std::vector<double> v;
  CHECK(histo::pdfSpline(v).data.empty());
  v.assign(10, 3.0);
  CHECK(histo::pdfSpline(v).data.empty());
  v = {1.0, 3.0};
  for (const bar &b : histo::pdfSpline(v, 5).data) CHECK(b.ProbDensity == doctest::Approx(0.5));
  // repeated values, and a hole
  v = {1, 1, 1, 1, 1, 1, 2, 2, 2, 9, 9, 9, 9, 10};
  for (size_t knots : {0, 1, 3, 100}) {
    histo H = histo::pdfSpline(v, 40, knots);
    CHECK(area(H) == doctest::Approx(1.0));
    for (const bar &b : H.data) CHECK(b.ProbDensity >= 0.0);
  }
}

TEST_CASE("histo::entropyFisher") {
  // 1 / sigma^2 for a Gaussian
  for (double sigma : {0.5, 2.0}) {
    histo H(400);
    for (size_t i = 0; i < 400; i++) {
      double z              = -8.0 + 0.04 * ((double)i + 0.5);
      H.data[i].X           = sigma * z;
      H.data[i].Width       = 0.04 * sigma;
      H.data[i].ProbDensity = exp(-0.5 * z * z) / (sigma * sqrt(2.0 * M_PI));
    }
    CHECK(H.entropyFisher() == doctest::Approx(1.0 / (sigma * sigma)).epsilon(1e-3));
  }
  CHECK(histo().entropyFisher() == 0.0);
}
