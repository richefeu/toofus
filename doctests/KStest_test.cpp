#include "doctest.h"

#include <functional>
#include <vector>

#include "KStest.hpp"

TEST_CASE("KStest::KSTWO separates two disjoint datasets") {
  std::vector<double> d1 = {1, 2, 3, 4, 5};
  std::vector<double> d2 = {11, 12, 13, 14, 15};

  double D = -1.0, PROB = -1.0;
  KSTWO<double>(d1, d2, D, PROB);

  // completely separated empirical CDFs => maximum KS distance
  CHECK(D == doctest::Approx(1.0));
  CHECK(PROB >= 0.0);
  CHECK(PROB < 0.05); // very significant difference
}

TEST_CASE("KStest::KSONE against a uniform CDF") {
  std::function<double(std::vector<double> &, double)> uniformCDF = [](std::vector<double> &, double x) {
    return x < 0.0 ? 0.0 : (x > 1.0 ? 1.0 : x);
  };
  std::vector<double> params;

  // 10 points at the centres of 10 equal bins => KS distance is exactly 0.05
  std::vector<double> good;
  for (int k = 0; k < 10; ++k) {
    good.push_back((k + 0.5) / 10.0);
  }
  double Dg = -1.0, Pg = -1.0;
  KSONE<double>(good, params, uniformCDF, Dg, Pg);
  CHECK(Dg == doctest::Approx(0.05));
  // a good fit yields a high significance level (note: this NR routine can
  // overshoot slightly above 1.0 for small arguments, so we only bound below)
  CHECK(Pg > 0.5);

  // all the mass piled at 1.0 => maximally far from uniform
  std::vector<double> bad(10, 1.0);
  double Db = -1.0, Pb = -1.0;
  KSONE<double>(bad, params, uniformCDF, Db, Pb);
  CHECK(Db == doctest::Approx(1.0));
  CHECK(Db > Dg);
}
