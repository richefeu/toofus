#include "doctest.h"
#include "vectorPolarPlot.hpp"

#include <cstdio>
#include <fstream>
#include <random>

static double integral(const AngularDistributionPlotter &P) {
  double sum = 0.0;
  for (size_t i = 1; i < P.getPdf().size(); i++)
    sum += 0.5 * (P.getPdf()[i] + P.getPdf()[i - 1]) * (P.getAngles()[i] - P.getAngles()[i - 1]);
  return sum;
}

TEST_CASE("AngularDistributionPlotter") {
  // P = (1 + 0.5 cos(2 (theta - 0.3))) / (2 pi)
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  std::vector<vec2r> v;
  while (v.size() < 200000) {
    double t = 2.0 * M_PI * U(gen);
    if (1.5 * U(gen) < 1.0 + 0.5 * cos(2.0 * (t - 0.3))) v.push_back(3.0 * vec2r(cos(t), sin(t))); // any length
  }
  v.push_back(vec2r(0.0, 0.0)); // ignored
  AngularDistributionPlotter P(v);
  REQUIRE(P.getPdf().size() == 361);
  for (size_t i = 0; i < 361; i++) {
    double expected = (1.0 + 0.5 * cos(2.0 * (P.getAngles()[i] - 0.3))) / (2.0 * M_PI);
    CHECK(std::fabs(P.getPdf()[i] - expected) < 0.003);
  }
  CHECK(P.getPdf().front() == doctest::Approx(P.getPdf().back()));
  CHECK(integral(P) == doctest::Approx(1.0).epsilon(1e-6));

  const char *name = "polar_test.svg";
  P.generatePlot(name);
  std::ifstream file(name);
  CHECK(file.good());
  file.close();
  std::remove(name);
}

TEST_CASE("AngularDistributionPlotter::special cases") {
  AngularDistributionPlotter none(std::vector<vec2r>{});
  CHECK(none.getPdf().empty());
  AngularDistributionPlotter one(std::vector<vec2r>{vec2r(0.0, 1.0)}, 4);
  size_t imax = 0;
  for (size_t i = 0; i < one.getPdf().size(); i++) {
    CHECK(one.getPdf()[i] >= 0.0);
    if (one.getPdf()[i] > one.getPdf()[imax]) imax = i;
  }
  CHECK(imax == 90);
}
