#include "doctest.h"
#include "fitCDF.hpp"
#include "fittingTools.hpp"
#include "histo.hpp"

#include <cstdio>
#include <random>

TEST_CASE("LSfit::functions known by their names") {
  LSfit::add_trigo();
  LSfit::add_distributions();
  struct {
    const char *name;
    std::vector<double> params;
  } cases[] = {{"poly2", {1.0, -0.5, 0.25}}, {"poly3", {1.0, -0.5, 0.25, 0.1}}, {"power", {2.0, 1.5}},
               {"exponential", {2.0, 0.4}},  {"cauchy_cdf", {1.0, 0.7}},        {"gaussian_pdf", {0.8, 0.9}}};
  for (auto &c : cases) {
    CAPTURE(c.name);
    std::vector<double> start(c.params), x, y, found;
    paramFunc f = LSfit::FuncDataBase.at(c.name)(start);
    for (int i = 1; i <= 30; i++) {
      x.push_back(0.1 * i);
      y.push_back(f(c.params, x.back()));
    }
    LSfit fit;
    double residual = fit.run(x, y, found, c.name);
    CHECK(residual < 1e-8);
    REQUIRE(found.size() == c.params.size());
    for (size_t i = 0; i < found.size(); i++) CHECK(found[i] == doctest::Approx(c.params[i]).epsilon(0.01));
  }
}

TEST_CASE("LSfit::user function and best fit") {
  std::vector<double> x, y, p = {1.0, 1.0};
  for (int i = 0; i < 20; i++) {
    x.push_back(0.2 * i);
    y.push_back(3.0 * std::exp(0.5 * x.back()));
  }
  LSfit fit(x, y, p, [](std::vector<double> &q, double t) { return q[0] * std::exp(q[1] * t); });
  CHECK(p[0] == doctest::Approx(3.0).epsilon(1e-4));
  CHECK(p[1] == doctest::Approx(0.5).epsilon(1e-4));
  fitOrder order = fit.bestFit(x, y);
  CHECK(std::string(order.begin()->second) == "exponential");
}

TEST_CASE("fit_cdf::gaussian and uniform") {
  std::mt19937 gen(1);
  std::normal_distribution<double> N(2.0, 1.5);
  std::vector<double> data, P;
  for (int i = 0; i < 500; i++) data.push_back(N(gen));
  double D, PROB, pearson;
  fit_cdf(data, P, "gaussian", D, PROB, pearson);
  CHECK(P[0] == doctest::Approx(2.0).epsilon(0.1));
  CHECK(std::fabs(P[1]) == doctest::Approx(1.5).epsilon(0.1));
  CHECK(D < 0.05);
  CHECK(pearson > 0.99);
}

TEST_CASE("q-gaussian functions") {
  CHECK(eq(1.0, 0.7) == doctest::Approx(std::exp(0.7)));
  CHECK(eq(1.0001, 0.7) == doctest::Approx(std::exp(0.7)).epsilon(1e-3));
  CHECK(C(1.0) == doctest::Approx(std::sqrt(M_PI)));
  CHECK(C(1.001) == doctest::Approx(std::sqrt(M_PI)).epsilon(0.01)); // was NaN
  CHECK(C(0.999) == doctest::Approx(std::sqrt(M_PI)).epsilon(0.01));
  CHECK(C(0.0) == doctest::Approx(4.0 / 3.0)); // parabola
  CHECK(C(2.0) == doctest::Approx(M_PI));      // Cauchy
  CHECK(qgauss_cdf(1.0, C(1.5), 1.5, 0.0, 1000) == doctest::Approx(0.5).epsilon(0.01));
}

static double integral(const histo &H) {
  double s = 0.0;
  for (auto &b : H.data) s += b.ProbDensity * b.Width;
  return s;
}

TEST_CASE("histo::the probability densities are normalized") {
  std::mt19937 gen(2);
  std::normal_distribution<double> N(0.0, 1.0);
  std::vector<double> v;
  for (int i = 0; i < 1000; i++) v.push_back(N(gen));
  CHECK(integral(histo::pdfNumBins(v, 20)) == doctest::Approx(1.0));
  CHECK(integral(histo::pdfNumBinsRange(v, 20, -5.0, 5.0)) == doctest::Approx(1.0));
  CHECK(integral(histo::pdfMaxPerBin(v, 50)) == doctest::Approx(1.0));
  CHECK(integral(histo::pdfMaxPerBin_minWidth(v, 50, 0.5)) == doctest::Approx(1.0));
  CHECK(integral(histo::pdf(v)) == doctest::Approx(1.0));

  histo H = histo::pdfMaxPerBin_minWidth(v, 50, 0.5);
  for (size_t i = 0; i + 1 < H.data.size(); i++) CHECK(H.data[i].Width >= 0.5);
  H = histo::pdfMaxPerBin_minWidth(v, 50, 0.0); // was an infinite loop
  CHECK(H.data.size() == histo::pdfMaxPerBin(v, 50).data.size());
  CHECK(integral(H) == doctest::Approx(1.0));
}

TEST_CASE("histo::entropy and save") {
  std::vector<double> v;
  for (int i = 0; i < 100; i++) v.push_back(i);
  histo H = histo::histoNumBins(v, 10);
  CHECK(H.entropyShannon() == doctest::Approx(1.0)); // log10 of the number of bins
  H.save("histo_test.txt");
  std::ifstream in("histo_test.txt");
  double x, p, w;
  size_t n = 0;
  while (in >> x >> p >> w) {
    CHECK(p == doctest::Approx(0.1));
    n++;
  }
  CHECK(n == 10);
  in.close();
  std::remove("histo_test.txt");
  H.clear();
  CHECK(H.data.empty());
}

TEST_CASE("histo::pdfNumBinsRange ignores the values out of the range") {
  std::vector<double> v = {-50.0, -1.0, 0.0, 0.5, 1.5, 2.0, 3.0, 100.0};
  histo H               = histo::pdfNumBinsRange(v, 2, 0.0, 2.0);
  REQUIRE(H.data.size() == 2);
  CHECK(H.data[0].ProbDensity == doctest::Approx(0.5)); // 0.0 and 0.5
  CHECK(H.data[1].ProbDensity == doctest::Approx(0.5)); // 1.5 and 2.0
  std::vector<double> out = {-3.0, -2.0, 8.0};
  H                       = histo::pdfNumBinsRange(out, 2, 0.0, 2.0);
  CHECK(H.data[0].ProbDensity == 0.0);
  CHECK(H.data[1].ProbDensity == 0.0);
}
