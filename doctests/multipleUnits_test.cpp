// These headers are also included in multipleUnits2_test.cpp.
// The link fails if one of them defines something that is not inline
#include "DeepNeuralNetwork.hpp"
#include "NeuralNetwork.hpp"
#include "doctest.h"
#include "fittingTools.hpp"
#include "periodicTools2D.hpp"

double fitInOtherUnit(std::vector<double> &x, std::vector<double> &y, std::vector<double> &params);

TEST_CASE("fittingTools::the functions are found by their names") {
  std::vector<double> x = {0, 1, 2, 3, 4, 5}, y = {1, 3, 5, 7, 9, 11}, params;
  std::string name("linear"); // not the address of the literal used as key
  LSfit fit;
  CHECK(fit.run(x, y, params, name.c_str()) == doctest::Approx(0.0));
  CHECK(params[0] == doctest::Approx(1.0));
  CHECK(params[1] == doctest::Approx(2.0));
  std::vector<double> params2;
  CHECK(fit.run(x, y, params2, "poly2") == doctest::Approx(0.0)); // the same object can be used again
  REQUIRE(params2.size() == 3);
  CHECK_THROWS_AS(fit.run(x, y, params, "unknown"), std::out_of_range);

  std::vector<double> params3;
  CHECK(fitInOtherUnit(x, y, params3) == doctest::Approx(0.0));
}

TEST_CASE("DANN::average error") {
  DANN net({2, 3, 1});
  CHECK(net.getRecentAverageError() == 0.0);
  net.feedForward({0.5, -0.5});
  net.backProp({0.3});
  CHECK(std::isfinite(net.getRecentAverageError()));
  CHECK(net.getRecentAverageError() <= net.getCurrentError());
}

TEST_CASE("NeuralNetwork::learning") {
  NeuralNetwork nn(1, 4, 1, 0.5);
  cvector in = {0.7}, target = {0.2}, out(1);
  for (int i = 0; i < 2000; i++) nn.train(in, target);
  nn.query(in, out);
  CHECK(out[0] == doctest::Approx(0.2).epsilon(0.01));
}
