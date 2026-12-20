#include "DeepNeuralNetwork.hpp"
#include "NeuralNetwork.hpp"
#include "doctest.h"

#include <cstdio>

TEST_CASE("NeuralNetwork::matrix tools") {
  cmatrix A = {{1, 2}, {3, 4}, {5, 6}}, B = cmatrix_create(3, 2), none;
  cvector x = {1, -1}, y = {1, 1, 1};
  CHECK(cmatrix_mult(A, x) == cvector({-1, -1, -1}));
  cmatrix_add_inplace(B, A);
  CHECK(B == A);
  cvector r = cmatrix_mult(A, x);
  cvector_add_inplace(r, y);
  CHECK(r == cvector({0, 0, 0}));
  CHECK(cvector_substract(y, y) == cvector({0, 0, 0}));
  size_t rows = 5, cols = 5;
  cmatrix_getSizes(none, rows, cols); // was reading none[0]
  CHECK(rows == 0);
  CHECK(cols == 0);
  cmatrix_randomize_inplace(B, 2.0, 3.0);
  cvector_randomize_inplace(y, 2.0, 3.0);
  CHECK((B[2][1] >= 2.0 && B[2][1] <= 3.0));
  CHECK((y[0] >= 2.0 && y[0] <= 3.0));
}

TEST_CASE("NeuralNetwork::activators") {
  for (double v : {-0.9, -0.2, 0.3, 0.8}) {
    CHECK(invSigmoid(sigmoid(v)) == doctest::Approx(v));
    CHECK(invTanh(Tanh(v)) == doctest::Approx(v));
    CHECK(invIdentity(identity(v)) == v);
    const double h = 1e-6;
    CHECK(dsigmoid(sigmoid(v)) == doctest::Approx((sigmoid(v + h) - sigmoid(v - h)) / (2 * h)));
    CHECK(dBinary(v) == doctest::Approx((binary(v + h) - binary(v - h)) / (2 * h)));
    CHECK(dReLU(v) == doctest::Approx((reLU(v + h) - reLU(v - h)) / (2 * h)));
  }
  CHECK(binary(-3.0) == 0.0);
  CHECK(binary(3.0) == 1.0);
}

TEST_CASE("NeuralNetwork::save and load") {
  const char *name = "neural_test.txt";
  for (int id :
       {SIGMOID_ACTIVATOR_ID, TANH_ACTIVATOR_ID, BINARY_STEP_ACTIVATOR_ID, IDENTITY_ACTIVATOR_ID, RELU_ACTIVATOR_ID}) {
    NeuralNetwork nn(2, 5, 2, 0.1, id);
    cvector in = {0.3, -0.4}, target = {0.2, 0.6}, out(2), out2(2);
    for (int i = 0; i < 10; i++) nn.train(in, target);
    nn.save(name);
    NeuralNetwork loaded(name);
    CHECK(loaded.activatorId == id);
    nn.query(in, out);
    loaded.query(in, out2);
    for (int i = 0; i < 2; i++) CHECK(out2[i] == doctest::Approx(out[i]).epsilon(1e-4));
  }
  std::remove(name);
}

TEST_CASE("NeuralNetwork::backQuery") {
  for (int id :
       {SIGMOID_ACTIVATOR_ID, TANH_ACTIVATOR_ID, BINARY_STEP_ACTIVATOR_ID, IDENTITY_ACTIVATOR_ID, RELU_ACTIVATOR_ID}) {
    CAPTURE(id);
    NeuralNetwork nn(3, 6, 2, 0.1, id);
    // some outputs that can be reached
    cvector in = {0.3, -0.4, 0.2}, wanted(2), found, out(2);
    nn.query(in, wanted);
    double error = nn.backQuery(wanted, found);
    REQUIRE(found.size() == 3);
    CHECK(error < 1e-8);
    nn.query(found, out);
    for (int i = 0; i < 2; i++) CHECK(out[i] == doctest::Approx(wanted[i]));

    // the solution does not move if it is given
    cvector same = in;
    CHECK(nn.backQuery(wanted, same) < 1e-10);
    CHECK(same == in);
  }

  // not reachable: the remaining distance tells it
  NeuralNetwork nn(2, 4, 1, 0.1);
  cvector wanted = {1.5}, found, bad(3);
  CHECK(nn.backQuery(wanted, found) >= 0.5);
  CHECK(nn.backQuery(bad, found) == -1.0);
  CHECK(invBinary(binary(0.4)) == doctest::Approx(0.4));
}

TEST_CASE("DANN::learning a linear function") {
  srand(1);
  Neuron::setWeightinitialization("unif[-1..1]");
  DANN::setAverageSmoothingFactor(50.0);
  DANN net({2, 4, 1});
  std::vector<double> res;
  for (int i = 0; i < 20000; i++) {
    double x = rand() / (double)RAND_MAX, y = rand() / (double)RAND_MAX;
    net.feedForward({x, y});
    net.backProp({0.5 * x - 0.3 * y});
  }
  CHECK(net.getRecentAverageError() < 0.05);
  net.feedForward({0.4, 0.6});
  net.getResults(res);
  REQUIRE(res.size() == 1);
  CHECK(std::fabs(res[0] - 0.02) < 0.05);
  CHECK(net.getLastLayer()->size() == 2); // with the bias
  Neuron::setWeightinitialization("unif[0..1]");
  DANN::setAverageSmoothingFactor(100.0);
}

TEST_CASE("Neuron::activation functions") {
  struct {
    const char *name;
    std::function<double(double)> func;
  } cases[] = {{"ReLU", [](double x) { return x < 0.0 ? 0.0 : x; }},
               {"LReLU", [](double x) { return x < 0.0 ? 0.1 * x : x; }},
               {"ELU", [](double x) { return x < 0.0 ? 0.5 * (std::exp(x) - 1.0) : x; }},
               {"tanh", [](double x) { return std::tanh(x); }},
               {"sigmoid", [](double x) { return 1.0 / (1.0 + std::exp(-x)); }}};
  DANN::setBias(0.0);
  Neuron::setOutputLayerActivationFunctionParameter(0.5);
  for (auto &c : cases) {
    CAPTURE(c.name);
    DANN net({1, 1});
    for (double x : {-2.0, 1.5}) {
      std::vector<double> sum, res;
      Neuron::setActivation("none", OUTPUT_LAYER);
      net.feedForward({x});
      net.getResults(sum);
      Neuron::setActivation(c.name, OUTPUT_LAYER);
      net.feedForward({x});
      net.getResults(res);
      CHECK(res[0] == doctest::Approx(c.func(sum[0])));
    }
  }
  // default values
  DANN::setBias(1.0);
  Neuron::setOutputLayerActivationFunctionParameter(0.0);
  Neuron::setActivation("none", OUTPUT_LAYER);
}
