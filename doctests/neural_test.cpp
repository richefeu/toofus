#include "DeepNeuralNetwork.hpp"
#include "NeuralNetwork.hpp"
#include "doctest.h"

#include <cstdio>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>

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
    CHECK(dTanh(Tanh(v)) == doctest::Approx((Tanh(v + h) - Tanh(v - h)) / (2 * h)));
    CHECK(dBinary(binary(v)) == doctest::Approx((binary(v + h) - binary(v - h)) / (2 * h)));
    CHECK(dReLU(reLU(v)) == doctest::Approx((reLU(v + h) - reLU(v - h)) / (2 * h)));
  }
  // in the flat parts
  CHECK(dBinary(binary(-3.0)) == 0.0);
  CHECK(dBinary(binary(3.0)) == 0.0);
  CHECK(dReLU(reLU(-3.0)) == 0.0);
  CHECK(binary(-3.0) == 0.0);
  CHECK(binary(3.0) == 1.0);
}

// The corrections of the weights have to be -learnRate * dE/dw, with E = 1/2 sum (target - output)^2
TEST_CASE("NeuralNetwork::train follows the gradient") {
  for (int id :
       {SIGMOID_ACTIVATOR_ID, TANH_ACTIVATOR_ID, BINARY_STEP_ACTIVATOR_ID, IDENTITY_ACTIVATOR_ID, RELU_ACTIVATOR_ID}) {
    CAPTURE(id);
    // The random numbers depend on the system, and all the neurons can be in a flat part (ReLU): so, several networks
    double biggest = 0.0;
    for (unsigned seed = 1; seed <= 10; seed++) {
      CAPTURE(seed);
      srand(seed);
      NeuralNetwork nn(3, 6, 2, 1.0, id);
      cvector in = {0.9, -1.4, 0.7}, target = {0.2, 0.6};
      auto energy = [&](NeuralNetwork &net) {
        cvector out(2);
        net.query(in, out);
        return 0.5 * ((target[0] - out[0]) * (target[0] - out[0]) + (target[1] - out[1]) * (target[1] - out[1]));
      };
      auto parameters = [](NeuralNetwork &net) {
        std::vector<double *> p;
        for (auto &row : net.W_ih)
          for (auto &w : row) p.push_back(&w);
        for (auto &row : net.W_ho)
          for (auto &w : row) p.push_back(&w);
        for (auto &b : net.bias_h) p.push_back(&b);
        for (auto &b : net.bias_o) p.push_back(&b);
        return p;
      };
      NeuralNetwork trained = nn, moved = nn;
      trained.train(in, target);
      auto p0 = parameters(nn), p1 = parameters(trained), pm = parameters(moved);
      double worst   = 0.0;
      const double h = 1e-5;
      for (size_t k = 0; k < p0.size(); k++) {
        *pm[k]    = *p0[k] + h;
        double ep = energy(moved);
        *pm[k]    = *p0[k] - h;
        double em = energy(moved);
        *pm[k]    = *p0[k];
        double g  = (ep - em) / (2.0 * h);
        worst     = std::max(worst, std::fabs((*p1[k] - *p0[k]) + g));
        biggest   = std::max(biggest, std::fabs(g));
      }
      CHECK(worst < 1e-7);
    }
    CHECK(biggest > 1e-3);
  }
}

TEST_CASE("NeuralNetwork::initial weights") {
  srand(1);
  NeuralNetwork a(4, 4, 4, 0.1), b(4, 4, 4, 0.1);
  srand(1);
  NeuralNetwork c(4, 4, 4, 0.1);
  CHECK(a.W_ih != a.W_ho); // they were the same numbers
  CHECK(a.W_ih[0] != a.bias_h);
  CHECK(a.W_ih != b.W_ih);
  CHECK(a.W_ih == c.W_ih); // srand makes it reproducible
}

TEST_CASE("NeuralNetwork::file that can't be read") {
  NeuralNetwork nn("this_file_does_not_exist.txt");
  CHECK(nn.nbInputs == 0);
  CHECK(nn.W_ih.empty());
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
    for (int i = 0; i < 2; i++) CHECK(out2[i] == out[i]); // all the digits are saved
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
  Neuron::setOutputLayerActivationFunctionParameter(1.0);
  Neuron::setActivation("none", OUTPUT_LAYER);
}

// Same network as DANN, written naively. It is trained with a gradient that is computed by finite differences
struct NaiveNetwork {
  typedef std::function<double(double)> func;
  std::vector<unsigned> topology;
  std::vector<double> w;
  func hidden, output;
  bool softmax{false};

  // The weights are drawn in the same order as in DANN
  NaiveNetwork(const std::vector<unsigned> &t, func h, func o) : topology(t), hidden(h), output(o) {
    for (size_t l = 0; l + 1 < t.size(); l++)
      for (unsigned n = 0; n < (t[l] + 1) * t[l + 1]; n++) w.push_back(2.0 * (rand() / double(RAND_MAX) - 0.5));
  }
  std::vector<double> run(const std::vector<double> &in) const {
    std::vector<double> x = in;
    size_t first          = 0;
    for (size_t l = 0; l + 1 < topology.size(); l++) {
      x.push_back(1.0); // bias
      const unsigned nout = topology[l + 1];
      std::vector<double> y(nout, 0.0);
      for (size_t i = 0; i < x.size(); i++)
        for (unsigned j = 0; j < nout; j++) y[j] += x[i] * w[first + i * nout + j];
      first += x.size() * nout;
      for (double &v : y) v = (l + 2 == topology.size()) ? output(v) : hidden(v);
      x = y;
    }
    if (softmax) {
      double sum = 0.0;
      for (double &v : x) sum += (v = std::exp(v));
      for (double &v : x) v /= sum;
    }
    return x;
  }
  double cost(const std::vector<double> &in, const std::vector<double> &target) const {
    std::vector<double> y = run(in);
    double E              = 0.0;
    for (size_t i = 0; i < y.size(); i++)
      E += softmax ? -target[i] * std::log(y[i]) : 0.5 * (target[i] - y[i]) * (target[i] - y[i]);
    return E;
  }
  void train(const std::vector<double> &in, const std::vector<double> &target, double eta) {
    std::vector<double> g(w.size());
    const double h = 1e-5;
    for (size_t k = 0; k < w.size(); k++) {
      const double w0 = w[k];
      w[k]            = w0 + h;
      g[k]            = cost(in, target);
      w[k]            = w0 - h;
      g[k]            = (g[k] - cost(in, target)) / (2.0 * h);
      w[k]            = w0;
    }
    for (size_t k = 0; k < w.size(); k++) w[k] -= eta * g[k];
  }
};

TEST_CASE("DANN::backProp follows the gradient") {
  struct {
    const char *name;
    std::function<double(double)> func;
  } cases[] = {{"none", [](double x) { return x; }},
               {"ReLU", [](double x) { return x < 0.0 ? 0.0 : x; }},
               {"LReLU", [](double x) { return x < 0.0 ? 0.1 * x : x; }},
               {"ELU", [](double x) { return x < 0.0 ? 0.7 * (std::exp(x) - 1.0) : x; }},
               {"tanh", [](double x) { return std::tanh(x); }},
               {"sigmoid", [](double x) { return 1.0 / (1.0 + std::exp(-x)); }},
               {"softmax", [](double x) { return x; }}};
  const std::vector<unsigned> topology = {2, 5, 4, 3};
  const std::vector<double> in = {0.8, -0.6}, target = {0.2, 0.7, 0.1};
  Neuron::setWeightinitialization("unif[-1..1]");
  Neuron::setLearningRate(0.02);
  Neuron::setMomentum(0.0);
  Neuron::setHiddenLayerActivationFunctionParameter(0.7);
  Neuron::setOutputLayerActivationFunctionParameter(0.7);
  for (auto &c : cases) {
    CAPTURE(c.name);
    const bool softmax = std::string(c.name) == "softmax";
    for (unsigned seed = 1; seed <= 5; seed++) {
      CAPTURE(seed);
      srand(seed);
      DANN net(topology);
      srand(seed);
      NaiveNetwork ref(topology, softmax ? cases[4].func : c.func, c.func);
      ref.softmax = softmax;
      Neuron::setActivation(softmax ? "tanh" : c.name, HIDDEN_LAYERS);
      Neuron::setActivation(c.name, OUTPUT_LAYER, net.getLastLayer());
      std::vector<double> y;
      for (int step = 0; step < 5; step++) {
        net.feedForward(in);
        net.getResults(y);
        std::vector<double> yref = ref.run(in);
        for (int i = 0; i < 3; i++) CHECK(std::fabs(y[i] - yref[i]) < 1e-6 * (1.0 + std::fabs(yref[i])));
        net.backProp(target);
        ref.train(in, target, 0.02);
      }
    }
  }
  // default values
  Neuron::setActivation("tanh", HIDDEN_LAYERS);
  Neuron::setActivation("none", OUTPUT_LAYER);
  Neuron::setHiddenLayerActivationFunctionParameter(1.0);
  Neuron::setOutputLayerActivationFunctionParameter(1.0);
  Neuron::setLearningRate(0.1);
  Neuron::setMomentum(0.5);
  Neuron::setWeightinitialization("unif[0..1]");
}

TEST_CASE("Neuron::an unknown activation function changes nothing") {
  DANN net({1, 2, 1});
  std::vector<double> before, after;
  net.feedForward({0.3});
  net.getResults(before);
  Neuron::setActivation("Tanh");
  Neuron::setActivation("softmax", HIDDEN_LAYERS); // only for the output layer
  net.feedForward({0.3});
  net.getResults(after);
  CHECK(before == after);
}

static void defaultActivations() {
  Neuron::setActivation("tanh", HIDDEN_LAYERS);
  Neuron::setActivation("none", OUTPUT_LAYER);
  Neuron::setHiddenLayerActivationFunctionParameter(1.0);
  Neuron::setOutputLayerActivationFunctionParameter(1.0);
}

static std::vector<double> answer(DANN &net, const std::vector<double> &in) {
  std::vector<double> y;
  net.feedForward(in);
  net.getResults(y);
  return y;
}

TEST_CASE("DANN::save and load give exactly the same network") {
  const std::vector<double> in = {0.3, -0.7}, target = {0.2, 0.5, 0.3};
  for (const char *hidden : {"ReLU", "LReLU", "ELU", "tanh", "sigmoid", "none"}) {
    for (const char *output : {"ELU", "tanh", "softmax", "none"}) {
      CAPTURE(hidden);
      CAPTURE(output);
      Neuron::setHiddenLayerActivationFunctionParameter(0.6);
      Neuron::setOutputLayerActivationFunctionParameter(0.8);
      Neuron::setActivation(hidden, HIDDEN_LAYERS);
      Neuron::setActivation(output, OUTPUT_LAYER);
      Neuron::setLearningRate(0.01);
      Neuron::setMomentum(0.0); // the last changes of the weights are not saved
      DANN::setBias(0.9);
      DANN net({2, 4, 5, 3});
      DANN::setBias(1.0);
      for (int i = 0; i < 10; i++) {
        net.feedForward(in);
        net.backProp(target);
      }
      const std::vector<double> before = answer(net, in);
      std::stringstream file;
      REQUIRE(net.save(file));

      defaultActivations(); // load has to bring the right ones back
      DANN cpy;
      srand(5);
      const int r = rand();
      srand(5);
      REQUIRE(cpy.load(file));
      CHECK(rand() == r); // the random numbers of the application are not disturbed
      CHECK(answer(cpy, in) == before);

      // the training can go on
      net.feedForward(in);
      net.backProp(target);
      cpy.feedForward(in);
      cpy.backProp(target);
      CHECK(answer(cpy, in) == answer(net, in));
    }
  }
  defaultActivations();
  Neuron::setLearningRate(0.1);
  Neuron::setMomentum(0.5);
}

TEST_CASE("DANN::load refuses a bad file and changes nothing") {
  const char *name = "dann_test.txt";
  DANN net({1, 3, 2}), other({2, 2, 1});
  REQUIRE(net.save(name));
  std::ifstream is(name);
  const std::string text((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
  is.close();
  std::remove(name);

  const std::vector<double> before = answer(other, {0.1, 0.2});
  CHECK_FALSE(other.load(name)); // it does not exist anymore
  CHECK_FALSE(other.save("a/folder/that/does/not/exist/net.txt"));
  CHECK_FALSE(DANN().save(name));
  // the file is cut, anywhere
  for (size_t length = 0; length + 1 < text.size(); length++) {
    CAPTURE(length);
    std::istringstream cut(text.substr(0, length));
    CHECK_FALSE(other.load(cut));
  }
  const char *changes[][2] = {
      {"DANN 1", "DANN 2"}, {"topology 3 1", "topology 3 -1"}, {"topology 3 1", "topology 3 999999999"},
      {"tanh", "tanhh"},    {"hidden tanh", "hidden softmax"}, {"weights", "weights x"}};
  for (auto &c : changes) {
    CAPTURE(c[1]);
    std::string bad = text;
    REQUIRE(bad.find(c[0]) != std::string::npos);
    bad.replace(bad.find(c[0]), std::string(c[0]).size(), c[1]);
    std::istringstream file(bad);
    CHECK_FALSE(other.load(file));
  }
  CHECK(answer(other, {0.1, 0.2}) == before);
  std::istringstream good(text);
  CHECK(other.load(good));
  CHECK(answer(other, {0.4}) == answer(net, {0.4}));

  // a training that exploded
  net.feedForward({0.5});
  net.backProp({std::nan(""), 0.0});
  std::ostringstream os;
  CHECK_FALSE(net.save(os));
  CHECK(os.str().empty());
}

TEST_CASE("DANN::save and load with the functions of the user") {
  auto f = [](double x) { return x / (1.0 + std::fabs(x)); };
  auto d = [](double y) { return (1.0 - std::fabs(y)) * (1.0 - std::fabs(y)); };
  Neuron::setHiddenLayerActivation(f, d);
  DANN net({1, 3, 1}), cpy;
  const std::vector<double> before = answer(net, {0.4});
  std::stringstream file;
  REQUIRE(net.save(file));
  CHECK(file.str().find("hidden custom") != std::string::npos);
  REQUIRE(cpy.load(file)); // the current function is kept
  CHECK(answer(cpy, {0.4}) == before);
  defaultActivations();
}
