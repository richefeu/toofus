#include "DeepNeuralNetwork.hpp"
#include <iostream>

int main() {
  srand(2);
  Neuron::setLearningRate(0.1);
  Neuron::setMomentum(0.5);
  Neuron::setActivation("none", OUTPUT_LAYER);
  DANN nn({1, 8, 8, 1}); // the number of neurons in each layer

  // Learn y = x^2 on [-1, 1]
  for (int i = 0; i < 100000; i++) {
    double x = 2.0 * rand() / RAND_MAX - 1.0;
    nn.feedForward({x});
    nn.backProp({x * x});
  }

  // Save the trained network, and read it again (in another program, usually)
  nn.save("build/net.txt");
  DANN trained;
  if (!trained.load("build/net.txt")) return 1;

  std::vector<double> y;
  for (double x : {-0.8, 0.0, 0.5}) {
    trained.feedForward({x});
    trained.getResults(y);
    std::cout << "x = " << x << ", error < 0.05: " << (fabs(y[0] - x * x) < 0.05 ? "yes" : "no") << '\n';
  }
  return 0;
}
