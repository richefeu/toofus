// TUTORIAL 1: the life of a neural network in 5 steps.
//
// The network learns y = sin(3x) exp(-x/2) from noisy measurements. It never sees the formula, only the points.
// Build and run:  make run1

#include "DeepNeuralNetwork.hpp"

#include <cmath>
#include <cstdio>
#include <random>

static double truth(double x) {
  return sin(3.0 * x) * exp(-0.5 * x);
}

int main() {
  // STEP 1. Choose the settings. They are static: shared by all the networks of the program.
  srand(1);                                        // the initial weights are drawn with rand()
  Neuron::setWeightinitialization("unif[-1..1]");  // BEFORE the creation of the network
  Neuron::setActivation("tanh", HIDDEN_LAYERS);    // what makes the network able to bend
  Neuron::setActivation("none", OUTPUT_LAYER);     // linear output, to predict any real value
  Neuron::setMomentum(0.5);

  // STEP 2. Create the network: 1 input, two hidden layers of 16 neurons, 1 output.
  DANN net({1, 16, 16, 1});

  // STEP 3. Prepare the data. The inputs are scaled to be in [-1, 1]: this is the most useful thing to remember!
  const double xmax = 4.0;
  auto scaled       = [xmax](double x) { return 2.0 * x / xmax - 1.0; };
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> anyX(0.0, xmax);
  std::normal_distribution<double> noise(0.0, 0.05);
  std::vector<double> X(300), Y(300);
  for (size_t i = 0; i < X.size(); i++) {
    X[i] = anyX(gen);
    Y[i] = truth(X[i]) + noise(gen);
  }

  // STEP 4. Train. One step = feedForward (what do you think?) + backProp (here is what you should have said).
  const int nbSteps = 600000;
  for (int step = 0; step < nbSteps; step++) {
    Neuron::setLearningRate(0.02 * (1.0 - 0.95 * step / nbSteps)); // smaller and smaller steps
    size_t i = gen() % X.size();                                   // one measurement, in random order
    net.feedForward({scaled(X[i])});
    net.backProp({Y[i]});
    if (step % 100000 == 0) printf("step %6d   mean error %.3f\n", step, net.getRecentAverageError());
  }

  // STEP 5. Use it, on values that are not in the data.
  printf("\n   x     truth   network\n");
  std::vector<double> y;
  double sum = 0.0;
  int nb     = 0;
  for (double x = 0.05; x < xmax; x += 0.1, nb++) {
    net.feedForward({scaled(x)});
    net.getResults(y);
    sum += (y[0] - truth(x)) * (y[0] - truth(x));
    if (nb % 5 == 0) printf("%5.2f  %7.3f  %7.3f\n", x, truth(x), y[0]);
  }
  printf("\nRMS distance to the truth: %.3f (the noise of the measurements was 0.05)\n", sqrt(sum / nb));

  // STEP 6. Save it. Another program can use it without any training: this is what you need in a simulation.
  net.save("network.txt");
  DANN loaded;
  if (!loaded.load("network.txt")) return 1; // the activation functions are also set
  loaded.feedForward({scaled(1.0)});
  loaded.getResults(y);
  printf("The network read in network.txt: %.3f at x = 1 (truth: %.3f)\n", y[0], truth(1.0));
  return 0;
}
