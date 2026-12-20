// STATUS: [ ] STABLE  [ ] EXPERIMENTAL  [x] DRAFT

// Copyright (C) <vincent.richefeu@3sr-grenoble.fr>
//
// This file is part of TOOFUS (TOols OFten USued)
//
// It can not be copied and/or distributed without the express
// permission of the authors.
// It is coded for academic purposes.
//
// Note
// Without a license, the code is copyrighted by default.
// People can read the code, but they have no legal right to use it.
// To use the code, you must contact the author directly and ask permission.
//
// This is a stand-alone header file that implement a Deep Neural Network

#ifndef DEEPNEURALNETWORK_HPP
#define DEEPNEURALNETWORK_HPP

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <vector>

#define HIDDEN_LAYERS 0
#define OUTPUT_LAYER 1

// The static members can be defined in several compilation units only since c++17.
// With an older standard, the header has to be included in a single .cpp file
#if __cplusplus >= 201703L
#define DANN_INLINE_VAR inline
#else
#define DANN_INLINE_VAR
#endif

struct Connection {
  double weight;
  double deltaWeight;
  Connection() : weight(0.0), deltaWeight(0.0) {}
};

class Neuron;
typedef std::vector<Neuron> Layer;

// ***************************
// ********* NEURON **********
// ***************************
class Neuron {
  friend class DANN; // DANN::save and DANN::load need the weights

public:
  Neuron(unsigned numOutputs, unsigned myIndex) {
    for (unsigned c = 0; c < numOutputs; ++c) {
      m_outputWeights.push_back(Connection());
      m_outputWeights.back().weight = randomWeight();
    }

    m_myIndex = myIndex;
  }

  void setOutputVal(double val) {
    m_outputVal = val;
  }
  double getOutputVal() const {
    return m_outputVal;
  }

  /**
   * \brief Feed forward the output of the previous layer to calculate the current
   *        neuron's output.
   *
   * \param[in] prevLayer The layer of neurons that sends output to this neuron.
   * \param[in] isLastLayer Whether this neuron is in the output layer.
   */
  void feedForward(const Layer &prevLayer, bool isLastLayer = false) {
    double sum = 0.0;

    for (unsigned n = 0; n < prevLayer.size(); ++n) {
      sum += prevLayer[n].getOutputVal() * prevLayer[n].m_outputWeights[m_myIndex].weight;
    }

    if (isLastLayer == true) {
      m_outputVal = Neuron::outputLayerActivationFunction(sum);
    } else {
      m_outputVal = Neuron::hiddenLayerActivationFunction(sum);
    }
  }

  /**
   * \brief Calculate the gradient of the cost function with respect to the output
   *        of this neuron.
   *
   * \param[in] targetVal The target output of this neuron.
   */
  void calcOutputGradients(double targetVal) {
    double delta = targetVal - m_outputVal;
    m_gradient   = delta * Neuron::outputLayerActivationFunctionDerivative(m_outputVal);
  }

  /**
   * \brief Calculate the gradient of the cost function with respect to the output
   *        of this neuron in a hidden layer.
   *
   * \param[in] nextLayer The layer of neurons that this neuron sends output to.
   */
  void calcHiddenGradients(const Layer &nextLayer) {
    double dow = sumDOW(nextLayer);
    m_gradient = dow * Neuron::hiddenLayerActivationFunctionDerivative(m_outputVal);
  }

  /**
   * \brief Update the input weights of the neuron based on the gradients.
   *
   * This function adjusts the weights of the connections from the previous
   * layer to this neuron. It uses the gradient calculated during backpropagation
   * to determine how much to change each weight.
   *
   * \param[in,out] prevLayer The layer of neurons that provides input to this neuron.
   *                          The weights of these neurons will be updated.
   */
  void updateInputWeights(Layer &prevLayer) {
    for (unsigned n = 0; n < prevLayer.size(); ++n) {
      Neuron &neuron        = prevLayer[n];
      double oldDeltaWeight = neuron.m_outputWeights[m_myIndex].deltaWeight;

      double newDeltaWeight = eta * neuron.getOutputVal() * m_gradient + alpha * oldDeltaWeight;

      neuron.m_outputWeights[m_myIndex].deltaWeight = newDeltaWeight;
      neuron.m_outputWeights[m_myIndex].weight += newDeltaWeight;
    }
  }

  // overall net learning rate, [0.0..1.0]
  static void setLearningRate(double Eta) {
    if (Eta >= 0.0 && Eta <= 1.0) {
      Neuron::eta = Eta;
    } else {
      std::cerr << "Learning rate must be in the range [0.0 .. 1.0]\n";
    }
  }

  // momentum, multiplier of last deltaWeight, [0.0..1.0]
  static void setMomentum(double Mom) {
    if (Mom >= 0.0 && Mom <= 1.0) {
      Neuron::alpha = Mom;
    } else {
      std::cerr << "Momentum must be in the range [0.0 .. 1.0]\n";
    }
  }

  /*
   * Beware: the derivative is a function of the ACTIVATED value y = func(x), not of x.
   * Example:

    Neuron::setHiddenLayerActivation(
      [](double x) -> double {return tanh(x);},
      [](double y) -> double {return 1.0 - y * y;}
    );

  */
  static void setHiddenLayerActivation(std::function<double(double)> func,
                                       std::function<double(double)> funcDerivative) {
    hiddenLayerActivationFunction           = func;
    hiddenLayerActivationFunctionDerivative = funcDerivative;
    hiddenLayerActivationName               = "custom";
  }

  static void setOutputLayerActivation(std::function<double(double)> func,
                                       std::function<double(double)> funcDerivative) {
    outputLayerActivationFunction           = func;
    outputLayerActivationFunctionDerivative = funcDerivative;
    outputLayerSoftmax                      = false;
    outputLayerActivationName               = "custom";
  }

  /*
   * Example:
     Neuron::setActivation("ReLU", HIDDEN_LAYERS);

   * The names are ReLU, LReLU, ELU, tanh, sigmoid, none, and softmax (output layer only).
   * The cost that is minimized is 1/2 * sum (target - output)^2, except with softmax: it is then the cross-entropy
   * -sum target * log(output), and the sum of the targets has to be 1.
   * The last parameter is not used anymore (it was needed by softmax).
  */
  static void setActivation(std::string activationName, int hiddenOrOutput = HIDDEN_LAYERS,
                            Layer * /*outputLayer*/ = nullptr) {

    std::function<double(double)> Function;
    std::function<double(double)> FunctionDerivative; // function of the activated value
    double *param = nullptr;
    if (hiddenOrOutput == HIDDEN_LAYERS) {
      param = &(Neuron::hiddenLayerActivationFunctionParameter);
    } else if (hiddenOrOutput == OUTPUT_LAYER) {
      param = &(Neuron::outputLayerActivationFunctionParameter);
    }

    if (activationName == "ReLU") {
      Function           = [](double x) -> double { return std::max(0.0, x); };
      FunctionDerivative = [](double x) -> double {
        if (x > 0.0) { return 1.0; }
        return 0.0;
      };
    } else if (activationName == "LReLU") {
      Function           = [](double x) -> double { return std::max(0.1 * x, x); };
      FunctionDerivative = [](double x) -> double {
        if (x < 0.0) { return 0.1; }
        return 1.0;
      };
    } else if (activationName == "ELU") {
      assert(param != nullptr);
      Function = [param](double x) -> double {
        if (x < 0.0) { return *param * (exp(x) - 1.0); }
        return x;
      };
      FunctionDerivative = [param](double x) -> double {
        if (x > 0.0) return 1.0;
        return x + *param;
      };
    } else if (activationName == "softmax") {
      if (hiddenOrOutput != OUTPUT_LAYER) {
        std::cerr << "@Neuron::setActivation, softmax is only for the output layer\n";
        return;
      }
      // The exponentials are done in DANN::feedForward. With the cross-entropy, the gradient is (target - output)
      Function           = [](double x) -> double { return x; };
      FunctionDerivative = [](double) -> double { return 1.0; };
    } else if (activationName == "tanh") {
      Function           = [](double x) -> double { return tanh(x); };
      FunctionDerivative = [](double x) -> double { return 1.0 - x * x; };
    } else if (activationName == "sigmoid") {
      Function           = [](double x) -> double { return 1.0 / (1.0 + exp(-x)); };
      FunctionDerivative = [](double x) -> double { return x * (1.0 - x); };
    } else if (activationName == "none") {
      Function           = [](double x) -> double { return x; };
      FunctionDerivative = [](double) -> double { return 1.0; };
    } else {
      std::cerr << "@Neuron::setActivation, unknown activation function: " << activationName << '\n';
      return;
    }

    if (hiddenOrOutput == HIDDEN_LAYERS) {
      Neuron::hiddenLayerActivationFunction           = Function;
      Neuron::hiddenLayerActivationFunctionDerivative = FunctionDerivative;
      Neuron::hiddenLayerActivationName               = activationName;
    } else if (hiddenOrOutput == OUTPUT_LAYER) {
      Neuron::outputLayerActivationFunction           = Function;
      Neuron::outputLayerActivationFunctionDerivative = FunctionDerivative;
      Neuron::outputLayerSoftmax                      = (activationName == "softmax");
      Neuron::outputLayerActivationName               = activationName;
    }
  }

  /// Softmax involves all the neurons of the output layer, so it is applied by DANN::feedForward
  static bool isOutputLayerSoftmax() {
    return Neuron::outputLayerSoftmax;
  }

  static void setWeightinitialization(double range, double shift) {
    Neuron::weightInitMultiplier = range;
    Neuron::weightInitShift      = shift;
  }

  static void setWeightinitialization(std::string model) {
    if (model == "unif[0..1]") {
      Neuron::weightInitMultiplier = 1.0;
      Neuron::weightInitShift      = 0.0;
    } else if (model == "unif[-1..1]") {
      Neuron::weightInitMultiplier = 2.0;
      Neuron::weightInitShift      = 0.5;
    }
  }

  static void setHiddenLayerActivationFunctionParameter(double value) {
    Neuron::hiddenLayerActivationFunctionParameter = value;
  }

  static void setOutputLayerActivationFunctionParameter(double value) {
    Neuron::outputLayerActivationFunctionParameter = value;
  }

private:
  static double eta;
  static double alpha;

  static double hiddenLayerActivationFunctionParameter;
  static double outputLayerActivationFunctionParameter;
  static std::function<double(double)> hiddenLayerActivationFunction;
  static std::function<double(double)> hiddenLayerActivationFunctionDerivative;
  static std::function<double(double)> outputLayerActivationFunction;
  static std::function<double(double)> outputLayerActivationFunctionDerivative;
  static bool outputLayerSoftmax;
  static std::string hiddenLayerActivationName; // "custom" for the functions given by the user
  static std::string outputLayerActivationName;

  static double weightInitMultiplier;
  static double weightInitShift;
  static double randomWeight(void) {
    return weightInitMultiplier * (rand() / double(RAND_MAX) - weightInitShift);
  }

  double sumDOW(const Layer &nextLayer) const {
    double sum = 0.0;

    for (unsigned n = 0; n < nextLayer.size() - 1; ++n) { sum += m_outputWeights[n].weight * nextLayer[n].m_gradient; }

    return sum;
  }

  double m_outputVal{0.0};
  std::vector<Connection> m_outputWeights;
  unsigned m_myIndex;
  double m_gradient{0.0};
};

// default activation functions (and derivatives)
// hidden layers = tanh
// output layer = none (linear)
DANN_INLINE_VAR std::function<double(double)> Neuron::hiddenLayerActivationFunction = [](double x) -> double {
  return tanh(x);
};
DANN_INLINE_VAR std::function<double(double)> Neuron::hiddenLayerActivationFunctionDerivative = [](double x) -> double {
  return 1.0 - x * x;
};
DANN_INLINE_VAR std::function<double(double)> Neuron::outputLayerActivationFunction = [](double x) -> double {
  return x;
};
DANN_INLINE_VAR std::function<double(double)> Neuron::outputLayerActivationFunctionDerivative = [](double) -> double {
  return 1.0;
};
DANN_INLINE_VAR bool Neuron::outputLayerSoftmax               = false;
DANN_INLINE_VAR std::string Neuron::hiddenLayerActivationName = "tanh";
DANN_INLINE_VAR std::string Neuron::outputLayerActivationName = "none";

DANN_INLINE_VAR double Neuron::eta   = 0.1;
DANN_INLINE_VAR double Neuron::alpha = 0.5;

DANN_INLINE_VAR double Neuron::hiddenLayerActivationFunctionParameter = 1.0;
DANN_INLINE_VAR double Neuron::outputLayerActivationFunctionParameter = 1.0;

DANN_INLINE_VAR double Neuron::weightInitMultiplier = 1.0;
DANN_INLINE_VAR double Neuron::weightInitShift      = 0.0;

// ***********************************************************
// ********* DANN = DEEP ARTIFICIAL NEURAL NETWORK ***********
// ***********************************************************
class DANN {
public:
  /// An empty network, to be filled with load
  DANN() {}

  DANN(const std::vector<unsigned> &topology) {
    unsigned numLayers = topology.size();
    for (unsigned layerNum = 0; layerNum < numLayers; ++layerNum) {
      m_layers.push_back(Layer());
      unsigned numOutputs = (layerNum == topology.size() - 1) ? 0 : topology[layerNum + 1];

      for (unsigned neuronNum = 0; neuronNum <= topology[layerNum]; ++neuronNum) {
        m_layers.back().push_back(Neuron(numOutputs, neuronNum));
      }

      m_layers.back().back().setOutputVal(DANN::m_biasValue);
    }
  }

  void feedForward(const std::vector<double> &inputVals) {
    assert(!m_layers.empty());
    assert(inputVals.size() == m_layers[0].size() - 1);

    for (unsigned i = 0; i < inputVals.size(); ++i) { m_layers[0][i].setOutputVal(inputVals[i]); }

    for (unsigned layerNum = 1; layerNum < m_layers.size(); ++layerNum) {
      Layer &prevLayer = m_layers[layerNum - 1];
      bool isLastLayer = (layerNum == m_layers.size() - 1);
      for (unsigned n = 0; n < m_layers[layerNum].size() - 1; ++n) {
        m_layers[layerNum][n].feedForward(prevLayer, isLastLayer);
      }
    }

    if (Neuron::isOutputLayerSoftmax()) applySoftmax(m_layers.back());
  }

  void backProp(const std::vector<double> &targetVals) {
    Layer &outputLayer = m_layers.back();
    assert(targetVals.size() == outputLayer.size() - 1);
    m_error            = 0.0;

    for (unsigned n = 0; n < outputLayer.size() - 1; ++n) {
      double delta = targetVals[n] - outputLayer[n].getOutputVal();
      m_error += delta * delta;
    }
    m_error /= (double)(outputLayer.size() - 1); // get average error squared
    m_error = sqrt(m_error);                     // RMS

    m_recentAverageError =
        (m_recentAverageError * m_recentAverageSmoothingFactor + m_error) / (m_recentAverageSmoothingFactor + 1.0);

    for (unsigned n = 0; n < outputLayer.size() - 1; ++n) { outputLayer[n].calcOutputGradients(targetVals[n]); }

    for (unsigned layerNum = m_layers.size() - 2; layerNum > 0; --layerNum) {
      Layer &hiddenLayer = m_layers[layerNum];
      Layer &nextLayer   = m_layers[layerNum + 1];

      for (unsigned n = 0; n < hiddenLayer.size(); ++n) { hiddenLayer[n].calcHiddenGradients(nextLayer); }
    }

    for (unsigned layerNum = m_layers.size() - 1; layerNum > 0; --layerNum) {
      Layer &layer     = m_layers[layerNum];
      Layer &prevLayer = m_layers[layerNum - 1];

      for (unsigned n = 0; n < layer.size() - 1; ++n) { layer[n].updateInputWeights(prevLayer); }
    }
  }

  void getResults(std::vector<double> &resultVals) const {
    resultVals.clear();

    for (unsigned n = 0; n < m_layers.back().size() - 1; ++n) {
      resultVals.push_back(m_layers.back()[n].getOutputVal());
    }
  }

  Layer *getLastLayer() {
    return &(m_layers.back());
  }

  double getRecentAverageError() const {
    return m_recentAverageError;
  }
  double getCurrentError() const {
    return m_error;
  }

  /**
   * \brief Save the network in a text file: topology, bias, activation functions and weights (without any loss).
   *
   * The learning rate, the momentum and the last changes of the weights are not saved. The functions given by the user
   * (setHiddenLayerActivation, setOutputLayerActivation) can not be saved: only the word "custom" is written.
   *
   * \return false, with a message, if the file can not be written or if a weight is not a finite number.
   */
  bool save(const std::string &filename) const {
    std::ostringstream os; // nothing is written in the file if there is a problem
    if (!save(os)) return false;
    std::ofstream file(filename.c_str());
    file << os.str();
    file.close();
    if (!file) {
      std::cerr << "@DANN::save, cannot write " << filename << '\n';
      return false;
    }
    return true;
  }

  bool save(std::ostream &os) const {
    if (m_layers.empty()) {
      std::cerr << "@DANN::save, the network is empty\n";
      return false;
    }
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out.precision(std::numeric_limits<double>::max_digits10);
    out << "DANN 1\n"; // version of the format
    out << "topology " << m_layers.size();
    for (size_t l = 0; l < m_layers.size(); ++l) { out << ' ' << m_layers[l].size() - 1; }
    out << "\nbias " << m_layers[0].back().getOutputVal() << '\n';
    out << "hidden " << Neuron::hiddenLayerActivationName << ' ' << Neuron::hiddenLayerActivationFunctionParameter
        << '\n';
    out << "output " << Neuron::outputLayerActivationName << ' ' << Neuron::outputLayerActivationFunctionParameter
        << '\n';
    out << "weights\n"; // a line for each neuron (the last one of each layer is the bias)
    for (size_t l = 0; l + 1 < m_layers.size(); ++l) {
      for (size_t n = 0; n < m_layers[l].size(); ++n) {
        const std::vector<Connection> &connections = m_layers[l][n].m_outputWeights;
        for (size_t c = 0; c < connections.size(); ++c) {
          if (!std::isfinite(connections[c].weight)) {
            std::cerr << "@DANN::save, a weight is not a finite number (learning rate too big?)\n";
            return false;
          }
          out << (c == 0 ? "" : " ") << connections[c].weight;
        }
        out << '\n';
      }
    }
    out << "end\n";
    os << out.str();
    return bool(os);
  }

  /**
   * \brief Replace the network by the one of a file written by save.
   *
   * Beware: the activation functions are shared by all the networks, and they are set to those of the file. If they
   * were given by the user ("custom"), they have to be set again by the program: the current ones are kept, with a
   * message.
   *
   * \return false, with a message, if the file can not be read. The network and the settings are then unchanged.
   */
  bool load(const std::string &filename) {
    std::ifstream file(filename.c_str());
    if (!file) {
      std::cerr << "@DANN::load, cannot open " << filename << '\n';
      return false;
    }
    return load(file);
  }

  bool load(std::istream &stream) {
    const std::locale previous = stream.imbue(std::locale::classic());
    const bool ok              = read(stream);
    stream.imbue(previous);
    if (!ok) { std::cerr << "@DANN::load, this is not a complete file written by DANN::save\n"; }
    return ok;
  }

  static void setAverageSmoothingFactor(double factor) {
    DANN::m_recentAverageSmoothingFactor = factor;
  }
  static void setBias(double value) {
    DANN::m_biasValue = value;
  }

private:
  static bool isActivationName(const std::string &name, bool isOutputLayer) {
    return name == "ReLU" || name == "LReLU" || name == "ELU" || name == "tanh" || name == "sigmoid" ||
           name == "none" || name == "custom" || (isOutputLayer && name == "softmax");
  }

  // The network and the settings are modified only at the end, when everything has been read
  bool read(std::istream &is) {
    std::string word, hiddenName, outputName;
    int version   = 0;
    long nbLayers = 0;
    double bias = 0.0, hiddenParam = 0.0, outputParam = 0.0;
    if (!(is >> word >> version) || word != "DANN" || version != 1) return false;
    if (!(is >> word >> nbLayers) || word != "topology" || nbLayers < 1) return false;
    std::vector<size_t> topology;
    for (long l = 0; l < nbLayers; ++l) {
      long nb = 0;
      if (!(is >> nb) || nb < 1) return false;
      topology.push_back((size_t)nb);
    }
    if (!(is >> word >> bias) || word != "bias") return false;
    if (!(is >> word >> hiddenName >> hiddenParam) || word != "hidden") return false;
    if (!(is >> word >> outputName >> outputParam) || word != "output") return false;
    if (!isActivationName(hiddenName, false) || !isActivationName(outputName, true)) return false;
    if (!(is >> word) || word != "weights") return false;

    std::vector<Layer> layers;
    for (size_t l = 0; l < topology.size(); ++l) {
      const size_t nbOutputs = (l + 1 < topology.size()) ? topology[l + 1] : 0;
      layers.push_back(Layer());
      for (size_t n = 0; n <= topology[l]; ++n) {
        Neuron neuron(0, (unsigned)n); // without connection, so that rand() is not called
        for (size_t c = 0; c < nbOutputs; ++c) {
          Connection connection;
          if (!(is >> connection.weight)) return false;
          neuron.m_outputWeights.push_back(connection);
        }
        layers.back().push_back(neuron);
      }
      layers.back().back().setOutputVal(bias);
    }
    if (!(is >> word) || word != "end") return false;

    m_layers.swap(layers);
    m_error              = 0.0;
    m_recentAverageError = 0.0;
    if (hiddenName == "custom" || outputName == "custom") {
      std::cerr << "@DANN::load, this network uses activation functions given by the user: don't forget to set them\n";
    }
    if (hiddenName != "custom") {
      Neuron::setHiddenLayerActivationFunctionParameter(hiddenParam);
      Neuron::setActivation(hiddenName, HIDDEN_LAYERS);
    }
    if (outputName != "custom") {
      Neuron::setOutputLayerActivationFunctionParameter(outputParam);
      Neuron::setActivation(outputName, OUTPUT_LAYER);
    }
    return true;
  }

  static void applySoftmax(Layer &layer) {
    const size_t nb = layer.size() - 1; // without the bias
    if (nb == 0) return;
    // The biggest value is removed to avoid the overflow of exp
    double biggest = layer[0].getOutputVal();
    for (size_t n = 1; n < nb; ++n) { biggest = std::max(biggest, layer[n].getOutputVal()); }
    double sum = 0.0;
    for (size_t n = 0; n < nb; ++n) {
      layer[n].setOutputVal(exp(layer[n].getOutputVal() - biggest));
      sum += layer[n].getOutputVal();
    }
    for (size_t n = 0; n < nb; ++n) { layer[n].setOutputVal(layer[n].getOutputVal() / sum); }
  }

  std::vector<Layer> m_layers; // m_layers[layerNum][neuronNum]
  double m_error{0.0};
  double m_recentAverageError{0.0};
  static double m_recentAverageSmoothingFactor;
  static double m_biasValue;
};

DANN_INLINE_VAR double DANN::m_recentAverageSmoothingFactor = 100.0;
DANN_INLINE_VAR double DANN::m_biasValue                    = 1.0;

// ****************************************************

/*
class DANNData {
public:

  DANNData() {

  }


};
*/

#endif /* end of include guard: DEEPNEURALNETWORK_HPP */