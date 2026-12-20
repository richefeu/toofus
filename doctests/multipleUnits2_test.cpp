// see multipleUnits_test.cpp
#include "DeepNeuralNetwork.hpp"
#include "NeuralNetwork.hpp"
#include "fittingTools.hpp"
#include "periodicTools2D.hpp"

double fitInOtherUnit(std::vector<double> &x, std::vector<double> &y, std::vector<double> &params) {
  LSfit fit;
  return fit.run(x, y, params, "linear");
}
