#include "vectorPolarPlot.hpp"
#include <cmath>
#include <random>

int main() {
  // Orientations of contacts, more numerous along x
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  std::vector<vec2r> normals;
  while (normals.size() < 5000) {
    double a = 2.0 * M_PI * U(gen);
    if (2.0 * U(gen) < 1.0 + 0.5 * cos(2.0 * a)) normals.push_back(vec2r(cos(a), sin(a)));
  }
  AngularDistributionPlotter plotter(normals);
  plotter.generatePlot("polarplot.svg");
  return 0;
}
