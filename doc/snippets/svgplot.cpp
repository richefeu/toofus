#include "svgPlot.hpp"
#include <cmath>
#include <iostream>

int main() {
  std::vector<double> x, y;
  for (int i = 0; i <= 100; i++) {
    x.push_back(0.1 * i);
    y.push_back(exp(-0.3 * x.back()) * cos(3.0 * x.back()));
  }

  SVGPlot plot;
  plot.xlabel      = "time (s)";
  plot.ylabel      = "position (m)";
  plot.stepMarkers = 5; // a marker every 5 points
  plot.adjustRanges(x, y, 10, 5);
  plot.generate(x, y, "svgplot.svg");
  return 0;
}
