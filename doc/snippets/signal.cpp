#include "qgauss.hpp"
#include "signalStat.hpp"
#include <iostream>

int main() {
  std::vector<double> t, y;
  signalStat::WeierstrassFunction(2.0, 0.5, 0.0, 1.0, 100, t, y);
  std::vector<std::pair<int, int>> graph;
  signalStat::visibilityGraphFast(t, y, graph);
  std::cout << t.size() << " points, " << graph.size() << " links in the visibility graph\n";

  QGaussian q(1.5, 1.0); // q, beta
  std::cout << "pdf(0) = " << q(0.0) << ", cdf(0) = " << q.get_integrated_value(0.0) << '\n';
  return 0;
}
