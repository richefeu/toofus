#include "PeriodicNearestNeighbors.hpp"
#include <iostream>

int main() {
  std::vector<IdPoint> points; // the coordinates are in [0, 1[
  points.push_back(IdPoint(0, 0.02, 0.5, 0.5));
  points.push_back(IdPoint(1, 0.97, 0.5, 0.5)); // close to 0, across the boundary
  points.push_back(IdPoint(2, 0.50, 0.5, 0.5));

  PeriodicNearestNeighbors pnn(points, 10); // 10 x 10 x 10 cells
  auto neighbors = pnn.getNeighbors(0.1);   // not more than 1/10 here
  for (size_t i = 0; i < neighbors.size(); i++) {
    std::cout << "neighbors of " << i << ':';
    for (size_t j : neighbors[i]) std::cout << ' ' << j;
    std::cout << '\n';
  }
  return 0;
}
