#include "proximitySearch/SweepAndPrune_3D.hpp"
#include <iostream>

int main() {
  SweepAndPrune sap; // the bounds are integers
  sap.insertIntervals(0, 10, 0, 10, 0, 10, 0);
  sap.insertIntervals(8, 20, 5, 15, 0, 10, 1);
  sap.insertIntervals(30, 40, 0, 10, 0, 10, 2);
  sap.rebuild();
  for (auto &p : sap.getIntersections()) std::cout << p.first << " - " << p.second << '\n';

  sap.updateIntervals(2, 18, 28, 0, 10, 0, 10); // the box 2 has moved
  sap.rebuild();
  std::cout << "after the move:\n";
  for (auto &p : sap.getIntersections()) std::cout << p.first << " - " << p.second << '\n';
  return 0;
}
