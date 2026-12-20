#include "quadtree.hpp"
#include <iostream>

int main() {
  QuadTree tree(0.0, 0.0, 1.0, 1.0, 4); // at most 4 points in a node
  size_t id = 0;
  for (double x = 0.05; x < 1.0; x += 0.1)
    for (double y = 0.05; y < 1.0; y += 0.1) tree.insert(qdt_Point(x, y, nullptr, id++));

  std::vector<qdt_Point> found;
  tree.query(qdt_Circle(0.05, 0.5, 0.115), found);
  std::cout << found.size() << " points in the circle\n";

  found.clear(); // the results are appended
  tree.query_periodic(qdt_Circle(0.05, 0.5, 0.115), found);
  std::cout << found.size() << " points with the periodic images\n";
  return 0;
}
