#include "AABB_2D_quadtree.hpp"
#include "OBB_2D_quadtree.hpp"
#include <iostream>

int main() {
  AABB_2D_quadtree boxes(AABB_2D(0.0, 10.0, 0.0, 10.0));
  for (int i = 0; i < 10; i++) boxes.insert(AABB_2D(i, i + 0.5, i, i + 0.5));
  std::cout << boxes.query(AABB_2D(0.0, 2.2, 0.0, 2.2)).size() << " boxes found\n";

  OBB_2D_quadtree tree(OBB_2D(5.0, 5.0, 10.0, 10.0, 0.0));
  tree.setObjectInfoSize(10);
  for (size_t i = 0; i < 10; i++) tree.insert(OBB_2D(i + 0.5, 5.0, 1.2, 0.5, 0.3), i);
  std::cout << "neighbors of 4:";
  for (size_t id : tree.queryIDs(4)) std::cout << ' ' << id;
  std::cout << '\n';
  return 0;
}
