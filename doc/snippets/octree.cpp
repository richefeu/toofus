#include "octree.hpp"
#include <iostream>

int main() {
  OcTree tree(0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 8);
  size_t id = 0;
  for (double x = 0.05; x < 1.0; x += 0.1)
    for (double y = 0.05; y < 1.0; y += 0.1)
      for (double z = 0.05; z < 1.0; z += 0.1) {
        ot_Point p(x, y, z, id++, nullptr);
        tree.insert(p);
      }

  ot_Sphere range(0.55, 0.55, 0.55, 0.101);
  std::vector<ot_Point> found;
  tree.query(range, found);
  std::cout << found.size() << " points in the sphere\n";

  found.clear();
  tree.query(range, found, 556); // only the indices >= 556
  std::cout << found.size() << " of them have an index >= 556\n";
  return 0;
}
