#include "OBBtree.hpp"
#include <iostream>

// The boxes of the tree are fitted on these points only: give the 8 corners
void addCorners(OBBbundle<int> &b) {
  const OBB &o = b.obb;
  for (int sx : {-1, 1})
    for (int sy : {-1, 1})
      for (int sz : {-1, 1})
        b.points.push_back(o.center + sx * o.extent.x * o.e[0] + sy * o.extent.y * o.e[1] + sz * o.extent.z * o.e[2]);
}

int main() {
  std::vector<OBBbundle<int>> bundles;
  for (int i = 0; i < 10; i++) { // a row of 10 cubes of side 1
    OBB obb;
    obb.center.set(1.5 * i, 0.1 * i, 0.0);
    obb.extent.set(0.5, 0.5, 0.5);
    bundles.push_back(OBBbundle<int>(obb, i));
    addCorners(bundles.back());
  }

  OBBtree<int> tree;
  tree.root = OBBtree<int>::recursiveBuild(tree.root, bundles); // freed by the destructor

  OBB probe;
  probe.center.set(3.7, 0.0, 0.0);
  probe.extent.set(0.8, 1.0, 1.0);
  std::vector<int> found;
  OBBtree<int>::OBBIntersectionIds(probe, tree.root, found);
  std::cout << "cubes touched by the probe:";
  for (int id : found) std::cout << ' ' << id;
  std::cout << '\n';

  // Two trees, the second one being shifted
  OBBtree<int> tree2 = tree;
  vec3r shift(12.8, 0.0, 0.0); // position of tree2 relative to tree
  quat rot;                    // relative orientation (identity)
  std::vector<std::pair<int, int>> pairs;
  OBBtree<int>::TreeIntersectionIds(tree.root, tree2.root, pairs, 1.0, 1.0, 0.0, shift, rot);
  for (auto &p : pairs) std::cout << "cube " << p.first << " touches shifted cube " << p.second << '\n';
  return 0;
}
