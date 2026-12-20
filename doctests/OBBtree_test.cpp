#include "OBBpacker.hpp"
#include "OBBtree.hpp"
#include "doctest.h"

#include <set>

static std::vector<OBBbundle<size_t>> bundles(int n) {
  std::vector<OBBbundle<size_t>> res;
  for (int i = 0; i < n; i++) {
    OBB obb;
    obb.center.set(1.5 * i, 0.3 * (i % 3), 0.2 * (i % 5));
    obb.extent.set(0.5, 0.5, 0.5);
    OBBbundle<size_t> b(obb, (size_t)i);
    for (int c = 0; c < 8; c++)
      b.points.push_back(obb.center + vec3r(c & 1 ? 0.5 : -0.5, c & 2 ? 0.5 : -0.5, c & 4 ? 0.5 : -0.5));
    res.push_back(b);
  }
  return res;
}

static std::set<size_t> probe(OBBtree<size_t> &tree, double x) {
  OBB obb;
  obb.center.set(x, 0.3, 0.4);
  obb.extent.set(0.6, 2.0, 2.0);
  std::vector<size_t> found;
  OBBtree<size_t>::OBBIntersectionIds(obb, tree.root, found);
  return std::set<size_t>(found.begin(), found.end());
}

TEST_CASE("OBBtree::build, copy, move and reset") {
  std::vector<OBBbundle<size_t>> leafs = bundles(20);
  OBBtree<size_t> *tree                = new OBBtree<size_t>();
  tree->root                           = OBBtree<size_t>::recursiveBuild(tree->root, leafs, 0.01);

  std::set<size_t> near6 = probe(*tree, 9.0);
  CHECK(near6.count(6) == 1);
  CHECK(near6.size() <= 3);

  OBBtree<size_t> cpy(*tree);
  OBBtree<size_t> assigned;
  assigned = cpy;
  CHECK(cpy.root != tree->root);
  delete tree; // the copies are still usable
  CHECK(probe(cpy, 9.0) == near6);
  CHECK(probe(assigned, 9.0) == near6);

  std::vector<OBBtree<size_t>> trees;
  for (int i = 0; i < 5; i++) trees.push_back(cpy); // several reallocations
  CHECK(probe(trees[0], 9.0) == near6);

  cpy.reset(cpy.root);
  CHECK(cpy.root == nullptr); // was a double free at the destruction
}

TEST_CASE("OBBPacker::no overlap") {
  OBBPacker packer;
  packer.setOBBDimensions(1.0, 1.5, 0.8);
  packer.setHomothetyRange(0.8, 1.2);
  packer.setNbOBBsTarget(60);
  packer.setSolidFractionTarget(0.1);
  packer.setContainerLength(10.0, 10.0, 10.0);
  std::vector<OBB> obbs;
  packer.pack(obbs);
  CHECK(obbs.size() > 1);
  for (size_t i = 0; i < obbs.size(); i++)
    for (size_t j = i + 1; j < obbs.size(); j++) REQUIRE_FALSE(obbs[i].intersect(obbs[j]));

  packer.setNbOBBsTarget(0);
  packer.pack(obbs);
  CHECK(obbs.empty());
}
