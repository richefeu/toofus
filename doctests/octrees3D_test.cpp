#include "doctest.h"
#include "proximitySearch/AABB_3D_octree.hpp"
#include "proximitySearch/OBB_3D_octree.hpp"

#include <random>

typedef std::vector<size_t> ids;

template <class Box> static ids bruteForce(const std::vector<Box> &boxes, const Box &range) {
  ids res;
  for (size_t i = 0; i < boxes.size(); i++)
    if (boxes[i].intersect(range)) res.push_back(i);
  return res;
}

template <class Tree, class Box> static void checkAll(const Tree &tree, const std::vector<Box> &boxes) {
  size_t nb = 0;
  for (size_t i = 0; i < boxes.size(); i++) {
    ids all = bruteForce(boxes, boxes[i]);
    nb += all.size();
    REQUIRE(tree.queryIDs(boxes[i]) == all);
    REQUIRE(tree.query(boxes[i]).size() == all.size());
    ids others, from;
    for (size_t id : all) {
      if (id != i) others.push_back(id);
      if (id > i) from.push_back(id);
    }
    REQUIRE(tree.queryIDs(i) == others);
    REQUIRE(tree.queryIDsFrom(i) == from);
  }
  CHECK(nb > 2 * boxes.size()); // otherwise, nothing is tested
}

TEST_CASE("AABB_3D_octree") {
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> P(-0.1, 1.1), L(0.01, 0.15); // some boxes are out of the domain
  auto randomBox = [&]() {
    vec3r c(P(gen), P(gen), P(gen));
    return AABB(c, c + vec3r(L(gen), L(gen), L(gen)));
  };
  AABB_3D_octree tree(AABB(vec3r(0, 0, 0), vec3r(1, 1, 1)), 4, 6);
  std::vector<AABB> boxes;
  for (size_t i = 0; i < 600; i++) {
    boxes.push_back(randomBox());
    REQUIRE(tree.insert(boxes.back()) == i);
  }
  REQUIRE(tree.size() == 600);
  checkAll(tree, boxes);

  for (size_t i = 0; i < 600; i += 2) {
    boxes[i] = randomBox();
    tree.update(i, boxes[i]);
  }
  checkAll(tree, boxes);
  CHECK(tree.queryIDs((size_t)1000).empty());
  CHECK(tree.queryIDs(AABB(vec3r(5, 5, 5), vec3r(6, 6, 6))).empty());
}

TEST_CASE("AABB_3D_octree::many boxes at the same place") {
  AABB_3D_octree tree(AABB(vec3r(0, 0, 0), vec3r(1, 1, 1)), 2);
  AABB box(vec3r(0.5, 0.5, 0.5), vec3r(0.5, 0.5, 0.5)); // in the corner of all the nodes
  for (int i = 0; i < 30; i++) tree.insert(box);
  CHECK(tree.query(box).size() == 30);
}

TEST_CASE("OBB_3D_octree") {
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> P(-1.1, 1.1), L(0.02, 0.15), A(-1.0, 1.0);
  auto randomRotation = [&]() {
    quat Q;
    vec3r axis(A(gen), A(gen), A(gen));
    axis.normalize();
    Q.set_axis_angle(axis, 3.0 * A(gen));
    return Q;
  };
  auto randomBox = [&]() {
    OBB box;
    box.extent.set(L(gen), L(gen), L(gen));
    box.rotate(randomRotation());
    box.center.set(P(gen) + 3.0, P(gen), P(gen));
    return box;
  };
  OBB domain;
  domain.extent.set(1.0, 0.8, 1.2);
  domain.rotate(randomRotation());
  domain.center.set(3.0, 0.0, 0.0);
  OBB_3D_octree tree(domain);
  std::vector<OBB> boxes;
  for (size_t i = 0; i < 600; i++) {
    boxes.push_back(randomBox());
    REQUIRE(tree.insert(boxes.back()) == i);
  }
  checkAll(tree, boxes);
  for (size_t i = 0; i < 600; i += 3) {
    boxes[i] = randomBox();
    tree.update(i, boxes[i]);
  }
  checkAll(tree, boxes);
}
