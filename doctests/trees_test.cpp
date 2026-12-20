#include "AABB_2D_quadtree.hpp"
#include "OBB_2D_quadtree.hpp"
#include "doctest.h"
#include "octree.hpp"
#include "quadtree.hpp"

#include <random>
#include <set>

typedef std::multiset<size_t> ids;

static double image(double d) { // periodic cell of size 1
  return d - std::floor(d + 0.5);
}

TEST_CASE("QuadTree::query") {
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  QuadTree tree(0.0, 0.0, 1.0, 1.0, 4);
  std::vector<qdt_Point> pts;
  for (size_t i = 0; i < 500; i++) {
    pts.push_back(qdt_Point(U(gen), U(gen), nullptr, i));
    REQUIRE(tree.insert(pts.back()));
  }

  for (int t = 0; t < 50; t++) {
    double x = U(gen), y = U(gen), h = 0.1;
    ids expected, expectedPerio, expectedCircle;
    for (auto &p : pts) {
      if (p.x >= x - h && p.x <= x + h && p.y >= y - h && p.y <= y + h) expected.insert(p.order);
      if (std::fabs(image(p.x - x)) <= h && std::fabs(image(p.y - y)) <= h) expectedPerio.insert(p.order);
      if ((p.x - x) * (p.x - x) + (p.y - y) * (p.y - y) <= h * h) expectedCircle.insert(p.order);
    }
    std::vector<qdt_Point> found, foundPerio, foundCircle;
    qdt_Rectangle range(x - h, y - h, x + h, y + h);
    qdt_Circle circle(x, y, h);
    tree.query(range, found);
    tree.query_periodic(range, foundPerio);
    tree.query(circle, foundCircle);
    ids a, b, c;
    for (auto &p : found) a.insert(p.order);
    for (auto &p : foundPerio) b.insert(p.order);
    for (auto &p : foundCircle) c.insert(p.order);
    CHECK(a == expected);
    CHECK(b == expectedPerio);
    CHECK(c == expectedCircle);
  }
}

TEST_CASE("QuadTree::coincident points, copy and reset") {
  QuadTree tree(0.0, 0.0, 1.0, 1.0, 2);
  for (size_t i = 0; i < 20; i++) {
    qdt_Point p(0.3, 0.3, nullptr, i);
    CHECK(tree.insert(p)); // was an infinite recursion
  }
  qdt_Rectangle all(0.0, 0.0, 1.0, 1.0);

  QuadTree cpy(tree);
  QuadTree assigned;
  assigned = tree;
  tree.reset();
  std::vector<qdt_Point> found;
  tree.query(all, found);
  CHECK(found.empty());
  cpy.query(all, found);
  CHECK(found.size() == 20);
  found.clear();
  assigned.query(all, found);
  CHECK(found.size() == 20);
}

static ot_Point otPoint(double x, double y, double z, size_t i) {
  ot_Point p;
  p.x     = x;
  p.y     = y;
  p.z     = z;
  p.index = i;
  return p;
}

TEST_CASE("OcTree::query") {
  std::mt19937 gen(2);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  OcTree tree(0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 4);
  std::vector<ot_Point> pts;
  for (size_t i = 0; i < 800; i++) {
    pts.push_back(otPoint(U(gen), U(gen), U(gen), i));
    REQUIRE(tree.insert(pts.back()));
  }

  for (int t = 0; t < 60; t++) {
    double x = U(gen), y = U(gen), z = U(gen), r = 0.2;
    ids expected, expectedPerio;
    for (auto &p : pts) {
      double dx = p.x - x, dy = p.y - y, dz = p.z - z;
      if (dx * dx + dy * dy + dz * dz <= r * r) expected.insert(p.index);
      dx = image(dx), dy = image(dy), dz = image(dz);
      if (dx * dx + dy * dy + dz * dz <= r * r) expectedPerio.insert(p.index);
    }
    ot_Sphere range(x, y, z, r);
    std::vector<ot_Point> found, foundPerio;
    tree.query(range, found);
    tree.query_periodic(range, foundPerio);
    ids a, b;
    for (auto &p : found) a.insert(p.index);
    for (auto &p : foundPerio) b.insert(p.index);
    CHECK(a == expected);
    CHECK(b == expectedPerio);
  }
}

TEST_CASE("OcTree::coincident points and copy") {
  OcTree *tree = new OcTree(0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2);
  for (size_t i = 0; i < 20; i++) {
    ot_Point p = otPoint(0.7, 0.7, 0.7, i);
    CHECK(tree->insert(p));
  }
  OcTree cpy(*tree);
  OcTree assigned;
  assigned = *tree;
  delete tree;
  ot_Sphere range(0.7, 0.7, 0.7, 0.01);
  std::vector<ot_Point> found;
  cpy.query(range, found);
  assigned.query(range, found);
  CHECK(found.size() == 40);
}

TEST_CASE("AABB_2D_quadtree::no object is lost") {
  std::mt19937 gen(5);
  std::uniform_real_distribution<double> X(0.0, 4.0), Y(0.0, 10.0), S(0.05, 0.4); // the domain is not a square
  for (int maxDepth : {1, 3, 10}) {
    AABB_2D_quadtree tree(AABB_2D(0.0, 4.0, 0.0, 10.0), 4, maxDepth);
    std::vector<AABB_2D> boxes;
    for (size_t i = 0; i < 300; i++) {
      double x = X(gen), y = Y(gen);
      boxes.push_back(AABB_2D(x, x + S(gen), y, y + S(gen)));
      tree.insert(boxes.back());
    }
    for (auto &range : boxes) {
      std::set<std::pair<double, double>> expected, found;
      for (auto &b : boxes)
        if (b.intersect(range)) expected.insert(std::make_pair(b.min.x, b.min.y));
      for (auto &b : tree.query(range)) found.insert(std::make_pair(b.min.x, b.min.y));
      REQUIRE(found == expected);
    }
  }
}

TEST_CASE("OBB_2D_quadtree::all the neighbors are found") {
  std::mt19937 gen(6);
  std::uniform_real_distribution<double> X(-2.0, 2.0), Y(-5.0, 5.0), S(0.1, 0.9), A(0.0, 3.0);
  OBB_2D domain(0.0, 0.0, 4.0, 10.0, 0.0);
  for (int maxDepth : {1, 3, 10}) {
    OBB_2D_quadtree tree(domain, 4, maxDepth);
    std::vector<OBB_2D> obbs;
    for (size_t i = 0; i < 250; i++) {
      double x = X(gen), y = Y(gen), w = S(gen), h = S(gen);
      obbs.push_back(OBB_2D(x, y, w, h, A(gen)));
      tree.insert(obbs[i], i);
    }
    for (size_t i = 0; i < obbs.size(); i++) {
      ids expected, expectedFrom;
      for (size_t j = 0; j < obbs.size(); j++) {
        if (j == i || !obbs[j].intersects(obbs[i])) continue;
        expected.insert(j);
        if (j > i) expectedFrom.insert(j);
      }
      std::vector<size_t> found = tree.queryIDs(i), foundFrom = tree.queryIDsFrom(i);
      REQUIRE(ids(found.begin(), found.end()) == expected);
      REQUIRE(ids(foundFrom.begin(), foundFrom.end()) == expectedFrom);
    }
    CHECK(tree.queryIDs(100000).empty()); // never inserted
  }
}
