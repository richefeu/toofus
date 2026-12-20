#include "doctest.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <utility>
#include <vector>

#include "PeriodicNearestNeighbors.hpp"

// The 2D and 3D classes have the same name
namespace sap2D {
#include "proximitySearch/SweepAndPrune_2D.hpp"
}
namespace sap3D {
#include "proximitySearch/SweepAndPrune_3D.hpp"
}

typedef std::multiset<std::pair<size_t, size_t>> pairs;

static pairs ordered(const std::vector<std::pair<size_t, size_t>> &v) {
  pairs res;
  for (auto &p : v) res.insert(std::make_pair(std::min(p.first, p.second), std::max(p.first, p.second)));
  return res;
}

TEST_CASE("SweepAndPrune") {
  std::mt19937 gen(8);
  std::uniform_int_distribution<int> P(0, 100), S(1, 12);
  sap2D::SweepAndPrune s2;
  sap3D::SweepAndPrune s3, slow;
  std::vector<std::vector<int>> b;
  for (size_t i = 0; i < 200; i++) {
    int x = P(gen), y = P(gen), z = P(gen);
    b.push_back({x, x + S(gen), y, y + S(gen), z, z + S(gen)});
    s2.insertIntervals(b[i][0], b[i][1], b[i][2], b[i][3], i);
    s3.insertIntervals(b[i][0], b[i][1], b[i][2], b[i][3], b[i][4], b[i][5], i);
    slow.insertIntervals(b[i][0], b[i][1], b[i][2], b[i][3], b[i][4], b[i][5], i);
  }
  pairs e2;
  for (size_t i = 0; i < b.size(); i++)
    for (size_t j = i + 1; j < b.size(); j++)
      if (b[i][0] <= b[j][1] && b[i][1] >= b[j][0] && b[i][2] <= b[j][3] && b[i][3] >= b[j][2])
        e2.insert(std::make_pair(i, j));
  s2.rebuild();
  s3.rebuild();
  slow.buildSlow();
  CHECK(e2.size() > 10);
  CHECK(ordered(s2.getIntersections()) == e2);
  CHECK(ordered(s3.getIntersections()) == ordered(slow.getIntersections()));
}

TEST_CASE("PeriodicNearestNeighbors") {
  std::mt19937 gen(9);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  std::vector<IdPoint> pts;
  pts.push_back(IdPoint(0, 1.0, 1.0, 1.0)); // was out of the grid
  pts.push_back(IdPoint(1, -0.01, 0.5, 1.2));
  for (size_t i = 2; i < 200; i++) pts.push_back(IdPoint(i, U(gen), U(gen), U(gen)));

  for (size_t gridSize : {1, 2, 3, 4, 5, 8, 11})
    for (double dmax : {0.05, 0.2, 0.31, 0.5, 2.0}) { // also larger than a cell
      CAPTURE(gridSize);
      CAPTURE(dmax);
      PeriodicNearestNeighbors nn(pts, gridSize);
      std::vector<std::vector<size_t>> found = nn.getNeighbors(dmax);
      for (size_t i = 0; i < pts.size(); i++) {
        std::vector<size_t> expected;
        for (size_t j = i + 1; j < pts.size(); j++) {
          double dx = pts[j].x - pts[i].x, dy = pts[j].y - pts[i].y, dz = pts[j].z - pts[i].z;
          dx -= std::floor(dx + 0.5), dy -= std::floor(dy + 0.5), dz -= std::floor(dz + 0.5);
          if (dx * dx + dy * dy + dz * dz <= dmax * dmax) expected.push_back(j);
        }
        REQUIRE(found[i] == expected);
      }
    }
}
