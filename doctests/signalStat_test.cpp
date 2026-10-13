#include "doctest.h"
#include "signalStat.hpp"

#include <utility>
#include <vector>

namespace {
bool hasEdge(const std::vector<std::pair<int, int>> &g, int a, int b) {
  for (const auto &e : g) {
    if (e.first == a && e.second == b) { return true; }
  }
  return false;
}
} // namespace

TEST_CASE("signalStat visibility graph of a straight line is complete") {
  // collinear points => every node sees every other one => complete graph
  std::vector<double> t = {0, 1, 2, 3};
  std::vector<double> y = {0, 1, 2, 3};

  std::vector<std::pair<int, int>> g;
  signalStat::visibilityGraphBasic(t, y, g);
  CHECK(g.size() == size_t(6)); // C(4,2)

  // consecutive samples are always connected
  CHECK(hasEdge(g, 0, 1));
  CHECK(hasEdge(g, 1, 2));
  CHECK(hasEdge(g, 2, 3));
  CHECK(hasEdge(g, 0, 3));

  // the faster variant yields the same number of edges here
  std::vector<std::pair<int, int>> gf;
  signalStat::visibilityGraphFast(t, y, gf);
  CHECK(gf.size() == g.size());
}

TEST_CASE("signalStat visibility graph hides a sample behind a peak") {
  // a central peak blocks the line of sight between the two ends
  std::vector<double> t = {0, 1, 2};
  std::vector<double> y = {0, 1, 0};

  std::vector<std::pair<int, int>> g;
  signalStat::visibilityGraphBasic(t, y, g);
  CHECK(g.size() == size_t(2));
  CHECK(hasEdge(g, 0, 1));
  CHECK(hasEdge(g, 1, 2));
  CHECK_FALSE(hasEdge(g, 0, 2)); // blocked by the peak
}

TEST_CASE("signalStat Weierstrass function fills consistent samples") {
  std::vector<double> t, y;
  signalStat::WeierstrassFunction(1.5, 0.5, 0.0, 1.0, 50, t, y);

  REQUIRE(t.size() == y.size());
  CHECK(t.size() > size_t(0));
  CHECK(t.front() == doctest::Approx(0.0));
  // abscissas are strictly increasing
  bool increasing = true;
  for (size_t i = 1; i < t.size(); ++i) {
    if (t[i] <= t[i - 1]) { increasing = false; }
  }
  CHECK(increasing);
}
