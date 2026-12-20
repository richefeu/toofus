#include "doctest.h"
#include "linkCells.hpp"
#include "linkCells2D.hpp"

#include <algorithm>
#include <random>
#include <set>
#include <utility>

static double wrapped(double d, double L, bool periodic) {
  return periodic ? d - std::floor(d / L + 0.5) * L : d;
}

// All the pairs closer than dmax have to be found by looking in the surrounding cells
static void checkPairs(double L, double dmax, int options, bool periodic) {
  std::mt19937 gen(42);
  std::uniform_real_distribution<double> U(0.0, L);
  std::vector<vec3r> pos(150);
  for (auto &p : pos) p.set(-1.0 + U(gen), -1.0 + U(gen), -1.0 + U(gen));

  AABB box(vec3r(-1.0, -1.0, -1.0), vec3r(L - 1.0, L - 1.0, L - 1.0));
  linkCells lc(box, vec3r(dmax, dmax, dmax), options);
  for (size_t i = 0; i < pos.size(); i++) lc.add_body(i, pos[i]);

  std::set<std::pair<size_t, size_t>> found;
  size_t nbFound = 0, nbBodies = 0;
  for (auto &plane : lc.cells)
    for (auto &line : plane)
      for (auto &cell : line) {
        nbBodies += cell.bodies.size();
        for (size_t i : cell.bodies)
          for (AABB_Cell *other : cell.pcells)
            for (size_t j : other->bodies) {
              if (j <= i) continue;
              vec3r d = pos[j] - pos[i];
              d.set(wrapped(d.x, L, periodic), wrapped(d.y, L, periodic), wrapped(d.z, L, periodic));
              if (norm(d) > dmax) continue;
              found.insert(std::make_pair(i, j));
              nbFound++;
            }
      }
  CHECK(nbBodies == pos.size());
  CHECK(nbFound == found.size()); // no pair is found twice

  std::set<std::pair<size_t, size_t>> expected;
  for (size_t i = 0; i < pos.size(); i++)
    for (size_t j = i + 1; j < pos.size(); j++) {
      vec3r d = pos[j] - pos[i];
      d.set(wrapped(d.x, L, periodic), wrapped(d.y, L, periodic), wrapped(d.z, L, periodic));
      if (norm(d) <= dmax) expected.insert(std::make_pair(i, j));
    }
  CHECK(found == expected);
}

TEST_CASE("linkCells::neighbors are the same as with a brute force search") {
  for (double L : {1.0, 2.0, 3.0, 5.5}) { // 1, 2, 3 and 5 cells per side
    CAPTURE(L);
    checkPairs(L, 1.0, 0, true); // periodic by default
    checkPairs(L, 1.0, PERIODIC_LINKCELLS, true);
    checkPairs(L, 1.0, NON_PERIODIC_LINKCELLS, false);
  }
}

TEST_CASE("linkCells::options") {
  AABB box(vec3r(0, 0, 0), vec3r(4, 4, 4));
  linkCells perio(box, vec3r(1, 1, 1));
  linkCells wall(box, vec3r(1, 1, 1), NON_PERIODIC_LINKCELLS);
  CHECK(perio.N == vec3ui(4, 4, 4));
  CHECK(perio.cells[0][0][0].pcells.size() == 28); // 27 + the oversized bodies
  CHECK(wall.cells[0][0][0].pcells.size() == 9);   // 8 + the oversized bodies
  CHECK(wall.cells[1][1][1].pcells.size() == 28);
}

TEST_CASE("linkCells::init empties the cells, and bodies outside the box are kept") {
  AABB box(vec3r(0, 0, 0), vec3r(4, 4, 4));
  linkCells lc(box, vec3r(1, 1, 1));
  lc.add_body(0, vec3r(0.5, 0.5, 0.5));
  lc.init();
  CHECK(lc.cells[0][0][0].bodies.empty());
  CHECK(lc.cells[0][0][0].pcells.size() == 28);

  lc.add_body(1, vec3r(-3.0, 0.5, 0.5));
  lc.add_body(2, vec3r(4.0, 4.0, 4.0)); // exactly on the border
  lc.add_body(3, vec3r(2.0, 2.0, 2.0), vec3r(3.0, 0.1, 0.1));
  CHECK(lc.oversized_bodies.bodies == std::vector<size_t>({1, 2, 3}));
}

TEST_CASE("linkCells::a copy doesn't refer to the original") {
  linkCells *orig = new linkCells(AABB(vec3r(0, 0, 0), vec3r(3, 3, 3)), vec3r(1, 1, 1));
  linkCells cpy(*orig);
  linkCells assigned(AABB(vec3r(0, 0, 0), vec3r(1, 1, 1)), vec3r(1, 1, 1));
  assigned = *orig;
  delete orig;

  for (linkCells *lc : {&cpy, &assigned}) {
    lc->add_body(7, vec3r(0.5, 0.5, 0.5));
    lc->oversized_bodies.bodies.push_back(9);
    std::multiset<size_t> seen;
    for (AABB_Cell *c : lc->cells[2][2][2].pcells) seen.insert(c->bodies.begin(), c->bodies.end());
    CHECK(seen == std::multiset<size_t>({7, 9}));
  }
}

// All the options, with bodies of any size and some of them out of the box
TEST_CASE("linkCells::forEachCandidatePair") {
  typedef std::pair<size_t, size_t> ij;
  std::mt19937 gen(5);
  for (int options : {0, (int)NON_PERIODIC_LINKCELLS, (int)HALF_CONNECTED_LINKCELLS,
                      HALF_CONNECTED_LINKCELLS | PERIODIC_LINKCELLS, HALF_CONNECTED_LINKCELLS | NON_PERIODIC_LINKCELLS})
    for (vec3r L : {vec3r(1, 1, 1), vec3r(2, 2, 2), vec3r(3, 3, 3), vec3r(5.5, 5.5, 5.5), vec3r(1, 2, 6), vec3r(4, 1, 1)}) {
      CAPTURE(options);
      CAPTURE(L);
      const bool periodic = !(options & NON_PERIODIC_LINKCELLS);
      std::uniform_real_distribution<double> U(0.0, 1.0);
      linkCells tmp(AABB(vec3r(0, 0, 0), L), vec3r(1, 1, 1), options);
      linkCells lc(tmp); // the copy has to keep the connections
      std::vector<vec3r> pos(200);
      std::vector<bool> big(200, false);
      for (size_t i = 0; i < pos.size(); i++) {
        pos[i].set(L.x * U(gen), L.y * U(gen), L.z * U(gen));
        if (i % 29 == 0) big[i] = true;
        lc.add_body(i, pos[i], big[i] ? vec3r(2, 2, 2) : vec3r(0.1, 0.1, 0.1));
      }
      REQUIRE(lc.oversized_bodies.bodies.size() == 7);

      auto isClose = [&](size_t i, size_t j) {
        if (big[i] || big[j]) return true; // an oversized body is a candidate for all the others
        vec3r d = pos[j] - pos[i];
        d.set(wrapped(d.x, L.x, periodic), wrapped(d.y, L.y, periodic), wrapped(d.z, L.z, periodic));
        return norm(d) <= 1.0;
      };
      std::multiset<ij> candidates;
      std::set<ij> found, expected;
      lc.forEachCandidatePair([&](size_t i, size_t j) {
        ij p(std::min(i, j), std::max(i, j));
        candidates.insert(p);
        if (isClose(i, j)) found.insert(p);
      });
      for (size_t i = 0; i < pos.size(); i++)
        for (size_t j = i + 1; j < pos.size(); j++)
          if (isClose(i, j)) expected.insert(ij(i, j));
      CHECK(found == expected);
      CHECK(candidates.size() == std::set<ij>(candidates.begin(), candidates.end()).size()); // never twice
    }
}

TEST_CASE("linkCells::half connected cells") {
  AABB box(vec3r(0, 0, 0), vec3r(4, 4, 4));
  for (int options : {0, (int)NON_PERIODIC_LINKCELLS}) {
    linkCells full(box, vec3r(1, 1, 1), options);
    linkCells half(box, vec3r(1, 1, 1), options | HALF_CONNECTED_LINKCELLS);
    size_t nbFull = 0, nbHalf = 0; // without the cell itself nor the oversized bodies
    for (int x = 0; x < 4; x++)
      for (int y = 0; y < 4; y++)
        for (int z = 0; z < 4; z++) {
          nbFull += full.cells[x][y][z].pcells.size() - 2;
          nbHalf += half.cells[x][y][z].pcells.size() - 2;
        }
    CHECK(nbFull == 2 * nbHalf);
  }
}

TEST_CASE("linkCells2D::neighbors, copies and bodies outside the box") {
  std::mt19937 gen(3);
  for (double L : {1.0, 2.0, 3.0, 6.0}) {
    CAPTURE(L);
    std::uniform_real_distribution<double> U(0.0, L);
    std::vector<vec2r> pos(80);
    for (auto &p : pos) p.set(U(gen), U(gen));
    AABB_2D box(vec2r(0, 0), vec2r(L, L));
    vec2r sizes(1.0, 1.0);
    linkCells2D tmp(box, sizes);
    linkCells2D lc(tmp);
    for (size_t i = 0; i < pos.size(); i++) lc.add_body(i, pos[i]);

    size_t nbFound = 0, nbExpected = 0;
    for (auto &line : lc.cells)
      for (auto &cell : line)
        for (size_t i : cell.bodies)
          for (AABB_2D_Cell *other : cell.pcells)
            for (size_t j : other->bodies) {
              if (j <= i) continue;
              vec2r d = pos[j] - pos[i];
              if (norm(vec2r(wrapped(d.x, L, true), wrapped(d.y, L, true))) <= 1.0) nbFound++;
            }
    for (size_t i = 0; i < pos.size(); i++)
      for (size_t j = i + 1; j < pos.size(); j++) {
        vec2r d = pos[j] - pos[i];
        if (norm(vec2r(wrapped(d.x, L, true), wrapped(d.y, L, true))) <= 1.0) nbExpected++;
      }
    CHECK(nbFound == nbExpected);

    vec2r outside(-5.0, 0.5);
    lc.add_body(1000, outside);
    CHECK(lc.oversized_bodies.bodies.size() == 1);
  }
}
