#include "linkCells.hpp"
#include <iostream>
#include <random>

int main() {
  const double L = 10.0, dmax = 1.0;
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> U(0.0, L);
  std::vector<vec3r> pos(1000);
  for (auto &p : pos) p.set(U(gen), U(gen), U(gen));

  AABB box(vec3r(0.0, 0.0, 0.0), vec3r(L, L, L));
  linkCells lc(box, vec3r(dmax, dmax, dmax), NON_PERIODIC_LINKCELLS);
  for (size_t i = 0; i < pos.size(); i++) lc.add_body(i, pos[i]);

  size_t nbPairs = 0;
  for (auto &plane : lc.cells)
    for (auto &line : plane)
      for (AABB_Cell &cell : line)
        for (size_t i : cell.bodies)
          for (AABB_Cell *around : cell.pcells) // the cell itself is in the list
            for (size_t j : around->bodies)
              if (i < j && norm(pos[j] - pos[i]) < dmax) nbPairs++;

  // The same, with a function that does all the loops. Half-connected cells are faster
  linkCells half(box, vec3r(dmax, dmax, dmax), NON_PERIODIC_LINKCELLS | HALF_CONNECTED_LINKCELLS);
  for (size_t i = 0; i < pos.size(); i++) half.add_body(i, pos[i]);
  size_t nbPairs2 = 0;
  half.forEachCandidatePair([&](size_t i, size_t j) {
    if (norm(pos[j] - pos[i]) < dmax) nbPairs2++;
  });

  size_t check = 0;
  for (size_t i = 0; i < pos.size(); i++)
    for (size_t j = i + 1; j < pos.size(); j++)
      if (norm(pos[j] - pos[i]) < dmax) check++;

  std::cout << "cells: " << lc.N << '\n';
  std::cout << nbPairs << " and " << nbPairs2 << " pairs, " << check << " with a double loop\n";
  return 0;
}
