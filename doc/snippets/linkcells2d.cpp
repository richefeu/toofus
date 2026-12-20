#include "proximitySearch/linkCells2D.hpp"
#include <iostream>
#include <random>

struct Disk {
  float x, y, r;
};

int main() {
  std::mt19937 gen(1);
  std::uniform_real_distribution<float> U(0.f, 10.f), R(0.1f, 0.3f);
  std::vector<Disk> disks(150);
  for (auto &d : disks) d = {U(gen), U(gen), R(gen)};

  // The positions and radii are read by means of three functions
  lc2d::LinkCells2D grid(
      lc2d::Bounds{0.f, 0.f, 10.f, 10.f}, 1.f,                // the cell size
      [&](uint32_t i) { return disks[i].x; }, [&](uint32_t i) { return disks[i].y; },
      [&](uint32_t i) { return disks[i].r; });

  grid.build((uint32_t)disks.size()); // to be done again when the disks have moved
  int nb = 0;
  grid.forEachNeighborPair(0.1f, [&](uint32_t, uint32_t) { nb++; });
  std::cout << nb << " pairs of disks with a gap smaller than 0.1\n";

  auto st = grid.statistics();
  std::cout << st.cellCount << " cells, at most " << st.maxOccupancy << " disks in a cell\n";

  decltype(grid)::OptSVG opt;
  opt.drawPairs = true;
  opt.dmax      = 0.1f;
  grid.writeSVG("linkcells2d.svg", opt);
  return 0;
}
