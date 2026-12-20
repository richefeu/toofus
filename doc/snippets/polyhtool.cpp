#include "polyhTool.hpp"
#include <iostream>

int main() {
  // A tetrahedron
  polyhTool::poly P, above;
  P.nodes.resize(4);
  P.nodes[1].pos.set(1, 0, 0);
  P.nodes[2].pos.set(0, 1, 0);
  P.nodes[3].pos.set(0, 0, 1);
  for (int i = 0; i < 4; i++)
    for (int j = i + 1; j < 4; j++) P.edges.push_back({i, j});
  P.faces = {{{0, 1, 2}}, {{0, 1, 3}}, {{0, 2, 3}}, {{1, 2, 3}}};

  // Keep what is on the side of the normal
  polyhTool::plan cut;
  cut.pos.set(0, 0, 0.5);
  cut.normal.set(0, 0, -1);
  if (polyhTool::cut_poly(P, cut, above) == 1) {
    std::cout << above.nodes.size() << " nodes, " << above.edges.size() << " edges, " << above.faces.size()
              << " faces\n";
  }
  return 0;
}
