#include "weighted_voro2D/weighted_voro2D.hpp"
#include <iostream>
#include <random>

int main() {
  std::mt19937 gen(3);
  std::uniform_real_distribution<double> U(0.0, 1.0), R(0.01, 0.07);
  lv::LaguerreBuilder<double> b;
  for (int i = 0; i < 60; i++) b.add_site(U(gen), U(gen), R(gen));
  b.set_bbox(0.0, 0.0, 1.0, 1.0);
  b.compute_fast2(); // the cells are in b.cells

  lv::DCEL<double> dcel;
  lv::build_dcel(b, dcel);
  double length = 0.0;
  int nb        = 0;
  lv::for_each_edge(dcel, [&](const lv::EdgeInfo<double> &info) {
    if (info.border) return;
    length += info.length;
    nb++;
  });
  std::cout << b.cells.size() << " cells, " << nb << " inner edges, total length " << length << '\n';

  lv::SVGOptions opt;
  opt.draw_site_labels = false;
  lv::write_svg(b, "laguerre.svg", opt);
  return 0;
}
