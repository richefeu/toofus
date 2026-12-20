#include "geoPack3D.hpp"
#include <iostream>

int main() {
  GeoPack3D pack(0.4, 0.5,                     // rmin, rmax
                 1000,                         // number of trials around each sphere
                 0.0, 6.0, 0.0, 6.0, 0.0, 6.0, // the box
                 0.0, 10000);                  // gap tolerance, maximum number of spheres
  pack.verbose = false;
  pack.execPeriodic();

  std::cout << pack.sample.size() << " spheres\n";
  std::cout << "solid fraction       : " << pack.getSolidFraction() << '\n';
  std::cout << "coordination number  : " << pack.getCoordinationNumber(1e-4) << '\n';
  std::cout << "connected components : " << pack.getNumberOfConnectedComponents(1e-4) << '\n';

  // Make the packing denser by accepting overlaps
  double factor = pack.inflateToSolidFraction(0.55);
  std::cout << "radii x " << factor << " -> solid fraction " << pack.getSolidFraction() << '\n';

  pack.save("spheres.txt");
  pack.saveVTK("spheres.vtk"); // for ParaView
  GeoPack3D::SvgOptions opt;
  pack.saveSVG("geopack3d.svg", opt);
  return 0;
}
