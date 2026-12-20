#include "geoPack2D.hpp"
#include <iostream>

int main() {
  GeoPack2D pack(0.2, 0.6,   // rmin, rmax
                 500,        // number of trials around each disk
                 0.0, 20.0,  // xmin, xmax
                 0.0, 10.0,  // ymin, ymax
                 0.0, 5000); // gap tolerance, maximum number of disks
  pack.execPeriodic(); // exec() for a box with walls

  std::cout << pack.sample.size() << " disks, solid fraction " << pack.getSolidFraction() << '\n';
  pack.save("disks.txt");
  return 0;
}
