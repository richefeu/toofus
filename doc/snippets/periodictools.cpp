#include "periodicTools2D.hpp"
#include <iostream>

int main() {
  // The columns of h are the two vectors of the periodic cell
  mat4r h0(10.0, 0.0, 0.0, 10.0);
  mat4r h(10.0, 1.0, 0.0, 9.5); // sheared and compressed
  mat4r E;
  periodictools2D::GreenLagrangeStrain(h0, h, E);
  std::cout << "E = " << E << '\n';

  // Velocity to be added to a particle seen through the periodic boundaries
  mat4r vh(0.0, 0.2, 0.0, -0.1);
  std::cout << "dv = " << periodictools2D::correctVelocity(vh, 0.0, 1.0) << '\n';
  return 0;
}
