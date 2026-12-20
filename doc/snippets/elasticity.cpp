#include "Compliance.hpp"
#include "Rigidity.hpp"
#include <iostream>

int main() {
  const double E = 200e9, nu = 0.3;
  Compliance S(E, nu);
  Rigidity C(E, nu);

  mat9r sigma;
  sigma.xx = 100e6; // uniaxial tension
  mat9r eps = S.getStrain(sigma);
  std::cout << "axial strain   = " << eps.xx << '\n';
  std::cout << "lateral strain = " << eps.yy << '\n';

  mat9r back = C.getStress(eps);
  std::cout << "stress         = " << back.xx << '\n';
  return 0;
}
