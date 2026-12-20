#include "model_functions.hpp"
#include "transitFunc.hpp"
#include <iostream>
#include <memory>

int main() {
  linearToPlateau f;
  f.set(10.0, 0.5, 0.02); // plateau, abscissa of the transition, smoothness
  plateauToPlateau g;
  g.set(0.0, 1.0, 0.5, 0.05); // first plateau, second plateau, transition, smoothness
  for (double x : {0.0, 0.25, 0.5, 1.0})
    std::cout << "x = " << x << ": f = " << f.func(x) << ", f' = " << f.deriv(x) << ", g = " << g.func(x) << '\n';

  // Functions that can be chosen at run time
  std::unique_ptr<ModelFunction> model = std::make_unique<GaussFunction>(2.0, 0.0, 1.0);
  std::cout << "Gauss(0) = " << (*model)(0.0) << '\n';
  model = std::make_unique<AffineFunction>(2.0, 1.0);
  std::cout << "Affine(3) = " << (*model)(3.0) << '\n';
  return 0;
}
