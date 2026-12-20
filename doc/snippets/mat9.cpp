#include "mat9.hpp"
#include <iostream>

int main() {
  // A stress tensor
  mat9r sig(2.0, 1.0, 0.0, 
            1.0, 2.0, 0.0, 
            0.0, 0.0, 5.0);

  std::cout << "mean stress = " << sig.trace() / 3.0 << '\n';
  mat9r s = deviatoric(sig);
  std::cout << "von Mises   = " << sqrt(1.5 * inner_product(s, s)) << '\n';

  mat9r V;
  vec3r D;
  sig.sorted_sym_eigen(V, D); // from the largest to the smallest
  std::cout << "eigenvalues = " << D << '\n';
  std::cout << "first axis  = " << V.get_col(0) << '\n';

  // Moment tensor of a force f applied at the end of a branch b
  vec3r f(0.0, 0.0, 10.0), b(0.0, 0.0, 0.5);
  mat9r M = dyadic_product(f, b);
  std::cout << "M.zz        = " << M.zz << '\n';

  sig.fancyPrint();
  return 0;
}
