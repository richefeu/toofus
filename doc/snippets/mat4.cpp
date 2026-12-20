#include "mat4.hpp"
#include <cmath>
#include <iostream>

int main() {
  double a = M_PI / 6.0;
  mat4r R(cos(a), -sin(a), sin(a), cos(a)); // row by row: xx, xy, yx, yy
  std::cout << "R * ex = " << R * vec2r(1.0, 0.0) << '\n';

  mat4r S(2.0, 1.0, 1.0, 2.0);
  std::cout << "det = " << S.det() << ", trace = " << S.trace() << '\n';
  std::cout << "S * S^-1 = " << S * S.get_inverse() << '\n';

  mat4r V, D; // the eigenvectors are the columns of V, the eigenvalues are in D
  S.sym_eigen(V, D);
  std::cout << "eigenvalues = " << D.xx << " and " << D.yy << '\n';

  if (!mat4r(1.0, 2.0, 2.0, 4.0).inverse()) std::cout << "this one is singular\n";
  return 0;
}
