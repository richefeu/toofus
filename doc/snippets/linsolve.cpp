#include "denseLinearSolver.hpp"
#include "sparseLinearSolver.hpp"
#include <iostream>

int main() {
  std::vector<double> b = {1.0, 2.0, 3.0}, x(3, 0.0);

  DenseLinearSolver A(3);
  A.add_value(0, 0, 4.0);
  A.add_value(0, 1, 1.0);
  A.add_value(1, 0, 1.0);
  A.add_value(1, 1, 3.0);
  A.add_value(2, 2, 2.0);
  if (A.solve_Gauss_Pivoting(b, x)) std::cout << "Gauss:  " << x[0] << ' ' << x[1] << ' ' << x[2] << '\n';

  // Large system: only the non-zero values are stored
  const int n = 1000;
  SparseLinearSolver S(n);
  for (int i = 0; i < n; i++) {
    S.add_value(i, i, 2.0);
    if (i > 0) S.add_value(i, i - 1, -1.0);
    if (i < n - 1) S.add_value(i, i + 1, -1.0);
  }
  S.finalize(); // when all the values have been added
  std::vector<double> f(n, 1.0), u(n, 0.0), check;
  bool ok = S.solve_CG(f, u, 1e-8, 10000); // symmetric positive definite matrix only
  S.multiply(u, check);
  std::cout << "sparse: " << (ok ? "converged" : "failed") << ", u[500] = " << u[500] << ", (S u)[500] = " << check[500]
            << '\n';
  return 0;
}
