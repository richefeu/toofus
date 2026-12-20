#include "denseLinearSolver.hpp"
#include "doctest.h"
#include "sparseLinearSolver.hpp"

TEST_CASE("SparseLinearSolver::values added in any order, several times") {
  SparseLinearSolver S(3);
  DenseLinearSolver D(3);
  struct {
    int r, c;
    double v;
  } in[] = {{2, 2, 2}, {0, 1, 1}, {1, 1, 1}, {0, 0, 4}, {1, 0, 1}, {1, 1, 2}, {2, 1, 1}, {1, 2, 1}};
  for (auto &t : in) {
    S.add_value(t.r, t.c, t.v);
    D.add_value(t.r, t.c, t.v);
  }
  S.finalize();

  std::vector<double> x = {1, -2, 3}, ys(3), yd(3);
  S.multiply(x, ys);
  D.multiply(x, yd);
  CHECK(ys == std::vector<double>({2, -2, 4}));
  CHECK(yd == ys);

  S.add_value(0, 0, 1.0); // an existing position can be modified after finalize
  S.multiply(x, ys);
  CHECK(ys[0] == 3.0);
  S.add_value(0, 2, 5.0); // a new one requires finalize
  S.finalize();
  S.multiply(x, ys);
  CHECK(ys == std::vector<double>({18, -2, 4}));
}

TEST_CASE("Linear solvers::solutions") {
  SparseLinearSolver S(3);
  DenseLinearSolver D(3);
  double A[3][3] = {{4, 1, 0}, {1, 3, 1}, {0, 1, 2}};
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      S.add_value(i, j, A[i][j]);
      D.add_value(i, j, A[i][j]);
    }
  S.finalize();
  std::vector<double> b = {1, 2, 3}, r(3);
  std::vector<double> x1(3, 0.0), x2(3, 0.0), x3(3, 0.0);
  REQUIRE(S.solve_CG(b, x1, 1e-12));
  REQUIRE(D.solve_CG(b, x2, 1e-12));
  REQUIRE(D.solve_Gauss_Pivoting(b, x3));
  for (auto *x : {&x1, &x2, &x3}) {
    D.multiply(*x, r);
    for (int i = 0; i < 3; i++) CHECK(r[i] == doctest::Approx(b[i]));
  }

  // x is already the solution (it was giving NaN)
  std::vector<double> zero(3, 0.0), x(3, 0.0);
  CHECK(S.solve_CG(zero, x));
  CHECK(D.solve_CG(zero, x));
  CHECK(x == zero);
}

TEST_CASE("DenseLinearSolver::singular and badly scaled matrices") {
  DenseLinearSolver singular(2);
  singular.add_value(0, 0, 1);
  singular.add_value(0, 1, 2);
  singular.add_value(1, 0, 2);
  singular.add_value(1, 1, 4);
  std::vector<double> b = {1, 1}, x = {7, 7};
  CHECK_FALSE(singular.solve_Gauss_Pivoting(b, x));
  CHECK(x == std::vector<double>({7, 7}));

  DenseLinearSolver scaled(2);
  scaled.add_value(0, 0, 1e12);
  scaled.add_value(1, 1, 1e-12);
  REQUIRE(scaled.solve_Gauss_Pivoting(b, x));
  CHECK(x[0] == doctest::Approx(1e-12));
  CHECK(x[1] == doctest::Approx(1e12));
}
