#include "doctest.h"
#include "Rigidity.hpp"

TEST_CASE("Rigidity coefficients match the isotropic elasticity formulas") {
  const double Y = 5e6, P = 0.3;
  Rigidity C(Y, P);

  const double factor = Y / ((1.0 + P) * (1.0 - 2.0 * P));
  CHECK(C.C1 == doctest::Approx(factor * (1.0 - P)));
  CHECK(C.C2 == doctest::Approx(factor * P));
  CHECK(C.C3 == doctest::Approx(factor * (1.0 - 2.0 * P) / 2.0));
}

TEST_CASE("Rigidity getStress of zero strain is zero") {
  Rigidity C;
  CHECK(C.getStress(mat9r::zero()) == mat9r::zero());
}

TEST_CASE("Rigidity stress is symmetric and the C-contraction is symmetric") {
  Rigidity C(1e6, 0.3);

  mat9r eps(0.1, 0.01, 0.02, 0.01, 0.12, -0.03, 0.02, -0.03, -0.01);
  mat9r s = C.getStress(eps);
  CHECK(s.xy == doctest::Approx(s.yx));
  CHECK(s.xz == doctest::Approx(s.zx));
  CHECK(s.yz == doctest::Approx(s.zy));

  // a : C : b == b : C : a for symmetric tensors (isotropic stiffness is major-symmetric)
  mat9r a(0.1, 0.2, 0.1, 0.2, 0.3, 0.4, 0.1, 0.4, 0.5);
  mat9r b(0.2, 0.0, 0.1, 0.0, 0.1, 0.2, 0.1, 0.2, 0.3);
  CHECK(C.bigDenum(a, b) == doctest::Approx(C.bigDenum(b, a)));
}
