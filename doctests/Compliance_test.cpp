#include "doctest.h"
#include "Compliance.hpp"
#include "Rigidity.hpp"

TEST_CASE("Compliance coefficients match the isotropic elasticity formulas") {
  const double Y = 5e6, P = 0.3;
  Compliance S(Y, P);

  CHECK(S.Cinv1 == doctest::Approx(1.0 / Y));
  CHECK(S.Cinv2 == doctest::Approx(-P / Y));
  CHECK(S.Cinv3 == doctest::Approx((1.0 + P) / Y));
}

TEST_CASE("Compliance getStrain of zero stress is zero") {
  Compliance S;
  CHECK(S.getStrain(mat9r::zero()) == mat9r::zero());
}

TEST_CASE("Compliance is the inverse of Rigidity (strain round-trip)") {
  Rigidity C(1e6, 0.3);
  Compliance S(1e6, 0.3);

  mat9r eps(0.1, 0.01, 0.02, 0.01, 0.12, -0.03, 0.02, -0.03, -0.01);
  mat9r back = S.getStrain(C.getStress(eps));

  CHECK(back.xx == doctest::Approx(eps.xx));
  CHECK(back.yy == doctest::Approx(eps.yy));
  CHECK(back.zz == doctest::Approx(eps.zz));
  CHECK(back.xy == doctest::Approx(eps.xy));
  CHECK(back.xz == doctest::Approx(eps.xz));
  CHECK(back.yz == doctest::Approx(eps.yz));
}
