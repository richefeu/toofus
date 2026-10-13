#include "doctest.h"
#include "qgauss.hpp"

// QGaussian(q, beta) is a numerically normalized q-Gaussian distribution.
TEST_CASE("QGaussian pdf is symmetric and peaked at zero") {
  QGaussian qg(1.5, 1.0);

  CHECK(qg(2.0) == qg(-2.0)); // even function => exact equality
  CHECK(qg(0.0) > qg(1.0));
  CHECK(qg(1.0) > qg(3.0));
  CHECK(qg(0.0) > 0.0);
}

TEST_CASE("QGaussian cdf is monotonic and centred on 0.5") {
  QGaussian qg(1.5, 1.0);

  CHECK(qg.get_integrated_value(0.0) == doctest::Approx(0.5).epsilon(0.01));
  CHECK(qg.get_integrated_value(-2.0) < qg.get_integrated_value(0.0));
  CHECK(qg.get_integrated_value(0.0) < qg.get_integrated_value(2.0));
}
