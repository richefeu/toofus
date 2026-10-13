#include "doctest.h"
#include "transformation.hpp"

#include <cmath>

TEST_CASE("Transformation::identity by default") {
  Transformation<double> T;
  vec3r v(3, -2, 5);
  T.apply(v);
  CHECK(v.x == doctest::Approx(3.0));
  CHECK(v.y == doctest::Approx(-2.0));
  CHECK(v.z == doctest::Approx(5.0));
}

TEST_CASE("Transformation::translate") {
  Transformation<double> T;
  T.translate(1.0, 2.0, 3.0);
  vec3r v(0, 0, 0);
  T.apply(v);
  CHECK(v.x == doctest::Approx(1.0));
  CHECK(v.y == doctest::Approx(2.0));
  CHECK(v.z == doctest::Approx(3.0));
}

TEST_CASE("Transformation::rotate 90 deg about z") {
  Transformation<double> T;
  T.rotate(0.0, 0.0, 1.0, M_PI / 2.0);
  vec3r v(1, 0, 0);
  T.apply(v);
  CHECK(v.x == doctest::Approx(0.0));
  CHECK(v.y == doctest::Approx(1.0));
  CHECK(v.z == doctest::Approx(0.0));
}

TEST_CASE("Transformation::composed (last applied first)") {
  Transformation<double> T;
  T.translate(1.0, 0.0, 0.0).rotate(0.0, 0.0, 1.0, M_PI / 2.0).translate(-1.0, 0.0, 0.0);
  vec3r v(2, 0, 0);
  T.apply(v);
  // (2,0,0) -> translate(-1) -> (1,0,0) -> rot z 90 -> (0,1,0) -> translate(+1) -> (1,1,0)
  CHECK(v.x == doctest::Approx(1.0));
  CHECK(v.y == doctest::Approx(1.0));
  CHECK(v.z == doctest::Approx(0.0));
}

TEST_CASE("Transformation::reset variants") {
  Transformation<double> T;
  T.translate(5.0, 0.0, 0.0).rotate(0.0, 0.0, 1.0, M_PI / 2.0);

  SUBCASE("reset gives back the identity") {
    T.reset();
    vec3r v(1, 2, 3);
    T.apply(v);
    CHECK(v.x == doctest::Approx(1.0));
    CHECK(v.y == doctest::Approx(2.0));
    CHECK(v.z == doctest::Approx(3.0));
  }

  SUBCASE("reset_translation keeps the rotation") {
    T.reset_translation();
    vec3r v(1, 0, 0);
    T.apply(v); // pure rotation about z by 90 deg
    CHECK(v.x == doctest::Approx(0.0));
    CHECK(v.y == doctest::Approx(1.0));
    CHECK(v.z == doctest::Approx(0.0));
  }

  SUBCASE("reset_rotation keeps the translation") {
    T.reset_rotation();
    vec3r v(0, 0, 0);
    T.apply(v); // pure translation (5,0,0)
    CHECK(v.x == doctest::Approx(5.0));
    CHECK(v.y == doctest::Approx(0.0));
    CHECK(v.z == doctest::Approx(0.0));
  }
}
