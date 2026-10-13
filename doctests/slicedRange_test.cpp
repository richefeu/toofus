#include "doctest.h"
#include "slicedRange.hpp"

TEST_CASE("slicedRange::set / accessors") {
  slicedRange<double> r;
  r.set(0.0, 10.0, 10);

  CHECK(r.getNumberOfSlices() == 10);
  CHECK(r.getStep() == doctest::Approx(1.0));
  CHECK(r.getLeftValue() == doctest::Approx(0.0));
  CHECK(r.getRightValue() == doctest::Approx(10.0));
}

TEST_CASE("slicedRange::getID") {
  slicedRange<double> r;
  r.set(0.0, 10.0, 10);

  CHECK(r.getID(0.0) == 0);
  CHECK(r.getID(5.5) == 5);
  CHECK(r.getID(9.99) == 9);
  // value at (or beyond) the right edge is reported out of range (negative)
  CHECK(r.getID(10.0) < 0);
  // value below the left edge gives a negative slice
  CHECK(r.getID(-0.5) < 0);
}

TEST_CASE("slicedRange::set_MinWidthNb") {
  slicedRange<double> r;
  r.set_MinWidthNb(0.0, 2.0, 5); // width 2, 5 slices => [0, 10)

  CHECK(r.getNumberOfSlices() == 5);
  CHECK(r.getStep() == doctest::Approx(2.0));
  CHECK(r.getRightValue() == doctest::Approx(10.0));
  CHECK(r.getID(3.0) == 1);
  CHECK(r.getID(2.0) == 1);
  CHECK(r.getID(1.9) == 0);
}

TEST_CASE("slicedRange::constructor") {
  slicedRange<double> r(0.0, 10.0, 5);
  CHECK(r.getNumberOfSlices() == 5);
  CHECK(r.getStep() == doctest::Approx(2.0));
}
