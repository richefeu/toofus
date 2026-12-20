// These headers are also included in another test: check that the program can still be linked
#include "delaunay2D.hpp"
#include "profiler.hpp"

#include "doctest.h"

TEST_CASE("headers included in several compilation units") {
  CHECK(dist(Point2D(0, 0), Point2D(3, 4)) == doctest::Approx(5.0));
}
