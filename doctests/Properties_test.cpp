#include "doctest.h"
#include "Properties.hpp"

TEST_CASE("Properties::add / exists / get_id") {
  Properties p;

  size_t id0 = p.add("density");
  CHECK(id0 == size_t(0));
  // adding the same name again returns the same id
  CHECK(p.add("density") == size_t(0));

  size_t id1 = p.add("young");
  CHECK(id1 == size_t(1));

  CHECK(p.exists("density") == true);
  CHECK(p.exists("missing") == false);

  CHECK(p.get_id("young") == size_t(1));
  // unknown name falls back to 0
  CHECK(p.get_id("missing") == size_t(0));
}

TEST_CASE("Properties::set / get and group growth") {
  Properties p;

  size_t id = p.set("density", 0, 1.5);
  CHECK(id == size_t(0));
  CHECK(p.get(0, 0) == doctest::Approx(1.5));
  CHECK(p.ngroup == size_t(1));

  // setting a value in a group beyond the current count grows ngroup
  p.set("young", 2, 9.0);
  CHECK(p.ngroup == size_t(3));
  CHECK(p.get(1, 2) == doctest::Approx(9.0));
  // existing data is preserved after the resize
  CHECK(p.get(0, 0) == doctest::Approx(1.5));
}

TEST_CASE("Properties::clear") {
  Properties p;
  p.set("density", 0, 1.5);
  p.clear();

  CHECK(p.exists("density") == false);
  CHECK(p.ngroup == size_t(1));
}
