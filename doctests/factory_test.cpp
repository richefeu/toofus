#include "doctest.h"
#include "factory.hpp"

namespace {
struct Shape {
  virtual ~Shape() {}
  virtual int sides() const = 0;
};
struct Triangle : Shape {
  int sides() const override { return 3; }
};
struct Square : Shape {
  int sides() const override { return 4; }
};
} // namespace

TEST_CASE("factory::register and create") {
  Factory<Shape> *f = Factory<Shape>::Instance();
  f->RegisterFactoryFunction("triangle", []() -> Shape * { return new Triangle(); });
  f->RegisterFactoryFunction("square", []() -> Shape * { return new Square(); });

  // the factory is a singleton: the same instance is returned every time
  CHECK(Factory<Shape>::Instance() == f);

  Shape *a = f->Create("triangle");
  Shape *b = f->Create("square");
  REQUIRE(a != nullptr);
  REQUIRE(b != nullptr);
  CHECK(a->sides() == 3);
  CHECK(b->sides() == 4);

  // unknown keys return nullptr
  CHECK(f->Create("hexagon") == nullptr);

  delete a;
  delete b;
}
