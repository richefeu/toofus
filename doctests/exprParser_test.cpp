#include "doctest.h"
#include "exprParser.hpp"

#include <cmath>

TEST_CASE("exprParser arithmetic and precedence") {
  exprParser<double> p;
  double r = 0.0;
  CHECK(p.parse("1+2*3", r));
  CHECK(r == doctest::Approx(7));
  CHECK(p.parse("(1+2)*3", r));
  CHECK(r == doctest::Approx(9));
  CHECK(p.parse("10/4", r));
  CHECK(r == doctest::Approx(2.5));
  CHECK(p.parse("7%3", r));
  CHECK(r == doctest::Approx(1));
  CHECK(p.parse("2^3", r));
  CHECK(r == doctest::Approx(8));
  CHECK(p.parse("-3+1", r));
  CHECK(r == doctest::Approx(-2));
}

TEST_CASE("exprParser constants and functions") {
  exprParser<double> p;
  double r = 0.0;
  CHECK(p.parse("pi", r));
  CHECK(r == doctest::Approx(3.141592653589793));
  CHECK(p.parse("e", r));
  CHECK(r == doctest::Approx(2.718281828459045));

  CHECK(p.parse("sqrt(16)", r));
  CHECK(r == doctest::Approx(4));
  CHECK(p.parse("abs(-5)", r));
  CHECK(r == doctest::Approx(5));
  CHECK(p.parse("sin(0)", r));
  CHECK(r == doctest::Approx(0));
  CHECK(p.parse("cos(0)", r));
  CHECK(r == doctest::Approx(1));
  CHECK(p.parse("log(e)", r));
  CHECK(r == doctest::Approx(1));
  CHECK(p.parse("exp(1)", r));
  CHECK(r == doctest::Approx(std::exp(1.0)));
  CHECK(p.parse("pow(2,10)", r));
  CHECK(r == doctest::Approx(1024));
  CHECK(p.parse("atan2(0,1)", r));
  CHECK(r == doctest::Approx(0));
  CHECK(p.parse("min(3,7)", r));
  CHECK(r == doctest::Approx(3));
  CHECK(p.parse("max(3,7)", r));
  CHECK(r == doctest::Approx(7));
}

TEST_CASE("exprParser comparisons and if") {
  exprParser<double> p;
  double r = 0.0;
  CHECK(p.parse("3<5", r));
  CHECK(r == doctest::Approx(1));
  CHECK(p.parse("3>5", r));
  CHECK(r == doctest::Approx(0));
  CHECK(p.parse("2==2", r));
  CHECK(r == doctest::Approx(1));
  CHECK(p.parse("2!=2", r));
  CHECK(r == doctest::Approx(0));
  CHECK(p.parse("4<=4", r));
  CHECK(r == doctest::Approx(1));

  CHECK(p.parse("if(1, 10, 20)", r));
  CHECK(r == doctest::Approx(10));
  CHECK(p.parse("if(0, 10, 20)", r));
  CHECK(r == doctest::Approx(20));
  CHECK(p.parse("if(3<5, 1, -1)", r));
  CHECK(r == doctest::Approx(1));
}

TEST_CASE("exprParser variables and custom constants") {
  exprParser<double> p;
  double x = 5.0, y = 2.0;
  p.addVariable("x", &x);
  p.addVariable("y", &y);
  p.addConstant("kn", 1000.0);

  double r = 0.0;
  CHECK(p.parse("x*y+1", r));
  CHECK(r == doctest::Approx(11));
  x = 10.0; // parse() reads the current value of the bound variable
  CHECK(p.parse("x*y+1", r));
  CHECK(r == doctest::Approx(21));
  CHECK(p.parse("kn*2", r));
  CHECK(r == doctest::Approx(2000));
}

TEST_CASE("exprParser compile then eval sees live variables") {
  exprParser<double> p;
  double x = 3.0;
  p.addVariable("x", &x);

  auto prog = p.compile("x*x + 1");
  REQUIRE(bool(prog));
  CHECK(prog.eval() == doctest::Approx(10)); // 3*3+1
  x = 5.0;                                   // compiled program reads *ptr at eval time
  CHECK(prog.eval() == doctest::Approx(26)); // 5*5+1
}

TEST_CASE("exprParser error handling") {
  exprParser<double> p;
  double r = 0.0;
  CHECK_FALSE(p.parse("2+", r));     // incomplete expression
  CHECK_FALSE(p.parse("(2+3", r));   // missing closing parenthesis
  CHECK_FALSE(p.parse("foo(2)", r)); // unknown function
  CHECK_FALSE(p.parse("1/0", r));    // division by literal zero caught at parse time
  CHECK(p.errorMsg().size() > 0);
}

TEST_CASE("exprParser sign and powers") {
  exprParser<double> p;
  double x = 3.0, r = 0.0;
  p.addVariable("x", &x);
  struct {
    const char *expr;
    double value;
  } cases[] = {{"-2^2", -4},    {"(-2)^2", 4}, {"-x^2", -9},    {"2^-1", 0.5},    {"2^-x", 0.125}, {"--2^2", 4},
               {"1 - 2^2", -3}, {"-2*3", -6},  {"2*-3^2", -18}, {"-2^-2", -0.25}, {"+x^2", 9},     {"-x^2^0.5", -4.728804},
               {"-x % 2", -1},  {"-sqrt(4)^2", -4}};
  for (auto &c : cases) {
    CAPTURE(c.expr);
    CHECK(p.parse(c.expr, r));
    CHECK(r == doctest::Approx(c.value));
    auto prog = p.compile(c.expr);
    REQUIRE(bool(prog));
    CHECK(prog.eval() == doctest::Approx(c.value));
  }
  CHECK_FALSE(p.parse("-", r));
  CHECK_FALSE(bool(p.compile("2^-")));
}
