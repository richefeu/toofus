#include "doctest.h"
#include "nanoExprParser2.hpp"

#include <sstream>

TEST_CASE("nanoExprParser") {

/* ---------------- BASIC OPERATIONS ---------------- */

SUBCASE("Addition") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("1+2", result));
    CHECK(result == doctest::Approx(3));
}

SUBCASE("Subtraction") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("5-3", result));
    CHECK(result == doctest::Approx(2));
}

SUBCASE("Multiplication") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("4*3", result));
    CHECK(result == doctest::Approx(12));
}

SUBCASE("Division") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("10/2", result));
    CHECK(result == doctest::Approx(5));
}

/* ---------------- PRECEDENCE ---------------- */

SUBCASE("Operator precedence") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("2+3*4", result));
    CHECK(result == doctest::Approx(14));
}

SUBCASE("Parentheses override precedence") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("(2+3)*4", result));
    CHECK(result == doctest::Approx(20));
}

/* ---------------- POWER ---------------- */

SUBCASE("Power operator") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("2^3", result));
    CHECK(result == doctest::Approx(8));
}

/* ---------------- CONSTANTS ---------------- */

SUBCASE("Pi constant") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("pi", result));
    CHECK(result == doctest::Approx(3.141592653589793));
}

SUBCASE("E constant") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("e", result));
    CHECK(result == doctest::Approx(2.718281828459045));
}

/* ---------------- VARIABLES ---------------- */

SUBCASE("Variable usage") {
    nanoExprParser<double> parser;
    double result;
    double x = 5;
    parser.addVariable("x", &x);

    CHECK(parser.parse("x*2", result));
    CHECK(result == doctest::Approx(10));
}

SUBCASE("Multiple variables") {
    nanoExprParser<double> parser;
    double result;
    double x = 2, y = 3;
    parser.addVariable("x", &x);
    parser.addVariable("y", &y);

    CHECK(parser.parse("x+y*2", result));
    CHECK(result == doctest::Approx(8));
}

/* ---------------- FUNCTIONS ---------------- */

SUBCASE("Sqrt function") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("sqrt(9)", result));
    CHECK(result == doctest::Approx(3));
}

SUBCASE("Sin function") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("sin(0)", result));
    CHECK(result == doctest::Approx(0));
}

SUBCASE("Cos function") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("cos(0)", result));
    CHECK(result == doctest::Approx(1));
}

SUBCASE("Log function") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("log(e)", result));
    CHECK(result == doctest::Approx(1));
}

SUBCASE("Log10 function") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("log10(100)", result));
    CHECK(result == doctest::Approx(2));
}

SUBCASE("Exp function") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("exp(1)", result));
    CHECK(result == doctest::Approx(std::exp(1)));
}

SUBCASE("Pow function") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("pow(2,3)", result));
    CHECK(result == doctest::Approx(8));
}

/* ---------------- FLOATING POINT ---------------- */

SUBCASE("Floating point number") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("3.14", result));
    CHECK(result == doctest::Approx(3.14));
}

SUBCASE("Scientific notation") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("1e3", result));
    CHECK(result == doctest::Approx(1000));
}

/* ---------------- UNARY OPERATORS ---------------- */

SUBCASE("Unary minus") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("-5+3", result));
    CHECK(result == doctest::Approx(-2));
}

SUBCASE("Unary plus") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("+5", result));
    CHECK(result == doctest::Approx(5));
}

/* ---------------- EDGE CASES ---------------- */

SUBCASE("Division by zero") {
    nanoExprParser<double> parser;
    double result;
    CHECK_FALSE(parser.parse("5/0", result));
}

SUBCASE("Invalid expression") {
    nanoExprParser<double> parser;
    double result;
    CHECK_FALSE(parser.parse("2+", result));
}

SUBCASE("Unknown variable") {
    nanoExprParser<double> parser;
    double result;
    CHECK_FALSE(parser.parse("unknown", result));
    CHECK_FALSE(parser.parse("2 + unknown * 3", result));
    std::istringstream is("$unknown + 1$");
    parser.getValue(is, result);
    CHECK(std::isnan(result));
}

SUBCASE("Unknown function") {
    nanoExprParser<double> parser;
    double result;
    CHECK_FALSE(parser.parse("foo(2)", result));
}

SUBCASE("Missing parenthesis") {
    nanoExprParser<double> parser;
    double result;
    CHECK_FALSE(parser.parse("(2+3", result));
}

/* ---------------- COMPLEX EXPRESSIONS ---------------- */

SUBCASE("Complex expression") {
    nanoExprParser<double> parser;
    double result;
    CHECK(parser.parse("sqrt(16) + pow(2,3) * (3+1)", result));
    CHECK(result == doctest::Approx(36));
}

}
TEST_CASE("nanoExprParser::priority of the powers, many constants") {
  nanoExprParser<double> parser;
  double result = 0.0;
  CHECK(parser.parse("2*3^2", result));
  CHECK(result == 18.0);
  CHECK(parser.parse("2^3^2", result));
  CHECK(result == 512.0);
  CHECK_FALSE(parser.parse(".", result)); // an exception was thrown
  for (int i = 0; i < 50; i++) parser.addConstant("c" + std::to_string(i), i);
  CHECK(parser.parse("c1 + c49 + 0*pi", result));
  CHECK(result == 50.0);
}

TEST_CASE("nanoExprParser::sign and powers") {
  nanoExprParser<double> parser;
  double x = 3.0, r = 0.0;
  parser.addVariable("x", &x);
  struct {
    const char *expr;
    double value;
  } cases[] = {{"-2^2", -4},    {"(-2)^2", 4}, {"-x^2", -9},    {"2^-1", 0.5},    {"2^-x", 0.125}, {"--2^2", 4},
               {"1 - 2^2", -3}, {"-2*3", -6},  {"2*-3^2", -18}, {"-2^-2", -0.25}, {"+2^2", 4},     {"- x ^ 2 + 1", -8}};
  for (auto &c : cases) {
    CAPTURE(c.expr);
    CHECK(parser.parse(c.expr, r));
    CHECK(r == doctest::Approx(c.value));
  }
}
