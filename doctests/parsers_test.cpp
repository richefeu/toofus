#include "doctest.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "config_json.hpp"
#include "exprParser.hpp"
#include "ioDataTable.hpp"
#include "kwParser.hpp"
#include "nextToken.hpp"
#include "stringManip.hpp"

// Same names as in nanoExprParser2.hpp and kwParser.hpp
namespace v1 {
#include "nanoExprParser.hpp"
}
namespace v2 {
#include "kwParser2.hpp"
}

TEST_CASE("kwParser::the last keyword is not ignored without a final end-of-line") {
  int a = 0, b = 0, nb = 0;
  kwParser p(false);
  p.kwMap["a"]    = __GET__(is, a);
  p.kwMap["b"]    = __GET__(is, b);
  p.kwMap["last"] = __DO__(is) {
    (void)is;
    nb++;
  };
  p.parseString("a 1 # comment b 5\nb 2 last");
  CHECK(a == 1);
  CHECK(b == 2);
  CHECK(nb == 1);
  p.parseString("a 3 EOF b 4");
  CHECK(a == 3);
  CHECK(b == 2);
}

TEST_CASE("kwParser2::copy") {
  int a = 0, b = 0;
  v2::kwParser *p = new v2::kwParser(false);
  p->kwMap["a"]   = v2::kwGet(a);
  v2::kwParser cpy(*p), assigned;
  assigned = *p;
  delete p;
  cpy.kwMap["b"] = v2::kwGet(b);
  cpy.parseString("a 1 b 2");
  CHECK(a == 1);
  CHECK(b == 2);
  assigned.parseString("a 3");
  CHECK(a == 3);
}

TEST_CASE("kwParser2::addKw replaces an existing keyword") {
  int a = 0, b = 0;
  v2::kwParser p(false);
  p.addKw("key", v2::kwGet(a));
  p.addKw("key", v2::kwGet(b));
  p.parseString("key 5");
  CHECK(a == 0);
  CHECK(b == 5);
}

static bool eval(const char *expr, double &r) {
  v1::nanoExprParser<double> p;
  return p.parse(expr, r);
}

TEST_CASE("nanoExprParser (version 1)") {
  struct {
    const char *expr;
    double value;
  } good[] = {{"2+3", 5},         {" 2 + 3 ", 5},  {"(2+3)*4", 20}, {"sqrt(2+2)", 2}, {"sqrt(4)+1", 3},
              {"pow(2,3)*2", 16}, {"2*3^2", 18},   {"1.5e2", 150},  {"-2+1", -1},     {"cos(pi)", -1},
              {"10/4/5", 0.5},    {"2e-3*1e3", 2}, {".5*2", 1},     {"8-3-2", 3},     {"2*-3", -6},
              {"-2^2", -4},       {"(-2)^2", 4},   {"2^-1", 0.5},    {"2*-3^2", -18}};
  for (auto &t : good) {
    CAPTURE(t.expr);
    double r = 0.0;
    CHECK(eval(t.expr, r));
    CHECK(r == doctest::Approx(t.value));
  }
  for (const char *expr : {"2*", "1/0", "(1+2", "unknown", "foo(2)", "2 3", "", "1.2.3", "pow(2)"}) {
    CAPTURE(expr);
    double r = 0.0;
    CHECK_FALSE(eval(expr, r));
  }
}

TEST_CASE("nanoExprParser (version 1)::many constants and copy") {
  v1::nanoExprParser<double> *p = new v1::nanoExprParser<double>();
  for (int i = 0; i < 50; i++) p->addConstant("c" + std::to_string(i), i);
  double x = 2.0, r = 0.0;
  p->addVariable("x", &x);
  v1::nanoExprParser<double> cpy(*p);
  delete p;
  CHECK(cpy.parse("c1 + c49 * x", r));
  CHECK(r == 99.0);
}

TEST_CASE("exprParser::long expressions") {
  exprParser<double> p;
  double x = 1.0, r = 0.0;
  p.addVariable("x", &x);

  std::string power = "x", sum = "x", nested = "x";
  for (int i = 0; i < 400; i++) power += "^x";
  for (int i = 0; i < 5000; i++) sum += "+x";
  for (int i = 0; i < 150; i++) nested = "x+x*x^(" + nested + ")";

  CHECK(p.parse(power, r));
  CHECK_FALSE(p.compile(power)); // was a stack overflow
  CHECK_FALSE(p.compile(nested));
  auto ce = p.compile(sum);
  REQUIRE(ce);
  CHECK(ce.eval() == 5001.0);
  CHECK_FALSE(p.parse(std::string(1000000, '-') + "1", r));
  CHECK_FALSE(p.compile(std::string(1000000, '-') + "1"));
  CHECK(p.parse("--x", r));
  CHECK(r == 1.0);
}

TEST_CASE("ConfigJson::save and read again") {
  const char *name = "config_json_test.json";
  {
    ConfigJson c;
    c["small"]    = jsonNumber(1.5e-9);
    c["third"]    = jsonNumber(1.0 / 3.0);
    c["int"]      = jsonNumber(-12);
    c["str"]      = std::string("hello");
    c["in"]["kn"] = jsonNumber(1e6);
    c.save(name);
  }
  ConfigJson c(name);
  CHECK(static_cast<double>(c.get<jsonNumber>("small")) == 1.5e-9); // was saved as 0.000000
  CHECK(static_cast<double>(c.get<jsonNumber>("third")) == 1.0 / 3.0);
  CHECK(static_cast<int>(c.get<jsonNumber>("int")) == -12);
  CHECK(std::get<std::string>(c["str"]) == "hello");
  CHECK(static_cast<double>(c.get_in<jsonNumber>("in", "kn")) == 1e6);

  std::ofstream(name) << "{\"big\": 12345678901, \"e\": 2.5E+3}";
  ConfigJson d(name);
  CHECK(static_cast<double>(d.get<jsonNumber>("big")) == 12345678901.0);
  CHECK(static_cast<double>(d.get<jsonNumber>("e")) == 2500.0);
  std::ofstream(name) << "{\"flag\": true}";
  CHECK_THROWS_AS(ConfigJson{name}, std::invalid_argument);
  std::remove(name);
}

TEST_CASE("ioDataTable::separators, empty lines, and what has been saved can be loaded") {
  const char *name = "ioDataTable_test.txt";
  std::ofstream(name) << "# comment\n\n  1, 2,\t3 \r\n4  5  6\n   \n7,8,9";
  std::vector<std::vector<double>> T;
  loadDataTable(name, T);
  CHECK(T == std::vector<std::vector<double>>({{1, 4, 7}, {2, 5, 8}, {3, 6, 9}}));
  saveDataTable(name, T);
  std::vector<std::vector<double>> T2;
  loadDataTable(name, T2);
  CHECK(T2 == T);
  std::remove(name);
}

TEST_CASE("nextToken::end of the stream") {
  std::istringstream is("a = (12, \"two words\") last");
  nextToken tok(is);
  std::vector<std::string> read;
  for (int i = 0; i < 5; i++) {
    std::string s;
    tok.getNext(s);
    read.push_back(s);
  }
  CHECK(read == std::vector<std::string>({"a", "12", "two words", "last", ""}));
}

TEST_CASE("readQuotedString::empty stream") {
  std::istringstream is("   ");
  CHECK(readQuotedString(is) == "");
  std::istringstream is2("  'a b' c");
  CHECK(readQuotedString(is2) == "a b");
}
