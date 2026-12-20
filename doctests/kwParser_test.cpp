#include "doctest.h"
#include "kwParser.hpp"

#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

// What is written in a stream (std::cout, std::cerr) during the life of this object
struct KwCapture {
  std::ostream &os;
  std::ostringstream text;
  std::streambuf *previous;
  KwCapture(std::ostream &o) : os(o), previous(o.rdbuf(text.rdbuf())) {}
  ~KwCapture() {
    os.rdbuf(previous);
  }
};

TEST_CASE("kwParser") {
  kwParser parser(false);

  double value        = 0.0;
  parser.kwMap["key"] = __GET__(is, value);
  parser.parseString("key 12.34");
  REQUIRE(value == 12.34);
}

TEST_CASE("kwParser::addKw, __GET__ and __DO__") {
  kwParser parser(false);
  int n = 0;
  std::string name;
  std::vector<double> values;
  parser.addKw("n", __GET__(is, n));
  parser.kwMap["name"]   = __GET__(is, name);
  parser.kwMap["values"] = __DO__(is) {
    size_t nb = 0;
    is >> nb;
    values.resize(nb);
    for (double &v : values) is >> v;
  };
  parser.parseString("values 3 1.5 -2 3e2\n  n\t7\r\nname /a/path # a comment\n");
  CHECK(n == 7);
  CHECK(name == "/a/path"); // it is not a comment, because it is read by the keyword
  CHECK(values == std::vector<double>({1.5, -2.0, 300.0}));

  // the last value is kept, and a keyword can be redefined
  int other = 0;
  parser.parseString("n 1 n 2");
  CHECK(n == 2);
  parser.addKw("n", __GET__(is, other));
  parser.parseString("n 9");
  CHECK(n == 2);
  CHECK(other == 9);
}

TEST_CASE("kwParser::comments") {
  kwParser parser(false);
  int a = 0, b = 0;
  parser.kwMap["a"] = __GET__(is, a);
  parser.kwMap["b"] = __GET__(is, b);
  parser.parseString("# a 1\n! a 2\n/ a 3\n// a 4\n#a 5\na 6 # b 7\nb 8 // a 9");
  CHECK(a == 6);
  CHECK(b == 8);
  parser.parseString("");
  parser.parseString("# nothing else");
  CHECK(a == 6);
}

TEST_CASE("kwParser::breakStr") {
  kwParser parser(false);
  int a             = 0;
  parser.kwMap["a"] = __GET__(is, a);
  parser.parseString("a 1 EOF a 2");
  CHECK(a == 1);
  parser.breakStr = "STOP";
  std::istringstream is("a 3 EOF a 4 STOP rest of the stream");
  parser.parse(is);
  CHECK(a == 4);
  std::string word;
  is >> word; // what follows can still be read by the application
  CHECK(word == "rest");
}

TEST_CASE("kwParser::unknown keywords") {
  int a = 0;
  kwParser talking, silent(false);
  CHECK(talking.warn);
  CHECK_FALSE(silent.warn);
  talking.kwMap["a"] = silent.kwMap["a"] = __GET__(is, a);
  {
    KwCapture out(std::cout);
    talking.parseString("what a 5");
    CHECK(out.text.str() == "@kwParser::parse, unknown token: what\n");
  }
  CHECK(a == 5);
  KwCapture out(std::cout);
  silent.parseString("what A a 6"); // the case matters
  CHECK(out.text.str().empty());
  CHECK(a == 6);
}

TEST_CASE("kwParser::the parsing stops where a value cannot be read") {
  kwParser parser(false);
  int a = 0, b = 0;
  parser.kwMap["a"] = __GET__(is, a);
  parser.kwMap["b"] = __GET__(is, b);
  parser.parseString("a 1 b two a 3");
  CHECK(a == 1);
  CHECK(b == 0);
  parser.parseString("a 4"); // the parser can still be used
  CHECK(a == 4);
}

TEST_CASE("kwParser::warning when a value cannot be read") {
  kwParser parser;
  int a = 0, b = 0, sum = 0;
  parser.kwMap["a"]   = __GET__(is, a);
  parser.kwMap["b"]   = __GET__(is, b);
  parser.kwMap["all"] = __DO__(is) {
    int v = 0;
    while (is >> v) sum += v;
  };
  const std::string message = "@kwParser::parse, cannot read the value of 'b', what follows is ignored\n";
  KwCapture out(std::cout);
  parser.parseString("a 1 b two a 3\n");
  CHECK(out.text.str() == message);
  CHECK(a == 1); // the reading itself is the same as without the warning

  // no false alarm
  out.text.str("");
  parser.parseString("a 1 b 2");
  parser.parseString("a 1 b 2\n");
  parser.parseString("all 1 2 3"); // this action reads up to the end
  parser.parseString("all 1 2 3\n");
  CHECK(sum == 12);
  CHECK(out.text.str().empty());

  parser.warn = false;
  parser.parseString("a 1 b two a 3\n");
  CHECK(out.text.str().empty());
}

TEST_CASE("kwParser::files") {
  const char *name = "kwParser_test.txt";
  kwParser parser(false);
  double dt               = 0.0;
  int n                   = 0;
  parser.kwMap["dt"]      = __GET__(is, dt);
  parser.kwMap["n"]       = __GET__(is, n);
  parser.kwMap["include"] = __DO__(is) { // a file that reads another one
    std::string other;
    is >> other;
    parser.parse(other.c_str());
  };
  {
    std::ofstream file(name);
    file << "# data\ndt 1e-3\n\nn 12"; // without a final end-of-line
  }
  parser.parse(name);
  CHECK(dt == 1e-3);
  CHECK(n == 12);
  dt = 0.0;
  parser.parseString("include kwParser_test.txt n 13");
  CHECK(dt == 1e-3);
  CHECK(n == 13);
  std::remove(name);

  KwCapture err(std::cerr);
  parser.parse(name); // it doesn't exist anymore
  CHECK(err.text.str() == "@kwParser::parse, file kwParser_test.txt cannot be opened\n");
  CHECK(n == 13);
}

TEST_CASE("kwParser::copy") {
  int a = 0, b = 0;
  kwParser first(false);
  first.kwMap["a"] = __GET__(is, a);
  first.breakStr   = "END";
  kwParser second(first);
  second.kwMap["b"] = __GET__(is, b);
  second.parseString("a 1 b 2 END a 3");
  CHECK(a == 1);
  CHECK(b == 2);
  first.parseString("b 4"); // the first one is not modified
  CHECK(b == 2);
}
