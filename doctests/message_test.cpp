#include "doctest.h"
#include "message.hpp"

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

// What is written in std::cerr during the life of this object
struct MsgCapture {
  std::ostringstream text;
  std::streambuf *previous;
  MsgCapture() : previous(std::cerr.rdbuf(text.rdbuf())) {}
  ~MsgCapture() {
    std::cerr.rdbuf(previous);
  }
};

// The text without the escape sequences: what can be read in the console
static std::string readable(const std::string &s) {
  std::string r;
  for (size_t i = 0; i < s.size(); i++) {
    if (s[i] == '\033') {
      while (i < s.size() && s[i] != 'm') i++;
    } else {
      r += s[i];
    }
  }
  return r;
}

static bool endsWith(const std::string &s, const std::string &end) {
  return s.size() >= end.size() && s.compare(s.size() - end.size(), end.size(), end) == 0;
}

TEST_CASE("message") {
  REQUIRE(msg::HumanReadableSeconds(12345) == "3h 25m 45s");
}

TEST_CASE("msg::HumanReadableSeconds") {
  CHECK(msg::HumanReadableSeconds(0) == "0s");
  CHECK(msg::HumanReadableSeconds(0.25) == "0.25s");
  CHECK(msg::HumanReadableSeconds(59) == "59s");
  CHECK(msg::HumanReadableSeconds(60) == "1m 0s");
  CHECK(msg::HumanReadableSeconds(90.5) == "1m 30.5s");
  CHECK(msg::HumanReadableSeconds(3600) == "1h 0m 0s");
  CHECK(msg::HumanReadableSeconds(3661.9) == "1h 1m 1s"); // no decimals with the hours
  CHECK(msg::HumanReadableSeconds(100.0 * 3600.0) == "100h 0m 0s");
  CHECK(msg::HumanReadableSeconds(-5) == "-5s");
  CHECK(msg::HumanReadableSeconds(-3661) == "-1h 1m 1s");
}

TEST_CASE("msg::styles and colors") {
  struct {
    std::string code;
    int number;
  } codes[] = {{msg::normal(), 0},
               {msg::bold(), 1},
               {msg::dim(), 2},
               {msg::underlined(), 4},
               {msg::blink(), 5},
               {msg::reverse(), 7},
               {msg::hidden(), 8},
               {msg::resetBold(), 22},
               {msg::resetDim(), 22},
               {msg::resetUnderlined(), 24},
               {msg::resetBlink(), 25},
               {msg::resetReverse(), 27},
               {msg::resetHidden(), 28},
               {msg::fg_default(), 39},
               {msg::fg_black(), 30},
               {msg::fg_red(), 31},
               {msg::fg_green(), 32},
               {msg::fg_yellow(), 33},
               {msg::fg_blue(), 34},
               {msg::fg_magenta(), 35},
               {msg::fg_cyan(), 36},
               {msg::fg_lightGray(), 37},
               {msg::fg_darkGray(), 90},
               {msg::fg_lightRed(), 91},
               {msg::fg_lightGreen(), 92},
               {msg::fg_lightYellow(), 93},
               {msg::fg_lightBlue(), 94},
               {msg::fg_lightMagenta(), 95},
               {msg::fg_lightCyan(), 96},
               {msg::fg_white(), 97},
               {msg::bg_default(), 49},
               {msg::bg_black(), 40},
               {msg::bg_red(), 41},
               {msg::bg_green(), 42},
               {msg::bg_yellow(), 43},
               {msg::bg_blue(), 44},
               {msg::bg_magenta(), 45},
               {msg::bg_cyan(), 46},
               {msg::bg_lightGray(), 47},
               {msg::bg_darkGray(), 100},
               {msg::bg_lightRed(), 101},
               {msg::bg_lightGreen(), 102},
               {msg::bg_lightYellow(), 103},
               {msg::bg_lightBlue(), 104},
               {msg::bg_lightMagenta(), 105},
               {msg::bg_lightCyan(), 106},
               {msg::bg_white(), 107}};
  for (auto &c : codes) CHECK(c.code == "\033[" + std::to_string(c.number) + "m");
  CHECK(readable(msg::warn()) == " >WARN: ");
  CHECK(readable(msg::info()) == " >INFO: ");
}

TEST_CASE("msg::messages") {
  std::ostringstream os;
  CHECK(&msg::info("hello", os) == &os); // the stream is returned
  CHECK(readable(os.str()) == "INFO: hello\n");
  os.str("");
  msg::alert("hello", os);
  CHECK(readable(os.str()) == "WARN: hello\n");
  os.str("");
  msg::strongAlert("hello", os);
  CHECK(readable(os.str()) == "WARN: hello\n");
  CHECK(endsWith(os.str(), msg::normal() + "\n")); // the next texts are not colored
  os.str("");
  msg::unknown("key", os);
  CHECK(readable(os.str()) == "WARN: key is unknown!\n");
  os.str("");
  msg::unknown("key", "file.txt", os);
  CHECK(readable(os.str()) == "WARN: key @ file.txt is unknown!\n");

  // std::cerr by default
  MsgCapture err;
  msg::info("a");
  msg::alert("b");
  msg::strongAlert("c");
  msg::unknown("d");
  msg::unknown("e", "f");
  msg::yop();
  CHECK(readable(err.text.str()) == "INFO: a\nWARN: b\nWARN: c\nWARN: d is unknown!\nWARN: e @ f is unknown!\nYop\n");
}

TEST_CASE("msg::bestPrecision and normalPrecision") {
  std::ostringstream os;
  for (double v : {1.0 / 3.0, 0.1, 1.234567890123456789e-300, -std::numeric_limits<double>::max()}) {
    os.str("");
    msg::bestPrecision(os) << v;
    CHECK(std::strtod(os.str().c_str(), nullptr) == v); // nothing is lost
  }
  os.str("");
  msg::normalPrecision(os) << 1.0 / 3.0 << ' ' << 2.0;
  CHECK(os.str() == "0.333333 2");
}

TEST_CASE("msg::loadbar") {
  std::ostringstream os;
  msg::loadbar(0, 10, 4, os);
  CHECK(os.str() == "  0% [    ]\r");
  os.str("");
  msg::loadbar(5, 10, 4, os);
  CHECK(os.str() == " 50% [||  ]\r");
  os.str("");
  msg::loadbar(10, 10, 4, os);
  CHECK(os.str() == "100% [||||]\r");
  os.str("");
  msg::loadbar(0, 0, 4, os); // no division by zero
  CHECK(os.str() == "100% [||||]\r");

  // long loops: about a hundred displays, and always the last one
  size_t nb = 0;
  for (size_t i = 0; i <= 100000; i++) {
    os.str("");
    msg::loadbar(i, 100000, 10, os);
    if (!os.str().empty()) nb++;
  }
  CHECK(nb <= 102);
  CHECK(nb >= 90);
  CHECK(os.str() == "100% [||||||||||]\r");
}

TEST_CASE("message.hpp::macros") {
  {
    MsgCapture err;
    int myVar = 3;
    __SHOW(myVar);
    __SHOW(myVar + 1);
    CHECK(err.text.str() == "myVar = 3\nmyVar + 1 = 4\n");
  }
  {
    MsgCapture err;
    // clang-format off
    __YOP; const int line = __LINE__;
    // clang-format on
    CHECK(err.text.str() == ">>>>>> o__o <<<<<< LINE: " + std::to_string(line) + "\n");
  }
  {
    MsgCapture err;
    __shouldNeverHappen;
    const std::string text = readable(err.text.str());
    CHECK(text.find("WARN: SHOULD NEVER HAPPEN! see line ") == 0);
    CHECK(text.find("message_test.cpp") != std::string::npos);
  }
  std::ostringstream os;
  os << __printCell(5, "ab") << '|' << __printNamedCell(4, "x:", 3, 7) << '|';
  CHECK(os.str() == "ab    |  x: 7   |");
  CHECK((msg::pathSeparator() == '/' || msg::pathSeparator() == '\\'));
}
