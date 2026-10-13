#include "doctest.h"
#include "stringManip.hpp"

TEST_CASE("stringManip::inplaceTrim") {
  std::string s = "  abc  ";
  inplaceTrim(s);
  CHECK(s == "abc");

  std::string allSpaces = "   \t  ";
  inplaceTrim(allSpaces);
  CHECK(allSpaces == "");

  std::string clean = "abc";
  inplaceTrim(clean);
  CHECK(clean == "abc");
}

TEST_CASE("stringManip::startsWith") {
  CHECK(startsWith("hello", "he") == true);
  CHECK(startsWith("hello", "hello") == true);
  CHECK(startsWith("hello", "") == true);
  CHECK(startsWith("he", "hello") == false);
  CHECK(startsWith("hello", "lo") == false);
}

TEST_CASE("stringManip::tokenizeString") {
  CHECK(tokenizeString("a b  c").size() == size_t(3));
  CHECK(tokenizeString("").size() == size_t(0));
  // unordered_set collapses duplicates
  CHECK(tokenizeString("a a b").size() == size_t(2));

  auto words = tokenizeString("the quick brown");
  CHECK(words.count("quick") == size_t(1));
  CHECK(words.count("missing") == size_t(0));
}

TEST_CASE("stringManip::removeAccents") {
  CHECK(removeAccents("Café") == "Cafe");
  CHECK(removeAccents("naïve") == "naive");
  CHECK(removeAccents("Ångström") == "Angstrom");
  CHECK(removeAccents("plain") == "plain");
}

TEST_CASE("stringManip::normalizeString") {
  CHECK(normalizeString("Café--au-lait") == "cafe au lait");
  CHECK(normalizeString("  Hello World  ") == "hello world");
}

TEST_CASE("stringManip::match") {
  int score = -1;

  CHECK(match("hello world", "hello world", score) == true);
  CHECK(score == 100);

  match("hello world", "hello mars", score);
  CHECK(score == 50);
}
