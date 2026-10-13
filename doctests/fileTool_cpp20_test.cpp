#include "doctest.h"
#include "fileTool_cpp20.hpp"

TEST_CASE("fileTool_cpp20") {
  REQUIRE(fileTool_cpp20::fileExists("fileTool_cpp20_test.cpp"));
  std::string str("/complicated/path/to/find/the/file/file.name.ext");
  REQUIRE(fileTool_cpp20::GetFileExt(str) == "ext");
  REQUIRE(fileTool_cpp20::GetFilePath(str) == "/complicated/path/to/find/the/file");
  REQUIRE(fileTool_cpp20::GetFileName(str) == "file.name");
}
