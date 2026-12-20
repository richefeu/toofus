// profiler.hpp with the option __MPI, and a false MPI library (mpi.h in this folder).
// This is a separate program because the macro must be the same in all the compilation units.
// With a real one:  mpicxx -std=c++17 -D__MPI ...
#define __MPI
#define ENABLE_PROFILING
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include "profiler.hpp"

#include <cstdio>
#include <sstream>

static std::string table(Profiler *root) {
  PROFILER::getTimer<ROOT>() = root;
  std::ostringstream out;
  std::streambuf *previous = std::cout.rdbuf(out.rdbuf());
  outputManager().printTimeTable();
  std::cout.rdbuf(previous);
  return out.str();
}

TEST_CASE("profiler::min, mean and max over the processes") {
  Profiler root;
  root.m_duration             = std::chrono::duration<double>(8.0);
  root.find("a")->m_duration  = std::chrono::duration<double>(1.0);
  root.find("bb")->m_duration = std::chrono::duration<double>(2.0);

  std::string res = table(&root);
  Profiler *first = root.m_daughter[0]; // sorted
  CHECK(first->m_name == "bb");
  CHECK(first->m_min == doctest::Approx(2.0));
  CHECK(first->m_mean == doctest::Approx(4.0));
  CHECK(first->m_max == doctest::Approx(6.0));
  CHECK(res.find("MPI feature activated") != std::string::npos);
  const std::string line = res.substr(res.find("► bb"), res.find("► a") - res.find("► bb"));
  CHECK(line.find(" 2.000000 ") < line.find(" 4.000000 "));
  CHECK(line.find(" 4.000000 ") < line.find(" 6.000000 "));
  CHECK(line.find(" 6.000000 ") != std::string::npos);

  fakeRank() = 1; // only the process 0 prints and writes
  CHECK(table(&root) == "");
  outputManager("mpi_doctest").writeFile();
  fakeRank() = 0;
  CHECK_FALSE(std::ifstream(outputManager("mpi_doctest").buildName()).good());
}

TEST_CASE("profiler::the processes don't have the same timers") {
  Profiler root;
  root.m_duration  = std::chrono::duration<double>(5.0);
  fakeSameTimers() = false;
  std::string res  = table(&root);
  fakeSameTimers() = true;
  CHECK(res.find("don't have the same timers") != std::string::npos);
  CHECK(res.find("5.000000") != std::string::npos);
  CHECK_FALSE(root.m_reduced);
}
