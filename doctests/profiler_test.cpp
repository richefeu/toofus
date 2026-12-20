#define ENABLE_PROFILING
#include "profiler.hpp"

#include "doctest.h"

#include <cstdio>
#include <sstream>

static void work() {
  START_TIMER("work");
}

TEST_CASE("profiler::without MPI") {
  CHECK(Profiler().m_duration.count() == 0.0); // was not initialized
  std::ostringstream out;
  std::streambuf *previous = std::cout.rdbuf(out.rdbuf());
  {
    INIT_TIMERS();
    for (int i = 0; i < 3; i++) work();
    PRINT_TIMERS("doctest");
  }
  std::cout.rdbuf(previous);

  Profiler *root = PROFILER::getTimer<ROOT>();
  REQUIRE(root->m_daughter.size() == 1);
  CHECK(root->m_daughter[0]->m_name == "work");
  CHECK(root->m_daughter[0]->m_iteration == 3);
  CHECK(root->m_duration >= root->m_daughter[0]->m_duration);
  CHECK(root->m_duration.count() < 10.0);
  CHECK(out.str().find("► work") != std::string::npos);

  std::string name = outputManager("doctest").buildName();
  CHECK(std::ifstream(name).good());
  std::remove(name.c_str());
}
