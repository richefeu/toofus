#define ENABLE_PROFILING // without it, the macros do nothing
#include "profiler_serial.hpp"
#include <cmath>

double work(int n) {
  START_TIMER("work"); // until the end of the scope
  double x = 0.0;
  for (int i = 0; i < n; i++) x += std::sin(i);
  return x;
}

int main() {
  INIT_TIMERS();
  double s = 0.0;
  for (int i = 0; i < 10; i++) {
    START_TIMER("step");
    s += work(200000);
    s += work(100000);
  }
  PRINT_TIMERS("profiling"); // also writes a file
  return s > 1e9;
}
