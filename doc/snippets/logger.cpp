#include "fmtLogger.hpp"

int main() {
  Logger::setLevel(LogLevel::info); // what is below is not shown
  Logger::setUseColors(false);
  Logger::debug("not shown");
  Logger::info("step {} over {}", 10, 100);
  Logger::warn("time step reduced to {:.2e}", 1.234e-6);
  return 0;
}
