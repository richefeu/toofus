#define FMT_HEADER_ONLY // nothing to be linked
#include "toofus-gate/fmt/include/fmt/format.h"
#include "toofus-gate/fmt/include/fmt/ranges.h"
#include <vector>

int main() {
  fmt::print("{} and {}\n", 42, "text");
  fmt::print("{:8.3f}|{:<8}|{:>8}|{:^8}\n", 3.14159, "left", "right", "center");
  fmt::print("{0:d} {0:x} {0:b} {1:.2e}\n", 42, 12345.678);
  fmt::print("{}\n", std::vector<int>{1, 2, 3}); // with ranges.h

  std::string name = fmt::format("conf{:04d}.txt", 12);
  fmt::print("{name} at t = {t}\n", fmt::arg("name", name), fmt::arg("t", 0.5));
  return 0;
}
