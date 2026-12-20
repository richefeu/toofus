#include "kwParser2.hpp"
#include <iostream>

int main() {
  double dt = 0.0;
  int n     = 0;

  kwParser parser;
  parser.kwMap["dt"] = kwGet(dt); // no macro
  parser.kwMap["n"]  = [&](std::istream &is) {
    is >> n;
    n *= 2;
  };
  parser.parseString("dt 1e-5  n 4");
  std::cout << "dt = " << dt << ", n = " << n << '\n';
  return 0;
}
