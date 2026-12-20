#include "kwParser.hpp"
#include <iostream>

int main() {
  double dt = 0.0;
  std::string name;
  std::vector<double> radii;

  kwParser parser;
  parser.kwMap["dt"]    = __GET__(is, dt);
  parser.kwMap["name"]  = __GET__(is, name);
  parser.kwMap["radii"] = __DO__(is) {
    size_t n;
    is >> n;
    radii.resize(n);
    for (double &r : radii) is >> r;
  };

  parser.parseString("# everything after a # or a ! is a comment\n" // parse("file.txt") for a file
                     "name  sample1\n"
                     "dt    1e-5\n"
                     "radii 3   0.1 0.2 0.3\n");
  std::cout << name << ", dt = " << dt << ", " << radii.size() << " radii\n";
  return 0;
}
