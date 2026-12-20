#include "toofus-gate/exprtk/exprtk.hpp"
#include <iostream>

int main() {
  double x = 0.0;
  exprtk::symbol_table<double> symbols;
  symbols.add_variable("x", x); // a reference
  symbols.add_constants();      // pi, epsilon, inf

  exprtk::expression<double> f;
  f.register_symbol_table(symbols);

  exprtk::parser<double> parser;
  if (!parser.compile("clamp(-0.5, sin(pi * x), 0.5) + x^2", f)) {
    std::cerr << parser.error() << '\n';
    return 1;
  }
  for (x = 0.0; x <= 1.0; x += 0.5) std::cout << "f(" << x << ") = " << f.value() << '\n';
  return 0;
}
