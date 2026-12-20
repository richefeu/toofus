#include "exprParser.hpp"
#include <iostream>
#include <sstream>

int main() {
  exprParser<double> p;
  double x = 2.0, r;
  p.addVariable("x", &x); // a pointer: the current value is always used
  p.addConstant("kn", 1e6);

  if (p.parse("kn * sqrt(x^2 + 5)", r)) std::cout << "r = " << r << '\n';

  // Compile once, evaluate many times
  auto f = p.compile("if(x > 0, x * sin(pi/2), 0)");
  if (f) {
    for (x = -1.0; x <= 1.0; x += 1.0) std::cout << "f(" << x << ") = " << f.eval() << '\n';
  }

  if (!p.parse("2 * (3 + ", r)) std::cout << "error at " << p.errorPos() << ": " << p.errorMsg() << '\n';

  // In a stream: a number, or an expression between two $
  std::istringstream is("1.5 $2*pi$");
  double a, b;
  p.getValue(is, a);
  p.getValue(is, b);
  std::cout << a << ' ' << b << '\n';
  return 0;
}
