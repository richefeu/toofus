#include "toofus-gate/termcolor/termcolor.hpp"

int main() {
  std::cout << termcolor::red << termcolor::bold << "error" << termcolor::reset << '\n';
  std::cout << termcolor::on_blue << "blue background" << termcolor::reset << '\n';
  std::cout << termcolor::color<208> << "one of the 256 colors" << termcolor::reset << '\n';
  // The codes are not written when the output is redirected to a file, unless
  std::cout << termcolor::colorize << termcolor::green << "forced" << termcolor::reset << '\n';
  return 0;
}
