#include "consoleProgressBar.hpp"
#include "message.hpp"
#include <iostream>

int main() {
  std::cout << msg::bold() << msg::fg_blue() << "bold and blue" << msg::normal() << '\n';
  msg::info("a piece of information", std::cout); // std::cerr by default
  msg::alert("something to look at", std::cout);
  std::cout << msg::HumanReadableSeconds(4000.0) << '\n';

  double a = 1.0 / 3.0;
  __SHOW(a); // on std::cerr: a = 0.333333

  ConsoleProgressBar bar(200); // the number of steps
  bar.setTitle("computing ");
  bar.setWidth(30);
  for (size_t i = 0; i <= 200; i++) bar.update(i); // on std::cerr by default
  std::cerr << '\n';
  bar.update(200, std::cout);
  std::cout << '\n';
  return 0;
}
