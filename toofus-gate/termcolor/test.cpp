#include <iostream>
#include "termcolor.hpp"

int main(int /*argc*/, char ** /*argv*/) {
  std::cout << termcolor::red << "Hello, ";                // 16 colors
  std::cout << termcolor::color<100> << "Colorful ";       // 256 colors
  std::cout << termcolor::color<211, 54, 130> << "World!"; // true colors
  std::cout << std::endl;
  
  
  std::cout << termcolor::color<1> << "*";
  std::cout << termcolor::color<10> << "*";
  std::cout << termcolor::color<20> << "*";
  std::cout << termcolor::color<30> << "*";
  std::cout << termcolor::color<40> << "*";
  std::cout << termcolor::color<50> << "*";
  std::cout << termcolor::color<60> << "*";
  std::cout << termcolor::color<70> << "*";
  std::cout << termcolor::color<80> << "*";
  std::cout << termcolor::color<90> << "*";
  
  std::cout << std::endl;
  
  return 0;
}
