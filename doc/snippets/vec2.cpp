#include "vec2.hpp"
#include <iostream>
#include <map>

int main() {
  vec2r a(3.0, 0.0), b(0.0, 4.0);

  vec2r c = a + b;
  std::cout << "c          = " << c << ", length = " << norm(c) << '\n';
  std::cout << "a.b        = " << a * b << '\n';      // dot product
  std::cout << "a x b      = " << cross(a, b) << '\n'; // a scalar in 2D
  std::cout << "angle(a,b) = " << angleBetweenVectors(a, b) << " rad\n";

  double len = c.normalize(); // in place, returns the former length
  std::cout << "unit c     = " << c << " (was " << len << " long)\n";
  std::cout << "left turn  = " << a.quarterLeftTurned() << '\n';

  std::map<vec2i, std::string> grid; // vec2 can be a key
  grid[vec2i(0, 0)] = "origin";
  std::cout << "grid(0,0)  = " << grid[vec2i(0, 0)] << '\n';
  return 0;
}
