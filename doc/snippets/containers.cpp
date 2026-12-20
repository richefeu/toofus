#include "fastSort3.hpp"
#include "grid2.hpp"
#include "slicedRange.hpp"
#include <iostream>

int main() {
  grid2r g(3, 4); // 3 rows, 4 columns, filled with 0
  g(1, 2) = 5.0;
  std::cout << g.nrows << " x " << g.ncols << ", g(1,2) = " << g(1, 2) << '\n';

  slicedRange<double> range(0.0, 10.0, 5); // 5 slices
  std::cout << "slice of 4.2: " << range.getID(4.2) << ", width " << range.getStep() << '\n';
  std::cout << "negative if outside: " << range.getID(-1.0) << " and " << range.getID(12.0) << '\n';

  double a = 3.0, b = 1.0, c = 2.0;
  fastSort3(a, b, c);
  std::cout << a << ' ' << b << ' ' << c << '\n';
  return 0;
}
