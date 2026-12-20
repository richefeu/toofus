#include "Tempo.hpp"
#include <iostream>

int main() {
  double velocity = 0.0, copy = 0.0;

  Tempo<double> tempo;
  tempo.plug(&velocity);
  tempo.plug(&copy);                      // as many variables as needed
  tempo.set("Ramp", 1.0, 3.0, 0.0, 10.0); // from 0 to 10 between t = 1 and t = 3
  for (double t : {0.0, 2.0, 4.0}) {
    tempo.update(t);
    std::cout << "t = " << t << ", velocity = " << velocity << ", copy = " << copy << '\n';
  }

  tempo.set("Range", 1.0, 3.0, 5.0, 0.0); // 5 between t = 1 and t = 3, 0 elsewhere
  tempo.update(2.0);
  std::cout << "in the range: " << velocity << '\n';
  return 0;
}
