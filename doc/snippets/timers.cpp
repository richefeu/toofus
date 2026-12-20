#include "ExecChrono.hpp"
#include "PerfTimer.hpp"
#include <cmath>
#include <iostream>

int main() {
  PerfTimer timer;
  double s = 0.0;
  for (int i = 1; i < 20000000; i++) s += sin(i);
  double t1 = timer.getIntermediateElapsedTimeSeconds(); // and restarts from 0
  for (int i = 1; i < 1000; i++) s += sin(i);
  double t2 = timer.getElapsedTimeSeconds();
  std::cout << "first loop longer than the second one: " << (t1 > t2 ? "yes" : "no") << '\n';

  ExecChrono chrono("second part"); // starts now
  for (int i = 1; i < 1000; i++) s += sin(i);
  chrono.stop(); // prints the label and the duration
  return s > 1e9;
}
