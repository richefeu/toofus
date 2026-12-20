#include "PIDServoControl.hpp"
#include <iostream>

int main() {
  PIDServoControl pid(2.0, 1.0, 0.1); // Kp, Ki, Kd
  double T = 20.0, dt = 0.01;
  for (int i = 0; i < 2000; i++) {
    double power = pid.correction(50.0, T, dt, 0.0, 100.0); // between 0 and 100
    T += dt * (power - 0.5 * (T - 20.0));                   // heating, and losses
  }
  std::cout << "T = " << T << " (target: 50)\n";
  return 0;
}
