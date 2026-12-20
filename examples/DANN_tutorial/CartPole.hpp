// A pole that rotates freely on a cart. The cart can only be pushed to the left or to the right.
// This file contains the physics only: the neural network is in 2_cartpole.cpp

#ifndef CARTPOLE_HPP
#define CARTPOLE_HPP

#include <cmath>

struct CartPole {
  // State
  double x{0.0};        // position of the cart (m)
  double v{0.0};        // its velocity (m/s)
  double theta{M_PI};   // angle of the pole (rad): 0 = upright, pi = hanging
  double omega{0.0};    // its angular velocity (rad/s)

  // Parameters
  double cartMass{1.0};   // kg
  double poleMass{0.2};   // kg
  double poleLength{1.0}; // m
  double friction{0.05};  // of the hinge (1/s)

  static constexpr double railHalfLength = 2.4;  // m
  static constexpr double dt             = 0.04; // time between two decisions (s)

  // Move during dt with a constant force (N). Returns false if the cart leaves the rail
  bool move(double force) {
    const int nbSubSteps = 4;
    const double h       = dt / nbSubSteps;
    const double g       = 9.81;
    const double M       = cartMass + poleMass;
    const double ml      = poleMass * 0.5 * poleLength; // the center of mass is at the middle
    for (int k = 0; k < nbSubSteps; k++) {
      double c     = cos(theta), s = sin(theta);
      double a0    = (force + ml * omega * omega * s) / M;
      double alpha = (g * s - c * a0) / (0.5 * poleLength * (4.0 / 3.0 - poleMass * c * c / M)) - friction * omega;
      double a     = a0 - ml * alpha * c / M;
      v += h * a;
      x += h * v;
      omega += h * alpha;
      theta += h * omega;
    }
    return fabs(x) < railHalfLength;
  }
};

#endif /* end of include guard: CARTPOLE_HPP */
