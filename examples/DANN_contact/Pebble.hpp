// A smooth convex shape (2D) defined by its support function, and the search of the contact between two of them.
//
// The support function h(a) is the distance from the center to the tangent line whose outward normal is
// n = (cos a, sin a). It is all we need: the point of the boundary that has this normal is
//       p(a) = h(a) n + h'(a) t          with t = (-sin a, cos a)

#ifndef PEBBLE_HPP
#define PEBBLE_HPP

#include "vec2.hpp"

#include <cmath>

inline vec2r direction(double a) {
  return vec2r(cos(a), sin(a));
}

inline vec2r rotated(const vec2r &v, double angle) {
  const double c = cos(angle), s = sin(angle);
  return vec2r(c * v.x - s * v.y, s * v.x + c * v.y);
}

struct Pebble {
  // h(a) = 1 + e2 cos(2a) + e3 cos(3a) + e1 cos(a). It is convex because the radius of curvature h + h" is positive
  static constexpr double e2 = 0.25;                             // elongated
  static constexpr double e3 = 0.02;                             // like an egg
  static constexpr double e1 = 0.0142;                           // so that the origin is the center of mass
  static constexpr double farthest = 1.0 + e2 + e3 + e1;         // the biggest distance to the center
  static constexpr double nearest  = 1.0 - e2;                   // about the smallest one

  static double h(double a) { return 1.0 + e1 * cos(a) + e2 * cos(2.0 * a) + e3 * cos(3.0 * a); }
  static double dh(double a) { return -e1 * sin(a) - 2.0 * e2 * sin(2.0 * a) - 3.0 * e3 * sin(3.0 * a); }
  static double d2h(double a) { return -e1 * cos(a) - 4.0 * e2 * cos(2.0 * a) - 9.0 * e3 * cos(3.0 * a); }

  static vec2r point(double a) { return h(a) * direction(a) + dh(a) * vec2r(-sin(a), cos(a)); }
};

// Two pebbles, seen from the first one: the second one is at 'd' and turned by 'theta'.
// For any direction 'a', the two tangent lines perpendicular to n are separated by
//       s(a) = d.n - h(a) - h(a + pi - theta)
// The common normal is the direction that gives the MAXIMUM of s, and this maximum is the gap (< 0: they overlap).
struct Pair {
  vec2r d;
  double theta;

  double gap(double a) const { return d * direction(a) - Pebble::h(a) - Pebble::h(a + M_PI - theta); }
  vec2r pointOnFirst(double a) const { return Pebble::point(a); }
  vec2r pointOnSecond(double a) const { return d + rotated(Pebble::point(a + M_PI - theta), theta); }

  // One iteration of the Newton method to find the maximum
  double newton(double a) const {
    const double s1 = d * vec2r(-sin(a), cos(a)) - Pebble::dh(a) - Pebble::dh(a + M_PI - theta);
    const double s2 = -(d * direction(a)) - Pebble::d2h(a) - Pebble::d2h(a + M_PI - theta);
    return (s2 != 0.0) ? a - s1 / s2 : a;
  }

  // The reference: try all the directions, then refine. Always right, but slow
  double exactNormal() const {
    const int nb = 90;
    double best  = 0.0, smax = -1e20;
    for (int i = 0; i < nb; i++) {
      double a = 2.0 * M_PI * i / nb, s = gap(a);
      if (s > smax) {
        smax = s;
        best = a;
      }
    }
    for (int i = 0; i < 5; i++) best = newton(best);
    return best;
  }
};

#endif /* end of include guard: PEBBLE_HPP */
