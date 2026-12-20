// A small DEM simulation (Discrete Element Method): some pebbles in a hexagonal drum that rotates.
// The way to find the normal of a contact is given by the user: this is where the neural network will work.

#ifndef DRUM_HPP
#define DRUM_HPP

#include "Pebble.hpp"

#include <functional>
#include <random>
#include <vector>

struct Grain {
  vec2r pos, vel, force;
  double angle{0.0}, spin{0.0}, torque{0.0};
};

struct Contact {
  int i, j; // j = -1 for a wall
  vec2r pos;
  double fn;
};

class Drum {
public:
  std::vector<Grain> grains;
  std::vector<Contact> contacts;
  double time{0.0};
  long nbPairs{0}; // number of times that a normal has been asked

  static constexpr double inradius = 15.0; // the mean radius of a pebble is 1
  static constexpr double speed    = 0.4;  // rotation of the drum (rad/s)
  static constexpr double dt       = 1e-3;

  // Gives the direction of the normal of a pair, as seen from the first pebble
  std::function<double(const Pair &)> findNormal;

  Drum(size_t nb, std::function<double(const Pair &)> solver) : findNormal(solver) {
    std::mt19937 gen(1);
    std::uniform_real_distribution<double> anyAngle(0.0, 2.0 * M_PI);
    const double step = 2.0 * Pebble::farthest + 0.02;
    for (double y = -inradius; y < inradius; y += step)
      for (double x = -inradius; x < inradius; x += step) {
        if (grains.size() == nb || x * x + y * y > pow(inradius - Pebble::farthest, 2)) continue;
        Grain g;
        g.pos   = vec2r(x, y);
        g.angle = anyAngle(gen);
        grains.push_back(g);
      }
  }

  void oneStep() {
    contacts.clear();
    for (Grain &g : grains) {
      g.force  = vec2r(0.0, -mass * gravity);
      g.torque = 0.0;
    }

    const double far2 = 4.0 * Pebble::farthest * Pebble::farthest;
    for (size_t i = 0; i < grains.size(); i++)
      for (size_t j = i + 1; j < grains.size(); j++) {
        const vec2r branch = grains[j].pos - grains[i].pos;
        if (branch * branch > far2) continue;

        // Everything is expressed in the frame of the pebble i
        Pair p;
        p.d     = rotated(branch, -grains[i].angle);
        p.theta = grains[j].angle - grains[i].angle;

        const double a = findNormal(p); // <---- HERE
        nbPairs++;

        const double gap = p.gap(a); // once the normal is known, everything else is known
        if (gap >= 0.0) continue;
        const vec2r middle = 0.5 * (p.pointOnFirst(a) + p.pointOnSecond(a));
        touch((int)i, (int)j, grains[i].pos + rotated(middle, grains[i].angle), direction(a + grains[i].angle), gap);
      }

    // The walls are planes: the support function directly gives the answer
    for (size_t i = 0; i < grains.size(); i++)
      for (int k = 0; k < 6; k++) {
        const double w   = speed * time + k * M_PI / 3.0;
        const double gap = inradius - grains[i].pos * direction(w) - Pebble::h(w - grains[i].angle);
        if (gap >= 0.0) continue;
        touch((int)i, -1, grains[i].pos + rotated(Pebble::point(w - grains[i].angle), grains[i].angle), direction(w), gap);
      }

    for (Grain &g : grains) {
      g.vel += (dt / mass) * g.force;
      g.pos += dt * g.vel;
      g.spin += (dt / inertia) * g.torque;
      g.angle += dt * g.spin;
    }
    time += dt;
  }

  double kineticEnergy() const {
    double e = 0.0;
    for (const Grain &g : grains) e += 0.5 * mass * (g.vel * g.vel) + 0.5 * inertia * g.spin * g.spin;
    return e;
  }

  vec2r center() const {
    vec2r c;
    for (const Grain &g : grains) c += (1.0 / grains.size()) * g.pos;
    return c;
  }

private:
  const double gravity   = 10.0;
  const double mass      = 2.84; // area of the pebble, with a density 1
  const double inertia   = 1.45;
  const double stiffness = 5e4;
  const double damping   = 150.0;
  const double friction  = 0.5;

  static vec2r velocityAt(const Grain &g, const vec2r &p) {
    return g.vel + g.spin * vec2r(-(p.y - g.pos.y), p.x - g.pos.x);
  }

  // Forces due to a contact. 'n' goes from i to j
  void touch(int i, int j, const vec2r &p, const vec2r &n, double gap) {
    const vec2r t(-n.y, n.x);
    const vec2r vj = (j >= 0) ? velocityAt(grains[j], p) : speed * vec2r(-p.y, p.x);
    const vec2r v  = vj - velocityAt(grains[i], p);

    const double fn = std::max(0.0, -stiffness * gap - damping * (v * n));
    const double ft = std::max(-friction * fn, std::min(friction * fn, -damping * (v * t)));
    const vec2r f   = fn * n + ft * t; // on j
    grains[i].force -= f;
    grains[i].torque -= cross(p - grains[i].pos, f);
    if (j >= 0) {
      grains[j].force += f;
      grains[j].torque += cross(p - grains[j].pos, f);
    }
    contacts.push_back({i, j, p, fn});
  }
};

#endif /* end of include guard: DRUM_HPP */
