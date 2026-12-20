#include "classMemberAccessor.hpp"
#include "common.hpp"
#include "factory.hpp"
#include "functionDispather.hpp"
#include "namedParameters.hpp"
#include <iomanip>
#include <iostream>
#include <memory>

struct Law {
  virtual ~Law() {}
  virtual double force(double dn) = 0;
};
struct Linear : Law {
  double force(double dn) { return 1000.0 * dn; }
};
struct Hertz : Law {
  double force(double dn) { return 1000.0 * dn * sqrt(dn); }
};

struct Particle {
  double radius;
  int group;
};

int main() {
  // Factory: create an object from its name
  REGISTRER_BASE_DERIVED(Law, Linear);
  REGISTRER_BASE_DERIVED(Law, Hertz);
  std::unique_ptr<Law> law(Factory<Law>::Instance()->Create("Hertz"));
  std::cout << "Hertz: " << law->force(0.01) << '\n';

  // Functions stored with a key
  FunctionDispatcher<std::string, double, double, double> mean; // key, return type, arguments
  mean.register_function("arithmetic", [](double a, double b) { return 0.5 * (a + b); });
  mean.register_function("harmonic", [](double a, double b) { return 2.0 * a * b / (a + b); });
  std::cout << "harmonic mean: " << mean.call("harmonic", 1.0, 3.0) << '\n';

  // Members of a class accessed from their name
  MemberAccessor<Particle>::registerMember("radius", &Particle::radius);
  Particle P{0.5, 1};
  MemberAccessor<Particle>::set<double>("radius", P, 0.7);
  std::cout << "radius: " << MemberAccessor<Particle>::get<double>("radius", P) << '\n';

  // Named parameters. Mind the types: 400 is an int, not a double
  WITH_NP(params).add("width", 400).add("title", std::string("my plot"));
  std::cout << params.get<int>("width").value_or(100) << ' ' << params.get<int>("height").value_or(300) << '\n';

  // Output settings shared by the whole application
  CommBox().set_precision(4);
  std::string sep = "semicolon";
  CommBox().sepFromKeyword(sep);
  std::cout << std::setprecision(CommBox().precision) << M_PI << CommBox().sep << M_PI * 10 << '\n';
  return 0;
}
