#include "toofus-gate/toml++/toml.hpp"
#include <iostream>

int main() {
  toml::table cfg = toml::parse(R"(
    title = "test"          # a comment
    [material]
    kn    = 1e6
    radii = [0.1, 0.2]
  )"); // toml::parse_file("config.toml") for a file; both throw toml::parse_error

  std::string title = cfg["title"].value_or("untitled");
  double kn         = cfg["material"]["kn"].value_or(0.0);
  double mu         = cfg["material"]["mu"].value_or(0.5); // missing
  std::cout << title << ' ' << kn << ' ' << mu << '\n';

  if (toml::array *radii = cfg["material"]["radii"].as_array())
    for (auto &r : *radii) std::cout << r.value_or(0.0) << '\n';

  cfg.insert_or_assign("steps", 100);
  std::cout << cfg << '\n';
  return 0;
}
