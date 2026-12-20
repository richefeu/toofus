#include "toofus-gate/nlohmann/json.hpp"
#include <fstream>
#include <iostream>

using json = nlohmann::json;

int main() {
  json j;
  j["title"]    = "test";
  j["material"] = {{"kn", 1e6}, {"mu", 0.5}};
  j["radii"]    = {0.1, 0.2, 0.3};
  std::ofstream("data.json") << j.dump(2); // 2 spaces for the indentation

  std::ifstream file("data.json");
  json k = json::parse(file); // throws json::parse_error
  double mu                 = k["material"]["mu"];
  std::vector<double> radii = k["radii"];
  int n                     = k.value("steps", 100); // with a default value
  std::cout << mu << ' ' << radii.size() << ' ' << n << '\n';
  for (auto &[key, value] : k.items()) std::cout << key << ": " << value << '\n';
  return 0;
}
