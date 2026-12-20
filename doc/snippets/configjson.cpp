#include "config_json.hpp"
#include <iostream>

int main() {
  std::ofstream("config.json") << "{ \"title\": \"test\", \"steps\": 100,\n"
                                  "  \"material\": { \"kn\": 1e6, \"mu\": 0.5 } }";

  ConfigJson cfg("config.json");
  int steps   = cfg.get<jsonNumber>("steps");
  double mu   = cfg.get_in<jsonNumber>("material", "mu");
  double none = cfg.get<jsonNumber>("missing", 3.5); // the default value
  std::cout << std::get<std::string>(cfg["title"]) << ' ' << steps << ' ' << mu << ' ' << none << '\n';

  cfg["material"]["kt"] = jsonNumber(8e5);
  cfg.save("config2.json");
  return 0;
}
