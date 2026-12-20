#include "DataTable.hpp"
#include "Properties.hpp"
#include <iostream>

int main() {
  // One value for each group
  Properties prop;
  size_t idRho = prop.add("density");
  prop.set("density", 0, 2700.0);
  prop.set("density", 1, 1000.0);

  // One value for each pair of groups (symmetric)
  DataTable table;
  size_t idMu = table.add("mu");
  table.set("mu", 0, 0, 0.5);
  table.set("mu", 0, 1, 0.2);

  // In the loops, use the identifiers rather than the names
  std::cout << "density of the group 1: " << prop.get(idRho, 1) << '\n';
  std::cout << "mu(1, 0) = " << table.get(idMu, 1, 0) << '\n';
  std::cout << "is mu(1, 1) defined? " << (table.isDefined(idMu, 1, 1) ? "yes" : "no") << '\n';
  return 0;
}
