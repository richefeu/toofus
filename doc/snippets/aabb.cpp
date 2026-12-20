#include "AABB.hpp"
#include "AABB_2D.hpp"
#include <iostream>

int main() {
  std::vector<vec3r> cloud = {{0.0, 0.0, 0.0}, {1.0, 2.0, 0.5}, {0.5, -1.0, 3.0}};
  AABB box(cloud);
  std::cout << "min = " << box.min << ", max = " << box.max << '\n';
  std::cout << "center = " << box.getCenter() << ", volume = " << box.volume() << '\n';

  AABB other(vec3r(1.2, 0.0, 0.0), vec3r(2.0, 1.0, 1.0));
  std::cout << std::boolalpha << "intersect: " << box.intersect(other) << '\n';
  box.enlarge(0.25); // a margin on every side
  std::cout << "intersect with a margin: " << box.intersect(other) << '\n';

  AABB_2D flat(0.0, 4.0, 0.0, 3.0); // xmin, xmax, ymin, ymax
  std::cout << "circumscribed radius in 2D: " << flat.getRadius() << '\n';
  return 0;
}
