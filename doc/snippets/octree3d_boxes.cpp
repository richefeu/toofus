#include "proximitySearch/OBB_3D_octree.hpp" // includes AABB_3D_octree.hpp
#include <iostream>

int main() {
  // Aligned boxes
  AABB_3D_octree boxes(AABB(vec3r(0, 0, 0), vec3r(10, 10, 10)));
  for (int i = 0; i < 10; i++) boxes.insert(AABB(vec3r(i, i, i), vec3r(i + 1.2, i + 1.2, i + 1.2)));
  std::cout << "neighbors of 3:";
  for (size_t id : boxes.queryIDs(3)) std::cout << ' ' << id;
  boxes.update(5, AABB(vec3r(3, 3, 3), vec3r(4, 4, 4))); // the box 5 has moved
  std::cout << "\nafter the move:";
  for (size_t id : boxes.queryIDs(3)) std::cout << ' ' << id;
  std::cout << '\n';

  // Oriented boxes
  OBB domain;
  domain.center.set(5, 5, 5);
  domain.extent.set(5, 5, 5);
  OBB_3D_octree tree(domain);
  OBB box;
  box.extent.set(0.6, 0.1, 0.1);
  for (int i = 0; i < 10; i++) {
    box.center.set(0.5 + i, 5, 5);
    tree.insert(box);
  }
  std::cout << "pairs:";
  for (size_t i = 0; i < tree.size(); i++)
    for (size_t j : tree.queryIDsFrom(i)) std::cout << ' ' << i << '-' << j;
  std::cout << '\n';
  return 0;
}
