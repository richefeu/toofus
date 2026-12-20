#include "stlmesh.hpp"
#include "subdivide_icosahedron_sphere.hpp"
#include <iostream>

int main() {
  std::vector<vec3r> points;
  std::vector<std::vector<int>> faces;
  double edge = subdivide_icosahedron_sphere(points, 1.0, 2, &faces);
  std::cout << faces.size() << " faces, edge length about " << edge << '\n';

  STLmesh mesh;
  for (auto &p : points) mesh.points.push_back(STLmesh::point(p.x, p.y, p.z));
  for (auto &f : faces) mesh.triangles.push_back(STLmesh::triangle(f[0], f[1], f[2]));
  mesh.resetNormals();
  mesh.save("sphere.stl");

  STLmesh copy;
  copy.read("sphere.stl");
  std::cout << "read back: " << copy.points.size() << " points, " << copy.triangles.size() << " triangles, "
            << copy.edges.size() << " edges\n";
  return 0;
}
