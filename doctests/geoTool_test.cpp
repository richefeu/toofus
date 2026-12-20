#include "doctest.h"
#include "geoTool.hpp"
#include "quat.hpp"

TEST_CASE("geoTool") {
  vec3r v1(0.0, 0.0, 0.0);
  vec3r v2(1.0, 0.0, 0.0);
  vec3r v3(0.0, 1.0, 0.0);
  vec3r v4(0.0, 0.0, 1.0);
  REQUIRE(geoTool::volumeTetrahedron(v1, v2, v3, v4) == doctest::Approx(0.166666).epsilon(0.0001));

  mat9r I(0.2, -0.05, -0.05, -0.05, 0.2, -0.05, -0.05, -0.05, 0.2);
  REQUIRE(geoTool::inertiaDivMassTetrahedron(v1, v2, v3, v4) == I);
}

// I(R v) = R I(v) R^T is true only if the products of inertia have the right sign
TEST_CASE("geoTool::the inertia matrix follows the rotation of the tetrahedron") {
  vec3r v[4] = {vec3r(0.1, 0.2, -0.3), vec3r(1.0, 0.3, 0.2), vec3r(-0.4, 1.2, 0.5), vec3r(0.3, -0.1, 1.5)};
  quat q;
  vec3r axis(1.0, 2.0, -0.5);
  axis.normalize();
  q.set_axis_angle(axis, 0.8);
  // the columns of R are the rotated axes
  vec3r a = q * vec3r(1, 0, 0), b = q * vec3r(0, 1, 0), c = q * vec3r(0, 0, 1);
  mat9r R(a.x, b.x, c.x, a.y, b.y, c.y, a.z, b.z, c.z);
  mat9r I  = geoTool::inertiaDivMassTetrahedron(v[0], v[1], v[2], v[3]);
  mat9r Ir = geoTool::inertiaDivMassTetrahedron(q * v[0], q * v[1], q * v[2], q * v[3]);
  CHECK((Ir - R * I * R.transposed()).normSup() < 1e-12);
}
