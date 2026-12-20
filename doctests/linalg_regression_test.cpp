#include "AABB.hpp"
#include "OBB.hpp"
#include "doctest.h"
#include "mat4.hpp"

#include <map>
#include <random>
#include <type_traits>

TEST_CASE("quat::set_rot_matrix gives back the rotation") {
  std::mt19937 gen(1);
  std::normal_distribution<double> N(0.0, 1.0);
  int used[5] = {0, 0, 0, 0, 0};
  for (int i = 0; i < 2000; i++) {
    quat q(N(gen), N(gen), N(gen), N(gen)), r;
    q.normalize();
    double m[9];
    q.get_rot_matrix(m);
    used[r.set_rot_matrix(m)]++;
    vec3r a(1.0, -2.0, 0.5);
    REQUIRE(norm(q * a - r * a) < 1e-9);
  }
  for (int b = 1; b <= 4; b++) CHECK(used[b] > 0); // all the cases have been tested
}

TEST_CASE("mat9::sym_eigen, whatever the order of magnitude") {
  std::mt19937 gen(2);
  std::uniform_real_distribution<double> U(-1.0, 1.0);
  for (double scale : {1.0, 1e-16, 1e-9, 1e9}) {
    CAPTURE(scale);
    for (int i = 0; i < 300; i++) {
      double a = U(gen), b = U(gen), c = U(gen), d = U(gen), e = U(gen), f = U(gen);
      mat9r M(a, b, c, b, d, e, c, e, f), V;
      M *= scale;
      vec3r D;
      REQUIRE(M.sym_eigen(V, D) >= 0);
      mat9r R = V * mat9r(D.x, 0, 0, 0, D.y, 0, 0, 0, D.z) * V.transposed() - M;
      REQUIRE(R.normSup() < 1e-13 * scale);
      REQUIRE((V * V.transposed() - mat9r::unit()).normSup() < 1e-13);
    }
  }
}

TEST_CASE("mat4::sym_eigen and svd") {
  std::mt19937 gen(3);
  std::uniform_real_distribution<double> U(-1.0, 1.0);
  for (double scale : {1.0, 1e-16, 1e9}) {
    CAPTURE(scale);
    for (int i = 0; i < 300; i++) {
      double a = scale * U(gen), b = scale * U(gen), c = scale * U(gen);
      mat4r M(a, b, b, c), V, D;
      M.sym_eigen(V, D);
      mat4r R = V * D * V.transposed() - M;
      REQUIRE(std::fabs(R.xx) + std::fabs(R.xy) + std::fabs(R.yx) + std::fabs(R.yy) < 1e-13 * scale);
    }
  }
}

TEST_CASE("vec3::integers, null vector, and order") {
  CHECK(vec3i(4, 6, 8) / 2 == vec3i(2, 3, 4)); // was (0, 0, 0)
  vec3i v(9, 6, 3);
  v /= 3;
  CHECK(v == vec3i(3, 2, 1));
  vec3r z;
  CHECK(z.normalizeQuotientAlgo() == 0.0);
  CHECK(z == vec3r(0, 0, 0));

  CHECK(vec3r(1, 2, 3) < vec3r(1, 2, 4));
  CHECK_FALSE(vec3r(1, 2, 3) < vec3r(1, 2, 3));
  std::map<vec3<float>, int, std::less<vec3<float>>> m; // used in the stl converters
  m[vec3<float>(1, 2, 3)] = 5;
  CHECK(m.find(vec3<float>(1, 2, 3)) != m.end());
  CHECK(m.find(vec3<float>(1, 3, 2)) == m.end());
}

TEST_CASE("quat::angle with a round-off error") {
  quat q(0.0, 0.0, 0.0, 1.0000000000000002);
  CHECK(q.get_angle() == 0.0); // was NaN
}

TEST_CASE("Small types can be copied as raw memory") {
  CHECK(std::is_trivially_copyable<vec2r>::value);
  CHECK(std::is_trivially_copyable<vec3r>::value);
  CHECK(std::is_trivially_copyable<mat4r>::value);
  CHECK(std::is_trivially_copyable<mat9r>::value);
  CHECK(std::is_trivially_copyable<quat>::value);
  CHECK(std::is_trivially_copyable<AABB>::value);
  CHECK(std::is_trivially_copyable<OBB>::value);
}

TEST_CASE("AABB::radius and empty cloud") {
  CHECK(AABB(vec3r(0, 0, 0), vec3r(1, 1, 1)).getRadius() == doctest::Approx(0.5 * std::sqrt(3.0)));
  std::vector<vec3r> none;
  AABB a(none);
  CHECK(a.min == a.max);
}
