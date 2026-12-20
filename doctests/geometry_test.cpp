#include "AABB.hpp"
#include "Mth.hpp"
#include "OBB.hpp"
#include "OBB_2D.hpp"
#include "doctest.h"
#include "geoTool.hpp"
#include "quat.hpp"

#include <random>
#include <sstream>

static std::mt19937 gen(123);

static double rnd(double a, double b) {
  return std::uniform_real_distribution<double>(a, b)(gen);
}

static quat rndQuat() {
  quat q;
  do { q.set(rnd(-1, 1), rnd(-1, 1), rnd(-1, 1), rnd(-1, 1)); } while (q.s * q.s + q.v * q.v < 0.01);
  q.normalize();
  return q;
}

static vec3r rndVec() {
  return vec3r(rnd(-1, 1), rnd(-1, 1), rnd(-1, 1));
}

// same rotation (q and -q are the same)
static bool sameRotation(const quat &a, const quat &b) {
  return std::fabs(std::fabs(a.s * b.s + a.v * b.v) - 1.0) < 1e-10;
}

TEST_CASE("quat::time derivatives are the same as with finite differences") {
  for (int i = 0; i < 50; i++) {
    quat q0    = rndQuat();
    vec3r w    = rndVec();
    double n   = norm(w);
    auto exact = [&](double t) { // constant angular velocity
      quat r;
      r.set_axis_angle(w / n, n * t);
      return r * q0;
    };
    const double h = 1e-4;
    quat qp = exact(h), qm = exact(-h);
    quat d1 = q0.dot(w), d2 = q0.ddot(w, vec3r(0, 0, 0));
    REQUIRE(std::fabs(d1.s - (qp.s - qm.s) / (2 * h)) < 1e-6);
    REQUIRE(norm(d1.v - (qp.v - qm.v) / (2 * h)) < 1e-6);
    REQUIRE(std::fabs(d2.s - (qp.s + qm.s - 2 * q0.s) / (h * h)) < 1e-5); // the sign was wrong
    REQUIRE(norm(d2.v - (qp.v + qm.v - 2.0 * q0.v) / (h * h)) < 1e-5);

    // with an angular acceleration: q'' = (dw q + w q') / 2
    vec3r dw = rndVec();
    quat a = quat(dw, 0.0) * q0, b = quat(w, 0.0) * d1;
    quat d2bis = q0.ddot(w, dw);
    REQUIRE(std::fabs(d2bis.s - 0.5 * (a.s + b.s)) < 1e-12);
    REQUIRE(norm(d2bis.v - 0.5 * (a.v + b.v)) < 1e-12);
  }
}

TEST_CASE("quat::set_from_to and decompositions") {
  for (int i = 0; i < 200; i++) {
    vec3r a = rndVec(), b = rndVec();
    a.normalize();
    b.normalize();
    quat q;
    q.set_from_to(a, b);
    REQUIRE(norm(q * a - b) < 1e-10);
    q.set_from_to(a, -a); // opposite
    REQUIRE(norm(q * a + a) < 1e-6);

    quat Q = rndQuat(), twist, swing;
    Q.TwistSwingDecomp(a, twist, swing);
    REQUIRE(sameRotation(twist * swing, Q));
    REQUIRE(norm(swing * a - Q * a) < 1e-10);
    Q.SwingTwistDecomp(a, swing, twist);
    REQUIRE(sameRotation(swing * twist, Q));
    REQUIRE(norm(twist * a - a) < 1e-10); // the twist is around a
  }
}

TEST_CASE("quat::Pitch, Yaw and Roll") {
  quat q;
  q.set_axis_angle(vec3r(1, 0, 0), 0.3);
  CHECK(q.get_Pitch() == doctest::Approx(0.3));
  CHECK(q.get_Yaw() == doctest::Approx(0.0));
  q.set_axis_angle(vec3r(0, 1, 0), 0.3);
  CHECK(q.get_Yaw() == doctest::Approx(0.3));
  q.set_axis_angle(vec3r(0, 0, 1), -0.3);
  CHECK(q.get_Roll() == doctest::Approx(-0.3));
}

TEST_CASE("quat::randomize gives unit quaternions") {
  quat q;
  for (int i = 0; i < 200; i++) {
    q.randomize();
    REQUIRE(q.s * q.s + q.v * q.v == doctest::Approx(1.0));
    q.unif_randomize();
    REQUIRE(q.s * q.s + q.v * q.v == doctest::Approx(1.0));
  }
  q.randomizeSeed();
  CHECK(q.s * q.s + q.v * q.v == doctest::Approx(1.0));
}

TEST_CASE("quat::matrices, operators and streams") {
  for (int i = 0; i < 50; i++) {
    quat q = rndQuat();
    mat9r M;
    q.get_rot_matrix(M);
    vec3r u = rndVec();
    REQUIRE(norm(M * u - q * u) < 1e-12);
    REQUIRE(norm(q.rotate(u) - q * u) < 1e-12);
    mat9r D(u.x, 0, 0, 0, u.y, 0, 0, 0, u.z);
    REQUIRE((q.rotate_diag_mat(u) - M.transposed() * D * M).normSup() < 1e-12);

    double gl[16]; // column-major
    quat2GLMatrix(q, gl);
    REQUIRE(gl[1] == doctest::Approx(M.yx));
    REQUIRE(gl[4] == doctest::Approx(M.xy));
    REQUIRE(gl[10] == doctest::Approx(M.zz));
    REQUIRE(gl[15] == 1.0);
  }

  quat a(1, 2, 3, 4), b(1, 1, 1, 1);
  a += b;
  CHECK(a == quat(2, 3, 4, 5));
  a -= b;
  a *= 2.0;
  CHECK(a == quat(2, 4, 6, 8));
  a /= 2.0;
  CHECK(a == quat(1, 2, 3, 4));
  CHECK(a != b);
  std::stringstream ss;
  ss << a;
  ss >> b;
  CHECK(a == b);
  quat null(0, 0, 0, 0);
  CHECK(null.normalize() == 0.0);
  CHECK(null == quat::identity());
}

TEST_CASE("AABB::all the operations") {
  AABB a(vec3r(1, 0, 3), vec3r(0, 2, 0)); // the corners can be given in any order
  CHECK(a.min == vec3r(0, 0, 0));
  CHECK(a.max == vec3r(1, 2, 3));
  CHECK(a.volume() == 6.0);
  CHECK(a.getCenter() == vec3r(0.5, 1.0, 1.5));
  a.translate(vec3r(1, 1, 1));
  CHECK(a.min == vec3r(1, 1, 1));
  a.enlarge(1.0);
  CHECK(a.min == vec3r(0, 0, 0));
  CHECK(a.max == vec3r(3, 4, 5));
  a.enlarge(vec3r(0, 1, 2));
  CHECK(a.max == vec3r(3, 5, 7));
  a.set_single(vec3r(1, 1, 1));
  a.add(vec3r(2, 0, 1));
  CHECK(a.min == vec3r(1, 0, 1));
  CHECK(a.max == vec3r(2, 1, 1));
  AABB b = a;
  a.merge(AABB(vec3r(5, 5, 5)));
  b.enlarge(AABB(vec3r(5, 5, 5)));
  CHECK(a.max == vec3r(5, 5, 5));
  CHECK(b.max == a.max);

  AABB c(vec3r(0, 0, 0), vec3r(1, 1, 1)), d(vec3r(0.5, 0.5, 2.0), vec3r(2, 2, 3));
  CHECK(c.intersectX(d));
  CHECK(c.intersectY(d));
  CHECK_FALSE(c.intersectZ(d));
  CHECK_FALSE(c.intersect(d));
  CHECK(c.intersect(AABB(vec3r(1, 1, 1), vec3r(2, 2, 2)))); // a common corner
  CHECK(c.intersect(vec3r(0.5, 0.5, 1.0)));
  CHECK_FALSE(c.intersect(vec3r(0.5, 0.5, 1.1)));
}

TEST_CASE("OBB::getQuaternion, points and streams") {
  for (int i = 0; i < 500; i++) {
    quat q = rndQuat();
    OBB o;
    o.extent.set(1, 2, 3);
    o.rotate(q);
    REQUIRE(sameRotation(o.getQuaternion(), q));
    o.translate(vec3r(1, 1, 1));
    vec3r local(rnd(-2, 2), rnd(-3, 3), rnd(-4, 4));
    bool inside = std::fabs(local.x) <= 1 && std::fabs(local.y) <= 2 && std::fabs(local.z) <= 3;
    REQUIRE(o.intersect(o.center + q * local) == inside);
  }
  OBB a, b;
  a.center.set(1, 2, 3);
  a.extent.set(4, 5, 6);
  a.enlarge(1.0);
  std::stringstream ss;
  ss << a;
  ss >> b;
  CHECK(b.center == a.center);
  CHECK(b.extent == vec3r(5, 6, 7));
}

TEST_CASE("OBB::intersect") {
  size_t nbTrue = 0, nbFalse = 0;
  for (int i = 0; i < 400; i++) {
    OBB a, b;
    a.extent.set(rnd(0.2, 1), rnd(0.2, 1), rnd(0.2, 1));
    b.extent.set(rnd(0.2, 1), rnd(0.2, 1), rnd(0.2, 1));
    a.rotate(rndQuat());
    b.rotate(rndQuat());
    b.center = 2.0 * rndVec();
    bool res = a.intersect(b);
    REQUIRE(res == b.intersect(a));
    (res ? nbTrue : nbFalse)++;

    bool common = false; // a point of b inside a
    for (int n = 0; n < 11 * 11 * 11 && !common; n++) {
      double x = -1.0 + 0.2 * (n % 11), y = -1.0 + 0.2 * ((n / 11) % 11), z = -1.0 + 0.2 * (n / 121);
      common = a.intersect(b.center + x * b.extent.x * b.e[0] + y * b.extent.y * b.e[1] + z * b.extent.z * b.e[2]);
    }
    if (common) REQUIRE(res);
    if (norm(b.center) > norm(a.extent) + norm(b.extent)) REQUIRE_FALSE(res);
  }
  CHECK(nbTrue > 50);
  CHECK(nbFalse > 50);
}

TEST_CASE("OBB_2D::intersects") {
  for (int i = 0; i < 2000; i++) {
    OBB_2D a(0, 0, rnd(0.2, 1), rnd(0.2, 1), rnd(0, 6)), b(rnd(-1, 1), rnd(-1, 1), rnd(0.2, 1), rnd(0.2, 1), rnd(0, 6));
    bool res = a.intersects(b);
    REQUIRE(res == b.intersects(a));
    bool common = false;
    double c = std::cos(b.rotation), s = std::sin(b.rotation);
    for (int n = 0; n < 21 * 21 && !common; n++) {
      double x = (-0.5 + 0.05 * (n % 21)) * b.width, y = (-0.5 + 0.05 * (n / 21)) * b.height;
      common = a.contains(vec2r(b.position.x + c * x - s * y, b.position.y + s * x + c * y));
    }
    if (common) REQUIRE(res);
  }
  // aligned boxes, close to the limit
  CHECK(OBB_2D(0, 0, 1, 1, 0).intersects(OBB_2D(0.999, 0.999, 1, 1, 0)));
  CHECK_FALSE(OBB_2D(0, 0, 1, 1, 0).intersects(OBB_2D(1.001, 0, 1, 1, 0)));
}

TEST_CASE("geoTool::intersections") {
  vec3r min(0, 0, 0), max(1, 1, 1);
  CHECK(geoTool::isIntersectedSegmentAABB(vec3r(-1, 0.5, 0.5), vec3r(2, 0.5, 0.5), min, max));
  CHECK(geoTool::isIntersectedSegmentAABB(vec3r(0.2, 0.2, 0.2), vec3r(0.3, 0.3, 0.3), min, max));
  CHECK_FALSE(geoTool::isIntersectedSegmentAABB(vec3r(-1, 0.5, 0.5), vec3r(-0.1, 0.5, 0.5), min, max));
  CHECK_FALSE(geoTool::isIntersectedSegmentAABB(vec3r(-1, 0.5, 0.5), vec3r(0.5, 2.5, 0.5), min, max));

  vec3r A(0, 0, 0), B(1, 0, 0), C(0, 1, 0);
  CHECK(geoTool::intersectTriangle(vec3r(0.2, 0.2, 1), vec3r(0, 0, -1), A, B, C) == 1);
  CHECK(geoTool::intersectTriangle(vec3r(0.8, 0.8, 1), vec3r(0, 0, -1), A, B, C) == 0);
  CHECK(geoTool::intersectTriangle(vec3r(0.2, 0.2, 1), vec3r(0, 0, 1), A, B, C) == 0); // goes away
  CHECK(geoTool::intersectTriangle(vec3r(0.2, 0.2, 0), vec3r(1, 0, 0), A, B, C) == 2); // in the plane
  CHECK(geoTool::intersectTriangle(vec3r(0.2, 0.2, 1), vec3r(0, 0, -1), A, B, B) == -1);
  double h = 1e-6; // a small triangle is not a degenerated one
  CHECK(geoTool::intersectTriangle(vec3r(0.2 * h, 0.2 * h, 1), vec3r(0, 0, -1), A, h * B, h * C) == 1);

  double alpha = 0.0;
  geoTool::intersect_edge(vec3r(0, 0, 0), vec3r(0, 0, 4), vec3r(5, 5, 1), vec3r(0, 0, 1), alpha);
  CHECK(alpha == doctest::Approx(0.25));
}

TEST_CASE("geoTool::rotatePoint") {
  for (int i = 0; i < 50; i++) {
    vec3r axis = rndVec(), p = rndVec(), center = rndVec();
    axis.normalize();
    double angle = rnd(-3, 3);
    quat q;
    q.set_axis_angle(axis, angle);
    REQUIRE(norm(geoTool::rotatePoint(p, center, axis, angle) - (center + q * (p - center))) < 1e-12);
  }
}

TEST_CASE("Mth::angles, distances and pulses") {
  double previous = -1.0;
  for (int i = 0; i < 360; i++) { // increases with the angle from 0 to 4
    double a = Mth::DiamondAngle(std::cos((i + 0.5) * Mth::deg2rad), std::sin((i + 0.5) * Mth::deg2rad));
    REQUIRE(a > previous);
    REQUIRE(a < 4.0);
    previous = a;
  }
  CHECK(Mth::dist(1.0, -2.0) == 3.0);
  CHECK(Mth::dist(0.0, 0.0, 3.0, 4.0) == 5.0);
  CHECK(Mth::dist(0.0, 0.0, 0.0, 2.0, 3.0, 6.0) == 7.0);
  CHECK(Mth::getPulse(0.1, 1.0, 0.2, 5.0, 8.0) == 8.0);
  CHECK(Mth::getPulse(3.5, 1.0, 0.2, 5.0, 8.0) == 5.0);
  CHECK(Mth::getPulse(0.1, 1.0, 2.0, 5.0, 8.0) == 0.0);
  CHECK(Mth::Q_rsqrt(4.0f) == doctest::Approx(0.5).epsilon(2e-3));
  CHECK(Mth::Q_accurate_rsqrt(4.0f) == doctest::Approx(0.5).epsilon(1e-5));
}

TEST_CASE("Mth::random numbers and statistics") {
  std::vector<int> data = {3, 5, 7};
  for (int i = 0; i < 100; i++) {
    double r = Mth::random(2.0, 3.0);
    REQUIRE(r >= 2.0);
    REQUIRE(r <= 3.0);
    int v = Mth::random(data);
    REQUIRE((v == 3 || v == 5 || v == 7));
  }
  std::vector<double> x = {2, 4, 4, 4, 5, 5, 7, 9};
  double mean, var;
  Mth::MeanAndVariance(x, mean, var);
  CHECK(mean == 5.0);
  CHECK(var == doctest::Approx(32.0 / 7.0));
  CHECK(Mth::RSD(x) == doctest::Approx(std::sqrt(32.0 / 7.0) / 5.0));

  // Sobol sequence: the first 2^n - 1 points fill the intervals of size 1/2^n, except the first one
  std::vector<double> s(2);
  Mth::sobolSequence(-1, s);
  std::vector<int> boxX(16, 0), boxY(16, 0);
  for (int i = 0; i < 15; i++) {
    Mth::sobolSequence(2, s);
    boxX[(size_t)(16 * s[0])]++;
    boxY[(size_t)(16 * s[1])]++;
  }
  CHECK(boxX[0] == 0);
  for (int i = 1; i < 16; i++) {
    CHECK(boxX[i] == 1);
    CHECK(boxY[i] == 1);
  }
}
