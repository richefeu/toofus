#include "ColorTable.hpp"
#include "DataTable.hpp"
#include "PIDServoControl.hpp"
#include "Tempo.hpp"
#include "doctest.h"
#include "grid2.hpp"
#include "message.hpp"
#include "model_functions.hpp"
#include "periodicTools2D.hpp"
#include "ppm.hpp"
#include "stickBeam.hpp"
#include "stlmesh.hpp"
#include "transitFunc.hpp"
#include "triangulatePolygon.hpp"

#include <cstdio>
#include <limits>
#include <sstream>

TEST_CASE("Tempo::copies are independent from the original") {
  double V = -1.0, W = -1.0;
  std::vector<Tempo<double>> tempos;
  for (int i = 0; i < 10; i++) { // several reallocations
    Tempo<double> T;
    T.plug(i == 0 ? &V : &W);
    T.set("Ramp", 0.0, 1.0, (double)i, (double)i + 1.0);
    tempos.push_back(T);
  }
  CHECK(tempos[0].update(0.5) == 0.5);
  CHECK(V == 0.5);
  CHECK(W == -1.0);
  CHECK(tempos[3].update(-1.0) == 3.0);
  CHECK(tempos[3].update(2.0) == 4.0);
  CHECK(W == 4.0);

  Tempo<double> other;
  other = tempos[0];
  other.plug(&W);
  other.update(0.25);
  CHECK(V == 0.25);
  CHECK(W == 0.25);
}

TEST_CASE("DataTable::isDefined and clear") {
  DataTable dt;
  size_t id = dt.set("mu", 0, 1, 0.5);
  CHECK(dt.isDefined(id, 0, 1));
  CHECK(dt.isDefined(id, 1, 0)); // the value can be read with get(id, 1, 0)
  CHECK_FALSE(dt.isDefined(id, 1, 1));
  dt.clear();
  id = dt.add("kn");
  CHECK_FALSE(dt.isDefined(id, 0, 1));
}

TEST_CASE("grid2") {
  grid2r G(2, 3), H(2, 3);
  for (size_t r = 0; r < 2; r++)
    for (size_t c = 0; c < 3; c++) G(r, c) = 10.0 * r + c;
  std::stringstream ss;
  ss << G;
  ss >> H;
  CHECK(H.Data == G.Data);
  CHECK(H(1, 2) == 12.0);
  std::ostringstream empty;
  empty << grid2r();
  CHECK(empty.str().empty());
  grid2b B(2, 2);
  B(1, 1) = true;
  CHECK(B(1, 1));
  CHECK_FALSE(B(0, 1));
}

TEST_CASE("periodicTools2D::GreenLagrangeStrain") {
  mat4r h0(2, 0, 0, 2), h(2.2, 0, 0, 2), E;
  periodictools2D::GreenLagrangeStrain(h0, h, E);
  CHECK(E.xx == doctest::Approx(0.5 * (1.1 * 1.1 - 1.0)));
  CHECK(E.yy == doctest::Approx(0.0));
  CHECK(E.xy == doctest::Approx(0.0));
}

TEST_CASE("STLmesh::the orientation of the triangles is kept") {
  const char *name = "stlmesh_test.stl";
  STLmesh M;
  M.points    = {STLmesh::point(0, 0, 0), STLmesh::point(1, 0, 0), STLmesh::point(0, 1, 0), STLmesh::point(0, 0, 1)};
  M.triangles = {STLmesh::triangle(0, 2, 1), STLmesh::triangle(0, 1, 3), STLmesh::triangle(0, 3, 2),
                 STLmesh::triangle(1, 2, 3)};
  M.resetNormals();
  M.save(name);

  STLmesh R;
  R.read(name);
  REQUIRE(R.points.size() == 4);
  REQUIRE(R.triangles.size() == 4);
  CHECK(R.edges.size() == 6);
  std::vector<STLmesh::triangle> before = R.triangles;
  R.resetNormals();
  for (size_t t = 0; t < 4; t++) {
    CHECK(R.triangles[t].normal.x == doctest::Approx(before[t].normal.x));
    CHECK(R.triangles[t].normal.y == doctest::Approx(before[t].normal.y));
    CHECK(R.triangles[t].normal.z == doctest::Approx(before[t].normal.z));
  }

  // truncated file
  std::ifstream in(name, std::ios::binary);
  std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  in.close();
  std::ofstream(name, std::ios::binary) << content.substr(0, 84 + 2 * 50 + 10);
  R.read(name);
  CHECK(R.triangles.size() == 2);
  std::remove(name);
}

TEST_CASE("ppm::write and read") {
  const char *name = "ppm_test.ppm";
  ppm P(3, 2);
  for (unsigned int i = 0; i < P.size; i++) {
    P.r[i] = 10 * i;
    P.g[i] = 255 - i;
    P.b[i] = i;
  }
  P.write(name);
  ppm R(name);
  CHECK(R.width == 3);
  CHECK(R.height == 2);
  CHECK(R.r == P.r);
  CHECK(R.g == P.g);
  CHECK(R.b == P.b);
  std::remove(name);
}

TEST_CASE("ColorTable::interpolated table and unusual values") {
  ColorTable ct;
  ct.setSize(11);
  ct.rebuild_interp_rgba({0, 10}, {{0, 0, 0, 255}, {100, 200, 50, 255}});
  ct.setMinMax(0.0f, 1.0f);
  colorRGBA c;
  ct.getRGB(1.0f, &c);
  CHECK(c.r == 100);
  CHECK(c.g == 200);
  ct.getRGB(-5.0f, &c);
  CHECK(c.r == 0);
  ct.getRGB(std::numeric_limits<float>::quiet_NaN(), &c);
  CHECK(c.r == 0);
  ct.setSize(1000); // without rebuild
  ct.getRGB(0.99f, &c);
  CHECK(c.r > 50);
}

TEST_CASE("transitFunc::no overflow") {
  linearToPlateau L;
  L.set(2.0, 0.05, 0.0001);
  CHECK(L.func(100.0) == doctest::Approx(2.0).epsilon(0.01));
  CHECK(L.deriv(100.0) == doctest::Approx(0.0));
  double h = 1e-7;
  L.set(1.0, 0.05, 0.01);
  for (double x : {0.0, 0.03, 0.05, 0.08}) {
    CHECK(L.deriv(x) == doctest::Approx((L.func(x + h) - L.func(x - h)) / (2 * h)).epsilon(1e-5));
  }
  plateauToPlateau P;
  P.set(1.0, 3.0, 0.5, 0.02);
  for (double x : {0.4, 0.5, 0.57}) {
    CHECK(P.deriv(x) == doctest::Approx((P.func(x + h) - P.func(x - h)) / (2 * h)).epsilon(1e-5));
  }
  P.set(1.0, 3.0, 0.5, 0.0001);
  CHECK(P.func(10.0) == doctest::Approx(3.0));
  CHECK(P.deriv(10.0) == doctest::Approx(0.0)); // was NaN
}

TEST_CASE("model_functions") {
  CHECK(AffineFunction(2.0, 1.0)(3.0) == 7.0);
  CHECK(GaussFunction(2.0, 1.0, 0.5)(1.0) == 2.0);
  TransitionFunction T(0.0, 2.0, 10.0, 20.0, 0.5);
  CHECK(T(-1.0) == 10.0);
  CHECK(T(1.0) == doctest::Approx(15.0));
  CHECK(T(3.0) == 20.0);
}

TEST_CASE("PIDServoControl") {
  PIDServoControl pid(2.0, 0.0, 0.0);
  CHECK(pid.correction(1.0, 0.0, 0.1, -10.0, 10.0) == doctest::Approx(2.0));
  CHECK(pid.correction(1.0, 0.0, 0.1, -1.0, 1.0) == 1.0);
  PIDServoControl d(1.0, 0.0, 1.0);
  CHECK(std::isfinite(d.correction(1.0, 0.0, 0.0, -10.0, 10.0)));
}

TEST_CASE("TriangulatePolygon") {
  std::vector<vec2r> L = {vec2r(0, 0), vec2r(2, 0), vec2r(2, 1), vec2r(1, 1), vec2r(1, 2), vec2r(0, 2)};
  std::vector<int> ids;
  REQUIRE(TriangulatePolygon::Process(L, ids));
  REQUIRE(ids.size() == 12);
  double area = 0.0;
  for (size_t i = 0; i < ids.size(); i += 3)
    area += 0.5 * std::fabs(cross(L[ids[i + 1]] - L[ids[i]], L[ids[i + 2]] - L[ids[i]]));
  CHECK(area == doctest::Approx(3.0));
}

TEST_CASE("beam::equilibrium") {
  beam B;
  B.connect();
  B.computeInternalActions(); // no node: nothing to do
  B.radius = 0.1;
  B.addNode(0.0, 0.0, -1.0, 0.0);
  B.addNode(2.0, 0.0, -1.0, 0.0); // not sorted
  B.addNode(1.0, 0.0, 2.0, 0.0);
  CHECK(B.xpos == std::vector<double>({0.0, 1.0, 2.0}));
  B.connect();
  B.computeInternalActions();
  CHECK(B.Vyo[0] == doctest::Approx(1.0));
  CHECK(B.Vyo[1] == doctest::Approx(-1.0));
  CHECK(B.Mze[1] == doctest::Approx(0.0));
}

TEST_CASE("message::light yellow codes") {
  CHECK(msg::fg_lightYellow() == "\033[93m");
  CHECK(msg::bg_lightYellow() == "\033[103m");
  std::ostringstream os;
  msg::loadbar(0, 0, 10, os);
  CHECK(os.str().find("100%") != std::string::npos);
}

TEST_CASE("beam::stresses and broken parts") {
  beam B;
  B.radius = 0.1;
  B.addNode(0.0, 0.0, -1.0, 0.0);
  B.addNode(1.0, 0.0, 2.0, 0.0);
  B.addNode(2.0, 0.0, -1.0, 0.0);
  B.connect();
  B.computeInternalActions();
  B.computeNodeStress();
  const double S = M_PI * 0.01, I = M_PI * 1e-4 / 4.0;
  CHECK(std::fabs(B.Mze[0]) == doctest::Approx(1.0));
  CHECK(B.sigmaInfe[0] == doctest::Approx(1.0 * 0.1 / I));
  CHECK(B.sigmaSupe[0] == doctest::Approx(-1.0 * 0.1 / I));
  CHECK(B.tauMido[0] == doctest::Approx(4.0 / (3.0 * S)));

  std::vector<bool> broken = B.getNodeBreakageStatus(0.5 * 0.1 / I, 1e20);
  CHECK(broken == std::vector<bool>({false, true, false}));
  CHECK(B.getBrokenParts(broken) == std::vector<double>({1.0, 1.0}));
  broken = B.getNodeBreakageStatus(1e20, 1e20);
  CHECK(B.getBrokenParts(broken) == std::vector<double>({2.0}));
  B.clear();
  CHECK(B.getNodeBreakageStatus(1.0, 1.0).empty());
}

TEST_CASE("periodicTools2D::correctVelocity") {
  mat4r vh(1, 2, 3, 4);
  CHECK(periodictools2D::correctVelocity(vh, 1, -1) == vec2r(-1, -1));
  CHECK(periodictools2D::correctVelocity(vh, vec2r(1, -1)) == vec2r(-1, -1));
}

TEST_CASE("DataTable::groups") {
  DataTable dt;
  CHECK_FALSE(dt.exists("mu"));
  size_t mu = dt.set("mu", 1, 2, 0.3);
  CHECK(dt.exists("mu"));
  CHECK(dt.add("mu") == mu);
  CHECK(dt.get_id("mu") == mu);
  CHECK(dt.get_ngroup() == 3); // enlarged when required
  CHECK(dt.get(mu, 2, 1) == 0.3);
  size_t kn = dt.set("kn", 4, 4, 1e6);
  CHECK(dt.get_ngroup() == 5);
  CHECK(dt.get(mu, 1, 2) == 0.3);
  CHECK(dt.get(kn, 4, 4) == 1e6);
}

TEST_CASE("model_functions::setters and linear transition") {
  AffineFunction A;
  A.setA(2.0);
  A.setB(3.0);
  CHECK(A(1.0) == 5.0);
  CHECK(A.getA() + A.getB() == 5.0);
  GaussFunction G;
  G.setAmplitude(2.0);
  G.setMean(1.0);
  G.setSigma(0.5);
  CHECK(G(1.5) == doctest::Approx(2.0 * std::exp(-0.5)));
  CHECK(G.getAmplitude() * G.getMean() * G.getSigma() == 1.0);
  const ModelFunction &T = TransitionFunction(0.0, 2.0, 10.0, 20.0);
  CHECK(T(0.5) == doctest::Approx(12.5));
}
