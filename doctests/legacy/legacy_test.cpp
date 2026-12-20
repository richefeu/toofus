// Check that TOOFUS_LEGACY_NUMERICS still gives the old numerical behaviors.
// This is a separate program because the macro must be the same in all the compilation units
#define TOOFUS_LEGACY_NUMERICS
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include "ElementSelector.hpp"
#include "exprParser.hpp"
#include "geoTool.hpp"
#include "histo.hpp"
#include "mat4.hpp"
#include "mat9.hpp"
#include "nanoExprParser2.hpp"
#include "quat.hpp"

#include <random>

TEST_CASE("legacy quat::set_rot_matrix") {
  quat q(0.9, 0.1, 0.2, 0.3), r;
  q.normalize();
  double m[9];
  q.get_rot_matrix(m);
  REQUIRE(r.set_rot_matrix(m) == 2);
  vec3r a(1.0, -2.0, 0.5);
  CHECK(norm(q * a - r * a) > 0.1);
}

TEST_CASE("legacy mat9::sym_eigen") {
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> U(-1.0, 1.0);
  double worst = 0.0;
  for (int i = 0; i < 500; i++) {
    double a = U(gen), b = U(gen), c = U(gen), d = U(gen), e = U(gen), f = U(gen);
    mat9r M(a, b, c, b, d, e, c, e, f), V;
    vec3r D;
    M.sym_eigen(V, D);
    mat9r R = V * mat9r(D.x, 0, 0, 0, D.y, 0, 0, 0, D.z) * V.transposed() - M;
    worst   = std::max(worst, R.normSup());
  }
  CHECK(worst > 1e-6);
  CHECK(worst < 0.1);
}

TEST_CASE("legacy nanoExprParser2 powers") {
  nanoExprParser<double> p;
  double r = 0.0;
  CHECK(p.parse("2*3^2", r));
  CHECK(r == 36.0);
  CHECK(p.parse("2^3^2", r));
  CHECK(r == 64.0);
  CHECK(p.parse("-2^2", r));
  CHECK(r == 4.0);
  CHECK(p.parse("unknown + 1", r));
  CHECK(r == 1.0);
}

TEST_CASE("legacy exprParser sign and powers") {
  exprParser<double> p;
  double r = 0.0;
  CHECK(p.parse("-2^2", r));
  CHECK(r == 4.0);
  CHECK(p.compile("-2^2").eval() == 4.0);
}

TEST_CASE("legacy geoTool::inertiaDivMassTetrahedron") {
  mat9r I = geoTool::inertiaDivMassTetrahedron(vec3r(0, 0, 0), vec3r(1, 0, 0), vec3r(0, 1, 0), vec3r(0, 0, 1));
  CHECK(I.xy == doctest::Approx(0.05));
}

TEST_CASE("legacy histo::pdfNumBinsRange") {
  std::vector<double> v = {-5.0, 0.5, 1.5};
  histo H               = histo::pdfNumBinsRange(v, 2, 0.0, 2.0);
  CHECK(H.data[0].ProbDensity == doctest::Approx(2.0 / 3.0));
}

TEST_CASE("legacy quat::ddot") {
  quat q;
  vec3r w(0.0, 0.0, 2.0), dw;
  CHECK(q.ddot(w, dw).s == 1.0); // the right value is -1
}

TEST_CASE("legacy ElementSelector::GRID") {
  std::vector<double> x = {0.0, 0.3, 1.0};
  std::vector<size_t> ids;
  ElementSelector<std::vector<double>> ES;
  ES.inputOption = "GRID";
  ES.GRID_X0 = ES.GRID_Y0 = 0.3;
  ES.GRID_LX = ES.GRID_LY = 1.0;
  ES.GRID_TOL             = 0.1;
  ES.ContainerSize        = [](std::vector<double> *v) -> size_t { return v->size(); };
  ES.actionForId          = [&ids](std::vector<double> *, size_t i) { ids.push_back(i); };
  ES.getXY                = [](std::vector<double> *v, size_t i, double &X, double &Y) {
    X = (*v)[i];
    Y = 0.5;
  };
  ES.execute(&x);
  CHECK(ids == std::vector<size_t>({0, 2})); // the origin of the grid is ignored
}
