#include "doctest.h"
#include "geoPack2D.hpp"
#include "geoPack3D.hpp"

TEST_CASE("GeoPack2D::execPeriodic, no overlap even with the disks placed before") {
  for (unsigned int seed = 1; seed <= 5; seed++) {
    srand(seed);
    GeoPack2D GP(0.3, 0.5, 200, 2.0, 12.0, -5.0, 5.0);
    GP.appendDisk(4.0, 0.0, 3.0); // goes through the left side
    GP.execPeriodic();
    REQUIRE(GP.sample.size() > 20);
    double worst = 1.0;
    for (size_t i = 0; i < GP.sample.size(); i++)
      for (size_t j = i + 1; j < GP.sample.size(); j++) {
        double dx = GP.sample[j].x - GP.sample[i].x, dy = GP.sample[j].y - GP.sample[i].y;
        dx -= std::floor(dx / 10.0 + 0.5) * 10.0, dy -= std::floor(dy / 10.0 + 0.5) * 10.0;
        worst = std::min(worst, std::sqrt(dx * dx + dy * dy) - GP.sample[i].r - GP.sample[j].r);
      }
    CHECK(worst > -1e-9);
  }
}

TEST_CASE("GeoPack3D::execPeriodic, box that is not at the origin") {
  srand(1);
  GeoPack3D GP(0.4, 0.5, 100, 10.0, 14.0, -8.0, -4.0, 3.0, 7.0);
  GP.verbose = false;
  GP.execPeriodic();
  REQUIRE(GP.sample.size() > 20);
  CHECK(GP.sample[0].x == doctest::Approx(12.0)); // the first sphere is at the center
  CHECK(GP.sample[0].y == doctest::Approx(-6.0));
  CHECK(GP.sample[0].z == doctest::Approx(5.0));
  double worst = 1.0;
  for (size_t i = 0; i < GP.sample.size(); i++)
    for (size_t j = i + 1; j < GP.sample.size(); j++) {
      double dx = GP.sample[j].x - GP.sample[i].x, dy = GP.sample[j].y - GP.sample[i].y,
             dz = GP.sample[j].z - GP.sample[i].z;
      dx -= std::floor(dx / 4.0 + 0.5) * 4.0, dy -= std::floor(dy / 4.0 + 0.5) * 4.0;
      dz -= std::floor(dz / 4.0 + 0.5) * 4.0;
      worst = std::min(worst, std::sqrt(dx * dx + dy * dy + dz * dz) - GP.sample[i].r - GP.sample[j].r);
    }
  CHECK(worst > -1e-9);
}

TEST_CASE("GeoPack3D::contacts, clusters and solid fraction") {
  GeoPack3D GP(1.0, 1.0, 10, 0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
  GP.verbose = false;
  CHECK(GP.getCoordinationNumber() == 0.0);
  CHECK(GP.getNumberOfConnectedComponents() == 0);
  GP.sample = {GeoPack3D::Sphere(0.5, 5, 5, 1), GeoPack3D::Sphere(8.5, 5, 5, 1), // in contact through the side
               GeoPack3D::Sphere(5.0, 5, 5, 1)};
  GP.prox   = {{1, 2}, {0, 2}, {0, 1}};
  CHECK(GP.getCoordinationNumber(1e-9) == doctest::Approx(2.0 / 3.0));
  CHECK(GP.getNumberOfConnectedComponents(1e-9) == 2);
  CHECK(GP.getSolidFraction() == doctest::Approx(4.0 * M_PI / 1000.0));
  GP.inflateToSolidFraction(0.1);
  CHECK(GP.getSolidFraction() == doctest::Approx(0.1));
  CHECK(GP.sphereLensVolume(1.0, 1.0, 3.0) == 0.0);
  CHECK(GP.sphereLensVolume(2.0, 1.0, 0.5) == doctest::Approx(4.0 * M_PI / 3.0));
  CHECK(GP.sphereLensVolume(1.0, 1.0, 1.0) == doctest::Approx(5.0 * M_PI / 12.0));
}

TEST_CASE("GeoPack2D and GeoPack3D::exec, the bodies are in the box without overlap") {
  srand(3);
  GeoPack2D G2(0.3, 0.6, 100, -3.0, 5.0, 2.0, 9.0);
  G2.exec();
  REQUIRE(G2.sample.size() > 20);
  double worst = 1.0, out = 0.0;
  for (size_t i = 0; i < G2.sample.size(); i++) {
    auto &a = G2.sample[i];
    out     = std::max({out, -3.0 + a.r - a.x, a.x + a.r - 5.0, 2.0 + a.r - a.y, a.y + a.r - 9.0});
    for (size_t j = i + 1; j < G2.sample.size(); j++)
      worst = std::min(worst, std::hypot(a.x - G2.sample[j].x, a.y - G2.sample[j].y) - a.r - G2.sample[j].r);
  }
  CHECK(out < 1e-9);
  CHECK(worst > -1e-9);

  GeoPack3D G3(0.4, 0.6, 50, -2.0, 3.0, 1.0, 6.0, 0.0, 5.0);
  G3.verbose = false;
  G3.exec();
  REQUIRE(G3.sample.size() > 20);
  worst = 1.0, out = 0.0;
  for (size_t i = 0; i < G3.sample.size(); i++) {
    auto &a = G3.sample[i];
    out     = std::max(
        {out, -2.0 + a.r - a.x, a.x + a.r - 3.0, 1.0 + a.r - a.y, a.y + a.r - 6.0, a.r - a.z, a.z + a.r - 5.0});
    for (size_t j = i + 1; j < G3.sample.size(); j++) {
      auto &b = G3.sample[j];
      worst =
          std::min(worst, std::sqrt((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y) + (a.z - b.z) * (a.z - b.z)) -
                              a.r - b.r);
    }
  }
  CHECK(out < 1e-9);
  CHECK(worst > -1e-9);
}
