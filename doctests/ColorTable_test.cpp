#include "doctest.h"
#include "ColorTable.hpp"

#include <cstdlib>

TEST_CASE("ColorTable") {
  ColorTable ct;
  ct.setTableID(MATLAB_JET);
  ct.setMinMax(-1.0, 1.0);

  colorRGBA col;

  ct.getRGB(-10.0f, &col);
  REQUIRE(col.r == 0);

  ct.getRGB(0.0f, &col);
  REQUIRE(col.r == 145);

  ct.getRGB(1.0f, &col);
  REQUIRE(col.r == 119);

  ct.getRGB(10.0f, &col);
  REQUIRE(col.r == 119);
}

TEST_CASE("ColorTable::random colors") {
  // rand() of the application is not modified
  srand(77);
  int expected = rand();
  srand(77);
  ColorTable ct(RANDOM), same(RANDOM), other(RANDOM);
  colorRGBA a, b, c;
  ct.getRandomRGB8(&a);
  CHECK(rand() == expected);

  ct.setMinMax(0.0f, 255.0f);
  same.setMinMax(0.0f, 255.0f);
  other.setMinMax(0.0f, 255.0f);
  other.Rebuild(99);
  int nbDifferent = 0;
  for (int i = 0; i < 256; i++) {
    ct.getRGB((float)i, &a);
    same.getRGB((float)i, &b);
    CHECK((a.r == b.r && a.g == b.g && a.b == b.b)); // always the same table
    other.getRGB((float)i, &c);
    if (a.r != c.r || a.g != c.g || a.b != c.b) nbDifferent++;
    if (i > 0) { // two successive colors are different enough
      ct.getRGB((float)(i - 1), &b);
      double dr = a.r - b.r, dg = a.g - b.g, db = a.b - b.b;
      CHECK(std::sqrt(dr * dr + dg * dg + db * db) >= 100.0);
    }
  }
  CHECK(nbDifferent > 200);
  ct.Rebuild(1, 1000.0f); // impossible distance: it was an infinite loop
}
