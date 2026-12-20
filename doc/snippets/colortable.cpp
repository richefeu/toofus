#include "ColorTable.hpp"
#include "ppm.hpp"
#include <iostream>

int main() {
  ColorTable table(MATLAB_JET);
  table.setSize(256);
  table.setMinMax(0.0f, 10.0f);
  table.Rebuild(); // needed after a change of size, identifier, inversion...

  colorRGBA col;
  table.getRGB(7.5f, &col);
  std::cout << "color of 7.5: " << col.r << ' ' << col.g << ' ' << col.b << " or " << col.toHexString() << '\n';

  // Your own table: positions, and a color for each of them
  table.rebuild_interp_rgba({0, 128, 255}, {{0, 0, 255, 255}, {255, 255, 255, 255}, {255, 0, 0, 255}});

  ppm image(300, 100); // width, height
  for (unsigned y = 0; y < image.height; y++)
    for (unsigned x = 0; x < image.width; x++) {
      table.getRGB(10.0f * x / image.width, &col);
      unsigned i = y * image.width + x;
      image.r[i] = col.r;
      image.g[i] = col.g;
      image.b[i] = col.b;
    }
  image.write("gradient.ppm");
  return 0;
}
