#define cimg_display 0 // no window: nothing to be linked
#include "toofus-gate/CImg/CImg.h"
#include <iostream>

using namespace cimg_library;

int main() {
  CImg<unsigned char> img(200, 100, 1, 3, 255); // width, height, depth, channels, value
  const unsigned char red[] = {200, 0, 0}, black[] = {0, 0, 0};
  img.draw_circle(60, 50, 30, red);
  img.draw_text(110, 45, "CImg", black, 0, 1, 20);
  img.blur(1.5f);
  img.save("cimg.bmp"); // bmp and ppm do not need any other library

  CImg<unsigned char> img2("cimg.bmp");
  std::cout << img2.width() << " x " << img2.height() << ", red at the center: " << (int)img2(60, 50, 0, 0) << '\n';
  return 0;
}
