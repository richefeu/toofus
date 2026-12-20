// These two macros must be defined in one .cpp only
#define STB_IMAGE_IMPLEMENTATION
#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "toofus-gate/stb/stb_image.h"
#include "toofus-gate/stb/stb_image_write.h"
#include <iostream>
#include <vector>

int main() {
  const int w = 64, h = 32, channels = 3;
  std::vector<unsigned char> pixels(w * h * channels);
  for (int y = 0; y < h; y++)
    for (int x = 0; x < w; x++) pixels[(y * w + x) * channels] = (unsigned char)(4 * x); // red
  stbi_write_png("stb.png", w, h, channels, pixels.data(), w * channels);

  int W, H, n;
  unsigned char *data = stbi_load("stb.png", &W, &H, &n, 0);
  if (data == nullptr) {
    std::cerr << stbi_failure_reason() << '\n';
    return 1;
  }
  std::cout << W << " x " << H << ", " << n << " channels\n";
  stbi_image_free(data);
  return 0;
}
