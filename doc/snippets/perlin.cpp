#include "perlinNoise.hpp"
#include "ppm.hpp"

int main() {
  PerlinNoise perlin(1); // the seed
  ppm image(256, 128);
  for (unsigned y = 0; y < image.height; y++)
    for (unsigned x = 0; x < image.width; x++) {
      double v = 0.0, amplitude = 0.5, f = 0.02;
      for (int octave = 0; octave < 5; octave++, f *= 2.0, amplitude *= 0.5)
        v += amplitude * perlin.noise(f * x, f * y, 0.5); // noise: between 0 and 1
      unsigned i = y * image.width + x;
      image.r[i] = image.g[i] = image.b[i] = (unsigned char)(255.0 * v);
    }
  image.write("perlin.ppm");
  return 0;
}
