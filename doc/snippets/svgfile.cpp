#include "svgtools.hpp"
#include <cmath>

int main() {
  std::ofstream file("svgfile.svg");
  SVGfile svg(file);
  svg.begin(500, 250);

  // In pixels, the y axis goes down
  svg.rect(10, 10, 230, 230, "fill:none;stroke:black");
  svg.circle(125, 125, 60, "fill:lightblue;stroke:navy;stroke-width:3");
  svg.line(10, 10, 240, 240, "stroke:red;stroke-dasharray:5,5");
  svg.text(60, 35, "font-size:16px", "pixels");

  // In a zone with its own scale, the y axis goes up
  viewZone zone(260, 10, 230, 230);
  zone.adjustRange(0.0, 6.3, -1.1, 1.1); // xmin, xmax, ymin, ymax
  svg.rect(260, 10, 230, 230, "fill:none;stroke:black");
  std::vector<double> x, y;
  for (int i = 0; i <= 63; i++) {
    x.push_back(0.1 * i);
    y.push_back(sin(x.back()));
  }
  svg.curve(zone, x, y, "fill:none;stroke:navy;stroke-width:2");
  svg.end();
  return 0;
}
