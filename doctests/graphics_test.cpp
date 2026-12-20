#include "doctest.h"

#define ENABLE_PROFILING
#include "ColorTable.hpp"
#include "profiler_serial.hpp"
#include "proximitySearch/linkCells2D.hpp"
#include "svgPlot.hpp"
#include "svgtools.hpp"
#include "termInterf.hpp"
#include "vectorPolarPlot.hpp"

#include <cstdio>
#include <fcntl.h>
#include <random>
#include <set>

static std::string content(const char *name) {
  std::ifstream file(name);
  return std::string((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
}

static size_t count(const std::string &text, const std::string &what) {
  size_t n = 0;
  for (size_t p = text.find(what); p != std::string::npos; p = text.find(what, p + 1)) n++;
  return n;
}

// Redirect std::cout as long as the object exists
struct Capture {
  std::ostringstream os;
  std::streambuf *old;
  Capture() : old(std::cout.rdbuf(os.rdbuf())) {}
  ~Capture() {
    std::cout.rdbuf(old);
  }
};

TEST_CASE("svgtools::coordinates in a view zone") {
  std::ostringstream os;
  SVGfile svg(os);
  viewZone vz(10, 20, 100, 200);
  vz.adjustRange(0, 10, 0, 100);
  svg.begin(300, 400);
  svg.line(vz, 0, 0, 10, 100, "s"); // from the bottom left to the top right corner
  CHECK(os.str().find("<line x1=\"10\" y1=\"220\" x2=\"110\" y2=\"20\" style=\"s\" />") != std::string::npos);
  svg.rect(vz, 0, 100, 10, 100, "s");
  CHECK(os.str().find("<rect x=\"10\" y=\"20\" width=\"100\" height=\"200\"") != std::string::npos);
  svg.circle(vz, 5, 50, 1, "s");
  CHECK(os.str().find("<ellipse cx=\"60\" cy=\"120\" rx=\"10\" ry=\"2\"") != std::string::npos);
  svg.group("g1");
  svg.text(vz, 0, 0, "s", "hello");
  svg.arc(vz, 5, 50, 1, 2, 0, 1, "s");
  svg.use("g1", 1, 2);
  svg.endGroup();

  std::vector<double> x = {0, 5, 10}, y = {0, 100, 0}, none, two = {1, 2};
  svg.curve(vz, x, y, "s");
  CHECK(os.str().find("<path d=\"M 10,220 L 60,20 L 110,220\"") != std::string::npos);
  svg.scatter(vz, x, y, 3, "s");
  CHECK(count(os.str(), "<circle") == 3);
  std::vector<vec2r> triangle = {vec2r(0, 0), vec2r(10, 0), vec2r(10, 100)};
  svg.polygon(vz, triangle, "s");
  CHECK(os.str().find("<polygon points=\"10,220 110,220 110,20 \"") != std::string::npos);

  size_t length = os.str().size();
  svg.curve(vz, none, none, "s"); // was reading x[0]
  svg.curve(vz, x, two, "s");
  svg.scatter(vz, x, two, 1, "s");
  CHECK(os.str().size() == length);
  svg.end();
  CHECK(count(os.str(), "<g ") == count(os.str(), "</g>"));
}

TEST_CASE("SVGPlot::the adjusted range contains the data") {
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  SVGPlot plot;
  for (int i = 0; i < 5000; i++) {
    double a = 20.0 * U(gen) - 10.0, b = a + 0.01 + 20.0 * U(gen);
    double xmin = a, xmax = b;
    plot.adjustRangeAndInterval(xmin, xmax, 2 + i % 12);
    REQUIRE(xmin <= a + 1e-9);
    REQUIRE(xmax >= b - 1e-9); // the end of the data was sometimes out of the plot
  }
  double x0 = 3.0, x1 = 2.0;
  plot.adjustRangeAndInterval(x0, x1, 10); // wrong arguments
  CHECK(x0 == 3.0);
  plot.adjustRangeAndInterval(x1, x0, 0);
  CHECK(x1 == 2.0);
}

TEST_CASE("SVGPlot::generate") {
  const char *name      = "svgPlot_test.svg";
  std::vector<double> x = {0, 1, 2, 3}, y = {0, 1, 4, 9}, wrong = {1};
  SVGPlot plot;
  plot.adjustRanges(x, y);
  plot.generate(x, wrong, name);
  CHECK(content(name).empty());
  SVGPlot noTick       = plot;
  noTick.xTickInterval = 0.0; // was an infinite loop
  noTick.generate(x, y, name);
  CHECK(content(name).empty());
  plot.stepMarkers = 0; // idem
  plot.generate(x, y, name);
  std::string svg = content(name);
  CHECK(count(svg, "<svg") == 1);
  CHECK(count(svg, "</svg>") == 1);
  CHECK(svg.find("nan") == std::string::npos);
  std::remove(name);
}

TEST_CASE("AngularDistributionPlotter::generatePlot") {
  const char *name = "vectorPolarPlot_test.svg";
  std::vector<vec2r> normals;
  for (int i = 0; i < 100; i++) normals.push_back(vec2r(std::cos(0.0628 * i), std::sin(0.0628 * i)));
  AngularDistributionPlotter plotter(normals);
  plotter.generatePlot(name);
  CHECK(count(content(name), "</svg>") == 1);
  std::remove(name);
}

TEST_CASE("ColorTable::tables and conversions") {
  colorRGBA c, d;
  c.set(255, 0, 16);
  CHECK(c.toHexString() == "#ff0010");
  CHECK(c.rr == 1.0f);
  d.set(1.0f, 0.0f, 0.5f);
  CHECK(d.r == 255);
  CHECK(d.b == 127);

  ColorTable gray(GRAYSCALE);
  gray.setMinMax(0.0f, 10.0f);
  CHECK(gray.getMin() == 0.0f);
  CHECK(gray.getMax() == 10.0f);
  int previous = -1;
  for (int i = 0; i <= 10; i++) {
    gray.getRGB((float)i, &c);
    CHECK(c.r == c.g);
    CHECK(c.r == c.b);
    CHECK(c.r > previous);
    previous = c.r;
  }
  CHECK(c.r == 255);
  color4f f;
  color4ub u;
  gray.getColor4f(10.0f, &f);
  gray.getColor4ub(10.0f, &u);
  CHECK(f.r == 1.0f);
  CHECK(u.r == 255);
  gray.setSwap(true);
  gray.Rebuild();
  gray.getRGB(0.0f, &c);
  CHECK(c.r == 255);

  for (int id = 0; id <= CYCLIC; id++) {
    CAPTURE(id);
    ColorTable a(id), b(id);
    REQUIRE(a.getSize() == 256);
    for (int i = 0; i <= 20; i++) {
      a.getRGB(0.05f * i, &c);
      b.getRGB(0.05f * i, &d);
      REQUIRE((c.r >= 0 && c.r <= 255 && c.g >= 0 && c.g <= 255 && c.b >= 0 && c.b <= 255));
      REQUIRE((c.r == d.r && c.g == d.g && c.b == d.b)); // always the same table, even with RANDOM
    }
  }
}

TEST_CASE("lc2d::LinkCells2D, same pairs as with a brute force search") {
  std::mt19937 gen(2);
  std::uniform_real_distribution<float> U(0.f, 1.f);
  std::vector<float> x, y, r;
  for (int i = 0; i < 300; i++) {
    x.push_back(2.f * U(gen));
    y.push_back(U(gen));
    r.push_back(0.01f + 0.02f * U(gen));
  }
  lc2d::Bounds box{0.f, 0.f, 2.f, 1.f};
  lc2d::LinkCells2D grid(
      box, 0.08f, [&](uint32_t i) { return x[i]; }, [&](uint32_t i) { return y[i]; }, [&](uint32_t i) { return r[i]; });
  std::multiset<std::pair<uint32_t, uint32_t>> found, expected;
  for (uint32_t i = 0; i < 300; i++)
    for (uint32_t j = i + 1; j < 300; j++) {
      float dx = x[j] - x[i], dy = y[j] - y[i], lim = r[i] + r[j] + 0.01f;
      if (dx * dx + dy * dy <= lim * lim) expected.insert({i, j});
    }
  grid.build(300);
  grid.forEachNeighborPair(0.01f, [&](uint32_t i, uint32_t j) { found.insert({std::min(i, j), std::max(i, j)}); });
  CHECK(expected.size() > 20);
  CHECK(found == expected);
  lc2d::Statistics s = grid.statistics();
  CHECK(s.particleCount == 300);
  CHECK(s.cellCount == grid.nx() * grid.ny());
  CHECK(s.averageOccupancy * s.nonEmptyCells == doctest::Approx(300.0));
}

TEST_CASE("profiler_serial") {
  std::string table;
  {
    Capture out;
    INIT_TIMERS();
    for (int i = 0; i < 3; i++) {
      START_TIMER("loop");
      { START_TIMER("inside"); }
    }
    PRINT_TIMERS("test");
    table = out.os.str();
  }
  CHECK(count(table, "► loop") == 1);
  CHECK(count(table, "► inside") == 1);
  std::istringstream log(content("perflog_test.txt"));
  std::string name;
  int calls;
  double total, stddev;
  log >> name >> calls >> total >> stddev;
  CHECK(name == "root");
  double totalRoot = total;
  log >> name >> calls >> total >> stddev;
  CHECK(name == "loop");
  CHECK(calls == 3);
  CHECK(total <= totalRoot);
  log >> name >> calls;
  CHECK(name == "inside");
  CHECK(calls == 3);
  std::remove("perflog_test.txt");
}

// Run a prompt with a given text as standard input
template <typename T> static T answer(const std::string &text) {
  const char *name = "termPrompt_test.txt";
  std::ofstream(name) << text;
  int saved = dup(STDIN_FILENO), file = open(name, O_RDONLY);
  dup2(file, STDIN_FILENO);
  T value;
  {
    Capture out;
    Prompt<T> prompt("value");
    value = prompt.run();
  }
  while (getchar() != EOF) {}
  std::clearerr(stdin);
  if (saved >= 0) {
    dup2(saved, STDIN_FILENO);
    close(saved);
  }
  close(file);
  std::remove(name);
  return value;
}

TEST_CASE("Prompt::edition of the input") {
  CHECK(answer<int>("42\n") == 42);
  CHECK(answer<double>("1.5") == 1.5); // end of the input without end-of-line (was an infinite loop)
  CHECK(answer<int>("") == 0);
  CHECK(answer<int>("123\x7f\x7f"
                    "9\n") == 19); // two backspaces
  CHECK(answer<int>("12\x1b[D"
                    "5\n") == 152); // left arrow
  CHECK(answer<int>("12\x1b[D\x1b[D\x1b[C"
                    "5\n") == 152); // and right arrow
  CHECK(answer<std::string>("hello\n") == "hello");
}

TEST_CASE("TermMenu and TermInterf") {
  TermMenu empty;
  CHECK(empty.run() == -1);

  std::string path;
  TermInterf interf;
  interf.addAction("a", [&path]() -> std::string {
    path += "a";
    return "menu";
  });
  interf.addMenu("menu", empty); // the choice is -1
  interf.addAction("b", [&path]() -> std::string {
    path += "b";
    return path.size() > 4 ? "end" : "a";
  });
  interf.addAction("end", [&path]() -> std::string {
    path += "e";
    return "missing";
  });
  interf.link("menu", -1, "b");
  interf.run(); // no start node
  CHECK(path.empty());
  interf.setStart("a");
  interf.run();
  CHECK(path == "ababab"
                "e");
}
