#include "doctest.h"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "ElementSelector.hpp"
#include "ExecChrono.hpp"
#include "PerfTimer.hpp"
#include "anova.hpp"
#include "classMemberAccessor.hpp"
#include "common.hpp"
#include "fileTool.hpp"
#include "fileTool_cpp20.hpp"
#include "functionDispather.hpp"
#include "gitTools.hpp"
#include "namedParameters.hpp"
#include "perlinNoise.hpp"
#include "polyhTool.hpp"
#include "stackTracer.hpp"
#include "subdivide_icosahedron_sphere.hpp"

TEST_CASE("Common::separator and precision") {
  for (const char *kw : {"tab", "semicolon", "space"}) {
    std::string k(kw);
    CommBox().sepFromKeyword(k);
    CHECK(CommBox().keywordFromSep() == k);
  }
  std::string unknown("unknown");
  CommBox().sepFromKeyword(unknown);
  CHECK(CommBox().sep == ' ');
  CommBox().set_precision(5);
  CHECK(CommBox().precision == 5);
  CommBox().set_precision(0);
  CHECK(CommBox().precision == std::numeric_limits<double>::digits10 + 1);
}

TEST_CASE("PerfTimer and ExecChrono") {
  PerfTimer timer;
  double t1 = timer.getElapsedTimeSeconds();
  double t2 = timer.getElapsedTimeSeconds();
  CHECK(t1 >= 0.0);
  CHECK(t2 >= t1);

  std::ostringstream os;
  std::streambuf *old = std::cout.rdbuf(os.rdbuf());
  ExecChrono chrono("my label");
  chrono.stop();
  std::cout.rdbuf(old);
  CHECK(os.str().find("my label: ") == 0);
}

TEST_CASE("FunctionDispatcher") {
  FunctionDispatcher<std::string, int, int, int> dispatcher;
  dispatcher.register_function("add", [](int a, int b) { return a + b; });
  dispatcher.register_function("sub", [](int a, int b) { return a - b; });
  CHECK(dispatcher.call("add", 2, 3) == 5);
  CHECK(dispatcher.call("sub", 2, 3) == -1);
  dispatcher.register_function("add", [](int, int) { return 0; }); // replaced
  CHECK(dispatcher.call("add", 2, 3) == 0);
  CHECK_THROWS_AS(dispatcher.call("mul", 2, 3), std::runtime_error);
}

TEST_CASE("NamedParameters") {
  WITH_NP(params).add("width", 400).add("title", std::string("hello"));
  CHECK(params.has("width"));
  CHECK_FALSE(params.has("height"));
  CHECK(params.get<int>("width").value() == 400);
  CHECK(params.get<std::string>("title").value() == "hello");
  CHECK_FALSE(params.get<double>("width").has_value()); // wrong type
  CHECK(params.get<int>("height").value_or(12) == 12);
}

struct Accessed {
  int a;
  double b;
  std::string c;
};

TEST_CASE("MemberAccessor") {
  typedef MemberAccessor<Accessed> access;
  access::registerMember("a", &Accessed::a);
  access::registerMember("b", &Accessed::b);
  access::registerMember("c", &Accessed::c);
  Accessed obj{1, 2.0, "three"};
  CHECK(access::hasRegistered("b"));
  CHECK_FALSE(access::hasRegistered("d"));
  CHECK(access::getType("b") == typeid(double));
  CHECK(access::get<std::string>("c", obj) == "three");
  access::set<int>("a", obj, 10);
  access::setAtOffset<double>(access::getOffset("b"), obj, 20.0);
  CHECK(obj.a == 10);
  CHECK(obj.b == 20.0);
  CHECK(access::getAtOffset<double>(access::getOffset("b"), obj) == 20.0);
}

TEST_CASE("gitTools::getGitTag") {
  namespace stdfs = std::filesystem;
  const std::string dir("gitTools_test_dir");
  CHECK(gitTools::getGitTag(dir) == "unknown");
  stdfs::create_directories(dir + "/.git/refs/heads");
  std::ofstream(dir + "/.git/HEAD") << "ref: refs/heads/main\n";
  CHECK(gitTools::getGitTag(dir) == "unknown"); // the reference doesn't exist
  std::ofstream(dir + "/.git/refs/heads/main") << "1234abcd\n";
  CHECK(gitTools::getGitTag(dir) == "1234abcd");
  std::ofstream(dir + "/.git/HEAD") << "5678ef\n"; // detached
  CHECK(gitTools::getGitTag(dir) == "5678ef");
  stdfs::remove_all(dir);
}

TEST_CASE("fileTool::paths and folders") {
  CHECK(fileTool::containsOnlyDigits("0123"));
  CHECK_FALSE(fileTool::containsOnlyDigits("12a"));
  CHECK(fileTool::GetFileExt("file") == "");
  CHECK(fileTool::GetFileExt("/a.b/file") == ""); // was "b/file"
  CHECK(fileTool::GetFileExt("./file") == "");
  CHECK(fileTool::GetFileExt("../a.b/file.tar.gz") == "gz");
  CHECK(fileTool::GetFileName("/a.b/file") == "file");
  CHECK(fileTool::GetFilePath("file.txt") == ".");
  CHECK(fileTool::GetFileName("file.txt") == "file");
  CHECK(fileTool::GetFileName("dir/file") == "file");
  CHECK(fileTool::GetFileName("file") == "file");
  CHECK_FALSE(fileTool::fileExists("not_a_file.txt"));

  CHECK(fileTool_cpp20::containsOnlyDigits("0123"));
  CHECK_FALSE(fileTool_cpp20::containsOnlyDigits(std::string("12a")));
  CHECK(fileTool_cpp20::GetFileExt("file") == ""); // an exception was thrown
  CHECK(fileTool_cpp20::GetFilePath("file.txt") == ".");
  CHECK(fileTool_cpp20::GetFileName("dir/file") == "file");

  fileTool::create_folder("fileTool_test_dir");
  fileTool::create_folder("fileTool_test_dir"); // no problem if it already exists
  fileTool_cpp20::create_folder("fileTool_test_dir/a/b");
  CHECK(std::filesystem::is_directory("fileTool_test_dir/a/b"));
  std::filesystem::remove_all("fileTool_test_dir");
}

TEST_CASE("StackTracer::demangling") {
  CHECK(StackTracer::DeMangleCXXName("prog(_Z3fooid+0x1f) [0x1]") == "foo(int, double)");
  CHECK(StackTracer::DeMangleCXXName("prog(not_mangled+0x1f)") == "not_mangled()");
  CHECK(StackTracer::DeMangleCXXName("nothing to do") == "nothing to do");
  CHECK(StackTracer::StackTrace().find("Stack Trace:") == 0);
}

TEST_CASE("anova::textbook example") {
  std::vector<std::vector<double>> samples = {{6, 8, 4, 5, 3, 4}, {8, 12, 9, 11, 6, 8}, {13, 9, 11, 8, 7, 12}};
  anovaResult res;
  anova::test(samples, res);
  CHECK(res.df_treatment == 2);
  CHECK(res.df_residual == 15);
  CHECK(res.ss_treatment == doctest::Approx(84.0));
  CHECK(res.ss_residual == doctest::Approx(68.0));
  CHECK(res.F == doctest::Approx(9.2647).epsilon(1e-4));
  CHECK(res.p == doctest::Approx(0.0024).epsilon(0.02));
  // critical value at 5% for (2, 15)
  CHECK(anova::FDist(3.6823, 2, 15) == doctest::Approx(0.05).epsilon(1e-3));

  std::vector<std::vector<double>> same = {{1, 2, 3}, {1, 2, 3}};
  anova::test(same, res);
  CHECK(res.F == 0.0);
  CHECK(res.p == doctest::Approx(1.0));
}

TEST_CASE("PerlinNoise") {
  PerlinNoise ref, a(12), b(12), c(13);
  bool different = false;
  for (int i = 0; i < 1000; i++) {
    double x = -10.0 + 0.037 * i, y = 0.11 * i, z = 0.5 * x;
    double n = ref.noise(x, y, z);
    REQUIRE(n >= 0.0);
    REQUIRE(n <= 1.0);
    REQUIRE(std::fabs(ref.noise(x + 1e-6, y, z) - n) < 1e-4);  // continuous
    REQUIRE(ref.noise(x + 256.0, y, z) == doctest::Approx(n)); // periodic
    REQUIRE(a.noise(x, y, z) == b.noise(x, y, z));
    if (a.noise(x, y, z) != c.noise(x, y, z)) different = true;
  }
  CHECK(different);
  CHECK(ref.noise(3.0, -2.0, 255.0) == 0.5); // at the nodes
}

TEST_CASE("subdivide_icosahedron_sphere") {
  size_t nbFaces = 20;
  for (int n = 0; n < 4; n++) {
    std::vector<vec3r> points;
    std::vector<std::vector<int>> faces;
    double edge = subdivide_icosahedron_sphere(points, 2.0, n, &faces);
    CHECK(edge > 0.0);
    CHECK(faces.size() == nbFaces);
    for (auto &p : points) REQUIRE(norm(p) == doctest::Approx(2.0));
    double volume = 0.0;
    for (auto &f : faces) volume += std::fabs(points[f[0]] * cross(points[f[1]], points[f[2]])) / 6.0;
    CHECK(volume < 4.0 * M_PI * 8.0 / 3.0);
    if (n == 3) CHECK(volume == doctest::Approx(4.0 * M_PI * 8.0 / 3.0).epsilon(0.02));
    nbFaces *= 4;
  }
}

static polyhTool::poly cube() {
  polyhTool::poly P;
  for (int i = 0; i < 8; i++) {
    polyhTool::pnode N;
    N.pos.set(i & 1, (i >> 1) & 1, (i >> 2) & 1);
    P.nodes.push_back(N);
  }
  for (int i = 0; i < 8; i++)
    for (int b = 1; b < 8; b *= 2)
      if (!(i & b)) {
        polyhTool::pedge E;
        E.node0 = i;
        E.node1 = i | b;
        P.edges.push_back(E);
      }
  for (std::list<int> l :
       {std::list<int>{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}}) {
    polyhTool::pface F;
    F.nodes = l;
    P.faces.push_back(F);
  }
  return P;
}

TEST_CASE("polyhTool::cut_poly") {
  polyhTool::poly C = cube(), R;
  REQUIRE(C.edges.size() == 12);
  polyhTool::plan pl;

  pl.pos.set(0.0, 0.0, 0.3);
  pl.normal.set(0.0, 0.0, 1.0);
  CHECK(polyhTool::cut_poly(C, pl, R) == 1);
  CHECK(R.nodes.size() == 8);
  CHECK(R.edges.size() == 12);
  CHECK(R.faces.size() == 6);
  for (auto &n : R.nodes) CHECK(n.pos.z >= 0.3 - 1e-12);

  pl.pos.set(0.2, 0.0, 0.0); // remove the corner at the origin
  pl.normal.set(1.0, 1.0, 1.0);
  pl.normal.normalize();
  CHECK(polyhTool::cut_poly(C, pl, R) == 1);
  CHECK(R.nodes.size() == 10);
  CHECK(R.edges.size() == 15);
  CHECK(R.faces.size() == 7);
  for (auto &f : R.faces)
    for (int n : f.nodes) CHECK(n < 10);

  pl.pos.set(0.0, 0.0, -1.0); // outside
  pl.normal.set(0.0, 0.0, 1.0);
  CHECK(polyhTool::cut_poly(C, pl, R) == 0);
  CHECK(R.nodes.size() == 8);
}

typedef std::vector<vec2r> cloud;

static std::vector<size_t> selected(const std::string &command, cloud &points) {
  std::vector<size_t> ids;
  ElementSelector<cloud> ES;
  ES.actionForNone = [&ids](cloud *) { ids.push_back(999); };
  ES.actionForId   = [&ids](cloud *, size_t id) { ids.push_back(id); };
  ES.ContainerSize = [](cloud *c) -> size_t { return c->size(); };
  ES.getXY         = [](cloud *c, size_t i, double &x, double &y) {
    x = (*c)[i].x;
    y = (*c)[i].y;
  };
  std::istringstream is(command);
  is >> ES;
  ES.execute(&points);
  return ids;
}

TEST_CASE("ElementSelector") {
  typedef std::vector<size_t> ids;
  cloud points = {vec2r(0.3, 0.7), vec2r(0.5, 0.7), vec2r(1.3, 0.4), vec2r(0.8, 0.3), vec2r(2.29, 5.75)};
  CHECK(selected("NONE", points) == ids({999}));
  CHECK(selected("WHAT", points) == ids({999}));
  CHECK(selected("ALL", points) == ids({0, 1, 2, 3, 4}));
  CHECK(selected("ID 2", points) == ids({2}));
  CHECK(selected("LIST 2 3 1", points) == ids({3, 1}));
  CHECK(selected("BOX 0.4 0.2 1.0 1.0", points) == ids({1, 3}));
  // lines at x = 0.3 + i and y = 0.3 + j (the origin of the grid was ignored)
  CHECK(selected("GRID 0.3 0.3 1 1 0.05", points) == ids({0, 2, 3, 4}));
}
