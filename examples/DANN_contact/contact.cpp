// Where do two rigid shapes touch each other? A neural network learns to answer at a glance.
//
// The usual way is an iterative search, for each pair of bodies and at each time step. But look at the problem from the
// other side: it is hard to FIND a contact, and very easy to MAKE one. Choose a normal n. The point of the first shape
// that has this normal is known, the point of the second shape that has the normal -n is known: put one on the other
// (or with a gap). That's a contact, and its solution is exact because we have chosen it!
//
// So we can make millions of solved problems for free, and ask a network to learn the other way: from the positions to
// the normal. Then the network is used in a real simulation.
//
// Build and run:  make run   (less than one minute), then open viewer.html

#include "DeepNeuralNetwork.hpp"
#include "Drum.hpp"
#include "Pebble.hpp"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <random>

typedef std::chrono::steady_clock Clock;
double secondsSince(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

// Angle between two directions
double difference(double a, double b) {
  return fabs(remainder(a - b, 2.0 * M_PI));
}

// =============== STEP 1. Make a contact, instead of searching it ===============

Pair makePair(double normal, double theta, double gap) {
  Pair p;
  p.theta = theta;
  // pointOnSecond = pointOnFirst + gap * n
  p.d = Pebble::point(normal) + gap * direction(normal) - rotated(Pebble::point(normal + M_PI - theta), theta);
  return p;
}

std::mt19937 gen(1);
Pair randomPair(double &normal) {
  std::uniform_real_distribution<double> U(0.0, 1.0);
  // From a small overlap to the biggest gap for which the simulation asks something
  const double gapMin = -0.1, gapMax = 2.0 * (Pebble::farthest - Pebble::nearest);
  normal = 2.0 * M_PI * U(gen);
  return makePair(normal, 2.0 * M_PI * U(gen), gapMin + (gapMax - gapMin) * U(gen));
}

// =============== STEP 2. What goes in, what goes out ===============

// The output is n = (cos, sin) rather than the angle, because an angle jumps from 360 to 0 degrees
std::vector<double> inputsOf(const Pair &p) {
  return {0.5 * p.d.x, 0.5 * p.d.y, cos(p.theta), sin(p.theta)};
}

double guess(DANN &net, const Pair &p) {
  static std::vector<double> n;
  net.feedForward(inputsOf(p));
  net.getResults(n);
  return atan2(n[1], n[0]);
}

double meanErrorInDegrees(DANN &net, const std::vector<std::pair<Pair, double>> &exam) {
  double sum = 0.0;
  for (auto &e : exam) sum += difference(guess(net, e.first), e.second);
  return sum / exam.size() * 180.0 / M_PI;
}

// =============== STEP 5 (see main). How good is it, compared with the usual methods? ===============

void compare(DANN &net) {
  const int nb = 100000;
  std::vector<std::pair<Pair, double>> exam(nb);
  for (auto &e : exam) e.first = randomPair(e.second);

  double sumAngle = 0.0, maxAngle = 0.0, sumGap = 0.0, maxGap = 0.0, sumCenter = 0.0, sumCenterGap = 0.0;
  int failNetwork = 0, failCenter = 0;
  for (auto &e : exam) {
    const Pair &p      = e.first;
    const double a     = guess(net, p);
    const double error = difference(a, e.second);
    // The gap is the maximum of a function, so a small error on the normal gives a VERY small error on the gap
    const double gapError = p.gap(e.second) - p.gap(a);
    sumAngle += error;
    maxAngle = std::max(maxAngle, error);
    sumGap += gapError;
    maxGap = std::max(maxGap, gapError);

    const double line = atan2(p.d.y, p.d.x); // the usual first guess: the line of the centers
    sumCenter += difference(line, e.second);
    sumCenterGap += p.gap(e.second) - p.gap(line);

    double fromNetwork = a, fromLine = line;
    for (int k = 0; k < 10; k++) {
      fromNetwork = p.newton(fromNetwork);
      fromLine    = p.newton(fromLine);
    }
    failNetwork += !(difference(fromNetwork, e.second) < 1e-6);
    failCenter += !(difference(fromLine, e.second) < 1e-6);
  }
  const double deg = 180.0 / M_PI;
  printf("\nOn %d new pairs (the mean radius of a pebble is 1):\n", nb);
  printf("  first guess            normal (mean)   gap (mean)   wrong after 10 Newton iterations\n");
  printf("  line of the centers    %6.2f deg      %8.1e     %d\n", sumCenter / nb * deg, sumCenterGap / nb, failCenter);
  printf("  neural network         %6.2f deg      %8.1e     %d\n", sumAngle / nb * deg, sumGap / nb, failNetwork);
  printf("  worst case of the network: %.1f deg, gap %.1e\n", maxAngle * deg, maxGap);

  volatile double sink = 0.0; // so that the compiler doesn't remove the loops
  auto timeOf          = [&](std::function<double(const Pair &)> f) {
    auto start = Clock::now();
    for (auto &e : exam) sink = sink + f(e.first);
    return secondsSince(start) / nb * 1e6;
  };
  printf("\nTime for one pair (microseconds):\n");
  printf("  all the directions, then Newton   %.2f\n", timeOf([](const Pair &p) { return p.exactNormal(); }));
  printf("  neural network                    %.2f\n", timeOf([&](const Pair &p) { return guess(net, p); }));
  printf("  line of the centers + 5 Newton    %.2f\n", timeOf([](const Pair &p) {
    double a = atan2(p.d.y, p.d.x);
    for (int k = 0; k < 5; k++) a = p.newton(a);
    return a;
  }));
}

// =============== STEP 6 (see main). A simulation where the contacts are found by the network ===============

void simulate(const char *name, std::function<double(const Pair &)> solver, std::ostream *film) {
  Drum drum(80, solver);
  const int nbSteps = 24000, stepsByFrame = 80;
  auto start = Clock::now();

  double energy = 0.0, slope = 0.0, nbContacts = 0.0, overlap = 0.0;
  long nbReal = 0, missed = 0, ghosts = 0;
  double angleError = 0.0;
  int nb = 0;
  if (film) *film << "drum: {inradius: " << Drum::inradius << ", speed: " << Drum::speed << ", dt: "
                  << stepsByFrame * Drum::dt << ", frames: [\n";
  for (int step = 0; step < nbSteps; step++) {
    drum.oneStep();
    if (step % stepsByFrame != 0) continue;

    if (film) { // integers, so that the file is smaller
      *film << "[[";
      for (const Grain &g : drum.grains)
        *film << lround(100 * g.pos.x) << ',' << lround(100 * g.pos.y) << ',' << lround(100 * g.angle) << ',';
      *film << "],[";
      for (const Contact &c : drum.contacts)
        if (c.fn > 1.0)
          *film << c.i << ',' << c.j << ',' << lround(100 * c.pos.x) << ',' << lround(100 * c.pos.y) << ','
                << lround(c.fn) << ',';
      *film << "]],\n";
    }

    if (step < nbSteps / 3) continue; // the pebbles have fallen, and the motion is established
    nb++;
    energy += drum.kineticEnergy();
    nbContacts += drum.contacts.size();
    vec2r c = drum.center();
    slope += atan2(c.x, -c.y);
    // Check the answers that are given during the simulation
    for (size_t i = 0; i < drum.grains.size(); i++)
      for (size_t j = i + 1; j < drum.grains.size(); j++) {
        Pair p;
        p.d     = rotated(drum.grains[j].pos - drum.grains[i].pos, -drum.grains[i].angle);
        p.theta = drum.grains[j].angle - drum.grains[i].angle;
        if (norm(p.d) > 2.0 * Pebble::farthest) continue;
        const double exact = p.exactNormal(), found = solver(p);
        const bool touching = p.gap(exact) < 0.0;
        missed += touching && p.gap(found) >= 0.0;
        ghosts += !touching && p.gap(found) < 0.0;
        if (touching) {
          nbReal++;
          angleError += difference(exact, found);
          overlap = std::max(overlap, -p.gap(exact));
        }
      }
  }
  if (film) *film << "]},\n";
  printf("\nSimulation with %s: %ld normals in %.0f s\n", name, drum.nbPairs, secondsSince(start));
  printf("  inclination of the heap %.1f deg, kinetic energy %.0f, contacts %.0f, biggest overlap %.3f\n",
         slope / nb * 180.0 / M_PI, energy / nb, nbContacts / nb, overlap);
  printf("  among %ld contacts: error on the normal %.2f deg, missed %ld, false %ld\n", nbReal,
         angleError / nbReal * 180.0 / M_PI, missed, ghosts);
}

// ============================================================================================

int main(int argc, char **argv) {
  const int nbLessons = (argc > 1) ? std::max(100000, atoi(argv[1])) : 5000000;

  // =============== STEP 3. Create the network ===============
  srand(1);
  const unsigned nbHidden = 32;
  Neuron::setActivation("tanh", HIDDEN_LAYERS); // smooth, as the function to be learned
  Neuron::setActivation("none", OUTPUT_LAYER);
  Neuron::setMomentum(0.0);
  Neuron::setWeightinitialization(2.0 * sqrt(3.0 / nbHidden), 0.5);
  DANN net({4, nbHidden, nbHidden, 2});

  // =============== STEP 4. Learn. A new problem each time: it can't learn the answers by heart ===============
  std::vector<std::pair<Pair, double>> exam(2000);
  for (auto &e : exam) e.first = randomPair(e.second);

  std::vector<std::pair<int, double>> curve;
  std::vector<std::pair<int, DANN>> album; // the network at different ages, for the viewer
  album.push_back(std::make_pair(0, net));
  auto start     = Clock::now();
  double nextLog = 100.0;
  printf("lessons   mean error on the normal\n");
  for (int lesson = 1; lesson <= nbLessons; lesson++) {
    Neuron::setLearningRate(0.05 * (1.0 - 0.98 * lesson / nbLessons));
    double normal;
    Pair p = randomPair(normal);
    net.feedForward(inputsOf(p));
    net.backProp({cos(normal), sin(normal)});

    if (lesson >= nextLog || lesson == nbLessons) {
      curve.push_back(std::make_pair(lesson, meanErrorInDegrees(net, exam)));
      nextLog *= pow(10.0, 0.2);
      if (curve.size() % 5 == 1 || lesson == nbLessons) printf("%7d   %6.2f deg\n", lesson, curve.back().second);
    }
    if (lesson == 1000 || lesson == 30000) album.push_back(std::make_pair(lesson, net));
  }
  album.push_back(std::make_pair(nbLessons, net));
  printf("(%.0f s)\n", secondsSince(start));

  compare(net); // STEP 5

  // =============== Output for viewer.html ===============
  std::ofstream file("data.js");
  file.precision(4);
  file << "const DATA = {\nshape: [1," << Pebble::e1 << ',' << Pebble::e2 << ',' << Pebble::e3 << "],\ncurve: [";
  for (auto &c : curve) file << '[' << c.first << ',' << c.second << "],";
  file << "],\nages: [";
  for (auto &a : album) file << a.first << ',';
  file << "],\npairs: ["; // a pebble that turns around another one
  const int nbFrames = 400;
  for (int i = 0; i < nbFrames; i++) {
    const double u = 2.0 * M_PI * i / nbFrames;
    const double a = u, gap = 0.25 * (1.0 - cos(5.0 * u)); // it touches 5 times
    Pair p = makePair(a, -2.0 * u + 1.0, gap);
    file << '[' << p.d.x << ',' << p.d.y << ',' << p.theta << ',' << a;
    for (auto &n : album) file << ',' << guess(n.second, p);
    file << "],";
  }
  file << "],\n";

  // STEP 6
  simulate("the neural network", [&](const Pair &p) { return guess(net, p); }, &file);
  simulate("the exact search", [](const Pair &p) { return p.exactNormal(); }, nullptr);
  file << "};\n";
  printf("\nNow, open viewer.html in a web browser\n");
  return 0;
}
