// TUTORIAL 2: a network that learns BY ITSELF to swing up a pole and to keep it in balance.
//
// Nobody tells the network what to do. It can only push a cart to the left, to the right, or do nothing, and it gets a
// reward that is high when the pole is upright. This is "reinforcement learning" (Q-learning).
//
// The question asked to the network is:  in this state, how much reward will I get in the future if I push to the left?
// to the right? if I do nothing?  These 3 numbers are called Q. Then, playing is easy: choose the biggest one.
//
// Build and run:  make run2   (about 30 seconds), then open viewer.html
// Usage:          ./2_cartpole [seed] [number of attempts]

#include "CartPole.hpp"
#include "DeepNeuralNetwork.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <random>
#include <string>

// =============== STEP 1. Describe the problem with numbers ===============

// What the network sees. All the values are more or less between -1 and 1.
// The angle is given by its cosine and sine, so that nothing jumps after a full turn.
std::vector<double> inputsOf(const CartPole &s) {
  return {s.x / CartPole::railHalfLength, s.v / 3.0, cos(s.theta), sin(s.theta), s.omega / 6.0};
}

// What it can do
const double FORCES[3] = {-10.0, 0.0, 10.0}; // N

// What we want: 1 if the pole is upright and the cart at the center, 0 if it is hanging.
// This is the only information about the goal in the whole program!
double rewardOf(const CartPole &s) {
  double r = s.x / CartPole::railHalfLength;
  return 0.5 * (1.0 + cos(s.theta)) * (1.0 - 0.5 * r * r);
}

// =============== STEP 2. Play with a network ===============

int bestAction(const std::vector<double> &Q) {
  return (int)(std::max_element(Q.begin(), Q.end()) - Q.begin());
}

std::vector<double> ask(DANN &net, const CartPole &s) {
  std::vector<double> Q;
  net.feedForward(inputsOf(s));
  net.getResults(Q);
  return Q;
}

struct Frame {
  CartPole s;
  double force, kick;
};

// Play 'duration' seconds. Optionally, somebody hits the pole: its angular velocity suddenly changes
std::vector<Frame> play(DANN &net, CartPole s, double duration, double kick = 0.0) {
  std::vector<Frame> film;
  const int nb = (int)(duration / CartPole::dt);
  for (int k = 0; k < nb; k++) {
    double hit = 0.0;
    if (kick != 0.0 && k >= 150 && k % 75 == 0) hit = (k % 150 == 0) ? kick : -kick; // every 3 s, after 6 s
    s.omega += hit;
    double force = FORCES[bestAction(ask(net, s))];
    film.push_back({s, force, hit});
    if (!s.move(force)) break; // out of the rail: it's over
  }
  return film;
}

// Percentage of the time spent upright (less than 12 degrees), between 6 s and 12 s
double scoreOf(DANN &net, const CartPole &start) {
  std::vector<Frame> film = play(net, start, 12.0);
  int upright             = 0;
  for (size_t k = 150; k < film.size(); k++) upright += (cos(film[k].s.theta) > cos(12.0 * M_PI / 180.0));
  return 100.0 * upright / 150.0;
}

// =============== STEP 3. Remember what happened ===============

struct Memory {
  CartPole before;
  int action;
  double reward;
  CartPole after;
  bool lost; // the cart left the rail
};

// What is true on the left is true on the right: each memory is worth two
Memory mirrored(Memory m) {
  m.action = 2 - m.action;
  for (CartPole *s : {&m.before, &m.after}) {
    s->x     = -s->x;
    s->v     = -s->v;
    s->theta = -s->theta;
    s->omega = -s->omega;
  }
  return m;
}

// =============== STEP 4. Learn from a memory ===============

// The value of an action is the reward that has just been received + the value of the best thing to do next:
//       Q(before, action) = reward + discount * max Q(after, .)
// So the network is trained with its own predictions. That's the magic, and also why it can be unstable. The remedy is
// a second network, 'frozen', that is a copy of the first one made from time to time. It gives the values of 'after'.
void learn(DANN &net, DANN &frozen, const Memory &m) {
  const double discount = 0.98; // a reward in 2 seconds (50 decisions) is worth 0.98^50 = 36% of an immediate one
  const double scale    = 0.1;  // so that the values of Q are not too big (here, between 0 and 5)

  double wanted = scale * m.reward;
  if (!m.lost) wanted += discount * ask(frozen, m.after)[bestAction(ask(net, m.after))];

  // Only the value of the action that was done is corrected. For the others, target = output: no error, no change.
  // And the correction is limited, so that one surprising memory doesn't destroy the rest.
  std::vector<double> target = ask(net, m.before); // this feedForward has to be the last one before backProp
  double error               = wanted - target[m.action];
  target[m.action] += std::max(-1.0, std::min(1.0, error));
  net.backProp(target);
}

// =============== Output for viewer.html ===============

struct Film {
  std::string title, comment;
  std::vector<Frame> frames;
};

void writeViewerData(const char *name, const std::vector<Film> &films, const std::vector<std::pair<int, double>> &curve,
                     DANN &net) {
  std::ofstream file(name);
  file.precision(4);
  file << "const DATA = {\ndt: " << CartPole::dt << ", rail: " << CartPole::railHalfLength << ",\ncurve: [";
  for (auto &p : curve) file << '[' << p.first << ',' << p.second << "],";
  file << "],\nfilms: [\n";
  for (const Film &f : films) {
    file << "{title: \"" << f.title << "\", comment: \"" << f.comment << "\", length: " << f.frames[0].s.poleLength
         << ", frames: [";
    for (const Frame &k : f.frames)
      file << '[' << k.s.x << ',' << k.s.theta << ',' << k.s.omega << ',' << k.force << ',' << k.kick << "],";
    file << "]},\n";
  }
  // What the network thinks of each situation, with the cart at rest at the center
  const int n        = 61;
  const double wmax  = 10.0;
  file << "],\nmap: {n: " << n << ", wmax: " << wmax << ", values: [";
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      CartPole s;
      s.theta               = M_PI * (2.0 * j / (n - 1) - 1.0);
      s.omega               = wmax * (2.0 * i / (n - 1) - 1.0);
      std::vector<double> Q = ask(net, s);
      file << Q[bestAction(Q)] << ',';
    }
  file << "]}\n};\n";
}

int main(int argc, char **argv) {
  const int seed       = (argc > 1) ? atoi(argv[1]) : 1;
  const int nbAttempts = (argc > 2) ? std::max(100, atoi(argv[2])) : 3000;
  auto startTime       = std::chrono::steady_clock::now();

  srand(seed);            // for the initial weights
  std::mt19937 gen(seed); // for all the rest
  std::uniform_real_distribution<double> U(0.0, 1.0);

  // =============== STEP 5. Create the network ===============
  const unsigned nbHidden = 32;
  Neuron::setActivation("LReLU", HIDDEN_LAYERS);
  Neuron::setActivation("none", OUTPUT_LAYER);
  Neuron::setMomentum(0.0);
  // Weights between -r and r. With r = sqrt(3 / n), the signals keep the same amplitude from a layer to the next one
  Neuron::setWeightinitialization(2.0 * sqrt(3.0 / nbHidden), 0.5);

  DANN net({5, nbHidden, nbHidden, 3}); // 5 numbers to describe the state, 3 possible actions
  DANN frozen = net;
  DANN best   = net;

  // =============== STEP 6. Try, fail, and learn ===============
  const size_t memoryMax  = 100000;
  const int lessonsByMove = 8;
  std::vector<Memory> memories;
  std::vector<std::pair<int, double>> curve;
  std::vector<Film> films;
  double bestScore = -1.0;
  long nbLessons   = 0;

  const CartPole hanging; // at rest, the pole is hanging
  films.push_back({"Before training", "The weights are random numbers.", play(net, hanging, 12.0)});

  printf("attempt   time upright\n");
  for (int attempt = 1; attempt <= nbAttempts; attempt++) {
    // Curiosity: at the beginning, it does anything. Then it trusts itself more and more, but never totally
    double curiosity = std::max(0.05, 1.0 - attempt / (0.4 * nbAttempts));
    Neuron::setLearningRate(0.01 * (1.0 - 0.9 * attempt / nbAttempts));

    CartPole s;
    s.x     = 2.0 * U(gen) - 1.0;
    s.theta = M_PI + (attempt % 2 ? 0.4 : 2.0 * M_PI) * (U(gen) - 0.5); // half of the attempts start from anywhere
    s.omega = U(gen) - 0.5;

    for (int k = 0; k < 250; k++) { // 10 seconds
      Memory m;
      m.before = s;
      m.action = (U(gen) < curiosity) ? (int)(gen() % 3) : bestAction(ask(net, s));
      m.lost   = !s.move(FORCES[m.action]);
      m.after  = s;
      m.reward = rewardOf(s);

      if (memories.size() < memoryMax) memories.push_back(m);
      else memories[gen() % memoryMax] = m;

      // Learn from memories taken at random, rather than from what has just happened: otherwise it would forget the past
      if (memories.size() > 1000) {
        for (int i = 0; i < lessonsByMove; i++) {
          const Memory &old = memories[gen() % memories.size()];
          learn(net, frozen, (gen() & 1) ? mirrored(old) : old);
          if (++nbLessons % 5000 == 0) frozen = net;
        }
      }
      if (m.lost) break;
    }

    // An exam from time to time (without curiosity nor learning). The best network is kept
    if (attempt % (nbAttempts / 50) == 0) {
      double score = 0.0;
      for (double angle : {M_PI, M_PI - 0.5, M_PI + 1.0, 0.3}) {
        CartPole start;
        start.theta = angle;
        score += 0.25 * scoreOf(net, start);
      }
      curve.push_back(std::make_pair(attempt, score));
      if (score >= bestScore) {
        bestScore = score;
        best      = net;
      }
      if (attempt % (nbAttempts / 10) == 0) printf("%7d   %5.1f %%\n", attempt, score);
      for (int step : {10, 20, 30}) { // keep some films for the viewer
        if (attempt == nbAttempts * step / 100) {
          films.push_back({"After " + std::to_string(attempt) + " attempts", "Still learning.", play(net, hanging, 12.0)});
        }
      }
    }
  }
  double duration = std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count();
  printf("\n%ld lessons in %.0f s\n", nbLessons, duration);

  // =============== STEP 7. Check, with situations that were not used to choose the network ===============
  auto exam = [&](const char *name, double length, double mass) {
    std::mt19937 other(12345);
    int success = 0;
    for (int i = 0; i < 500; i++) {
      CartPole start;
      start.poleLength = length;
      start.poleMass   = mass;
      start.x          = 2.0 * U(other) - 1.0;
      start.theta      = 2.0 * M_PI * U(other);
      start.omega      = 2.0 * U(other) - 1.0;
      success += (scoreOf(best, start) >= 99.0);
    }
    printf("%-42s %5.1f %%\n", name, success / 5.0);
  };
  printf("\nSuccess over 500 random starts (always upright after 6 s):\n");
  exam("  the pole used for the training", 1.0, 0.2);
  exam("  a pole 30% longer, never seen", 1.3, 0.2);
  exam("  a pole 30% shorter, never seen", 0.7, 0.2);
  exam("  a pole 2 times heavier, never seen", 1.0, 0.4);

  films.push_back({"Trained", "The best network. It had to discover that the pole must be swung first.",
                   play(best, hanging, 12.0)});
  films.push_back({"Trained, and disturbed", "Somebody hits the pole every 3 seconds. This was never seen in training.",
                   play(best, hanging, 24.0, 3.0)});
  CartPole longer;
  longer.poleLength = 1.3;
  films.push_back({"Trained, with another pole", "The pole is 30% longer than in training, and nobody told the network.",
                   play(best, longer, 12.0)});

  writeViewerData("data.js", films, curve, best);
  printf("\nNow, open viewer.html in a web browser\n");
  return 0;
}
