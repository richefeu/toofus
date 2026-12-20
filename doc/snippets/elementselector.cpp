#include "ElementSelector.hpp"
#include "vec2.hpp"
#include <iostream>
#include <sstream>

struct Sample {
  std::vector<vec2r> pos;
};

int main() {
  Sample S;
  for (int i = 0; i < 10; i++) S.pos.push_back(vec2r(i, 0.5 * i));

  ElementSelector<Sample> sel;
  sel.ContainerSize = [](Sample *s) { return s->pos.size(); };
  sel.getXY         = [](Sample *s, size_t i, double &x, double &y) {
    x = s->pos[i].x;
    y = s->pos[i].y;
  };
  sel.actionForId   = [](Sample *, size_t i) { std::cout << ' ' << i; };
  sel.actionForNone = [](Sample *) { std::cout << " nothing"; };

  for (const char *command : {"ID 3", "LIST 3  1 5 7", "BOX 2 0 5 10", "NONE"}) {
    std::istringstream is(command); // typically, a line of a configuration file
    is >> sel;
    std::cout << command << " ->";
    sel.execute(&S);
    std::cout << '\n';
  }
  return 0;
}
