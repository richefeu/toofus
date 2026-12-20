#include "termInterf.hpp"

int main() {
  // A single menu: the arrow keys, then Enter
  TermMenu menu("Select a color", {"Red", "Green", "Blue"});
  int choice = menu.run(); // index of the choice
  std::cout << "choice: " << choice << '\n';

  Prompt<double> prompt("Time step?");
  double dt = prompt.run();
  std::cout << "dt = " << dt << '\n';

  // Several linked menus
  TermInterf app;
  app.addMenu("main", TermMenu("Main menu", {"Say hello", "Quit"}));
  app.addAction("hello", []() -> std::string {
    std::cout << "Hello!\n";
    return "main"; // what is next
  });
  app.addAction("quit", []() -> std::string { exit(0); });
  app.link("main", 0, "hello");
  app.link("main", 1, "quit");
  app.setStart("main");
  app.run();
  return 0;
}
