#include "toofus-gate/tclap/CmdLine.h"
#include <iostream>

int main(int argc, char *argv[]) {
  std::string name;
  bool verbose = false;
  std::vector<int> ids;

  try {
    TCLAP::CmdLine cmd("What the program does", ' ', "1.0");
    // flag, name, description, required?, default value, type shown in the help
    TCLAP::ValueArg<std::string> nameArg("n", "name", "Name of the case", true, "", "string", cmd);
    TCLAP::MultiArg<int> idArg("i", "id", "Can be given several times", false, "int", cmd);
    TCLAP::SwitchArg verboseArg("v", "verbose", "Print more", cmd, false);
    cmd.parse(argc, argv); // --help and --version are automatic
    name    = nameArg.getValue();
    ids     = idArg.getValue();
    verbose = verboseArg.getValue();
  } catch (TCLAP::ArgException &e) {
    std::cerr << "error: " << e.error() << " for argument " << e.argId() << '\n';
    return 1;
  }

  std::cout << name << ", " << ids.size() << " ids, verbose: " << verbose << '\n';
  return 0;
}
