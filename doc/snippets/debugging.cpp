#include "gitTools.hpp"
#include "stackTracer.hpp"
#include <iostream>

int main() {
  StackTracer::initSignals(); // prints the stack in case of a crash (segmentation fault...)

  // Keep a trace of the version of the sources in the output files
  std::string version = gitTools::getGitTag("../../../..");
  std::cout << (version != "unknown" ? "version found" : "not a git folder") << '\n';

  std::cout << StackTracer::StackTrace().substr(0, 12) << '\n'; // can be called at any time
  return 0;
}
