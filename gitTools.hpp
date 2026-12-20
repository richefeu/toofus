// STATUS: [ ] STABLE  [ ] EXPERIMENTAL  [x] DRAFT

#ifndef GIT_TOOLS_HPP
#define GIT_TOOLS_HPP

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

class gitTools {
public:
  static std::string getGitTag(const std::string &folderPath) {
    std::string headFilePath = folderPath + "/.git/HEAD";
    std::ifstream gitHeadFile(headFilePath);
    if (!gitHeadFile.is_open()) { return "unknown"; }

    std::string ref;
    std::getline(gitHeadFile, ref);

    if (ref.substr(0, 5) == "ref: ") {
      std::string refPath     = ref.substr(5);
      std::string tagFilePath = folderPath + "/.git/" + refPath;
      std::ifstream gitTagFile(tagFilePath);
      if (!gitTagFile.is_open()) { return "unknown"; }

      std::string tag;
      std::getline(gitTagFile, tag);

      // Check if the tag is an annotated tag
      std::string objectPath = folderPath + "/.git/refs/tags/" + tag;
      std::ifstream tagObjectFile(objectPath);
      if (tagObjectFile.is_open()) {
        std::string annotation;
        std::string line;
        bool foundAnnotation = false;

        while (std::getline(tagObjectFile, line)) {
          if (line.empty()) {
            foundAnnotation = true;
          } else if (foundAnnotation) {
            annotation += line + "\n";
          }
        }

        tagObjectFile.close();

        if (!annotation.empty()) {
          // Remove trailing newline character
          annotation.pop_back();
          return annotation;
        }
      }

      return tag;
    }

    return ref;
  }
};

#endif /* end of include guard: GIT_TOOLS_HPP */

#if 0

int main(int argc, char const *argv[]) {
  std::string tag = gitTools::getGitTag("./");
  std::cout << "tag = " << tag << '\n';
  return 0;
}

#endif
