#include "fileTool.hpp"
#include "ioDataTable.hpp"
#include "nextToken.hpp"
#include "stringManip.hpp"
#include <iostream>
#include <sstream>

int main() {
  // A table of numbers: T[column][line]
  std::ofstream("table.txt") << "# x, y\n1, 10\n2, 20\n3, 30\n";
  std::vector<std::vector<double>> T;
  loadDataTable("table.txt", T);
  std::cout << T.size() << " columns, the last y is " << T[1].back() << '\n';

  // Tokens, without the punctuation
  std::istringstream is("pos = (1, 2); name = \"two words\"");
  nextToken next(is);
  std::string token;
  for (next.getNext(token); !token.empty(); next.getNext(token)) std::cout << '[' << token << ']';
  std::cout << '\n';

  std::string s = "   some text  ";
  inplaceTrim(s);
  std::cout << '"' << s << "\" " << normalizeString("Éléments-Finis  2D") << '\n';

  std::cout << fileTool::GetFilePath("run/conf12.txt") << " | " << fileTool::GetFileName("run/conf12.txt") << " | "
            << fileTool::GetFileExt("run/conf12.txt") << '\n';
  fileTool::create_folder("results");
  return 0;
}
