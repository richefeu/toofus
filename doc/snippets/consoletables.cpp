#include "tabulate/tabulate.hpp"
#include "toofus-gate/CppConsoleTable/CppConsoleTable.hpp"
#include "toofus-gate/TextTable/TextTable.hpp"
#include <iostream>

int main() {
  // TextTable
  TextTable t('-', '|', '+');
  t.add("name");
  t.add("value");
  t.endOfRow();
  t.addRow(std::vector<std::string>{"kn", "1e6"});
  t.setAlignment(1, TextTable::Alignment::RIGHT);
  std::cout << t << '\n';

  // CppConsoleTable
  samilton::ConsoleTable c(1, 1, samilton::Alignment::centre); // paddings, alignment
  samilton::ConsoleTable::TableChars ascii; // the default characters are those of the Windows console
  ascii.topRight = ascii.topLeft = ascii.downRight = ascii.downLeft = '+';
  ascii.topSeparation = ascii.downSeparation = ascii.leftSeparation = ascii.rightSeparation = '+';
  ascii.centreSeparation = '+';
  ascii.topDownSimple    = '-';
  ascii.leftRightSimple  = '|';
  c.setTableChars(ascii);
  c[0][0] = "name";
  c[0][1] = "value";
  c[1][0] = "kn";
  c[1][1] = 1e6; // numbers are accepted
  std::cout << c << '\n';

  // tabulate
  tabulate::Table table;
  table.add_row({"name", "value"});
  table.add_row({"kn", "1e6"});
  table[0].format().font_align(tabulate::FontAlign::center).font_style({tabulate::FontStyle::bold});
  table.column(1).format().font_align(tabulate::FontAlign::right);
  std::cout << table << '\n';
  return 0;
}
