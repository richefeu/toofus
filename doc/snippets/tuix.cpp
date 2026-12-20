#include "toofus-gate/tuix/tuix.hpp"

int main() {
  tuix::print_section("a section", 40);

  tuix::table t;
  t.set_headers({"name", "value"}).add_row({"kn", "1e6"}).add_row({"mu", "0.5"});
  t.set_column_alignment(1, tuix::align::right);
  std::cout << t << '\n';

  tuix::box b("some text in a box", 30);
  b.set_title("title");
  std::cout << b << '\n';

  tuix::nested_list list;
  auto &item = list.add("first");
  item.add("child");
  list.add("second");
  list.print();

  std::cout << tuix::progress_bar(20).render(0.4) << '\n'; // from 0 to 1
  tuix::logger log(tuix::log_level::info);
  log.warning("be careful");
  return 0;
}
