#include "toofus-gate/indicators/indicators.hpp"

int main() {
  using namespace indicators;
  ProgressBar bar{option::BarWidth{40},
                  option::Start{"["},
                  option::Fill{"="},
                  option::Lead{">"},
                  option::Remainder{" "},
                  option::End{"]"},
                  option::PostfixText{"computing"},
                  option::ShowElapsedTime{true},
                  option::ShowRemainingTime{true},
                  option::MaxProgress{50}};

  show_console_cursor(false);
  for (int i = 0; i < 50; i++) {
    std::this_thread::sleep_for(std::chrono::milliseconds(5)); // the work
    bar.tick();
  }
  show_console_cursor(true);
  return 0;
}
