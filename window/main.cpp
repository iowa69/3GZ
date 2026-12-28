// main.cpp - without arguments 3GZ opens its window; with arguments it works in the terminal (see docs/CONTRACT.md).
#include <cstdio>
#include <cstdlib>
#include <exception>

#include "../engine/command.hpp"
#include "system.hpp"
#include "window.hpp"

using namespace gz;

namespace {

int start(int count, char** words) {
  std::vector<std::string> arguments = programArguments(count, words);
  const std::string first = arguments.empty() ? "" : arguments[0];
  if (first == "--window-test") {                        // tests/README.md: a test of the real window, for real computers
    const Console console;
    if (arguments.size() == 2) return testWindow(pathOf(arguments[1]));
    std::fputs("ERROR --window-test: please give one folder for the pictures.\n", stderr);
    return 2;
  }
  const bool window = arguments.empty() || first == "--window" || first.rfind("-psn_", 0) == 0   // old versions of macOS add -psn_...
                      || (first.rfind("--", 0) != 0 && startedFromDesktop());
  if (!window) {
    const Console console;
    return runCommand(arguments);
  }
#ifdef __linux__
  const char* x11 = std::getenv("DISPLAY");
  if (!x11 || !*x11) {
    std::fputs("ERROR 3GZ cannot open its window: there is no desktop here. In a terminal, use for example:\n  3GZ A.fna B.fna --html report.html\n", stderr);
    return 2;
  }
#endif
  std::vector<std::filesystem::path> files;
  for (const std::string& word : arguments) if (word.rfind("-", 0) != 0) files.push_back(pathOf(word));
  return openWindow(files);
}

}  // namespace

int main(int count, char** words) {
  try { return start(count, words); }
  catch (const std::exception& e) { std::fprintf(stderr, "ERROR 3GZ stopped because of an error inside 3GZ: %s\n", e.what()); return 3; }
}
