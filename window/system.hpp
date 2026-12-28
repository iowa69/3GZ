// system.hpp - the few things that Windows does in another way than macOS and Linux.
#pragma once
#include <filesystem>
#include <string>
#include <vector>

namespace gz {

extern const char* const SYSTEM_NAME;                    // "Windows", "macOS" or "Linux", for an error report

std::vector<std::string> programArguments(int count, char** words);   // without the name of the program, always as UTF-8

// True if 3GZ was started from the desktop, for example with files dropped on its icon. Then nobody can read printed text.
bool startedFromDesktop();

// Windows: a window program has no console. While this object exists, printed text goes to the console that started 3GZ.
// Text that is redirected to a file or to another program goes there, as usual.
class Console {
 public:
  Console();
  ~Console();
  Console(const Console&) = delete;
  Console& operator=(const Console&) = delete;
 private:
  unsigned codePage = 0;                                 // the setting of the console before 3GZ changed it
};

bool openInBrowser(const std::filesystem::path& file);   // with the program that the user has chosen for .html files
std::filesystem::path documentsFolder();                 // the folder for the documents of the user; empty if unknown

// Memory that 3GZ does not need any more goes back to the system, where this does not happen by itself.
void keepMemorySmall();                                  // for large blocks. Call this once, before the first comparison
void returnMemory();                                     // for all the small ones, after a comparison

// Text is UTF-8 everywhere in 3GZ. Windows stores file names in another way.
inline std::filesystem::path pathOf(const std::string& utf8) { return std::filesystem::path(std::u8string(utf8.begin(), utf8.end())); }
inline std::string textOf(const std::filesystem::path& path) { const std::u8string text = path.u8string(); return std::string(text.begin(), text.end()); }

}  // namespace gz
