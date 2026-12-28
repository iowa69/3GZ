// system_unix.cpp - macOS and Linux. See system.hpp.
#ifndef _WIN32
#include "system.hpp"

#include <FL/filename.H>

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <system_error>
#ifdef __GLIBC__
#include <malloc.h>
#endif

namespace gz {

#ifdef __APPLE__
const char* const SYSTEM_NAME = "macOS";
#else
const char* const SYSTEM_NAME = "Linux";
#endif

std::vector<std::string> programArguments(int count, char** words) {
  std::vector<std::string> out;
  for (int i = 1; i < count; i++) out.emplace_back(words[i]);
  return out;
}

// macOS sends dropped files as an event, not as arguments. On Linux, a menu entry must use the option: 3GZ --window %F
bool startedFromDesktop() { return false; }

Console::Console() = default;
Console::~Console() { static_cast<void>(codePage); }     // nothing to restore

namespace {

bool isFolder(const std::filesystem::path& path) { std::error_code problem; return std::filesystem::is_directory(path, problem); }

#ifndef __APPLE__
// On Linux the folder can have a name in the language of the user: XDG_DOCUMENTS_DIR="$HOME/Dokumente"
std::filesystem::path documentsOfDesktop(const std::filesystem::path& home) {
  const char* settings = std::getenv("XDG_CONFIG_HOME");
  std::ifstream in((settings && *settings ? std::filesystem::path(settings) : home / ".config") / "user-dirs.dirs");
  const std::string name = "XDG_DOCUMENTS_DIR=\"", start = "$HOME/";
  for (std::string line; std::getline(in, line);) {
    const std::size_t end = line.rfind('"');
    if (line.rfind(name, 0) != 0 || end < name.size()) continue;
    const std::string value = line.substr(name.size(), end - name.size());
    if (value.rfind(start, 0) == 0) return home / value.substr(start.size());
    if (!value.empty() && value[0] == '/') return value;
  }
  return {};
}
#endif

}  // namespace

// The C library of Linux keeps the freed memory of each thread, and malloc_trim() does not reach all of it. So 3GZ would grow
// with each comparison, to more than 400 MB. With a fixed limit, each block of 1 MB or more goes back as soon as it is free.
void keepMemorySmall() {
#ifdef __GLIBC__
  mallopt(M_MMAP_THRESHOLD, 1 << 20);
#endif
}

void returnMemory() {
#ifdef __GLIBC__
  malloc_trim(0);
#endif
}

// The browser gets an address: file:///home/me/my%20report.html. Everything except simple letters is written as %XX.
bool openInBrowser(const std::filesystem::path& file) {
  std::error_code problem;
  std::string address = "file://";
  for (const char letter : std::filesystem::absolute(file, problem).string()) {
    const auto c = static_cast<unsigned char>(letter);
    const bool simple = (c >= '0' && c <= '9') || (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '/' || c == '-' || c == '_' || c == '.';
    char code[4];
    std::snprintf(code, sizeof code, "%%%02X", unsigned(c));
    if (simple) address += letter; else address += code;
  }
  return fl_open_uri(address.c_str()) != 0;
}

std::filesystem::path documentsFolder() {
  const char* value = std::getenv("HOME");
  if (!value || !*value) return {};
  const std::filesystem::path home = value;
#ifndef __APPLE__
  const std::filesystem::path chosen = documentsOfDesktop(home);
  if (!chosen.empty() && isFolder(chosen)) return chosen;
#endif
  return isFolder(home / "Documents") ? home / "Documents" : home;
}

}  // namespace gz
#endif
