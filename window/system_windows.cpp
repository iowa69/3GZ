// system_windows.cpp - Windows. See system.hpp.
#ifdef _WIN32
#include "system.hpp"

#include <cstdio>

#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <objbase.h>
#include <shellapi.h>
#include <shlobj.h>

namespace gz {

const char* const SYSTEM_NAME = "Windows";

namespace {

std::string utf8(const wchar_t* wide) {
  const int size = WideCharToMultiByte(CP_UTF8, 0, wide, -1, nullptr, 0, nullptr, nullptr);
  if (size <= 1) return {};
  std::string out(std::size_t(size), '\0');
  WideCharToMultiByte(CP_UTF8, 0, wide, -1, out.data(), size, nullptr, nullptr);
  out.pop_back();                                        // the zero at the end
  return out;
}

// True if the output goes to a file, to another program or to a console that this process can already use.
bool isOpen(DWORD which) {
  const HANDLE handle = GetStdHandle(which);
  return handle != nullptr && handle != INVALID_HANDLE_VALUE && GetFileType(handle) != FILE_TYPE_UNKNOWN;
}

}  // namespace

std::vector<std::string> programArguments(int, char**) {
  std::vector<std::string> out;
  int count = 0;
  wchar_t** words = CommandLineToArgvW(GetCommandLineW(), &count);
  if (!words) return out;
  for (int i = 1; i < count; i++) out.push_back(utf8(words[i]));
  LocalFree(words);
  return out;
}

// The desktop gives a program no console and no open output.
bool startedFromDesktop() {
  if (isOpen(STD_OUTPUT_HANDLE) || isOpen(STD_ERROR_HANDLE)) return false;
  if (AttachConsole(ATTACH_PARENT_PROCESS)) { FreeConsole(); return false; }
  return true;
}

Console::Console() {
  const bool output = isOpen(STD_OUTPUT_HANDLE), errors = isOpen(STD_ERROR_HANDLE);
  if (AttachConsole(ATTACH_PARENT_PROCESS)) {
    std::FILE* file = nullptr;
    if (!output) freopen_s(&file, "CONOUT$", "w", stdout);
    if (!errors) freopen_s(&file, "CONOUT$", "w", stderr);
  }
  codePage = GetConsoleOutputCP();                       // 0 = there is no console
  if (codePage) SetConsoleOutputCP(CP_UTF8);
}

Console::~Console() {
  std::fflush(stdout);
  std::fflush(stderr);
  if (codePage) SetConsoleOutputCP(codePage);
}

void keepMemorySmall() {}
void returnMemory() {}

bool openInBrowser(const std::filesystem::path& file) {
  const HINSTANCE answer = ShellExecuteW(nullptr, L"open", file.c_str(), nullptr, nullptr, SW_SHOWNORMAL);
  return reinterpret_cast<INT_PTR>(answer) > 32;         // Windows gives a number up to 32 for an error
}

std::filesystem::path documentsFolder() {
  wchar_t* found = nullptr;
  std::filesystem::path out;
  if (SUCCEEDED(SHGetKnownFolderPath(FOLDERID_Documents, 0, nullptr, &found)) && found) out = found;
  CoTaskMemFree(found);
  return out;
}

}  // namespace gz
#endif
