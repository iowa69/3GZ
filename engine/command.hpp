// command.hpp - 3GZ without a window: the command line. docs/CONTRACT.md describes it.
#pragma once
#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

#include "engine.hpp"

namespace gz {

// Runs one command. Arguments are UTF-8, without the name of the program. Results go to files and to standard output,
// messages to standard error. Returns the exit code: 0 = done, 2 = the input was refused, 3 = an unexpected problem.
int runCommand(const std::vector<std::string>& utf8Arguments);

// The example genomes are inside the program. The build makes the file that defines this function.
struct ExampleFile { const char* name; const unsigned char* data; std::size_t size; };
std::vector<ExampleFile> exampleFiles();

// Writes the example genomes into a folder that exists, and returns them as input for compareGenomes().
std::vector<Input> writeExamples(const std::filesystem::path& folder);

// Writes a complete file or nothing: first under a temporary name, then with its real name.
// Throws InputError "NAME: this file cannot be written (reason)."
void saveFile(const std::filesystem::path& file, const std::string& text);

std::string timeNow();                                   // local time, "2026-12-28 12:03": the date on a report

}  // namespace gz
