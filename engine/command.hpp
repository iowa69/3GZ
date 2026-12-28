// command.hpp - 3GZ without a window: the command line. docs/CONTRACT.md describes it.
#pragma once
#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

#include "engine.hpp"

namespace gz {

// Runs one command. Arguments are UTF-8, without the name of the program. Results go to files and to standard output,
// messages to standard error. Returns the exit code: 0 = done, 2 = the input was refused, 3 = not enough memory or an
// unexpected problem, 130 = stopped with Ctrl+C. If the work ends early, no old result is changed, and no unfinished file is left.
int runCommand(const std::vector<std::string>& utf8Arguments);

// The example genomes are inside the program. The build makes the file that defines this function.
struct ExampleFile { const char* name; const unsigned char* data; std::size_t size; };
std::vector<ExampleFile> exampleFiles();

std::vector<Input> exampleInputs();                      // the example as input for compareGenomes(). It stays in memory

// Writes a complete file or nothing: first as NAME.3GZ-part, then with its real name.
// Throws InputError "NAME: this file cannot be written (reason)."
void saveFile(const std::filesystem::path& file, const std::string& text);

std::string timeNow();                                   // local time, "2026-12-28 12:03": the date on a report

}  // namespace gz
