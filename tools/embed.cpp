// embed.cpp - puts files into the program, so that 3GZ is one file with everything inside.
// A small tool for the build only. It writes one C++ file with the bytes of all the given files.
//
// How to call it:
//
//   embed OUT.cpp NAME=FILE ... --examples NAME=FILE ...
//
// Before --examples: the parts of the report. engine/report.cpp asks for exactly these names:
//   base.js guide.js explain.js charts.js pack.js report.js report.css                       report/NAME
//   OFL.txt a-400-normal.woff2 a-700-normal.woff2 m-400.woff2                                report/fonts/NAME
//   icon.svg icon.png                                                                        report/NAME
// After --examples: the example genomes, in the order in which the window shows them:
//   Bsubtilis_168.fna.gz Bsubtilis_168_second_assembly.fna.gz Bsubtilis_natto_BEST195.fna.gz  examples/NAME
//
// OUT.cpp defines gz::embedded() (engine/embedded.hpp) and gz::exampleFiles() (engine/command.hpp).
// Compile it with the folder engine/ in the include path. It must be made again when one of the files changes.
// Exit code 0: done. Exit code 1: a file is missing or empty, and the reason is on stderr.
//
// The bytes are written as 64-bit numbers. Compilers read one number for 8 bytes much faster than 8 numbers,
// and MSVC does not allow a text of this length.
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <utility>
#include <vector>

namespace {

struct File { std::string name, bytes; };

std::string arrayOf(const std::string& bytes, std::size_t index) {
  std::string out = "const std::uint64_t file" + std::to_string(index) + "[] = {";
  for (std::size_t i = 0; i < bytes.size(); i += 8) {
    std::uint64_t word = 0;                              // the first byte is the lowest one
    for (std::size_t j = 0; j < 8 && i + j < bytes.size(); j++) word |= std::uint64_t(static_cast<unsigned char>(bytes[i + j])) << (8 * j);
    char text[24];
    std::snprintf(text, sizeof text, "0x%llx,", static_cast<unsigned long long>(word));
    out += i % 64 ? "" : "\n";
    out += text;
  }
  return out + "\n};\n";
}

}  // namespace

int main(int count, char** words) {
  if (count < 3) { std::cerr << "embed OUT.cpp NAME=FILE ... --examples NAME=FILE ...\n"; return 1; }
  std::vector<File> files;
  std::size_t firstExample = std::string::npos;
  for (int i = 2; i < count; i++) {
    const std::string word = words[i];
    if (word == "--examples") { firstExample = files.size(); continue; }
    const std::size_t equal = word.find('=');
    if (equal == std::string::npos) { std::cerr << "embed: " << word << " is not NAME=FILE\n"; return 1; }
    const std::string name = word.substr(0, equal), path = word.substr(equal + 1);
    if (name.empty() || name.find_first_of("\"\\") != std::string::npos) { std::cerr << "embed: " << word << " has no valid name\n"; return 1; }
    std::ifstream in(path, std::ios::binary);
    std::string bytes{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    if (!in || bytes.empty()) { std::cerr << "embed: cannot read " << path << ", or it is empty\n"; return 1; }
    files.push_back({name, std::move(bytes)});
  }
  if (firstExample == std::string::npos) firstExample = files.size();

  std::string out = "// Made by tools/embed.cpp. Do not change this file.\n#include <bit>\n#include <cstdint>\n#include <stdexcept>\n\n#include \"command.hpp\"\n#include \"embedded.hpp\"\n\n"
                    "static_assert(std::endian::native == std::endian::little, \"the bytes are stored low byte first\");\n\nnamespace {\n";
  for (std::size_t i = 0; i < files.size(); i++) out += arrayOf(files[i].bytes, i);
  out += "}  // namespace\n\nnamespace gz {\n\nstd::string_view embedded(std::string_view name) {\n";
  // A character pointer may look at any object, so the numbers can be read as bytes.
  const auto bytes = [&](std::size_t i, const char* type) {
    return "reinterpret_cast<const " + std::string(type) + "*>(file" + std::to_string(i) + "), " + std::to_string(files[i].bytes.size());
  };
  for (std::size_t i = 0; i < firstExample; i++) out += "  if (name == \"" + files[i].name + "\") return {" + bytes(i, "char") + "};\n";
  out += "  throw std::logic_error(\"this file is not inside 3GZ: \" + std::string(name));\n}\n\nstd::vector<ExampleFile> exampleFiles() {\n  return {\n";
  for (std::size_t i = firstExample; i < files.size(); i++) out += "    {\"" + files[i].name + "\", " + bytes(i, "unsigned char") + "},\n";
  out += "  };\n}\n\n}  // namespace gz\n";

  std::ofstream to(words[1], std::ios::binary);
  to << out;
  to.close();
  if (!to) { std::cerr << "embed: cannot write " << words[1] << "\n"; return 1; }
  return 0;
}
