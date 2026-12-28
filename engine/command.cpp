// command.cpp - 3GZ without a window. See docs/CONTRACT.md.
#include "command.hpp"

#include <cerrno>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <new>
#include <set>
#include <system_error>

namespace gz {

namespace fs = std::filesystem;

namespace {

constexpr const char* HELP = R"(3GZ - Trio Genome Zoom. It compares two or three bacterial genome assemblies, and no more.

Use:  3GZ A.fna B.fna [C.fna] [options]

  A.fna, B.fna, C.fna     assembled genomes (FASTA). All input files can be plain or gzip (.gz)
  --reads-a FILE          reads of genome A (FASTQ). Use it again for a second file. Also --reads-b and --reads-c
  --example               compare the three example genomes that are inside 3GZ (Bacillus subtilis)

  --html FILE             the report: open it with a web browser
  --tsv PREFIX            tables: PREFIX.variants.tsv, .blocks.tsv, .segments.tsv, .proteins.tsv and .summary.tsv
  --vcf PREFIX            SNPs and indels in VCF format: PREFIX.AB.vcf, and PREFIX.AC.vcf and PREFIX.BC.vcf for three genomes
  --json FILE             all numbers in JSON format

  --threads N             use N threads, 1 to 256. The result is always the same. Without this option: all processor cores
  --quiet                 do not print the short answer
  --window [FILES]        open the window, with these files. Without any option or file, 3GZ also opens the window
  --help, --version       show this text, or the version

Example:  3GZ first.fna second.fna.gz --html report.html --tsv result
)";

fs::path pathOf(const std::string& utf8) { return fs::path(std::u8string(utf8.begin(), utf8.end())); }
std::string textOf(const fs::path& path) { const std::u8string text = path.u8string(); return std::string(text.begin(), text.end()); }

std::string reasonOf(int code) {
  switch (code) {
#ifdef _WIN32
    case EACCES: case EPERM: return "no permission, or the file is open in another program";
#else
    case EACCES: case EPERM: return "no permission";
#endif
    case EROFS: return "the disk is read-only";
    case EISDIR: return "it is a folder";
    case ENOSPC: return "the disk is full";
    case 0: return "the system gives no reason";
    default: return std::generic_category().message(code);
  }
}

struct Output { fs::path file; std::function<std::string(const Comparison&)> make; };

struct Command {
  std::vector<Input> inputs;
  std::vector<Output> outputs;
  int threads = 0;                                       // 0 = all processor cores
  bool example = false, quiet = false, help = false, version = false;
};

Command readArguments(const std::vector<std::string>& words) {
  Command out;
  std::vector<std::string> fasta, reads[3];
  std::string json, html, tsv, vcf;
  for (std::size_t i = 0; i < words.size(); i++) {
    const std::string& word = words[i];
    const auto next = [&](const char* what) -> const std::string& {
      if (i + 1 == words.size() || words[i + 1].starts_with("--")) throw InputError(word + ": a " + what + " must follow this option.");
      return words[++i];
    };
    if (word == "--reads-a" || word == "--reads-b" || word == "--reads-c") reads[word.back() - 'a'].push_back(next("file name"));
    else if (word == "--json") json = next("file name");
    else if (word == "--html") html = next("file name");
    else if (word == "--tsv") tsv = next("file name");
    else if (word == "--vcf") vcf = next("file name");
    else if (word == "--threads") {
      const std::string& number = next("number");
      const bool digits = number.size() <= 3 && number.find_first_not_of("0123456789") == std::string::npos;
      out.threads = digits ? std::atoi(number.c_str()) : 0;
      if (out.threads < 1 || out.threads > 256) throw InputError("--threads: please give a number from 1 to 256.");
    }
    else if (word == "--quiet") out.quiet = true;
    else if (word == "--example") out.example = true;
    else if (word == "--help") out.help = true;
    else if (word == "--version") out.version = true;
    else if (word.starts_with("--")) throw InputError(word + ": this option does not exist.");
    else fasta.push_back(word);
  }
  if (out.help || out.version) return out;

  const bool anyReads = !reads[0].empty() || !reads[1].empty() || !reads[2].empty();
  if (out.example && (anyReads || !fasta.empty())) throw InputError("--example: the example has its own genomes. Please do not give other files.");
  if (fasta.size() < 2 && anyReads) throw InputError("Reads (FASTQ) alone are not enough. Please give two assembled genomes (FASTA) first. Reads are optional extra evidence.");
  for (const std::string& file : fasta) out.inputs.push_back({pathOf(file), {}});
  for (std::size_t i = 0; i < 3; i++) {
    const std::string option = std::string("--reads-") + "abc"[i];
    if (!reads[i].empty() && i >= fasta.size()) throw InputError(option + ": there is no genome " + "ABC"[i] + ". You gave " + std::to_string(fasta.size()) + " assemblies.");
    std::set<fs::path> different;
    for (const std::string& file : reads[i]) {
      out.inputs[i].reads.push_back(pathOf(file));
      if (!different.insert(fs::absolute(pathOf(file)).lexically_normal()).second) throw InputError(option + ": the same reads file is given twice. This would double the depth.");
    }
  }

  const auto add = [&](const std::string& name, std::function<std::string(const Comparison&)> make) { out.outputs.push_back({pathOf(name), std::move(make)}); };
  if (!json.empty()) add(json, [](const Comparison& c) { return resultsJson(c) + "\n"; });
  if (!html.empty()) add(html, [](const Comparison& c) { return reportHtml(c, timeNow()); });
  if (!tsv.empty()) { add(tsv + ".variants.tsv", variantsTsv); add(tsv + ".blocks.tsv", blocksTsv); add(tsv + ".segments.tsv", segmentsTsv); add(tsv + ".proteins.tsv", proteinsTsv); add(tsv + ".summary.tsv", summaryTsv); }
  if (!vcf.empty()) {
    const char* const names[] = {"AB", "AC", "BC"};
    for (std::size_t i = 0; i < (out.example || fasta.size() == 3 ? 3u : 1u); i++) add(vcf + "." + names[i] + ".vcf", [i](const Comparison& c) { return variantsVcf(c, i); });
  }
  std::set<fs::path> different;
  for (const Output& output : out.outputs) {             // find a wrong name now, not after the work
    const fs::path folder = output.file.has_parent_path() ? output.file.parent_path() : fs::path(".");
    std::error_code problem;
    if (!fs::is_directory(folder, problem)) throw InputError(textOf(folder) + ": this output folder does not exist.");
    const bool device = fs::exists(output.file, problem) && !fs::is_regular_file(output.file, problem);      // for example /dev/null
    if (!device && !different.insert(fs::absolute(output.file).lexically_normal()).second) throw InputError(textOf(output.file) + ": this name is given for two different results.");
    for (const Input& input : out.inputs) {
      bool same = fs::equivalent(output.file, input.fasta, problem);
      for (const fs::path& file : input.reads) same = same || fs::equivalent(output.file, file, problem);
      if (same) throw InputError(textOf(output.file) + ": this is one of your input files. Please choose another name for the result.");
    }
  }
  return out;
}

// A new empty folder for temporary files. It is deleted at the end.
struct TemporaryFolder {
  fs::path path;
  TemporaryFolder() {
    std::error_code none;
    const fs::path parent = fs::temp_directory_path(none);
    if (none) throw InputError("3GZ cannot find the folder for temporary files of this computer. Please give your own genome files instead of --example.");
    for (int i = 1; i < 10000; i++) {
      path = parent / ("3GZ-example-" + std::to_string(i));
      std::error_code problem;
      if (fs::create_directory(path, problem)) return;   // false: the folder exists, and belongs to another run
    }
    throw InputError(textOf(parent) + ": 3GZ cannot make a folder for temporary files here.");
  }
  ~TemporaryFolder() { std::error_code problem; fs::remove_all(path, problem); }
  TemporaryFolder(const TemporaryFolder&) = delete;
  TemporaryFolder& operator=(const TemporaryFolder&) = delete;
};

void printAnswer(const Comparison& c) {
  const auto count = [](const PairResult& p, int value) { return p.alignable() ? std::to_string(value) : "-"; };
  for (const PairResult& p : c.pairs)
    std::cout << p.name << ' ' << p.mode << ": ANI " << (p.ani ? fixed(*p.ani, 4) : "not reported") << ", aligned " << fixed(100 * p.afA, 2) << "% / " << fixed(100 * p.afB, 2)
              << "%, SNPs " << count(p, p.total.mismatches) << ", insertions " << count(p, p.total.ins) << ", deletions " << count(p, p.total.del) << ", AAI " << (p.aai ? fixed(*p.aai, 2) : "-") << '\n';
  std::cout << "digest " << c.digest << std::endl;
}

void run(const std::vector<std::string>& words) {
  Command command = readArguments(words);
  if (command.help) { std::cout << HELP << std::flush; return; }
  if (command.version) { std::cout << FULL_NAME << ", version " << VERSION << std::endl; return; }
  Pool pool(command.threads);
  Run work(pool);
  Comparison comparison;
  if (command.example) {
    const TemporaryFolder folder;
    comparison = compareGenomes(writeExamples(folder.path), work);
  } else {
    comparison = compareGenomes(command.inputs, work);
  }
  for (const Warning& w : comparison.warnings) std::cerr << "WARNING " << w.text << '\n';
  pool.each(command.outputs.size(), [&](std::size_t i) { saveFile(command.outputs[i].file, command.outputs[i].make(comparison)); });
  if (!command.quiet) printAnswer(comparison);
}

}  // namespace

std::vector<Input> writeExamples(const fs::path& folder) {
  std::vector<Input> out;
  for (const ExampleFile& example : exampleFiles()) {
    const fs::path file = folder / pathOf(example.name);
    saveFile(file, std::string(reinterpret_cast<const char*>(example.data), example.size));
    out.push_back({file, {}});
  }
  return out;
}

void saveFile(const fs::path& file, const std::string& text) {
  const auto refuse = [&](const std::string& reason) { throw InputError(textOf(file) + ": this file cannot be written (" + reason + ")."); };
  std::error_code problem;
  const fs::file_status status = fs::status(file, problem);
  if (fs::is_directory(status)) refuse("it is a folder");
  // A device such as /dev/stdout has no real name to change to: write to it directly. If the name is a link, keep the link.
  const bool isFile = fs::is_regular_file(status), direct = fs::exists(status) && !isFile;
  const fs::path target = isFile ? fs::canonical(file) : file;
  if (isFile) {                                          // a protected file must not be replaced
    errno = 0;
    if (!std::ofstream(target, std::ios::binary | std::ios::app)) refuse(reasonOf(errno));
  }
  fs::path part = target;
  if (!direct) part += ".3GZ-part";
  errno = 0;
  std::ofstream out(part, std::ios::binary);
  const bool opened = bool(out);
  out.write(text.data(), std::streamsize(text.size()));
  out.close();
  if (!out) {
    const int code = errno;
    if (opened && !direct) fs::remove(part, problem);
    refuse(reasonOf(code));
  }
  if (direct) return;
  fs::rename(part, target, problem);
  if (!problem) return;
  const int code = problem.default_error_condition().value();
  fs::remove(part, problem);
  refuse(reasonOf(code));
}

std::string timeNow() {
  const std::time_t now = std::time(nullptr);
  std::tm local{};
#ifdef _WIN32
  localtime_s(&local, &now);
#else
  localtime_r(&now, &local);
#endif
  char text[32];
  return std::string(text, std::strftime(text, sizeof text, "%Y-%m-%d %H:%M", &local));
}

int runCommand(const std::vector<std::string>& utf8Arguments) {
  try {
    run(utf8Arguments);
    return 0;
  } catch (const InputError& error) {
    std::cerr << "ERROR " << error.what() << std::endl;
    return 2;
  } catch (const std::bad_alloc&) {
    std::cerr << "ERROR This computer does not have enough free memory for this comparison. Please close other programs and try again." << std::endl;
  } catch (const std::exception& error) {
    std::cerr << "ERROR Something unexpected happened in 3GZ " << VERSION << ": " << error.what() << ". Please report this problem." << std::endl;
  } catch (...) {
    std::cerr << "ERROR Something unexpected happened in 3GZ " << VERSION << ". Please report this problem." << std::endl;
  }
  return 3;
}

}  // namespace gz
