// command.cpp - 3GZ without a window. See docs/CONTRACT.md.
#include "command.hpp"

#include <atomic>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <deque>
#include <iostream>
#include <new>
#include <set>
#include <system_error>
#include <thread>

#include "conclusion.hpp"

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
  --json FILE             the main results in JSON format, with the conclusion and all steps of its reasoning

  --threads N             use N threads, 1 to 256. The result is always the same. Without this option: all processor cores, at most 32.
                          Fewer threads need less memory
  --quiet                 do not print the short answer
  --window [FILES]        open the window, with these files. Without any option or file, 3GZ also opens the window
  --help, --version       show this text, or the version

Author: Giovanni Lorenzin, IOWA-BioTech

Example:  3GZ first.fna second.fna.gz --html report.html --tsv result
)"
#ifdef _WIN32
R"(
On Windows the prompt comes back at once, while 3GZ is still working. READ-ME-FIRST.txt has the commands that wait for the end.
)"
#endif
;

fs::path pathOf(const std::string& utf8) { return fs::path(std::u8string(utf8.begin(), utf8.end())); }
std::string textOf(const fs::path& path) { const std::u8string text = path.u8string(); return std::string(text.begin(), text.end()); }

std::string reasonOf(int code) {                         // code = errno
  switch (code) {
    case ENOMEM: throw std::bad_alloc();                 // not a problem of this file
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

// ---------------------------------------------------------------- result files

constexpr const char* PART = ".3GZ-part";                // the end of the name of a file that is not complete

// The real place of a file. All links are followed, so two names of one file give the same path.
fs::path realPath(const fs::path& file) {
  std::error_code problem;
  const fs::path real = fs::canonical(file, problem);
  if (!problem) return real;
  const fs::path folder = fs::canonical(file.has_parent_path() ? file.parent_path() : fs::path("."), problem);   // the file does not exist yet
  return problem ? file.lexically_normal() : folder / file.filename();
}

std::FILE* openFile(const fs::path& file, const std::string& mode) {
  errno = 0;
#ifdef _WIN32
  return _wfopen(file.c_str(), std::wstring(mode.begin(), mode.end()).c_str());
#else
  return std::fopen(file.c_str(), mode.c_str());
#endif
}

// A result that gets its name when it is complete. Before, it is the file NAME.3GZ-part next to it. This must be a new
// file. So 3GZ never writes over a file that is not a result, and two programs never write the same result at the same
// time. Without finish(), it is deleted again, and an old result stays as it was.
class NewFile {
 public:
  explicit NewFile(const fs::path& file) : name(file), target(file) {
    std::error_code problem;
    const fs::file_status status = fs::status(file, problem);
    if (fs::is_directory(status)) refuse("it is a folder");
    if (fs::exists(status) && !fs::is_regular_file(status)) return;   // a device such as /dev/stdout: write() writes to it directly
    target = realPath(file);
    fs::path unfinished = target;
    unfinished += PART;
    stream = openFile(unfinished, "wbx");                // x: a new file, or nothing. A second 3GZ ends here, before it touches the old result
    if (!stream && errno == EEXIST)
      throw InputError(textOf(unfinished) + ": this file already exists. Another 3GZ is probably writing the same result now. If not, please delete this file, or choose another name for the result.");
    if (!stream) refuse(reasonOf(errno));
    part = std::move(unfinished);                        // without a copy: this needs no memory, so nothing can go wrong here
    if (!fs::exists(status)) return;
    std::FILE* const old = openFile(target, "ab");       // a protected file must not be replaced
    const int code = errno;
    if (old) { std::fclose(old); return; }
    drop();
    refuse(reasonOf(code));
  }
  ~NewFile() { drop(); }
  NewFile(const NewFile&) = delete;
  NewFile& operator=(const NewFile&) = delete;

  void write(const std::string& text) {
    if (!stream) stream = openFile(part.empty() ? target : part, "wb");
    if (!stream) refuse(reasonOf(errno));
    errno = 0;
    int problem = std::fwrite(text.data(), 1, text.size(), stream) == text.size() ? 0 : errno ? errno : EIO;
    if (std::fclose(stream) != 0 && !problem) problem = errno ? errno : EIO;
    stream = nullptr;
    if (problem) refuse(reasonOf(problem));
  }

  void finish() {
    if (part.empty()) return;
    std::error_code problem;
    fs::rename(part, target, problem);
    if (problem) refuse(reasonOf(problem.default_error_condition().value()));
    part.clear();
  }

 private:
  [[noreturn]] void refuse(const std::string& reason) const { throw InputError(textOf(name) + ": this file cannot be written (" + reason + ")."); }
  void drop() {
    if (stream) std::fclose(stream);
    std::error_code ignored;
    if (!part.empty()) fs::remove(part, ignored);
  }
  fs::path name, target, part;                           // the name for the user, the real place, and the unfinished file (empty = there is none)
  std::FILE* stream = nullptr;
};

// ---------------------------------------------------------------- the command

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
    const auto nextFile = [&]() -> const std::string& {
      if (next("file name").empty()) throw InputError(word + ": the file name after this option is empty.");
      return words[i];
    };
    const auto setOnce = [&](std::string& result) {
      if (!result.empty()) throw InputError(word + ": this option is given twice.");
      result = nextFile();
    };
    if (word == "--reads-a" || word == "--reads-b" || word == "--reads-c") reads[word.back() - 'a'].push_back(nextFile());
    else if (word == "--json") setOnce(json);
    else if (word == "--html") setOnce(html);
    else if (word == "--tsv") setOnce(tsv);
    else if (word == "--vcf") setOnce(vcf);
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
      if (!different.insert(realPath(pathOf(file))).second) throw InputError(option + ": the same reads file is given twice. This would double the depth.");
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
    if (!device && !different.insert(realPath(output.file)).second) throw InputError(textOf(output.file) + ": this name is given for two different results.");
    if (textOf(output.file).ends_with(PART)) throw InputError(textOf(output.file) + ": only unfinished files of 3GZ have a name with this end. Please choose another name for the result.");
    for (const Input& input : out.inputs) {
      bool same = fs::equivalent(output.file, input.fasta, problem);
      for (const fs::path& file : input.reads) same = same || fs::equivalent(output.file, file, problem);
      if (same) throw InputError(textOf(output.file) + ": this is one of your input files. Please choose another name for the result.");
    }
  }
  return out;
}

void print(const std::string& text) {                    // to standard output, which can also be a file
  errno = 0;
  std::cout << text << std::flush;
  if (!std::cout && errno == ENOSPC) throw InputError("The answer cannot be printed: the disk is full.");
}

std::string shortAnswer(const Comparison& c) {
  const Conclusion conclusion = conclude(c);
  std::string out = conclusion.headline + "\n";
  for (std::size_t i = 0; i < c.pairs.size(); i++) {
    const PairResult& p = c.pairs[i];
    const PairVerdict& judged = conclusion.pairs[i];
    const std::string first(1, p.first), second(1, p.second);
    const bool given = p.alignable() && p.ani;           // if little aligns, a number of SNPs would mislead
    out += first + " and " + second + ": " + judged.verdict + ". ANI " + (given ? similarityText(*p.ani) : "not given") + "; aligned " + shareText(p.afA, 1) + " of " + first + ", " + shareText(p.afB, 1) + " of " + second;
    if (given) out += "; " + many(p.total.mismatches, "SNP") + "; " + many(judged.smallIndels, "indel") + " below " + std::to_string(S::largeEvent) + " bases; " + many(judged.structural, "structural difference");
    out += "; AAI " + (p.aai ? similarityText(*p.aai) : "not available") + "\n";
  }
  return out + "digest " + c.digest + "\n";
}

// ---------------------------------------------------------------- Ctrl+C

// Ctrl+C is the Stop button of the terminal: the work ends at its next check, and all unfinished files are deleted.
// It takes less than a second, so a second Ctrl+C does nothing more.
std::atomic<bool> stopping{false}, working{false};
static_assert(std::atomic<bool>::is_always_lock_free, "a signal handler can only use this kind of variable");
#ifdef SIGBREAK
constexpr int STOP[] = {SIGINT, SIGTERM, SIGBREAK};      // SIGBREAK: Ctrl+Break, or the console was closed
#else
constexpr int STOP[] = {SIGINT, SIGTERM, SIGHUP};        // SIGHUP: the terminal was closed
#endif

extern "C" void stopWork(int number) {
  stopping = true;
  std::signal(number, stopWork);                         // some systems forget the handler after each signal
#ifdef SIGBREAK
  // Windows ends the program as soon as this function returns if the console was closed. It runs in its own thread.
  while (number == SIGBREAK && working) std::this_thread::sleep_for(std::chrono::milliseconds(10));
#endif
}

void listenToSignals() {
  for (const int number : STOP) if (std::signal(number, stopWork) == SIG_IGN) std::signal(number, SIG_IGN);   // nohup: it stays ignored
#ifndef _WIN32
  for (const int number : {SIGPIPE, SIGXFSZ}) std::signal(number, SIG_IGN);   // a closed pipe or a size limit: writing then fails, and we say why
#endif
}

void run(const std::vector<std::string>& words) {
  const Command command = readArguments(words);
  if (command.help) return print(HELP);
  if (command.version) return print(std::string(FULL_NAME) + ", version " + VERSION + "\n");
  Pool pool(command.threads);
  Run work(pool);
  work.stop = &stopping;
  std::deque<NewFile> files;                             // made before the work: a wrong name or a missing permission is reported at once
  for (const Output& output : command.outputs) files.emplace_back(output.file);
  const Comparison comparison = compareGenomes(command.example ? exampleInputs() : command.inputs, work);
  for (const Warning& w : comparison.warnings) std::cerr << "WARNING " << w.text << '\n';
  std::string answer;
  pool.each(files.size() + 1, [&](std::size_t i) {
    work.check();
    if (i < files.size()) files[i].write(command.outputs[i].make(comparison)); else if (!command.quiet) answer = shortAnswer(comparison);
  });
  work.check();
  for (NewFile& file : files) file.finish();             // everything is complete: now the results get their names
  print(answer);
}

}  // namespace

std::vector<Input> exampleInputs() {
  std::vector<Input> out;
  for (const ExampleFile& example : exampleFiles()) out.push_back({example.name, {}, {example.data, example.size}});
  return out;
}

void saveFile(const fs::path& file, const std::string& text) {
  NewFile out(file);
  out.write(text);
  out.finish();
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
  const struct Working { Working() { working = true; listenToSignals(); } ~Working() { working = false; } } now;
  try {
    run(utf8Arguments);
    return 0;
  } catch (const InputError& error) {
    std::cerr << "ERROR " << error.what() << std::endl;
    return 2;
  } catch (const Stopped&) {
    std::cerr << "Stopped. There is no result." << std::endl;
    return 130;
  } catch (const std::bad_alloc&) {
    std::cerr << "ERROR There is not enough free memory for this comparison. Please close other programs, or use fewer threads, for example --threads 4." << std::endl;
  } catch (const std::exception& error) {
    std::cerr << "ERROR Something unexpected happened in 3GZ " << VERSION << ": " << error.what() << ". Please report this problem." << std::endl;
  } catch (...) {
    std::cerr << "ERROR Something unexpected happened in 3GZ " << VERSION << ". Please report this problem." << std::endl;
  }
  return 3;
}

}  // namespace gz
