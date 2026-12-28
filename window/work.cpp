// work.cpp - see work.hpp.
#include "work.hpp"

#include <FL/fl_utf8.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <new>
#include <random>
#include <stdexcept>
#include <system_error>
#include <utility>

#include "../engine/command.hpp"
#include "system.hpp"

namespace fs = std::filesystem;

namespace gz {

namespace {

const char* const NO_MEMORY = "This computer does not have enough free memory for these genomes. Close other programs, and try again. Your files are not damaged.";

// A folder for the example genomes: they are inside 3GZ, and the engine reads files. It is removed again at the end.
class TemporaryFolder {
 public:
  TemporaryFolder() {
    std::random_device chance;
    std::error_code problem;
    const fs::path place = fs::temp_directory_path(problem);
    for (int attempt = 0; attempt < 100 && !problem && path.empty(); attempt++) {
      const fs::path name = place / ("3GZ-example-" + std::to_string(chance()));
      if (fs::create_directory(name, problem)) path = name;
    }
    if (path.empty()) throw InputError("3GZ cannot write the example genomes: this computer has no temporary folder, or it is full.");
  }
  ~TemporaryFolder() { std::error_code ignored; fs::remove_all(path, ignored); }
  TemporaryFolder(const TemporaryFolder&) = delete;
  TemporaryFolder& operator=(const TemporaryFolder&) = delete;
  fs::path path;
};

}  // namespace

Work::~Work() {
  stop();
  if (thread.joinable()) thread.join();
}

void Work::start(std::vector<Input> inputs) {
  if (thread.joinable()) thread.join();
  stopping = false;
  done = false;
  latest = {};
  outcome = {};
  thread = std::thread([this, list = std::move(inputs)]() mutable {
    try { run(std::move(list)); }
    catch (const Stopped&) { outcome.kind = Outcome::STOPPED; }
    catch (const InputError& e) { outcome.kind = Outcome::REFUSED; outcome.text = e.what(); }
    catch (const std::bad_alloc&) { outcome.kind = Outcome::REFUSED; outcome.text = NO_MEMORY; }
    catch (const std::length_error&) { outcome.kind = Outcome::REFUSED; outcome.text = NO_MEMORY; }
    catch (const std::exception& e) { outcome.kind = Outcome::FAILED; outcome.text = e.what(); }
    catch (...) { outcome.kind = Outcome::FAILED; outcome.text = "unknown error"; }
    returnMemory();
    done = true;
  });
}

void Work::run(std::vector<Input> inputs) {
  std::unique_ptr<TemporaryFolder> example;
  if (inputs.empty()) { example = std::make_unique<TemporaryFolder>(); inputs = writeExamples(example->path); }

  Pool pool;
  Run job(pool);
  job.stop = &stopping;
  job.steps = stepCount(inputs);
  job.progress = [this](int step, int steps, const std::string& text) { std::lock_guard lock(guard); latest = {step, steps, text}; };
  auto comparison = std::make_unique<Comparison>(compareGenomes(inputs, job));

  job.step("Building the report");
  const std::string made = timeNow();
  outcome.report = reportHtml(*comparison, made);
  outcome.answer = answerOf(*comparison);
  outcome.reportName = reportNameOf(comparison->genomes, made);
  job.check();

  job.note("Saving the report");
  try { outcome.saved = saveReport(outcome.report, outcome.reportName); }
  catch (const std::exception& e) { outcome.problem = e.what(); }
  outcome.comparison = std::move(comparison);
  outcome.kind = Outcome::FINISHED;
}

Work::News Work::news() const { std::lock_guard lock(guard); return latest; }

Outcome Work::take() {
  if (thread.joinable()) thread.join();
  return std::move(outcome);
}

// The first name that is still free: "name.html", "name (2).html" ... make(path) returns false if the path is taken.
template <class Make>
static fs::path freeName(const fs::path& folder, const std::string& stem, const std::string& end, const Make& make) {
  for (int n = 1; n < 1000; n++) {
    const fs::path path = folder / pathOf(stem + (n > 1 ? " (" + std::to_string(n) + ")" : "") + end);
    if (make(path)) return path;
  }
  throw InputError(textOf(folder) + ": there are too many files with the same name.");
}

fs::path saveReport(const std::string& html, const std::string& name) {
  const fs::path documents = documentsFolder();
  if (documents.empty()) throw InputError("3GZ does not know where your documents are.");
  const fs::path folder = documents / "3GZ reports";
  std::error_code ignored;                               // if this fails, the next step says why
  fs::create_directories(folder, ignored);
  // "x": this makes a new, empty file, or nothing. So a report can never replace another one, even with two windows open.
  const fs::path file = freeName(folder, name, ".html", [](const fs::path& path) {
    std::FILE* empty = fl_fopen(textOf(path).c_str(), "wbx");
    if (empty) { std::fclose(empty); return true; }
    std::error_code problem;
    if (!fs::exists(path, problem)) throw InputError(textOf(path.parent_path()) + ": 3GZ cannot write in this folder.");
    return false;
  });
  try { saveFile(file, html); }
  catch (...) { fs::remove(file, ignored); throw; }
  return file;
}

// 3GZ-report_2026-12-28_12-03_name_vs_name. Each genome name is cut, so the whole name stays readable.
std::string reportNameOf(const std::vector<Genome>& genomes, const std::string& made) {
  std::string names, time = made;                        // made = "2026-12-28 12:03"
  std::replace(time.begin(), time.end(), ' ', '_');
  std::replace(time.begin(), time.end(), ':', '-');
  for (const Genome& g : genomes) {
    std::string name = g.file, clean;
    const auto cutEnd = [&name](const char* end) {
      const std::size_t size = std::strlen(end);
      if (name.size() <= size) return false;
      for (std::size_t i = 0; i < size; i++) if ((name[name.size() - size + i] | 32) != end[i]) return false;
      name.resize(name.size() - size);
      return true;
    };
    cutEnd(".gz");
    for (const char* end : {".fna", ".fa", ".fasta", ".fas", ".txt"}) if (cutEnd(end)) break;
    for (const char c : name) {                          // only letters that are safe in every file system
      const bool safe = (c >= '0' && c <= '9') || (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '-' || c == '.';
      if (safe) clean += c; else if (clean.empty() || clean.back() != '_') clean += '_';
    }
    if (clean.size() > 20) {
      clean.resize(21);
      const std::size_t word = clean.find_last_of("_.-");
      clean.resize(word != std::string::npos && word > 0 ? word : 20);
    }
    if (clean.find_first_not_of("_.-") == std::string::npos) clean = g.label;
    names += (names.empty() ? "" : "_vs_") + clean;
  }
  return "3GZ-report_" + time + "_" + names;
}

fs::path saveLists(const Comparison& c, const fs::path& place, const std::string& name) {
  const fs::path folder = freeName(place, name, "", [](const fs::path& path) {
    std::error_code problem;
    if (fs::create_directory(path, problem)) return true;
    if (problem) throw InputError(textOf(path.parent_path()) + ": 3GZ cannot make a new folder here (" + problem.message() + ").");
    return false;
  });
  try {
    saveFile(folder / "summary.tsv", summaryTsv(c));
    saveFile(folder / "variants.tsv", variantsTsv(c));
    saveFile(folder / "blocks.tsv", blocksTsv(c));
    saveFile(folder / "segments.tsv", segmentsTsv(c));
    saveFile(folder / "proteins.tsv", proteinsTsv(c));
    for (std::size_t i = 0; i < c.pairs.size(); i++) saveFile(folder / (c.pairs[i].name + ".vcf"), variantsVcf(c, i));
  } catch (...) {                                        // half of the lists is worse than no lists. We made this folder a moment ago
    std::error_code ignored;
    fs::remove_all(folder, ignored);
    throw;
  }
  return folder;
}

}  // namespace gz
