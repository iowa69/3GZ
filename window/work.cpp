// work.cpp - see work.hpp.
#include "work.hpp"

#include <FL/fl_utf8.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <new>
#include <stdexcept>
#include <system_error>
#include <utility>

#include "../engine/command.hpp"
#include "system.hpp"

namespace fs = std::filesystem;

namespace gz {

Outcome Outcome::of(const std::exception_ptr& problem) {
  Outcome out;
  try { std::rethrow_exception(problem); }
  catch (const Stopped&) { out.kind = STOPPED; }
  catch (const InputError& e) { out.kind = REFUSED; out.text = e.what(); }
  catch (const std::bad_alloc&) { out.kind = NO_MEMORY; }
  catch (const std::length_error&) { out.kind = NO_MEMORY; }
  catch (const std::exception& e) { out.text = e.what(); }
  catch (...) { out.text = "unknown error"; }
  return out;
}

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
    catch (...) { outcome = Outcome::of(std::current_exception()); }
    returnMemory();
    done = true;
  });
}

void Work::run(std::vector<Input> inputs) {
  if (inputs.empty()) inputs = exampleInputs();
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
  std::error_code none;                                  // on a Mac, the dialog for a folder also lets the user choose a file
  const fs::path folder = freeName(fs::is_regular_file(place, none) ? place.parent_path() : place, name, "", [](const fs::path& path) {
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
