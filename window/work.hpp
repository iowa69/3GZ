// work.hpp - the work behind the window: the comparison in its own thread, and the files that 3GZ writes.
#pragma once
#include <atomic>
#include <exception>
#include <filesystem>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "answer.hpp"

namespace gz {

// What is left when the comparison has ended.
struct Outcome {
  enum Kind { FINISHED, STOPPED, REFUSED, NO_MEMORY, FAILED } kind = FAILED;
  static Outcome of(const std::exception_ptr& problem);   // what an exception means
  std::string text;                                      // REFUSED: a message for the user. FAILED: technical text
  // The rest is only there if the comparison is FINISHED:
  std::unique_ptr<const Comparison> comparison;
  Answer answer;
  std::string report, reportName;                        // the HTML text, and its name without ".html"
  std::filesystem::path saved;                           // where the report is; empty if it could not be saved
  std::string problem;                                   // why it could not be saved
};

// One comparison in its own thread, with its own pool of threads. The window asks for news; nobody calls the window.
class Work {
 public:
  Work() = default;
  ~Work();                                               // stops the comparison and waits for its end
  Work(const Work&) = delete;
  Work& operator=(const Work&) = delete;

  void start(std::vector<Input> inputs);                 // an empty list = the example inside 3GZ
  void stop() { stopping = true; }
  bool ended() const { return done; }
  Outcome take();                                        // call this once, after ended()

  struct News { int step = 0, steps = 0; std::string text; };
  News news() const;

 private:
  void run(std::vector<Input> inputs);
  std::thread thread;
  std::atomic<bool> stopping{false}, done{false};
  mutable std::mutex guard;
  News latest;                                           // guarded
  Outcome outcome;                                       // belongs to the thread until done is true
};

// "3GZ-report_2026-12-28_12-03_strain1_vs_strain2": the name of a report, without ".html". made = the result of timeNow().
std::string reportNameOf(const std::vector<Genome>& genomes, const std::string& made);

// Both make a new name if the name is taken, so they never overwrite anything. Both throw InputError with the reason.
std::filesystem::path saveReport(const std::string& html, const std::string& name);   // in "3GZ reports", in the documents of the user
std::filesystem::path saveLists(const Comparison& comparison, const std::filesystem::path& place, const std::string& name);   // a new folder in place. place = a file: next to it

}  // namespace gz
