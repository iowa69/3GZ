// core.hpp - small tools that every part of 3GZ uses: threads, exact numbers, checksums and JSON.
#pragma once
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

namespace gz {

using u8 = std::uint8_t;
using u16 = std::uint16_t;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using i64 = std::int64_t;

// An input problem that we can explain to the user. Everything else is a bug.
struct InputError : std::runtime_error { using std::runtime_error::runtime_error; };
// The user pressed Stop.
struct Stopped : std::exception { const char* what() const noexcept override { return "stopped"; } };

// ---------------------------------------------------------------- threads

// A fixed set of threads. each() runs work(i) for i = 0 ... n-1 and returns when all are done.
// The calling thread helps, so each() may be called inside work(). Items are handed out in rising order.
// If items throw, the exception of the lowest index is thrown again: the same one with any number of threads.
// The order in which items END is not fixed: write results to place i of a list, never append.
class Pool {
 public:
  static constexpr int DEFAULT_THREADS = 32, MOST_THREADS = 256;   // the example is not faster with more than 16, but each thread needs memory
  explicit Pool(int threads = 0);                        // 0 = one thread for each processor core, at most DEFAULT_THREADS
  ~Pool();
  Pool(const Pool&) = delete;
  Pool& operator=(const Pool&) = delete;
  int size() const { return int(workers.size()) + 1; }
  void each(std::size_t n, const std::function<void(std::size_t)>& work);

 private:
  struct Job;
  void help(Job& job);
  std::vector<std::thread> workers;
  std::deque<std::shared_ptr<Job>> jobs;
  std::mutex guard;
  std::condition_variable wake;
  bool closing = false;
};

// Cuts [0, n) into parts of about equal size and calls work(from, to) for each part.
void eachPart(Pool& pool, std::size_t n, std::size_t smallest, const std::function<void(std::size_t, std::size_t)>& work);

// As Pool::each, but each thread has one Memory, which it uses again for all its items. An error ends the work of all threads.
template <class Memory, class Work>
void eachWithMemory(Pool& pool, std::size_t n, const Work& work) {
  std::atomic<std::size_t> next{0};
  pool.each(std::size_t(pool.size()), [&](std::size_t) {
    std::size_t i = next.fetch_add(1, std::memory_order_relaxed);
    if (i >= n) return;
    try {
      for (Memory memory; i < n; i = next.fetch_add(1, std::memory_order_relaxed)) work(i, memory);
    } catch (...) { next = n; throw; }
  });
}

// What one comparison needs from outside: threads, a place to report progress, and the Stop button.
struct Run {
  explicit Run(Pool& p) : pool(p) {}
  Pool& pool;
  std::function<void(int step, int steps, const std::string& text)> progress;   // never called by two threads at once
  const std::atomic<bool>* stop = nullptr;
  int steps = 0;
  void step(const std::string& text);                    // the next step begins
  void note(const std::string& text);                    // new text for the same step
  void check() const { if (stop && stop->load(std::memory_order_relaxed)) throw Stopped(); }   // call this often in long loops

 private:
  std::mutex guard;
  int done = 0;
};

// ---------------------------------------------------------------- numbers that are the same on every computer
// std::log and std::exp differ in the last digits between systems. Here we only use + - * / and sqrt.

double ln(double x);
double exponential(double x);
double log10Of(double x);
double power(double x, double y);
double median(std::vector<double> values);               // 0 for an empty list
std::optional<double> pearson(const std::vector<double>& x, const std::vector<double>& y);

std::string number(double x);                            // shortest text that gives the same double back ("0.1", "1e-7", "1234567")
std::string fixed(double x, int digits);                 // rounded, exact ties go up: fixed(0.125, 2) = "0.13"
// For people: a small difference never disappears when we round.
std::string shareText(double part, int digits);          // 0.5 -> "50.0%". Almost all is ">99.9%", never "100%", and a very small part is never "0%"
std::string withCommas(i64 n);                           // 1234567 -> "1,234,567"
std::string many(i64 n, const std::string& one);         // "1 SNP", "2 SNPs", "1,200 SNPs"

// ---------------------------------------------------------------- SHA-256 (FIPS 180-4)

class Sha256 {
 public:
  void add(const void* data, std::size_t size);
  std::string hex();                                     // ends the calculation
 private:
  void block(const u8* p);
  u32 h[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
  u8 rest[64];
  std::size_t held = 0;
  u64 total = 0;
};
std::string sha256(const void* data, std::size_t size);
inline std::string sha256(std::string_view text) { return sha256(text.data(), text.size()); }

// ---------------------------------------------------------------- JSON

// Writes JSON in the order of the calls. Numbers that are not finite, and empty optionals, become null.
class Json {
 public:
  Json& open(char bracket);                              // '{' or '['
  Json& close();
  Json& key(std::string_view name);
  Json& value(double x);
  Json& value(int x);
  Json& value(i64 x);
  Json& value(bool x);
  Json& value(std::string_view text);
  Json& value(const char* text) { return value(std::string_view(text)); }
  Json& null();
  Json& raw(std::string_view json);                      // text that is already JSON
  template <class T> Json& value(const std::optional<T>& x) { return x ? value(*x) : null(); }
  template <class T> Json& value(const std::vector<T>& list) { open('['); for (const T& x : list) value(x); return close(); }
  template <class T> Json& field(std::string_view name, const T& x) { key(name); return value(x); }
  const std::string& text() const { return out; }
  std::string take() { return std::move(out); }
 private:
  void comma();
  std::string out, brackets;
  bool first = true, afterKey = false;
};

std::string base64(const void* data, std::size_t size);

}  // namespace gz
