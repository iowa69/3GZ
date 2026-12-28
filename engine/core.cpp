// core.cpp - see core.hpp.
#include "core.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#ifdef __GLIBC__
#include <malloc.h>
#include <pthread.h>
#endif

namespace gz {

// ---------------------------------------------------------------- threads

struct Pool::Job {
  Job(std::size_t count, const std::function<void(std::size_t)>& w) : n(count), work(w) {}
  const std::size_t n;
  const std::function<void(std::size_t)>& work;
  std::atomic<std::size_t> next{0};
  std::atomic<bool> failed{false};
  std::mutex guard;
  std::condition_variable idle;
  int helpers = 0;                                       // threads that are inside help(), guarded by Pool::guard
  std::size_t errorIndex = std::numeric_limits<std::size_t>::max();
  std::exception_ptr error;
};

Pool::Pool(int threads) {
#ifdef __GLIBC__
  mallopt(M_ARENA_MAX, 8);                               // the C library of Linux keeps memory apart for each thread: too much if there are many
  // On Linux the stack of a thread is as large as the setting "ulimit -s" of the computer, on some servers 16 MB or more. 3GZ must not depend on it.
  // 2 MB is more than the usual size on Windows (1 MB) and on a Mac (0.5 MB).
  if (pthread_attr_t usual; pthread_attr_init(&usual) == 0) {
    if (pthread_attr_setstacksize(&usual, std::size_t(2) << 20) == 0) pthread_setattr_default_np(&usual);
    pthread_attr_destroy(&usual);
  }
#endif
  if (threads <= 0) threads = std::clamp(int(std::thread::hardware_concurrency()), 1, DEFAULT_THREADS);
  threads = std::min(threads, MOST_THREADS);
  for (int i = 1; i < threads; i++) {
    try {
      workers.emplace_back([this] {
        std::unique_lock lock(guard);
        for (;;) {
          wake.wait(lock, [this] { return closing || !jobs.empty(); });
          if (closing) return;
          const std::shared_ptr<Job> job = jobs.back();  // the newest job first: it is the innermost one
          if (job->next.load(std::memory_order_relaxed) >= job->n || job->failed.load(std::memory_order_relaxed)) {
            const auto place = std::find(jobs.begin(), jobs.end(), job);
            if (place != jobs.end()) jobs.erase(place);
            continue;
          }
          job->helpers++;
          lock.unlock();
          help(*job);
          lock.lock();
          if (--job->helpers == 0) job->idle.notify_all();
        }
      });
    } catch (const std::exception&) { break; }           // no more threads, or no memory for one more: use the ones we have
  }
}

Pool::~Pool() {
  { std::lock_guard lock(guard); closing = true; }
  wake.notify_all();
  for (std::thread& t : workers) t.join();
}

void Pool::help(Job& job) {
  while (!job.failed.load(std::memory_order_relaxed)) {
    const std::size_t i = job.next.fetch_add(1, std::memory_order_relaxed);
    if (i >= job.n) return;
    try {
      job.work(i);
    } catch (...) {
      std::lock_guard lock(job.guard);
      if (i < job.errorIndex) { job.errorIndex = i; job.error = std::current_exception(); }
      job.failed.store(true, std::memory_order_relaxed);
    }
  }
}

void Pool::each(std::size_t n, const std::function<void(std::size_t)>& work) {
  if (n == 0) return;
  if (n == 1 || workers.empty()) { for (std::size_t i = 0; i < n; i++) work(i); return; }
  const auto job = std::make_shared<Job>(n, work);
  { std::lock_guard lock(guard); jobs.push_back(job); }
  wake.notify_all();
  help(*job);
  std::unique_lock lock(guard);
  const auto place = std::find(jobs.begin(), jobs.end(), job);
  if (place != jobs.end()) jobs.erase(place);
  job->idle.wait(lock, [&] { return job->helpers == 0; });
  lock.unlock();
  if (job->error) std::rethrow_exception(job->error);
}

void eachPart(Pool& pool, std::size_t n, std::size_t smallest, const std::function<void(std::size_t, std::size_t)>& work) {
  if (n == 0) return;
  const std::size_t parts = std::clamp<std::size_t>(n / std::max<std::size_t>(1, smallest), 1, std::size_t(pool.size()) * 4);
  pool.each(parts, [&](std::size_t i) { work(n * i / parts, n * (i + 1) / parts); });
}

void Run::step(const std::string& text) {
  check();
  std::lock_guard lock(guard);
  done++;
  if (progress) progress(done, steps, text);
}

void Run::note(const std::string& text) {
  check();
  std::lock_guard lock(guard);
  if (progress) progress(done, steps, text);
}

// ---------------------------------------------------------------- numbers

// x = m * 2^e with m in [0.7, 1.4], then ln(m) = 2 * atanh((m-1)/(m+1)).
double ln(double x) {
  if (!(x > 0)) return x == 0 ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::quiet_NaN();
  if (std::isinf(x)) return x;
  int e = 0;
  while (x > 1.4142135623730951) { x /= 2; e++; }
  while (x < 0.7071067811865476) { x *= 2; e--; }
  const double t = (x - 1) / (x + 1), t2 = t * t;
  double sum = 0;
  for (int n = 41; n >= 1; n -= 2) sum = sum * t2 + 1.0 / n;
  return 2 * t * sum + e * 0.6931471805599453;
}

// Halve x until it is small, use the Taylor series, then square the result back.
double exponential(double x) {
  if (x < -700) return 0;
  int halvings = 0;
  while (x > 0.5 || x < -0.5) { x /= 2; halvings++; }
  double term = 1, sum = 1;
  for (int n = 1; n <= 20; n++) { term = term * x / n; sum += term; }
  while (halvings-- > 0) sum *= sum;
  return sum;
}

double log10Of(double x) { return ln(x) / 2.302585092994046; }
double power(double x, double y) { return x == 0 ? 0 : exponential(y * ln(x)); }

double median(std::vector<double> v) {
  if (v.empty()) return 0;
  const std::size_t m = v.size() / 2;
  std::nth_element(v.begin(), v.begin() + std::ptrdiff_t(m), v.end());
  const double high = v[m];
  if (v.size() % 2) return high;
  return (*std::max_element(v.begin(), v.begin() + std::ptrdiff_t(m)) + high) / 2;
}

std::optional<double> pearson(const std::vector<double>& x, const std::vector<double>& y) {
  const std::size_t n = x.size();
  double mx = 0, my = 0;
  for (std::size_t i = 0; i < n; i++) { mx += x[i]; my += y[i]; }
  mx /= double(n); my /= double(n);
  double sxy = 0, sxx = 0, syy = 0;
  for (std::size_t i = 0; i < n; i++) {
    const double a = x[i] - mx, b = y[i] - my;
    sxy += a * b; sxx += a * a; syy += b * b;
  }
  if (!(sxx > 0 && syy > 0)) return std::nullopt;
  return sxy / std::sqrt(sxx * syy);
}

std::string number(double x) {
  if (x == 0) return "0";
  if (std::fabs(x) < 9e15 && x == std::floor(x)) return std::to_string(i64(x));
  char buffer[40];
  int precision = 0;
  for (; precision <= 16; precision++) {                 // the smallest number of digits that gives x back
    std::snprintf(buffer, sizeof buffer, "%.*e", precision, x);
    if (std::strtod(buffer, nullptr) == x) break;
  }
  // buffer = [-]d.ddde[+-]xx. The decimal sign depends on the language of the system, so we only take digits.
  std::string digits;
  const char* e = std::strchr(buffer, 'e');
  for (const char* p = buffer; p < e; p++) if (*p >= '0' && *p <= '9') digits += *p;
  while (digits.size() > 1 && digits.back() == '0') digits.pop_back();
  const int n = std::atoi(e + 1) + 1, k = int(digits.size());   // value = 0.digits * 10^n
  std::string out = x < 0 ? "-" : "";
  if (k <= n && n <= 21) return out + digits + std::string(std::size_t(n - k), '0');
  if (0 < n && n <= 21) return out + digits.substr(0, std::size_t(n)) + "." + digits.substr(std::size_t(n));
  if (-6 < n && n <= 0) return out + "0." + std::string(std::size_t(-n), '0') + digits;
  out += digits[0];
  if (k > 1) out += "." + digits.substr(1);
  return out + "e" + (n - 1 < 0 ? "-" : "+") + std::to_string(std::abs(n - 1));
}

std::string fixed(double x, int digits) {
  if (!std::isfinite(x)) return "-";
  const bool negative = x < 0;
  std::vector<char> buffer(500);
  std::snprintf(buffer.data(), buffer.size(), "%.*f", digits + 60, std::fabs(x));   // all digits that matter
  std::string all;
  std::size_t whole = 0;
  for (const char* p = buffer.data(); *p; p++) { if (*p >= '0' && *p <= '9') all += *p; else whole = all.size(); }
  const bool up = all[whole + std::size_t(digits)] >= '5';
  all.resize(whole + std::size_t(digits));
  if (up) {
    std::size_t i = all.size();
    while (i > 0 && all[i - 1] == '9') all[--i] = '0';
    if (i > 0) all[i - 1]++; else { all.insert(all.begin(), '1'); whole++; }
  }
  const bool zero = all.find_first_not_of('0') == std::string::npos;
  std::string out = negative && !zero ? "-" : "";
  out += all.substr(0, whole);
  if (digits > 0) out += "." + all.substr(whole);
  return out;
}

std::string shareText(double part, int digits) {
  if (part == 0 || part == 1) return part == 0 ? "0%" : "100%";
  const std::string text = fixed(100 * part, digits), point = digits > 0 ? "." : "";
  if (part < 1 && text == fixed(100, digits)) return ">99" + point + std::string(std::size_t(digits), '9') + "%";
  if (part > 0 && text == fixed(0, digits)) return digits > 0 ? "<0." + std::string(std::size_t(digits - 1), '0') + "1%" : "<1%";
  return text + "%";
}

std::string withCommas(i64 n) {
  std::string out = std::to_string(n);
  const std::size_t first = n < 0 ? 1 : 0;
  for (std::size_t i = out.size(); i > first + 3;) { i -= 3; out.insert(i, 1, ','); }
  return out;
}

std::string many(i64 n, const std::string& one) { return withCommas(n) + " " + one + (n == 1 ? "" : "s"); }

// ---------------------------------------------------------------- SHA-256

namespace {
constexpr u32 K[64] = {
  0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
  0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
  0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
  0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
inline u32 turn(u32 x, int n) { return x >> n | x << (32 - n); }
}  // namespace

void Sha256::block(const u8* p) {
  u32 w[64];
  for (int i = 0; i < 16; i++, p += 4) w[i] = u32(p[0]) << 24 | u32(p[1]) << 16 | u32(p[2]) << 8 | p[3];
  for (int i = 16; i < 64; i++)
    w[i] = w[i - 16] + w[i - 7] + (turn(w[i - 15], 7) ^ turn(w[i - 15], 18) ^ w[i - 15] >> 3) + (turn(w[i - 2], 17) ^ turn(w[i - 2], 19) ^ w[i - 2] >> 10);
  u32 s[8];
  std::copy(h, h + 8, s);
  // In each round, the names a to h of the standard move one place on. We move the index instead of the eight numbers.
  const auto round = [&](int i, u32 a, u32 b, u32 c, u32& d, u32 e, u32 f, u32 g, u32& last) {
    const u32 t = last + (turn(e, 6) ^ turn(e, 11) ^ turn(e, 25)) + (g ^ (e & (f ^ g))) + K[i] + w[i];
    d += t;
    last = t + (turn(a, 2) ^ turn(a, 13) ^ turn(a, 22)) + ((a & b) | (c & (a | b)));
  };
  for (int i = 0; i < 64; i += 8) {
    round(i, s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]);
    round(i + 1, s[7], s[0], s[1], s[2], s[3], s[4], s[5], s[6]);
    round(i + 2, s[6], s[7], s[0], s[1], s[2], s[3], s[4], s[5]);
    round(i + 3, s[5], s[6], s[7], s[0], s[1], s[2], s[3], s[4]);
    round(i + 4, s[4], s[5], s[6], s[7], s[0], s[1], s[2], s[3]);
    round(i + 5, s[3], s[4], s[5], s[6], s[7], s[0], s[1], s[2]);
    round(i + 6, s[2], s[3], s[4], s[5], s[6], s[7], s[0], s[1]);
    round(i + 7, s[1], s[2], s[3], s[4], s[5], s[6], s[7], s[0]);
  }
  for (int i = 0; i < 8; i++) h[i] += s[i];
}

void Sha256::add(const void* data, std::size_t size) {
  const u8* p = static_cast<const u8*>(data);
  total += size;
  if (held) {
    const std::size_t take = std::min(size, 64 - held);
    if (take) std::memcpy(rest + held, p, take);
    held += take; p += take; size -= take;
    if (held < 64) return;
    block(rest); held = 0;
  }
  for (; size >= 64; p += 64, size -= 64) block(p);
  if (size) std::memcpy(rest, p, size);
  held = size;
}

std::string Sha256::hex() {
  const u64 bits = total * 8;
  const u8 one = 0x80, zero = 0;
  add(&one, 1);
  while (held != 56) add(&zero, 1);
  u8 length[8];
  for (int i = 0; i < 8; i++) length[i] = u8(bits >> (56 - 8 * i));
  add(length, 8);
  std::string out;
  for (u32 v : h) { char t[9]; std::snprintf(t, sizeof t, "%08x", v); out += t; }
  return out;
}

std::string sha256(const void* data, std::size_t size) { Sha256 s; s.add(data, size); return s.hex(); }

// ---------------------------------------------------------------- JSON

void Json::comma() {
  if (afterKey) { afterKey = false; return; }
  if (!first) out += ',';
  first = false;
}
Json& Json::open(char bracket) { comma(); out += bracket; brackets += bracket; first = true; return *this; }
Json& Json::close() { out += brackets.back() == '{' ? '}' : ']'; brackets.pop_back(); first = false; return *this; }
Json& Json::null() { comma(); out += "null"; return *this; }
Json& Json::raw(std::string_view json) { comma(); out += json; return *this; }
Json& Json::value(double x) { if (!std::isfinite(x)) return null(); comma(); out += number(x); return *this; }
Json& Json::value(int x) { comma(); out += std::to_string(x); return *this; }
Json& Json::value(i64 x) { comma(); out += std::to_string(x); return *this; }
Json& Json::value(bool x) { comma(); out += x ? "true" : "false"; return *this; }

static void quote(std::string& out, std::string_view text) {
  out += '"';
  for (const char c : text) {
    const auto b = static_cast<unsigned char>(c);
    if (c == '"' || c == '\\') { out += '\\'; out += c; }
    else if (c == '\n') out += "\\n";
    else if (c == '\r') out += "\\r";
    else if (c == '\t') out += "\\t";
    else if (b < 32 || b == 127) { char t[7]; std::snprintf(t, sizeof t, "\\u%04x", b); out += t; }
    else out += c;
  }
  out += '"';
}
Json& Json::value(std::string_view text) { comma(); quote(out, text); return *this; }
Json& Json::key(std::string_view name) { comma(); quote(out, name); out += ':'; afterKey = true; return *this; }

std::string base64(const void* data, std::size_t size) {
  static const char* letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  const u8* p = static_cast<const u8*>(data);
  std::string out;
  out.reserve((size + 2) / 3 * 4);
  for (std::size_t i = 0; i < size; i += 3) {
    const u32 v = u32(p[i]) << 16 | (i + 1 < size ? u32(p[i + 1]) << 8 : 0) | (i + 2 < size ? p[i + 2] : 0);
    out += letters[v >> 18]; out += letters[v >> 12 & 63];
    out += i + 1 < size ? letters[v >> 6 & 63] : '='; out += i + 2 < size ? letters[v & 63] : '=';
  }
  return out;
}

}  // namespace gz
