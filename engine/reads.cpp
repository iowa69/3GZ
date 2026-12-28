// reads.cpp - uses sequencing reads (FASTQ) as extra evidence. We do not map reads. We count how often
// each assembly k-mer occurs in the reads, and ask at each difference: which allele do the reads show?
//
// How the work is shared: one thread reads and unzips the file, the calling thread cuts the text into lines and
// collects them in batches, and all threads count the batches. The order of the file decides every result and
// every error message, so they are the same with any number of threads.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <condition_variable>
#include <cstring>
#include <deque>
#include <mutex>
#include <system_error>
#include <thread>
#include <tuple>

#include "engine.hpp"

namespace gz {
namespace {

constexpr u8 LINE_END = 6, BAD = 255;                    // codes for a batch, next to A C G T = 0 1 2 3 and UNKNOWN = 4
constexpr int BINS = 500;                                // positions of the quality curve; the last one also holds all later positions
// Real reads have at most a few million bases. With this limit and the depth cap, no 32-bit counter can overflow (up to 30 files).
constexpr int LONGEST_READ = 100000000;
constexpr u32 FULL = 65535;                              // the counters stop here

const std::array<u8, 256> CODE = [] {
  std::array<u8, 256> table;
  table.fill(BAD);
  const auto set = [&](std::string_view letters, u8 code) { for (const char c : letters) table[u8(c)] = table[u8(c - 'A' + 'a')] = code; };
  set("A", 0); set("C", 1); set("G", 2); set("T", 3); set("NRYSWKMBDHV", UNKNOWN);
  table['\n'] = LINE_END;
  return table;
}();

// Number of equal letters at the beginning of two texts, at most "most". Both texts need 8 more bytes behind them.
std::size_t equalLetters(const u8* x, const u8* y, std::size_t most) {
  std::size_t n = 0;
  for (; n < most; n += 8) {
    u64 a, b;
    std::memcpy(&a, x + n, 8); std::memcpy(&b, y + n, 8);
    if (a != b) break;
  }
  while (n < most && x[n] == y[n]) n++;
  return std::min(n, most);
}

// A part of a read, and the next k-mer to search in it, on both strands.
struct Part {
  u64 kmer = 0, back = 0;
  std::size_t last = ~std::size_t(0), end = 0;           // place of the last letter of the k-mer (first: no letter yet), end of the part
  void moveTo(const u8* text, std::size_t place) {       // the k-mer that ends at this place
    for (std::size_t i = std::max(last + 1, place + 1 - S::k); i <= place; i++) {
      kmer = (kmer << 2 | text[i]) & KMER_MASK;
      back = back >> 2 | u64(3 - text[i]) << (2 * S::k - 2);
    }
    last = place;
  }
};

// Counts the k-mers of one genome in the reads.
//
// A read is a piece of a genome. So when one k-mer of a read is in the genome, the next k-mers usually follow there too.
// We search only the first one in the table. Then we walk along the read and the genome while their letters are equal.
// For the whole walk we write two numbers: +1 at the genome position of its first k-mer, -1 behind its last k-mer. At
// the end, the sum of all numbers up to a position is the count of the k-mer at this position. The result is
// exactly the same as a search for each k-mer, but it needs far fewer visits to the slow main memory.
class KmerCounter {
 public:
  KmerCounter(const KmerTable& t, const Run& r) : table(t), run(r) {
    std::mutex guard;
    eachPart(run.pool, slots(), 1 << 16, [&](std::size_t from, std::size_t to) {
      run.check();
      int end = 0;
      for (std::size_t s = from; s < to; s++) if (table.count(int(s))) end = std::max(end, table.first(int(s)) + S::k);
      const std::lock_guard lock(guard);
      size = std::max(size, std::size_t(end));
    });
    // The table knows the first place of each k-mer, so we can write the genome back from it. Only letters that are
    // in no first copy stay unknown (WALL): a walk stops there, and the next search begins.
    std::vector<std::atomic<u8>> letter(size);           // code + 1, or 0 = unknown
    eachPart(run.pool, slots(), 1 << 16, [&](std::size_t from, std::size_t to) {
      run.check();
      for (std::size_t s = from; s < to; s++) {
        if (!table.count(int(s))) continue;
        const std::size_t p = std::size_t(table.first(int(s)));
        u64 kmer = table.kmerAt(int(s));
        if (table.firstStrand(int(s)) == 0) for (std::size_t j = S::k; j-- > 0; kmer >>= 2) letter[p + j].store(u8(1 + (kmer & 3)), std::memory_order_relaxed);
        else for (std::size_t j = 0; j < S::k; j++, kmer >>= 2) letter[p + j].store(u8(4 - (kmer & 3)), std::memory_order_relaxed);
      }
    });
    forward.assign(size + 1 + 8, WALL);
    backward = forward;
    for (std::size_t p = 0; p < size; p++) {
      const u8 known = letter[p].load(std::memory_order_relaxed);
      if (known) { forward[p] = u8(known - 1); backward[size - 1 - p] = u8(4 - known); }
    }
    steps = std::vector<std::atomic<u32>>(size + 1);
  }

  // Returns how many k-mers of these parts are in the genome. text = codes of letters, and 8 more bytes.
  // All parts move forward together. So the processor can load many places of the large tables at the same time.
  i64 count(const u8* text, std::vector<Part> parts) {
    struct Hit { const u8* genome = nullptr; std::size_t first = 0; bool ahead = true; };   // genome = the letters behind the k-mer
    std::vector<u64> kmers;
    std::vector<int> slot;
    std::vector<Hit> hits;
    std::vector<std::pair<std::size_t, std::size_t>> walks;
    i64 found = 0;
    while (!parts.empty()) {
      kmers.clear();
      for (const Part& part : parts) kmers.push_back(std::min(part.kmer, part.back));
      slot.resize(parts.size());
      table.findAll(kmers.data(), slot.data(), int(parts.size()));
      hits.assign(parts.size(), Hit());
      for (std::size_t i = 0; i < parts.size(); i++) {
        if (slot[i] < 0) continue;
        const std::size_t first = std::size_t(table.first(slot[i]));
        const bool ahead = (parts[i].kmer <= parts[i].back ? 0 : 1) == table.firstStrand(slot[i]);
        hits[i] = {ahead ? forward.data() + first + S::k : backward.data() + (size - first), first, ahead};
      }
      std::size_t left = 0;                              // parts that are not ready
      for (std::size_t i = 0; i < hits.size(); i++) {
        Part part = parts[i];
        std::size_t next = part.last + 1;
        if (const Hit& hit = hits[i]; hit.genome) {
          const std::size_t more = equalLetters(text + next, hit.genome, part.end - next), lowest = hit.ahead ? hit.first : hit.first - more;
          walks.emplace_back(lowest, lowest + more + 1);
          found += i64(more) + 1;
          next += more;
        }
        if (next >= part.end) continue;
        part.moveTo(text, next);
        parts[left++] = part;
      }
      parts.resize(left);
    }
    for (const auto& [from, to] : walks) {
      steps[from].fetch_add(1, std::memory_order_relaxed);
      steps[to].fetch_sub(1, std::memory_order_relaxed);
    }
    return found;
  }

  std::vector<u16> result() {                            // for each slot of the table
    std::vector<u32> total(size);
    u32 sum = 0;
    for (std::size_t p = 0; p < size; p++) total[p] = sum += steps[p].load(std::memory_order_relaxed);
    std::vector<u16> out(slots());
    eachPart(run.pool, slots(), 1 << 16, [&](std::size_t from, std::size_t to) {
      run.check();
      for (std::size_t s = from; s < to; s++) {
        if (!table.count(int(s))) continue;
        u32& here = total[std::size_t(table.first(int(s)))];
        out[s] = u16(std::min(here, FULL));
        here = 0;
      }
    });
    for (std::size_t p = 0; p < size; p++) {             // what is left belongs to later copies of repeated k-mers
      if (total[p] == 0) continue;
      forEachKmer(forward.data(), int(p), int(p) + S::k, [&](int, int, u64 kmer) {
        u16& n = out[std::size_t(table.find(kmer))];
        n = u16(std::min(n + std::min(total[p], FULL), FULL));
      });
    }
    return out;
  }

 private:
  std::size_t slots() const { return std::size_t(table.slots()); }
  const KmerTable& table;
  const Run& run;
  std::size_t size = 0;
  Seq forward, backward;                                 // letters of the genome, and its reverse complement
  std::vector<std::atomic<u32>> steps;
};

// The same as readPlain, but another thread reads and unzips while this thread works on the data. A problem in
// the file is reported after all data before it, exactly as with readPlain.
void readAhead(const SourceFile& file, const Run& run, const std::function<bool(const u8*, std::size_t)>& sink) {
  constexpr std::size_t WAITING = 8;                     // at most this many pieces wait in memory
  std::mutex guard;
  std::condition_variable changed;
  std::deque<std::vector<u8>> pieces;
  bool ended = false, enough = false;
  std::exception_ptr problem;
  const auto read = [&] {
    try {
      readPlain(file, [&](const u8* data, std::size_t size) {
        std::vector<u8> piece(data, data + size);
        std::unique_lock lock(guard);
        changed.wait(lock, [&] { return enough || pieces.size() < WAITING; });
        pieces.push_back(std::move(piece));
        changed.notify_all();
        return !enough;
      });
    } catch (...) { problem = std::current_exception(); }
    const std::lock_guard lock(guard);
    ended = true;
    changed.notify_all();
  };
  std::thread reader;
  try { reader = std::thread(read); }
  catch (const std::exception&) { readPlain(file, sink); return; }   // no more threads, or no memory for one more
  struct Finish {                                        // also after an error: the thread must end before we leave
    std::mutex& guard;
    std::condition_variable& changed;
    bool& enough;
    std::thread& reader;
    ~Finish() {
      { const std::lock_guard lock(guard); enough = true; }
      changed.notify_all();
      reader.join();
    }
  };
  {
    const Finish finish{guard, changed, enough, reader};   // needs no memory: nothing can fail while the thread has no owner
    for (;;) {
      std::vector<u8> piece;
      {
        std::unique_lock lock(guard);
        while (!changed.wait_for(lock, std::chrono::milliseconds(100), [&] { return ended || !pieces.empty(); })) run.check();
        if (pieces.empty()) break;
        piece = std::move(pieces.front());
        pieces.pop_front();
      }
      changed.notify_all();
      if (!sink(piece.data(), piece.size())) return;
    }
  }
  if (problem) std::rethrow_exception(problem);
}

struct Batch {
  std::vector<u8> bases, quality;                        // the lines of some reads, each with its line end
  std::size_t context = 0;                               // the first bases are already counted; they only complete the next k-mers
  i64 firstBases = 1, firstQuality = 1;                  // number of the read of the first line in each list
  std::size_t column = 0;                                // position in the read of the first quality value
  // results
  i64 unknown = 0, gc = 0, words = 0, found = 0;
  u8 lowest = 255, highest = 0;
  std::array<u32, BINS> sum{}, count{};
};

class FastqReader {
 public:
  FastqReader(const std::vector<const KmerTable*>& tables, int ownGenome, ReadStats& s, Run& r)
    : own(std::size_t(ownGenome)), stats(s), run(r), batches(std::size_t(std::clamp(4 * r.pool.size(), 8, 256))) {
    counters.reserve(tables.size());
    for (const KmerTable* table : tables) counters.emplace_back(*table, run);
    for (int q = 0; q < 100; q++) errorOf[std::size_t(33 + q)] = power(10, -double(q) / 10);
  }

  void readFile(const SourceFile& file, i64 most, Warnings& warnings) {
    name = file.name; maxBases = most;
    line = HEADER; first = lineStart = true; newline = carriageReturn = false;
    fileReads = fileBases = column = readLength = 0; lowest = 255; highest = 0;
    const auto sink = [&](const u8* data, std::size_t size) { return add(data, size); };
    try {
      if (run.pool.size() == 1) readPlain(file, sink); else readAhead(file, run, sink);
    } catch (const InputError&) { countBatches(); throw; }   // a mistake in an earlier read comes first
    countBatches();
    if (!newline && carriageReturn) refuse("the line ends are in the format of very old Mac programs. Please save the file with Unix line ends (LF).");
    if (line == QUALITY && column == readLength) { fileReads++; fileBases += readLength; line = HEADER; }   // no line end at the end
    if (line != HEADER) refuse("the file ends in the middle of read " + std::to_string(fileReads + 1) + ". It is cut short. Please download it again.");
    if (!fileReads) refuse("the file has no reads.");
    if (lowest >= 64 && highest > 80 && highest <= 105) warnings.push_back({"phred64", name + ": the quality values look like the old Illumina format (Phred+64). Quality numbers in the report are too high."});
    stats.reads += fileReads; stats.bases += fileBases;
  }

  ReadCounts result() {
    std::size_t bins = BINS;
    while (bins > 0 && !qualityCount[bins - 1]) bins--;
    for (std::size_t i = 0; i < bins; i++) {             // the mean, rounded to 2 decimals; exact ties go up
      const double hundredfold = qualityCount[i] ? 100 * double(qualitySum[i]) / double(qualityCount[i]) : 0, whole = std::floor(hundredfold);
      stats.quality.push_back((hundredfold - whole >= 0.5 ? whole + 1 : whole) / 100);
    }
    ReadCounts out(counters.size());
    run.pool.each(counters.size(), [&](std::size_t g) { out[g] = counters[g].result(); });
    return out;
  }

 private:
  enum Line { HEADER, BASES, PLUS, QUALITY };
  static constexpr std::size_t BATCH = 1 << 17;          // bytes; small enough for the cache of one processor core

  [[noreturn]] void refuse(const std::string& why) {
    countBatches();                                      // a mistake in an earlier read comes first
    throw InputError(name + ": " + why);
  }

  // Takes the next piece of the text. Returns false when the depth is enough.
  bool add(const u8* data, std::size_t size) {
    if (size == 0) return true;
    if (first) { checkFileKind(name, data, size, true); first = false; }
    if (!std::memchr(data, '\r', size)) return cut(data, data + size);
    carriageReturn = true;                               // Windows line ends: remove them
    clean.resize(size);
    clean.erase(std::remove_copy(data, data + size, clean.begin(), u8('\r')), clean.end());
    return cut(clean.data(), clean.data() + clean.size());
  }

  bool cut(const u8* p, const u8* end) {
    while (p < end) {
      if (lineStart && line == HEADER) {
        if (*p == '\n') { newline = true; p++; continue; }   // empty lines between two reads are allowed
        if (*p != '@') refuse("read " + std::to_string(fileReads + 1) + " does not start with \"@\". The file is damaged, or its reads use more than four lines.");
      }
      if (lineStart && line == PLUS && *p != '+') refuse("read " + std::to_string(fileReads + 1) + " has no \"+\" line. The file is damaged, or its reads use more than four lines.");
      const std::size_t length = std::min(std::size_t(end - p), BATCH);
      const u8* const found = static_cast<const u8*>(std::memchr(p, '\n', length));
      const u8* const stop = found ? found : p + length;
      if (line == BASES || line == QUALITY) store(p, stop, found != nullptr);
      lineStart = found != nullptr;
      p = found ? stop + 1 : stop;
      if (!found) continue;
      newline = true;
      if (line == HEADER) { line = BASES; column = 0; }
      else if (line == BASES) { line = PLUS; readLength = column; }
      else if (line == PLUS) { line = QUALITY; column = 0; }
      else {
        if (column != readLength) refuse("read " + std::to_string(fileReads + 1) + " has " + std::to_string(readLength) + " bases but " + std::to_string(column) + " quality values. The file is damaged.");
        line = HEADER;
        fileReads++; fileBases += readLength;
        stats.minLength = std::min(stats.minLength, int(readLength));
        stats.maxLength = std::max(stats.maxLength, int(readLength));
        if (fileReads % 50000 == 0) run.note("Counting reads of genome " + std::string(1, char('A' + own)) + ": " + fixed(double(fileReads) / 1e6, 2) + " million");
        if (fileBases >= maxBases) { stats.capped = true; return false; }
        if (open && open->bases.size() + open->quality.size() >= BATCH) open = nullptr;
      }
    }
    return true;
  }

  // Adds a part of a line to the open batch.
  void store(const u8* from, const u8* to, bool lineEnds) {
    if (!open) begin(nullptr, 0);
    if (!lineEnds && open->bases.size() + open->quality.size() >= 4 * BATCH) {   // a very long read is shared by several batches
      u8 context[S::k - 1];
      const std::size_t n = line == BASES ? std::size_t(std::min<i64>(column, S::k - 1)) : 0;
      std::copy(open->bases.end() - std::ptrdiff_t(n), open->bases.end(), context);
      begin(context, n);
    }
    std::vector<u8>& text = line == BASES ? open->bases : open->quality;
    text.insert(text.end(), from, to);
    if (lineEnds) text.push_back('\n');
    column += to - from;
    if (line == BASES && column > LONGEST_READ) refuse("read " + std::to_string(fileReads + 1) + " has more than " + std::to_string(LONGEST_READ / 1000000) + " million bases. The file is damaged.");
  }

  void begin(const u8* context, std::size_t n) {
    if (used == batches.size()) countBatches();
    open = &batches[used++];
    open->context = n;
    open->bases.assign(context, context + n);
    open->quality.clear();
    open->firstQuality = fileReads + 1;
    open->firstBases = line == QUALITY ? fileReads + 2 : fileReads + 1;
    open->column = line == QUALITY ? std::size_t(column) : 0;
  }

  // Counts all waiting batches. If several reads have a mistake, the first one in the file is reported.
  void countBatches() {
    const std::size_t n = used;
    used = 0; open = nullptr;
    if (n == 0) return;
    run.pool.each(n + 1, [&](std::size_t i) {
      run.check();
      if (i > 0) { countBatch(batches[i - 1]); return; }
      double sum = stats.errorSum;                       // the last digits depend on the order, so one thread adds in the order of the file
      for (std::size_t b = 0; b < n; b++) for (const u8 c : batches[b].quality) sum += errorOf[c];
      stats.errorSum = sum;
    });
    for (std::size_t b = 0; b < n; b++) {
      const Batch& batch = batches[b];
      stats.unknown += batch.unknown; stats.gc += batch.gc; stats.words += batch.words; stats.wordsFound += batch.found;
      lowest = std::min(lowest, batch.lowest); highest = std::max(highest, batch.highest);
      for (std::size_t i = 0; i < BINS; i++) { qualitySum[i] += batch.sum[i]; qualityCount[i] += batch.count[i]; }
    }
  }

  void countBatch(Batch& b) {
    // Quality values: '!' = 0 to '~' = 93.
    b.sum.fill(0); b.count.fill(0);
    b.lowest = 255; b.highest = 0;
    i64 badQuality = LLONG_MAX, read = b.firstQuality;   // number of the first read with a wrong character
    std::size_t position = b.column;
    for (std::size_t from = 0; from < b.quality.size(); position = 0, read++) {
      const u8* const text = b.quality.data() + from;
      const void* const end = std::memchr(text, '\n', b.quality.size() - from);
      const std::size_t length = end ? std::size_t(static_cast<const u8*>(end) - text) : b.quality.size() - from;
      u8 low = 255, high = 0;
      for (std::size_t i = 0; i < length; i++) { low = std::min(low, text[i]); high = std::max(high, text[i]); }
      if (length && (low < 33 || high > 126)) { badQuality = read; break; }
      b.lowest = std::min(b.lowest, low); b.highest = std::max(b.highest, high);
      const std::size_t direct = position < BINS ? std::min(length, BINS - position) : 0;
      for (std::size_t i = 0; i < direct; i++) { b.sum[position + i] += u32(text[i] - 33); b.count[position + i]++; }
      for (std::size_t i = direct; i < length; i++) { b.sum[BINS - 1] += u32(text[i] - 33); b.count[BINS - 1]++; }
      from += length + 1;
    }
    // Letters become codes, and parts of reads without an unknown letter are collected.
    constexpr std::size_t MOST = 256;                    // k-mers in one part
    std::vector<Part> parts;
    const std::size_t length = b.bases.size();
    b.bases.resize(length + 1 + 8, '\n');
    std::size_t known = 0;                               // known letters before this place
    b.unknown = b.gc = b.words = b.found = 0;
    for (std::size_t i = 0; i <= length; i++) {
      const u8 letter = b.bases[i], code = b.bases[i] = CODE[letter];
      if (code < 4) {
        if (++known >= S::k && (known - S::k) % MOST == 0) {
          parts.emplace_back();
          parts.back().moveTo(b.bases.data(), i);
          parts.back().end = i + MOST;
        }
        b.gc += i >= b.context && (code == 1 || code == 2);
        continue;
      }
      if (known >= S::k) parts.back().end = std::min(parts.back().end, i);
      known = 0;
      b.unknown += i >= b.context && code == UNKNOWN;
      if (code != BAD) continue;
      const i64 bad = b.firstBases + std::count(b.bases.begin(), b.bases.begin() + std::ptrdiff_t(i), LINE_END);
      if (bad > badQuality) break;
      throw InputError(name + ": read " + std::to_string(bad) + " has a character that is not a DNA letter (" + showByte(letter) + ").");
    }
    if (badQuality != LLONG_MAX) throw InputError(name + ": read " + std::to_string(badQuality) + " has a quality character that is not allowed.");
    for (const Part& part : parts) b.words += i64(part.end - part.last);
    for (std::size_t g = 0; g < counters.size(); g++) {
      const i64 found = counters[g].count(b.bases.data(), parts);
      if (g == own) b.found = found;
    }
  }

  const std::size_t own;
  ReadStats& stats;
  Run& run;
  std::vector<KmerCounter> counters;                     // one for each genome
  std::vector<Batch> batches;
  std::size_t used = 0;                                  // batches with data
  Batch* open = nullptr;                                 // the batch that gets the next lines
  std::array<double, 256> errorOf{};                     // chance of a wrong base for each quality character; 0 for a line end
  std::array<i64, BINS> qualitySum{}, qualityCount{};
  // the current file
  std::string name;
  std::vector<u8> clean;
  Line line = HEADER;
  bool first = true, lineStart = true, newline = false, carriageReturn = false;
  i64 maxBases = 0, fileReads = 0, fileBases = 0, column = 0, readLength = 0;
  u8 lowest = 255, highest = 0;
};

}  // namespace

ReadCounts countReads(std::span<const SourceFile> files, const std::vector<const KmerTable*>& tables, int own,
                      int genomeLength, ReadStats& stats, Warnings& warnings, Run& run) {
  stats = ReadStats();
  stats.files = int(files.size());
  stats.minLength = INT_MAX;
  FastqReader reader(tables, own, stats, run);
  for (const SourceFile& file : files) reader.readFile(file, i64(S::readDepthCap) * genomeLength / i64(files.size()), warnings);
  if (stats.minLength == INT_MAX) stats.minLength = 0;
  return reader.result();
}

namespace {

// Median of some counts, empty if there are none. It changes their order.
std::optional<double> medianCount(std::vector<u16>::iterator from, std::vector<u16>::iterator to) {
  if (from == to) return std::nullopt;
  const auto middle = from + (to - from) / 2;
  std::nth_element(from, middle, to);
  return (to - from) % 2 ? double(*middle) : (double(*std::max_element(from, middle)) + *middle) / 2;
}

// Walks along each contig: its depth, the depth of its windows, and the stretches without support by reads.
void walkContigs(const Genome& genome, const KmerTable& table, const std::vector<u16>& count, int window, ReadStats& stats, Pool& pool) {
  constexpr u32 LATER = ~u32(0);                         // a later copy of a k-mer: the table knows only the place of the first one
  std::vector<u32> at(genome.seq.size(), LATER);         // for the k-mer that starts here: 2 * its count, + 1 if the genome has it once
  eachPart(pool, std::size_t(table.slots()), 1 << 16, [&](std::size_t from, std::size_t to) {
    for (std::size_t s = from; s < to; s++)
      if (const int copies = table.count(int(s))) at[std::size_t(table.first(int(s)))] = u32(count[s]) * 2 + (copies == 1);
  });

  std::vector<Unsupported> all;
  for (std::size_t c = 0; c < genome.contigs.size(); c++) {
    const Contig& contig = genome.contigs[c];
    std::vector<u16> once;                               // counts of the k-mers that the genome has once
    once.reserve(std::size_t(contig.length));
    const std::size_t firstWindow = stats.depthTrack.size();
    std::size_t windowBegin = 0;                         // where the counts of this window begin
    int windowNow = 0;
    stats.depthTrack.resize(firstWindow + std::size_t((contig.length - 1) / window + 1));
    const auto endWindow = [&] {
      stats.depthTrack[firstWindow + std::size_t(windowNow)] = medianCount(once.begin() + std::ptrdiff_t(windowBegin), once.end());
      windowBegin = once.size();
    };

    // A run is a row of k-mers that no read has. A base has support if any k-mer over it is in the reads. So one wrong
    // base makes a run of k k-mers, but a stretch of only one base. If a base is missing between two others, the run
    // has k - 1 k-mers, and each base still has support: then length = 0, and start is the base behind the wrong place.
    int first = -1, last = -1, previous = -2;            // the run, and the k-mer before this one
    bool readsBefore = false;                            // the k-mer directly before the run is in the reads
    const auto endRun = [&](bool readsBehind) {
      if (first < 0) return;
      const int from = readsBefore ? first + S::k - 1 : first, to = readsBehind ? last + 1 : last + S::k;
      all.push_back({int(c), (from < to ? from : (from + to) / 2) - contig.start, std::max(0, to - from), last - first + 1});
      first = -1;
    };
    forEachKmer(genome.seq.data(), contig.start, contig.start + contig.length, [&](int p, int, u64 kmer) {
      const u32 known = at[std::size_t(p)];
      const u32 reads = known == LATER ? count[std::size_t(table.find(kmer))] : known / 2;
      if (known != LATER && known % 2) {
        if (const int w = (p - contig.start) / window; w != windowNow) { endWindow(); windowNow = w; }
        once.push_back(u16(reads));
      }
      const bool next = p == previous + 1;               // false: this is the first k-mer, or there are unknown letters in between
      previous = p;
      if (reads || !next) endRun(next);
      if (reads) return;
      if (first < 0) { first = p; readsBefore = next; }
      last = p;
    });
    endRun(false);
    endWindow();
    stats.contigDepth.push_back(medianCount(once.begin(), once.end()));
  }

  stats.unsupportedCount = int(all.size());
  for (const Unsupported& u : all) stats.unsupportedBases += u.length;
  const auto longer = [](const Unsupported& x, const Unsupported& y) { return std::tuple(-x.length, -x.words, x.contig, x.start) < std::tuple(-y.length, -y.words, y.contig, y.start); };
  const std::size_t listed = std::min<std::size_t>(all.size(), 200);
  std::partial_sort(all.begin(), all.begin() + std::ptrdiff_t(listed), all.end(), longer);
  stats.unsupported.assign(all.begin(), all.begin() + std::ptrdiff_t(listed));
}

}  // namespace

// Depth, completeness and quality value of one assembly, from its own reads.
void assessAssembly(const Genome& genome, const KmerTable& table, const std::vector<u16>& count, int window, ReadStats& stats, Pool& pool) {
  std::vector<int> slots(FULL + 1);                      // slots[c] = single-copy k-mers that occur c times in the reads
  int single = 0, missing = 0;
  for (int s = 0; s < table.slots(); s++) {
    if (!table.count(s)) continue;
    const u16 c = count[std::size_t(s)];
    if (c == 0) missing++;
    if (table.count(s) == 1) { single++; slots[c]++; }
  }
  const auto ranked = [&](int rank) {                    // the count at this place of the sorted list
    std::size_t c = 0;
    for (int before = slots[0]; before <= rank; before += slots[c]) c++;
    return double(c);
  };
  // median k-mer depth of single-copy sequence
  const double depth = single == 0 ? 0 : single % 2 ? ranked(single / 2) : (ranked(single / 2 - 1) + ranked(single / 2)) / 2;
  stats.histogram.assign(std::size_t(std::max(20, std::min(400, int(std::ceil(depth * 2.5)) + 1))), 0);
  for (std::size_t c = 0; c < slots.size(); c++) stats.histogram[std::min(c, stats.histogram.size() - 1)] += slots[c];
  const double lost = double(missing) / table.distinct, error = 1 - power(1 - lost, 1.0 / S::k);   // Rhie et al. 2020
  stats.meanLength = double(stats.bases) / double(stats.reads);
  stats.baseDepth = double(stats.bases) / genome.length;
  stats.kmerDepth = depth;
  stats.missing = missing; stats.distinct = table.distinct;
  stats.seen = 1 - lost;
  if (missing) stats.qv = -10 * log10Of(error);
  stats.meanError = stats.errorSum / double(stats.bases);
  stats.foundShare = stats.words ? double(stats.wordsFound) / double(stats.words) : 0;
  stats.threshold = std::max(S::minReadSupport, int(std::ceil(depth / 10)));
  walkContigs(genome, table, count, window, stats, pool);
}

namespace {

// Median read count of the k-mers that show one allele: they cover the variant, occur once in their own
// assembly, and do not occur in the other assembly. Empty if there is no such k-mer.
std::optional<double> alleleSupport(const Seq& seq, int from, int to, const KmerTable& table, const std::vector<u16>& count, const KmerTable& other) {
  std::vector<double> found;
  const int end = std::min(int(seq.size()), std::min(to, from + 200) + S::k);
  forEachKmer(seq.data(), std::max(0, from - S::k + 1), end, [&](int, int, u64 kmer) {
    const int slot = table.find(kmer);
    if (slot >= 0 && table.count(slot) == 1 && other.find(kmer) < 0) found.push_back(count[std::size_t(slot)]);
  });
  if (found.empty()) return std::nullopt;
  return median(std::move(found));
}

}  // namespace

// Adds a verdict to each variant: do the reads of one genome show its own allele?
Judged judgeVariants(std::vector<Variant>& variants, int side, const Genome& x, const Genome& y, const KmerTable& tableX, const KmerTable& tableY,
                     const std::vector<u16>& countX, const std::vector<u16>& countY, int threshold, Pool& pool) {
  eachPart(pool, variants.size(), 256, [&](std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; i++) {
      Variant& v = variants[i];
      const int shift = v.last - v.a;                    // an indel can have several equal positions: use the bases of all of them
      const int lastX = v.type == DEL ? v.a + v.length - 1 + shift : v.type == INS ? v.a + 1 + shift : v.a;
      const int firstY = v.type == DEL ? v.b - shift : v.b;
      const int lastY = v.type == INS ? v.b + v.length - 1 + shift : v.type == DEL ? v.b + 1 + shift : v.b;
      Evidence& e = v.reads[side];
      e.own = alleleSupport(x.seq, v.a, lastX, tableX, countX, tableY);
      e.other = alleleSupport(y.seq, firstY, lastY, tableY, countY, tableX);
      if (side == 1) std::swap(e.own, e.other);
      const bool ownSeen = e.own && *e.own >= threshold, otherSeen = e.other && *e.other >= threshold;
      e.verdict = !e.own || !e.other || (!ownSeen && !otherSeen) ? UNCLEAR : ownSeen && otherSeen ? MIXED : ownSeen ? SUPPORTED : CONTRADICTED;
    }
  });
  Judged out;
  for (const Variant& v : variants) {
    const Verdict verdict = v.reads[side].verdict;
    (verdict == SUPPORTED ? out.supported : verdict == CONTRADICTED ? out.contradicted : verdict == MIXED ? out.mixed : out.unclear)++;
  }
  return out;
}

}  // namespace gz
