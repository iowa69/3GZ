// kmers.cpp - k-mer tables and everything that needs no positions: Jaccard, Mash distance, composition.
//
// A k-mer and its reverse complement are the same word on the two strands. We keep the smaller of the two
// (the "canonical" k-mer). A 21-mer needs 42 bits.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>

#include "engine.hpp"
#if defined(_MSC_VER) && defined(_M_X64)
#include <xmmintrin.h>
#endif

namespace gz {
namespace {

constexpr u64 EMPTY = ~u64(0);                           // a free slot; no k-mer has this value
constexpr int BATCH = 128;                               // k-mers that we handle together

inline u64 hashKmer(u64 kmer) {
  kmer *= 0x9E3779B97F4A7C15u;
  return kmer ^ kmer >> 32;
}

// Asks the processor to load this place now, because we need it soon. Most of the time of a large table is
// waiting for memory; with a batch of requests we wait only once. This never changes a result.
inline void prefetch(const void* place) {
#if defined(__GNUC__) || defined(__clang__)
  __builtin_prefetch(place);
#elif defined(_MSC_VER) && defined(_M_X64)
  _mm_prefetch(static_cast<const char*>(place), _MM_HINT_T0);
#else
  static_cast<void>(place);
#endif
}

}  // namespace

// ---------------------------------------------------------------- the table

KmerTable::KmerTable(const u8* seq, int size, const Run* run) {
  std::size_t n = 4096;
  while (double(n) < size * 1.6) n *= 2;                 // at least 37% of the slots stay free, so every search ends
  key.assign(n, EMPTY);
  where.resize(n);
  copies.resize(n);
  mask = n - 1;
  struct { u64 kmer, slot; u32 place; } batch[BATCH];
  int held = 0;
  const auto store = [&] {
    if (run) run->check();
    for (int i = 0; i < held; i++) {
      const u64 kmer = batch[i].kmer;
      std::size_t slot = batch[i].slot;
      while (key[slot] != kmer && key[slot] != EMPTY) slot = (slot + 1) & mask;
      if (key[slot] == EMPTY) { key[slot] = kmer; where[slot] = batch[i].place; copies[slot] = 1; distinct++; }
      else if (copies[slot] < 65535) copies[slot]++;
    }
    total += held;
    held = 0;
  };
  forEachKmer(seq, 0, size, [&](int start, int strand, u64 kmer) {
    const u64 slot = hashKmer(kmer) & mask;
    prefetch(&key[slot]); prefetch(&where[slot]); prefetch(&copies[slot]);
    batch[held++] = {kmer, slot, u32(start) << 1 | u32(strand)};
    if (held == BATCH) store();
  });
  store();
}

int KmerTable::find(u64 kmer) const {
  if (key.empty()) return -1;
  for (std::size_t slot = hashKmer(kmer) & mask; key[slot] != EMPTY; slot = (slot + 1) & mask) if (key[slot] == kmer) return int(slot);
  return -1;
}

void KmerTable::findAll(const u64* kmers, int* found, int n) const {
  if (key.empty()) { std::fill(found, found + n, -1); return; }
  for (int from = 0; from < n; from += BATCH) {
    const int to = std::min(n, from + BATCH);
    for (int i = from; i < to; i++) {
      const u64 slot = hashKmer(kmers[i]) & mask;
      prefetch(&key[slot]); prefetch(&copies[slot]);     // the next question is nearly always count()
    }
    for (int i = from; i < to; i++) found[i] = find(kmers[i]);
  }
}

// A unique k-mer has only one place, and the table knows it. So we need no search: mark all these places,
// then walk along the genome. The places come in random order; with one bit for each base they stay in the cache.
Seq uniqueCoverage(const Seq& seq, const KmerTable& table) {
  std::vector<u64> starts(seq.size() / 64 + 1);
  for (int slot = 0; slot < table.slots(); slot++) {
    const auto start = unsigned(table.first(slot));      // 0 for a free slot, which adds no bit
    starts[start / 64] |= u64(table.count(slot) == 1) << (start % 64);
  }
  Seq covered(seq.size());
  std::size_t end = 0;                                   // end of the last unique k-mer
  for (std::size_t p = 0; p < covered.size(); p++) {
    if (starts[p / 64] >> (p % 64) & 1) end = p + std::size_t(S::k);
    covered[p] = p < end;
  }
  return covered;
}

// ---------------------------------------------------------------- shared k-mers

namespace {

struct Common { int inB = 0, inC = 0, inBoth = 0; };

// How many distinct k-mers of a are in b, in c, and in both. c may be missing.
Common countCommon(const KmerTable& a, const KmerTable& b, const KmerTable* c, Pool& pool) {
  std::atomic<int> inB{0}, inC{0}, inBoth{0};
  eachPart(pool, std::size_t(a.slots()), 1 << 16, [&](std::size_t from, std::size_t to) {
    u64 kmers[BATCH]{};
    int slotB[BATCH], slotC[BATCH], held = 0;
    Common sum;
    std::fill(slotC, slotC + BATCH, -1);
    const auto search = [&] {
      b.findAll(kmers, slotB, held);
      if (c) c->findAll(kmers, slotC, held);
      for (int i = 0; i < held; i++) { sum.inB += slotB[i] >= 0; sum.inC += slotC[i] >= 0; sum.inBoth += slotB[i] >= 0 && slotC[i] >= 0; }
      held = 0;
    };
    for (std::size_t slot = from; slot < to; slot++) {
      kmers[held] = a.kmerAt(int(slot));
      held += a.count(int(slot)) > 0;
      if (held == BATCH) search();
    }
    search();
    inB += sum.inB; inC += sum.inC; inBoth += sum.inBoth;
  });
  return {inB, inC, inBoth};
}

}  // namespace

// Exact set comparison of two genomes. No sampling, so there is no sampling error.
KmerSimilarity kmerSimilarity(const KmerTable& a, const KmerTable& b, Pool& pool) {
  KmerSimilarity r;
  r.shared = a.slots() <= b.slots() ? countCommon(a, b, nullptr, pool).inB : countCommon(b, a, nullptr, pool).inB;
  r.distinctA = a.distinct;
  r.distinctB = b.distinct;
  const double shared = r.shared;
  r.jaccard = shared / (double(a.distinct) + b.distinct - shared);
  r.containA = shared / a.distinct;
  r.containB = shared / b.distinct;
  if (r.shared) {                                        // Ondov et al. 2016
    r.mash = std::max(0.0, -ln(2 * r.jaccard / (1 + r.jaccard)) / S::k);
    r.mashIdentity = 100 * (1 - *r.mash);
    r.containIdentity = 100 * power(std::max(r.containA, r.containB), 1.0 / S::k);
  }
  return r;
}

std::vector<std::pair<std::string, int>> kmerSharing(const std::vector<const KmerTable*>& tables, Pool& pool) {
  const KmerTable &a = *tables.at(0), &b = *tables.at(1);
  if (tables.size() == 2) {
    const int ab = countCommon(a, b, nullptr, pool).inB;
    return {{"A", a.distinct - ab}, {"B", b.distinct - ab}, {"AB", ab}};
  }
  const KmerTable& c = *tables.at(2);
  const Common ofA = countCommon(a, b, &c, pool);
  const int all = ofA.inBoth, ab = ofA.inB - all, ac = ofA.inC - all, bc = countCommon(b, c, nullptr, pool).inB - all;
  return {{"A", a.distinct - ab - ac - all}, {"B", b.distinct - ab - bc - all}, {"C", c.distinct - ac - bc - all},
          {"AB", ab}, {"AC", ac}, {"BC", bc}, {"ABC", all}};
}

// ---------------------------------------------------------------- composition

// Tetranucleotide z-scores (Teeling et al. 2004), counted on both strands.
std::vector<double> tetraZ(const Genome& genome) {
  // One strand is enough: a word on this strand is its reverse complement on the other one.
  // Each word of 4 bases contains one new word of 2 and one of 3 bases. We only add those at the start of a run.
  std::array<int, 16> two{};
  std::array<int, 64> three{};
  std::array<int, 256> four{};
  std::size_t word = 0;
  int run = 0;
  for (const u8 base : genome.seq) {
    if (base > 3) { run = 0; continue; }
    word = (word << 2 | base) & 255;
    run++;
    if (run >= 4) four[word]++; else if (run == 3) three[word & 63]++; else if (run == 2) two[word & 15]++;
  }
  for (std::size_t w = 0; w < 256; w++) three[w & 63] += four[w];
  for (std::size_t w = 0; w < 64; w++) two[w & 15] += three[w];
  const auto bothStrands = [](const int* count, std::size_t w, int length) {
    std::size_t other = 0;                               // the reverse complement of w
    for (int i = 0; i < length; i++) other = other << 2 | (3 - (w >> (2 * i) & 3));
    return double(count[w]) + double(count[other]);
  };
  std::vector<double> z(256);
  for (std::size_t w = 0; w < 256; w++) {
    const double left = bothStrands(three.data(), w >> 2, 3), right = bothStrands(three.data(), w & 63, 3), middle = bothStrands(two.data(), w >> 2 & 15, 2);
    if (middle == 0) continue;
    const double expected = left * right / middle;
    const double variance = expected * (middle - left) * (middle - right) / (middle * middle);
    z[w] = variance > 0 ? (bothStrands(four.data(), w, 4) - expected) / std::sqrt(variance) : 0;
  }
  return z;
}

int gcWindowSize(const Genome& genome) { return std::max(1000, (genome.length + 399999) / 400000 * 1000); }

// GC content in windows along the genome, for the composition graph.
std::vector<std::optional<double>> gcWindows(const Genome& genome, int size) {
  std::vector<std::optional<double>> out;
  for (const Contig& contig : genome.contigs)
    for (int from = 0; from < contig.length; from += size) {
      i64 gc = 0, known = 0;
      const int to = contig.length - from > size ? from + size : contig.length;
      for (int p = contig.start + from; p < contig.start + to; p++) {
        const u8 base = genome.seq[std::size_t(p)];
        known += base < 4;
        gc += base == 1 || base == 2;
      }
      if (known) out.push_back(double((20000 * gc + known) / (2 * known)) / 100);   // hundredths of a percent; exact ties go up
      else out.push_back(std::nullopt);
    }
  return out;
}

}  // namespace gz
