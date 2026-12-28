// proteins.cpp - predicted genes, protein comparison (AAI), and the effect of each variant on a protein.
//
// We predict open reading frames (ORFs), not real genes: from a start codon (ATG, GTG, TTG) to the next
// stop codon, at least 100 amino acids. The start position is uncertain, and small genes are missed.
#include <algorithm>
#include <array>
#include <numeric>
#include <string_view>
#include <unordered_map>

#include "engine.hpp"

namespace gz {
namespace {

using Protein = std::vector<u8>;

constexpr int KNOWN = 20, LETTERS = 22;                  // 20 amino acids, stop and unknown (X)
constexpr u8 METHIONINE = 12, STOP = 20, AA_UNKNOWN = 21;

// Genetic code 11 (bacteria), codons in the order A C G T: AAA AAC AAG AAT ACA ...
const std::array<u8, 64> CODON = [] {
  constexpr std::string_view code11 = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
  std::array<u8, 64> table{};
  for (std::size_t i = 0; i < 64; i++) table[i] = u8(std::string_view(AMINO).find(code11[i]));
  return table;
}();

constexpr signed char BLOSUM62[KNOWN][KNOWN] = {         // in the order of AMINO
  {4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0}, {-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
  {-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3}, {-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
  {0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1}, {-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
  {-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2}, {0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
  {-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3}, {-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
  {-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1}, {-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
  {-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1}, {-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
  {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2}, {1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
  {0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0}, {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
  {-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1}, {0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4}};
constexpr int pairScore(u8 a, u8 b) { return a < KNOWN && b < KNOWN ? BLOSUM62[a][b] : a == AA_UNKNOWN || b == AA_UNKNOWN ? -1 : -4; }

constexpr int NEW_GAP = S::protGapOpen + S::protGapExtend, LONGER_GAP = S::protGapExtend;

inline u8 codonAt(const u8* s) { return s[0] < 4 && s[1] < 4 && s[2] < 4 ? CODON[std::size_t(s[0] << 4 | s[1] << 2 | s[2])] : AA_UNKNOWN; }

// ---------------------------------------------------------------- words of 4 amino acids

constexpr u32 WORDS = 20 * 20 * 20 * 20;                 // number of different words
using WordList = std::vector<u64>;                       // word << 32 | position, sorted
constexpr u32 wordOf(u64 entry) { return u32(entry >> 32); }

// All words of a protein. Words with an unknown letter are left out.
WordList wordsOf(const Protein& p) {
  WordList out, sorted;
  out.reserve(p.size());
  u32 word = 0;
  int known = 0;
  for (std::size_t i = 0; i < p.size(); i++) {
    if (p[i] >= KNOWN) { known = 0; continue; }
    word = (word * 20 + p[i]) % WORDS;
    if (++known >= 4) out.push_back(u64(word) << 32 | (i - 3));
  }
  sorted.resize(out.size());
  for (const int digit : {32, 41}) {                     // radix sort: the low 9 bits of the word, then the high 9 bits
    std::array<u32, 512> next{};
    for (const u64 entry : out) next[entry >> digit & 511]++;
    std::exclusive_scan(next.begin(), next.end(), next.begin(), u32(0));
    for (const u64 entry : out) sorted[next[entry >> digit & 511]++] = entry;
    out.swap(sorted);
  }
  return out;
}

// For each word: which proteins have it? One list for all words, made with a counting sort.
struct WordIndex {
  std::vector<u32> start = std::vector<u32>(WORDS + 1), protein;
  explicit WordIndex(const std::vector<WordList>& lists) {
    const auto eachWord = [&](const auto& visit) {
      for (std::size_t t = 0; t < lists.size(); t++)
        for (std::size_t i = 0; i < lists[t].size(); i++)
          if (i == 0 || wordOf(lists[t][i]) != wordOf(lists[t][i - 1])) visit(wordOf(lists[t][i]), u32(t));
    };
    eachWord([&](u32 word, u32) { start[word + 1]++; });
    std::partial_sum(start.begin(), start.end(), start.begin());
    protein.resize(start.back());
    std::vector<u32> next(start.begin(), start.end() - 1);
    eachWord([&](u32 word, u32 t) { protein[next[word]++] = t; });
  }
};

// ---------------------------------------------------------------- the diagonal with most shared words

// Number theoretic transform: a Fourier transform with whole numbers modulo a prime, so it has no rounding errors.
constexpr u64 PRIME = 469762049;                         // 7 * 2^26 + 1, with the primitive root 3

u64 powerModulo(u64 x, u64 e) {
  u64 out = 1;
  for (; e; e >>= 1, x = x * x % PRIME) if (e & 1) out = out * x % PRIME;
  return out;
}

void transform(std::vector<u32>& v, bool back, const Run& run) {
  const std::size_t n = v.size();                        // a power of two
  for (std::size_t i = 1, j = 0; i < n; i++) {           // j = i with its bits in the opposite order
    std::size_t bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) std::swap(v[i], v[j]);
  }
  std::vector<u32> root(n / 2);
  for (std::size_t half = 1; half < n; half *= 2) {
    run.check();
    const u64 step = powerModulo(3, back ? PRIME - 1 - (PRIME - 1) / (2 * half) : (PRIME - 1) / (2 * half));
    u64 r = 1;
    for (std::size_t k = 0; k < half; k++, r = r * step % PRIME) root[k] = u32(r);
    for (std::size_t at = 0; at < n; at += 2 * half)
      for (std::size_t k = at; k < at + half; k++) {
        const u32 a = v[k], b = u32(u64(v[k + half]) * root[k - at] % PRIME);
        v[k] = a + b < PRIME ? a + b : u32(a + b - PRIME);
        v[k + half] = a >= b ? a - b : u32(a + PRIME - b);
      }
  }
  if (!back) return;
  const u64 scale = powerModulo(n, PRIME - 2);
  for (u32& x : v) x = u32(x * scale % PRIME);
}

// The diagonal (position in y minus position in x) that has most shared words. If two are equal, the lower one.
int bestDiagonal(const WordList& x, const WordList& y, int lengthX, int lengthY, const Run& run) {
  std::vector<u32> votes(std::size_t(lengthX + lengthY));   // votes[d + lengthX]
  std::size_t size = 2;
  while (size < votes.size()) size *= 2;
  std::vector<u32> sum;                                  // transformed votes of very frequent words
  for (std::size_t i = 0, j = 0; i < x.size() && j < y.size();) {
    const u32 word = wordOf(x[i]);
    const u32 other = wordOf(y[j]);
    if (word != other) { i += word < other; j += word > other; continue; }
    std::size_t endI = i, endJ = j;
    while (endI < x.size() && wordOf(x[endI]) == word) endI++;
    while (endJ < y.size() && wordOf(y[endJ]) == word) endJ++;
    if ((endI - i) * (endJ - j) <= 100 * size) {
      for (std::size_t q = j; q < endJ; q++) {
        run.check();
        const u32 zero = u32(y[q]) + u32(lengthX);
        for (std::size_t p = i; p < endI; p++) votes[zero - u32(x[p])]++;
      }
    } else {
      // A long protein that is one simple repeat has up to 10^13 pairs of equal words. Then we do not visit the pairs:
      // the votes are the product of two polynomials. The product is exact, because no count can reach PRIME.
      std::vector<u32> px(size), py(size);
      for (std::size_t p = i; p < endI; p++) px[std::size_t(lengthX) - u32(x[p])] = 1;
      for (std::size_t q = j; q < endJ; q++) py[u32(y[q])] = 1;
      transform(px, false, run);
      transform(py, false, run);
      sum.resize(size);
      for (std::size_t k = 0; k < size; k++) sum[k] = u32((sum[k] + u64(px[k]) * py[k]) % PRIME);
    }
    i = endI; j = endJ;
  }
  if (!sum.empty()) {
    transform(sum, true, run);
    for (std::size_t d = 0; d < votes.size(); d++) votes[d] += sum[d];
  }
  return int(std::max_element(votes.begin(), votes.end()) - votes.begin()) - lengthX;
}

// ---------------------------------------------------------------- Smith-Waterman alignment with affine gaps, inside a band
//
// Row i belongs to x[i]. Cell k of this row is the pair x[i], y[i + shift - BAND + k]. So the cell before it on
// the diagonal is cell k of the row above, and the cell above it is cell k + 1 of the row above.
// Each step of a row is one simple loop over all cells, so compilers can calculate 8 cells at once.

constexpr int BAND = S::protBand, WIDTH = 2 * BAND + 1;
constexpr int LANES = (WIDTH + 7) / 8 * 8;               // cells of a row, rounded up to whole registers

struct Aligned { int score = 0, same = 0, columns = 0; double coverX = 0, coverY = 0; };   // cover = aligned part of each protein

// T must be able to hold the score. If scores are equal: first the pair, then the gap in y, then the gap in x; the first best cell.
template <class T, bool ONLY_SCORE>
Aligned bandAlignment(const Protein& x, const Protein& y, int shift, const Run& run) {
  enum : int { END, PAIR, GAP_Y, GAP_X, LONGER_Y = 4, LONGER_X = 8 };
  const int n = int(x.size()), m = int(y.size());
  const auto max = [](T a, T b) { return a > b ? a : b; };
  const std::size_t stride = y.size() + 2 * LANES;
  std::vector<T> profile(LETTERS * stride, T(-1000));    // scores of each letter with all of y; -1000 = outside y
  for (u8 a = 0; a < LETTERS; a++)
    for (std::size_t j = 0; j < y.size(); j++) profile[a * stride + LANES + j] = T(pairScore(a, y[j]));
  std::vector<u8> trace(ONLY_SCORE ? 0 : x.size() * LANES);   // how we came to each cell

  T inside[LANES], bias[LANES];                          // inside = all bits set for a cell of the band
  for (int k = 0; k < LANES; k++) { inside[k] = T(k < WIDTH ? -1 : 0); bias[k] = T(k * LONGER_GAP); }
  // Best score of each cell: H = in total, E = if it ends with a gap in x, F = if it ends with a gap in y.
  T rowH[LANES + 2] = {}, rowE[LANES + 2] = {}, F[LANES + 1] = {}, pair[LANES], step[LANES], listA[3 * LANES] = {}, listB[3 * LANES] = {};
  T *const H = rowH + 1, *const E = rowE + 1;            // H[-1], E[-1] and H[LANES] stay 0
  T *const best = listA + 2 * LANES, *const next = listB + 2 * LANES;
  Aligned out;
  int bestI = -1, bestJ = -1;
  for (int i = std::max(0, -shift - BAND), end = std::min(n, m - shift + BAND); i < end; i++) {   // rows with a cell inside the table
    if (i % 1024 == 0) run.check();
    const T* const score = profile.data() + x[std::size_t(i)] * stride + (LANES + i + shift - BAND);
    T top = 0;
    for (int k = 0; k < LANES; k++) {
      const T longer = T(F[k + 1] - LONGER_GAP), opened = T(H[k + 1] - NEW_GAP);
      F[k] = max(longer, opened);
      pair[k] = T(H[k] + score[k]);
      H[k] = T(max(max(pair[k], F[k]), 0) & inside[k]);
      top = max(top, H[k]);
      if constexpr (!ONLY_SCORE) step[k] = longer > opened ? T(LONGER_Y) : T(0);
    }
    // Gaps in x depend on all cells before them in the row. best[k] becomes the highest H + bias of the cells up to k:
    // first of 1 cell, then of 2, 4, 8 ... cells. We can stop when a longer gap would cost more than the best score.
    for (int k = 0; k < LANES; k++) best[k] = T(H[k] + bias[k]);
    for (int s = 1; s < LANES && s < top - NEW_GAP; s *= 4) {
      for (int k = 0; k < LANES; k++) next[k] = max(best[k], best[k - s]);
      for (int k = 0; k < LANES; k++) best[k] = max(next[k], next[k - 2 * s]);
    }
    for (int k = 0; k < LANES; k++) {
      E[k] = T(best[k - 1] - bias[k] + (LONGER_GAP - NEW_GAP));
      H[k] = T(max(H[k], E[k]) & inside[k]);
    }
    if constexpr (!ONLY_SCORE) {
      u8* const row = trace.data() + std::size_t(i) * LANES;
      for (int k = 0; k < LANES; k++) {
        T how = F[k] > pair[k] ? T(GAP_Y) : T(PAIR);
        how = E[k] > max(pair[k], F[k]) ? T(GAP_X) : how;
        how = H[k] == 0 ? T(END) : how;
        const T longer = T(E[k - 1] - LONGER_GAP) > T(H[k - 1] - NEW_GAP) ? T(LONGER_X) : T(0);
        row[k] = u8(step[k] | how | longer);
      }
    }
    if (top <= out.score) continue;
    out.score = top;
    bestI = i;
    bestJ = i + shift - BAND + int(std::find(H, H + LANES, top) - H);
  }
  if constexpr (!ONLY_SCORE) {                           // walk back from the best cell
    int i = bestI, j = bestJ;
    for (int state = END; i >= 0 && j >= 0;) {
      const int how = trace[std::size_t(i) * LANES + std::size_t(j - (i + shift - BAND))];
      if (state == END) state = how & 3;
      if (state == END) break;
      out.columns++;
      if (state == PAIR) { out.same += x[std::size_t(i)] == y[std::size_t(j)]; i--; j--; state = END; }
      else if (state == GAP_Y) { if (!(how & LONGER_Y)) state = END; i--; }
      else { if (!(how & LONGER_X)) state = END; j--; }
    }
    out.coverX = double(bestI - i) / n; out.coverY = double(bestJ - j) / m;
  }
  return out;
}

template <bool ONLY_SCORE>
Aligned align(const Protein& x, const Protein& y, int shift, const Run& run) {
  const bool small = std::min(x.size(), y.size()) < (32767 - LANES) / 11;   // 11 is the highest score of a pair (W with W)
  return small ? bandAlignment<std::int16_t, ONLY_SCORE>(x, y, shift, run) : bandAlignment<int, ONLY_SCORE>(x, y, shift, run);
}

// ---------------------------------------------------------------- best hits

struct ProteinSet {
  const std::vector<Orf>& orfs;
  std::vector<WordList> words;
  std::unordered_map<std::string_view, int> first;       // the letters of a protein -> the first protein with these letters
};
std::string_view lettersOf(const Orf& orf) { return {reinterpret_cast<const char*>(orf.protein.data()), orf.protein.size()}; }

// The proteins of "to" that can be the best hit of each protein of "from". A list of one protein needs no score:
// an identical protein always has the highest score, and two proteins with a shared word have a score above 0.
std::vector<std::vector<int>> findCandidates(const ProteinSet& from, const ProteinSet& to, Run& run) {
  std::vector<std::vector<int>> out(from.orfs.size());
  const WordIndex index(to.words);
  eachPart(run.pool, out.size(), 16, [&](std::size_t begin, std::size_t end) {
    std::vector<int> shared(to.orfs.size());             // number of words that this protein shares with each protein of "to"
    std::vector<u32> sharing;                            // these proteins, once for each word: first collecting, then counting is faster
    for (std::size_t f = begin; f < end; f++) {
      run.check();
      if (const auto twin = to.first.find(lettersOf(from.orfs[f])); twin != to.first.end()) { out[f] = {twin->second}; continue; }
      std::fill(shared.begin(), shared.end(), 0);
      sharing.clear();
      u32 before = WORDS;
      for (const u64 entry : from.words[f]) {
        const u32 word = wordOf(entry);
        if (word == before) continue;
        before = word;
        sharing.insert(sharing.end(), index.protein.begin() + index.start[word], index.protein.begin() + index.start[word + 1]);
      }
      for (const u32 t : sharing) shared[t]++;
      int most = 0;
      for (const int n : shared) most = std::max(most, n);
      std::vector<int>& list = out[f];                   // at least 2 shared words, and at least a quarter of the best candidate
      const int least = std::max(2, (most + 3) / 4);
      for (std::size_t t = 0; t < shared.size(); t++) if (shared[t] >= least) list.push_back(int(t));
      std::stable_sort(list.begin(), list.end(), [&](int s, int t) { return shared[std::size_t(s)] > shared[std::size_t(t)]; });
      list.resize(std::min<std::size_t>(list.size(), S::protCandidates));
    }
  });
  return out;
}

}  // namespace

// ---------------------------------------------------------------- predicted genes

Orfs predictOrfs(const Genome& genome) {
  enum : u8 { OTHER, START, END };
  static const std::array<u8, 64> kind = [] {
    std::array<u8, 64> table{};
    for (std::size_t c = 0; c < 64; c++) table[c] = CODON[c] == STOP ? END : c == 14 || c == 46 || c == 62 ? START : OTHER;   // ATG GTG TTG
    return table;
  }();
  const int last = int(genome.seq.size()) - 1;
  std::vector<Orf> found;
  for (const int strand : {0, 1}) {
    const Seq& seq = strand ? genome.reverse : genome.seq;
    for (const Contig& c : genome.contigs) {
      const int from = strand ? last - (c.start + c.length - 1) : c.start;
      int start[3] = {-1, -1, -1}, known = 0;            // start = the first start codon after the last stop codon, for each frame
      u32 codon = 0;
      for (int i = from; i < from + c.length; i++) {
        const u8 base = seq[std::size_t(i)];
        if (base > 3) { known = 0; continue; }
        codon = (codon << 2 | base) & 63;
        if (++known < 3 || kind[codon] == OTHER) continue;
        const int p = i - 2;
        int& open = start[(p - from) % 3];
        if (kind[codon] == START) { if (open < 0) open = p; continue; }
        if (open >= 0 && (p - open) / 3 >= S::minOrf) {
          Orf orf;
          orf.strand = strand; orf.oriented = open; orf.aa = (p - open) / 3;
          orf.start = strand ? last - p - 2 : open;
          orf.end = strand ? last - open + 1 : p + 3;
          found.push_back(std::move(orf));
        }
        open = -1;
      }
    }
  }
  std::sort(found.begin(), found.end(), [](const Orf& x, const Orf& y) {
    return x.aa != y.aa ? x.aa > y.aa : x.start != y.start ? x.start < y.start : x.strand < y.strand;
  });
  Orfs out;                                              // longest first; small overlaps are allowed
  out.owner.assign(genome.seq.size(), -1);
  for (Orf& orf : found) {
    const auto from = out.owner.begin() + orf.start, to = out.owner.begin() + orf.end;
    const auto overlap = std::count_if(from, to, [](int id) { return id >= 0; });
    if (overlap > S::orfOverlap && double(overlap) >= 0.1 * (orf.end - orf.start)) continue;
    std::replace(from, to, -1, int(out.list.size()));
    const u8* const seq = (orf.strand ? genome.reverse : genome.seq).data() + orf.oriented;
    orf.protein.resize(std::size_t(orf.aa));
    for (std::size_t i = 0; i < orf.protein.size(); i++) orf.protein[i] = codonAt(seq + 3 * i);
    orf.protein[0] = METHIONINE;                         // GTG and TTG at the start are read as M too
    out.list.push_back(std::move(orf));
  }
  return out;
}

// ---------------------------------------------------------------- reciprocal best hits and their mean identity (AAI)

ProteinComparison compareProteins(const std::vector<Orf>& a, const std::vector<Orf>& b, Run& run) {
  ProteinSet sets[2] = {{a, {}, {}}, {b, {}, {}}};
  for (ProteinSet& set : sets) {
    set.words.resize(set.orfs.size());
    run.pool.each(set.orfs.size(), [&](std::size_t i) { run.check(); set.words[i] = wordsOf(set.orfs[i].protein); });
    for (std::size_t i = 0; i < set.orfs.size(); i++) set.first.try_emplace(lettersOf(set.orfs[i]), int(i));
  }
  std::vector<std::vector<int>> candidates[2];
  run.pool.each(2, [&](std::size_t side) { candidates[side] = findCandidates(sets[side], sets[1 - side], run); });

  const auto diagonal = [&](int f, int t) {
    return bestDiagonal(sets[0].words[std::size_t(f)], sets[1].words[std::size_t(t)], a[std::size_t(f)].aa, b[std::size_t(t)].aa, run);
  };
  // Every pair that needs a score, once: both directions use the same alignment.
  using Pair = std::pair<int, int>;                      // protein of a, protein of b
  const auto pairOf = [](std::size_t side, std::size_t from, int to) { return side == 0 ? Pair(int(from), to) : Pair(to, int(from)); };
  std::vector<Pair> scored;
  for (std::size_t side = 0; side < 2; side++)
    for (std::size_t f = 0; f < candidates[side].size(); f++)
      if (candidates[side][f].size() > 1) for (const int t : candidates[side][f]) scored.push_back(pairOf(side, f, t));
  std::sort(scored.begin(), scored.end());
  scored.erase(std::unique(scored.begin(), scored.end()), scored.end());
  std::vector<int> score(scored.size());
  run.pool.each(scored.size(), [&](std::size_t i) {
    run.check();
    const auto [f, t] = scored[i];
    const Protein &x = a[std::size_t(f)].protein, &y = b[std::size_t(t)].protein;
    score[i] = align<true>(x, y, diagonal(f, t), run).score;
  });

  std::vector<int> best[2];
  for (std::size_t side = 0; side < 2; side++)
    for (std::size_t f = 0; f < candidates[side].size(); f++) {
      const std::vector<int>& list = candidates[side][f];
      int hit = list.size() == 1 ? list[0] : -1, highest = 0;
      if (list.size() > 1)
        for (const int t : list) {                       // if scores are equal, the candidate with more shared words
          const int s = score[std::size_t(std::lower_bound(scored.begin(), scored.end(), pairOf(side, f, t)) - scored.begin())];
          if (s > highest) { highest = s; hit = t; }
        }
      best[side].push_back(hit);
    }

  std::vector<Pair> mutual;                              // the best hit must be the same in both directions
  for (std::size_t f = 0; f < a.size(); f++)
    if (const int t = best[0][f]; t >= 0 && best[1][std::size_t(t)] == int(f)) mutual.emplace_back(int(f), t);
  std::vector<Aligned> aligned(mutual.size());
  run.pool.each(mutual.size(), [&](std::size_t i) {
    run.check();
    const auto [f, t] = mutual[i];
    const Protein &x = a[std::size_t(f)].protein, &y = b[std::size_t(t)].protein;
    if (x == y && std::find(x.begin(), x.end(), AA_UNKNOWN) == x.end()) aligned[i] = {0, int(x.size()), int(x.size()), 1, 1};
    else aligned[i] = align<false>(x, y, diagonal(f, t), run);
  });

  ProteinComparison out;
  double sum = 0;
  for (std::size_t i = 0; i < mutual.size(); i++) {
    const auto [f, t] = mutual[i];
    const Aligned& r = aligned[i];
    const double coverage = a[std::size_t(f)].aa <= b[std::size_t(t)].aa ? r.coverX : r.coverY;   // of the shorter protein
    if (r.same < S::protIdentity * r.columns || coverage < S::protCoverage) continue;
    out.pairs.push_back({f, t, 100.0 * r.same / r.columns, 100 * coverage});
    sum += out.pairs.back().identity;
    out.identical += r.same == r.columns;
  }
  out.countA = int(a.size()); out.countB = int(b.size());
  if (!out.pairs.empty()) {
    out.aai = sum / double(out.pairs.size());
    out.shareUsed = 2 * double(out.pairs.size()) / double(a.size() + b.size());
  }
  return out;
}

// ---------------------------------------------------------------- effect of each variant on the predicted proteins of genome A

void variantEffects(std::vector<Variant>& variants, const Genome& A, const Orfs& orfs, const Seq& alignedA) {
  constexpr u8 NONE = 255;
  const int last = int(A.seq.size()) - 1;
  const auto ownerAt = [&](int p) { return orfs.owner[std::size_t(p)]; };
  Seq snpAt(A.seq.size(), NONE);                         // all SNPs of one codon are read together
  for (const Variant& v : variants) if (v.type == SNP) snpAt[std::size_t(v.a)] = v.alt;
  for (Variant& v : variants) {
    v.orf = -1; v.effect = OUTSIDE; v.aaFrom = v.aaTo = -1; v.codon = 0;
    if (v.type == DEL) {                                 // inside one gene, or does it cut or remove genes?
      int inside = -1, first = -1;
      for (int p = v.a; p < v.a + v.length && inside < 0; p++) {
        const int id = ownerAt(p);
        if (id < 0 || (p > v.a && id == ownerAt(p - 1))) continue;
        if (first < 0) first = id;
        const Orf& orf = orfs.list[std::size_t(id)];
        if (orf.start <= v.a && v.a + v.length <= orf.end) inside = id;
      }
      if (first < 0) continue;
      v.orf = inside >= 0 ? inside : first;
      v.effect = inside < 0 ? GENE_CUT : v.length % 3 ? FRAMESHIFT : IN_FRAME;
      continue;
    }
    if (v.type == INS && ownerAt(v.a) != ownerAt(v.a + 1)) continue;   // between two genes
    v.orf = ownerAt(v.a);
    if (v.orf < 0) continue;
    if (v.type == INS) { v.effect = v.length % 3 ? FRAMESHIFT : IN_FRAME; continue; }
    const Orf& orf = orfs.list[std::size_t(v.orf)];
    const int index = ((orf.strand ? last - v.a : v.a) - orf.oriented) / 3, start = orf.oriented + 3 * index;
    const Seq& seq = orf.strand ? A.reverse : A.seq;
    u8 codon[3];
    for (int i = 0; i < 3; i++) {
      const std::size_t q = std::size_t(start + i), onA = std::size_t(orf.strand ? last - (start + i) : start + i);
      const u8 alt = snpAt[onA];
      codon[i] = alignedA[onA] == 3 ? UNKNOWN            // N in genome A or in genome B
        : alt == NONE ? seq[q] : orf.strand ? u8(3 - alt) : alt;
    }
    v.aaFrom = codonAt(seq.data() + start); v.aaTo = codonAt(codon); v.codon = index + 1;
    v.effect = std::max({codon[0], codon[1], codon[2]}) > 3 ? EFFECT_UNKNOWN : index == 0 ? START_CODON : v.aaFrom == v.aaTo ? SYNONYMOUS
      : v.aaTo == STOP ? STOP_GAINED : v.aaFrom == STOP ? STOP_LOST : MISSENSE;
  }
}

}  // namespace gz
