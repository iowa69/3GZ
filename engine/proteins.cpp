// proteins.cpp - predicted genes, protein comparison (AAI), and the effect of each variant on a protein.
//
// We predict open reading frames (ORFs), not real genes: from a start codon (ATG, GTG, TTG) to the next
// stop codon, at least 100 amino acids. The start position is uncertain, and small genes are missed.
#include <algorithm>
#include <array>
#include <bit>
#include <numeric>
#include <span>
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

constexpr std::size_t TGA = 56;
constexpr bool isStart(const u8* s) { return s[0] != 1 && s[1] == 3 && s[2] == 2; }   // ATG GTG TTG, for known bases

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
constexpr auto SCORE = [] {                              // for all letters: -1 if one is unknown, else -4 for a stop
  std::array<std::array<signed char, LETTERS>, LETTERS> all{};
  for (u8 a = 0; a < LETTERS; a++)
    for (u8 b = 0; b < LETTERS; b++) all[a][b] = static_cast<signed char>(a < KNOWN && b < KNOWN ? BLOSUM62[a][b] : a == AA_UNKNOWN || b == AA_UNKNOWN ? -1 : -4);
  return all;
}();

constexpr int NEW_GAP = S::protGapOpen + S::protGapExtend, LONGER_GAP = S::protGapExtend;

// The most that a letter can add to a score: opposite the same letter. An unknown letter adds nothing.
constexpr auto FULL = [] {
  std::array<int, LETTERS> full{};
  for (std::size_t a = 0; a < KNOWN; a++) full[a] = BLOSUM62[a][a];
  return full;
}();
// What a score loses at least if this letter has another partner or none: from 1 (I and V) to 10 (C). This is less than the cost of a gap.
constexpr auto LOSS = [] {
  std::array<int, KNOWN> loss{};
  for (std::size_t a = 0; a < KNOWN; a++) {
    int second = -1;                                     // opposite an unknown letter
    for (std::size_t b = 0; b < KNOWN; b++) if (b != a) second = std::max(second, int(BLOSUM62[a][b]));
    loss[a] = std::min(FULL[a], FULL[a] - second);
  }
  return loss;
}();
static_assert(std::all_of(LOSS.begin(), LOSS.end(), [](int loss) { return loss >= 1 && loss <= NEW_GAP; }));

inline u8 codonAt(const u8* s) { return s[0] < 4 && s[1] < 4 && s[2] < 4 ? CODON[std::size_t(s[0] << 4 | s[1] << 2 | s[2])] : AA_UNKNOWN; }

// ---------------------------------------------------------------- words of 4 amino acids

constexpr u32 WORDS = 20 * 20 * 20 * 20;                 // number of different words
constexpr u32 NO_WORD = WORDS;                           // it has an unknown letter

}  // namespace

// The words of all predicted proteins of one genome. The comparisons with the other genomes use the same lists.
struct ProteinWords {
  struct Entries { u32 from, to; };                      // the entries of one word
  std::vector<std::size_t> first;                        // the words of protein t are word[first[t]] to word[first[t + 1] - 1], one for each place
  std::vector<u32> word;
  std::vector<Entries> range;                             // [word]
  std::vector<u32> protein, place;                       // an entry: this protein has the word, here for the first time

  explicit ProteinWords(const std::vector<Orf>& orfs) : first(1), range(WORDS + 1) {
    std::size_t size = 0;
    for (const Orf& orf : orfs) first.push_back(size += std::max<std::size_t>(orf.protein.size(), 3) - 3);
    word.reserve(size + AHEAD);
    for (const Orf& orf : orfs) {
      u32 w = 0;
      int known = 0;
      for (std::size_t i = 0; i < orf.protein.size(); i++) {
        if (orf.protein[i] < KNOWN) { w = (w * 20 + orf.protein[i]) % WORDS; known++; } else known = 0;
        if (i >= 3) { word.push_back(known >= 4 ? w : NO_WORD); range[word.back()].to++; }
      }
    }
    u32 sum = 0;                                         // a counting sort; range[w].to is the next free entry of word w
    for (Entries& r : range) { r.from = sum; sum += r.to; r.to = r.from; }
    protein.resize(sum); place.resize(sum);
    word.resize(size + AHEAD, NO_WORD);                  // so that we can look ahead
    for (std::size_t t = 0; t < orfs.size(); t++)
      for (std::size_t i = first[t]; i < first[t + 1]; i++) {
        const u32 soon = range[word[i + AHEAD]].to;
        prefetch(protein.data() + soon); prefetch(place.data() + soon);
        Entries& r = range[word[i]];
        if (word[i] != NO_WORD && (r.to == r.from || protein[r.to - 1] != t)) { protein[r.to] = u32(t); place[r.to++] = u32(i - first[t]); }
      }
  }
  std::span<const u32> of(int t) const { return std::span(word).subspan(first[std::size_t(t)], first[std::size_t(t) + 1] - first[std::size_t(t)]); }

 private:
  static constexpr std::size_t AHEAD = 16;
};

namespace {
// ---------------------------------------------------------------- the diagonal with most shared words

using WordList = std::vector<u64>;                       // word << 32 | position, sorted
constexpr u32 wordOf(u64 entry) { return u32(entry >> 32); }

// All words of a protein, sorted. Words with an unknown letter are left out.
WordList sortedWords(const Protein& p) {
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
int bestDiagonal(const WordList& x, const WordList& y, int lengthX, int lengthY, Run& run) {
  std::vector<u32> votes(std::size_t(lengthX + lengthY));   // votes[d + lengthX]
  std::size_t size = 2;
  while (size < votes.size()) size *= 2;
  // A long protein that is one simple repeat has up to 10^13 pairs of equal words. Then we do not visit the pairs of the most
  // frequent words: their votes are the product of two polynomials. The product is exact, because no count can reach PRIME.
  const auto tooMany = [&](std::size_t inX, std::size_t inY) { return inX * inY > 100 * size; };
  const auto eachShared = [&](const auto& visit) {       // visit(i, endI, j, endJ): the places of one word in x and in y
    for (std::size_t i = 0, j = 0; i < x.size() && j < y.size();) {
      const u32 word = wordOf(x[i]);
      const u32 other = wordOf(y[j]);
      if (word != other) { i += word < other; j += word > other; continue; }
      std::size_t endI = i, endJ = j;
      while (endI < x.size() && wordOf(x[endI]) == word) endI++;
      while (endJ < y.size() && wordOf(y[endJ]) == word) endJ++;
      visit(i, endI, j, endJ);
      i = endI; j = endJ;
    }
  };
  // Each thread counts its own diagonals. So no two threads write to one place, and the votes of a long protein stay in the cache.
  eachPart(run.pool, votes.size(), 1 << 16, [&](std::size_t from, std::size_t to) {
    eachShared([&](std::size_t i, std::size_t endI, std::size_t j, std::size_t endJ) {
      if (tooMany(endI - i, endJ - j)) return;
      for (std::size_t end = i; j < endJ; j++) {         // x[i, end) = the places in x that lie on these diagonals
        run.check();
        const std::size_t zero = u32(y[j]) + std::size_t(lengthX);
        while (i < endI && u32(x[i]) + to <= zero) i++;
        while (end < endI && u32(x[end]) + from <= zero) end++;
        for (std::size_t p = i; p < end; p++) votes[zero - u32(x[p])]++;
      }
    });
  });
  std::vector<u32> sum;                                  // transformed votes of the very frequent words
  eachShared([&](std::size_t i, std::size_t endI, std::size_t j, std::size_t endJ) {
    if (!tooMany(endI - i, endJ - j)) return;
    std::vector<u32> px(size), py(size);
    for (; i < endI; i++) px[std::size_t(lengthX) - u32(x[i])] = 1;
    for (; j < endJ; j++) py[u32(y[j])] = 1;
    run.pool.each(2, [&](std::size_t side) { transform(side ? py : px, false, run); });
    sum.resize(size);
    for (std::size_t k = 0; k < size; k++) sum[k] = u32((sum[k] + u64(px[k]) * py[k]) % PRIME);
  });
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
  for (std::size_t a = 0; a < LETTERS; a++)
    for (std::size_t j = 0; j < y.size(); j++) profile[a * stride + LANES + j] = SCORE[a][y[j]];
  std::vector<u8> trace(ONLY_SCORE ? 0 : x.size() * LANES);   // how we came to each cell

  T inside[LANES], bias[LANES];                          // inside = all bits set for a cell of the band
  for (int k = 0; k < LANES; k++) { inside[k] = T(k < WIDTH ? -1 : 0); bias[k] = T(k * LONGER_GAP); }
  // Best score of each cell: H = in total, E = if it ends with a gap in x, F = if it ends with a gap in y.
  T rowH[LANES + 2] = {}, rowE[LANES + 2] = {}, F[LANES + 1] = {}, pair[LANES], step[LANES], best[LANES], list[4 * LANES] = {};
  T *const H = rowH + 1, *const E = rowE + 1;            // H[-1], E[-1] and H[LANES] stay 0
  T* const next = list + 3 * LANES;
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
    // Gaps in x depend on all cells before them in the row. best[k] becomes the highest H + bias of the cells before k:
    // first of 4 cells, then of 16 and 64. We can stop when a longer gap would cost more than the best score.
    for (int k = 0; k < LANES; k++) next[k] = T(H[k] + bias[k]);
    for (int k = 0; k < LANES; k++) best[k] = max(max(next[k - 1], next[k - 2]), max(next[k - 3], next[k - 4]));
    for (int s = 4; s < LANES && s < top - NEW_GAP; s *= 4) {
      std::copy_n(best, LANES, next);
      for (int k = 0; k < LANES; k++) best[k] = max(max(next[k], next[k - s]), max(next[k - 2 * s], next[k - 3 * s]));
    }
    for (int k = 0; k < LANES; k++) {
      E[k] = T(best[k] - bias[k] + (LONGER_GAP - NEW_GAP));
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

// ---------------------------------------------------------------- the best piece on one diagonal, without gaps

struct Straight { int score = 0, from = 0, to = 0; };    // [from, to) on x; to is the first place with the best score
Straight bestStraight(const Protein& x, const Protein& y, int shift) {
  Straight out;
  const int first = std::max(0, -shift), last = std::min(int(x.size()), int(y.size()) - shift);
  for (int i = first, from = first, sum = 0; i < last; i++) {
    sum += SCORE[x[std::size_t(i)]][y[std::size_t(i + shift)]];
    if (sum <= 0) { sum = 0; from = i + 1; }
    else if (sum > out.score) out = {sum, from, i + 1};
  }
  return out;
}

// True only if every alignment that leaves this diagonal has a lower score than `score`, the best one on the diagonal. Then the table of the
// alignment is not needed. others = shared words on the other diagonals of the band.
//
// A part of x that leaves the diagonal must win there more than it loses. It wins at most the loss of this part on the diagonal, sum L(i), where
// L(i) = highest score of letter i - its score on the diagonal. It loses a gap (12). And it loses its words: r letters begin r - 3 words, and at most
// `others` of them are equal on another diagonal. A changed letter breaks at most 4 words and costs 1 or more; a further gap breaks 3 and costs 12.
// So the part can only win if 4 * sum L >= 4 * 12 + (r - 3 - others) - 3. An alignment that never touches the diagonal may have no gap at all: then
// it needs score <= highest score of x - (length of x - 3 - others) / 4.
bool straightIsBest(const Protein& x, const Protein& y, int shift, int score, int others) {
  const int n = int(x.size()), m = int(y.size());
  int full = 0, unknown = 0, run = 0, highest = 0;
  for (int i = 0; i < n; i++) {
    const u8 letter = x[std::size_t(i)];
    const int j = i + shift, loss = j >= 0 && j < m ? FULL[letter] - SCORE[letter][y[std::size_t(j)]] : FULL[letter];
    full += FULL[letter];
    unknown += letter >= KNOWN;
    run = std::max(run, 0) + 4 * loss - 1;
    highest = std::max(highest, run);
  }
  others += 5 * unknown;                                 // an unknown letter is in 4 words, and it can lose nothing
  return highest < 4 * NEW_GAP - 6 - others && 4 * (full - score) < n - 3 - others;
}

// ---------------------------------------------------------------- the best hit of one protein

struct Hit { int protein = -1, shift = 0, others = 0; };   // protein of the other genome; shift = place in the second genome - place in the first one; others: see straightIsBest

// Compares protein x with proteins y of the other genome. Each thread has its own object and uses the memory again for its next protein.
class Search {
 public:
  Search() : has(WORDS / 64 + 1) {}

  // second = x belongs to the second genome of the pair
  Hit bestHit(const std::vector<Orf>& own, const ProteinWords& ownWords, int protein, const std::vector<Orf>& all, const ProteinWords& allWords, bool second, Run& run) {
    proteins = &all; words = &allWords; isSecond = second;
    load(own[std::size_t(protein)].protein, ownWords.of(protein));
    Hit hit = clearHit(run);
    if (hit.protein >= 0) return hit;
    findCandidates();
    if (list.size() == 1) return relate(list[0], run);
    int highest = 0;                                     // a list of one protein needs no score: two proteins with a shared word have a score above 0
    for (const int t : list) {                           // if scores are equal, the first one of the list
      const Hit next = relate(t, run);
      const int score = scoreOf(next, highest, run);
      if (score > highest) { highest = score; hit = next; }
    }
    return hit;
  }

 private:
  struct Own { u32 word; int place; ProteinWords::Entries range; int count() const { return int(range.to - range.from); } };   // a different word of x, where for the first time, and its entries in the other genome
  static constexpr int STRIP = S::protBand;

  const Protein& letters(int t) const { return (*proteins)[std::size_t(t)].protein; }

  void load(const Protein& protein, std::span<const u32> ofX) {
    for (const Own& o : own) has[o.word / 64] = 0;
    own.clear();
    x = &protein; profile.clear();
    next.assign(ofX.size(), -1);
    shift = 32 - std::bit_width(4 * ofX.size() + 60);
    slots.assign(std::size_t(1) << (32 - shift), {NO_WORD, 0});
    for (const u32 w : ofX) prefetch(&words->range[w]);
    for (std::size_t i = 0; i < ofX.size(); i++) {
      const u32 w = ofX[i];
      if (w == NO_WORD) continue;
      Slot& slot = find(w);
      if (slot.word == w) { next[std::size_t(slot.last)] = int(i); slot.last = int(i); continue; }
      slot = {w, int(own.size()), int(i)};
      has[w / 64] |= u64(1) << (w % 64);
      own.push_back({w, int(i), words->range[w]});
    }
    for (const Own& o : own) { prefetch(words->protein.data() + o.range.from); prefetch(words->place.data() + o.range.from); }
  }

  // The words of x are in a small table, with at least three quarters of its slots free.
  struct Slot { u32 word; int own, last = 0; };          // own = index in the list of different words; last = its last place in x
  Slot& find(u32 w) {
    std::size_t at = w * 2654435769u >> shift;
    while (slots[at].word != w && slots[at].word != NO_WORD) at = (at + 1) & (slots.size() - 1);
    return slots[at];
  }

  // The diagonal with most shared words. If two are equal, the lower shift.
  Hit relate(int t, Run& run) {
    const std::span<const u32> ofY = words->of(t);
    const std::size_t n = x->size();
    votes.assign(n + letters(t).size(), 0);
    near.assign(votes.size() / STRIP + 2, 0);
    counted.assign(n, 0);
    int most = 0;
    std::size_t best = 0, pairs = 0;
    for (std::size_t j = 0; j < ofY.size(); j++) {
      const u32 w = ofY[j];
      if (w == NO_WORD || !(has[w / 64] >> (w % 64) & 1)) continue;
      const int place = own[std::size_t(find(w).own)].place;
      if (!counted[std::size_t(place)]) { counted[std::size_t(place)] = 1; near[(j + n - std::size_t(place)) / STRIP]++; }
      for (int i = place; i >= 0; i = next[std::size_t(i)], pairs++) {
        const std::size_t at = j + n - std::size_t(i);
        const int count = ++votes[at];
        if (count > most || (count == most && (isSecond ? at > best : at < best))) { most = count; best = at; }
      }
      if (pairs > 100 * votes.size()) return manyPairs(t, run);
    }
    Hit out{t, int(best) - int(n), -most};
    const std::size_t from = best > std::size_t(S::protBand) ? best - S::protBand : 0, to = std::min(votes.size(), best + S::protBand + 1);
    out.others = std::accumulate(votes.begin() + std::ptrdiff_t(from), votes.begin() + std::ptrdiff_t(to), out.others);
    if (isSecond) out.shift = -out.shift;
    return out;
  }

  // For long proteins that are one simple repeat.
  Hit manyPairs(int t, Run& run) const {
    const Protein &y = letters(t), &first = isSecond ? y : *x, &second = isSecond ? *x : y;
    return {t, bestDiagonal(sortedWords(first), sortedWords(second), int(first.size()), int(second.size()), run), 1 << 28};
  }

  // Exact if it is above `needed`. If not, it can be too low.
  int scoreOf(const Hit& hit, int needed, const Run& run) {
    const Protein& y = letters(hit.protein);
    const int low = lowScore(y, isSecond ? hit.shift : -hit.shift, needed, run);
    return low >= 0 ? low : isSecond ? align<true>(y, *x, hit.shift, run).score : align<true>(*x, y, hit.shift, run).score;
  }

  // In two genomes of one species, nearly every protein has a partner with a score so high that no other protein can win. To prove this we need only
  // a few words, not the list of candidates. If there is no proof, the result is empty.
  //
  // Take words of x that do not overlap. If protein t does not have one of them, every alignment of x with t changes a letter of this word or has a gap
  // in it, so it loses at least the smallest LOSS of its letters. So: score of t <= highest score of x - the sum over the words that t does not have.
  Hit clearHit(Run& run) {
    if (own.empty()) return {};
    std::array<std::size_t, 66> bucket{};                // the words with the fewest entries come first
    const auto bucketOf = [](const Own& o) { return std::size_t(std::min(o.count(), 64)); };
    for (const Own& o : own) bucket[bucketOf(o) + 1]++;
    std::partial_sum(bucket.begin(), bucket.end(), bucket.begin());
    rare.resize(own.size());
    for (const Own& o : own) rare[bucket[bucketOf(o)]++] = &o;

    won.resize(proteins->size());                        // for each protein: the sum over the words that it has. 0 between two calls
    touched.clear();
    used.assign(x->size(), 0);
    std::size_t at = 0;
    int sum = 0;
    const auto addWords = [&](int enough) {
      for (; at < rare.size() && sum <= enough; at++) {
        const Own& o = *rare[at];
        char* const place = used.data() + o.place;
        if (std::find(place, place + 4, char(1)) != place + 4) continue;
        std::fill_n(place, 4, char(1));
        int loss = NEW_GAP;
        for (int i = o.place; i < o.place + 4; i++) loss = std::min(loss, LOSS[(*x)[std::size_t(i)]]);
        sum += loss;
        for (u32 e = o.range.from; e < o.range.to; e++) {
          const int t = int(words->protein[e]);
          if (won[std::size_t(t)] == 0) touched.push_back(t);
          won[std::size_t(t)] += loss;
        }
      }
    };
    addWords(24);
    Hit hit;
    if (!touched.empty()) {
      const int t = *std::max_element(touched.begin(), touched.end(), [&](int s, int u) { return won[std::size_t(s)] < won[std::size_t(u)]; });
      const Hit found = relate(t, run);
      if (isCandidate()) {
        const int loss = std::accumulate(x->begin(), x->end(), 0, [](int all, u8 letter) { return all + FULL[letter]; }) - bestStraight(*x, letters(t), isSecond ? -found.shift : found.shift).score;
        const auto noRival = [&] { return sum > loss && std::all_of(touched.begin(), touched.end(), [&](int u) { return u == t || sum - won[std::size_t(u)] > loss; }); };
        for (int enough = loss + 16; hit.protein < 0; enough *= 2) {
          addWords(enough);
          if (noRival()) hit = found; else if (at == rare.size()) break;
        }
      }
    }
    for (const int t : touched) won[std::size_t(t)] = 0;
    return hit;
  }

  // After relate(y): is y certainly in the list of findCandidates? It needs a quarter of the words of the best protein, and at most 19 proteins with
  // as many words may stand before it. A protein with `most` of the words of x has at least most - (all - q) of any q words. The entries of the q rarest
  // words tell how many proteins that can be.
  bool isCandidate() const {
    int most = 0;
    for (std::size_t s = 0; s + 1 < near.size(); s++) most = std::max(most, near[s] + near[s + 1]);
    const int all = int(own.size());
    if (most < 2 || 4 * most < all) return false;
    i64 entries = 0;
    for (int q = 1; q <= all; q++) {
      entries += rare[std::size_t(q) - 1]->count();
      if (entries < i64(S::protCandidates + 1) * (most - all + q)) return true;
    }
    return false;
  }

  // The proteins of the other genome that can be the best hit of x. A long protein shares words with every protein by chance, but they lie on many
  // diagonals. So we count the words in strips of 40 diagonals, and take the best two neighbouring strips: this is the width of the alignment.
  void findCandidates() {
    const std::size_t n = x->size(), all = proteins->size();
    list.clear();
    shared.assign(all, 0);                               // shared words in all strips: a cheap limit for the best two
    for (const Own& o : own) for (u32 e = o.range.from; e < o.range.to; e++) shared[words->protein[e]]++;
    const int top = shared.empty() ? 0 : *std::max_element(shared.begin(), shared.end());
    if (top < 2) return;                                 // one word can always be chance
    const auto difference = [&](int t) { return std::abs(int(letters(t).size()) - int(n)); };
    // First only the proteins with many shared words. Then we know what a protein needs, and count again if we left out one that could have it.
    int least = 2;
    while (least < top && std::count_if(shared.begin(), shared.end(), [&](int count) { return count >= least; }) > 256) least++;
    for (;;) {
      ranked.assign(1, {0, -1});                         // [0] is for all proteins that we leave out
      choice.assign(all, 0);
      std::size_t size = 2;
      stripsOf.assign(1, 1);
      for (std::size_t t = 0; t < all; t++) {
        if (shared[t] < least) continue;
        choice[t] = int(ranked.size());
        ranked.push_back({0, int(t)});
        stripsOf.push_back(size + 1);                    // one empty strip before and behind each protein
        size += (n + letters(int(t)).size()) / STRIP + 3;
      }
      strips.assign(size, 0);
      for (const Own& o : own)
        for (u32 e = o.range.from; e < o.range.to; e++) {
          const int i = choice[words->protein[e]];
          if (i == 0) continue;
          int* const strip = &strips[stripsOf[std::size_t(i)] + (words->place[e] + n - std::size_t(o.place)) / STRIP];
          ranked[std::size_t(i)].words = std::max(ranked[std::size_t(i)].words, ++strip[0] + std::max(strip[-1], strip[1]));
        }
      const int most = std::max_element(ranked.begin(), ranked.end(), [](const Ranked& r, const Ranked& s) { return r.words < s.words; })->words;
      std::erase_if(ranked, [&](const Ranked& r) { return r.words < 2 || 4 * r.words < most; });
      const auto keep = ranked.begin() + std::min<std::ptrdiff_t>(std::ssize(ranked), S::protCandidates);
      std::partial_sort(ranked.begin(), keep, ranked.end(), [&](const Ranked& r, const Ranked& s) {
        return r.words != s.words ? r.words > s.words : difference(r.protein) != difference(s.protein) ? difference(r.protein) < difference(s.protein) : r.protein < s.protein;
      });
      ranked.erase(keep, ranked.end());
      int needed = std::max(2, (most + 3) / 4);
      if (ranked.size() == S::protCandidates) needed = std::max(needed, ranked.back().words);
      if (needed >= least) break;
      least = needed;
    }
    for (const Ranked& r : ranked) list.push_back(r.protein);
  }

  // The score of bandAlignment if it is at most LOW, or -1. The same table with numbers of 8 bits, so compilers can calculate 16 cells at once.
  static constexpr int CELLS = (WIDTH + 15) / 16 * 16, LOW = 255 - CELLS * LONGER_GAP - 11, LIFT = 4;   // 11 and -4 are the highest and the lowest score of a pair
  // The rest of the table is not needed when even a perfect rest of the alignment gives no score above `needed`.
  int lowScore(const Protein& y, int shift, int needed, const Run& run) {
    const auto max = [](u8 a, u8 b) { return a > b ? a : b; };
    const auto minus = [](u8 a, u8 b) { return u8((a > b ? a : b) - b); };   // never below 0
    const int n = int(y.size()), m = int(x->size());
    const std::size_t stride = x->size() + 2 * CELLS;
    if (profile.empty()) {                               // scores of each letter with all of x, LIFT higher
      profile.assign(LETTERS * stride, 0);
      for (std::size_t a = 0; a < LETTERS; a++)
        for (std::size_t j = 0; j < x->size(); j++) profile[a * stride + CELLS + j] = u8(SCORE[a][(*x)[j]] + LIFT);
    }
    u8 inside[CELLS], bias[CELLS];
    for (int k = 0; k < CELLS; k++) { inside[k] = k < WIDTH ? 255 : 0; bias[k] = u8(k * LONGER_GAP); }
    u8 rowH[CELLS + 1] = {}, F[CELLS + 1] = {}, best[CELLS], list[4 * CELLS] = {};
    u8 *const H = rowH, *const next = list + 3 * CELLS;
    u8 highest = 0;
    const int start = std::max(0, -shift - BAND), end = std::min(n, m - shift + BAND);
    int rest = 0;                                        // the highest score of the letters of y that follow
    for (int i = start; i < end; i++) rest += FULL[y[std::size_t(i)]];
    for (int i = start; i < end; i++) {
      if (i % 1024 == 0) run.check();
      const u8* const score = profile.data() + y[std::size_t(i)] * stride + (CELLS + i + shift - BAND);
      u8 top = 0;
      for (int k = 0; k < CELLS; k++) {
        F[k] = max(minus(F[k + 1], LONGER_GAP), minus(H[k + 1], NEW_GAP));
        H[k] = u8(max(minus(u8(H[k] + score[k]), LIFT), F[k]) & inside[k]);
        top = max(top, H[k]);
      }
      highest = max(highest, top);
      if (highest > LOW) return -1;
      rest -= FULL[y[std::size_t(i)]];
      if (highest <= needed && top + rest <= needed) return highest;
      if (top <= NEW_GAP) continue;                      // too low for a gap
      for (int k = 0; k < CELLS; k++) next[k] = u8(H[k] + bias[k]);
      for (int k = 0; k < CELLS; k++) best[k] = max(max(next[k - 1], next[k - 2]), max(next[k - 3], next[k - 4]));
      for (int s = 4; s < CELLS && s < top - NEW_GAP; s *= 4) {
        std::copy_n(best, CELLS, next);
        for (int k = 0; k < CELLS; k++) best[k] = max(max(next[k], next[k - s]), max(next[k - 2 * s], next[k - 3 * s]));
      }
      for (int k = 0; k < CELLS; k++) H[k] = u8(max(H[k], minus(best[k], u8(bias[k] + NEW_GAP - LONGER_GAP))) & inside[k]);
    }
    return highest;
  }

  struct Ranked { int words, protein; };
  std::vector<u64> has;                                  // one bit for each word: does x have it?
  std::vector<Slot> slots;
  int shift = 0;
  std::vector<int> next;                                 // [place in x] = the next place with the same word, or -1
  std::vector<Own> own;
  std::vector<const Own*> rare;
  std::vector<int> won, touched;
  std::vector<Ranked> ranked;
  std::vector<int> votes, near, shared, choice, strips;
  std::vector<std::size_t> stripsOf;
  std::vector<char> counted, used;
  std::vector<int> list;
  std::vector<u8> profile;
  const Protein* x = nullptr;
  const std::vector<Orf>* proteins = nullptr;
  const ProteinWords* words = nullptr;
  bool isSecond = false;
};

// ---------------------------------------------------------------- twins

// Identical proteins, for example copies of an insertion sequence, are paired by number: copy 1 with copy 1, copy 2 with copy 2, in the order of the
// list. If the other genome has fewer copies, the twin of an extra copy is copy 1. So a genome against itself has a partner for every protein.
// twin[0][i] = the protein of b with exactly the same letters as protein i of a, or -1; twin[1] = the same for the proteins of b.
void findTwins(const std::vector<Orf>& a, const std::vector<Orf>& b, std::vector<int> (&twin)[2]) {
  const std::vector<Orf>* const sets[2] = {&a, &b};
  std::unordered_map<std::string_view, std::vector<int>> copies[2];   // the letters of a protein -> all proteins with these letters
  std::vector<std::size_t> number[2];                    // which copy is it?
  const auto lettersOf = [](const Orf& orf) { return std::string_view(reinterpret_cast<const char*>(orf.protein.data()), orf.protein.size()); };
  for (std::size_t side = 0; side < 2; side++)
    for (const Orf& orf : *sets[side]) {
      std::vector<int>& list = copies[side][lettersOf(orf)];
      number[side].push_back(list.size());
      list.push_back(int(&orf - sets[side]->data()));
    }
  for (std::size_t side = 0; side < 2; side++)
    for (std::size_t i = 0; i < number[side].size(); i++) {
      const auto found = copies[1 - side].find(lettersOf((*sets[side])[i]));
      twin[side].push_back(found == copies[1 - side].end() ? -1 : found->second[number[side][i] < found->second.size() ? number[side][i] : 0]);
    }
}

}  // namespace

// ---------------------------------------------------------------- predicted genes

Orfs predictOrfs(const Genome& genome, int geneticCode) {
  enum : u8 { OTHER, START, END };
  std::array<u8, 64> kind{};
  for (std::size_t c = 0; c < 64; c++) kind[c] = CODON[c] == STOP && !(c == TGA && geneticCode == 4) ? END : c == 14 || c == 46 || c == 62 ? START : OTHER;   // ATG GTG TTG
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
  out.words = std::make_shared<const ProteinWords>(out.list);
  return out;
}

// ---------------------------------------------------------------- reciprocal best hits and their mean identity (AAI)

ProteinComparison compareProteins(const Orfs& first, const Orfs& second, Run& run) {
  const std::vector<Orf> &a = first.list, &b = second.list;
  std::vector<int> twin[2];
  findTwins(a, b, twin);
  // The best hit of every protein in the other genome. An identical protein always has the highest score.
  std::vector<Hit> found[2] = {std::vector<Hit>(a.size()), std::vector<Hit>(b.size())};
  eachWithMemory<Search>(run.pool, a.size() + b.size(), [&](std::size_t i, Search& search) {
    run.check();
    // The longest proteins of both genomes come first: they need most time.
    const std::size_t both = 2 * std::min(a.size(), b.size()), side = i < both ? i % 2 : a.size() < b.size(), f = i < both ? i / 2 : i - both / 2;
    if (twin[side][f] >= 0) { found[side][f].protein = twin[side][f]; return; }
    const Orfs &own = side ? second : first, &other = side ? first : second;
    found[side][f] = search.bestHit(own.list, *own.words, int(f), other.list, *other.words, side == 1, run);
  });

  struct Pair { int a, b, shift, others; };
  const auto before = [](const Pair& x, const Pair& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; };
  std::vector<Pair> hits;                                // the best hits of both sides, now aligned completely
  const auto pairOf = [](std::size_t side, std::size_t from, const Hit& hit) { return side == 0 ? Pair{int(from), hit.protein, hit.shift, hit.others} : Pair{hit.protein, int(from), hit.shift, hit.others}; };
  for (std::size_t side = 0; side < 2; side++)
    for (std::size_t f = 0; f < found[side].size(); f++) if (found[side][f].protein >= 0) hits.push_back(pairOf(side, f, found[side][f]));
  std::sort(hits.begin(), hits.end(), before);
  hits.erase(std::unique(hits.begin(), hits.end(), [](const Pair& x, const Pair& y) { return x.a == y.a && x.b == y.b; }), hits.end());   // both sides give the same shift
  std::vector<Aligned> aligned(hits.size());
  run.pool.each(hits.size(), [&](std::size_t i) {
    run.check();
    const Pair& hit = hits[i];
    const Protein &x = a[std::size_t(hit.a)].protein, &y = b[std::size_t(hit.b)].protein;
    if (x == y) { aligned[i] = {0, int(x.size()), int(x.size()), 1, 1}; return; }
    const Straight piece = bestStraight(x, y, hit.shift);
    if (!straightIsBest(x, y, hit.shift, piece.score, hit.others) && !straightIsBest(y, x, -hit.shift, piece.score, hit.others)) { aligned[i] = align<false>(x, y, hit.shift, run); return; }
    Aligned& out = aligned[i];
    out.columns = piece.to - piece.from;
    for (int k = piece.from; k < piece.to; k++) out.same += x[std::size_t(k)] == y[std::size_t(k + hit.shift)];
    out.coverX = double(out.columns) / double(x.size()); out.coverY = double(out.columns) / double(y.size());
  });

  ProteinComparison out;
  std::vector<char> paired[2] = {std::vector<char>(a.size()), std::vector<char>(b.size())}, similar(hits.size());
  double sum = 0;
  for (std::size_t i = 0; i < hits.size(); i++) {
    const int f = hits[i].a, t = hits[i].b;
    const Aligned& r = aligned[i];
    const double coverage = a[std::size_t(f)].aa <= b[std::size_t(t)].aa ? r.coverX : r.coverY;   // of the shorter protein
    similar[i] = r.same >= S::protIdentity * r.columns && coverage >= S::protCoverage;
    if (!similar[i] || found[0][std::size_t(f)].protein != t || found[1][std::size_t(t)].protein != f) continue;      // the best hit must be the same in both directions
    out.pairs.push_back({f, t, 100.0 * r.same / r.columns, 100 * coverage});
    paired[0][std::size_t(f)] = paired[1][std::size_t(t)] = 1;
    sum += out.pairs.back().identity;
    out.identical += r.same == r.columns;
  }
  for (std::size_t side = 0; side < 2; side++)
    for (std::size_t f = 0; f < paired[side].size(); f++) {
      if (paired[side][f]) continue;
      const int hit = found[side][f].protein;
      const bool close = hit >= 0 && similar[std::size_t(std::lower_bound(hits.begin(), hits.end(), pairOf(side, f, found[side][f]), before) - hits.begin())];
      out.alone[side].push_back({int(f), close ? hit : -1, twin[side][f] >= 0 ? EXTRA_COPY : close ? CLOSER_PAIR : NOT_SIMILAR});
    }
  out.countA = int(a.size()); out.countB = int(b.size());
  if (!out.pairs.empty()) {
    out.aai = sum / double(out.pairs.size());
    out.shareUsed = 2 * double(out.pairs.size()) / double(a.size() + b.size());
  }
  return out;
}


// ---------------------------------------------------------------- effect of each variant on the predicted proteins of genome A

void variantEffects(std::vector<Variant>& variants, const Genome& A, const Genome& B, const std::vector<Block>& blocks, const Orfs& orfs, const Seq& alignedA) {
  constexpr u8 NONE = 255;
  const int last = int(A.seq.size()) - 1;
  const auto ownerAt = [&](int p) { return orfs.owner[std::size_t(p)]; };
  Seq snpAt(A.seq.size(), NONE);                         // all SNPs of one codon are read together
  for (const Variant& v : variants) if (v.type == SNP) snpAt[std::size_t(v.a)] = v.alt;
  const auto baseWithSnps = [&](const Orf& orf, int i) { // base i of a gene, in the direction of the gene, after all SNPs
    const std::size_t p = std::size_t(orf.strand ? last - orf.oriented - i : orf.oriented + i);
    if (alignedA[p] == 3) return UNKNOWN;                // N in genome A or in genome B
    const u8 base = snpAt[p] == NONE ? A.seq[p] : snpAt[p];
    return base > 3 || !orf.strand ? base : u8(3 - base);
  };

  // An indel of 3, 6, 9 ... bases inside a gene keeps the reading frame, but the codons at its place are new. Do they hold a stop codon? Is there
  // still a start codon, and the old stop codon? We read the new codons after all SNPs, but without the other indels of the gene.
  // In the direction of the gene, the bases [from, to) are missing (DEL), or new bases stand before base from = to (INS).
  const auto inFrame = [&](Variant& v, const Orf& orf, int from) {
    const int length = orf.end - orf.start, added = v.type == INS ? v.length : 0, to = v.type == DEL ? from + v.length : from;
    if (from == 0 && to == length) { v.codon = 0; return GENE_CUT; }
    const Seq& inserted = blocks[std::size_t(v.block)].strand ? B.reverse : B.seq;
    const auto newBase = [&](int i) {                    // base i of the changed gene
      if (i < from) return baseWithSnps(orf, i);
      if (i >= from + added) return baseWithSnps(orf, i - from - added + to);
      const u8 base = inserted[std::size_t(v.orientedB + (orf.strand ? from + added - 1 - i : i - from))];
      return base > 3 || !orf.strand ? base : u8(3 - base);
    };
    const int first = from / 3, codons = from == 0 ? 1 : (added + (from % 3 ? 3 : 0)) / 3;   // from = 0: the codon that is now the first one
    bool starts = from >= 3, unknown = false;
    int stop = -1;
    for (int n = first; n < first + codons && stop < 0; n++) {
      const u8 codon[3] = {newBase(3 * n), newBase(3 * n + 1), newBase(3 * n + 2)};
      const u8 aa = codonAt(codon);
      if (aa == AA_UNKNOWN) unknown = true;
      else if (aa == STOP && from >= 3) stop = n;
      else if (aa == STOP) starts = false;               // a new start codon helps only if no stop codon follows
      else if (isStart(codon)) starts = true;
    }
    if (stop < 0 && unknown) return EFFECT_UNKNOWN;
    if (!starts) return START_CODON;
    if (to > length - 3) return stop < 0 ? STOP_LOST : IN_FRAME;   // the indel changes the old stop codon
    if (stop < 0 || stop >= orf.aa) return IN_FRAME;     // the protein does not become shorter
    v.codon = stop + 1; v.aaTo = STOP;
    return STOP_GAINED;
  };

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
      if (inside < 0) { v.effect = GENE_CUT; continue; }
    } else {
      if (v.type == INS && ownerAt(v.a) != ownerAt(v.a + 1)) continue;   // between two genes
      v.orf = ownerAt(v.a);
      if (v.orf < 0) continue;
    }
    const Orf& orf = orfs.list[std::size_t(v.orf)];
    // The first changed base, counted from the start of the gene in its direction. An insertion stands between v.a and v.a + 1.
    const int place = orf.strand ? last - (v.type == DEL ? v.a + v.length - 1 : v.a) - orf.oriented : v.a + (v.type == INS) - orf.oriented;
    v.codon = place / 3 + 1;
    if (v.type != SNP) { v.effect = v.length % 3 ? FRAMESHIFT : inFrame(v, orf, place); continue; }
    const int start = 3 * (v.codon - 1);
    const u8 codon[3] = {baseWithSnps(orf, start), baseWithSnps(orf, start + 1), baseWithSnps(orf, start + 2)};
    v.aaFrom = codonAt((orf.strand ? A.reverse : A.seq).data() + orf.oriented + start); v.aaTo = codonAt(codon);
    v.effect = v.aaTo == AA_UNKNOWN ? EFFECT_UNKNOWN : v.codon == 1 ? START_CODON : v.aaFrom == v.aaTo ? SYNONYMOUS
      : v.aaTo == STOP ? STOP_GAINED : v.aaFrom == STOP ? STOP_LOST : MISSENSE;
    if (v.codon == 1) {                                  // GTG and TTG at the start are read as M too
      v.aaFrom = METHIONINE;
      if (v.aaTo != AA_UNKNOWN && isStart(codon)) v.aaTo = METHIONINE;
    }
  }
}

}  // namespace gz
