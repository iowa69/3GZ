// anchors.cpp - finds the regions that two genomes share, before any base-by-base alignment.
//
// Step 1  a 21-mer that occurs once in A and once in B is a safe signpost ("anchor").
// Step 2  each anchor grows left and right while the bases are equal: a maximal exact match.
// Step 3  matches in the same order and close together are joined into chains (dynamic programming).
// Step 4  the best chains are kept so that each base of A and of B is used at most once (one-to-one).
// Step 5  a repeat has no unique 21-mer. So when all other blocks are ready, findCopies compares every copy that is
//         still free in A with every free copy in B, and steps 3 and 4 choose the best pairs.
#include <algorithm>
#include <bit>
#include <cstring>
#include <numeric>

#include "align.hpp"

namespace gz {

// ---------------------------------------------------------------- matches

namespace {
// True if 8 bases are all known and equal. The codes of unknown letters and walls (4 and 5) have bit 2.
inline bool equal8(const u8* x, const u8* y) {
  u64 p, q;
  std::memcpy(&p, x, 8);
  std::memcpy(&q, y, 8);
  return ((p ^ q) | (p & 0x0404040404040404u)) == 0;
}
}  // namespace

int equalForward(const u8* x, const u8* y, int limit) {
  int n = 0;
  while (limit - n >= 8 && equal8(x + n, y + n)) n += 8;
  while (n < limit && x[n] < 4 && x[n] == y[n]) n++;
  return n;
}

int equalBack(const u8* x, const u8* y, int limit) {
  int n = 0;
  while (limit - n >= 8 && equal8(x - n - 8, y - n - 8)) n += 8;
  while (n < limit && x[-n - 1] < 4 && x[-n - 1] == y[-n - 1]) n++;
  return n;
}

// All unique k-mers inside one match give this same match again. So the list does not depend on the order of the
// tests, and we can save time: first we test every 8th k-mer, then only the k-mers outside of the matches found so
// far. For the same reason, different parts of A can be searched at the same time.
void findMatches(const Part& A, int first, int last, const Part& B, const u8* reverseB, std::vector<Match> (&found)[2], const Run& run) {
  constexpr int STEP = 256, SAMPLE = 8;
  struct Word { u64 kmer; int start, strand; };
  Word words[STEP];
  u64 kmers[STEP]{};
  int chosen[STEP], slots[STEP];
  // Keeps the chosen words that occur exactly once in this part.
  const auto keepUnique = [&](const KmerTable& table, int n) {
    int kept = 0;
    for (int i = 0; i < n; i++) kmers[i] = words[chosen[i]].kmer;
    table.findAll(kmers, slots, n);
    for (int i = 0; i < n; i++) if (slots[i] >= 0 && table.count(slots[i]) == 1) chosen[kept++] = chosen[i];
    return kept;
  };
  while (first < last) {
    run.check();
    const int begin = first, next = std::min(last, begin + STEP);
    int size = 0;
    forEachKmer(A.seq, begin, std::min(A.to, next + S::k - 1), [&](int start, int strand, u64 kmer) { words[size++] = {kmer, start, strand}; });
    bool inside[STEP]{};                                 // [start - begin]: this k-mer lies in a match that we know
    first = next;
    for (const bool sample : {true, false}) {
      int n = 0;
      for (int i = 0; i < size; i++) if ((i % SAMPLE == 0) == sample && !inside[words[i].start - begin]) chosen[n++] = i;
      n = keepUnique(A.table, keepUnique(B.table, n));   // B first: most k-mers at a difference do not exist in B
      for (int i = 0; i < n; i++) {
        const auto [kmer, a, strandA] = words[chosen[i]];
        if (inside[a - begin]) continue;
        const int slot = B.table.find(kmer), place = B.table.first(slot), strand = strandA ^ B.table.firstStrand(slot);
        if (strand && !reverseB) continue;
        const u8* seqB = strand ? reverseB : B.seq;
        const int b = strand ? B.to - place - S::k : B.from + place;
        const int left = equalBack(A.seq + a, seqB + b, std::min(a - A.from, b - B.from));
        const int right = equalForward(A.seq + a, seqB + b, std::min(A.to - a, B.to - b));
        found[strand].push_back({a - left, b - left, left + right});
        const int end = a + right - S::k + 1;            // the first k-mer that is not completely inside the match
        std::fill(inside + std::max(0, a - left - begin), inside + (std::min(end, next) - begin), true);
        first = std::max(first, end);
      }
    }
  }
}

void sortMatches(std::vector<Match>& matches) {
  std::sort(matches.begin(), matches.end(), [](const Match& x, const Match& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
  const auto same = [](const Match& x, const Match& y) { return x.a == y.a && x.b == y.b; };   // found from two parts of A
  matches.erase(std::unique(matches.begin(), matches.end(), same), matches.end());
}

void findAllMatches(const Genome& A, const KmerTable& tableA, const Genome& B, const KmerTable& tableB, std::vector<Match> (&found)[2], Run& run) {
  const int sizeA = int(A.seq.size());
  const Part a{A.seq.data(), 0, sizeA, tableA}, b{B.seq.data(), 0, int(B.seq.size()), tableB};
  struct Lists { std::vector<Match> strand[2]; };
  std::vector<Lists> lists(std::size_t(std::clamp(sizeA >> 16, 1, run.pool.size() * 4)));
  run.pool.each(lists.size(), [&](std::size_t i) {
    const auto border = [&](std::size_t part) { return int(i64(sizeA) * i64(part) / i64(lists.size())); };
    findMatches(a, border(i), border(i + 1), b, B.reverse.data(), lists[i].strand, run);
  });
  for (int strand = 0; strand < 2; strand++) {
    for (const Lists& list : lists) found[strand].insert(found[strand].end(), list.strand[strand].begin(), list.strand[strand].end());
    sortMatches(found[strand]);
  }
}

namespace {

struct Word { u64 kmer; int start, strand; std::size_t part; };

// All k-mers in the free parts of a genome that also occur in the other genome, sorted by k-mer and position.
// Sets Free::isCopy of each part.
std::vector<Word> freeWords(const Genome& genome, std::vector<Free>& parts, const KmerTable& other, const Run& run) {
  constexpr int SIZE = 1 << 16, BATCH = 256;
  struct Piece { int from, to; std::size_t part; int all; std::vector<Word> shared; };      // k-mers that start in [from, to)
  std::vector<Piece> pieces;
  for (std::size_t i = 0; i < parts.size(); i++)
    for (int p = parts[i].from, end = parts[i].to - S::k + 1; p < end; p += SIZE) pieces.push_back({p, std::min(p + SIZE, end), i, 0, {}});
  run.pool.each(pieces.size(), [&](std::size_t i) {
    run.check();
    Piece& piece = pieces[i];
    Word words[BATCH];
    u64 kmers[BATCH]{};
    int slots[BATCH], n = 0;
    const auto keepShared = [&] {
      other.findAll(kmers, slots, n);
      for (int j = 0; j < n; j++) if (slots[j] >= 0) piece.shared.push_back(words[j]);
      piece.all += n;
      n = 0;
    };
    forEachKmer(genome.seq.data(), piece.from, piece.to + S::k - 1, [&](int start, int strand, u64 kmer) {
      words[n] = {kmer, start, strand, piece.part};
      kmers[n++] = kmer;
      if (n == BATCH) keepShared();
    });
    keepShared();
  });
  std::vector<Word> all;
  std::vector<double> words(parts.size()), shared(parts.size());
  for (Piece& piece : pieces) {
    words[piece.part] += piece.all;
    shared[piece.part] += double(piece.shared.size());
    all.insert(all.end(), piece.shared.begin(), piece.shared.end());
    piece.shared = {};
  }
  for (std::size_t i = 0; i < parts.size(); i++) parts[i].isCopy = shared[i] >= S::copyShare * words[i];
  std::sort(all.begin(), all.end(), [](const Word& x, const Word& y) { return x.kmer != y.kmer ? x.kmer < y.kmer : x.start < y.start; });
  return all;
}

}  // namespace

std::vector<Free> freeParts(const Genome& genome, const Bits& used) {
  std::vector<Free> parts;
  for (const Contig& c : genome.contigs) {
    const int end = c.start + c.length;
    for (int from = used.nextFree(c.start, end); from < end;) {
      const int to = used.nextMarked(from, end);
      if (to - from >= S::minBlock) parts.push_back({from, to, false});
      from = used.nextFree(to, end);
    }
  }
  return parts;
}

// Every match is found once, by its first k-mer: the pair of bases before this k-mer is different, or it is not free.
void findCopies(const Genome& A, const KmerTable& tableA, std::vector<Free>& partsA, const Genome& B, const KmerTable& tableB, std::vector<Free>& partsB,
                std::vector<Match> (&found)[2], const Run& run) {
  const std::vector<Word> wordsA = freeWords(A, partsA, tableB, run), wordsB = freeWords(B, partsB, tableA, run);
  // Calls visit(first in A, end in A, first in B, end in B) for each k-mer that is free in both genomes.
  const auto eachKmer = [&](std::size_t from, std::size_t to, const auto& visit) {
    while (from > 0 && from < to && wordsA[from].kmer == wordsA[from - 1].kmer) from++;       // it belongs to the job before
    const auto isLess = [](const Word& x, u64 kmer) { return x.kmer < kmer; };
    std::size_t b = from < to ? std::size_t(std::lower_bound(wordsB.begin(), wordsB.end(), wordsA[from].kmer, isLess) - wordsB.begin()) : 0;
    for (std::size_t a = from; a < to;) {
      const u64 kmer = wordsA[a].kmer;
      std::size_t endA = a;
      while (endA < wordsA.size() && wordsA[endA].kmer == kmer) endA++;
      while (b < wordsB.size() && wordsB[b].kmer < kmer) b++;
      std::size_t endB = b;
      while (endB < wordsB.size() && wordsB[endB].kmer == kmer) endB++;
      if (endB > b) visit(a, endA, b, endB);
      a = endA;
      b = endB;
    }
  };
  const auto tooMany = [](std::size_t inA, std::size_t inB) { return inA * inB > std::size_t(S::copyPairs); };
  Bits skipped(A.seq.size());                            // where a k-mer starts that has too many copies
  eachKmer(0, wordsA.size(), [&](std::size_t a, std::size_t endA, std::size_t b, std::size_t endB) {
    if (tooMany(endA - a, endB - b)) for (; a < endA; a++) skipped.mark(wordsA[a].start, wordsA[a].start + 1);
  });

  const int sizeB = int(B.seq.size());
  const u8* const seqA = A.seq.data();
  struct Lists { std::vector<Match> strand[2]; };
  std::vector<Lists> lists(std::size_t(run.pool.size()) * 4);
  run.pool.each(lists.size(), [&](std::size_t i) {
    eachKmer(wordsA.size() * i / lists.size(), wordsA.size() * (i + 1) / lists.size(), [&](std::size_t firstA, std::size_t endA, std::size_t firstB, std::size_t endB) {
      if (tooMany(endA - firstA, endB - firstB)) return;
      run.check();
      for (std::size_t x = firstA; x < endA; x++)
        for (std::size_t y = firstB; y < endB; y++) {
          const int strand = wordsA[x].strand ^ wordsB[y].strand;
          const u8* const seqB = (strand ? B.reverse : B.seq).data();
          const Free partA = partsA[wordsA[x].part], forward = partsB[wordsB[y].part];
          const Free partB = strand ? Free{sizeB - forward.to, sizeB - forward.from, false} : forward;
          int a = wordsA[x].start, b = strand ? sizeB - wordsB[y].start - S::k : wordsB[y].start;
          const int before = a > partA.from && b > partB.from && seqA[a - 1] < 4 && seqA[a - 1] == seqB[b - 1];
          if (before && !skipped.has(a - 1)) continue;
          if (before) { const int left = equalBack(seqA + a, seqB + b, std::min(a - partA.from, b - partB.from)); a -= left; b -= left; }
          lists[i].strand[strand].push_back({a, b, equalForward(seqA + a, seqB + b, std::min(partA.to - a, partB.to - b))});
        }
    });
  });
  for (int strand = 0; strand < 2; strand++) {
    for (const Lists& list : lists) found[strand].insert(found[strand].end(), list.strand[strand].begin(), list.strand[strand].end());
    sortMatches(found[strand]);
  }
}

// ---------------------------------------------------------------- chains

namespace {

// Cost of a change of diagonal between two matches. Small, so that a real indel does not break a chain.
inline int diagonalCost(int shift) { return shift == 0 ? 0 : 1 + shift / 10; }

// Makes the matches of one chain follow each other without overlap.
std::vector<Match> removeOverlaps(const std::vector<Match>& matches) {
  std::vector<Match> out;
  int endA = -1, endB = -1;
  for (const Match& m : matches) {
    const int cut = std::max({0, endA - m.a, endB - m.b});
    if (cut >= m.length) continue;
    out.push_back({m.a + cut, m.b + cut, m.length - cut});
    endA = m.a + m.length;
    endB = m.b + m.length;
  }
  return out;
}

}  // namespace

// score(i) = length(i) + the largest value of score(j) - overlap - cost, over the matches j before i.
std::vector<Chain> chainMatches(const std::vector<Match>& matches, const std::vector<u64>& place, int strand, int maxGap, int minScore, const Run& run) {
  const int n = int(matches.size());
  const Match* m = matches.data();
  std::vector<int> scores(matches.size()), befores(matches.size());
  int *score = scores.data(), *before = befores.data();
  for (int i = 0; i < n; i++) {
    if (i % 4096 == 0) run.check();
    const Match x = m[i];
    int best = x.length, from = -1;
    for (int j = i - 1; j >= 0 && j >= i - S::lookBack; j--) {
      if (score[j] + x.length <= best) continue;         // cannot win; this ends most tests here
      if (place[std::size_t(j)] != place[std::size_t(i)] || m[j].b >= x.b || m[j].a >= x.a) continue;
      const int gapA = x.a - m[j].a - m[j].length, gapB = x.b - m[j].b - m[j].length;
      if (gapA > maxGap || gapB > maxGap) continue;
      const int overlap = std::max({0, -gapA, -gapB});
      if (overlap >= x.length || overlap >= m[j].length) continue;
      const int s = score[j] + x.length - overlap - diagonalCost(std::abs(gapA - gapB));
      if (s > best) { best = s; from = j; }
    }
    score[i] = best;
    before[i] = from;
  }

  std::vector<int> order;                                // possible ends of a chain, the best one first
  for (int i = 0; i < n; i++) if (score[i] >= minScore) order.push_back(i);
  std::sort(order.begin(), order.end(), [&](int x, int y) { return score[x] != score[y] ? score[x] > score[y] : x < y; });
  std::vector<u8> taken(matches.size());
  std::vector<Chain> chains;
  std::vector<Match> list;
  for (const int end : order) {
    if (taken[std::size_t(end)]) continue;
    list.clear();
    int first = end;
    for (int i = end; i >= 0 && !taken[std::size_t(i)]; i = before[i]) { taken[std::size_t(i)] = 1; list.push_back(m[i]); first = i; }
    // If the rest belongs to a better chain, this chain starts new here: it does not pay for the jump.
    const int own = score[end] - score[first] + m[first].length;
    if (own < minScore) continue;
    std::reverse(list.begin(), list.end());
    chains.push_back({strand, own, removeOverlaps(list)});
  }
  return chains;
}

bool isBetter(const Chain& x, const Chain& y) {
  const Match &p = x.matches[0], &q = y.matches[0];
  if (x.score != y.score) return x.score > y.score;
  if (p.a != q.a) return p.a < q.a;
  if (x.strand != y.strand) return x.strand < y.strand;
  return p.b < q.b;
}

// ---------------------------------------------------------------- used bases

void Bits::mark(int from, int to) {
  if (from >= to) return;
  const std::size_t first = std::size_t(from) / 64, last = std::size_t(to - 1) / 64;
  const u64 head = ~u64(0) << (from % 64), tail = ~u64(0) >> (63 - (to - 1) % 64);
  if (first == last) { words[first] |= head & tail; return; }
  words[first] |= head;
  for (std::size_t i = first + 1; i < last; i++) words[i] = ~u64(0);
  words[last] |= tail;
}

int Bits::next(int from, int to, u64 flip) const {
  if (from >= to) return to;
  const std::size_t last = std::size_t(to - 1) / 64;
  std::size_t i = std::size_t(from) / 64;
  u64 bits = (words[i] ^ flip) & ~u64(0) << (from % 64);
  while (bits == 0) {
    if (i == last) return to;
    bits = words[++i] ^ flip;
  }
  return std::min(to, int(i) * 64 + std::countr_zero(bits));
}

void Used::mark(int strand, int startA, int lengthA, int startB, int lengthB) {
  a.mark(startA, startA + lengthA);
  b[strand].mark(startB, startB + lengthB);
  b[1 - strand].mark(sizeB - startB - lengthB, sizeB - startB);
}

std::vector<Chain> oneToOne(const std::vector<Chain>& chains, Used& used) {
  std::vector<Chain> pieces;
  for (const Chain& chain : chains) {
    const Bits &usedA = used.a, &usedB = used.b[chain.strand];
    std::vector<Match> piece;
    const auto close = [&] {
      const int bases = std::accumulate(piece.begin(), piece.end(), 0, [](int sum, const Match& m) { return sum + m.length; });
      if (bases >= S::minBlock) {
        const Match &first = piece.front(), &last = piece.back();
        used.mark(chain.strand, first.a, last.a + last.length - first.a, first.b, last.b + last.length - first.b);
        pieces.push_back({chain.strand, bases, std::move(piece)});
      }
      piece.clear();
    };
    for (const Match& m : chain.matches) {
      if (!piece.empty()) {                              // is the gap before this match still free?
        const Match& p = piece.back();
        if (usedA.nextMarked(p.a + p.length, m.a) < m.a || usedB.nextMarked(p.b + p.length, m.b) < m.b) close();
      }
      const int endA = m.a + m.length, endB = m.b + m.length;
      for (int i = 0; i < m.length;) {                   // the free runs inside this match
        const int next = std::max(usedA.nextFree(m.a + i, endA) - m.a, usedB.nextFree(m.b + i, endB) - m.b);
        if (next > i) { i = next; continue; }
        const int end = std::min(usedA.nextMarked(m.a + i, endA) - m.a, usedB.nextMarked(m.b + i, endB) - m.b);
        if (i > 0) close();
        piece.push_back({m.a + i, m.b + i, end - i});
        if (end < m.length) close();
        i = end;
      }
    }
    close();
  }
  return pieces;
}

}  // namespace gz
