// align.hpp - what anchors.cpp and align.cpp share. Other files use only engine.hpp.
#pragma once
#include "engine.hpp"

namespace gz {

// ---------------------------------------------------------------- matches and chains (anchors.cpp)

// An exact match: A[a + i] = B[b + i] for every i below length. b is a position on oriented B.
struct Match { int a = 0, b = 0, length = 0; };

// Matches in the same order on A and on oriented B, without overlap.
struct Chain { int strand = 0, score = 0; std::vector<Match> matches; };

// How many bases are known and equal, from x[0] and y[0] on (Forward) or from x[-1] and y[-1] back (Back).
int equalForward(const u8* x, const u8* y, int limit);
int equalBack(const u8* x, const u8* y, int limit);

// The part [from, to) of a sequence, and the table of its k-mers.
struct Part { const u8* seq; int from, to; const KmerTable& table; };

// Maximal exact matches with at least one k-mer that is unique in both parts. Only k-mers of A that start in
// [first, last) are used. found[1] gets the matches with reverseB (all of B, reversed), if it is given.
void findMatches(const Part& A, int first, int last, const Part& B, const u8* reverseB, std::vector<Match> (&found)[2], const Run& run);
void sortMatches(std::vector<Match>& matches);           // by position; every match is kept once

// All matches between two genomes, for both strands.
void findAllMatches(const Genome& A, const KmerTable& tableA, const Genome& B, const KmerTable& tableB, std::vector<Match> (&found)[2], Run& run);

// Best chains, in no special order. Matches with a different place (for example another contig) are never in one chain.
std::vector<Chain> chainMatches(const std::vector<Match>& matches, const std::vector<u64>& place, int strand, int maxGap, int minScore, const Run& run);
bool isBetter(const Chain& x, const Chain& y);           // the order in which chains may choose their bases

// ---------------------------------------------------------------- which bases are already used (anchors.cpp)

// One bit for each base.
class Bits {
 public:
  explicit Bits(std::size_t size) : words(size / 64 + 1) {}
  void clear() { words.assign(words.size(), 0); }
  void mark(int from, int to);
  bool has(int p) const { return words[std::size_t(p) / 64] >> (p % 64) & 1; }
  int nextMarked(int from, int to) const { return next(from, to, 0); }              // to = nothing found
  int nextFree(int from, int to) const { return next(from, to, ~u64(0)); }
 private:
  int next(int from, int to, u64 flip) const;
  std::vector<u64> words;
};

// The used bases of A and of B. B is kept twice, for both strands, so that we always search from left to right.
struct Used {
  Used(std::size_t sizeA, std::size_t size) : a(sizeA), b{Bits(size), Bits(size)}, sizeB(int(size)) {}
  void clear() { a.clear(); b[0].clear(); b[1].clear(); }
  void mark(int strand, int startA, int lengthA, int startB, int lengthB);           // startB on oriented B
  Bits a, b[2];
  int sizeB;
};

// A part [from, to) of a contig that no block uses yet. Positions on forward B for genome B.
// isCopy = the other genome has at least S::copyShare of its k-mers; findCopies sets it.
struct Free { int from, to; bool isCopy; };
std::vector<Free> freeParts(const Genome& genome, const Bits& used);                 // sorted; only parts of S::minBlock bases or more

// Exact matches between the free parts. Here a k-mer may have several copies: each copy in A is compared with each copy in B.
void findCopies(const Genome& A, const KmerTable& tableA, std::vector<Free>& partsA, const Genome& B, const KmerTable& tableB, std::vector<Free>& partsB,
                std::vector<Match> (&found)[2], const Run& run);

// Keeps chains from best to worst. A part that is already used by a better chain is cut away.
std::vector<Chain> oneToOne(const std::vector<Chain>& chains, Used& used);

}  // namespace gz
