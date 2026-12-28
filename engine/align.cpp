// align.cpp - base-by-base alignment between and beyond the anchors.
//
// An alignment is a list of operations: M bases side by side (equal, different, or unknown), D bases only in A,
// I bases only in B, X replaced (a stretch of A by a stretch of B).
//
// We minimise a cost instead of maximising the BLASTN score; the best alignment is the same one:
//   score = 2*matches - 3*mismatches - gaps*(5 + 2*length)  and  cost = lengthA + lengthB - score.
// So a match costs 0, a mismatch 5, a gap 5 + 3 per base. An unknown letter costs 2 (score 0).
#include "align.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <numeric>
#include <tuple>

namespace gz {
namespace {

using i16 = std::int16_t;

struct Costs { int unknown, mismatch, open, extend; };
constexpr Costs INSIDE{S::match, S::match - S::mismatch, S::gapOpen, S::gapExtend + S::match / 2};
// Past the last anchor we are stricter: match +2, mismatch -8, gap -8 -2 per base. This score only grows
// while the identity is above 80%, the same limit as in cutDivergent.
constexpr Costs BEYOND{S::match, S::match + S::endMismatch, S::endGapOpen, S::gapExtend + S::match / 2};

void addOp(std::vector<Op>& ops, char type, int length) {
  if (length <= 0) return;
  if (!ops.empty() && ops.back().type == type) ops.back().length += length; else ops.push_back({type, length});
}
void addOps(std::vector<Op>& ops, const std::vector<Op>& more) {
  for (const Op& op : more) if (op.type == 'X') ops.push_back(op); else addOp(ops, op.type, op.length);
}
int basesOfA(const Op& op) { return op.type == 'I' ? 0 : op.length; }
int basesOfB(const Op& op) { return op.type == 'D' ? 0 : op.type == 'X' ? op.lengthB : op.length; }

// ---------------------------------------------------------------- affine-gap dynamic programming (Gotoh 1982)

struct GapResult { std::vector<Op> ops; int usedX = 0, usedY = 0; };

// Keeps its memory between two alignments. Each thread has its own.
class GapAligner {
 public:
  // Aligns x[0, n) with y[0, m). step = -1 reads both pieces backwards.
  // freeEnd = false: global, both pieces are used completely.
  // freeEnd = true:  the alignment may stop anywhere; we take the end with the best score.
  // Ties: diagonal first, then a gap in B (D), then a gap in A (I). Shorter alignments win free ends.
  GapResult align(const u8* x, int n, const u8* y, int m, int step, bool freeEnd) {
    const Costs& cost = freeEnd ? BEYOND : INSIDE;
    GapResult r;
    r.usedX = freeEnd ? 0 : n;
    r.usedY = freeEnd ? 0 : m;
    // Global alignment: we only calculate a band around the diagonal. A path that leaves the band must have a gap in
    // both pieces, so we know the lowest cost of such a path. If the cost inside the band is lower, all best paths are
    // inside, and the result is exactly that of the full table. If not, this cost tells how wide the band must be.
    const int shift = std::abs(n - m), shortGaps = 2 * cost.open + cost.extend * shift;
    for (int reach = freeEnd ? n + m : 32;;) {
      // 16-bit numbers are twice as fast. They are large enough for all but very long, thin tables.
      const int found = i64(n + m) * cost.extend + 100 < BIG<i16> ? fill<i16>(x, n, y, m, step, cost, reach, freeEnd ? &r : nullptr)
                                                                  : fill<int>(x, n, y, m, step, cost, reach, freeEnd ? &r : nullptr);
      if (freeEnd || found < shortGaps + 2 * cost.extend * (reach + 1)) break;
      reach = (found - shortGaps) / (2 * cost.extend);   // wide enough: the second round is the last one
    }
    int i = r.usedX, j = r.usedY, state = 0;             // 0 = best, 1 = inside D, 2 = inside I
    while (i > 0 || j > 0) {
      const int bits = trace[rowStart(i + j, m) + std::size_t(i)];
      if (state == 0) state = bits & 3;
      if (state == 0) { addOp(r.ops, 'M', 1); i--; j--; }
      else if (state == 1) { addOp(r.ops, 'D', 1); if (!(bits & 4)) state = 0; i--; }
      else { addOp(r.ops, 'I', 1); if (!(bits & 8)) state = 0; j--; }
    }
    std::reverse(r.ops.begin(), r.ops.end());
    return r;
  }

 private:
  static constexpr int LANES = 16;                       // cells that we calculate together
  template <class Cost> static constexpr Cost BIG = Cost(sizeof(Cost) == 2 ? 30000 : 1000000000);

  // Place of cell (0, d) in trace. Each diagonal has its own row, which begins at its first cell.
  std::size_t rowStart(int d, int m) const { return std::size_t(d) * width - std::size_t(std::max(0, d - m)); }

  // The cells of one diagonal (i + j = d) do not depend on each other. So we go from diagonal to diagonal, and
  // the compiler can use the vector instructions of the processor. The order does not change any cell.
  // trace bits: 0-1 choice for the best cost (0 diagonal, 1 D, 2 I); 4 = D continues; 8 = I continues
  // The band goes `reach` cells past the diagonals of both corners. Returns the cost of the last cell.
  template <class Cost>
  int fill(const u8* x, int n, const u8* y, int m, int step, const Costs& costs, int reach, GapResult* freeEnd) {
    width = std::size_t(std::min(n, m)) + 1;
    const std::size_t cells = (std::size_t(n) + std::size_t(m) + 1) * width + LANES;
    if (trace.size() < cells) trace.resize(cells);
    // Every list has LANES places more than it needs: the last group of a diagonal may write past its end.
    const std::size_t sizeX = std::size_t(n) + 1 + LANES, sizeY = std::size_t(m) + 1 + LANES;
    auto& memory = std::get<std::vector<Cost>>(memories);
    memory.assign(5 * sizeX + 2 * sizeY, BIG<Cost>);
    Cost* const rowX = memory.data();                    // rowX[i] = base i of x; i and j count from 1
    Cost* const gapI = rowX + sizeX;                     // gapI[i] = best cost of cell (i, j) if it ends in I
    Cost *best = gapI + sizeX, *best1 = best + sizeX, *best2 = best1 + sizeX;   // [i]: this diagonal, and the two before it
    Cost* const rowY = best2 + sizeX;                    // rowY[m - j] = base j of y: backwards, so that i and the place grow together
    Cost* const gapD = rowY + sizeY;                     // gapD[m - j] = best cost of cell (i, j) if it ends in D
    for (int i = 1; i <= n; i++) rowX[i] = x[(i - 1) * step];
    for (int j = 1; j <= m; j++) rowY[m - j] = y[(j - 1) * step];
    best[0] = 0;
    int endScore = 0, lastBefore = 0;
    const int low = std::min(0, n - m) - reach, high = std::max(0, n - m) + reach;   // limits for i - j

    for (int d = 1; d <= n + m; d++) {
      Cost* const oldest = best2;
      best2 = best1; best1 = best; best = oldest;
      u8* const traces = trace.data() + rowStart(d, m);
      const int first = std::max({1, d - m, (d + low + 1) / 2}), last = std::min({n, d - 1, (d + high) / 2});
      if (last > lastBefore) gapI[last] = BIG<Cost>;     // this row begins now
      lastBefore = last;
      for (int i = first; i <= last; i += LANES)
        group(rowX + i, rowY + (m - d + i), best2 + i - 1, best1 + i - 1, best1 + i, gapD + (m - d + i), gapI + i, best + i, traces + i, costs);
      best[first - 1] = best[last + 1] = BIG<Cost>;      // outside of the band
      const Cost border = Cost(costs.open + d * costs.extend);
      if (d <= std::min(m, -low)) { best[0] = border; traces[0] = u8(2 | (d > 1 ? 8 : 0)); }
      if (d <= std::min(n, high)) { best[d] = border; traces[d] = u8(1 | (d > 1 ? 4 : 0)); }
      if (!freeEnd || first > last) continue;

      Cost lowest = BIG<Cost>;
      for (int i = first; i <= last; i++) lowest = std::min(lowest, best[i]);
      const int score = d - lowest;
      if (score <= 0 || score < endScore) continue;
      const int i = int(std::find(best + first, best + last, lowest) - best);
      if (score == endScore && i >= freeEnd->usedX) continue;   // equal scores: the shorter piece of x wins
      endScore = score;
      freeEnd->usedX = i;
      freeEnd->usedY = d - i;
    }
    return best[n];
  }

  // LANES cells of one diagonal. The copies tell the compiler that the lists do not overlap.
  template <class Cost>
  static void group(const Cost* x, const Cost* y, const Cost* before, const Cost* above, const Cost* left, Cost* gapD, Cost* gapI, Cost* best, u8* traces, const Costs& costs) {
    constexpr std::size_t SIZE = LANES * sizeof(Cost);
    const Cost unknown = Cost(costs.unknown), mismatch = Cost(costs.mismatch), open = Cost(costs.open), extend = Cost(costs.extend);
    Cost p[LANES], q[LANES], diagonal[LANES], openD[LANES], openI[LANES], oldD[LANES], oldI[LANES], bits[LANES];
    std::memcpy(p, x, SIZE); std::memcpy(q, y, SIZE); std::memcpy(diagonal, before, SIZE); std::memcpy(openD, above, SIZE);
    std::memcpy(openI, left, SIZE); std::memcpy(oldD, gapD, SIZE); std::memcpy(oldI, gapI, SIZE);
    for (int k = 0; k < LANES; k++) {
      openD[k] = Cost(openD[k] + open);
      openI[k] = Cost(openI[k] + open);
      const Cost d = Cost((oldD[k] < openD[k] ? oldD[k] : openD[k]) + extend), i = Cost((oldI[k] < openI[k] ? oldI[k] : openI[k]) + extend);
      const Cost pair = (p[k] | q[k]) > 3 ? unknown : p[k] == q[k] ? Cost(0) : mismatch;
      const Cost through = Cost(diagonal[k] + pair), low = d < through ? d : through;
      const Cost choice = i < low ? Cost(2) : d < through ? Cost(1) : Cost(0);
      bits[k] = Cost(choice | (oldD[k] < openD[k] ? 4 : 0) | (oldI[k] < openI[k] ? 8 : 0));
      oldD[k] = d;
      oldI[k] = i;
      diagonal[k] = i < low ? i : low;
    }
    for (int k = 0; k < LANES; k++) traces[k] = u8(bits[k]);
    std::memcpy(gapD, oldD, SIZE); std::memcpy(gapI, oldI, SIZE); std::memcpy(best, diagonal, SIZE);
  }

  std::tuple<std::vector<i16>, std::vector<int>> memories;
  std::vector<u8> trace;
  std::size_t width = 0;
};

// ---------------------------------------------------------------- the gap between two anchors

// Two pieces of the same length: any gapped alignment needs two gaps, cost 2 * (5 + 3) = 16 or more.
// If the straight alignment costs no more, it is the best one. A run of only unknown letters is also kept straight.
bool diagonalIsBest(const u8* x, const u8* y, int n) {
  int cost = 0, mismatches = 0;
  for (int i = 0; i < n; i++) {
    if (x[i] > 3 || y[i] > 3) cost += INSIDE.unknown;
    else if (x[i] != y[i]) { cost += INSIDE.mismatch; mismatches++; }
    if (mismatches && cost > 2 * (INSIDE.open + INSIDE.extend)) return false;
  }
  return true;
}

// A large gap: look for 21-mers that are unique inside the gap, and chain them. Empty = nothing safe was found.
std::vector<Match> matchesInGap(const u8* A, int a0, int a1, const u8* B, int b0, int b1, const Run& run) {
  const KmerTable tableA(A + a0, a1 - a0), tableB(B + b0, b1 - b0);
  std::vector<Match> found[2];
  findMatches({A, a0, a1, tableA}, a0, a1, {B, b0, b1, tableB}, nullptr, found, run);
  sortMatches(found[0]);
  // One 21-mer alone may be chance, so a chain needs twice this length.
  std::vector<Chain> chains = chainMatches(found[0], std::vector<u64>(found[0].size()), 0, std::numeric_limits<int>::max(), 2 * S::k, run);
  if (chains.empty()) return {};
  return std::move(std::min_element(chains.begin(), chains.end(), isBetter)->matches);
}

class GapFiller {
 public:
  explicit GapFiller(const Run& r) : run(r) {}

  // Aligns A[a0, a1) with B[b0, b1) completely and adds the operations to ops.
  // A large gap is split at local matches, again and again. The parts that wait are in a list, not in nested
  // calls. This always ends: each part is shorter than the gap that it comes from.
  void fill(const u8* A, int a0, int a1, const u8* B, int b0, int b1, std::vector<Op>& ops) {
    waiting.push_back({a0, a1, b0, b1, false});
    while (!waiting.empty()) {
      Piece g = waiting.back();
      waiting.pop_back();
      if (g.equal) { addOp(ops, 'M', g.a1 - g.a0); continue; }
      const int prefix = equalForward(A + g.a0, B + g.b0, std::min(g.a1 - g.a0, g.b1 - g.b0));
      addOp(ops, 'M', prefix);
      g.a0 += prefix; g.b0 += prefix;
      const int suffix = equalBack(A + g.a1, B + g.b1, std::min(g.a1 - g.a0, g.b1 - g.b0));
      g.a1 -= suffix; g.b1 -= suffix;
      const int n = g.a1 - g.a0, m = g.b1 - g.b0;
      const i64 cells = i64(n) * m;
      if (cells == 0) { addOp(ops, 'D', n); addOp(ops, 'I', m); }
      else if (n == m && diagonalIsBest(A + g.a0, B + g.b0, n)) addOp(ops, 'M', n);
      else {
        run.check();
        if (cells > S::splitCells) {
          const std::vector<Match> matches = matchesInGap(A, g.a0, g.a1, B, g.b0, g.b1, run);
          if (!matches.empty()) {                        // the last part goes on the list first
            waiting.push_back({g.a1, g.a1 + suffix, g.b1, g.b1 + suffix, true});
            for (std::size_t i = matches.size(); i-- > 0;) {
              const Match& x = matches[i];
              waiting.push_back({x.a + x.length, g.a1, x.b + x.length, g.b1, false});
              waiting.push_back({x.a, x.a + x.length, x.b, x.b + x.length, true});
              g.a1 = x.a; g.b1 = x.b;
            }
            waiting.push_back(g);
            continue;
          }
        }
        if (cells > S::maxCells) ops.push_back({'X', n, m});
        else addOps(ops, aligner.align(A + g.a0, n, B + g.b0, m, 1, false).ops);
      }
      addOp(ops, 'M', suffix);
    }
  }

 private:
  struct Piece { int a0, a1, b0, b1; bool equal; };
  const Run& run;
  GapAligner aligner;
  std::vector<Piece> waiting;
};

// ---------------------------------------------------------------- lists of operations

// An alignment also pairs bases that no longer have a clear relation. We look for the worst stretch, with
// match +1 and mismatch -4: a stretch below 80% identity has a negative sum. If the sum is -breakScore or
// lower, and the stretch has bases of both genomes, it becomes "X": a divergent segment, not a list of SNPs.
std::vector<Op> cutDivergent(const u8* A, const u8* B, const std::vector<Op>& ops, const Run& run) {
  struct Stretch { char type; int a, b, score; };        // bases with the same score
  std::vector<Stretch> list;
  for (const Op& op : ops) {
    if (op.type == 'M') {
      for (int i = 0; i < op.length;) {
        const int equal = equalForward(A + i, B + i, op.length - i);
        if (equal) list.push_back({'M', equal, equal, equal});
        i += equal;
        const auto unknown = [&](int k) { return A[k] > 3 || B[k] > 3; };
        for (const bool kind : {true, false}) {          // then unknown letters, or mismatches
          int j = i;
          while (j < op.length && unknown(j) == kind && (kind || A[j] != B[j])) j++;
          if (j > i) list.push_back({'M', j - i, j - i, kind ? 0 : -4 * (j - i)});
          i = j;
        }
      }
    } else {
      list.push_back({op.type, basesOfA(op), basesOfB(op), -std::min(4 + op.length, 12)});
    }
    A += basesOfA(op);
    B += basesOfB(op);
  }

  struct Range { std::size_t from, to; Op cut; };        // cut.type = X: write this operation; the range is not used
  std::vector<Op> out;
  std::vector<Range> waiting{{0, list.size(), {'M', 0}}};
  while (!waiting.empty()) {
    run.check();
    const Range r = waiting.back();
    waiting.pop_back();
    if (r.cut.type == 'X') { out.push_back(r.cut); continue; }
    int sum = 0, worst = 0, a = 0, b = 0;
    std::size_t start = r.from, from = r.from, to = r.from;
    for (std::size_t i = r.from; i < r.to; i++) {        // the stretch with the lowest sum
      if (sum >= 0) { sum = 0; start = i; }
      sum += list[i].score;
      if (sum < worst) { worst = sum; from = start; to = i + 1; }
    }
    for (std::size_t i = from; i < to; i++) { a += list[i].a; b += list[i].b; }
    if (worst > -S::breakScore || !a || !b) {
      for (std::size_t i = r.from; i < r.to; i++) addOp(out, list[i].type, std::max(list[i].a, list[i].b));
      continue;
    }
    waiting.push_back({to, r.to, {'M', 0}});             // the left part comes first, so it goes on the list last
    waiting.push_back({0, 0, {'X', a, b}});
    waiting.push_back({r.from, from, {'M', 0}});
  }
  return out;
}

// Moves every indel as far left on A as possible (Tan et al. 2015).
std::vector<Op> leftAlign(const u8* A, int a, const u8* B, int b, const std::vector<Op>& ops) {
  std::vector<Op> out;
  out.reserve(ops.size() + 8);
  for (const Op& op : ops) {
    if (op.type == 'M') { addOp(out, 'M', op.length); a += op.length; b += op.length; continue; }
    int length = op.length, moved = 0, pa = a, pb = b;
    while (!out.empty()) {
      Op& last = out.back();
      if (last.type == op.type) {                        // two indels meet and become one
        length += last.length;
        (op.type == 'D' ? pa : pb) -= last.length;
        out.pop_back();
        continue;
      }
      if (last.type != 'M' || (out.size() == 1 && last.length == 1)) break;      // keep one pair before the gap
      const u8 incoming = A[pa - 1], outgoing = op.type == 'D' ? A[pa + length - 1] : B[pb + length - 1];
      if (incoming > 3 || incoming != B[pb - 1] || incoming != outgoing) break;
      pa--; pb--; moved++;
      if (--last.length == 0) out.pop_back();
    }
    out.push_back({op.type, length});
    a += basesOfA(op);
    b += basesOfB(op);
    addOp(out, 'M', moved);
  }
  return out;
}

// A block must begin and end with a pair of bases. Gaps at its ends go to the unaligned segments.
bool trimGaps(Block& block) {
  std::size_t gaps = 0;
  while (gaps < block.ops.size() && block.ops[gaps].type != 'M') { block.a += basesOfA(block.ops[gaps]); block.b += basesOfB(block.ops[gaps]); gaps++; }
  block.ops.erase(block.ops.begin(), block.ops.begin() + std::ptrdiff_t(gaps));
  while (!block.ops.empty() && block.ops.back().type != 'M') block.ops.pop_back();
  return !block.ops.empty();
}

// Cuts a list of operations at every X. Returns the parts between them as blocks.
std::vector<Block> splitAtX(const std::vector<Op>& ops, int strand, int a, int b) {
  std::vector<Block> parts;
  bool begins = true;
  for (const Op& op : ops) {
    if (op.type == 'X') begins = true;
    else {
      if (begins) { parts.emplace_back(); parts.back().strand = strand; parts.back().a = a; parts.back().b = b; begins = false; }
      parts.back().ops.push_back(op);
    }
    a += basesOfA(op);
    b += basesOfB(op);
  }
  return parts;
}

void measure(Block& block) {
  block.lengthA = block.lengthB = 0;
  for (const Op& op : block.ops) { block.lengthA += basesOfA(op); block.lengthB += basesOfB(op); }
}

// ---------------------------------------------------------------- all blocks of one pair of genomes

class Builder {
 public:
  Builder(const Genome& x, const Genome& y, Run& r)
      : genomeA(x), genomeB(y), A(x.seq.data()), B{y.seq.data(), y.reverse.data()}, lastB(int(y.seq.size()) - 1), run(r), used(x.seq.size(), y.seq.size()) {}

  std::vector<Chain> joinMatches(const std::vector<Match> (&found)[2]) {
    std::vector<Chain> ofStrand[2], all;
    run.pool.each(2, [&](std::size_t strand) {
      std::vector<u64> contigs;
      contigs.reserve(found[strand].size());
      for (const Match& m : found[strand]) contigs.push_back(u64(genomeA.contigAt(m.a)) << 32 | u64(genomeB.contigAt(strand ? lastB - m.b : m.b)));
      ofStrand[strand] = chainMatches(found[strand], contigs, int(strand), S::chainGap, S::minBlock, run);
    });
    for (std::vector<Chain>& list : ofStrand) all.insert(all.end(), std::make_move_iterator(list.begin()), std::make_move_iterator(list.end()));
    std::sort(all.begin(), all.end(), isBetter);
    return all;
  }

  std::vector<Block> build(const std::vector<Chain>& chains) {
    std::vector<Chain> pieces = oneToOne(chains, used);
    std::sort(pieces.begin(), pieces.end(), [](const Chain& x, const Chain& y) { return x.matches[0].a < y.matches[0].a; });
    blocks = alignPieces(joinNeighbours(std::move(pieces)));
    searchInside(chains);
    extendBlocks();
    closeCircles();
    run.pool.each(blocks.size(), [&](std::size_t i) {
      run.check();
      Block& block = blocks[i];
      block.ops = leftAlign(A, block.a, B[block.strand], block.b, block.ops);
      measure(block);
    });
    std::stable_sort(blocks.begin(), blocks.end(), [](const Block& x, const Block& y) { return x.a < y.a; });
    return std::move(blocks);
  }

 private:
  // Joins neighbouring pieces: same contigs, same strand, and nothing else between them in A or in B.
  std::vector<Chain> joinNeighbours(std::vector<Chain> pieces) const {
    const auto endA = [](const Chain& p) { return p.matches.back().a + p.matches.back().length; };
    const auto endB = [](const Chain& p) { return p.matches.back().b + p.matches.back().length; };
    const auto startB = [&](const Chain& p) { return p.strand ? lastB - endB(p) + 1 : p.matches[0].b; };   // on forward B
    std::vector<std::size_t> order(pieces.size());
    std::iota(order.begin(), order.end(), std::size_t(0));
    std::stable_sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) { return startB(pieces[x]) < startB(pieces[y]); });
    std::vector<int> rank(pieces.size());                // place of each piece along B
    for (std::size_t i = 0; i < order.size(); i++) rank[order[i]] = int(i);
    std::vector<Chain> joined;
    int rankBefore = 0;
    for (std::size_t i = 0; i < pieces.size(); i++) {
      Chain& p = pieces[i];
      const int step = rank[i] - rankBefore;
      rankBefore = rank[i];
      if (!joined.empty() && joined.back().strand == p.strand && step == (p.strand ? -1 : 1)) {
        Chain& before = joined.back();
        const int gapA = p.matches[0].a - endA(before), gapB = p.matches[0].b - endB(before);
        if (gapA >= 0 && gapB >= 0 && gapA <= S::stitchGap && gapB <= S::stitchGap
            && genomeA.contigAt(before.matches[0].a) == genomeA.contigAt(p.matches[0].a) && genomeB.contigAt(startB(before)) == genomeB.contigAt(startB(p))) {
          before.matches.insert(before.matches.end(), p.matches.begin(), p.matches.end());
          continue;
        }
      }
      joined.push_back(std::move(p));
    }
    return joined;
  }

  // Aligns the gaps between the matches of each piece, and cuts out what is too different.
  std::vector<Block> alignPieces(const std::vector<Chain>& pieces) const {
    constexpr std::size_t GROUP = 32;                    // matches for one job
    struct Job { std::size_t piece, from; std::vector<Op> ops; };
    std::vector<Job> jobs;
    std::vector<std::size_t> firstJob;
    for (std::size_t i = 0; i < pieces.size(); i++) {
      firstJob.push_back(jobs.size());
      for (std::size_t from = 0; from < pieces[i].matches.size(); from += GROUP) jobs.push_back({i, from, {}});
    }
    firstJob.push_back(jobs.size());
    run.pool.each(jobs.size(), [&](std::size_t i) {
      Job& job = jobs[i];
      const Chain& piece = pieces[job.piece];
      GapFiller gaps(run);
      const std::size_t to = std::min(piece.matches.size(), job.from + GROUP);
      for (std::size_t k = job.from; k < to; k++) {
        const Match& m = piece.matches[k];
        if (k > 0) {
          const Match& before = piece.matches[k - 1];
          gaps.fill(A, before.a + before.length, m.a, B[piece.strand], before.b + before.length, m.b, job.ops);
        }
        addOp(job.ops, 'M', m.length);
      }
    });
    std::vector<std::vector<Block>> lists(pieces.size());
    run.pool.each(pieces.size(), [&](std::size_t i) {
      const u8* b = B[pieces[i].strand];
      std::vector<Op> ops;
      for (std::size_t k = firstJob[i]; k < firstJob[i + 1]; k++) addOps(ops, jobs[k].ops);
      for (const Block& part : splitAtX(ops, pieces[i].strand, pieces[i].matches[0].a, pieces[i].matches[0].b))
        for (Block& good : splitAtX(cutDivergent(A + part.a, b + part.b, part.ops, run), part.strand, part.a, part.b))
          if (trimGaps(good)) lists[i].push_back(std::move(good));
    });
    std::vector<Block> all;
    for (std::vector<Block>& list : lists) all.insert(all.end(), std::make_move_iterator(list.begin()), std::make_move_iterator(list.end()));
    return all;
  }

  void mark(Block& block) {
    measure(block);
    used.mark(block.strand, block.a, block.lengthA, block.b, block.lengthB);
  }

  // Second search, inside what the first search left open: divergent places and long indels. It finds short
  // inversions, and pieces that moved to another place (they look like one deletion plus one insertion).
  // We repeat it until it finds nothing new, because a piece can lie inside the gap of another moved piece.
  void searchInside(const std::vector<Chain>& chains) {
    const auto isLong = [](const Op& op) { return op.type != 'M' && op.length >= S::minBlock; };
    for (int round = 0; round < S::searchRounds; round++) {
      run.check();
      used.clear();
      for (const Block& block : blocks) {
        int a = block.a, b = block.b;
        for (const Op& op : block.ops) {
          if (!isLong(op)) used.mark(block.strand, a, basesOfA(op), b, basesOfB(op));
          a += basesOfA(op);
          b += basesOfB(op);
        }
      }
      std::vector<Block> inside = alignPieces(oneToOne(chains, used));
      if (inside.empty()) return;
      used.clear();
      for (Block& block : inside) mark(block);
      std::vector<Block> next;                           // cut the older blocks where a new piece lies in their long indel
      for (Block& block : blocks) {
        int a = block.a, b = block.b;
        bool cut = false;
        for (Op& op : block.ops) {
          const int lengthA = basesOfA(op), lengthB = basesOfB(op);
          if (isLong(op) && (used.a.nextMarked(a, a + lengthA) < a + lengthA || used.b[block.strand].nextMarked(b, b + lengthB) < b + lengthB)) {
            op = {'X', lengthA, lengthB};
            cut = true;
          }
          a += lengthA;
          b += lengthB;
        }
        if (!cut) { next.push_back(std::move(block)); continue; }
        for (Block& part : splitAtX(block.ops, block.strand, block.a, block.b)) if (trimGaps(part)) next.push_back(std::move(part));
      }
      next.insert(next.end(), std::make_move_iterator(inside.begin()), std::make_move_iterator(inside.end()));
      blocks = std::move(next);
    }
  }

  bool isFreeA(int p) const { return A[p] != WALL && !used.a.has(p); }
  bool isFreeB(int strand, int p) const { return B[strand][p] != WALL && !used.b[strand].has(p); }

  // One step of extendEnd: the pieces that were aligned, and the result.
  struct Extension { int a, b, n, m; GapResult result; };

  // Continues an alignment past its last anchor, up to the walls or to bases that are already used.
  // step = +1 to the right, -1 to the left. Returns operations in the direction of travel.
  // known = the steps of an earlier call. A step with the same pieces has the same result, so we take it from there.
  std::vector<Op> extendEnd(int strand, int a, int b, int step, std::vector<Extension>& known, GapAligner& aligner) const {
    std::vector<Op> ops;
    for (std::size_t i = 0;; i++) {
      run.check();
      int n = 0, m = 0;
      while (n < S::endWindow && isFreeA(a + step * n)) n++;
      while (m < S::endWindow && isFreeB(strand, b + step * m)) m++;
      if (!n || !m) return ops;
      if (i >= known.size() || known[i].a != a || known[i].b != b || known[i].n != n || known[i].m != m) {
        known.resize(i);
        known.push_back({a, b, n, m, aligner.align(A + a, n, B[strand] + b, m, step, true)});
      }
      const GapResult& part = known[i].result;
      if (!part.usedX) return ops;
      addOps(ops, part.ops);
      a += step * part.usedX;
      b += step * part.usedY;
      if (part.usedX < S::endWindow / 2) return ops;     // the similarity has ended
    }
  }

  // The blocks grow one after the other, because a base that one block takes is not free for the next one.
  // But this changes only a few ends. So all threads first extend all ends as if every block were the first one.
  // Then we go through the blocks in order and calculate again only the ends where something has changed.
  void extendBlocks() {
    used.clear();
    for (Block& block : blocks) mark(block);
    struct Ends { std::vector<Extension> right, left; };
    std::vector<Ends> known(blocks.size());
    const auto right = [&](std::size_t i, GapAligner& aligner) {
      const Block& block = blocks[i];
      return extendEnd(block.strand, block.a + block.lengthA, block.b + block.lengthB, 1, known[i].right, aligner);
    };
    const auto left = [&](std::size_t i, GapAligner& aligner) { return extendEnd(blocks[i].strand, blocks[i].a - 1, blocks[i].b - 1, -1, known[i].left, aligner); };
    eachPart(run.pool, blocks.size(), 1, [&](std::size_t from, std::size_t to) {
      GapAligner aligner;
      for (std::size_t i = from; i < to; i++) { right(i, aligner); left(i, aligner); }
    });
    GapAligner aligner;
    for (std::size_t i = 0; i < blocks.size(); i++) {
      Block& block = blocks[i];
      addOps(block.ops, right(i, aligner));
      std::vector<Op> ops = left(i, aligner);
      for (const Op& op : ops) { block.a -= basesOfA(op); block.b -= basesOfB(op); }
      std::reverse(ops.begin(), ops.end());
      addOps(ops, block.ops);
      block.ops = std::move(ops);
      mark(block);
      known[i] = {};
    }
  }

  // Circular genomes: if a block stops only because the contig of B ends, go on at the other end of that contig.
  void closeCircles() {
    GapAligner aligner;
    const std::size_t count = blocks.size();
    for (std::size_t i = 0; i < count; i++) {
      const int strand = blocks[i].strand, a = blocks[i].a, b = blocks[i].b, endA = a + blocks[i].lengthA, endB = b + blocks[i].lengthB;
      const Contig& contig = genomeB.contigs[std::size_t(genomeB.contigAt(strand ? lastB - b : b))];
      const int first = strand ? lastB - (contig.start + contig.length - 1) : contig.start, last = first + contig.length - 1;
      if (endB - 1 == last) wrap(strand, endA, first, 1, aligner);
      if (b == first) wrap(strand, a - 1, last, -1, aligner);
    }
  }

  void wrap(int strand, int a, int b, int step, GapAligner& aligner) {
    if (!isFreeA(a) || !isFreeB(strand, b)) return;
    std::vector<Extension> none;
    Block block;
    block.strand = strand;
    block.ops = extendEnd(strand, a, b, step, none, aligner);
    if (block.ops.empty()) return;
    measure(block);
    const bool usesAll = !isFreeA(a + step * block.lengthA) || !isFreeB(strand, b + step * block.lengthB);
    if (!usesAll && block.lengthA < S::k) return;        // a few equal bases may be chance
    if (step < 0) std::reverse(block.ops.begin(), block.ops.end());
    block.a = step < 0 ? a - block.lengthA + 1 : a;
    block.b = step < 0 ? b - block.lengthB + 1 : b;
    mark(block);
    blocks.push_back(std::move(block));
  }

  const Genome &genomeA, &genomeB;
  const u8* const A;
  const u8* const B[2];                                  // oriented B
  const int lastB;
  Run& run;
  Used used;
  std::vector<Block> blocks;
};

}  // namespace

Alignment buildBlocks(const Genome& A, const KmerTable& tableA, const Genome& B, const KmerTable& tableB, Run& run, const std::string& label) {
  run.step("Finding exact matches" + label);
  std::vector<Match> found[2];
  findAllMatches(A, tableA, B, tableB, found, run);
  run.step("Joining matches into blocks" + label);
  Builder builder(A, B, run);
  const std::vector<Chain> chains = builder.joinMatches(found);
  run.step("Aligning base by base" + label);
  Alignment result;
  result.mems = int(found[0].size() + found[1].size());
  result.blocks = builder.build(chains);
  return result;
}

}  // namespace gz
