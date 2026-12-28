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
#include <bit>
#include <cstdint>
#include <cstring>
#include <deque>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <set>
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

// n bases of A have m other bases of B at their place. If both pieces have the size of a structural event, the
// block ends here. If not, it is one long indel with a few replaced bases: I and D at the same place, in this order.
void addReplaced(std::vector<Op>& ops, int n, int m) {
  if (std::min(n, m) >= S::largeEvent) { ops.push_back({'X', n, m}); return; }
  addOp(ops, 'I', m);
  addOp(ops, 'D', n);
}

// ---------------------------------------------------------------- affine-gap dynamic programming (Gotoh 1982)

struct GapResult { std::vector<Op> ops; int usedX = 0, usedY = 0, cost = 0; };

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
      r.cost = found;                                    // of the last cell: only useful if the alignment is global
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
        if (cells > S::maxCells) addReplaced(ops, n, m);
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

// In a tandem repeat, an anchor can join two different copies of the unit, because a SNP makes one word unique. Then
// the list has an insertion and a deletion close together that nobody needs. So gaps of both kinds that lie close
// together are aligned again as one table, without anchors. We keep the result only if it costs less and does not
// have more gaps: many small gaps can cost less, too, but they come from chance (see removeChance).
std::vector<Op> alignAgain(const u8* A, const u8* B, const std::vector<Op>& ops, GapAligner& aligner, const Run& run) {
  const auto isGap = [&](std::size_t k) { return k < ops.size() && (ops[k].type == 'D' || ops[k].type == 'I'); };
  const auto costOf = [&](std::size_t from, std::size_t to) {
    int cost = 0;
    const u8 *x = A, *y = B;
    for (; from < to; x += basesOfA(ops[from]), y += basesOfB(ops[from]), from++) {
      if (isGap(from)) { cost += INSIDE.open + INSIDE.extend * ops[from].length; continue; }
      for (int k = 0; k < ops[from].length; k++) cost += x[k] > 3 || y[k] > 3 ? INSIDE.unknown : x[k] != y[k] ? INSIDE.mismatch : 0;
    }
    return cost;
  };
  std::vector<Op> out;
  out.reserve(ops.size());
  for (std::size_t i = 0; i < ops.size();) {
    std::size_t end = i + 1;                             // the group is [i, end): n bases of A and m of B
    int n = basesOfA(ops[i]), m = basesOfB(ops[i]);
    bool hasD = ops[i].type == 'D', hasI = ops[i].type == 'I';
    while (isGap(i)) {                                   // it grows by the next gap, and by the pairs before this gap
      const std::size_t gap = isGap(end) ? end : end + 1;
      if (!isGap(gap) || (gap > end && (ops[end].type != 'M' || ops[end].length > S::groupGap))) break;
      const int pairs = gap > end ? ops[end].length : 0, a = n + pairs + basesOfA(ops[gap]), b = m + pairs + basesOfB(ops[gap]);
      if (i64(a) * b > S::maxCells) break;
      n = a; m = b; end = gap + 1;
      (ops[gap].type == 'D' ? hasD : hasI) = true;
    }
    bool better = false;
    if (hasD && hasI) {
      run.check();
      const GapResult again = aligner.align(A, n, B, m, 1, false);
      const auto gaps = [](auto from, auto to) { return std::count_if(from, to, [](const Op& op) { return op.type != 'M'; }); };
      const auto old = ops.begin() + std::ptrdiff_t(i);
      better = again.cost < costOf(i, end) && gaps(again.ops.begin(), again.ops.end()) <= gaps(old, old + std::ptrdiff_t(end - i));
      if (better) addOps(out, again.ops);
    }
    for (; i < end; i++) if (!better) addOps(out, {ops[i]});
    A += n;
    B += m;
  }
  return out;
}

// A run of pairs of one kind, or one gap: the small parts of an alignment.
struct Part {
  enum Kind : u8 { EQUAL, DIFFERENT, UNKNOWN_PAIR, GAP, REPLACED } kind;       // GAP = only a or only b, REPLACED = both
  int a, b;                                              // bases of A and of B
  bool cut = false;                                      // REPLACED: this was already an X
};

std::vector<Part> partsOf(const u8* A, const u8* B, const std::vector<Op>& ops) {
  std::vector<Part> list;
  for (const Op& op : ops) {
    if (op.type == 'M') {
      for (int i = 0; i < op.length;) {
        const int equal = equalForward(A + i, B + i, op.length - i);
        if (equal) list.push_back({Part::EQUAL, equal, equal});
        i += equal;
        const auto unknown = [&](int k) { return A[k] > 3 || B[k] > 3; };
        for (const bool kind : {true, false}) {          // then unknown letters, or mismatches
          int j = i;
          while (j < op.length && unknown(j) == kind && (kind || A[j] != B[j])) j++;
          if (j > i) list.push_back({kind ? Part::UNKNOWN_PAIR : Part::DIFFERENT, j - i, j - i});
          i = j;
        }
      }
    } else {
      list.push_back({op.type == 'X' ? Part::REPLACED : Part::GAP, basesOfA(op), basesOfB(op), op.type == 'X'});
    }
    A += basesOfA(op);
    B += basesOfB(op);
  }
  return list;
}

void addPart(std::vector<Op>& ops, const Part& p) {
  if (p.cut) ops.push_back({'X', p.a, p.b});
  else if (p.kind == Part::REPLACED) addReplaced(ops, p.a, p.b);
  else addOp(ops, p.kind != Part::GAP ? 'M' : p.a ? 'D' : 'I', std::max(p.a, p.b));
}

// Next to a long gap, the best score is not the truth: if 30 bases of A lie opposite 3,000 new bases of B, there are
// always a few equal bases somewhere, and each one saves the cost of a gap. So a pair of bases needs evidence there.
//
// An event is an indel of largeEvent bases or more, or an X. It grows over its neighbours by two rules:
//   Island  Pairs between the event and the next gap stay only if chance does not explain them. In two random pieces
//           of n and m bases, the best island has about log2(n x m) bits. We ask for chanceBits more. One point
//           of the score +2 / -3 is worth about one bit (Karlin and Altschul 1990).
//   Edge    If the event has bases of both genomes, a difference next to it stays only if the pairs between them have
//           a score of endScore or more. extendEnd uses the same rule for the end of a block. We test each edge only
//           one time, at the end: edges = true.
std::vector<Op> removeChance(const u8* A, const u8* B, const std::vector<Op>& ops, bool edges) {
  const auto isLong = [](const Op& op) { return op.type == 'X' || (op.type != 'M' && op.length >= S::largeEvent); };
  if (std::none_of(ops.begin(), ops.end(), isLong)) return ops;
  const std::vector<Part> list = partsOf(A, B, ops);
  std::vector<Part> done;                                // the parts before the event
  Part event{};
  const auto absorb = [&](const Part& p) { event.a += p.a; event.b += p.b; event.cut |= p.cut; };
  const auto scoreOf = [](const Part& p) { return p.kind == Part::EQUAL ? S::match * p.a : p.kind == Part::DIFFERENT ? S::mismatch * p.a : 0; };
  // How many parts belong to the event? part(i) = the i-th part from its edge on.
  const auto island = [&](const auto& part, std::size_t size) -> std::size_t {
    int score = 0, a = event.a, b = event.b;
    for (std::size_t i = 0; i < size; i++) {
      const Part& p = part(i);
      a += p.a; b += p.b;
      if (p.kind >= Part::GAP) { if (score < int(std::bit_width(u64(a) * u64(b))) + S::chanceBits) return i + 1; break; }
      score += scoreOf(p);
      if (score >= 64 + S::chanceBits) break;            // more than any limit
    }
    return 0;
  };
  const auto edge = [&](const auto& part, std::size_t size) {
    std::size_t end = 0;
    int score = 0;
    for (std::size_t i = 0; event.a && event.b && i < size && score < S::endScore && part(i).kind < Part::GAP; i++) {
      if (part(i).kind != Part::EQUAL) end = i + 1;
      score = std::max(0, score + scoreOf(part(i)));
    }
    return end;
  };
  for (std::size_t i = 0; i < list.size();) {
    event = list[i++];
    if (event.kind < Part::GAP || (!event.cut && std::max(event.a, event.b) < S::largeEvent)) { done.push_back(event); continue; }
    const auto grow = [&](const auto& rule) {
      const std::size_t right = rule([&](std::size_t k) -> const Part& { return list[i + k]; }, list.size() - i);
      for (std::size_t k = 0; k < right; k++) absorb(list[i++]);
      const std::size_t left = rule([&](std::size_t k) -> const Part& { return done[done.size() - 1 - k]; }, done.size());
      for (std::size_t k = 0; k < left; k++) { absorb(done.back()); done.pop_back(); }
      return left || right;
    };
    while (grow(island)) {}
    if (edges) grow(edge);
    event.kind = event.a && event.b ? Part::REPLACED : Part::GAP;
    done.push_back(event);
  }
  std::vector<Op> out;
  for (Part p : done) {
    int before = 0, after = 0;                           // equal bases at both ends belong to the neighbours
    if (p.kind == Part::REPLACED) {
      before = equalForward(A, B, std::min(p.a, p.b));
      after = equalBack(A + p.a, B + p.b, std::min(p.a, p.b) - before);
    }
    A += p.a;
    B += p.b;
    p.a -= before + after;
    p.b -= before + after;
    addOp(out, 'M', before);
    addPart(out, p);
    addOp(out, 'M', after);
  }
  return out;
}

// An alignment also pairs bases that no longer have a clear relation. We look for bad stretches, with match +1 and
// mismatch -4: a stretch below 80% identity has a negative sum. If the sum is -breakScore or lower, the stretch
// becomes "X": a divergent segment, not a list of SNPs. It ends where a similar part with a sum of +breakScore
// follows. So every stretch is as bad as possible, and no good part is lost inside it.
std::vector<Op> cutDivergent(const u8* A, const u8* B, const std::vector<Op>& ops) {
  const std::vector<Part> list = partsOf(A, B, ops);
  std::vector<Op> out;
  std::size_t written = 0;
  int sum = 0, worst = 0;
  std::size_t start = 0, from = 0, to = 0;               // the stretch with the lowest sum so far: [from, to)
  const auto cut = [&] {
    if (worst > -S::breakScore) return;
    for (; written < from; written++) addPart(out, list[written]);
    int a = 0, b = 0;
    for (; written < to; written++) { a += list[written].a; b += list[written].b; }
    out.push_back({'X', a, b});
  };
  for (std::size_t i = 0; i < list.size(); i++) {
    const Part& p = list[i];
    if (p.cut) { cut(); sum = worst = 0; continue; }     // the block already ends here
    const int size = std::max(p.a, p.b);
    if (sum >= 0) { sum = 0; start = i; }
    sum += p.kind == Part::EQUAL ? size : p.kind == Part::DIFFERENT ? -4 * size : p.kind == Part::UNKNOWN_PAIR ? 0 : -std::min(4 + size, 12);
    if (sum < worst) { worst = sum; from = start; to = i + 1; }
    else if (worst <= -S::breakScore && sum - worst >= S::breakScore) { cut(); sum = worst = 0; }
  }
  cut();
  for (; written < list.size(); written++) addPart(out, list[written]);
  return out;
}

// Moves every indel as far left on A as possible (Tan et al. 2015).
std::vector<Op> leftAlign(const u8* A, int a, const u8* B, int b, const std::vector<Op>& ops) {
  std::vector<Op> out;
  out.reserve(ops.size() + 8);
  for (const Op& op : ops) {
    if (op.type == 'M') { addOp(out, 'M', op.length); a += op.length; b += op.length; continue; }
    int length = op.length, moved = 0, pa = a, pb = b;
    // A replaced piece is I and D at the same place (see addReplaced): it stays together, so it does not move.
    const bool replaced = op.type == 'I' && &op != &ops.back() && (&op + 1)->type == 'D';
    while (!replaced && !out.empty()) {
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

// ops leads from x[0] and y[0] to the end of a block, inside a contig. A few equal bases behind a difference can be
// chance there. So a difference stays only if the pairs behind it have a score of endScore or more. If not, the block
// ends before it, and we test the next one.
void trimEnd(std::vector<Op>& ops, const u8* x, const u8* y, int step) {
  int n = 0, m = 0, score = 0;
  for (const Op& op : ops) { n += basesOfA(op); m += basesOfB(op); }
  std::size_t kept = ops.size();                         // the block ends inside ops[kept - 1], after this many of its bases
  int length = ops.empty() ? 0 : ops.back().length;
  for (std::size_t i = ops.size(); i-- > 0 && score < S::endScore;) {
    const Op& op = ops[i];
    if (op.type != 'M') {
      kept = i; length = i ? ops[i - 1].length : 0;
      score = std::max(0, score - S::gapOpen - S::gapExtend * op.length);
      n -= basesOfA(op); m -= basesOfB(op);
      continue;
    }
    for (int k = op.length; k > 0 && score < S::endScore; k--) {
      n--; m--;
      if (x[n * step] < 4 && x[n * step] == y[m * step]) { score += S::match; continue; }
      kept = i + 1; length = k - 1;
      if (x[n * step] < 4 && y[m * step] < 4) score = std::max(0, score + S::mismatch);
    }
  }
  ops.resize(kept);
  if (kept && (ops.back().length = length) == 0) ops.pop_back();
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

// The same alignment with the two genomes exchanged: B is the first one now.
Block exchanged(const Block& block, const Genome& A, const Genome& B) {
  Block out;
  out.strand = block.strand;
  out.a = block.strand ? int(B.seq.size()) - block.b - block.lengthB : block.b;
  out.b = block.strand ? int(A.seq.size()) - block.a - block.lengthA : block.a;
  std::vector<Op> ops = block.ops;
  for (Op& op : ops) op.type = op.type == 'D' ? 'I' : op.type == 'I' ? 'D' : 'M';
  if (block.strand) std::reverse(ops.begin(), ops.end());
  for (std::size_t i = 1; i < ops.size(); i++) if (ops[i - 1].type == 'D' && ops[i].type == 'I') std::swap(ops[i - 1], ops[i]);   // a replaced piece: first I, then D
  out.ops = leftAlign(B.seq.data(), out.a, (block.strand ? A.reverse : A.seq).data(), out.b, ops);
  measure(out);
  return out;
}

// ---------------------------------------------------------------- all blocks of one pair of genomes

class Builder {
 public:
  Builder(const Genome& x, const KmerTable& wordsX, const Genome& y, const KmerTable& wordsY, Run& r)
      : genomeA(x), genomeB(y), tableA(wordsX), tableB(wordsY), A(x.seq.data()), B{y.seq.data(), y.reverse.data()}, lastB(int(y.seq.size()) - 1), run(r), used(x.seq.size(), y.seq.size()) {}

  std::vector<Chain> joinMatches(const std::vector<Match> (&found)[2]) {
    return joinMatches(found, [&](int p) { return genomeA.contigAt(p); }, [&](int p) { return genomeB.contigAt(p); });
  }

  // Only matches with the same placeA(position on A) and the same placeB(position on forward B) can be in one chain.
  template <class PlaceA, class PlaceB>
  std::vector<Chain> joinMatches(const std::vector<Match> (&found)[2], const PlaceA& placeA, const PlaceB& placeB) {
    std::vector<Chain> ofStrand[2], all;
    run.pool.each(2, [&](std::size_t strand) {
      std::vector<u64> places;
      places.reserve(found[strand].size());
      for (const Match& m : found[strand]) places.push_back(u64(placeA(m.a)) << 32 | u64(placeB(strand ? lastB - m.b : m.b)));
      ofStrand[strand] = chainMatches(found[strand], places, int(strand), S::chainGap, S::minBlock, run);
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
    extendBlocks(0);
    closeCircles(0);
    pairCopies();
    pairEqualContigs();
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
      const u8* a = A + pieces[i].matches[0].a;
      b += pieces[i].matches[0].b;
      GapAligner aligner;
      ops = removeChance(a, b, alignAgain(a, b, ops, aligner, run), false);
      ops = removeChance(a, b, cutDivergent(a, b, ops), true);      // again, because now the block has new ends
      for (Block& part : splitAtX(ops, pieces[i].strand, pieces[i].matches[0].a, pieces[i].matches[0].b))
        if (trimGaps(part)) lists[i].push_back(std::move(part));
    });
    std::vector<Block> all;
    for (std::vector<Block>& list : lists) all.insert(all.end(), std::make_move_iterator(list.begin()), std::make_move_iterator(list.end()));
    return all;
  }

  void mark(Block& block) {
    measure(block);
    used.mark(block.strand, block.a, block.lengthA, block.b, block.lengthB);
  }

  static bool isLong(const Op& op) { return op.type != 'M' && op.length >= S::minBlock; }

  // Marks the blocks, but not their long indels: another piece can lie there.
  void markWithoutLongGaps() {
    used.clear();
    for (const Block& block : blocks) {
      int a = block.a, b = block.b;
      for (const Op& op : block.ops) {
        if (!isLong(op)) used.mark(block.strand, a, basesOfA(op), b, basesOfB(op));
        a += basesOfA(op);
        b += basesOfB(op);
      }
    }
  }

  // Second search, inside what the first search left open: divergent places and long indels. It finds short
  // inversions, and pieces that moved to another place (they look like one deletion plus one insertion).
  // We repeat it until it finds nothing new, because a piece can lie inside the gap of another moved piece.
  // It always ends: every round pairs bases that had no partner before. The new blocks stand behind the older ones;
  // the result is the place of the first new one.
  std::size_t searchInside(const std::vector<Chain>& chains) {
    std::size_t older = blocks.size();
    for (;;) {
      run.check();
      markWithoutLongGaps();
      std::vector<Block> inside = alignPieces(oneToOne(chains, used));
      if (inside.empty()) return older;
      used.clear();
      for (Block& block : inside) mark(block);
      std::vector<Block> next;                           // cut the older blocks where a new piece lies in their long indel
      std::size_t olderParts = 0;
      for (std::size_t i = 0; i < blocks.size(); i++) {
        Block& block = blocks[i];
        if (i == older) olderParts = next.size();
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
      older = older < blocks.size() ? olderParts : next.size();
      next.insert(next.end(), std::make_move_iterator(inside.begin()), std::make_move_iterator(inside.end()));
      blocks = std::move(next);
    }
  }

  // The first blocks need 21-mers that occur once in each genome. What is left now are repeats: a plasmid that is there
  // two times, an insertion sequence at another place. Each copy in A gets the most similar free copy in B as its
  // partner. One of the two free parts must be a copy as a whole: the other genome has nearly all of its 21-mers, or
  // the chain covers nearly all of it. Two long parts that only share a small repeat are not copies of each other.
  void pairCopies() {
    markWithoutLongGaps();
    std::vector<Free> partsA = freeParts(genomeA, used.a), partsB = freeParts(genomeB, used.b[0]);
    std::vector<Match> found[2];
    findCopies(genomeA, tableA, partsA, genomeB, tableB, partsB, found, run);
    const auto indexIn = [](const std::vector<Free>& parts, int p) {
      return std::size_t(std::upper_bound(parts.begin(), parts.end(), p, [](int value, const Free& x) { return value < x.from; }) - parts.begin()) - 1;
    };
    std::vector<Chain> chains = joinMatches(found, [&](int p) { return indexIn(partsA, p); }, [&](int p) { return indexIn(partsB, p); });
    std::erase_if(chains, [&](const Chain& chain) {
      const Match &first = chain.matches.front(), &last = chain.matches.back();
      const auto isCopy = [](const Free& part, int bases) { return part.isCopy || bases >= S::copyShare * (part.to - part.from); };
      return !isCopy(partsA[indexIn(partsA, first.a)], last.a + last.length - first.a)
          && !isCopy(partsB[indexIn(partsB, chain.strand ? lastB - first.b : first.b)], last.b + last.length - first.b);
    });
    if (chains.empty()) return;
    const std::size_t first = searchInside(chains);
    extendBlocks(first);
    closeCircles(first);
  }

  // Contigs without any aligned base, for example because they are shorter than minBlock: the same letters on one of
  // the two strands are the same contig. Equal contigs are paired in the order of the files.
  void pairEqualContigs() {
    used.clear();
    for (Block& block : blocks) mark(block);
    const auto isUnused = [](const Contig& c, const Bits& bits) { return bits.nextMarked(c.start, c.start + c.length) == c.start + c.length; };
    std::set<int> lengths;
    for (const Contig& c : genomeA.contigs) if (isUnused(c, used.a)) lengths.insert(c.length);
    std::map<Seq, std::deque<int>> waiting;              // contigs of B: letters, and the start of each copy
    for (const Contig& c : genomeB.contigs)
      if (lengths.count(c.length) && isUnused(c, used.b[0])) waiting[Seq(B[0] + c.start, B[0] + c.start + c.length)].push_back(c.start);
    for (const Contig& c : genomeA.contigs) {
      if (waiting.empty() || !isUnused(c, used.a)) continue;
      auto partner = waiting.find(Seq(A + c.start, A + c.start + c.length));
      const int strand = partner == waiting.end();
      if (strand) partner = waiting.find(reverseComplement(A + c.start, std::size_t(c.length)));
      if (partner == waiting.end()) continue;
      const int b = partner->second.front();
      partner->second.pop_front();
      if (partner->second.empty()) waiting.erase(partner);
      Block block;
      block.strand = strand;
      block.a = c.start;
      block.b = strand ? lastB - (b + c.length - 1) : b;
      block.ops = {{'M', c.length}};
      blocks.push_back(std::move(block));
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
    const int startA = a, startB = b;
    for (std::size_t i = 0;; i++) {
      run.check();
      int n = 0, m = 0;
      while (n < S::endWindow && isFreeA(a + step * n)) n++;
      while (m < S::endWindow && isFreeB(strand, b + step * m)) m++;
      if (!n || !m) return ops;                          // the end of a contig, or the next block
      if (i >= known.size() || known[i].a != a || known[i].b != b || known[i].n != n || known[i].m != m) {
        known.resize(i);
        GapResult end = aligner.align(A + a, n, B[strand] + b, m, step, true);
        // These strict scores only find the end. What lies before it gets the same scores as every other part of a block.
        if (end.ops.size() > 1) end.ops = aligner.align(A + a, end.usedX, B[strand] + b, end.usedY, step, false).ops;
        known.push_back({a, b, n, m, std::move(end)});
      }
      const GapResult& part = known[i].result;
      addOps(ops, part.ops);
      a += step * part.usedX;
      b += step * part.usedY;
      if (part.usedX >= S::endWindow / 2) continue;
      int unknown = 0;                                   // here the similarity ends, or a run of unknown letters hides it
      while (isFreeA(a) && isFreeB(strand, b) && (A[a] > 3 || B[strand][b] > 3)) { a += step; b += step; unknown++; }
      if (!unknown) break;
      addOp(ops, 'M', unknown);
    }
    if (isFreeA(a) && isFreeB(strand, b)) trimEnd(ops, A + startA, B[strand] + startB, step);
    return ops;
  }

  // The blocks grow one after the other, because a base that one block takes is not free for the next one.
  // But this changes only a few ends. So all threads first extend all ends as if every block were the first one.
  // Then we go through the blocks in order and calculate again only the ends where something has changed.
  void extendBlocks(std::size_t first) {
    used.clear();
    for (Block& block : blocks) mark(block);
    struct Ends { std::vector<Extension> right, left; };
    std::vector<Ends> known(blocks.size());
    const auto right = [&](std::size_t i, GapAligner& aligner) {
      const Block& block = blocks[i];
      return extendEnd(block.strand, block.a + block.lengthA, block.b + block.lengthB, 1, known[i].right, aligner);
    };
    const auto left = [&](std::size_t i, GapAligner& aligner) { return extendEnd(blocks[i].strand, blocks[i].a - 1, blocks[i].b - 1, -1, known[i].left, aligner); };
    eachPart(run.pool, blocks.size() - first, 1, [&](std::size_t from, std::size_t to) {
      GapAligner aligner;
      for (std::size_t i = first + from; i < first + to; i++) { right(i, aligner); left(i, aligner); }
    });
    GapAligner aligner;
    for (std::size_t i = first; i < blocks.size(); i++) {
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

  // Circular genomes: if a block stops only because a contig of one genome ends, go on at the other end of that contig.
  void closeCircles(std::size_t first) {
    GapAligner aligner;
    const std::size_t count = blocks.size();
    for (std::size_t i = first; i < count; i++) {
      const int strand = blocks[i].strand, a = blocks[i].a, b = blocks[i].b, endA = a + blocks[i].lengthA, endB = b + blocks[i].lengthB;
      const Contig &ofA = genomeA.contigs[std::size_t(genomeA.contigAt(a))], &ofB = genomeB.contigs[std::size_t(genomeB.contigAt(strand ? lastB - b : b))];
      const int beginA = ofA.start, lastOfA = beginA + ofA.length - 1;
      const int beginB = strand ? lastB - (ofB.start + ofB.length - 1) : ofB.start, lastOfB = beginB + ofB.length - 1;
      if (endB - 1 == lastOfB) wrap(strand, endA, beginB, 1, aligner);
      if (b == beginB) wrap(strand, a - 1, lastOfB, -1, aligner);
      if (endA - 1 == lastOfA) wrap(strand, beginA, endB, 1, aligner);
      if (a == beginA) wrap(strand, lastOfA, b - 1, -1, aligner);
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
    const bool closed = !isFreeA(a + step * block.lengthA) && !isFreeB(strand, b + step * block.lengthB);
    if (step < 0) std::reverse(block.ops.begin(), block.ops.end());
    block.a = step < 0 ? a - block.lengthA + 1 : a;
    block.b = step < 0 ? b - block.lengthB + 1 : b;
    if (!trimGaps(block)) return;                        // the first step behind the start point can be a gap
    measure(block);
    if (!closed && block.lengthA < S::k) return;         // a few equal bases may be chance
    mark(block);
    blocks.push_back(std::move(block));
  }

  const Genome &genomeA, &genomeB;
  const KmerTable &tableA, &tableB;
  const u8* const A;
  const u8* const B[2];                                  // oriented B
  const int lastB;
  Run& run;
  Used used;
  std::vector<Block> blocks;
};

}  // namespace

Alignment buildBlocks(const Genome& A, const KmerTable& tableA, const Genome& B, const KmerTable& tableB, Run& run, const std::string& label) {
  if (B.seq < A.seq) {
    // If two alignments are equally good, the position decides, and then A-B and B-A could differ a little. So we always align the two genomes in the
    // same order, the one with the lower letters first, and exchange them in the result.
    Alignment result = buildBlocks(B, tableB, A, tableA, run, label);
    run.pool.each(result.blocks.size(), [&](std::size_t i) { run.check(); result.blocks[i] = exchanged(result.blocks[i], B, A); });
    std::stable_sort(result.blocks.begin(), result.blocks.end(), [](const Block& x, const Block& y) { return x.a < y.a; });
    return result;
  }
  run.step("Finding exact matches" + label);
  std::vector<Match> found[2];
  findAllMatches(A, tableA, B, tableB, found, run);
  run.step("Joining matches into blocks" + label);
  Builder builder(A, tableA, B, tableB, run);
  const std::vector<Chain> chains = builder.joinMatches(found);
  run.step("Aligning base by base" + label);
  Alignment result;
  result.mems = int(found[0].size() + found[1].size());
  result.blocks = builder.build(chains);
  return result;
}

}  // namespace gz
