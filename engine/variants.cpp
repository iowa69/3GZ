// variants.cpp - turns the alignment into a list of SNPs and indels, segments and counts.
#include <algorithm>
#include <numeric>

#include "engine.hpp"

namespace gz {

// Walks along all blocks. Every base pair, SNP and indel is counted here, and nowhere else.
Called callVariants(const Genome& genomeA, const Genome& genomeB, Alignment& alignment) {
  const u8* const A = genomeA.seq.data();
  const int lastB = int(genomeB.seq.size()) - 1;
  Called out;
  out.alignedA.assign(genomeA.seq.size(), 0);
  out.alignedB.assign(genomeB.seq.size(), 0);
  u8 *const alignedA = out.alignedA.data(), *const alignedB = out.alignedB.data();
  Totals& total = out.total;
  for (std::size_t index = 0; index < alignment.blocks.size(); index++) {
    Block& block = alignment.blocks[index];
    const u8* const B = (block.strand ? genomeB.reverse : genomeB.seq).data();
    const auto forward = [&](int p) { return block.strand ? lastB - p : p; };
    int a = block.a, b = block.b;
    block.matches = block.mismatches = 0;
    for (std::size_t i = 0; i < block.ops.size(); i++) {
      const char type = block.ops[i].type;
      const int length = block.ops[i].length;
      // An indel can move to the right only over the bases that follow it.
      const int room = i + 1 < block.ops.size() && block.ops[i + 1].type == 'M' ? block.ops[i + 1].length : 0;
      Variant v;
      v.block = int(index);
      if (type == 'M') {
        for (int n = 0; n < length; n++, a++, b++) {
          const u8 x = A[a], y = B[b];
          alignedA[a] = alignedB[forward(b)] = 1;
          if (x > 3 || y > 3) { total.unknownPairs++; alignedA[a] = 3; continue; }
          if (x == y) { block.matches++; continue; }
          block.mismatches++;
          v.a = v.last = a; v.b = forward(b); v.ref = x; v.alt = y;
          out.variants.push_back(v);
        }
        continue;
      }
      int shift = 0;
      v.length = length;
      if (type == 'D') {
        while (shift < room && A[a + shift] == A[a + shift + length] && A[a + shift] == B[b + shift]) shift++;
        v.type = DEL; v.a = a; v.b = forward(b - 1); v.last = a + shift;
        std::fill_n(alignedA + a, length, u8(2));
        a += length;
        total.del++; total.delBases += length;
      } else {
        while (shift < room && B[b + shift] == B[b + shift + length] && B[b + shift] == A[a + shift]) shift++;
        v.type = INS; v.a = a - 1; v.orientedB = b; v.last = a - 1 + shift;
        v.b = block.strand ? forward(b + length - 1) : b;                 // the lowest position on the forward strand
        std::fill_n(alignedB + v.b, length, u8(2));
        b += length;
        total.ins++; total.insBases += length;
      }
      out.variants.push_back(v);
    }
    total.matches += block.matches; total.mismatches += block.mismatches;
  }
  return out;
}

// Flags the places where a variant is less certain. No flag = the "clear" zone.
void flagZones(std::vector<Variant>& variants, const Genome& genomeA, const Genome& genomeB, const Alignment& alignment,
               const Seq& uniqueA, const Seq& uniqueB, const KmerTable& tableA, const KmerTable& tableB, Pool& pool) {
  const int lastB = int(genomeB.seq.size()) - 1;
  const auto distanceToEnd = [](const Genome& genome, int p) {
    const Contig& c = genome.contigs[std::size_t(genome.contigAt(p))];
    return std::min(p - c.start, c.start + c.length - 1 - p);
  };
  const auto runLength = [](const Seq& seq, int p) {     // length of the run of equal bases that starts at p; a wall ends it
    const u8* const s = seq.data() + p;
    int n = 1;
    while (s[0] < 4 && s[n] == s[0]) n++;
    return n;
  };
  // Does the k-mer centred on this position exist in the other genome? Then the allele is not new:
  // it is probably the other copy of a repeat.
  const auto existsIn = [](const Seq& seq, int p, const KmerTable& table) {
    const int from = p - S::k / 2;
    bool found = false;
    forEachKmer(seq.data(), std::max(0, from), std::min(int(seq.size()), from + S::k), [&](int, int, u64 kmer) { found = table.find(kmer) >= 0; });
    return found;
  };
  // Two neighbours in the list. Only the length of the left one counts: a deletion on the right side begins at its position.
  const auto near = [](const Variant& left, const Variant& right) {
    return left.block == right.block && right.a - left.a - (left.type == DEL ? left.length : 0) < S::k;
  };
  eachPart(pool, variants.size(), 256, [&](std::size_t from, std::size_t to) {
    for (std::size_t i = from; i < to; i++) {
      Variant& v = variants[i];
      const int strand = alignment.blocks[std::size_t(v.block)].strand;
      const Seq& B = strand ? genomeB.reverse : genomeB.seq;
      int zone = 0;
      if (!uniqueA[std::size_t(v.a)] || !uniqueB[std::size_t(v.b)]) zone |= REPEAT;
      if (v.type == SNP && !(zone & REPEAT) && (existsIn(genomeA.seq, v.a, tableB) || existsIn(B, strand ? lastB - v.b : v.b, tableA))) zone |= REPEAT;
      if (distanceToEnd(genomeA, v.a) < S::endZone || distanceToEnd(genomeB, v.b) < S::endZone) zone |= CONTIG_END;
      if (v.type != SNP) {
        const int run = v.type == DEL ? runLength(genomeA.seq, v.a) : runLength(B, v.orientedB);
        if (run >= S::homopolymer && run >= v.length) zone |= HOMOPOLYMER;
      }
      if ((i > 0 && near(variants[i - 1], v)) || (i + 1 < variants.size() && near(v, variants[i + 1]))) zone |= CLUSTER;
      v.zone = u8(zone);
    }
  });
}

std::string zoneText(int zone) {
  std::string out;
  for (const auto& [flag, name] : {std::pair(REPEAT, "repeat"), std::pair(CONTIG_END, "contig_end"), std::pair(HOMOPOLYMER, "homopolymer"), std::pair(CLUSTER, "cluster")})
    if (zone & flag) out += (out.empty() ? "" : ",") + std::string(name);
  return out.empty() ? "clear" : out;
}

// Everything outside the blocks. With the blocks, this covers every base exactly once.
std::vector<Segment> findSegments(const Genome& genome, const Seq& aligned, const Seq& unique, const KmerTable& other, Run& run) {
  std::vector<Segment> out;
  for (std::size_t contig = 0; contig < genome.contigs.size(); contig++) {
    const Contig& c = genome.contigs[contig];
    const auto start = aligned.begin() + c.start, end = start + c.length;
    const auto taken = [](u8 mark) { return mark != 0; };
    for (auto from = std::find(start, end, u8(0)); from != end;) {
      const auto to = std::find_if(from, end, taken);
      Segment s;
      s.contig = int(contig); s.start = int(from - aligned.begin()); s.length = int(to - from);
      s.kind = s.length == c.length ? "whole_contig" : from == start || to == end ? "contig_edge" : "inside";
      out.push_back(std::move(s));
      from = std::find(to, end, u8(0));
    }
  }
  // Two genomes that are too different give one segment as long as the genome: we count in pieces, on all threads.
  struct Piece { std::size_t segment; int from, to, words, elsewhere, single; };
  std::vector<Piece> pieces;
  for (std::size_t i = 0; i < out.size(); i++)
    for (int p = 0; p < out[i].length; p += 1 << 16) pieces.push_back({i, out[i].start + p, out[i].start + std::min(out[i].length, p + (1 << 16)), 0, 0, 0});
  eachPart(run.pool, pieces.size(), 1, [&](std::size_t from, std::size_t to) {
    for (std::size_t i = from; i < to; i++) {
      run.check();
      Piece& piece = pieces[i];
      const Segment& s = out[piece.segment];
      int words = 0, elsewhere = 0, single = 0;          // a k-mer belongs to the piece where it starts
      forEachKmer(genome.seq.data(), piece.from, std::min(piece.to + S::k - 1, s.start + s.length), [&](int, int, u64 kmer) { words++; elsewhere += other.find(kmer) >= 0; });
      for (int p = piece.from; p < piece.to; p++) single += unique[std::size_t(p)];
      piece.words = words; piece.elsewhere = elsewhere; piece.single = single;
    }
  });
  for (std::size_t i = 0; i < pieces.size();) {
    Segment& s = out[pieces[i].segment];
    int words = 0, elsewhere = 0, single = 0;
    for (const std::size_t segment = pieces[i].segment; i < pieces.size() && pieces[i].segment == segment; i++) {
      words += pieces[i].words; elsewhere += pieces[i].elsewhere; single += pieces[i].single;
    }
    if (words) s.elsewhere = double(elsewhere) / words;
    s.repeated = 1 - double(single) / s.length;
    if (s.elsewhere && *s.elsewhere >= S::copyShare) s.kind = "extra_copy";
  }
  return out;
}

// Two segments face each other if they lie between the same two blocks, or between the same end of a block and a contig
// end in both genomes. If their sizes are similar, both genomes have DNA here, but it is too different to align: a
// "divergent" segment. An extra copy of other DNA is not "too different", so it keeps its name.
void pairSegments(std::vector<Segment>& ofA, std::vector<Segment>& ofB, const std::vector<Block>& blocks, const Genome& genomeA, const Genome& genomeB) {
  const auto startsAt = [](std::vector<Segment>& list, int p) -> Segment* {        // both lists are sorted by position
    const auto s = std::lower_bound(list.begin(), list.end(), p, [](const Segment& x, int value) { return x.start < value; });
    return s != list.end() && s->start == p ? &*s : nullptr;
  };
  const auto endsAt = [](std::vector<Segment>& list, int p) -> Segment* {
    const auto s = std::lower_bound(list.begin(), list.end(), p, [](const Segment& x, int value) { return x.start + x.length < value; });
    return s != list.end() && s->start + s->length == p ? &*s : nullptr;
  };
  const auto isFirst = [](const Genome& genome, const Segment& s) { return s.start == genome.contigs[std::size_t(s.contig)].start; };
  const auto isLast = [](const Genome& genome, const Segment& s) { const Contig& c = genome.contigs[std::size_t(s.contig)]; return s.start + s.length == c.start + c.length; };
  const auto pair = [](Segment& s, Segment& t) {
    if (s.kind == "extra_copy" || t.kind == "extra_copy") return;
    s.partner = t.length; t.partner = s.length;
    if (std::min(s.length, t.length) >= S::pairedSize * std::max(s.length, t.length)) s.kind = t.kind = "divergent";
  };
  const int sizeB = int(genomeB.seq.size());             // position p on oriented B is sizeB - p on the forward strand, for borders between bases
  for (std::size_t i = 0; i < blocks.size(); i++) {
    const Block& x = blocks[i];
    const int endA = x.a + x.lengthA, endB = x.b + x.lengthB;
    Segment* s = startsAt(ofA, endA);                    // the right side of the block
    Segment* t = x.strand ? endsAt(ofB, sizeB - endB) : startsAt(ofB, endB);
    if (s && t) {
      const Block* next = i + 1 < blocks.size() && blocks[i + 1].strand == x.strand ? &blocks[i + 1] : nullptr;
      const bool between = next && endA + s->length == next->a && endB + t->length == next->b;
      if (between || (isLast(genomeA, *s) && (x.strand ? isFirst(genomeB, *t) : isLast(genomeB, *t)))) pair(*s, *t);
    }
    s = endsAt(ofA, x.a);                                // the left side
    t = x.strand ? startsAt(ofB, sizeB - x.b) : endsAt(ofB, x.b);
    if (s && t && isFirst(genomeA, *s) && (x.strand ? isLast(genomeB, *t) : isFirst(genomeB, *t))) pair(*s, *t);
  }
}

namespace {

// Heaviest subset of blocks (sorted by A) whose position on B increases. Returns one mark for each block, and the total weight.
struct Chosen { std::vector<char> in; i64 weight = 0; };
Chosen heaviestIncreasing(const std::vector<int>& position, const std::vector<int>& weight) {
  const int n = int(position.size());
  std::vector<int> order(std::size_t(n), 0), rank(std::size_t(n), 0), tree(std::size_t(n) + 1, -1), previous(std::size_t(n), -1);
  std::vector<i64> sum(std::size_t(n), 0);
  for (int i = 0; i < n; i++) order[std::size_t(i)] = i;
  std::stable_sort(order.begin(), order.end(), [&](int i, int j) { return position[std::size_t(i)] < position[std::size_t(j)]; });
  for (int r = 0; r < n; r++) rank[std::size_t(order[std::size_t(r)])] = r + 1;
  int end = -1;
  const auto better = [&](int i, int j) { return i >= 0 && (j < 0 || sum[std::size_t(i)] > sum[std::size_t(j)]); };
  for (int i = 0; i < n; i++) {                          // tree: best chain end among smaller positions (Fenwick tree)
    int best = -1;
    for (int r = rank[std::size_t(i)]; r > 0; r -= r & -r) if (better(tree[std::size_t(r)], best)) best = tree[std::size_t(r)];
    previous[std::size_t(i)] = best;
    sum[std::size_t(i)] = weight[std::size_t(i)] + (best < 0 ? 0 : sum[std::size_t(best)]);
    for (int r = rank[std::size_t(i)]; r <= n; r += r & -r) if (better(i, tree[std::size_t(r)])) tree[std::size_t(r)] = i;
    if (better(i, end)) end = i;
  }
  Chosen out{std::vector<char>(std::size_t(n), 0), end < 0 ? 0 : sum[std::size_t(end)]};
  for (int i = end; i >= 0; i = previous[std::size_t(i)]) out.in[std::size_t(i)] = 1;
  return out;
}

using Group = std::vector<Block*>;                       // all blocks of one contig of A and one contig of B, sorted by A

// Finds sequence that changed its contig: a plasmid inside the chromosome, or a piece of the chromosome in a plasmid.
//
// Two neighbouring blocks on one contig can have their partners on two different contigs of the other genome. Often this
// only means that the other assembly is broken here. Then both partners reach the end of their contig. But if a partner
// contig goes on behind this place, with other blocks, the two genomes really join different DNA. So we look at every
// join of two blocks, along A and along B: first the joins where both partners go on, then those where one goes on.
// The smaller one of the two groups gets the mark. Blocks that are moved or inverted are left out: we know them already.
void markOtherContigs(std::vector<Block>& blocks, const std::map<std::pair<int, int>, Group>& groups) {
  const auto contigOf = [](const Block& x, int side) { return side ? x.contigB : x.contigA; };
  const auto weight = [](const Group& group) { return std::accumulate(group.begin(), group.end(), i64(0), [](i64 sum, const Block* x) { return sum + x->lengthA; }); };
  for (const bool both : {true, false}) {
    std::vector<Block*> along[2];                        // the blocks sorted by their place on A, and on forward B
    for (Block& block : blocks) if (!block.moved && !block.inverted) along[0].push_back(&block);
    along[1] = along[0];
    std::stable_sort(along[1].begin(), along[1].end(), [](const Block* x, const Block* y) { return x->forwardB < y->forwardB; });
    std::vector<std::size_t> place[2];                   // [index of the block] = its place in this order
    for (const int side : {0, 1}) {
      place[side].resize(blocks.size());
      for (std::size_t i = 0; i < along[side].size(); i++) place[side][std::size_t(along[side][i] - blocks.data())] = i;
    }
    // The block after x (step 1) or before x (step -1) on its contig in this genome.
    const auto neighbour = [&](const Block& x, int side, int step) -> const Block* {
      const std::size_t i = place[side][std::size_t(&x - blocks.data())];
      if (step > 0 ? i + 1 == along[side].size() : i == 0) return nullptr;
      const Block* other = along[side][step > 0 ? i + 1 : i - 1];
      return contigOf(*other, side) == contigOf(x, side) && !other->moved ? other : nullptr;
    };
    for (const int side : {0, 1})
      for (const Block* x : along[side]) {
        const Block* y = neighbour(*x, side, 1);
        const int other = 1 - side;
        if (x->moved || !y || contigOf(*x, other) == contigOf(*y, other)) continue;
        const bool xGoesOn = neighbour(*x, other, x->strand ? -1 : 1), yGoesOn = neighbour(*y, other, y->strand ? 1 : -1);
        if (both ? !xGoesOn || !yGoesOn : !xGoesOn && !yGoesOn) continue;
        const Group &first = groups.at({x->contigA, x->contigB}), &second = groups.at({y->contigA, y->contigB});
        for (Block* z : weight(first) < weight(second) ? first : second) z->moved = z->otherContig = true;
      }
  }
}

}  // namespace

// Order and direction of the blocks. For each pair of contigs: the main direction, the start-point
// offset (circular genomes), and which blocks are inverted or moved.
std::vector<Note> classifyBlocks(const Genome& genomeA, const Genome& genomeB, Alignment& alignment) {
  const int lastB = int(genomeB.seq.size()) - 1;
  std::map<std::pair<int, int>, Group> groups;           // one for each pair of contigs
  for (Block& block : alignment.blocks) {
    block.forwardB = block.strand ? lastB - block.b - block.lengthB + 1 : block.b;
    block.contigA = genomeA.contigAt(block.a); block.contigB = genomeB.contigAt(block.forwardB);
    groups[{block.contigA, block.contigB}].push_back(&block);
  }
  std::vector<Note> notes;
  for (const auto& [contigs, list] : groups) {
    const Contig &contigA = genomeA.contigs[std::size_t(list[0]->contigA)], &contigB = genomeB.contigs[std::size_t(list[0]->contigB)];
    i64 weight[2] = {0, 0};
    for (const Block* x : list) weight[x->strand] += x->lengthA;
    const int mainStrand = weight[1] > weight[0] ? 1 : 0;
    std::vector<int> along, lengths;                     // position on B, counted along the main direction
    std::vector<std::size_t> longest;
    for (std::size_t i = 0; i < list.size(); i++) {
      const Block& x = *list[i];
      along.push_back(mainStrand ? contigB.start + contigB.length - x.forwardB - x.lengthB : x.forwardB - contigB.start);
      lengths.push_back(x.lengthA);
      if (x.strand == mainStrand) longest.push_back(i);
    }
    // Try the start point suggested by each of the 20 longest blocks; keep the one that puts most bases in order.
    std::stable_sort(longest.begin(), longest.end(), [&](std::size_t i, std::size_t j) { return lengths[i] > lengths[j]; });
    if (longest.size() > 20) longest.resize(20);
    std::vector<int> offsets = {0};
    for (const std::size_t i : longest) {
      offsets.push_back(((along[i] - (list[i]->a - contigA.start)) % contigB.length + contigB.length) % contigB.length);
      offsets.push_back(along[i]);
    }
    // Does this order go over a start point? The two blocks at this place are neighbours on a circle, or in a contig that
    // lies across the start point of the other one. The result is the distance between them on the longer contig.
    const auto distanceAtStart = [&](const std::vector<char>& in) {
      std::size_t first = list.size(), last = first, before = first, after = first;
      for (std::size_t i = 0; i < list.size(); i++) {
        if (!in[i]) continue;
        if (first == list.size()) first = i;
        else if (along[i] < along[last]) { before = last; after = i; }
        last = i;
      }
      if (after == list.size()) return 0;                // no
      const bool useA = contigA.length >= contigB.length;
      const int size = useA ? contigA.length : contigB.length;
      const auto distance = [&](std::size_t x, std::size_t y) {                  // from the end of x forward to y
        return ((useA ? list[y]->a - list[x]->a - list[x]->lengthA : along[y] - along[x] - list[x]->lengthB) % size + size) % size;
      };
      return std::min(distance(before, after), distance(last, first));
    };
    // Another start point must explain more bases than it leaves out. If not, a moved piece is the simpler explanation.
    Chosen best;
    int bestOffset = 0;
    i64 withoutOffset = 0;
    std::vector<int> position(list.size());
    for (const int offset : offsets) {
      for (std::size_t i = 0; i < list.size(); i++) position[i] = (along[i] - offset + contigB.length) % contigB.length;
      Chosen chosen = heaviestIncreasing(position, lengths);
      if (offset == 0) withoutOffset = chosen.weight;
      if (chosen.weight > best.weight && (offset == 0 || chosen.weight - withoutOffset > distanceAtStart(chosen.in))) { best = std::move(chosen); bestOffset = offset; }
    }
    const Block* first = nullptr;
    for (std::size_t i = 0; i < list.size(); i++) {
      list[i]->inverted = list[i]->strand != mainStrand; list[i]->moved = !best.in[i];
      if (best.in[i] && list[i]->strand == mainStrand && !first) first = list[i];
    }
    if (!(double(weight[mainStrand]) > 0.5 * std::min(contigA.length, contigB.length))) continue;
    if (mainStrand) notes.push_back({"reverse_strand", contigA.name, contigB.name, std::nullopt});
    if (first && bestOffset != 0) {                      // the first base of A that has a partner, and this partner
      const int partner = mainStrand ? first->forwardB + first->lengthB - 1 : first->forwardB;
      notes.push_back({"start_point", contigA.name, contigB.name, partner - contigB.start + 1, first->a - contigA.start + 1});
    }
  }
  markOtherContigs(alignment.blocks, groups);
  return notes;
}

}  // namespace gz
