// variants.cpp - turns the alignment into a list of SNPs and indels, segments and counts.
#include <algorithm>
#include <cstdlib>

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
  const auto near = [](const Variant& v, const Variant& other) {
    return other.block == v.block && std::abs(other.a - v.a) - (other.type == DEL ? other.length : 0) - (v.type == DEL ? v.length : 0) < S::k;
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
      if ((i > 0 && near(v, variants[i - 1])) || (i + 1 < variants.size() && near(v, variants[i + 1]))) zone |= CLUSTER;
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
  }
  return out;
}

// Two segments that lie between the same two blocks face each other. If their sizes are similar, both
// genomes have DNA here, but it is too different to align: a "divergent" segment.
void pairSegments(std::vector<Segment>& ofA, std::vector<Segment>& ofB, const std::vector<Block>& blocks, int lastB) {
  const auto startsAt = [](std::vector<Segment>& list, int p) -> Segment* {        // both lists are sorted by position
    const auto s = std::lower_bound(list.begin(), list.end(), p, [](const Segment& x, int value) { return x.start < value; });
    return s != list.end() && s->start == p ? &*s : nullptr;
  };
  const auto endsAt = [](std::vector<Segment>& list, int p) -> Segment* {
    const auto s = std::lower_bound(list.begin(), list.end(), p, [](const Segment& x, int value) { return x.start + x.length < value; });
    return s != list.end() && s->start + s->length == p ? &*s : nullptr;
  };
  for (std::size_t i = 0; i + 1 < blocks.size(); i++) {
    const Block &x = blocks[i], &y = blocks[i + 1];
    if (x.strand != y.strand) continue;
    const int endB = x.b + x.lengthB;
    Segment* const s = startsAt(ofA, x.a + x.lengthA);
    Segment* const t = x.strand ? endsAt(ofB, lastB - endB + 1) : startsAt(ofB, endB);
    if (!s || !t || s->start + s->length != y.a || endB + t->length != y.b) continue;
    s->partner = t->length; t->partner = s->length;
    if (std::min(s->length, t->length) >= S::pairedSize * std::max(s->length, t->length)) s->kind = t->kind = "divergent";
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

}  // namespace

// Order and direction of the blocks. For each pair of contigs: the main direction, the start-point
// offset (circular genomes), and which blocks are inverted or moved.
std::vector<Note> classifyBlocks(const Genome& genomeA, const Genome& genomeB, Alignment& alignment) {
  const int lastB = int(genomeB.seq.size()) - 1;
  std::vector<std::vector<Block*>> groups;               // one list for each pair of contigs, in the order of the first block
  std::map<std::pair<int, int>, std::size_t> groupOf;
  for (Block& block : alignment.blocks) {
    block.forwardB = block.strand ? lastB - block.b - block.lengthB + 1 : block.b;
    block.contigA = genomeA.contigAt(block.a); block.contigB = genomeB.contigAt(block.forwardB);
    const auto [place, isNew] = groupOf.try_emplace({block.contigA, block.contigB}, groups.size());
    if (isNew) groups.emplace_back();
    groups[place->second].push_back(&block);
  }
  std::vector<Note> notes;
  for (const std::vector<Block*>& list : groups) {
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
    Chosen best;
    int bestOffset = 0;
    std::vector<int> position(list.size());
    for (const int offset : offsets) {
      for (std::size_t i = 0; i < list.size(); i++) position[i] = (along[i] - offset + contigB.length) % contigB.length;
      Chosen chosen = heaviestIncreasing(position, lengths);
      if (chosen.weight > best.weight) { best = std::move(chosen); bestOffset = offset; }
    }
    const Block* first = nullptr;
    for (std::size_t i = 0; i < list.size(); i++) {
      list[i]->inverted = list[i]->strand != mainStrand; list[i]->moved = !best.in[i];
      if (best.in[i] && !first) first = list[i];
    }
    if (!(double(weight[mainStrand]) > 0.5 * std::min(contigA.length, contigB.length))) continue;
    if (mainStrand) notes.push_back({"reverse_strand", contigA.name, contigB.name, std::nullopt});
    if (first && bestOffset != 0) {
      const int before = first->a - contigA.start;
      const int base = mainStrand ? first->forwardB + first->lengthB - 1 + before : first->forwardB - before;
      notes.push_back({"start_point", contigA.name, contigB.name, base - contigB.start + 1});
    }
  }
  return notes;
}

}  // namespace gz
