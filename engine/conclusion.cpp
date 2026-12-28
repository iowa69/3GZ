// conclusion.cpp - see conclusion.hpp and docs/REASONING.md.
//
// 1. numbers as text   2. the facts of each pair   3. the class of each pair, and the headline
// 4. the chain         5. the possible reasons     6. what we cannot be sure about
#include "conclusion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <future>
#include <set>
#include <unordered_map>

namespace gz {
namespace {

using std::string;
using Texts = std::vector<string>;

// ---------------------------------------------------------------- 1. numbers as text (the same rounding as in the rest of 3GZ)

const char* choose(i64 n, const char* one, const char* more) { return n == 1 ? one : more; }
string none(i64 n, const string& one) { return n ? many(n, one) : "no " + one + "s"; }

string percent(double part, int digits = 1) {            // shareText() inside a sentence: "more than 99.9%", not ">99.9%"
  const string text = shareText(part, digits);
  return text[0] == '>' ? "more than " + text.substr(1) : text[0] == '<' ? "less than " + text.substr(1) : text;
}

string cite(std::string_view name) {                     // "Jain et al. 2018"
  for (const Source& s : SOURCES) if (name == s.name) { const string text = s.citation; return text.substr(0, text.find(',')); }
  return "";
}

string joined(const Texts& list, const string& last = " and ") {
  string out;
  for (std::size_t i = 0; i < list.size(); i++) out += (i == 0 ? "" : i + 1 == list.size() || last == "; " ? last : ", ") + list[i];
  return out;
}
string capital(string text) { if (!text.empty() && text[0] >= 'a' && text[0] <= 'z') text[0] = char(text[0] - 'a' + 'A'); return text; }

// A number, or "3 of 17": the parts of a sentence that can be different for two pairs of genomes. Returns the end of the part that begins
// at i, or i. "21-mers" and "95-96%" are words, not numbers.
std::size_t partEnd(const string& t, std::size_t i) {
  const auto digit = [&](std::size_t k) { return k < t.size() && t[k] >= '0' && t[k] <= '9'; };
  const auto letter = [&](std::size_t k) { return k < t.size() && ((t[k] >= 'a' && t[k] <= 'z') || (t[k] >= 'A' && t[k] <= 'Z')); };
  if (i && (digit(i - 1) || letter(i - 1) || t[i - 1] == '-' || t[i - 1] == '.' || t[i - 1] == ',')) return i;
  std::size_t end = i;
  while (digit(end) || (end > i && (t[end] == ',' || t[end] == '.') && digit(end + 1))) end++;
  if (end == i) return i;
  if (end < t.size() && t[end] == '%') end++;
  if (letter(end) || (end < t.size() && t[end] == '-')) return i;
  for (const string of : {" of ", " of the ", " of these "})
    if (t.compare(end, of.size(), of) == 0) { const std::size_t next = partEnd(t, end + of.size()); if (digit(end + of.size()) && next > end + of.size()) return next; }
  return end;
}

struct Said { string text; Texts names; string see = ""; bool differ = false; };     // one statement about some pairs. differ = it has another number for each pair

double valueOf(const string& part) {                     // "46,624 of 47,972" = 46624
  double value = 0, unit = 1;
  bool point = false;
  for (const char x : part) {
    if (x >= '0' && x <= '9') { if (point) { unit /= 10; value += (x - '0') * unit; } else value = 10 * value + (x - '0'); }
    else if (x == '.') point = true; else if (x != ',') break;
  }
  return value;
}

// The same statement about several pairs becomes one. If only the numbers are different, it gets the numbers of all pairs, in the order of their
// names: "A and C, B and C: 3 and 5 SNPs are in repeats." near = only if the numbers are similar: at most two times as large.
std::vector<Said> together(const std::vector<Said>& list, bool near = false) {
  struct Shape { string words; Texts parts; };
  const auto shapeOf = [](const string& text) {
    Shape out;
    for (std::size_t i = 0; i < text.size();) {
      const std::size_t end = partEnd(text, i);
      if (end > i) { out.parts.push_back(text.substr(i, end - i)); out.words += '\1'; i = end; } else out.words += text[i++];
    }
    return out;
  };
  const auto similar = [](const string& x, const string& y) { const double a = valueOf(x), b = valueOf(y); return std::max(a, b) <= 2 * std::min(a, b); };
  struct Group { Said said; Shape shape; std::vector<Texts> parts; };
  std::vector<Group> groups;
  for (const Said& x : list) {
    Shape shape = shapeOf(x.text);
    const auto same = std::find_if(groups.begin(), groups.end(), [&](const Group& g) {
      return g.shape.words == shape.words && g.said.see == x.see && (!near || std::equal(shape.parts.begin(), shape.parts.end(), g.shape.parts.begin(), similar)) && std::none_of(x.names.begin(), x.names.end(), [&](const string& name) { return std::find(g.said.names.begin(), g.said.names.end(), name) != g.said.names.end(); });
    });
    if (same == groups.end()) { groups.push_back({x, shape, {x.names.size(), shape.parts}}); continue; }
    same->said.names.insert(same->said.names.end(), x.names.begin(), x.names.end());
    same->parts.insert(same->parts.end(), x.names.size(), shape.parts);
  }
  std::vector<Said> out;
  for (Group& g : groups) {
    std::vector<std::pair<string, Texts>> sorted;        // A and B, then A and C, then B and C
    for (std::size_t i = 0; i < g.parts.size(); i++) sorted.push_back({g.said.names[i], g.parts[i]});
    std::sort(sorted.begin(), sorted.end());
    for (std::size_t i = 0; i < sorted.size(); i++) { g.said.names[i] = sorted[i].first; g.parts[i] = sorted[i].second; }
    std::size_t at = 0;
    string text;
    for (const char letter : g.shape.words) {
      if (letter != '\1') { text += letter; continue; }
      Texts parts;
      for (const Texts& one : g.parts) parts.push_back(one[at]);
      at++;
      const bool equal = std::all_of(parts.begin(), parts.end(), [&](const string& x) { return x == parts[0]; });
      text += equal ? parts[0] : joined(parts);
      g.said.differ = g.said.differ || !equal;
    }
    g.said.text = text;
    out.push_back(std::move(g.said));
  }
  return out;
}

const string SPECIES_ZONE = number(L::speciesAni) + "-" + number(R::speciesHigh) + "%";
const string STRAIN = number(L::strainAni) + "%";

// ---------------------------------------------------------------- 2. the facts of each pair

// The order is from most similar to least similar. The last four do not fit in this order.
enum Kind { IDENTICAL, SAME, ALMOST, ALMOST_PART, VERY, LIMIT, TWO, DISTANT, PARTLY, INSIDE, COPIES, FAR };
struct KindText { const char *code, *verdict; };
constexpr KindText KINDS[] = {
  {"identical", "Identical"}, {"same_sequence", "Identical, but written differently"}, {"almost_identical", "Almost identical"},
  {"almost_identical_part", "Almost identical where they align"}, {"very_similar", "Very similar"}, {"species_limit", "Similar, at the species limit"},
  {"two_species", "Related, but probably two species"}, {"distant", "Distantly related"}, {"partly_similar", "Similar, but only in part"},
  {"inside", "One genome is inside the other"}, {"copies", "Shared sequence, but in several copies"}, {"too_different", "Too different to compare base by base"}};

struct Tally { int count = 0; i64 bases = 0; void add(int length) { count++; bases += length; } };

struct Piece {                                           // DNA of S::largeEvent bases or more that only one genome has at this place
  int side, start, length;
  bool whole = false, edge = false, indel = false;
  std::optional<double> other = {}, own = {};            // the part of its 21-mers that the other genome has, and that its own genome has two times or more
  double unknown = 0;
  int genes = 0, family = -1;                            // family = the first piece of the same genome with the same sequence
  bool copy() const { return other && *other >= S::copyShare; }
  bool mobileSize() const { return !whole && length >= R::mobileShort && length <= R::mobileLong && unknown < 0.5; }
  bool again() const { return own && *own >= S::copyShare; }
};

struct View {
  const PairResult& p;
  const PairDetail& d;
  const Genome &a, &b;
  Kind kind = FAR;
  bool nearSpecies = false, nearStrain = false;          // the ANI is close to a limit
  double low = 0, high = 0;                              // the smaller and the larger aligned part
  char less = 'A', more = 'B';                           // the genome with the smaller aligned part, and the one with the larger part
  i64 small = 0;                                         // indels below S::largeEvent bases
  int hard = 0, runs = 0;                                // SNPs and small indels in difficult places, small indels in runs of equal bases
  int inRepeats = 0, atEnds = 0;                         // the same for repeats, and for the ends of contigs. One difference can be in two kinds of places
  int changes = 0, inGenes = 0;                          // SNPs and indels of all sizes, and those in predicted genes
  int rearranged = 0;                                    // blocks that are inverted, or in another place, or both
  double inRuns = 0;                                     // the part of the first genome that lies in such runs
  std::vector<Piece> pieces;
  Tally only[2], whole[2], turned, edge;
  Tally shorter[2];                                      // pieces below S::largeEvent bases that are not in a block, for example at the end of a contig
  Tally facing, facingLarge;                             // places where both genomes have DNA that does not align: all, and those of R::largePiece bases or more
  Spread spread;
  i64 coding = 0, silent = 0;                            // SNPs in predicted genes, and those that keep the amino acid
  double silentByChance = 0;
  View(const PairResult& pair, const PairDetail& detail, const Genome& first, const Genome& second) : p(pair), d(detail), a(first), b(second) {}
  bool mutual() const { return std::min(p.words.containA, p.words.containB) >= S::sharedCopies; }    // most of each genome is in the other one
  bool equal() const { return kind == IDENTICAL || kind == SAME; }
  bool open() const { return !equal() && p.alignable() && p.ani; }   // there can be differences, and we can count them
  i64 events() const { return i64(only[0].count) + only[1].count + facing.count + turned.count; }
  i64 differences() const { return i64(p.total.mismatches) + small; }
  // Both genomes have reads, and the reads agree with their own assembly at nearly all differences.
  bool confirmed() const {
    int sides = 0;
    for (const auto& [label, j] : p.reads) sides += j.supported && !j.contradicted && 10 * i64(j.supported) >= 9 * (i64(j.supported) + j.mixed + j.unclear);
    return sides == 2;
  }
  // Every base has an equal partner, in the same order. Only the contigs end at other places.
  bool sameBases() const {
    return p.alignable() && !p.total.mismatches && !p.total.unknownPairs && !alone(0) && !alone(1)
      && std::none_of(d.blocks.begin(), d.blocks.end(), [](const Block& x) { return x.inverted || x.moved; });
  }
  bool cut() const { return kind == SAME && !p.sameCircle; }
  i64 alone(int side) const { const Ledger& l = side ? p.ledgerB : p.ledgerA; return i64(l.indel) + l.unaligned; }       // bases without a partner
  const Gaps& gaps(int side) const { return side ? p.gapsB : p.gapsA; }                                                  // those at assembly gaps
  int gapPieces() const { return p.gapsA.count + p.gapsB.count; }
  bool lacks() const { return alone(0) > gaps(0).bases || alone(1) > gaps(1).bases; }                                    // some bases really have no partner
  int broken() const { return p.stopCodons + p.byEffect[FRAMESHIFT] + p.byEffect[GENE_CUT]; }                            // changes that can break a gene
  bool drafts() const { return a.contigs.size() > 1 || b.contigs.size() > 1; }
  char letter(int side) const { return side ? p.second : p.first; }
  string names() const { return string(1, p.first) + " and " + p.second; }
};
using Views = std::vector<View>;

string genome(char label) { return string("genome ") + label; }

// How often do the 21-mers of some pieces occur in a whole genome? 0, 1, or 2 = two times or more.
class WordCount {
 public:
  static constexpr u64 MIX = 0x9E3779B97F4A7C15;
  explicit WordCount(std::size_t words) {
    while (std::size_t(1) << bits < 2 * words) bits++;
    key.assign(std::size_t(1) << bits, ~u64(0)); times.assign(key.size(), 0); filter.assign(key.size() / 8, 0);
  }
  void add(u64 kmer) { const u64 mix = kmer * MIX; filter[mix >> (70 - bits - 3)] |= u64(1) << (mix >> (64 - bits - 3) & 63); key[slot(kmer)] = kmer; }
  void count(const Genome& genome) {                     // like forEachKmer, but without a branch for the strand: this walk is long
    constexpr u64 MASK = (u64(1) << 2 * S::k) - 1;
    u64 forward = 0, back = 0;
    int run = 0;
    for (const u8 x : genome.seq) {
      run = x > 3 ? 0 : run + 1;
      forward = (forward << 2 | (x & 3)) & MASK;
      back = back >> 2 | u64(3 - (x & 3)) << (2 * S::k - 2);
      const u64 kmer = std::min(forward, back), mix = kmer * MIX;
      if (!(filter[mix >> (70 - bits - 3)] >> (mix >> (64 - bits - 3) & 63) & 1) || run < S::k) continue;     // a small table first: most words are in no piece
      const std::size_t s = slot(kmer);
      if (key[s] == kmer && times[s] < 2) times[s]++;
    }
  }
  int seen(u64 kmer) const { return times[slot(kmer)]; }
 private:
  std::size_t slot(u64 kmer) const {
    std::size_t s = std::size_t(kmer * MIX >> (64 - bits));
    while (key[s] != ~u64(0) && key[s] != kmer) s = (s + 1) & (key.size() - 1);
    return s;
  }
  int bits = 10;
  std::vector<u64> key, filter;
  std::vector<u8> times;
};

// The words of a piece. A long piece has more than enough words, so one eighth of them is used: always the same ones, by their hash.
template <class F>
void wordsOf(const Genome& genome, const Piece& piece, F&& visit) {
  const bool all = piece.length <= R::mobileLong;
  forEachKmer(genome.seq.data(), piece.start, piece.start + piece.length, [&](int, int, u64 kmer) { if (all || !(kmer * WordCount::MIX >> 40 & 7)) visit(kmer); });
}

void findPieces(View& v) {
  for (const Variant& x : v.d.variants) {
    if (x.type == SNP || x.zone & GAP) continue;         // an assembly gap is not a difference
    if (x.length < S::largeEvent) { v.small++; continue; }
    Piece piece{x.type == INS ? 1 : 0, x.type == INS ? x.b : x.a, x.length};
    piece.indel = true;
    v.pieces.push_back(piece);
  }
  for (const int side : {0, 1})
    for (const Segment& s : v.d.segments[side]) {
      if (s.kind == "assembly_gap") continue;
      if (s.length < S::largeEvent) { v.shorter[side].add(s.length); continue; }
      if (s.kind == "divergent" && s.partner) {          // both genomes have DNA here, but it does not align
        if (side) continue;                              // the same place, seen from the first genome
        v.facing.add(s.length);
        if (std::max(s.length, *s.partner) >= R::largePiece) v.facingLarge.add(s.length);
        continue;
      }
      Piece piece{side, s.start, s.length};
      piece.whole = s.kind == "whole_contig"; piece.edge = s.kind == "contig_edge"; piece.other = s.elsewhere;
      v.pieces.push_back(piece);
    }
  for (const Block& x : v.d.blocks) if (x.lengthA >= S::largeEvent && (x.inverted || x.moved)) v.turned.add(x.lengthA);
  for (Piece& piece : v.pieces) {
    v.only[piece.side].add(piece.length);
    if (piece.whole) v.whole[piece.side].add(piece.length);
    if (piece.edge) v.edge.add(piece.length);
    const Seq& seq = (piece.side ? v.b : v.a).seq;
    piece.unknown = double(std::count_if(seq.begin() + piece.start, seq.begin() + piece.start + piece.length, [](u8 x) { return x > 3; })) / piece.length;
  }
}

double shareInRuns(const Genome& genome) {               // the part of a genome in runs of S::homopolymer or more equal bases
  constexpr u32 FULL = (1u << (S::homopolymer - 1)) - 1;
  i64 inside = 0;
  u32 equal = 0;                                         // one bit for each of the last bases: is it the same as the base before?
  u8 last = WALL;
  for (const u8 x : genome.seq) {
    const u32 before = equal;
    equal = (equal << 1 | u32((x == last) & (x < 4))) & FULL;
    last = x;
    if (equal == FULL) inside += before == FULL ? 1 : S::homopolymer;
  }
  return genome.known ? double(inside) / genome.known : 0;
}

// What needs a walk over a whole genome: the part of it in runs of equal bases, and copies of the pieces, elsewhere in the other
// genome and again in the own genome. Each genome has its own thread. No two threads write the same number, so the result does not depend on their order.
void walkGenomes(Views& views, const std::vector<Genome>& genomes) {
  std::vector<std::future<void>> walks;
  for (std::size_t g = 0; g < genomes.size(); g++) walks.push_back(std::async([&views, &genomes, g] {
    struct Task { View* v; Piece* piece; bool own; };
    std::vector<Task> tasks;
    std::size_t words = 0;
    double inRuns = -1;
    for (View& v : views) if (v.runs && &v.a == &genomes[g]) { if (inRuns < 0) inRuns = shareInRuns(v.a); v.inRuns = inRuns; }
    for (View& v : views) for (Piece& piece : v.pieces) {
      if (!v.open()) continue;
      const bool own = v.letter(piece.side) == genomes[g].label, other = v.letter(!piece.side) == genomes[g].label;
      if ((own && piece.mobileSize()) || (other && piece.indel)) { tasks.push_back({&v, &piece, own}); words += std::size_t(piece.length <= R::mobileLong ? piece.length : piece.length / 7); }
    }
    if (tasks.empty()) return;
    WordCount table(words);
    const auto home = [](const Task& t) -> const Genome& { return t.piece->side ? t.v->b : t.v->a; };
    for (const Task& t : tasks) wordsOf(home(t), *t.piece, [&](u64 kmer) { table.add(kmer); });
    table.count(genomes[g]);
    for (const Task& t : tasks) {
      int all = 0, found = 0;
      wordsOf(home(t), *t.piece, [&](u64 kmer) { all++; found += table.seen(kmer) >= (t.own ? 2 : 1); });
      if (all) (t.own ? t.piece->own : t.piece->other) = double(found) / all;
    }
  }));
  for (std::future<void>& walk : walks) walk.get();
  // The same sequence as an extra piece at several places of one genome: a "family". That is what a mobile element does.
  for (View& v : views) for (const int side : {0, 1}) {
    std::unordered_map<u64, int> first;                  // 21-mer -> the first piece that has it
    for (int i = 0; i < int(v.pieces.size()); i++) {
      Piece& piece = v.pieces[std::size_t(i)];
      if (piece.side != side || !piece.mobileSize() || !piece.again()) continue;
      std::map<int, int> shared;
      int all = 0;
      wordsOf(side ? v.b : v.a, piece, [&](u64 kmer) { all++; const auto [place, isNew] = first.try_emplace(kmer, i); if (!isNew && place->second != i) shared[place->second]++; });
      piece.family = i;
      for (const auto& [earlier, n] : shared) if (n >= S::copyShare * all) { piece.family = earlier; break; }
    }
  }
}

void countGenes(View& v, const Comparison& c) {          // genes with at least half of their bases inside a large piece
  for (Piece& piece : v.pieces) {
    if (piece.length < R::largePiece || c.orfs.empty()) continue;
    for (const Orf& orf : c.orfs[std::size_t(v.letter(piece.side) - 'A')].list) {
      const int inside = std::min(orf.end, piece.start + piece.length) - std::max(orf.start, piece.start);
      piece.genes += inside > 0 && 2 * inside >= orf.end - orf.start;
    }
  }
}

}  // namespace

// By chance alone, a window of n bases has SNPs like n throws of a coin (binomial).
Spread spreadOf(const Windows& w) {
  Spread out;
  std::map<int, int> sizes;                              // aligned bases -> number of windows
  i64 bases = 0;
  for (std::size_t i = 0; i < w.aligned.size(); i++) {
    if (w.aligned[i] < R::halfWindow) continue;
    out.windows++; out.empty += w.snps[i] == 0; out.snps += w.snps[i]; bases += w.aligned[i]; sizes[w.aligned[i]]++;
  }
  out.testable = out.snps >= R::fewest && out.windows >= R::fewest;
  if (!out.snps || out.windows < 2) return out;
  const double rate = double(out.snps) / double(bases);
  if (rate >= 1) return out;
  struct Size { int bases, windows; double term, rest; };
  std::vector<Size> list;
  for (const auto& [size, windows] : sizes) {
    const double none = power(1 - rate, size);
    out.expectedEmpty += windows * none;
    list.push_back({size, windows, none, 1});
  }
  for (int k = 0; k <= w.size; k++) {                    // rest = probability of k or more SNPs in a window of this size
    double expected = 0;
    for (const Size& s : list) expected += s.windows * std::max(0.0, s.rest);
    out.limit = k;
    if (expected < R::byChance) break;
    for (Size& s : list) { s.rest -= s.term; s.term *= double(s.bases - k) / (k + 1) * rate / (1 - rate); }
  }
  for (std::size_t i = 0; i < w.aligned.size(); i++)
    if (w.aligned[i] >= R::halfWindow && w.snps[i] >= out.limit) { out.dense++; out.inDense += w.snps[i]; }
  return out;
}

namespace {

// Which part of the SNPs in genes would keep the amino acid by chance? We try all 9 changes of each codon of the first genome,
// and give transitions and transversions the same weight as in the real SNPs, because transitions keep the amino acid more often.
void silentSnps(View& v, const Comparison& c) {
  static constexpr const char* CODE = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";     // genetic code 11, AAA AAC AAG AAT ACA ... TTT
  i64 transitions = 0;
  for (const Variant& x : v.d.variants) {
    if (x.type != SNP || (x.effect != SYNONYMOUS && x.effect != MISSENSE && x.effect != STOP_GAINED && x.effect != STOP_LOST)) continue;
    v.coding++; v.silent += x.effect == SYNONYMOUS; transitions += (x.ref ^ x.alt) == 2;
  }
  if (v.coding < R::fewest || c.orfs.empty()) return;
  std::array<i64, 64> codons{};
  const u8* const seq = v.a.seq.data();
  for (const Orf& o : c.orfs[std::size_t(v.p.first - 'A')].list)
    for (int p = o.start + (o.strand ? 0 : 3); p < o.end - (o.strand ? 3 : 0); p += 3) {     // without the start codon
      const u8 x = seq[p], y = seq[p + 1], z = seq[p + 2];
      if (x < 4 && y < 4 && z < 4) codons[std::size_t(o.strand ? (3 - z) << 4 | (3 - y) << 2 | (3 - x) : x << 4 | y << 2 | z)]++;
    }
  i64 all[2] = {0, 0}, silent[2] = {0, 0};               // [1] = transitions: A-G is 0-2, C-T is 1-3
  for (std::size_t w = 0; w < 64; w++)
    for (const int shift : {0, 2, 4})
      for (std::size_t change = 1; change < 4; change++) { all[change == 2] += codons[w]; silent[change == 2] += CODE[w ^ change << shift] == CODE[w] ? codons[w] : 0; }
  if (all[0] && all[1])
    v.silentByChance = (double(transitions) * double(silent[1]) / double(all[1]) + double(v.coding - transitions) * double(silent[0]) / double(all[0])) / double(v.coding);
}
bool moreSilent(const View& v) {                         // more than chance
  if (v.coding < R::fewest || v.silentByChance <= 0) return false;
  const double n = double(v.coding), e = v.silentByChance;
  return double(v.silent) / n - e > R::sigmas * std::sqrt(e * (1 - e) / n);
}

// ---------------------------------------------------------------- 3. the class of a pair, and the headline

void classify(View& v) {
  const PairResult& p = v.p;
  const bool firstLess = p.afA <= p.afB;
  v.low = std::min(p.afA, p.afB); v.high = std::max(p.afA, p.afB);
  v.less = firstLess ? p.first : p.second; v.more = firstLess ? p.second : p.first;
  const double ani = p.ani.value_or(0);
  v.kind = [&] {
    if (p.sameLetters) return IDENTICAL;
    if (p.sameCircle || v.sameBases()) return SAME;
    if (p.copies) return COPIES;
    if (!p.alignable() || !p.ani) return FAR;
    if (v.low < L::speciesAf && ani >= L::speciesAni) {  // the same words, but less aligns: the extra part is another copy
      if (v.mutual()) return COPIES;
      if (v.high >= R::nearlyAll) return INSIDE;
    }
    if (ani < L::lettersAni) return DISTANT;
    if (v.low < L::speciesAf) return PARTLY;
    if (ani >= L::strainAni) return v.low >= R::strainPart ? ALMOST : ALMOST_PART;
    return ani >= R::speciesHigh ? VERY : ani >= L::speciesAni ? LIMIT : TWO;
  }();
  v.nearStrain = v.kind == VERY && ani >= R::nearStrain;
  v.nearSpecies = (v.kind == VERY && ani < R::speciesHigh + R::aniMargin) || (v.kind == TWO && ani >= L::speciesAni - R::aniMargin);
}

bool close(const View& v) { return v.kind == IDENTICAL || v.kind == SAME || v.kind == ALMOST; }
bool oneSpecies(const View& v) { return v.kind <= VERY; }
bool otherSpecies(const View& v) { return v.kind == TWO || v.kind == DISTANT; }

// The sentence for one pair. plain = without the words "strain" and "species", for three genomes that have no clear groups.
string pairSentence(const View& v, bool plain = false) {
  const string who = "Genomes " + v.names();
  switch (v.kind) {
    case IDENTICAL: return who + " are identical.";
    case SAME: return who + " have the same sequence, but the files are written differently.";
    case ALMOST: return who + " are almost identical.";
    case ALMOST_PART: return who + " are almost identical where they align, but a part of the sequence has no partner.";
    case VERY: return who + (plain ? " are very similar." : v.nearStrain ? " are very closely related, just below the proposed limit for one strain."
      : v.nearSpecies ? " are probably different strains of the same species, but close to the species limit." : " are different strains of the same species.");
    case LIMIT: return who + " are similar, and exactly at the limit between one and two species.";
    case TWO: return who + (plain ? " are related, but below the usual species limit." : v.nearSpecies ? " are related, and probably two different species, but close to the species limit." : " are related, but probably two different species.");
    case DISTANT: return who + (plain ? " are only distantly related." : " are only distantly related, and probably two different species.");
    case PARTLY: return who + " are similar only in a part of their sequence.";
    case INSIDE: return "Genome " + string(1, v.more) + " matches a part of genome " + v.less + ", which has much more sequence.";
    case COPIES: return (v.mutual() ? who + " share most of their sequence" : "Most of the sequence of genome " + string(1, v.p.words.containA >= v.p.words.containB ? v.p.first : v.p.second) + " is also in genome "
      + (v.p.words.containA >= v.p.words.containB ? v.p.second : v.p.first)) + ", but one file probably contains the same sequence more than once.";
    case FAR: return who + " are too different to compare base by base.";
  }
  return "";
}

// Two genomes (v) that are both closer to a third one than to each other.
string butSentence(const View& v) {
  const string who = "But genomes " + v.names();
  switch (v.kind) {
    case SAME: return who + " are written differently.";
    case ALMOST: return who + " are not identical to each other, only almost identical.";
    case VERY: return who + " are less similar to each other, and below the proposed limit for one strain.";
    default: { string text = pairSentence(v, true); text[0] = char(text[0] - 'A' + 'a'); return "But " + text; }
  }
}

// One genome (z) against both others, if both pairs have the same class.
string bothSentence(const View& v, const View& w, char z, bool plain) {
  const string who = string("Genome ") + z;
  switch (v.kind) {
    case IDENTICAL: return who + " is identical to both other genomes.";
    case SAME: return who + " has the same sequence as both other genomes, but the files are written differently.";
    case ALMOST: return who + " is almost identical to both other genomes.";
    case ALMOST_PART: return who + " is almost identical to both other genomes where they align, but a part of the sequence has no partner.";
    case VERY: return who + (plain ? " is very similar to both other genomes." : v.nearStrain || w.nearStrain ? " is very closely related to both, close to the proposed limit for one strain."
      : v.nearSpecies || w.nearSpecies ? " is probably a different strain of the same species, but close to the species limit." : " is a different strain of the same species.");
    case LIMIT: return who + " is similar to both, and exactly at the limit between one and two species.";
    case TWO: return who + (v.nearSpecies || w.nearSpecies ? " is related, and probably another species, but close to the species limit." : " is related, but probably another species.");
    case DISTANT: return who + " is only distantly related, and probably another species.";
    case PARTLY: return who + " is similar to both other genomes only in a part of the sequence.";
    case COPIES: return who + " shares most of its sequence with both, but one file probably contains the same sequence more than once.";
    case FAR: return who + " is too different from both to compare base by base.";
    case INSIDE: return v.more == z ? who + " matches a part of both other genomes, which have much more sequence." : "Both match a part of genome " + string(1, z) + ", which has much more sequence.";
  }
  return "";
}

string tripleSentence(const Views& v) {
  const auto any = [&](bool View::*flag) { return v[0].*flag || v[1].*flag || v[2].*flag; };
  switch (v[0].kind) {
    case IDENTICAL: return "The three genomes are identical.";
    case SAME: return "The three genomes have the same sequence, but the files are written differently.";
    case ALMOST: return "The three genomes are almost identical.";
    case ALMOST_PART: return "The three genomes are almost identical where they align, but parts of the sequence have no partner.";
    case VERY: return any(&View::nearStrain) ? "The three genomes are very closely related. At least one pair is just below the proposed limit for one strain."
      : any(&View::nearSpecies) ? "The three genomes are probably different strains of the same species, but at least one pair is close to the species limit." : "The three genomes are three different strains of the same species.";
    case LIMIT: return "The three genomes are similar. All three pairs are exactly at the limit between one and two species.";
    case TWO: return any(&View::nearSpecies) ? "The three genomes are related, and probably three different species, but at least one pair is close to the species limit." : "The three genomes are related, but probably three different species.";
    case DISTANT: return "The three genomes are only distantly related, and probably three different species.";
    case PARTLY: return "The three genomes are similar only in a part of their sequence.";
    case COPIES: return "The three genomes share most of their sequence, but at least one file probably contains the same sequence more than once.";
    case FAR: return "The three genomes are too different to compare base by base.";
    case INSIDE: return "";
  }
  return "";
}

// The genomes of pair i, and the third genome. The pairs are AB, AC and BC.
char thirdOf(const View& v) { return char('A' + 'B' + 'C' - v.p.first - v.p.second); }

// Three pairs of genomes. "Close to" is not transitive: A can be close to B, and B close to C, but A is on the other side of a
// limit from C. Then no sentence may speak about groups, strains or species. See the table in docs/REASONING.md.
bool speciesConflict(const Views& v) {
  const auto same = std::count_if(v.begin(), v.end(), oneSpecies);
  const auto other = std::count_if(v.begin(), v.end(), [](const View& x) { return otherSpecies(x) || x.kind == LIMIT; });
  return same == 2 && other == 1;
}

string headlineOfThree(const Views& v) {
  const bool alike = v[0].kind == v[1].kind && v[1].kind == v[2].kind;
  const auto together = [](const View& x, const View& y) { return x.kind != COPIES || (x.mutual() && y.mutual()); };     // one sentence for two pairs
  if (alike && v[0].kind != INSIDE && together(v[0], v[1]) && together(v[1], v[2])) return tripleSentence(v);
  std::array<const View*, 3> order{&v[0], &v[1], &v[2]};
  std::stable_sort(order.begin(), order.end(), [](const View* x, const View* y) { return x->kind < y->kind; });
  const bool plain = speciesConflict(v);
  if (plain) {                                           // two pairs are inside one species, the third is not
    const View& last = *std::find_if(order.begin(), order.end(), [](const View* x) { return !oneSpecies(*x); })[0];
    return "The three genomes do not form clear groups. Genome " + string(1, thirdOf(last)) + " is above the species limit with both others, but genomes " + last.names() + " are " + (last.kind == LIMIT ? "exactly at this limit." : "below it.");
  }
  // One pair is more similar than the other two, and the third genome has the same class with both.
  const View &first = *order[0], &second = *order[1], &third = *order[2];
  const char z = thirdOf(first);
  const bool sameToBoth = second.kind == third.kind && together(second, third) && (second.kind != INSIDE || (second.more == z) == (third.more == z));
  if (first.kind < second.kind && sameToBoth) return pairSentence(first) + " " + bothSentence(second, third, z, false);
  if (otherSpecies(first) && otherSpecies(second) && otherSpecies(third))
    return string("The three genomes are probably three different species") + (first.nearSpecies || second.nearSpecies || third.nearSpecies ? ", but at least one pair is close to the species limit." : ".");
  if (first.kind < second.kind && otherSpecies(second) && otherSpecies(third)) return pairSentence(first) + " Genome " + z + " is more distant, and probably another species.";
  // One genome is close to both others, but these two are less similar to each other.
  if (first.kind == second.kind && first.kind <= VERY) return bothSentence(first, second, thirdOf(third), true) + " " + butSentence(third);
  return pairSentence(first) + " " + pairSentence(second) + " " + pairSentence(third);
}

// Genomes that are identical or almost identical. No groups if the three pairs do not agree, or if a pair cannot be judged.
Texts groupsOf(const Views& v, std::size_t genomes) {
  if (std::any_of(v.begin(), v.end(), [](const View& x) { return x.kind == COPIES; })) return {};
  if (genomes == 2) return close(v[0]) ? Texts{"AB"} : Texts{"A", "B"};
  const auto n = std::count_if(v.begin(), v.end(), close);
  if (n == 3) return {"ABC"};
  if (n == 2) return {};
  for (const View& x : v) if (close(x)) { Texts out{x.p.name, string(1, thirdOf(x))}; std::sort(out.begin(), out.end()); return out; }
  return {"A", "B", "C"};
}

struct Sure { int rank; string why; };                   // rank: 0 = sure, 1 = likely, 2 = open
Sure sureOf(const View& v) {
  const string less = genome(v.less);
  switch (v.kind) {
    case IDENTICAL: case SAME: return {0, "3GZ compared every base of the files, not a sample."};
    case ALMOST: return {0, "3GZ compared every aligned base, and nearly the whole length of both genomes aligns."};
    case ALMOST_PART: return {1, "The aligned part is clear. But " + percent(1 - v.low) + " of " + less + " has no partner, and the files do not show if this DNA is missing in the cell or only in the assembly."};
    case VERY: if (v.nearStrain) return {2, "The ANI is close to the proposed limit for one strain (" + STRAIN + "). A few errors, or one region with many SNPs, can decide on which side it is."};
      if (v.nearSpecies) return {2, "The ANI is less than " + number(R::aniMargin) + " points above the species limit. Another ANI method can give another answer."};
      return {1, "The ANI is far from both limits. But the limits for a species (" + SPECIES_ZONE + ") and for a strain (" + STRAIN + ") are conventions, not laws of nature."};
    case LIMIT: return {2, "The ANI is inside the limit zone for a species (" + SPECIES_ZONE + "). ANI alone cannot decide this case."};
    case TWO: if (v.nearSpecies) return {2, "The ANI is less than " + number(R::aniMargin) + " points below the species limit. Another ANI method can give another answer."};
      return {1, "The ANI is clearly below the species limit (" + SPECIES_ZONE + "). But this limit is a convention, not a law of nature."};
    case DISTANT: return {1, "The ANI is far below the species limit (" + SPECIES_ZONE + "). But this limit is a convention, and below " + number(L::lettersAni) + "% the exact ANI is not reliable."};
    case PARTLY: return {2, "Only " + percent(v.low) + " of " + less + " aligns. The ANI says nothing about the rest, so we do not name a species or a strain."};
    case INSIDE: return {1, "The match is clear. But the files do not show if genome " + string(1, v.more) + " is complete, or only a part of a larger genome."};
    case COPIES: return {2, "Repeated sequence has no certain partner. Please check the file first."};
    case FAR: return {0, "This pair is outside the range of a base-by-base comparison: " + number(L::minAni) + "% identity (" + cite("jain2018") + ") and " + number(100 * L::minAf) + "% aligned (" + cite("shaw2023") + ")."};
  }
  return {2, ""};
}

string countsOf(const View& v) {
  const string size = std::to_string(S::largeEvent);
  return none(v.p.total.mismatches, "SNP") + ", " + none(v.small, "indel") + " below " + size + " bases and " + none(v.events(), "structural difference") + " of " + size + " bases or more";
}
string alignedText(const View& v) { return percent(v.p.afA) + " of genome " + v.p.first + " and " + percent(v.p.afB) + " of genome " + v.p.second + " align"; }
string gapText(const View& v) {                          // the assembly gaps, if there are any
  const int n = v.gapPieces();
  return n ? " " + many(n, "piece") + choose(n, " is", " are") + " not counted, because " + choose(n, "it stands", "they stand") + " at a gap in an assembly." : "";
}
string restText(const View& v) {                         // no difference was counted, but the files are not identical. Why?
  if (v.differences() + v.events() > 0) return gapText(v);
  Texts why, bases, hidden;
  if (v.p.total.unknownPairs) why.push_back(many(v.p.total.unknownPairs, "aligned position") + choose(v.p.total.unknownPairs, " has", " have") + " an unknown letter (N)");
  i64 all = 0, atGaps = 0;
  for (const int side : {0, 1}) {
    const i64 gap = v.gaps(side).bases, known = v.alone(side) - gap;
    if (known > 0) { bases.push_back(many(known, "base") + " of genome " + v.letter(side)); all += known; }
    if (gap) { hidden.push_back(many(gap, "base") + " of genome " + v.letter(side)); atGaps += gap; }
  }
  if (!bases.empty()) why.push_back(joined(bases) + choose(all, " has", " have") + " no partner");
  if (!hidden.empty()) why.push_back(joined(hidden) + choose(atGaps, " is", " are") + " at a gap in an assembly");
  return why.empty() ? "" : " The files are not identical, because " + joined(why) + ".";
}
string aaiText(const View& v) { return v.p.aai ? "The mean identity of their predicted proteins (AAI) is " + similarityText(*v.p.aai) + ", from " + many(v.p.proteinPairs, "pair") + "." : "No pair of matching proteins was found."; }

string copiesText(const View& v) { return percent(std::max(v.p.words.containA, v.p.words.containB)) + " of the 21-mers of one genome are also in the other one, but " + (v.p.blocks ? "only " + percent(v.low) + " of genome " + v.less + " aligns." : "no region has a certain partner."); }

// What the published limits say about one pair. subject = "The ANI" or "This", if the ANI stands directly before it.
// In the chain, "what it means" has no new number. So there the part without a partner stands without its number.
string limitText(const View& v, const string& subject, bool withPart = true) {
  const string above = subject + " is above the usual limit for one species (" + SPECIES_ZONE + ", " + cite("richter2009") + ")", strain = "the proposed limit for one strain (" + STRAIN + ", " + cite("rodriguez2024") + ")";
  switch (v.kind) {
    case ALMOST: return subject + " is above " + strain + ".";
    case ALMOST_PART: return subject + " is above " + strain + ". But this proposal also expects more than " + number(100 * R::strainPart) + "% of the genes in common, and " + (withPart ? percent(1 - v.low) : "a part") + " of " + genome(v.less) + " does not align.";
    case VERY: return above + ", and " + (v.nearStrain ? "just " : "") + "below " + strain + ".";
    case LIMIT: return subject + " is inside the limit zone for one species (" + SPECIES_ZONE + ", " + cite("richter2009") + ").";
    case TWO: return subject + " is below the usual limit for one species (" + SPECIES_ZONE + ", " + cite("richter2009") + ").";
    case DISTANT: return subject + " is far below the usual limit for one species (" + SPECIES_ZONE + ", " + cite("richter2009") + "). Below " + number(L::lettersAni) + "%, an ANI from this kind of alignment is not reliable (" + cite("yoon2017") + ").";
    case PARTLY: case INSIDE: return "For a statement about species, at least " + number(100 * L::speciesAf) + "% of both genomes must align (" + cite("varghese2015") + "). So we make no such statement.";
    case COPIES: return "The ANI describes only the part that has one certain partner. So we make no statement about species.";
    default: return "";
  }
}

string aaiLimitText(const View& v) {                     // only for genomes that are too different for an ANI
  if (!v.p.aai) return "No protein pair was found, so 3GZ cannot show that the genomes are related.";
  if (v.p.proteinShare < R::fewProteins) return "Fewer than " + number(100 * R::fewProteins) + "% of the proteins have a partner, so the AAI describes only a small part of the genomes.";
  const string limit = number(L::genusAai) + "%", source = " (" + cite("riesco2024") + ")";
  return *v.p.aai >= L::genusAai ? "The AAI is above " + limit + ". So the genomes can belong to one genus. But the AAI alone cannot decide this, because the limit is different in different families" + source + "."
    : *v.p.aai < L::genusAai - R::aaiMargin ? "The AAI is below " + limit + ". This usually means two different genera" + source + "." : "The AAI is just below " + limit + ". Below this value, two genomes usually belong to different genera" + source + ". But it is too close to the limit to decide.";
}

string verdictWords(const View& v) {
  const string a = genome(v.p.first), b = genome(v.p.second), ani = v.p.ani ? "The ANI is " + similarityText(*v.p.ani) + ". " : "";
  switch (v.kind) {
    case IDENTICAL: return "Every base of " + a + " and " + b + " is the same.";
    case SAME: return capital(a) + " and " + b + " are the same sequence. " + (v.cut() ? "Only the contigs end at other places." : "Only the start point, the strand or the order of the contigs is different.");
    case COPIES: return copiesText(v) + " One file probably contains the same sequence more than once. Please check the file.";
    case FAR: return (v.p.blocks ? capital(alignedText(v)) + "." : "No region aligns.") + " This is too little, or the identity is too low, for a list of SNPs. " + aaiText(v);
    case INSIDE: return percent(v.high) + " of " + genome(v.more) + " aligns with " + genome(v.less) + ", with an ANI of " + similarityText(*v.p.ani) + ". But only " + percent(v.low) + " of " + genome(v.less) + " aligns. "
      + capital(genome(v.more)) + " can be a part of a genome, a plasmid or an incomplete assembly. We count " + countsOf(v) + "." + gapText(v);
    default: return ani + limitText(v, "This") + " " + capital(alignedText(v)) + ". We count " + countsOf(v) + "." + restText(v);
  }
}

// ---------------------------------------------------------------- 4. the chain

// One text for each pair, and one text for pairs with the same statement. A text begins with the names of its pairs, but not if it is true for all pairs.
template <class F>
string perPair(const Views& views, F&& textOf) {
  std::vector<Said> list;
  for (const View& v : views) if (const string text = textOf(v); !text.empty()) list.push_back({text, {v.names()}});
  string out;
  for (const Said& x : together(list, true)) out += (out.empty() ? "" : "\n") + (views.size() == 1 || (x.names.size() == views.size() && !x.differ) ? "" : joined(x.names, ", ") + ": ") + x.text;
  return out;
}
template <class F>
std::vector<Seen> seenPairs(const Views& views, F&& textOf) {
  std::vector<Seen> out;
  for (const View& v : views) out.push_back({v.p.name, textOf(v)});
  return out;
}

enum WordsKind { ALL, NEARLY, PART, SOME, FEW, NONE };
WordsKind wordsKind(const View& v) {
  const double low = std::min(v.p.words.containA, v.p.words.containB), high = std::max(v.p.words.containA, v.p.words.containB);
  return !v.p.words.shared ? NONE : low >= 1 ? ALL : low >= R::nearlyAll ? NEARLY : high >= R::nearlyAll ? PART : high >= R::someWords ? SOME : FEW;
}

struct Chain {
  const Comparison& c;
  const Views& views;
  std::vector<ChainStep> steps;
  bool two, allEqual, anyOpen, anyReads;
  static constexpr const char* CORRECT = "Are the files correct and complete?";

  Chain(const Comparison& comparison, const Views& v) : c(comparison), views(v), two(v.size() == 1),
    allEqual(std::all_of(v.begin(), v.end(), [](const View& x) { return x.equal(); })), anyOpen(std::any_of(v.begin(), v.end(), [](const View& x) { return x.open(); })),
    anyReads(std::any_of(comparison.genomeResults.begin(), comparison.genomeResults.end(), [](const GenomeResult& r) { return r.reads.has_value(); })) {}

  ChainStep& add(const char* id, int level, const char* question) {
    steps.push_back({id, level, true, question, "", {}, "", "", "", ""});
    return steps.back();
  }

  double gcOf(const Genome& g) const { return g.known ? 100 * double(g.count[1] + g.count[2]) / g.known : 0; }

  // "4.11" and "4.22 million bases", or "95,000" and "120,000 bases"
  static std::pair<string, string> sizeWords(int shortest, int longest) {
    const bool large = shortest >= 1000000;
    const auto words = [&](int n) { return large ? fixed(n / 1e6, 2) : withCommas(n); };
    const string unit = large ? " million bases" : " bases", first = words(shortest), last = words(longest);
    return {first == last ? first + unit : first, last + unit};
  }
  string gapsOf(const Genome& g) const {                 // long runs of unknown letters
    const GenomeResult& r = c.genomeResults[std::size_t(g.label - 'A')];
    if (!r.gaps) return "";
    return (r.gapBases == g.unknown ? string(" They are") : " " + withCommas(r.gapBases) + " of them are") + " in " + many(r.gaps, "gap") + " of the assembly (" + std::to_string(S::unknownRun) + " or more in a row).";
  }

  void size() {
    ChainStep& s = add("size", 1, "How big are the genomes, and what are they made of?");
    s.because = "We start with the simplest numbers: the length and the base composition. They need no alignment. If two lengths are different, the genomes cannot be identical.";
    std::set<int> lengths;
    const Genome *longest = &c.genomes[0], *shortest = longest, *high = longest, *low = longest;
    for (const Genome& g : c.genomes) {
      s.seen.push_back({string(1, g.label), many(g.length, "base") + " in " + many(i64(g.contigs.size()), "contig") + ". GC content " + fixed(gcOf(g), 2) + "%."
        + (g.unknown ? " " + many(g.unknown, "letter") + choose(g.unknown, " is", " are") + " unknown (N)." : "") + gapsOf(g)});
      lengths.insert(g.length);
      if (g.length > longest->length) longest = &g;
      if (g.length < shortest->length) shortest = &g;
      if (gcOf(g) > gcOf(*high)) high = &g;
      if (gcOf(g) < gcOf(*low)) low = &g;
    }
    const auto pairOf = [](const Genome& x, const Genome& y) { return string(1, std::min(x.label, y.label)) + " and " + std::max(x.label, y.label); };
    const int gap = longest->length - shortest->length;
    if (lengths.size() == 1) s.means = "The lengths are equal, so the genomes can be identical. But equal lengths do not prove it.";
    else if (two) s.means = "The lengths differ by " + many(gap, "base") + ". So the genomes cannot be identical.";
    else if (lengths.size() == 3) s.means = "The three lengths are different, so no two of these genomes can be identical. The largest difference is " + many(gap, "base") + " (" + pairOf(*longest, *shortest) + ").";
    else for (const View& v : views) if (v.a.length == v.b.length)
      s.means = "Genomes " + v.names() + " have the same length, so they can be identical. Genome " + thirdOf(v) + " has another length (" + many(gap, "base") + " " + (longest->label == thirdOf(v) ? "more" : "less") + "), so it cannot be identical to them.";
    const double difference = gcOf(*high) - gcOf(*low);
    const bool shortOne = shortest->length < L::speciesAf * longest->length;
    const string rule = "Within one species it is usually at most about " + number(L::gcSpecies) + " point (" + cite("meier2014") + ").";
    s.means += difference <= 0 ? " The GC content is the same." : " The GC content differs by " + (fixed(difference, 2) == "0.00" ? string("less than 0.01") : fixed(difference, 2)) + " percentage points" + (two ? "" : " (" + pairOf(*high, *low) + ")") + ". " + rule
      + (difference <= L::gcSpecies ? " This fits one species, but it does not prove it: unrelated genomes can also have the same GC content." : shortOne ? " But this rule is for whole genomes, and genome " + string(1, shortest->label) + " is short." : " So this is a first sign of two species.");
    s.open = s.openBrief = shortOne ? "Is the shorter sequence a part of the longer one, or is it something else?" : lengths.size() == 1 ? "Is the sequence itself the same?" : "How much of the sequence is the same?";
    const auto [from, to] = sizeWords(shortest->length, longest->length);
    s.brief = (lengths.size() == 1 ? string(two ? "Both" : "All") + " have " + many(longest->length, "base") : from == to ? "About " + to + " each" : from + " to " + to) + ", "
      + (difference <= 0 ? "and the same GC content." : difference <= L::gcSpecies ? "with nearly the same GC content." : "with different GC content.");
  }

  void kmers() {
    const auto [shortest, longest] = std::minmax_element(c.genomes.begin(), c.genomes.end(), [](const Genome& x, const Genome& y) { return x.length < y.length; });
    ChainStep& s = add("kmers", 2, "How much sequence do the genomes share?");
    s.because = shortest->length == longest->length ? "The lengths are equal, but two different sequences can also have equal lengths. "
      : shortest->length < L::speciesAf * longest->length ? "Genome " + string(1, shortest->label) + " has only " + percent(double(shortest->length) / longest->length) + " of the length of genome " + longest->label + ". The length does not show if it is a part of it. "
      : "The shortest genome has " + percent(double(shortest->length) / longest->length) + " of the length of the longest one. But a similar length does not show that the sequence is the same. ";
    s.because += "So we compare the sequence itself. The simplest way needs no alignment: we count the words of " + std::to_string(S::k) + " bases (" + std::to_string(S::k) + "-mers) that the genomes share.";
    s.seen = seenPairs(views, [](const View& v) {
      const KmerSimilarity& w = v.p.words;
      if (!w.shared) return string("The genomes share no 21-mer.");
      return many(w.shared, "different 21-mer") + choose(w.shared, " is", " are") + " in both genomes: " + percent(w.containA, 2) + " of those of " + v.p.first + " and " + percent(w.containB, 2) + " of those of " + v.p.second + "."
        + (w.mashIdentity && w.jaccard >= 0.01 && w.jaccard < 1 ? " The Mash estimate of the identity is " + similarityText(*w.mashIdentity) + "." : "");
    });
    s.means = perPair(views, [](const View& v) -> string {
      const bool firstInside = v.p.words.containA >= v.p.words.containB;
      switch (wordsKind(v)) {
        case ALL: return "Both genomes are made of exactly the same words.";
        case NEARLY: return "Nearly every word of each genome is also in the other one. So they share nearly all of their sequence.";
        case PART: return "Nearly every word of genome " + string(1, firstInside ? v.p.first : v.p.second) + " is also in genome " + (firstInside ? v.p.second : v.p.first) + ", but not the other way round.";
        case SOME: return "Many words are only in one genome. This does not mean that the same part of the DNA is missing: one SNP already changes up to " + std::to_string(S::k) + " words." + (v.p.words.jaccard >= 0.01 ? " The Mash estimate (" + cite("ondov2016") + ") counts every missing word as the work of SNPs. If whole pieces are missing, it is too low." : "");
        case FEW: return "Almost no stretch of 21 bases is the same. The genomes are distant, or not related.";
        default: return "Not one stretch of 21 bases is the same. The genomes are very distant, or not related.";
      }
    });
    s.open = perPair(views, [](const View& v) -> string {
      switch (wordsKind(v)) {
        case ALL: return "Words have no position. Are they in the same order, and in the same number of copies?";
        case NEARLY: return "Words have no position. Are they in the same order, and why are a few of them missing?";
        case PART: case SOME: return "Are the missing words changed bases, or whole pieces that one genome does not have? Words have no position, so they cannot show it.";
        default: return "Is there any longer region that is still similar?";
      }
    });
    s.brief = perPair(views, [](const View& v) -> string {
      const KmerSimilarity& w = v.p.words;
      const string first(1, w.containA >= w.containB ? v.p.first : v.p.second), second(1, w.containA >= w.containB ? v.p.second : v.p.first), what = "of the words of 21 bases";
      const string low = fixed(100 * std::min(w.containA, w.containB), 0), high = fixed(100 * std::max(w.containA, w.containB), 0);
      switch (wordsKind(v)) {
        case ALL: return "They share all words of 21 bases.";
        case NEARLY: return "They share nearly all words of 21 bases.";
        case PART: return "Nearly all words of " + first + " are also in " + second + ", but not the other way round.";
        case SOME: return "They share " + (low == high ? "about " + low : low == "0" ? "up to " + high : low + "-" + high) + "% " + what + ".";
        case FEW: return "They share almost no words of 21 bases.";
        default: return "They share no word of 21 bases.";
      }
    });
    std::set<WordsKind> kinds;
    for (const View& v : views) kinds.insert(wordsKind(v));
    s.openBrief = kinds.count(PART) || kinds.count(SOME) ? "Are the missing words changed bases or missing pieces, and where are they?" : kinds.count(NEARLY) ? "Why are a few words missing, and is the order the same?"
      : kinds.count(ALL) ? "Are the words also in the same order?" : "Is there any longer region that is still similar?";
  }

  void synteny() {
    ChainStep& s = add("synteny", 3, "Are the same pieces in the same order?");
    const string why = perPair(views, [](const View& v) -> string {
      const WordsKind w = wordsKind(v);
      return w == ALL ? "All words are shared, but words have no position. The order, or the number of copies, can still be different." : w == NEARLY ? "Nearly all words are shared, but words have no position. The order can still be different." : w == PART || w == SOME ? "Many words are only in one genome, but words do not show where, and why." : "Almost no word is shared. But regions can still be similar without 21 equal bases in a row.";
    });
    s.because = why + (why.compare(1, 5, " and ") == 0 ? "\n" : " ") + "So we align the genomes: we put the matching parts side by side.";     // "A and B: ..." = one line for each group of pairs
    s.seen = seenPairs(views, [](const View& v) -> string {
      if (v.kind == IDENTICAL) return "The two sequences have the same checksum: every base is the same.";
      if (v.cut()) return "100% of both genomes align, in " + many(v.p.blocks, "block") + ". Every base has an equal partner, in the same order.";
      if (v.kind == SAME) return "The two sequences have the same checksum if we ignore the start point, the strand and the order of the contigs.";
      if (!v.p.blocks) return "No region aligns.";
      string out = capital(alignedText(v)) + ", in " + many(v.p.blocks, "block") + ".";
      if (!v.p.alignable() && v.p.alignedIdentity) return out + " The identity of this part is " + similarityText(*v.p.alignedIdentity) + ".";
      out += v.rearranged ? " " + many(v.rearranged, "block") + choose(v.rearranged, " is", " are") + " inverted or in another place." : " No block is inverted or in another place.";
      return out + layoutText(v);
    });
    for (const Genome& g : c.genomes)
      if (g.contigs.size() > 1 && std::any_of(views.begin(), views.end(), [&](const View& v) { return v.open() && (&v.a == &g || &v.b == &g); }))
        s.seen.push_back({string(1, g.label), "The file does not tell the order of the " + withCommas(i64(g.contigs.size())) + " contigs of genome " + g.label + "."});
    s.means = perPair(views, [](const View& v) -> string {
      switch (v.kind) {
        case IDENTICAL: return "The two sequences are identical. No other level can find a difference.";
        case SAME: return "The two sequences are the same. Only the way they are written in the files is different. This is a choice that was made during assembly. It is not biology." + string(wordsKind(v) == ALL ? "" : " The few missing words lie across the places where a contig begins and ends.");
        case COPIES: return "The words are shared, but a part of them has no single partner. One file probably contains the same sequence more than once.";
        case FAR: return "This is too little, or too different, for a fair comparison of single bases. The limits are " + number(100 * L::minAf) + "% aligned (" + cite("shaw2023") + ") and " + number(L::minAni) + "% identity (" + cite("jain2018") + ").";
        case INSIDE: return "Genome " + string(1, v.more) + " matches a part of genome " + v.less + ". The rest of genome " + v.less + " has no partner.";
        case PARTLY: return "Less than " + number(100 * L::speciesAf) + "% of genome " + string(1, v.less) + " aligns. Below this limit, the ANI cannot decide about a species (" + cite("varghese2015") + ").";
        default: return string("We can compare the genomes base by base.") + (v.low >= L::speciesAf ? " At least " + number(100 * L::speciesAf) + "% of both genomes aligns, so the ANI can also be used for a statement about species (" + cite("varghese2015") + ")." : "")
          + (v.rearranged ? " Most of the sequence has the same order." : v.drafts() ? " Inside each contig, all blocks have the same order and direction." : v.p.blocks > 1 ? " All blocks have the same order and direction." : "");
      }
    });
    s.brief = perPair(views, [](const View& v) -> string {
      switch (v.kind) {
        case IDENTICAL: return "Yes, every base is the same.";
        case SAME: return "Yes, the sequence is the same. Only the files are written differently.";
        case COPIES: return "Not clear, because some pieces have several copies.";
        case FAR: return !v.p.blocks ? "No region aligns." : v.high >= L::minAf ? "The aligned parts are too different to say." : "No, only a small part aligns.";
        case INSIDE: return "Genome " + string(1, v.more) + " matches a part of genome " + v.less + ".";
        case PARTLY: return "Only in part. Less than " + number(100 * L::speciesAf) + "% of genome " + string(1, v.less) + " aligns.";
        default: return v.rearranged ? "Mostly. " + many(v.rearranged, "block") + choose(v.rearranged, " is", " are") + " inverted or in another place"
            + (v.rearranged > v.turned.count ? ", " + number(v.rearranged - v.turned.count) + " of them below 50 bases." : ".")   // step 5 counts only the others
          : v.drafts() ? "Yes, inside each contig." : v.p.blocks > 1 ? "Yes, all blocks have the same order and direction." : "Yes, all aligned bases are in one block.";
      }
    });
    s.openBrief = allEqual ? CORRECT : anyOpen ? "How many bases inside the blocks are different, and where are they?" : "Can we still compare the proteins?";
    s.open = allEqual ? string(anyReads ? "Are the files correct? Two equal files can contain the same error." : "Are the files correct and complete? Two equal files can contain the same error, and both can miss the same plasmid.") : perPair(views, [](const View& v) -> string {
      if (v.equal()) return "Nothing is open: the sequences are the same.";
      if (v.open()) return "Bases inside an aligned block can still be different. How many are different, and where are they?";
      return v.kind == COPIES ? "Is anything else different? We can still compare the proteins." : "Are the proteins still similar?";
    });
  }

  // How the files are written: start point and strand. Two files can only differ from each other, so we do not say which one is "right".
  static string layoutText(const View& v) {
    int turned = 0, start = 0;
    for (const Note& n : v.p.notes) (n.code == "reverse_strand" ? turned : start)++;
    if (!turned && !start) return "";
    if (!v.drafts()) return string(" The two files ") + (!start ? "are written from opposite strands." : turned ? "begin at different points, on opposite strands." : "begin at different points of the genome.");
    return " " + (turned ? many(turned, "pair") + " of contigs" + choose(turned, " is", " are") + " written from opposite strands" : "") + (turned && start ? ", and " : "")
      + (start ? many(start, "pair") + (turned ? "" : " of contigs") + choose(start, " begins", " begin") + " at different points" : "") + ".";
  }

  // Steps 4, 5 and 6 need an alignment with differences. Otherwise they are not needed, or not possible.
  bool closedStep(ChainStep& s, const char* what, bool first = false) {
    if (anyOpen) return false;
    s.needed = false;
    if (allEqual) {
      s.because = "This step is not needed. Level 3 showed that the sequences are the same.";
      s.seen = seenPairs(views, [&](const View&) { return string("0 ") + what + "."; });
      s.means = "There is no difference to describe.";
      s.brief = "No difference. The sequences are the same.";
      s.openBrief = CORRECT;
    } else {
      s.because = first ? perPair(views, [](const View& v) -> string {
        return v.equal() ? "This step is not needed. The sequences are the same." : v.kind == COPIES ? "This step is not possible. A part of the sequence has several copies, so a base has no certain partner."
          : "This step is not possible. Level 3 showed that too little of the genomes aligns, or that the identity is too low.";
      }) : "This step is not possible, for the same reason as level 4.";
      s.seen = seenPairs(views, [&](const View& v) { return notCounted(v, what); });
      s.means = "We give no number here. Most bases have no certain partner, so a number would mislead.";
      s.open = s.openBrief = "Can we still compare the proteins?";
      s.brief = perPair(views, [](const View& v) { return notCountedBrief(v); });
    }
    return true;
  }
  static string notCountedBrief(const View& v) {         // for a pair without a list of differences
    return v.equal() ? "No difference." : v.kind == COPIES ? "Not counted, because some pieces have several copies." : !v.p.blocks ? "Not counted, because no region aligns."
      : v.high >= L::minAf ? "Not counted, because the identity is too low." : "Not counted, because too little aligns.";
  }
  static string notCounted(const View& v, const char* what) { return v.equal() ? string("0 ") + what + ". The sequences are the same." : v.kind == COPIES ? "Not counted: a part of the sequence has several copies." : !v.p.blocks ? "Not counted: no region aligns." : "Not counted: " + alignedText(v) + (v.p.alignedIdentity ? ", with an identity of " + similarityText(*v.p.alignedIdentity) : "") + "."; }

  void landscape() {
    ChainStep& s = add("landscape", 4, "How many bases are different, and where are they?");
    if (closedStep(s, "SNPs", true)) return;
    s.because = "The alignment shows which regions belong together. But bases inside an aligned region can still be different (SNPs). So we count them, and we look where they are.";
    s.seen = seenPairs(views, [](const View& v) -> string {
      if (!v.open()) return notCounted(v, "SNPs");
      const i64 compared = i64(v.p.total.matches) + v.p.total.mismatches;
      string out = many(v.p.total.mismatches, "SNP") + " in " + many(compared, "aligned base") + ". ANI " + similarityText(*v.p.ani) + ".";
      if (v.p.total.unknownPairs) out += " " + many(v.p.total.unknownPairs, "aligned position") + choose(v.p.total.unknownPairs, " has", " have") + " an unknown letter (N).";
      Texts rest;
      for (const int side : {0, 1}) if (v.alone(side)) rest.push_back(many(v.alone(side), "base") + " of " + v.letter(side));
      if (!rest.empty()) out += " " + joined(rest) + choose(v.alone(0) + v.alone(1), " has", " have") + " no partner.";
      if (!v.p.total.mismatches || !v.spread.windows) return out;
      const string windows = many(v.spread.windows, "window") + " of " + withCommas(v.p.windows.size) + " bases";
      out += v.spread.empty ? " " + withCommas(v.spread.empty) + " of " + windows + choose(v.spread.empty, " has", " have") + " no SNP" : " All " + windows + " have SNPs";
      if (!v.spread.testable) return out + ".";
      out += v.spread.empty ? " (by chance: about " + withCommas(i64(v.spread.expectedEmpty + 0.5)) + ")." : ".";
      out += (v.spread.dense ? " " + many(v.spread.dense, "window") + choose(v.spread.dense, " has ", " have ") : string(" No window has ")) + std::to_string(v.spread.limit) + " SNPs or more (by chance: fewer than " + number(R::byChance) + " windows).";
      return out;
    });
    s.means = perPair(views, [](const View& v) -> string {
      if (v.equal()) return "No base is different.";
      if (!v.open()) return "";
      if (!v.p.total.mismatches) return string("All aligned bases are the same.") + (v.p.total.unknownPairs ? " But the files are not identical, because they have unknown letters (N) at different places." : "");
      const string pattern = !v.spread.testable ? " There are too few SNPs or windows to test if they are clustered." : v.spread.dense ? string(v.spread.dense == 1 ? " One window has" : " Some windows have") + " more SNPs than chance allows. So the SNPs are clustered there." : " No window has more SNPs than chance allows.";
      return limitText(v, "The ANI", false) + pattern;
    });
    s.open = perPair(views, [](const View& v) -> string {
      if (!v.open()) return "";
      if (v.alone(0) || v.alone(1)) return "The ANI and the SNPs describe only the aligned bases. Other bases have no partner. What are they?";
      return v.rearranged ? "Every base has a partner, but some blocks are turned or moved. How large are they?" : v.differences() ? "Every base has a partner. Which bases changed, and how certain is each change?" : v.p.total.unknownPairs ? "Which bases stand at the places with an unknown letter? The files cannot show this." : "What is different then? The files are not equal.";
    });
    s.brief = perPair(views, [](const View& v) -> string {
      if (!v.open()) return notCountedBrief(v);
      if (!v.p.total.mismatches) return "No aligned base is different.";
      return many(v.p.total.mismatches, "SNP") + " (ANI " + similarityText(*v.p.ani) + ")." + (!v.spread.testable ? " Too few to see a pattern." : v.spread.dense ? " Some are in clusters." : " They are not clustered.");
    });
    const auto any = [&](auto&& test) { return std::any_of(views.begin(), views.end(), [&](const View& v) { return v.open() && test(v); }); };
    s.openBrief = any([](const View& v) { return v.alone(0) || v.alone(1); }) ? "Some bases have no partner. What are they?" : any([](const View& v) { return v.rearranged > 0; }) ? "Some blocks are turned or moved. How large are they?"
      : any([](const View& v) { return v.differences() > 0; }) ? "Which bases changed, and how certain is each change?" : any([](const View& v) { return v.p.total.unknownPairs > 0; }) ? "Which bases stand at the unknown letters (N)?" : "What is different then?";
  }

  string smallOpen() const {
    return std::any_of(views.begin(), views.end(), [](const View& v) { return v.open() && v.differences(); }) ? "Which bases changed, and how certain is each change?"
      : std::any_of(views.begin(), views.end(), [](const View& v) { return v.events() > 0; }) ? "There is no small difference. Do the larger pieces change the proteins?" : "There is no small difference. Are the proteins also the same?";
  }

  void events() {
    ChainStep& s = add("events", 5, "Which larger pieces are extra, missing or moved?");
    if (closedStep(s, "pieces")) return;
    const string size = std::to_string(S::largeEvent);
    if (std::none_of(views.begin(), views.end(), [](const View& v) { return v.open() && (v.events() || v.alone(0) || v.alone(1)); })) {
      s.needed = false;
      s.because = "This step is not needed. Every base has a partner, and no block is inverted or in another place.";
      s.seen = seenPairs(views, [&](const View& v) { return v.open() ? string("0 pieces.") : notCounted(v, "pieces"); });
      s.means = "No piece of the aligned genomes is extra, missing or moved.";
      s.open = s.openBrief = smallOpen();
      s.brief = perPair(views, [](const View& v) -> string { return v.open() ? "None. Every base has a partner in the same order." : notCountedBrief(v); });
      return;
    }
    s.because = "Bases without a partner can be short indels, or whole pieces that one genome gained or lost. A piece can also move. The ANI shows none of this. So we sort these bases by size, and we look at the order of the blocks.";
    s.seen = seenPairs(views, [&](const View& v) -> string {
      if (!v.open()) return notCounted(v, "pieces");
      Texts parts;
      for (const int side : {0, 1}) if (v.shorter[side].count) parts.push_back(many(v.shorter[side].bases, "base") + " of " + v.letter(side));
      Texts hidden;
      for (const int side : {0, 1}) if (const Gaps& g = v.gaps(side); g.count) hidden.push_back(many(g.count, "piece") + " of " + v.letter(side) + " (" + many(g.bases, "base") + ")");
      const string shorter = (parts.empty() ? "" : " Shorter pieces outside the blocks: " + joined(parts) + ".") + (hidden.empty() ? "" : " At gaps in an assembly, so not counted: " + joined(hidden) + ".");
      if (!v.events()) return "No piece of " + size + " bases or more is extra, missing or moved." + shorter;
      string out;
      for (const int side : {0, 1}) out += (side ? " " : "") + (v.only[side].count ? "Only in " + string(1, v.letter(side)) + ": " + many(v.only[side].count, "piece") + " (" + many(v.only[side].bases, "base") + ")." : "No piece is only in " + string(1, v.letter(side)) + ".");
      if (v.facing.count) out += " At " + many(v.facing.count, "place") + " both genomes have DNA, but it does not align (" + many(v.facing.bases, "base") + " of " + v.p.first + ").";
      if (v.turned.count) out += " " + many(v.turned.count, "block") + " of " + size + " bases or more" + choose(v.turned.count, " is", " are") + " inverted or in another place.";
      const int whole = v.whole[0].count + v.whole[1].count;
      if (whole) out += " " + many(whole, "whole contig") + choose(whole, " has", " have") + " no partner.";
      return out + shorter;
    });
    s.means = perPair(views, [&](const View& v) -> string {
      if (!v.open()) return "";
      const string hidden = v.gapPieces() ? " At a gap in an assembly, nobody can see if a piece is really extra or missing." : "";
      if (!v.events()) return string("As far as the files show, no larger piece was gained, lost or moved.") + (v.lacks() ? " The bases without a partner are in short indels, or in short pieces outside the blocks, for example at the end of a contig." : "") + hidden;
      const i64 extra = v.only[0].bases + v.only[1].bases, snps = v.p.total.mismatches;
      string out = !extra ? "No larger piece is extra or missing." : extra > snps ? "More bases differ because of whole pieces than because of SNPs." : "Whole pieces have fewer bases than there are SNPs.";
      if (extra) out += " A comparison of two genomes does not show if one of them gained a piece, or if the other one lost it.";
      if (v.facing.count) out += " Where both genomes have other DNA, a piece was replaced, or it changed so much that it does not align.";
      if (v.turned.count) out += " Some DNA has another place or direction.";
      return out + hidden;
    });
    s.brief = perPair(views, [](const View& v) -> string {
      if (!v.open()) return notCountedBrief(v);
      const i64 extra = i64(v.only[0].count) + v.only[1].count;
      Texts parts;
      if (extra) parts.push_back(many(extra, "extra piece"));
      if (v.facing.count) parts.push_back(many(v.facing.count, "replaced piece"));
      if (v.turned.count) parts.push_back(many(v.turned.count, "turned or moved block"));
      return parts.empty() ? v.gapPieces() ? "None that is certain. The assembly has gaps." : "None of " + std::to_string(S::largeEvent) + " bases or more." : joined(parts) + ".";
    });
    s.open = s.openBrief = smallOpen();
  }

  void letters() {
    ChainStep& s = add("letters", 6, "Which bases changed, and how certain is each change?");
    if (closedStep(s, "SNPs and indels")) return;
    const string size = std::to_string(S::largeEvent);
    if (std::none_of(views.begin(), views.end(), [](const View& v) { return v.open() && v.differences(); })) {
      s.needed = false;
      s.because = "This step is not needed. There is no SNP, and no indel below " + size + " bases.";
      s.seen = seenPairs(views, [](const View& v) { return v.open() || v.equal() ? string("0 SNPs and small indels.") : notCounted(v, ""); });
      s.means = "There is no small difference to describe.";
      s.open = s.openBrief = "Are the proteins also the same?";
      s.brief = perPair(views, [](const View& v) -> string { return v.open() ? "No SNP and no small indel." : notCountedBrief(v); });
      return;
    }
    s.because = "Until now we only counted the small differences. A count does not show what changed, and an error in an assembly looks the same as a mutation. So we look at each difference. Three kinds of places are difficult: repeats, the ends of contigs, and runs of equal bases.";
    s.seen = seenPairs(views, [&](const View& v) -> string {
      if (!v.open()) return notCounted(v, "SNPs and indels");
      const i64 n = v.differences();
      string out = many(v.p.total.mismatches, "SNP");
      if (v.p.total.mismatches) out += ": " + many(v.p.transitions, "transition") + " and " + many(v.p.transversions, "transversion");
      out += ". " + many(v.small, "indel") + " below " + size + " bases.";
      if (!v.hard) { if (n) out += " No difference is in a difficult place."; return out; }
      Texts places;
      if (v.inRepeats) places.push_back(withCommas(v.inRepeats) + " in repeats");
      if (v.atEnds) places.push_back(withCommas(v.atEnds) + " near the end of a contig");
      if (v.runs) places.push_back(withCommas(v.runs) + " in runs of equal bases");
      out += " " + withCommas(v.hard) + " of these " + many(n, "difference") + choose(v.hard, " is", " are") + " in difficult places: " + joined(places) + "." + (v.inRepeats + v.atEnds + v.runs > v.hard ? " Some of them are in two kinds of places." : "");
      return out;
    });
    s.means = perPair(views, [](const View& v) -> string {
      if (!v.open() || !v.differences()) return v.open() ? "There is no small difference." : "";
      string out;
      const double n = v.p.total.mismatches;
      if (n >= R::forKinds) {                                    // 4 of the 12 possible changes are transitions
        const double z = (v.p.transitions - n / 3) / std::sqrt(n * 2 / 9);
        out = "If all changes were equally likely, one third of the SNPs would be transitions. " + string(z > R::sigmas ? "There are clearly more, which is common for real mutations. But some errors also give more transitions, so this is no proof." : z < -R::sigmas ? "There are clearly fewer. This is unusual." : "The number here fits this.");
      } else if (n) out = "Fewer than " + std::to_string(R::forKinds) + " SNPs are too few to judge the kinds of changes.";
      if (v.hard) out += string(out.empty() ? "" : " ") + "The calls in difficult places are less certain than the others.";
      else out += string(out.empty() ? "" : " ") + "Errors are possible at every place, but no difference is where they are most frequent.";
      return out;
    });
    s.brief = perPair(views, [](const View& v) -> string {
      if (!v.open()) return notCountedBrief(v);
      const i64 n = v.differences(), snps = v.p.total.mismatches;
      if (!n) return "No SNP and no small indel.";
      if (n >= R::forKinds) return string(2 * i64(v.p.transitions) > snps ? "Most SNPs are transitions. " : "") + (v.hard ? capital(percent(double(v.hard) / double(n))) + " of all changes are in difficult places." : "No change is in a difficult place.");
      return joined([&] { Texts parts; if (snps) parts.push_back(many(snps, "SNP")); if (v.small) parts.push_back(many(v.small, "small indel")); return parts; }()) + ". "
        + (!v.hard ? "None is" : v.hard == n ? n == 1 ? "It is" : "All are" : withCommas(v.hard) + choose(v.hard, " is", " are")) + " in " + (n == 1 || !v.hard || v.hard == 1 ? "a difficult place." : "difficult places.");
    });
    s.open = s.openBrief = "Which of these changes are in genes, and do they change the proteins?";
  }

  void proteins() {
    ChainStep& s = add("proteins", 7, "What happens to the proteins?");
    if (allEqual) { closedStep(s, "changes"); return; }
    const bool copies = std::any_of(views.begin(), views.end(), [](const View& v) { return v.kind == COPIES; });
    if (!anyOpen && copies) s.because = "The DNA cannot be aligned one to one. But a protein can be compared without its place in the genome. So we compare the predicted proteins.";
    else if (!anyOpen) s.because = "The DNA is too different to align. Proteins change more slowly than DNA, because many changes of a base keep the amino acid. So we compare the predicted proteins.";
    else {
      const auto any = [&](auto&& test) { return std::any_of(views.begin(), views.end(), [&](const View& v) { return v.open() && test(v); }); };
      const bool pieces = any([](const View& v) { return v.events() > 0; }), changes = any([](const View& v) { return v.changes > 0; }), inGenes = any([](const View& v) { return v.inGenes > 0; });
      s.because = inGenes ? "Many proteins can be the same, because a changed base does not always change the protein. So we look at the codons, and we compare the predicted proteins."
        : pieces ? string(changes ? "No SNP and no indel is in a predicted gene" : "No SNP and no indel was found") + ", but genes can also be in the larger pieces. So we compare the predicted proteins."
        : string(changes ? "No SNP and no indel is in a predicted gene." : "No SNP, no indel and no larger piece is different.") + " So the predicted proteins should also be the same. We test this.";
    }
    s.seen = seenPairs(views, [](const View& v) -> string {
      if (v.equal()) return "All proteins are the same, because the DNA is the same.";
      string out = v.p.aai ? "AAI " + similarityText(*v.p.aai) + ", from " + many(v.p.proteinPairs, "pair") + " of proteins (" + percent(double(v.p.proteinPairs) / std::max(1, v.p.proteinsA)) + " of those of " + v.p.first + ", " + percent(double(v.p.proteinPairs) / std::max(1, v.p.proteinsB)) + " of those of " + v.p.second + ")."
        : v.p.proteinsA && v.p.proteinsB ? "No pair of matching proteins." : "No predicted proteins to compare.";
      if (!v.open()) return out;
      if (v.changes) out += " " + withCommas(v.inGenes) + " of " + many(v.changes, "SNP") + " and indels" + choose(v.inGenes, " is", " are") + " in predicted genes.";
      if (v.coding) out += " " + withCommas(v.silent) + " of " + many(v.coding, "SNP") + " in genes" + choose(v.silent, " keeps", " keep") + " the amino acid" + (v.coding >= R::fewest && v.silentByChance > 0 ? " (" + percent(double(v.silent) / double(v.coding)) + ", by chance: about " + percent(v.silentByChance, 0) + ")." : ".");
      const int stops = v.p.stopCodons, shifts = v.p.byEffect[FRAMESHIFT], cuts = v.p.byEffect[GENE_CUT];
      Texts broken;
      if (stops) broken.push_back(many(stops, "codon") + " became a stop codon");
      if (shifts) broken.push_back(many(shifts, "indel") + choose(shifts, " shifts", " shift") + " the reading frame");
      if (cuts) broken.push_back(many(cuts, "deletion") + choose(cuts, " cuts or removes", " cut or remove") + " a gene");
      return out + (broken.empty() ? "" : " In the genes of " + string(1, v.p.first) + ", " + joined(broken) + ".");
    });
    s.means = perPair(views, [&](const View& v) -> string {
      if (v.equal()) return "No protein is different.";
      if (!v.open()) return v.kind != COPIES ? aaiLimitText(v) : v.p.aai && *v.p.aai >= L::speciesAni ? "The matching proteins are the same, or nearly the same. This fits several copies of one sequence, not two different genomes." : "";
      string out;
      if (moreSilent(v)) out = "More SNPs keep the amino acid than chance alone would give. This is the usual result of natural selection, which removes many harmful changes.";
      const int broken = v.broken();
      if (broken) out += string(out.empty() ? "" : " ") + choose(broken, "One protein may be shorter or broken in one of the two genomes, or this change is an error in an assembly.", "Some proteins may be shorter or broken in one of the two genomes, or these changes are errors in an assembly.");
      if (!v.inGenes) return "No SNP or indel is in a predicted gene.";
      if (!moreSilent(v)) out += string(out.empty() ? "" : " ") + (v.coding < R::fewest ? "The SNPs in genes are too few to see an effect of natural selection." : "The part of the SNPs that keeps the amino acid is not higher than chance alone gives.");
      return out + (broken ? "" : " No SNP or indel breaks a predicted gene.");
    });
    s.brief = perPair(views, [](const View& v) -> string {
      if (v.equal()) return "No protein is different.";
      if (!v.p.aai) return "No pair of matching proteins was found.";
      const string aai = "AAI " + similarityText(*v.p.aai) + ".";
      if (!v.open()) return v.p.proteinShare < R::fewProteins ? "Only " + percent(v.p.proteinShare, 0) + " of the proteins have a partner (" + aai.substr(0, aai.size() - 1) + ")." : "The AAI of the matching proteins is " + similarityText(*v.p.aai) + ".";
      if (!v.inGenes) return aai + " No SNP or indel is in a predicted gene.";
      return aai + (v.coding >= R::fewest && 2 * v.silent > v.coding ? " Most SNPs in genes are synonymous." : "") + (!v.broken() ? " No gene is broken." : choose(v.broken(), " One gene may be broken.", " Some genes may be broken."));
    });
    const bool third = c.genomes.size() == 3 && !anyReads;       // then the next step asks for the odd one out
    s.openBrief = !anyOpen && copies ? "Is the sequence repeated in the cell, or only in the file?" : third ? "Which of the three genomes is the unusual one?"
      : anyOpen ? "Are the differences real, or are some of them errors in an assembly?" : "Are these the genomes that you wanted to compare?";
    s.open = anyOpen ? readsOpen() : copies ? "Is the sequence repeated in the cell, or only in the file? The read depth can show this." : "Are these the genomes that you wanted to compare? If yes, a tree of shared proteins is the next step.";
  }

  string readsOpen() const {
    return readsQuestion() + (c.genomes.size() == 3 && !anyReads ? " One more question can be answered without reads: which of the three genomes is the unusual one?" : "");
  }
  string readsQuestion() const {
    Texts without;
    for (std::size_t i = 0; i < c.genomes.size(); i++) if (!c.genomeResults[i].reads) without.push_back(string(1, c.genomes[i].label));
    if (without.empty()) return "Are the differences real, or are some of them errors in an assembly?";
    if (anyReads) return "Are the differences real, or are some of them errors in an assembly? Genome " + joined(without) + choose(i64(without.size()), " has", " have") + " no reads, so we can test only a part.";
    return "Are the differences real, or are some of them errors in an assembly? Only reads can test this, and no reads were given.";
  }

  void reads() {
    if (!anyReads) return;
    ChainStep& s = add("reads", 0, "Do the reads agree with the assemblies?");
    s.because = string(allEqual ? "Two equal files can contain the same error. " : "Until now, a difference is only a difference between two files, and a file can contain errors. ") + "The reads are the data from the sequencing machine. So we ask the reads which bases they show.";
    for (std::size_t i = 0; i < c.genomes.size(); i++) if (c.genomeResults[i].reads) {
      const ReadStats& r = *c.genomeResults[i].reads;
      s.seen.push_back({string(1, c.genomes[i].label), many(r.reads, "read") + ". The median depth is " + number(r.kmerDepth) + "x. " + percent(r.seen, 2) + " of the 21-mers of the assembly are in the reads."});
    }
    for (const View& v : views) {
      string out;
      for (const auto& [label, j] : v.p.reads) {
        const i64 n = i64(j.supported) + j.contradicted + j.mixed + j.unclear;
        if (!n) continue;
        Texts parts;
        if (j.contradicted) parts.push_back("the other base at " + withCommas(j.contradicted));
        if (j.mixed + j.unclear) parts.push_back("they cannot decide " + withCommas(i64(j.mixed) + j.unclear));
        out += (out.empty() ? "" : " ") + string("The reads of ") + label + " show the base of " + label + " at " + (j.supported == n ? "all " + many(n, "difference") : withCommas(j.supported) + " of " + many(n, "difference")) + (parts.empty() ? "" : ", " + joined(parts)) + ".";
      }
      s.seen.push_back({v.p.name, !out.empty() ? out : v.equal() ? "There is no difference to test." : !v.open() ? "The genomes do not align, so the reads cannot test a difference." : v.d.variants.empty() ? "There is no SNP and no indel to test." : "These two genomes have no reads."});
    }
    s.means = perPair(views, [](const View& v) -> string {
      if (v.p.reads.empty() || v.d.variants.empty()) return "";
      string out;
      bool tested = false;
      for (const auto& [label, j] : v.p.reads) {
        tested = tested || j.supported;
        if (j.contradicted) out += (out.empty() ? "" : " ") + string("At ") + many(j.contradicted, "place") + " the reads of genome " + label + " do not agree with their own assembly. " + choose(j.contradicted, "This is probably an error", "These are probably errors") + " in assembly " + label + ".";
      }
      if (tested) out += string(out.empty() ? "" : " ") + "Where the reads show the base of their own assembly, a random error is unlikely. A systematic error is still possible, because the assembly was made from such reads.";
      return out;
    });
    if (s.means.empty()) s.means = "The reads can only test differences between genomes that align. Here they show only how well each assembly fits its own reads.";
    s.brief = perPair(views, [&](const View& v) -> string {
      i64 tested = 0, wrong = 0, open = 0;
      for (const auto& [label, j] : v.p.reads) { const i64 unsure = i64(j.mixed) + j.unclear; tested += i64(j.supported) + j.contradicted; wrong += j.contradicted; open += unsure; }
      if (tested + open == 0) return v.equal() ? "There is no difference to test." : v.p.reads.empty() && v.open() ? "These two genomes have no reads." : "The reads have no difference to test.";
      return wrong ? "At " + many(wrong, "place") + " they do not. " + choose(wrong, "This is probably an error", "These are probably errors") + " in an assembly." : !tested ? "The reads cannot decide." : open ? "Yes, but they cannot decide every place." : "Yes, at every difference.";
    });
    s.openBrief = c.genomes.size() == 3 && !allEqual ? "Which of the three genomes is the unusual one?" : allEqual ? "Do both files have the same systematic error?" : "What caused the real differences?";
    s.open = c.genomes.size() == 3 && !allEqual ? "Which of the three genomes is the unusual one?" : allEqual ? "Reads of another technology would be the best test for a systematic error." : "What caused the real differences? Two files and their reads do not show it.";
  }

  void three() {
    if (c.genomes.size() < 3) return;
    ChainStep& s = add("three", 0, "Which genome is the odd one out?");
    if (allEqual) { closedStep(s, "different positions"); return; }
    s.because = "Two genomes show that a base is different, but not in which genome it is unusual. A third genome can show this.";
    s.open = "What caused the differences? The next part lists the possible reasons.";
    s.openBrief = "What caused the differences?";
    if (!c.three) {
      s.seen.push_back({"ABC", "There is no common list of positions, because not all three pairs align."});
      s.means = "3GZ cannot count which genome is the odd one out. Please compare the three pairs with each other.";
      s.brief = "Not counted, because not all three pairs align.";
      return;
    }
    const Three& t = *c.three;
    const i64 all = i64(t.oddA) + t.oddB + t.oddC + t.allDiffer;
    s.seen.push_back({"ABC", many(t.core, "position") + " can be compared in all three genomes. Only these are counted here. " + (all ? "At " + many(all, "position") + " they do not agree. Only A is different at " + withCommas(t.oddA) + ", only B at " + withCommas(t.oddB) + ", only C at " + withCommas(t.oddC) + ", and all three at " + withCommas(t.allDiffer) + "." : "At all of them the three genomes have the same base.")});
    const char odd = oddOne(t);
    s.means = !all ? "No genome is the odd one out in the shared part. The differences are in the DNA that not all three genomes share."
      : odd ? string("Genome ") + odd + " is the odd one out: at more than half of these positions, only " + odd + " is different. " + directionText(t, odd)
      : "No genome is the odd one out, because no genome has more than half of these positions. So we cannot say in which genome a base changed.";
    s.brief = !all ? "None. The shared part is the same in all three genomes." : odd ? string("Genome ") + odd + ". It alone is different at " + withCommas(odd == 'A' ? t.oddA : odd == 'B' ? t.oddB : t.oddC) + " of " + many(all, "position") + "."
      : "None. No genome has more than half of the " + many(all, "position") + ".";
  }

  // The genome that alone has more than half of the positions, or 0.
  static char oddOne(const Three& t) {
    const i64 all = i64(t.oddA) + t.oddB + t.oddC + t.allDiffer;
    for (const auto& [label, n] : {std::pair('A', t.oddA), std::pair('B', t.oddB), std::pair('C', t.oddC)}) if (2 * i64(n) > all) return label;
    return 0;
  }

  // Direction of change. If z separated from the other two first, then a base that only x has most simply changed on the way to x.
  string directionText(const Three& t, char odd) const {
    Texts changed, others;
    for (const auto& [label, n] : {std::pair('A', t.oddA), std::pair('B', t.oddB), std::pair('C', t.oddC)}) if (label != odd) {
      const string name(1, label);
      others.push_back(name);
      if (n) changed.push_back(name + " changed where only " + name + " is different");
    }
    return (changed.empty() ? "" : "If " + string(1, odd) + " separated first, the simplest explanation is that " + joined(changed, ", and ") + ". ")
      + "Where only " + odd + " is different, we cannot say if " + odd + " changed, or the ancestor of " + joined(others) + ". An error in an assembly looks the same.";
  }

  void answer(const string& headline, const std::vector<Reason>& reasons) {
    ChainStep& s = add("answer", 0, "Are these genomes the same, and if not, how different are they, where, and why?");
    s.because = allEqual ? "Level 3 answered this question. The other levels were not needed." : "Each step answered one part of this question. Now we put the answers together.";
    s.seen = seenPairs(views, [](const View& v) { return string(KINDS[v.kind].verdict) + "." + (v.equal() ? "" : v.open() ? " ANI " + similarityText(*v.p.ani) + ", " + alignedText(v) + "." : v.p.aai ? " AAI " + similarityText(*v.p.aai) + "." : ""); });
    s.means = headline;
    if (allEqual) { s.open = string(two ? "Both" : "All") + " files can contain the same error, or miss the same DNA."; return; }
    const auto titles = [&](const char* status) {
      Texts list;
      for (const Reason& r : reasons) if (r.status == status) {
        string title = r.title;                          // inside a sentence: with a small first letter
        title[0] = char(title[0] - 'A' + 'a');
        Texts pairs;
        for (const string& pair : r.who) pairs.push_back(string(1, pair[0]) + " and " + pair[1]);
        list.push_back(title + (r.who.size() == views.size() ? "" : " (" + joined(pairs, ", ") + ")"));
      }
      return list;
    };
    const Texts supported = titles("supported"), possible = titles("possible");
    s.open = "Why are they different? " + (!supported.empty() ? "The data support this, at least for a part of the differences: " + joined(supported, "; ") + ". This is not a proof of the cause."
      : !possible.empty() ? "No reason is clearly supported. Possible reasons: " + joined(possible, "; ") + "." : string("These files do not show a reason."));
  }
};

// ---------------------------------------------------------------- 5. the possible reasons

using Facts = std::vector<Fact>;
struct Case { string status; Facts supports, against, missing; string check; };          // for one pair

// The graph, table or section of the report that shows a fact: the id of its HTML element. The files report/*.js draw them.
namespace see {
constexpr const char *CALLS = "tab-calls", *LANDSCAPE = "tab-landscape", *WINDOWS = "fig-density", *PLACES = "fig-zones", *EFFECTS = "fig-effects", *PROTEINS = "fig-proteins",
  *WORDS = "tab-kmers", *DOTPLOT = "fig-dotplot", *CONTIGS = "tab-partners", *MAP = "fig-map", *EVENTS = "events", *PIECES = "tab-events", *SIZES = "fig-sizes", *LEDGER = "fig-ledger",
  *READS = "fig-evidence", *READ_NUMBERS = "tab-reads", *DEPTH = "tab-contigdepth", *NOWHERE = "";
}

struct ReasonRule { const char *id, *title; Case (*test)(const View&, const Comparison&); };

bool hasReads(const Comparison& c, char label) { return c.genomeResults[std::size_t(label - 'A')].reads.has_value(); }
bool hasWarning(const Comparison& c, const char* code, const View& v) {                 // about the reads of one of the two genomes
  return std::any_of(c.warnings.begin(), c.warnings.end(), [&](const Warning& w) {
    return w.code == code && (w.text.rfind(string("Reads of genome ") + v.p.first + ":", 0) == 0 || w.text.rfind(string("Reads of genome ") + v.p.second + ":", 0) == 0);
  });
}
string notAligned(const View& v) {
  return (v.kind == COPIES ? "A part of the sequence has several copies, without a certain partner." : v.p.blocks ? "Only " + alignedText(v) + "." : "No region aligns.") + " So 3GZ has no list of differences that could test this.";
}

Fact notAlignedFact(const View& v) { return {notAligned(v), v.kind == COPIES ? see::WORDS : see::DOTPLOT}; }

Case assemblyError(const View& v, const Comparison& c) {
  Case out;
  if (!v.open()) return {"not_tested", {}, {}, {notAlignedFact(v)}, "Check each assembly with its own reads."};
  const i64 compared = i64(v.p.total.matches) + v.p.total.mismatches, n = v.differences();
  const string proposal = "Two assemblies of the same cells almost always have an ANI above " + STRAIN + " (" + cite("rodriguez2024") + ").";
  const bool few = *v.p.ani >= R::nearStrain;
  if (n && *v.p.ani >= L::strainAni) out.supports.push_back({"There " + string(choose(n, "is ", "are ")) + many(n, "small difference") + " in " + withCommas(compared) + " aligned bases. " + proposal + " So errors alone could explain a number like this.", see::CALLS});
  else if (n) {
    if (few) out.supports.push_back({"There are only " + withCommas(n) + " small differences. Some of them can be errors, because most assemblies contain a few.", see::CALLS});
    const i64 snps = std::max(1, v.p.total.mismatches);
    out.against.push_back({"There is 1 SNP in " + withCommas((compared + snps / 2) / snps) + " aligned bases. " + proposal + (few ? " This pair is below this value." : " So errors can explain only a small part of these SNPs."), see::LANDSCAPE});
  }
  if (v.runs && double(v.runs) > v.inRuns * double(v.small)) out.supports.push_back({withCommas(v.runs) + " of " + many(v.small, "indel") + " below " + std::to_string(S::largeEvent) + " bases" + choose(v.runs, " is", " are") + " in a run of " + std::to_string(S::homopolymer) + " or more equal bases. Such runs are only " + percent(v.inRuns) + " of the genome. Sequencing machines often count these bases wrongly, but real mutations are also frequent there.", see::PLACES});
  if (n) {
    const bool part = double(v.hard) >= R::smallPart * double(n);
    const string places = " in a repeat, near the end of a contig, or in a run of equal bases. Errors are most frequent there.";
    if (!v.hard) out.against.push_back({"No small difference is" + places, see::PLACES});
    else (part ? out.supports : out.against).push_back({(part ? "" : "Only ") + withCommas(v.hard) + " of " + many(n, "small difference") + choose(v.hard, " is", " are") + places, see::PLACES});
  }
  const int missing = v.whole[0].count + v.whole[1].count, extra = v.only[0].count + v.only[1].count;
  if (missing) out.supports.push_back({many(missing, "whole contig") + choose(missing, " is", " are") + " in one file only. An assembly can miss a small plasmid, or contain a contig that does not belong to the genome.", see::PIECES});
  else if (!n && extra) out.supports.push_back({"No single base is different, but " + many(extra, "piece") + choose(extra, " is", " are") + " in one file only. An assembly can miss a repeat, or contain the same sequence two times.", see::PIECES});
  if (v.turned.count) out.supports.push_back({many(v.turned.count, "block") + choose(v.turned.count, " is", " are") + " inverted or in another place. An assembly that joins two copies of a repeat in a wrong way looks the same.", see::MAP});
  if (!n && !extra && !v.turned.count && v.lacks()) out.supports.push_back({"Only a few bases have no partner. Errors near the end of a contig look the same.", see::LEDGER});
  if (v.p.total.unknownPairs) out.supports.push_back({"At " + many(v.p.total.unknownPairs, "aligned position") + " a file has an unknown letter (N). There the assembly could not decide the base.", see::LEDGER});
  if (v.gapPieces()) out.supports.push_back({many(v.gapPieces(), "piece") + choose(v.gapPieces(), " stands", " stand") + " at a gap in an assembly (" + std::to_string(S::unknownRun) + " or more unknown letters). We do not count " + choose(v.gapPieces(), "it as a difference.", "them as differences."), see::LEDGER});
  if (moreSilent(v)) out.against.push_back({percent(double(v.silent) / double(v.coding)) + " of the SNPs in genes keep the amino acid. By chance it would be about " + percent(v.silentByChance, 0) + ". Errors do not know the genetic code.", see::EFFECTS});
  bool contradicted = false;
  for (const auto& [label, j] : v.p.reads) {
    const i64 tested = i64(j.supported) + j.contradicted + j.mixed + j.unclear;
    if (!tested) continue;
    if (j.contradicted) { contradicted = true; out.supports.push_back({"At " + withCommas(j.contradicted) + " of " + many(tested, "difference") + " the reads of genome " + label + " show the other base, not the base of their own assembly.", see::READS}); }
    if (j.supported) out.against.push_back({"At " + withCommas(j.supported) + " of " + many(tested, "difference") + " the reads of genome " + string(1, label) + " show the base of their own assembly.", see::READS});
  }
  Texts without;
  for (const char label : {v.p.first, v.p.second}) if (!hasReads(c, label)) without.push_back(string(1, label));
  if (!without.empty()) out.missing.push_back({(without.size() == 2 ? string("There are no reads of these two genomes.") : "There are no reads of genome " + without[0] + ".") + " Without reads, no single difference is confirmed.", see::NOWHERE});
  if (without.size() < 2) out.missing.push_back({"Reads can repeat the systematic errors of their own technology.", see::NOWHERE});
  out.status = contradicted ? "supported" : v.confirmed() ? "unlikely" : few || !n ? "possible" : "unlikely";
  out.check = without.empty() ? "Check the differences with reads of a second technology." : "Give 3GZ the FASTQ files of the same samples. Reads of two technologies are the best test.";
  return out;
}

Case assemblyChoice(const View& v, const Comparison&) {
  Case out;
  out.check = "Rotate both genomes to the same start, for example the gene dnaA, and compare them again.";
  if (v.cut()) return {"supported", {{"Every base has an equal partner, in the same order. Only the contigs end at other places.", see::CONTIGS}}, {}, {}, "Compare the ends of the contigs with long reads."};
  if (v.kind == SAME) return {"supported", {{"The sequences are the same if we ignore the start point, the strand and the order of the contigs.", see::DOTPLOT}}, {}, {}, out.check};
  if (!v.open()) return {"not_tested", {}, {}, {notAlignedFact(v)}, out.check};
  const string layout = Chain::layoutText(v);
  std::set<int> usedA, usedB;                            // contigs that hold aligned sequence
  for (const Block& x : v.d.blocks) { usedA.insert(x.contigA); usedB.insert(x.contigB); }
  const std::size_t contigsA = usedA.size(), contigsB = usedB.size();
  if (!layout.empty()) out.supports.push_back({layout.substr(1), see::DOTPLOT});
  else out.against.push_back({"We found no other start point and no other strand for the main contigs.", see::DOTPLOT});
  if (v.edge.count) out.supports.push_back({many(v.edge.count, "piece") + " without a partner" + choose(v.edge.count, " is", " are") + " at the end of a contig (" + many(v.edge.bases, "base") + ").", see::PIECES});
  if (contigsA != contigsB) out.supports.push_back({"The aligned sequence is in " + many(i64(contigsA), "contig") + " of genome " + v.p.first + ", and in " + many(i64(contigsB), "contig") + " of genome " + v.p.second + ".", see::CONTIGS});
  if (v.p.total.mismatches) out.against.push_back({"There " + string(choose(v.p.total.mismatches, "is ", "are ")) + many(v.p.total.mismatches, "SNP") + ". A choice like this does not change a base, so it cannot explain them.", see::LANDSCAPE});
  out.status = !layout.empty() ? "supported" : v.edge.count || contigsA != contigsB ? "possible" : "unlikely";
  if (out.status == "possible") out.missing.push_back({"A FASTA file does not show how the contigs are connected.", see::NOWHERE});
  return out;
}

Case repeatCopies(const View& v, const Comparison&) {
  Case out;
  out.check = "Compare the read depth of the repeat with the depth of the whole genome. Long reads that are longer than the repeat are the best test.";
  if (v.kind == COPIES) return {"supported", {{copiesText(v), see::WORDS}}, {}, {{"3GZ cannot say if the copies are in the cell or only in the file.", see::NOWHERE}}, "Look for the same contig two times in the file. " + out.check};
  if (!v.open()) return {"not_tested", {}, {}, {notAlignedFact(v)}, out.check};
  Tally copies;
  int all = 0, longest = 0;
  for (const Piece& x : v.pieces) if (x.unknown < 0.5) { all++; if (x.copy()) { copies.add(x.length); longest = std::max(longest, x.length); } }
  if (copies.count) {
    out.supports.push_back({withCommas(copies.count) + " of " + many(all, "extra piece") + " (" + many(copies.bases, "base") + ")" + choose(copies.count, " is", " are") + " also in the other genome, but at another place (" + number(100 * S::copyShare) + "% or more of the 21-mers). The longest one has " + many(longest, "base") + ".", see::PIECES});
    if (longest < R::mobileShort) out.against.push_back({"These pieces are shorter than most mobile elements and genes.", see::SIZES});
    out.missing.push_back({"A mobile element, a piece that moved, and a repeat that the assembly joined into one copy look the same here.", see::NOWHERE});
  } else out.against.push_back({all ? (all == 1 ? string("The extra piece has") : "None of the " + many(all, "extra piece") + " has") + (all == 1 ? " no copy" : " a copy") + " at another place in the other genome." : "There is no extra piece of " + std::to_string(S::largeEvent) + " bases or more.", all ? see::PIECES : see::EVENTS});
  out.status = longest >= R::mobileShort ? "supported" : copies.count ? "possible" : "unlikely";
  return out;
}

Case mobileElement(const View& v, const Comparison&) {
  Case out;
  out.check = "Search these pieces in the ISfinder database, and look for a transposase gene.";
  if (!v.open()) return {"not_tested", {}, {}, {notAlignedFact(v)}, out.check};
  const string range = withCommas(R::mobileShort) + " to " + withCommas(R::mobileLong) + " bases";
  int size = 0, again = 0, best = 0;
  std::map<std::pair<int, int>, int> families;
  for (const Piece& x : v.pieces) if (x.mobileSize()) { size++; if (x.again()) { again++; best = std::max(best, ++families[{x.side, x.family}]); } }
  if (!size) return {"unlikely", {}, {{"No extra piece has " + range + ", the usual size of an insertion sequence (" + cite("mahillon1998") + ").", v.pieces.empty() ? see::EVENTS : see::SIZES}}, {}, out.check};
  out.supports.push_back({many(size, "extra piece") + choose(size, " has ", " have ") + range + ", the usual size of an insertion sequence (" + cite("mahillon1998") + ").", see::SIZES});
  if (again) out.supports.push_back({(size == 1 ? string("It") : again == size ? string("All of them") : withCommas(again) + " of them") + choose(again, " occurs", " occur") + " again in the same genome.", see::PIECES});
  else out.against.push_back({string(choose(size, "It does not occur", "None of them occurs")) + " again in the same genome. Insertion sequences often have several copies.", see::PIECES});
  if (best > 1) out.supports.push_back({"One of these sequences is an extra piece at " + std::to_string(best) + " different places. This is what a mobile element does.", see::PIECES});
  out.missing.push_back({"3GZ does not know what the genes do, so it did not look for a transposase.", see::NOWHERE});
  out.status = best > 1 ? "supported" : "possible";
  return out;
}

Case plasmidOrPhage(const View& v, const Comparison& c) {
  Case out;
  out.check = "Annotate the pieces, and look for plasmid genes, phage genes and an integrase. A third, more distant genome can show if a piece was gained or lost.";
  if (!v.open()) return {"not_tested", {}, {}, {notAlignedFact(v)}, out.check};
  Tally whole, large;
  int genes = 0;
  const Piece* longest = nullptr;
  for (const Piece& x : v.pieces) {
    if (x.unknown >= 0.5 || x.copy()) continue;
    if (x.whole) whole.add(x.length); else if (x.length >= R::largePiece) large.add(x.length); else continue;
    genes += x.genes;
    if (!longest || x.length > longest->length) longest = &x;
  }
  if (!longest && !v.facingLarge.count) return {"unlikely", {}, {{"No whole contig, and no piece of " + withCommas(R::largePiece) + " bases or more, is in one genome only, without a copy in the other one.", v.pieces.empty() ? see::EVENTS : see::PIECES}}, {}, out.check};
  if (whole.count) out.supports.push_back({many(whole.count, "whole contig") + choose(whole.count, " has", " have") + " no partner in the other genome (" + many(whole.bases, "base") + ").", see::PIECES});
  if (large.count) out.supports.push_back({many(large.count, "piece") + " of " + withCommas(R::largePiece) + " bases or more" + choose(large.count, " is", " are") + " in one genome only (" + many(large.bases, "base") + ", with " + many(genes, "predicted gene") + ").", see::PIECES});
  if (v.facingLarge.count) out.supports.push_back({"At " + many(v.facingLarge.count, "place") + " the two genomes have different DNA over " + withCommas(R::largePiece) + " bases or more. One piece can have replaced the other.", see::PIECES});
  if (longest) {
    const Genome& home = longest->side ? v.b : v.a;
    int gc = 0, known = 0;
    for (int p = longest->start; p < longest->start + longest->length; p++) if (home.seq[std::size_t(p)] < 4) { known++; gc += home.seq[std::size_t(p)] == 1 || home.seq[std::size_t(p)] == 2; }
    if (known && home.known) {
      const double own = 100 * double(gc) / known, all = 100 * double(home.count[1] + home.count[2]) / home.known;
      (std::abs(own - all) > R::gcGap ? out.supports : out.against).push_back({(whole.count + large.count == 1 ? string("This piece has") : "The longest one has " + many(longest->length, "base") + " and") + " a GC content of " + fixed(own, 1) + "%. Its whole genome has " + fixed(all, 1) + "%.", see::PIECES});
    }
  }
  for (const Piece& x : v.pieces) if (x.whole) {         // a plasmid often has more copies in each cell than the chromosome
    const Genome& g = x.side ? v.b : v.a;
    const auto& r = c.genomeResults[std::size_t(g.label - 'A')].reads;
    const std::size_t contig = std::size_t(g.contigAt(x.start));
    if (!r || contig >= r->contigDepth.size() || !r->contigDepth[contig] || r->kmerDepth <= 0) continue;
    const double ratio = *r->contigDepth[contig] / r->kmerDepth;
    if (ratio >= R::deeper) { out.supports.push_back({"The reads cover a whole contig of genome " + string(1, g.label) + " " + fixed(ratio, 1) + " times deeper than the genome. A plasmid can have several copies in each cell.", g.contigs.size() > 1 ? see::DEPTH : see::READ_NUMBERS}); break; }
  }
  out.missing.push_back({"3GZ does not know what the genes do. A FASTA file does not say if a contig is a plasmid, and two genomes do not show if a piece was gained or lost.", see::NOWHERE});
  out.status = "possible";
  return out;
}

Case recombination(const View& v, const Comparison&) {
  Case out;
  out.check = "Compare more genomes of the species with a recombination tool, for example Gubbins (" + cite("croucher2015") + ") or ClonalFrameML.";
  if (!v.open()) return {"not_tested", {}, {}, {notAlignedFact(v)}, out.check};
  if (!v.p.total.mismatches) return {"unlikely", {}, {{"There is no SNP. DNA from another strain usually brings many SNPs.", see::LANDSCAPE}}, {}, out.check};
  if (!v.spread.testable) return {"not_tested", {}, {}, {{many(v.spread.snps, "SNP") + " in " + many(v.spread.windows, "window") + " are too few to test for clusters (we need " + std::to_string(R::fewest) + " of each).", see::LANDSCAPE}}, out.check};
  if (v.kind == DISTANT) return {"not_tested", {}, {}, {{"Below " + number(L::lettersAni) + "% identity, genes with slow and fast change make strong clusters without recombination.", see::WINDOWS}}, out.check};
  const Spread& s = v.spread;
  const double part = double(s.inDense) / double(s.snps), windows = double(s.dense) / s.windows;
  if (!s.dense) return {"unlikely", {}, {{"No window has more SNPs than chance allows (" + std::to_string(s.limit) + " or more in " + withCommas(v.p.windows.size) + " bases).", see::WINDOWS}}, {{"DNA from a very similar strain leaves no trace.", see::NOWHERE}}, out.check};
  int hard = 0;                                          // SNPs in repeats inside the dense windows: a wrong partner makes the same picture
  for (const Variant& x : v.d.variants) if (x.type == SNP && x.zone & REPEAT) {
    const std::size_t contig = std::size_t(v.a.contigAt(x.a)), w = std::size_t(v.p.windows.offsets[contig] + (x.a - v.a.contigs[contig].start) / v.p.windows.size);
    hard += v.p.windows.aligned[w] >= R::halfWindow && v.p.windows.snps[w] >= s.limit;
  }
  out.supports.push_back({many(s.dense, "window") + " of " + withCommas(v.p.windows.size) + " bases" + choose(s.dense, " has ", " have ") + std::to_string(s.limit) + " SNPs or more. Chance alone would give fewer than " + number(R::byChance) + " such windows.", see::WINDOWS});
  (part >= 0.5 ? out.supports : out.against).push_back({"These windows are " + percent(windows) + " of all windows, and they hold " + percent(part) + " of the SNPs.", see::WINDOWS});
  if (hard) out.against.push_back({withCommas(hard) + " of the " + many(s.inDense, "SNP") + " in these windows" + choose(hard, " is", " are") + " in repeats. A wrong partner in a repeat makes the same picture.", see::PLACES});
  out.missing.push_back({"Genes that change faster than others also make clusters. Two or three genomes cannot separate the two reasons.", see::NOWHERE});
  const bool strong = part >= 0.5 && windows <= R::smallPart && 2 * i64(hard) < s.inDense;
  out.status = 2 * i64(hard) >= s.inDense ? "unlikely" : strong ? "supported" : "possible";
  return out;
}

Case mutation(const View& v, const Comparison&) {
  Case out;
  out.check = "Build a tree with more genomes of the species, after the dense regions are removed.";
  if (!v.open() && v.kind == COPIES) return {"not_tested", {}, {}, {notAlignedFact(v)}, out.check};
  if (!v.open()) {
    if (v.p.aai && v.p.proteinShare >= R::fewProteins) return {"possible", {{many(v.p.proteinPairs, "pair") + " of predicted proteins still match, with a mean identity of " + similarityText(*v.p.aai) + ". So a common ancestor and a long time of change can explain this pair.", see::PROTEINS}}, {}, {notAlignedFact(v)}, "Build a tree from shared proteins, with more genomes."};
    return {"not_tested", {}, {}, {notAlignedFact(v)}, "Build a tree from shared proteins, with more genomes."};
  }
  const i64 snps = v.p.total.mismatches;
  if (!snps) return {"unlikely", {}, {{"There is no SNP between these two genomes.", see::LANDSCAPE}}, {}, out.check};
  out.missing.push_back({"The number of SNPs gives no date, because the speed of change is different in different species.", see::NOWHERE});
  if (!v.spread.testable) {
    out.supports.push_back({snps == 1 ? string("There is only 1 SNP. One mutation can explain it.") : "There are only " + withCommas(snps) + " SNPs. Single mutations can explain such a small number.", see::CALLS});
    out.missing.push_back({"There are too few SNPs or windows to test how the SNPs are spread.", see::NOWHERE});
    out.status = "possible";
    return out;
  }
  const Spread& s = v.spread;
  const double outside = double(s.snps - s.inDense) / double(s.snps);
  if (!s.dense) out.supports.push_back({"No window has more SNPs than chance allows. Single mutations at equal speed give this picture.", see::WINDOWS});
  else if (outside > 0) out.supports.push_back({percent(outside) + " of the SNPs are outside of the windows with more SNPs than chance allows. Single mutations can explain these SNPs.", see::WINDOWS});
  if (moreSilent(v)) out.supports.push_back({percent(double(v.silent) / double(v.coding)) + " of the SNPs in genes keep the amino acid (by chance: about " + percent(v.silentByChance, 0) + "). This is usual if mutations add up over time and selection removes the harmful ones.", see::EFFECTS});
  if (s.dense) out.against.push_back({percent(1 - outside) + " of the SNPs are in windows with more SNPs than chance allows. Single mutations at equal speed do not explain them.", see::WINDOWS});
  // A few scattered SNPs can also be errors. So "supported" needs a sign that the SNPs are real.
  const bool real = *v.p.ani < R::nearStrain || moreSilent(v) || v.confirmed();
  if (!real) out.missing.push_back({"The number of SNPs is so small that they can also be errors in an assembly.", see::NOWHERE});
  out.status = outside >= 0.5 && real ? "supported" : "possible";
  return out;
}

Case contamination(const View& v, const Comparison& c) {
  Case out;
  out.check = "Search the contigs without a partner with BLAST, and compare their read depth and GC content with the rest.";
  const bool wrongReads = hasWarning(c, "reads_do_not_fit", v), swapped = hasWarning(c, "swapped_reads", v);
  if (wrongReads) out.supports.push_back({"A part of an assembly is not in its own reads. So these reads can come from another sample.", see::READ_NUMBERS});
  if (swapped) out.supports.push_back({"At most differences, the reads of one genome show the bases of the other one. So the read files may be swapped.", see::READS});
  if (!v.open() && v.kind == COPIES) return {wrongReads || swapped ? "supported" : "not_tested", out.supports, {}, {notAlignedFact(v)}, out.check};
  if (!v.open()) {
    out.supports.push_back({"Most of both genomes has no partner. A wrong file looks the same.", see::DOTPLOT});
    if (v.p.aai && v.p.proteinShare >= R::fewProteins) out.against.push_back({percent(v.p.proteinShare) + " of the proteins have a partner, so the genomes are related.", see::PROTEINS});
    out.check = "Compare the names in the two files with the names that you expected.";
    out.status = wrongReads || swapped ? "supported" : "possible";
    return out;
  }
  Tally whole;
  for (const Piece& x : v.pieces) if (x.whole && !x.copy()) whole.add(x.length);
  if (whole.count) { out.supports.push_back({many(whole.count, "whole contig") + choose(whole.count, " has", " have") + " no partner (" + many(whole.bases, "base") + "). DNA from another organism is usually in contigs of its own.", see::PIECES}); out.missing.push_back({"A plasmid looks the same in a FASTA file.", see::NOWHERE}); }
  else out.against.push_back({"Every contig has a partner in the other genome. DNA from another organism is usually in contigs of its own.", see::CONTIGS});
  i64 mixed = 0;
  for (const auto& [label, j] : v.p.reads) mixed += j.mixed;
  if (mixed) out.supports.push_back({"At " + many(mixed, "place") + " the reads show both bases. A mixture of two strains can do this, but also a repeat.", see::READS});
  if (v.p.reads.size() < 2) out.missing.push_back({"Without reads for both genomes, a mixture of two strains cannot be seen.", see::NOWHERE});
  out.status = wrongReads || swapped ? "supported" : whole.count || mixed ? "possible" : "unlikely";
  return out;
}

constexpr ReasonRule REASONS[] = {
  {"mutation", "Slow change by single mutations", mutation},
  {"recombination", "Recombination with another strain", recombination},
  {"plasmid_phage", "A plasmid or a prophage, gained or lost", plasmidOrPhage},
  {"mobile_element", "An insertion sequence or another mobile element", mobileElement},
  {"repeat_copies", "Another number of copies of a repeat", repeatCopies},
  {"assembly_error", "Errors in an assembly or in the reads", assemblyError},
  {"assembly_choice", "Choices of the assembly: start point, strand, contigs", assemblyChoice},
  {"contamination", "Contamination, or mixed files", contamination}};

std::vector<Reason> reasonsOf(const Views& views, const Comparison& c) {
  std::vector<Reason> out;
  for (const char* status : {"supported", "possible", "unlikely", "not_tested"})
    for (const ReasonRule& rule : REASONS) {
      Reason r{rule.id, rule.title, {}, status, {}, {}, {}, ""};
      std::vector<std::pair<const View*, Case>> cases;
      for (const View& v : views) {
        if (v.kind == IDENTICAL || (v.kind == SAME && rule.test != assemblyChoice)) continue;       // no difference, so no reason
        Case one = rule.test(v, c);
        if (one.status == status) cases.push_back({&v, std::move(one)});
      }
      if (cases.empty()) continue;
      // The same fact about several pairs stands once. A fact begins with the names of its pairs, but not if it is true for all pairs of this entry.
      const auto collect = [&](Facts Case::*list, Facts& to) {
        std::vector<Said> all;
        std::size_t longest = 0;
        for (const auto& [v, one] : cases) longest = std::max(longest, (one.*list).size());
        for (std::size_t i = 0; i < longest; i++) for (const auto& [v, one] : cases)      // first the first fact of each pair, then the second ...
          if (i < (one.*list).size()) all.push_back({(one.*list)[i].text, {v->names()}, (one.*list)[i].see});
        for (const Said& x : together(all)) to.push_back({(x.names.size() == cases.size() && !x.differ ? "" : joined(x.names, ", ") + ": ") + x.text, x.see});
      };
      for (const auto& [v, one] : cases) r.who.push_back(v->p.name);
      collect(&Case::supports, r.supports); collect(&Case::against, r.against); collect(&Case::missing, r.missing);
      Texts checks;
      for (const auto& [v, one] : cases) if (std::find(checks.begin(), checks.end(), one.check) == checks.end()) checks.push_back(one.check);
      for (const string& check : checks) r.check += (r.check.empty() ? "" : " ") + check;
      out.push_back(std::move(r));
    }
  return out;
}

// ---------------------------------------------------------------- 6. what we cannot be sure about

std::vector<Unsure> unsureOf(const Views& views, const Comparison& c, bool allEqual) {
  std::vector<Unsure> out;
  Texts without;
  for (std::size_t i = 0; i < c.genomes.size(); i++) if (!c.genomeResults[i].reads) without.push_back(string(1, c.genomes[i].label));
  const bool anyOpen = std::any_of(views.begin(), views.end(), [](const View& v) { return v.open() && v.differences() + v.events() > 0; });
  if (without.size() == c.genomes.size()) out.push_back(allEqual ? Unsure{"Are the assemblies correct?", "No reads were given. The files agree, but they could contain the same error."}
    : anyOpen ? Unsure{"Real differences or assembly errors?", "No reads were given. Some of the differences may be errors in an assembly. The FASTQ files of the same samples can test them."}
    : Unsure{"Are the assemblies correct?", "No reads were given, so 3GZ cannot test the assemblies."});
  else if (!without.empty()) out.push_back({"Genome " + joined(without) + choose(i64(without.size()), " has", " have") + " no reads.", "The reads can only test the bases of their own genome."});
  // The same kind of doubt for several pairs is one entry.
  // same = the last words of each part, if they are the same for all pairs. Then they stand once: "3 of 9 (A and B) and 5 of 8 (A and C) small differences".
  const auto collect = [&](const string& title, auto&& textOf, const string& end, const string& same = "") {
    std::vector<std::pair<string, string>> parts;        // the text, and the names of the pair
    for (const View& v : views) if (const string text = textOf(v); !text.empty()) parts.push_back({text, views.size() == 1 ? "" : " (" + v.names() + ")"});
    if (parts.empty()) return;
    const bool once = parts.size() > 1 && !same.empty() && std::all_of(parts.begin(), parts.end(), [&](const auto& x) { return x.first.size() > same.size() && x.first.compare(x.first.size() - same.size(), same.size(), same) == 0; });
    Texts all;
    for (const auto& [text, names] : parts) all.push_back((once ? text.substr(0, text.size() - same.size()) : text) + names);
    const bool lists = std::any_of(parts.begin(), parts.end(), [](const auto& x) { return x.first.find(" and ") != string::npos; });       // "and" is already inside a part
    out.push_back({title, capital(joined(all, lists && !once ? "; " : " and ")) + (once ? same : "") + end});
  };
  for (const Genome& g : c.genomes) {
    const auto judged = [&](const View& v) -> const Judged* { const auto it = v.p.reads.find(g.label); return it == v.p.reads.end() ? nullptr : &it->second; };
    const auto tested = [](const Judged& j) { return i64(j.supported) + j.contradicted + j.mixed + j.unclear; };
    const string label(1, g.label);
    collect("Probable errors in assembly " + label + ".", [&](const View& v) { const Judged* j = judged(v); return j && j->contradicted ? withCommas(j->contradicted) + " of " + many(tested(*j), "SNP") + " and indels" : string(); }, ": here the reads of genome " + label + " do not agree with their own assembly.");
    collect("Places that the reads of genome " + label + " cannot decide.", [&](const View& v) { const Judged* j = judged(v); return j && j->mixed + j->unclear ? withCommas(i64(j->mixed) + j->unclear) + " of " + many(tested(*j), "SNP") + " and indels" : string(); }, ": the reads show both bases, or too few reads belong only to this place.");
  }
  collect("Difficult places.", [](const View& v) { return v.open() && v.hard ? withCommas(v.hard) + " of " + many(v.differences(), "small difference") : string(); }, " are in repeats, near the end of a contig, or in a run of equal bases. Errors are more likely there.", " small differences");
  collect("The part that does not align.", [](const View& v) { return v.open() && v.low < R::nearlyAll ? percent(1 - v.p.afA) + " of genome " + v.p.first + " and " + percent(1 - v.p.afB) + " of genome " + v.p.second : string(); }, " do not align. The ANI and the SNPs say nothing about this DNA.");
  const auto gaps = [&](const Genome& g) { return c.genomeResults[std::size_t(g.label - 'A')].gaps; };
  for (const Genome& g : c.genomes) {
    if (g.unknown) out.push_back({"Genome " + string(1, g.label) + " has " + many(g.unknown, "unknown letter") + " (N).", "A difference at these places cannot be seen." + (gaps(g) ? " " + many(gaps(g), "gap") + " of the assembly" + choose(gaps(g), " has ", " have ") + std::to_string(S::unknownRun) + " or more of them in a row. A piece without a partner at such a gap is not counted as a difference." : string())});
    if (g.contigs.size() > 1) out.push_back({"Genome " + string(1, g.label) + " has " + many(i64(g.contigs.size()), "contig") + ".", "A FASTA file does not say how they are connected, or if one of them is a plasmid."});
  }
  Texts hidden;                                          // for each pair: predicted proteins without a partner at a gap
  for (const View& v : views) {
    Texts parts;
    for (const int side : {0, 1}) if (const int n = v.gaps(side).proteins) parts.push_back(withCommas(n) + " of genome " + v.letter(side));
    if (!parts.empty()) hidden.push_back(joined(parts) + (views.size() == 1 ? "" : " (" + v.names() + ")"));
  }
  if (!hidden.empty()) out.push_back({"Genes at gaps in an assembly.", "Some predicted proteins have no partner, but their genes touch a gap in an assembly: " + joined(hidden, "; ") + ". So a partner may exist."});
  bool sameFile = false;
  for (const View& v : views) sameFile = sameFile || (v.kind == IDENTICAL && v.a.file == v.b.file);
  if (sameFile) out.push_back({"Two different files?", "Two of the files have the same name and the same content. Did you choose the same file twice?"});
  if (std::any_of(views.begin(), views.end(), [](const View& v) { return v.kind >= ALMOST_PART && v.kind <= DISTANT; }))
    out.push_back({"The limits.", "The limits for a species (" + SPECIES_ZONE + ") and for a strain (" + STRAIN + ") are conventions. Near a limit, the name can change, but the numbers do not."});
  if (!allEqual) out.push_back({"The cause.", c.genomes.size() == 2 ? "Two FASTA files show what is different. They do not show why, or which genome changed." : "FASTA files show what is different. They do not show why. A third genome shows the direction of a change only in some cases."});
  return out;
}

// Two to four sentences with the most important numbers.
Texts sentencesOf(const Views& views, const Comparison& c) {
  Texts out;
  for (const View& v : views) {
    const string who = views.size() == 1 ? "" : v.names() + ": ";
    if (v.kind == IDENTICAL) out.push_back(who + "all " + many(v.a.known, "base") + " are the same.");
    else if (v.kind == SAME) out.push_back(who + "all " + many(v.a.known, "base") + " are the same" + (v.cut() ? ". Only the contigs end at other places." : ", if we ignore the start point, the strand and the order of the contigs."));
    else if (v.kind == FAR && !v.p.blocks) out.push_back(who + "no region aligns. " + aaiText(v));
    else if (v.kind == FAR) out.push_back(who + "only " + percent(v.p.afA) + " of " + v.p.first + " and " + percent(v.p.afB) + " of " + v.p.second + " align. " + aaiText(v));
    else if (v.kind == COPIES) out.push_back(who + copiesText(v));
    else out.push_back(who + "the ANI is " + similarityText(*v.p.ani) + ", and " + percent(v.p.afA) + " of " + v.p.first + " and " + percent(v.p.afB) + " of " + v.p.second + " align. There " + (v.p.total.mismatches == 1 ? "is " : "are ") + countsOf(v) + "." + restText(v));
    out.back() = capital(out.back());
  }
  if (views.size() == 1) {
    const View& v = views[0];
    if (v.kind == COPIES) out.push_back("The copies can be in the cell, or only in the file. The FASTA files cannot show this.");
    else if (v.open()) out.push_back(limitText(v, "The ANI"));
    else if (v.kind == FAR) out.push_back(aaiLimitText(v));
    if (!v.p.reads.empty()) {
      i64 wrong = 0;
      Texts who;
      for (const auto& [label, j] : v.p.reads) { wrong += j.contradicted; who.push_back(string(1, label)); }
      if (!v.d.variants.empty()) out.push_back("The reads of " + string(who.size() > 1 ? "genomes " : "genome ") + joined(who) + (wrong ? " show that " + many(wrong, "difference") + choose(wrong, " is probably an error", " are probably errors") + " in an assembly." : " contradict none of the differences."));
    } else if (v.equal()) out.push_back("No reads were given, so 3GZ cannot test if both files contain the same error.");
    return out;
  }
  if (c.three) {
    const Three& t = *c.three;
    const i64 all = i64(t.oddA) + t.oddB + t.oddC + t.allDiffer;
    const char odd = Chain::oddOne(t);
    if (all && odd) out.push_back(string("Genome ") + odd + " is the odd one out: at " + withCommas(odd == 'A' ? t.oddA : odd == 'B' ? t.oddB : t.oddC) + " of the " + many(all, "position") + " where the three genomes do not agree, only genome " + odd + " is different.");
    else if (all) out.push_back("No genome is the odd one out at the " + many(all, "position") + " where the three genomes do not agree.");
  }
  return out;
}

}  // namespace

std::string similarityText(double percent) {
  if (percent >= 100) return "100%";
  int digits = 2;
  for (const double limit : {100.0, L::strainAni, R::nearStrain, R::speciesHigh, L::speciesAni, L::lettersAni, L::minAni})
    while (digits < 9 && percent < limit && fixed(percent, digits) == fixed(limit, digits)) digits++;
  return fixed(percent, digits) + "%";
}

Conclusion conclude(const Comparison& c) {
  Views views;
  views.reserve(c.pairs.size());
  for (std::size_t i = 0; i < c.pairs.size(); i++) {
    const PairResult& p = c.pairs[i];
    views.emplace_back(p, c.details[i], c.genomeOf(p.first), c.genomeOf(p.second));
    View& v = views.back();
    classify(v);
    if (!v.open()) continue;
    for (const Variant& x : v.d.variants) {
      if (x.zone & GAP) continue;                        // not a known difference
      v.changes++; v.inGenes += x.effect != OUTSIDE;
      if (x.type != SNP && x.length >= S::largeEvent) continue;
      v.hard += (x.zone & ~CLUSTER) != 0; v.runs += (x.zone & HOMOPOLYMER) != 0; v.inRepeats += (x.zone & REPEAT) != 0; v.atEnds += (x.zone & CONTIG_END) != 0;
    }
    for (const Block& x : v.d.blocks) v.rearranged += x.inverted || x.moved;
    findPieces(v);
    countGenes(v, c);
    v.spread = spreadOf(p.windows);
    silentSnps(v, c);
  }
  walkGenomes(views, c.genomes);

  Conclusion out;
  out.headline = views.size() == 1 ? pairSentence(views[0]) : headlineOfThree(views);
  out.groups = groupsOf(views, c.genomes.size());
  Sure weakest{0, ""};
  Texts who;                                             // the pairs with the weakest answer decide
  for (const View& v : views) {
    const Sure one = sureOf(v);
    if (one.rank > weakest.rank || weakest.why.empty()) { weakest = one; who = {v.names()}; } else if (one.why == weakest.why) who.push_back(v.names());
  }
  if (who.size() < views.size()) weakest.why = joined(who, ", ") + ": " + weakest.why;
  if (std::count_if(views.begin(), views.end(), close) == 2) weakest = {2, "Two pairs are almost identical, but the third pair is not. So a limit cannot make groups here."};
  if (views.size() == 3 && speciesConflict(views)) weakest = {2, "The three pairs do not lie on the same side of the species limit (" + SPECIES_ZONE + "). A limit cannot make groups here."};
  static constexpr const char* CERTAINTY[] = {"sure", "likely", "open"};
  out.certainty = CERTAINTY[weakest.rank]; out.certaintyWhy = weakest.why;
  out.sentences = sentencesOf(views, c);
  for (const View& v : views) out.pairs.push_back({v.p.name, KINDS[v.kind].code, KINDS[v.kind].verdict, verdictWords(v), v.small, v.events()});
  out.reasons = reasonsOf(views, c);

  Chain chain(c, views);
  chain.size(); chain.kmers(); chain.synteny(); chain.landscape(); chain.events(); chain.letters(); chain.proteins(); chain.reads(); chain.three();
  chain.answer(out.headline, out.reasons);
  out.chain = std::move(chain.steps);
  out.unsure = unsureOf(views, c, chain.allEqual);
  return out;
}

std::string conclusionJson(const Conclusion& x) {
  Json json;
  json.open('{').field("headline", x.headline).field("certainty", x.certainty).field("certaintyWhy", x.certaintyWhy).field("sentences", x.sentences);
  json.key("groups").open('[');
  for (const string& group : x.groups) { json.open('['); for (const char label : group) json.value(string(1, label)); json.close(); }
  json.close().key("pairs").open('{');
  for (const PairVerdict& p : x.pairs) json.key(p.name).open('{').field("code", p.code).field("verdict", p.verdict).field("words", p.words).close();
  json.close().key("chain").open('[');
  for (const ChainStep& s : x.chain) {
    json.open('{').field("id", s.id).key("level");
    if (s.level) json.value(s.level); else json.null();
    json.field("needed", s.needed).field("question", s.question).field("because", s.because).key("seen").open('[');
    for (const Seen& seen : s.seen) json.open('{').field("who", seen.who).field("text", seen.text).close();
    json.close().field("means", s.means).field("open", s.open);
    if (s.id != "answer") json.field("brief", s.brief).field("openBrief", s.openBrief);
    json.close();
  }
  json.close().key("reasons").open('[');
  for (const Reason& r : x.reasons) {
    json.open('{').field("id", r.id).field("title", r.title).field("who", r.who).field("status", r.status);
    const std::pair<const char*, const std::vector<Fact>*> lists[] = {{"supports", &r.supports}, {"against", &r.against}, {"missing", &r.missing}};
    for (const auto& [name, facts] : lists) {
      json.key(name).open('[');
      for (const Fact& f : *facts) json.value(f.text);
      json.close();
    }
    json.field("check", r.check).key("see").open('{');   // the same three lists again: for each fact, the graph or table that shows it, or null
    for (const auto& [name, facts] : lists) {
      json.key(name).open('[');
      for (const Fact& f : *facts) if (f.see.empty()) json.null(); else json.value(f.see);
      json.close();
    }
    json.close().close();
  }
  json.close().key("unsure").open('[');
  for (const Unsure& u : x.unsure) json.open('{').field("title", u.title).field("text", u.text).close();
  json.close().close();
  return json.take();
}

}  // namespace gz
