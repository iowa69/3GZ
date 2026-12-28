// compare.cpp - runs all levels and collects the numbers. It draws nothing.
#include <algorithm>
#include <charconv>
#include <numeric>
#include <set>

#include "conclusion.hpp"
#include "engine.hpp"

namespace gz {
namespace {

constexpr int PAIRS[3][2] = {{0, 1}, {0, 2}, {1, 2}};
constexpr int WINDOW = 1000;                             // bp, for the landscape along the genome

std::string labelOf(std::size_t genome) { return std::string(1, char('A' + genome)); }
std::size_t pairCount(std::size_t genomes) { return genomes == 3 ? 3 : 1; }

// The files of each genome, with their names for the user: the assembly first, then the reads.
std::vector<std::vector<SourceFile>> filesOf(const std::vector<Input>& inputs) {
  std::vector<std::filesystem::path> paths;
  for (const Input& input : inputs) { paths.push_back(input.fasta); paths.insert(paths.end(), input.reads.begin(), input.reads.end()); }
  const std::vector<std::string> names = shownNames(paths);
  std::vector<std::vector<SourceFile>> out;
  std::size_t next = 0;
  for (const Input& input : inputs) {
    std::vector<SourceFile>& files = out.emplace_back();
    files.push_back({input.fasta, names[next++], input.memory});
    for (const std::filesystem::path& reads : input.reads) files.push_back({reads, names[next++]});
  }
  return out;
}

// What the levels share, for each genome. It is not needed any more when all pairs are ready.
struct Prepared {
  std::vector<KmerTable> tables;
  std::vector<Seq> unique;
  std::vector<std::vector<double>> tetra;
  std::vector<ReadCounts> counts;                        // empty for a genome without reads
};

void prepareGenomes(Comparison& c, Prepared& ready, Run& run) {
  const std::size_t n = c.genomes.size();
  ready.tables.resize(n); ready.unique.resize(n); ready.tetra.resize(n); ready.counts.resize(n);
  c.genomeResults.resize(n); c.orfs.resize(n);
  std::vector<double> code4(n);                          // part of the genome in genes if TGA is not a stop codon, only tested if S::lowCoding asks for it
  // Five kinds of work for each genome, all independent. The long ones come first.
  run.pool.each(5 * n, [&](std::size_t item) {
    const std::size_t i = item % n, kind = item / n;
    const Genome& genome = c.genomes[i];
    GenomeResult& result = c.genomeResults[i];
    if (i == 0 && kind < 3) run.step(kind == 0 ? "Counting k-mers" : kind == 1 ? "Predicting genes" : "Computing checksums");
    run.check();
    if (kind == 0) {
      ready.tables[i] = KmerTable(genome.seq.data(), int(genome.seq.size()), &run);
      run.check();
      ready.unique[i] = uniqueCoverage(genome.seq, ready.tables[i]);
      result.distinctKmers = ready.tables[i].distinct; result.totalKmers = ready.tables[i].total;
      result.repeated = 1 - double(std::accumulate(ready.unique[i].begin(), ready.unique[i].end(), 0)) / genome.known;
    } else if (kind == 1) {
      const auto inGenes = [&](const Orfs& orfs) { return 1 - double(std::count(orfs.owner.begin(), orfs.owner.end(), -1) - (i64(genome.seq.size()) - genome.length)) / genome.length; };
      c.orfs[i] = predictOrfs(genome);
      result.orfs = int(c.orfs[i].list.size());
      result.coding = inGenes(c.orfs[i]);
      if (result.coding < S::lowCoding) code4[i] = inGenes(predictOrfs(genome, 4));
    } else if (kind == 2) {
      result.canonical = canonicalChecksum(genome, run);
    } else if (kind == 3) {
      result.sha256 = sha256(genome.seq.data(), genome.seq.size());
      for (const Range& gap : unknownRuns(genome)) { result.gaps++; result.gapBases += gap.to - gap.from; }
    } else {
      ready.tetra[i] = tetraZ(genome);
      result.gcWindow = gcWindowSize(genome);
      result.gcTrack = gcWindows(genome, result.gcWindow);
    }
  });
  for (std::size_t i = 0; i < n; i++)
    if (code4[i] >= S::lowCoding)
      c.warnings.push_back({"genetic_code", "Genome " + labelOf(i) + ": the predicted genes cover only " + fixed(100 * c.genomeResults[i].coding, 1) + "% of the bases, but " + fixed(100 * code4[i], 1) +
        "% if the codon TGA is not a stop codon. This genome may use genetic code 4, as Mycoplasma and Spiroplasma do. 3GZ uses code 11, so then the predicted genes, the AAI and the effects of the differences are wrong."});
}

void useReads(const std::vector<std::vector<SourceFile>>& files, Comparison& c, Prepared& ready, Run& run) {
  const std::size_t n = c.genomes.size();
  std::vector<const KmerTable*> tables;
  for (const KmerTable& table : ready.tables) tables.push_back(&table);
  std::vector<Warnings> warnings(n);
  run.pool.each(n, [&](std::size_t i) {
    if (files[i].size() == 1) return;
    const std::string who = "Reads of genome " + labelOf(i) + ": ";
    run.step("Counting reads of genome " + labelOf(i));
    ReadStats stats;
    ready.counts[i] = countReads(std::span(files[i]).subspan(1), tables, int(i), c.genomes[i].length, stats, warnings[i], run);
    assessAssembly(c.genomes[i], ready.tables[i], ready.counts[i][i], c.genomeResults[i].gcWindow, stats, run.pool);
    if (stats.kmerDepth < 10) warnings[i].push_back({"low_depth", who + "the depth is only " + number(stats.kmerDepth) + "x. The read evidence is weak."});
    if (stats.seen < 0.9) warnings[i].push_back({"reads_do_not_fit", who + fixed(100 * (1 - stats.seen), 1) + "% of the assembly is not in the reads. These reads may come from another sample."});
    c.genomeResults[i].reads = std::move(stats);
  });
  for (Warnings& list : warnings) c.warnings.insert(c.warnings.end(), list.begin(), list.end());
}

// Counts the ones of a mask in windows along the genome. Each contig begins with a new window.
std::vector<int> onesInWindows(const Genome& genome, const Seq& mask) {
  std::vector<int> out;
  for (const Contig& c : genome.contigs) {
    const auto start = mask.begin() + c.start;
    for (int p = 0; p < c.length; p += WINDOW) out.push_back(int(std::count(start + p, start + std::min(c.length, p + WINDOW), u8(1))));
  }
  return out;
}

// SNPs, indels and aligned bases in windows along the first genome. An assembly gap is not an indel.
Windows landscape(const Genome& genome, const Called& called) {
  Windows out;
  out.size = WINDOW;
  int n = 0;
  for (const Contig& c : genome.contigs) { out.offsets.push_back(n); n += (c.length + WINDOW - 1) / WINDOW; }
  out.aligned = onesInWindows(genome, called.alignedA);
  out.snps.assign(std::size_t(n), 0); out.indels = out.snps;
  for (const Variant& v : called.variants) {
    if (v.zone & GAP) continue;
    const std::size_t i = std::size_t(genome.contigAt(v.a));
    const std::size_t w = std::size_t(out.offsets[i] + std::max(0, v.a - genome.contigs[i].start) / WINDOW);
    (v.type == SNP ? out.snps : out.indels)[w]++;
  }
  return out;
}

// All numbers of one pair, from the alignment, the k-mers and the proteins.
void summarisePair(PairResult& r, const Comparison& c, std::size_t x, std::size_t y, const Called& called, const PairDetail& detail, const ProteinComparison& proteins) {
  const Totals& t = called.total;
  const Genome &a = c.genomes[x], &b = c.genomes[y];
  const int compared = t.matches + t.mismatches;
  r.total = t;
  r.aligned = compared + t.unknownPairs;
  if (compared) r.alignedIdentity = 100 * double(t.matches) / compared;
  r.afA = double(r.aligned) / a.length;
  r.afB = double(r.aligned) / b.length;
  r.mode = !r.alignedIdentity || *r.alignedIdentity < L::minAni || std::max(r.afA, r.afB) < L::minAf ? "proteins"
    : *r.alignedIdentity < L::lettersAni ? "caution" : "letters";
  // Nearly all 21-mers of one genome are in the other one, but there they have at least half a genome of extra copies.
  // Or nothing aligns, because every repeat has too many copies. Then one file probably holds the sequence more than once.
  const auto extra = [](const std::vector<Segment>& list) { return std::accumulate(list.begin(), list.end(), 0, [](int sum, const Segment& s) { return sum + (s.kind == "extra_copy" ? s.length : 0); }); };
  r.copies = std::max(r.words.containA, r.words.containB) >= S::sharedCopies
          && (!r.alignable() || 2 * std::max(extra(detail.segments[0]), extra(detail.segments[1])) >= std::min(a.length, b.length));
  r.sameLetters = c.genomeResults[x].sha256 == c.genomeResults[y].sha256;
  r.sameCircle = c.genomeResults[x].canonical == c.genomeResults[y].canonical;
  if (r.alignable()) {
    r.ani = r.alignedIdentity;
    const double p = double(t.mismatches) / compared;    // Jukes and Cantor: no distance if 75% or more is different
    if (p < 0.75) r.distanceJC = -0.75 * ln(1 - 4 * p / 3);
  }
  const auto bases = [](const std::vector<Segment>& list) { return std::accumulate(list.begin(), list.end(), 0, [](int sum, const Segment& s) { return sum + s.length; }); };
  r.ledgerA = {t.matches, t.mismatches, t.unknownPairs, t.delBases, bases(detail.segments[0])};
  r.ledgerB = {t.matches, t.mismatches, t.unknownPairs, t.insBases, bases(detail.segments[1])};
  r.blocks = int(detail.blocks.size());
  for (const Block& block : detail.blocks) { r.inverted += block.inverted; r.moved += block.moved; }
  std::set<std::pair<int, int>> stops;                   // gene and codon
  for (const Variant& v : called.variants) {
    if (v.zone & GAP) { Gaps& gaps = v.type == DEL ? r.gapsA : r.gapsB; gaps.count++; gaps.bases += v.length; }
    if (v.effect == STOP_GAINED) stops.insert({v.orf, v.codon});
    if (v.type == SNP) r.snpsByChange[std::size_t(v.ref * 4 + v.alt)]++; else if (!(v.zone & GAP)) r.indelLengths[v.type == INS ? v.length : -v.length]++;
    (v.zone ? r.flagged : r.clear)++;
    r.snpClear += v.type == SNP && !v.zone;
    r.byEffect[v.effect]++;
  }
  r.stopCodons = int(stops.size());
  for (const int side : {0, 1})
    for (const Segment& s : detail.segments[side]) if (s.kind == "assembly_gap") { Gaps& gaps = side ? r.gapsB : r.gapsA; gaps.count++; gaps.bases += s.length; }
  r.transitions = r.snpsByChange[2] + r.snpsByChange[8] + r.snpsByChange[7] + r.snpsByChange[13];     // AG GA CT TC
  r.transversions = t.mismatches - r.transitions;
  r.windows = landscape(a, called);
  if (r.alignable()) if (const Spread spread = spreadOf(r.windows); spread.testable) r.denseSnps = spread.limit;
  r.aai = proteins.aai;
  r.proteinPairs = int(proteins.pairs.size()); r.proteinsIdentical = proteins.identical;
  r.proteinsA = proteins.countA; r.proteinsB = proteins.countB; r.proteinShare = proteins.shareUsed;
  for (const LoneProtein& p : proteins.alone[0]) r.aloneA[p.why]++;
  for (const LoneProtein& p : proteins.alone[1]) r.aloneB[p.why]++;
}

// How many proteins without a partner touch unknown letters? places = where one of the two genomes is unknown, see markGaps().
int proteinsAtGaps(const std::vector<LoneProtein>& alone, const std::vector<Orf>& genes, const std::vector<Range>& places) {
  return int(std::count_if(alone.begin(), alone.end(), [&](const LoneProtein& p) {
    const Orf& gene = genes[std::size_t(p.protein)];
    const auto place = std::partition_point(places.begin(), places.end(), [&](const Range& r) { return r.to < gene.start; });       // a gene that ends where the gap begins also counts
    return place != places.end() && place->from <= gene.end;
  }));
}

void comparePair(Comparison& c, std::size_t index, const Prepared& ready, Warnings& warnings, Run& run) {
  const std::size_t x = std::size_t(PAIRS[index][0]), y = std::size_t(PAIRS[index][1]);
  const std::string label = " (" + labelOf(x) + " and " + labelOf(y) + ")";
  const Genome &a = c.genomes[x], &b = c.genomes[y];
  PairResult& r = c.pairs[index];
  PairDetail& detail = c.details[index];
  r.name = labelOf(x) + labelOf(y); r.first = a.label; r.second = b.label;
  run.step("Comparing k-mers" + label);
  int shared = 0;                                        // distinct 21-mers in both genomes: AB and ABC, for example
  for (const auto& [names, count] : c.sharing) if (names.find(a.label) != std::string::npos && names.find(b.label) != std::string::npos) shared += count;
  r.words = kmerSimilarity(shared, ready.tables[x].distinct, ready.tables[y].distinct);
  r.tetra = pearson(ready.tetra[x], ready.tetra[y]);
  Called called;
  ProteinComparison proteins;
  std::array<std::vector<Range>, 2> unknown;             // places where one of the two genomes has an assembly gap
  run.pool.each(2, [&](std::size_t part) {               // two independent levels at the same time
    if (part == 0) {
      Alignment alignment = buildBlocks(a, ready.tables[x], b, ready.tables[y], run, label);
      run.step("Listing variants" + label);
      called = callVariants(a, b, alignment);
      run.check();
      flagZones(called.variants, a, b, alignment, ready.unique[x], ready.unique[y], ready.tables[x], ready.tables[y], run.pool);
      r.notes = classifyBlocks(a, b, alignment);
      detail.segments[0] = findSegments(a, called.alignedA, ready.unique[x], ready.tables[y], run);
      detail.segments[1] = findSegments(b, called.alignedB, ready.unique[y], ready.tables[x], run);
      called.alignedB = Seq();
      detail.blocks = std::move(alignment.blocks);
      unknown = markGaps(called.variants, detail.segments[0], detail.segments[1], detail.blocks, a, b);
      pairSegments(detail.segments[0], detail.segments[1], detail.blocks, a, b);
      variantEffects(called.variants, a, b, detail.blocks, c.orfs[x], called.alignedA);
      for (Variant& v : called.variants)                 // nobody knows how many bases an assembly gap has, so it has no known effect on a gene
        if (v.zone & GAP) { v.effect = v.orf >= 0 ? EFFECT_UNKNOWN : OUTSIDE; v.orf = v.aaFrom = v.aaTo = -1; v.codon = 0; }
    } else {
      run.step("Comparing predicted proteins" + label);
      proteins = compareProteins(c.orfs[x], c.orfs[y], run);
    }
  });
  summarisePair(r, c, x, y, called, detail, proteins);
  r.gapsA.proteins = proteinsAtGaps(proteins.alone[0], c.orfs[x].list, unknown[0]);
  r.gapsB.proteins = proteinsAtGaps(proteins.alone[1], c.orfs[y].list, unknown[1]);
  for (const int side : {0, 1}) {
    const std::size_t own = side ? y : x, other = side ? x : y;
    if (!c.genomeResults[own].reads || !r.alignable()) continue;
    run.check();
    Judged judged = judgeVariants(called.variants, side, a, b, ready.tables[x], ready.tables[y], ready.counts[own][x], ready.counts[own][y],
                                        c.genomeResults[own].reads->threshold, run.pool);
    for (const Variant& v : called.variants)             // an assembly gap is not a difference, so the reads have nothing to test there
      if (v.zone & GAP) { const Verdict was = v.reads[side].verdict; (was == SUPPORTED ? judged.supported : was == CONTRADICTED ? judged.contradicted : was == MIXED ? judged.mixed : judged.unclear)--; }
    r.reads[c.genomes[own].label] = judged;
    const int sure = judged.supported + judged.contradicted;
    if (sure >= 20 && judged.contradicted > sure / 2.0)
      warnings.push_back({"swapped_reads", "Reads of genome " + labelOf(own) + ": at most differences they show the bases of genome " + labelOf(other) + ". The read files may be swapped."});
  }
  if (r.copies)
    warnings.push_back({"several_copies", "Genomes " + labelOf(x) + " and " + labelOf(y) + " share most of their 21-mers, but one file probably contains the same sequence more than once. Check the file."});
  detail.variants = std::move(called.variants);
  detail.alignedA = std::move(called.alignedA);
  detail.proteins = std::move(proteins.pairs);
  for (const int side : {0, 1}) detail.alone[side] = std::move(proteins.alone[side]);
}

// ---------------------------------------------------------------- three genomes

// Bases of the first and of the second genome that stand side by side without an indel between them: a + i opposite b + i, where b is a position on
// the second genome or, if strand = 1, on its reverse complement.
struct Stretch { int a, b, length, strand; };

// All stretches of a pair, sorted by a. If an indel can stand at several places with the same number of equal bases, the partners of the bases between
// these places are not certain. So these bases are left out.
std::vector<Stretch> stretchesOf(const Genome& first, const Genome& second, const std::vector<Block>& blocks) {
  constexpr int WORSE = 3;                               // the search stops where the indel would cost this many equal bases
  std::vector<Stretch> out;
  for (const Block& block : blocks) {
    const std::size_t begin = out.size();
    int a = block.a, b = block.b;
    for (const Op& op : block.ops) {
      if (op.type == 'M') out.push_back({a, b, op.length, block.strand});
      if (op.type != 'I') a += op.length;
      if (op.type != 'D') b += op.length;
    }
    const Seq &x = first.seq, &y = block.strand ? second.reverse : second.seq;
    const auto same = [&](int i, int j) { return int(x[std::size_t(i)] == y[std::size_t(j)]); };
    int skip = 0;                                        // bases to leave out at the start of a stretch
    for (std::size_t i = begin; i < out.size(); i++) {
      Stretch& s = out[i];
      int before = 0, after = 0;                         // the indel behind s can stand this many bases further to the left, or to the right
      if (i + 1 < out.size()) {
        const Stretch& t = out[i + 1];
        for (int n = 1, less = 0; n <= s.length && less < WORSE; n++) {
          less += same(s.a + s.length - n, s.b + s.length - n) - same(t.a - n, t.b - n);
          if (less <= 0) before = n;
        }
        for (int n = 0, less = 0; n < t.length && less < WORSE; n++) {
          less += same(t.a + n, t.b + n) - same(s.a + s.length + n, s.b + s.length + n);
          if (less <= 0) after = n + 1;
        }
      }
      s.a += skip; s.b += skip; s.length -= skip + before;
      skip = after;
    }
  }
  std::erase_if(out, [](const Stretch& s) { return s.length <= 0; });
  std::sort(out.begin(), out.end(), [](const Stretch& s, const Stretch& t) { return s.a < t.a; });   // a block can lie inside a long indel of another one
  return out;
}

// Which genome is the odd one out? Three separate alignments can contradict each other in a repeat: base a stands opposite b and c, but b stands opposite
// another base of C. Such positions give false private SNPs, and their number would depend on the order of the files. So we use only the core.
std::optional<Three> compareThree(const Comparison& c, Pool& pool) {
  for (const PairResult& pair : c.pairs) if (!pair.alignable()) return std::nullopt;
  const Genome &A = c.genomes[0], &B = c.genomes[1], &C = c.genomes[2];
  const int lastB = int(B.seq.size()) - 1, lastC = int(C.seq.size()) - 1;
  std::vector<Stretch> pairs[3];
  pool.each(3, [&](std::size_t i) { pairs[i] = stretchesOf(c.genomes[std::size_t(PAIRS[i][0])], c.genomes[std::size_t(PAIRS[i][1])], c.details[i].blocks); });

  struct Agreed { int a, b, c, length, strandB, strandC; };   // b and c = positions on the strand that stands opposite A
  std::vector<Agreed> agreed;                            // sorted by a, in parts that are small enough for one thread
  for (auto x = pairs[0].begin(), y = pairs[1].begin(); x != pairs[0].end() && y != pairs[1].end();) {
    const int from = std::max(x->a, y->a), to = std::min(x->a + x->length, y->a + y->length);
    const std::size_t begin = agreed.size();
    if (from < to) {
      // The same bases on forward B, and all stretches of B and C there.
      const int b = x->b + from - x->a, lowest = x->strand ? lastB - (b + to - from - 1) : b;
      auto z = std::upper_bound(pairs[2].begin(), pairs[2].end(), lowest, [](int p, const Stretch& s) { return p < s.a + s.length; });
      for (; z != pairs[2].end() && z->a < lowest + to - from; ++z) {
        if (z->strand != (x->strand ^ y->strand)) continue;
        const int low = std::max(lowest, z->a), high = std::min(lowest + to - from, z->a + z->length);   // on forward B
        const int a = x->strand ? x->a + (lastB - (high - 1)) - x->b : x->a + low - x->b, partner = y->b + a - y->a;
        const int viaB = z->b + (x->strand ? high - 1 : low) - z->a;                                      // the partner of the same base of B
        if ((y->strand ? lastC - partner : partner) != (z->strand ? lastC - viaB : viaB)) continue;
        for (int done = 0; done < high - low; done += 1 << 16)
          agreed.push_back({a + done, x->b + a - x->a + done, partner + done, std::min(1 << 16, high - low - done), x->strand, y->strand});
      }
      if (x->strand) std::sort(agreed.begin() + std::ptrdiff_t(begin), agreed.end(), [](const Agreed& s, const Agreed& t) { return s.a < t.a; });
    }
    if (x->a + x->length < y->a + y->length) ++x; else ++y;
  }

  Three out;
  Seq inCore(A.seq.size());
  std::vector<std::array<std::vector<int>, 4>> sites(agreed.size());
  pool.each(agreed.size(), [&](std::size_t i) {
    const Agreed& part = agreed[i];
    const u8* const b = (part.strandB ? B.reverse : B.seq).data() + part.b;
    const u8* const other = (part.strandC ? C.reverse : C.seq).data() + part.c;
    for (int k = 0; k < part.length; k++) {
      const u8 x = A.seq[std::size_t(part.a + k)], y = b[k], z = other[k];
      if (x > 3 || y > 3 || z > 3) continue;
      inCore[std::size_t(part.a + k)] = 1;
      if (x != y || x != z) sites[i][y == z ? 0 : x == z ? 1 : x == y ? 2 : 3].push_back(part.a + k);
    }
  });
  for (const auto& part : sites)
    for (std::size_t kind = 0; kind < 4; kind++) out.sites[kind].insert(out.sites[kind].end(), part[kind].begin(), part[kind].end());
  out.oddA = int(out.sites[0].size()); out.oddB = int(out.sites[1].size()); out.oddC = int(out.sites[2].size()); out.allDiffer = int(out.sites[3].size());
  out.windows = onesInWindows(A, inCore);
  out.core = std::accumulate(out.windows.begin(), out.windows.end(), 0);
  const Seq &maskB = c.details[0].alignedA, &maskC = c.details[1].alignedA;
  for (std::size_t p = 0; p < maskB.size(); p++) out.leftOut += maskB[p] == 1 && maskC[p] == 1 && !inCore[p];
  if (out.core > 0) {
    // Fitch and Margoliash 1967, for example branch A = (d(AB) + d(AC) - d(BC)) / 2. All three distances come from the core, so this is a count of
    // private SNPs, and it cannot be negative. A position where all three differ counts half for each branch.
    const auto branch = [&](int odd) { return (odd + out.allDiffer / 2.0) / out.core; };
    out.branch = {branch(out.oddA), branch(out.oddB), branch(out.oddC)};
  }
  return out;
}

// Proteins that are partners are in one group, and so are the extra copies of a protein. How many groups are in which genomes?
std::vector<std::pair<std::string, int>> groupProteins(const Comparison& c) {
  std::vector<int> start = {0};
  for (const Orfs& orfs : c.orfs) start.push_back(start.back() + int(orfs.list.size()));
  std::vector<int> parent(std::size_t(start.back()));    // a tree for each group
  std::iota(parent.begin(), parent.end(), 0);
  const auto rootOf = [&](int p) {
    while (parent[std::size_t(p)] != p) p = parent[std::size_t(p)] = parent[std::size_t(parent[std::size_t(p)])];
    return p;
  };
  for (std::size_t i = 0; i < c.pairs.size(); i++) {
    const int first = start[std::size_t(PAIRS[i][0])], second = start[std::size_t(PAIRS[i][1])];
    const auto join = [&](int a, int b) { parent[std::size_t(rootOf(first + a))] = rootOf(second + b); };
    for (const ProteinPair& p : c.details[i].proteins) join(p.a, p.b);
    for (const LoneProtein& p : c.details[i].alone[0]) if (p.why == EXTRA_COPY) join(p.protein, p.hit);
    for (const LoneProtein& p : c.details[i].alone[1]) if (p.why == EXTRA_COPY) join(p.hit, p.protein);
  }
  std::vector<unsigned> genomes(parent.size());          // for the root of each group: bit 0 = genome A, bit 1 = B, bit 2 = C
  for (std::size_t g = 0; g < c.orfs.size(); g++)
    for (int p = start[g]; p < start[g + 1]; p++) genomes[std::size_t(rootOf(p))] |= 1U << g;
  std::vector<std::pair<std::string, int>> out;
  for (const auto& [name, words] : c.sharing) {          // the same names in the same order
    unsigned set = 0;
    for (const char label : name) set |= 1U << (label - 'A');
    out.emplace_back(name, int(std::count(genomes.begin(), genomes.end(), set)));
  }
  return out;
}

// ---------------------------------------------------------------- results as JSON

void writeSettings(Json& json) {
  json.open('{');
  for (const Setting& s : SETTINGS) json.field(s.name, s.value);
  json.close();
}

void writeReads(Json& json, const ReadStats& r) {
  json.open('{').field("files", r.files).field("reads", r.reads).field("bases", r.bases).field("unknown", r.unknown).field("gc", r.gc)
    .field("words", r.words).field("wordsFound", r.wordsFound).field("minLength", r.minLength).field("maxLength", r.maxLength).field("capped", r.capped)
    .field("errorSum", r.errorSum).field("quality", r.quality).field("meanLength", r.meanLength).field("baseDepth", r.baseDepth).field("kmerDepth", r.kmerDepth)
    .field("histogram", r.histogram).field("missing", r.missing).field("distinct", r.distinct).field("seen", r.seen).field("qv", r.qv)
    .field("meanError", r.meanError).field("foundShare", r.foundShare).field("threshold", r.threshold).field("contigDepth", r.contigDepth).field("depthTrack", r.depthTrack)
    .field("unsupportedCount", r.unsupportedCount).field("unsupportedBases", r.unsupportedBases).key("unsupported").open('[');
  for (const Unsupported& u : r.unsupported) json.open('{').field("contig", u.contig).field("start", u.start + 1).field("length", u.length).field("words", u.words).close();
  json.close().close();
}

// names = false: only the numbers, for the digest.
void writeGenome(Json& json, const Genome& g, const GenomeResult& r, bool names) {
  json.open('{').field("label", std::string_view(&g.label, 1));
  if (names) json.field("file", g.file).field("title", g.title);
  json.field("length", g.length).field("known", g.known).field("unknown", g.unknown).key("gaps").open('{').field("count", r.gaps).field("bases", r.gapBases).close().field("gc", 100 * double(g.count[1] + g.count[2]) / g.known);
  json.key("count").open('[');
  for (const int count : g.count) json.value(count);
  json.close().field("n50", g.n50).key("contigs").open('[');
  for (const Contig& c : g.contigs) {
    json.open('{');
    if (names) json.field("name", c.name).field("title", c.title);
    json.field("length", c.length).field("gc", c.known ? std::optional(100 * double(c.gc) / c.known) : std::nullopt).field("unknown", c.unknown).close();
  }
  json.close().field("sha256", r.sha256).field("canonical", r.canonical).field("distinctKmers", r.distinctKmers).field("totalKmers", r.totalKmers)
    .field("repeated", r.repeated).field("orfs", r.orfs).field("coding", r.coding).field("gcWindow", r.gcWindow).field("gcTrack", r.gcTrack).key("reads");
  if (r.reads) writeReads(json, *r.reads); else json.null();
  json.close();
}

void writePair(Json& json, const PairResult& p, bool names) {
  const auto ifAligned = [&](int value) { return p.alignable() ? std::optional(value) : std::nullopt; };
  const auto ledger = [&](const char* name, const Ledger& l) {
    json.key(name).open('{').field("same", l.same).field("snp", l.snp).field("unknown", l.unknown).field("indel", l.indel).field("unaligned", l.unaligned).close();
  };
  const auto list = [&](const char* name, const auto& values) { json.key(name).open('['); for (const int v : values) json.value(v); json.close(); };
  json.open('{').field("first", std::string_view(&p.first, 1)).field("second", std::string_view(&p.second, 1)).field("mode", p.mode).field("copies", p.copies)
    .field("sameLetters", p.sameLetters).field("sameCircle", p.sameCircle)
    .field("sharedKmers", p.words.shared).field("distinctA", p.words.distinctA).field("distinctB", p.words.distinctB).field("jaccard", p.words.jaccard)
    .field("mash", p.words.mash).field("mashIdentity", p.words.mashIdentity)
    .field("containA", p.words.containA).field("containB", p.words.containB).field("containIdentity", p.words.containIdentity)
    .field("alignedA", p.aligned).field("alignedB", p.aligned).field("afA", p.afA).field("afB", p.afB).field("matches", p.total.matches).field("unknownPairs", p.total.unknownPairs)
    .field("ani", p.ani).field("alignedIdentity", p.alignedIdentity).field("distanceJC", p.distanceJC)
    .field("snps", ifAligned(p.total.mismatches)).field("alignedMismatches", p.total.mismatches)
    .field("ins", ifAligned(p.total.ins)).field("del", ifAligned(p.total.del)).field("insBases", ifAligned(p.total.insBases)).field("delBases", ifAligned(p.total.delBases));
  ledger("ledgerA", p.ledgerA);
  ledger("ledgerB", p.ledgerB);
  for (const auto& [name, g] : {std::pair("gapsA", p.gapsA), std::pair("gapsB", p.gapsB)}) json.key(name).open('{').field("count", g.count).field("bases", g.bases).field("proteins", g.proteins).close();
  json.field("blocks", p.blocks).field("inverted", p.inverted).field("moved", p.moved);
  if (names) {
    json.key("notes").open('[');
    for (const Note& n : p.notes) {
      json.open('{').field("code", n.code).field("contigA", n.contigA).field("contigB", n.contigB);
      if (n.firstBaseOfAInB) json.field("firstAlignedBaseOfA", n.firstAlignedBaseOfA).field("firstBaseOfAInB", *n.firstBaseOfAInB);
      json.close();
    }
    json.close();
  }
  list("snpsByChange", p.snpsByChange);
  json.field("transitions", p.transitions).field("transversions", p.transversions).key("byZone").open('{').field("clear", p.clear).field("flagged", p.flagged).close();
  list("byEffect", p.byEffect);
  json.field("stopCodons", p.stopCodons).field("denseSnps", p.denseSnps);
  json.key("indelLengths").open('{');
  for (const auto& [length, count] : p.indelLengths) json.field((length > 0 ? "+" : "") + std::to_string(length), count);
  json.close().field("snpClear", p.snpClear).field("variantCount", p.clear + p.flagged).field("windowSize", p.windows.size)
    .key("windows").open('{').field("offsets", p.windows.offsets).field("snps", p.windows.snps).field("indels", p.windows.indels).field("aligned", p.windows.aligned).close()
    .field("aai", p.aai).field("proteinPairs", p.proteinPairs).field("proteinsIdentical", p.proteinsIdentical).field("proteinsA", p.proteinsA).field("proteinsB", p.proteinsB)
    .field("proteinShare", p.proteinShare);
  list("proteinsAloneA", p.aloneA);                      // in the order of LONE_NAME
  list("proteinsAloneB", p.aloneB);
  json.field("tetra", p.tetra).key("reads").open('{');
  for (const auto& [genome, j] : p.reads)
    json.key(std::string_view(&genome, 1)).open('{').field("supported", j.supported).field("contradicted", j.contradicted).field("mixed", j.mixed).field("unclear", j.unclear).close();
  json.close().close();
}

// The part that results.json and the digest have in common: genomes, sharing, protein groups, pairs, three.
void writeResults(Json& json, const Comparison& c, bool names) {
  json.key("genomes").open('[');
  for (std::size_t i = 0; i < c.genomes.size(); i++) writeGenome(json, c.genomes[i], c.genomeResults[i], names);
  json.close().key("sharing").open('{');
  for (const auto& [genomes, count] : c.sharing) json.field(genomes, count);
  json.close().key("proteinGroups").open('{');
  for (const auto& [genomes, count] : c.proteinGroups) json.field(genomes, count);
  json.close().key("pairs").open('{');
  for (const PairResult& p : c.pairs) { json.key(p.name); writePair(json, p, names); }
  json.close().key("three");
  if (!c.three) { json.null(); return; }
  const Three& t = *c.three;
  json.open('{').field("core", t.core).field("leftOut", t.leftOut).field("oddA", t.oddA).field("oddB", t.oddB).field("oddC", t.oddC).field("allDiffer", t.allDiffer)
    .key("snps").open('{');                              // between two genomes, in the core
  for (const auto& [x, y] : PAIRS) json.field(labelOf(std::size_t(x)) + labelOf(std::size_t(y)), t.differences(x, y));
  json.close().field("windows", t.windows);
  if (t.branch) json.key("branch").open('{').field("A", (*t.branch)[0]).field("B", (*t.branch)[1]).field("C", (*t.branch)[2]).close();
  json.close();
}

// SHA-256 of a long list, written as JSON rows without spaces: [1,2,3],[4,5,6]
template <class Item, class Numbers>
std::string listDigest(const std::vector<Item>& list, const Numbers& numbersOf, const Run& run) {
  Sha256 sum;
  std::string rows;
  char digits[16];
  for (std::size_t i = 0; i < list.size(); i++) {
    char before = '[';
    if (i > 0) rows += ',';
    for (const int x : numbersOf(list[i])) {
      rows += before;
      rows.append(digits, std::to_chars(digits, digits + sizeof digits, x).ptr);
      before = ',';
    }
    rows += ']';
    if (rows.size() > 1 << 16) { run.check(); sum.add(rows.data(), rows.size()); rows.clear(); }
  }
  sum.add(rows.data(), rows.size());
  return sum.hex();
}

// SHA-256 of one compact JSON text with all numbers, in this order:
//   {"version", "settings", "genomes", "sharing", "proteinGroups", "pairs", "three",      as in results.json, but without file names, titles, contig names and notes
//    "variants": {"AB": D, ...},   D = SHA-256 of the rows [type,a,b,length,alt,zone,last,effect]; alt = 4 for an indel
//    "blocks":   {"AB": D, ...}}   D = SHA-256 of the rows [a,lengthA,forwardB,lengthB,strand]
// Warnings and dates are left out too, so only the data, the version and the settings can change it.
std::string digestOf(const Comparison& c, Run& run) {
  std::vector<std::string> variants(c.pairs.size()), blocks(c.pairs.size());
  run.pool.each(c.pairs.size(), [&](std::size_t i) {
    variants[i] = listDigest(c.details[i].variants, [](const Variant& v) { return std::array<int, 8>{v.type, v.a, v.b, v.length, v.alt, v.zone, v.last, v.effect}; }, run);
    blocks[i] = listDigest(c.details[i].blocks, [](const Block& b) { return std::array<int, 5>{b.a, b.lengthA, b.forwardB, b.lengthB, b.strand}; }, run);
  });
  Json json;
  json.open('{').field("version", VERSION).key("settings");
  writeSettings(json);
  writeResults(json, c, false);
  for (const auto& [name, digests] : {std::pair("variants", &variants), std::pair("blocks", &blocks)}) {
    json.key(name).open('{');
    for (std::size_t i = 0; i < c.pairs.size(); i++) json.field(c.pairs[i].name, (*digests)[i]);
    json.close();
  }
  json.close();
  return sha256(json.text());
}

}  // namespace

int stepCount(const std::vector<Input>& inputs) {
  const int genomes = int(inputs.size()), pairs = int(pairCount(inputs.size()));
  const int withReads = int(std::count_if(inputs.begin(), inputs.end(), [](const Input& input) { return !input.reads.empty(); }));
  return genomes + 3 + withReads + 6 * pairs + (genomes == 3) + 1;          // the last one: the caller draws the report
}

Comparison compareGenomes(const std::vector<Input>& inputs, Run& run) {
  const std::vector<std::vector<SourceFile>> files = filesOf(inputs);
  for (const std::vector<SourceFile>& list : files) for (const SourceFile& file : list) if (file.memory.empty()) mustBeFile(file);
  if (inputs.size() < 2) throw InputError("Please give two or three assemblies. One genome alone cannot be compared.");
  if (inputs.size() > 3) throw InputError("You gave " + std::to_string(inputs.size()) + " genomes. 3GZ compares two or three assemblies, and no more.");
  run.steps = stepCount(inputs);

  Comparison c;
  const std::size_t n = inputs.size(), pairs = pairCount(n);
  c.genomes.resize(n);
  std::vector<Warnings> warnings(n);                     // one list for each thread, joined in a fixed order
  run.pool.each(n, [&](std::size_t i) {
    run.step("Reading genome " + labelOf(i));
    c.genomes[i] = readGenome(files[i][0], char('A' + i), warnings[i], run);
  });
  for (const Warnings& list : warnings) c.warnings.insert(c.warnings.end(), list.begin(), list.end());

  Prepared ready;
  prepareGenomes(c, ready, run);
  useReads(files, c, ready, run);

  std::vector<const KmerTable*> tables;
  for (const KmerTable& table : ready.tables) tables.push_back(&table);
  c.sharing = kmerSharing(tables, run.pool);
  c.pairs.resize(pairs); c.details.resize(pairs);
  warnings.assign(pairs, {});
  run.pool.each(pairs, [&](std::size_t i) { comparePair(c, i, ready, warnings[i], run); });
  for (const Warnings& list : warnings) c.warnings.insert(c.warnings.end(), list.begin(), list.end());
  if (n == 3) run.step("Comparing the three genomes");
  run.pool.each(n + 2, [&](std::size_t i) {              // free the largest arrays before the report is made; this takes time, too
    if (i == 0) { if (n == 3) c.three = compareThree(c, run.pool); }
    else if (i == 1) c.proteinGroups = groupProteins(c);
    else { ready.tables[i - 2] = KmerTable(); ready.unique[i - 2] = Seq(); }
  });
  ready = Prepared();
  for (Orfs& orfs : c.orfs) { orfs.owner = std::vector<int>(); orfs.words.reset(); }
  c.digest = digestOf(c, run);
  return c;
}

std::string resultsJson(const Comparison& c, const std::string& made) {
  Json json;
  json.open('{').field("program", FULL_NAME).field("version", VERSION).key("settings");
  writeSettings(json);
  writeResults(json, c, true);
  json.key("warnings").open('[');
  for (const Warning& w : c.warnings) json.open('{').field("code", w.code).field("text", w.text).close();
  json.close().field("digest", c.digest).key("conclusion").raw(conclusionJson(conclude(c)));   // texts: not part of the digest
  if (!made.empty()) json.field("made", made);
  json.close();
  return json.take();
}

}  // namespace gz
