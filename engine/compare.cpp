// compare.cpp - runs all levels and collects the numbers. It draws nothing.
#include <algorithm>
#include <charconv>
#include <numeric>
#include <system_error>

#include "engine.hpp"

namespace gz {
namespace {

constexpr int PAIRS[3][2] = {{0, 1}, {0, 2}, {1, 2}};
constexpr int WINDOW = 1000;                             // bp, for the landscape along the genome

std::string labelOf(std::size_t genome) { return std::string(1, char('A' + genome)); }
std::size_t pairCount(std::size_t genomes) { return genomes == 3 ? 3 : 1; }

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
      c.orfs[i] = predictOrfs(genome);
      result.orfs = int(c.orfs[i].list.size());
    } else if (kind == 2) {
      result.canonical = canonicalChecksum(genome, run);
    } else if (kind == 3) {
      result.sha256 = sha256(genome.seq.data(), genome.seq.size());
    } else {
      ready.tetra[i] = tetraZ(genome);
      result.gcWindow = gcWindowSize(genome);
      result.gcTrack = gcWindows(genome, result.gcWindow);
    }
  });
}

void useReads(const std::vector<Input>& inputs, Comparison& c, Prepared& ready, Run& run) {
  const std::size_t n = c.genomes.size();
  std::vector<const KmerTable*> tables;
  for (const KmerTable& table : ready.tables) tables.push_back(&table);
  std::vector<Warnings> warnings(n);
  run.pool.each(n, [&](std::size_t i) {
    if (inputs[i].reads.empty()) return;
    const std::string who = "Reads of genome " + labelOf(i) + ": ";
    run.step("Counting reads of genome " + labelOf(i));
    ReadStats stats;
    ready.counts[i] = countReads(inputs[i].reads, tables, int(i), c.genomes[i].length, stats, warnings[i], run);
    assessAssembly(ready.tables[i], ready.counts[i][i], c.genomes[i].length, stats);
    if (stats.kmerDepth < 10) warnings[i].push_back({"low_depth", who + "the depth is only " + number(stats.kmerDepth) + "x. The read evidence is weak."});
    if (stats.seen < 0.9) warnings[i].push_back({"reads_do_not_fit", who + fixed(100 * (1 - stats.seen), 1) + "% of the assembly is not in the reads. These reads may come from another sample."});
    c.genomeResults[i].reads = std::move(stats);
  });
  for (Warnings& list : warnings) c.warnings.insert(c.warnings.end(), list.begin(), list.end());
}

// SNPs, indels and aligned bases in windows along the first genome.
Windows landscape(const Genome& genome, const Called& called) {
  Windows out;
  out.size = WINDOW;
  int n = 0;
  for (const Contig& c : genome.contigs) { out.offsets.push_back(n); n += (c.length + WINDOW - 1) / WINDOW; }
  out.snps.assign(std::size_t(n), 0); out.indels = out.aligned = out.snps;
  for (std::size_t i = 0; i < genome.contigs.size(); i++) {
    const Contig& c = genome.contigs[i];
    const auto start = called.alignedA.begin() + c.start;
    for (int p = 0; p < c.length; p += WINDOW)
      out.aligned[std::size_t(out.offsets[i] + p / WINDOW)] = int(std::count(start + p, start + std::min(c.length, p + WINDOW), u8(1)));
  }
  for (const Variant& v : called.variants) {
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
  // Nearly all 21-mers are shared, but nothing aligns: no 21-mer is unique, so one file holds the sequence more than once.
  r.copies = !r.alignable() && std::max(r.words.containA, r.words.containB) >= S::sharedCopies;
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
  for (const Variant& v : called.variants) {
    if (v.type == SNP) r.snpsByChange[std::size_t(v.ref * 4 + v.alt)]++; else r.indelLengths[v.type == INS ? v.length : -v.length]++;
    (v.zone ? r.flagged : r.clear)++;
    r.snpClear += v.type == SNP && !v.zone;
    r.byEffect[v.effect]++;
  }
  r.transitions = r.snpsByChange[2] + r.snpsByChange[8] + r.snpsByChange[7] + r.snpsByChange[13];     // AG GA CT TC
  r.transversions = t.mismatches - r.transitions;
  r.windows = landscape(a, called);
  r.aai = proteins.aai;
  r.proteinPairs = int(proteins.pairs.size()); r.proteinsIdentical = proteins.identical;
  r.proteinsA = proteins.countA; r.proteinsB = proteins.countB; r.proteinShare = proteins.shareUsed;
}

void comparePair(Comparison& c, std::size_t index, const Prepared& ready, Warnings& warnings, Run& run) {
  const std::size_t x = std::size_t(PAIRS[index][0]), y = std::size_t(PAIRS[index][1]);
  const std::string label = " (" + labelOf(x) + " and " + labelOf(y) + ")";
  const Genome &a = c.genomes[x], &b = c.genomes[y];
  PairResult& r = c.pairs[index];
  PairDetail& detail = c.details[index];
  r.name = labelOf(x) + labelOf(y); r.first = a.label; r.second = b.label;
  Called called;
  ProteinComparison proteins;
  run.pool.each(3, [&](std::size_t part) {               // three independent levels at the same time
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
      pairSegments(detail.segments[0], detail.segments[1], detail.blocks, int(b.seq.size()) - 1);
      variantEffects(called.variants, a, c.orfs[x], called.alignedA);
    } else if (part == 1) {
      run.step("Comparing predicted proteins" + label);
      proteins = compareProteins(c.orfs[x].list, c.orfs[y].list, run);
    } else {
      run.step("Comparing k-mers" + label);
      r.words = kmerSimilarity(ready.tables[x], ready.tables[y], run.pool);
      r.tetra = pearson(ready.tetra[x], ready.tetra[y]);
    }
  });
  summarisePair(r, c, x, y, called, detail, proteins);
  for (const int side : {0, 1}) {
    const std::size_t own = side ? y : x, other = side ? x : y;
    if (!c.genomeResults[own].reads || !r.alignable()) continue;
    run.check();
    const Judged judged = judgeVariants(called.variants, side, a, b, ready.tables[x], ready.tables[y], ready.counts[own][x], ready.counts[own][y],
                                        c.genomeResults[own].reads->threshold, run.pool);
    r.reads[c.genomes[own].label] = judged;
    const int sure = judged.supported + judged.contradicted;
    if (sure >= 20 && judged.contradicted > sure / 2.0)
      warnings.push_back({"swapped_reads", "Reads of genome " + labelOf(own) + ": at most differences they show the bases of genome " + labelOf(other) + ". The read files may be swapped."});
  }
  if (r.copies)
    warnings.push_back({"several_copies", "Genomes " + labelOf(x) + " and " + labelOf(y) + " share most of their 21-mers, but 3GZ cannot align them. One file probably contains the same sequence more than once. Check the file."});
  detail.variants = std::move(called.variants);
  detail.alignedA = std::move(called.alignedA);
  detail.proteins = std::move(proteins.pairs);
}

// Three genomes: at each base of A that is aligned in both other genomes, which genome is the odd one out?
std::optional<Three> compareThree(const Comparison& c, Pool& pool) {
  const PairResult &ab = c.pairs[0], &ac = c.pairs[1], &bc = c.pairs[2];
  if (!ab.alignable() || !ac.alignable()) return std::nullopt;
  const Seq& A = c.genomes[0].seq;
  const auto partnerOf = [&](const PairDetail& d) {      // the base of the other genome at each aligned position of A
    Seq out = A;
    for (const Variant& v : d.variants) if (v.type == SNP) out[std::size_t(v.a)] = v.alt;
    return out;
  };
  const Seq B = partnerOf(c.details[0]), C = partnerOf(c.details[1]), &maskB = c.details[0].alignedA, &maskC = c.details[1].alignedA;
  Three out;
  std::mutex guard;
  eachPart(pool, A.size(), 1 << 16, [&](std::size_t from, std::size_t to) {
    Three part;
    for (std::size_t p = from; p < to; p++) {
      if (maskB[p] != 1 || maskC[p] != 1) continue;      // 1 = two known bases side by side
      part.core++;
      const u8 a = A[p], b = B[p], other = C[p];
      if (b == a && other == a) continue;
      if (b == other) part.oddA++; else if (other == a) part.oddB++; else if (b == a) part.oddC++; else part.allDiffer++;
    }
    const std::lock_guard lock(guard);
    out.core += part.core; out.oddA += part.oddA; out.oddB += part.oddB; out.oddC += part.oddC; out.allDiffer += part.allDiffer;
  });
  if (bc.ani) {                                          // Fitch and Margoliash 1967
    const double dAB = 1 - *ab.ani / 100, dAC = 1 - *ac.ani / 100, dBC = 1 - *bc.ani / 100;
    out.branch = {(dAB + dAC - dBC) / 2, (dAB + dBC - dAC) / 2, (dAC + dBC - dAB) / 2};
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
    .field("meanError", r.meanError).field("foundShare", r.foundShare).field("threshold", r.threshold).close();
}

// names = false: only the numbers, for the digest.
void writeGenome(Json& json, const Genome& g, const GenomeResult& r, bool names) {
  json.open('{').field("label", std::string_view(&g.label, 1));
  if (names) json.field("file", g.file).field("title", g.title);
  json.field("length", g.length).field("known", g.known).field("unknown", g.unknown).field("gc", 100 * double(g.count[1] + g.count[2]) / g.known);
  json.key("count").open('[');
  for (const int count : g.count) json.value(count);
  json.close().field("n50", g.n50).key("contigs").open('[');
  for (const Contig& c : g.contigs) {
    json.open('{');
    if (names) json.field("name", c.name).field("title", c.title);
    json.field("length", c.length).field("gc", c.known ? std::optional(100 * double(c.gc) / c.known) : std::nullopt).field("unknown", c.unknown).close();
  }
  json.close().field("sha256", r.sha256).field("canonical", r.canonical).field("distinctKmers", r.distinctKmers).field("totalKmers", r.totalKmers)
    .field("repeated", r.repeated).field("orfs", r.orfs).field("gcWindow", r.gcWindow).field("gcTrack", r.gcTrack).key("reads");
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
  json.field("blocks", p.blocks).field("inverted", p.inverted).field("moved", p.moved);
  if (names) {
    json.key("notes").open('[');
    for (const Note& n : p.notes) {
      json.open('{').field("code", n.code).field("contigA", n.contigA).field("contigB", n.contigB);
      if (n.firstBaseOfAInB) json.field("firstBaseOfAInB", *n.firstBaseOfAInB);
      json.close();
    }
    json.close();
  }
  list("snpsByChange", p.snpsByChange);
  json.field("transitions", p.transitions).field("transversions", p.transversions).key("byZone").open('{').field("clear", p.clear).field("flagged", p.flagged).close();
  list("byEffect", p.byEffect);
  json.key("indelLengths").open('{');
  for (const auto& [length, count] : p.indelLengths) json.field((length > 0 ? "+" : "") + std::to_string(length), count);
  json.close().field("snpClear", p.snpClear).field("variantCount", p.clear + p.flagged).field("windowSize", p.windows.size)
    .key("windows").open('{').field("offsets", p.windows.offsets).field("snps", p.windows.snps).field("indels", p.windows.indels).field("aligned", p.windows.aligned).close()
    .field("aai", p.aai).field("proteinPairs", p.proteinPairs).field("proteinsIdentical", p.proteinsIdentical).field("proteinsA", p.proteinsA).field("proteinsB", p.proteinsB)
    .field("proteinShare", p.proteinShare).field("tetra", p.tetra).key("reads").open('{');
  for (const auto& [genome, j] : p.reads)
    json.key(std::string_view(&genome, 1)).open('{').field("supported", j.supported).field("contradicted", j.contradicted).field("mixed", j.mixed).field("unclear", j.unclear).close();
  json.close().close();
}

// The part that results.json and the digest have in common: genomes, sharing, pairs, three.
void writeResults(Json& json, const Comparison& c, bool names) {
  json.key("genomes").open('[');
  for (std::size_t i = 0; i < c.genomes.size(); i++) writeGenome(json, c.genomes[i], c.genomeResults[i], names);
  json.close().key("sharing").open('{');
  for (const auto& [genomes, count] : c.sharing) json.field(genomes, count);
  json.close().key("pairs").open('{');
  for (const PairResult& p : c.pairs) { json.key(p.name); writePair(json, p, names); }
  json.close().key("three");
  if (!c.three) { json.null(); return; }
  const Three& t = *c.three;
  json.open('{').field("core", t.core).field("oddA", t.oddA).field("oddB", t.oddB).field("oddC", t.oddC).field("allDiffer", t.allDiffer);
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
//   {"version", "settings", "genomes", "sharing", "pairs", "three",      as in results.json, but without file names, titles, contig names and notes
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
  const auto mustExist = [](const std::filesystem::path& file) {
    std::error_code problem;
    if (std::filesystem::is_directory(file, problem)) throw InputError(fileName(file) + ": this is a folder. Please choose a file.");
    if (!std::filesystem::is_regular_file(file, problem)) throw InputError(fileName(file) + ": this file does not exist.");
  };
  for (const Input& input : inputs) { mustExist(input.fasta); for (const auto& file : input.reads) mustExist(file); }
  if (inputs.size() < 2) throw InputError("Please give two or three assemblies. One genome alone cannot be compared.");
  if (inputs.size() > 3) throw InputError("You gave " + std::to_string(inputs.size()) + " genomes. 3GZ compares two or three assemblies, and no more.");
  run.steps = stepCount(inputs);

  Comparison c;
  const std::size_t n = inputs.size(), pairs = pairCount(n);
  c.genomes.resize(n);
  std::vector<Warnings> warnings(n);                     // one list for each thread, joined in a fixed order
  run.pool.each(n, [&](std::size_t i) {
    run.step("Reading genome " + labelOf(i));
    c.genomes[i] = readGenome(inputs[i].fasta, char('A' + i), warnings[i], run);
  });
  for (const Warnings& list : warnings) c.warnings.insert(c.warnings.end(), list.begin(), list.end());

  Prepared ready;
  prepareGenomes(c, ready, run);
  useReads(inputs, c, ready, run);

  c.pairs.resize(pairs); c.details.resize(pairs);
  warnings.assign(pairs, {});
  run.pool.each(pairs + 1, [&](std::size_t i) {
    if (i < pairs) { comparePair(c, i, ready, warnings[i], run); return; }
    std::vector<const KmerTable*> tables;
    for (const KmerTable& table : ready.tables) tables.push_back(&table);
    c.sharing = kmerSharing(tables, run.pool);
  });
  for (const Warnings& list : warnings) c.warnings.insert(c.warnings.end(), list.begin(), list.end());
  ready = Prepared();                                    // the largest arrays: free them before the report is made
  for (Orfs& orfs : c.orfs) orfs.owner = std::vector<int>();

  if (n == 3) { run.step("Comparing the three genomes"); c.three = compareThree(c, run.pool); }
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
  json.close().field("digest", c.digest);
  if (!made.empty()) json.field("made", made);
  json.close();
  return json.take();
}

}  // namespace gz
