// tables.cpp - the lists as text files: tab-separated tables (TSV) and VCF.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <set>
#include <tuple>

#include "engine.hpp"

namespace gz {
namespace {

struct Place { const std::string& contig; int position; };   // position counts from 1
Place placeOf(const Genome& genome, int p) {
  const Contig& c = genome.contigs[std::size_t(genome.contigAt(p))];
  return {c.name, p - c.start + 1};
}

// One line of a table: values with tabs between them.
class Row {
 public:
  explicit Row(std::string& text) : out(text) {}
  ~Row() { out += '\n'; }
  Row(const Row&) = delete;
  Row& operator=(const Row&) = delete;
  Row& operator<<(std::string_view value) { if (!first) out += '\t'; first = false; out += value; return *this; }
  Row& operator<<(int value) { return *this << std::string_view(std::to_string(value)); }
 private:
  std::string& out;
  bool first = true;
};

const char* strandText(int strand) { return strand ? "-" : "+"; }
const char* yesNo(bool x) { return x ? "yes" : "no"; }
char letterOf(u8 code) { return "ACGTN|"[code]; }

// The bases that only the second genome has, on the strand of the first genome.
std::string insertedBases(const Variant& v, int strand, const Genome& b) { return letters(strand ? b.reverse : b.seq, v.orientedB, v.orientedB + v.length); }

}  // namespace

std::string variantsTsv(const Comparison& c) {
  std::string out = "pair\ta_contig\ta_pos\ttype\tref\talt\tlength\tb_contig\tb_pos\tstrand\tzone\ta_pos_last\torf\teffect\treads_a\treads_b\n";
  for (std::size_t i = 0; i < c.pairs.size(); i++) {
    const PairResult& pair = c.pairs[i];
    if (!pair.alignable()) continue;                     // too different: a list of SNPs would mislead, as in the report
    const Genome &a = c.genomeOf(pair.first), &b = c.genomeOf(pair.second);
    for (const Variant& v : c.details[i].variants) {
      const int strand = c.details[i].blocks[std::size_t(v.block)].strand;
      const Place inA = placeOf(a, v.a), inB = placeOf(b, v.b);
      Row row(out);
      row << pair.name << inA.contig << inA.position << TYPE_NAME[v.type];
      if (v.type == SNP) row << std::string(1, letterOf(v.ref)) << std::string(1, letterOf(v.alt));
      else if (v.type == DEL) row << letters(a.seq, v.a, v.a + v.length) << "-";
      else row << "-" << insertedBases(v, strand, b);
      row << v.length << inB.contig << inB.position << strandText(strand) << zoneText(v.zone) << inA.position + v.last - v.a
          << (v.orf >= 0 ? std::to_string(v.orf + 1) : "-") << EFFECT_NAME[v.effect] << VERDICT_NAME[v.reads[0].verdict] << VERDICT_NAME[v.reads[1].verdict];
    }
  }
  return out;
}

std::string blocksTsv(const Comparison& c) {
  std::string out = "pair\tblock\ta_contig\ta_start\ta_end\tb_contig\tb_start\tb_end\tstrand\tmatches\tmismatches\tinverted\tmoved\n";
  for (std::size_t i = 0; i < c.pairs.size(); i++) {
    int number = 0;
    for (const Block& x : c.details[i].blocks) {
      const Place inA = placeOf(c.genomeOf(c.pairs[i].first), x.a), inB = placeOf(c.genomeOf(c.pairs[i].second), x.forwardB);
      Row(out) << c.pairs[i].name << ++number << inA.contig << inA.position << inA.position + x.lengthA - 1 << inB.contig << inB.position << inB.position + x.lengthB - 1
               << strandText(x.strand) << x.matches << x.mismatches << yesNo(x.inverted) << yesNo(x.moved);
    }
  }
  return out;
}

std::string segmentsTsv(const Comparison& c) {
  std::string out = "pair\tgenome\tcontig\tstart\tend\tlength\tkind\tkmers_in_other_genome\trepeated\n";
  for (std::size_t i = 0; i < c.pairs.size(); i++)
    for (const int side : {0, 1}) {
      const Genome& genome = c.genomeOf(side ? c.pairs[i].second : c.pairs[i].first);
      for (const Segment& s : c.details[i].segments[side]) {
        const Place place = placeOf(genome, s.start);
        Row(out) << c.pairs[i].name << std::string(1, genome.label) << place.contig << place.position << place.position + s.length - 1 << s.length << s.kind
                 << (s.elsewhere ? fixed(*s.elsewhere, 3) : "-") << fixed(s.repeated, 3);
      }
    }
  return out;
}

std::string proteinsTsv(const Comparison& c) {
  std::string out = "pair\ta_orf\ta_contig\ta_start\ta_end\ta_strand\ta_amino_acids\tb_orf\tb_contig\tb_start\tb_end\tb_strand\tb_amino_acids\tidentity\tcoverage\n";
  for (std::size_t i = 0; i < c.pairs.size(); i++)
    for (const ProteinPair& p : c.details[i].proteins) {
      Row row(out);
      row << c.pairs[i].name;
      for (const int side : {0, 1}) {
        const std::size_t genome = std::size_t((side ? c.pairs[i].second : c.pairs[i].first) - 'A');
        const int number = side ? p.b : p.a;
        const Orf& orf = c.orfs[genome].list[std::size_t(number)];
        const Place place = placeOf(c.genomes[genome], orf.start);
        row << number + 1 << place.contig << place.position << place.position + orf.end - orf.start - 1 << strandText(orf.strand) << orf.aa;
      }
      row << fixed(p.identity, 4) << fixed(p.coverage, 2);
    }
  return out;
}

// ---------------------------------------------------------------- VCF

namespace {

std::string percentCode(char c) {
  static const char* digits = "0123456789ABCDEF";
  const auto byte = static_cast<unsigned char>(c);
  return {'%', digits[byte >> 4], digits[byte & 15]};
}

// VCF 4.3 does not allow all characters in the name of a contig. The others are written as %XX. No name is used twice.
std::vector<std::string> vcfNames(const Genome& genome) {
  std::vector<std::string> out;
  std::set<std::string> used;
  for (const Contig& c : genome.contigs) {
    std::string name;
    for (const char x : c.name) {
      const bool allowed = x > ' ' && x < 127 && std::string_view("\\,\"'`()[]{}<>").find(x) == std::string_view::npos && !(name.empty() && (x == '*' || x == '='));
      name += allowed ? std::string(1, x) : percentCode(x);
    }
    while (!used.insert(name).second) name += "_";
    out.push_back(name);
  }
  return out;
}

std::string infoText(std::string_view text) {            // spaces, and the characters that have a meaning in INFO
  std::string out;
  for (const char x : text) out += x == ' ' ? "_" : x == ';' || x == '=' || x == ',' || x == '%' ? percentCode(x) : std::string(1, x);
  return out;
}

std::string oneLine(std::string text) {                  // a file name may hold any character, also a line end or a tab
  for (char& x : text) if ((x >= 0 && x < ' ') || x == 127) x = '_';
  return text;
}

std::string quoted(const std::string& text) {
  std::string out = "\"";
  for (const char x : oneLine(text)) { if (x == '"' || x == '\\') out += '\\'; out += x; }
  return out + "\"";
}

}  // namespace

// The first genome is the reference. Every SNP and indel is one record. Only indels that touch each other are written
// as one record: the base before the second one would be a base that the first one removes.
std::string variantsVcf(const Comparison& c, std::size_t pair) {
  const PairResult& result = c.pairs[pair];
  const PairDetail& detail = c.details[pair];
  const Genome &a = c.genomeOf(result.first), &b = c.genomeOf(result.second);
  const std::vector<std::string> namesA = vcfNames(a), namesB = vcfNames(b);
  const std::string first = "genome " + std::string(1, a.label), second = "genome " + std::string(1, b.label);
  std::string out = "##fileformat=VCFv4.3\n##source=" + std::string(PROGRAM) + " " + VERSION + "\n##reference=" + oneLine(a.file) + "\n"
    "##3GZ_compared_with=" + oneLine(b.file) + "\n"
    "##3GZ_note=" + (result.alignable() ? "Only the aligned blocks are compared. The table of blocks and the table of segments show which parts of " + first + " have no partner."
                                        : first + " and " + second + " are too different to compare base by base, so there are no records.") + "\n";
  for (std::size_t i = 0; i < a.contigs.size(); i++)
    out += "##contig=<ID=" + namesA[i] + ",length=" + std::to_string(a.contigs[i].length) + (namesA[i] == a.contigs[i].name ? "" : ",fasta_name=" + quoted(a.contigs[i].name)) + ">\n";
  out += "##FILTER=<ID=repeat,Description=\"In a repeat, or the allele also exists elsewhere in the other genome\">\n"
    "##FILTER=<ID=contig_end,Description=\"Less than " + std::to_string(S::endZone) + " bases from the end of a contig\">\n"
    "##FILTER=<ID=homopolymer,Description=\"Indel in a run of " + std::to_string(S::homopolymer) + " or more equal bases\">\n"
    "##FILTER=<ID=cluster,Description=\"Less than " + std::to_string(S::k) + " bases from another difference\">\n"
    "##INFO=<ID=TYPE,Number=1,Type=String,Description=\"SNP, INS (extra bases in " + second + "), DEL (missing bases in " + second + ") or DELINS (both at the same place)\">\n"
    "##INFO=<ID=B_CONTIG,Number=1,Type=String,Description=\"Contig of " + second + "\">\n"
    "##INFO=<ID=B_POS,Number=1,Type=Integer,Description=\"Position in " + second + ", on its forward strand\">\n"
    "##INFO=<ID=B_STRAND,Number=1,Type=String,Description=\"Strand of " + second + " that is aligned with " + first + "\">\n"
    "##INFO=<ID=GENE,Number=.,Type=Integer,Description=\"Number of the predicted gene of " + first + ", as in the table of variants\">\n"
    "##INFO=<ID=EFFECT,Number=.,Type=String,Description=\"Effect on the predicted gene\">\n"
    "##INFO=<ID=READS_1,Number=.,Type=String,Description=\"What the reads of " + first + " say about its own allele\">\n"
    "##INFO=<ID=READS_2,Number=.,Type=String,Description=\"What the reads of " + second + " say about its own allele\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
  if (!result.alignable()) return out;

  const std::vector<Variant>& list = detail.variants;
  for (std::size_t i = 0; i < list.size();) {
    const Variant& v = list[i];
    const int strand = detail.blocks[std::size_t(v.block)].strand;
    const std::size_t contig = std::size_t(a.contigAt(v.a)), begin = i;
    int at = v.a, zone = 0;
    std::string ref, alt;
    const char* type = "SNP";
    if (v.type == SNP) {
      ref = letterOf(v.ref); alt = letterOf(v.alt); i++;
    } else {
      const auto startOf = [](const Variant& w) { return w.type == DEL ? w.a : w.a + 1; };   // the next base of A after the base before
      const int from = startOf(v);
      int to = from;                                     // A[from, to) is missing in the second genome
      for (; i < list.size() && list[i].type != SNP && list[i].block == v.block && startOf(list[i]) == to; i++)
        if (list[i].type == DEL) to += list[i].length; else alt += insertedBases(list[i], strand, b);
      ref = letters(a.seq, from, to);
      type = ref.empty() ? "INS" : alt.empty() ? "DEL" : "DELINS";
      // VCF wants the base before the change. Before the first base of a contig it wants the base after the change.
      if (from > a.contigs[contig].start) { at = from - 1; const char base = letterOf(a.seq[std::size_t(at)]); ref.insert(ref.begin(), base); alt.insert(alt.begin(), base); }
      else { at = from; const char base = letterOf(a.seq[std::size_t(to)]); ref += base; alt += base; }
    }
    std::string genes, effects, reads[2];
    const auto add = [](std::string& values, const std::string& value) { values += (values.empty() ? "" : ",") + value; };
    for (std::size_t j = begin; j < i; j++) {
      zone |= list[j].zone;
      if (list[j].orf >= 0) add(genes, std::to_string(list[j].orf + 1));
      add(effects, infoText(EFFECT_NAME[list[j].effect]));
      for (const int side : {0, 1}) if (list[j].reads[side].verdict != NOT_TESTED) add(reads[side], VERDICT_NAME[list[j].reads[side].verdict]);
    }
    std::string filter = zone ? zoneText(zone) : "PASS";
    std::replace(filter.begin(), filter.end(), ',', ';');
    const std::size_t contigB = std::size_t(b.contigAt(v.b));
    std::string info = "TYPE=" + std::string(type) + ";B_CONTIG=" + infoText(namesB[contigB]) + ";B_POS=" + std::to_string(v.b - b.contigs[contigB].start + 1) + ";B_STRAND=" + strandText(strand);
    if (!genes.empty()) info += ";GENE=" + genes;
    info += ";EFFECT=" + effects;
    if (!reads[0].empty()) info += ";READS_1=" + reads[0];
    if (!reads[1].empty()) info += ";READS_2=" + reads[1];
    Row(out) << namesA[contig] << at - a.contigs[contig].start + 1 << "." << ref << alt << "." << filter << info;
  }
  return out;
}

// ---------------------------------------------------------------- the summary: every number of the report

namespace {

std::string decimal(double x) {                          // at most 10 decimals, without zeros at the end
  std::string out = fixed(x, 10);
  while (out.back() == '0') out.pop_back();
  if (out.back() == '.') out.pop_back();
  return out;
}
std::string decimal(const std::optional<double>& x) { return x ? decimal(*x) : "-"; }
std::string percent(double part, double whole) { return whole > 0 ? decimal(100 * part / whole) : "-"; }

struct Summary {
  std::string out = "scope\tname\tvalue\tunit\texplanation\n", scope;
  void add(const std::string& name, const std::string& value, const char* unit, const std::string& explanation) { Row(out) << scope << name << value << unit << explanation; }
  void add(const std::string& name, i64 value, const char* unit, const std::string& explanation) { add(name, std::to_string(value), unit, explanation); }
};

void addGenome(Summary& s, const Genome& g, const GenomeResult& r) {
  s.scope = "genome " + std::string(1, g.label);
  s.add("file", oneLine(g.file), "text", "The name of the file.");
  s.add("length", g.length, "bases", "All letters of the sequence, with unknown letters.");
  s.add("contigs", i64(g.contigs.size()), "contigs", "The number of separate sequences in the file.");
  s.add("n50", g.n50, "bases", "Half of the assembly is in contigs of this length or longer.");
  s.add("gc", percent(g.count[1] + g.count[2], g.known), "percent", "GC content: G and C divided by A, C, G and T.");
  for (std::size_t i = 0; i < 4; i++) s.add(std::string("bases_") + "ACGT"[i], g.count[i], "bases", std::string("The number of ") + "ACGT"[i] + " on the strand that the file shows.");
  s.add("unknown", g.unknown, "bases", "Unknown letters, for example N. They are never a match and never a SNP.");
  s.add("repeated", decimal(100 * r.repeated), "percent", "Known bases where no 21-mer is unique in its own genome.");
  s.add("distinct_kmers", r.distinctKmers, "21-mers", "Different words of 21 bases. A word and its reverse complement count as one.");
  s.add("total_kmers", r.totalKmers, "21-mers", "All words of 21 bases, with their copies.");
  s.add("predicted_proteins", r.orfs, "proteins", "Open reading frames of 100 amino acids or more.");
  s.add("gc_window", r.gcWindow, "bases", "The size of one window in the graph of the GC content.");
  s.add("sha256", r.sha256, "text", "Checksum of the sequence. Two genomes with the same checksum have the same bases.");
  s.add("canonical_sha256", r.canonical, "text", "A checksum that stays the same if a file starts at another point of the circle, on the other strand, or with another order of the contigs.");
}

void addReads(Summary& s, const Genome& g, const ReadStats& r) {
  const std::string genome = "genome " + std::string(1, g.label);
  s.scope = "reads of " + genome;
  s.add("reads", r.reads, "reads", std::string("Reads that 3GZ used.") + (r.capped ? " It stopped because the depth was high enough." : ""));
  s.add("bases", r.bases, "bases", "All bases of these reads.");
  s.add("shortest_read", r.minLength, "bases", "Length of the shortest read.");
  s.add("mean_read", decimal(r.meanLength), "bases", "Mean length of a read.");
  s.add("longest_read", r.maxLength, "bases", "Length of the longest read.");
  s.add("gc", percent(double(r.gc), double(r.bases - r.unknown)), "percent", "GC content of the reads.");
  s.add("mean_error", decimal(r.meanError), "probability", "Mean probability of a wrong base, from the quality values of the reads.");
  s.add("depth", decimal(r.baseDepth), "x", "Bases of the reads divided by the length of the genome.");
  s.add("kmer_depth", decimal(r.kmerDepth), "x", "Median number of times that a unique 21-mer of the assembly occurs in the reads.");
  s.add("assembly_in_reads", decimal(100 * r.seen), "percent", "Different 21-mers of the assembly that also occur in the reads.");
  s.add("missing_kmers", r.missing, "21-mers", "Different 21-mers of the assembly that do not occur in the reads.");
  s.add("reads_in_assembly", decimal(100 * r.foundShare), "percent", "21-mers of the reads that also occur in the assembly.");
  s.add("qv", decimal(r.qv), "Phred", "Quality value of the assembly: -10 x log10(probability of a wrong base). There is no value if no 21-mer is missing.");
  s.add("allele_limit", r.threshold, "reads", "An allele needs at least this many reads to be supported.");
}

// Differences of S::largeEvent bases or more, as the report lists them.
struct Event { int count = 0; i64 bases = 0; void add(int length) { count++; bases += length; } };
struct Events { Event onlyFirst, onlySecond, divergent, inverted, moved; };
Events eventsOf(const PairDetail& d) {
  Events out;
  for (const Variant& v : d.variants) if (v.type != SNP && v.length >= S::largeEvent) (v.type == DEL ? out.onlyFirst : out.onlySecond).add(v.length);
  for (const int side : {0, 1})
    for (const Segment& s : d.segments[side]) {
      if (s.length < S::largeEvent) continue;
      if (s.kind != "divergent") (side ? out.onlySecond : out.onlyFirst).add(s.length);
      else if (side == 0) out.divergent.add(s.length);   // its partner in the second genome is the same event
    }
  for (const Block& x : d.blocks) if (x.lengthA >= S::largeEvent && (x.inverted || x.moved)) (x.inverted ? out.inverted : out.moved).add(x.lengthA);
  return out;
}

void addPair(Summary& s, const Comparison& c, const PairResult& p, const PairDetail& d) {
  const Genome &a = c.genomeOf(p.first), &b = c.genomeOf(p.second);
  const std::string A(1, p.first), B(1, p.second);
  const auto reported = [&](int value) { return p.alignable() ? std::to_string(value) : "-"; };
  const int compared = p.total.matches + p.total.mismatches;
  s.scope = "pair " + p.name;
  s.add("mode", p.mode, "text", "'letters': 3GZ compares the genomes base by base. 'caution': the same, but ANI is below 90%. 'proteins': too different, so 3GZ compares only the proteins.");
  s.add("same_sequence", yesNo(p.sameLetters), "yes or no", "Every base of the two files is the same.");
  s.add("same_circle", yesNo(p.sameCircle), "yes or no", "The sequences are the same if we ignore the start point, the strand and the order of the contigs.");
  s.add("length_difference", std::abs(a.length - b.length), "bases", "Difference between the lengths of the two genomes.");
  s.add("gc_difference", decimal(std::abs(100 * double(a.count[1] + a.count[2]) / a.known - 100 * double(b.count[1] + b.count[2]) / b.known)), "percentage points", "Difference between the GC contents of the two genomes.");
  s.add("tetranucleotide_correlation", decimal(p.tetra), "-1 to 1", "Pearson correlation of the 256 z-scores of words of 4 bases.");

  s.add("shared_kmers", p.words.shared, "21-mers", "Different 21-mers that occur in both genomes.");
  s.add("jaccard", decimal(p.words.jaccard), "0 to 1", "Shared 21-mers divided by all different 21-mers of the two genomes.");
  s.add("mash_distance", decimal(p.words.mash), "0 to 1", "Estimated distance from the Jaccard index J: -1/21 x ln(2J / (1 + J)).");
  s.add("mash_identity", decimal(p.words.mashIdentity), "percent", "100 x (1 - Mash distance).");
  s.add("kmers_of_" + A + "_in_" + B, decimal(100 * p.words.containA), "percent", "Different 21-mers of genome " + A + " that genome " + B + " also has.");
  s.add("kmers_of_" + B + "_in_" + A, decimal(100 * p.words.containB), "percent", "Different 21-mers of genome " + B + " that genome " + A + " also has.");
  s.add("containment_identity", decimal(p.words.containIdentity), "percent", "Identity from the shared part of the smaller set of 21-mers.");

  s.add("ani", decimal(p.ani), "percent", "Average nucleotide identity: equal bases divided by all pairs of known bases. No value if the genomes are too different.");
  s.add("aligned_part_" + A, percent(p.aligned, a.length), "percent", "Bases of genome " + A + " that stand opposite a base of genome " + B + ".");
  s.add("aligned_part_" + B, percent(p.aligned, b.length), "percent", "Bases of genome " + B + " that stand opposite a base of genome " + A + ".");
  s.add("aligned_identity", decimal(p.alignedIdentity), "percent", "The identity of the aligned part, also if it is too small to report as ANI.");
  s.add("snps", reported(p.total.mismatches), "SNPs", "Single positions where the two genomes have different known bases.");
  s.add("snps_per_1000", p.alignable() ? decimal(1000 * double(p.total.mismatches) / compared) : "-", "SNPs per 1,000 bases", "SNPs divided by the pairs of known bases, times 1,000.");
  s.add("jukes_cantor_distance", decimal(p.distanceJC), "changes per base", "Distance that also counts repeated changes at one position: -3/4 x ln(1 - 4/3 x p).");
  if (p.alignable()) {
    s.add("transitions", p.transitions, "SNPs", "Changes between A and G, or between C and T.");
    s.add("transversions", p.transversions, "SNPs", "All other changes.");
    s.add("ts_tv", p.transversions ? decimal(double(p.transitions) / p.transversions) : "-", "ratio", "Transitions divided by transversions. If all changes were equally likely, it would be 0.5.");
    for (std::size_t x = 0; x < 16; x++)
      if (x / 4 != x % 4) s.add(std::string("snps_") + "ACGT"[x / 4] + "_to_" + "ACGT"[x % 4], p.snpsByChange[x], "SNPs", std::string("Base ") + "ACGT"[x / 4] + " in genome " + A + ", base " + "ACGT"[x % 4] + " in genome " + B + ".");
    const i64 small = std::count_if(d.variants.begin(), d.variants.end(), [](const Variant& v) { return v.type != SNP && v.length < S::largeEvent; });
    s.add("insertions", p.total.ins, "indels", "Places inside the blocks where genome " + B + " has extra bases.");
    s.add("inserted_bases", p.total.insBases, "bases", "All bases of these insertions.");
    s.add("deletions", p.total.del, "indels", "Places inside the blocks where bases of genome " + A + " are missing in genome " + B + ".");
    s.add("deleted_bases", p.total.delBases, "bases", "All bases of these deletions.");
    s.add("small_indels", small, "indels", "Insertions and deletions shorter than 50 bases.");
    // The zones: how certain is each call? One variant can be in more than one zone.
    const std::pair<int, std::string> zones[] = {{0, "without a warning"}, {REPEAT, "in a repeat, or with an allele that also exists elsewhere"}, {CONTIG_END, "less than 100 bases from the end of a contig"},
      {HOMOPOLYMER, "in a run of 6 or more equal bases"}, {CLUSTER, "less than 21 bases from another difference"}};
    for (const auto& [zone, words] : zones) {
      i64 snps = 0, indels = 0;
      for (const Variant& v : d.variants) if (zone ? v.zone & zone : !v.zone) (v.type == SNP ? snps : indels)++;
      s.add("snps_" + zoneText(zone), snps, "SNPs", "SNPs " + words + ".");
      s.add("indels_" + zoneText(zone), indels, "indels", "Insertions and deletions " + words + ".");
    }
    int windows = 0, withoutSnp = 0;
    for (std::size_t w = 0; w < p.windows.aligned.size(); w++) if (p.windows.aligned[w] >= 500) { windows++; withoutSnp += !p.windows.snps[w]; }
    s.add("windows", windows, "windows", "Windows of 1,000 bases of genome " + A + " with 500 or more aligned bases.");
    s.add("windows_without_snp", withoutSnp, "windows", "These windows without any SNP.");
  }

  // The ledger: every base of each genome is in exactly one of five groups.
  for (const auto& [label, other, l] : {std::tuple(A, B, p.ledgerA), std::tuple(B, A, p.ledgerB)}) {
    s.add("bases_same_" + label, l.same, "bases", "Bases of genome " + label + " with the same base in genome " + other + ".");
    s.add("bases_different_" + label, l.snp, "bases", "Bases of genome " + label + " with another base in genome " + other + ".");
    s.add("bases_unknown_" + label, l.unknown, "bases", "Pairs of bases in which one of the letters is unknown.");
    s.add("bases_in_indels_" + label, l.indel, "bases", "Bases of genome " + label + " inside a block, without a partner.");
    s.add("bases_unaligned_" + label, l.unaligned, "bases", "Bases of genome " + label + " outside all blocks. The five groups together are the whole genome.");
  }
  s.add("blocks", p.blocks, "blocks", "Aligned pieces. Every base is in at most one block.");
  s.add("inverted_blocks", p.inverted, "blocks", "Blocks on the other strand than most of their contig.");
  s.add("moved_blocks", p.moved, "blocks", "Blocks that are not in the common order.");

  const Events events = eventsOf(d);
  const auto addEvent = [&](const std::string& name, const Event& e, const std::string& words) {
    s.add(name, e.count, "events", words + ", 50 bases or more.");
    s.add(name + "_bases", e.bases, "bases", "All bases of these events" + std::string(name == "divergent" ? " in genome " + A : "") + ".");
  };
  addEvent("only_" + A, events.onlyFirst, "Pieces that only genome " + A + " has");
  addEvent("only_" + B, events.onlySecond, "Pieces that only genome " + B + " has");
  addEvent("divergent", events.divergent, "Places where both genomes have a piece of similar size, but the pieces do not align");
  addEvent("inverted", events.inverted, "Blocks on the opposite strand");
  addEvent("moved", events.moved, "Blocks at another place, on the same strand");

  s.add("aai", decimal(p.aai), "percent", "Average amino acid identity: the mean identity of all pairs of matching proteins.");
  s.add("protein_pairs", p.proteinPairs, "pairs", "Pairs of proteins that are the best hit of each other.");
  s.add("protein_pairs_identical", p.proteinsIdentical, "pairs", "Pairs of proteins with exactly the same amino acids in the aligned part.");
  s.add("proteins_of_" + A + "_with_partner", percent(p.proteinPairs, p.proteinsA), "percent", "Predicted proteins of genome " + A + " that are in a pair.");
  s.add("proteins_of_" + B + "_with_partner", percent(p.proteinPairs, p.proteinsB), "percent", "Predicted proteins of genome " + B + " that are in a pair.");
  if (p.alignable()) {
    const char* const words[EFFECTS] = {"outside all predicted genes", "that do not change the amino acid", "that change one amino acid", "that make a new stop codon", "that remove a stop codon", "in a start codon",
      "that shift the reading frame", "that add or remove complete codons only", "that cut a predicted gene or remove it", "in a codon with an unknown base"};
    for (std::size_t e = 0; e < EFFECTS; e++) {
      std::string name = "effect_" + std::string(EFFECT_NAME[e]);
      std::replace_if(name.begin(), name.end(), [](char x) { return x == ' ' || x == '-'; }, '_');
      s.add(name, p.byEffect[e], "variants", std::string("SNPs and indels ") + words[e] + ".");
    }
  }
  for (const auto& [genome, j] : p.reads) {
    const std::string who = "reads_" + std::string(1, genome) + "_", ending = std::string(" the base of genome ") + genome + ".";
    s.add(who + "supported", j.supported, "variants", "Differences where the reads show" + ending);
    s.add(who + "contradicted", j.contradicted, "variants", "Differences where the reads show the other base, not" + ending + " This is probably an assembly error.");
    s.add(who + "mixed", j.mixed, "variants", "Differences where the reads show both bases.");
    s.add(who + "unclear", j.unclear, "variants", "Differences that the reads cannot decide.");
  }
}

void addThree(Summary& s, const Three& t) {
  s.scope = "three genomes";
  s.add("core", t.core, "bases", "Bases of genome A that are aligned in both other genomes.");
  const std::pair<const char*, int> odd[] = {{"A", t.oddA}, {"B", t.oddB}, {"C", t.oddC}};
  for (const auto& [genome, count] : odd) s.add(std::string("odd_") + genome, count, "bases", std::string("Core positions where only genome ") + genome + " has a different base.");
  s.add("all_differ", t.allDiffer, "bases", "Core positions where the three genomes have three different bases.");
  if (t.branch) for (std::size_t i = 0; i < 3; i++) s.add(std::string("branch_") + "ABC"[i], decimal(100 * (*t.branch)[i]), "percent", std::string("Distance of genome ") + "ABC"[i] + " from the common point of the three genomes.");
}

}  // namespace

std::string summaryTsv(const Comparison& c) {
  Summary s;
  s.scope = "all";
  s.add("version", VERSION, "text", "The version of 3GZ that made this file.");
  s.add("checksum", c.digest, "text", "Checksum of all results. The same files and the same version give the same checksum.");
  for (std::size_t i = 0; i < c.genomes.size(); i++) {
    addGenome(s, c.genomes[i], c.genomeResults[i]);
    if (c.genomeResults[i].reads) addReads(s, c.genomes[i], *c.genomeResults[i].reads);
  }
  s.scope = "all";
  for (const auto& [genomes, count] : c.sharing) {
    const std::string where = genomes.size() == c.genomes.size() ? "in all genomes." : genomes.size() == 1 ? "only in genome " + genomes + "."
      : "in genomes " + genomes.substr(0, 1) + " and " + genomes.substr(1) + ", but not in the third genome.";
    s.add("kmers_" + genomes, count, "21-mers", "Different 21-mers that occur " + where);
  }
  for (std::size_t i = 0; i < c.pairs.size(); i++) addPair(s, c, c.pairs[i], c.details[i]);
  if (c.three) addThree(s, *c.three);
  return s.out;
}

}  // namespace gz
