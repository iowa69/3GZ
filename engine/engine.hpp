// engine.hpp - the data and the functions of the 3GZ engine. The engine draws nothing and prints nothing.
//
// Positions. A genome is one array of small numbers: A=0 C=1 G=2 T=3, 4 = unknown letter (N, R, Y ...),
// 5 = wall. There is a wall before, between and after the contigs, so no match can run across two contigs.
// "Oriented B" is the array of genome B as it is (strand 0) or its reverse complement (strand 1).
// Position p on one strand is seq.size()-1-p on the other strand.
#pragma once
#include <array>
#include <filesystem>
#include <map>

#include "core.hpp"
#include "settings.hpp"

namespace gz {

using Seq = std::vector<u8>;
constexpr u8 UNKNOWN = 4, WALL = 5;

// ---------------------------------------------------------------- files (gzip.cpp, fasta.cpp)

struct Warning { std::string code, text; };
using Warnings = std::vector<Warning>;

// Sends the plain bytes of a file to sink, piece by piece, gzip or not (the content decides, not the name).
// All gzip members are read, and each CRC-32 and size is checked. sink returns false when it has enough data.
// Throws InputError "NAME: reason" for a missing, empty, cut or damaged file.
void readPlain(const std::filesystem::path& file, const std::function<bool(const u8* data, std::size_t size)>& sink);

std::string fileName(const std::filesystem::path& file);  // the last part of the path, as UTF-8
// Looks at the first bytes and explains the most common wrong files (ZIP, GenBank, web page, reads instead of a genome ...).
void checkFileKind(const std::string& name, const u8* head, std::size_t size, bool wantReads);
std::string showByte(u8 c);                              // a byte in an error message

struct Contig {
  std::string name, title;                               // title = the whole header line
  int start = 0, length = 0;                             // start = position in Genome::seq
  int gc = 0, known = 0, unknown = 0;
};

struct Genome {
  char label = 'A';
  std::string file, title;
  std::vector<Contig> contigs;
  Seq seq, reverse;                                      // reverse = reverse complement of seq
  int length = 0, known = 0, unknown = 0, n50 = 0;
  std::array<int, 4> count{};                            // A C G T
  int contigAt(int p) const;                             // index of the contig that holds position p
};

Genome readGenome(const std::filesystem::path& file, char label, Warnings& warnings, Run& run);
Seq reverseComplement(const u8* seq, std::size_t size);
std::string letters(const Seq& seq, int from, int to);   // "ACGTN|"
std::string canonicalChecksum(const Genome& genome, Run& run);   // the same for any start point, strand or order of the contigs

// ---------------------------------------------------------------- k-mers (kmers.cpp)

constexpr u64 KMER_MASK = (u64(1) << (2 * S::k)) - 1;

// Calls visit(start, strand, kmer) for each k-mer in seq[from, to) without unknown letters.
// kmer = the smaller one of the two strands (2 bits for each base). strand 1 = the reverse strand is smaller.
template <class F>
inline void forEachKmer(const u8* seq, int from, int to, F&& visit) {
  u64 forward = 0, back = 0;
  int run = 0;
  for (int i = from; i < to; i++) {
    const u64 c = seq[i];
    if (c > 3) { run = 0; continue; }
    forward = (forward << 2 | c) & KMER_MASK;
    back = back >> 2 | (3 - c) << (2 * S::k - 2);
    if (++run < S::k) continue;
    if (forward <= back) visit(i - S::k + 1, 0, forward); else visit(i - S::k + 1, 1, back);
  }
}

// Hash table of all canonical k-mers of a sequence. Open addressing, a power of two of slots.
class KmerTable {
 public:
  KmerTable() = default;
  KmerTable(const u8* seq, int size, const Run* run = nullptr);   // run = for the Stop button
  int find(u64 kmer) const;                              // slot, or -1 if the genome does not have this k-mer
  void findAll(const u64* kmers, int* found, int n) const;   // find() for a list of k-mers: much faster, because the table is larger than the cache
  int slots() const { return int(key.size()); }
  u64 kmerAt(int slot) const { return key[std::size_t(slot)]; }
  int count(int slot) const { return copies[std::size_t(slot)]; }   // copies in the genome, 0 = empty slot, at most 65535
  int first(int slot) const { return int(where[std::size_t(slot)] >> 1); }          // start of the first copy
  int firstStrand(int slot) const { return int(where[std::size_t(slot)] & 1); }
  int distinct = 0, total = 0;
 private:
  std::vector<u64> key;
  std::vector<u32> where;
  std::vector<u16> copies;
  u64 mask = 0;
};

Seq uniqueCoverage(const Seq& seq, const KmerTable& table);   // 1 where at least one k-mer over this position occurs exactly once

struct KmerSimilarity {
  int shared = 0, distinctA = 0, distinctB = 0;
  double jaccard = 0, containA = 0, containB = 0;
  std::optional<double> mash, mashIdentity, containIdentity;
};
KmerSimilarity kmerSimilarity(const KmerTable& a, const KmerTable& b, Pool& pool);
// How many distinct k-mers are in which genomes. Order for three genomes: A, B, C, AB, AC, BC, ABC. Zero counts are listed too.
std::vector<std::pair<std::string, int>> kmerSharing(const std::vector<const KmerTable*>& tables, Pool& pool);
std::vector<double> tetraZ(const Genome& genome);        // 256 z-scores (Teeling et al. 2004)
int gcWindowSize(const Genome& genome);
std::vector<std::optional<double>> gcWindows(const Genome& genome, int size);   // percent, rounded to 2 decimals

// ---------------------------------------------------------------- alignment (anchors.cpp, align.cpp)

// M = bases side by side, D = bases only in A, I = bases only in B, X = replaced: length bases of A by lengthB bases of B.
struct Op { char type; int length; int lengthB = 0; };

struct Block {
  int strand = 0;
  int a = 0, b = 0;                                      // start on A, and start on oriented B
  int lengthA = 0, lengthB = 0;
  std::vector<Op> ops;                                   // only M, D and I; begins and ends with M; indels are left-aligned
  int matches = 0, mismatches = 0;                       // set by callVariants
  int forwardB = 0, contigA = 0, contigB = 0;            // set by classifyBlocks; forwardB = lowest position on forward B
  bool inverted = false, moved = false;
};

struct Alignment { std::vector<Block> blocks; int mems = 0; };   // blocks sorted by a; every base of A and of B is in at most one block

// label = " (A and B)", added to the text of each step. Calls run.step() exactly 3 times.
Alignment buildBlocks(const Genome& A, const KmerTable& tableA, const Genome& B, const KmerTable& tableB, Run& run, const std::string& label);

// ---------------------------------------------------------------- differences (variants.cpp)

enum VariantType : u8 { SNP = 0, INS = 1, DEL = 2 };
inline const char* const TYPE_NAME[3] = {"SNP", "INS", "DEL"};
enum Zone : u8 { REPEAT = 1, CONTIG_END = 2, HOMOPOLYMER = 4, CLUSTER = 8 };
std::string zoneText(int zone);                          // "clear", or for example "repeat,cluster"

enum Effect : u8 { OUTSIDE, SYNONYMOUS, MISSENSE, STOP_GAINED, STOP_LOST, START_CODON, FRAMESHIFT, IN_FRAME, GENE_CUT, EFFECT_UNKNOWN, EFFECTS };
inline const char* const EFFECT_NAME[EFFECTS] = {"outside ORFs", "synonymous", "missense", "stop gained", "stop lost", "start codon", "frameshift", "in-frame indel", "gene cut or lost", "unknown"};
enum Verdict : u8 { NOT_TESTED, SUPPORTED, CONTRADICTED, MIXED, UNCLEAR, VERDICTS };
inline const char* const VERDICT_NAME[VERDICTS] = {"not tested", "supported", "contradicted", "mixed", "unclear"};

struct Evidence { Verdict verdict = NOT_TESTED; std::optional<double> own, other; };   // own, other = median reads for each allele

struct Variant {
  VariantType type = SNP;
  int block = 0;
  int a = 0, b = 0;                                      // forward positions. INS: a = base before. DEL: a = first missing base
  int orientedB = 0;                                     // INS: first inserted base on oriented B
  int length = 1;
  u8 ref = UNKNOWN, alt = UNKNOWN;                       // SNP only; alt is on the strand of A
  int last = 0;                                          // the right-most equal position of an indel on A
  u8 zone = 0;
  int orf = -1;                                          // predicted gene of A (index), or -1
  u8 effect = OUTSIDE;
  int aaFrom = -1, aaTo = -1, codon = 0;                 // codes of AMINO; codon counts from 1
  Evidence reads[2];                                     // reads of the first and of the second genome
};

struct Totals { int matches = 0, mismatches = 0, unknownPairs = 0, ins = 0, del = 0, insBases = 0, delBases = 0; };

struct Called {
  std::vector<Variant> variants;                         // sorted along the blocks
  Totals total;
  Seq alignedA, alignedB;                                // 0 = not in a block, 1 = known pair, 2 = indel in a block, 3 = pair with an unknown letter
};
Called callVariants(const Genome& A, const Genome& B, Alignment& alignment);

void flagZones(std::vector<Variant>& variants, const Genome& A, const Genome& B, const Alignment& alignment,
               const Seq& uniqueA, const Seq& uniqueB, const KmerTable& tableA, const KmerTable& tableB, Pool& pool);

struct Segment {                                         // a part of a contig that is not in a block
  int contig = 0, start = 0, length = 0;
  std::string kind;                                      // whole_contig, contig_edge, inside or divergent
  std::optional<double> elsewhere;                       // share of its k-mers that the other genome has
  double repeated = 0;                                   // share of its bases without a unique k-mer
  std::optional<int> partner;                            // length of the segment that lies opposite
};
std::vector<Segment> findSegments(const Genome& genome, const Seq& aligned, const Seq& unique, const KmerTable& other, Run& run);
void pairSegments(std::vector<Segment>& ofA, std::vector<Segment>& ofB, const std::vector<Block>& blocks, int lastB);

struct Note { std::string code, contigA, contigB; std::optional<int> firstBaseOfAInB; };   // reverse_strand, start_point
std::vector<Note> classifyBlocks(const Genome& A, const Genome& B, Alignment& alignment);

// ---------------------------------------------------------------- proteins (proteins.cpp)

inline const char* const AMINO = "ARNDCQEGHILKMFPSTWYV*X";

struct Orf {
  int strand = 0, start = 0, end = 0;                    // forward positions; end is not included; the stop codon is included
  int oriented = 0;                                      // start on the own strand
  int aa = 0;
  std::vector<u8> protein;                               // codes of AMINO
};
struct Orfs { std::vector<Orf> list; std::vector<int> owner; };   // owner[p] = index of the gene at p, or -1
Orfs predictOrfs(const Genome& genome);

struct ProteinPair { int a = 0, b = 0; double identity = 0, coverage = 0; };   // percent
struct ProteinComparison { std::vector<ProteinPair> pairs; std::optional<double> aai; int countA = 0, countB = 0, identical = 0; double shareUsed = 0; };
ProteinComparison compareProteins(const std::vector<Orf>& a, const std::vector<Orf>& b, Run& run);   // does not call run.step()

void variantEffects(std::vector<Variant>& variants, const Genome& A, const Orfs& orfs, const Seq& alignedA);

// ---------------------------------------------------------------- reads (reads.cpp)

struct ReadStats {
  int files = 0;
  i64 reads = 0, bases = 0, unknown = 0, gc = 0, words = 0, wordsFound = 0;
  int minLength = 0, maxLength = 0;
  bool capped = false;
  double errorSum = 0;
  std::vector<double> quality;                           // mean quality at each position of the read, 2 decimals
  // from assessAssembly:
  double meanLength = 0, baseDepth = 0, kmerDepth = 0;
  std::vector<int> histogram;
  int missing = 0, distinct = 0;
  double seen = 0;
  std::optional<double> qv;
  double meanError = 0, foundShare = 0;
  int threshold = 0;
};
using ReadCounts = std::vector<std::vector<u16>>;        // [genome][slot of its k-mer table], at most 65535

// Reads FASTQ files and counts k-mers for all genomes. own = the genome that these reads belong to.
ReadCounts countReads(const std::vector<std::filesystem::path>& files, const std::vector<const KmerTable*>& tables, int own,
                      int genomeLength, ReadStats& stats, Warnings& warnings, Run& run);
void assessAssembly(const KmerTable& table, const std::vector<u16>& count, int genomeLength, ReadStats& stats);

struct Judged { int supported = 0, contradicted = 0, mixed = 0, unclear = 0; };
// side 0 = the reads belong to the first genome (x), 1 = to the second (y). countX, countY = the counts of these reads in both tables.
Judged judgeVariants(std::vector<Variant>& variants, int side, const Genome& x, const Genome& y, const KmerTable& tableX, const KmerTable& tableY,
                     const std::vector<u16>& countX, const std::vector<u16>& countY, int threshold, Pool& pool);

// ---------------------------------------------------------------- the whole comparison (compare.cpp)

struct Input { std::filesystem::path fasta; std::vector<std::filesystem::path> reads; };

struct Ledger { int same = 0, snp = 0, unknown = 0, indel = 0, unaligned = 0; };   // every base of a genome, counted once
struct Windows { int size = 1000; std::vector<int> offsets, snps, indels, aligned; };   // along the first genome

struct PairResult {
  std::string name;                                      // "AB", "AC" or "BC"
  char first = 'A', second = 'B';
  std::string mode;                                      // letters, caution or proteins
  bool copies = false, sameLetters = false, sameCircle = false;
  KmerSimilarity words;
  Totals total;
  int aligned = 0;                                       // pairs of bases, known or not
  double afA = 0, afB = 0;
  std::optional<double> ani, alignedIdentity, distanceJC, tetra;
  Ledger ledgerA, ledgerB;
  int blocks = 0, inverted = 0, moved = 0, snpClear = 0, transitions = 0, transversions = 0;
  std::vector<Note> notes;
  std::array<int, 16> snpsByChange{};                    // [ref * 4 + alt]
  int clear = 0, flagged = 0;                            // variants without / with a zone flag
  std::array<int, EFFECTS> byEffect{};
  std::map<int, int> indelLengths;                       // +3 = three extra bases in the second genome
  Windows windows;
  std::optional<double> aai;
  int proteinPairs = 0, proteinsIdentical = 0, proteinsA = 0, proteinsB = 0;
  double proteinShare = 0;
  std::map<char, Judged> reads;                          // by the letter of the genome that has reads
  bool alignable() const { return mode != "proteins"; }
};

struct PairDetail { std::vector<Variant> variants; std::vector<Block> blocks; std::vector<Segment> segments[2]; std::vector<ProteinPair> proteins; Seq alignedA; };

struct GenomeResult {
  std::string sha256, canonical;
  int distinctKmers = 0, totalKmers = 0, orfs = 0, gcWindow = 0;
  double repeated = 0;
  std::vector<std::optional<double>> gcTrack;
  std::optional<ReadStats> reads;
};

struct Three { int core = 0, oddA = 0, oddB = 0, oddC = 0, allDiffer = 0; std::optional<std::array<double, 3>> branch; };

struct Comparison {
  std::vector<Genome> genomes;
  std::vector<GenomeResult> genomeResults;
  std::vector<Orfs> orfs;                                // Orfs::owner is empty here: it is large, and only the comparison needs it
  std::vector<PairResult> pairs;                         // AB, or AB AC BC
  std::vector<PairDetail> details;                       // in the same order as pairs
  std::vector<std::pair<std::string, int>> sharing;
  std::optional<Three> three;
  Warnings warnings;
  std::string digest;                                    // SHA-256 of all numbers; no names, dates or paths
  const Genome& genomeOf(char label) const { return genomes[std::size_t(label - 'A')]; }
};

int stepCount(const std::vector<Input>& inputs);         // for Run::steps
Comparison compareGenomes(const std::vector<Input>& inputs, Run& run);

// All results without the long lists, as JSON. made = "2026-12-28 12:03" or empty; it is not part of the digest.
std::string resultsJson(const Comparison& c, const std::string& made = "");

// ---------------------------------------------------------------- lists as files (tables.cpp)

std::string variantsTsv(const Comparison& c);
std::string blocksTsv(const Comparison& c);
std::string segmentsTsv(const Comparison& c);
std::string proteinsTsv(const Comparison& c);            // pairs of matching predicted proteins
std::string summaryTsv(const Comparison& c);             // every number of the report: scope, name, value, unit, explanation
std::string variantsVcf(const Comparison& c, std::size_t pair);   // VCF 4.3, the first genome of the pair is the reference

// ---------------------------------------------------------------- the report (report.cpp)

std::string reportHtml(const Comparison& c, const std::string& made);   // one HTML file with everything inside

}  // namespace gz
