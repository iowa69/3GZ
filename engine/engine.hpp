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
#include <span>
#if defined(_MSC_VER) && defined(_M_X64)
#include <xmmintrin.h>
#endif

#include "core.hpp"
#include "settings.hpp"

namespace gz {

using Seq = std::vector<u8>;
constexpr u8 UNKNOWN = 4, WALL = 5;

// Asks the processor to load this place now, because we need it soon. Most of the time of a large table is
// waiting for memory; with a batch of requests we wait only once. This never changes a result.
inline void prefetch(const void* place) {
#if defined(__GNUC__) || defined(__clang__)
  __builtin_prefetch(place);
#elif defined(_MSC_VER) && defined(_M_X64)
  _mm_prefetch(static_cast<const char*>(place), _MM_HINT_T0);
#else
  static_cast<void>(place);
#endif
}

// ---------------------------------------------------------------- files (gzip.cpp, fasta.cpp)

struct Warning { std::string code, text; };
using Warnings = std::vector<Warning>;

std::string fileName(const std::filesystem::path& file);  // the last part of the path, as UTF-8
// The names of files for the user: without folders. Many programs always write the same name, so files with the same name get one folder in front:
// the nearest one that is different for all of them, "sample1/contigs.fasta" and "sample2/contigs.fasta". An empty path has an empty name.
std::vector<std::string> shownNames(const std::vector<std::filesystem::path>& files);

struct SourceFile {
  std::filesystem::path path;
  std::string name;                                      // from shownNames(), for messages and for the report
  std::span<const u8> memory = {};                       // the bytes of the file, if they are already in memory. Then path is not used
};

// Sends the plain bytes of a file to sink, piece by piece, gzip or not (the content decides, not the name).
// All gzip members are read, and each CRC-32 and size is checked. sink returns false when it has enough data.
// Throws InputError "NAME: reason" for a missing, empty, cut or damaged file.
void readPlain(const SourceFile& file, const std::function<bool(const u8* data, std::size_t size)>& sink);
void mustBeFile(const SourceFile& file);                 // throws InputError "NAME: reason" for a folder, a pipe or a missing file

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
  std::vector<std::pair<int, char>> ambiguous;           // position and letter of each R, Y, K, M, S, W, B, D, H or V, sorted. seq has only UNKNOWN there
  int length = 0, known = 0, unknown = 0, n50 = 0;
  std::array<int, 4> count{};                            // A C G T
  int contigAt(int p) const;                             // index of the contig that holds position p
};

Genome readGenome(const SourceFile& file, char label, Warnings& warnings, Run& run);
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
  int slots() const { return int(entry.size()); }
  u64 kmerAt(int slot) const { return entry[std::size_t(slot)] >> 16; }
  int count(int slot) const { return int(entry[std::size_t(slot)] & 65535); }       // copies in the genome, 0 = empty slot, at most 65535
  int first(int slot) const { return int(where[std::size_t(slot)] >> 1); }          // start of the first copy
  int firstStrand(int slot) const { return int(where[std::size_t(slot)] & 1); }
  int distinct = 0, total = 0;
 private:
  std::vector<u64> entry;                                // k-mer (42 bits) and number of copies (16 bits), 0 = empty slot
  std::vector<u32> where;
  u64 mask = 0;
};

Seq uniqueCoverage(const Seq& seq, const KmerTable& table);   // 1 where at least one k-mer over this position occurs exactly once

struct KmerSimilarity {
  int shared = 0, distinctA = 0, distinctB = 0;
  double jaccard = 0, containA = 0, containB = 0;
  std::optional<double> mash, mashIdentity, containIdentity;
};
KmerSimilarity kmerSimilarity(int shared, int distinctA, int distinctB);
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
  bool otherContig = false;                              // moved to another contig, for example a plasmid that is now in the chromosome
};

struct Alignment { std::vector<Block> blocks; int mems = 0; };   // blocks sorted by a; every base of A and of B is in at most one block

// label = " (A and B)", added to the text of each step. Calls run.step() exactly 3 times.
Alignment buildBlocks(const Genome& A, const KmerTable& tableA, const Genome& B, const KmerTable& tableB, Run& run, const std::string& label);

// ---------------------------------------------------------------- differences (variants.cpp)

enum VariantType : u8 { SNP = 0, INS = 1, DEL = 2 };
inline const char* const TYPE_NAME[3] = {"SNP", "INS", "DEL"};
enum Zone : u8 { REPEAT = 1, CONTIG_END = 2, HOMOPOLYMER = 4, CLUSTER = 8, GAP = 16 };   // GAP = an indel at an assembly gap, see markGaps(). It has no other flag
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
  // The codon (from 1) and its amino acid (codes of AMINO) before and after. An indel has only the codon where the change begins.
  // If it brings a stop codon, codon is the place of this new stop codon in the changed gene, and aaTo is the stop.
  int aaFrom = -1, aaTo = -1, codon = 0;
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
  std::string kind;                                      // whole_contig, contig_edge or inside; divergent = faces a partner of similar size; extra_copy = the other genome has at least S::copyShare of its k-mers; assembly_gap: see markGaps()
  std::optional<double> elsewhere;                       // share of its k-mers that the other genome has
  double repeated = 0;                                   // share of its bases without a unique k-mer
  std::optional<int> partner;                            // length of the segment that lies opposite
};
std::vector<Segment> findSegments(const Genome& genome, const Seq& aligned, const Seq& unique, const KmerTable& other, Run& run);
void pairSegments(std::vector<Segment>& ofA, std::vector<Segment>& ofB, const std::vector<Block>& blocks, const Genome& A, const Genome& B);

struct Range { int from = 0, to = 0; };                  // to is not included
// Assembly gaps: runs of S::unknownRun or more unknown letters. An indel or a segment is an "assembly gap" and not a difference if at least half of its
// letters are in such a run, or if the other genome has such a run at the same place: then nobody knows if these bases are missing there.
// Call this after flagZones() and findSegments(), and before pairSegments(). It returns the places in A and in B where one of the genomes is unknown, sorted.
std::array<std::vector<Range>, 2> markGaps(std::vector<Variant>& variants, std::vector<Segment>& ofA, std::vector<Segment>& ofB, const std::vector<Block>& blocks, const Genome& A, const Genome& B);
std::vector<Range> unknownRuns(const Genome& genome);

// reverse_strand or start_point. start_point: base firstAlignedBaseOfA of contigA stands opposite base firstBaseOfAInB of contigB;
// the bases of contigA before it have no partner. Both count from 1.
struct Note { std::string code, contigA, contigB; std::optional<int> firstBaseOfAInB; int firstAlignedBaseOfA = 1; };
std::vector<Note> classifyBlocks(const Genome& A, const Genome& B, Alignment& alignment);

// ---------------------------------------------------------------- proteins (proteins.cpp)

inline const char* const AMINO = "ARNDCQEGHILKMFPSTWYV*X";

struct Orf {
  int strand = 0, start = 0, end = 0;                    // forward positions; end is not included; the stop codon is included
  int oriented = 0;                                      // start on the own strand
  int aa = 0;
  std::vector<u8> protein;                               // codes of AMINO
};
struct ProteinWords;                                     // see proteins.cpp
struct Orfs {
  std::vector<Orf> list;                                 // the longest first
  std::vector<int> owner;                                // owner[p] = index of the gene at p, or -1
  std::shared_ptr<const ProteinWords> words;             // for compareProteins
  std::vector<int> number;                               // number[i] = the number of gene list[i] along the genome, from 1: contig after contig, by start. 1 = the first gene of the first contig
};
Orfs predictOrfs(const Genome& genome, int geneticCode = S::geneticCode);   // 11, or 4: there TGA is no stop codon. The letters of the proteins are always those of code 11

struct ProteinPair { int a = 0, b = 0; double identity = 0, coverage = 0; };   // percent
// Why does a protein have no partner? EXTRA_COPY = the other genome has exactly this protein, but fewer copies of it. CLOSER_PAIR = the most similar
// protein of the other genome is closer to another protein. NOT_SIMILAR = no protein reaches S::protIdentity and S::protCoverage.
enum Lone : u8 { EXTRA_COPY, CLOSER_PAIR, NOT_SIMILAR, LONES };
inline const char* const LONE_NAME[LONES] = {"extra copy", "closer pair", "not similar"};
// hit = the most similar protein of the other genome, or -1. identity and coverage of this hit in percent, as in ProteinPair.
struct LoneProtein { int protein = 0, hit = -1; u8 why = NOT_SIMILAR; double identity = 0, coverage = 0; };
struct ProteinComparison {
  std::vector<ProteinPair> pairs;
  std::vector<LoneProtein> alone[2];                     // proteins of a and of b without a partner
  std::optional<double> aai;
  int countA = 0, countB = 0, identical = 0;
  double shareUsed = 0;
};
ProteinComparison compareProteins(const Orfs& first, const Orfs& second, Run& run);   // does not call run.step()

void variantEffects(std::vector<Variant>& variants, const Genome& A, const Genome& B, const std::vector<Block>& blocks, const Orfs& orfs, const Seq& alignedA);

// ---------------------------------------------------------------- reads (reads.cpp)

struct Unsupported { int contig = 0, start = 0, length = 0, words = 0; };   // start = position in the contig, from 0. words = 21-mers in a row that no read has. See walkContigs()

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
  // Median count of the 21-mers that the genome has once: in each contig, and in each window of gcTrack. Empty if there is no such 21-mer.
  std::vector<std::optional<double>> contigDepth, depthTrack;
  std::vector<Unsupported> unsupported;                  // stretches of the assembly that no read supports: the 200 longest, the longest first
  int unsupportedCount = 0, unsupportedBases = 0;        // of all of them
};
using ReadCounts = std::vector<std::vector<u16>>;        // [genome][slot of its k-mer table], at most 65535

// Reads FASTQ files and counts k-mers for all genomes. own = the genome that these reads belong to.
ReadCounts countReads(std::span<const SourceFile> files, const std::vector<const KmerTable*>& tables, int own,
                      int genomeLength, ReadStats& stats, Warnings& warnings, Run& run);
void assessAssembly(const Genome& genome, const KmerTable& table, const std::vector<u16>& count, int window, ReadStats& stats, Pool& pool);   // window = gcWindow

struct Judged { int supported = 0, contradicted = 0, mixed = 0, unclear = 0; };
// side 0 = the reads belong to the first genome (x), 1 = to the second (y). countX, countY = the counts of these reads in both tables.
Judged judgeVariants(std::vector<Variant>& variants, int side, const Genome& x, const Genome& y, const KmerTable& tableX, const KmerTable& tableY,
                     const std::vector<u16>& countX, const std::vector<u16>& countY, int threshold, Pool& pool);

// ---------------------------------------------------------------- the whole comparison (compare.cpp)

struct Input {
  std::filesystem::path fasta;
  std::vector<std::filesystem::path> reads;
  std::span<const u8> memory = {};                       // the content of fasta, if it is already in memory (the example). Then fasta is only a name
};

struct Ledger { int same = 0, snp = 0, unknown = 0, indel = 0, unaligned = 0; };   // every base of a genome, counted once
struct Gaps { int count = 0, bases = 0, proteins = 0; };   // indels and segments of one genome at assembly gaps, their bases, and the proteins without a partner that touch unknown letters of one of the genomes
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
  Gaps gapsA, gapsB;                                     // these bases are also in the ledger: indel and unaligned
  int blocks = 0, inverted = 0, moved = 0, snpClear = 0, transitions = 0, transversions = 0;
  std::vector<Note> notes;
  std::array<int, 16> snpsByChange{};                    // [ref * 4 + alt]
  int clear = 0, flagged = 0;                            // variants without / with a zone flag
  std::array<int, EFFECTS> byEffect{};
  int stopCodons = 0;                                    // different codons that became a stop codon: two SNPs of one codon make one stop codon
  std::map<int, int> indelLengths;                       // +3 = three extra bases in the second genome. Without assembly gaps
  Windows windows;
  std::optional<int> denseSnps;                          // chance alone almost never puts this many SNPs into one window, see spreadOf() in conclusion.hpp. Empty = too few SNPs or windows
  std::optional<double> aai;
  int proteinPairs = 0, proteinsA = 0, proteinsB = 0;
  // Identical = both whole proteins have the same letters. IdenticalAligned = 100% identity in the aligned part. It contains the first group, and
  // pairs where one protein is longer or has another end.
  int proteinsIdentical = 0, proteinsIdenticalAligned = 0;
  double proteinShare = 0;
  std::array<int, LONES> aloneA{}, aloneB{};             // proteins without a partner, by reason
  std::map<char, Judged> reads;                          // by the letter of the genome that has reads
  bool alignable() const { return mode != "proteins"; }
};

struct PairDetail {
  std::vector<Variant> variants;
  std::vector<Block> blocks;
  std::vector<Segment> segments[2];
  std::vector<ProteinPair> proteins;
  std::vector<LoneProtein> alone[2];                     // proteins of the first and of the second genome without a partner
  Seq alignedA;
};

struct GenomeResult {
  std::string sha256, canonical;
  int gaps = 0, gapBases = 0;                            // runs of S::unknownRun or more unknown letters, and their letters
  int distinctKmers = 0, totalKmers = 0, orfs = 0, gcWindow = 0;
  double repeated = 0;
  double coding = 0;                                     // part of the bases that lies in predicted genes
  std::vector<std::optional<double>> gcTrack;
  std::optional<ReadStats> reads;
};

// The core = positions of A where the three alignments agree: A-B, A-C and B-C put the same three bases side by side, and all are known.
struct Three {
  int core = 0, oddA = 0, oddB = 0, oddC = 0, allDiffer = 0;
  int leftOut = 0;                                       // positions of A with a known partner in B and in C that are not in the core
  std::optional<std::array<double, 3>> branch;           // changes per core base between each genome and the common point
  std::vector<int> sites[4];                             // positions in A: only A differs, only B, only C, all three differ
  std::vector<int> windows;                              // core positions in each window of 1,000 bases of A, as in Windows of the pair AB
  int differences(int x, int y) const { const int odd[] = {oddA, oddB, oddC}; return odd[x] + odd[y] + allDiffer; }   // core SNPs between genomes 0, 1, 2
};

struct Comparison {
  std::vector<Genome> genomes;
  std::vector<GenomeResult> genomeResults;
  std::vector<Orfs> orfs;                                // Orfs::owner is empty here: it is large, and only the comparison needs it
  std::vector<PairResult> pairs;                         // AB, or AB AC BC
  std::vector<PairDetail> details;                       // in the same order as pairs
  std::vector<std::pair<std::string, int>> sharing;      // 21-mers, see kmerSharing()
  std::vector<std::pair<std::string, int>> proteinGroups;   // groups of linked proteins, by the genomes that they are in. The same order as sharing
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
std::string summaryTsv(const Comparison& c);             // the main numbers: scope, name, value, unit, explanation
std::string variantsVcf(const Comparison& c, std::size_t pair);   // VCF 4.3, the first genome of the pair is the reference

// ---------------------------------------------------------------- the report (report.cpp)

std::string reportHtml(const Comparison& c, const std::string& made);   // one HTML file with everything inside

}  // namespace gz
