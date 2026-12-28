// settings.hpp - every setting and every limit used by 3GZ, in one place. The report shows the same list.
//
// Each entry says where its value comes from:
//   "published"  the value, or the reason for it, is in the cited paper
//   "tool"       the default of a well-known tool; we copied it so results can be compared
//   "ours"       our own engineering choice; the tests show what it does
#pragma once

namespace gz {

inline constexpr const char* PROGRAM = "3GZ";
inline constexpr const char* FULL_NAME = "3GZ - Trio Genome Zoom";
inline constexpr const char* VERSION = "1.0.0";

namespace S {
inline constexpr int k = 21;
inline constexpr int chainGap = 20000;
inline constexpr int lookBack = 100;
inline constexpr int minBlock = 65;
inline constexpr int stitchGap = 100000;
inline constexpr int match = 2;
inline constexpr int mismatch = -3;
inline constexpr int gapOpen = 5;
inline constexpr int gapExtend = 2;
inline constexpr double breakIdentity = 0.8;
inline constexpr int breakScore = 100;
inline constexpr int endMismatch = 8;
inline constexpr int endGapOpen = 8;
inline constexpr int endWindow = 300;
inline constexpr int splitCells = 250000;
inline constexpr int maxCells = 1000000;
inline constexpr int searchRounds = 20;
inline constexpr double sharedCopies = 0.8;
inline constexpr int endZone = 100;
inline constexpr int homopolymer = 6;
inline constexpr int largeEvent = 50;
inline constexpr double copyShare = 0.8;
inline constexpr double pairedSize = 0.5;
inline constexpr int minOrf = 100;
inline constexpr int orfOverlap = 60;
inline constexpr int protCandidates = 4;
inline constexpr int protGapOpen = 11;
inline constexpr int protGapExtend = 1;
inline constexpr double protIdentity = 0.3;
inline constexpr double protCoverage = 0.7;
inline constexpr int protBand = 40;
inline constexpr int minGenome = 1000;
inline constexpr int maxGenome = 20000000;
inline constexpr int readDepthCap = 60;
inline constexpr int minReadSupport = 3;
}  // namespace S

struct Setting { const char *name; double value; const char *origin, *why, *source; };
inline constexpr Setting SETTINGS[] = {
  {"k", S::k, "published", "k-mer length. At 21 a random match between two bacterial genomes is rare.", "ondov2016"},
  {"chainGap", S::chainGap, "ours", "Largest gap (bp) between two exact matches in one chain. It must be longer than an rRNA operon (about 5,000 bp). Otherwise a repeat breaks the chain, and its copies can get the wrong partner.", ""},
  {"lookBack", S::lookBack, "ours", "A match can continue a chain from one of this many matches before it.", ""},
  {"minBlock", S::minBlock, "tool", "Smallest chain: at least this many bases in exact matches (nucmer default, -c 65). A block can be shorter, because divergent stretches are cut out later.", "marcais2018"},
  {"stitchGap", S::stitchGap, "ours", "Two neighbouring blocks in the same order are joined if the gap between them is at most this long (bp).", ""},
  {"match", S::match, "tool", "Alignment score for a match (BLASTN default).", "camacho2009"},
  {"mismatch", S::mismatch, "tool", "Alignment score for a mismatch (BLASTN default).", "camacho2009"},
  {"gapOpen", S::gapOpen, "tool", "Cost to open a gap (BLASTN default).", "camacho2009"},
  {"gapExtend", S::gapExtend, "tool", "Cost for each base in a gap (BLASTN default).", "camacho2009"},
  {"breakIdentity", S::breakIdentity, "published", "A stretch below this identity is called \"divergent\", not a list of SNPs. ANI methods are only meant for 80-100%.", "jain2018"},
  {"breakScore", S::breakScore, "ours", "How bad a divergent stretch must be (match +1, mismatch -4): for example 200 bp at 70% identity.", ""},
  {"endMismatch", S::endMismatch, "ours", "Past the last exact match, a mismatch costs 8 (match +2). The score then only grows above 80% identity.", ""},
  {"endGapOpen", S::endGapOpen, "ours", "Cost to open a gap past the last exact match.", ""},
  {"endWindow", S::endWindow, "ours", "Past the last exact match we align in steps of this many bases.", ""},
  {"splitCells", S::splitCells, "ours", "If the table of a gap is larger than this, we first look for local 21-mers inside the gap.", ""},
  {"maxCells", S::maxCells, "ours", "Largest table for one exact gap alignment. Larger gaps are split at local 21-mers; if there are none, the gap is a divergent segment.", ""},
  {"searchRounds", S::searchRounds, "ours", "We search again inside the gaps of the blocks until nothing new is found, at most this many times.", ""},
  {"sharedCopies", S::sharedCopies, "ours", "If the genomes do not align, but one contains at least this part of the 21-mers of the other, the sequence is there in several copies.", ""},
  {"endZone", S::endZone, "ours", "A variant this close (bp) to a contig end is flagged \"contig_end\".", ""},
  {"homopolymer", S::homopolymer, "ours", "An indel in a run of at least this many equal bases is flagged \"homopolymer\".", ""},
  {"largeEvent", S::largeEvent, "ours", "Indels and segments of at least this size (bp) are listed as structural events.", ""},
  {"copyShare", S::copyShare, "ours", "A segment is \"also found elsewhere\" if at least this part of its 21-mers is in the other genome.", ""},
  {"pairedSize", S::pairedSize, "ours", "Two facing segments are one \"divergent\" event if the shorter one has at least this part of the longer one.", ""},
  {"minOrf", S::minOrf, "ours", "Shortest open reading frame (amino acids) that we use as a predicted protein.", ""},
  {"orfOverlap", S::orfOverlap, "ours", "Largest overlap (bp) allowed between two predicted genes. An overlap below 10% of the gene is also allowed.", ""},
  {"protCandidates", S::protCandidates, "ours", "At most this many candidates are aligned for each protein: those with most shared words of 4 amino acids (at least 2, and at least a quarter of the best candidate).", ""},
  {"protGapOpen", S::protGapOpen, "tool", "Cost to open a gap in a protein alignment (BLASTP default).", "camacho2009"},
  {"protGapExtend", S::protGapExtend, "tool", "Cost for each amino acid in a gap (BLASTP default).", "camacho2009"},
  {"protIdentity", S::protIdentity, "published", "Smallest protein identity for a pair of matching proteins.", "rost1999"},
  {"protCoverage", S::protCoverage, "published", "The alignment must cover this part of the shorter protein.", "luo2014"},
  {"protBand", S::protBand, "ours", "Proteins are aligned within 40 positions of the diagonal that has most shared words.", ""},
  {"minGenome", S::minGenome, "ours", "Smallest number of known bases in a genome file.", ""},
  {"maxGenome", S::maxGenome, "ours", "Largest genome (bases). 3GZ is made for bacteria and archaea.", ""},
  {"readDepthCap", S::readDepthCap, "ours", "Reads are used until this depth, then we stop. More depth does not change the answer much.", ""},
  {"minReadSupport", S::minReadSupport, "ours", "An allele needs at least this many reads, and at least 10% of the median depth.", ""},
};

// Limits used to interpret the numbers. They are conventions from papers, not laws of nature.
namespace L {
inline constexpr double speciesAni = 95;
inline constexpr double gapLow = 83;
inline constexpr double strainAni = 99.99;
inline constexpr double lettersAni = 90;
inline constexpr double minAni = 80;
inline constexpr double minAf = 0.15;
inline constexpr double gcSpecies = 1;
inline constexpr double tetra = 0.99;
inline constexpr double genusAai = 65;
inline constexpr double goodDepth = 50;
}  // namespace L

struct Limit { const char *name; double value; const char *text, *source, *critic; };
inline constexpr Limit LIMITS[] = {
  {"speciesAni", L::speciesAni, "Two genomes of one species usually have ANI of 95-96% or more.", "richter2009", "murray2021"},
  {"gapLow", L::gapLow, "Different species usually have ANI below 83%. Few pairs fall between 83% and 95%.", "jain2018", "murray2021"},
  {"strainAni", L::strainAni, "A proposed limit for \"the same strain\". It is a proposal, not a rule.", "rodriguez2024", ""},
  {"lettersAni", L::lettersAni, "Below 90% identity, ANI from MUMmer-type alignments becomes unreliable.", "yoon2017", ""},
  {"minAni", L::minAni, "Nucleotide ANI is only meant for pairs of about 80-100%.", "jain2018", ""},
  {"minAf", L::minAf, "If less than 15% aligns in both genomes, ANI is not reported.", "shaw2023", ""},
  {"gcSpecies", L::gcSpecies, "Within one species, GC content differs by at most about 1 percentage point. A small difference proves nothing.", "meier2014", ""},
  {"tetra", L::tetra, "Tetranucleotide correlation above 0.99 supports one species, but only together with ANI.", "richter2009", ""},
  {"genusAai", L::genusAai, "AAI for one genus is often above about 65%. The value changes between families.", "riesco2024", ""},
  {"goodDepth", L::goodDepth, "Recommended read depth for a genome assembly: 50x or more.", "riesco2024", ""},
};

struct Source { const char *name, *citation, *doi; };
inline constexpr Source SOURCES[] = {
  {"ondov2016", "Ondov et al. 2016, Genome Biology", "10.1186/s13059-016-0997-x"},
  {"marcais2018", "Marcais et al. 2018, PLoS Comput Biol (MUMmer4)", "10.1371/journal.pcbi.1005944"},
  {"camacho2009", "Camacho et al. 2009, BMC Bioinformatics (BLAST+)", "10.1186/1471-2105-10-421"},
  {"gotoh1982", "Gotoh 1982, J Mol Biol", "10.1016/0022-2836(82)90398-9"},
  {"tan2015", "Tan et al. 2015, Bioinformatics (indel normalisation)", "10.1093/bioinformatics/btv112"},
  {"teeling2004", "Teeling et al. 2004, BMC Bioinformatics", "10.1186/1471-2105-5-163"},
  {"richter2009", "Richter & Rossello-Mora 2009, PNAS", "10.1073/pnas.0906412106"},
  {"goris2007", "Goris et al. 2007, IJSEM", "10.1099/ijs.0.64483-0"},
  {"jain2018", "Jain et al. 2018, Nature Communications (FastANI)", "10.1038/s41467-018-07641-9"},
  {"murray2021", "Murray et al. 2021, Nature Communications", "10.1038/s41467-021-24128-2"},
  {"rodriguez2024", "Rodriguez-R et al. 2024, mBio", "10.1128/mbio.02696-23"},
  {"yoon2017", "Yoon et al. 2017, Antonie van Leeuwenhoek", "10.1007/s10482-017-0844-4"},
  {"shaw2023", "Shaw & Yu 2023, Nature Methods (skani)", "10.1038/s41592-023-02018-3"},
  {"meier2014", "Meier-Kolthoff et al. 2014, IJSEM", "10.1099/ijs.0.056994-0"},
  {"riesco2024", "Riesco & Trujillo 2024, IJSEM", "10.1099/ijsem.0.006300"},
  {"rost1999", "Rost 1999, Protein Engineering", "10.1093/protein/12.2.85"},
  {"luo2014", "Luo et al. 2014, Nucleic Acids Research", "10.1093/nar/gku169"},
  {"rhie2020", "Rhie et al. 2020, Genome Biology (Merqury)", "10.1186/s13059-020-02134-9"},
  {"rocap2003", "Rocap et al. 2003, Nature", "10.1038/nature01947"},
  {"fitch1967", "Fitch & Margoliash 1967, Science", "10.1126/science.155.3760.279"},
};

}  // namespace gz
