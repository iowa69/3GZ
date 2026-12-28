// conclusion.hpp - the reasoning of 3GZ: from the numbers of a comparison to the conclusion, step by step.
//
// The report, the window and the terminal show these texts. They do not make their own.
// docs/REASONING.md explains every rule and its source. tests/reasoning_cases.py tests the rules.
// The texts are plain text. They never contain a name from a file, and they are not part of the checksum of the result.
#pragma once
#include <string>
#include <vector>

#include "engine.hpp"

namespace gz {

// Our own limits for the reasoning. The published limits are in settings.hpp (namespace L).
namespace R {
inline constexpr double nearlyAll = 0.9;                 // "nearly all": the smaller genome of a pair can be a part of the larger one
inline constexpr double strainPart = 0.99;               // the proposal for one strain also expects more than 99% of the genes in common
inline constexpr double speciesHigh = 96;                // the species limit is a zone: 95 to 96%
inline constexpr double aniMargin = 0.5;                 // five ANI methods gave values up to 0.5 points apart (docs/VALIDATION.md)
inline constexpr double nearStrain = 99.9;               // from here to 99.99% we say "close to the limit for one strain"
inline constexpr double aaiMargin = 5;                   // the AAI of a genus differs between families
inline constexpr int fewest = 20;                        // fewer SNPs or windows cannot show a pattern
inline constexpr int halfWindow = 500;                   // a window needs this many aligned bases
inline constexpr double byChance = 0.01;                 // "dense" windows: chance alone gives fewer than this many in the whole genome
inline constexpr int mobileShort = 700, mobileLong = 2500;   // usual size of an insertion sequence (Mahillon & Chandler 1998)
inline constexpr double fewProteins = 0.25;             // an AAI from fewer proteins describes only a small part of the genomes
inline constexpr double someWords = 0.05;                // below this part of shared 21-mers we say "almost no word is shared"
inline constexpr double gcGap = 2;                       // GC points between a piece and its genome that we call different
inline constexpr double deeper = 1.5;                    // times deeper than the genome: a contig with several copies in each cell
inline constexpr int forKinds = 100;                     // SNPs needed to compare transitions with transversions
inline constexpr double sigmas = 3;                      // standard errors away from the value by chance
inline constexpr double smallPart = 0.1;                 // "only" a part: at most this much
inline constexpr int largePiece = 5000;                  // a piece that can hold a plasmid, a prophage or a genomic island
}  // namespace R

struct PairVerdict {
  std::string name, code, verdict, words;                // name = "AB"
  i64 smallIndels = 0, structural = 0;                   // the two numbers of the words: indels below S::largeEvent bases, and structural differences. Not in the JSON
};
struct Seen { std::string who, text; };                                          // who = "A", "AB" or "ABC"
struct ChainStep {
  std::string id;                                        // size kmers synteny landscape events letters proteins reads three answer
  int level = 0;                                         // 1 to 7; 0 = this step is not one of the seven levels
  bool needed = true;                                    // false: the steps before already gave the answer, or they made this step impossible
  std::string question, because;
  std::vector<Seen> seen;
  std::string means, open;
  // The short form for the table of the whole chain. brief = the direct answer to the question: one short sentence for each pair, or for several pairs.
  // openBrief = the open point as one short question. It leads to the next step. Both are empty only in the step "answer".
  std::string brief, openBrief;
};
struct Fact { std::string text, see; };                  // see = the id of the graph, table or section of the report that shows this fact. Empty = nothing shows it
struct Reason {
  std::string id, title;
  std::vector<std::string> who;                          // the pairs of genomes: "AB", "AC", "BC"
  std::string status;                                    // supported, possible, unlikely or not_tested
  std::vector<Fact> supports, against, missing;
  std::string check;
};
struct Unsure { std::string title, text; };

struct Conclusion {
  std::string headline, certainty, certaintyWhy;         // certainty = sure, likely or open
  std::vector<std::string> sentences;
  std::vector<std::string> groups;                       // "AB", "C" = A and B are identical or almost identical. Empty = the genomes have no clear groups
  std::vector<PairVerdict> pairs;                        // in the order of Comparison::pairs
  std::vector<ChainStep> chain;
  std::vector<Reason> reasons;
  std::vector<Unsure> unsure;
};

Conclusion conclude(const Comparison& c);

// Would chance alone place the SNPs like this? limit = the fewest SNPs in one window that chance alone almost never gives (less than R::byChance windows).
struct Spread {                                          // SNPs in windows along the first genome
  int windows = 0, empty = 0, limit = 0, dense = 0;      // dense = windows with at least "limit" SNPs
  i64 snps = 0, inDense = 0;
  double expectedEmpty = 0;
  bool testable = false;                                 // there are at least R::fewest SNPs and windows
};
Spread spreadOf(const Windows& windows);
// ANI or AAI: "98.71%". It has more digits if a rounded value would lie on the wrong side of 100% or of a limit: "99.99998%", "94.997%".
std::string similarityText(double percent);
std::string conclusionJson(const Conclusion& conclusion);

}  // namespace gz
