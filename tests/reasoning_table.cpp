// reasoning_table.cpp - gives numbers of pairs of genomes to conclude() in engine/conclusion.cpp, and prints its answer.
// tests/reasoning_cases.py compiles and uses it: it sends all combinations of the classes of pairs, also those that no real genomes have.
//
// Input, one comparison in each line: for each pair (AB, or AB AC BC)
//   same letters (0 1), same circle (0 1), copies (0 1), mode (letters caution proteins), ANI (0 = none), aligned part of the first and
//   of the second genome, part of the 21-mers of the first and of the second genome in the other one, AAI (0 = none), part of the proteins with a partner
// Output: the object "conclusion" as JSON, one line for each comparison.
#include <cmath>
#include <iostream>
#include <sstream>

#include "../engine/conclusion.hpp"

namespace gz { int Genome::contigAt(int) const { return 0; } }   // each genome here has one contig; so we do not need fasta.cpp

int main() {
  using namespace gz;
  constexpr int LENGTH = 100000, WINDOW = 1000;
  std::string line;
  while (std::getline(std::cin, line)) {
    std::istringstream in(line);
    std::vector<PairResult> pairs;
    std::vector<PairDetail> details;
    PairResult p;
    double ani = 0, aai = 0;
    while (in >> p.sameLetters >> p.sameCircle >> p.copies >> p.mode >> ani >> p.afA >> p.afB >> p.words.containA >> p.words.containB >> aai >> p.proteinShare) {
      p.ani.reset(); p.aai.reset(); p.alignedIdentity.reset();
      if (ani > 0) p.ani = p.alignedIdentity = ani;
      if (aai > 0) p.aai = aai;
      p.proteinsA = p.proteinsB = 1000; p.proteinPairs = int(1000 * p.proteinShare);
      const double shared = std::min(p.words.containA, p.words.containB);
      p.words.shared = int(LENGTH * shared); p.words.distinctA = p.words.distinctB = LENGTH;
      p.words.jaccard = shared; p.words.mashIdentity = 100 * shared;
      p.aligned = int(LENGTH * std::min(p.afA, p.afB)); p.blocks = p.aligned > 0;
      p.total = {}; p.total.mismatches = ani > 0 ? int(std::lround(p.aligned * (100 - ani) / 100)) : 0; p.total.matches = p.aligned - p.total.mismatches;
      p.transitions = p.total.mismatches / 2; p.transversions = p.total.mismatches - p.transitions;
      p.ledgerA = {}; p.ledgerB = {}; p.ledgerA.unaligned = int(LENGTH * (1 - p.afA)); p.ledgerB.unaligned = int(LENGTH * (1 - p.afB));
      p.windows = {}; p.windows.size = WINDOW;
      for (int w = 0; w < p.aligned / WINDOW; w++) {     // the SNPs are spread as evenly as possible
        const i64 all = p.aligned / WINDOW, from = i64(p.total.mismatches) * w / all, to = i64(p.total.mismatches) * (w + 1) / all;
        p.windows.aligned.push_back(WINDOW); p.windows.snps.push_back(int(to - from)); p.windows.indels.push_back(0);
      }
      p.windows.offsets = {0};
      PairDetail d;
      const int gap[2] = {p.ledgerA.unaligned, p.ledgerB.unaligned};
      for (const int side : {0, 1}) if (gap[side] > 0) { Segment s; s.start = LENGTH - gap[side]; s.length = gap[side]; s.kind = "contig_edge"; s.elsewhere = 0.0; d.segments[side].push_back(s); }
      pairs.push_back(p); details.push_back(std::move(d));
    }
    Comparison c;
    c.pairs = std::move(pairs); c.details = std::move(details);
    const std::size_t genomes = c.pairs.size() == 1 ? 2 : 3;
    static constexpr const char* NAMES[] = {"AB", "AC", "BC"};
    for (std::size_t i = 0; i < c.pairs.size(); i++) { c.pairs[i].name = NAMES[i]; c.pairs[i].first = NAMES[i][0]; c.pairs[i].second = NAMES[i][1]; }
    for (std::size_t g = 0; g < genomes; g++) {
      Genome x;
      x.label = char('A' + g); x.file = std::string(1, x.label) + ".fna"; x.seq.assign(LENGTH, 0); x.length = x.known = LENGTH; x.count = {LENGTH / 4, LENGTH / 4, LENGTH / 4, LENGTH / 4};
      x.contigs.resize(1); x.contigs[0].length = LENGTH;
      c.genomes.push_back(std::move(x));
    }
    c.genomeResults.resize(genomes); c.orfs.resize(genomes);
    std::cout << conclusionJson(conclude(c)) << '\n';
  }
}
