// answer.cpp - see answer.hpp. The rules and the words are in engine/conclusion.cpp. Here is only the choice of what fits into a window.
#include "answer.hpp"

#include <algorithm>
#include <utility>

#include "../engine/conclusion.hpp"

namespace gz {

// The windows of the engine, joined to at most 160 bars.
static std::vector<Bar> barsOf(const Genome& genome, const Windows& windows) {
  std::vector<int> lengths;                              // the last window of each contig is shorter
  for (const Contig& contig : genome.contigs) for (int at = 0; at < contig.length; at += windows.size) lengths.push_back(std::min(windows.size, contig.length - at));
  const std::size_t count = std::min(lengths.size(), windows.aligned.size());
  std::vector<Bar> out(std::min<std::size_t>(count, 160));
  for (std::size_t bar = 0; bar < out.size(); bar++) {
    i64 bases = 0, aligned = 0, snps = 0;
    for (std::size_t i = count * bar / out.size(); i < count * (bar + 1) / out.size(); i++) { bases += lengths[i]; aligned += windows.aligned[i]; snps += windows.snps[i]; }
    out[bar].aligned = aligned > 0 && 2 * aligned >= bases;
    if (out[bar].aligned) out[bar].snps = 1000.0 * double(snps) / double(aligned);   // a few aligned bases give no reliable value
  }
  return out;
}

Answer answerOf(const Comparison& c) {
  const Conclusion conclusion = conclude(c);
  Answer out;
  out.headline = conclusion.headline;
  out.certainty = conclusion.certainty;                  // "likely" -> "Likely"
  out.certainty[0] = char(out.certainty[0] - 'a' + 'A');
  out.certaintyWhy = conclusion.certaintyWhy;
  for (std::size_t i = c.pairs.size(); i < conclusion.sentences.size(); i++) out.more += (out.more.empty() ? "" : " ") + conclusion.sentences[i];   // the first ones have the numbers of the table
  for (const Genome& g : c.genomes) {
    const std::size_t space = g.title.find(' ');
    out.genomes.push_back({g.label, space == std::string::npos ? "" : g.title.substr(space + 1), g.file});
  }
  for (std::size_t i = 0; i < c.pairs.size(); i++) {
    const PairResult& p = c.pairs[i];
    const PairVerdict& judged = conclusion.pairs[i];
    const bool given = p.alignable() && p.ani;           // if little aligns, a number of SNPs would mislead
    PairAnswer row;
    row.first = p.first; row.second = p.second;
    row.verdict = judged.verdict;
    row.ani = given ? similarityText(*p.ani) : "not given";
    row.alignedFirst = shareText(p.afA, 1) + " of " + p.first;
    row.alignedSecond = shareText(p.afB, 1) + " of " + p.second;
    row.snps = given ? withCommas(p.total.mismatches) : "not given";
    row.indels = given ? withCommas(judged.smallIndels) : "not given";
    row.structural = given ? withCommas(judged.structural) : "not given";
    row.aai = p.aai ? similarityText(*p.aai) : "not available";
    if (given) row.along = barsOf(c.genomeOf(p.first), p.windows);
    out.pairs.push_back(std::move(row));
  }
  for (const Warning& w : c.warnings) out.warnings.push_back(w.text);
  return out;
}

}  // namespace gz
