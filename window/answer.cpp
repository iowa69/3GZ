// answer.cpp - see answer.hpp. The rules and the words are those of verdict(), events() and oddOne() in report/report.js.
#include "answer.hpp"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <utility>

namespace gz {

std::string withCommas(i64 n) {
  std::string out = std::to_string(n);
  const std::size_t first = n < 0 ? 1 : 0;
  for (std::size_t i = out.size(); i > first + 3;) { i -= 3; out.insert(i, 1, ','); }
  return out;
}

std::string many(i64 n, const std::string& one) { return withCommas(n) + " " + one + (n == 1 ? "" : "s"); }

std::string percent(double part, int digits) {
  if (part == 0) return "0%";
  if (part == 1) return "100%";
  const std::string text = fixed(100 * part, digits), last = digits > 0 ? std::string(std::size_t(digits - 1), '0') + "1" : "";
  if (part > 0 && text == fixed(0, digits)) return digits > 0 ? "<0." + last + "%" : "<1%";
  if (part < 1 && text == fixed(100, digits)) return digits > 0 ? ">99." + std::string(std::size_t(digits), '9') + "%" : ">99%";
  return text + "%";
}

std::string identityText(double value) {
  if (value == 100) return "100%";
  int digits = 2;
  while (digits < 6 && fixed(value, digits) == fixed(100, digits)) digits++;
  return fixed(value, digits) + "%";
}

namespace {

// Structural differences: indels and segments of 50 bases or more, and inverted or moved blocks.
int structuralDifferences(const PairDetail& d) {
  int n = 0;
  for (const Variant& v : d.variants) n += v.type != SNP && v.length >= S::largeEvent;
  for (int side = 0; side < 2; side++)
    for (const Segment& s : d.segments[side])            // a divergent stretch has a part in both genomes, but it is one difference
      n += s.length >= S::largeEvent && !(side == 1 && s.kind == "divergent");
  for (const Block& b : d.blocks) n += b.lengthA >= S::largeEvent && (b.inverted || b.moved);
  return n;
}

struct Words { std::string headline, sentence; };

Words verdict(const PairResult& p, const PairDetail& d) {
  const std::string a = std::string("genome ") + p.first, b = std::string("genome ") + p.second;
  const auto capital = [](std::string text) { text[0] = 'G'; return text; };
  if (p.sameLetters) return {"Identical", "Every base of " + a + " and " + b + " is the same."};
  if (p.sameCircle) return {"Identical, but written differently", capital(a) + " and " + b + " are the same sequence. Only the start point, the strand or the order of the contigs is different."};
  if (p.copies) return {"Shared sequence, but in several copies", "The genomes share " + percent(std::max(p.words.containA, p.words.containB), 1) + " of their 21-mers. But one file contains the same sequence more than once. Then no 21-mer is unique, and 3GZ cannot align the genomes. Please check the file."};
  const double afLow = std::min(p.afA, p.afB), afHigh = std::max(p.afA, p.afB);
  if (!p.alignable() || !p.ani)
    return {"Too different to compare base by base", "Only " + percent(afLow, 1) + " of the sequence can be aligned. We compare the predicted proteins instead: " + (p.aai ? "their mean identity (AAI) is " + identityText(*p.aai) : "no matching proteins were found") + "."};
  const std::string low = p.afA <= p.afB ? a : b, high = p.afA <= p.afB ? b : a, ani = identityText(*p.ani), part = "The aligned part is " + percent(p.afA, 1) + " of " + a + ".";
  const i64 small = std::count_if(d.variants.begin(), d.variants.end(), [](const Variant& v) { return v.type != SNP && v.length < S::largeEvent; });
  const std::string size = std::to_string(S::largeEvent), counts = "We count " + many(p.total.mismatches, "SNP") + ", " + many(small, "indel") + " below " + size + " bases and " + many(structuralDifferences(d), "structural difference") + " of " + size + " bases or more.";
  if (afHigh >= 0.9 && afLow < 0.5)
    return {"One genome is inside the other", percent(afHigh, 1) + " of " + high + " aligns with " + low + ", with an ANI of " + ani + ". But only " + percent(afLow, 1) + " of " + low + " aligns. " + capital(high) + " can be a part of a genome, a plasmid or an incomplete assembly. " + counts};
  if (afHigh < 0.6 && p.mode == "letters")
    return {"Similar, but only in part", "ANI is " + ani + ", but only " + percent(p.afA, 1) + " of " + a + " and " + percent(p.afB, 1) + " of " + b + " align. The ANI does not describe the rest. " + counts};
  if (p.mode == "caution") return {"Distantly related", "ANI is " + ani + ". " + part + " Below 90% this method gives an ANI that is too high."};
  if (*p.ani >= L::strainAni) return {afLow >= 0.9 ? "Almost identical" : "Almost identical where they align", "ANI is " + ani + ". " + part + " " + counts};
  if (*p.ani >= 96) return {"Very similar", "ANI is " + ani + ". This is above the usual limit for one species (95-96%). " + part + " " + counts};
  if (*p.ani >= L::speciesAni) return {"Similar, at the species limit", "ANI is " + ani + ". The usual limit for one species is 95-96%. " + part + " " + counts};
  return {"Related, but probably two species", "ANI is " + ani + ". This is below the usual limit for one species (95-96%). " + part + " " + counts};
}

std::string oddOne(const Three& t) {
  const int all = t.oddA + t.oddB + t.oddC + t.allDiffer;
  std::array<std::pair<char, int>, 3> odd{{{'A', t.oddA}, {'B', t.oddB}, {'C', t.oddC}}};
  std::stable_sort(odd.begin(), odd.end(), [](const auto& x, const auto& y) { return x.second > y.second; });
  const auto [label, most] = odd[0];
  if (all == 0) return "The three genomes have the same base at all " + withCommas(t.core) + " positions that align in all of them.";
  if (2 * i64(most) <= all) return "No genome is the odd one out. The " + withCommas(all) + " positions where the genomes do not agree are spread over all three.";
  return std::string("Genome ") + label + " is the odd one out. The genomes do not agree at " + many(all, "position") + ". At " + withCommas(most) + " of them, only genome " + label + " differs.";
}

// Why there is no odd one out: at least one pair of the three genomes does not align.
std::string noOddOne(const std::vector<PairResult>& pairs) {
  std::string far;
  for (const PairResult& p : pairs) {
    if (p.copies) return "One file contains the same sequence more than once. So 3GZ cannot say which genome is the odd one out.";
    if (!p.alignable()) far += (far.empty() ? "" : ", ") + std::string(1, p.first) + " and " + p.second;
  }
  return far + ": too different to align base by base. So 3GZ cannot count which genome is the odd one out. Compare the three pairs with each other instead.";
}

// The windows of the engine, joined to at most 160 bars.
std::vector<Bar> barsOf(const Genome& genome, const Windows& windows) {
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

}  // namespace

Answer answerOf(const Comparison& c) {
  Answer out;
  for (const Genome& g : c.genomes) {
    const std::size_t space = g.title.find(' ');
    out.genomes.push_back({g.label, space == std::string::npos ? "" : g.title.substr(space + 1), g.file});
  }
  for (std::size_t i = 0; i < c.pairs.size(); i++) {
    const PairResult& p = c.pairs[i];
    const PairDetail& d = c.details[i];
    Words words = verdict(p, d);
    PairAnswer row;
    row.first = p.first; row.second = p.second;
    row.headline = std::move(words.headline); row.sentence = std::move(words.sentence);
    const bool given = p.alignable() && p.ani;           // if little aligns, a list of SNPs would mislead
    row.ani = given ? identityText(*p.ani) : "not given";
    row.alignedFirst = percent(p.afA, 1) + " of " + p.first;
    row.alignedSecond = percent(p.afB, 1) + " of " + p.second;
    row.snps = given ? withCommas(p.total.mismatches) : "not given";
    row.indels = given ? withCommas(i64(p.total.ins) + p.total.del) : "not given";
    row.structural = given ? withCommas(structuralDifferences(d)) : "not given";
    row.aai = p.aai ? identityText(*p.aai) : "not available";
    if (given) row.along = barsOf(c.genomes[std::size_t(p.first - 'A')], p.windows);
    out.pairs.push_back(std::move(row));
  }
  if (c.genomes.size() == 3) out.trio = c.three ? oddOne(*c.three) : noOddOne(c.pairs);
  for (const Warning& w : c.warnings) out.warnings.push_back(w.text);
  return out;
}

}  // namespace gz
