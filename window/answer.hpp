// answer.hpp - the short answer that the window shows for each pair: the same words and numbers as in the report.
#pragma once
#include <string>
#include <vector>

#include "../engine/engine.hpp"

namespace gz {

struct Bar { double snps = 0; bool aligned = false; };   // SNPs per 1,000 aligned bases. aligned = at least half of the bases align

struct PairAnswer {
  char first = 'A', second = 'B';
  std::string headline, sentence;                        // "Almost identical", and the details as one short text
  std::string ani, alignedFirst, alignedSecond, snps, indels, structural, aai;
  std::vector<Bar> along;                                // the small graph, along the first genome; empty if the genomes are too different to align
};

struct GenomeAnswer { char label = 'A'; std::string title, file; };   // title = the name of the first contig, without its accession number

struct Answer {
  std::vector<GenomeAnswer> genomes;
  std::vector<PairAnswer> pairs;
  std::string trio;                                      // which genome is the odd one out; empty for two genomes
  std::vector<std::string> warnings;
};

Answer answerOf(const Comparison& comparison);

// Numbers as text.
std::string withCommas(i64 n);                           // 1234567 -> "1,234,567"
std::string many(i64 n, const std::string& one);         // "1 SNP", "2 SNPs"
std::string percent(double part, int digits);            // 0.5 -> "50.0%". "Almost all" is never printed as 100%, "a few" never as 0%
std::string identityText(double percent);                // never "100.00%", unless it is exactly 100%

}  // namespace gz
