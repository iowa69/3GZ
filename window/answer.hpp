// answer.hpp - the short answer that the window shows: the conclusion of the engine, and the numbers of its table.
#pragma once
#include <string>
#include <vector>

#include "../engine/engine.hpp"

namespace gz {

struct Bar { double snps = 0; bool aligned = false; };   // SNPs per 1,000 aligned bases. aligned = at least half of the bases align

struct PairAnswer {
  char first = 'A', second = 'B';
  std::string verdict;                                   // "Almost identical"
  std::string ani, alignedFirst, alignedSecond, snps, indels, structural, aai;
  std::vector<Bar> along;                                // the small graph, along the first genome; empty if the genomes are too different to align
};

struct GenomeAnswer { char label = 'A'; std::string title, file; };   // title = the name of the first contig, without its accession number

struct Answer {
  std::string headline;                                  // the conclusion for all genomes
  std::vector<GenomeAnswer> genomes;
  std::vector<PairAnswer> pairs;                         // one line of the table for each pair
  std::string certainty, certaintyWhy;                   // "Likely", and why
  std::string more;                                      // what the table does not show, for example which genome is the odd one out. It can be empty
  std::vector<std::string> warnings;
};

Answer answerOf(const Comparison& comparison);

}  // namespace gz
