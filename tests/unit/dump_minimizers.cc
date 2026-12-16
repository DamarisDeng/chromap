// One line per case: k, window and one or more whitespace-separated contigs.
// Append across contigs, as in Index::Construct. A dash denotes an empty read.
#include <cstring>
#include <iostream>
#include <sstream>

#include "minimizer_generator.h"

int main() {
  std::string line;
  while (std::getline(std::cin, line)) {
    std::istringstream input(line);
    int k, w;
    if (!(input >> k >> w)) return 1;
    std::vector<std::string> sequences;
    std::string word;
    while (input >> word) sequences.emplace_back(word == "-" ? "" : word);
    if (sequences.empty()) return 1;
    chromap::SequenceBatch batch(sequences.size(), chromap::SequenceEffectiveRange());
    chromap::MinimizerGenerator generator(k, w);
    std::vector<chromap::Minimizer> seeds;
    for (size_t i = 0; i < sequences.size(); ++i) {
      auto &seq = batch.GetSequenceBatch()[i]->seq;
      seq.s = strdup(sequences[i].c_str());
      seq.l = sequences[i].size();
      seq.m = seq.l + 1;
      generator.GenerateMinimizers(batch, i, seeds);
    }
    for (const auto &seed : seeds) {
      std::cout << seed.GetHash() << ':' << seed.GetHit() << ':'
                << seed.GetSequenceIndex() << ':' << seed.GetSequencePosition()
                << ':' << seed.GetSequenceStrand() << ' ';
    }
    std::cout << '\n';
  }
}
