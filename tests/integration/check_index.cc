// Compare intermediate states without changing the mapper or its public API.
#include <omp.h>

#include <cassert>
#include <iostream>

#include "candidate_processor.h"
#include "draft_mapping_generator.h"
#include "minimizer_generator.h"
#include "mmcache.hpp"

namespace {
using namespace chromap;

struct Probe : MappingMetadata {
  using MappingMetadata::minimizers_;
  using MappingMetadata::positive_hits_;
  using MappingMetadata::negative_hits_;
  using MappingMetadata::positive_candidates_;
  using MappingMetadata::negative_candidates_;
  using MappingMetadata::repetitive_seed_length_;

  void PrintDrafts() const {
    std::cout << "scores " << GetMinNumErrors() << ' ' << GetNumBestMappings()
              << ' ' << GetSecondMinNumErrors() << ' '
              << GetNumSecondBestMappings();
    for (const auto *drafts : {&positive_mappings_, &negative_mappings_}) {
      std::cout << " /";
      for (const auto &d : *drafts)
        std::cout << ' ' << d.position << ':' << d.num_errors;
    }
    for (const auto *sites : {&positive_split_sites_, &negative_split_sites_}) {
      std::cout << " /";
      for (int site : *sites) std::cout << ' ' << site;
    }
    std::cout << '\n';
  }
};

void CheckCache() {
  mm_cache cache(101);
  cache.SetKmerLength(17);
  Probe read;
  read.PrepareForMappingNextRead(2);
  read.minimizers_ = {{7, 40}, {13, 61}};
  assert(cache.Query(read, 100) == -1);
  Candidate c;
  c.position = 1000;
  c.count = 2;
  read.positive_candidates_.push_back(c);
  for (int i = 0; i < 12; ++i)
    cache.Update(read.minimizers_, read.positive_candidates_,
                 read.negative_candidates_, 17);

  read.PrepareForMappingNextRead(2);
  read.minimizers_ = {{7, 44}, {13, 65}};
  assert(cache.Query(read, 100) >= 0);
  assert(read.positive_candidates_.at(0).position == 998);
  assert(read.repetitive_seed_length_ == 17);

  read.PrepareForMappingNextRead(2);
  // Reversed ends are (read length + k - 2) minus the original ends.
  read.minimizers_ = {{13, 170}, {7, 191}};
  assert(cache.Query(read, 100) >= 0);
  assert(read.negative_candidates_.at(0).position == 1099);
  read.PrepareForMappingNextRead(2);
  read.minimizers_ = {{7, 40}, {13, 65}};
  assert(cache.Query(read, 100) == -1);
}

void CheckQueries(const Index &index, const SequenceBatch &reference,
                  SequenceBatch &reads) {
  MinimizerGenerator generator(index.GetKmerSize(), index.GetWindowSize());
  for (uint32_t i = 0; i < reads.GetNumSequences(); ++i) {
    reads.PrepareNegativeSequenceAt(i);
    std::vector<Minimizer> seeds;
    generator.GenerateMinimizers(reads, i, seeds);
    std::cout << "read " << i << ' ' << seeds.size() << '\n';
    for (int cutoff : {2, 3, 4, 500}) {
      Probe p;
      p.PrepareForMappingNextRead(8);
      p.minimizers_ = seeds;
      int count = index.GenerateCandidatePositions(
          CandidatePositionGeneratingConfig(cutoff, 2, cutoff == 4), p);
      std::cout << "votes " << cutoff << ' ' << count << ' '
                << p.repetitive_seed_length_;
      for (const auto *hits : {&p.positive_hits_, &p.negative_hits_}) {
        assert(std::is_sorted(hits->begin(), hits->end()));
        std::cout << " /";
        for (auto hit : *hits) std::cout << ' ' << hit;
      }
      std::cout << '\n';
    }

    std::vector<Candidate> mates;
    for (uint32_t position : {500, 650, 4000}) {
      Candidate mate;
      mate.position = position;
      mate.count = 5;
      mates.push_back(mate);
    }
    for (Strand strand : {kPositive, kNegative}) {
      std::vector<uint64_t> hits;
      uint32_t length = 0;
      int support =
          index.GenerateCandidatePositionsFromRepetitiveReadWithMateInfoOnOneStrand(
              strand, 250, 2, 3, 8, seeds, mates, length, hits);
      std::cout << "rescue " << strand << ' ' << support << ' ' << length;
      for (auto hit : hits) std::cout << ' ' << hit;
      std::cout << '\n';
    }

    for (int mode : {4, 8, -4}) {
      MappingParameters params;
      params.error_threshold = std::abs(mode);
      params.split_alignment = mode < 0;
      Probe p;
      p.PrepareForMappingNextRead(8);
      p.minimizers_ = seeds;
      CandidateProcessor(2, {2, 1000}).GenerateCandidates(
          params.error_threshold, index, p);
      p.PrintCandidates(stdout);
      DraftMappingGenerator(params).GenerateDraftMappings(reads, i, reference, p);
      p.PrintDrafts();
    }
  }
}
}  // namespace

int main(int argc, char **argv) {
  if (argc != 4) return 1;
  CheckCache();
  chromap::SequenceBatch reference;
  reference.InitializeLoading(argv[1]);
  reference.LoadAllSequences();
  chromap::Index index{std::string(argv[2])};
  index.Load();
  index.CheckIndex(reference.GetNumSequences(), reference);
  chromap::SequenceBatch reads(256, chromap::SequenceEffectiveRange());
  reads.InitializeLoading(argv[3]);
  reads.LoadBatch();
  CheckQueries(index, reference, reads);
  reads.FinalizeLoading();
  reference.FinalizeLoading();
}
