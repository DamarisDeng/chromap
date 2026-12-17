#include "minimizer_generator.h"

#include <algorithm>

#include "utils.h"

namespace chromap {
namespace {

// Both orders can use the rank to recover the lookup key at emission.
struct RankedHit {
  uint64_t rank;
  uint64_t hit;

  static RankedHit Invalid() { return {UINT64_MAX, UINT64_MAX}; }
};

// Orientation, window rank and index identity are separate decisions.
// Keep the already computed first hash so the original loop needs no rehash.
struct OriginalOrder {
  static constexpr const char *kName = "original";
  static constexpr int kIndexTag = 0;  // Existing untagged indexes.
  using Entry = RankedHit;

  struct Choice {
    uint64_t strand;
    uint64_t hash;
  };

  static Choice Orient(const uint64_t seeds_in_two_strands[2], uint64_t mask) {
    const uint64_t hash_keys_for_two_seeds[2] = {
        Hash64(seeds_in_two_strands[0], mask),
        Hash64(seeds_in_two_strands[1], mask)};
    const uint64_t strand =
        hash_keys_for_two_seeds[0] < hash_keys_for_two_seeds[1] ? 0 : 1;
    return {strand, hash_keys_for_two_seeds[strand]};
  }

  // A rank-only experiment can use the raw words here and reuse Orient.
  static Entry MakeEntry(Choice choice, const uint64_t /*seeds*/[2],
                         uint64_t hit, uint64_t mask) {
    return {Hash64(choice.hash, mask), hit};
  }

  static void Emit(const Entry &entry, uint64_t /*mask*/,
                   std::vector<Minimizer> &minimizers) {
    minimizers.emplace_back(entry.rank, entry.hit);
  }
};

struct LexicoOrder {
  static constexpr const char *kName = "lexico";
  static constexpr int kIndexTag = 0x4c580100;  // LX, version 1, low byte for k.
  using Entry = RankedHit;

  struct Choice {
    uint64_t strand;
  };

  // Two-bit words sort in A < C < G < T order on both strands.
  static Choice Orient(const uint64_t seeds[2], uint64_t /*mask*/) {
    return {seeds[0] < seeds[1] ? 0u : 1u};
  }

  static Entry MakeEntry(Choice choice, const uint64_t seeds[2],
                         uint64_t hit, uint64_t /*mask*/) {
    return {seeds[choice.strand], hit};
  }

  static void Emit(const Entry &entry, uint64_t mask,
                   std::vector<Minimizer> &minimizers) {
    minimizers.emplace_back(Hash64(Hash64(entry.rank, mask), mask), entry.hit);
  }
};

#ifdef CHROMAP_MINIMIZER_LEXICO
using ConfiguredOrder = LexicoOrder;
#else
using ConfiguredOrder = OriginalOrder;
#endif

template <typename Order>
void GenerateWithOrder(const SequenceBatch &sequence_batch,
                       uint32_t sequence_index, int kmer_size_, int window_size_,
                       std::vector<Minimizer> &minimizers) {
  const uint32_t sequence_length =
      sequence_batch.GetSequenceLengthAt(sequence_index);
  const char *sequence = sequence_batch.GetSequenceAt(sequence_index);

  const uint64_t num_shifted_bits = 2 * (kmer_size_ - 1);
  const uint64_t mask = (((uint64_t)1) << (2 * kmer_size_)) - 1;

  uint64_t seeds_in_two_strands[2] = {0, 0};
  using Entry = typename Order::Entry;
  Entry buffer[256];
  Entry min_seed = Entry::Invalid();

  std::fill_n(buffer, window_size_, Entry::Invalid());

  int unambiguous_length = 0;
  int position_in_buffer = 0;
  int min_position = 0;

  for (uint32_t position = 0; position < sequence_length; ++position) {
    const uint8_t current_base = CharToUint8(sequence[position]);
    Entry current_seed = Entry::Invalid();

    if (current_base < 4) {
      // Not an ambiguous base.
      // Forward k-mer.
      seeds_in_two_strands[0] =
          ((seeds_in_two_strands[0] << 2) | current_base) & mask;
      // Reverse k-mer.
      seeds_in_two_strands[1] =
          (seeds_in_two_strands[1] >> 2) |
          (((uint64_t)(3 ^ current_base)) << num_shifted_bits);

      if (seeds_in_two_strands[0] == seeds_in_two_strands[1]) {
        // Skip "symmetric k-mers" as we don't know it strand.
        continue;
      }

      const auto choice = Order::Orient(seeds_in_two_strands, mask);

      ++unambiguous_length;

      if (unambiguous_length >= kmer_size_) {
        const uint64_t hit =
            ((((uint64_t)sequence_index) << 32 | (uint32_t)position) << 1) |
            choice.strand;
        current_seed =
            Order::MakeEntry(choice, seeds_in_two_strands, hit, mask);
      }
    } else {
      unambiguous_length = 0;
    }

    // Need to do this here as appropriate position_in_buffer and
    // buffer[position_in_buffer] are needed below.
    buffer[position_in_buffer] = current_seed;
    if (unambiguous_length == window_size_ + kmer_size_ - 1 &&
        min_seed.rank != UINT64_MAX && min_seed.rank < current_seed.rank) {
      // Special case for the first window - because identical k-mers are not
      // stored yet.
      for (int j = position_in_buffer + 1; j < window_size_; ++j)
        if (min_seed.rank == buffer[j].rank &&
            buffer[j].hit != min_seed.hit)
          Order::Emit(buffer[j], mask, minimizers);
      for (int j = 0; j < position_in_buffer; ++j)
        if (min_seed.rank == buffer[j].rank &&
            buffer[j].hit != min_seed.hit)
          Order::Emit(buffer[j], mask, minimizers);
    }

    if (current_seed.rank <= min_seed.rank) {
      // A new minimum; then write the old min.
      if (unambiguous_length >= window_size_ + kmer_size_ &&
          min_seed.rank != UINT64_MAX) {
        Order::Emit(min_seed, mask, minimizers);
      }
      min_seed = current_seed;
      min_position = position_in_buffer;
    } else if (position_in_buffer == min_position) {
      // Old min has moved outside the window.
      if (unambiguous_length >= window_size_ + kmer_size_ - 1 &&
          min_seed.rank != UINT64_MAX) {
        Order::Emit(min_seed, mask, minimizers);
      }

      min_seed.rank = UINT64_MAX;
      for (int j = position_in_buffer + 1; j < window_size_; ++j) {
        // The two loops are necessary when there are identical k-mers.
        if (min_seed.rank >= buffer[j].rank) {
          // >= is important s.t. min is always the closest k-mer.
          min_seed = buffer[j];
          min_position = j;
        }
      }

      for (int j = 0; j <= position_in_buffer; ++j) {
        if (min_seed.rank >= buffer[j].rank) {
          min_seed = buffer[j];
          min_position = j;
        }
      }

      if (unambiguous_length >= window_size_ + kmer_size_ - 1 &&
          min_seed.rank != UINT64_MAX) {
        // Write identical k-mers.
        // These two loops make sure the output is sorted.
        for (int j = position_in_buffer + 1; j < window_size_; ++j)
          if (min_seed.rank == buffer[j].rank &&
              min_seed.hit != buffer[j].hit)
            Order::Emit(buffer[j], mask, minimizers);
        for (int j = 0; j <= position_in_buffer; ++j)
          if (min_seed.rank == buffer[j].rank &&
              min_seed.hit != buffer[j].hit)
            Order::Emit(buffer[j], mask, minimizers);
      }
    }

    ++position_in_buffer;
    if (position_in_buffer == window_size_) {
      position_in_buffer = 0;
    }
  }

  if (min_seed.rank != UINT64_MAX) {
    Order::Emit(min_seed, mask, minimizers);
  }
}

}  // namespace

const char *MinimizerGenerator::SchemeName() { return ConfiguredOrder::kName; }

int MinimizerGenerator::IndexTag() { return ConfiguredOrder::kIndexTag; }

void MinimizerGenerator::GenerateMinimizers(
    const SequenceBatch &sequence_batch, uint32_t sequence_index,
    std::vector<Minimizer> &minimizers) const {
  GenerateWithOrder<ConfiguredOrder>(sequence_batch, sequence_index, kmer_size_,
                                     window_size_, minimizers);
}

}  // namespace chromap
