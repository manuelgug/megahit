//
// Created by vout on 11/24/18.
//

#ifndef MEGAHIT_SPANNING_KMER_COLLECTOR_H
#define MEGAHIT_SPANNING_KMER_COLLECTOR_H

#include <array>
#include <mutex>
#include <vector>

#include "parallel_hashmap/phmap.h"
#include "sdbg/sdbg_def.h"
#include "sequence/io/edge/edge_writer.h"
#include "sequence/kmer_plus.h"
#include "utils/mutex.h"

template <class KmerType>
class KmerCollector {
 public:
  using kmer_type = KmerType;
  using kmer_plus = KmerPlus<KmerType, mul_t>;

  /**
   * Buffers k-mers of a thread, and prefetches their slots in the hash table
   * before inserting them. K-mers are inserted in the order of `Insert`.
   */
  class BatchInserter {
   public:
    explicit BatchInserter(KmerCollector *collector) : collector_(collector) {}
    BatchInserter(const BatchInserter &) = delete;
    BatchInserter &operator=(const BatchInserter &) = delete;
    ~BatchInserter() { Flush(); }

    void Insert(const KmerType &kmer, mul_t mul) {
      auto &item = batch_[size_++];
      item.value = kmer_plus(kmer, mul);
      item.hash = Hash(kmer);
      collector_->Prefetch(item.hash);
      if (size_ == kBatchSize) {
        Flush();
      }
    }

    void Flush() {
      for (unsigned i = 0; i < size_; ++i) {
        collector_->Insert(batch_[i].value, batch_[i].hash);
      }
      size_ = 0;
    }

   private:
    struct Item {
      kmer_plus value;
      size_t hash;
    };
    static const unsigned kBatchSize = 32;
    KmerCollector *collector_;
    std::array<Item, kBatchSize> batch_;
    unsigned size_{0};
  };

  KmerCollector(unsigned k, const std::string &out_prefix)
      : k_(k), output_prefix_(out_prefix), shards_(kNumShards) {
    last_shift_ = k_ % 16;
    last_shift_ = (last_shift_ == 0 ? 0 : 16 - last_shift_) * 2;
    words_per_kmer_ = DivCeiling(k_ * 2 + kBitsPerMul, 32);
    buffer_.resize(words_per_kmer_);

    writer_.SetFilePrefix(out_prefix);
    writer_.SetUnordered();
    writer_.SetKmerSize(k_ - 1);
    writer_.InitFiles();
  }

  /**
   * @return number of distinct k-mers. Must not be called during insertion
   */
  size_t size() const {
    size_t ret = 0;
    for (const auto &shard : shards_) {
      ret += shard.map.size();
    }
    return ret;
  }

  void FlushToFile() {
    for (const auto &shard : shards_) {
      for (const auto &item : shard.map) {
        WriteToFile(item.first, item.second);
      }
    }
  }

 private:
  using hash_map = phmap::flat_hash_map<KmerType, mul_t, KmerHash>;
  struct Shard {
    SpinLock lock;
    hash_map map;
  };
  static const unsigned kLogNumShards = 12;
  static const unsigned kNumShards = 1u << kLogNumShards;

  static size_t Hash(const KmerType &kmer) {
    // must be the same as how phmap hashes a key
    return phmap::phmap_mix<sizeof(size_t)>()(KmerHash()(kmer));
  }

  Shard &GetShard(size_t hash) {
    return shards_[(hash ^ (hash >> kLogNumShards)) & (kNumShards - 1)];
  }

  void Prefetch(size_t hash) {
    auto &shard = GetShard(hash);
    std::lock_guard<SpinLock> lk(shard.lock);
    shard.map.prefetch_hash(hash);
  }

  void Insert(const kmer_plus &value, size_t hash) {
    auto &shard = GetShard(hash);
    std::lock_guard<SpinLock> lk(shard.lock);
    auto iter = shard.map.lazy_emplace_with_hash(
        value.kmer, hash,
        [&value](const typename hash_map::constructor &ctor) {
          ctor(value.kmer, value.aux);
        });
    // reads may disagree on the multiplicity, as the flanks they cover differ.
    // Keep the maximum to be independent of the order of insertion
    if (iter->second < value.aux) {
      iter->second = value.aux;
    }
  }

  void WriteToFile(const KmerType &kmer, mul_t mul) {
    std::fill(buffer_.begin(), buffer_.end(), 0);

    auto ptr = buffer_.begin();
    uint32_t w = 0;

    for (unsigned j = 0; j < k_; ++j) {
      w = (w << 2) | kmer.GetBase(k_ - 1 - j);
      if (j % 16 == 15) {
        *ptr = w;
        w = 0;
        ++ptr;
      }
    }

    assert(ptr - buffer_.begin() < words_per_kmer_);
    *ptr = (w << last_shift_);
    assert((buffer_.back() & kMaxMul) == 0);
    buffer_.back() |= mul;
    writer_.WriteUnordered(buffer_.data());
  }

 private:
  unsigned k_;
  std::string output_prefix_;
  std::vector<Shard> shards_;
  EdgeWriter writer_;
  unsigned last_shift_;
  unsigned words_per_kmer_;
  std::vector<uint32_t> buffer_;
};

#endif  // MEGAHIT_SPANNING_KMER_COLLECTOR_H
