//
// Created by vout on 11/23/18.
//

#ifndef MEGAHIT_JUNCION_INDEX_H
#define MEGAHIT_JUNCION_INDEX_H

#include <sdbg/sdbg_def.h>
#include <utils/utils.h>
#include <tuple>
#include "parallel_hashmap/phmap.h"
#include "sequence/kmer_plus.h"
#include "sequence/sequence_package.h"
#include "utils/mutex.h"

template <class KmerType>
class ContigFlankIndex {
 public:
  struct FlankInfo {
    uint64_t ext_seq : 58;
    unsigned ext_len : 6;
    float mul;
  } __attribute__((packed));
  using Flank = KmerPlus<KmerType, FlankInfo>;
  using HashSet = phmap::flat_hash_set<Flank, KmerHash>;

 public:
  ContigFlankIndex(unsigned k, unsigned step) : k_(k), step_(step) {}
  size_t size() const { return hash_index_.size(); }

  void FeedBatchContigs(SeqPackage &seq_pkg, const std::vector<float> &mul) {
    SpinLock lock;
#pragma omp parallel for
    for (size_t i = 0; i < seq_pkg.seq_count(); ++i) {
      auto seq_view = seq_pkg.GetSeqView(i);
      size_t seq_len = seq_view.length();
      if (seq_len < k_ + 1) {
        continue;
      }
      for (int strand = 0; strand < 2; ++strand) {
        auto get_jth_char = [&seq_view, strand,
                             seq_len](unsigned j) -> uint8_t {
          uint8_t c = seq_view.base_at(strand == 0 ? j : (seq_len - 1 - j));
          return strand == 0 ? c : 3u ^ c;
        };

        KmerType kmer;
        for (unsigned j = 0; j < k_ + 1; ++j) {
          kmer.ShiftAppend(get_jth_char(j), k_ + 1);
        }
        if (kmer.IsPalindrome(k_ + 1)) {
          continue;
        }

        unsigned ext_len =
            std::min(static_cast<size_t>(step_ - 1), seq_len - (k_ + 1));
        uint64_t ext_seq = 0;
        for (unsigned j = 0; j < ext_len; ++j) {
          ext_seq |= uint64_t(get_jth_char(k_ + 1 + j)) << j * 2;
        }

        {
          std::lock_guard<SpinLock> lk(lock);
          const FlankInfo info{ext_seq, ext_len, mul[i]};
          auto res = hash_index_.emplace(kmer, info);
          if (!res.second) {
            // break ties by all fields, so that the result does not depend on
            // the order of insertion
            uint64_t old_seq = res.first->aux.ext_seq;
            unsigned old_len = res.first->aux.ext_len;
            float old_mul = res.first->aux.mul;
            if (std::tie(old_len, old_seq, old_mul) <
                std::tie(ext_len, ext_seq, mul[i])) {
              hash_index_.erase(res.first);
              res = hash_index_.emplace(kmer, info);
              assert(res.second);
            }
          }
        }
        if (seq_len == k_ + 1) {
          break;
        }
      }
    }
  }

  template <class CollectorType>
  size_t FindNextKmersFromReads(const SeqPackage &seq_pkg,
                                CollectorType *out) const {
    size_t num_aligned_reads = 0;

#pragma omp parallel reduction(+ : num_aligned_reads)
    {
      std::vector<bool> kmer_exist;
      std::vector<float> kmer_mul;
      typename CollectorType::BatchInserter inserter(out);

#pragma omp for
      for (unsigned seq_id = 0; seq_id < seq_pkg.seq_count(); ++seq_id) {
        auto seq_view = seq_pkg.GetSeqView(seq_id);
        size_t length = seq_view.length();
        if (length < k_ + step_ + 1) {
          continue;
        }

        bool success = false;
        kmer_exist.clear();
        kmer_exist.resize(length, false);
        kmer_mul.clear();
        kmer_mul.resize(length, 0);

        Flank flank, rflank;
        auto &kmer = flank.kmer;
        auto &rkmer = rflank.kmer;

        for (unsigned j = 0; j < k_ + 1; ++j) {
          kmer.ShiftAppend(seq_view.base_at(j), k_ + 1);
        }
        rkmer = kmer;
        rkmer.ReverseComplement(k_ + 1);

        unsigned cur_pos = 0;
        while (cur_pos + k_ + 1 <= length) {
          unsigned next_pos = cur_pos + 1;

          if (!kmer_exist[cur_pos]) {
            auto iter = hash_index_.find(flank);
            if (iter != hash_index_.end()) {
              kmer_exist[cur_pos] = true;
              uint64_t ext_seq = iter->aux.ext_seq;
              unsigned ext_len = iter->aux.ext_len;
              float mul = iter->aux.mul;
              kmer_mul[cur_pos] = mul;

              for (unsigned j = 0; j < ext_len && cur_pos + k_ + 1 + j < length;
                   ++j, ++next_pos) {
                if (seq_view.base_at(cur_pos + k_ + 1 + j) ==
                    ((ext_seq >> j * 2u) & 3u)) {
                  kmer_exist[cur_pos + j + 1] = true;
                  kmer_mul[cur_pos + j + 1] = mul;
                } else {
                  break;
                }
              }
            }
            if ((iter = hash_index_.find(rflank)) != hash_index_.end()) {
              uint64_t ext_seq = iter->aux.ext_seq;
              unsigned ext_len = iter->aux.ext_len;
              float mul = iter->aux.mul;
              kmer_mul[cur_pos] =
                  kmer_exist[cur_pos] ? (kmer_mul[cur_pos] + mul) / 2 : mul;
              kmer_exist[cur_pos] = true;

              for (unsigned j = 0; j < ext_len && cur_pos >= j + 1; ++j) {
                if ((3u ^ seq_view.base_at(cur_pos - 1 - j)) ==
                    ((ext_seq >> j * 2u) & 3u)) {
                  kmer_mul[cur_pos - 1 - j] =
                      kmer_exist[cur_pos - 1 - j]
                          ? (kmer_mul[cur_pos - 1 - j] + mul) / 2
                          : mul;
                  kmer_exist[cur_pos - 1 - j] = true;
                } else {
                  break;
                }
              }
            }
          }

          if (next_pos + k_ + 1 <= length) {
            while (cur_pos < next_pos) {
              ++cur_pos;
              uint8_t c = seq_view.base_at(cur_pos + k_);
              kmer.ShiftAppend(c, k_ + 1);
              rkmer.ShiftPreappend(3u ^ c, k_ + 1);
            }
          } else {
            break;
          }
        }

        typename CollectorType::kmer_type new_kmer, new_rkmer;

        for (unsigned accumulated_len = 0, min_pos = 0, j = 0, end_pos = 0;
             j + k_ < length; ++j) {
          accumulated_len = kmer_exist[j] ? accumulated_len + 1 : 0;
          // position of the least frequent (k+1)-mer of the new k-mer
          if (j > step_ && min_pos < j - step_) {
            min_pos = j - step_;
            for (unsigned p = min_pos + 1; p <= j; ++p) {
              min_pos = kmer_mul[p] <= kmer_mul[min_pos] ? p : min_pos;
            }
          } else if (kmer_mul[j] <= kmer_mul[min_pos]) {
            min_pos = j;
          }
          if (accumulated_len >= step_ + 1) {
            unsigned target_end = j + k_ + 1;
            if (end_pos + 8 < target_end) {
              while (end_pos < target_end) {
                auto c = seq_view.base_at(end_pos);
                new_kmer.ShiftAppend(c, k_ + step_ + 1);
                new_rkmer.ShiftPreappend(3u ^ c, k_ + step_ + 1);
                end_pos++;
              }
            } else {
              if (end_pos + k_ + step_ + 1 < target_end) {
                end_pos = target_end - (k_ + step_ + 1);
              }
              while (end_pos < target_end) {
                auto c = seq_view.base_at(end_pos);
                new_kmer.ShiftAppend(c, k_ + step_ + 1);
                end_pos++;
              }
              new_rkmer = new_kmer;
              new_rkmer.ReverseComplement(k_ + step_ + 1);
            }
            // A k-mer is not more frequent than any part of it. The mean of the
            // parts would hide errors between two contigs of high multiplicity
            const float mul = kmer_mul[min_pos];
            assert(mul <= kMaxMul + 1);
            inserter.Insert(new_kmer < new_rkmer ? new_kmer : new_rkmer,
                        static_cast<mul_t>(
                            std::min(kMaxMul, static_cast<int>(mul + 0.5))));
            success = true;
          }
        }
        num_aligned_reads += success;
      }
    }
    return num_aligned_reads;
  }

 private:
  HashSet hash_index_;
  unsigned k_{};
  unsigned step_{};
};

#endif  // MEGAHIT_JUNCION_INDEX_H
