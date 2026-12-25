/***********************************************************************
/
/  THREAD-LOCAL EXACT-MATCH COSMOLOGY CACHE HELPERS
/
/  PURPOSE:
/    Deduplicates the 4-entry thread-local ring caches used by
/    CosmologyComputeExpansionFactor and CosmologyGetUnits so batch
/    level loops avoid redundant transcendental calls for identical
/    (time, cosmological parameters).
/
************************************************************************/

#ifndef ENZO_COSMOLOGY_CACHE_H_
#define ENZO_COSMOLOGY_CACHE_H_

#include <cstddef>

#include "macros_and_parameters.h"

namespace enzo::cosmo {

struct CosmoParamKey {
  FLOAT time = FLOAT(0);
  Real omega_m = Real(0);
  Real omega_l = Real(0);
  Real omega_r = Real(0);
  FLOAT init_z = FLOAT(0);
  Real h0 = Real(0);
  FLOAT init_t = FLOAT(0);
  Real box = Real(0);

  constexpr bool operator==(const CosmoParamKey &o) const noexcept {
    return time == o.time && omega_m == o.omega_m && omega_l == o.omega_l && omega_r == o.omega_r &&
           init_z == o.init_z && h0 == o.h0 && init_t == o.init_t && box == o.box;
  }
};

// Fixed-capacity power-of-two exact-match FIFO ring cache.
template <typename KeyT, typename ValT, std::size_t kCapacity = 4>
class ThreadLocalRingCache {
  static_assert((kCapacity & (kCapacity - 1)) == 0 && kCapacity > 0,
                "Ring cache capacity must be a positive power of two");

 public:
  const ValT *lookup(const KeyT &key) const noexcept {
    for (std::size_t i = 0; i < kCapacity; ++i) {
      if (entries_[i].valid && entries_[i].key == key) {
        return &entries_[i].val;
      }
    }
    return nullptr;
  }

  void insert(const KeyT &key, const ValT &val) noexcept {
    entries_[next_slot_].valid = true;
    entries_[next_slot_].key = key;
    entries_[next_slot_].val = val;
    next_slot_ = (next_slot_ + 1) & (kCapacity - 1);
  }

 private:
  struct Entry {
    bool valid = false;
    KeyT key{};
    ValT val{};
  };
  Entry entries_[kCapacity]{};
  std::size_t next_slot_ = 0;
};

}  // namespace enzo::cosmo

#endif  // ENZO_COSMOLOGY_CACHE_H_
