#ifndef ENZO_DEBUG_FLAG_H_
#define ENZO_DEBUG_FLAG_H_

namespace enzo {

inline bool &debug_all_ranks_storage() noexcept {
  static bool enabled = false;
  return enabled;
}

inline bool debug_all_ranks() noexcept {
  return debug_all_ranks_storage();
}

inline void set_debug_all_ranks(bool enabled) noexcept {
  debug_all_ranks_storage() = enabled;
}

}  // namespace enzo

#endif  // ENZO_DEBUG_FLAG_H_
