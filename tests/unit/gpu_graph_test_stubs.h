// Minimal link stubs for standalone GPU command graph unit tests that link
// directly against EnzoDevicePool.C / EnzoOpenMP.C without pulling full enzo_lib.
#ifndef ENZO_TESTS_GPU_GRAPH_TEST_STUBS_H_
#define ENZO_TESTS_GPU_GRAPH_TEST_STUBS_H_

#include <chrono>
#include <cstdint>
#include <cstdlib>

namespace enzo::cooling {
inline void free_device_tables_stub_impl() noexcept {}
void free_device_tables() noexcept {
  free_device_tables_stub_impl();
}
}  // namespace enzo::cooling

namespace enzo::lb5diag {
bool enabled() noexcept {
  return false;
}
void add_comm_stat(int, int, double, std::uint64_t, std::uint64_t) noexcept {}
}  // namespace enzo::lb5diag

void my_exit(int status) {
  std::exit(status);
}

double ReturnWallTime() {
  using clock = std::chrono::steady_clock;
  return std::chrono::duration<double>(clock::now().time_since_epoch()).count();
}

#endif  // ENZO_TESTS_GPU_GRAPH_TEST_STUBS_H_
