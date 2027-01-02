/***********************************************************************
/
/  CORE MPI-3 RUNTIME, TOPOLOGY, DATATYPE REGISTRY, LARGE-COUNT HELPERS,
/  & POOLED / GPU-AWARE SEND-RECEIVE SLABS
/
/  PURPOSE:
/    Header-firewalled C++20/MPI-3 foundation for Enzo's communication
/    subsystem. Never include this header from macros_and_parameters.h,
/    Grid.h, or global_data.h.
/
************************************************************************/

#ifndef ENZO_MPI_H_
#define ENZO_MPI_H_

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "EnzoDevicePool.h"
#include "EnzoMpiTags.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"

namespace enzo::mpi {

inline bool env_flag_enabled(const char *name, bool default_val = true) noexcept {
  const char *env = std::getenv(name);
  if (env == nullptr || env[0] == '\0') {
    return default_val;
  }
  return env[0] != '0';
}

inline bool env_equals(const char *name, const char *val) noexcept {
  const char *env = std::getenv(name);
  return env != nullptr && std::strcmp(env, val) == 0;
}

inline int parse_env_int(const char *name, int default_val, int min_val, int max_val) noexcept {
  const char *env = std::getenv(name);
  if (env == nullptr || env[0] == '\0') {
    return default_val;
  }
  char *end = nullptr;
  const long v = std::strtol(env, &end, 10);
  if (end == env || v < static_cast<long>(min_val) || v > static_cast<long>(max_val)) {
    return default_val;
  }
  return static_cast<int>(v);
}

inline std::int64_t parse_env_int64(const char *name, std::int64_t default_val,
                                    std::int64_t min_val, std::int64_t max_val) noexcept {
  const char *env = std::getenv(name);
  if (env == nullptr || env[0] == '\0') {
    return default_val;
  }
  char *end = nullptr;
  const long long v = std::strtoll(env, &end, 10);
  if (end == env || v < static_cast<long long>(min_val) || v > static_cast<long long>(max_val)) {
    return default_val;
  }
  return static_cast<std::int64_t>(v);
}

inline double parse_env_double(const char *name, double default_val, double min_val,
                               double max_val) noexcept {
  const char *env = std::getenv(name);
  if (env == nullptr || env[0] == '\0') {
    return default_val;
  }
  char *end = nullptr;
  const double v = std::strtod(env, &end);
  if (end == env || !(v >= min_val && v <= max_val)) {
    return default_val;
  }
  return v;
}

// Default chunk limit for large-count (> INT_MAX) P2P/collective fallback.
inline constexpr std::size_t kLargeChunkLimit =
    static_cast<std::size_t>(std::numeric_limits<int>::max() / 2);

// ---------------------------------------------------------------------------
// Topology: persistent world / shared-memory node / node-leader communicators
// ---------------------------------------------------------------------------
class Topology {
 public:
  static Topology &instance() noexcept;

  void initialize();
  void finalize() noexcept;

  static Topology &ensure_initialized() {
    Topology &topo = instance();
    if (!topo.initialized()) {
      topo.initialize();
    }
    return topo;
  }

  bool initialized() const noexcept { return initialized_; }

  int world_rank() const noexcept { return world_rank_; }
  int world_size() const noexcept { return world_size_; }
  int node_rank() const noexcept { return node_rank_; }
  int node_size() const noexcept { return node_size_; }
  int num_nodes() const noexcept { return num_nodes_; }
  int node_id() const noexcept { return node_id_; }
  bool node_comm_is_shared() const noexcept { return node_comm_is_shared_; }
  const std::vector<int> &node_global_ranks() const noexcept { return node_global_ranks_; }

#ifdef USE_MPI
  MPI_Comm world() const noexcept { return world_; }
  MPI_Comm node_comm() const noexcept { return node_comm_; }
  MPI_Comm node_leader_comm() const noexcept { return node_leader_comm_; }
#endif

 private:
  Topology() = default;

  bool initialized_ = false;
  bool node_comm_is_shared_ = false;
  int world_rank_ = 0;
  int world_size_ = 1;
  int node_rank_ = 0;
  int node_size_ = 1;
  int num_nodes_ = 1;
  int node_id_ = 0;
  std::vector<int> node_global_ranks_;
#ifdef USE_MPI
  MPI_Comm world_ = MPI_COMM_WORLD;
  MPI_Comm node_comm_ = MPI_COMM_NULL;
  MPI_Comm node_leader_comm_ = MPI_COMM_NULL;
#endif
};

// ---------------------------------------------------------------------------
// Thread-safe MPI_Datatype & pre-MPI_Finalize teardown registries
// ---------------------------------------------------------------------------
void register_finalize_callback(void (*fn)() noexcept);

#ifdef USE_MPI
void register_committed_type(MPI_Datatype dt);
void free_registered_types() noexcept;

// Returns an epoch-alternating duplicate communicator attached to `parent_comm`
// so back-to-back Hoefler-Siebert-Lumsdaine NBX exchanges on the same
// communicator and tag cannot cross-match across an MPI_Ibarrier boundary.
MPI_Comm next_nbx_epoch_comm(MPI_Comm parent_comm);
void free_registered_nbx_comms() noexcept;

// Rotates per-(comm, base_tag) tags across 4 disjoint windows of stride 4096
// (staying below MPI_TAG_UB >= 32767) so back-to-back sparse/known-peer
// exchanges cannot cross-match across epoch boundaries.
int next_nbx_epoch_tag(MPI_Comm parent_comm, int base_tag);

// Lazily commits and caches a process-global contiguous MPI_BYTE datatype
// of size sizeof(T), registered for automatic MPI_Type_free teardown before
// MPI_Finalize.
template <typename T>
inline MPI_Datatype contiguous_type() {
  static MPI_Datatype dtype = []() {
    MPI_Datatype dt = MPI_DATATYPE_NULL;
    MPI_Type_contiguous(enzo::mpi_count(sizeof(T)), MPI_BYTE, &dt);
    MPI_Type_commit(&dt);
    register_committed_type(dt);
    return dt;
  }();
  return dtype;
}

// ---------------------------------------------------------------------------
// Large-count (> INT_MAX) P2P & collective helpers
// ---------------------------------------------------------------------------
int isend_large(const void *buf, std::size_t count, MPI_Datatype type, int dest, int tag,
                MPI_Comm comm, std::vector<MPI_Request> &reqs_out,
                std::size_t chunk_limit = kLargeChunkLimit);

int irecv_large(void *buf, std::size_t count, MPI_Datatype type, int source, int tag, MPI_Comm comm,
                std::vector<MPI_Request> &reqs_out, std::size_t chunk_limit = kLargeChunkLimit);

// Persistent large-count request builders (MPI_Send_init / MPI_Recv_init)
// for repeated halo exchanges reusing fixed host buffers across iterations.
int isend_init_large(const void *buf, std::size_t count, MPI_Datatype type, int dest, int tag,
                     MPI_Comm comm, std::vector<MPI_Request> &reqs_out,
                     std::size_t chunk_limit = kLargeChunkLimit);

int irecv_init_large(void *buf, std::size_t count, MPI_Datatype type, int source, int tag,
                     MPI_Comm comm, std::vector<MPI_Request> &reqs_out,
                     std::size_t chunk_limit = kLargeChunkLimit);

int bcast_large(void *buf, std::size_t count, MPI_Datatype type, int root, MPI_Comm comm,
                std::size_t chunk_limit = kLargeChunkLimit);

std::size_t type_extent_bytes(MPI_Datatype type);

// Gathers per-node integer metadata and free memory (MB) onto all ranks
// using Topology::ensure_initialized() node leaders. Returns num_nodes.
inline int gather_node_info(int node_number, std::int64_t free_mb, int *actual_node,
                            std::int64_t *actual_free, int max_nodes,
                            MPI_Comm comm = MPI_COMM_WORLD) {
  auto &topo = Topology::ensure_initialized();
  const int nn = topo.num_nodes();
  std::vector<int> node_in(static_cast<std::size_t>(nn), 0);
  std::vector<std::int64_t> free_in(static_cast<std::size_t>(nn), 0);
  if (topo.node_rank() == 0 && topo.node_id() >= 0 && topo.node_id() < nn &&
      topo.node_id() < max_nodes) {
    node_in[static_cast<std::size_t>(topo.node_id())] = node_number;
    free_in[static_cast<std::size_t>(topo.node_id())] = free_mb;
  }
  const int nred = (nn < max_nodes) ? nn : max_nodes;
  MPI_Allreduce(node_in.data(), actual_node, nred, MPI_INT, MPI_SUM, comm);
  MPI_Allreduce(free_in.data(), actual_free, nred, MPI_INT64_T, MPI_SUM, comm);
  return nred;
}

// Shared non-blocking matched-probe drain loop for dynamic-size MPI-3 exchanges.
template <typename T, typename ChunkFn>
inline std::size_t poll_improbe_mrecv(int source, int tag, MPI_Comm comm, MPI_Datatype dtype,
                                      std::vector<T> &scratch, ChunkFn &&on_chunk) {
  std::size_t total_recvd = 0;
  int flag = 0;
  do {
    MPI_Message msg = MPI_MESSAGE_NULL;
    MPI_Status status;
    const int rc = MPI_Improbe(source, tag, comm, &flag, &msg, &status);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("enzo::mpi::poll_improbe_mrecv: MPI_Improbe failed.\n");
    }
    if (flag) {
      int count = 0;
      const int grc = MPI_Get_count(&status, dtype, &count);
      if (grc != MPI_SUCCESS || count == MPI_UNDEFINED || count < 0) {
        ENZO_FAIL(
            "enzo::mpi::poll_improbe_mrecv: invalid/mismatched MPI_Get_count (possible tag "
            "collision).\n");
      }
      if (count > 0) {
        scratch.resize(static_cast<std::size_t>(count));
        const int mrc = MPI_Mrecv(scratch.data(), count, dtype, &msg, MPI_STATUS_IGNORE);
        if (mrc != MPI_SUCCESS) {
          ENZO_FAIL("enzo::mpi::poll_improbe_mrecv: MPI_Mrecv failed.\n");
        }
        on_chunk(status.MPI_SOURCE, scratch.data(), static_cast<std::size_t>(count));
        total_recvd += static_cast<std::size_t>(count);
      } else {
        MPI_Mrecv(nullptr, 0, dtype, &msg, MPI_STATUS_IGNORE);
      }
    }
  } while (flag);
  return total_recvd;
}
#endif  // USE_MPI

// ---------------------------------------------------------------------------
// SendRecvSlab: move-only RAII buffer backed by host pool, device pool,
//               typed custom deleter, or borrowed non-owning view
// ---------------------------------------------------------------------------
class SendRecvSlab {
 public:
  enum class Kind : std::uint8_t {
    kEmpty = 0,
    kHostPool,
    kDevicePool,
    kCustomDeleter,
    kBorrowed,
  };

  SendRecvSlab() noexcept = default;
  ~SendRecvSlab() noexcept { reset(); }

  SendRecvSlab(const SendRecvSlab &) = delete;
  SendRecvSlab &operator=(const SendRecvSlab &) = delete;

  SendRecvSlab(SendRecvSlab &&other) noexcept
      : ptr_(std::exchange(other.ptr_, nullptr)),
        bytes_(std::exchange(other.bytes_, 0)),
        deleter_(std::exchange(other.deleter_, nullptr)),
        kind_(std::exchange(other.kind_, Kind::kEmpty)) {}

  // Releases any currently owned slab and transfers ownership from other,
  // leaving other in Kind::kEmpty (self-move safe).
  SendRecvSlab &operator=(SendRecvSlab &&other) noexcept {
    if (this != &other) {
      reset();
      ptr_ = std::exchange(other.ptr_, nullptr);
      bytes_ = std::exchange(other.bytes_, 0);
      deleter_ = std::exchange(other.deleter_, nullptr);
      kind_ = std::exchange(other.kind_, Kind::kEmpty);
    }
    return *this;
  }

  static SendRecvSlab alloc_host(std::size_t bytes) {
    if (bytes == 0) {
      return {};
    }
    void *p = enzo::device_pool::alloc_host_slab(bytes);
    return SendRecvSlab(p, bytes, nullptr, Kind::kHostPool);
  }

  static SendRecvSlab alloc_device(std::size_t bytes) {
    if (bytes == 0) {
      return {};
    }
    void *p = enzo::device_pool::alloc_device_slab(bytes);
    return SendRecvSlab(p, bytes, nullptr, Kind::kDevicePool);
  }

  // Wraps a heap array allocated with new[] under a custom deleter that invokes
  // delete[] on the non-cv element type. Returns empty on nullptr; bytes is
  // advisory metadata only.
  template <typename T>
  static SendRecvSlab from_typed(T *ptr, std::size_t bytes = 0) noexcept {
    if (ptr == nullptr) {
      return {};
    }
    using NonCvT = std::remove_cv_t<T>;
    void (*del)(void *) = [](void *p) { delete[] static_cast<NonCvT *>(p); };
    return SendRecvSlab(static_cast<void *>(const_cast<NonCvT *>(ptr)), bytes, del,
                        Kind::kCustomDeleter);
  }

  // Wraps a raw pointer with an optional custom deleter. A null deleter creates
  // a non-owning Kind::kBorrowed view; a null pointer returns an empty slab.
  static SendRecvSlab from_raw(void *ptr, std::size_t bytes, void (*deleter)(void *)) noexcept {
    if (ptr == nullptr) {
      return {};
    }
    if (deleter == nullptr) {
      return SendRecvSlab(ptr, bytes, nullptr, Kind::kBorrowed);
    }
    return SendRecvSlab(ptr, bytes, deleter, Kind::kCustomDeleter);
  }

  static SendRecvSlab borrow(void *ptr, std::size_t bytes = 0) noexcept {
    if (ptr == nullptr) {
      return {};
    }
    return SendRecvSlab(ptr, bytes, nullptr, Kind::kBorrowed);
  }

  // Returns the owned buffer to its matching host pool, device pool, or custom
  // deleter (leaving Kind::kBorrowed untouched) and resets pointer, byte size,
  // deleter, and kind to Kind::kEmpty. Safe to call repeatedly.
  void reset() noexcept {
    if (ptr_ != nullptr) {
      switch (kind_) {
        case Kind::kHostPool:
          enzo::device_pool::free_host_slab(ptr_, bytes_);
          break;
        case Kind::kDevicePool:
          enzo::device_pool::free_device_slab(ptr_, bytes_);
          break;
        case Kind::kCustomDeleter:
          if (deleter_ != nullptr) {
            deleter_(ptr_);
          }
          break;
        case Kind::kEmpty:
        case Kind::kBorrowed:
          break;
      }
    }
    ptr_ = nullptr;
    bytes_ = 0;
    deleter_ = nullptr;
    kind_ = Kind::kEmpty;
  }

  // Detaches ownership without freeing or invoking the deleter, returning the
  // raw pointer and resetting this slab to Kind::kEmpty.
  void *release_raw() noexcept {
    void *p = ptr_;
    ptr_ = nullptr;
    bytes_ = 0;
    deleter_ = nullptr;
    kind_ = Kind::kEmpty;
    return p;
  }

  void *data() const noexcept { return ptr_; }
  template <typename T>
  T *as() const noexcept {
    return static_cast<T *>(ptr_);
  }
  std::size_t bytes() const noexcept { return bytes_; }
  Kind kind() const noexcept { return kind_; }
  explicit operator bool() const noexcept { return ptr_ != nullptr; }

 private:
  SendRecvSlab(void *p, std::size_t b, void (*del)(void *), Kind k) noexcept
      : ptr_(p), bytes_(b), deleter_(del), kind_(k) {}

  void *ptr_ = nullptr;
  std::size_t bytes_ = 0;
  void (*deleter_)(void *) = nullptr;
  Kind kind_ = Kind::kEmpty;
};

// ---------------------------------------------------------------------------
// SendRecvSlabPair: unified GPU-aware / pinned-host staging pair
//   - on_dev && !usm && ENZO_GPU_AWARE_MPI : device slab ONLY (no shadow host)
//   - on_dev && !usm && !ENZO_GPU_AWARE_MPI: pooled host + device slabs
//   - usm or !on_dev                       : host slab ONLY (device == host)
// ---------------------------------------------------------------------------
template <typename T>
class SendRecvSlabPair {
 public:
  SendRecvSlabPair() noexcept = default;

  // Allocates count * sizeof(T) bytes according to on_dev, USM compilation,
  // ENZO_GPU_AWARE_MPI, and device_only (no allocation when count == 0). Dual
  // host and device slabs are allocated only for non-USM, non-GPU-aware,
  // non-device_only staging.
  SendRecvSlabPair(std::size_t count, bool on_dev, bool device_only = false)
      : count_(count), on_dev_(on_dev) {
    if (count == 0) {
      return;
    }
    const std::size_t bytes = count * sizeof(T);
    const bool usm = enzo::target::unified_memory_compiled();
    if (on_dev && !usm) {
#ifdef ENZO_GPU_AWARE_MPI
      (void)device_only;
      device_ = SendRecvSlab::alloc_device(bytes);
#else
      if (!device_only) {
        host_ = SendRecvSlab::alloc_host(bytes);
      }
      device_ = SendRecvSlab::alloc_device(bytes);
#endif
    } else {
      host_ = SendRecvSlab::alloc_host(bytes);
    }
  }

  // Releases both device and host slabs and clears count_ and on_dev_.
  void reset() noexcept {
    device_.reset();
    host_.reset();
    count_ = 0;
    on_dev_ = false;
  }

  // Constructs a non-owning slab pair over caller-managed host and/or device
  // pointers without touching the host or device memory pools.
  static SendRecvSlabPair borrow(T *host, T *device, std::size_t count, bool on_dev) noexcept {
    SendRecvSlabPair pair;
    pair.count_ = count;
    pair.on_dev_ = on_dev;
    const std::size_t bytes = count * sizeof(T);
    if (host != nullptr) {
      pair.host_ = SendRecvSlab::borrow(host, bytes);
    }
    if (device != nullptr) {
      pair.device_ = SendRecvSlab::borrow(device, bytes);
    }
    return pair;
  }

  std::size_t count() const noexcept { return count_; }
  std::size_t bytes() const noexcept { return count_ * sizeof(T); }
  bool on_device() const noexcept { return on_dev_; }

  T *host_ptr() const noexcept { return host_.as<T>(); }
  T *device_ptr() const noexcept { return device_ ? device_.as<T>() : host_.as<T>(); }
  T *mpi_ptr() const noexcept {
#ifdef ENZO_GPU_AWARE_MPI
    return device_ ? device_.as<T>() : host_.as<T>();
#else
    return host_.as<T>();
#endif
  }

  // Copies device slab bytes into the shadow host slab before MPI calls when
  // non-USM, non-GPU-aware staging is active; no-op otherwise. level and group
  // label device-pool transfer accounting.
  void sync_d2h([[maybe_unused]] int level = 0,
                [[maybe_unused]] enzo::target::FieldGroupIndex group =
                    enzo::target::FieldGroupIndex::kCount) const {
#ifndef ENZO_GPU_AWARE_MPI
    if (on_dev_ && !enzo::target::unified_memory_compiled() && device_ && host_ && bytes() > 0) {
      enzo::device_pool::memcpy_d2h(host_.data(), device_.data(), bytes(), level, group);
    }
#endif
  }

  // Copies shadow host slab bytes back into the device slab after MPI
  // completion when non-USM, non-GPU-aware staging is active; no-op otherwise.
  // level and group label device-pool transfer accounting.
  void sync_h2d([[maybe_unused]] int level = 0,
                [[maybe_unused]] enzo::target::FieldGroupIndex group =
                    enzo::target::FieldGroupIndex::kCount) const {
#ifndef ENZO_GPU_AWARE_MPI
    if (on_dev_ && !enzo::target::unified_memory_compiled() && device_ && host_ && bytes() > 0) {
      enzo::device_pool::memcpy_h2d(device_.data(), host_.data(), bytes(), level, group);
    }
#endif
  }

 private:
  SendRecvSlab host_;
  SendRecvSlab device_;
  std::size_t count_ = 0;
  bool on_dev_ = false;
};

}  // namespace enzo::mpi

#endif  // ENZO_MPI_H_
