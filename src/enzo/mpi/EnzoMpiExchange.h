/***********************************************************************
/
/  DYNAMIC MPI-3 EXCHANGE CONTEXT (REPLACES STATIC 150K/200K ARRAYS)
/
/  PURPOSE:
/    Provides dynamic, zero-ceiling non-blocking receive and buffered-send
/    tracking with:
/      - 96-byte inline SBO move-only completion callbacks (zero heap alloc)
/      - Two-step receive metadata staging for delegated MPI_Irecv calls
/      - Matched-probe (MPI_Improbe/MPI_Imrecv) FIFO queue for dynamic sizes
/      - Free-list send arena with automatic MPI_Testsome reaping and
/        explicit stored tags (fixes LastActiveIndex leak, delete[] (char*)
/        UB, and uninitialized Status.MPI_TAG reads)
/      - Deterministic conflict-free OpenMP unpack waves
/
************************************************************************/

#ifndef ENZO_MPI_EXCHANGE_H_
#define ENZO_MPI_EXCHANGE_H_

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>

#include "macros_and_parameters.h"
#include "mpi/EnzoMpi.h"

struct fluxes;
struct TopGridData;

extern int CommunicationDirection;
extern int CommunicationReceiveCurrentDependsOn;
extern int MyProcessorNumber;

namespace enzo::mpi {

// Inline SBO move-only receive completion callback (96 bytes accommodates
// two grid pointers + FLOAT[3] even under ENZO_PARTICLES=128 + extra ints).
class ReceiveCallback {
 public:
  static constexpr std::size_t kStorageSize = 96;
  static constexpr std::size_t kStorageAlign = alignof(std::max_align_t);

  ReceiveCallback() noexcept = default;
  ~ReceiveCallback() noexcept { reset(); }

  ReceiveCallback(const ReceiveCallback &) = delete;
  ReceiveCallback &operator=(const ReceiveCallback &) = delete;

  ReceiveCallback(ReceiveCallback &&other) noexcept { move_from(other); }
  ReceiveCallback &operator=(ReceiveCallback &&other) noexcept {
    if (this != &other) {
      reset();
      move_from(other);
    }
    return *this;
  }

  // Constructs an inline SBO-stored receive callback from any callable fitting in
  // kStorageSize (96 B) with nothrow move semantics, wiring type-erased vtable thunks.
  template <typename Fn,
            typename = std::enable_if_t<!std::is_same_v<std::decay_t<Fn>, ReceiveCallback>>>
  ReceiveCallback(Fn &&fn) noexcept {  // NOLINT(google-explicit-constructor)
    using Decayed = std::decay_t<Fn>;
    static_assert(sizeof(Decayed) <= kStorageSize,
                  "ReceiveCallback functor exceeds 96-byte inline SBO storage");
    static_assert(alignof(Decayed) <= kStorageAlign,
                  "ReceiveCallback functor alignment exceeds max_align_t");
    static_assert(std::is_nothrow_move_constructible_v<Decayed>,
                  "ReceiveCallback functor must be nothrow move-constructible");
    ::new (static_cast<void *>(storage_)) Decayed(std::forward<Fn>(fn));
    invoke_ = [](void *s, fluxes **sfe[], int ns[], TopGridData *md) -> int {
      return (*static_cast<Decayed *>(s))(sfe, ns, md);
    };
    move_ = [](void *dst, void *src) noexcept {
      ::new (dst) Decayed(std::move(*static_cast<Decayed *>(src)));
      static_cast<Decayed *>(src)->~Decayed();
    };
    destroy_ = [](void *s) noexcept { static_cast<Decayed *>(s)->~Decayed(); };
  }

  explicit operator bool() const noexcept { return invoke_ != nullptr; }

  int operator()(fluxes **sfe[], int ns[], TopGridData *md) {
    return invoke_(static_cast<void *>(storage_), sfe, ns, md);
  }

  // Destroys any stored inline callable in storage_ and clears all three
  // dispatch pointers without heap deallocation.
  void reset() noexcept {
    if (destroy_ != nullptr) {
      destroy_(static_cast<void *>(storage_));
    }
    invoke_ = nullptr;
    move_ = nullptr;
    destroy_ = nullptr;
  }

 private:
  // Placement-moves the inline SBO callable from other into storage_ and nulls
  // other's dispatch pointers. Precondition: *this is empty or already reset.
  void move_from(ReceiveCallback &other) noexcept {
    if (other.invoke_ != nullptr) {
      other.move_(static_cast<void *>(storage_), static_cast<void *>(other.storage_));
      invoke_ = std::exchange(other.invoke_, nullptr);
      move_ = std::exchange(other.move_, nullptr);
      destroy_ = std::exchange(other.destroy_, nullptr);
    }
  }

  alignas(kStorageAlign) unsigned char storage_[kStorageSize]{};
  int (*invoke_)(void *, fluxes **[], int[], TopGridData *) = nullptr;
  void (*move_)(void *, void *) noexcept = nullptr;
  void (*destroy_)(void *) noexcept = nullptr;
};

struct ReceiveMeta {
  ReceiveCallback callback;
  const void *grid_one = nullptr;
  const void *grid_two = nullptr;
  int flux_parent_igrid = -1;
  int depends_on = -1;
  int call_type = 0;
  int user_arg = 0;
  bool parallel_safe = false;
  bool g2_readonly = false;
};

class ExchangeContext {
 public:
  static ExchangeContext &global() noexcept;

  // Thread-local active receive buffer during callback execution (OpenMP-safe).
  static void *current_receive_buffer() noexcept;
  static std::size_t current_receive_bytes() noexcept;
  static int current_receive_index() noexcept;
  static int current_receive_arg() noexcept;

  ExchangeContext() = default;
  ~ExchangeContext() noexcept = default;

  ExchangeContext(const ExchangeContext &) = delete;
  ExchangeContext &operator=(const ExchangeContext &) = delete;

#ifdef USE_MPI
  // One-step non-blocking receive registration. Returns slot index.
  int post_receive(MPI_Request req, SendRecvSlab slab, ReceiveMeta meta);

  // Two-step registration for outer methods delegating MPI_Irecv to inner helpers.
  void stage_receive_meta(ReceiveMeta meta);
  void set_staged_flux_args(int igrid, int isubgrid, int subling) noexcept {
    staged_flux_igrid_ = igrid;
    staged_flux_isubgrid_ = isubgrid;
    staged_flux_subling_ = subling;
  }
  void get_staged_flux_args(int &igrid, int &isubgrid, int &subling) const noexcept {
    igrid = staged_flux_igrid_;
    isubgrid = staged_flux_isubgrid_;
    subling = staged_flux_subling_;
  }
  void clear_staged_receive_meta() noexcept;
  bool has_staged_receive_meta() const noexcept { return staged_meta_.has_value(); }
  int commit_staged_receive(MPI_Request req, SendRecvSlab slab, int depends_on_override = -2);

  // Dynamic-size matched-probe receive (preserves strict per-(source, tag) FIFO order).
  int post_mprobe_receive(int source, int tag, MPI_Comm comm, ReceiveMeta meta);

  // Dynamic free-list buffered/in-place send arena.
  int post_send(SendRecvSlab slab, int count, MPI_Datatype type, int dest, int tag, MPI_Comm comm);
  void reap_sends();
  int purge_sends();
  int cancel_sends_by_tag(int tag);
  void drain_all_sends();
#endif

  int wait_and_process_all(fluxes **SubgridFluxesEstimate[], int NumberOfSubgrids[],
                           TopGridData *MetaData);

  std::size_t pending_receive_count() const noexcept;
  std::size_t active_send_count() const noexcept { return active_send_count_; }
  std::size_t send_arena_capacity() const noexcept {
#ifdef USE_MPI
    return sends_.size();
#else
    return 0;
#endif
  }

  void reset_receives() noexcept;
  void set_receive_depends_on([[maybe_unused]] int slot, [[maybe_unused]] int dep) noexcept {
#ifdef USE_MPI
    if (slot >= 0 && static_cast<std::size_t>(slot) < receives_.size()) {
      receives_[static_cast<std::size_t>(slot)].meta.depends_on = dep;
    }
#endif
  }

  // Chains depends_on links in post order across receives_[start_slot..end) so
  // callbacks execute sequentially. When per_grid_one is true, each slot
  // depends only on the latest prior slot sharing its grid_one pointer,
  // preserving per-grid ordering while allowing cross-grid parallelism.
  void chain_receives_in_post_order([[maybe_unused]] int start_slot = 0,
                                    [[maybe_unused]] bool per_grid_one = false) noexcept {
#ifdef USE_MPI
    const int first = (start_slot > 0) ? start_slot : 0;
    const int n = static_cast<int>(receives_.size());
    int prev_global = -1;
    for (int s = first; s < n; ++s) {
      if (!per_grid_one) {
        receives_[static_cast<std::size_t>(s)].meta.depends_on = prev_global;
        prev_global = s;
      } else {
        int dep = -1;
        const void *g1 = receives_[static_cast<std::size_t>(s)].meta.grid_one;
        for (int p = s - 1; p >= first; --p) {
          if (receives_[static_cast<std::size_t>(p)].meta.grid_one == g1) {
            dep = p;
            break;
          }
        }
        receives_[static_cast<std::size_t>(s)].meta.depends_on = dep;
      }
    }
#endif
  }

 private:
#ifdef USE_MPI
  struct PendingReceive {
    ReceiveMeta meta;
    SendRecvSlab slab;
    bool done = false;
  };

  struct PendingMprobe {
    int source = MPI_ANY_SOURCE;
    int tag = 0;
    MPI_Comm comm = MPI_COMM_WORLD;
    ReceiveMeta meta;
    int recv_slot = -1;
    bool matched = false;
  };

  struct PendingSend {
    SendRecvSlab slab;
    MPI_Request req = MPI_REQUEST_NULL;
    int tag = 0;
    int active_pos = -1;
    bool active = false;
  };

  void release_send_slot(int slot) noexcept;
  int poll_mprobes();
  void finish_receive_slot(int slot);

  std::vector<MPI_Request> recv_reqs_;
  std::vector<PendingReceive> receives_;
  std::vector<PendingMprobe> mprobes_;
  std::optional<ReceiveMeta> staged_meta_;
  int staged_flux_igrid_ = -1;
  int staged_flux_isubgrid_ = 0;
  int staged_flux_subling_ = 0;

  std::vector<PendingSend> sends_;
  std::vector<int> free_send_slots_;
  std::vector<int> active_send_slots_;
  std::size_t send_call_count_ = 0;
  std::size_t next_reap_send_call_ = 64;

  // Reusable scratch buffers for MPI_Testsome / MPI_Waitsome.
  void collect_active_send_reqs();

  std::vector<MPI_Request> test_reqs_;
  std::vector<int> test_slots_;
  std::vector<int> done_indices_;
  std::vector<MPI_Status> done_statuses_;
#endif
  std::size_t active_send_count_ = 0;
};

#ifdef USE_MPI
// Builds ReceiveMeta stamped with CommunicationReceiveCurrentDependsOn and
// stages it on ExchangeContext::global() for a later commit_staged_receive call.
inline void stage_grid_receive(const void *g1, const void *g2, int call_type, bool parallel_safe,
                               bool g2_readonly, ReceiveCallback cb, int user_arg = 0) {
  ReceiveMeta meta;
  meta.grid_one = g1;
  meta.grid_two = g2;
  meta.depends_on = CommunicationReceiveCurrentDependsOn;
  meta.call_type = call_type;
  meta.user_arg = user_arg;
  meta.parallel_safe = parallel_safe;
  meta.g2_readonly = g2_readonly;
  meta.callback = std::move(cb);
  ExchangeContext::global().stage_receive_meta(std::move(meta));
}

// Captures edge_offset[0..grid_rank-1] by value (zero-padding higher axes) and
// stages a ReceiveCallback invoking fn(self, other, eo), freeing callers from
// keeping edge_offset alive until MPI wait completion.
template <typename GridT, typename Fn>
inline void stage_grid_edge_offset_receive(GridT *self, GridT *other, const FLOAT edge_offset[3],
                                           int grid_rank, int call_type, bool parallel_safe,
                                           bool g2_readonly, Fn &&fn, int user_arg = 0) {
  const FLOAT eo0 = edge_offset[0];
  const FLOAT eo1 = (grid_rank > 1) ? edge_offset[1] : 0;
  const FLOAT eo2 = (grid_rank > 2) ? edge_offset[2] : 0;
  stage_grid_receive(
      self, other, call_type, parallel_safe, g2_readonly,
      [self, other, eo0, eo1, eo2, fn = std::forward<Fn>(fn)](fluxes ** /*sfe*/[], int /*ns*/[],
                                                              TopGridData * /*md*/) -> int {
        FLOAT eo[3] = {eo0, eo1, eo2};
        return fn(self, other, eo);
      },
      user_arg);
}

// Stages a parallel-safe self-to-self call_type=16 region copy (ALL_FIELDS,
// NEW_ONLY) covering [0, grid_dim) via CommunicationSendRegion, capturing
// grid_dim by value.
template <typename GridT>
inline void stage_move_grid_region(GridT *self, const int grid_dim[3]) {
  const int d0 = grid_dim[0];
  const int d1 = grid_dim[1];
  const int d2 = grid_dim[2];
  stage_grid_receive(
      self, self, 16, /*parallel_safe=*/true, /*g2_readonly=*/false,
      [self, d0, d1, d2](fluxes ** /*sfe*/[], int /*ns*/[], TopGridData * /*md*/) -> int {
        int gdim[3] = {d0, d1, d2};
        int zero[3] = {0, 0, 0};
        return self->CommunicationSendRegion(self, MyProcessorNumber, ALL_FIELDS, NEW_ONLY, zero,
                                             gdim);
      });
}

// Registers an already-posted MPI_Request and owning SendRecvSlab in one step
// with CommunicationReceiveCurrentDependsOn on ExchangeContext::global(),
// returning the assigned receive slot index.
inline int post_grid_receive(MPI_Request req, SendRecvSlab slab, const void *g1, const void *g2,
                             int call_type, bool parallel_safe, ReceiveCallback cb,
                             int user_arg = 0) {
  ReceiveMeta meta;
  meta.grid_one = g1;
  meta.grid_two = g2;
  meta.depends_on = CommunicationReceiveCurrentDependsOn;
  meta.call_type = call_type;
  meta.user_arg = user_arg;
  meta.parallel_safe = parallel_safe;
  meta.callback = std::move(cb);
  return ExchangeContext::global().post_receive(req, std::move(slab), std::move(meta));
}

#endif  // USE_MPI

template <typename T>
inline void delete_if_not_receive(T *&ptr) noexcept {
  if (CommunicationDirection != COMMUNICATION_RECEIVE) {
    delete[] ptr;
  }
  ptr = nullptr;
}

}  // namespace enzo::mpi

#endif  // ENZO_MPI_EXCHANGE_H_
