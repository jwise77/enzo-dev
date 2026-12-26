/***********************************************************************
/
/  RAII MPI-3 NON-BLOCKING COLLECTIVES
/
/  PURPOSE:
/    Move-only RAII wrappers over MPI_Iallreduce, MPI_Ireduce, MPI_Ibcast,
/    MPI_Iallgather, and MPI_Ibarrier that safely degrade to immediate
/    no-ops when USE_MPI is disabled or world_size == 1.
/
************************************************************************/

#ifndef ENZO_MPI_COLLECTIVES_H_
#define ENZO_MPI_COLLECTIVES_H_

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "EnzoTraits.h"

namespace enzo::mpi {

#ifdef USE_MPI
// Waits on a non-null MPI_Request if MPI is not yet finalized, then clears it
// to MPI_REQUEST_NULL. Used from noexcept destructors and move assignment.
inline void safe_wait_and_ignore(MPI_Request &req) noexcept {
  if (req == MPI_REQUEST_NULL) {
    return;
  }
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized) {
    MPI_Wait(&req, MPI_STATUS_IGNORE);
  }
  req = MPI_REQUEST_NULL;
}
#endif

class AsyncCollectiveBase {
 public:
  AsyncCollectiveBase() noexcept = default;
  ~AsyncCollectiveBase() noexcept {
#ifdef USE_MPI
    safe_wait_and_ignore(req_);
#endif
  }

  AsyncCollectiveBase(const AsyncCollectiveBase &) = delete;
  AsyncCollectiveBase &operator=(const AsyncCollectiveBase &) = delete;

  // Transfers active/completed flags and MPI_Request ownership from other,
  // leaving other inactive, completed, and holding MPI_REQUEST_NULL.
  AsyncCollectiveBase(AsyncCollectiveBase &&other) noexcept
      : active_(std::exchange(other.active_, false)),
        completed_(std::exchange(other.completed_, true))
#ifdef USE_MPI
        ,
        req_(std::exchange(other.req_, MPI_REQUEST_NULL))
#endif
  {
  }

  // Waits on any currently owned request before stealing ownership and state
  // flags from other (self-move safe).
  AsyncCollectiveBase &operator=(AsyncCollectiveBase &&other) noexcept {
    if (this != &other) {
#ifdef USE_MPI
      safe_wait_and_ignore(req_);
      req_ = std::exchange(other.req_, MPI_REQUEST_NULL);
#endif
      active_ = std::exchange(other.active_, false);
      completed_ = std::exchange(other.completed_, true);
    }
    return *this;
  }

  // Non-blocking completion poll via MPI_Test. Returns true immediately when
  // inactive, already completed, or built without USE_MPI; marks completed on
  // finish and fails via ENZO_FAIL on MPI error.
  bool test() {
    if (!active_ || completed_) {
      return true;
    }
#ifdef USE_MPI
    int flag = 0;
    const int rc = MPI_Test(&req_, &flag, MPI_STATUS_IGNORE);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("AsyncCollectiveBase::test: MPI_Test failed.\n");
    }
    if (flag) {
      active_ = false;
      completed_ = true;
    }
    return flag != 0;
#else
    return true;
#endif
  }

  // Blocks in MPI_Wait if an operation is still active and incomplete, then
  // clears active_ and sets completed_ = true. Fails via ENZO_FAIL on error.
  void wait() {
    if (!active_ || completed_) {
      return;
    }
#ifdef USE_MPI
    const int rc = MPI_Wait(&req_, MPI_STATUS_IGNORE);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("AsyncCollectiveBase::wait: MPI_Wait failed.\n");
    }
#endif
    active_ = false;
    completed_ = true;
  }

  bool active() const noexcept { return active_; }

 protected:
  bool active_ = false;
  bool completed_ = true;
#ifdef USE_MPI
  MPI_Request req_ = MPI_REQUEST_NULL;
#endif
};

template <typename T>
class AsyncReduction : public AsyncCollectiveBase {
 public:
  AsyncReduction() noexcept = default;
  AsyncReduction(AsyncReduction &&) noexcept = default;
  AsyncReduction &operator=(AsyncReduction &&) noexcept = default;

#ifdef USE_MPI
  // Launches an MPI_Iallreduce of count elements of T via start_impl. Passing
  // out == nullptr redirects the result into internal recv_buf_ (read via
  // value() or data()).
  void start_allreduce(const T *in, T *out, int count, MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD) {
    start_impl(
        in, out, count, comm,
        [&](const T *src, T *dst, int cnt, MPI_Request *req) {
          return MPI_Iallreduce(src, dst, cnt, enzo::mpi_type<T>(), op, comm, req);
        },
        "AsyncReduction::start_allreduce: MPI_Iallreduce failed.\n");
  }

  void start_allreduce_scalar(T val, MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD) {
    start_allreduce(&val, nullptr, 1, op, comm);
  }

  // Launches an MPI_Ireduce of count elements of T onto root via start_impl.
  // Single-rank communicators copy locally without invoking MPI.
  void start_reduce(const T *in, T *out, int count, MPI_Op op, int root = 0,
                    MPI_Comm comm = MPI_COMM_WORLD) {
    start_impl(
        in, out, count, comm,
        [&](const T *src, T *dst, int cnt, MPI_Request *req) {
          return MPI_Ireduce(src, dst, cnt, enzo::mpi_type<T>(), op, root, comm, req);
        },
        "AsyncReduction::start_reduce: MPI_Ireduce failed.\n");
  }
#endif

  T value() {
    wait();
    if (external_out_ != nullptr) {
      return external_out_[0];
    }
    return recv_buf_.empty() ? T(0) : recv_buf_[0];
  }

  const T *data() {
    wait();
    return (external_out_ != nullptr) ? external_out_ : recv_buf_.data();
  }

  int count() const noexcept { return count_; }

 private:
#ifdef USE_MPI
  // Shared launch path for non-blocking reductions. Drains any prior in-flight
  // request, copies in[0..count) into send_buf_ so callers may reuse in right
  // away, handles count <= 0 or size <= 1 locally, sizes recv_buf_ when
  // out == nullptr, and calls launch with enzo::mpi_count(count).
  template <typename LaunchFn>
  void start_impl(const T *in, T *out, int count, MPI_Comm comm, LaunchFn &&launch,
                  const char *err_msg) {
    wait();
    if (count <= 0) {
      return;
    }
    int size = 1;
    MPI_Comm_size(comm, &size);
    send_buf_.assign(in, in + count);
    external_out_ = out;
    count_ = count;
    if (size <= 1) {
      if (out != nullptr && out != in) {
        for (int i = 0; i < count; ++i) {
          out[i] = send_buf_[static_cast<std::size_t>(i)];
        }
      } else {
        recv_buf_ = send_buf_;
      }
      active_ = false;
      completed_ = true;
      return;
    }
    T *dst = out;
    if (dst == nullptr) {
      recv_buf_.resize(static_cast<std::size_t>(count));
      dst = recv_buf_.data();
    }
    if (launch(send_buf_.data(), dst, enzo::mpi_count(count), &req_) != MPI_SUCCESS) {
      ENZO_FAIL(err_msg);
    }
    active_ = true;
    completed_ = false;
  }
#endif

  std::vector<T> send_buf_;
  std::vector<T> recv_buf_;
  T *external_out_ = nullptr;
  int count_ = 0;
};

template <typename T>
class AsyncBcast : public AsyncCollectiveBase {
 public:
#ifdef USE_MPI
  // Launches an in-place MPI_Ibcast of count elements from root after waiting
  // on any prior broadcast. No-op for count <= 0 or size <= 1; buf must remain
  // valid until test() returns true or wait() returns.
  void start(T *buf, int count, int root = 0, MPI_Comm comm = MPI_COMM_WORLD) {
    wait();
    if (count <= 0) {
      return;
    }
    int size = 1;
    MPI_Comm_size(comm, &size);
    if (size <= 1) {
      return;
    }
    const int rc = MPI_Ibcast(buf, enzo::mpi_count(count), enzo::mpi_type<T>(), root, comm, &req_);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("AsyncBcast::start: MPI_Ibcast failed.\n");
    }
    active_ = true;
    completed_ = false;
  }
#endif
};

template <typename T>
class AsyncAllgather : public AsyncCollectiveBase {
 public:
#ifdef USE_MPI
  // Launches an MPI_Iallgather of send_count elements per rank into recv_buf
  // (sized for size * send_count elements) after finishing any prior request.
  // Copies locally when size <= 1; both buffers must stay valid until complete.
  void start(const T *send_buf, int send_count, T *recv_buf, MPI_Comm comm = MPI_COMM_WORLD) {
    wait();
    if (send_count <= 0) {
      return;
    }
    int size = 1;
    MPI_Comm_size(comm, &size);
    if (size <= 1) {
      std::copy(send_buf, send_buf + send_count, recv_buf);
      return;
    }
    const int rc =
        MPI_Iallgather(send_buf, enzo::mpi_count(send_count), enzo::mpi_type<T>(), recv_buf,
                       enzo::mpi_count(send_count), enzo::mpi_type<T>(), comm, &req_);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("AsyncAllgather::start: MPI_Iallgather failed.\n");
    }
    active_ = true;
    completed_ = false;
  }
#endif
};

class AsyncBarrier : public AsyncCollectiveBase {
 public:
#ifdef USE_MPI
  // Launches an MPI_Ibarrier on comm after completing any prior barrier. No-op
  // when communicator size <= 1.
  void start(MPI_Comm comm = MPI_COMM_WORLD) {
    wait();
    int size = 1;
    MPI_Comm_size(comm, &size);
    if (size <= 1) {
      return;
    }
    const int rc = MPI_Ibarrier(comm, &req_);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("AsyncBarrier::start: MPI_Ibarrier failed.\n");
    }
    active_ = true;
    completed_ = false;
  }
#endif
};

}  // namespace enzo::mpi

#endif  // ENZO_MPI_COLLECTIVES_H_
