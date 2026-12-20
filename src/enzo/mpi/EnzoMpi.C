/***********************************************************************
/
/  CORE MPI-3 RUNTIME, TOPOLOGY, DATATYPE REGISTRY, & LARGE-COUNT HELPERS
/
************************************************************************/

#include "mpi/EnzoMpi.h"

#include <cstdlib>
#include <cstdio>
#include <mutex>
#include <vector>

#include "ErrorExceptions.h"

namespace enzo::mpi {

#ifdef USE_MPI
namespace {

std::mutex &type_registry_mutex() {
  static std::mutex m;
  return m;
}

std::vector<MPI_Datatype> &type_registry() {
  static std::vector<MPI_Datatype> reg;
  return reg;
}

}  // namespace

void register_committed_type(MPI_Datatype dt) {
  if (dt == MPI_DATATYPE_NULL) {
    return;
  }
  std::lock_guard<std::mutex> lock(type_registry_mutex());
  type_registry().push_back(dt);
}

void free_registered_types() noexcept {
  std::lock_guard<std::mutex> lock(type_registry_mutex());
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized) {
    for (MPI_Datatype dt : type_registry()) {
      if (dt != MPI_DATATYPE_NULL) {
        MPI_Type_free(&dt);
      }
    }
  }
  type_registry().clear();
}

std::size_t type_extent_bytes(MPI_Datatype type) {
  MPI_Aint lb = 0;
  MPI_Aint extent = 0;
  const int rc = MPI_Type_get_extent(type, &lb, &extent);
  if (rc != MPI_SUCCESS || extent <= 0) {
    ENZO_FAIL("enzo::mpi: MPI_Type_get_extent failed.\n");
  }
  return static_cast<std::size_t>(extent);
}

namespace {
template <typename BytePtr, typename Op>
int for_each_large_chunk(BytePtr buf, std::size_t count, MPI_Datatype type, std::size_t chunk_limit,
                         Op &&op) {
  if (count == 0) {
    return MPI_SUCCESS;
  }
  const std::size_t eff_limit = (chunk_limit > 0) ? chunk_limit : kLargeChunkLimit;
  if (count <= eff_limit) {
    return op(buf, enzo::mpi_count(count));
  }
  const std::size_t elem_bytes = type_extent_bytes(type);
  std::size_t done = 0;
  while (done < count) {
    const std::size_t chunk = (count - done > eff_limit) ? eff_limit : (count - done);
    const int rc = op(buf + done * elem_bytes, enzo::mpi_count(chunk));
    if (rc != MPI_SUCCESS) {
      return rc;
    }
    done += chunk;
  }
  return MPI_SUCCESS;
}
}  // namespace

int isend_large(const void *buf, std::size_t count, MPI_Datatype type, int dest, int tag,
                MPI_Comm comm, std::vector<MPI_Request> &reqs_out, std::size_t chunk_limit) {
  return for_each_large_chunk(static_cast<const std::uint8_t *>(buf), count, type, chunk_limit,
                              [&](const std::uint8_t *p, int c) {
                                MPI_Request req = MPI_REQUEST_NULL;
                                const int rc = MPI_Isend(p, c, type, dest, tag, comm, &req);
                                if (rc == MPI_SUCCESS) {
                                  reqs_out.push_back(req);
                                }
                                return rc;
                              });
}

int irecv_large(void *buf, std::size_t count, MPI_Datatype type, int source, int tag, MPI_Comm comm,
                std::vector<MPI_Request> &reqs_out, std::size_t chunk_limit) {
  return for_each_large_chunk(static_cast<std::uint8_t *>(buf), count, type, chunk_limit,
                              [&](std::uint8_t *p, int c) {
                                MPI_Request req = MPI_REQUEST_NULL;
                                const int rc = MPI_Irecv(p, c, type, source, tag, comm, &req);
                                if (rc == MPI_SUCCESS) {
                                  reqs_out.push_back(req);
                                }
                                return rc;
                              });
}

int send_large(const void *buf, std::size_t count, MPI_Datatype type, int dest, int tag,
               MPI_Comm comm, std::size_t chunk_limit) {
  return for_each_large_chunk(
      static_cast<const std::uint8_t *>(buf), count, type, chunk_limit,
      [&](const std::uint8_t *p, int c) { return MPI_Send(p, c, type, dest, tag, comm); });
}

int recv_large(void *buf, std::size_t count, MPI_Datatype type, int source, int tag, MPI_Comm comm,
               std::size_t chunk_limit) {
  return for_each_large_chunk(static_cast<std::uint8_t *>(buf), count, type, chunk_limit,
                              [&](std::uint8_t *p, int c) {
                                return MPI_Recv(p, c, type, source, tag, comm, MPI_STATUS_IGNORE);
                              });
}

int bcast_large(void *buf, std::size_t count, MPI_Datatype type, int root, MPI_Comm comm,
                std::size_t chunk_limit) {
  return for_each_large_chunk(
      static_cast<std::uint8_t *>(buf), count, type, chunk_limit,
      [&](std::uint8_t *p, int c) { return MPI_Bcast(p, c, type, root, comm); });
}
#endif  // USE_MPI

Topology &Topology::instance() noexcept {
  static Topology topo;
  return topo;
}

void Topology::initialize() {
  if (initialized_) {
    return;
  }
#ifdef USE_MPI
  world_ = MPI_COMM_WORLD;
  MPI_Comm_rank(world_, &world_rank_);
  MPI_Comm_size(world_, &world_size_);

  if (MPI_Comm_split_type(world_, MPI_COMM_TYPE_SHARED, world_rank_, MPI_INFO_NULL, &node_comm_) !=
          MPI_SUCCESS ||
      node_comm_ == MPI_COMM_NULL) {
    // Fallback to a singleton communicator if shared-memory split fails.
    MPI_Comm_split(world_, world_rank_, 0, &node_comm_);
  }
  MPI_Comm_rank(node_comm_, &node_rank_);
  MPI_Comm_size(node_comm_, &node_size_);

  node_global_ranks_.resize(static_cast<std::size_t>(node_size_), world_rank_);
  MPI_Allgather(&world_rank_, 1, MPI_INT, node_global_ranks_.data(), 1, MPI_INT, node_comm_);

  const int color = (node_rank_ == 0) ? 0 : MPI_UNDEFINED;
  MPI_Comm_split(world_, color, world_rank_, &node_leader_comm_);
  if (node_rank_ == 0 && node_leader_comm_ != MPI_COMM_NULL) {
    MPI_Comm_rank(node_leader_comm_, &node_id_);
    MPI_Comm_size(node_leader_comm_, &num_nodes_);
  }
  MPI_Bcast(&node_id_, 1, MPI_INT, 0, node_comm_);
  MPI_Bcast(&num_nodes_, 1, MPI_INT, 0, node_comm_);
#else
  world_rank_ = 0;
  world_size_ = 1;
  node_rank_ = 0;
  node_size_ = 1;
  num_nodes_ = 1;
  node_id_ = 0;
  node_global_ranks_.assign(1, 0);
#endif
  initialized_ = true;
}

void Topology::finalize() noexcept {
  if (!initialized_) {
    return;
  }
#ifdef USE_MPI
  free_registered_types();
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized) {
    if (node_leader_comm_ != MPI_COMM_NULL) {
      MPI_Comm_free(&node_leader_comm_);
    }
    if (node_comm_ != MPI_COMM_NULL) {
      MPI_Comm_free(&node_comm_);
    }
  }
  node_leader_comm_ = MPI_COMM_NULL;
  node_comm_ = MPI_COMM_NULL;
#endif
  node_global_ranks_.clear();
  initialized_ = false;
}

}  // namespace enzo::mpi
