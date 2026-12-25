/***********************************************************************
/
/  CORE MPI-3 RUNTIME, TOPOLOGY, DATATYPE REGISTRY, & LARGE-COUNT HELPERS
/
************************************************************************/

#include "mpi/EnzoMpi.h"

#include <algorithm>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <mutex>
#include <vector>
#ifdef USE_MPI
#include <unistd.h>
#endif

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

namespace {

struct NbxCommPair {
  MPI_Comm parent = MPI_COMM_NULL;
  MPI_Comm dups[2] = {MPI_COMM_NULL, MPI_COMM_NULL};
  int parity = 0;
};

int g_nbx_comm_keyval = MPI_KEYVAL_INVALID;
int g_nbx_self_keyval = MPI_KEYVAL_INVALID;
bool g_nbx_self_registered = false;

std::vector<NbxCommPair *> &nbx_pair_registry() {
  static std::vector<NbxCommPair *> reg;
  return reg;
}

void release_nbx_pair_comms(NbxCommPair *pair) noexcept {
  if (pair == nullptr) {
    return;
  }
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized) {
    for (int i = 0; i < 2; ++i) {
      if (pair->dups[i] != MPI_COMM_NULL) {
        MPI_Comm_free(&pair->dups[i]);
        pair->dups[i] = MPI_COMM_NULL;
      }
    }
  } else {
    pair->dups[0] = MPI_COMM_NULL;
    pair->dups[1] = MPI_COMM_NULL;
  }
}

int nbx_comm_attr_delete_fn(MPI_Comm /*comm*/, int /*keyval*/, void *attr_val,
                            void * /*extra_state*/) {
  auto *pair = static_cast<NbxCommPair *>(attr_val);
  if (pair != nullptr) {
    release_nbx_pair_comms(pair);
    auto &reg = nbx_pair_registry();
    reg.erase(std::remove(reg.begin(), reg.end(), pair), reg.end());
    delete pair;
  }
  return MPI_SUCCESS;
}

int nbx_self_finalize_delete_fn(MPI_Comm /*comm*/, int /*keyval*/, void * /*attr_val*/,
                                void * /*extra_state*/) {
  g_nbx_self_registered = false;
  free_registered_nbx_comms();
  if (g_nbx_comm_keyval != MPI_KEYVAL_INVALID) {
    MPI_Comm_free_keyval(&g_nbx_comm_keyval);
    g_nbx_comm_keyval = MPI_KEYVAL_INVALID;
  }
  if (g_nbx_self_keyval != MPI_KEYVAL_INVALID) {
    MPI_Comm_free_keyval(&g_nbx_self_keyval);
    g_nbx_self_keyval = MPI_KEYVAL_INVALID;
  }
  return MPI_SUCCESS;
}

}  // namespace

void free_registered_nbx_comms() noexcept {
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (finalized) {
    nbx_pair_registry().clear();
    return;
  }
  if (g_nbx_comm_keyval != MPI_KEYVAL_INVALID) {
    while (!nbx_pair_registry().empty()) {
      NbxCommPair *pair = nbx_pair_registry().back();
      const MPI_Comm parent = (pair != nullptr) ? pair->parent : MPI_COMM_NULL;
      if (parent != MPI_COMM_NULL &&
          MPI_Comm_delete_attr(parent, g_nbx_comm_keyval) == MPI_SUCCESS) {
        continue;
      }
      nbx_pair_registry().pop_back();
      release_nbx_pair_comms(pair);
      delete pair;
    }
  }
}

MPI_Comm next_nbx_epoch_comm(MPI_Comm parent_comm) {
  if (parent_comm == MPI_COMM_NULL) {
    return MPI_COMM_NULL;
  }
  if (g_nbx_comm_keyval == MPI_KEYVAL_INVALID) {
    if (MPI_Comm_create_keyval(MPI_COMM_NULL_COPY_FN, &nbx_comm_attr_delete_fn, &g_nbx_comm_keyval,
                               nullptr) != MPI_SUCCESS) {
      ENZO_FAIL("enzo::mpi::next_nbx_epoch_comm: MPI_Comm_create_keyval failed.\n");
    }
  }
  if (!g_nbx_self_registered) {
    if (g_nbx_self_keyval == MPI_KEYVAL_INVALID) {
      if (MPI_Comm_create_keyval(MPI_COMM_NULL_COPY_FN, &nbx_self_finalize_delete_fn,
                                 &g_nbx_self_keyval, nullptr) != MPI_SUCCESS) {
        ENZO_FAIL("enzo::mpi::next_nbx_epoch_comm: MPI_Comm_create_keyval (self) failed.\n");
      }
    }
    if (MPI_Comm_set_attr(MPI_COMM_SELF, g_nbx_self_keyval, reinterpret_cast<void *>(1)) !=
        MPI_SUCCESS) {
      ENZO_FAIL("enzo::mpi::next_nbx_epoch_comm: MPI_Comm_set_attr (self) failed.\n");
    }
    g_nbx_self_registered = true;
    register_finalize_callback(&free_registered_nbx_comms);
  }

  void *attr_ptr = nullptr;
  int flag = 0;
  if (MPI_Comm_get_attr(parent_comm, g_nbx_comm_keyval, &attr_ptr, &flag) != MPI_SUCCESS) {
    ENZO_FAIL("enzo::mpi::next_nbx_epoch_comm: MPI_Comm_get_attr failed.\n");
  }
  auto *pair = flag ? static_cast<NbxCommPair *>(attr_ptr) : nullptr;
  if (pair == nullptr) {
    pair = new NbxCommPair();
    pair->parent = parent_comm;
    if (MPI_Comm_dup(parent_comm, &pair->dups[0]) != MPI_SUCCESS ||
        MPI_Comm_dup(parent_comm, &pair->dups[1]) != MPI_SUCCESS) {
      release_nbx_pair_comms(pair);
      delete pair;
      ENZO_FAIL("enzo::mpi::next_nbx_epoch_comm: MPI_Comm_dup failed.\n");
    }
    if (MPI_Comm_set_attr(parent_comm, g_nbx_comm_keyval, pair) != MPI_SUCCESS) {
      release_nbx_pair_comms(pair);
      delete pair;
      ENZO_FAIL("enzo::mpi::next_nbx_epoch_comm: MPI_Comm_set_attr failed.\n");
    }
    nbx_pair_registry().push_back(pair);
  }

  const MPI_Comm active = pair->dups[pair->parity & 1];
  pair->parity ^= 1;
  return active;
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

int bcast_large(void *buf, std::size_t count, MPI_Datatype type, int root, MPI_Comm comm,
                std::size_t chunk_limit) {
  return for_each_large_chunk(
      static_cast<std::uint8_t *>(buf), count, type, chunk_limit,
      [&](std::uint8_t *p, int c) { return MPI_Bcast(p, c, type, root, comm); });
}
#endif  // USE_MPI

namespace {
std::vector<void (*)() noexcept> &finalize_callbacks() {
  static std::vector<void (*)() noexcept> cbs;
  return cbs;
}
}  // namespace

void register_finalize_callback(void (*fn)() noexcept) {
  if (fn == nullptr) {
    return;
  }
  auto &cbs = finalize_callbacks();
  for (auto existing : cbs) {
    if (existing == fn) {
      return;
    }
  }
  cbs.push_back(fn);
}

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
    node_comm_is_shared_ = false;
  } else {
    node_comm_is_shared_ = true;
  }
  MPI_Comm_rank(node_comm_, &node_rank_);
  MPI_Comm_size(node_comm_, &node_size_);

  // Some MPI builds (e.g., OpenMPI 4.1.x without shared-memory locality) return
  // MPI_SUCCESS from MPI_COMM_TYPE_SHARED yet place every rank in a singleton
  // communicator. Fall back to hostname-based grouping when that happens.
  if (world_size_ > 1) {
    int max_node_size = node_size_;
    MPI_Allreduce(MPI_IN_PLACE, &max_node_size, 1, MPI_INT, MPI_MAX, world_);
    if (max_node_size == 1) {
      constexpr int kHostNameLen = 256;
      char my_host[kHostNameLen] = {};
      if (gethostname(my_host, kHostNameLen - 1) != 0) {
        my_host[0] = '\0';
      }
      my_host[kHostNameLen - 1] = '\0';
      std::vector<char> all_hosts(static_cast<std::size_t>(world_size_) * kHostNameLen, '\0');
      MPI_Allgather(my_host, kHostNameLen, MPI_CHAR, all_hosts.data(), kHostNameLen, MPI_CHAR,
                    world_);
      int host_color = world_rank_;
      int has_shared_host = 0;
      if (my_host[0] != '\0') {
        for (int r = 0; r < world_size_; ++r) {
          const char *other = &all_hosts[static_cast<std::size_t>(r) * kHostNameLen];
          if (std::strcmp(my_host, other) == 0) {
            if (r < host_color) {
              host_color = r;
            }
            if (r != world_rank_) {
              has_shared_host = 1;
            }
          }
        }
      }
      int any_shared_host = 0;
      MPI_Allreduce(&has_shared_host, &any_shared_host, 1, MPI_INT, MPI_MAX, world_);
      if (any_shared_host != 0) {
        MPI_Comm_free(&node_comm_);
        MPI_Comm_split(world_, host_color, world_rank_, &node_comm_);
        node_comm_is_shared_ = false;
        MPI_Comm_rank(node_comm_, &node_rank_);
        MPI_Comm_size(node_comm_, &node_size_);
      }
    }
  }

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
  for (auto fn : finalize_callbacks()) {
    if (fn != nullptr) {
      fn();
    }
  }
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
  node_comm_is_shared_ = false;
#endif
  node_global_ranks_.clear();
  initialized_ = false;
}

}  // namespace enzo::mpi
