/***********************************************************************
/
/  COALESCED HOST-PATH GRAVITATING MASS OVERLAP MPI EXCHANGE
/
/  PURPOSE:
/    Extracted from PrepareDensityField.C to keep the gravity orchestration
/    driver high-level and below the 1,000-code-line ceiling. Coalesces 3D
/    cross-rank sibling overlaps per peer rank for PGMF2a (kAddPmf) and
/    CopyOverlappingMassField (kCopyGmf) using SendRecvSlabPair<Real>,
/    large-count P2P helpers, and receive-first OpenMP unpacking.
/
************************************************************************/

#ifndef ENZO_PREPARE_DENSITY_FIELD_HOST_EXCHANGE_H_
#define ENZO_PREPARE_DENSITY_FIELD_HOST_EXCHANGE_H_

#include <cstddef>
#include <vector>

#ifdef USE_MPI
#include <mpi.h>
#endif

#include "macros_and_parameters.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNodeShmP2P.h"

class grid;
struct HierarchyEntry;
struct SiblingGridList;
struct TopGridData;

namespace enzo::grav {

enum class HostMassOverlapOp : int { kCopyGmf = 0, kAddPmf = 1 };

class HostMassOverlapExchange {
 public:
  void build_and_start(HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList *SiblingList,
                       TopGridData *MetaData, HostMassOverlapOp op, int mpi_tag);
  void wait_and_apply();

 private:
  struct RecvDest {
    Real *dst_ptr = nullptr;
    int tdim0 = 1;
    int tdim1 = 1;
    std::size_t begin = 0;
    std::size_t end = 0;
  };
  struct RecvItem {
    int s0 = 0;
    int s1 = 0;
    int s2 = 0;
    int d0 = 0;
    int d1 = 0;
    int d2 = 0;
    std::size_t buf_off = 0;
  };

#ifdef USE_MPI
  HostMassOverlapOp op_ = HostMassOverlapOp::kCopyGmf;
  enzo::mpi::SendRecvSlabPair<Real> send_slab_;
  enzo::mpi::SendRecvSlabPair<Real> recv_slab_;
  std::vector<MPI_Request> send_reqs_;
  std::vector<MPI_Request> recv_reqs_;
  std::vector<enzo::mpi::ShmP2PRecvSpan> shm_recvs_;
  std::vector<RecvDest> recv_dests_;
  std::vector<RecvItem> recv_items_;
  std::size_t total_send_elems_ = 0;
  std::size_t total_recv_elems_ = 0;
#endif
};

}  // namespace enzo::grav

#endif  // ENZO_PREPARE_DENSITY_FIELD_HOST_EXCHANGE_H_
