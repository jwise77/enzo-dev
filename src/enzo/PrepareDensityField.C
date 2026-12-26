/***********************************************************************
/
/  PREPARE DENSITY FIELD (CALLED BY EVOLVE LEVEL)
/
/  written by: Greg Bryan
/  date:       June, 1999
/  modifiedN:  Robert Harkness
/  date:       February, 2008
/
/ ======================================================================= 
/ This routine prepares the density field for all the grids on this level,
/ both particle and baryonic densities.  It also calculates the potential
/ field if this is level 0 (since this involves communication). 
/
/   This is part of a collection of routines called by EvolveLevel.
/   These have been optimized for enhanced message passing
/   performance by performing two passes -- one which generates
/   sends and the second which receives them.
/
/  modified: Robert Harkness, December 2007
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif /* USE_MPI */

#include <stdio.h>
#include <algorithm>
#include <cstring>
#include <map>
#include <unordered_map>
#include <vector>
#include "ErrorExceptions.h"
#include "EnzoTiming.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDevicePool.h"
#include "EnzoMpiTags.h"
#include "EnzoOpenMP.h"
#include "EnzoLevelPipeline.h"
#include "PotentialBatchTypes.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiExchange.h"
#include "lb/EnzoCostModel.h"
#include "phys_constants.h"
#include "ActiveParticle.h"

/* function prototypes */

int DepositParticleMassField(HierarchyEntry *Grid, FLOAT Time = -1.0);
int DepositBaryons(HierarchyEntry *Grid, FLOAT When);

int CommunicationBufferPurge(void);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

int ActiveParticleDepositMass(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                              LevelHierarchyEntry *LevelArray[], int level);

int PrepareGravitatingMassField1(HierarchyEntry *Grid);
int PrepareGravitatingMassField2a(HierarchyEntry *Grid, int grid1, SiblingGridList SiblingList[],
                                  TopGridData *MetaData, FLOAT When);

int PrepareGravitatingMassField2b(HierarchyEntry *Grid, int level);

int ComputePotentialFieldLevelZero(TopGridData *MetaData, SiblingGridList SiblingList[],
                                   HierarchyEntry *Grids[], int NumberOfGrids);

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

extern int CopyPotentialFieldAverage;

static int SendRemoteDepositParticleChildren(HierarchyEntry *DepositGrid, HierarchyEntry *Grid,
                                             FLOAT DepositTime) {
  const int target_proc = DepositGrid->GridData->ReturnProcessorNumber();
  const int cur_proc = Grid->GridData->ReturnProcessorNumber();
  if (cur_proc != target_proc && cur_proc == MyProcessorNumber) {
    START_LOAD_TIMER;
    if (Grid->GridData->DepositParticlePositions(DepositGrid->GridData, DepositTime,
                                                 GRAVITATING_MASS_FIELD_PARTICLES) == FAIL) {
      return FAIL;
    }
    END_LOAD_TIMER(DepositGrid->GridData, 0);
  }
  if (Grid->NextGridThisLevel != NULL) {
    if (SendRemoteDepositParticleChildren(DepositGrid, Grid->NextGridThisLevel, DepositTime) ==
        FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridNextLevel != NULL) {
    if (SendRemoteDepositParticleChildren(DepositGrid, Grid->NextGridNextLevel, DepositTime) ==
        FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

static int DepositLocalParticleSubtree(HierarchyEntry *DepositGrid, HierarchyEntry *Grid,
                                       FLOAT DepositTime) {
  if (Grid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
    START_LOAD_TIMER;
    if (Grid->GridData->DepositParticlePositions(DepositGrid->GridData, DepositTime,
                                                 GRAVITATING_MASS_FIELD_PARTICLES) == FAIL) {
      return FAIL;
    }
    END_LOAD_TIMER(DepositGrid->GridData, 0);
  }
  if (Grid->NextGridThisLevel != NULL) {
    if (DepositLocalParticleSubtree(DepositGrid, Grid->NextGridThisLevel, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridNextLevel != NULL) {
    if (DepositLocalParticleSubtree(DepositGrid, Grid->NextGridNextLevel, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

static void MarkChildUnderSubgrid(HierarchyEntry *Grid) {
  Grid->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD, 1.0, FALSE, TRUE);
  for (HierarchyEntry *sub = Grid->NextGridNextLevel; sub != NULL; sub = sub->NextGridThisLevel) {
    Grid->GridData->ZeroSolutionUnderSubgrid(sub->GridData, ZERO_UNDER_SUBGRID_FIELD, 1.0, FALSE,
                                             TRUE);
  }
}

static int SendRemoteDepositBaryonChildren(HierarchyEntry *DepositGrid, HierarchyEntry *Grid,
                                           FLOAT DepositTime) {
  const int target_proc = DepositGrid->GridData->ReturnProcessorNumber();
  const int cur_proc = Grid->GridData->ReturnProcessorNumber();
  if (cur_proc != target_proc && cur_proc == MyProcessorNumber) {
    MarkChildUnderSubgrid(Grid);
    if (Grid->GridData->DepositBaryons(DepositGrid->GridData, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridThisLevel != NULL) {
    if (SendRemoteDepositBaryonChildren(DepositGrid, Grid->NextGridThisLevel, DepositTime) ==
        FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridNextLevel != NULL) {
    if (SendRemoteDepositBaryonChildren(DepositGrid, Grid->NextGridNextLevel, DepositTime) ==
        FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

static int DepositLocalBaryonSubtree(HierarchyEntry *DepositGrid, HierarchyEntry *Grid,
                                     FLOAT DepositTime) {
  if (Grid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
    MarkChildUnderSubgrid(Grid);
    if (Grid->GridData->DepositBaryons(DepositGrid->GridData, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridThisLevel != NULL) {
    if (DepositLocalBaryonSubtree(DepositGrid, Grid->NextGridThisLevel, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridNextLevel != NULL) {
    if (DepositLocalBaryonSubtree(DepositGrid, Grid->NextGridNextLevel, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

namespace {
#ifdef USE_MPI
enum class HostMassOverlapOp : int { kCopyGmf = 0, kAddPmf = 1 };

struct HostMassOverlapBox {
  int s0 = 0, s1 = 0, s2 = 0;
  int d0 = 0, d1 = 0, d2 = 0;
  int so0 = 0, so1 = 0, so2 = 0;
  int odim0 = 1, odim1 = 1;
  std::size_t elems = 0;
};

inline bool compute_host_mass_overlap_box(grid *dst, grid *src, const FLOAT EdgeOffset[MAX_DIMENSION],
                                          HostMassOverlapOp op, HostMassOverlapBox &out) noexcept {
  const FLOAT dst_dx = dst->ReturnGravitatingMassFieldCellSize();
  const FLOAT src_dx = (op == HostMassOverlapOp::kCopyGmf)
                           ? src->ReturnGravitatingMassFieldCellSize()
                           : src->ReturnGravitatingMassFieldParticlesCellSize();
  if (dst_dx <= FLOAT(0.0) || src_dx <= FLOAT(0.0)) {
    return false;
  }
  FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION];
  for (int dim = 0; dim < 3; ++dim) {
    const FLOAT dst_le = dst->ReturnGravitatingMassFieldLeftEdge(dim) + EdgeOffset[dim];
    const FLOAT dst_re = dst_le + dst_dx * dst->ReturnGravitatingMassFieldDimension(dim);
    FLOAT src_le = FLOAT(0.0);
    FLOAT src_re = FLOAT(0.0);
    if (op == HostMassOverlapOp::kCopyGmf) {
      src_le = src->GetGridLeftEdge(dim);
      src_re = src->GetGridRightEdge(dim);
    } else {
      src_le = src->ReturnGravitatingMassFieldParticlesLeftEdge(dim);
      src_re = src_le + src_dx * src->ReturnGravitatingMassFieldParticlesDimension(dim);
    }
    Left[dim] = enzo::max(dst_le, src_le);
    Right[dim] = enzo::min(dst_re, src_re);
    if (op == HostMassOverlapOp::kCopyGmf) {
      if (Left[dim] >= Right[dim]) {
        return false;
      }
    } else {
      if (Left[dim] + FLOAT(0.5) * dst_dx >= Right[dim]) {
        return false;
      }
    }
  }
  int Start[3] = {0, 0, 0};
  int Dim[3] = {1, 1, 1};
  int StartOther[3] = {0, 0, 0};
  int OtherDim[3] = {1, 1, 1};
  for (int dim = 0; dim < 3; ++dim) {
    const FLOAT dst_le = dst->ReturnGravitatingMassFieldLeftEdge(dim) + EdgeOffset[dim];
    const FLOAT src_field_le = (op == HostMassOverlapOp::kCopyGmf)
                                   ? src->ReturnGravitatingMassFieldLeftEdge(dim)
                                   : src->ReturnGravitatingMassFieldParticlesLeftEdge(dim);
    Start[dim] = enzo::nint((Left[dim] - dst_le) / dst_dx);
    const int end_i = enzo::nint((Right[dim] - dst_le) / dst_dx) - 1;
    if (end_i < Start[dim]) {
      return false;
    }
    Dim[dim] = end_i - Start[dim] + 1;
    StartOther[dim] = enzo::nint((Left[dim] - src_field_le) / src_dx);
    OtherDim[dim] = (op == HostMassOverlapOp::kCopyGmf)
                        ? src->ReturnGravitatingMassFieldDimension(dim)
                        : src->ReturnGravitatingMassFieldParticlesDimension(dim);
  }
  out.s0 = Start[0];
  out.s1 = Start[1];
  out.s2 = Start[2];
  out.d0 = Dim[0];
  out.d1 = Dim[1];
  out.d2 = Dim[2];
  out.so0 = StartOther[0];
  out.so1 = StartOther[1];
  out.so2 = StartOther[2];
  out.odim0 = OtherDim[0];
  out.odim1 = OtherDim[1];
  out.elems = static_cast<std::size_t>(Dim[0]) * static_cast<std::size_t>(Dim[1]) *
              static_cast<std::size_t>(Dim[2]);
  return out.elems > 0;
}

class HostMassOverlapExchange {
 public:
  void build_and_start(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                       TopGridData *MetaData, HostMassOverlapOp op, int mpi_tag) {
    op_ = op;
    send_reqs_.clear();
    recv_reqs_.clear();
    recv_dests_.clear();
    recv_items_.clear();
    total_send_elems_ = 0;
    total_recv_elems_ = 0;
    if (Grids == nullptr || SiblingList == nullptr || MetaData == nullptr || NumberOfGrids <= 0) {
      return;
    }

    struct RawSend {
      const Real *src_ptr = nullptr;
      HostMassOverlapBox box;
      std::size_t buf_off = 0;
    };
    struct RawRecv {
      grid *dst = nullptr;
      HostMassOverlapBox box;
      std::size_t buf_off = 0;
    };
    std::map<int, std::vector<RawSend>> send_by_peer;
    std::map<int, std::vector<RawRecv>> recv_by_peer;

    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      grid *dst = Grids[g1]->GridData;
      const int dst_proc = dst->ReturnProcessorNumber();
      const int nsib = SiblingList[g1].NumberOfSiblings;
      if (nsib <= 0) {
        continue;
      }
      const FLOAT cle_lo[3] = {dst->GetCellLeftEdge(0, 0), dst->GetCellLeftEdge(1, 0),
                               dst->GetCellLeftEdge(2, 0)};
      const FLOAT cle_hi[3] = {dst->GetCellLeftEdge(0, dst->GetGridDimension(0) - 1),
                               dst->GetCellLeftEdge(1, dst->GetGridDimension(1) - 1),
                               dst->GetCellLeftEdge(2, dst->GetGridDimension(2) - 1)};
      for (int s2 = 0; s2 < nsib; ++s2) {
        grid *src = SiblingList[g1].GridList[s2];
        const int src_proc = src->ReturnProcessorNumber();
        if (dst_proc == src_proc ||
            (dst_proc != MyProcessorNumber && src_proc != MyProcessorNumber)) {
          continue;
        }
        enzo::geo::enumerate_periodic_images_3d(
            3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
            MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
            /*include_zero_shift=*/true, [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
              HostMassOverlapBox box;
              if (!compute_host_mass_overlap_box(dst, src, EdgeOffset, op, box)) {
                return;
              }
              if (src_proc == MyProcessorNumber) {
                const Real *sp = (op == HostMassOverlapOp::kCopyGmf)
                                     ? src->GetGravitatingMassFieldHost()
                                     : src->GetGravitatingMassFieldParticlesHost();
                send_by_peer[dst_proc].push_back({sp, box, 0});
              } else {
                recv_by_peer[src_proc].push_back({dst, box, 0});
              }
            });
      }
    }

    // Flatten outbound peer spans and post inbound coalesced MPI_Irecv per peer.
    struct PeerSpan {
      int peer = 0;
      std::size_t off = 0;
      std::size_t count = 0;
    };
    std::vector<RawSend> flat_sends;
    std::vector<PeerSpan> send_spans;
    send_spans.reserve(send_by_peer.size());
    for (auto &kv : send_by_peer) {
      const std::size_t peer_off = total_send_elems_;
      for (RawSend &rs : kv.second) {
        rs.buf_off = total_send_elems_;
        total_send_elems_ += rs.box.elems;
        flat_sends.push_back(rs);
      }
      send_spans.push_back({kv.first, peer_off, total_send_elems_ - peer_off});
    }

    std::unordered_map<grid *, std::size_t> dst_idx;
    std::vector<std::vector<RecvItem>> items_by_dst;
    std::vector<PeerSpan> recv_spans;
    recv_spans.reserve(recv_by_peer.size());
    for (auto &kv : recv_by_peer) {
      const std::size_t peer_off = total_recv_elems_;
      for (RawRecv &rr : kv.second) {
        auto it = dst_idx.find(rr.dst);
        std::size_t slot = 0;
        if (it == dst_idx.end()) {
          slot = recv_dests_.size();
          dst_idx.emplace(rr.dst, slot);
          RecvDest rd{};
          rd.dst_ptr = rr.dst->GetGravitatingMassFieldHost();
          rd.tdim0 = rr.dst->ReturnGravitatingMassFieldDimension(0);
          rd.tdim1 = rr.dst->ReturnGravitatingMassFieldDimension(1);
          recv_dests_.push_back(rd);
          items_by_dst.emplace_back();
        } else {
          slot = it->second;
        }
        RecvItem item{};
        item.s0 = rr.box.s0;
        item.s1 = rr.box.s1;
        item.s2 = rr.box.s2;
        item.d0 = rr.box.d0;
        item.d1 = rr.box.d1;
        item.d2 = rr.box.d2;
        item.buf_off = total_recv_elems_;
        items_by_dst[slot].push_back(item);
        total_recv_elems_ += rr.box.elems;
      }
      recv_spans.push_back({kv.first, peer_off, total_recv_elems_ - peer_off});
    }
    recv_items_.reserve(total_recv_elems_ > 0 ? items_by_dst.size() * 2u : 0u);
    for (std::size_t d = 0; d < recv_dests_.size(); ++d) {
      recv_dests_[d].begin = recv_items_.size();
      recv_items_.insert(recv_items_.end(), items_by_dst[d].begin(), items_by_dst[d].end());
      recv_dests_[d].end = recv_items_.size();
    }

    const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
    if (total_recv_elems_ > 0) {
      auto &rbuf = recv_scratch();
      if (rbuf.size() < total_recv_elems_) {
        rbuf.resize(total_recv_elems_);
      }
      recv_reqs_.reserve(recv_spans.size());
      for (const PeerSpan &sp : recv_spans) {
        enzo::mpi::irecv_large(rbuf.data() + sp.off, sp.count, mpi_real, sp.peer, mpi_tag,
                               MPI_COMM_WORLD, recv_reqs_);
      }
    }

    if (total_send_elems_ > 0) {
      auto &sbuf = send_scratch();
      if (sbuf.size() < total_send_elems_) {
        sbuf.resize(total_send_elems_);
      }
      Real *send_base = sbuf.data();
      const int nsend = static_cast<int>(flat_sends.size());
#ifdef _OPENMP
#pragma omp parallel for if (nsend >= 2 && total_send_elems_ >= 4096u) schedule(dynamic, 1)
#endif
      for (int idx = 0; idx < nsend; ++idx) {
        const RawSend &rs = flat_sends[static_cast<std::size_t>(idx)];
        Real *dst = send_base + rs.buf_off;
        if (rs.src_ptr == nullptr) {
          std::memset(dst, 0, rs.box.elems * sizeof(Real));
          continue;
        }
        const std::size_t row_bytes = static_cast<std::size_t>(rs.box.d0) * sizeof(Real);
        std::size_t out_off = 0;
        for (int k = 0; k < rs.box.d2; ++k) {
          const std::size_t sk = static_cast<std::size_t>(k + rs.box.so2) *
                                 static_cast<std::size_t>(rs.box.odim1);
          for (int j = 0; j < rs.box.d1; ++j) {
            const std::size_t sidx =
                (sk + static_cast<std::size_t>(j + rs.box.so1)) *
                    static_cast<std::size_t>(rs.box.odim0) +
                static_cast<std::size_t>(rs.box.so0);
            std::memcpy(dst + out_off, rs.src_ptr + sidx, row_bytes);
            out_off += static_cast<std::size_t>(rs.box.d0);
          }
        }
      }
      send_reqs_.reserve(send_spans.size());
      for (const PeerSpan &sp : send_spans) {
        enzo::mpi::isend_large(send_base + sp.off, sp.count, mpi_real, sp.peer, mpi_tag,
                               MPI_COMM_WORLD, send_reqs_);
      }
    }
  }

  void wait_and_apply() {
    if (!recv_reqs_.empty()) {
      MPI_Waitall(static_cast<int>(recv_reqs_.size()), recv_reqs_.data(), MPI_STATUSES_IGNORE);
      recv_reqs_.clear();
    }
    if (!recv_dests_.empty()) {
      const Real *recv_base = recv_scratch().data();
      const int ndests = static_cast<int>(recv_dests_.size());
      const HostMassOverlapOp op = op_;
#ifdef _OPENMP
#pragma omp parallel for if (ndests >= 2 && total_recv_elems_ >= 4096u) schedule(dynamic, 1)
#endif
      for (int di = 0; di < ndests; ++di) {
        const RecvDest &rd = recv_dests_[static_cast<std::size_t>(di)];
        if (rd.dst_ptr == nullptr) {
          continue;
        }
        for (std::size_t ii = rd.begin; ii < rd.end; ++ii) {
          const RecvItem &it = recv_items_[ii];
          const Real *src = recv_base + it.buf_off;
          const int d0 = it.d0;
          std::size_t in_off = 0;
          if (op == HostMassOverlapOp::kCopyGmf) {
            const std::size_t row_bytes = static_cast<std::size_t>(d0) * sizeof(Real);
            for (int k = 0; k < it.d2; ++k) {
              const std::size_t dk =
                  static_cast<std::size_t>(k + it.s2) * static_cast<std::size_t>(rd.tdim1);
              for (int j = 0; j < it.d1; ++j) {
                const std::size_t didx =
                    (dk + static_cast<std::size_t>(j + it.s1)) * static_cast<std::size_t>(rd.tdim0) +
                    static_cast<std::size_t>(it.s0);
                std::memcpy(rd.dst_ptr + didx, src + in_off, row_bytes);
                in_off += static_cast<std::size_t>(d0);
              }
            }
          } else {
            for (int k = 0; k < it.d2; ++k) {
              const std::size_t dk =
                  static_cast<std::size_t>(k + it.s2) * static_cast<std::size_t>(rd.tdim1);
              for (int j = 0; j < it.d1; ++j) {
                Real *dst_row = rd.dst_ptr +
                                (dk + static_cast<std::size_t>(j + it.s1)) *
                                    static_cast<std::size_t>(rd.tdim0) +
                                static_cast<std::size_t>(it.s0);
                const Real *src_row = src + in_off;
                for (int i = 0; i < d0; ++i) {
                  dst_row[i] += src_row[i];
                }
                in_off += static_cast<std::size_t>(d0);
              }
            }
          }
        }
      }
    }
    if (!send_reqs_.empty()) {
      MPI_Waitall(static_cast<int>(send_reqs_.size()), send_reqs_.data(), MPI_STATUSES_IGNORE);
      send_reqs_.clear();
    }
  }

 private:
  struct RecvDest {
    Real *dst_ptr = nullptr;
    int tdim0 = 1;
    int tdim1 = 1;
    std::size_t begin = 0;
    std::size_t end = 0;
  };
  struct RecvItem {
    int s0 = 0, s1 = 0, s2 = 0;
    int d0 = 0, d1 = 0, d2 = 0;
    std::size_t buf_off = 0;
  };

  static std::vector<Real> &send_scratch() {
    static std::vector<Real> buf;
    return buf;
  }
  static std::vector<Real> &recv_scratch() {
    static std::vector<Real> buf;
    return buf;
  }

  HostMassOverlapOp op_ = HostMassOverlapOp::kCopyGmf;
  std::vector<MPI_Request> send_reqs_;
  std::vector<MPI_Request> recv_reqs_;
  std::vector<RecvDest> recv_dests_;
  std::vector<RecvItem> recv_items_;
  std::size_t total_send_elems_ = 0;
  std::size_t total_recv_elems_ = 0;
};
#endif /* USE_MPI */
}  // namespace

int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When, SiblingGridList **SiblingGridListStorage) {
  /* Return if this does not concern us */
  if (!SelfGravity)
    return SUCCESS;

  LCAPERF_START("PrepareDensityField");

  int grid1, grid2;

  /* Set the time for evaluation of the fields, etc. */

  FLOAT EvaluateTime = LevelArray[level]->GridData->ReturnTime() +
                       When * LevelArray[level]->GridData->ReturnTimeStep();

  /* If level is above MaximumGravityRefinementLevel, then just
     update the gravity at the MaximumGravityRefinementLevel. */

  int reallevel = level;
  level = enzo::min(level, MaximumGravityRefinementLevel);

  /* Create an array (Grids) of all the grids. */

  HierarchyEntry **Grids;
  int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  SiblingGridList *SiblingList = SiblingGridListStorage[level];
  [[maybe_unused]] const bool use_gpu_pdf = enzo::level::LevelPipeline::DeviceOffloadActive();

  /************************************************************************/
  /* Grids: Deposit particles in their GravitatingMassFieldParticles.
     (Do a batch of grids at a time; this is a loop over the batches)
  */

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: Enter DepositParticleMassField (Send)\n");

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  TIME_MSG("Depositing particle mass field");
  LCAPERF_START("DepositParticleMassField");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_DEPPART, level);
    const double t_lb_dep0 = (LoadBalancing == 5) ? ReturnWallTime() : 0.0;
    bool dep_done = false;
#ifndef BITWISE_IDENTICALITY
    if (enzo::level::LevelPipeline::DepositRankParticlesLevel(Grids, 0, NumberOfGrids, level,
                                                              EvaluateTime)) {
      dep_done = true;
    }
#endif
    if (!dep_done) {
      /* First, generate the receive calls. */

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      if (NumberOfProcessors == 1) {
        enzo_omp::ScopedNestedGuard nested_guard(NumberOfGrids, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 6 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          exc_guard.run(
              [&]() -> int { return DepositParticleMassField(Grids[grid1], EvaluateTime); });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      } else {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            DepositParticleMassField(Grids[grid1], EvaluateTime);
          } else {
            if (Grids[grid1]->GridData->InitializeGravitatingMassFieldParticles(RefineBy) == FAIL) {
              ENZO_FAIL("Error in grid->InitializeGravitatingMassFieldParticles.\n");
            }
          }
        }
      }

#ifdef FORCE_MSG_PROGRESS
      CommunicationBarrier();
#endif

      if (traceMPI)
        enzo::print(tracePtr, "PrepareDensityField: Enter DepositParticleMassField (Receive)\n");

      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
      if (NumberOfProcessors == 1) {
        const int dep_max_t = static_cast<int>(enzo_omp::max_threads());
        const int ng_dep = NumberOfGrids;
        if (dep_max_t > 1 && ng_dep > 0 && !use_gpu_pdf) {
          std::vector<int> dep_heavy;
          std::vector<int> dep_light;
          dep_heavy.reserve(ng_dep);
          dep_light.reserve(ng_dep);
          auto count_subtree_particles = [](HierarchyEntry *root) -> int {
            int total = root->GridData->ReturnNumberOfParticles();
            std::vector<HierarchyEntry *> stack;
            if (root->NextGridNextLevel != NULL)
              stack.push_back(root->NextGridNextLevel);
            while (!stack.empty()) {
              HierarchyEntry *cur = stack.back();
              stack.pop_back();
              total += cur->GridData->ReturnNumberOfParticles();
              if (cur->NextGridThisLevel != NULL)
                stack.push_back(cur->NextGridThisLevel);
              if (cur->NextGridNextLevel != NULL)
                stack.push_back(cur->NextGridNextLevel);
            }
            return total;
          };
          std::vector<int> pcounts(ng_dep, 0);
          int tot_p = 0;
          for (int gi = 0; gi < ng_dep; gi++) {
            pcounts[gi] = count_subtree_particles(Grids[gi]);
            tot_p += pcounts[gi];
          }
          for (int gi = 0; gi < ng_dep; gi++) {
            if (ng_dep == 1 || (pcounts[gi] >= 4096 && pcounts[gi] * 3 >= tot_p)) {
              dep_heavy.push_back(gi);
            } else {
              dep_light.push_back(gi);
            }
          }
          if (!dep_heavy.empty()) {
            enzo_omp::ScopedNestedGuard dep_hguard(1, dep_max_t);
            for (int g1 : dep_heavy)
              DepositParticleMassField(Grids[g1], EvaluateTime);
          }
          if (!dep_light.empty()) {
            const int nld = static_cast<int>(dep_light.size());
            const int ld_outer = (nld < dep_max_t) ? nld : dep_max_t;
            enzo_omp::ScopedNestedGuard dep_lguard(ld_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (ld_outer > 1) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nld; idx++) {
              exc_guard.run([&]() -> int {
                return DepositParticleMassField(Grids[dep_light[idx]], EvaluateTime);
              });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          }
        } else {
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
            DepositParticleMassField(Grids[grid1], EvaluateTime);
        }
      } else {
        /* Step A (master thread): send cross-rank descendant particle deposits over MPI. */
        std::vector<int> local_dep_grids;
        local_dep_grids.reserve(NumberOfGrids);
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            local_dep_grids.push_back(grid1);
          }
          if (Grids[grid1]->NextGridNextLevel != NULL) {
            FLOAT TimeMidStep = EvaluateTime;
            if (TimeMidStep < 0) {
              TimeMidStep = Grids[grid1]->GridData->ReturnTime() +
                            0.5 * Grids[grid1]->GridData->ReturnTimeStep();
            }
            if (SendRemoteDepositParticleChildren(Grids[grid1], Grids[grid1]->NextGridNextLevel,
                                                  TimeMidStep) == FAIL) {
              ENZO_FAIL("Error in SendRemoteDepositParticleChildren.\n");
            }
          }
        }
        /* Step B (OpenMP parallel with heavy/light nested partitioning across local target grids):
           deposit self and all local descendants into each target grid while MPI messages are in flight. */
        const int nloc = static_cast<int>(local_dep_grids.size());
        const int dep_max_t = static_cast<int>(enzo_omp::max_threads());
        if (dep_max_t > 1 && nloc > 0 && !use_gpu_pdf) {
          auto count_local_subtree_particles = [](HierarchyEntry *root) -> int {
            int total = root->GridData->ReturnNumberOfParticles();
            std::vector<HierarchyEntry *> stack;
            if (root->NextGridNextLevel != NULL)
              stack.push_back(root->NextGridNextLevel);
            while (!stack.empty()) {
              HierarchyEntry *cur = stack.back();
              stack.pop_back();
              if (cur->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                total += cur->GridData->ReturnNumberOfParticles();
              }
              if (cur->NextGridThisLevel != NULL)
                stack.push_back(cur->NextGridThisLevel);
              if (cur->NextGridNextLevel != NULL)
                stack.push_back(cur->NextGridNextLevel);
            }
            return total;
          };
          std::vector<int> dep_heavy;
          std::vector<int> dep_light;
          dep_heavy.reserve(nloc);
          dep_light.reserve(nloc);
          std::vector<int> pcounts(nloc, 0);
          int tot_p = 0;
          for (int idx = 0; idx < nloc; idx++) {
            pcounts[idx] = count_local_subtree_particles(Grids[local_dep_grids[idx]]);
            tot_p += pcounts[idx];
          }
          for (int idx = 0; idx < nloc; idx++) {
            if (nloc == 1 || (pcounts[idx] >= 4096 && pcounts[idx] * 3 >= tot_p)) {
              dep_heavy.push_back(local_dep_grids[idx]);
            } else {
              dep_light.push_back(local_dep_grids[idx]);
            }
          }
          auto run_local_dep = [&](int g1) -> int {
            HierarchyEntry *target = Grids[g1];
            FLOAT TimeMidStep = EvaluateTime;
            if (TimeMidStep < 0) {
              TimeMidStep =
                  target->GridData->ReturnTime() + 0.5 * target->GridData->ReturnTimeStep();
            }
            START_LOAD_TIMER;
            int rc = target->GridData->DepositParticlePositions(target->GridData, TimeMidStep,
                                                                GRAVITATING_MASS_FIELD_PARTICLES);
            END_LOAD_TIMER(target->GridData, 0);
            if (rc == FAIL) {
              return FAIL;
            }
            if (target->NextGridNextLevel != NULL) {
              if (DepositLocalParticleSubtree(target, target->NextGridNextLevel, TimeMidStep) ==
                  FAIL) {
                return FAIL;
              }
            }
            return SUCCESS;
          };
          if (!dep_heavy.empty()) {
            enzo_omp::ScopedNestedGuard dep_hguard(1, dep_max_t);
            for (int g1 : dep_heavy) {
              if (run_local_dep(g1) == FAIL) {
                ENZO_FAIL("Error in local DepositParticleMassField.\n");
              }
            }
          }
          if (!dep_light.empty()) {
            const int nld = static_cast<int>(dep_light.size());
            const int ld_outer = (nld < dep_max_t) ? nld : dep_max_t;
            enzo_omp::ScopedNestedGuard dep_lguard(ld_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (ld_outer > 1) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nld; idx++) {
              exc_guard.run([&]() -> int { return run_local_dep(dep_light[idx]); });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              ENZO_FAIL("Error in local DepositParticleMassField.\n");
            }
          }
        } else {
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
          for (int idx = 0; idx < nloc; idx++) {
            exc_guard.run([&]() -> int {
              HierarchyEntry *target = Grids[local_dep_grids[idx]];
              FLOAT TimeMidStep = EvaluateTime;
              if (TimeMidStep < 0) {
                TimeMidStep =
                    target->GridData->ReturnTime() + 0.5 * target->GridData->ReturnTimeStep();
              }
              START_LOAD_TIMER;
              int rc = target->GridData->DepositParticlePositions(target->GridData, TimeMidStep,
                                                                  GRAVITATING_MASS_FIELD_PARTICLES);
              END_LOAD_TIMER(target->GridData, 0);
              if (rc == FAIL) {
                return FAIL;
              }
              if (target->NextGridNextLevel != NULL) {
                if (DepositLocalParticleSubtree(target, target->NextGridNextLevel, TimeMidStep) ==
                    FAIL) {
                  return FAIL;
                }
              }
              return SUCCESS;
            });
          }
          if (exc_guard.check_or_rethrow() == FAIL) {
            ENZO_FAIL("Error in local DepositParticleMassField.\n");
          }
        }
      }

      /* Finally, receive the data and process it. */

      CommunicationReceiveHandler();
    }
    if (LoadBalancing == 5) {
      enzo::lb::RecordSubcycleDepPartSec(level, std::max(0.0, ReturnWallTime() - t_lb_dep0));
    }
  }
  LCAPERF_STOP("DepositParticleMassField");

#ifdef FORCE_BUFFER_PURGE
  CommunicationBufferPurge();
#endif

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  /******************************************************************/
  /* Grids: compute the GravitatingMassField (baryons & particles). */
  /*   This is now split into two section. */

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: P({}): PGMF1 (send)\n", MyProcessorNumber);

  TIME_MSG("PrepareGravitatingMassField1");
  LCAPERF_START("PrepareGravitatingMassField1");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_PGMF1, level);
    if (!(use_gpu_pdf &&
          enzo::level::LevelPipeline::PrepareGMF1LevelDevice(Grids, 0, NumberOfGrids))) {
      /* ----- section 1 ---- */
      /* First, generate the receive calls. */

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      if (NumberOfProcessors == 1) {
        enzo_omp::ScopedNestedGuard nested_guard(NumberOfGrids, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 6 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          exc_guard.run([&]() -> int { return PrepareGravitatingMassField1(Grids[grid1]); });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      } else {
        enzo::device_pool::ScopedBatchZero batch_zero_gmf;
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          grid *g1 = Grids[grid1]->GridData;
          if (g1->ReturnProcessorNumber() != MyProcessorNumber) {
            if (g1->InitializeGravitatingMassField(RefineBy) == FAIL) {
              ENZO_FAIL("Error in grid->InitializeGravitatingMassField.\n");
            }
            continue;
          }
          const int pp = (Grids[grid1]->ParentGrid != NULL)
                             ? Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber()
                             : MyProcessorNumber;
          if (pp != MyProcessorNumber) {
            PrepareGravitatingMassField1(Grids[grid1]);
          } else {
            if (g1->InitializeGravitatingMassField(RefineBy) == FAIL) {
              ENZO_FAIL("Error in grid->InitializeGravitatingMassField.\n");
            }
            g1->ClearGravitatingMassField();
          }
        }
        batch_zero_gmf.flush();
      }

      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
      {
        std::vector<int> local_pgmf1;
        local_pgmf1.reserve(NumberOfGrids);
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          const int gp = Grids[grid1]->GridData->ReturnProcessorNumber();
          const int pp = (Grids[grid1]->ParentGrid != NULL)
                             ? Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber()
                             : gp;
          if (gp == MyProcessorNumber && pp == MyProcessorNumber) {
            local_pgmf1.push_back(grid1);
          } else if (gp == MyProcessorNumber || pp == MyProcessorNumber) {
            PrepareGravitatingMassField1(Grids[grid1]);
          }
        }
        const int nloc = static_cast<int>(local_pgmf1.size());
        const int pg1_max_t = static_cast<int>(enzo_omp::max_threads());
        const int pg1_outer = (nloc == 1) ? 1 : ((nloc < pg1_max_t) ? nloc : pg1_max_t);
        const int pg1_inner = (nloc == 1 && pg1_max_t > 1) ? pg1_max_t : 1;
        enzo_omp::ScopedNestedGuard pg1_guard(pg1_outer, pg1_inner);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (pg1_outer > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (int idx = 0; idx < nloc; idx++) {
          exc_guard.run(
              [&]() -> int { return PrepareGravitatingMassField1(Grids[local_pgmf1[idx]]); });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      }

      /* Finally, receive the data and process it. */

      CommunicationReceiveHandler();
    }
  }
  LCAPERF_STOP("PrepareGravitatingMassField1");

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: P({}): PGMF2 (receive)\n", MyProcessorNumber);

  TIME_MSG("PrepareGravitatingMassField2");
  LCAPERF_START("PrepareGravitatingMassField2a");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_PGMF2A, level);
    bool pgmf2a_done = false;
#ifndef BITWISE_IDENTICALITY
    if (use_gpu_pdf && enzo::level::LevelPipeline::PrepareGMF2aLevelDevice(
                           Grids, 0, NumberOfGrids, SiblingList, MetaData, level, When)) {
      pgmf2a_done = true;
    }
#endif
    if (!pgmf2a_done) {
      /* ----- section 2 ---- */
      /* First, generate the receive calls. */
#if defined(USE_MPI) && !defined(BITWISE_IDENTICALITY)
      const bool use_host_pmf_coalesced =
          (!use_gpu_pdf && NumberOfProcessors > 1 && MetaData->TopGridRank == 3 &&
           ShearingBoundaryDirection == -1);
      HostMassOverlapExchange pmf_exch;
      if (use_host_pmf_coalesced) {
        pmf_exch.build_and_start(Grids, NumberOfGrids, SiblingList, MetaData,
                                 HostMassOverlapOp::kAddPmf,
                                 enzo::mpi::Tag::kPrepareGmf2aSibling);
      }
#else
      const bool use_host_pmf_coalesced = false;
#endif

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        if (NumberOfProcessors == 1 ||
            Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          if (use_host_pmf_coalesced) {
            if (!SelfGravityGasOff && DepositBaryons(Grids[grid1], When) == FAIL) {
              ENZO_FAIL("Error in DepositBaryons.\n");
            }
          } else {
            PrepareGravitatingMassField2a(Grids[grid1], grid1, SiblingList, MetaData, When);
          }
        }
      }

      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
#ifdef BITWISE_IDENTICALITY
      if (NumberOfProcessors > 1) {
        enzo::mpi::ExchangeContext::global().chain_receives_in_post_order(0, false);
      }
      if (NumberOfProcessors == 1) {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (PrepareGravitatingMassField2a(Grids[grid1], grid1, SiblingList, MetaData, When) ==
              FAIL) {
            return FAIL;
          }
        }
      } else {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          HierarchyEntry *he = Grids[grid1];
          grid *cur_grid = he->GridData;
          const int p1 = cur_grid->ReturnProcessorNumber();
          if (!SelfGravityGasOff && he->NextGridNextLevel != NULL) {
            const FLOAT TimeMidStep = cur_grid->ReturnTime() + When * cur_grid->ReturnTimeStep();
            if (SendRemoteDepositBaryonChildren(he, he->NextGridNextLevel, TimeMidStep) == FAIL) {
              ENZO_FAIL("Error in SendRemoteDepositBaryonChildren.\n");
            }
          }
          if (!use_host_pmf_coalesced) {
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              const int p2 = sib->ReturnProcessorNumber();
              if (p1 != p2 && (p1 == MyProcessorNumber || p2 == MyProcessorNumber)) {
                cur_grid->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                          MetaData->RightFaceBoundaryCondition,
                                          &grid::AddOverlappingParticleMassField);
              }
            }
          }
          if (p1 == MyProcessorNumber) {
            if (!SelfGravityGasOff) {
              const FLOAT TimeMidStep = cur_grid->ReturnTime() + When * cur_grid->ReturnTimeStep();
              cur_grid->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
              for (HierarchyEntry *sub = he->NextGridNextLevel; sub != NULL;
                   sub = sub->NextGridThisLevel) {
                cur_grid->ZeroSolutionUnderSubgrid(sub->GridData, ZERO_UNDER_SUBGRID_FIELD);
              }
              if (cur_grid->DepositBaryons(cur_grid, TimeMidStep) == FAIL) {
                return FAIL;
              }
              if (he->NextGridNextLevel != NULL) {
                if (DepositLocalBaryonSubtree(he, he->NextGridNextLevel, TimeMidStep) == FAIL) {
                  return FAIL;
                }
              }
            }
            for (int s2 = 0; s2 < SiblingList[grid1].NumberOfSiblings; s2++) {
              grid *sib = SiblingList[grid1].GridList[s2];
              if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                cur_grid->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                          MetaData->RightFaceBoundaryCondition,
                                          &grid::AddOverlappingParticleMassField);
              }
            }
          }
        }
        {
          enzo_omp::ScopedNestedGuard bitwise_recv_guard(1, 1);
          CommunicationReceiveHandler();
        }
        if (ComovingCoordinates) {
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
              if (Grids[grid1]->GridData->ComovingGravitySourceTerm() == FAIL) {
                return FAIL;
              }
            }
          }
        }
      }
#else
      if (NumberOfProcessors == 1) {
        enzo_omp::ScopedNestedGuard nested_guard(NumberOfGrids, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          exc_guard.run([&]() -> int {
            return PrepareGravitatingMassField2a(Grids[grid1], grid1, SiblingList, MetaData, When);
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      } else {
        /* Step A (master thread): send all cross-rank child baryon deposits and
         cross-rank sibling particle-mass overlaps over MPI immediately. */
        std::vector<int> local_pgmf2a;
        local_pgmf2a.reserve(NumberOfGrids);
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          grid *cur_grid = Grids[grid1]->GridData;
          const int p1 = cur_grid->ReturnProcessorNumber();
          if (p1 == MyProcessorNumber) {
            local_pgmf2a.push_back(grid1);
          }
          if (!SelfGravityGasOff && Grids[grid1]->NextGridNextLevel != NULL) {
            const FLOAT TimeMidStep = cur_grid->ReturnTime() + When * cur_grid->ReturnTimeStep();
            if (SendRemoteDepositBaryonChildren(Grids[grid1], Grids[grid1]->NextGridNextLevel,
                                                TimeMidStep) == FAIL) {
              ENZO_FAIL("Error in SendRemoteDepositBaryonChildren.\n");
            }
          }
          if (!use_host_pmf_coalesced) {
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              const int p2 = sib->ReturnProcessorNumber();
              if (p1 != p2 && (p1 == MyProcessorNumber || p2 == MyProcessorNumber)) {
                cur_grid->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                          MetaData->RightFaceBoundaryCondition,
                                          &grid::AddOverlappingParticleMassField);
              }
            }
          }
        }
        /* Step B (OpenMP parallel with heavy/light nested partitioning across local target grids):
         deposit local baryons, add local sibling particle-mass overlaps, and apply ComovingGravitySourceTerm. */
        const int nloc = static_cast<int>(local_pgmf2a.size());
        const int pg2a_max_t = static_cast<int>(enzo_omp::max_threads());
        auto run_local_pgmf2a = [&](int g1) -> int {
          HierarchyEntry *he = Grids[g1];
          grid *cur_grid = he->GridData;
          START_LOAD_TIMER;
          int rc = SUCCESS;
          if (!SelfGravityGasOff) {
            const FLOAT TimeMidStep = cur_grid->ReturnTime() + When * cur_grid->ReturnTimeStep();
            cur_grid->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
            for (HierarchyEntry *sub = he->NextGridNextLevel; sub != NULL;
                 sub = sub->NextGridThisLevel) {
              cur_grid->ZeroSolutionUnderSubgrid(sub->GridData, ZERO_UNDER_SUBGRID_FIELD);
            }
            if (cur_grid->DepositBaryons(cur_grid, TimeMidStep) == FAIL) {
              rc = FAIL;
            }
            if (he->NextGridNextLevel != NULL) {
              if (DepositLocalBaryonSubtree(he, he->NextGridNextLevel, TimeMidStep) == FAIL) {
                rc = FAIL;
              }
            }
          }
          for (int s2 = 0; s2 < SiblingList[g1].NumberOfSiblings; s2++) {
            grid *sib = SiblingList[g1].GridList[s2];
            if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
              cur_grid->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                        MetaData->RightFaceBoundaryCondition,
                                        &grid::AddOverlappingParticleMassField);
            }
          }
          if (ComovingCoordinates) {
            if (cur_grid->ComovingGravitySourceTerm() == FAIL) {
              rc = FAIL;
            }
          }
          END_LOAD_TIMER(cur_grid, 0);
          return rc;
        };
        if (pg2a_max_t > 1 && nloc > 0 && !use_gpu_pdf) {
          std::vector<int> heavy_2a;
          std::vector<int> light_2a;
          heavy_2a.reserve(nloc);
          light_2a.reserve(nloc);
          double tot_w = 0.0;
          for (int idx = 0; idx < nloc; idx++) {
            tot_w += static_cast<double>(Grids[local_pgmf2a[idx]]->GridData->GetActiveSize());
          }
          for (int idx = 0; idx < nloc; idx++) {
            const int g1 = local_pgmf2a[idx];
            const double w = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
            if (nloc == 1 || (w >= 32768.0 && w * 3.0 >= tot_w)) {
              heavy_2a.push_back(g1);
            } else {
              light_2a.push_back(g1);
            }
          }
          if (!heavy_2a.empty()) {
            enzo_omp::ScopedNestedGuard h2a_guard(1, pg2a_max_t);
            for (int g1 : heavy_2a) {
              if (run_local_pgmf2a(g1) == FAIL) {
                ENZO_FAIL("Error in local PrepareGravitatingMassField2a.\n");
              }
            }
          }
          if (!light_2a.empty()) {
            const int nl = static_cast<int>(light_2a.size());
            const int l_outer = (nl < pg2a_max_t) ? nl : pg2a_max_t;
            enzo_omp::ScopedNestedGuard l2a_guard(l_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (l_outer > 1) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nl; idx++) {
              exc_guard.run([&]() -> int { return run_local_pgmf2a(light_2a[idx]); });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              ENZO_FAIL("Error in local PrepareGravitatingMassField2a.\n");
            }
          }
        } else {
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
          for (int idx = 0; idx < nloc; idx++) {
            exc_guard.run([&]() -> int { return run_local_pgmf2a(local_pgmf2a[idx]); });
          }
          if (exc_guard.check_or_rethrow() == FAIL) {
            ENZO_FAIL("Error in local PrepareGravitatingMassField2a.\n");
          }
        }
      }

#if defined(USE_MPI) && !defined(BITWISE_IDENTICALITY)
      if (use_host_pmf_coalesced) {
        pmf_exch.wait_and_apply();
      }
#endif
      CommunicationReceiveHandler();
#endif /* BITWISE_IDENTICALITY */
    }
  }
  LCAPERF_STOP("PrepareGravitatingMassField2a");

#ifdef FORCE_BUFFER_PURGE
  CommunicationBufferPurge();
#endif

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  /************************************************************************/
  LCAPERF_START("PrepareGravitatingMassField2b");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_PGMF2B, level);
    if (!(use_gpu_pdf &&
          enzo::level::LevelPipeline::PrepareGMF2bLevelDevice(Grids, 0, NumberOfGrids, level))) {
      /* ----- section 2 ---- */
      /* First, generate the receive calls. */

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        if (level > 0 && NumberOfProcessors > 1) {
          const int gp = Grids[grid1]->GridData->ReturnProcessorNumber();
          const int pp = Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber();
          if (gp != MyProcessorNumber || pp == MyProcessorNumber) {
            continue;
          }
        }
        PrepareGravitatingMassField2b(Grids[grid1], level);
      }

      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
      if (level > 0) {
        std::vector<int> local_pgmf2b;
        local_pgmf2b.reserve(NumberOfGrids);
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          const int gp = Grids[grid1]->GridData->ReturnProcessorNumber();
          const int pp = Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber();
          if (gp == MyProcessorNumber && pp == MyProcessorNumber) {
            local_pgmf2b.push_back(grid1);
          } else if (gp == MyProcessorNumber || pp == MyProcessorNumber) {
            PrepareGravitatingMassField2b(Grids[grid1], level);
          }
        }
        const int nloc = static_cast<int>(local_pgmf2b.size());
        const int pg2b_max_t = static_cast<int>(enzo_omp::max_threads());
        const int pg2b_outer = (nloc == 1) ? 1 : ((nloc < pg2b_max_t) ? nloc : pg2b_max_t);
        const int pg2b_inner = (nloc == 1 && pg2b_max_t > 1) ? pg2b_max_t : 1;
        enzo_omp::ScopedNestedGuard pg2b_guard(pg2b_outer, pg2b_inner);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (pg2b_outer > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (int idx = 0; idx < nloc; idx++) {
          exc_guard.run([&]() -> int {
            return PrepareGravitatingMassField2b(Grids[local_pgmf2b[idx]], level);
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      }

      CommunicationReceiveHandler();
    }
  }
  LCAPERF_STOP("PrepareGravitatingMassField2b");

  /************************************************************************/
  /* Copy overlapping mass fields to ensure consistency and B.C.'s. */

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: P({}): COMF1 (send)\n", MyProcessorNumber);

  TIME_MSG("CopyOverlappingMassField");
  LCAPERF_START("CopyOverlappingMassField");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_COMF, level);
    bool comf_done = false;
    if (use_gpu_pdf && enzo::level::LevelPipeline::CopyOverlappingMassFieldLevelDevice(
                           Grids, 0, NumberOfGrids, SiblingList, MetaData, level)) {
      comf_done = true;
    }
    if (!comf_done) {
#ifdef USE_MPI
      const bool use_host_comf_coalesced =
          (!use_gpu_pdf && NumberOfProcessors > 1 && MetaData->TopGridRank == 3 &&
           ShearingBoundaryDirection == -1);
      HostMassOverlapExchange comf_exch;
      if (use_host_comf_coalesced) {
        comf_exch.build_and_start(Grids, NumberOfGrids, SiblingList, MetaData,
                                  HostMassOverlapOp::kCopyGmf,
                                  enzo::mpi::Tag::kCopyOverlappingMass);
      }
#else
      const bool use_host_comf_coalesced = false;
#endif
      if (!use_host_comf_coalesced) {
        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        CommunicationReceiveIndex = 0;
        CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;

        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (NumberOfProcessors > 1 &&
              Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
            continue;
          }
          for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
            grid *sib = SiblingList[grid1].GridList[grid2];
            if (NumberOfProcessors > 1 && sib->ReturnProcessorNumber() == MyProcessorNumber) {
              continue;
            }
            Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                    MetaData->RightFaceBoundaryCondition,
                                                    &grid::CopyOverlappingMassField);
          }
        }

        CommunicationDirection = COMMUNICATION_SEND;
        if (NumberOfProcessors > 1) {
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            const int p1 = Grids[grid1]->GridData->ReturnProcessorNumber();
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              const int p2 = sib->ReturnProcessorNumber();
              if (p1 != p2 && (p1 == MyProcessorNumber || p2 == MyProcessorNumber)) {
                Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                        MetaData->RightFaceBoundaryCondition,
                                                        &grid::CopyOverlappingMassField);
              }
            }
          }
        }
      } else {
        CommunicationDirection = COMMUNICATION_SEND;
      }
      {
        std::vector<int> local_comf_grids;
        local_comf_grids.reserve(static_cast<std::size_t>(
            NumberOfProcessors > 1 ? (NumberOfGrids / NumberOfProcessors + 16) : NumberOfGrids));
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
              SiblingList[grid1].NumberOfSiblings > 0) {
            local_comf_grids.push_back(grid1);
          }
        }
        const int nloc_comf = static_cast<int>(local_comf_grids.size());
        if (nloc_comf > 0) {
          enzo_omp::ScopedNestedGuard nested_guard(nloc_comf, 1);
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc_comf > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
          for (int idx = 0; idx < nloc_comf; idx++) {
            const int g1 = local_comf_grids[static_cast<std::size_t>(idx)];
            exc_guard.run([&]() -> int {
              for (int s2 = 0; s2 < SiblingList[g1].NumberOfSiblings; s2++) {
                grid *sib = SiblingList[g1].GridList[s2];
                if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                  if (Grids[g1]->GridData->CheckForOverlap(
                          sib, MetaData->LeftFaceBoundaryCondition,
                          MetaData->RightFaceBoundaryCondition,
                          &grid::CopyOverlappingMassField) == FAIL) {
                    return FAIL;
                  }
                }
              }
              return SUCCESS;
            });
          }
          if (exc_guard.check_or_rethrow() == FAIL) {
            return FAIL;
          }
        }
      }

#ifdef USE_MPI
      if (use_host_comf_coalesced) {
        comf_exch.wait_and_apply();
      } else {
        CommunicationReceiveHandler();
      }
#else
      CommunicationReceiveHandler();
#endif
    }
  }
  LCAPERF_STOP("CopyOverlappingMassField");

#ifdef FORCE_BUFFER_PURGE
  CommunicationBufferPurge();
#endif

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  /************************************************************************/
  /* Here Active particles have the opportunity to deposit mass into the
     temporary mass buffers.
   */

  ActiveParticleDepositMass(Grids, MetaData, NumberOfGrids, LevelArray, level);

  /************************************************************************/
  /* Compute the potential for the top grid. */

  if (level == 0) {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_L0POT, level);
    TIME_MSG("ComputePotentialFieldLevelZero");
    LCAPERF_START("ComputePotentialFieldLevelZero");
    TIMER_START("ComputePotentialFieldLevelZero");
    if (traceMPI)
      enzo::print(tracePtr, "PrepareDensityField: P({}): CPFLZero (send-receive)\n",
                  MyProcessorNumber);
    ComputePotentialFieldLevelZero(MetaData, SiblingList, Grids, NumberOfGrids);
    TIMER_STOP("ComputePotentialFieldLevelZero");
    LCAPERF_STOP("ComputePotentialFieldLevelZero");
  }

  /************************************************************************/
  /* Compute a first iteration of the potential and share BV's. */

  int iterate;
  if (level > 0) {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_POT, level);
    LCAPERF_START("SolveForPotential");
    TIMER_START("SolveForPotential");
    /* Order local grids by descending active size and choose outer/inner threads. */
    std::vector<int> local_pot_grids;
    local_pot_grids.reserve(NumberOfGrids);
    double pot_total_work = 0.0;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        local_pot_grids.push_back(grid1);
        double w = static_cast<double>(Grids[grid1]->GridData->GetActiveSize());
        pot_total_work += w;
      }
    }
    const int nloc_pot = static_cast<int>(local_pot_grids.size());
    if (nloc_pot > 1) {
      std::sort(local_pot_grids.begin(), local_pot_grids.end(), [&](int a, int b) {
        return Grids[a]->GridData->GetActiveSize() > Grids[b]->GridData->GetActiveSize();
      });
    }
    /* Use outer-grid parallelism when >= 2 local patches exist (zero barriers per V-cycle
       and full CACHE_AWARE smoothing), except when 1 dominant patch holds >50% of work
       or only 1 local patch exists, in which case all threads collaborate in the low-barrier
       persistent-team MultigridSolver. */
    const int pot_max_t = static_cast<int>(enzo_omp::max_threads());
    std::vector<int> heavy_pot_grids;
    std::vector<int> light_pot_grids;
    heavy_pot_grids.reserve(nloc_pot);
    light_pot_grids.reserve(nloc_pot);
    const double pot_heavy_thresh = (pot_max_t > 1) ? (pot_total_work * 0.25) : 1.0e30;
    for (int idx = 0; idx < nloc_pot; idx++) {
      int g1 = local_pot_grids[idx];
      double w = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
      if (pot_max_t > 1 && (nloc_pot == 1 || (w >= 65536.0 && w > pot_heavy_thresh) ||
                            (w >= 32768.0 && w > pot_total_work * 0.50))) {
        heavy_pot_grids.push_back(g1);
      } else {
        light_pot_grids.push_back(g1);
      }
    }
    CopyPotentialFieldAverage = 1;
    const bool use_pot_batch =
        (use_gpu_pdf && nloc_pot >= 1 && MetaData->TopGridRank == 3) ||
        (pot_max_t > 1 && nloc_pot >= 2 && nloc_pot <= 32 && nloc_pot < pot_max_t &&
         pot_total_work >= 32768.0 && MetaData->TopGridRank == 3);
    std::vector<grid *> batch_pot_ptrs;
    if (use_pot_batch) {
      batch_pot_ptrs.reserve(nloc_pot);
      for (int idx = 0; idx < nloc_pot; idx++)
        batch_pot_ptrs.push_back(Grids[local_pot_grids[idx]]->GridData);
    }
#ifndef BITWISE_IDENTICALITY
#ifdef FORCE_MSG_PROGRESS
    const bool pot_mpi_barriers_safe = (NumberOfProcessors == 1);
#else
    const bool pot_mpi_barriers_safe = true;
#endif
    const bool use_gpu_pot_plan = pot_mpi_barriers_safe && use_gpu_pdf &&
                                  MetaData->TopGridRank == 3 && PotentialIterations >= 1;
    const bool use_host_pot_plan = pot_mpi_barriers_safe && !use_gpu_pdf &&
                                   NumberOfProcessors > 1 && MetaData->TopGridRank == 3 &&
                                   PotentialIterations >= 1;
    enzo::grav::LevelPotentialExchangePlan pot_plan;
    if (use_gpu_pot_plan || use_host_pot_plan) {
      for (int idx = 0; idx < nloc_pot; ++idx) {
        grid *pg = Grids[local_pot_grids[idx]]->GridData;
        const int gd0 = pg->ReturnGravitatingMassFieldDimension(0);
        const int gd1 = pg->ReturnGravitatingMassFieldDimension(1);
        const int gd2 = pg->ReturnGravitatingMassFieldDimension(2);
        const int psz = gd0 * gd1 * gd2;
        if (psz > 0 && pg->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) {
          pg->EnsurePotentialSlab(psz, false);
          if (use_gpu_pot_plan) {
            pg->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
          }
        }
      }
      const double t_plan0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
      enzo::grav::BuildLevelPotentialExchangePlan(Grids, NumberOfGrids, SiblingList, MetaData,
                                                  pot_plan, use_gpu_pot_plan);
      if (enzo_omp::profile_enabled() && use_host_pot_plan) {
        auto &ps = enzo::grav::GlobalPotHostProfStats();
        ps.t_plan_s += (enzo_omp::profile_wtime() - t_plan0);
        ps.plan_calls += 1;
      }
    }
    const bool use_fused_pot_iters = use_gpu_pot_plan && pot_plan.global_xrank_overlaps == 0 &&
                                     enzo::grav::QueryPersistentMultigridTeams() > 0;
    if (use_fused_pot_iters) {
      /* Zero cross-rank potential cuts on this level and persistent all-SM GPU
         multigrid is available: execute all PotentialIterations (fused RhsScale +
         V-cycles + outer-shell CopyPotentialField) inside a single GPU launch. */
      if (nloc_pot > 0) {
        if (grid::SolveForPotentialIterativeBatch(
                batch_pot_ptrs.data(), nloc_pot, level, EvaluateTime, PotentialIterations,
                pot_plan.local_dests.data(), static_cast<int>(pot_plan.local_dests.size()),
                pot_plan.local_overlaps.data(), static_cast<int>(pot_plan.local_overlaps.size()),
                pot_plan.max_local_shell) == FAIL) {
          ENZO_FAIL("Error in grid::SolveForPotentialIterativeBatch.\n");
        }
        if (CopyGravPotential) {
          for (int idx = 0; idx < nloc_pot; idx++)
            batch_pot_ptrs[idx]->CopyPotentialToBaryonField();
        }
      }
    } else if (use_gpu_pot_plan) {
      /* Coalesced multi-rank GPU potential iterations: keep kPotential resident on
         device across all PotentialIterations, packing all outbound cross-rank
         boundary faces in 1 batched GPU gather + 1 pinned D2H + 1 MPI super-buffer
         per peer rank, overlapped with rank-local shell copies. */
      const std::size_t send_bytes = pot_plan.total_send_elems * sizeof(Real);
      const std::size_t recv_bytes = pot_plan.total_recv_elems * sizeof(Real);
      Real *h_send = (send_bytes > 0)
                         ? static_cast<Real *>(enzo::device_pool::alloc_host_slab(send_bytes))
                         : nullptr;
      Real *h_recv = (recv_bytes > 0)
                         ? static_cast<Real *>(enzo::device_pool::alloc_host_slab(recv_bytes))
                         : nullptr;
      Real *d_send = nullptr;
      Real *d_recv = nullptr;
      if (enzo::target::unified_memory_compiled()) {
        d_send = h_send;
        d_recv = h_recv;
      } else {
        if (send_bytes > 0) {
          d_send = static_cast<Real *>(enzo::device_pool::alloc_device_slab(send_bytes));
        }
        if (recv_bytes > 0) {
          d_recv = static_cast<Real *>(enzo::device_pool::alloc_device_slab(recv_bytes));
        }
      }
      for (iterate = 0; iterate < PotentialIterations; iterate++) {
        const bool do_avg = (iterate > 0);
        CopyPotentialFieldAverage = do_avg ? 2 : 1;
        if (nloc_pot > 0) {
          if (grid::SolveForPotentialBatch(batch_pot_ptrs.data(), nloc_pot, level, EvaluateTime) ==
              FAIL) {
            ENZO_FAIL("Error in grid::SolveForPotentialBatch.\n");
          }
          if (CopyGravPotential) {
            for (int idx = 0; idx < nloc_pot; idx++)
              batch_pot_ptrs[idx]->CopyPotentialToBaryonField();
          }
        }
        if (enzo::grav::ExchangeAndApplyPotentialFacesDevice(pot_plan, do_avg, level, h_send,
                                                             d_send, h_recv, d_recv) == FAIL) {
          ENZO_FAIL("Error in ExchangeAndApplyPotentialFacesDevice.\n");
        }
      }
      if (!enzo::target::unified_memory_compiled()) {
        if (d_send != nullptr) {
          enzo::device_pool::free_device_slab(d_send, send_bytes);
        }
        if (d_recv != nullptr) {
          enzo::device_pool::free_device_slab(d_recv, recv_bytes);
        }
      }
      if (h_send != nullptr) {
        enzo::device_pool::free_host_slab(h_send, send_bytes);
      }
      if (h_recv != nullptr) {
        enzo::device_pool::free_host_slab(h_recv, recv_bytes);
      }
    } else if (use_host_pot_plan) {
      /* Coalesced multi-rank CPU potential iterations via MPI_Ineighbor_alltoallv:
         pack all outbound cross-rank boundary faces in parallel per peer, overlap
         rank-local shell copies while MPI is in flight, then parallel-apply inbound faces. */
      std::vector<std::uint8_t> has_sib_overlap(static_cast<std::size_t>(NumberOfGrids), 0U);
      for (int idx = 0; idx < nloc_pot; ++idx) {
        const int g1 = local_pot_grids[static_cast<std::size_t>(idx)];
        if (SiblingList[g1].NumberOfSiblings > 0) {
          has_sib_overlap[static_cast<std::size_t>(g1)] = 1U;
        }
      }
      std::vector<int> heavy_pot_iter;
      std::vector<int> light_pot_iter;
      heavy_pot_iter.reserve(heavy_pot_grids.size());
      light_pot_iter.reserve(light_pot_grids.size());
      for (int g1 : heavy_pot_grids) {
        if (has_sib_overlap[static_cast<std::size_t>(g1)] != 0U) {
          heavy_pot_iter.push_back(g1);
        }
      }
      for (int g1 : light_pot_grids) {
        if (has_sib_overlap[static_cast<std::size_t>(g1)] != 0U) {
          light_pot_iter.push_back(g1);
        }
      }
      bool all_batch_have_overlap = true;
      for (int idx = 0; idx < nloc_pot; ++idx) {
        if (has_sib_overlap[static_cast<std::size_t>(local_pot_grids[idx])] == 0U) {
          all_batch_have_overlap = false;
          break;
        }
      }

      static std::vector<Real> pot_send_buf;
      static std::vector<Real> pot_recv_buf;
      static std::vector<Real> pot_rhs_cache;

      // Precompute scaled RHS (`GravitatingMassField * Constant`) ONCE across all
      // `PotentialIterations` (saves 90% of RHS scaling & expansion-factor calls).
      std::vector<int> g1_to_loc(static_cast<std::size_t>(NumberOfGrids), -1);
      std::vector<std::size_t> pot_rhs_off(static_cast<std::size_t>(nloc_pot), 0);
      std::vector<Real *> pot_rhs_ptrs(static_cast<std::size_t>(nloc_pot), nullptr);
      std::vector<Real> pot_rhs_tol(static_cast<std::size_t>(nloc_pot), Real(0.0));
      std::size_t total_rhs_elems = 0;
      for (int idx = 0; idx < nloc_pot; ++idx) {
        const int g1 = local_pot_grids[static_cast<std::size_t>(idx)];
        g1_to_loc[static_cast<std::size_t>(g1)] = idx;
        grid *pg = Grids[g1]->GridData;
        const int psz = pg->ReturnGravitatingMassFieldDimension(0) *
                        pg->ReturnGravitatingMassFieldDimension(1) *
                        pg->ReturnGravitatingMassFieldDimension(2);
        pot_rhs_off[static_cast<std::size_t>(idx)] = total_rhs_elems;
        if (psz > 0 && pg->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) {
          total_rhs_elems += static_cast<std::size_t>(psz);
        }
      }
      if (pot_rhs_cache.size() < total_rhs_elems) {
        pot_rhs_cache.resize(total_rhs_elems);
      }
      {
        const double t_rhs0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
        for (int idx = 0; idx < nloc_pot; ++idx) {
          grid *pg = Grids[local_pot_grids[static_cast<std::size_t>(idx)]]->GridData;
          const int psz = pg->ReturnGravitatingMassFieldDimension(0) *
                          pg->ReturnGravitatingMassFieldDimension(1) *
                          pg->ReturnGravitatingMassFieldDimension(2);
          if (psz > 0 && pg->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) {
            pot_rhs_ptrs[static_cast<std::size_t>(idx)] =
                pot_rhs_cache.data() + pot_rhs_off[static_cast<std::size_t>(idx)];
          }
        }
        if (nloc_pot == 1 && pot_rhs_ptrs[0] != nullptr) {
          enzo_omp::ScopedNestedGuard rhs_guard(1, pot_max_t);
          Grids[local_pot_grids[0]]->GridData->PreparePotentialRHS(EvaluateTime, pot_rhs_ptrs[0],
                                                                   pot_rhs_tol[0]);
        } else if (nloc_pot > 1) {
          const int rhs_outer = (nloc_pot < pot_max_t) ? nloc_pot : pot_max_t;
          enzo_omp::ScopedNestedGuard rhs_guard(rhs_outer, 1);
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (rhs_outer > 1) schedule(dynamic, 1)
#endif
          for (int idx = 0; idx < nloc_pot; ++idx) {
            if (pot_rhs_ptrs[static_cast<std::size_t>(idx)] != nullptr) {
              exc_guard.run([&]() -> int {
                return Grids[local_pot_grids[static_cast<std::size_t>(idx)]]
                    ->GridData->PreparePotentialRHS(EvaluateTime,
                                                    pot_rhs_ptrs[static_cast<std::size_t>(idx)],
                                                    pot_rhs_tol[static_cast<std::size_t>(idx)]);
              });
            }
          }
          if (exc_guard.check_or_rethrow() == FAIL) {
            return FAIL;
          }
        }
        if (enzo_omp::profile_enabled()) {
          enzo::grav::GlobalPotHostProfStats().t_mg_s += (enzo_omp::profile_wtime() - t_rhs0);
        }
      }

      enzo::grav::HostPotentialExchangeSession pot_session;
      pot_session.init(pot_plan, level, pot_send_buf, pot_recv_buf);

      for (iterate = 0; iterate < PotentialIterations; ++iterate) {
        const bool do_avg = (iterate > 0);
        CopyPotentialFieldAverage = do_avg ? 2 : 1;
        const bool first_iter = (iterate == 0);

        // Pre-post persistent MPI_Irecv BEFORE multigrid so early neighbor sends land directly
        // in expected receive buffers without UCX unexpected-message queue overhead.
        pot_session.start_receives();

        const double t_mg0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
        if (use_pot_batch && (first_iter || all_batch_have_overlap)) {
          grid::SolveForPotentialBatchWithRHS(batch_pot_ptrs.data(), pot_rhs_ptrs.data(),
                                              pot_rhs_tol.data(), nloc_pot, level);
        } else {
          const std::vector<int> &h_list = first_iter ? heavy_pot_grids : heavy_pot_iter;
          const std::vector<int> &l_list = first_iter ? light_pot_grids : light_pot_iter;
          if (!h_list.empty()) {
            enzo_omp::ScopedNestedGuard heavy_pot_guard(1, pot_max_t);
            for (int g1 : h_list) {
              const int loc = g1_to_loc[static_cast<std::size_t>(g1)];
              if (loc >= 0 && pot_rhs_ptrs[static_cast<std::size_t>(loc)] != nullptr) {
                Grids[g1]->GridData->SolveForPotentialWithRHS(
                    level, pot_rhs_ptrs[static_cast<std::size_t>(loc)],
                    pot_rhs_tol[static_cast<std::size_t>(loc)]);
              } else {
                Grids[g1]->GridData->SolveForPotential(level, EvaluateTime);
              }
            }
          }
          const int nlight_cur = static_cast<int>(l_list.size());
          const int light_cur_outer = (nlight_cur < pot_max_t) ? nlight_cur : pot_max_t;
          if (nlight_cur > 0) {
            enzo_omp::ScopedNestedGuard light_pot_guard(light_cur_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (light_cur_outer > 1) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nlight_cur; ++idx) {
              exc_guard.run([&]() -> int {
                const int g1 = l_list[static_cast<std::size_t>(idx)];
                const int loc = g1_to_loc[static_cast<std::size_t>(g1)];
                if (loc >= 0 && pot_rhs_ptrs[static_cast<std::size_t>(loc)] != nullptr) {
                  return Grids[g1]->GridData->SolveForPotentialWithRHS(
                      level, pot_rhs_ptrs[static_cast<std::size_t>(loc)],
                      pot_rhs_tol[static_cast<std::size_t>(loc)]);
                }
                return Grids[g1]->GridData->SolveForPotential(level, EvaluateTime);
              });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          }
        }
        if (enzo_omp::profile_enabled()) {
          enzo::grav::GlobalPotHostProfStats().t_mg_s += (enzo_omp::profile_wtime() - t_mg0);
        }
        if (pot_session.exchange_and_apply(do_avg) == FAIL) {
          ENZO_FAIL("Error in HostPotentialExchangeSession::exchange_and_apply.\n");
        }
      }
      if (CopyGravPotential) {
        for (int idx = 0; idx < nloc_pot; ++idx) {
          Grids[local_pot_grids[idx]]->GridData->CopyPotentialToBaryonField();
        }
      }
    } else
#endif
    {
      /* Pre-classify sibling and cross-rank overlaps once before PotentialIterations
         so isolated grids skip redundant iterate > 0 solves and empty levels skip
         POST_RECEIVE / SEND / CommunicationReceiveHandler scans entirely. */
      struct PotOverlapPair {
        int g1;
        grid *sib;
      };
      std::vector<PotOverlapPair> xrank_recv_pairs;
      std::vector<PotOverlapPair> xrank_send_pairs;
      std::vector<int> local_copy_grids;
      std::vector<std::uint8_t> has_sib_overlap(static_cast<std::size_t>(NumberOfGrids), 0U);
      local_copy_grids.reserve(static_cast<std::size_t>(nloc_pot));

      bool any_xrank_pot = false;
      if (NumberOfProcessors > 1) {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          const int p1 = Grids[grid1]->GridData->ReturnProcessorNumber();
          const bool g1_local = (p1 == MyProcessorNumber);
          const int nsib = SiblingList[grid1].NumberOfSiblings;
          bool g1_has_loc_sib = false;
          for (grid2 = 0; grid2 < nsib; grid2++) {
            grid *sib = SiblingList[grid1].GridList[grid2];
            const int p2 = sib->ReturnProcessorNumber();
            if (p1 != p2) {
              if (g1_local || p2 == MyProcessorNumber) {
                any_xrank_pot = true;
                if (g1_local) {
                  xrank_recv_pairs.push_back(PotOverlapPair{grid1, sib});
                }
                xrank_send_pairs.push_back(PotOverlapPair{grid1, sib});
              }
              has_sib_overlap[static_cast<std::size_t>(grid1)] = 1U;
            } else if (g1_local) {
              g1_has_loc_sib = true;
              has_sib_overlap[static_cast<std::size_t>(grid1)] = 1U;
            }
          }
          if (g1_local && (g1_has_loc_sib || nsib > 0)) {
            local_copy_grids.push_back(grid1);
          }
        }
      } else {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (SiblingList[grid1].NumberOfSiblings > 0) {
            has_sib_overlap[static_cast<std::size_t>(grid1)] = 1U;
          }
          local_copy_grids.push_back(grid1);
        }
      }

      /* Build active subsets for iterate > 0 (grids whose BCs can actually change). */
      std::vector<int> heavy_pot_iter;
      std::vector<int> light_pot_iter;
      heavy_pot_iter.reserve(heavy_pot_grids.size());
      light_pot_iter.reserve(light_pot_grids.size());
      for (int g1 : heavy_pot_grids) {
        if (has_sib_overlap[static_cast<std::size_t>(g1)] != 0U) {
          heavy_pot_iter.push_back(g1);
        }
      }
      for (int g1 : light_pot_grids) {
        if (has_sib_overlap[static_cast<std::size_t>(g1)] != 0U) {
          light_pot_iter.push_back(g1);
        }
      }
      bool all_batch_have_overlap = true;
      for (int idx = 0; idx < nloc_pot; idx++) {
        if (has_sib_overlap[static_cast<std::size_t>(local_pot_grids[idx])] == 0U) {
          all_batch_have_overlap = false;
          break;
        }
      }

      for (iterate = 0; iterate < PotentialIterations; iterate++) {
        if (iterate > 0)
          CopyPotentialFieldAverage = 2;

        const bool first_iter = (iterate == 0);
        if (use_pot_batch && (first_iter || all_batch_have_overlap)) {
          grid::SolveForPotentialBatch(batch_pot_ptrs.data(), nloc_pot, level, EvaluateTime);
        } else {
          const std::vector<int> &h_list = first_iter ? heavy_pot_grids : heavy_pot_iter;
          const std::vector<int> &l_list = first_iter ? light_pot_grids : light_pot_iter;
          if (!h_list.empty()) {
            enzo_omp::ScopedNestedGuard heavy_pot_guard(1, pot_max_t);
            for (int g1 : h_list) {
              Grids[g1]->GridData->SolveForPotential(level, EvaluateTime);
            }
          }
          const int nlight_cur = static_cast<int>(l_list.size());
          const int light_cur_outer = (nlight_cur < pot_max_t) ? nlight_cur : pot_max_t;
          if (nlight_cur > 0) {
            enzo_omp::ScopedNestedGuard light_pot_guard(light_cur_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (light_cur_outer > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nlight_cur; idx++) {
              exc_guard.run([&]() -> int {
                int g1 = l_list[idx];
                return Grids[g1]->GridData->SolveForPotential(level, EvaluateTime);
              });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          }
        }

        if (traceMPI)
          enzo::print(tracePtr, "ITPOT post-recv\n");

#ifdef FORCE_MSG_PROGRESS
        CommunicationBarrier();
#endif

        TIME_MSG("CopyPotentialField");
        if (NumberOfProcessors > 1) {
          if (any_xrank_pot) {
            CommunicationDirection = COMMUNICATION_POST_RECEIVE;
            CommunicationReceiveIndex = 0;
            CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
            for (const PotOverlapPair &pr : xrank_recv_pairs) {
              Grids[pr.g1]->GridData->CheckForOverlap(pr.sib, MetaData->LeftFaceBoundaryCondition,
                                                      MetaData->RightFaceBoundaryCondition,
                                                      &grid::CopyPotentialField);
            }
#ifdef BITWISE_IDENTICALITY
            enzo::mpi::ExchangeContext::global().chain_receives_in_post_order(0, false);
#endif
#ifdef FORCE_MSG_PROGRESS
            CommunicationBarrier();
#endif
            if (traceMPI)
              enzo::print(tracePtr, "ITPOT send\n");
            CommunicationDirection = COMMUNICATION_SEND;
            for (const PotOverlapPair &pr : xrank_send_pairs) {
              Grids[pr.g1]->GridData->CheckForOverlap(pr.sib, MetaData->LeftFaceBoundaryCondition,
                                                      MetaData->RightFaceBoundaryCondition,
                                                      &grid::CopyPotentialField);
            }
          }
        } else {
          CommunicationDirection = COMMUNICATION_POST_RECEIVE;
          CommunicationReceiveIndex = 0;
          CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                      MetaData->RightFaceBoundaryCondition,
                                                      &grid::CopyPotentialField);
            }
            Grids[grid1]->GridData->CheckForOverlap(
                Grids[grid1]->GridData, MetaData->LeftFaceBoundaryCondition,
                MetaData->RightFaceBoundaryCondition, &grid::CopyPotentialField);
          }
          CommunicationDirection = COMMUNICATION_SEND;
        }
#ifndef BITWISE_IDENTICALITY
        if (use_gpu_pdf) {
          grid::BeginCopyPotentialBatch();
        }
#endif
        const int nloc_copy = static_cast<int>(local_copy_grids.size());
        if (nloc_copy > 0) {
#if defined(_OPENMP) && !defined(BITWISE_IDENTICALITY)
          const int copy_nt = enzo::max(1, enzo::min(pot_max_t, nloc_copy));
#endif
          enzo_omp::ParallelExceptionGuard exc_guard;
#if defined(_OPENMP) && !defined(BITWISE_IDENTICALITY)
#pragma omp parallel for if (copy_nt > 1 && !use_gpu_pdf) num_threads(copy_nt) schedule(static)
#endif
          for (int ci = 0; ci < nloc_copy; ci++) {
            const int g1_loc = local_copy_grids[static_cast<std::size_t>(ci)];
            exc_guard.run([&]() -> int {
              for (int s2 = 0; s2 < SiblingList[g1_loc].NumberOfSiblings; s2++) {
                grid *sib = SiblingList[g1_loc].GridList[s2];
                if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                  if (Grids[g1_loc]->GridData->CheckForOverlap(sib,
                                                               MetaData->LeftFaceBoundaryCondition,
                                                               MetaData->RightFaceBoundaryCondition,
                                                               &grid::CopyPotentialField) == FAIL) {
                    return FAIL;
                  }
                }
              }
              return Grids[g1_loc]->GridData->CheckForOverlap(
                  Grids[g1_loc]->GridData, MetaData->LeftFaceBoundaryCondition,
                  MetaData->RightFaceBoundaryCondition, &grid::CopyPotentialField);
            });
          }  // ENDFOR ci
          if (exc_guard.check_or_rethrow() == FAIL) {
            return FAIL;
          }
        }
#ifndef BITWISE_IDENTICALITY
        if (use_gpu_pdf) {
          grid::FlushCopyPotentialBatch();
        }
        if (any_xrank_pot) {
          CommunicationReceiveHandler();
        }
#else
        if (any_xrank_pot) {
          enzo_omp::ScopedNestedGuard bitwise_pot_guard(1, 1);
          CommunicationReceiveHandler();
        }
#endif
      }  // ENDFOR iterations

      if (CopyGravPotential) {
        for (int idx = 0; idx < nloc_pot; idx++) {
          Grids[local_pot_grids[idx]]->GridData->CopyPotentialToBaryonField();
        }
      }
    }  // ENDIF use_fused_pot_iters
    CopyPotentialFieldAverage = 0;
    TIMER_STOP("SolveForPotential");
    LCAPERF_STOP("SolveForPotential");
  }  // ENDIF level > 0

  /* if level > MaximumGravityRefinementLevel, then do final potential
     solve (and acceleration interpolation) here rather than in the main
     EvolveLevel since it involves communications. */

  if (reallevel > MaximumGravityRefinementLevel) {
    /* compute potential and acceleration on coarser level [LOCAL]
       (but only if there is at least a subgrid -- it should be only
       if there is a subgrrid on reallevel, but this is ok). */

    {
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (!use_gpu_pdf) schedule(guided)
#endif
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        if (Grids[grid1]->NextGridNextLevel != NULL) {
          exc_guard.run([&]() -> int {
            if (Grids[grid1]->GridData->SolveForPotential(MaximumGravityRefinementLevel) == FAIL) {
              return FAIL;
            }
            if (CopyGravPotential) {
              return Grids[grid1]->GridData->CopyPotentialToBaryonField();
            }
            return Grids[grid1]->GridData->ComputeAccelerationField(
                (HydroMethod == Zeus_Hydro) ? DIFFERENCE_TYPE_STAGGERED : DIFFERENCE_TYPE_NORMAL,
                MaximumGravityRefinementLevel);
          });
        }
      }
      if (exc_guard.check_or_rethrow() == FAIL) {
        return FAIL;
      }
    }

    /* Interpolate potential for reallevel grids from coarser grids. */

    if (!CopyGravPotential) {
      int Dummy;
      LevelHierarchyEntry *Temp;
      HierarchyEntry *Temp3;

#ifdef FORCE_MSG_PROGRESS
      CommunicationBarrier();
#endif

      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      for (Temp = LevelArray[reallevel]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp3 = Temp->GridHierarchyEntry;
        for (Dummy = reallevel; Dummy > MaximumGravityRefinementLevel; Dummy--)
          Temp3 = Temp3->ParentGrid;
        Temp->GridData->InterpolateAccelerations(Temp3->GridData);
      }

      CommunicationDirection = COMMUNICATION_SEND;
      for (Temp = LevelArray[reallevel]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp3 = Temp->GridHierarchyEntry;
        for (Dummy = reallevel; Dummy > MaximumGravityRefinementLevel; Dummy--)
          Temp3 = Temp3->ParentGrid;
        Temp->GridData->InterpolateAccelerations(Temp3->GridData);
      }

      CommunicationReceiveHandler();

    }  // end:  if (!CopyGravPotential)

  }  // end: if (reallevel > MaximumGravityRefinementLevel)

  // --------------------------------------------------
  // MEMORY LEAK FIX
  //
  // valgrind error: "1,388,304 (67,352 direct, 1,320,952 indirect)
  // bytes in 130 blocks are definitely lost in loss record 22 of 46"
  //
  // Adding missing delete [] () for Grids[] allocated in
  // GenerateGridArray()
  // --------------------------------------------------

  delete[] Grids;

  // --------------------------------------------------

  LCAPERF_STOP("PrepareDensityField");
  return SUCCESS;
}
