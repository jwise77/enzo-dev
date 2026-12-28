/***********************************************************************
/
/  LEVEL-WIDE GPU/HYBRID PREPARE DENSITY FIELD PIPELINE STAGES
/
/  PURPOSE:
/    Extracted from Grid_DepositBaryons.C. Implements batched level
/    stages PrepareGMF1LevelDevice, PrepareGMF2aLevelDevice,
/    PrepareGMF2bLevelDevice, and CopyOverlappingMassFieldLevelDevice.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoGravXrank.h"
#include "EnzoLevelPipeline.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "LevelAdjacencyCache.h"
#include "TopGridData.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"

/* function prototypes */
extern int RK2SecondStepBaryonDeposit;

namespace {

using enzo::batch::append_tile_offset;
using enzo::batch::for_each_tile_offsets_batch;

struct Pgm1Desc {
  Real *d_dst;
  const Real *d_src;
  int gdim0, gdim1, gdim2, gplane, total;
  int pdim0, pdim1;
  int ex0, ex1, ex2;
  int ex0_hi, ex1_hi, ex2_hi;
  int po0, po1, po2;
  int r0, r1, r2;
  Real comov_off;
  int copy_parent;
};

struct SubCoverBox {
  int lo0, hi0;
  int lo1, hi1;
  int lo2, hi2;
  int max_hi2_prefix;
};

// Shared source/destination active-box and refinement mapping metadata embedded in both
// `BaryDepDesc` (direct/descendant deposit) and `SelfDriftDepDesc` (velocity-drifted self deposit).
struct BaryDepBaseGeom {
  const Real *d_rho;
  Real *d_gmf;
  int sdim0, sdim1;
  int ss0, ss1, ss2;
  int nx, ny, nz, aplane, nact;
  int gdim0, gdim1;
  int go0, go1, go2;
  int rdim0, rdim1, rdim2;
  Real start1, start2, start3;
  Real fact1, fact2, fact3;
  Real weight;
  int box_start, box_end;
};

struct BaryDepDesc {
  BaryDepBaseGeom g;
  const Real *d_rho_old;
  int is_self_simple;
  int use_old;
};

struct SelfDriftDepDesc {
  BaryDepBaseGeom g;
  const Real *d_vx;
  const Real *d_vy;
  const Real *d_vz;
  Real *d_temp;
  int rplane, rsize;
  Real coef1, coef2, coef3;
  Real edge1, edge2, edge3;
  int is_zeus;
};

struct GravOverlapBoxDesc {
  Real *d_dst;
  const Real *d_src;
  int td0, td1;
  int od0, od1;
  int s0, s1, s2;
  int so0, so1, so2;
  int d0, d1, d2, plane, total;
};

struct ComovSubDesc {
  Real *d_gmf;
  int size;
};

struct PotProlongDesc {
  Real *d_dst;
  const Real *d_src;
  int ddim0, ddim1, dplane, size;
  int sdim0, sdim1, sdim2, sstride;
  int start0, start1, start2;
  Real fact0, fact1, fact2;
};

#ifdef USE_MPI
// Cross-rank parent GMF / Potential sub-box transfer records shared by PrepareGMF1 & PrepareGMF2b.
struct RemoteParentBoxSend {
  grid *parent = nullptr;
  int pstart[3] = {0, 0, 0};
  int ptdim[3] = {1, 1, 1};
  std::size_t elems = 0;
};

struct RemoteParentBoxRecv {
  grid *child = nullptr;
  int pstart[3] = {0, 0, 0};
  int ptdim[3] = {1, 1, 1};
  int po[3] = {0, 0, 0};
  int ref[3] = {1, 1, 1};
  int ex[3] = {0, 0, 0};
  std::size_t buf_off = 0;
  std::size_t elems = 0;
};
#endif  // USE_MPI

// Cross-rank sibling overlap sub-box transfer record shared by PrepareGMF2a & CopyOverlappingMass.
struct RemoteOverlapSubBox {
  grid *src = nullptr;
  grid *dst = nullptr;
  int s0 = 0, s1 = 0, s2 = 0;
  int so0 = 0, so1 = 0, so2 = 0;
  int d0 = 0, d1 = 0, d2 = 0;
  std::size_t elems = 0;
};

// Non-empty 1-element sentinel vector used when staging an empty `h_boxes` vector so device
// kernels always receive a valid non-null `const SubCoverBox *` pointer.
const std::vector<SubCoverBox> &non_empty_cover_boxes(const std::vector<SubCoverBox> &h_boxes) {
  static const std::vector<SubCoverBox> kDummyBoxes(1, SubCoverBox{0, -1, 0, -1, 0, -1, -1});
  return h_boxes.empty() ? kDummyBoxes : h_boxes;
}

ENZO_BEGIN_DECLARE_TARGET
inline bool is_cell_covered_by_subbox(int ci, int cj, int ck, int box_start, int box_end,
                                      const SubCoverBox *d_bx) noexcept {
  const int n = box_end - box_start;
  if (n <= 0) {
    return false;
  }
  if (n <= 8) {
    for (int b = box_start; b < box_end; ++b) {
      const SubCoverBox sb = d_bx[b];
      if (ci >= sb.lo0 && ci <= sb.hi0 && cj >= sb.lo1 && cj <= sb.hi1 && ck >= sb.lo2 &&
          ck <= sb.hi2) {
        return true;
      }
    }
    return false;
  }
  // Boxes in [box_start, box_end) are sorted ascending by lo2 with prefix-max hi2.
  // Binary-search the last box with lo2 <= ck and scan backwards while max_hi2_prefix >= ck.
  int lo = box_start;
  int hi = box_end;
  while (lo < hi) {
    const int mid = lo + ((hi - lo) >> 1);
    if (d_bx[mid].lo2 <= ck) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  for (int b = lo - 1; b >= box_start; --b) {
    const SubCoverBox sb = d_bx[b];
    if (sb.max_hi2_prefix < ck) {
      break;
    }
    if (ck <= sb.hi2 && cj >= sb.lo1 && cj <= sb.hi1 && ci >= sb.lo0 && ci <= sb.hi0) {
      return true;
    }
  }
  return false;
}
ENZO_END_DECLARE_TARGET

// Populates the shared active-region and target-GMF geometry fields for baryon deposit
// descriptors. Host-only helper reading src/target grid metadata and pre-resolved device
// pointers (d_rho, d_gmf); sets cell-volume weight 1/(r0*r1*r2) and shifts source indices by
// start_shift (-0.5 for CIC drift deposits, 0.0 for NGP direct/descendant deposits).
inline BaryDepBaseGeom make_bary_dep_base_geom(grid *src, grid *target, const Real *d_rho,
                                               Real *d_gmf, const int GridOffset[3],
                                               const Real GridStart[3], const int RegionDim[3],
                                               const int Refinement[MAX_DIMENSION],
                                               const int *go_override, const int *gdim_override,
                                               int box_start, int box_end,
                                               Real start_shift) noexcept {
  const int ss0 = src->GetGridStartIndex(0);
  const int ss1 = src->GetGridStartIndex(1);
  const int ss2 = src->GetGridStartIndex(2);
  const int nx = src->GetGridEndIndex(0) - ss0 + 1;
  const int ny = src->GetGridEndIndex(1) - ss1 + 1;
  const int nz = src->GetGridEndIndex(2) - ss2 + 1;
  const int aplane = nx * ny;
  const Real fact1 = Real(1.0) / static_cast<Real>(Refinement[0]);
  const Real fact2 = Real(1.0) / static_cast<Real>(Refinement[1]);
  const Real fact3 = Real(1.0) / static_cast<Real>(Refinement[2]);

  BaryDepBaseGeom bg{};
  bg.d_rho = d_rho;
  bg.d_gmf = d_gmf;
  bg.sdim0 = src->GetGridDimension(0);
  bg.sdim1 = src->GetGridDimension(1);
  bg.ss0 = ss0;
  bg.ss1 = ss1;
  bg.ss2 = ss2;
  bg.nx = nx;
  bg.ny = ny;
  bg.nz = nz;
  bg.aplane = aplane;
  bg.nact = aplane * nz;
  // Map target GMF offsets, region extents, and shifted refinement coordinate origins.
  bg.gdim0 = (gdim_override != nullptr) ? gdim_override[0]
                                        : target->ReturnGravitatingMassFieldDimension(0);
  bg.gdim1 = (gdim_override != nullptr) ? gdim_override[1]
                                        : target->ReturnGravitatingMassFieldDimension(1);
  bg.go0 = (go_override != nullptr) ? go_override[0] : GridOffset[0];
  bg.go1 = (go_override != nullptr) ? go_override[1] : GridOffset[1];
  bg.go2 = (go_override != nullptr) ? go_override[2] : GridOffset[2];
  bg.rdim0 = RegionDim[0];
  bg.rdim1 = RegionDim[1];
  bg.rdim2 = RegionDim[2];
  bg.fact1 = fact1;
  bg.fact2 = fact2;
  bg.fact3 = fact3;
  bg.weight = fact1 * fact2 * fact3;
  bg.start1 =
      -static_cast<Real>(ss0) + start_shift + GridStart[0] * static_cast<Real>(Refinement[0]);
  bg.start2 =
      -static_cast<Real>(ss1) + start_shift + GridStart[1] * static_cast<Real>(Refinement[1]);
  bg.start3 =
      -static_cast<Real>(ss2) + start_shift + GridStart[2] * static_cast<Real>(Refinement[2]);
  bg.box_start = box_start;
  bg.box_end = box_end;
  return bg;
}

// Builds a POD descriptor copying or accumulating a 3D overlap box of extent Dim[3] from
// source offset StartOther[3] (strides od0, od1) to destination offset Start[3] (td0, td1)
// using pre-resolved device pointers d_src and d_dst.
inline GravOverlapBoxDesc make_grav_overlap_box_desc(Real *d_dst, const Real *d_src, int td0,
                                                     int td1, int od0, int od1, const int Start[3],
                                                     const int StartOther[3],
                                                     const int Dim[3]) noexcept {
  GravOverlapBoxDesc od{};
  od.d_dst = d_dst;
  od.d_src = d_src;
  od.td0 = td0;
  od.td1 = td1;
  od.od0 = od0;
  od.od1 = od1;
  od.s0 = Start[0];
  od.s1 = Start[1];
  od.s2 = Start[2];
  od.so0 = StartOther[0];
  od.so1 = StartOther[1];
  od.so2 = StartOther[2];
  od.d0 = Dim[0];
  od.d1 = Dim[1];
  od.d2 = Dim[2];
  od.plane = Dim[0] * Dim[1];
  od.total = od.plane * Dim[2];
  return od;
}

// Computes coarse parent GMF/Potential sub-box start and padded dimensions covering `child`'s GMF.
void compute_parent_gmf_box_geom(grid *child, grid *parent, int Refinement[MAX_DIMENSION],
                                 int ParentOffset[3], int pstart[3], int ptdim[3],
                                 int *subgrid_extra_out = nullptr) {
  parent->ComputeRefinementFactors(child, Refinement);
  const FLOAT child_cs = child->ReturnGravitatingMassFieldCellSize();
  for (int dim = 0; dim < 3; ++dim) {
    const FLOAT dim_dx = child->GetCellWidthSafe(dim);
    const FLOAT gm_dx = (dim_dx > FLOAT(0)) ? dim_dx : child_cs;
    if (subgrid_extra_out != nullptr) {
      subgrid_extra_out[dim] = enzo::nint(
          (child->GetGridLeftEdge(dim) - child->ReturnGravitatingMassFieldLeftEdge(dim)) / gm_dx);
    }
    ParentOffset[dim] = enzo::nint((child->ReturnGravitatingMassFieldLeftEdge(dim) -
                                    parent->ReturnGravitatingMassFieldLeftEdge(dim)) /
                                   gm_dx);
    pstart[dim] = ParentOffset[dim] / Refinement[dim] - 1;
    ptdim[dim] = (ParentOffset[dim] + child->ReturnGravitatingMassFieldDimension(dim) - 1) /
                     Refinement[dim] -
                 pstart[dim] + 3;
    const int p_gmf_dim = parent->ReturnGravitatingMassFieldDimension(dim);
    if (pstart[dim] < 0 || pstart[dim] + ptdim[dim] > p_gmf_dim) {
      ENZO_VFAIL("ParentStartIndex[{}] = {} ParentTempDim = {}({}).\n", dim, pstart[dim],
                 ptdim[dim], p_gmf_dim)
    }
  }
}

#ifdef USE_MPI
inline enzo::grav_xrank::SubBoxPackDesc make_subbox_pack_desc(const Real *d_src, int odim0,
                                                              int odim1, int so0, int so1, int so2,
                                                              int d0, int d1, int d2,
                                                              std::size_t buf_off) noexcept {
  enzo::grav_xrank::SubBoxPackDesc pd{};
  pd.d_src = d_src;
  pd.odim0 = odim0;
  pd.odim1 = odim1;
  pd.so0 = so0;
  pd.so1 = so1;
  pd.so2 = so2;
  pd.d0 = d0;
  pd.d1 = d1;
  pd.d2 = d2;
  pd.plane = d0 * d1;
  pd.total = pd.plane * d2;
  pd.buf_off = buf_off;
  return pd;
}

inline enzo::grav_xrank::SubBoxAddDesc make_subbox_add_desc(Real *d_dst, int td0, int td1, int s0,
                                                            int s1, int s2, int d0, int d1, int d2,
                                                            std::size_t buf_off) noexcept {
  enzo::grav_xrank::SubBoxAddDesc ad{};
  ad.d_dst = d_dst;
  ad.td0 = td0;
  ad.td1 = td1;
  ad.s0 = s0;
  ad.s1 = s1;
  ad.s2 = s2;
  ad.d0 = d0;
  ad.d1 = d1;
  ad.d2 = d2;
  ad.plane = d0 * d1;
  ad.total = ad.plane * d2;
  ad.buf_off = buf_off;
  return ad;
}

// Stages sub-box pack descriptors and tiles to device, then gathers 3D source sub-boxes into
// contiguous slices inside d_out. Caller must ensure all d_src fields and d_out are resident
// on device before launching.
void launch_pack_subboxes(const std::vector<enzo::grav_xrank::SubBoxPackDesc> &h_packs,
                          const std::vector<enzo::batch::BatchTile> &h_tiles, Real *d_out) {
  if (h_tiles.empty() || d_out == nullptr) {
    return;
  }
  enzo::staging::StagingPack spack;
  const auto [s_p, s_t] =
      spack.upload_all(0, enzo::target::FieldGroupIndex::kCount, h_packs, h_tiles);
  const auto *d_p = spack.device_ptr(s_p);
  const auto *d_t = spack.device_ptr(s_t);
  enzo::batch::for_each_tiled_batch<256>(
      d_t, h_tiles.size(), [d_p, d_out](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
        const enzo::grav_xrank::SubBoxPackDesc pd = d_p[desc_idx];
        const int idx = static_cast<int>(idx_i32);
        if (idx >= pd.total || pd.d_src == nullptr)
          return;
        int i = 0, j = 0, k = 0;
        enzo::geo::unflatten_3d_plane(idx, pd.d0, pd.plane, i, j, k);
        const std::size_t sidx =
            enzo::geo::grid_offset_3d(i + pd.so0, j + pd.so1, k + pd.so2, pd.odim0, pd.odim1);
        d_out[pd.buf_off + static_cast<std::size_t>(idx)] = pd.d_src[sidx];
      });
}

// Stages sub-box unpack descriptors and tiles to device, then copies (overwrite == true) or
// atomically accumulates (overwrite == false) contiguous slices from d_in into destination 3D
// sub-boxes. Caller must ensure d_dst targets and d_in are device-resident.
void launch_add_subboxes(const std::vector<enzo::grav_xrank::SubBoxAddDesc> &h_adds,
                         const std::vector<enzo::batch::BatchTile> &h_tiles, const Real *d_in,
                         bool overwrite) {
  if (h_tiles.empty() || d_in == nullptr) {
    return;
  }
  enzo::staging::StagingPack rpack;
  const auto [s_a, s_t] =
      rpack.upload_all(0, enzo::target::FieldGroupIndex::kCount, h_adds, h_tiles);
  const auto *d_a = rpack.device_ptr(s_a);
  const auto *d_t = rpack.device_ptr(s_t);
  if (overwrite) {
    enzo::batch::for_each_tiled_batch<256>(
        d_t, h_tiles.size(), [d_a, d_in](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const enzo::grav_xrank::SubBoxAddDesc ad = d_a[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= ad.total || ad.d_dst == nullptr)
            return;
          int i = 0, j = 0, k = 0;
          enzo::geo::unflatten_3d_plane(idx, ad.d0, ad.plane, i, j, k);
          const std::size_t tidx =
              enzo::geo::grid_offset_3d(i + ad.s0, j + ad.s1, k + ad.s2, ad.td0, ad.td1);
          ad.d_dst[tidx] = d_in[ad.buf_off + static_cast<std::size_t>(idx)];
        });
  } else {
    enzo::batch::for_each_tiled_batch<256>(
        d_t, h_tiles.size(), [d_a, d_in](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const enzo::grav_xrank::SubBoxAddDesc ad = d_a[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= ad.total || ad.d_dst == nullptr)
            return;
          const Real val = d_in[ad.buf_off + static_cast<std::size_t>(idx)];
          if (val == Real(0.0))
            return;
          int i = 0, j = 0, k = 0;
          enzo::geo::unflatten_3d_plane(idx, ad.d0, ad.plane, i, j, k);
          const std::size_t tidx =
              enzo::geo::grid_offset_3d(i + ad.s0, j + ad.s1, k + ad.s2, ad.td0, ad.td1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
          ad.d_dst[tidx] += val;
        });
  }
}

inline void wait_all_mpi_requests(std::vector<MPI_Request> &requests) {
  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
    requests.clear();
  }
}

// Reusable cross-rank GPU sub-box staging & MPI exchange state:
//   pack on GPU -> SendRecvSlabPair D2H -> async P2P or neighborhood collective ->
//   (overlap local GPU work) -> wait + H2D -> unpack/accumulate on GPU.
struct CrossRankSubBoxExchange {
  std::vector<enzo::grav_xrank::PeerSpan> send_spans;
  std::vector<enzo::grav_xrank::PeerSpan> recv_spans;
  std::vector<enzo::grav_xrank::SubBoxPackDesc> packs;
  std::vector<enzo::batch::BatchTile> pack_tiles;
  std::vector<enzo::grav_xrank::SubBoxAddDesc> recv_adds;
  std::vector<enzo::batch::BatchTile> recv_tiles;
  std::size_t total_send = 0;
  std::size_t total_recv = 0;
  enzo::mpi::SendRecvSlabPair<Real> send_slab;
  enzo::mpi::SendRecvSlabPair<Real> recv_slab;

  void append_pack(const enzo::grav_xrank::SubBoxPackDesc &pd, std::size_t elems) {
    const int pi = static_cast<int>(packs.size());
    packs.push_back(pd);
    enzo::batch::append_batch_tiles(pack_tiles, static_cast<std::int32_t>(pi),
                                    static_cast<std::int32_t>(pd.total));
    total_send += elems;
  }

  void append_recv_add(const enzo::grav_xrank::SubBoxAddDesc &ad, std::size_t elems) {
    const int ai = static_cast<int>(recv_adds.size());
    recv_adds.push_back(ad);
    enzo::batch::append_batch_tiles(recv_tiles, static_cast<std::int32_t>(ai),
                                    static_cast<std::int32_t>(ad.total));
    total_recv += elems;
  }

  void allocate_slabs() {
    send_slab = enzo::mpi::SendRecvSlabPair<Real>(total_send, /*on_dev=*/true);
    recv_slab = enzo::mpi::SendRecvSlabPair<Real>(total_recv, /*on_dev=*/true);
  }

  void post_mpi_async(int tag, std::vector<MPI_Request> &requests,
                      const enzo::mpi::NeighborhoodPlanKey *collective_key = nullptr) {
    const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
    if (collective_key != nullptr) {
      enzo::mpi::exchange_peer_spans_collective_async(*collective_key, send_slab.mpi_ptr(),
                                                      send_spans, recv_slab.mpi_ptr(), recv_spans,
                                                      mpi_real, tag, MPI_COMM_WORLD, requests);
    } else {
      enzo::mpi::post_peer_spans_p2p_async(send_slab.mpi_ptr(), send_spans, recv_slab.mpi_ptr(),
                                           recv_spans, mpi_real, tag, MPI_COMM_WORLD, requests);
    }
  }

  void pack_and_post_async(enzo::target::FieldGroupIndex send_group, int tag,
                           std::vector<MPI_Request> &requests,
                           const enzo::mpi::NeighborhoodPlanKey *collective_key = nullptr) {
    allocate_slabs();
    if (!pack_tiles.empty() && send_slab.bytes() > 0) {
      launch_pack_subboxes(packs, pack_tiles, send_slab.device_ptr());
      send_slab.sync_d2h(0, send_group);
    }
    post_mpi_async(tag, requests, collective_key);
  }

  void sync_recv_h2d(enzo::target::FieldGroupIndex recv_group) {
    if (recv_slab.bytes() > 0) {
      recv_slab.sync_h2d(0, recv_group);
    }
  }

  void finish_recv_add(enzo::target::FieldGroupIndex recv_group, bool overwrite) {
    if (!recv_tiles.empty() && recv_slab.bytes() > 0) {
      recv_slab.sync_h2d(0, recv_group);
      launch_add_subboxes(recv_adds, recv_tiles, recv_slab.device_ptr(), overwrite);
    }
  }
};

// Populates `CrossRankSubBoxExchange` for parent GMF (`is_potential == false`) or parent
// Potential (`is_potential == true`) coarse sub-boxes across MPI peers.
void build_parent_subbox_exchange(const std::map<int, std::vector<RemoteParentBoxSend>> &send_map,
                                  std::map<int, std::vector<RemoteParentBoxRecv>> &recv_map,
                                  bool is_potential, CrossRankSubBoxExchange &ex) {
  const std::uint32_t mask = is_potential ? enzo::target::kPotential : enzo::target::kGravMass;
  for (const auto &kv : send_map) {
    const std::size_t peer_off = ex.total_send;
    for (const RemoteParentBoxSend &rs : kv.second) {
      rs.parent->RequireOnDevice(mask, enzo::target::AccessMode::kReadOnly);
      const Real *d_src = is_potential ? rs.parent->GetDevicePotentialField()
                                       : rs.parent->GetDeviceGravitatingMassField();
      ex.append_pack(make_subbox_pack_desc(d_src, rs.parent->ReturnGravitatingMassFieldDimension(0),
                                           rs.parent->ReturnGravitatingMassFieldDimension(1),
                                           rs.pstart[0], rs.pstart[1], rs.pstart[2], rs.ptdim[0],
                                           rs.ptdim[1], rs.ptdim[2], ex.total_send),
                     rs.elems);
    }
    ex.send_spans.push_back({kv.first, peer_off, ex.total_send - peer_off});
  }
  for (auto &kv : recv_map) {
    const std::size_t peer_off = ex.total_recv;
    for (RemoteParentBoxRecv &rr : kv.second) {
      rr.buf_off = ex.total_recv;
      ex.total_recv += rr.elems;
    }
    ex.recv_spans.push_back({kv.first, peer_off, ex.total_recv - peer_off});
  }
}

// Populates `CrossRankSubBoxExchange` for sibling particle-mass (`src_is_particles == true`) or
// overlapping total-mass (`src_is_particles == false`) sub-boxes across MPI peers.
void build_overlap_subbox_exchange(const std::map<int, std::vector<RemoteOverlapSubBox>> &send_map,
                                   const std::map<int, std::vector<RemoteOverlapSubBox>> &recv_map,
                                   bool src_is_particles, CrossRankSubBoxExchange &ex) {
  for (const auto &kv : send_map) {
    const std::size_t peer_off = ex.total_send;
    for (const RemoteOverlapSubBox &rs : kv.second) {
      const Real *d_src = src_is_particles ? rs.src->GetDeviceGravitatingMassFieldParticles()
                                           : rs.src->GetDeviceGravitatingMassField();
      const int odim0 = src_is_particles ? rs.src->ReturnGravitatingMassFieldParticlesDimension(0)
                                         : rs.src->ReturnGravitatingMassFieldDimension(0);
      const int odim1 = src_is_particles ? rs.src->ReturnGravitatingMassFieldParticlesDimension(1)
                                         : rs.src->ReturnGravitatingMassFieldDimension(1);
      ex.append_pack(make_subbox_pack_desc(d_src, odim0, odim1, rs.so0, rs.so1, rs.so2, rs.d0,
                                           rs.d1, rs.d2, ex.total_send),
                     rs.elems);
    }
    ex.send_spans.push_back({kv.first, peer_off, ex.total_send - peer_off});
  }
  for (const auto &kv : recv_map) {
    const std::size_t peer_off = ex.total_recv;
    for (const RemoteOverlapSubBox &rs : kv.second) {
      ex.append_recv_add(make_subbox_add_desc(rs.dst->GetDeviceGravitatingMassField(),
                                              rs.dst->ReturnGravitatingMassFieldDimension(0),
                                              rs.dst->ReturnGravitatingMassFieldDimension(1), rs.s0,
                                              rs.s1, rs.s2, rs.d0, rs.d1, rs.d2, ex.total_recv),
                         rs.elems);
    }
    ex.recv_spans.push_back({kv.first, peer_off, ex.total_recv - peer_off});
  }
}
#endif  // USE_MPI

// Launches rank-local 3D overlap box transfers (atomic accumulate when `!overwrite`, direct copy
// when `overwrite`).
void launch_local_overlap_boxes_device(const GravOverlapBoxDesc *d_ov, const std::int32_t *d_ot,
                                       std::int32_t n_descs, std::int32_t total_tiles,
                                       bool overwrite) {
  if (n_descs <= 0 || total_tiles <= 0 || d_ov == nullptr || d_ot == nullptr) {
    return;
  }
  if (overwrite) {
    for_each_tile_offsets_batch<256>(
        d_ot, n_descs, total_tiles, [d_ov](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const GravOverlapBoxDesc bd = d_ov[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= bd.total)
            return;
          int ii = 0, jj = 0, kk = 0;
          enzo::geo::unflatten_3d_plane(idx, bd.d0, bd.plane, ii, jj, kk);
          const std::size_t tidx =
              enzo::geo::grid_offset_3d(ii + bd.s0, jj + bd.s1, kk + bd.s2, bd.td0, bd.td1);
          const std::size_t oidx =
              enzo::geo::grid_offset_3d(ii + bd.so0, jj + bd.so1, kk + bd.so2, bd.od0, bd.od1);
          bd.d_dst[tidx] = bd.d_src[oidx];
        });
  } else {
    for_each_tile_offsets_batch<256>(
        d_ot, n_descs, total_tiles, [d_ov](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const GravOverlapBoxDesc od = d_ov[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= od.total)
            return;
          int ii = 0, jj = 0, kk = 0;
          enzo::geo::unflatten_3d_plane(idx, od.d0, od.plane, ii, jj, kk);
          const std::size_t tidx =
              enzo::geo::grid_offset_3d(ii + od.s0, jj + od.s1, kk + od.s2, od.td0, od.td1);
          const std::size_t oidx =
              enzo::geo::grid_offset_3d(ii + od.so0, jj + od.so1, kk + od.so2, od.od0, od.od1);
          const Real val = od.d_src[oidx];
          if (val != Real(0.0)) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            od.d_dst[tidx] += val;
          }
        });
  }
}

// Executes pre-staged baryon deposition descriptors on device via for_each_tile_offsets_batch.
// Skips active source cells masked by child sub-boxes in d_bx, optionally averages d_rho with
// d_rho_old for the RK2 second step, and atomically deposits either 1:1 self density or
// NGP-coarsened mass weighted by 1/(r0*r1*r2) into d_gmf. All input pointers must be
// device-resident.
void run_baryon_dep_kernel_device(const BaryDepDesc *d_bd, const std::int32_t *d_toffs,
                                  std::int32_t n_descs, std::int32_t total_tiles,
                                  const SubCoverBox *d_bx) {
  if (n_descs <= 0 || total_tiles <= 0) {
    return;
  }
  for_each_tile_offsets_batch<256>(
      d_toffs, n_descs, total_tiles,
      [d_bd, d_bx](std::int32_t desc_idx, std::int32_t aidx_i32) noexcept {
        const BaryDepDesc bd = d_bd[desc_idx];
        const BaryDepBaseGeom bg = bd.g;
        const int aidx = static_cast<int>(aidx_i32);
        if (aidx >= bg.nact)
          return;
        int ii = 0, jj = 0, kk = 0;
        enzo::geo::unflatten_3d_plane(aidx, bg.nx, bg.aplane, ii, jj, kk);
        const int ci = bg.ss0 + ii;
        const int cj = bg.ss1 + jj;
        const int ck = bg.ss2 + kk;
        if (is_cell_covered_by_subbox(ci, cj, ck, bg.box_start, bg.box_end, d_bx)) {
          return;
        }
        const std::size_t sidx = enzo::geo::grid_offset_3d(ci, cj, ck, bg.sdim0, bg.sdim1);
        const Real rho_v =
            bd.use_old ? (Real(0.5) * (bg.d_rho[sidx] + bd.d_rho_old[sidx])) : bg.d_rho[sidx];
        if (bd.is_self_simple) {
          // Fast 1:1 self deposit: accumulate active density directly into aligned GMF cell.
          const std::size_t gidx =
              enzo::geo::grid_offset_3d(bg.go0 + ii, bg.go1 + jj, bg.go2 + kk, bg.gdim0, bg.gdim1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
          bg.d_gmf[gidx] += rho_v;
        } else {
          // Coarsened descendant NGP deposit weighted by inverse refinement volume 1/(r0*r1*r2).
          const int i1 = enzo::min(
              enzo::max(
                  static_cast<int>((bg.start1 + static_cast<Real>(ci + 1) - Real(0.5)) * bg.fact1),
                  0),
              bg.rdim0 - 1);
          const int j1 = enzo::min(
              enzo::max(
                  static_cast<int>((bg.start2 + static_cast<Real>(cj + 1) - Real(0.5)) * bg.fact2),
                  0),
              bg.rdim1 - 1);
          const int k1 = enzo::min(
              enzo::max(
                  static_cast<int>((bg.start3 + static_cast<Real>(ck + 1) - Real(0.5)) * bg.fact3),
                  0),
              bg.rdim2 - 1);
          const std::size_t gidx =
              enzo::geo::grid_offset_3d(bg.go0 + i1, bg.go1 + j1, bg.go2 + k1, bg.gdim0, bg.gdim1);
          const Real add_val = bg.weight * rho_v;
          enzo::device::warp_atomic_add_coalesced(&bg.d_gmf[gidx], add_val);
        }
      });
}

#ifdef USE_MPI
void run_baryon_dep_kernel(const std::vector<BaryDepDesc> &h_bdeps,
                           const std::vector<std::int32_t> &h_btoffs,
                           const std::vector<SubCoverBox> &h_boxes) {
  if (h_bdeps.empty() || h_btoffs.size() < 2 || h_btoffs.back() <= 0) {
    return;
  }
  enzo::staging::StagingPack pack;
  const auto [s_bd, s_bt, s_bx] = pack.upload_all(0, enzo::target::FieldGroupIndex::kCount, h_bdeps,
                                                  h_btoffs, non_empty_cover_boxes(h_boxes));
  run_baryon_dep_kernel_device(pack.device_ptr(s_bd), pack.device_ptr(s_bt),
                               static_cast<std::int32_t>(h_bdeps.size()), h_btoffs.back(),
                               pack.device_ptr(s_bx));
}
#endif  // USE_MPI

// Performs two-pass CIC velocity-drifted baryon self-deposition on device for grids with
// active advection (HydroMethod >= 3, non-RK2 second step) or non-aligned sub-cell geometry.
//
// Pass 1 deposits weighted mass and momentum (m, m*vx, m*vy, m*vz) via trilinear CIC into a
// zeroed 4*rsize per-grid slice of sd.d_temp, averaging face-centered velocities for Zeus_Hydro
// and masking active cells covered by child sub-boxes in d_bx. Pass 2 computes the cell-based
// mass-weighted shift sh = (sum(m*v) / max(m, tiny_number)) * coef, where coef = (dt/dx)*fact,
// and re-deposits drifted mass via CIC into bg.d_gmf, clamping coordinates to [0.5001, edge].
//
// Algorithm steps:
//   Step 1: Stage drift descriptors, active/region tile lists, and sub-box masks to device.
//   Step 2: Pass 1 scatters mass and momentum onto per-grid temporary region buffers.
//   Step 3: Pass 2 drifts region mass by dt*v and accumulates CIC weights into bg.d_gmf.
//
// Residency & invariants: Caller provides zero-filled aligned sd.d_temp slices and ensures
// baryon, velocity, and d_gmf slabs are device-resident. OpenMP atomics serialize overlapping
// 8-corner CIC writes while conserving total mass within the clamped deposit region.
void run_self_drift_kernel(const std::vector<SelfDriftDepDesc> &h_drifts,
                           const std::vector<enzo::batch::BatchTile> &h_dtiles_act,
                           const std::vector<enzo::batch::BatchTile> &h_dtiles_reg,
                           const std::vector<SubCoverBox> &h_boxes) {
  if (h_drifts.empty()) {
    return;
  }
  // Step 1: Upload drift descriptors, active/region tile lists, and cover-box masks.
  enzo::staging::StagingPack pack;
  const auto [s_dd, s_ta, s_tr, s_bx] =
      pack.upload_all(0, enzo::target::FieldGroupIndex::kCount, h_drifts, h_dtiles_act,
                      h_dtiles_reg, non_empty_cover_boxes(h_boxes));
  const auto *d_dd = pack.device_ptr(s_dd);
  const auto *d_ta = pack.device_ptr(s_ta);
  const auto *d_tr = pack.device_ptr(s_tr);
  const auto *d_bx = pack.device_ptr(s_bx);

  const Real half = Real(0.5001);
  const Real tiny_v = static_cast<Real>(tiny_number);

  // Step 2: Pass 1 -- scatter mass and mass*v into each grid's 4*rsize temp slice.
  enzo::batch::for_each_tiled_batch<256>(
      d_ta, h_dtiles_act.size(),
      [d_dd, d_bx, half](std::int32_t desc_idx, std::int32_t aidx_i32) noexcept {
        const SelfDriftDepDesc sd = d_dd[desc_idx];
        const BaryDepBaseGeom bg = sd.g;
        const int aidx = static_cast<int>(aidx_i32);
        if (aidx >= bg.nact)
          return;
        int ii = 0, jj = 0, kk = 0;
        enzo::geo::unflatten_3d_plane(aidx, bg.nx, bg.aplane, ii, jj, kk);
        const int ci = bg.ss0 + ii;
        const int cj = bg.ss1 + jj;
        const int ck = bg.ss2 + kk;
        if (is_cell_covered_by_subbox(ci, cj, ck, bg.box_start, bg.box_end, d_bx)) {
          return;
        }
        const std::size_t sidx = enzo::geo::grid_offset_3d(ci, cj, ck, bg.sdim0, bg.sdim1);
        const Real mass = bg.weight * bg.d_rho[sidx];
        if (mass == Real(0.0))
          return;
        const Real x = enzo::min(
            enzo::max((bg.start1 + static_cast<Real>(ci + 1)) * bg.fact1, half), sd.edge1);
        const Real y = enzo::min(
            enzo::max((bg.start2 + static_cast<Real>(cj + 1)) * bg.fact2, half), sd.edge2);
        const Real z = enzo::min(
            enzo::max((bg.start3 + static_cast<Real>(ck + 1)) * bg.fact3, half), sd.edge3);
        const int i1 = static_cast<int>(x + Real(0.5)) - 1;
        const int j1 = static_cast<int>(y + Real(0.5)) - 1;
        const int k1 = static_cast<int>(z + Real(0.5)) - 1;
        const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
        const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
        const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
        const Real vx =
            sd.is_zeus ? Real(0.5) * (sd.d_vx[sidx] + sd.d_vx[sidx + 1]) : sd.d_vx[sidx];
        const Real vy =
            sd.is_zeus ? Real(0.5) * (sd.d_vy[sidx] + sd.d_vy[sidx + bg.sdim0]) : sd.d_vy[sidx];
        const Real vz = sd.is_zeus
                            ? Real(0.5) * (sd.d_vz[sidx] + sd.d_vz[sidx + bg.sdim0 * bg.sdim1])
                            : sd.d_vz[sidx];
        // Accumulate 8-corner trilinear CIC weights for (mass, m*vx, m*vy, m*vz) into d_temp.
        const Real vals[4] = {mass, mass * vx, mass * vy, mass * vz};
        const Real wx[2] = {dx, Real(1.0) - dx};
        const Real wy[2] = {dy, Real(1.0) - dy};
        const Real wz[2] = {dz, Real(1.0) - dz};
        const std::size_t rsz = static_cast<std::size_t>(sd.rsize);
        for (int oz = 0; oz < 2; ++oz) {
          for (int oy = 0; oy < 2; ++oy) {
            for (int ox = 0; ox < 2; ++ox) {
              const Real w = wx[ox] * wy[oy] * wz[oz];
              const std::size_t tidx =
                  enzo::geo::grid_offset_3d(i1 + ox, j1 + oy, k1 + oz, bg.rdim0, bg.rdim1);
              for (int c = 0; c < 4; ++c) {
                const Real add = vals[c] * w;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                sd.d_temp[static_cast<std::size_t>(c) * rsz + tidx] += add;
              }
            }
          }
        }
      });

  // Step 3: Pass 2 -- drift mass by dt*v and deposit into bg.d_gmf.
  enzo::batch::for_each_tiled_batch<256>(
      d_tr, h_dtiles_reg.size(),
      [d_dd, half, tiny_v](std::int32_t desc_idx, std::int32_t tidx_i32) noexcept {
        const SelfDriftDepDesc sd = d_dd[desc_idx];
        const BaryDepBaseGeom bg = sd.g;
        const int tidx = static_cast<int>(tidx_i32);
        if (tidx >= sd.rsize)
          return;
        const Real mass = sd.d_temp[tidx];
        if (mass == Real(0.0))
          return;
        int i0 = 0, j0 = 0, k0 = 0;
        enzo::geo::unflatten_3d_plane(tidx, bg.rdim0, sd.rplane, i0, j0, k0);
        const std::size_t rsz = static_cast<std::size_t>(sd.rsize);
        const Real inv_m = Real(1.0) / enzo::max(mass, tiny_v);
        const Real sh1 = sd.d_temp[rsz + static_cast<std::size_t>(tidx)] * inv_m * sd.coef1;
        const Real sh2 = sd.d_temp[2u * rsz + static_cast<std::size_t>(tidx)] * inv_m * sd.coef2;
        const Real sh3 = sd.d_temp[3u * rsz + static_cast<std::size_t>(tidx)] * inv_m * sd.coef3;
        const Real x =
            enzo::min(enzo::max(static_cast<Real>(i0 + 1) - Real(0.5) + sh1, half), sd.edge1);
        const Real y =
            enzo::min(enzo::max(static_cast<Real>(j0 + 1) - Real(0.5) + sh2, half), sd.edge2);
        const Real z =
            enzo::min(enzo::max(static_cast<Real>(k0 + 1) - Real(0.5) + sh3, half), sd.edge3);
        const int i1 = static_cast<int>(x + Real(0.5)) - 1;
        const int j1 = static_cast<int>(y + Real(0.5)) - 1;
        const int k1 = static_cast<int>(z + Real(0.5)) - 1;
        const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
        const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
        const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
        // Deposit drifted cell mass across its 8 surrounding GMF CIC corners via atomics.
        const Real wx[2] = {dx, Real(1.0) - dx};
        const Real wy[2] = {dy, Real(1.0) - dy};
        const Real wz[2] = {dz, Real(1.0) - dz};
        for (int oz = 0; oz < 2; ++oz) {
          for (int oy = 0; oy < 2; ++oy) {
            for (int ox = 0; ox < 2; ++ox) {
              const Real add = mass * wx[ox] * wy[oy] * wz[oz];
              const std::size_t gidx = enzo::geo::grid_offset_3d(
                  bg.go0 + i1 + ox, bg.go1 + j1 + oy, bg.go2 + k1 + oz, bg.gdim0, bg.gdim1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
              bg.d_gmf[gidx] += add;
            }
          }
        }
      });
}

// Single-source GPU GMF1 initialization kernel over already-resident device descriptors.
void launch_pgm1_kernel_dev(const Pgm1Desc *d_descs, const std::int32_t *d_toffs,
                            std::int32_t n_descs, std::int32_t total_tiles) {
  if (n_descs <= 0 || total_tiles <= 0) {
    return;
  }
  for_each_tile_offsets_batch<256>(d_toffs, n_descs, total_tiles,
                                   [d_descs](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
                                     const Pgm1Desc d = d_descs[desc_idx];
                                     const int idx = static_cast<int>(idx_i32);
                                     if (idx >= d.total)
                                       return;
                                     if (!d.copy_parent) {
                                       d.d_dst[idx] = Real(0.0);
                                       return;
                                     }
                                     int i = 0, j = 0, k = 0;
                                     enzo::geo::unflatten_3d_plane(idx, d.gdim0, d.gplane, i, j, k);
                                     if (k >= d.ex2 && k < d.ex2_hi && j >= d.ex1 && j < d.ex1_hi &&
                                         i >= d.ex0 && i < d.ex0_hi) {
                                       d.d_dst[idx] = Real(0.0);
                                     } else {
                                       const int kp = (k + d.po2) / d.r2;
                                       const int jp = (j + d.po1) / d.r1;
                                       const int ip = (i + d.po0) / d.r0;
                                       const std::size_t pidx =
                                           enzo::geo::grid_offset_3d(ip, jp, kp, d.pdim0, d.pdim1);
                                       d.d_dst[idx] = d.d_src[pidx] + d.comov_off;
                                     }
                                   });
}

// Stages Pgm1Desc descriptors and compact tile offsets, then initializes each grid's GMF on
// device. Grids without parent copies and interior cells in [ex, ex_hi) are zeroed; isolated
// subgrid boundary cells copy the coarse parent GMF value plus comov_off (1.0 in comoving
// coordinates, 0.0 otherwise). Caller ensures d_dst and active d_src slabs are on device.
void launch_pgm1_kernel(const std::vector<Pgm1Desc> &descs,
                        const std::vector<std::int32_t> &toffs) {
  if (descs.empty() || toffs.size() < 2 || toffs.back() <= 0) {
    return;
  }
  enzo::staging::StagingPack pack;
  const auto [s_descs, s_toffs] =
      pack.upload_all(0, enzo::target::FieldGroupIndex::kCount, descs, toffs);
  launch_pgm1_kernel_dev(pack.device_ptr(s_descs), pack.device_ptr(s_toffs),
                         static_cast<std::int32_t>(descs.size()), toffs.back());
}

// Single-source GPU potential prolongation kernel over already-resident device descriptors.
void launch_pot_prolong_kernel_dev(const PotProlongDesc *d_descs, const std::int32_t *d_toffs,
                                   std::int32_t n_descs, std::int32_t total_tiles) {
  if (n_descs <= 0 || total_tiles <= 0) {
    return;
  }
  for_each_tile_offsets_batch<256>(
      d_toffs, n_descs, total_tiles,
      [d_descs](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
        const PotProlongDesc pd = d_descs[desc_idx];
        const int idx = static_cast<int>(idx_i32);
        if (idx >= pd.size)
          return;
        int i0 = 0, j0 = 0, k0 = 0;
        enzo::geo::unflatten_3d_plane(idx, pd.ddim0, pd.dplane, i0, j0, k0);
        pd.d_dst[idx] = enzo::prolong::prolong_potential_cell_3d(
            pd.d_src, pd.sdim0, pd.sdim1, pd.sdim2, static_cast<std::size_t>(pd.sstride), pd.start0,
            pd.start1, pd.start2, pd.fact0, pd.fact1, pd.fact2, i0 + 1, j0 + 1, k0 + 1);
      });
}

// Stages PotProlongDesc descriptors and tile offsets, then prolongs parent gravitational
// potential onto each child GMF potential slab on device via prolong_potential_cell_3d using
// 1-based target indices (i0+1, j0+1, k0+1). Source and destination slabs must be on device.
void launch_pot_prolong_kernel(const std::vector<PotProlongDesc> &descs,
                               const std::vector<std::int32_t> &toffs) {
  if (descs.empty() || toffs.size() < 2 || toffs.back() <= 0) {
    return;
  }
  enzo::staging::StagingPack pack;
  const auto [s_descs, s_toffs] =
      pack.upload_all(0, enzo::target::FieldGroupIndex::kCount, descs, toffs);
  launch_pot_prolong_kernel_dev(pack.device_ptr(s_descs), pack.device_ptr(s_toffs),
                                 static_cast<std::int32_t>(descs.size()), toffs.back());
}

// 32-slot LRU persistent VRAM epoch caches for single-rank GMF1, GMF2b, and COMF stages.
struct Pgm1LevelCache {
  bool valid = false;
  int dev = -1;
  int ng = 0;
  Real comov_off = Real(0.0);
  const grid *first_grid = nullptr;
  std::uint64_t last_use = 0;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  const Pgm1Desc *d_descs = nullptr;
  const std::int32_t *d_toffs = nullptr;
  std::int32_t n_descs = 0;
  std::int32_t total_tiles = 0;
  std::vector<grid *> grids;
  std::vector<grid *> parents;
  std::vector<const Real *> dsts;
  std::vector<const Real *> srcs;
};

struct Pgm2bLevelCache {
  bool valid = false;
  int dev = -1;
  int level = -1;
  int ng = 0;
  const grid *first_grid = nullptr;
  std::uint64_t last_use = 0;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  const PotProlongDesc *d_descs = nullptr;
  const std::int32_t *d_toffs = nullptr;
  std::int32_t n_descs = 0;
  std::int32_t total_tiles = 0;
  std::vector<grid *> grids;
  std::vector<grid *> parents;
  std::vector<const Real *> dsts;
  std::vector<const Real *> srcs;
};

struct ComfLevelCache {
  bool valid = false;
  int dev = -1;
  int ng = 0;
  const grid *first_grid = nullptr;
  std::uint64_t sib_sig = 0;
  std::uint64_t last_use = 0;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  const GravOverlapBoxDesc *d_boxes = nullptr;
  const std::int32_t *d_toffs = nullptr;
  std::int32_t n_boxes = 0;
  std::int32_t total_tiles = 0;
  std::vector<grid *> grids;
  std::vector<const Real *> dsts;
};

struct Pgm2aLevelCache {
  bool valid = false;
  int dev = -1;
  int level = -1;
  int ng = 0;
  const grid *first_grid = nullptr;
  std::uint64_t lvl_epoch = 0;
  std::uint64_t hier_epoch = 0;
  std::uint64_t sib_sig = 0;
  Real avg_dens = Real(0.0);
  bool leaf_bary_cached = false;
  std::uint64_t last_use = 0;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  const BaryDepDesc *d_bdeps = nullptr;
  const std::int32_t *d_btoffs = nullptr;
  const SubCoverBox *d_boxes = nullptr;
  std::int32_t n_bdeps = 0;
  std::int32_t b_total_tiles = 0;
  const GravOverlapBoxDesc *d_ovl = nullptr;
  const std::int32_t *d_otoffs = nullptr;
  std::int32_t n_ovl = 0;
  std::int32_t o_total_tiles = 0;
  const ComovSubDesc *d_comov = nullptr;
  const std::int32_t *d_ctoffs = nullptr;
  std::int32_t n_comov = 0;
  std::int32_t c_total_tiles = 0;
  std::vector<grid *> grids;
  std::vector<const Real *> gmf_ptrs;
  std::vector<const Real *> pmf_ptrs;
  std::vector<const Real *> bary_ptrs;
};

constexpr int kPdfLevelCacheSlots = 32;
static Pgm1LevelCache g_pgm1_cache[kPdfLevelCacheSlots];
static std::uint64_t g_pgm1_lru = 0;
static Pgm2bLevelCache g_pgm2b_cache[kPdfLevelCacheSlots];
static std::uint64_t g_pgm2b_lru = 0;
static ComfLevelCache g_comf_cache[kPdfLevelCacheSlots];
static std::uint64_t g_comf_lru = 0;
static Pgm2aLevelCache g_pgm2a_cache[kPdfLevelCacheSlots];
static std::uint64_t g_pgm2a_lru = 0;

// Enumerates periodic sibling particle-mass-field (PMF) overlaps against cur's GMF.
// Outputs local GravOverlapBoxDesc records (and optional tile offsets) plus optional remote
// send/recv peer maps. With allow_init_and_remote false, lazy initialization and device staging
// are skipped so the helper can run concurrently inside OpenMP loops (pre-staged by caller).
void discover_sibling_pmf_overlaps_for_grid(
    grid *cur, Real *d_dst_gmf, const SiblingGridList &sib_list, TopGridData *MetaData,
    bool allow_init_and_remote, std::vector<GravOverlapBoxDesc> &local_ovl_out,
    std::vector<std::int32_t> *local_toffs_out,
    std::map<int, std::vector<RemoteOverlapSubBox>> *send_by_peer_out,
    std::map<int, std::vector<RemoteOverlapSubBox>> *recv_by_peer_out) {
  const int p1 = cur->ReturnProcessorNumber();
  const FLOAT cle_lo[3] = {cur->GetCellLeftEdge(0, 0), cur->GetCellLeftEdge(1, 0),
                           cur->GetCellLeftEdge(2, 0)};
  const FLOAT cle_hi[3] = {cur->GetCellLeftEdge(0, cur->GetGridDimension(0) - 1),
                           cur->GetCellLeftEdge(1, cur->GetGridDimension(1) - 1),
                           cur->GetCellLeftEdge(2, cur->GetGridDimension(2) - 1)};

  for (int s2 = 0; s2 < sib_list.NumberOfSiblings; ++s2) {
    grid *sib = sib_list.GridList[s2];
    const int p2 = sib->ReturnProcessorNumber();
    if (allow_init_and_remote) {
      if (p1 != MyProcessorNumber && p2 != MyProcessorNumber) {
        continue;
      }
      if (cur->ReturnGravitatingMassFieldCellSize() <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassField(RefineBy);
      }
      if (sib->ReturnGravitatingMassFieldParticlesCellSize() <= FLOAT(0.0)) {
        sib->InitializeGravitatingMassFieldParticles(RefineBy);
      }
    }

    if (!allow_init_and_remote && p1 != MyProcessorNumber && p2 != MyProcessorNumber) {
      continue;
    }
    const Real *d_src_pmf = nullptr;
    if (p2 == MyProcessorNumber) {
      d_src_pmf = sib->GetDeviceGravitatingMassFieldParticles();
      if (d_src_pmf == nullptr) {
        if (!allow_init_and_remote) {
          continue;
        }
        sib->RequireOnDevice(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
        d_src_pmf = sib->GetDeviceGravitatingMassFieldParticles();
        if (d_src_pmf == nullptr) {
          continue;
        }
      }
    }

    // Enumerate periodic images and compute intersection indices between cur GMF and sib PMF.
    const FLOAT cur_cs = cur->ReturnGravitatingMassFieldCellSize();
    const FLOAT sib_pcs = sib->ReturnGravitatingMassFieldParticlesCellSize();
    enzo::geo::enumerate_periodic_images_3d(
        3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
        MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
        /*include_zero_shift=*/true, [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
          FLOAT Left[3], Right[3];
          for (int d = 0; d < 3; ++d) {
            const FLOAT cur_le = cur->ReturnGravitatingMassFieldLeftEdge(d) + EdgeOffset[d];
            const FLOAT sib_le = sib->ReturnGravitatingMassFieldParticlesLeftEdge(d);
            Left[d] = enzo::max(cur_le, sib_le);
            Right[d] =
                enzo::min(cur_le + cur_cs * cur->ReturnGravitatingMassFieldDimension(d),
                          sib_le + sib_pcs * sib->ReturnGravitatingMassFieldParticlesDimension(d));
            if (Left[d] + 0.5 * cur_cs >= Right[d]) {
              return;
            }
          }
          int Start[3], Dim[3], StartOther[3];
          for (int d = 0; d < 3; ++d) {
            const FLOAT cur_le = cur->ReturnGravitatingMassFieldLeftEdge(d) + EdgeOffset[d];
            Start[d] = enzo::nint((Left[d] - cur_le) / cur_cs);
            const int End = enzo::nint((Right[d] - cur_le) / cur_cs) - 1;
            Dim[d] = End - Start[d] + 1;
            if (Dim[d] <= 0) {
              return;
            }
            StartOther[d] = enzo::nint(
                (Left[d] - sib->ReturnGravitatingMassFieldParticlesLeftEdge(d)) / sib_pcs);
          }
          // Route same-rank overlaps to local descriptor list and cross-rank overlaps to peer map.
          if (p1 == p2) {
            const GravOverlapBoxDesc od = make_grav_overlap_box_desc(
                d_dst_gmf, d_src_pmf, cur->ReturnGravitatingMassFieldDimension(0),
                cur->ReturnGravitatingMassFieldDimension(1),
                sib->ReturnGravitatingMassFieldParticlesDimension(0),
                sib->ReturnGravitatingMassFieldParticlesDimension(1), Start, StartOther, Dim);
            local_ovl_out.push_back(od);
            if (local_toffs_out != nullptr) {
              append_tile_offset(*local_toffs_out, static_cast<std::int32_t>(od.total));
            }
          } else if (send_by_peer_out != nullptr || recv_by_peer_out != nullptr) {
            const std::size_t elems = static_cast<std::size_t>(Dim[0]) *
                                      static_cast<std::size_t>(Dim[1]) *
                                      static_cast<std::size_t>(Dim[2]);
            const RemoteOverlapSubBox rs{sib,      cur,           Start[0],      Start[1],
                                         Start[2], StartOther[0], StartOther[1], StartOther[2],
                                         Dim[0],   Dim[1],        Dim[2],        elems};
            if (p2 == MyProcessorNumber && send_by_peer_out != nullptr) {
              (*send_by_peer_out)[p1].push_back(rs);
            } else if (recv_by_peer_out != nullptr) {
              (*recv_by_peer_out)[p2].push_back(rs);
            }
          }
        });
  }
}

}  // namespace

// Batched GPU/hybrid PrepareGMF1 stage initializing gravitating mass fields (GMF) for 3D
// grids on a level before baryon and particle deposition. Returns false to trigger CPU
// fallback when GPU is inactive, grid range is empty, or any grid is non-3D.
//
// Physics & geometry: Isolated subgrids (GravityBoundaryType == SubGridIsolated) copy the
// coarse parent GMF into boundary cells outside interior [ex, ex_hi), adding comov_off (1.0
// in comoving coordinates, 0.0 otherwise); interior cells and non-isolated grids are zeroed.
//
// Algorithm steps:
//   Step 1: Validate 3D grids and reset thread-local descriptor and tile-offset vectors.
//   Step 2: Initialize slabs, compute parent box geometry, and split local vs remote copies.
//   Step 3: Post async MPI parent sub-box exchanges while launching local initialization.
//   Step 4: Wait on MPI receives, sync H2D, and unpack remote parent copies into child GMFs.
//
// Residency & invariants: Parents use kGravMass kReadOnly and children use kWriteOverwrite.
// Thread-local descriptor buffers reuse capacity across calls, and local GPU work overlaps
// in-flight cross-rank parent sub-box messages.
bool enzo::level::LevelPipeline::PrepareGMF1LevelDevice(HierarchyEntry *Grids[], int StartGrid,
                                                        int EndGrid) {
  if (!enzo::target::gpu_active() || Grids == NULL || EndGrid <= StartGrid) {
    return false;
  }

  // Step 1: Validate 3D grids and check single-rank persistent VRAM epoch cache.
  const int ng = EndGrid - StartGrid;
  const Real comov_off = ComovingCoordinates ? Real(1.0) : Real(0.0);
  const int dev = enzo::target::target_device();
  const bool can_cache = (NumberOfProcessors <= 1 && ng > 0);
  int cache_slot = -1;
  if (can_cache) {
    const grid *fg = Grids[StartGrid]->GridData;
    std::uint64_t oldest = ~std::uint64_t(0);
    int evict = 0;
    for (int si = 0; si < kPdfLevelCacheSlots; ++si) {
      const Pgm1LevelCache &cand = g_pgm1_cache[si];
      if (!cand.valid) {
        evict = si;
        oldest = 0;
      } else if (cand.last_use < oldest) {
        oldest = cand.last_use;
        evict = si;
      }
      if (cand.valid && cand.dev == dev && cand.ng == ng && cand.comov_off == comov_off &&
          cand.first_grid == fg) {
        cache_slot = si;
        break;
      }
    }
    if (cache_slot < 0) {
      cache_slot = evict;
    }
    Pgm1LevelCache &c = g_pgm1_cache[cache_slot];
    if (c.valid && c.dev == dev && c.ng == ng && c.comov_off == comov_off && c.first_grid == fg) {
      bool hit = true;
      for (int i = 0; i < ng; ++i) {
        HierarchyEntry *he = Grids[StartGrid + i];
        grid *g = he->GridData;
        const bool has_p = (he->ParentGrid != NULL && g->GravityBoundaryType == SubGridIsolated);
        grid *p = has_p ? he->ParentGrid->GridData : NULL;
        const std::size_t iu = static_cast<std::size_t>(i);
        if (g != c.grids[iu] || p != c.parents[iu] || g->ProcessorNumber != MyProcessorNumber ||
            g->GravitatingMassFieldCellSize <= FLOAT(0.0) ||
            g->GetDeviceGravitatingMassField() != c.dsts[iu] ||
            (p != NULL && (p->ProcessorNumber != MyProcessorNumber ||
                           p->GetDeviceGravitatingMassField() != c.srcs[iu] ||
                           !p->GetDeviceState().is_device_valid(
                               enzo::target::FieldGroupIndex::kGravMass)))) {
          hit = false;
          break;
        }
      }
      if (hit) {
        c.last_use = ++g_pgm1_lru;
        for (int i = 0; i < ng; ++i) {
          Grids[StartGrid + i]->GridData->RequireOnDevice(
              enzo::target::kGravMass, enzo::target::AccessMode::kWriteOverwrite);
        }
        launch_pgm1_kernel_dev(c.d_descs, c.d_toffs, c.n_descs, c.total_tiles);
        return true;
      }
    }
  }

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    if (Grids[g1]->GridData->GridRank != 3) {
      return false;
    }
  }

  static thread_local std::vector<Pgm1Desc> h_descs;
  static thread_local std::vector<std::int32_t> h_toffs;
  h_descs.clear();
  h_toffs.clear();
  h_descs.reserve(static_cast<std::size_t>(ng));
  h_toffs.reserve(static_cast<std::size_t>(ng) + 1);
  h_toffs.push_back(0);

#ifdef USE_MPI
  std::map<int, std::vector<RemoteParentBoxSend>> send_by_peer;
  std::map<int, std::vector<RemoteParentBoxRecv>> recv_by_peer;
#endif

  // Step 2: Compute parent GMF overlap boxes and partition local vs cross-rank copies.
  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *g = he->GridData;
    const int gp = g->ProcessorNumber;
    if (g->InitializeGravitatingMassField(RefineBy) == FAIL) {
      ENZO_FAIL("Error in grid->InitializeGravitatingMassField.\n");
    }

    const bool has_parent_copy =
        (he->ParentGrid != NULL && g->GravityBoundaryType == SubGridIsolated);
    grid *parent = has_parent_copy ? he->ParentGrid->GridData : NULL;
    const int pp = has_parent_copy ? parent->ProcessorNumber : gp;

    int pstart[3] = {0, 0, 0};
    int ptdim[3] = {1, 1, 1};
    int ParentOffset[3] = {0, 0, 0};
    int SubGridExtra[3] = {0, 0, 0};
    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    if (has_parent_copy && (gp == MyProcessorNumber || pp == MyProcessorNumber)) {
      if (parent->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
        if (parent->InitializeGravitatingMassField(RefineBy) == FAIL) {
          ENZO_FAIL("Error in parent->InitializeGravitatingMassField.\n");
        }
      }
      compute_parent_gmf_box_geom(g, parent, Refinement, ParentOffset, pstart, ptdim, SubGridExtra);
    }

    // Queue cross-rank parent GMF sub-box transfers when parent and child live on distinct ranks.
    if (has_parent_copy && gp != pp) {
#ifdef USE_MPI
      const std::size_t elems = static_cast<std::size_t>(ptdim[0]) *
                                static_cast<std::size_t>(ptdim[1]) *
                                static_cast<std::size_t>(ptdim[2]);
      if (pp == MyProcessorNumber) {
        send_by_peer[gp].push_back(
            {parent, {pstart[0], pstart[1], pstart[2]}, {ptdim[0], ptdim[1], ptdim[2]}, elems});
      }
      if (gp == MyProcessorNumber) {
        const int total = g->GravitatingMassFieldDimension[0] *
                          g->GravitatingMassFieldDimension[1] * g->GravitatingMassFieldDimension[2];
        g->EnsureGravMassSlab(total, false);
        g->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kWriteOverwrite);
        recv_by_peer[pp].push_back({g,
                                    {pstart[0], pstart[1], pstart[2]},
                                    {ptdim[0], ptdim[1], ptdim[2]},
                                    {ParentOffset[0], ParentOffset[1], ParentOffset[2]},
                                    {Refinement[0], Refinement[1], Refinement[2]},
                                    {SubGridExtra[0], SubGridExtra[1], SubGridExtra[2]},
                                    0,
                                    elems});
      }
#endif
      continue;
    }

    // Build local Pgm1Desc for grids owned by this rank (and same-rank parent if isolated).
    if (gp != MyProcessorNumber) {
      continue;
    }

    const int gdim0 = g->GravitatingMassFieldDimension[0];
    const int gdim1 = g->GravitatingMassFieldDimension[1];
    const int gdim2 = g->GravitatingMassFieldDimension[2];
    const int total = gdim0 * gdim1 * gdim2;
    g->EnsureGravMassSlab(total, false);
    g->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kWriteOverwrite);

    Pgm1Desc d{};
    d.d_dst = g->GetDeviceGravitatingMassField();
    d.gdim0 = gdim0;
    d.gdim1 = gdim1;
    d.gdim2 = gdim2;
    d.gplane = gdim0 * gdim1;
    d.total = total;
    d.comov_off = comov_off;
    d.copy_parent = 0;

    if (has_parent_copy) {
      // Attach same-rank parent GMF pointer and interior exclusion bounds [ex, ex_hi).
      parent->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      d.d_src = parent->GetDeviceGravitatingMassField();
      if (d.d_src == nullptr) {
        ENZO_FAIL("PrepareGMF1LevelDevice: null local parent device GMF.\n");
      }
      d.pdim0 = parent->GravitatingMassFieldDimension[0];
      d.pdim1 = parent->GravitatingMassFieldDimension[1];
      d.ex0 = SubGridExtra[0];
      d.ex1 = SubGridExtra[1];
      d.ex2 = SubGridExtra[2];
      d.ex0_hi = gdim0 - d.ex0;
      d.ex1_hi = gdim1 - d.ex1;
      d.ex2_hi = gdim2 - d.ex2;
      d.po0 = ParentOffset[0];
      d.po1 = ParentOffset[1];
      d.po2 = ParentOffset[2];
      d.r0 = Refinement[0];
      d.r1 = Refinement[1];
      d.r2 = Refinement[2];
      d.copy_parent = 1;
    }

    h_descs.push_back(d);
    append_tile_offset(h_toffs, static_cast<std::int32_t>(total));
  }

#ifdef USE_MPI
  // Step 3: Post async MPI parent GMF boxes and overlap local GPU initialization.
  CrossRankSubBoxExchange ex;
  build_parent_subbox_exchange(send_by_peer, recv_by_peer, /*is_potential=*/false, ex);
  std::vector<MPI_Request> requests;
  ex.pack_and_post_async(enzo::target::FieldGroupIndex::kGravMass, enzo::mpi::Tag::kPrepareGmf1,
                         requests);

  // Overlap local grids while cross-rank parent GMF boxes are in flight.
  if (can_cache && cache_slot >= 0 && static_cast<int>(h_descs.size()) == ng &&
      h_toffs.back() > 0) {
    enzo::staging::StagingPack spack;
    const auto s_descs = spack.reserve(h_descs);
    const auto s_toffs = spack.reserve(h_toffs);
    spack.allocate();
    spack.copy_in(s_descs, h_descs);
    spack.copy_in(s_toffs, h_toffs);
    const std::size_t sbytes = spack.total_bytes();
    Pgm1LevelCache &c = g_pgm1_cache[cache_slot];
    if (c.d_slab != nullptr) {
      enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
    }
    void *d_raw = enzo::device_pool::alloc_device_slab(sbytes);
    if (enzo::target::unified_memory_compiled()) {
      std::memcpy(d_raw, spack.host_base(), sbytes);
    } else {
      enzo::device_pool::memcpy_h2d(d_raw, spack.host_base(), sbytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    auto *db = static_cast<char *>(d_raw);
    c.valid = true;
    c.dev = dev;
    c.ng = ng;
    c.comov_off = comov_off;
    c.first_grid = Grids[StartGrid]->GridData;
    c.last_use = ++g_pgm1_lru;
    c.d_slab = d_raw;
    c.slab_bytes = sbytes;
    c.d_descs = reinterpret_cast<const Pgm1Desc *>(db + s_descs.offset);
    c.d_toffs = reinterpret_cast<const std::int32_t *>(db + s_toffs.offset);
    c.n_descs = static_cast<std::int32_t>(h_descs.size());
    c.total_tiles = h_toffs.back();
    c.grids.resize(static_cast<std::size_t>(ng));
    c.parents.resize(static_cast<std::size_t>(ng));
    c.dsts.resize(static_cast<std::size_t>(ng));
    c.srcs.resize(static_cast<std::size_t>(ng));
    for (int i = 0; i < ng; ++i) {
      HierarchyEntry *he = Grids[StartGrid + i];
      const std::size_t iu = static_cast<std::size_t>(i);
      const bool has_p =
          (he->ParentGrid != NULL && he->GridData->GravityBoundaryType == SubGridIsolated);
      c.grids[iu] = he->GridData;
      c.parents[iu] = has_p ? he->ParentGrid->GridData : NULL;
      c.dsts[iu] = h_descs[iu].d_dst;
      c.srcs[iu] = h_descs[iu].d_src;
    }
    launch_pgm1_kernel_dev(c.d_descs, c.d_toffs, c.n_descs, c.total_tiles);
  } else {
    launch_pgm1_kernel(h_descs, h_toffs);
  }

  // Step 4: Finalize MPI receives, sync H2D, and translate parent offsets to sub-box space.
  wait_all_mpi_requests(requests);
  if (ex.recv_slab.bytes() > 0) {
    // Translate parent offsets into received sub-box coordinates and fill boundary halos.
    ex.sync_recv_h2d(enzo::target::FieldGroupIndex::kGravMass);
    std::vector<Pgm1Desc> r_descs;
    std::vector<std::int32_t> r_toffs;
    r_toffs.push_back(0);
    for (const auto &kv : recv_by_peer) {
      for (const RemoteParentBoxRecv &rr : kv.second) {
        const int gdim0 = rr.child->GravitatingMassFieldDimension[0];
        const int gdim1 = rr.child->GravitatingMassFieldDimension[1];
        const int gdim2 = rr.child->GravitatingMassFieldDimension[2];
        const int total = gdim0 * gdim1 * gdim2;
        Pgm1Desc d{};
        d.d_dst = rr.child->GetDeviceGravitatingMassField();
        d.d_src = ex.recv_slab.device_ptr() + rr.buf_off;
        d.gdim0 = gdim0;
        d.gdim1 = gdim1;
        d.gdim2 = gdim2;
        d.gplane = gdim0 * gdim1;
        d.total = total;
        d.pdim0 = rr.ptdim[0];
        d.pdim1 = rr.ptdim[1];
        d.ex0 = rr.ex[0];
        d.ex1 = rr.ex[1];
        d.ex2 = rr.ex[2];
        d.ex0_hi = gdim0 - rr.ex[0];
        d.ex1_hi = gdim1 - rr.ex[1];
        d.ex2_hi = gdim2 - rr.ex[2];
        d.po0 = rr.po[0] - rr.pstart[0] * rr.ref[0];
        d.po1 = rr.po[1] - rr.pstart[1] * rr.ref[1];
        d.po2 = rr.po[2] - rr.pstart[2] * rr.ref[2];
        d.r0 = rr.ref[0];
        d.r1 = rr.ref[1];
        d.r2 = rr.ref[2];
        d.comov_off = comov_off;
        d.copy_parent = 1;
        r_descs.push_back(d);
        append_tile_offset(r_toffs, static_cast<std::int32_t>(total));
      }
    }
    launch_pgm1_kernel(r_descs, r_toffs);
  }
#else
  launch_pgm1_kernel(h_descs, h_toffs);
#endif
  return true;
}

// Batched GPU/hybrid PrepareGMF2a stage accumulating self and descendant baryon density,
// periodic sibling particle-mass overlaps, and the comoving mean-density subtraction onto
// each grid's GMF at epoch t + When * dtFixed. Returns false for CPU fallback when GPU is
// inactive, shearing boundaries or QuantumPressure are enabled, comoving GravitationalConstant
// != 1, or any processed grid or descendant is non-3D.
//
// Physics & discretization: Direct and descendant deposits use NGP coarsening weighted by
// inverse refinement volume (averaging rho and rho_old when RK2SecondStepBaryonDeposit == 1)
// while skipping cells covered by child sub-boxes. Self deposits with active advection
// (HydroMethod >= 3, non-RK2 second pass) or non-unit alignment run two-pass CIC drift via
// run_self_drift_kernel using dt = (TimeMidStep - src->Time) / a. Comoving runs subtract
// avg_dens = 1 (0 for ProblemTypes 50, 60, and 61).
//
// Algorithm steps:
//   Step 1: Validate preconditions, descendant ranks, and reset thread-local scratch buffers.
//   Step 2: Pre-stage local GMF/PMF slabs and define geometry and deposit descriptor builders.
//   Step 3: Traverse grids and descendants to queue baryon, drift, sibling, and comoving work.
//   Step 4: Optionally run OpenMP parallel sibling overlap discovery into per-thread lists.
//   Step 5: Deposit/pack and post async MPI exchanges for cross-rank baryons and siblings.
//   Step 6: Coalesce descriptor H2D upload and launch local baryon, drift, and overlap kernels.
//   Step 7: Wait on MPI receives, apply remote additions, and subtract comoving mean density.
//
// Residency & invariants: Baryons, old baryons, and PMF are kReadOnly; target GMF is
// kReadWrite. Thread-local vectors reuse capacity, parallel OpenMP discovery (ng >= 32)
// merges per-thread outputs in ascending tid order for determinism, and drift scratch slices
// are padded with align_up_elements.
bool enzo::level::LevelPipeline::PrepareGMF2aLevelDevice(HierarchyEntry *Grids[], int StartGrid,
                                                         int EndGrid, SiblingGridList SiblingList[],
                                                         TopGridData *MetaData, int level,
                                                         FLOAT When) {
  if (!enzo::target::gpu_active() || Grids == NULL || SiblingList == NULL || MetaData == NULL ||
      EndGrid <= StartGrid) {
    return false;
  }
  if (ShearingBoundaryDirection != -1 || QuantumPressure != 0) {
    return false;
  }
  if (ComovingCoordinates && GravitationalConstant != 1) {
    return false;
  }

  // Step 0: Check single-rank persistent VRAM epoch cache:
  //   - Level-only sibling PMF overlaps + comoving subtract are keyed by GetLevelSiblingEpoch(level)
  //     so finer-level rebuilds never invalidate them (eliminates periodic sibling discovery & H2D).
  //   - On leaf levels (no descendants), self baryon deposits are also cached in the same VRAM slab.
  const int ng = EndGrid - StartGrid;
  const int dev = enzo::target::target_device();
  const Real avg_dens =
      (ProblemType == 50 || ProblemType == 60 || ProblemType == 61) ? Real(0.0) : Real(1.0);
  const bool can_cache = (NumberOfProcessors <= 1 && StartGrid == 0 && ng > 0 &&
                          !SelfGravityGasOff && RK2SecondStepBaryonDeposit == 0 &&
                          HydroMethod < 3);
  int cache_slot = -1;
  bool sib_comov_hit = false;
  std::uint64_t sib_sig_cur = 0;
  const std::uint64_t cur_lvl_epoch = GetLevelSiblingEpoch(level);
  const std::uint64_t cur_hier_epoch = GetHierarchySiblingEpoch();
  if (can_cache) {
    const grid *fg = Grids[0]->GridData;
    std::uint64_t h = 0xcbf29ce484222325ull;
    for (int g1 = 0; g1 < ng; ++g1) {
      h ^= static_cast<std::uint64_t>(SiblingList[g1].NumberOfSiblings) + 0x9e3779b97f4a7c15ull +
           (h << 6) + (h >> 2);
      h ^= reinterpret_cast<std::uintptr_t>(SiblingList[g1].GridList) + 0x9e3779b97f4a7c15ull +
           (h << 6) + (h >> 2);
    }
    sib_sig_cur = h;
    std::uint64_t oldest = ~std::uint64_t(0);
    int evict = 0;
    for (int si = 0; si < kPdfLevelCacheSlots; ++si) {
      const Pgm2aLevelCache &cand = g_pgm2a_cache[si];
      if (!cand.valid) {
        evict = si;
        oldest = 0;
      } else if (cand.last_use < oldest) {
        oldest = cand.last_use;
        evict = si;
      }
      if (cand.valid && cand.dev == dev && cand.level == level && cand.ng == ng &&
          cand.first_grid == fg && cand.lvl_epoch == cur_lvl_epoch &&
          cand.sib_sig == sib_sig_cur && cand.avg_dens == avg_dens) {
        cache_slot = si;
        break;
      }
    }
    if (cache_slot < 0) {
      cache_slot = evict;
    }
    Pgm2aLevelCache &c = g_pgm2a_cache[cache_slot];
    if (c.valid && c.dev == dev && c.level == level && c.ng == ng && c.first_grid == fg &&
        c.lvl_epoch == cur_lvl_epoch && c.sib_sig == sib_sig_cur && c.avg_dens == avg_dens) {
      bool hit_sc = true;
      bool hit_leaf_bary = (c.leaf_bary_cached && c.hier_epoch == cur_hier_epoch);
      for (int i = 0; i < ng; ++i) {
        HierarchyEntry *he = Grids[i];
        grid *g = he->GridData;
        const std::size_t iu = static_cast<std::size_t>(i);
        if (g != c.grids[iu] || g->ProcessorNumber != MyProcessorNumber ||
            g->GravitatingMassFieldCellSize <= FLOAT(0.0) ||
            g->GravitatingMassFieldParticlesCellSize <= FLOAT(0.0) ||
            g->GetDeviceGravitatingMassField() != c.gmf_ptrs[iu] ||
            g->GetDeviceGravitatingMassFieldParticles() != c.pmf_ptrs[iu] ||
            !g->GetDeviceState().is_device_valid(
                enzo::target::FieldGroupIndex::kGravMassParticles)) {
          hit_sc = false;
          hit_leaf_bary = false;
          break;
        }
        if (hit_leaf_bary &&
            (he->NextGridNextLevel != NULL || g->GetDeviceBaryonSlab() != c.bary_ptrs[iu] ||
             !g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons))) {
          hit_leaf_bary = false;
        }
      }
      if (hit_sc) {
        c.last_use = ++g_pgm2a_lru;
        sib_comov_hit = true;
        if (hit_leaf_bary) {
          for (int i = 0; i < ng; ++i) {
            Grids[i]->GridData->RequireOnDevice(enzo::target::kGravMass,
                                                enzo::target::AccessMode::kReadWrite);
          }
          if (c.n_bdeps > 0 && c.b_total_tiles > 0) {
            run_baryon_dep_kernel_device(c.d_bdeps, c.d_btoffs, c.n_bdeps, c.b_total_tiles,
                                         c.d_boxes);
          }
          if (c.n_ovl > 0 && c.o_total_tiles > 0) {
            launch_local_overlap_boxes_device(c.d_ovl, c.d_otoffs, c.n_ovl, c.o_total_tiles,
                                              /*overwrite=*/false);
          }
          if (c.n_comov > 0 && c.c_total_tiles > 0 && avg_dens != Real(0.0)) {
            const ComovSubDesc *d_cm = c.d_comov;
            for_each_tile_offsets_batch<256>(
                c.d_ctoffs, c.n_comov, c.c_total_tiles,
                [d_cm, avg_dens](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
                  const ComovSubDesc cd = d_cm[desc_idx];
                  const int idx = static_cast<int>(idx_i32);
                  if (idx < cd.size) {
                    cd.d_gmf[idx] -= avg_dens;
                  }
                });
          }
          return true;
        }
      }
    }
  }

  // Step 1: Validate 3D rank across level grids and all gas-bearing descendants.
  std::vector<HierarchyEntry *> stack;
  stack.reserve(128);
  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    if (he->GridData->GridRank != 3) {
      return false;
    }
    if (!SelfGravityGasOff && he->NextGridNextLevel != NULL) {
      stack.push_back(he->NextGridNextLevel);
      while (!stack.empty()) {
        HierarchyEntry *desc = stack.back();
        stack.pop_back();
        if (desc->GridData->GridRank != 3) {
          return false;
        }
        if (desc->NextGridThisLevel != NULL)
          stack.push_back(desc->NextGridThisLevel);
        if (desc->NextGridNextLevel != NULL)
          stack.push_back(desc->NextGridNextLevel);
      }
    }
  }

  // Reset reusable thread-local descriptor, tile-offset, and sub-box mask buffers.
  static thread_local std::vector<BaryDepDesc> h_bdeps;
  static thread_local std::vector<std::int32_t> h_btoffs;
#ifdef USE_MPI
  static thread_local std::vector<BaryDepDesc> h_send_bdeps;
  static thread_local std::vector<std::int32_t> h_send_btoffs;
#endif
  static thread_local std::vector<SelfDriftDepDesc> h_drifts;
  static thread_local std::vector<enzo::batch::BatchTile> h_dtiles_act;
  static thread_local std::vector<enzo::batch::BatchTile> h_dtiles_reg;
  static thread_local std::vector<std::size_t> drift_temp_offs;
  std::size_t drift_temp_elems = 0;
  static thread_local std::vector<SubCoverBox> h_boxes;
  static thread_local std::vector<GravOverlapBoxDesc> h_ovl;
  static thread_local std::vector<std::int32_t> h_otoffs;
  static thread_local std::vector<ComovSubDesc> h_comov;
  static thread_local std::vector<std::int32_t> h_ctoffs;

  h_bdeps.clear();
  h_btoffs.clear();
  h_btoffs.push_back(0);
#ifdef USE_MPI
  h_send_bdeps.clear();
  h_send_btoffs.clear();
  h_send_btoffs.push_back(0);
#endif
  h_drifts.clear();
  h_dtiles_act.clear();
  h_dtiles_reg.clear();
  drift_temp_offs.clear();
  h_boxes.clear();
  h_ovl.clear();
  h_otoffs.clear();
  h_otoffs.push_back(0);
  h_comov.clear();
  h_ctoffs.clear();
  h_ctoffs.push_back(0);

  h_bdeps.reserve(static_cast<std::size_t>(ng) * 4);
  h_btoffs.reserve(static_cast<std::size_t>(ng) * 4 + 1);
  h_ovl.reserve(static_cast<std::size_t>(ng) * 6);
  h_otoffs.reserve(static_cast<std::size_t>(ng) * 6 + 1);
  h_comov.reserve(static_cast<std::size_t>(ng));
  h_ctoffs.reserve(static_cast<std::size_t>(ng) + 1);

  // Step 2: Pre-stage local GMF/PMF slabs and cache baryon field indices across grids.
  int cached_dens_num = -1;
  int cached_vel1_num = -1, cached_vel2_num = -1, cached_vel3_num = -1;
  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    grid *cur = Grids[g1]->GridData;
    if (cur->ProcessorNumber == MyProcessorNumber) {
      if (cur->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassField(RefineBy);
      }
      if (cur->GravitatingMassFieldParticlesCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassFieldParticles(RefineBy);
      }
      cur->RequireOnDevice(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
    }
  }

  // Record active child sub-boxes covering `src` to prevent double-deposition of parent cells.
  auto record_cover_boxes = [&](HierarchyEntry *src_he, grid *src, int &box_start, int &box_end) {
    box_start = static_cast<int>(h_boxes.size());
    for (HierarchyEntry *sub_he = src_he->NextGridNextLevel; sub_he != NULL;
         sub_he = sub_he->NextGridThisLevel) {
      grid *sub = sub_he->GridData;
      SubCoverBox box{};
      bool ov = true;
      for (int dim = 0; dim < 3; ++dim) {
        if (sub->GridRightEdge[dim] <= src->GridLeftEdge[dim] ||
            sub->GridLeftEdge[dim] >= src->GridRightEdge[dim]) {
          ov = false;
          break;
        }
        int lo =
            enzo::nint((sub->GridLeftEdge[dim] - src->GridLeftEdge[dim]) / src->CellWidth[dim][0]) +
            src->GridStartIndex[dim];
        int hi = enzo::nint((sub->GridRightEdge[dim] - src->GridLeftEdge[dim]) /
                            src->CellWidth[dim][0]) +
                 src->GridStartIndex[dim] - 1;
        lo = enzo::max(lo, src->GridStartIndex[dim]);
        hi = enzo::min(hi, src->GridEndIndex[dim]);
        if (hi < lo) {
          ov = false;
          break;
        }
        if (dim == 0) {
          box.lo0 = lo;
          box.hi0 = hi;
        } else if (dim == 1) {
          box.lo1 = lo;
          box.hi1 = hi;
        } else {
          box.lo2 = lo;
          box.hi2 = hi;
        }
      }
      if (ov) {
        h_boxes.push_back(box);
      }
    }
    box_end = static_cast<int>(h_boxes.size());
    if (box_end - box_start > 8) {
      std::sort(h_boxes.begin() + box_start, h_boxes.begin() + box_end,
                [](const SubCoverBox &a, const SubCoverBox &b) noexcept {
                  return a.lo2 < b.lo2;
                });
      int run_max = h_boxes[static_cast<std::size_t>(box_start)].hi2;
      h_boxes[static_cast<std::size_t>(box_start)].max_hi2_prefix = run_max;
      for (int bi = box_start + 1; bi < box_end; ++bi) {
        if (h_boxes[static_cast<std::size_t>(bi)].hi2 > run_max) {
          run_max = h_boxes[static_cast<std::size_t>(bi)].hi2;
        }
        h_boxes[static_cast<std::size_t>(bi)].max_hi2_prefix = run_max;
      }
    }
  };

  // Compute target GMF offset, fractional start, and padded deposit region bounds for `src`.
  auto compute_bary_geom = [&](grid *src, grid *target, bool is_self, int Refinement[MAX_DIMENSION],
                               int GridOffset[3], Real GridStart[3], int RegionDim[3]) -> bool {
    if (target->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
      if (target->InitializeGravitatingMassField(RefineBy) == FAIL) {
        return false;
      }
    }
    target->ComputeRefinementFactors(src, Refinement);
    for (int dim = 0; dim < 3; ++dim) {
      GridOffset[dim] =
          enzo::nint((src->GridLeftEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                     target->GravitatingMassFieldCellSize) -
          1;
      if (is_self) {
        GridOffset[dim] = enzo::max(
            GridOffset[dim],
            enzo::nint((target->GridLeftEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                       target->GravitatingMassFieldCellSize));
      }
      GridStart[dim] = (src->GridLeftEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                           target->GravitatingMassFieldCellSize -
                       Real(GridOffset[dim]);
      int GridOffsetEnd =
          enzo::nint((src->GridRightEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                     target->GravitatingMassFieldCellSize);
      if (is_self) {
        GridOffsetEnd = enzo::min(
            GridOffsetEnd,
            enzo::nint((target->GridRightEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                       target->GravitatingMassFieldCellSize) -
                1);
      }
      RegionDim[dim] = GridOffsetEnd - GridOffset[dim] + 1;
      if ((!is_self && GridOffset[dim] < 0) || RegionDim[dim] < 2) {
        return false;
      }
    }
    return true;
  };

  // Enqueue either a 1:1/NGP BaryDepDesc or two-pass CIC SelfDriftDepDesc for `src_he -> target`.
  auto add_baryon_dep = [&](HierarchyEntry *src_he, grid *target, bool is_self,
                            Real *d_dst_override, const int *go_override, const int *gdim_override,
                            std::vector<BaryDepDesc> &out_descs,
                            std::vector<std::int32_t> &out_toffs) {
    grid *src = src_he->GridData;
    if (src->NumberOfBaryonFields <= 0) {
      return;
    }
    int DensNum = cached_dens_num;
    int Vel1Num = cached_vel1_num, Vel2Num = cached_vel2_num, Vel3Num = cached_vel3_num;
    if (DensNum < 0 || DensNum >= src->NumberOfBaryonFields || src->FieldType[DensNum] != Density ||
        (HydroMethod >= 3 && (Vel1Num < 0 || Vel1Num >= src->NumberOfBaryonFields ||
                              src->FieldType[Vel1Num] != Velocity1))) {
      int GENum = 0, TENum = 0;
      if (src->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
              FAIL ||
          DensNum < 0) {
        ENZO_FAIL("PrepareGMF2aLevelDevice: failed IdentifyPhysicalQuantities.\n");
      }
      cached_dens_num = DensNum;
      cached_vel1_num = Vel1Num;
      cached_vel2_num = Vel2Num;
      cached_vel3_num = Vel3Num;
    }

    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    int GridOffset[3] = {0, 0, 0};
    int RegionDim[3] = {1, 1, 1};
    Real GridStart[3] = {0, 0, 0};
    if (!compute_bary_geom(src, target, is_self, Refinement, GridOffset, GridStart, RegionDim)) {
      ENZO_FAIL("PrepareGMF2aLevelDevice: invalid baryon deposit geometry.\n");
    }

    // Compute target-epoch midpoint drift dt = (TimeMidStep - src->Time) / a for self grids.
    const FLOAT TimeMidStep = target->Time + When * target->dtFixed;
    Real dt = Real(0.0);
    if (is_self && HydroMethod >= 3 && RK2SecondStepBaryonDeposit == 0) {
      FLOAT a = 1.0, dadt = 0.0;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(0.5 * (src->Time + TimeMidStep), &a, &dadt) == FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
        }
      }
      dt = static_cast<Real>((TimeMidStep - src->Time) / a);
    }

    const bool use_old = (RK2SecondStepBaryonDeposit == 1 && src->OldBaryonField[DensNum] != NULL);
    src->RequireOnDevice(
        enzo::target::kBaryons | (use_old ? enzo::target::kOldBaryons : enzo::target::kNone),
        enzo::target::AccessMode::kReadOnly);
    const Real *d_bslab = src->GetDeviceBaryonSlab();
    const std::size_t fstride = static_cast<std::size_t>(src->GetBaryonFieldStride());
    Real *d_gmf =
        (d_dst_override != nullptr) ? d_dst_override : target->GetDeviceGravitatingMassField();
    if (d_bslab == nullptr || d_gmf == nullptr) {
      ENZO_FAIL("PrepareGMF2aLevelDevice: null device slab pointer.\n");
    }

    int box_start = 0, box_end = 0;
    record_cover_boxes(src_he, src, box_start, box_end);

    const bool simple_self =
        (is_self && dt == Real(0.0) && Refinement[0] == 1 && Refinement[1] == 1 &&
         Refinement[2] == 1 && enzo::abs(GridStart[0]) < Real(1e-5) &&
         enzo::abs(GridStart[1]) < Real(1e-5) && enzo::abs(GridStart[2]) < Real(1e-5));
    const Real *d_rho = d_bslab + static_cast<std::size_t>(DensNum) * fstride;

    // Stage self-drift CIC descriptor (4*rsize temp slice) when velocity advection is active.
    if (is_self && !simple_self) {
      const int rplane = RegionDim[0] * RegionDim[1];
      const int rsize = rplane * RegionDim[2];
      SelfDriftDepDesc sd{};
      sd.g = make_bary_dep_base_geom(src, target, d_rho, d_gmf, GridOffset, GridStart, RegionDim,
                                     Refinement, /*go_override=*/nullptr, /*gdim_override=*/nullptr,
                                     box_start, box_end, Real(-0.5));
      sd.d_vx = d_bslab + static_cast<std::size_t>(Vel1Num) * fstride;
      sd.d_vy = d_bslab + static_cast<std::size_t>(Vel2Num) * fstride;
      sd.d_vz = d_bslab + static_cast<std::size_t>(Vel3Num) * fstride;
      sd.d_temp = nullptr;
      sd.rplane = rplane;
      sd.rsize = rsize;
      sd.coef1 = dt / static_cast<Real>(src->CellWidth[0][0]) * sd.g.fact1;
      sd.coef2 = dt / static_cast<Real>(src->CellWidth[1][0]) * sd.g.fact2;
      sd.coef3 = dt / static_cast<Real>(src->CellWidth[2][0]) * sd.g.fact3;
      sd.edge1 = static_cast<Real>(RegionDim[0]) - Real(0.5001);
      sd.edge2 = static_cast<Real>(RegionDim[1]) - Real(0.5001);
      sd.edge3 = static_cast<Real>(RegionDim[2]) - Real(0.5001);
      sd.is_zeus = (HydroMethod == Zeus_Hydro) ? 1 : 0;
      const int di = static_cast<int>(h_drifts.size());
      h_drifts.push_back(sd);
      drift_temp_offs.push_back(drift_temp_elems);
      drift_temp_elems +=
          enzo::target::align_up_elements(static_cast<std::size_t>(4 * rsize), sizeof(Real));
      enzo::batch::append_batch_tiles(h_dtiles_act, static_cast<std::int32_t>(di),
                                      static_cast<std::int32_t>(sd.g.nact));
      enzo::batch::append_batch_tiles(h_dtiles_reg, static_cast<std::int32_t>(di),
                                      static_cast<std::int32_t>(rsize));
      return;
    }

    // Stage direct 1:1 self or NGP-coarsened descendant baryon deposit descriptor.
    BaryDepDesc bd{};
    bd.g = make_bary_dep_base_geom(src, target, d_rho, d_gmf, GridOffset, GridStart, RegionDim,
                                   Refinement, go_override, gdim_override, box_start, box_end,
                                   Real(0.0));
    bd.d_rho_old = use_old ? (src->GetDeviceOldBaryonSlab() +
                              static_cast<std::size_t>(DensNum) *
                                  static_cast<std::size_t>(src->GetOldBaryonFieldStride()))
                           : d_rho;
    bd.is_self_simple = simple_self ? 1 : 0;
    bd.use_old = use_old ? 1 : 0;

    out_descs.push_back(bd);
    append_tile_offset(out_toffs, static_cast<std::int32_t>(bd.g.nact));
  };

#ifdef USE_MPI
  struct RawBaryRemote {
    HierarchyEntry *src_he = nullptr;
    grid *target = nullptr;
    int GridOffset[3] = {0, 0, 0};
    int RegionDim[3] = {1, 1, 1};
    std::size_t elems = 0;
  };
  std::map<int, std::vector<RawBaryRemote>> bary_send_by_peer;
  std::map<int, std::vector<RawBaryRemote>> bary_recv_by_peer;
  std::map<int, std::vector<RemoteOverlapSubBox>> sib_send_by_peer;
  std::map<int, std::vector<RemoteOverlapSubBox>> sib_recv_by_peer;
  auto *sib_send_ptr = &sib_send_by_peer;
  auto *sib_recv_ptr = &sib_recv_by_peer;
#else
  std::map<int, std::vector<RemoteOverlapSubBox>> *sib_send_ptr = nullptr;
  std::map<int, std::vector<RemoteOverlapSubBox>> *sib_recv_ptr = nullptr;
#endif

  // Step 3: Collect local and remote baryon deposits, sibling PMF overlaps, and comoving list.
  const bool par_sib = (!sib_comov_hit && ng >= 32);
  bool any_descendant = false;

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *cur = he->GridData;
    const int p1 = cur->ProcessorNumber;
    Real *d_dst_gmf = nullptr;
    if (p1 == MyProcessorNumber) {
      cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
      d_dst_gmf = cur->GetDeviceGravitatingMassField();
      if (d_dst_gmf == nullptr) {
        ENZO_FAIL("PrepareGMF2aLevelDevice: null destination GMF slab.\n");
      }
      if (par_sib && cur->GetDeviceGravitatingMassFieldParticles() == nullptr) {
        cur->RequireOnDevice(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
      }
    }
    if (par_sib) {
      // Pre-initialize GMF/PMF metadata and device slabs before concurrent sibling discovery.
      if (cur->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassField(RefineBy);
      }
      if (cur->GravitatingMassFieldParticlesCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassFieldParticles(RefineBy);
      }
      for (int s = 0; s < SiblingList[g1].NumberOfSiblings; ++s) {
        grid *sg = SiblingList[g1].GridList[s];
        if (sg == nullptr) {
          continue;
        }
        if (sg->ProcessorNumber == MyProcessorNumber &&
            sg->GetDeviceGravitatingMassFieldParticles() == nullptr) {
          sg->RequireOnDevice(enzo::target::kGravMassParticles,
                              enzo::target::AccessMode::kReadOnly);
        }
        if (sg->GravitatingMassFieldParticlesCellSize <= FLOAT(0.0)) {
          sg->InitializeGravitatingMassFieldParticles(RefineBy);
        }
      }
    }

    if (!SelfGravityGasOff) {
      // Queue self baryon deposit and DFS-traverse all descendant subgrids (local or cross-rank).
      if (p1 == MyProcessorNumber) {
        add_baryon_dep(he, cur, true, nullptr, nullptr, nullptr, h_bdeps, h_btoffs);
      }
      if (he->NextGridNextLevel != NULL) {
        any_descendant = true;
        stack.push_back(he->NextGridNextLevel);
        while (!stack.empty()) {
          HierarchyEntry *desc = stack.back();
          stack.pop_back();
          grid *dg = desc->GridData;
          const int dp = dg->ProcessorNumber;
          if (dp == p1) {
            if (p1 == MyProcessorNumber) {
              add_baryon_dep(desc, cur, false, nullptr, nullptr, nullptr, h_bdeps, h_btoffs);
            }
          } else if (dg->NumberOfBaryonFields > 0 &&
                     (dp == MyProcessorNumber || p1 == MyProcessorNumber)) {
#ifdef USE_MPI
            int Ref[MAX_DIMENSION] = {1, 1, 1};
            int GOff[3] = {0, 0, 0};
            int RDim[3] = {1, 1, 1};
            Real GStart[3] = {0, 0, 0};
            if (!compute_bary_geom(dg, cur, false, Ref, GOff, GStart, RDim)) {
              ENZO_FAIL("PrepareGMF2aLevelDevice: invalid remote baryon deposit geometry.\n");
            }
            const std::size_t elems = static_cast<std::size_t>(RDim[0]) *
                                      static_cast<std::size_t>(RDim[1]) *
                                      static_cast<std::size_t>(RDim[2]);
            const RawBaryRemote rb{
                desc, cur, {GOff[0], GOff[1], GOff[2]}, {RDim[0], RDim[1], RDim[2]}, elems};
            if (dp == MyProcessorNumber) {
              bary_send_by_peer[p1].push_back(rb);
            } else {
              bary_recv_by_peer[dp].push_back(rb);
            }
#endif
          }
          if (desc->NextGridThisLevel != NULL)
            stack.push_back(desc->NextGridThisLevel);
          if (desc->NextGridNextLevel != NULL)
            stack.push_back(desc->NextGridNextLevel);
        }
      }
    }

    if (!sib_comov_hit && !par_sib) {
      // Serial fallback for small grid counts: discover sibling PMF overlaps inline.
      discover_sibling_pmf_overlaps_for_grid(cur, d_dst_gmf, SiblingList[g1], MetaData,
                                             /*allow_init_and_remote=*/true, h_ovl, &h_otoffs,
                                             sib_send_ptr, sib_recv_ptr);
    }

    if (!sib_comov_hit && ComovingCoordinates && p1 == MyProcessorNumber) {
      const int gsize = cur->GravitatingMassFieldDimension[0] *
                        cur->GravitatingMassFieldDimension[1] *
                        cur->GravitatingMassFieldDimension[2];
      h_comov.push_back({d_dst_gmf, gsize});
      append_tile_offset(h_ctoffs, static_cast<std::int32_t>(gsize));
    }
  }

  // Step 4: Parallel sibling PMF overlap discovery merged in ascending thread order.
  if (par_sib) {
    const int n_thr = enzo_omp::max_threads();
    std::vector<std::vector<GravOverlapBoxDesc>> t_ovls(static_cast<std::size_t>(n_thr));
#ifdef USE_MPI
    std::vector<std::map<int, std::vector<RemoteOverlapSubBox>>> t_send(
        static_cast<std::size_t>(n_thr));
    std::vector<std::map<int, std::vector<RemoteOverlapSubBox>>> t_recv(
        static_cast<std::size_t>(n_thr));
#endif
#ifdef _OPENMP
#pragma omp parallel num_threads(n_thr)
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
#else
      const int tid = 0;
#endif
      auto &my_ovl = t_ovls[static_cast<std::size_t>(tid)];
      my_ovl.reserve(static_cast<std::size_t>(ng / n_thr + 1) * 8u);
#ifdef USE_MPI
      auto *my_send = &t_send[static_cast<std::size_t>(tid)];
      auto *my_recv = &t_recv[static_cast<std::size_t>(tid)];
#else
      std::map<int, std::vector<RemoteOverlapSubBox>> *my_send = nullptr;
      std::map<int, std::vector<RemoteOverlapSubBox>> *my_recv = nullptr;
#endif
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
        grid *cur = Grids[g1]->GridData;
        Real *d_dst = (cur->ProcessorNumber == MyProcessorNumber)
                          ? cur->GetDeviceGravitatingMassField()
                          : nullptr;
        discover_sibling_pmf_overlaps_for_grid(cur, d_dst, SiblingList[g1], MetaData,
                                               /*allow_init_and_remote=*/false, my_ovl,
                                               /*local_toffs_out=*/nullptr, my_send, my_recv);
      }
    }
    // Merge thread-local local overlap descriptors and cross-rank peer bins deterministically.
    std::size_t tot_ovl = 0;
    for (const auto &v : t_ovls) {
      tot_ovl += v.size();
    }
    h_ovl.reserve(tot_ovl);
    h_otoffs.reserve(tot_ovl + 1u);
    for (int t = 0; t < n_thr; ++t) {
      for (const GravOverlapBoxDesc &od : t_ovls[static_cast<std::size_t>(t)]) {
        h_ovl.push_back(od);
        append_tile_offset(h_otoffs, static_cast<std::int32_t>(od.total));
      }
#ifdef USE_MPI
      for (const auto &kv : t_send[static_cast<std::size_t>(t)]) {
        auto &dst_vec = sib_send_by_peer[kv.first];
        dst_vec.insert(dst_vec.end(), kv.second.begin(), kv.second.end());
      }
      for (const auto &kv : t_recv[static_cast<std::size_t>(t)]) {
        auto &dst_vec = sib_recv_by_peer[kv.first];
        dst_vec.insert(dst_vec.end(), kv.second.begin(), kv.second.end());
      }
#endif
    }
  }

#ifdef USE_MPI
  // Step 5: Build and post async MPI exchanges for cross-rank baryons and sibling PMF boxes.
  CrossRankSubBoxExchange bary_ex;
  for (const auto &kv : bary_send_by_peer) {
    const std::size_t off = bary_ex.total_send;
    for (const RawBaryRemote &rb : kv.second) {
      bary_ex.total_send += rb.elems;
    }
    bary_ex.send_spans.push_back({kv.first, off, bary_ex.total_send - off});
  }
  for (const auto &kv : bary_recv_by_peer) {
    const std::size_t off = bary_ex.total_recv;
    for (const RawBaryRemote &rb : kv.second) {
      bary_ex.append_recv_add(
          make_subbox_add_desc(rb.target->GetDeviceGravitatingMassField(),
                               rb.target->GravitatingMassFieldDimension[0],
                               rb.target->GravitatingMassFieldDimension[1], rb.GridOffset[0],
                               rb.GridOffset[1], rb.GridOffset[2], rb.RegionDim[0], rb.RegionDim[1],
                               rb.RegionDim[2], bary_ex.total_recv),
          rb.elems);
    }
    bary_ex.recv_spans.push_back({kv.first, off, bary_ex.total_recv - off});
  }
  bary_ex.allocate_slabs();

  // Deposit remote-bound descendant baryons into zeroed device send slab before D2H + MPI.
  std::vector<MPI_Request> requests;
  if (bary_ex.total_send > 0) {
    enzo::device_pool::zero_device_slab(bary_ex.send_slab.device_ptr(), bary_ex.send_slab.bytes());
    const int zero_go[3] = {0, 0, 0};
    std::size_t off = 0;
    for (const auto &kv : bary_send_by_peer) {
      for (const RawBaryRemote &rb : kv.second) {
        add_baryon_dep(rb.src_he, rb.target, false, bary_ex.send_slab.device_ptr() + off, zero_go,
                       rb.RegionDim, h_send_bdeps, h_send_btoffs);
        off += rb.elems;
      }
    }
    run_baryon_dep_kernel(h_send_bdeps, h_send_btoffs, h_boxes);
    bary_ex.send_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kGravMass);
  }
  bary_ex.post_mpi_async(enzo::mpi::Tag::kPrepareGmf2aBaryon, requests);

  CrossRankSubBoxExchange sib_ex;
  build_overlap_subbox_exchange(sib_send_by_peer, sib_recv_by_peer, /*src_is_particles=*/true,
                                sib_ex);
  sib_ex.pack_and_post_async(enzo::target::FieldGroupIndex::kGravMassParticles,
                             enzo::mpi::Tag::kPrepareGmf2aSibling, requests);
#endif

  // Step 6: Coalesce local baryon deposits, sibling particle-mass overlaps, and
  // ComovingGravitySourceTerm descriptors + compact tile offsets into a single H2D upload
  // (or reuse persistent VRAM cache for level-only sibling+comov, plus leaf-level baryons).
  const bool run_bary = (!h_bdeps.empty() && h_btoffs.back() > 0);
  const bool run_ovl = (!h_ovl.empty() && h_otoffs.back() > 0);
  const bool run_comov = (!h_comov.empty() && h_ctoffs.back() > 0 && avg_dens != Real(0.0));

  if (sib_comov_hit && cache_slot >= 0) {
    // Fast hybrid hit: upload ONLY dynamic baryon deposits via pooled StagingPack, then fire
    // cached VRAM sibling-PMF overlap and comoving subtract kernels with 0 extra H2D!
    if (run_bary) {
      enzo::staging::StagingPack bpack;
      const auto [s_bd, s_bt, s_bx] = bpack.upload_all(
          0, enzo::target::FieldGroupIndex::kCount, h_bdeps, h_btoffs, non_empty_cover_boxes(h_boxes));
      run_baryon_dep_kernel_device(bpack.device_ptr(s_bd), bpack.device_ptr(s_bt),
                                   static_cast<std::int32_t>(h_bdeps.size()), h_btoffs.back(),
                                   bpack.device_ptr(s_bx));
    }
    const Pgm2aLevelCache &c = g_pgm2a_cache[cache_slot];
    if (c.n_ovl > 0 && c.o_total_tiles > 0) {
      launch_local_overlap_boxes_device(c.d_ovl, c.d_otoffs, c.n_ovl, c.o_total_tiles,
                                        /*overwrite=*/false);
    }
    if (c.n_comov > 0 && c.c_total_tiles > 0 && avg_dens != Real(0.0)) {
      const ComovSubDesc *d_cm = c.d_comov;
      for_each_tile_offsets_batch<256>(
          c.d_ctoffs, c.n_comov, c.c_total_tiles,
          [d_cm, avg_dens](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
            const ComovSubDesc cd = d_cm[desc_idx];
            const int idx = static_cast<int>(idx_i32);
            if (idx < cd.size) {
              cd.d_gmf[idx] -= avg_dens;
            }
          });
    }
    return true;
  }

  if (can_cache && cache_slot >= 0 && h_drifts.empty()) {
    const bool cache_leaf_bary = (!any_descendant && run_bary);
    Pgm2aLevelCache &c = g_pgm2a_cache[cache_slot];
    if (c.d_slab != nullptr) {
      enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
      c.d_slab = nullptr;
      c.slab_bytes = 0;
    }
    c.valid = true;
    c.dev = dev;
    c.level = level;
    c.ng = ng;
    c.first_grid = Grids[0]->GridData;
    c.lvl_epoch = cur_lvl_epoch;
    c.hier_epoch = cur_hier_epoch;
    c.sib_sig = sib_sig_cur;
    c.avg_dens = avg_dens;
    c.leaf_bary_cached = cache_leaf_bary;
    c.last_use = ++g_pgm2a_lru;
    c.n_bdeps = cache_leaf_bary ? static_cast<std::int32_t>(h_bdeps.size()) : 0;
    c.b_total_tiles = cache_leaf_bary ? h_btoffs.back() : 0;
    c.n_ovl = run_ovl ? static_cast<std::int32_t>(h_ovl.size()) : 0;
    c.o_total_tiles = run_ovl ? h_otoffs.back() : 0;
    c.n_comov = run_comov ? static_cast<std::int32_t>(h_comov.size()) : 0;
    c.c_total_tiles = run_comov ? h_ctoffs.back() : 0;
    c.d_bdeps = nullptr;
    c.d_btoffs = nullptr;
    c.d_boxes = nullptr;
    c.d_ovl = nullptr;
    c.d_otoffs = nullptr;
    c.d_comov = nullptr;
    c.d_ctoffs = nullptr;
    c.grids.resize(static_cast<std::size_t>(ng));
    c.gmf_ptrs.resize(static_cast<std::size_t>(ng));
    c.pmf_ptrs.resize(static_cast<std::size_t>(ng));
    c.bary_ptrs.resize(static_cast<std::size_t>(ng));
    for (int i = 0; i < ng; ++i) {
      grid *g = Grids[i]->GridData;
      const std::size_t iu = static_cast<std::size_t>(i);
      c.grids[iu] = g;
      c.gmf_ptrs[iu] = g->GetDeviceGravitatingMassField();
      c.pmf_ptrs[iu] = g->GetDeviceGravitatingMassFieldParticles();
      c.bary_ptrs[iu] = g->GetDeviceBaryonSlab();
    }
    if (cache_leaf_bary || run_ovl || run_comov) {
      enzo::staging::StagingPack spack;
      enzo::staging::Slice<BaryDepDesc> s_bd{};
      enzo::staging::Slice<std::int32_t> s_bt{};
      enzo::staging::Slice<SubCoverBox> s_bx{};
      enzo::staging::Slice<GravOverlapBoxDesc> s_ov{};
      enzo::staging::Slice<std::int32_t> s_ot{};
      enzo::staging::Slice<ComovSubDesc> s_cm{};
      enzo::staging::Slice<std::int32_t> s_ct{};
      if (cache_leaf_bary) {
        s_bd = spack.reserve(h_bdeps);
        s_bt = spack.reserve(h_btoffs);
        s_bx = spack.reserve(non_empty_cover_boxes(h_boxes));
      }
      if (run_ovl) {
        s_ov = spack.reserve(h_ovl);
        s_ot = spack.reserve(h_otoffs);
      }
      if (run_comov) {
        s_cm = spack.reserve(h_comov);
        s_ct = spack.reserve(h_ctoffs);
      }
      spack.allocate();
      if (cache_leaf_bary) {
        spack.copy_in(s_bd, h_bdeps);
        spack.copy_in(s_bt, h_btoffs);
        spack.copy_in(s_bx, non_empty_cover_boxes(h_boxes));
      }
      if (run_ovl) {
        spack.copy_in(s_ov, h_ovl);
        spack.copy_in(s_ot, h_otoffs);
      }
      if (run_comov) {
        spack.copy_in(s_cm, h_comov);
        spack.copy_in(s_ct, h_ctoffs);
      }
      const std::size_t sbytes = spack.total_bytes();
      void *d_raw = enzo::device_pool::alloc_device_slab(sbytes);
      if (enzo::target::unified_memory_compiled()) {
        std::memcpy(d_raw, spack.host_base(), sbytes);
      } else {
        enzo::device_pool::memcpy_h2d(d_raw, spack.host_base(), sbytes, 0,
                                      enzo::target::FieldGroupIndex::kCount);
      }
      auto *db = static_cast<char *>(d_raw);
      c.d_slab = d_raw;
      c.slab_bytes = sbytes;
      if (cache_leaf_bary) {
        c.d_bdeps = reinterpret_cast<const BaryDepDesc *>(db + s_bd.offset);
        c.d_btoffs = reinterpret_cast<const std::int32_t *>(db + s_bt.offset);
        c.d_boxes = reinterpret_cast<const SubCoverBox *>(db + s_bx.offset);
      }
      if (run_ovl) {
        c.d_ovl = reinterpret_cast<const GravOverlapBoxDesc *>(db + s_ov.offset);
        c.d_otoffs = reinterpret_cast<const std::int32_t *>(db + s_ot.offset);
      }
      if (run_comov) {
        c.d_comov = reinterpret_cast<const ComovSubDesc *>(db + s_cm.offset);
        c.d_ctoffs = reinterpret_cast<const std::int32_t *>(db + s_ct.offset);
      }
    }
    if (cache_leaf_bary) {
      run_baryon_dep_kernel_device(c.d_bdeps, c.d_btoffs, c.n_bdeps, c.b_total_tiles, c.d_boxes);
    } else if (run_bary) {
      enzo::staging::StagingPack bpack;
      const auto [s_bd, s_bt, s_bx] = bpack.upload_all(
          0, enzo::target::FieldGroupIndex::kCount, h_bdeps, h_btoffs, non_empty_cover_boxes(h_boxes));
      run_baryon_dep_kernel_device(bpack.device_ptr(s_bd), bpack.device_ptr(s_bt),
                                   static_cast<std::int32_t>(h_bdeps.size()), h_btoffs.back(),
                                   bpack.device_ptr(s_bx));
    }
    if (run_ovl) {
      launch_local_overlap_boxes_device(c.d_ovl, c.d_otoffs, c.n_ovl, c.o_total_tiles,
                                        /*overwrite=*/false);
    }
    if (run_comov) {
      const ComovSubDesc *d_cm = c.d_comov;
      for_each_tile_offsets_batch<256>(
          c.d_ctoffs, c.n_comov, c.c_total_tiles,
          [d_cm, avg_dens](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
            const ComovSubDesc cd = d_cm[desc_idx];
            const int idx = static_cast<int>(idx_i32);
            if (idx < cd.size) {
              cd.d_gmf[idx] -= avg_dens;
            }
          });
    }
    return true;
  }

  static const std::vector<BaryDepDesc> kEmptyBary;
  static const std::vector<std::int32_t> kEmptyToffs;
  static const std::vector<SubCoverBox> kEmptyBoxes;
  static const std::vector<GravOverlapBoxDesc> kEmptyOvl;
  static const std::vector<ComovSubDesc> kEmptyComov;
  enzo::staging::StagingPack main_pack;
  const auto [s_bd, s_bt, s_bx, s_ov, s_ot, s_cm, s_ct] = main_pack.upload_all(
      0, enzo::target::FieldGroupIndex::kCount, run_bary ? h_bdeps : kEmptyBary,
      run_bary ? h_btoffs : kEmptyToffs, run_bary ? non_empty_cover_boxes(h_boxes) : kEmptyBoxes,
      run_ovl ? h_ovl : kEmptyOvl, run_ovl ? h_otoffs : kEmptyToffs,
      run_comov ? h_comov : kEmptyComov, run_comov ? h_ctoffs : kEmptyToffs);

  if (run_bary) {
    run_baryon_dep_kernel_device(main_pack.device_ptr(s_bd), main_pack.device_ptr(s_bt),
                                 static_cast<std::int32_t>(h_bdeps.size()), h_btoffs.back(),
                                 main_pack.device_ptr(s_bx));
  }
  if (!h_drifts.empty()) {
    const std::size_t temp_bytes = drift_temp_elems * sizeof(Real);
    enzo::staging::ScopedDeviceSlab d_temp_slab(temp_bytes, /*zero_fill=*/true);
    Real *d_temp_all = d_temp_slab.as<Real>();
    for (std::size_t i = 0; i < h_drifts.size(); ++i) {
      h_drifts[i].d_temp = d_temp_all + drift_temp_offs[i];
    }
    run_self_drift_kernel(h_drifts, h_dtiles_act, h_dtiles_reg, h_boxes);
  }
  if (run_ovl) {
    launch_local_overlap_boxes_device(main_pack.device_ptr(s_ov), main_pack.device_ptr(s_ot),
                                      static_cast<std::int32_t>(h_ovl.size()), h_otoffs.back(),
                                      /*overwrite=*/false);
  }

#ifdef USE_MPI
  // Step 7: Finalize MPI receives and subtract comoving mean background density on device.
  wait_all_mpi_requests(requests);
  bary_ex.finish_recv_add(enzo::target::FieldGroupIndex::kGravMass, /*overwrite=*/false);
  sib_ex.finish_recv_add(enzo::target::FieldGroupIndex::kGravMassParticles, /*overwrite=*/false);
#endif

  if (run_comov) {
    const auto *d_cm = main_pack.device_ptr(s_cm);
    const auto *d_ct = main_pack.device_ptr(s_ct);
    for_each_tile_offsets_batch<256>(
        d_ct, static_cast<std::int32_t>(h_comov.size()), h_ctoffs.back(),
        [d_cm, avg_dens](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const ComovSubDesc cd = d_cm[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx < cd.size) {
            cd.d_gmf[idx] -= avg_dens;
          }
        });
  }

  return true;
}

// Batched GPU/hybrid PrepareGMF2b stage prolonging coarse parent gravitational potential onto
// child GMF potential slabs for level > 0 (returns true immediately when level <= 0). Returns
// false for CPU fallback when GPU is inactive, grid range is empty, or any grid lacks a parent
// or is non-3D.
//
// Discretization: Calls compute_parent_gmf_box_geom for the padded coarse parent sub-box and
// runs launch_pot_prolong_kernel with inverse refinement factors 1/Refinement[dim] and offset
// ParentOffset[dim] (shifted by -pstart*ref when unpacked from a remote parent sub-box).
//
// Algorithm steps:
//   Step 1: Validate level/3D parents and reset thread-local descriptor/tile-offset buffers.
//   Step 2: Compute parent box geometry and split local vs cross-rank potential transfers.
//   Step 3: Post async MPI parent potential exchange while prolonging local grids on device.
//   Step 4: Wait on MPI receives, sync H2D, and prolong remote child potential slabs.
//
// Residency & invariants: Parent kPotential is kReadOnly and child kPotential is
// kWriteOverwrite; local GPU prolongation overlaps in-flight cross-rank MPI transfers.
bool enzo::level::LevelPipeline::PrepareGMF2bLevelDevice(HierarchyEntry *Grids[], int StartGrid,
                                                         int EndGrid, int level) {
  if (!enzo::target::gpu_active() || Grids == NULL || EndGrid <= StartGrid) {
    return false;
  }
  if (level <= 0) {
    return true;
  }

  // Step 1: Check single-rank persistent VRAM epoch cache and validate parent pointers/3D rank.
  const int ng = EndGrid - StartGrid;
  const int dev = enzo::target::target_device();
  const bool can_cache = (NumberOfProcessors <= 1 && ng > 0);
  int cache_slot = -1;
  if (can_cache) {
    const grid *fg = Grids[StartGrid]->GridData;
    std::uint64_t oldest = ~std::uint64_t(0);
    int evict = 0;
    for (int si = 0; si < kPdfLevelCacheSlots; ++si) {
      const Pgm2bLevelCache &cand = g_pgm2b_cache[si];
      if (!cand.valid) {
        evict = si;
        oldest = 0;
      } else if (cand.last_use < oldest) {
        oldest = cand.last_use;
        evict = si;
      }
      if (cand.valid && cand.dev == dev && cand.level == level && cand.ng == ng &&
          cand.first_grid == fg) {
        cache_slot = si;
        break;
      }
    }
    if (cache_slot < 0) {
      cache_slot = evict;
    }
    Pgm2bLevelCache &c = g_pgm2b_cache[cache_slot];
    if (c.valid && c.dev == dev && c.level == level && c.ng == ng && c.first_grid == fg) {
      bool hit = true;
      for (int i = 0; i < ng; ++i) {
        HierarchyEntry *he = Grids[StartGrid + i];
        grid *child = he->GridData;
        grid *parent = (he->ParentGrid != NULL) ? he->ParentGrid->GridData : NULL;
        const std::size_t iu = static_cast<std::size_t>(i);
        if (child != c.grids[iu] || parent != c.parents[iu] || parent == NULL ||
            child->ProcessorNumber != MyProcessorNumber ||
            parent->ProcessorNumber != MyProcessorNumber ||
            child->GetDevicePotentialField() != c.dsts[iu] ||
            parent->GetDevicePotentialField() != c.srcs[iu] ||
            !parent->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kPotential)) {
          hit = false;
          break;
        }
      }
      if (hit) {
        c.last_use = ++g_pgm2b_lru;
        for (int i = 0; i < ng; ++i) {
          Grids[StartGrid + i]->GridData->RequireOnDevice(
              enzo::target::kPotential, enzo::target::AccessMode::kWriteOverwrite);
        }
        launch_pot_prolong_kernel_dev(c.d_descs, c.d_toffs, c.n_descs, c.total_tiles);
        return true;
      }
    }
  }

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    if (he->ParentGrid == NULL || he->GridData->GridRank != 3) {
      return false;
    }
  }

  static thread_local std::vector<PotProlongDesc> h_descs;
  static thread_local std::vector<std::int32_t> h_toffs;
  h_descs.clear();
  h_toffs.clear();
  h_descs.reserve(static_cast<std::size_t>(ng));
  h_toffs.reserve(static_cast<std::size_t>(ng) + 1);
  h_toffs.push_back(0);

#ifdef USE_MPI
  std::map<int, std::vector<RemoteParentBoxSend>> send_by_peer;
  std::map<int, std::vector<RemoteParentBoxRecv>> recv_by_peer;
#endif

  // Step 2: Compute padded parent GMF boxes and partition local vs cross-rank transfers.
  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *child = he->GridData;
    grid *parent = he->ParentGrid->GridData;
    const int cp = child->ProcessorNumber;
    const int pp = parent->ProcessorNumber;
    if (cp != MyProcessorNumber && pp != MyProcessorNumber) {
      continue;
    }

    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    int ParentOffset[3] = {0, 0, 0};
    int pstart[3] = {0, 0, 0};
    int ptdim[3] = {1, 1, 1};
    compute_parent_gmf_box_geom(child, parent, Refinement, ParentOffset, pstart, ptdim);

    if (cp != pp) {
#ifdef USE_MPI
      const std::size_t elems = static_cast<std::size_t>(ptdim[0]) *
                                static_cast<std::size_t>(ptdim[1]) *
                                static_cast<std::size_t>(ptdim[2]);
      if (pp == MyProcessorNumber) {
        send_by_peer[cp].push_back(
            {parent, {pstart[0], pstart[1], pstart[2]}, {ptdim[0], ptdim[1], ptdim[2]}, elems});
      }
      if (cp == MyProcessorNumber) {
        const int sz = child->GravitatingMassFieldDimension[0] *
                       child->GravitatingMassFieldDimension[1] *
                       child->GravitatingMassFieldDimension[2];
        child->EnsurePotentialSlab(sz, false);
        child->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kWriteOverwrite);
        recv_by_peer[pp].push_back({child,
                                    {pstart[0], pstart[1], pstart[2]},
                                    {ptdim[0], ptdim[1], ptdim[2]},
                                    {ParentOffset[0], ParentOffset[1], ParentOffset[2]},
                                    {Refinement[0], Refinement[1], Refinement[2]},
                                    {0, 0, 0},
                                    0,
                                    elems});
      }
#endif
      continue;
    }

    // Build local potential prolongation descriptor when parent and child share this rank.
    const int d0 = child->GravitatingMassFieldDimension[0];
    const int d1 = child->GravitatingMassFieldDimension[1];
    const int d2 = child->GravitatingMassFieldDimension[2];
    const int size = d0 * d1 * d2;
    child->EnsurePotentialSlab(size, false);
    child->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kWriteOverwrite);
    parent->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
    Real *d_dst = child->GetDevicePotentialField();
    const Real *d_src = parent->GetDevicePotentialField();
    if (d_dst == nullptr || d_src == nullptr) {
      ENZO_FAIL("PrepareGMF2bLevelDevice: null device potential slab.\n");
    }
    PotProlongDesc pd{};
    pd.d_dst = d_dst;
    pd.d_src = d_src;
    pd.ddim0 = d0;
    pd.ddim1 = d1;
    pd.dplane = d0 * d1;
    pd.size = size;
    pd.sdim0 = parent->GravitatingMassFieldDimension[0];
    pd.sdim1 = parent->GravitatingMassFieldDimension[1];
    pd.sdim2 = parent->GravitatingMassFieldDimension[2];
    pd.sstride = pd.sdim0 * pd.sdim1;
    pd.start0 = ParentOffset[0];
    pd.start1 = ParentOffset[1];
    pd.start2 = ParentOffset[2];
    pd.fact0 = Real(1.0) / static_cast<Real>(Refinement[0]);
    pd.fact1 = Real(1.0) / static_cast<Real>(Refinement[1]);
    pd.fact2 = Real(1.0) / static_cast<Real>(Refinement[2]);
    h_descs.push_back(pd);
    append_tile_offset(h_toffs, static_cast<std::int32_t>(size));
  }

#ifdef USE_MPI
  // Step 3: Post async MPI parent potential boxes while running local prolongation batch.
  CrossRankSubBoxExchange ex;
  build_parent_subbox_exchange(send_by_peer, recv_by_peer, /*is_potential=*/true, ex);
  std::vector<MPI_Request> requests;
  ex.pack_and_post_async(enzo::target::FieldGroupIndex::kPotential, enzo::mpi::Tag::kPrepareGmf2b,
                         requests);

  if (can_cache && cache_slot >= 0 && static_cast<int>(h_descs.size()) == ng &&
      h_toffs.back() > 0) {
    enzo::staging::StagingPack spack;
    const auto s_descs = spack.reserve(h_descs);
    const auto s_toffs = spack.reserve(h_toffs);
    spack.allocate();
    spack.copy_in(s_descs, h_descs);
    spack.copy_in(s_toffs, h_toffs);
    const std::size_t sbytes = spack.total_bytes();
    Pgm2bLevelCache &c = g_pgm2b_cache[cache_slot];
    if (c.d_slab != nullptr) {
      enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
    }
    void *d_raw = enzo::device_pool::alloc_device_slab(sbytes);
    if (enzo::target::unified_memory_compiled()) {
      std::memcpy(d_raw, spack.host_base(), sbytes);
    } else {
      enzo::device_pool::memcpy_h2d(d_raw, spack.host_base(), sbytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    auto *db = static_cast<char *>(d_raw);
    c.valid = true;
    c.dev = dev;
    c.level = level;
    c.ng = ng;
    c.first_grid = Grids[StartGrid]->GridData;
    c.last_use = ++g_pgm2b_lru;
    c.d_slab = d_raw;
    c.slab_bytes = sbytes;
    c.d_descs = reinterpret_cast<const PotProlongDesc *>(db + s_descs.offset);
    c.d_toffs = reinterpret_cast<const std::int32_t *>(db + s_toffs.offset);
    c.n_descs = static_cast<std::int32_t>(h_descs.size());
    c.total_tiles = h_toffs.back();
    c.grids.resize(static_cast<std::size_t>(ng));
    c.parents.resize(static_cast<std::size_t>(ng));
    c.dsts.resize(static_cast<std::size_t>(ng));
    c.srcs.resize(static_cast<std::size_t>(ng));
    for (int i = 0; i < ng; ++i) {
      HierarchyEntry *he = Grids[StartGrid + i];
      const std::size_t iu = static_cast<std::size_t>(i);
      c.grids[iu] = he->GridData;
      c.parents[iu] = he->ParentGrid->GridData;
      c.dsts[iu] = h_descs[iu].d_dst;
      c.srcs[iu] = h_descs[iu].d_src;
    }
    launch_pot_prolong_kernel_dev(c.d_descs, c.d_toffs, c.n_descs, c.total_tiles);
  } else {
    launch_pot_prolong_kernel(h_descs, h_toffs);
  }

  // Step 4: Finalize MPI receives, sync H2D, and prolong remote sub-box-local offsets.
  wait_all_mpi_requests(requests);
  if (ex.recv_slab.bytes() > 0) {
    ex.sync_recv_h2d(enzo::target::FieldGroupIndex::kPotential);
    std::vector<PotProlongDesc> r_descs;
    std::vector<std::int32_t> r_toffs;
    r_toffs.push_back(0);
    for (const auto &kv : recv_by_peer) {
      for (const RemoteParentBoxRecv &rr : kv.second) {
        const int d0 = rr.child->GravitatingMassFieldDimension[0];
        const int d1 = rr.child->GravitatingMassFieldDimension[1];
        const int d2 = rr.child->GravitatingMassFieldDimension[2];
        const int size = d0 * d1 * d2;
        PotProlongDesc pd{};
        pd.d_dst = rr.child->GetDevicePotentialField();
        pd.d_src = ex.recv_slab.device_ptr() + rr.buf_off;
        pd.ddim0 = d0;
        pd.ddim1 = d1;
        pd.dplane = d0 * d1;
        pd.size = size;
        pd.sdim0 = rr.ptdim[0];
        pd.sdim1 = rr.ptdim[1];
        pd.sdim2 = rr.ptdim[2];
        pd.sstride = pd.sdim0 * pd.sdim1;
        pd.start0 = rr.po[0] - rr.pstart[0] * rr.ref[0];
        pd.start1 = rr.po[1] - rr.pstart[1] * rr.ref[1];
        pd.start2 = rr.po[2] - rr.pstart[2] * rr.ref[2];
        pd.fact0 = Real(1.0) / static_cast<Real>(rr.ref[0]);
        pd.fact1 = Real(1.0) / static_cast<Real>(rr.ref[1]);
        pd.fact2 = Real(1.0) / static_cast<Real>(rr.ref[2]);
        r_descs.push_back(pd);
        append_tile_offset(r_toffs, static_cast<std::int32_t>(size));
      }
    }
    launch_pot_prolong_kernel(r_descs, r_toffs);
  }
#else
  launch_pot_prolong_kernel(h_descs, h_toffs);
#endif
  return true;
}

// Batched GPU/hybrid CopyOverlappingMassField stage copying total gravitating mass field (GMF)
// values from sibling active interiors [GridLeftEdge, GridRightEdge] into each grid's GMF
// ghost/boundary region across periodic images (excluding self zero-shift). Returns false for
// CPU fallback if GPU is inactive, shearing boundaries are enabled, or any grid is non-3D.
//
// Discretization: Intersects cur's periodically shifted GMF box with each sibling grid box
// (Left[d] < Right[d]) and converts endpoints to integer indices via nint. Same-rank pairs
// record GravOverlapBoxDesc; cross-rank pairs use persistent MPI neighborhood exchange
// (NeighborhoodSlot::kCopyOverlappingMass). For ng >= 32, pre-stages GMF pointers and discovers
// overlaps concurrently with OpenMP, merging per-thread outputs in ascending tid order.
//
// Algorithm steps:
//   Step 1: Validate preconditions, 3D ranks, and reset thread-local descriptor buffers.
//   Step 2: Enumerate periodic sibling overlaps (parallel for ng >= 32) and split local/remote.
//   Step 3: Post async MPI neighborhood exchange while launching local overwrite kernel.
//   Step 4: Wait on MPI receives and overwrite remote overlap boxes on device.
//
// Residency & invariants: Destination kGravMass is kReadWrite and local source kGravMass is
// kReadOnly; uses overwrite == true because sibling active interiors partition ghost zones.
bool enzo::level::LevelPipeline::CopyOverlappingMassFieldLevelDevice(HierarchyEntry *Grids[],
                                                                     int StartGrid, int EndGrid,
                                                                     SiblingGridList SiblingList[],
                                                                     TopGridData *MetaData,
                                                                     [[maybe_unused]] int level) {
  if (!enzo::target::gpu_active() || Grids == NULL || SiblingList == NULL || MetaData == NULL ||
      EndGrid <= StartGrid) {
    return false;
  }
  if (ShearingBoundaryDirection != -1) {
    return false;
  }

  // Step 1: Check single-rank persistent VRAM epoch cache and validate 3D ranks.
  const int ng = EndGrid - StartGrid;
  const int dev = enzo::target::target_device();
  const bool can_cache = (NumberOfProcessors <= 1 && StartGrid == 0 && ng > 0);
  int cache_slot = -1;
  std::uint64_t sib_sig_cur = 0;
  if (can_cache) {
    const grid *fg = Grids[0]->GridData;
    std::uint64_t h = 0xcbf29ce484222325ull;
    for (int g1 = 0; g1 < ng; ++g1) {
      h ^= static_cast<std::uint64_t>(SiblingList[g1].NumberOfSiblings) + 0x9e3779b97f4a7c15ull +
           (h << 6) + (h >> 2);
      h ^= reinterpret_cast<std::uintptr_t>(SiblingList[g1].GridList) + 0x9e3779b97f4a7c15ull +
           (h << 6) + (h >> 2);
    }
    sib_sig_cur = h;
    std::uint64_t oldest = ~std::uint64_t(0);
    int evict = 0;
    for (int si = 0; si < kPdfLevelCacheSlots; ++si) {
      const ComfLevelCache &cand = g_comf_cache[si];
      if (!cand.valid) {
        evict = si;
        oldest = 0;
      } else if (cand.last_use < oldest) {
        oldest = cand.last_use;
        evict = si;
      }
      if (cand.valid && cand.dev == dev && cand.ng == ng && cand.first_grid == fg &&
          cand.sib_sig == sib_sig_cur) {
        cache_slot = si;
        break;
      }
    }
    if (cache_slot < 0) {
      cache_slot = evict;
    }
    ComfLevelCache &c = g_comf_cache[cache_slot];
    if (c.valid && c.dev == dev && c.ng == ng && c.first_grid == fg && c.sib_sig == sib_sig_cur) {
      bool hit = true;
      for (int i = 0; i < ng; ++i) {
        grid *g = Grids[i]->GridData;
        const std::size_t iu = static_cast<std::size_t>(i);
        if (g != c.grids[iu] || g->ProcessorNumber != MyProcessorNumber ||
            g->GravitatingMassFieldCellSize <= FLOAT(0.0) ||
            g->GetDeviceGravitatingMassField() != c.dsts[iu] ||
            !g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kGravMass)) {
          hit = false;
          break;
        }
      }
      if (hit) {
        c.last_use = ++g_comf_lru;
        for (int i = 0; i < ng; ++i) {
          Grids[i]->GridData->RequireOnDevice(enzo::target::kGravMass,
                                              enzo::target::AccessMode::kReadWrite);
        }
        if (c.n_boxes > 0 && c.total_tiles > 0) {
          launch_local_overlap_boxes_device(c.d_boxes, c.d_toffs, c.n_boxes, c.total_tiles,
                                            /*overwrite=*/true);
        }
        return true;
      }
    }
  }

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    if (Grids[g1]->GridData->GridRank != 3) {
      return false;
    }
  }

  static thread_local std::vector<GravOverlapBoxDesc> h_boxes;
  static thread_local std::vector<std::int32_t> h_toffs;
  h_boxes.clear();
  h_toffs.clear();
  h_boxes.reserve(static_cast<std::size_t>(ng) * 4);
  h_toffs.reserve(static_cast<std::size_t>(ng) * 4 + 1);
  h_toffs.push_back(0);

#ifdef USE_MPI
  std::map<int, std::vector<RemoteOverlapSubBox>> send_by_peer;
  std::map<int, std::vector<RemoteOverlapSubBox>> recv_by_peer;
#endif

  // Step 2: Enumerate periodic sibling active-box overlaps against each grid's GMF.
  const bool par_comf = (ng >= 32);

  auto discover_comf_for_grid =
      [&](grid *cur, Real *d_dst, const SiblingGridList &sib_list, bool allow_init,
          std::vector<GravOverlapBoxDesc> &boxes_out, std::vector<std::int32_t> *toffs_out,
          [[maybe_unused]] std::map<int, std::vector<RemoteOverlapSubBox>> *send_out,
          [[maybe_unused]] std::map<int, std::vector<RemoteOverlapSubBox>> *recv_out) {
        const int p1 = cur->ProcessorNumber;
        const FLOAT cle_lo[3] = {cur->CellLeftEdge[0][0], cur->CellLeftEdge[1][0],
                                 cur->CellLeftEdge[2][0]};
        const FLOAT cle_hi[3] = {cur->CellLeftEdge[0][cur->GridDimension[0] - 1],
                                 cur->CellLeftEdge[1][cur->GridDimension[1] - 1],
                                 cur->CellLeftEdge[2][cur->GridDimension[2] - 1]};
        for (int s2 = 0; s2 < sib_list.NumberOfSiblings; ++s2) {
          grid *sib = sib_list.GridList[s2];
          const int p2 = sib->ProcessorNumber;
          if (p1 != MyProcessorNumber && p2 != MyProcessorNumber) {
            continue;
          }
          if (allow_init) {
            if (cur->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
              cur->InitializeGravitatingMassField(RefineBy);
            }
            if (sib->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
              sib->InitializeGravitatingMassField(RefineBy);
            }
          }
          const Real *d_src = nullptr;
          if (p2 == MyProcessorNumber) {
            d_src = sib->GetDeviceGravitatingMassField();
            if (d_src == nullptr && allow_init) {
              sib->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
              d_src = sib->GetDeviceGravitatingMassField();
            }
            if (d_src == nullptr) {
              continue;
            }
          }
          // Intersect periodic images of cur's GMF against sib's active interior box.
          enzo::geo::enumerate_periodic_images_3d(
              3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
              MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
              /*include_zero_shift=*/(cur != sib), [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
                FLOAT Left[3], Right[3];
                for (int d = 0; d < 3; ++d) {
                  Left[d] = enzo::max(cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d],
                                      sib->GridLeftEdge[d]);
                  Right[d] = enzo::min(
                      cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d] +
                          cur->GravitatingMassFieldCellSize * cur->GravitatingMassFieldDimension[d],
                      sib->GridRightEdge[d]);
                  if (Left[d] >= Right[d]) {
                    return;
                  }
                }
                int Start[3], Dim[3], StartOther[3];
                for (int d = 0; d < 3; ++d) {
                  Start[d] = enzo::nint(
                      (Left[d] - (cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d])) /
                      cur->GravitatingMassFieldCellSize);
                  const int End = enzo::nint((Right[d] - (cur->GravitatingMassFieldLeftEdge[d] +
                                                          EdgeOffset[d])) /
                                             cur->GravitatingMassFieldCellSize) -
                                  1;
                  if (End - Start[d] < 0) {
                    return;
                  }
                  Dim[d] = End - Start[d] + 1;
                  StartOther[d] = enzo::nint((Left[d] - sib->GravitatingMassFieldLeftEdge[d]) /
                                             sib->GravitatingMassFieldCellSize);
                }
                // Classify overlap as same-rank GPU box copy or cross-rank MPI transfer.
                if (p1 == p2) {
                  const GravOverlapBoxDesc bd = make_grav_overlap_box_desc(
                      d_dst, d_src, cur->GravitatingMassFieldDimension[0],
                      cur->GravitatingMassFieldDimension[1], sib->GravitatingMassFieldDimension[0],
                      sib->GravitatingMassFieldDimension[1], Start, StartOther, Dim);
                  boxes_out.push_back(bd);
                  if (toffs_out != nullptr) {
                    append_tile_offset(*toffs_out, static_cast<std::int32_t>(bd.total));
                  }
                } else {
#ifdef USE_MPI
                  const std::size_t elems = static_cast<std::size_t>(Dim[0]) *
                                            static_cast<std::size_t>(Dim[1]) *
                                            static_cast<std::size_t>(Dim[2]);
                  const RemoteOverlapSubBox rc{
                      sib,           cur,           Start[0], Start[1], Start[2], StartOther[0],
                      StartOther[1], StartOther[2], Dim[0],   Dim[1],   Dim[2],   elems};
                  if (p2 == MyProcessorNumber && send_out != nullptr) {
                    (*send_out)[p1].push_back(rc);
                  } else if (recv_out != nullptr) {
                    (*recv_out)[p2].push_back(rc);
                  }
#endif
                }
              });
        }
      };

  // Pre-stage GMF device slabs and run OpenMP parallel overlap discovery for ng >= 32.
  if (par_comf) {
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
      grid *cur = Grids[g1]->GridData;
      if (cur->ProcessorNumber == MyProcessorNumber) {
        cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
        if (cur->GetDeviceGravitatingMassField() == nullptr) {
          ENZO_FAIL("CopyOverlappingMassFieldLevelDevice: null destination GMF slab.\n");
        }
      }
      if (cur->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassField(RefineBy);
      }
      for (int s = 0; s < SiblingList[g1].NumberOfSiblings; ++s) {
        grid *sg = SiblingList[g1].GridList[s];
        if (sg == nullptr) {
          continue;
        }
        if (sg->ProcessorNumber == MyProcessorNumber &&
            sg->GetDeviceGravitatingMassField() == nullptr) {
          sg->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
        }
        if (sg->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
          sg->InitializeGravitatingMassField(RefineBy);
        }
      }
    }
    // Discover local and cross-rank overlaps in parallel into thread-private containers.
    const int n_thr = enzo_omp::max_threads();
    std::vector<std::vector<GravOverlapBoxDesc>> t_boxes(static_cast<std::size_t>(n_thr));
#ifdef USE_MPI
    std::vector<std::map<int, std::vector<RemoteOverlapSubBox>>> t_send(
        static_cast<std::size_t>(n_thr));
    std::vector<std::map<int, std::vector<RemoteOverlapSubBox>>> t_recv(
        static_cast<std::size_t>(n_thr));
#endif
#ifdef _OPENMP
#pragma omp parallel num_threads(n_thr)
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
#else
      const int tid = 0;
#endif
      auto &my_boxes = t_boxes[static_cast<std::size_t>(tid)];
      my_boxes.reserve(static_cast<std::size_t>(ng / n_thr + 1) * 4u);
#ifdef USE_MPI
      auto *my_send = &t_send[static_cast<std::size_t>(tid)];
      auto *my_recv = &t_recv[static_cast<std::size_t>(tid)];
#else
      std::map<int, std::vector<RemoteOverlapSubBox>> *my_send = nullptr;
      std::map<int, std::vector<RemoteOverlapSubBox>> *my_recv = nullptr;
#endif
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
        grid *cur = Grids[g1]->GridData;
        Real *d_dst = (cur->ProcessorNumber == MyProcessorNumber)
                          ? cur->GetDeviceGravitatingMassField()
                          : nullptr;
        discover_comf_for_grid(cur, d_dst, SiblingList[g1], /*allow_init=*/false, my_boxes, nullptr,
                               my_send, my_recv);
      }
    }
    // Merge thread-local overlap boxes and peer maps in ascending tid order for determinism.
    std::size_t tot_boxes = 0;
    for (const auto &v : t_boxes) {
      tot_boxes += v.size();
    }
    h_boxes.reserve(tot_boxes);
    h_toffs.reserve(tot_boxes + 1u);
    for (int t = 0; t < n_thr; ++t) {
      for (const GravOverlapBoxDesc &bd : t_boxes[static_cast<std::size_t>(t)]) {
        h_boxes.push_back(bd);
        append_tile_offset(h_toffs, static_cast<std::int32_t>(bd.total));
      }
#ifdef USE_MPI
      for (const auto &kv : t_send[static_cast<std::size_t>(t)]) {
        auto &dst_vec = send_by_peer[kv.first];
        dst_vec.insert(dst_vec.end(), kv.second.begin(), kv.second.end());
      }
      for (const auto &kv : t_recv[static_cast<std::size_t>(t)]) {
        auto &dst_vec = recv_by_peer[kv.first];
        dst_vec.insert(dst_vec.end(), kv.second.begin(), kv.second.end());
      }
#endif
    }
  } else {
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
      grid *cur = Grids[g1]->GridData;
      const int p1 = cur->ProcessorNumber;
      Real *d_dst = nullptr;
      if (p1 == MyProcessorNumber) {
        cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
        d_dst = cur->GetDeviceGravitatingMassField();
        if (d_dst == nullptr) {
          ENZO_FAIL("CopyOverlappingMassFieldLevelDevice: null destination GMF slab.\n");
        }
      }
#ifdef USE_MPI
      discover_comf_for_grid(cur, d_dst, SiblingList[g1], /*allow_init=*/true, h_boxes, &h_toffs,
                             &send_by_peer, &recv_by_peer);
#else
      discover_comf_for_grid(cur, d_dst, SiblingList[g1], /*allow_init=*/true, h_boxes, &h_toffs,
                             nullptr, nullptr);
#endif
    }
  }

#ifdef USE_MPI
  // Step 3: Post persistent MPI neighborhood exchange while running local overwrite batch.
  CrossRankSubBoxExchange ex;
  build_overlap_subbox_exchange(send_by_peer, recv_by_peer, /*src_is_particles=*/false, ex);
  const enzo::mpi::NeighborhoodPlanKey nb_key{enzo::mpi::NeighborhoodSlot::kCopyOverlappingMass,
                                              level, 1, 0};
  std::vector<MPI_Request> requests;
  ex.pack_and_post_async(enzo::target::FieldGroupIndex::kGravMass,
                         enzo::mpi::Tag::kCopyOverlappingMass, requests, &nb_key);
#endif

  if (can_cache && cache_slot >= 0) {
    ComfLevelCache &c = g_comf_cache[cache_slot];
    if (c.d_slab != nullptr) {
      enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
      c.d_slab = nullptr;
      c.slab_bytes = 0;
    }
    c.valid = true;
    c.dev = dev;
    c.ng = ng;
    c.first_grid = Grids[0]->GridData;
    c.sib_sig = sib_sig_cur;
    c.last_use = ++g_comf_lru;
    c.n_boxes = static_cast<std::int32_t>(h_boxes.size());
    c.total_tiles = h_toffs.back();
    c.d_boxes = nullptr;
    c.d_toffs = nullptr;
    c.grids.resize(static_cast<std::size_t>(ng));
    c.dsts.resize(static_cast<std::size_t>(ng));
    for (int i = 0; i < ng; ++i) {
      grid *g = Grids[i]->GridData;
      c.grids[static_cast<std::size_t>(i)] = g;
      c.dsts[static_cast<std::size_t>(i)] = g->GetDeviceGravitatingMassField();
    }
    if (c.n_boxes > 0 && c.total_tiles > 0) {
      enzo::staging::StagingPack spack;
      const auto s_boxes = spack.reserve(h_boxes);
      const auto s_toffs = spack.reserve(h_toffs);
      spack.allocate();
      spack.copy_in(s_boxes, h_boxes);
      spack.copy_in(s_toffs, h_toffs);
      const std::size_t sbytes = spack.total_bytes();
      void *d_raw = enzo::device_pool::alloc_device_slab(sbytes);
      if (enzo::target::unified_memory_compiled()) {
        std::memcpy(d_raw, spack.host_base(), sbytes);
      } else {
        enzo::device_pool::memcpy_h2d(d_raw, spack.host_base(), sbytes, 0,
                                      enzo::target::FieldGroupIndex::kCount);
      }
      auto *db = static_cast<char *>(d_raw);
      c.d_slab = d_raw;
      c.slab_bytes = sbytes;
      c.d_boxes = reinterpret_cast<const GravOverlapBoxDesc *>(db + s_boxes.offset);
      c.d_toffs = reinterpret_cast<const std::int32_t *>(db + s_toffs.offset);
      launch_local_overlap_boxes_device(c.d_boxes, c.d_toffs, c.n_boxes, c.total_tiles,
                                        /*overwrite=*/true);
    }
  } else if (!h_boxes.empty() && h_toffs.back() > 0) {
    enzo::staging::StagingPack pack;
    const auto [s_boxes, s_toffs] =
        pack.upload_all(0, enzo::target::FieldGroupIndex::kCount, h_boxes, h_toffs);
    launch_local_overlap_boxes_device(pack.device_ptr(s_boxes), pack.device_ptr(s_toffs),
                                      static_cast<std::int32_t>(h_boxes.size()), h_toffs.back(),
                                      /*overwrite=*/true);
  }

#ifdef USE_MPI
  // Step 4: Finalize MPI receives and overwrite remote sibling GMF boundary boxes.
  wait_all_mpi_requests(requests);
  ex.finish_recv_add(enzo::target::FieldGroupIndex::kGravMass, /*overwrite=*/true);
#endif
  return true;
}
