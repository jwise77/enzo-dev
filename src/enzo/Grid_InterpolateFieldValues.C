/***********************************************************************
/
/  GRID CLASS (INTERPOLATE FIELD VALUES FROM PARENT GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/    This function interpolates boundary values from the parent grid
/    (specified in the argument) to the current grid.  The interpolation
/    used should be monotonic and conservative (and preferably third-
/    order accurate).  The values are also interpolated linearly in time,
/    using the OldBaryonField and BaryonField of the parent.  Make sure
/    that both of these fields have intact boundary values.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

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
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoMpiTags.h"
#include "EnzoOpenMP.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "rk/RkProlongHP.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "graph/RhDeviceKernels.h"
#include "graph/SbcGraphRuntime.h"

/* function prototypes */

void StageInterpolateFieldValuesReceive(grid *child, grid *parent,
                                        LevelHierarchyEntry *old_fine_level,
                                        TopGridData *meta_data);

extern "C" void FORTRAN_NAME(interpolate)(int *rank, Real *pfield, int pdim[], int pis[], int pie[],
                                          int r[], Real *field, int dim[], int is[], Real *work,
                                          interpolation_type *imethod, int *posflag, int *ierror);

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, int parentdim[], int refine[], Real *childx,
    Real *childy, Real *childz, int childdim[], int childstart[], int refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, int otherdim[], int otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    int *DBxFlag, int *DByFlag, int *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey, FLOAT *cellsizez,
    int *face, int *step, int *counter);

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dstart3);
extern "C" void FORTRAN_NAME(mult3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dstart3);
extern "C" void FORTRAN_NAME(div3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                    int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                    int *sstart3, int *dstart1, int *dstart2, int *dstart3,
                                    int *rstart1, int *rstart2, int *rstart3, int *rend1,
                                    int *rend2, int *rend3);
extern "C" void FORTRAN_NAME(combine3d)(Real *source1, Real *weight1, Real *source2, Real *weight2,
                                        Real *dest, int *sdim1, int *sdim2, int *sdim3, int *ddim1,
                                        int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                        int *sstart3, int *dstart1, int *dstart2, int *dstart3,
                                        int *ivel_flag, int *irefine);

int MakeFieldConservative(field_type field);

namespace {

using enzo::rh_dev::IfvBatchTilePOD;
using enzo::rh_dev::IfvFieldMeta;
using enzo::rh_dev::IfvMethodCode;
using enzo::rh_dev::IfvSubDesc;
using enzo::rh_dev::kIfvCIC;
using enzo::rh_dev::kIfvDebugZero;
using enzo::rh_dev::kIfvNGP;
using enzo::rh_dev::kIfvSecondOrderA;

static_assert(sizeof(enzo::batch::BatchTile) == sizeof(IfvBatchTilePOD) &&
                  offsetof(enzo::batch::BatchTile, item_idx) ==
                      offsetof(IfvBatchTilePOD, item_idx) &&
                  offsetof(enzo::batch::BatchTile, elem_start) ==
                      offsetof(IfvBatchTilePOD, elem_start),
              "BatchTile must match IfvBatchTilePOD layout");

// Check whether a subgrid qualifies for the unified 3D batch prolongation kernel.
// Excludes MHDCT (divergence-free face prolongation), RandomForcing, non-3D grids,
// and 5-point high-order stencils; accepts SecondOrderA, SecondOrderB (flag=2),
// SecondOrderC, and FirstOrderA (plus DebugField zero-fill). Host-side metadata check.
bool ifv_subgrid_method_eligible(int rank, int nbf, const int field_types[],
                                 const int SecondOrderBFlag[]) {
  if (enzo::hydro::is_mhd_ct(HydroMethod) || RandomForcing) {
    return false;
  }
  if (rank != 3 || nbf <= 0) {
    return false;
  }
  for (int f = 0; f < nbf; ++f) {
    const field_type ft = static_cast<field_type>(field_types[f]);
    if (ft == DebugField) {
      continue;
    }
    interpolation_type lm = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro) {
      lm = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
    }
    if (FieldTypeNoInterpolate(ft) == TRUE) {
      lm = FirstOrderA;
    }
    const bool ok_method = (lm == SecondOrderA) ||
                           (lm == SecondOrderB && SecondOrderBFlag[f] == 2) ||
                           (lm == SecondOrderC) || (lm == FirstOrderA);
    if (!ok_method) {
      return false;
    }
  }
  return true;
}

// Gate GPU batch prolongation on an active target device, rank-local ownership of
// both child and parent grids, and method eligibility. Pure host predicate.
bool ifv_subgrid_gpu_eligible(int rank, int nbf, int child_proc, int parent_proc,
                              const int field_types[], const int SecondOrderBFlag[]) {
  if (!enzo::target::gpu_active() || child_proc != MyProcessorNumber ||
      parent_proc != MyProcessorNumber) {
    return false;
  }
  return ifv_subgrid_method_eligible(rank, nbf, field_types, SecondOrderBFlag);
}

// Compute parent-aligned prolongation box geometry for a child subgrid.
// Outputs Refinement, child-to-aligned-parent Offset, ParentStartIndex (with 1-cell
// halo padding), ParentTempDim, and total child cell count GridSizeOut in code-grid
// index units; aborts via ENZO_VFAIL if the parent lacks the required stencil padding.
void compute_ifv_subgrid_geometry(grid *child, grid *parent, int Refinement[3], int Offset[3],
                                  int ParentStartIndex[3], int ParentTempDim[3], int &GridSizeOut) {
  Refinement[0] = Refinement[1] = Refinement[2] = 1;
  Offset[0] = Offset[1] = Offset[2] = 0;
  ParentStartIndex[0] = ParentStartIndex[1] = ParentStartIndex[2] = 0;
  ParentTempDim[0] = ParentTempDim[1] = ParentTempDim[2] = 1;
  parent->ComputeRefinementFactors(child, Refinement);

  GridSizeOut = 1;
  for (int dim = 0; dim < child->GetGridRank(); ++dim) {
    const FLOAT c_le0 = child->GetCellLeftEdge(dim, 0);
    const FLOAT c_cw0 = child->GetCellWidthSafe(dim);
    const int c_gd = child->GetGridDimension(dim);
    const FLOAT c_le_end = child->GetCellLeftEdge(dim, c_gd - 1);
    const FLOAT c_cw_end = child->GetCellWidth(dim, c_gd - 1);
    const FLOAT p_le0 = parent->GetCellLeftEdge(dim, 0);

    int si = enzo::nint((c_le0 - p_le0) / c_cw0);
    int ei = enzo::nint((c_le_end + c_cw_end - p_le0) / c_cw0) - 1;
    Offset[dim] = si - int(si / Refinement[dim]) * Refinement[dim];
    si = int(si / Refinement[dim]) * Refinement[dim];
    ei = (int(ei / Refinement[dim]) + 1) * Refinement[dim] - 1;
    ParentStartIndex[dim] = si / Refinement[dim] - 1;
    ParentTempDim[dim] = (ei - si + 1) / Refinement[dim] + 2;
    if (ParentStartIndex[dim] < 0 ||
        ParentStartIndex[dim] + ParentTempDim[dim] > parent->GetGridDimension(dim)) {
      ENZO_VFAIL(
          "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
          "ParentTempDim = {}\nGridDimension[{}] = {}",
          dim, ParentStartIndex[dim], ParentTempDim[dim], dim, parent->GetGridDimension(dim))
    }
    GridSizeOut *= c_gd;
  }
}

// Populate one POD IfvSubDesc and append per-field IfvFieldMeta entries for batch
// prolongation. Stores parent/child slab pointers (device or host matching caller),
// coarse cell dimensions (excluding the 1-cell halo), refinement/offset tuples, and
// DEF/MHD field indices; conservative interpolation requires a valid density slot.
void populate_subgrid_desc(grid *child, int nbf, int densfield, const int field_types[],
                           const int SecondOrderBFlag[], const int Refinement[3],
                           const int Offset[3], const int ParentStartIndex[3],
                           const int ParentTempDim[3], int pd0, int pd1, std::size_t parent_stride,
                           const Real *parent_ptr, Real *child_ptr,
                           std::vector<IfvFieldMeta> &metas_vec, IfvSubDesc &sd_out) {
  sd_out = IfvSubDesc{};
  sd_out.d_child = child_ptr;
  sd_out.d_parent = parent_ptr;
  sd_out.child_stride = static_cast<std::size_t>(child->GetBaryonFieldStride());
  sd_out.parent_stride = parent_stride;
  sd_out.gd0 = child->GetGridDimension(0);
  sd_out.gd1 = child->GetGridDimension(1);
  sd_out.gd2 = child->GetGridDimension(2);
  sd_out.gplane = sd_out.gd0 * sd_out.gd1;
  sd_out.gsize = sd_out.gplane * sd_out.gd2;
  sd_out.pd0 = pd0;
  sd_out.pd1 = pd1;
  sd_out.ps0 = ParentStartIndex[0];
  sd_out.ps1 = ParentStartIndex[1];
  sd_out.ps2 = ParentStartIndex[2];
  sd_out.cdim0 = ParentTempDim[0] - 2;
  sd_out.cdim1 = ParentTempDim[1] - 2;
  sd_out.cdim2 = ParentTempDim[2] - 2;
  sd_out.cplane = sd_out.cdim0 * sd_out.cdim1;
  sd_out.ncoarse = sd_out.cplane * sd_out.cdim2;
  sd_out.r0 = Refinement[0];
  sd_out.r1 = Refinement[1];
  sd_out.r2 = Refinement[2];
  sd_out.off0 = Offset[0];
  sd_out.off1 = Offset[1];
  sd_out.off2 = Offset[2];
  sd_out.nbf = nbf;
  sd_out.meta_off = static_cast<int>(metas_vec.size());
  sd_out.dens_f = densfield;
  sd_out.conservative_interp = (ConservativeInterpolation && densfield >= 0) ? 1 : 0;
  sd_out.dual_energy = DualEnergyFormalism ? 1 : 0;
  sd_out.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;

  // Resolve conserved-energy, velocity, and MHD field indices for DEF or non-DEF MHD checks.
  if (sd_out.dual_energy || (sd_out.conservative_interp && sd_out.use_mhd)) {
    int d_n = 0, ge_n = 0, v1_n = 0, v2_n = 0, v3_n = 0, te_n = 0, b1_n = 0, b2_n = 0, b3_n = 0;
    if (child->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n, b1_n, b2_n, b3_n) ==
        FAIL) {
      ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.");
    }
    sd_out.dens_f = d_n;
    sd_out.ge_f = ge_n;
    sd_out.te_f = te_n;
    sd_out.v1_f = v1_n;
    sd_out.v2_f = v2_n;
    sd_out.v3_f = v3_n;
    sd_out.b1_f = b1_n;
    sd_out.b2_f = b2_n;
    sd_out.b3_f = b3_n;
  }

  // Classify per-field prolongation kernel codes and conservative density weighting.
  for (int f = 0; f < nbf; ++f) {
    const field_type ft = static_cast<field_type>(field_types[f]);
    IfvFieldMeta fm{};
    fm.is_conservative = (sd_out.conservative_interp && MakeFieldConservative(ft)) ? 1 : 0;
    fm.posflag = static_cast<std::uint8_t>(SecondOrderBFlag[f]);
    const auto pm = enzo::prolong::classify_prolong_method(
        ft == DebugField, FieldTypeNoInterpolate(ft) == TRUE, /*is_ray_segments=*/false,
        HydroMethod == Zeus_Hydro, InterpolationMethod, SecondOrderBFlag[f]);
    switch (pm) {
      case enzo::prolong::ProlongMethod::DebugZero:
        fm.method = kIfvDebugZero;
        break;
      case enzo::prolong::ProlongMethod::SecondOrderA:
        fm.method = kIfvSecondOrderA;
        break;
      case enzo::prolong::ProlongMethod::CIC:
        fm.method = kIfvCIC;
        break;
      default:
        fm.method = kIfvNGP;
        break;
    }
    metas_vec.push_back(fm);
  }
}

struct IfvPackBrickDesc {
  const Real *src_slab = nullptr;
  Real *dst_brick = nullptr;
  std::size_t src_stride = 0;
  std::size_t brick_vol = 0;
  int pd0 = 1, pd1 = 1;
  int ps0 = 0, ps1 = 0, ps2 = 0;
  int td0 = 1, td1 = 1, td2 = 1;
  int tplane = 1;
  int nbf = 0;
};

// Execute Kernel 1 (prolongation) and Kernel 2 (conservative divide-back, DEF
// reconciliation, and non-DEF positivity limiting) over prepared IfvSubDescs using
// one shared lambda path for GPU offload and OpenMP CPU execution.
//
// Prolongation schemes per field: DebugZero fills zero; SecondOrderA computes
// monotone slopes (Van Leer limited) with conservative density-weighted limiting
// against the 3x3x3 specific-field bounds [q_min, q_max] when is_conservative is
// set; CIC performs Zeus cell/face-shifted trilinear interpolation (posflag 1..3
// shifts along x/y/z faces); NGP copies the parent cell value. Under
// ConservativeInterpolation with DualEnergyFormalism == 0, each full parent block
// is blended linearly toward (E_bar, v_bar) by the tightest factor gamma in [0, 1]
// so specific internal energy stays >= min(tiny_number, 0.1 * eint_bar) while
// conserving mass, momentum, and total energy.
//
// Algorithm steps:
//   Step 1: Stage descriptor, metadata, and tile arrays via StagingPack on device
//           (or bind host vector pointers directly on CPU).
//   Step 2: Launch tiled Kernel 1 over (field, coarse parent cell) pairs.
//   Step 3: Launch tiled Kernel 2 to divide conserved fields by prolonged density,
//           restore DEF TotalEnergy, and (Step 3b) apply the non-DEF block limiter.
//   Step 4: Download device error flag, raise on failure, mark RT/H2I dirty, and
//           run child DebugCheck.
//
// Residency & invariants: Caller supplies matched device or host slab pointers in
// h_subs; non-zero err_ptr captures stencil failures without throwing inside GPU
// kernels. batch_children must be non-empty when final_err != 0.
int run_ifv_prolong_batch_exec(const std::vector<IfvSubDesc> &h_subs,
                               const std::vector<IfvFieldMeta> &h_metas,
                               const std::vector<enzo::batch::BatchTile> &h_tiles1,
                               const std::vector<enzo::batch::BatchTile> &h_tiles2,
                               const std::vector<grid *> &batch_children, bool on_device) {
  if (h_subs.empty()) {
    return SUCCESS;
  }

  std::int32_t host_err = 0;
  enzo::staging::StagingPack pack;
  const IfvSubDesc *subs_ptr = h_subs.data();
  const IfvFieldMeta *metas_ptr = h_metas.data();
  const enzo::batch::BatchTile *t1_ptr = h_tiles1.empty() ? nullptr : h_tiles1.data();
  const enzo::batch::BatchTile *t2_ptr = h_tiles2.empty() ? nullptr : h_tiles2.data();
  std::int32_t *err_ptr = &host_err;

  enzo::staging::Slice<IfvSubDesc> s_subs{};
  enzo::staging::Slice<IfvFieldMeta> s_metas{};
  enzo::staging::Slice<enzo::batch::BatchTile> s_t1{};
  enzo::staging::Slice<enzo::batch::BatchTile> s_t2{};
  enzo::staging::Slice<std::int32_t> s_err{};

  // Step 1: Stage descriptor, metadata, and tile arrays in one GPU upload pack.
  if (on_device) {
    s_subs = pack.reserve<IfvSubDesc>(h_subs);
    s_metas = pack.reserve<IfvFieldMeta>(h_metas);
    s_t1 =
        pack.reserve<enzo::batch::BatchTile>(h_tiles1.empty() ? std::size_t(1) : h_tiles1.size());
    s_t2 =
        pack.reserve<enzo::batch::BatchTile>(h_tiles2.empty() ? std::size_t(1) : h_tiles2.size());
    s_err = pack.reserve<std::int32_t>(1);
    pack.allocate();
    pack.copy_in(s_subs, h_subs);
    pack.copy_in(s_metas, h_metas);
    if (!h_tiles1.empty()) {
      pack.copy_in(s_t1, h_tiles1);
    } else {
      pack.zero_in(s_t1);
    }
    if (!h_tiles2.empty()) {
      pack.copy_in(s_t2, h_tiles2);
    } else {
      pack.zero_in(s_t2);
    }
    pack.zero_in(s_err);

    subs_ptr = pack.device_ptr(s_subs);
    metas_ptr = pack.device_ptr(s_metas);
    t1_ptr = pack.device_ptr(s_t1);
    t2_ptr = pack.device_ptr(s_t2);
    err_ptr = pack.device_ptr(s_err);

    // Fast path: when no non-DEF conservative limiter pass is needed (100% of DEF=1 runs),
    // chain async H2D -> K1 -> K2 -> async 4B err D2H into one single stream sync!
    bool need_non_def_pass = false;
    if (!h_tiles2.empty()) {
      for (std::size_t s = 0; s < h_subs.size(); ++s) {
        const IfvSubDesc &sd = h_subs[s];
        if (sd.conservative_interp && !sd.dual_energy && sd.dens_f >= 0 && sd.te_f >= 0 &&
            sd.v1_f >= 0 && h_metas[sd.meta_off + sd.te_f].is_conservative) {
          need_non_def_pass = true;
          break;
        }
      }
    }
    if (!need_non_def_pass &&
        enzo::sbc::runtime::try_launch_rh_ifv_prolong_direct(
            pack.device_base(), pack.host_base(), pack.total_bytes(), subs_ptr, metas_ptr,
            reinterpret_cast<const IfvBatchTilePOD *>(t1_ptr), h_tiles1.size(),
            reinterpret_cast<const IfvBatchTilePOD *>(t2_ptr), h_tiles2.size(), err_ptr,
            pack.host_ptr(s_err), static_cast<Real>(tiny_number), static_cast<Real>(1.0e-35))) {
      const std::int32_t final_err = *pack.host_ptr(s_err);
      if (final_err != 0) {
        ENZO_VFAIL("P{}: Prolongation error ({}) interpolating field values for Grid ID {}.\n",
                   MyProcessorNumber, final_err, batch_children[0]->GetGridID())
      }
      for (grid *child : batch_children) {
#ifdef TRANSFER
        child->MarkRTFieldsDirty();
        child->MarkKdissH2IDirty();
#endif
        child->DebugCheck("InterpolateFieldValues (after)");
      }
      return SUCCESS;
    }

    pack.upload(0, enzo::target::FieldGroupIndex::kCount);
  }

  // Step 2: Kernel 1 prolongates each (field, coarse parent cell) into child tiles.
  if (!h_tiles1.empty()) {
    const Real tiny_val = static_cast<Real>(tiny_number);
    const Real eps_denom = static_cast<Real>(1.0e-35);
    // Host fast path uses reordered yz-sum SIMD on FP32; FP64 retains exact corner summation
    // order for strict bitwise answer parity.
    bool host_r2_fast = (sizeof(Real) == 4) && !on_device;
    if (host_r2_fast) {
      for (const IfvSubDesc &sd : h_subs) {
        if (sd.conservative_interp || sd.r0 != 2 || sd.r1 != 2 || sd.r2 != 2) {
          host_r2_fast = false;
          break;
        }
        for (int f = 0; f < sd.nbf; ++f) {
          const std::uint8_t m = h_metas[static_cast<std::size_t>(sd.meta_off + f)].method;
          if (m != kIfvSecondOrderA && m != kIfvNGP && m != kIfvDebugZero) {
            host_r2_fast = false;
            break;
          }
        }
        if (!host_r2_fast) {
          break;
        }
      }
    }
    // Host fast path for non-conservative r=2 SecondOrderA/NGP subgrids: flatten (subgrid, field)
    // tasks across OpenMP threads and prolong directly via prolong_r2_soa_full_host_3d.
    if (host_r2_fast) {
      struct IfvHostTask {
        int sub_idx;
        int f;
      };
      std::vector<IfvHostTask> tasks;
      tasks.reserve(h_metas.size());
      for (int s = 0; s < static_cast<int>(h_subs.size()); ++s) {
        for (int f = 0; f < h_subs[static_cast<std::size_t>(s)].nbf; ++f) {
          tasks.push_back({s, f});
        }
      }
      const int ntasks = static_cast<int>(tasks.size());
      [[maybe_unused]] const int nt_ifv = static_cast<int>(enzo_omp::max_threads());
#ifdef _OPENMP
#pragma omp parallel for if (nt_ifv > 1 && ntasks > 1) num_threads(nt_ifv) schedule(dynamic, 1)
#endif
      for (int ti = 0; ti < ntasks; ++ti) {
        const IfvSubDesc &sd = h_subs[static_cast<std::size_t>(tasks[ti].sub_idx)];
        const int f = tasks[ti].f;
        const IfvFieldMeta &fm = h_metas[static_cast<std::size_t>(sd.meta_off + f)];
        Real *dst_f = sd.d_child + static_cast<std::size_t>(f) * sd.child_stride;
        if (fm.method == kIfvDebugZero) {
          std::fill_n(dst_f, static_cast<std::size_t>(sd.gsize), Real(0.0));
          continue;
        }
        const Real *pf = sd.d_parent + static_cast<std::size_t>(f) * sd.parent_stride;
        const std::size_t p0 = static_cast<std::size_t>(sd.pd0);
        const std::size_t pplane = p0 * static_cast<std::size_t>(sd.pd1);
        if (fm.method == kIfvSecondOrderA) {
          auto load_p = [pf, p0, pplane](int px, int py, int pz) noexcept -> Real {
            return pf[static_cast<std::size_t>(pz) * pplane + static_cast<std::size_t>(py) * p0 +
                      static_cast<std::size_t>(px)];
          };
          std::int32_t loc_err = 0;
          enzo::prolong::prolong_r2_soa_full_host_3d(
              load_p, dst_f, sd.gd0, sd.gd1, sd.gd2, sd.ps0 + 1, sd.ps1 + 1, sd.ps2 + 1, sd.cdim0,
              sd.cdim1, sd.cdim2, sd.off0, sd.off1, sd.off2, tiny_val, eps_denom, loc_err);
          if (loc_err != 0) {
            enzo::exec::latch_device_error(err_ptr, loc_err);
          }
        } else {
          // Nearest-grid-point (2x2x2 replication) for FieldTypeNoInterpolate fields.
          const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
          const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
          for (int k = 0; k < sd.cdim2; ++k) {
            const int ck_lo = k * 2 - sd.off2;
            const std::size_t pk_off = static_cast<std::size_t>(sd.ps2 + 1 + k) * pplane;
            for (int j = 0; j < sd.cdim1; ++j) {
              const int cj_lo = j * 2 - sd.off1;
              const std::size_t pj_off = pk_off + static_cast<std::size_t>(sd.ps1 + 1 + j) * p0;
              for (int k1 = 0; k1 < 2; ++k1) {
                const int ck = ck_lo + k1;
                if (ck < 0 || ck >= sd.gd2) {
                  continue;
                }
                for (int j1 = 0; j1 < 2; ++j1) {
                  const int cj = cj_lo + j1;
                  if (cj < 0 || cj >= sd.gd1) {
                    continue;
                  }
                  Real *dst_row = dst_f + static_cast<std::size_t>(ck) * gplane +
                                  static_cast<std::size_t>(cj) * gd0_s;
                  for (int i = 0; i < sd.cdim0; ++i) {
                    const Real pv = pf[pj_off + static_cast<std::size_t>(sd.ps0 + 1 + i)];
                    const int ci0 = i * 2 - sd.off0;
                    if (ci0 >= 0 && ci0 < sd.gd0) {
                      dst_row[ci0] = pv;
                    }
                    if (ci0 + 1 >= 0 && ci0 + 1 < sd.gd0) {
                      dst_row[ci0 + 1] = pv;
                    }
                  }
                }
              }
            }
          }
        }
      }
    } else {
      // General GPU or multi-method fallback via 256-cell tiled batch dispatch.
      enzo::batch::for_each_tiled_batch<256>(
          t1_ptr, h_tiles1.size(), [=](std::int32_t sub_idx, std::int64_t local_i64) {
            enzo::rh_dev::ifv_prolong_k1_item(subs_ptr, metas_ptr, err_ptr, sub_idx, local_i64,
                                              tiny_val, eps_denom);
          });
    }
  }

  // Step 3: Kernel 2 divides conserved fields by prolonged density and restores DEF.
  if (!h_tiles2.empty()) {
    enzo::batch::for_each_tiled_batch<256>(
        t2_ptr, h_tiles2.size(), [=](std::int32_t sub_idx, std::int64_t cidx_i64) {
          enzo::rh_dev::ifv_prolong_k2_item(subs_ptr, metas_ptr, sub_idx, cidx_i64);
        });

    // Step 3b: When DualEnergyFormalism == 0 under ConservativeInterpolation, keep
    // inferred specific internal energy positive across each full parent block
    // while conserving exact mass, vector momentum, and total energy.
    std::vector<enzo::batch::BatchTile> h_non_def_tiles;
    for (std::size_t s = 0; s < h_subs.size(); ++s) {
      const IfvSubDesc &sd = h_subs[s];
      if (sd.conservative_interp && !sd.dual_energy && sd.dens_f >= 0 && sd.te_f >= 0 &&
          sd.v1_f >= 0 && h_metas[sd.meta_off + sd.te_f].is_conservative) {
        enzo::batch::append_batch_tiles(h_non_def_tiles, static_cast<std::int32_t>(s),
                                        static_cast<std::int64_t>(sd.ncoarse));
      }
    }
    if (!h_non_def_tiles.empty()) {
      const Real tiny_e = static_cast<Real>(tiny_number);
      enzo::staging::StagingPack nd_pack;
      const enzo::batch::BatchTile *nd_t_ptr = h_non_def_tiles.data();
      if (on_device) {
        const auto s_ndt = nd_pack.reserve<enzo::batch::BatchTile>(h_non_def_tiles);
        nd_pack.allocate();
        nd_pack.copy_in(s_ndt, h_non_def_tiles);
        nd_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
        nd_t_ptr = nd_pack.device_ptr(s_ndt);
      }
      // Upload non-DEF parent-block tile list and launch per-block positivity limiter.
      enzo::batch::for_each_tiled_batch<256>(
          nd_t_ptr, h_non_def_tiles.size(), [=](std::int32_t sub_idx, std::int64_t c_i64) {
            const IfvSubDesc sd = subs_ptr[sub_idx];
            if (c_i64 < 0 || c_i64 >= static_cast<std::int64_t>(sd.ncoarse)) {
              return;
            }
            int i = 0, j = 0, k = 0;
            enzo::geo::unflatten_3d_plane(static_cast<int>(c_i64), sd.cdim0, sd.cplane, i, j, k);
            const int ci_lo = i * sd.r0 - sd.off0;
            const int cj_lo = j * sd.r1 - sd.off1;
            const int ck_lo = k * sd.r2 - sd.off2;
            if (ci_lo < 0 || ci_lo + sd.r0 > sd.gd0 || cj_lo < 0 || cj_lo + sd.r1 > sd.gd1 ||
                ck_lo < 0 || ck_lo + sd.r2 > sd.gd2) {
              return;
            }

            const std::size_t p0 = static_cast<std::size_t>(sd.pd0);
            const std::size_t pplane = p0 * static_cast<std::size_t>(sd.pd1);
            const std::size_t pidx = static_cast<std::size_t>(sd.ps2 + 1 + k) * pplane +
                                     static_cast<std::size_t>(sd.ps1 + 1 + j) * p0 +
                                     static_cast<std::size_t>(sd.ps0 + 1 + i);
            const std::size_t ps = sd.parent_stride;
            // Parent specific internal energy floor after removing KE and B^2/(2*rho).
            const Real rho_bar = sd.d_parent[static_cast<std::size_t>(sd.dens_f) * ps + pidx];
            const Real E_bar = sd.d_parent[static_cast<std::size_t>(sd.te_f) * ps + pidx];
            const Real vx_bar = sd.d_parent[static_cast<std::size_t>(sd.v1_f) * ps + pidx];
            const Real vy_bar = (sd.v2_f >= 0)
                                    ? sd.d_parent[static_cast<std::size_t>(sd.v2_f) * ps + pidx]
                                    : Real(0.0);
            const Real vz_bar = (sd.v3_f >= 0)
                                    ? sd.d_parent[static_cast<std::size_t>(sd.v3_f) * ps + pidx]
                                    : Real(0.0);
            Real emag_bar = Real(0.0);
            if (sd.use_mhd && sd.b1_f >= 0 && sd.b2_f >= 0 && sd.b3_f >= 0 && rho_bar > Real(0.0)) {
              const Real bx = sd.d_parent[static_cast<std::size_t>(sd.b1_f) * ps + pidx];
              const Real by = sd.d_parent[static_cast<std::size_t>(sd.b2_f) * ps + pidx];
              const Real bz = sd.d_parent[static_cast<std::size_t>(sd.b3_f) * ps + pidx];
              emag_bar = Real(0.5) * (bx * bx + by * by + bz * bz) / rho_bar;
            }
            const Real eint_bar =
                E_bar - Real(0.5) * (vx_bar * vx_bar + vy_bar * vy_bar + vz_bar * vz_bar) -
                emag_bar;
            if (!(eint_bar > Real(0.0))) {
              return;
            }
            const Real e_floor = enzo::min(tiny_e, Real(0.1) * eint_bar);

            // Scan refined child sub-cells for minimum gamma keeping eint >= e_floor.
            const std::size_t cs = sd.child_stride;
            const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
            const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
            Real gamma = Real(1.0);
            for (int k1 = 0; k1 < sd.r2; ++k1) {
              const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
              for (int j1 = 0; j1 < sd.r1; ++j1) {
                const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                for (int i1 = 0; i1 < sd.r0; ++i1) {
                  const std::size_t cu = row + static_cast<std::size_t>(ci_lo + i1);
                  const Real rho_c = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cs + cu];
                  const Real E_c = sd.d_child[static_cast<std::size_t>(sd.te_f) * cs + cu];
                  const Real vx_c = sd.d_child[static_cast<std::size_t>(sd.v1_f) * cs + cu];
                  const Real vy_c = (sd.v2_f >= 0)
                                        ? sd.d_child[static_cast<std::size_t>(sd.v2_f) * cs + cu]
                                        : Real(0.0);
                  const Real vz_c = (sd.v3_f >= 0)
                                        ? sd.d_child[static_cast<std::size_t>(sd.v3_f) * cs + cu]
                                        : Real(0.0);
                  Real emag_c = Real(0.0);
                  if (sd.use_mhd && sd.b1_f >= 0 && sd.b2_f >= 0 && sd.b3_f >= 0 &&
                      rho_c > Real(0.0)) {
                    const Real bx = sd.d_child[static_cast<std::size_t>(sd.b1_f) * cs + cu];
                    const Real by = sd.d_child[static_cast<std::size_t>(sd.b2_f) * cs + cu];
                    const Real bz = sd.d_child[static_cast<std::size_t>(sd.b3_f) * cs + cu];
                    emag_c = Real(0.5) * (bx * bx + by * by + bz * bz) / rho_c;
                  }
                  gamma = enzo::min(gamma, enzo::prolong::non_def_child_energy_positivity_gamma(
                                               E_bar, vx_bar, vy_bar, vz_bar, E_c, vx_c, vy_c, vz_c,
                                               emag_c, e_floor));
                }
              }
            }

            // Blend total energy and velocities toward parent mean when gamma < 1.
            if (gamma < Real(1.0)) {
              for (int k1 = 0; k1 < sd.r2; ++k1) {
                const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
                for (int j1 = 0; j1 < sd.r1; ++j1) {
                  const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                  for (int i1 = 0; i1 < sd.r0; ++i1) {
                    const std::size_t cu = row + static_cast<std::size_t>(ci_lo + i1);
                    Real &E_c = sd.d_child[static_cast<std::size_t>(sd.te_f) * cs + cu];
                    E_c = E_bar + gamma * (E_c - E_bar);
                    Real &vx_c = sd.d_child[static_cast<std::size_t>(sd.v1_f) * cs + cu];
                    vx_c = vx_bar + gamma * (vx_c - vx_bar);
                    if (sd.v2_f >= 0) {
                      Real &vy_c = sd.d_child[static_cast<std::size_t>(sd.v2_f) * cs + cu];
                      vy_c = vy_bar + gamma * (vy_c - vy_bar);
                    }
                    if (sd.v3_f >= 0) {
                      Real &vz_c = sd.d_child[static_cast<std::size_t>(sd.v3_f) * cs + cu];
                      vz_c = vz_bar + gamma * (vz_c - vz_bar);
                    }
                  }
                }
              }
            }
          });
    }
  }

  // Step 4: Download device error flag and invalidate cached RT/H2I state.
  const std::int32_t final_err =
      on_device ? pack.download_scalar(s_err, 0, enzo::target::FieldGroupIndex::kCount) : host_err;
  if (final_err != 0) {
    ENZO_VFAIL("P{}: Prolongation error ({}) interpolating field values for Grid ID {}.\n",
               MyProcessorNumber, final_err, batch_children[0]->GetGridID())
  }

  for (grid *child : batch_children) {
#ifdef TRANSFER
    child->MarkRTFieldsDirty();
    child->MarkKdissH2IDirty();
#endif
    child->DebugCheck("InterpolateFieldValues (after)");
  }
  return SUCCESS;
}

}  // namespace

// Batch-prolongate rank-local child subgrids from their parent grids on the GPU.
// Inputs: Subgrids[], local_indices[0..count-1], OldFineLevel, MetaData (passed
// through to scalar InterpolateFieldValues for ineligible subgrids or when GPU
// offload, MHDCT, or RandomForcing prevents batching). Sets child->Time = parent->Time,
// acquires parent kBaryons ReadOnly and child kBaryons WriteOverwrite on device, and
// launches Kernel 1/2 via run_ifv_prolong_batch_exec.
int grid::InterpolateFieldValuesBatch(HierarchyEntry *Subgrids[], const int *local_indices,
                                      int count, LevelHierarchyEntry *OldFineLevel,
                                      TopGridData *MetaData) {
  if (count <= 0 || Subgrids == NULL || local_indices == NULL) {
    return SUCCESS;
  }
  if (!enzo::target::gpu_active() || enzo::hydro::is_mhd_ct(HydroMethod) || RandomForcing) {
    for (int idx = 0; idx < count; ++idx) {
      const int sg = local_indices[idx];
      if (Subgrids[sg]->GridData->InterpolateFieldValues(Subgrids[sg]->ParentGrid->GridData,
                                                         OldFineLevel, MetaData) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  // Stage per-subgrid descriptors and tile lists for one combined device launch,
  // reusing host vectors and deduplicating identical baryon field schemas so all
  // matching subgrids share one compact IfvFieldMeta table (meta_off = 0).
  static thread_local std::vector<IfvSubDesc> h_subs;
  static thread_local std::vector<IfvFieldMeta> h_metas;
  static thread_local std::vector<enzo::batch::BatchTile> h_tiles1;
  static thread_local std::vector<enzo::batch::BatchTile> h_tiles2;
  static thread_local std::vector<grid *> batch_children;
  h_subs.clear();
  h_metas.clear();
  h_tiles1.clear();
  h_tiles2.clear();
  batch_children.clear();
  h_subs.reserve(static_cast<std::size_t>(count));
  batch_children.reserve(static_cast<std::size_t>(count));

  bool have_schema = false;
  bool cached_eligible = false;
  int cached_rank = -1;
  int cached_nbf = -1;
  int cached_cproc = -1;
  int cached_pproc = -1;
  int cached_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  int cached_sob[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  int cached_densfield = -1;
  int cached_meta_off = -1;
  int cached_d_n = -1, cached_ge_n = -1, cached_te_n = -1;
  int cached_v1_n = -1, cached_v2_n = -1, cached_v3_n = -1;
  int cached_b1_n = -1, cached_b2_n = -1, cached_b3_n = -1;
  const int use_mhd_flag = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
  const int dual_energy_flag = DualEnergyFormalism ? 1 : 0;

  for (int idx = 0; idx < count; ++idx) {
    const int sg = local_indices[idx];
    grid *child = Subgrids[sg]->GridData;
    grid *parent = Subgrids[sg]->ParentGrid->GridData;
    const int nbf = child->NumberOfBaryonFields;

    const bool same_schema =
        have_schema && child->GridRank == cached_rank && nbf == cached_nbf &&
        child->ProcessorNumber == cached_cproc && parent->ProcessorNumber == cached_pproc &&
        (nbf <= 0 || std::memcmp(child->FieldType, cached_ft,
                                 static_cast<std::size_t>(nbf) * sizeof(int)) == 0);
    if (!same_schema) {
      // Mark SecondOrderB positivity/monotonicity or Zeus staggered-velocity face flags.
      for (int f = 0; f < nbf; ++f) {
        cached_ft[f] = child->FieldType[f];
        cached_sob[f] = 0;
      }
      if (InterpolationMethod == SecondOrderB) {
        for (int f = 0; f < nbf; ++f) {
          cached_sob[f] = 2;
        }
      }
      if (HydroMethod == Zeus_Hydro) {
        for (int f = 0; f < nbf; ++f) {
          if (child->FieldType[f] >= Velocity1 && child->FieldType[f] <= Velocity3) {
            cached_sob[f] = child->FieldType[f] - Velocity1 + 1;
          } else {
            cached_sob[f] = 0;
          }
        }
      }
      cached_rank = child->GridRank;
      cached_nbf = nbf;
      cached_cproc = child->ProcessorNumber;
      cached_pproc = parent->ProcessorNumber;
      cached_eligible =
          ifv_subgrid_gpu_eligible(child->GridRank, nbf, child->ProcessorNumber,
                                   parent->ProcessorNumber, child->FieldType, cached_sob);
      cached_meta_off = -1;
      cached_densfield = -1;
      have_schema = true;
    }

    if (!cached_eligible) {
      if (child->InterpolateFieldValues(parent, OldFineLevel, MetaData) == FAIL) {
        return FAIL;
      }
      continue;
    }

    child->Time = parent->Time;
    if (cached_densfield < 0) {
      cached_densfield = FindField(Density, child->FieldType, nbf);
      if (cached_densfield < 0) {
        ENZO_FAIL("No density field!");
      }
    }

    // Compute halo-padded parent bounds and ensure device-resident baryon slabs.
    int Refinement[3] = {1, 1, 1};
    int Offset[3] = {0, 0, 0};
    int ParentStartIndex[3] = {0, 0, 0};
    int ParentTempDim[3] = {1, 1, 1};
    int GridSize = 1;
    compute_ifv_subgrid_geometry(child, parent, Refinement, Offset, ParentStartIndex, ParentTempDim,
                                 GridSize);

    if (!parent->IsBaryonsStrictlyDeviceResident()) {
      parent->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    if (child->BaryonSlab_ == NULL) {
      child->AllocateBaryonSlab(nbf, GridSize, false);
    }
    child->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);

    const Real *d_parent_ptr = parent->GetDeviceBaryonSlab();
    Real *d_child_ptr = child->GetDeviceBaryonSlab();
    if (d_child_ptr == nullptr || d_parent_ptr == nullptr) {
      if (child->InterpolateFieldValues(parent, OldFineLevel, MetaData) == FAIL) {
        return FAIL;
      }
      continue;
    }

    // Register descriptor, reusing deduplicated IfvFieldMeta entries when schema matches.
    IfvSubDesc sd{};
    if (cached_meta_off < 0) {
      populate_subgrid_desc(child, nbf, cached_densfield, child->FieldType, cached_sob, Refinement,
                            Offset, ParentStartIndex, ParentTempDim, parent->GridDimension[0],
                            parent->GridDimension[1],
                            static_cast<std::size_t>(parent->GetBaryonFieldStride()), d_parent_ptr,
                            d_child_ptr, h_metas, sd);
      cached_meta_off = sd.meta_off;
      cached_d_n = sd.dens_f;
      cached_ge_n = sd.ge_f;
      cached_te_n = sd.te_f;
      cached_v1_n = sd.v1_f;
      cached_v2_n = sd.v2_f;
      cached_v3_n = sd.v3_f;
      cached_b1_n = sd.b1_f;
      cached_b2_n = sd.b2_f;
      cached_b3_n = sd.b3_f;
    } else {
      sd.d_child = d_child_ptr;
      sd.d_parent = d_parent_ptr;
      sd.child_stride = static_cast<std::size_t>(child->GetBaryonFieldStride());
      sd.parent_stride = static_cast<std::size_t>(parent->GetBaryonFieldStride());
      sd.gd0 = child->GetGridDimension(0);
      sd.gd1 = child->GetGridDimension(1);
      sd.gd2 = child->GetGridDimension(2);
      sd.gplane = sd.gd0 * sd.gd1;
      sd.gsize = sd.gplane * sd.gd2;
      sd.pd0 = parent->GridDimension[0];
      sd.pd1 = parent->GridDimension[1];
      sd.ps0 = ParentStartIndex[0];
      sd.ps1 = ParentStartIndex[1];
      sd.ps2 = ParentStartIndex[2];
      sd.cdim0 = ParentTempDim[0] - 2;
      sd.cdim1 = ParentTempDim[1] - 2;
      sd.cdim2 = ParentTempDim[2] - 2;
      sd.cplane = sd.cdim0 * sd.cdim1;
      sd.ncoarse = sd.cplane * sd.cdim2;
      sd.r0 = Refinement[0];
      sd.r1 = Refinement[1];
      sd.r2 = Refinement[2];
      sd.off0 = Offset[0];
      sd.off1 = Offset[1];
      sd.off2 = Offset[2];
      sd.nbf = nbf;
      sd.meta_off = cached_meta_off;
      sd.dens_f = cached_d_n;
      sd.conservative_interp = (ConservativeInterpolation && cached_densfield >= 0) ? 1 : 0;
      sd.dual_energy = dual_energy_flag;
      sd.use_mhd = use_mhd_flag;
      sd.ge_f = cached_ge_n;
      sd.te_f = cached_te_n;
      sd.v1_f = cached_v1_n;
      sd.v2_f = cached_v2_n;
      sd.v3_f = cached_v3_n;
      sd.b1_f = cached_b1_n;
      sd.b2_f = cached_b2_n;
      sd.b3_f = cached_b3_n;
    }

    const int sub_idx = static_cast<int>(h_subs.size());
    h_subs.push_back(sd);
    batch_children.push_back(child);

    enzo::batch::append_batch_tiles(
        h_tiles1, static_cast<std::int32_t>(sub_idx),
        static_cast<std::int64_t>(nbf) * static_cast<std::int64_t>(sd.ncoarse));
    if (sd.conservative_interp || sd.dual_energy) {
      enzo::batch::append_batch_tiles(h_tiles2, static_cast<std::int32_t>(sub_idx),
                                      static_cast<std::int64_t>(sd.gsize));
    }
  }

  return run_ifv_prolong_batch_exec(h_subs, h_metas, h_tiles1, h_tiles2, batch_children,
                                    /*on_device=*/true);
}

// Prolongate all subgrids in a level across MPI ranks using contiguous sub-brick
// packing and overlapped local/remote batch execution.
//
// Avoids full-parent D2H transfers and avoids mutating remote ParentGrid->BaryonField
// arrays: each sending rank packs only the halo-padded coarse brick required by each
// remote child directly on device (or OpenMP host) into SendRecvSlabPair slabs, posts
// non-blocking MPI_Irecv/MPI_Isend on Tag::kInterpolateCrossRankBatch, overlaps
// rank-local batch prolongation while bricks are in flight, and prolongates all
// received bricks in one GPU/OpenMP batch. Ineligible subgrids (1D/2D or 5-point HP)
// use the 3-phase ExchangeContext fallback; MHDCT and RandomForcing return FAIL so
// the caller falls back to the 2-stage ExchangeContext + MHD_CID path.
//
// Algorithm steps:
//   Step 1: Classify subgrids into local batch, send/recv peer brick maps, or fallback.
//   Step 2: Allocate slab spans, post MPI_Irecv, pack outgoing bricks, sync D2H, and
//           post MPI_Isend.
//   Step 3: Overlap rank-local prolongation while cross-rank MPI transfers are in flight.
//   Step 4: Wait on MPI requests, sync received bricks H2D, and prolongate remote batch.
//   Step 5: Run 3-phase ExchangeContext fallback for ineligible subgrids.
//
// Residency & invariants: Caller guarantees parent baryon data are valid on each owning
// rank; child->Time is synchronized to parent->Time for every subgrid in Subgrids[].
int grid::InterpolateFieldValuesCrossRankBatch(HierarchyEntry *Subgrids[], int subgrid_count,
                                               LevelHierarchyEntry *OldFineLevel,
                                               TopGridData *MetaData) {
  if (subgrid_count <= 0 || Subgrids == NULL) {
    return SUCCESS;
  }

  const bool on_dev = enzo::target::gpu_active();
  const bool is_mhdct = enzo::hydro::is_mhd_ct(HydroMethod);
  if (is_mhdct || RandomForcing) {
    return FAIL;  // Caller falls back to 2-stage ExchangeContext + MHD_CID / RandomForcing path.
  }

  struct XrankBrickItem {
    int sg = -1;
    int peer = -1;
    int nbf = 0;
    int densfield = -1;
    int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
    int Refinement[3] = {1, 1, 1};
    int Offset[3] = {0, 0, 0};
    int ParentStartIndex[3] = {0, 0, 0};
    int ParentTempDim[3] = {1, 1, 1};
    int GridSize = 1;
    std::size_t brick_vol = 0;
    std::size_t brick_elems = 0;
    std::size_t slab_offset = 0;
  };

  // Step 1: Classify subgrids into local batch, cross-rank brick maps, or fallback.
  std::vector<int> local_batch_sgs;
  std::vector<int> fallback_sgs;
  std::map<int, std::vector<XrankBrickItem>> send_by_peer;
  std::map<int, std::vector<XrankBrickItem>> recv_by_peer;

  for (int sg = 0; sg < subgrid_count; ++sg) {
    grid *child = Subgrids[sg]->GridData;
    grid *parent = Subgrids[sg]->ParentGrid->GridData;
    child->Time = parent->Time;

    const int nbf = child->NumberOfBaryonFields;
    if (nbf <= 0) {
      continue;
    }

    int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
    if (InterpolationMethod == SecondOrderB) {
      for (int f = 0; f < nbf; ++f) {
        SecondOrderBFlag[f] = 2;
      }
    }
    if (HydroMethod == Zeus_Hydro) {
      for (int f = 0; f < nbf; ++f) {
        if (child->FieldType[f] >= Velocity1 && child->FieldType[f] <= Velocity3) {
          SecondOrderBFlag[f] = child->FieldType[f] - Velocity1 + 1;
        }
      }
    }

    // Route eligible pairs by owning rank; non-participating pairs are skipped.
    if (!ifv_subgrid_method_eligible(child->GridRank, nbf, child->FieldType, SecondOrderBFlag)) {
      fallback_sgs.push_back(sg);
      continue;
    }

    const int p_child = child->ReturnProcessorNumber();
    const int p_parent = parent->ReturnProcessorNumber();
    if (p_child == p_parent) {
      if (p_child == MyProcessorNumber) {
        local_batch_sgs.push_back(sg);
      }
      continue;
    }
    if (p_child != MyProcessorNumber && p_parent != MyProcessorNumber) {
      continue;
    }

    const int densfield = FindField(Density, child->FieldType, nbf);
    if (densfield < 0) {
      ENZO_FAIL("No density field!");
    }

    // Record halo-padded coarse brick geometry in send_by_peer or recv_by_peer.
    XrankBrickItem item{};
    item.sg = sg;
    item.nbf = nbf;
    item.densfield = densfield;
    for (int f = 0; f < nbf; ++f) {
      item.SecondOrderBFlag[f] = SecondOrderBFlag[f];
    }
    compute_ifv_subgrid_geometry(child, parent, item.Refinement, item.Offset, item.ParentStartIndex,
                                 item.ParentTempDim, item.GridSize);
    item.brick_vol = static_cast<std::size_t>(item.ParentTempDim[0]) *
                     static_cast<std::size_t>(item.ParentTempDim[1]) *
                     static_cast<std::size_t>(item.ParentTempDim[2]);
    item.brick_elems = static_cast<std::size_t>(nbf) * item.brick_vol;

    if (p_parent == MyProcessorNumber) {
      item.peer = p_child;
      send_by_peer[p_child].push_back(item);
    } else {
      item.peer = p_child;
      recv_by_peer[p_parent].push_back(item);
    }
  }

#ifdef USE_MPI
  // NodeGpuIpcP2P::ensure_initialized() is collective over MPI_COMM_WORLD on its first call;
  // invoke it before any rank-local empty-peer early return so P >= 3 ranks never deadlock.
  if (on_dev && NumberOfProcessors > 1) {
    (void)enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault).ensure_initialized();
  }
#endif

  // Fast path: when all subgrids are parent-colocated on device with zero cross-rank
  // bricks or fallback grids, delegate directly to `InterpolateFieldValuesBatch`
  // (deduplicated IfvFieldMeta + strict-residency fast path).
  if (on_dev && send_by_peer.empty() && recv_by_peer.empty() && fallback_sgs.empty()) {
    if (local_batch_sgs.empty()) {
      return SUCCESS;
    }
    return grid::InterpolateFieldValuesBatch(Subgrids, local_batch_sgs.data(),
                                             static_cast<int>(local_batch_sgs.size()),
                                             OldFineLevel, MetaData);
  }

  // Step 2: Pack outgoing coarse sub-bricks directly on GPU (zero full-parent D2H) or
  // OpenMP host, and launch non-blocking MPI_Irecv / MPI_Isend spans.
  std::size_t total_send_elems = 0;
  std::vector<std::pair<int, std::pair<std::size_t, std::size_t>>> send_spans;
  for (auto &kv : send_by_peer) {
    const std::size_t peer_off = total_send_elems;
    for (XrankBrickItem &it : kv.second) {
      it.slab_offset = total_send_elems;
      total_send_elems += it.brick_elems;
    }
    send_spans.push_back({kv.first, {peer_off, total_send_elems - peer_off}});
  }

  std::size_t total_recv_elems = 0;
  std::vector<std::pair<int, std::pair<std::size_t, std::size_t>>> recv_spans;
  for (auto &kv : recv_by_peer) {
    const std::size_t peer_off = total_recv_elems;
    for (XrankBrickItem &it : kv.second) {
      it.slab_offset = total_recv_elems;
      total_recv_elems += it.brick_elems;
    }
    recv_spans.push_back({kv.first, {peer_off, total_recv_elems - peer_off}});
  }

  // Allocate contiguous send/recv slabs and prepare hybrid NVLink IPC / MPI receives.
#ifdef USE_MPI
  auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
  const bool use_gpu_ipc = (on_dev && NumberOfProcessors > 1 && gipc.ensure_initialized());
  bool all_ipc_send = use_gpu_ipc;
  bool all_ipc_recv = use_gpu_ipc;
  if (use_gpu_ipc) {
    for (const auto &sp : send_spans) {
      if (sp.second.second > 0 && !gipc.is_intra_node_peer(sp.first)) {
        all_ipc_send = false;
        break;
      }
    }
    for (const auto &sp : recv_spans) {
      if (sp.second.second > 0 && !gipc.is_intra_node_peer(sp.first)) {
        all_ipc_recv = false;
        break;
      }
    }
  }
  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send_elems, on_dev, all_ipc_send);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv_elems, on_dev, all_ipc_recv);
  enzo::mpi::GpuPeerSpanExchange<Real> gpu_ipc_xfer(enzo::mpi::GpuIpcChannelId::kDefault);
  std::vector<MPI_Request> mpi_reqs;
  if (use_gpu_ipc) {
    gpu_ipc_xfer.prepare_custom(
        send_spans, recv_spans, [](const auto &sp) { return sp.first; },
        [](const auto &sp) { return sp.second.first; },
        [](const auto &sp) { return sp.second.second; }, recv_slab, enzo::mpi_type<Real>(),
        enzo::mpi::Tag::kInterpolateCrossRankBatch, MPI_COMM_WORLD);
  } else if (NumberOfProcessors > 1) {
    for (const auto &sp : recv_spans) {
      if (sp.second.second > 0) {
        enzo::mpi::irecv_large(
            recv_slab.mpi_ptr() + sp.second.first, sp.second.second, enzo::mpi_type<Real>(),
            sp.first, enzo::mpi::Tag::kInterpolateCrossRankBatch, MPI_COMM_WORLD, mpi_reqs);
      }
    }
  }
#else
  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send_elems, on_dev);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv_elems, on_dev);
#endif

  // Build coarse-brick copy descriptors from owning parent slabs into send_slab.
  if (total_send_elems > 0) {
    std::vector<IfvPackBrickDesc> pack_descs;
    std::vector<enzo::batch::BatchTile> pack_tiles;
    Real *dst_base = on_dev ? send_slab.device_ptr() : send_slab.host_ptr();

    for (const auto &kv : send_by_peer) {
      for (const XrankBrickItem &it : kv.second) {
        grid *parent = Subgrids[it.sg]->ParentGrid->GridData;
        if (on_dev) {
          parent->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        } else {
          parent->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        }
        const Real *src_slab = on_dev ? parent->GetDeviceBaryonSlab() : parent->BaryonSlab_;
        if (src_slab == nullptr) {
          parent->RepackBaryonSlab(parent->NumberOfBaryonFields, parent->GetGridSize());
          if (on_dev) {
            parent->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
          }
          src_slab = on_dev ? parent->GetDeviceBaryonSlab() : parent->BaryonSlab_;
        }
        // Record parent slab slice and coarse brick bounds for the gather kernel.
        IfvPackBrickDesc pd{};
        pd.src_slab = src_slab;
        pd.dst_brick = dst_base + it.slab_offset;
        pd.src_stride = static_cast<std::size_t>(parent->GetBaryonFieldStride());
        pd.brick_vol = it.brick_vol;
        pd.pd0 = parent->GridDimension[0];
        pd.pd1 = parent->GridDimension[1];
        pd.ps0 = it.ParentStartIndex[0];
        pd.ps1 = it.ParentStartIndex[1];
        pd.ps2 = it.ParentStartIndex[2];
        pd.td0 = it.ParentTempDim[0];
        pd.td1 = it.ParentTempDim[1];
        pd.td2 = it.ParentTempDim[2];
        pd.tplane = pd.td0 * pd.td1;
        pd.nbf = it.nbf;

        const std::int32_t didx = static_cast<std::int32_t>(pack_descs.size());
        pack_descs.push_back(pd);
        enzo::batch::append_batch_tiles(pack_tiles, didx,
                                        static_cast<std::int64_t>(it.brick_elems));
      }
    }

    // Stage brick descriptors on device and launch one fused gather kernel.
    enzo::staging::StagingPack ppack;
    const IfvPackBrickDesc *pdesc_ptr = pack_descs.data();
    const enzo::batch::BatchTile *ptile_ptr = pack_tiles.data();
    if (on_dev) {
      const auto sl_pd = ppack.reserve<IfvPackBrickDesc>(pack_descs);
      const auto sl_pt = ppack.reserve<enzo::batch::BatchTile>(pack_tiles);
      ppack.allocate();
      ppack.copy_in(sl_pd, pack_descs);
      ppack.copy_in(sl_pt, pack_tiles);
      ppack.upload(0, enzo::target::FieldGroupIndex::kCount);
      pdesc_ptr = ppack.device_ptr(sl_pd);
      ptile_ptr = ppack.device_ptr(sl_pt);
    }

    enzo::batch::for_each_tiled_batch<256>(
        ptile_ptr, pack_tiles.size(), [=](std::int32_t didx, std::int64_t elem_i64) {
          const IfvPackBrickDesc pd = pdesc_ptr[didx];
          const std::size_t tot = static_cast<std::size_t>(pd.nbf) * pd.brick_vol;
          if (elem_i64 < 0 || static_cast<std::size_t>(elem_i64) >= tot) {
            return;
          }
          const std::size_t elem = static_cast<std::size_t>(elem_i64);
          const int f = static_cast<int>(elem / pd.brick_vol);
          const int rem = static_cast<int>(elem - static_cast<std::size_t>(f) * pd.brick_vol);
          int bi = 0, bj = 0, bk = 0;
          enzo::geo::unflatten_3d_plane(rem, pd.td0, pd.tplane, bi, bj, bk);
          const std::size_t sidx =
              (static_cast<std::size_t>(pd.ps2 + bk) * static_cast<std::size_t>(pd.pd1) +
               static_cast<std::size_t>(pd.ps1 + bj)) *
                  static_cast<std::size_t>(pd.pd0) +
              static_cast<std::size_t>(pd.ps0 + bi);
          pd.dst_brick[elem] = pd.src_slab[static_cast<std::size_t>(f) * pd.src_stride + sidx];
        });

    // Copy packed bricks D2H when on device without GPU IPC, then post sends.
#ifdef USE_MPI
    if (on_dev && !use_gpu_ipc) {
      send_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kBaryons);
    }
#else
    if (on_dev) {
      send_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kBaryons);
    }
#endif
  }

#ifdef USE_MPI
  if (use_gpu_ipc) {
    gpu_ipc_xfer.send(send_slab, 0, enzo::target::FieldGroupIndex::kBaryons);
  } else if (NumberOfProcessors > 1) {
    for (const auto &sp : send_spans) {
      if (sp.second.second > 0) {
        enzo::mpi::isend_large(
            send_slab.mpi_ptr() + sp.second.first, sp.second.second, enzo::mpi_type<Real>(),
            sp.first, enzo::mpi::Tag::kInterpolateCrossRankBatch, MPI_COMM_WORLD, mpi_reqs);
      }
    }
  }
#endif

  // Step 3: Overlap local (p_child == p_parent == MyProcessorNumber) prolongation
  // while cross-rank sub-bricks are in flight.
  if (!local_batch_sgs.empty()) {
    std::vector<IfvSubDesc> loc_subs;
    std::vector<IfvFieldMeta> loc_metas;
    std::vector<enzo::batch::BatchTile> loc_t1;
    std::vector<enzo::batch::BatchTile> loc_t2;
    std::vector<grid *> loc_children;
    loc_subs.reserve(local_batch_sgs.size());
    loc_children.reserve(local_batch_sgs.size());

    for (int sg : local_batch_sgs) {
      grid *child = Subgrids[sg]->GridData;
      grid *parent = Subgrids[sg]->ParentGrid->GridData;
      const int nbf = child->NumberOfBaryonFields;
      const int densfield = FindField(Density, child->FieldType, nbf);
      if (densfield < 0) {
        ENZO_FAIL("No density field!");
      }
      int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
      if (InterpolationMethod == SecondOrderB) {
        for (int f = 0; f < nbf; ++f)
          SecondOrderBFlag[f] = 2;
      }
      if (HydroMethod == Zeus_Hydro) {
        for (int f = 0; f < nbf; ++f) {
          if (child->FieldType[f] >= Velocity1 && child->FieldType[f] <= Velocity3) {
            SecondOrderBFlag[f] = child->FieldType[f] - Velocity1 + 1;
          }
        }
      }
      // Compute halo-padded geometry and acquire matched device or host slabs.
      int Ref[3], Off[3], PStart[3], PTempDim[3], GSize = 1;
      compute_ifv_subgrid_geometry(child, parent, Ref, Off, PStart, PTempDim, GSize);

      if (on_dev) {
        if (!parent->IsBaryonsStrictlyDeviceResident()) {
          parent->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        }
        if (child->BaryonSlab_ == NULL) {
          child->AllocateBaryonSlab(nbf, GSize, false);
        }
        child->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
      } else {
        parent->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        if (parent->BaryonSlab_ == nullptr) {
          parent->RepackBaryonSlab(parent->NumberOfBaryonFields, parent->GetGridSize());
        }
        if (child->BaryonSlab_ == NULL) {
          child->AllocateBaryonSlab(nbf, GSize, false);
        }
        child->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
      }

      // Populate descriptor and enqueue coarse-cell and cell-wise post-pass tiles.
      const Real *p_ptr = on_dev ? parent->GetDeviceBaryonSlab() : parent->BaryonSlab_;
      Real *c_ptr = on_dev ? child->GetDeviceBaryonSlab() : child->BaryonSlab_;
      IfvSubDesc sd{};
      populate_subgrid_desc(child, nbf, densfield, child->FieldType, SecondOrderBFlag, Ref, Off,
                            PStart, PTempDim, parent->GridDimension[0], parent->GridDimension[1],
                            static_cast<std::size_t>(parent->GetBaryonFieldStride()), p_ptr, c_ptr,
                            loc_metas, sd);
      const int sub_idx = static_cast<int>(loc_subs.size());
      loc_subs.push_back(sd);
      loc_children.push_back(child);
      enzo::batch::append_batch_tiles(
          loc_t1, static_cast<std::int32_t>(sub_idx),
          static_cast<std::int64_t>(nbf) * static_cast<std::int64_t>(sd.ncoarse));
      if (sd.conservative_interp || sd.dual_energy) {
        enzo::batch::append_batch_tiles(loc_t2, static_cast<std::int32_t>(sub_idx),
                                        static_cast<std::int64_t>(sd.gsize));
      }
    }

    if (run_ifv_prolong_batch_exec(loc_subs, loc_metas, loc_t1, loc_t2, loc_children, on_dev) ==
        FAIL) {
      return FAIL;
    }
  }

  // Step 4: Complete non-blocking MPI sub-brick wave and prolongate all received
  // cross-rank subgrids in one GPU/OpenMP batch (no remote ParentGrid mutation).
#ifdef USE_MPI
  if (use_gpu_ipc) {
    gpu_ipc_xfer.finish_recv(send_slab, recv_slab, 0, enzo::target::FieldGroupIndex::kBaryons);
  } else if (!mpi_reqs.empty()) {
    if (MPI_Waitall(static_cast<int>(mpi_reqs.size()), mpi_reqs.data(), MPI_STATUSES_IGNORE) !=
        MPI_SUCCESS) {
      ENZO_FAIL("InterpolateFieldValuesCrossRankBatch: MPI_Waitall failed.\n");
    }
  }
#endif

  if (total_recv_elems > 0) {
#ifdef USE_MPI
    if (on_dev && !use_gpu_ipc) {
      recv_slab.sync_h2d(0, enzo::target::FieldGroupIndex::kBaryons);
    }
#else
    if (on_dev) {
      recv_slab.sync_h2d(0, enzo::target::FieldGroupIndex::kBaryons);
    }
#endif
    const Real *recv_base = on_dev ? recv_slab.device_ptr() : recv_slab.host_ptr();
    const int zero3[3] = {0, 0, 0};

    std::vector<IfvSubDesc> rem_subs;
    std::vector<IfvFieldMeta> rem_metas;
    std::vector<enzo::batch::BatchTile> rem_t1;
    std::vector<enzo::batch::BatchTile> rem_t2;
    std::vector<grid *> rem_children;

    // Allocate child slabs, bind received brick slices, and enqueue prolongation tiles.
    for (const auto &kv : recv_by_peer) {
      for (const XrankBrickItem &it : kv.second) {
        grid *child = Subgrids[it.sg]->GridData;
        if (child->BaryonSlab_ == NULL) {
          child->AllocateBaryonSlab(it.nbf, it.GridSize, false);
        }
        if (on_dev) {
          child->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
        } else {
          child->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
        }
        Real *c_ptr = on_dev ? child->GetDeviceBaryonSlab() : child->BaryonSlab_;
        IfvSubDesc sd{};
        populate_subgrid_desc(child, it.nbf, it.densfield, child->FieldType, it.SecondOrderBFlag,
                              it.Refinement, it.Offset, zero3, it.ParentTempDim,
                              it.ParentTempDim[0], it.ParentTempDim[1], it.brick_vol,
                              recv_base + it.slab_offset, c_ptr, rem_metas, sd);
        const int sub_idx = static_cast<int>(rem_subs.size());
        rem_subs.push_back(sd);
        rem_children.push_back(child);
        enzo::batch::append_batch_tiles(
            rem_t1, static_cast<std::int32_t>(sub_idx),
            static_cast<std::int64_t>(it.nbf) * static_cast<std::int64_t>(sd.ncoarse));
        if (sd.conservative_interp || sd.dual_energy) {
          enzo::batch::append_batch_tiles(rem_t2, static_cast<std::int32_t>(sub_idx),
                                          static_cast<std::int64_t>(sd.gsize));
        }
      }
    }

    if (run_ifv_prolong_batch_exec(rem_subs, rem_metas, rem_t1, rem_t2, rem_children, on_dev) ==
        FAIL) {
      return FAIL;
    }
  }
#ifdef USE_MPI
  if (use_gpu_ipc) {
    gpu_ipc_xfer.finish_send();
  }
#endif

  // Step 5: Fallback non-blocking 3-phase ExchangeContext path for 1D/2D or HP subgrids.
  if (!fallback_sgs.empty()) {
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;
    for (int sg : fallback_sgs) {
      grid *child_g = Subgrids[sg]->GridData;
      grid *parent_g = Subgrids[sg]->ParentGrid->GridData;
      if (child_g->ReturnProcessorNumber() != parent_g->ReturnProcessorNumber()) {
        if (child_g->InterpolateFieldValues(parent_g, OldFineLevel, MetaData) == FAIL) {
          return FAIL;
        }
      }
    }
    CommunicationDirection = COMMUNICATION_SEND;
    for (int sg : fallback_sgs) {
      grid *child_g = Subgrids[sg]->GridData;
      grid *parent_g = Subgrids[sg]->ParentGrid->GridData;
      if (child_g->ReturnProcessorNumber() != parent_g->ReturnProcessorNumber()) {
        if (child_g->InterpolateFieldValues(parent_g, OldFineLevel, MetaData) == FAIL) {
          return FAIL;
        }
      } else if (child_g->ReturnProcessorNumber() == MyProcessorNumber) {
        parent_g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        if (child_g->InterpolateFieldValues(parent_g, OldFineLevel, MetaData) == FAIL) {
          return FAIL;
        }
      }
    }
    if (NumberOfProcessors > 1) {
      int CommunicationReceiveHandler(fluxes * *SubgridFluxesEstimate[] = NULL,
                                      int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                      TopGridData *MetaData = NULL);
      if (CommunicationReceiveHandler() == FAIL) {
        return FAIL;
      }
    }
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
  }

  return SUCCESS;
}

// Interpolate baryon (and MHDCT face-centered magnetic) field values from ParentGrid
// onto this grid, covering the full region including ghost zones.
//
// Supports SecondOrderA/B/C, FirstOrderA, and 5-point high-order PPM5/WENOZ schemes
// (prolong_field_hp), with optional ConservativeInterpolation (density-weighted
// prolongation followed by div3d and specific-field limiting). For MHDCT, copies
// staggered parent magnetic fields and calls mhd_interpolate plus MHD_CID (deferred
// when OldFineLevel is non-null during 2-stage RebuildHierarchy). Restores energy
// consistency via RestoreEnergyConsistency under DualEnergyFormalism, or applies the
// non-DEF parent-block positivity limiter when ConservativeInterpolation is active.
//
// Algorithm steps (within NumberOfBaryonFields > 0):
//   Compute parent-aligned bounds, halo padding (2 cells for HP stencils when in bounds,
//   else 1), and cross-rank MPI receive/send via CommunicationSendRegion.
//   Step 1: Copy required parent region into thread-local ParentTemp buffers.
//   Step 2: Multiply conservative fields by parent density via mult3d.
//   Step 3: Prolongate Density first so div3d can divide conserved fields back.
//   Step 4: Prolongate remaining fields (OpenMP parallel across fields when large),
//           divide by prolonged density, limit specific values, and copy to BaryonField.
//   Post-loop: Run MHDCT prolongation/MHD_CID, restore DEF or non-DEF energy
//              consistency, mark RT/H2I dirty, and free temporary remote parent fields.
//
// Residency & invariants: Executes on host (RequireOnHost kBaryons/kMhdCt); uses
// thread_local scratch vectors to avoid per-call heap churn. Synchronizes Time to
// ParentGrid->Time even when the grid is not owned by MyProcessorNumber.
int grid::InterpolateFieldValues(grid *ParentGrid, LevelHierarchyEntry *OldFineLevel,
                                 TopGridData *MetaData) {
  /* set grid time to the parent grid time */

  Time = ParentGrid->Time;

  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && ParentGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  int StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION];
  int ParentStartIndex[MAX_DIMENSION], ParentTempEndIndex[MAX_DIMENSION];
  int Refinement[MAX_DIMENSION], Offset[MAX_DIMENSION];
  int ZeroVector[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
  int ParentTempDim[MAX_DIMENSION], TempDim[MAX_DIMENSION];
  int ParentDim[MAX_DIMENSION];
  int ParentTempSize, WorkSize, TempSize, GridSize, One = 1, Zero = 0;
  int dim, field, interp_error;
  Real *TemporaryField, *TemporaryDensityField, *Work, *ParentTemp[MAX_NUMBER_OF_BARYON_FIELDS];

  if (NumberOfBaryonFields > 0) {
    interp_error = FALSE;

    /* Compute refinement factors and set zero. */

    ParentGrid->ComputeRefinementFactors(this, Refinement);
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ZeroVector[dim] = 0;

    /* Find density field */

    int densfield;
    if ((densfield = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("No density field!");
    }

    /* Set up array of flags if we are using SecondOrderB interpolation
       method.  These flags indicate if the quantity must always by > 0.
       For Zeus interpolation, they are overloaded as cell vs. face flags. */

    int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS];
    if (InterpolationMethod == SecondOrderB)
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (FieldType[field] == TotalEnergy || FieldType[field] == Pressure ||
            FieldType[field] == InternalEnergy)
          SecondOrderBFlag[field] = 2;  // enforce monotonicity
        else
          SecondOrderBFlag[field] = 2;  // enforce only positivity
        if (FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3)
          SecondOrderBFlag[field] = 2;  //  no positivity for velocity
      }
    if (HydroMethod == Zeus_Hydro) {
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3) {
          SecondOrderBFlag[field] = FieldType[field] - Velocity1 + 1;
        } else {
          SecondOrderBFlag[field] = 0;
        }
      }
    }

    /* Compute the start and end indicies (in this grid units) of this grid
       within it's parent */
    /* StartIndex = cells from left edge of parent active region
                          to left edge of grid total region
                  + boundary cells of parent grid (current grid units). */
    /*   EndIndex = cells from left  edge of parent active region
                          to right edge of grid total region
                  + boundary cells of parent grid (current grid units). */
    /* Ee adjust StartIndex and EndIndex to start and end at a parental
       cell edge - this means interpolating a larger region than is
       necessary. */

    ParentTempSize = TempSize = WorkSize = GridSize = 1;
    for (dim = 0; dim < GridRank; dim++) {
      StartIndex[dim] =
          enzo::nint((CellLeftEdge[dim][0] - ParentGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);
      EndIndex[dim] =
          enzo::nint((CellLeftEdge[dim][GridDimension[dim] - 1] +
                      CellWidth[dim][GridDimension[dim] - 1] - ParentGrid->CellLeftEdge[dim][0]) /
                     CellWidth[dim][0]) -
          1;

      /* Record the offset between the real StartIndex and the one adjusted
         to conform with the parent. */

      Offset[dim] = StartIndex[dim] - int(StartIndex[dim] / Refinement[dim]) * Refinement[dim];

      /* Adjust Start/end index to conform with parental cell edges. */

      StartIndex[dim] = int(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
      EndIndex[dim] = (int(EndIndex[dim] / Refinement[dim]) + 1) * Refinement[dim] - 1;

      /* Compute values for the ParentTemp fields. */

      ParentStartIndex[dim] = StartIndex[dim] / Refinement[dim];
      ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / Refinement[dim];
      ParentDim[dim] = ParentGrid->GridDimension[dim];

      /* Set the start and and end indicies to pass to interpolate. */

      ParentTempStartIndex[dim] = Refinement[dim];
      ParentTempEndIndex[dim] = Refinement[dim] * (ParentTempDim[dim] + 1) - 1;

      /* Add padding cells to each side of ParentTemp (2 for 5-point HP prolongation when
         in bounds, else 1 with safe clamping inside prolong_field_hp). */

      const bool use_hp_prolong =
          !enzo::hydro::is_mhd_ct(HydroMethod) &&
          (InterpolationMethod == FourthOrderPPM5 || InterpolationMethod == FifthOrderWENOZ);
      const int n_coarse_dim = ParentTempDim[dim];
      const int want_pad = use_hp_prolong ? 2 : 1;
      const int pad_d =
          (ParentStartIndex[dim] >= want_pad &&
           ParentStartIndex[dim] + n_coarse_dim + want_pad <= ParentGrid->GridDimension[dim])
              ? want_pad
              : 1;
      ParentTempStartIndex[dim] = pad_d * Refinement[dim];
      ParentTempEndIndex[dim] = Refinement[dim] * (n_coarse_dim + pad_d) - 1;
      ParentStartIndex[dim] -= pad_d;
      ParentTempDim[dim] += 2 * pad_d;
      if (ParentStartIndex[dim] < 0 ||
          ParentStartIndex[dim] + ParentTempDim[dim] > ParentGrid->GridDimension[dim]) {
        ENZO_VFAIL(
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}\nGridDimension[{}] = {}",
            dim, ParentStartIndex[dim], ParentTempDim[dim], dim, ParentGrid->GridDimension[dim])
      }

      /* Compute the dimensions of the current grid temporary field. */

      TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;

      /* Compute size of current grid (in floats) for the temp fields. */

      ParentTempSize *= ParentTempDim[dim];
      TempSize *= TempDim[dim];
      WorkSize *= (TempDim[dim] / Refinement[dim] + 1);
      GridSize *= GridDimension[dim];
    }

    /* Fill out the rest if dim < MAX_DIMENSION. */

    for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
      ParentTempDim[dim] = 1;
      ParentStartIndex[dim] = 0;
      ParentTempEndIndex[dim] = 0;
      ParentDim[dim] = 1;
      TempDim[dim] = 1;
      Offset[dim] = 0;
    }

    /* Copy data from other processor if needed (modify ParentDim and
       ParentStartIndex to reflect the fact that we are only coping part of
       the grid. */

    if (ProcessorNumber != ParentGrid->ProcessorNumber) {
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        if (MyProcessorNumber == ProcessorNumber) {
          StageInterpolateFieldValuesReceive(this, ParentGrid, OldFineLevel, MetaData);
          ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, ALL_FIELDS, NEW_ONLY,
                                              ParentStartIndex, ParentTempDim);
        }
        return SUCCESS;
      }
      ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, ALL_FIELDS, NEW_ONLY,
                                          ParentStartIndex, ParentTempDim);
      if (CommunicationDirection == COMMUNICATION_SEND) {
        return SUCCESS;
      }
      for (dim = 0; dim < GridRank; dim++) {
        ParentDim[dim] = ParentTempDim[dim];
        ParentStartIndex[dim] = 0;
      }
    } else if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      return SUCCESS;
    }

    /* Return if this is not our concern. */

    if (ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    if (ParentGrid->ProcessorNumber == MyProcessorNumber) {
      ParentGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    if (BaryonSlab_ == NULL) {
      this->AllocateBaryonSlab(NumberOfBaryonFields, GridSize, false);
    }
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);

    // Direct zero-copy AVX-512 fast path for non-conservative 3D r=2 SecondOrderA/NGP grids on
    // FP32; FP64 retains the Fortran interpolate path for strict bitwise answer parity.
    bool use_direct_r2_soa =
        ((sizeof(Real) == 4) && !ConservativeInterpolation && GridRank == 3 && Refinement[0] == 2 &&
         Refinement[1] == 2 && Refinement[2] == 2 && HydroMethod != Zeus_Hydro &&
         (InterpolationMethod == SecondOrderA || InterpolationMethod == SecondOrderB));
    if (use_direct_r2_soa) {
      for (int f = 0; f < NumberOfBaryonFields; ++f) {
        if (FieldType[f] == DebugField || FieldTypeNoInterpolate(FieldType[f]) == TRUE) {
          continue;
        }
        if (InterpolationMethod == SecondOrderB && SecondOrderBFlag[f] != 2) {
          use_direct_r2_soa = false;
          break;
        }
      }
    }

    if (use_direct_r2_soa) {
      bool any_null_baryon = false;
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (BaryonField[field] == NULL) {
          any_null_baryon = true;
          break;
        }
      }
      // Allocate missing child baryon slab once, then dispatch fields in parallel.
      if (any_null_baryon) {
        this->EnsureBaryonSlabCapacity(NumberOfBaryonFields, GridSize, NumberOfBaryonFields);
      }
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (BaryonField[field] == NULL) {
          ENZO_FAIL("malloc error (out of memory?)\n");
        }
      }
      [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
      [[maybe_unused]] const bool parallel_fields =
          (inner_nt > 1 && NumberOfBaryonFields > 1 && GridSize >= 16384);
      const int psc0 = ParentTempStartIndex[0] / 2;
      const int psc1 = ParentTempStartIndex[1] / 2;
      const int psc2 = ParentTempStartIndex[2] / 2;
      const int cdim0 = (ParentTempEndIndex[0] - ParentTempStartIndex[0] + 1) / 2;
      const int cdim1 = (ParentTempEndIndex[1] - ParentTempStartIndex[1] + 1) / 2;
      const int cdim2 = (ParentTempEndIndex[2] - ParentTempStartIndex[2] + 1) / 2;
      const std::size_t pd0_s = static_cast<std::size_t>(ParentDim[0]);
      const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(ParentDim[1]);
      const std::size_t gd0_s = static_cast<std::size_t>(GridDimension[0]);
      const std::size_t gplane_s = gd0_s * static_cast<std::size_t>(GridDimension[1]);
      const Real tiny_val = static_cast<Real>(tiny_number);
      const Real eps_denom = static_cast<Real>(1.0e-35);
      int failed_field = -1;

#ifdef _OPENMP
#pragma omp parallel for if (parallel_fields) num_threads(inner_nt) schedule(dynamic, 1)
#endif
      for (int f = 0; f < NumberOfBaryonFields; ++f) {
        if (FieldType[f] == DebugField) {
          std::fill_n(BaryonField[f], static_cast<std::size_t>(GridSize), Real(0.0));
          continue;
        }
        const Real *pf = ParentGrid->BaryonField[f];
        if (FieldTypeNoInterpolate(FieldType[f]) == TRUE) {
          // Replicate coarse parent values 2x2x2 into child cells for no-interpolate fields.
          for (int k = 0; k < cdim2; ++k) {
            const int ck_lo = k * 2 - Offset[2];
            const std::size_t pk_off =
                static_cast<std::size_t>(ParentStartIndex[2] + psc2 + k) * pplane_s;
            for (int j = 0; j < cdim1; ++j) {
              const int cj_lo = j * 2 - Offset[1];
              const std::size_t pj_off =
                  pk_off + static_cast<std::size_t>(ParentStartIndex[1] + psc1 + j) * pd0_s;
              for (int k1 = 0; k1 < 2; ++k1) {
                const int ck = ck_lo + k1;
                if (ck < 0 || ck >= GridDimension[2]) {
                  continue;
                }
                for (int j1 = 0; j1 < 2; ++j1) {
                  const int cj = cj_lo + j1;
                  if (cj < 0 || cj >= GridDimension[1]) {
                    continue;
                  }
                  Real *dst_row = BaryonField[f] + static_cast<std::size_t>(ck) * gplane_s +
                                  static_cast<std::size_t>(cj) * gd0_s;
                  for (int i = 0; i < cdim0; ++i) {
                    const Real pv =
                        pf[pj_off + static_cast<std::size_t>(ParentStartIndex[0] + psc0 + i)];
                    const int ci0 = i * 2 - Offset[0];
                    if (ci0 >= 0 && ci0 < GridDimension[0]) {
                      dst_row[ci0] = pv;
                    }
                    if (ci0 + 1 >= 0 && ci0 + 1 < GridDimension[0]) {
                      dst_row[ci0 + 1] = pv;
                    }
                  }
                }
              }
            }
          }
          continue;
        }
        // Prolong standard fields directly from ParentGrid via SIMD SecondOrderA kernel.
        auto load_p = [pf, pd0_s, pplane_s](int px, int py, int pz) noexcept -> Real {
          return pf[static_cast<std::size_t>(pz) * pplane_s + static_cast<std::size_t>(py) * pd0_s +
                    static_cast<std::size_t>(px)];
        };
        std::int32_t loc_err = 0;
        enzo::prolong::prolong_r2_soa_full_host_3d(
            load_p, BaryonField[f], GridDimension[0], GridDimension[1], GridDimension[2],
            ParentStartIndex[0] + psc0, ParentStartIndex[1] + psc1, ParentStartIndex[2] + psc2,
            cdim0, cdim1, cdim2, Offset[0], Offset[1], Offset[2], tiny_val, eps_denom, loc_err);
        if (loc_err != 0) {
#ifdef _OPENMP
#pragma omp critical(ifv_interp_err)
#endif
          {
            if (f == densfield) {
              interp_error = TRUE;
            } else if (failed_field < 0 || f < failed_field) {
              failed_field = f;
            }
          }
        }
      }
      if (interp_error) {
        ENZO_FAIL("interpolation error");
      }
      if (failed_field >= 0) {
        ENZO_FAIL("interpolation error");
      }
    } else {
      /* Reusable thread-local scratch space (avoiding per-call heap allocations). */

      thread_local std::vector<Real> ifv_temp_field;
      thread_local std::vector<Real> ifv_temp_dens;
      thread_local std::vector<Real> ifv_work;
      thread_local std::vector<Real> ifv_parent_temp;
      const std::size_t u_temp = static_cast<std::size_t>(TempSize);
      const std::size_t u_work = static_cast<std::size_t>(WorkSize);
      const std::size_t u_ptemp = static_cast<std::size_t>(ParentTempSize);
      const std::size_t u_all_ptemp = u_ptemp * static_cast<std::size_t>(NumberOfBaryonFields);
      // Size thread-local buffers and ensure BaryonField slots are allocated.
      if (ifv_temp_field.size() < u_temp)
        ifv_temp_field.resize(u_temp);
      if (ifv_temp_dens.size() < u_temp)
        ifv_temp_dens.resize(u_temp);
      if (ifv_work.size() < u_work)
        ifv_work.resize(u_work);
      if (ifv_parent_temp.size() < u_all_ptemp)
        ifv_parent_temp.resize(u_all_ptemp);
      TemporaryField = ifv_temp_field.data();
      TemporaryDensityField = ifv_temp_dens.data();
      Work = ifv_work.data();
      bool any_null_baryon = false;
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (BaryonField[field] == NULL) {
          any_null_baryon = true;
          break;
        }
      }
      if (any_null_baryon) {
        this->EnsureBaryonSlabCapacity(NumberOfBaryonFields, GridSize, NumberOfBaryonFields);
      }
      // Map per-field slices into the contiguous thread-local ParentTemp buffer.
      for (field = 0; field < NumberOfBaryonFields; field++) {
        ParentTemp[field] = ifv_parent_temp.data() + static_cast<std::size_t>(field) * u_ptemp;
        if (BaryonField[field] == NULL) {
          ENZO_FAIL("malloc error (out of memory?)\n");
        }
      }

      // Enable per-field OpenMP parallelism only for large grids with spare inner threads.
      const int inner_nt = enzo_omp::inner_threads();
      const bool parallel_fields = (inner_nt > 1 && NumberOfBaryonFields > 1 && TempSize >= 32768);
      thread_local std::vector<Real> ifv_par_temp;
      thread_local std::vector<Real> ifv_par_work;
      Real *ifv_par_temp_ptr = nullptr;
      Real *ifv_par_work_ptr = nullptr;
      if (parallel_fields) {
        const std::size_t u_all_temp = static_cast<std::size_t>(inner_nt) * u_temp;
        const std::size_t u_all_work = static_cast<std::size_t>(inner_nt) * u_work;
        if (ifv_par_temp.size() < u_all_temp)
          ifv_par_temp.resize(u_all_temp);
        if (ifv_par_work.size() < u_all_work)
          ifv_par_work.resize(u_all_work);
        ifv_par_temp_ptr = ifv_par_temp.data();
        ifv_par_work_ptr = ifv_par_work.data();
      }
      int failed_field = -1;
      interpolation_type DensInterpolationMethod = InterpolationMethod;
      if (HydroMethod == Zeus_Hydro)
        DensInterpolationMethod = (SecondOrderBFlag[densfield] == 0) ? SecondOrderA : SecondOrderC;

#ifdef _OPENMP
#pragma omp parallel if (parallel_fields) num_threads(inner_nt)
#endif
      {
        /* Step 1: Copy required section from parent fields to temp space. */
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int f = 0; f < NumberOfBaryonFields; f++)
          FORTRAN_NAME(copy3d)(ParentGrid->BaryonField[f], ParentTemp[f], ParentDim, ParentDim + 1,
                               ParentDim + 2, ParentTempDim, ParentTempDim + 1, ParentTempDim + 2,
                               &Zero, &Zero, &Zero, ParentStartIndex, ParentStartIndex + 1,
                               ParentStartIndex + 2);

        /* Step 2: Multiply ParentTemp fields by density for conservative interpolation. */
        if (ConservativeInterpolation) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (int f = 0; f < NumberOfBaryonFields; f++) {
            if (MakeFieldConservative(FieldType[f])) {
              FORTRAN_NAME(mult3d)(ParentTemp[densfield], ParentTemp[f], &ParentTempSize, &One,
                                   &One, &ParentTempSize, &One, &One, &Zero, &Zero, &Zero, &Zero,
                                   &Zero, &Zero);
            }
          }
        }

        /* Step 3: Interpolate density field first (needed by div3d for other fields). */
        const bool use_hp_dens =
            !enzo::hydro::is_mhd_ct(HydroMethod) && (DensInterpolationMethod == FourthOrderPPM5 ||
                                                     DensInterpolationMethod == FifthOrderWENOZ);
#ifdef _OPENMP
#pragma omp single
#endif
        {
          if (use_hp_dens) {
            int p_sub[3] = {0, 0, 0};
            for (int d = 0; d < GridRank; ++d) {
              p_sub[d] = (ParentTempDim[d] - TempDim[d] / Refinement[d]) / 2;
            }
            enzo::rk::hp::prolong_field_hp(GridRank, ParentTemp[densfield], ParentTempDim, p_sub,
                                           Refinement, TemporaryDensityField, TempDim,
                                           DensInterpolationMethod, /*apply_floor=*/true,
                                           DensityFloor);
          } else {
            FORTRAN_NAME(interpolate)(
                &GridRank, ParentTemp[densfield], ParentTempDim, ParentTempStartIndex,
                ParentTempEndIndex, Refinement, TemporaryDensityField, TempDim, ZeroVector, Work,
                &DensInterpolationMethod, &SecondOrderBFlag[densfield], &interp_error);
          }
        }

        /* Step 4: Interpolate remaining fields, convert back from conserved, and copy to grid. */
        if (!interp_error) {
          Real *LocalTempField = TemporaryField;
          Real *LocalWork = Work;
          if (parallel_fields) {
#ifdef _OPENMP
            const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
            const std::size_t tid = 0;
#endif
            LocalTempField = ifv_par_temp_ptr + tid * u_temp;
            LocalWork = ifv_par_work_ptr + tid * u_work;
          }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
          for (int f = 0; f < NumberOfBaryonFields; f++) {
            interpolation_type LocalInterpMethod = InterpolationMethod;
            if (HydroMethod == Zeus_Hydro) {
              LocalInterpMethod = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
            }
            if (FieldTypeNoInterpolate(FieldType[f]) == TRUE)
              LocalInterpMethod = FirstOrderA;

            // Select per-field method (Zeus face flags, no-interp override) and HP floors.
            int local_err = FALSE;
            if (FieldType[f] == DebugField) {
              std::fill_n(LocalTempField, u_temp, Real(0));
            } else if (FieldType[f] != Density) {
              if (!enzo::hydro::is_mhd_ct(HydroMethod) &&
                  (LocalInterpMethod == FourthOrderPPM5 || LocalInterpMethod == FifthOrderWENOZ)) {
                int p_sub[3] = {0, 0, 0};
                for (int d = 0; d < GridRank; ++d) {
                  p_sub[d] = (ParentTempDim[d] - TempDim[d] / Refinement[d]) / 2;
                }
                const bool is_energy =
                    (FieldType[f] == InternalEnergy || FieldType[f] == TotalEnergy);
                const bool is_passive = enzo::chem::is_passive_mass_scalar(FieldType[f]);
                const bool pos_floor =
                    (is_energy || is_passive || FieldTypeIsDensity(FieldType[f]));
                const Real floor_val = is_energy ? Real(tiny_number) : Real(0.0);
                enzo::rk::hp::prolong_field_hp(GridRank, ParentTemp[f], ParentTempDim, p_sub,
                                               Refinement, LocalTempField, TempDim,
                                               LocalInterpMethod, pos_floor, floor_val);
              } else {
                FORTRAN_NAME(interpolate)(&GridRank, ParentTemp[f], ParentTempDim,
                                          ParentTempStartIndex, ParentTempEndIndex, Refinement,
                                          LocalTempField, TempDim, ZeroVector, LocalWork,
                                          &LocalInterpMethod, &SecondOrderBFlag[f], &local_err);
              }
              if (local_err) {
#ifdef _OPENMP
#pragma omp critical(ifv_interp_err)
#endif
                {
                  if (failed_field < 0 || f < failed_field)
                    failed_field = f;
                }
                continue;
              }
            }

            // Convert prolonged conserved quantities back to specific values and limit.
            if (ConservativeInterpolation)
              if (MakeFieldConservative(FieldType[f])) {
                FORTRAN_NAME(div3d)(TemporaryDensityField, LocalTempField, &TempSize, &One, &One,
                                    &TempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                                    &Zero, &Zero, &Zero, &TempSize, &Zero, &Zero);
                enzo::prolong::limit_conservative_prolonged_specific_grid(
                    GridRank, ParentTemp[f], ParentTemp[densfield], ParentTempDim,
                    ParentTempStartIndex, Refinement, LocalTempField, TempDim);
              }

            Real *LocalFieldPtr =
                (FieldType[f] == Density) ? TemporaryDensityField : LocalTempField;

            FORTRAN_NAME(copy3d)(LocalFieldPtr, BaryonField[f], TempDim, TempDim + 1, TempDim + 2,
                                 GridDimension, GridDimension + 1, GridDimension + 2, &Zero, &Zero,
                                 &Zero, Offset, Offset + 1, Offset + 2);
          }
        }
      }

      // Report density or per-field prolongation failures with parent/child bounds.
      if (interp_error) {
        enzo::print(
            "P{}: Error interpolating density.\nParentGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
            "{:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
            "{:f}\n\t RightEdge = {:f} {:f} {:f}\n",
            MyProcessorNumber, ParentGrid->ID, ParentGrid->GridLeftEdge[0],
            ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2], ParentGrid->GridRightEdge[0],
            ParentGrid->GridRightEdge[1], ParentGrid->GridRightEdge[2], this->ID,
            this->GridLeftEdge[0], this->GridLeftEdge[1], this->GridLeftEdge[2],
            this->GridRightEdge[0], this->GridRightEdge[1], this->GridRightEdge[2]);
        ENZO_FAIL("interpolation error");
      }

      if (failed_field >= 0) {
        enzo::print(
            "P{}: Error interpolating field {} ({}).\nParentGrid ID = {}\n\t LeftEdge  = {:f} "
            "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} "
            "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\n",
            MyProcessorNumber, failed_field, DataLabel[failed_field], ParentGrid->ID,
            ParentGrid->GridLeftEdge[0], ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2],
            ParentGrid->GridRightEdge[0], ParentGrid->GridRightEdge[1],
            ParentGrid->GridRightEdge[2], this->ID, this->GridLeftEdge[0], this->GridLeftEdge[1],
            this->GridLeftEdge[2], this->GridRightEdge[0], this->GridRightEdge[1],
            this->GridRightEdge[2]);
        ENZO_FAIL("interpolation error");
      }
    }  // else (!use_direct_r2_soa)

    // MHDCT path: divergence-free prolongation of face-staggered magnetic fields.
    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      int MHDParentTempDims[3][3], MHDChildTempDims[3][3];
      Real dummy_val = 1.0;
      int MHDParentTempSize[3] = {1, 1, 1}, MHDChildTempSize[3] = {1, 1, 1}, One[3] = {1, 1, 1};
      int i;

      ParentDx = (ParentGrid->CellWidth[0] != NULL)
                     ? ParentGrid->CellWidth[0][0]
                     : ((GridRank > 0 && CellWidth[0] != NULL) ? CellWidth[0][0] * Refinement[0]
                                                               : FLOAT(1.0));
      ParentDy = (ParentGrid->CellWidth[1] != NULL)
                     ? ParentGrid->CellWidth[1][0]
                     : ((GridRank > 1 && CellWidth[1] != NULL) ? CellWidth[1][0] * Refinement[1]
                                                               : FLOAT(1.0));
      ParentDz = (ParentGrid->CellWidth[2] != NULL)
                     ? ParentGrid->CellWidth[2][0]
                     : ((GridRank > 2 && CellWidth[2] != NULL) ? CellWidth[2][0] * Refinement[2]
                                                               : FLOAT(1.0));

      if (enzo::target::gpu_active()) {
        if (ParentGrid->ProcessorNumber == MyProcessorNumber) {
          ParentGrid->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
      }

      if (MagneticField[0] == NULL || MagneticField[1] == NULL || MagneticField[2] == NULL) {
        this->EnsureMHDSlabAdopted();
        if (MHDFieldSlab_ == NULL) {
          this->AllocateMHDSlab(false);
        }
      }

      // Allocate staggered parent/child temp arrays and copy parent face B-fields.
      for (field = 0; field < 3; field++) {
        MHDParentTempPermanent[field] = ParentTempDim[field];
        MHDRefinementFactors[field] = Refinement[field];
        MHDProlongOffset[field] = Offset[field];
        MHDProlongTempDim[field] = TempDim[field];

        for (dim = 0; dim < 3; dim++) {
          MHDParentTempDims[field][dim] = ParentTempDim[dim] + MHDAdd[field][dim];
          MHDChildTempDims[field][dim] = TempDim[dim] + MHDAdd[field][dim];
          MHDParentTempSize[field] *= MHDParentTempDims[field][dim];
          MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
        }

        delete[] MHDParentTemp[field];
        MHDParentTemp[field] = new Real[MHDParentTempSize[field]];
        delete[] MHDChildTemp[field];
        MHDChildTemp[field] = new Real[MHDChildTempSize[field]];

        if (MagneticField[field] == NULL) {
          this->EnsureMHDSlabAdopted();
          if (MHDFieldSlab_ == NULL) {
            this->AllocateMHDSlab(true);
          }
        }

        for (i = 0; i < MagneticSize[field]; i++)
          MagneticField[field][i] = 1.0;
        for (i = 0; i < MHDParentTempSize[field]; i++)
          MHDParentTemp[field][i] = 1.0;
        for (i = 0; i < MHDChildTempSize[field]; i++)
          MHDChildTemp[field][i] = 1.0;

        FORTRAN_NAME(copy3d)(
            ParentGrid->MagneticField[field], MHDParentTemp[field], ParentGrid->MagneticDims[field],
            ParentGrid->MagneticDims[field] + 1, ParentGrid->MagneticDims[field] + 2,
            MHDParentTempDims[field], MHDParentTempDims[field] + 1, MHDParentTempDims[field] + 2,
            &Zero, &Zero, &Zero, ParentStartIndex, ParentStartIndex + 1, ParentStartIndex + 2);
      }

      // Compute curl-preserving B derivatives via mhd_interpolate and check for NaNs.
      MHD_ProlongAllocate(TempDim);
      MHD_DCheck(TempDim, "one");

      int Step = 1;
      int mhd_interpolate_face = 0;
      FORTRAN_NAME(mhd_interpolate)(MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2],
                                    ParentTempDim, Refinement, MHDChildTemp[0], MHDChildTemp[1],
                                    MHDChildTemp[2], TempDim, ZeroVector, TempDim, &dummy_val,
                                    &dummy_val, &dummy_val, One, One, DyBx, DzBx, DyzBx, DxBy, DzBy,
                                    DxzBy, DxBz, DyBz, DxyBz, DBxFlag, DByFlag, DBzFlag, &ParentDx,
                                    &ParentDy, &ParentDz, &mhd_interpolate_face, &Step, &Step);

      if (MHD_DCheck(TempDim, "1") == FAIL)
        ENZO_FAIL("Error:  fail at mhd_interpolate, MHD_DCheck");

      MHDProlongActive = true;

      // Defer MHD_CID to Stage 3e-B unless called standalone or with no OldFineLevel.
      if (OldFineLevel == NULL) {
        if (this->MHD_ProlongFinalize() == FAIL)
          return FAIL;
      } else if (CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
        // Standalone single-call path (e.g. serial / local caller outside 2-stage RebuildHierarchy).
        if (MHD_CID(OldFineLevel, MetaData, Offset, TempDim, Refinement) == FAIL)
          ENZO_FAIL("Error: MHD_CID failed.");
        if (this->MHD_ProlongFinalize() == FAIL)
          return FAIL;
      }
    }  // UseMHDCT

    /* If using the dual energy formalism, then modify the total energy field
       to maintain consistency between the total and internal energy fields
       (unless MHDProlongActive deferred finalization to Stage 3e-B). */

    if (DualEnergyFormalism && !MHDProlongActive) {
      if (this->RestoreEnergyConsistency(ENTIRE_REGION) == FAIL) {
        ENZO_FAIL("Error in grid->RestoreEnergyConsistency.");
      }
    } else if (!DualEnergyFormalism && ConservativeInterpolation && !MHDProlongActive) {
      const int te_f = FindField(TotalEnergy, FieldType, NumberOfBaryonFields);
      const int v1_f = FindField(Velocity1, FieldType, NumberOfBaryonFields);
      const int v2_f = FindField(Velocity2, FieldType, NumberOfBaryonFields);
      const int v3_f = FindField(Velocity3, FieldType, NumberOfBaryonFields);
      if (te_f >= 0 && v1_f >= 0 && MakeFieldConservative(TotalEnergy)) {
        const bool is_mhd_e = enzo::hydro::is_mhd(HydroMethod);
        const int b1_f = is_mhd_e ? FindField(Bfield1, FieldType, NumberOfBaryonFields) : -1;
        const int b2_f = is_mhd_e ? FindField(Bfield2, FieldType, NumberOfBaryonFields) : -1;
        const int b3_f = is_mhd_e ? FindField(Bfield3, FieldType, NumberOfBaryonFields) : -1;
        const bool use_mhd_e = is_mhd_e && b1_f >= 0 && b2_f >= 0 && b3_f >= 0;

        // Compute parent block indexing and strides for non-DEF positivity limiter.
        const int r0 = (GridRank >= 1) ? Refinement[0] : 1;
        const int r1 = (GridRank >= 2) ? Refinement[1] : 1;
        const int r2 = (GridRank >= 3) ? Refinement[2] : 1;
        const int pad0 = (GridRank >= 1) ? (ParentTempStartIndex[0] / r0) : 0;
        const int pad1 = (GridRank >= 2) ? (ParentTempStartIndex[1] / r1) : 0;
        const int pad2 = (GridRank >= 3) ? (ParentTempStartIndex[2] / r2) : 0;
        const int cdim0 = (GridRank >= 1) ? (TempDim[0] / r0) : 1;
        const int cdim1 = (GridRank >= 2) ? (TempDim[1] / r1) : 1;
        const int cdim2 = (GridRank >= 3) ? (TempDim[2] / r2) : 1;
        const std::size_t pd0 = static_cast<std::size_t>(ParentTempDim[0]);
        const std::size_t pplane =
            pd0 * static_cast<std::size_t>((GridRank >= 2) ? ParentTempDim[1] : 1);
        const std::size_t gd0_s = static_cast<std::size_t>(GridDimension[0]);
        const std::size_t gplane =
            gd0_s * static_cast<std::size_t>((GridRank >= 2) ? GridDimension[1] : 1);
        const Real tiny_e = static_cast<Real>(tiny_number);

        for (int k = 0; k < cdim2; ++k) {
          const int ck_lo = (GridRank >= 3) ? (k * r2 - Offset[2]) : 0;
          if (GridRank >= 3 && (ck_lo < 0 || ck_lo + r2 > GridDimension[2])) {
            continue;
          }
          for (int j = 0; j < cdim1; ++j) {
            const int cj_lo = (GridRank >= 2) ? (j * r1 - Offset[1]) : 0;
            if (GridRank >= 2 && (cj_lo < 0 || cj_lo + r1 > GridDimension[1])) {
              continue;
            }
            for (int i = 0; i < cdim0; ++i) {
              const int ci_lo = i * r0 - Offset[0];
              if (ci_lo < 0 || ci_lo + r0 > GridDimension[0]) {
                continue;
              }
              const std::size_t pidx = static_cast<std::size_t>(pad2 + k) * pplane +
                                       static_cast<std::size_t>(pad1 + j) * pd0 +
                                       static_cast<std::size_t>(pad0 + i);
              // Evaluate parent-cell specific internal energy minus KE and MHD B^2/(2*rho).
              const Real rho_bar = ParentTemp[densfield][pidx];
              if (!(rho_bar > Real(0.0))) {
                continue;
              }
              const Real E_bar = ParentTemp[te_f][pidx] / rho_bar;
              const Real vx_bar = MakeFieldConservative(Velocity1)
                                      ? (ParentTemp[v1_f][pidx] / rho_bar)
                                      : ParentTemp[v1_f][pidx];
              const Real vy_bar = (v2_f >= 0) ? (MakeFieldConservative(Velocity2)
                                                     ? (ParentTemp[v2_f][pidx] / rho_bar)
                                                     : ParentTemp[v2_f][pidx])
                                              : Real(0.0);
              const Real vz_bar = (v3_f >= 0) ? (MakeFieldConservative(Velocity3)
                                                     ? (ParentTemp[v3_f][pidx] / rho_bar)
                                                     : ParentTemp[v3_f][pidx])
                                              : Real(0.0);
              Real emag_bar = Real(0.0);
              if (use_mhd_e) {
                const Real bx = ParentTemp[b1_f][pidx];
                const Real by = ParentTemp[b2_f][pidx];
                const Real bz = ParentTemp[b3_f][pidx];
                emag_bar = Real(0.5) * (bx * bx + by * by + bz * bz) / rho_bar;
              }
              const Real eint_bar =
                  E_bar - Real(0.5) * (vx_bar * vx_bar + vy_bar * vy_bar + vz_bar * vz_bar) -
                  emag_bar;
              if (!(eint_bar > Real(0.0))) {
                continue;
              }
              const Real e_floor = enzo::min(tiny_e, Real(0.1) * eint_bar);

              // Scan refined child cells for tightest gamma keeping eint >= e_floor.
              Real gamma = Real(1.0);
              for (int k1 = 0; k1 < r2; ++k1) {
                const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
                for (int j1 = 0; j1 < r1; ++j1) {
                  const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                  for (int i1 = 0; i1 < r0; ++i1) {
                    const std::size_t cu = row + static_cast<std::size_t>(ci_lo + i1);
                    const Real rho_c = BaryonField[densfield][cu];
                    const Real E_c = BaryonField[te_f][cu];
                    const Real vx_c = BaryonField[v1_f][cu];
                    const Real vy_c = (v2_f >= 0) ? BaryonField[v2_f][cu] : Real(0.0);
                    const Real vz_c = (v3_f >= 0) ? BaryonField[v3_f][cu] : Real(0.0);
                    Real emag_c = Real(0.0);
                    if (use_mhd_e && rho_c > Real(0.0)) {
                      const Real bx = BaryonField[b1_f][cu];
                      const Real by = BaryonField[b2_f][cu];
                      const Real bz = BaryonField[b3_f][cu];
                      emag_c = Real(0.5) * (bx * bx + by * by + bz * bz) / rho_c;
                    }
                    gamma = enzo::min(gamma, enzo::prolong::non_def_child_energy_positivity_gamma(
                                                 E_bar, vx_bar, vy_bar, vz_bar, E_c, vx_c, vy_c,
                                                 vz_c, emag_c, e_floor));
                  }
                }
              }

              // Blend total energy and velocities toward parent mean when gamma < 1.
              if (gamma < Real(1.0)) {
                for (int k1 = 0; k1 < r2; ++k1) {
                  const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
                  for (int j1 = 0; j1 < r1; ++j1) {
                    const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                    for (int i1 = 0; i1 < r0; ++i1) {
                      const std::size_t cu = row + static_cast<std::size_t>(ci_lo + i1);
                      BaryonField[te_f][cu] = E_bar + gamma * (BaryonField[te_f][cu] - E_bar);
                      BaryonField[v1_f][cu] = vx_bar + gamma * (BaryonField[v1_f][cu] - vx_bar);
                      if (v2_f >= 0) {
                        BaryonField[v2_f][cu] = vy_bar + gamma * (BaryonField[v2_f][cu] - vy_bar);
                      }
                      if (v3_f >= 0) {
                        BaryonField[v3_f][cu] = vz_bar + gamma * (BaryonField[v3_f][cu] - vz_bar);
                      }
                    }
                  }
                }
              }
            }
          }
        }
      }
    }

  }  // end: if (NumberOfBaryonFields > 0)

#ifdef TRANSFER
  this->MarkRTFieldsDirty();
  this->MarkKdissH2IDirty();
#endif

  if (!MHDProlongActive) {
    this->DebugCheck("InterpolateFieldValues (after)");
  }

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != ParentGrid->ProcessorNumber)
    ParentGrid->DeleteAllFields();

  return SUCCESS;
}
