/***********************************************************************
/
/  GRID CLASS (INTERPOLATE BOUNDARIES FROM PARENT GRID)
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

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoHollowShell3D.h"
#include "EnzoOpenMP.h"
#include "EnzoProlongationKernels.h"
#include "EnzoScratchPool.h"
#include "graph/SbcDeviceKernels.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif
#include "mpi/EnzoMpiNodeShmP2P.h"
#include "EnzoTarget.h"
#include "EnzoChemicalRegistry.h"
#include "rk/RkProlongHP.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "communication.h"
#include "EnzoMpiTags.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiExchange.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, int parentdim[], int refine[], Real *childx,
    Real *childy, Real *childz, int childdim[], int childstart[], int refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, int otherdim[], int otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    int *DBxFlag, int *DByFlag, int *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey, FLOAT *cellsizez,
    int *face, int *step, int *counter);

extern "C" void FORTRAN_NAME(interpolate)(int *rank, Real *pfield, int pdim[], int pis[], int pie[],
                                          int r[], Real *field, int dim[], int is[], Real *work,
                                          interpolation_type *imethod, int *posflag, int *ierror);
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

#if defined(ENZO_GPU_GRAPHS)
namespace enzo::graph::blobs {
extern const unsigned char enzo_sbc_blob[];
extern const std::size_t enzo_sbc_blob_size;
}  // namespace enzo::graph::blobs
#endif

/* InterpolateBoundaryFromParent function */
int MakeFieldConservative(field_type field);

namespace {

using enzo::sbc::decode_coarse_shell_3d;
using enzo::sbc::interp_load_parent_3d;
using enzo::sbc::InterpField3DLoader;
using enzo::sbc::InterpFieldMeta;
using enzo::sbc::InterpMethodCode;
using enzo::sbc::InterpSubDesc;
using enzo::sbc::InterpTemporalParentLoader;
using enzo::sbc::kMethodCIC;
using enzo::sbc::kMethodDebugZero;
using enzo::sbc::kMethodNGP;
using enzo::sbc::kMethodSecondOrderA;
using enzo::sbc::kMethodSkip;
using enzo::sbc::prolong_r2_soa_field_shell_item;
using enzo::sbc::sbc_restore_de_shell_item;
using enzo::sbc::write_r2_soa_ghost_2x2x2;

ENZO_BEGIN_DECLARE_TARGET

struct ProlongCoarseShellGeom {
  int gd0, gd1, gd2;
  int gs0, gs1, gs2;
  int ge0, ge1, ge2;
  int ps0, ps1, ps2;
  int psc0, psc1, psc2;
  int pts_i0, pts_i1, pts_i2;
  int r0, r1, r2;
  int off0, off1, off2;
  Real inv_r0, inv_r1, inv_r2;
};

// Bundles child/parent ghost-shell extents, coarse sub-box offsets, refinement factors, and
// precomputed reciprocals (`inv_r0..2`) for host and device prolongation kernels.
inline ProlongCoarseShellGeom make_prolong_coarse_shell_geom(
    int gd0, int gd1, int gd2, int gs0, int gs1, int gs2, int ge0, int ge1, int ge2, int ps0,
    int ps1, int ps2, int psc0, int psc1, int psc2, int pts_i0, int pts_i1, int pts_i2, int r0,
    int r1, int r2, int off0, int off1, int off2) noexcept {
  return ProlongCoarseShellGeom{
      gd0,
      gd1,
      gd2,
      gs0,
      gs1,
      gs2,
      ge0,
      ge1,
      ge2,
      ps0,
      ps1,
      ps2,
      psc0,
      psc1,
      psc2,
      pts_i0,
      pts_i1,
      pts_i2,
      r0,
      r1,
      r2,
      off0,
      off1,
      off2,
      Real(1.0) / static_cast<Real>(r0),
      Real(1.0) / static_cast<Real>(r1),
      Real(1.0) / static_cast<Real>(r2),
  };
}

inline ProlongCoarseShellGeom make_prolong_coarse_shell_geom_from_sub(
    const InterpSubDesc &sd, bool zero_parent_start = false) noexcept {
  return make_prolong_coarse_shell_geom(
      sd.gd0, sd.gd1, sd.gd2, sd.gs0, sd.gs1, sd.gs2, sd.ge0, sd.ge1, sd.ge2,
      zero_parent_start ? 0 : sd.ps0, zero_parent_start ? 0 : sd.ps1,
      zero_parent_start ? 0 : sd.ps2, sd.psc0, sd.psc1, sd.psc2, sd.pts_i0, sd.pts_i1, sd.pts_i2,
      sd.r0, sd.r1, sd.r2, sd.off0, sd.off1, sd.off2);
}

// Writes SecondOrderA linear prolongation values into ghost cells of `[ci_lo..ci_lo+r0-1] x
// [cj_lo..cj_lo+r1-1] x [ck_lo..ck_lo+r2-1]` (skipping interior active cells).
inline void write_soa_fine_ghost_block_3d(Real *dst_f, const ProlongCoarseShellGeom &g, int ci_lo,
                                          int cj_lo, int ck_lo, Real fbar, Real fx, Real fy,
                                          Real fz) noexcept {
  const std::size_t gd0_s = static_cast<std::size_t>(g.gd0);
  const std::size_t gplane = gd0_s * static_cast<std::size_t>(g.gd1);
  for (int k1 = 0; k1 < g.r2; ++k1) {
    const int ck = ck_lo + k1;
    if (ck < 0 || ck >= g.gd2) {
      continue;
    }
    const bool k_in = (ck >= g.gs2 && ck <= g.ge2);
    const Real wz =
        (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(g.r2)) * g.inv_r2 * fz;
    for (int j1 = 0; j1 < g.r1; ++j1) {
      const int cj = cj_lo + j1;
      if (cj < 0 || cj >= g.gd1) {
        continue;
      }
      const bool kj_in = k_in && (cj >= g.gs1 && cj <= g.ge1);
      const Real wy =
          (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(g.r1)) * g.inv_r1 * fy;
      const std::size_t row =
          static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
      for (int i1 = 0; i1 < g.r0; ++i1) {
        const int ci = ci_lo + i1;
        if (ci < 0 || ci >= g.gd0) {
          continue;
        }
        if (kj_in && ci >= g.gs0 && ci <= g.ge0) {
          continue;
        }
        const Real wx = (static_cast<Real>(i1) + Real(0.5) - Real(0.5) * static_cast<Real>(g.r0)) *
                        g.inv_r0 * fx;
        dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
      }
    }
  }
}

// Single-source coarse-cell-to-ghost-shell prolongation kernel shared across
// host shell prolongation (`prolong_shell_field_host_3d`) and device prolongation.
template <typename LoaderT>
inline void prolong_coarse_cell_to_ghost_shell_3d(const LoaderT &load_p, Real *dst_f,
                                                  std::uint8_t method, std::uint8_t posflag,
                                                  bool valid_ptr, const ProlongCoarseShellGeom &g,
                                                  int i, int j, int k, int ci_lo, int cj_lo,
                                                  int ck_lo, Real tiny_val, Real eps_denom,
                                                  std::int32_t *err_ptr) noexcept {
  const std::size_t gd0_s = static_cast<std::size_t>(g.gd0);
  const std::size_t gplane = gd0_s * static_cast<std::size_t>(g.gd1);

  // Debug or missing parent fields zero-fill ghost cells only, skipping active `[gs, ge]`.
  if (method == kMethodDebugZero || !valid_ptr) {
    for (int k1 = 0; k1 < g.r2; ++k1) {
      const int ck = ck_lo + k1;
      if (ck < 0 || ck >= g.gd2) {
        continue;
      }
      const bool k_in = (ck >= g.gs2 && ck <= g.ge2);
      for (int j1 = 0; j1 < g.r1; ++j1) {
        const int cj = cj_lo + j1;
        if (cj < 0 || cj >= g.gd1) {
          continue;
        }
        const bool kj_in = k_in && (cj >= g.gs1 && cj <= g.ge1);
        const std::size_t row =
            static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
        for (int i1 = 0; i1 < g.r0; ++i1) {
          const int ci = ci_lo + i1;
          if (ci < 0 || ci >= g.gd0) {
            continue;
          }
          if (kj_in && ci >= g.gs0 && ci <= g.ge0) {
            continue;
          }
          dst_f[row + static_cast<std::size_t>(ci)] = Real(0.0);
        }
      }
    }
    return;
  }

  // SecondOrderA: compute limited 3D linear slopes at parent coarse cell `(ps + psc + i/j/k)`.
  if (method == kMethodSecondOrderA) {
    Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
    enzo::prolong::compute_second_order_a_slopes_3d(load_p, g.ps0 + g.psc0 + i, g.ps1 + g.psc1 + j,
                                                    g.ps2 + g.psc2 + k, tiny_val, eps_denom,
                                                    err_ptr, fbar, fx, fy, fz);
    write_soa_fine_ghost_block_3d(dst_f, g, ci_lo, cj_lo, ck_lo, fbar, fx, fy, fz);
    return;
  }

  // CIC trilinear prolongation: `posflag == 1/2/3` shifts staggered faces from 0.5 to 1.0.
  if (method == kMethodCIC) {
    const Real xshift = (posflag == 1) ? Real(1.0) : Real(0.5);
    const Real yshift = (posflag == 2) ? Real(1.0) : Real(0.5);
    const Real zshift = (posflag == 3) ? Real(1.0) : Real(0.5);
    for (int k1 = 0; k1 < g.r2; ++k1) {
      const int ck = ck_lo + k1;
      if (ck < 0 || ck >= g.gd2) {
        continue;
      }
      const bool k_in = (ck >= g.gs2 && ck <= g.ge2);
      const int kf = k * g.r2 + k1;
      const Real zpos = (static_cast<Real>(g.pts_i2 + 1 + kf) - zshift) * g.inv_r2 + Real(1.0);
      const int kp1 = static_cast<int>(zpos - (Real(1.0) - zshift));
      const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
      const int kp = g.ps2 + kp1 - 1;
      for (int j1 = 0; j1 < g.r1; ++j1) {
        const int cj = cj_lo + j1;
        if (cj < 0 || cj >= g.gd1) {
          continue;
        }
        const bool kj_in = k_in && (cj >= g.gs1 && cj <= g.ge1);
        const int jf = j * g.r1 + j1;
        const Real ypos = (static_cast<Real>(g.pts_i1 + 1 + jf) - yshift) * g.inv_r1 + Real(1.0);
        const int jp1 = static_cast<int>(ypos - (Real(1.0) - yshift));
        const Real dy = static_cast<Real>(jp1) - ypos + Real(2.0) - yshift;
        const int jp = g.ps1 + jp1 - 1;
        // `kp1/jp1/ip1` use legacy 1-based Fortran offsets; subtract 1 for 0-based `load_p`.
        const std::size_t row =
            static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
        for (int i1 = 0; i1 < g.r0; ++i1) {
          const int ci = ci_lo + i1;
          if (ci < 0 || ci >= g.gd0) {
            continue;
          }
          if (kj_in && ci >= g.gs0 && ci <= g.ge0) {
            continue;
          }
          const int if_ = i * g.r0 + i1;
          const Real xpos = (static_cast<Real>(g.pts_i0 + 1 + if_) - xshift) * g.inv_r0 + Real(1.0);
          const int ip1 = static_cast<int>(xpos - (Real(1.0) - xshift));
          const Real dx = static_cast<Real>(ip1) - xpos + Real(2.0) - xshift;
          const int ip = g.ps0 + ip1 - 1;
          dst_f[row + static_cast<std::size_t>(ci)] =
              enzo::prolong::eval_trilinear_3d(load_p, ip, jp, kp, dx, dy, dz);
        }
      }
    }
    return;
  }

  // `kMethodNGP` (FirstOrderA): copy enclosing coarse parent cell into each fine ghost cell.
  for (int k1 = 0; k1 < g.r2; ++k1) {
    const int ck = ck_lo + k1;
    if (ck < 0 || ck >= g.gd2) {
      continue;
    }
    const bool k_in = (ck >= g.gs2 && ck <= g.ge2);
    const int kp = g.ps2 + (g.pts_i2 + k * g.r2 + k1) / g.r2;
    for (int j1 = 0; j1 < g.r1; ++j1) {
      const int cj = cj_lo + j1;
      if (cj < 0 || cj >= g.gd1) {
        continue;
      }
      const bool kj_in = k_in && (cj >= g.gs1 && cj <= g.ge1);
      const int jp = g.ps1 + (g.pts_i1 + j * g.r1 + j1) / g.r1;
      const std::size_t row =
          static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
      for (int i1 = 0; i1 < g.r0; ++i1) {
        const int ci = ci_lo + i1;
        if (ci < 0 || ci >= g.gd0) {
          continue;
        }
        if (kj_in && ci >= g.gs0 && ci <= g.ge0) {
          continue;
        }
        const int ip = g.ps0 + (g.pts_i0 + i * g.r0 + i1) / g.r0;
        dst_f[row + static_cast<std::size_t>(ci)] = load_p(ip, jp, kp);
      }
    }
  }
}
ENZO_END_DECLARE_TARGET

inline void populate_target_fields_and_s2b_flags(const grid *child,
                                                 enzo::amr::BoundaryFieldTarget target, int f_begin,
                                                 int f_end, int field_types[],
                                                 int s2b_flags[]) noexcept {
  const int f0 = std::max(0, f_begin);
  const int f1 = std::min(f_end, MAX_NUMBER_OF_BARYON_FIELDS);
  for (int f = f0; f < f1; ++f) {
    const int ft = child->GetBoundaryTargetFieldType(target, f);
    field_types[f] = ft;
    if (HydroMethod == Zeus_Hydro) {
      s2b_flags[f] = enzo::amr::zeus_stagger_shift_flag(static_cast<field_type>(ft));
    } else if (InterpolationMethod == SecondOrderB) {
      s2b_flags[f] = 2;
    } else {
      s2b_flags[f] = 0;
    }
  }
}

// Computes coarse-aligned parent sub-box indices, temporary dimensions, and workspace sizes
// covering `child` (including ghosts) in units of parent/child cell indices. When
// `allow_hp_pad2` is true, requests a 2-cell halo where parent bounds allow (else 1).
// Returns false with `*bad_dim_out` set if the padded sub-box exceeds `[0, p_gdim)`.
inline bool compute_parent_temp_geometry(
    grid *child, grid *parent, const int Refinement[MAX_DIMENSION], bool allow_hp_pad2,
    int Offset[MAX_DIMENSION], int ParentStartIndex[MAX_DIMENSION],
    int ParentTempDim[MAX_DIMENSION], int ParentDim[MAX_DIMENSION],
    int ParentTempStartIndex[MAX_DIMENSION], int ParentTempEndIndex[MAX_DIMENSION],
    int TempDim[MAX_DIMENSION], int &ParentTempSize, int &TempSize, int &WorkSize,
    int *bad_dim_out = nullptr) noexcept {
  const int rank = std::clamp(child->GetGridRank(), 0, MAX_DIMENSION);
  ParentTempSize = 1;
  TempSize = 1;
  WorkSize = 1;
  for (int dim = 0; dim < rank; ++dim) {
    const int c_last = child->GetGridDimension(dim) - 1;
    const FLOAT cw = child->GetCellWidth(dim, 0);
    int sidx = enzo::nint((child->GetCellLeftEdge(dim, 0) - parent->GetCellLeftEdge(dim, 0)) / cw);
    int eidx = enzo::nint((child->GetCellLeftEdge(dim, c_last) + child->GetCellWidth(dim, c_last) -
                           parent->GetCellLeftEdge(dim, 0)) /
                          cw) -
               1;
    const int rf = Refinement[dim];
    Offset[dim] = sidx - (sidx / rf) * rf;
    sidx = (sidx / rf) * rf;
    eidx = (eidx / rf + 1) * rf - 1;

    // Request a 2-cell parent halo for high-order stencils only when it fits inside parent.
    const int n_coarse = (eidx - sidx + 1) / rf;
    const int p_start = sidx / rf;
    const int p_gdim = parent->GetGridDimension(dim);
    const int want_pad = allow_hp_pad2 ? 2 : 1;
    const int pad_d =
        (p_start >= want_pad && p_start + n_coarse + want_pad <= p_gdim) ? want_pad : 1;

    ParentStartIndex[dim] = p_start - pad_d;
    ParentTempDim[dim] = n_coarse + 2 * pad_d;
    ParentDim[dim] = p_gdim;
    ParentTempStartIndex[dim] = pad_d * rf;
    ParentTempEndIndex[dim] = rf * (n_coarse + pad_d) - 1;
    if (ParentStartIndex[dim] < 0 || ParentStartIndex[dim] + ParentTempDim[dim] > p_gdim) {
      if (bad_dim_out != nullptr) {
        *bad_dim_out = dim;
      }
      return false;
    }
    TempDim[dim] = eidx - sidx + 1;
    ParentTempSize *= ParentTempDim[dim];
    TempSize *= TempDim[dim];
    WorkSize *= (TempDim[dim] / rf + 1);
  }
  // Fill inactive dimensions beyond `rank` with unit extents and zero offsets.
  for (int dim = rank; dim < MAX_DIMENSION; ++dim) {
    Offset[dim] = 0;
    ParentStartIndex[dim] = 0;
    ParentTempDim[dim] = 1;
    ParentDim[dim] = 1;
    ParentTempStartIndex[dim] = 0;
    ParentTempEndIndex[dim] = 0;
    TempDim[dim] = 1;
  }
  return true;
}

struct InterpPrepInput {
  grid *child = nullptr;
  grid *parent = nullptr;
  Real *direct_recv_buf = nullptr;
  Real *direct_recv_device_buf = nullptr;
  bool preblended_recv = false;
  enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons;
  int ParentStartIndex[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempStartIndex[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempEndIndex[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempDim[MAX_DIMENSION] = {1, 1, 1};
  int ParentDim[MAX_DIMENSION] = {1, 1, 1};
  int Refinement[MAX_DIMENSION] = {1, 1, 1};
  int Offset[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempSize = 1;
  int WorkSize = 1;
  int densfield = -1;
  int nbf = 0;
  Real coef1 = Real(0.0);
  Real coef2 = Real(1.0);
  int FieldTypes[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  std::uint8_t has_new[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  std::uint8_t has_old[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
};

// Computes linear time-interpolation weights `coef1 * Old + coef2 * New`.
// Returns false if `child_time != parent_time` and `parent_time <= parent_old_time`.
inline bool compute_temporal_interp_coefs(FLOAT child_time, FLOAT parent_time,
                                          FLOAT parent_old_time, Real &coef1,
                                          Real &coef2) noexcept {
  coef1 = Real(0.0);
  coef2 = Real(1.0);
  if (child_time != parent_time) {
    if (parent_time <= parent_old_time) {
      return false;
    }
    coef1 = enzo::max(
        static_cast<Real>((parent_time - child_time) / (parent_time - parent_old_time)), Real(0.0));
    coef2 = Real(1.0) - coef1;
  }
  return true;
}

// Populates `has_new` and `has_old` flags for `InterpPrepInput`, preserving the
// `OldAccelerationField -> AccelerationField` restart fallback when `target` is acceleration.
inline void populate_interp_prep_field_presence(grid *parent, const Real *direct_recv_buf,
                                                enzo::amr::BoundaryFieldTarget target, int nbf,
                                                bool same_time, std::uint8_t has_new[],
                                                std::uint8_t has_old[]) noexcept {
  const bool accel_mode = enzo::amr::is_accel_target(target);
  const bool has_direct = (direct_recv_buf != nullptr);
  for (int f = 0; f < nbf; ++f) {
    const bool hn = has_direct || (parent->GetBoundaryTargetFieldHost(target, f) != NULL);
    const bool ho =
        same_time ? hn
                  : (has_direct || (parent->GetBoundaryTargetOldFieldHost(target, f) != NULL) ||
                     (accel_mode && hn));
    has_new[f] = hn ? 1 : 0;
    has_old[f] = ho ? 1 : 0;
  }
}

// Populates an `InterpPrepInput` descriptor from precomputed parent-subbox geometry and metadata.
inline void populate_interp_prep_input(
    grid *child, grid *parent, Real *direct_recv_buf, enzo::amr::BoundaryFieldTarget target,
    const int ParentStartIndex[MAX_DIMENSION], const int ParentTempStartIndex[MAX_DIMENSION],
    const int ParentTempEndIndex[MAX_DIMENSION], const int ParentTempDim[MAX_DIMENSION],
    const int ParentDim[MAX_DIMENSION], const int Refinement[MAX_DIMENSION],
    const int Offset[MAX_DIMENSION], int ParentTempSize, int WorkSize, int densfield, int nbf,
    Real coef1, Real coef2, const int TargetFieldTypes[], const int SecondOrderBFlag[],
    InterpPrepInput &prep) noexcept {
  prep.child = child;
  prep.parent = parent;
  prep.direct_recv_buf = direct_recv_buf;
  prep.target = target;
  for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
    prep.ParentStartIndex[dim] = ParentStartIndex[dim];
    prep.ParentTempStartIndex[dim] = ParentTempStartIndex[dim];
    prep.ParentTempEndIndex[dim] = ParentTempEndIndex[dim];
    prep.ParentTempDim[dim] = ParentTempDim[dim];
    prep.ParentDim[dim] = ParentDim[dim];
    prep.Refinement[dim] = Refinement[dim];
    prep.Offset[dim] = Offset[dim];
  }
  prep.ParentTempSize = ParentTempSize;
  prep.WorkSize = WorkSize;
  prep.densfield = densfield;
  prep.nbf = nbf;
  prep.coef1 = coef1;
  prep.coef2 = coef2;
  for (int f = 0; f < nbf; ++f) {
    prep.FieldTypes[f] = TargetFieldTypes[f];
    prep.SecondOrderBFlag[f] = SecondOrderBFlag[f];
  }
  populate_interp_prep_field_presence(parent, direct_recv_buf, target, nbf,
                                      child->ReturnTime() == parent->ReturnTime(), prep.has_new,
                                      prep.has_old);
}

// Propagates radiative-transfer dirty flags from `parent` (or cross-rank remote parent) to `child`.
inline void propagate_parent_rt_dirty_flags([[maybe_unused]] grid *child,
                                            [[maybe_unused]] grid *parent,
                                            [[maybe_unused]] enzo::amr::BoundaryFieldTarget target,
                                            [[maybe_unused]] bool force_remote = false) noexcept {
#ifdef TRANSFER
  if (!enzo::amr::is_accel_target(target)) {
    const bool remote = force_remote || (MyProcessorNumber != parent->ReturnProcessorNumber());
    if (remote || parent->ReturnRTFieldsDirty() || parent->RadiationPresent()) {
      child->MarkRTFieldsDirty();
    }
    if (remote || parent->ReturnKdissH2IDirty() || parent->ReturnKdissH2IActiveNonZero()) {
      child->MarkKdissH2IDirty();
    }
  }
#endif
}

// Returns true if a 3D non-`MHD_CT` subgrid uses only methods supported by the hollow-shell
// prolongation kernels (`SecondOrderA`, `SecondOrderB` with `s2b==2`, `SecondOrderC`,
// `FirstOrderA`, plus skipped `RaySegments` and `DebugField`).
bool check_subgrid_shell_eligible(int grid_rank, int nbf, enzo::amr::BoundaryFieldTarget target,
                                  const int field_types[], const int SecondOrderBFlag[],
                                  bool allow_mhd_ct = false) {
  const bool block_mhd_ct = !allow_mhd_ct && !enzo::amr::is_accel_target(target) &&
                            enzo::hydro::is_mhd_ct(HydroMethod);
  if (block_mhd_ct || grid_rank != 3 || nbf <= 0) {
    return false;
  }
  for (int f = 0; f < nbf; ++f) {
    const field_type ft = static_cast<field_type>(field_types[f]);
    interpolation_type lm = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro) {
      lm = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
    }
    if (FieldTypeNoInterpolate(ft) == TRUE) {
      lm = FirstOrderA;
      if (ft == RaySegments) {
        continue;
      }
    }
    if (ft == DebugField) {
      continue;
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

bool check_subgrid_gpu_eligible(int grid_rank, int nbf, enzo::amr::BoundaryFieldTarget target,
                                const int field_types[], const int SecondOrderBFlag[],
                                bool allow_mhd_ct = false) {
  return enzo::target::gpu_active() &&
         check_subgrid_shell_eligible(grid_rank, nbf, target, field_types, SecondOrderBFlag,
                                      allow_mhd_ct);
}

// Purpose:
//   Host-side 3D RefineBy=2 SecondOrderA prolongation over a rectangular coarse strip
//   `[j_lo, j_hi) x [seg_lo, seg_hi)` at plane `k`, writing only ghost cells of `dst_f`.
//
// Algorithm Steps:
//   Step 1: Partition `[seg_lo, seg_hi)` into 128-cell aligned chunks to stay L1-resident.
//   Step 2: Maintain a 3-row rolling Y window (`r_prev`, `r_cur`, `r_next`) so each `j`
//           loads only row `j + 1` (cutting parent loads and temporal blends by 3x).
//   Step 3: Evaluate limited quarter-cell slopes and write exterior rows via SIMD
//           `write_r2_soa_row_fast_host` while masking interior rows `[gs0..ge0]`.
//
// Invariants:
//   Pure host kernel (`min_vector_width(512)`). Preserves interior child cells unmodified
//   and latches the first non-zero limiter error into `err_out`.
template <typename LoaderT>
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((min_vector_width(512)))
#endif
inline void prolong_r2_soa_shell_strip_ywin_host(
    const LoaderT &load_p, enzo::RestrictPtr<Real> dst_f, std::size_t gd0_s, std::size_t gplane,
    int gd0, int gd1, int gd2, int gs0, int gs1, int gs2, int ge0, int ge1, int ge2, int base_i,
    int base_j, int base_k, int off0, int off1, int k, int ck_lo, int j_lo, int j_hi, int seg_lo,
    int seg_hi, Real tiny_val, Real eps_denom, std::int32_t &err_out) noexcept {
  if (j_lo >= j_hi || seg_lo >= seg_hi) {
    return;
  }
  constexpr int kChunk = 128;
  alignas(64) Real a0_buf[3][kChunk + 2], a1_buf[3][kChunk + 2], m_buf[3][kChunk + 2];
  alignas(64) Real s00[kChunk + 2], s10[kChunk + 2], s01[kChunk + 2], s11[kChunk + 2];
  alignas(64) Real fbar_b[kChunk], qx_b[kChunk], qy_b[kChunk], qz_b[kChunk];

  for (int c_lo = seg_lo; c_lo < seg_hi; c_lo += kChunk) {
    const int n = enzo::min(kChunk, seg_hi - c_lo);
    const int len = n + 2;
    const int x0 = base_i + c_lo - 1;
    const int pz = base_k + k;

    // Seed sliding Y window with rows (j_lo - 1) and (j_lo); each j step loads only (j + 1).
    int r_prev = 0, r_cur = 1, r_next = 2;
    enzo::prolong::build_second_order_a_zpair_row(load_p, x0, base_j + j_lo - 1, pz, len,
                                                  a0_buf[r_prev], a1_buf[r_prev], m_buf[r_prev]);
    enzo::prolong::build_second_order_a_zpair_row(load_p, x0, base_j + j_lo, pz, len, a0_buf[r_cur],
                                                  a1_buf[r_cur], m_buf[r_cur]);

    const int t_fast_lo = (c_lo * 2 - off0 < 0) ? 1 : 0;
    const int t_fast_hi = ((c_lo + n - 1) * 2 - off0 + 1 >= gd0) ? (n - 1) : n;

    for (int j = j_lo; j < j_hi; ++j) {
      enzo::prolong::build_second_order_a_zpair_row(load_p, x0, base_j + j + 1, pz, len,
                                                    a0_buf[r_next], a1_buf[r_next], m_buf[r_next]);
      const int cj_lo = j * 2 - off1;
      if (cj_lo + 1 >= 0 && cj_lo < gd1) {
        // Step 2: Combine rolling Y-window z-pairs into 3x3 face sums and compute slopes.
        const Real *p_a0 = a0_buf[r_prev];
        const Real *c_a0 = a0_buf[r_cur];
        const Real *n_a0 = a0_buf[r_next];
        const Real *p_a1 = a1_buf[r_prev];
        const Real *c_a1 = a1_buf[r_cur];
        const Real *n_a1 = a1_buf[r_next];
        for (int t = 0; t < len; ++t) {
          s00[t] = p_a0[t] + c_a0[t];
          s10[t] = c_a0[t] + n_a0[t];
          s01[t] = p_a1[t] + c_a1[t];
          s11[t] = c_a1[t] + n_a1[t];
        }
        const int err = enzo::prolong::compute_second_order_a_r2_quarter_slopes_row(
            n, s00, s10, s01, s11, m_buf[r_cur], tiny_val, eps_denom, fbar_b, qx_b, qy_b, qz_b);
        if (err != 0 && err_out == 0) {
          err_out = err;
        }
        // Step 3: Scatter 2x2x2 child cells; use branchless SIMD writes on exterior rows.
        for (int k1 = 0; k1 < 2; ++k1) {
          const int ck = ck_lo + k1;
          if (ck < 0 || ck >= gd2) {
            continue;
          }
          const bool k_in = (ck >= gs2 && ck <= ge2);
          const Real sz = (k1 == 0) ? Real(-1.0) : Real(1.0);
          const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
          for (int j1 = 0; j1 < 2; ++j1) {
            const int cj = cj_lo + j1;
            if (cj < 0 || cj >= gd1) {
              continue;
            }
            const bool row_in = k_in && (cj >= gs1 && cj <= ge1);
            const Real sy = (j1 == 0) ? Real(-1.0) : Real(1.0);
            Real *dst_row = dst_f + k_off + static_cast<std::size_t>(cj) * gd0_s;
            if (!row_in) {
              if (t_fast_lo > 0) {
                const int ci1 = c_lo * 2 - off0 + 1;
                if (ci1 >= 0 && ci1 < gd0) {
                  dst_row[ci1] = fbar_b[0] + sy * qy_b[0] + sz * qz_b[0] + qx_b[0];
                }
              }
              if (t_fast_hi > t_fast_lo) {
                enzo::prolong::write_r2_soa_row_fast_host(
                    t_fast_hi - t_fast_lo, dst_row + (c_lo + t_fast_lo) * 2 - off0,
                    fbar_b + t_fast_lo, qx_b + t_fast_lo, qy_b + t_fast_lo, qz_b + t_fast_lo, sy,
                    sz);
              }
              if (t_fast_hi < n && t_fast_hi >= t_fast_lo) {
                const int t = n - 1;
                const int ci0 = (c_lo + t) * 2 - off0;
                if (ci0 >= 0 && ci0 < gd0) {
                  dst_row[ci0] = fbar_b[t] + sy * qy_b[t] + sz * qz_b[t] - qx_b[t];
                }
              }
            } else {
              // Interior (j, k) row: write only left/right ghost margins outside [gs0, ge0].
              for (int t = 0; t < n; ++t) {
                const int ci0 = (c_lo + t) * 2 - off0;
                const Real base = fbar_b[t] + sy * qy_b[t] + sz * qz_b[t];
                if (ci0 >= 0 && ci0 < gd0 && !(ci0 >= gs0 && ci0 <= ge0)) {
                  dst_row[ci0] = base - qx_b[t];
                }
                const int ci1 = ci0 + 1;
                if (ci1 >= 0 && ci1 < gd0 && !(ci1 >= gs0 && ci1 <= ge0)) {
                  dst_row[ci1] = base + qx_b[t];
                }
              }
            }
          }
        }
      }
      const int old_prev = r_prev;
      r_prev = r_cur;
      r_cur = r_next;
      r_next = old_prev;
    }
  }
}

// Host-side 3D hollow-shell prolongation over all coarse cells covering one child field's
// ghost zone. Reads parent data via `load_p` and writes ghost cells of `dst_f` (code units),
// latching `err_out` on slope error; caller ensures host-resident buffers and valid bounds.
template <typename LoaderT>
inline void prolong_shell_field_host_3d(const LoaderT &load_p, enzo::RestrictPtr<Real> dst_f,
                                        std::uint8_t method, std::uint8_t posflag, int gd0, int gd1,
                                        int gd2, int gs0, int gs1, int gs2, int ge0, int ge1,
                                        int ge2, int ps0, int ps1, int ps2, int psc0, int psc1,
                                        int psc2, int pts_i0, int pts_i1, int pts_i2, int cdim0,
                                        int cdim1, int cdim2, int r0, int r1, int r2, int off0,
                                        int off1, int off2, Real tiny_val, Real eps_denom,
                                        std::int32_t &err_out) noexcept {
  const ProlongCoarseShellGeom geom = make_prolong_coarse_shell_geom(
      gd0, gd1, gd2, gs0, gs1, gs2, ge0, ge1, ge2, ps0, ps1, ps2, psc0, psc1, psc2, pts_i0, pts_i1,
      pts_i2, r0, r1, r2, off0, off1, off2);
  const int right_skip_i = (ge0 + 1 + off0) / r0;

  // Fast path for the dominant 3D RefineBy=2 SecondOrderA case on FP32: uses 3-row sliding Y
  // window (3x fewer parent loads/temporal blends vs per-j 3x3) and contiguous AVX-512 SIMD.
  // FP64 retains exact corner summation order for strict bitwise answer parity.
  if constexpr (sizeof(Real) == 4) {
    if (method == kMethodSecondOrderA && r0 == 2 && r1 == 2 && r2 == 2) {
      const std::size_t gd0_s = static_cast<std::size_t>(gd0);
      const std::size_t gplane = gd0_s * static_cast<std::size_t>(gd1);
      const int base_i = ps0 + psc0;
      const int base_j = ps1 + psc1;
      const int base_k = ps2 + psc2;
      int i_min = 0;
      while (i_min < cdim0 && i_min * 2 - off0 + 1 < 0) {
        ++i_min;
      }
      int i_max = cdim0;
      while (i_max > i_min && (i_max - 1) * 2 - off0 >= gd0) {
        --i_max;
      }
      int j_min = 0;
      while (j_min < cdim1 && j_min * 2 - off1 + 1 < 0) {
        ++j_min;
      }
      int j_max = cdim1;
      while (j_max > j_min && (j_max - 1) * 2 - off1 >= gd1) {
        --j_max;
      }
      if (i_min >= i_max || j_min >= j_max) {
        return;
      }
      // Compute interior hole bounds [hole_lo, hole_hi) and [j_hole_lo, j_hole_hi) in coarse
      // coordinates so interior k-planes decompose into 4 disjoint exterior strips.
      const int raw_hole_lo = (gs0 + off0 + 1) / 2;
      const int raw_hole_hi = (ge0 + off0 >= 1) ? ((ge0 + off0 - 1) / 2 + 1) : 0;
      const int hole_lo = enzo::max(i_min, enzo::min(i_max, raw_hole_lo));
      const int hole_hi = enzo::max(hole_lo, enzo::min(i_max, raw_hole_hi));

      const int raw_j_hole_lo = (gs1 + off1 + 1) / 2;
      const int raw_j_hole_hi = (ge1 + off1 >= 1) ? ((ge1 + off1 - 1) / 2 + 1) : 0;
      const int j_hole_lo = enzo::max(j_min, enzo::min(j_max, raw_j_hole_lo));
      const int j_hole_hi = enzo::max(j_hole_lo, enzo::min(j_max, raw_j_hole_hi));

      // Prolong each coarse k-plane as one full strip (k-cap) or four perimeter strips.
      for (int k = 0; k < cdim2; ++k) {
        const int ck_lo = k * 2 - off2;
        if (ck_lo + 1 < 0 || ck_lo >= gd2) {
          continue;
        }
        const bool k_all_in = (ck_lo >= gs2 && ck_lo + 1 <= ge2);
        if (!k_all_in || hole_lo >= hole_hi || j_hole_lo >= j_hole_hi) {
          prolong_r2_soa_shell_strip_ywin_host(load_p, dst_f, gd0_s, gplane, gd0, gd1, gd2, gs0,
                                               gs1, gs2, ge0, ge1, ge2, base_i, base_j, base_k,
                                               off0, off1, k, ck_lo, j_min, j_max, i_min, i_max,
                                               tiny_val, eps_denom, err_out);
        } else {
          if (j_min < j_hole_lo) {
            prolong_r2_soa_shell_strip_ywin_host(load_p, dst_f, gd0_s, gplane, gd0, gd1, gd2, gs0,
                                                 gs1, gs2, ge0, ge1, ge2, base_i, base_j, base_k,
                                                 off0, off1, k, ck_lo, j_min, j_hole_lo, i_min,
                                                 i_max, tiny_val, eps_denom, err_out);
          }
          if (i_min < hole_lo) {
            prolong_r2_soa_shell_strip_ywin_host(load_p, dst_f, gd0_s, gplane, gd0, gd1, gd2, gs0,
                                                 gs1, gs2, ge0, ge1, ge2, base_i, base_j, base_k,
                                                 off0, off1, k, ck_lo, j_hole_lo, j_hole_hi, i_min,
                                                 hole_lo, tiny_val, eps_denom, err_out);
          }
          if (hole_hi < i_max) {
            prolong_r2_soa_shell_strip_ywin_host(load_p, dst_f, gd0_s, gplane, gd0, gd1, gd2, gs0,
                                                 gs1, gs2, ge0, ge1, ge2, base_i, base_j, base_k,
                                                 off0, off1, k, ck_lo, j_hole_lo, j_hole_hi,
                                                 hole_hi, i_max, tiny_val, eps_denom, err_out);
          }
          if (j_hole_hi < j_max) {
            prolong_r2_soa_shell_strip_ywin_host(load_p, dst_f, gd0_s, gplane, gd0, gd1, gd2, gs0,
                                                 gs1, gs2, ge0, ge1, ge2, base_i, base_j, base_k,
                                                 off0, off1, k, ck_lo, j_hole_hi, j_max, i_min,
                                                 i_max, tiny_val, eps_denom, err_out);
          }
        }
      }
      return;
    }
  }

  // Fallback for general refinement factors or non-SecondOrderA interpolation methods.
  for (int k = 0; k < cdim2; ++k) {
    const int ck_lo = k * r2 - off2;
    const int ck_hi = ck_lo + r2 - 1;
    if (ck_hi < 0 || ck_lo >= gd2) {
      continue;
    }
    const bool k_all_in = (ck_lo >= gs2 && ck_hi <= ge2);
    for (int j = 0; j < cdim1; ++j) {
      const int cj_lo = j * r1 - off1;
      const int cj_hi = cj_lo + r1 - 1;
      if (cj_hi < 0 || cj_lo >= gd1) {
        continue;
      }
      const bool kj_all_in = k_all_in && (cj_lo >= gs1 && cj_hi <= ge1);
      for (int i = 0; i < cdim0; ++i) {
        const int ci_lo = i * r0 - off0;
        const int ci_hi = ci_lo + r0 - 1;
        if (ci_hi < 0 || ci_lo >= gd0) {
          continue;
        }
        if (kj_all_in && ci_lo >= gs0 && ci_hi <= ge0) {
          if (right_skip_i > i) {
            i = right_skip_i - 1;
          }
          continue;
        }
        prolong_coarse_cell_to_ghost_shell_3d(load_p, dst_f, method, posflag, /*valid_ptr=*/true,
                                              geom, i, j, k, ci_lo, cj_lo, ck_lo, tiny_val,
                                              eps_denom, &err_out);
      }
    }
  }
}

// Purpose:
//   Prolongs parent ghost values onto a 3D child grid directly on the host without allocating
//   full `TempSize` temporary arrays, operating over field slice `[f_begin, f_end)`.
//
// Discretization:
//   Blends `coef1 * pold + coef2 * pnew` inline (skipping old loads when `same_time`,
//   `recv_is_preblended`, or accel fallback sets `pold == pnew`), zero-fills ghost slabs for
//   `DebugField` or null parent fields, and invokes `prolong_shell_field_host_3d`.
//
// Algorithm Steps:
//   Step 1: Derive child ghost-shell extents, aligned coarse parent bounds, and strides.
//   Step 2: Parallelize across `[f_begin, f_end)` and resolve parent slab pointers.
//   Step 3: Zero-fill missing/`DebugField` ghosts or prolong via `classify_prolong_method`.
//   Step 4: Raise lowest failing field error and optionally call `RestoreEnergyConsistency`.
//
// Preconditions: Caller ensures host-resident slabs and shell-eligible 3D non-conservative grids.
int run_interp_boundary_host_shell_only(
    grid *child, grid *parent, const Real *direct_recv_buf, bool recv_is_preblended,
    enzo::amr::BoundaryFieldTarget target, const int ParentStartIndex[MAX_DIMENSION],
    const int ParentTempStartIndex[MAX_DIMENSION], const int ParentTempEndIndex[MAX_DIMENSION],
    const int ParentDim[MAX_DIMENSION], const int Refinement[MAX_DIMENSION],
    const int Offset[MAX_DIMENSION], int ParentTempSize, int nbf, const int TargetFieldTypes[],
    const int SecondOrderBFlag[], Real coef1, Real coef2, bool same_time, int inner_nt,
    int f_begin = 0, int f_end = -1, bool do_restore_energy = true,
    const int *hollow_in_lo = nullptr, const int *hollow_in_hi = nullptr,
    int recv_field_stride = 0) {
  const bool accel_mode = enzo::amr::is_accel_target(target);
  const int gd0 = child->GetGridDimension(0);
  const int gd1 = child->GetGridDimension(1);
  const int gd2 = child->GetGridDimension(2);
  const int gs0 = child->GetGridStartIndex(0);
  const int gs1 = child->GetGridStartIndex(1);
  const int gs2 = child->GetGridStartIndex(2);
  const int ge0 = child->GetGridEndIndex(0);
  const int ge1 = child->GetGridEndIndex(1);
  const int ge2 = child->GetGridEndIndex(2);
  const int ps0 = ParentStartIndex[0];
  const int ps1 = ParentStartIndex[1];
  const int ps2 = ParentStartIndex[2];
  const int r0 = Refinement[0];
  const int r1 = Refinement[1];
  const int r2 = Refinement[2];
  const int off0 = Offset[0];
  const int off1 = Offset[1];
  const int off2 = Offset[2];
  const int pts_i0 = ParentTempStartIndex[0];
  const int pts_i1 = ParentTempStartIndex[1];
  const int pts_i2 = ParentTempStartIndex[2];
  const int psc0 = pts_i0 / r0;
  const int psc1 = pts_i1 / r1;
  const int psc2 = pts_i2 / r2;
  const int cdim0 = (ParentTempEndIndex[0] - pts_i0 + 1) / r0;
  const int cdim1 = (ParentTempEndIndex[1] - pts_i1 + 1) / r1;
  const int cdim2 = (ParentTempEndIndex[2] - pts_i2 + 1) / r2;
  const std::size_t pd0_s = static_cast<std::size_t>(ParentDim[0]);
  const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(ParentDim[1]);
  const std::size_t ptsz_s = static_cast<std::size_t>(ParentTempSize);
  const std::size_t gd0_s = static_cast<std::size_t>(gd0);
  const std::size_t gplane = gd0_s * static_cast<std::size_t>(gd1);
  const Real tiny_val = static_cast<Real>(tiny_number);
  const Real eps_denom = static_cast<Real>(1.0e-35);

  // Step 2: Parallelize over `[fb, fe)` and resolve direct-recv or parent host field pointers.
  const bool use_dense_slopes = (!accel_mode && !same_time && direct_recv_buf == nullptr &&
                                 HighOrderParams.amr_high_order_time_interp != 0 &&
                                 parent != nullptr && parent->HasValidDenseOutputSlopes());
  const Real *parent_s0_slab = nullptr;
  const Real *parent_s1_slab = nullptr;
  std::size_t parent_ds_stride = 0;
  if (use_dense_slopes) {
    parent->EnsureDenseOutputSlopesOnHost();
    parent_s0_slab = parent->GetDenseOutputSlope0Host();
    parent_s1_slab = parent->GetDenseOutputSlope1Host();
    parent_ds_stride = static_cast<std::size_t>(parent->GetDenseOutputSlopeStride());
  }
  const int fb = enzo::max(0, f_begin);
  const int fe = (f_end < 0 || f_end > nbf) ? nbf : f_end;
  // Skip zero-valued RT rate/kdiss fields when neither parent nor child carries radiation.
#ifdef TRANSFER
  const bool skip_rt_rates =
      (direct_recv_buf == nullptr && !accel_mode && !parent->RadiationPresent() &&
       !parent->ReturnRTFieldsDirty() && (same_time || !parent->ReturnOldRTFieldsDirty()) &&
       !child->RadiationPresent() && !child->ReturnRTFieldsDirty());
  const bool skip_kdiss =
      (direct_recv_buf == nullptr && !accel_mode && !parent->ReturnKdissH2IDirty() &&
       !parent->ReturnKdissH2IActiveNonZero() && (same_time || !parent->ReturnOldKdissH2IDirty()) &&
       !child->ReturnKdissH2IDirty() && !child->ReturnKdissH2IActiveNonZero());
#endif
  // Launch OpenMP field loop; allocate per-thread hollow-shell unpack slabs outside the
  // parallel region via ScratchScope (avoids TLS inside outlined OpenMP offload TUs).
  const bool unpack_hollow =
      (direct_recv_buf != nullptr && recv_is_preblended && hollow_in_lo != nullptr &&
       hollow_in_hi != nullptr && recv_field_stride > 0);
#ifdef _OPENMP
  const bool par_fields = (inner_nt > 1 && (fe - fb) > 1 && cdim0 * cdim1 * cdim2 >= 256);
  const int hollow_nt = par_fields ? inner_nt : 1;
#else
  const int hollow_nt = 1;
#endif
  enzo::ScratchScope hollow_scratch;
  Real *const hollow_pool =
      unpack_hollow ? hollow_scratch.alloc<Real>(static_cast<std::size_t>(hollow_nt) * ptsz_s)
                    : nullptr;
  int failed_field = -1;

#ifdef _OPENMP
#pragma omp parallel if (par_fields) num_threads(inner_nt)
#endif
  {
#ifdef _OPENMP
    const int h_tid = par_fields ? omp_get_thread_num() : 0;
#else
    const int h_tid = 0;
#endif
    Real *const hollow_tmp_ptr =
        unpack_hollow ? (hollow_pool + static_cast<std::size_t>(h_tid) * ptsz_s) : nullptr;
    // Process each target field in [fb, fe), skipping zero-valued RT fields when clean.
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int f = fb; f < fe; ++f) {
      const field_type ft = static_cast<field_type>(TargetFieldTypes[f]);
      if (ft == RaySegments && FieldTypeNoInterpolate(ft) == TRUE) {
        continue;
      }
#ifdef TRANSFER
      if (skip_rt_rates && ((FieldTypeIsRadiation(ft) == TRUE && ft != kdissH2I) ||
                            (ft >= RadPressure0 && ft <= RadPressure2))) {
        continue;
      }
      if (skip_kdiss && ft == kdissH2I) {
        continue;
      }
#endif
      Real *dst_f = child->GetBoundaryTargetFieldHost(target, f);
      if (dst_f == nullptr) {
        continue;
      }

      // Resolve source parent pointers, unpacking hollow-shell MPI buffers into a full slice.
      const Real *pnew_f = nullptr;
      const Real *pold_f = nullptr;
      if (unpack_hollow) {
        const Real *src_s = direct_recv_buf + static_cast<std::size_t>(f) *
                                                  static_cast<std::size_t>(recv_field_stride);
        Real *dst_s = hollow_tmp_ptr;
        const int ptd0 = ParentDim[0];
        const int ptd1 = ParentDim[1];
        const int ptd2 = ParentDim[2];
        const int il0 = hollow_in_lo[0], ih0 = hollow_in_hi[0];
        const int il1 = hollow_in_lo[1], ih1 = hollow_in_hi[1];
        const int il2 = hollow_in_lo[2], ih2 = hollow_in_hi[2];
        const int rcnt = ptd0 - 1 - ih0;
        std::size_t in_off = 0;
        for (int k = 0; k < ptd2; ++k) {
          const std::size_t kbase = static_cast<std::size_t>(k) * pplane_s;
          if (k < il2 || k > ih2) {
            std::memcpy(dst_s + kbase, src_s + in_off, pplane_s * sizeof(Real));
            in_off += pplane_s;
          } else {
            for (int j = 0; j < ptd1; ++j) {
              const std::size_t row = kbase + static_cast<std::size_t>(j) * pd0_s;
              if (j < il1 || j > ih1) {
                std::memcpy(dst_s + row, src_s + in_off, pd0_s * sizeof(Real));
                in_off += pd0_s;
              } else {
                std::memcpy(dst_s + row, src_s + in_off,
                            static_cast<std::size_t>(il0) * sizeof(Real));
                in_off += static_cast<std::size_t>(il0);
                std::memcpy(dst_s + row + static_cast<std::size_t>(ih0 + 1), src_s + in_off,
                            static_cast<std::size_t>(rcnt) * sizeof(Real));
                in_off += static_cast<std::size_t>(rcnt);
              }
            }
          }
        }
        pnew_f = dst_s;
        pold_f = dst_s;
      } else {
        // Direct full-subbox receive buffer or rank-local parent field pointers.
        pnew_f = (direct_recv_buf != nullptr)
                     ? (direct_recv_buf + static_cast<std::size_t>(f) * ptsz_s)
                     : parent->GetBoundaryTargetFieldHost(target, f);
        pold_f = (direct_recv_buf != nullptr)
                     ? ((same_time || recv_is_preblended)
                            ? pnew_f
                            : (direct_recv_buf + static_cast<std::size_t>(nbf + f) * ptsz_s))
                     : (same_time ? pnew_f : parent->GetBoundaryTargetOldFieldHost(target, f));
      }
      if (accel_mode && pold_f == nullptr) {
        pold_f = pnew_f;
      }

      // Step 3: Zero-fill `DebugField` / missing parent ghosts, else run hollow-shell prolongation.
      if (ft == DebugField || pnew_f == nullptr || pold_f == nullptr) {
        for (int kk = 0; kk < gd2; ++kk) {
          const bool k_in = (kk >= gs2 && kk <= ge2);
          for (int jj = 0; jj < gd1; ++jj) {
            const bool kj_in = k_in && (jj >= gs1 && jj <= ge1);
            const std::size_t row =
                static_cast<std::size_t>(kk) * gplane + static_cast<std::size_t>(jj) * gd0_s;
            if (!kj_in) {
              std::fill_n(dst_f + row, gd0_s, Real(0.0));
            } else {
              std::fill_n(dst_f + row, static_cast<std::size_t>(gs0), Real(0.0));
              std::fill_n(dst_f + row + static_cast<std::size_t>(ge0 + 1),
                          static_cast<std::size_t>(gd0 - ge0 - 1), Real(0.0));
            }
          }
        }
        continue;
      }

      // Dispatch pure-new/preblended loader (`pold_f == pnew_f`) vs temporal-blend loader.
      const std::uint8_t method = static_cast<std::uint8_t>(enzo::prolong::classify_prolong_method(
          /*is_debug=*/false, FieldTypeNoInterpolate(ft) == TRUE, /*is_ray_segments=*/false,
          HydroMethod == Zeus_Hydro, InterpolationMethod, SecondOrderBFlag[f]));

      std::int32_t loc_err = 0;
      const std::uint8_t pflag = static_cast<std::uint8_t>(SecondOrderBFlag[f]);
      if (pold_f == pnew_f) {
        const InterpField3DLoader load_p{pnew_f, pd0_s, pplane_s};
        prolong_shell_field_host_3d(load_p, dst_f, method, pflag, gd0, gd1, gd2, gs0, gs1, gs2, ge0,
                                    ge1, ge2, ps0, ps1, ps2, psc0, psc1, psc2, pts_i0, pts_i1,
                                    pts_i2, cdim0, cdim1, cdim2, r0, r1, r2, off0, off1, off2,
                                    tiny_val, eps_denom, loc_err);
      } else {
        // Temporal-blend loader: attach dense-output slopes when present for cubic Hermite.
        const Real *ps0_f =
            (parent_s0_slab != nullptr && parent_s1_slab != nullptr && parent_ds_stride > 0)
                ? (parent_s0_slab + static_cast<std::size_t>(f) * parent_ds_stride)
                : nullptr;
        const Real *ps1_f =
            (parent_s0_slab != nullptr && parent_s1_slab != nullptr && parent_ds_stride > 0)
                ? (parent_s1_slab + static_cast<std::size_t>(f) * parent_ds_stride)
                : nullptr;
        const bool is_pos = enzo::prolong::is_positive_baryon_field_type(static_cast<int>(ft));
        const InterpTemporalParentLoader load_p{pold_f, pnew_f, ps0_f, ps1_f,   coef1,
                                                coef2,  is_pos, pd0_s, pplane_s};
        prolong_shell_field_host_3d(load_p, dst_f, method, pflag, gd0, gd1, gd2, gs0, gs1, gs2, ge0,
                                    ge1, ge2, ps0, ps1, ps2, psc0, psc1, psc2, pts_i0, pts_i1,
                                    pts_i2, cdim0, cdim1, cdim2, r0, r1, r2, off0, off1, off2,
                                    tiny_val, eps_denom, loc_err);
      }
      if (loc_err != 0) {
#ifdef _OPENMP
#pragma omp critical(interp_boundary_host_shell_err)
#endif
        {
          if (failed_field < 0 || f < failed_field) {
            failed_field = f;
          }
        }
      }
    }
  }

  if (failed_field >= 0) {
    ENZO_VFAIL("P{}: NaN/error interpolating field {} in shell-only host prolongation.\n",
               MyProcessorNumber, failed_field);
  }

  if (do_restore_energy && !accel_mode && DualEnergyFormalism) {
    if (child->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
      ENZO_FAIL("Error in grid->RestoreEnergyConsistency.\n");
    }
  }
  return SUCCESS;
}

// Host-staged descriptor and temporary device-buffer plan for a GPU parent-prolongation batch.
struct GpuInterpBatchPlan {
  std::vector<InterpSubDesc> h_subs;
  std::vector<InterpFieldMeta> h_metas;
  std::vector<std::size_t> ptemp_offs;
  std::vector<std::size_t> work_offs;
  std::vector<Real *> temp_recv_allocs;
  std::vector<std::size_t> temp_recv_bytes;
  std::size_t total_ptemp_elems = 0;
  std::size_t total_work_elems = 0;
  int max_ptsz = 0;
  int max_nbf_ncorners = 0;
  int max_nbf_ncoarse = 0;
  int max_n_shell = 0;
  bool any_second_order_a = false;
  bool any_post_pass = false;
  bool any_conservative = false;

  void reset(int nsub) {
    h_subs.clear();
    h_metas.clear();
    temp_recv_allocs.clear();
    temp_recv_bytes.clear();
    h_subs.reserve(static_cast<std::size_t>(nsub));
    ptemp_offs.assign(static_cast<std::size_t>(nsub), 0);
    work_offs.assign(static_cast<std::size_t>(nsub), 0);
    total_ptemp_elems = 0;
    total_work_elems = 0;
    max_ptsz = 0;
    max_nbf_ncorners = 0;
    max_nbf_ncoarse = 0;
    max_n_shell = 0;
    any_second_order_a = false;
    any_post_pass = false;
    any_conservative = false;
  }

  void release_temp_recvs() noexcept {
    for (std::size_t k = 0; k < temp_recv_allocs.size(); ++k) {
      enzo::device_pool::free_device_slab(temp_recv_allocs[k], temp_recv_bytes[k]);
    }
    temp_recv_allocs.clear();
    temp_recv_bytes.clear();
  }
};

struct ParentDeviceResidencyMemo {
  grid *prev_parent = nullptr;
  std::uint32_t prev_pmask = 0;
  bool prev_parent_accel = false;
};

struct DualEnergyFieldMemo {
  int nbf = -1;
  int d = 0, ge = 0, v1 = 0, v2 = 0, v3 = 0, te = 0, b1 = 0, b2 = 0, b3 = 0;
};

// Resolves child and parent (or cross-rank `direct_recv_buf`) device slab pointers and strides,
// preserving `OldAccelerationField -> AccelerationField` restart fallback.
void resolve_gpu_subgrid_device_slabs(const InterpPrepInput &in, ParentDeviceResidencyMemo &pmemo,
                                      GpuInterpBatchPlan &plan, InterpSubDesc &sd) {
  grid *child = in.child;
  grid *parent = in.parent;
  const bool accel_mode = enzo::amr::is_accel_target(in.target);
  const bool same_time = in.preblended_recv || (child->ReturnTime() == parent->ReturnTime());
  const int nbf = in.nbf;

  if (accel_mode && child->GetAccelerationFieldHost(0) == NULL) {
    child->AllocateAccelSlab(child->GetGridSize(), true);
  }
  const std::uint32_t child_mask = accel_mode ? enzo::target::kAccel : enzo::target::kBaryons;
  child->RequireOnDevice(child_mask, enzo::target::AccessMode::kReadWrite);
  sd.d_child = child->GetDeviceBoundaryTargetSlab(in.target);
  sd.child_stride = child->GetBoundaryTargetStride(in.target);

  // Step 1: Resolve cross-rank pre-uploaded device buffer or upload host `direct_recv_buf`.
  if (in.direct_recv_device_buf != nullptr) {
    sd.d_pnew = in.direct_recv_device_buf;
    sd.d_pold = same_time
                    ? in.direct_recv_device_buf
                    : (in.direct_recv_device_buf +
                       static_cast<std::size_t>(nbf) * static_cast<std::size_t>(in.ParentTempSize));
    sd.pnew_stride = in.ParentTempSize;
    sd.pold_stride = in.ParentTempSize;
    return;
  }

  if (in.direct_recv_buf != NULL) {
    const std::size_t recv_fields =
        same_time ? static_cast<std::size_t>(nbf) : static_cast<std::size_t>(2 * nbf);
    const std::size_t rbytes =
        recv_fields * static_cast<std::size_t>(in.ParentTempSize) * sizeof(Real);
    Real *d_recv = nullptr;
    if (enzo::target::unified_memory_compiled()) {
      d_recv = in.direct_recv_buf;
    } else {
      d_recv = static_cast<Real *>(enzo::device_pool::alloc_device_slab(rbytes));
      enzo::device_pool::memcpy_h2d(d_recv, in.direct_recv_buf, rbytes, 0,
                                    accel_mode ? enzo::target::FieldGroupIndex::kAccel
                                               : enzo::target::FieldGroupIndex::kBaryons);
      plan.temp_recv_allocs.push_back(d_recv);
      plan.temp_recv_bytes.push_back(rbytes);
    }
    sd.d_pnew = d_recv;
    sd.d_pold = same_time ? d_recv
                          : (d_recv + static_cast<std::size_t>(nbf) *
                                          static_cast<std::size_t>(in.ParentTempSize));
    sd.pnew_stride = in.ParentTempSize;
    sd.pold_stride = in.ParentTempSize;
    return;
  }

  // Step 2: Resolve local parent acceleration slabs (preserving OldAccel -> Accel fallback).
  if (accel_mode) {
    const bool has_old_acc = (parent->GetOldAccelerationFieldHost(0) != NULL);
    const std::uint32_t pmask = (same_time || !has_old_acc)
                                    ? enzo::target::kAccel
                                    : (enzo::target::kAccel | enzo::target::kOldAccel);
    if (parent != pmemo.prev_parent || pmask != pmemo.prev_pmask || !pmemo.prev_parent_accel) {
      parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
      pmemo.prev_parent = parent;
      pmemo.prev_pmask = pmask;
      pmemo.prev_parent_accel = true;
    }
    sd.d_pnew = parent->GetDeviceAccelSlab();
    sd.pnew_stride = parent->GetAccelFieldStride();
    sd.d_pold = (same_time || !has_old_acc) ? sd.d_pnew : parent->GetDeviceOldAccelSlab();
    sd.pold_stride =
        (same_time || !has_old_acc) ? sd.pnew_stride : parent->GetOldAccelFieldStride();
    if (sd.d_pold == nullptr) {
      sd.d_pold = sd.d_pnew;
      sd.pold_stride = sd.pnew_stride;
    }
    return;
  }

  // Step 3: Resolve local parent baryon slabs with memoized device residency transitions.
  const std::uint32_t pmask =
      same_time ? enzo::target::kBaryons : (enzo::target::kBaryons | enzo::target::kOldBaryons);
  if (parent != pmemo.prev_parent || pmask != pmemo.prev_pmask || pmemo.prev_parent_accel) {
    parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
    pmemo.prev_parent = parent;
    pmemo.prev_pmask = pmask;
    pmemo.prev_parent_accel = false;
  }
  sd.d_pnew = parent->GetDeviceBaryonSlab();
  sd.pnew_stride = parent->GetBaryonFieldStride();
  sd.d_pold = same_time ? sd.d_pnew : parent->GetDeviceOldBaryonSlab();
  sd.pold_stride = same_time ? sd.pnew_stride : parent->GetOldBaryonFieldStride();
  if (sd.d_pold == nullptr) {
    sd.d_pold = sd.d_pnew;
    sd.pold_stride = sd.pnew_stride;
  }
  if (!same_time && HighOrderParams.amr_high_order_time_interp != 0 &&
      parent->HasValidDenseOutputSlopes()) {
    parent->EnsureDenseOutputSlopesOnDevice();
    sd.d_ps0 = parent->GetDeviceDenseOutputSlope0();
    sd.d_ps1 = parent->GetDeviceDenseOutputSlope1();
    sd.ps_stride = parent->GetDenseOutputSlopeStride();
  }
}

// Populates child/parent dimensions, coarse/corner extents, fine ghost-shell count (`n_shell`),
// and hollow coarse-shell interior-hole bounds on `sd`.
void populate_interp_sub_desc_geometry(const InterpPrepInput &in, InterpSubDesc &sd) noexcept {
  grid *child = in.child;
  const bool accel_mode = enzo::amr::is_accel_target(in.target);
  sd.gd0 = child->GetGridDimension(0);
  sd.gd1 = child->GetGridDimension(1);
  sd.gd2 = child->GetGridDimension(2);
  sd.gplane = sd.gd0 * sd.gd1;
  sd.gs0 = child->GetGridStartIndex(0);
  sd.gs1 = child->GetGridStartIndex(1);
  sd.gs2 = child->GetGridStartIndex(2);
  sd.ge0 = child->GetGridEndIndex(0);
  sd.ge1 = child->GetGridEndIndex(1);
  sd.ge2 = child->GetGridEndIndex(2);
  sd.pd0 = in.ParentDim[0];
  sd.pd1 = in.ParentDim[1];
  sd.ps0 = in.ParentStartIndex[0];
  sd.ps1 = in.ParentStartIndex[1];
  sd.ps2 = in.ParentStartIndex[2];
  sd.ptd0 = in.ParentTempDim[0];
  sd.ptd1 = in.ParentTempDim[1];
  sd.ptd2 = in.ParentTempDim[2];
  sd.ptplane = sd.ptd0 * sd.ptd1;
  sd.ptsz = in.ParentTempSize;
  // Store coarse-cell counts, corner work dimensions, refinement factors, and physics flags.
  sd.cdim0 = (in.ParentTempEndIndex[0] - in.ParentTempStartIndex[0] + 1) / in.Refinement[0];
  sd.cdim1 = (in.ParentTempEndIndex[1] - in.ParentTempStartIndex[1] + 1) / in.Refinement[1];
  sd.cdim2 = (in.ParentTempEndIndex[2] - in.ParentTempStartIndex[2] + 1) / in.Refinement[2];
  sd.cplane = sd.cdim0 * sd.cdim1;
  sd.ncoarse = sd.cplane * sd.cdim2;
  sd.w0 = sd.cdim0 + 1;
  sd.w1 = sd.cdim1 + 1;
  sd.w2 = sd.cdim2 + 1;
  sd.wplane = sd.w0 * sd.w1;
  sd.ncorners = sd.wplane * sd.w2;
  sd.psc0 = in.ParentTempStartIndex[0] / in.Refinement[0];
  sd.psc1 = in.ParentTempStartIndex[1] / in.Refinement[1];
  sd.psc2 = in.ParentTempStartIndex[2] / in.Refinement[2];
  sd.pts_i0 = in.ParentTempStartIndex[0];
  sd.pts_i1 = in.ParentTempStartIndex[1];
  sd.pts_i2 = in.ParentTempStartIndex[2];
  sd.r0 = in.Refinement[0];
  sd.r1 = in.Refinement[1];
  sd.r2 = in.Refinement[2];
  sd.off0 = in.Offset[0];
  sd.off1 = in.Offset[1];
  sd.off2 = in.Offset[2];
  sd.nbf = in.nbf;
  sd.dens_f = in.densfield;
  sd.conservative_interp = (!accel_mode && ConservativeInterpolation && in.densfield >= 0) ? 1 : 0;
  sd.dual_energy = (!accel_mode && DualEnergyFormalism) ? 1 : 0;
  sd.use_mhd_rk = (HydroMethod == MHD_RK) ? 1 : 0;
  sd.coef1 = in.coef1;
  sd.coef2 = in.coef2;

  // Compute compacted fine ghost-shell count (`n_shell`) and coarse interior-hole bounds.
  const int nz_mid = sd.ge2 - sd.gs2 + 1;
  const int ny_mid = sd.ge1 - sd.gs1 + 1;
  const int n_z = (sd.gs2 + (sd.gd2 - 1 - sd.ge2)) * sd.gd0 * sd.gd1;
  const int n_y = (sd.gs1 + (sd.gd1 - 1 - sd.ge1)) * sd.gd0 * nz_mid;
  const int n_x = (sd.gs0 + (sd.gd0 - 1 - sd.ge0)) * ny_mid * nz_mid;
  sd.n_shell = n_z + n_y + n_x;

  auto compute_hole_bounds = [](int cdim, int r, int off, int gs, int ge, int &h0,
                                int &h1) noexcept {
    const int num_lo = gs + off;
    h0 = (num_lo <= 0) ? 0 : ((num_lo + r - 1) / r);
    const int num_hi = ge + off - r + 1;
    h1 = (num_hi < 0) ? -1 : (num_hi / r);
    if (h0 < 0)
      h0 = 0;
    if (h1 >= cdim)
      h1 = cdim - 1;
  };
  compute_hole_bounds(sd.cdim0, sd.r0, sd.off0, sd.gs0, sd.ge0, sd.hole_i0, sd.hole_i1);
  compute_hole_bounds(sd.cdim1, sd.r1, sd.off1, sd.gs1, sd.ge1, sd.hole_j0, sd.hole_j1);
  compute_hole_bounds(sd.cdim2, sd.r2, sd.off2, sd.gs2, sd.ge2, sd.hole_k0, sd.hole_k1);
  if (sd.hole_i0 <= sd.hole_i1 && sd.hole_j0 <= sd.hole_j1 && sd.hole_k0 <= sd.hole_k1) {
    const int nx_hole = sd.hole_i1 - sd.hole_i0 + 1;
    const int ny_hole = sd.hole_j1 - sd.hole_j0 + 1;
    const int nz_hole = sd.hole_k1 - sd.hole_k0 + 1;
    sd.n_coarse_shell = sd.ncoarse - nx_hole * ny_hole * nz_hole;
  } else {
    sd.hole_i0 = 1;
    sd.hole_i1 = 0;
    sd.n_coarse_shell = sd.ncoarse;
  }
}

// Builds `InterpSubDesc`, deduplicated `InterpFieldMeta`, and workspace offsets for all `nsub`
// items.
void build_gpu_interp_batch_plan(const InterpPrepInput *inputs, int nsub,
                                 GpuInterpBatchPlan &plan) {
  plan.reset(nsub);
  ParentDeviceResidencyMemo pmemo;
  DualEnergyFieldMemo def_memo;
  int last_meta_off = -1;
  int last_meta_nbf = -1;
  bool last_meta_sub_soa = false;
  InterpFieldMeta tmp_metas[MAX_NUMBER_OF_BARYON_FIELDS];

  for (int s = 0; s < nsub; ++s) {
    const InterpPrepInput &in = inputs[s];
    grid *child = in.child;
    const int nbf = in.nbf;

    InterpSubDesc sd{};
    resolve_gpu_subgrid_device_slabs(in, pmemo, plan, sd);
    populate_interp_sub_desc_geometry(in, sd);

    // Cache physical field indices across uniform-field subgrids when DualEnergyFormalism is on.
    if (sd.dual_energy) {
      if (def_memo.nbf == nbf && def_memo.d >= 0 && def_memo.d < nbf &&
          in.FieldTypes[def_memo.d] == Density && def_memo.ge >= 0 && def_memo.ge < nbf &&
          in.FieldTypes[def_memo.ge] == InternalEnergy && def_memo.te >= 0 && def_memo.te < nbf &&
          in.FieldTypes[def_memo.te] == TotalEnergy && def_memo.v1 >= 0 && def_memo.v1 < nbf &&
          in.FieldTypes[def_memo.v1] == Velocity1) {
        sd.dens_f = def_memo.d;
        sd.ge_f = def_memo.ge;
        sd.te_f = def_memo.te;
        sd.v1_f = def_memo.v1;
        sd.v2_f = def_memo.v2;
        sd.v3_f = def_memo.v3;
        sd.b1_f = def_memo.b1;
        sd.b2_f = def_memo.b2;
        sd.b3_f = def_memo.b3;
      } else {
        int d_n = 0, ge_n = 0, v1_n = 0, v2_n = 0, v3_n = 0, te_n = 0, b1_n = 0, b2_n = 0, b3_n = 0;
        if (child->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n, b1_n, b2_n,
                                              b3_n) == FAIL) {
          plan.release_temp_recvs();
          ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.");
        }
        def_memo = {nbf, d_n, ge_n, v1_n, v2_n, v3_n, te_n, b1_n, b2_n, b3_n};
        sd.dens_f = d_n;
        sd.ge_f = ge_n;
        sd.te_f = te_n;
        sd.v1_f = v1_n;
        sd.v2_f = v2_n;
        sd.v3_f = v3_n;
        sd.b1_f = b1_n;
        sd.b2_f = b2_n;
        sd.b3_f = b3_n;
      }
    }

    // Classify per-field prolongation method and conservative weighting flags into `tmp_metas`.
    bool sub_has_soa = false;
    for (int f = 0; f < nbf; ++f) {
      const field_type ft = static_cast<field_type>(in.FieldTypes[f]);
      InterpFieldMeta fm{};
      fm.valid_ptr = (in.has_new[f] && in.has_old[f]) ? 1 : 0;
      fm.is_conservative = (sd.conservative_interp && MakeFieldConservative(ft)) ? 1 : 0;
      fm.posflag = static_cast<std::uint8_t>(in.SecondOrderBFlag[f]);
      fm.is_pos_field = enzo::prolong::is_positive_baryon_field_type(static_cast<int>(ft)) ? 1 : 0;
      fm.method = static_cast<std::uint8_t>(enzo::prolong::classify_prolong_method(
          ft == DebugField, FieldTypeNoInterpolate(ft) == TRUE, ft == RaySegments,
          HydroMethod == Zeus_Hydro, InterpolationMethod, in.SecondOrderBFlag[f]));
      if (fm.method == kMethodSecondOrderA) {
        sub_has_soa = true;
      }
      tmp_metas[f] = fm;
    }

    // Deduplicate identical per-grid InterpFieldMeta slices across uniform-field AMR levels.
    if (last_meta_off >= 0 && last_meta_nbf == nbf && last_meta_sub_soa == sub_has_soa &&
        std::memcmp(&plan.h_metas[static_cast<std::size_t>(last_meta_off)], tmp_metas,
                    static_cast<std::size_t>(nbf) * sizeof(InterpFieldMeta)) == 0) {
      sd.meta_off = last_meta_off;
    } else {
      sd.meta_off = static_cast<int>(plan.h_metas.size());
      plan.h_metas.insert(plan.h_metas.end(), tmp_metas, tmp_metas + nbf);
      last_meta_off = sd.meta_off;
      last_meta_nbf = nbf;
      last_meta_sub_soa = sub_has_soa;
    }

    if (sub_has_soa) {
      plan.any_second_order_a = true;
    }
    if (sd.conservative_interp) {
      plan.any_conservative = true;
    }
    if (sd.conservative_interp || sd.dual_energy) {
      plan.any_post_pass = true;
    }

    plan.ptemp_offs[static_cast<std::size_t>(s)] = plan.total_ptemp_elems;
    plan.total_ptemp_elems += enzo::target::align_up_elements(
        static_cast<std::size_t>(nbf) * static_cast<std::size_t>(sd.ptsz), sizeof(Real));

    plan.work_offs[static_cast<std::size_t>(s)] = plan.total_work_elems;
    if (sub_has_soa) {
      plan.total_work_elems += enzo::target::align_up_elements(
          static_cast<std::size_t>(nbf) * static_cast<std::size_t>(sd.ncorners), sizeof(Real));
    }

    if (sd.ptsz > plan.max_ptsz)
      plan.max_ptsz = sd.ptsz;
    if (sub_has_soa && nbf * sd.ncorners > plan.max_nbf_ncorners)
      plan.max_nbf_ncorners = nbf * sd.ncorners;
    if (nbf * sd.ncoarse > plan.max_nbf_ncoarse)
      plan.max_nbf_ncoarse = nbf * sd.ncoarse;
    if ((sd.conservative_interp || sd.dual_energy) && sd.n_shell > plan.max_n_shell)
      plan.max_n_shell = sd.n_shell;

    plan.h_subs.push_back(sd);
  }
}

// Shared GPU dispatcher for r=2 non-conservative SecondOrderA/NGP prolongation + DualEnergy
// restore (used by both uncached StagingPack and per-level persistent VRAM epoch cache).
void launch_gpu_interp_r2_fast_kernels(const InterpSubDesc *d_subs, const InterpFieldMeta *d_metas,
                                       const std::int32_t *d_toffs, const std::int32_t *d_toffs_f,
                                       std::int32_t *d_err, int nb, std::int32_t ntiles_f,
                                       std::int32_t ntiles_de, bool all_only_new, bool any_de,
                                       bool use_ov_coef, Real ov_c1, Real ov_c2) {
  const Real tiny_val = static_cast<Real>(tiny_number);
  const Real eps_denom = static_cast<Real>(1.0e-35);
#if defined(ENZO_GPU_GRAPHS)
  if ((all_only_new || HighOrderParams.amr_high_order_time_interp == 0) &&
      enzo::sbc::runtime::try_launch_sbc_prolong_r2_direct(
          d_subs, d_metas, d_toffs, d_toffs_f, d_err, static_cast<std::int32_t>(nb), ntiles_f,
          ntiles_de, all_only_new, any_de, use_ov_coef, ov_c1, ov_c2, tiny_val, eps_denom)) {
    return;
  }
#endif
  if (all_only_new) {
    enzo::batch::for_each_tile_offsets_batch<128, 128, 1024>(
        d_toffs_f, static_cast<std::size_t>(nb), ntiles_f,
        [=](std::int32_t sub_idx, std::int32_t lin) {
          prolong_r2_soa_field_shell_item<true>(d_subs, d_metas, d_err, tiny_val, eps_denom,
                                                sub_idx, lin);
        });
  } else {
    enzo::batch::for_each_tile_offsets_batch<128, 128, 1024>(
        d_toffs_f, static_cast<std::size_t>(nb), ntiles_f,
        [=](std::int32_t sub_idx, std::int32_t lin) {
          prolong_r2_soa_field_shell_item<false>(d_subs, d_metas, d_err, tiny_val, eps_denom,
                                                 sub_idx, lin, use_ov_coef, ov_c1, ov_c2);
        });
  }
  if (any_de && ntiles_de > 0) {
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_toffs, static_cast<std::size_t>(nb), ntiles_de,
        [=](std::int32_t sub_idx, std::int32_t sh_i32) {
          sbc_restore_de_shell_item(d_subs, sub_idx, sh_i32);
        });
  }
}

// Associative LRU persistent VRAM epoch cache for fast r=2 non-conservative parent prolongation
// (both baryon and acceleration targets). Keyed by `(dev, target, count, children[0])` so all AMR
// levels coexist without thrashing across RebuildHierarchyCycleSkip substeps with 0 H2D.
constexpr int kSbcParentCacheSlots = 64;

struct SbcParentLevelCache {
  bool valid = false;
  int dev = -1;
  int level = -1;
  int first_child_gid = -1;
  enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons;
  int count = 0;
  int nbf = 0;
  bool any_de = false;
  std::int32_t ntiles_f = 0;
  std::int32_t ntiles_de = 0;
  int calls_since_err_check = 0;
  std::uint64_t cache_gen = 0;
  std::uint64_t parent_cache_gen = 0;
  std::uint64_t lru_tick = 0;
  void *d_meta = nullptr;
  std::size_t meta_bytes = 0;
  std::int32_t *d_err = nullptr;
  const InterpSubDesc *d_subs = nullptr;
  const InterpFieldMeta *d_metas = nullptr;
  const std::int32_t *d_toffs = nullptr;
  const std::int32_t *d_toffs_f = nullptr;
  Real *d_ov_coefs = nullptr;
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GraphExecHandle exec_new{};
  std::int32_t *graph_d_err = nullptr;
  int new_hits = 0;
#endif
  std::vector<grid *> children;
  std::vector<grid *> parents;
  std::vector<std::uint64_t> child_ids;
  std::vector<std::uint64_t> parent_ids;
  std::vector<int> child_dims;
  std::vector<int> parent_dims;
  std::vector<FLOAT> child_le;
  std::vector<FLOAT> parent_le;
  std::vector<FLOAT> child_cw;
  std::vector<FLOAT> parent_cw;
  std::vector<const Real *> d_child;
  std::vector<const Real *> d_pnew;
  std::vector<const Real *> d_pold;
  int ref_field_types[MAX_NUMBER_OF_BARYON_FIELDS] = {};
};

static SbcParentLevelCache g_sbc_parent_cache[kSbcParentCacheSlots];
static std::uint64_t g_sbc_parent_lru_clock = 0;
static enzo::device_pool::MappedDeviceErrorFlag g_sbc_err_flag;
static bool g_sbc_cache_hooks_registered = false;

inline void destroy_sbc_slot_graphs(SbcParentLevelCache &c) noexcept {
#if defined(ENZO_GPU_GRAPHS)
  auto *gbe = enzo::sbc::runtime::backend_if_ready();
  if (gbe != nullptr && c.exec_new) {
    gbe->destroy_exec(c.exec_new);
  }
  c.exec_new = enzo::graph::GraphExecHandle{};
  c.graph_d_err = nullptr;
  c.new_hits = 0;
#else
  (void)c;
#endif
}

#if defined(ENZO_GPU_GRAPHS)
namespace sbc_graph_detail {

inline void invalidate_all_sbc_slot_graphs() noexcept {
  for (int k = 0; k < kSbcParentCacheSlots; ++k) {
    destroy_sbc_slot_graphs(g_sbc_parent_cache[k]);
  }
}

inline bool try_launch_sbc_cached_graph(SbcParentLevelCache &c, bool all_only_new, Real lvl_c1,
                                        Real lvl_c2) {
  if (!enzo::graph::graphs_enabled() || c.ntiles_f <= 0) {
    return false;
  }
  [[maybe_unused]] static const bool s_reg = []() {
    enzo::sbc::runtime::register_slot_graph_invalidator(&invalidate_all_sbc_slot_graphs);
    return true;
  }();
  if (c.graph_d_err != c.d_err) {
    destroy_sbc_slot_graphs(c);
    c.graph_d_err = c.d_err;
  }
  const Real tiny_val = static_cast<Real>(tiny_number);
  const Real eps_denom = static_cast<Real>(1.0e-35);
  // For multi-kernel all_only_new slots reused >= 2 times, replay a 2-node CUDA graph
  // (0 H2D, 1 driver call). For 1st-hit slots and temporal-interp calls (scalar ov_c1/ov_c2),
  // direct stream-ordered launch_kernel avoids both cuGraphInstantiate and H2D overhead.
  if (all_only_new && c.any_de && c.ntiles_de > 0) {
    ++c.new_hits;
    if (c.exec_new && enzo::sbc::runtime::try_launch_sbc_graph(c.exec_new)) {
      return true;
    }
    if (!c.exec_new && c.new_hits >= 4 &&
        enzo::sbc::runtime::try_build_sbc_new_graph(c.d_subs, c.d_metas, c.d_toffs, c.d_toffs_f,
                                                    c.d_err, c.count, c.ntiles_f, c.ntiles_de,
                                                    tiny_val, eps_denom, c.exec_new)) {
      return enzo::sbc::runtime::try_launch_sbc_graph(c.exec_new);
    }
  }
  return enzo::sbc::runtime::try_launch_sbc_prolong_r2_direct(
      c.d_subs, c.d_metas, c.d_toffs, c.d_toffs_f, c.d_err, c.count, c.ntiles_f, c.ntiles_de,
      all_only_new, c.any_de, !all_only_new, lvl_c1, lvl_c2, tiny_val, eps_denom);
}

}  // namespace sbc_graph_detail
#endif

void flush_sbc_parent_deferred_error_slot(SbcParentLevelCache &c) {
  if (!c.valid || c.calls_since_err_check <= 0 || c.d_err == nullptr) {
    c.calls_since_err_check = 0;
    return;
  }
  c.calls_since_err_check = 0;
  std::int32_t h_err = 0;
  if (g_sbc_err_flag.device_ptr() == c.d_err) {
    h_err = g_sbc_err_flag.read_and_clear();
  } else if (enzo::target::unified_memory_compiled()) {
    h_err = *c.d_err;
    if (h_err != 0) {
      *c.d_err = 0;
    }
  } else {
    enzo::device_pool::memcpy_d2h(&h_err, c.d_err, sizeof(std::int32_t), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    if (h_err != 0) {
      enzo::device_pool::zero_device_slab(c.d_err, sizeof(std::int32_t));
    }
  }
  if (h_err != 0) {
    ENZO_VFAIL("P{}: Device error ({}) interpolating boundary for Grid ID {}.\n", MyProcessorNumber,
               h_err, c.first_child_gid);
  }
}

void flush_all_sbc_parent_deferred_errors() {
  for (int k = 0; k < kSbcParentCacheSlots; ++k) {
    flush_sbc_parent_deferred_error_slot(g_sbc_parent_cache[k]);
  }
}

void evict_sbc_parent_vram_cache_from_level(int min_level) noexcept {
  for (int k = 0; k < kSbcParentCacheSlots; ++k) {
    SbcParentLevelCache &c = g_sbc_parent_cache[k];
    if (c.level >= min_level || c.level < 0) {
      destroy_sbc_slot_graphs(c);
      if (c.d_meta != nullptr) {
        enzo::device_pool::free_device_slab(c.d_meta, c.meta_bytes);
        c.d_meta = nullptr;
        c.meta_bytes = 0;
      }
      c.valid = false;
      c.calls_since_err_check = 0;
      c.d_err = nullptr;
      c.d_subs = nullptr;
      c.d_metas = nullptr;
      c.d_toffs = nullptr;
      c.d_toffs_f = nullptr;
      c.d_ov_coefs = nullptr;
    }
  }
}

void evict_sbc_parent_vram_cache() noexcept {
  evict_sbc_parent_vram_cache_from_level(0);
  g_sbc_err_flag.release();
}

void ensure_sbc_parent_cache_hooks_registered() {
  if (!g_sbc_cache_hooks_registered) {
    g_sbc_cache_hooks_registered = true;
    enzo::device_pool::register_vram_cache_evictor(&evict_sbc_parent_vram_cache);
    enzo::device_pool::register_vram_cache_level_evictor(&evict_sbc_parent_vram_cache_from_level);
    enzo::device_pool::register_deferred_gpu_error_flusher(&flush_all_sbc_parent_deferred_errors);
  }
}

// Fast zero-temp single-launch fused GPU path for non-conservative prolongation on the
// compacted hollow coarse ghost shell (inline temporal blend + prolongation + DualEnergy restore).
std::int32_t launch_gpu_interp_nonconservative_hollow_shell(const GpuInterpBatchPlan &plan,
                                                            const InterpPrepInput *inputs = nullptr,
                                                            bool enable_cache = false) {
  const auto &h_subs = plan.h_subs;
  const auto &h_metas = plan.h_metas;
  const int nb = static_cast<int>(h_subs.size());
  std::int32_t h_err = 0;

  bool all_fast_r2 = true;
  bool all_only_new = true;
  bool any_de = false;
  for (int s = 0; s < nb; ++s) {
    const InterpSubDesc &sd = h_subs[static_cast<std::size_t>(s)];
    if (sd.dual_energy) {
      any_de = true;
    }
    if (sd.coef1 != Real(0.0) || sd.coef2 != Real(1.0)) {
      all_only_new = false;
    }
    if (sd.r0 != 2 || sd.r1 != 2 || sd.r2 != 2 || sd.use_mhd_rk != 0) {
      all_fast_r2 = false;
      break;
    }
    for (int f = 0; f < sd.nbf; ++f) {
      const InterpFieldMeta &fm = h_metas[static_cast<std::size_t>(sd.meta_off + f)];
      if (fm.method == kMethodSkip) {
        continue;
      }
      if (fm.valid_ptr == 0 || (fm.method != kMethodSecondOrderA && fm.method != kMethodNGP)) {
        all_fast_r2 = false;
        break;
      }
    }
    if (!all_fast_r2) {
      break;
    }
  }

  const auto h_toffs = enzo::batch::build_tile_offsets(
      static_cast<std::size_t>(nb), [&](std::size_t s) { return h_subs[s].n_coarse_shell; }, 256);

  if (h_toffs.back() > 0) {
    // For r=2 SecondOrderA/NGP batches (including RT FieldTypeNoInterpolate fields),
    // parallelize across (f, sh) with ONE lean compute_second_order_a_slopes_3d
    // instantiation per kernel (~64 regs vs 254 regs) and a small DualEnergy pass.
    const auto h_toffs_f = all_fast_r2
                               ? enzo::batch::build_tile_offsets(
                                     static_cast<std::size_t>(nb),
                                     [&](std::size_t s) {
                                       return static_cast<std::int64_t>(h_subs[s].nbf) *
                                              static_cast<std::int64_t>(h_subs[s].n_coarse_shell);
                                     },
                                     128)
                               : std::vector<std::int32_t>{};

    // Pack descriptors, metadata, and tile offsets; reserve 1 dummy `s_toffs_f` slot if unused.
    enzo::staging::StagingPack pack;
    const auto s_err = pack.reserve<std::int32_t>(1);
    const auto s_ov_coefs = pack.reserve<Real>(2);
    const auto s_subs = pack.reserve<InterpSubDesc>(h_subs);
    const auto s_metas = pack.reserve<InterpFieldMeta>(h_metas);
    const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
    const auto s_toffs_f =
        pack.reserve<std::int32_t>(h_toffs_f.empty() ? std::size_t(1) : h_toffs_f.size());
    pack.allocate();
    pack.zero_in(s_err);
    pack.zero_in(s_ov_coefs);
    pack.copy_in(s_subs, h_subs);
    pack.copy_in(s_metas, h_metas);
    pack.copy_in(s_toffs, h_toffs);
    if (!h_toffs_f.empty()) {
      pack.copy_in(s_toffs_f, h_toffs_f);
    } else {
      pack.zero_in(s_toffs_f);
    }

    const std::size_t sbc_budget =
        enzo::device_pool::vram_cache_budget_bytes(0.03, std::size_t(128) * 1024u * 1024u);
    const int active_slots = enzo::device_pool::vram_cache_max_slots(kSbcParentCacheSlots);
    const bool store_cache =
        (all_fast_r2 && !h_toffs_f.empty() && h_toffs_f.back() > 0 && inputs != nullptr &&
         enable_cache && nb > 0 && sbc_budget > 0u && pack.total_bytes() <= sbc_budget);

    if (store_cache) {
      ensure_sbc_parent_cache_hooks_registered();
      const int dev = enzo::target::target_device();
      g_sbc_err_flag.ensure(dev);
      const auto tgt = inputs[0].target;
      grid *const first_ch = inputs[0].child;
      int slot = -1;
      for (int k = 0; k < active_slots; ++k) {
        const SbcParentLevelCache &cand = g_sbc_parent_cache[k];
        if (cand.valid && cand.dev == dev && cand.target == tgt && cand.count == nb &&
            !cand.children.empty() && cand.children[0] == first_ch) {
          slot = k;
          break;
        }
      }
      if (slot < 0) {
        for (int k = 0; k < active_slots; ++k) {
          if (!g_sbc_parent_cache[k].valid) {
            slot = k;
            break;
          }
        }
      }
      if (slot < 0) {
        slot = 0;
        for (int k = 1; k < active_slots; ++k) {
          if (g_sbc_parent_cache[k].lru_tick < g_sbc_parent_cache[slot].lru_tick) {
            slot = k;
          }
        }
      }
      SbcParentLevelCache &c = g_sbc_parent_cache[slot];
      flush_sbc_parent_deferred_error_slot(c);
      destroy_sbc_slot_graphs(c);
      if (c.d_meta != nullptr) {
        enzo::device_pool::free_device_slab(c.d_meta, c.meta_bytes);
        c.d_meta = nullptr;
        c.meta_bytes = 0;
        c.valid = false;
      }
      // When populating the cache on a same-time (all_only_new) step, patch each staged
      // descriptor's d_pold in place to the parent's already-allocated Old slab (if resident)
      // with zero extra host vector copies so subsequent intermediate-time substeps hit.
      auto *staged_subs = pack.host_ptr(s_subs);
      if (all_only_new) {
        const bool is_acc = enzo::amr::is_accel_target(tgt);
        for (int s = 0; s < nb; ++s) {
          grid *pa = inputs[s].parent;
          const Real *real_pold = nullptr;
          int real_pold_stride = 0;
          if (is_acc) {
            if (pa->GetOldAccelerationFieldHost(0) != NULL) {
              real_pold = pa->GetDeviceOldAccelSlab();
              real_pold_stride = pa->GetOldAccelFieldStride();
            }
          } else {
            real_pold = pa->GetDeviceOldBaryonSlab();
            real_pold_stride = pa->GetOldBaryonFieldStride();
          }
          if (real_pold != nullptr && real_pold != staged_subs[s].d_pold) {
            staged_subs[s].d_pold = real_pold;
            staged_subs[s].pold_stride = real_pold_stride;
          }
        }
      }
      const InterpSubDesc *cached_subs_ptr = staged_subs;
      const std::size_t total_b = pack.total_bytes();
      void *d_meta = enzo::device_pool::alloc_device_slab(total_b);
      pack.upload_to(d_meta, 0, enzo::target::FieldGroupIndex::kCount);
      auto *base = static_cast<char *>(d_meta);
      flush_all_sbc_parent_deferred_errors();
      std::int32_t *d_err = g_sbc_err_flag.device_ptr();
      g_sbc_err_flag.clear();
      const auto *d_subs = reinterpret_cast<const InterpSubDesc *>(base + s_subs.offset);
      const auto *d_metas = reinterpret_cast<const InterpFieldMeta *>(base + s_metas.offset);
      const auto *d_toffs = reinterpret_cast<const std::int32_t *>(base + s_toffs.offset);
      const auto *d_toffs_f = reinterpret_cast<const std::int32_t *>(base + s_toffs_f.offset);
      auto *d_ov_coefs = reinterpret_cast<Real *>(base + s_ov_coefs.offset);

      launch_gpu_interp_r2_fast_kernels(d_subs, d_metas, d_toffs, d_toffs_f, d_err, nb,
                                        h_toffs_f.back(), h_toffs.back(), all_only_new, any_de,
                                        false, Real(0.0), Real(1.0));
      h_err = g_sbc_err_flag.read_and_clear();
      if (h_err == 0) {
        const int child_lvl = inputs[0].child->GetLevel();
        const int parent_lvl = std::max(0, child_lvl - 1);
        c.valid = true;
        c.dev = dev;
        c.level = child_lvl;
        c.first_child_gid = inputs[0].child->GetGridID();
        c.target = tgt;
        c.count = nb;
        c.nbf = inputs[0].nbf;
        c.any_de = any_de;
        c.ntiles_f = h_toffs_f.back();
        c.ntiles_de = h_toffs.back();
        c.calls_since_err_check = 0;
        c.cache_gen = enzo::device_pool::level_epoch_cache_generation(child_lvl);
        c.parent_cache_gen = enzo::device_pool::level_epoch_cache_generation(parent_lvl);
        c.lru_tick = ++g_sbc_parent_lru_clock;
        c.d_meta = d_meta;
        c.meta_bytes = total_b;
        c.d_err = d_err;
        c.d_subs = d_subs;
        c.d_metas = d_metas;
        c.d_toffs = d_toffs;
        c.d_toffs_f = d_toffs_f;
        c.d_ov_coefs = d_ov_coefs;
        c.children.resize(static_cast<std::size_t>(nb));
        c.parents.resize(static_cast<std::size_t>(nb));
        c.child_ids.resize(static_cast<std::size_t>(nb));
        c.parent_ids.resize(static_cast<std::size_t>(nb));
        c.child_dims.resize(static_cast<std::size_t>(nb) * 3u);
        c.parent_dims.resize(static_cast<std::size_t>(nb) * 3u);
        c.child_le.resize(static_cast<std::size_t>(nb) * 3u);
        c.parent_le.resize(static_cast<std::size_t>(nb) * 3u);
        c.child_cw.resize(static_cast<std::size_t>(nb) * 3u);
        c.parent_cw.resize(static_cast<std::size_t>(nb) * 3u);
        c.d_child.resize(static_cast<std::size_t>(nb));
        c.d_pnew.resize(static_cast<std::size_t>(nb));
        c.d_pold.resize(static_cast<std::size_t>(nb));
        bool uniform_nbf = (c.nbf > 0 && c.nbf <= MAX_NUMBER_OF_BARYON_FIELDS);
        if (uniform_nbf) {
          std::memcpy(c.ref_field_types, inputs[0].FieldTypes,
                      static_cast<std::size_t>(c.nbf) * sizeof(int));
        }
        for (int s = 0; s < nb; ++s) {
          const std::size_t su = static_cast<std::size_t>(s);
          grid *ch = inputs[s].child;
          grid *pa = inputs[s].parent;
          c.children[su] = ch;
          c.parents[su] = pa;
          c.child_ids[su] = ch->GetGridInstanceID();
          c.parent_ids[su] = pa->GetGridInstanceID();
          c.d_child[su] = cached_subs_ptr[su].d_child;
          c.d_pnew[su] = cached_subs_ptr[su].d_pnew;
          c.d_pold[su] = cached_subs_ptr[su].d_pold;
          if (inputs[s].nbf != c.nbf ||
              (uniform_nbf && std::memcmp(inputs[s].FieldTypes, c.ref_field_types,
                                          static_cast<std::size_t>(c.nbf) * sizeof(int)) != 0)) {
            uniform_nbf = false;
          }
          for (int d = 0; d < 3; ++d) {
            const std::size_t idx3 = su * 3u + static_cast<std::size_t>(d);
            c.child_dims[idx3] = ch->GetGridDimension(d);
            c.parent_dims[idx3] = pa->GetGridDimension(d);
            c.child_le[idx3] = ch->GetGridLeftEdge(d);
            c.parent_le[idx3] = pa->GetGridLeftEdge(d);
            c.child_cw[idx3] = ch->GetCellWidthSafe(d);
            c.parent_cw[idx3] = pa->GetCellWidthSafe(d);
          }
        }
        if (!uniform_nbf) {
          c.valid = false;
        }
      } else {
        enzo::device_pool::free_device_slab(d_meta, total_b);
      }
      return h_err;
    }

    pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    auto *d_err = pack.device_ptr(s_err);
    const auto *d_subs = pack.device_ptr(s_subs);
    const auto *d_metas = pack.device_ptr(s_metas);
    const auto *d_toffs = pack.device_ptr(s_toffs);
    const auto *d_toffs_f = pack.device_ptr(s_toffs_f);
    const Real tiny_val = static_cast<Real>(tiny_number);
    const Real eps_denom = static_cast<Real>(1.0e-35);

    // Dispatch `OnlyNew` vs temporal-blend r=2 SecondOrderA/NGP across flattened `(f, sh)` tiles.
    if (all_fast_r2 && h_toffs_f.back() > 0) {
      launch_gpu_interp_r2_fast_kernels(d_subs, d_metas, d_toffs, d_toffs_f, d_err, nb,
                                        h_toffs_f.back(), h_toffs.back(), all_only_new, any_de,
                                        false, Real(0.0), Real(1.0));
    } else if (all_fast_r2) {
      // Fallback r=2 kernel when per-field tile offsets are empty: one coarse cell per thread.
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, static_cast<std::size_t>(nb), h_toffs.back(),
          [=](std::int32_t sub_idx, std::int32_t sh_i32) {
            const InterpSubDesc sd = d_subs[sub_idx];
            const int sh = static_cast<int>(sh_i32);
            if (sh >= sd.n_coarse_shell) {
              return;
            }
            int i = 0, j = 0, k = 0;
            decode_coarse_shell_3d(sd, sh, i, j, k);

            const int ci_lo = (i << 1) - sd.off0;
            const int cj_lo = (j << 1) - sd.off1;
            const int ck_lo = (k << 1) - sd.off2;
            if (ci_lo + 1 < 0 || ci_lo >= sd.gd0 || cj_lo + 1 < 0 || cj_lo >= sd.gd1 ||
                ck_lo + 1 < 0 || ck_lo >= sd.gd2) {
              return;
            }

            const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
            const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
            const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);
            const std::size_t pold_s = static_cast<std::size_t>(sd.pold_stride);
            const std::size_t pnew_s = static_cast<std::size_t>(sd.pnew_stride);
            const std::size_t pd0_s = static_cast<std::size_t>(sd.pd0);
            const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(sd.pd1);
            const int pi_c = sd.ps0 + sd.psc0 + i;
            const int pj_c = sd.ps1 + sd.psc1 + j;
            const int pk_c = sd.ps2 + sd.psc2 + k;

            /* Precompute valid ghost-cell mask for the 2x2x2 fine block (8 bits). */
            unsigned int valid_mask = 0u;
            for (int k1 = 0; k1 < 2; ++k1) {
              const int ck = ck_lo + k1;
              if (ck < 0 || ck >= sd.gd2)
                continue;
              const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
              for (int j1 = 0; j1 < 2; ++j1) {
                const int cj = cj_lo + j1;
                if (cj < 0 || cj >= sd.gd1)
                  continue;
                const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                for (int i1 = 0; i1 < 2; ++i1) {
                  const int ci = ci_lo + i1;
                  if (ci < 0 || ci >= sd.gd0)
                    continue;
                  if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                    continue;
                  valid_mask |= (1u << ((k1 << 2) | (j1 << 1) | i1));
                }
              }
            }
            if (valid_mask == 0u) {
              return;
            }

            // Hoist pure-new / pure-old flags outside the field loop to skip unused slab reads.
            const bool only_new = (sd.coef1 == Real(0.0) && sd.coef2 == Real(1.0));
            const bool only_old = (sd.coef2 == Real(0.0) && sd.coef1 == Real(1.0));

            for (int f = 0; f < sd.nbf; ++f) {
              const InterpFieldMeta fm = d_metas[sd.meta_off + f];
              if (fm.method == kMethodSkip) {
                continue;
              }
              Real *dst_f = sd.d_child + static_cast<std::size_t>(f) * cstr;
              const Real *pold_f = sd.d_pold + static_cast<std::size_t>(f) * pold_s;
              const Real *pnew_f = sd.d_pnew + static_cast<std::size_t>(f) * pnew_s;
              const bool has_sl = (sd.d_ps0 != nullptr && sd.d_ps1 != nullptr && sd.ps_stride > 0);
              const Real *ps0_f = has_sl ? (sd.d_ps0 + static_cast<std::size_t>(f) *
                                                           static_cast<std::size_t>(sd.ps_stride))
                                         : nullptr;
              const Real *ps1_f = has_sl ? (sd.d_ps1 + static_cast<std::size_t>(f) *
                                                           static_cast<std::size_t>(sd.ps_stride))
                                         : nullptr;
              const bool is_pos = (d_metas[sd.meta_off + f].is_pos_field != 0);

              if (fm.method == kMethodSecondOrderA) {
                Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
                if (only_new || only_old) {
                  const InterpField3DLoader single_p{only_new ? pnew_f : pold_f, pd0_s, pplane_s};
                  enzo::prolong::compute_second_order_a_slopes_3d(
                      single_p, pi_c, pj_c, pk_c, tiny_val, eps_denom, d_err, fbar, fx, fy, fz);
                } else {
                  const InterpTemporalParentLoader load_p{
                      pold_f, pnew_f, ps0_f, ps1_f, sd.coef1, sd.coef2, is_pos, pd0_s, pplane_s};
                  enzo::prolong::compute_second_order_a_slopes_3d(
                      load_p, pi_c, pj_c, pk_c, tiny_val, eps_denom, d_err, fbar, fx, fy, fz);
                }
                // Symmetric 2x2x2 linear offsets: `+/- 0.25 * slope`; mask gates ghost writes.
                const Real qx = Real(0.25) * fx;
                const Real qy = Real(0.25) * fy;
                const Real qz = Real(0.25) * fz;
                for (int k1 = 0; k1 < 2; ++k1) {
                  const Real wz = (k1 == 0) ? -qz : qz;
                  const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
                  for (int j1 = 0; j1 < 2; ++j1) {
                    const Real wy = (j1 == 0) ? -qy : qy;
                    const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                    for (int i1 = 0; i1 < 2; ++i1) {
                      if ((valid_mask & (1u << ((k1 << 2) | (j1 << 1) | i1))) == 0u) {
                        continue;
                      }
                      const Real wx = (i1 == 0) ? -qx : qx;
                      dst_f[row + static_cast<std::size_t>(ci_lo + i1)] = fbar + wx + wy + wz;
                    }
                  }
                }
              } else {
                /* kMethodNGP (FirstOrderA) with r=2 */
                const InterpTemporalParentLoader load_p{pold_f,   pnew_f, ps0_f, ps1_f,   sd.coef1,
                                                        sd.coef2, is_pos, pd0_s, pplane_s};
                for (int k1 = 0; k1 < 2; ++k1) {
                  const int kp = sd.ps2 + (sd.pts_i2 + (k << 1) + k1) / 2;
                  const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
                  for (int j1 = 0; j1 < 2; ++j1) {
                    const int jp = sd.ps1 + (sd.pts_i1 + (j << 1) + j1) / 2;
                    const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                    for (int i1 = 0; i1 < 2; ++i1) {
                      if ((valid_mask & (1u << ((k1 << 2) | (j1 << 1) | i1))) == 0u) {
                        continue;
                      }
                      const int ip = sd.ps0 + (sd.pts_i0 + (i << 1) + i1) / 2;
                      const Real val =
                          only_new ? pnew_f[static_cast<std::size_t>(kp) * pplane_s +
                                            static_cast<std::size_t>(jp) * pd0_s +
                                            static_cast<std::size_t>(ip)]
                                   : (only_old ? pold_f[static_cast<std::size_t>(kp) * pplane_s +
                                                        static_cast<std::size_t>(jp) * pd0_s +
                                                        static_cast<std::size_t>(ip)]
                                               : load_p(ip, jp, kp));
                      dst_f[row + static_cast<std::size_t>(ci_lo + i1)] = val;
                    }
                  }
                }
              }
            }

            // Restore `DualEnergyFormalism` total energy on masked ghosts after all fields.
            if (sd.dual_energy) {
              for (int k1 = 0; k1 < 2; ++k1) {
                const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
                for (int j1 = 0; j1 < 2; ++j1) {
                  const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                  for (int i1 = 0; i1 < 2; ++i1) {
                    if ((valid_mask & (1u << ((k1 << 2) | (j1 << 1) | i1))) == 0u) {
                      continue;
                    }
                    const std::size_t cidx = row + static_cast<std::size_t>(ci_lo + i1);
                    enzo::prolong::restore_def_total_energy_cell(sd.d_child, cstr, cidx, sd.dens_f,
                                                                 sd.ge_f, sd.te_f, sd.v1_f, sd.v2_f,
                                                                 sd.v3_f, -1, -1, -1, false);
                  }
                }
              }
            }
          });
    } else {
      // General hollow-shell path: arbitrary refinement, `CIC`, `DebugField`, and `MHD_RK`.
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, static_cast<std::size_t>(nb), h_toffs.back(),
          [=](std::int32_t sub_idx, std::int32_t sh_i32) {
            const InterpSubDesc sd = d_subs[sub_idx];
            const int sh = static_cast<int>(sh_i32);
            if (sh >= sd.n_coarse_shell) {
              return;
            }

            int i = 0, j = 0, k = 0;
            decode_coarse_shell_3d(sd, sh, i, j, k);

            const int ci_lo = i * sd.r0 - sd.off0;
            const int ci_hi = ci_lo + sd.r0 - 1;
            const int cj_lo = j * sd.r1 - sd.off1;
            const int cj_hi = cj_lo + sd.r1 - 1;
            const int ck_lo = k * sd.r2 - sd.off2;
            const int ck_hi = ck_lo + sd.r2 - 1;

            if (ci_hi < 0 || ci_lo >= sd.gd0 || cj_hi < 0 || cj_lo >= sd.gd1 || ck_hi < 0 ||
                ck_lo >= sd.gd2) {
              return;
            }

            const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
            const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
            const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);
            const std::size_t pold_s = static_cast<std::size_t>(sd.pold_stride);
            const std::size_t pnew_s = static_cast<std::size_t>(sd.pnew_stride);
            const std::size_t pd0_s = static_cast<std::size_t>(sd.pd0);
            const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(sd.pd1);
            const ProlongCoarseShellGeom geom = make_prolong_coarse_shell_geom_from_sub(sd);

            // Prolong each active field via shared shell kernel with inline temporal blending.
            for (int f = 0; f < sd.nbf; ++f) {
              const InterpFieldMeta fm = d_metas[sd.meta_off + f];
              if (fm.method == kMethodSkip) {
                continue;
              }
              Real *dst_f = sd.d_child + static_cast<std::size_t>(f) * cstr;
              const bool has_sl = (sd.d_ps0 != nullptr && sd.d_ps1 != nullptr && sd.ps_stride > 0);
              const InterpTemporalParentLoader load_p{
                  sd.d_pold + static_cast<std::size_t>(f) * pold_s,
                  sd.d_pnew + static_cast<std::size_t>(f) * pnew_s,
                  has_sl ? (sd.d_ps0 +
                            static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ps_stride))
                         : nullptr,
                  has_sl ? (sd.d_ps1 +
                            static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ps_stride))
                         : nullptr,
                  sd.coef1,
                  sd.coef2,
                  fm.is_pos_field != 0,
                  pd0_s,
                  pplane_s};
              prolong_coarse_cell_to_ghost_shell_3d(load_p, dst_f, fm.method, fm.posflag,
                                                    fm.valid_ptr != 0, geom, i, j, k, ci_lo, cj_lo,
                                                    ck_lo, tiny_val, eps_denom, d_err);
            }

            // Restore `DualEnergyFormalism` total energy (including B^2 when `use_mhd_rk`).
            if (sd.dual_energy) {
              const bool use_mhd_rk = (sd.use_mhd_rk != 0);
              for (int k1 = 0; k1 < sd.r2; ++k1) {
                const int ck = ck_lo + k1;
                if (ck < 0 || ck >= sd.gd2)
                  continue;
                const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                for (int j1 = 0; j1 < sd.r1; ++j1) {
                  const int cj = cj_lo + j1;
                  if (cj < 0 || cj >= sd.gd1)
                    continue;
                  const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                  const std::size_t row =
                      static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
                  for (int i1 = 0; i1 < sd.r0; ++i1) {
                    const int ci = ci_lo + i1;
                    if (ci < 0 || ci >= sd.gd0)
                      continue;
                    if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                      continue;
                    const std::size_t cidx = row + static_cast<std::size_t>(ci);
                    enzo::prolong::restore_def_total_energy_cell(
                        sd.d_child, cstr, cidx, sd.dens_f, sd.ge_f, sd.te_f, sd.v1_f, sd.v2_f,
                        sd.v3_f, sd.b1_f, sd.b2_f, sd.b3_f, use_mhd_rk);
                  }
                }
              }
            }
          });
    }

    h_err = pack.download_scalar(s_err, 0, enzo::target::FieldGroupIndex::kCount);
  }
  return h_err;
}

// Conservative GPU Stage 1: temporal blend (`combine3d`) and density multiplication into `d_ptemp`.
void launch_gpu_conservative_blend_and_mult(const InterpSubDesc *d_subs,
                                            const InterpFieldMeta *d_metas, int nb, int max_ptsz,
                                            [[maybe_unused]] int dev) {
  if (max_ptsz <= 0) {
    return;
  }
  const std::int64_t stride = static_cast<std::int64_t>(max_ptsz);
  const std::int64_t n_work = static_cast<std::int64_t>(nb) * stride;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_subs, d_metas)
#endif
  for (std::int64_t w = 0; w < n_work; ++w) {
    const int s = static_cast<int>(w / stride);
    const InterpSubDesc &sd = d_subs[s];
    const int rem = static_cast<int>(w - static_cast<std::int64_t>(s) * stride);
    if (rem >= sd.ptsz) {
      continue;
    }
    int i = 0, j = 0, k = 0;
    enzo::geo::unflatten_3d_plane(rem, sd.ptd0, sd.ptplane, i, j, k);
    const std::size_t pidx =
        enzo::geo::grid_offset_3d(i + sd.ps0, j + sd.ps1, k + sd.ps2, sd.pd0, sd.pd1);
    const std::size_t pold_s = static_cast<std::size_t>(sd.pold_stride);
    const std::size_t pnew_s = static_cast<std::size_t>(sd.pnew_stride);
    const std::size_t ps_s = static_cast<std::size_t>(sd.ps_stride);
    const bool has_sl = (sd.d_ps0 != nullptr && sd.d_ps1 != nullptr && sd.ps_stride > 0);
    const std::size_t ptsz_s = static_cast<std::size_t>(sd.ptsz);
    // Blend parent density first so conservative fields multiply by time-interpolated `rho_p`.
    Real rho_p = Real(1.0);
    if (sd.conservative_interp && sd.dens_f >= 0) {
      const InterpFieldMeta dfm = d_metas[sd.meta_off + sd.dens_f];
      if (dfm.valid_ptr) {
        const std::size_t df = static_cast<std::size_t>(sd.dens_f);
        rho_p = enzo::prolong::eval_temporal_parent_cell(
            sd.d_pold[df * pold_s + pidx], sd.d_pnew[df * pnew_s + pidx],
            has_sl ? sd.d_ps0[df * ps_s + pidx] : Real(0.0),
            has_sl ? sd.d_ps1[df * ps_s + pidx] : Real(0.0), has_sl, sd.coef1, sd.coef2,
            dfm.is_pos_field != 0);
      } else {
        rho_p = Real(0.0);
      }
    }
    for (int f = 0; f < sd.nbf; ++f) {
      const InterpFieldMeta fm = d_metas[sd.meta_off + f];
      if (fm.method == kMethodSkip || fm.method == kMethodDebugZero) {
        continue;
      }
      Real val = Real(0.0);
      if (fm.valid_ptr) {
        const std::size_t ff = static_cast<std::size_t>(f);
        val = enzo::prolong::eval_temporal_parent_cell(
            sd.d_pold[ff * pold_s + pidx], sd.d_pnew[ff * pnew_s + pidx],
            has_sl ? sd.d_ps0[ff * ps_s + pidx] : Real(0.0),
            has_sl ? sd.d_ps1[ff * ps_s + pidx] : Real(0.0), has_sl, sd.coef1, sd.coef2,
            fm.is_pos_field != 0);
        if (fm.is_conservative) {
          val *= rho_p;
        }
      }
      sd.d_ptemp[static_cast<std::size_t>(f) * ptsz_s + static_cast<std::size_t>(rem)] = val;
    }
  }
}

// Conservative GPU Stage 2: SecondOrderA boundary-corner averages into `d_work`.
void launch_gpu_conservative_soa_corners(const InterpSubDesc *d_subs,
                                         const InterpFieldMeta *d_metas, std::int32_t *d_err,
                                         int nb, bool any_second_order_a, int max_nbf_ncorners,
                                         [[maybe_unused]] int dev) {
  if (!any_second_order_a || max_nbf_ncorners <= 0) {
    return;
  }
  const std::int64_t stride = static_cast<std::int64_t>(max_nbf_ncorners);
  const std::int64_t n_work = static_cast<std::int64_t>(nb) * stride;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_subs, d_metas, d_err)
#endif
  for (std::int64_t w = 0; w < n_work; ++w) {
    const int s = static_cast<int>(w / stride);
    const InterpSubDesc &sd = d_subs[s];
    const int local = static_cast<int>(w - static_cast<std::int64_t>(s) * stride);
    if (local >= sd.nbf * sd.ncorners) {
      continue;
    }
    const int f = local / sd.ncorners;
    const InterpFieldMeta fm = d_metas[sd.meta_off + f];
    if (fm.method != kMethodSecondOrderA) {
      continue;
    }
    const int idx = local - f * sd.ncorners;
    int i = 0, j = 0, k = 0;
    enzo::geo::unflatten_3d_plane(idx, sd.w0, sd.wplane, i, j, k);

    /* Skip deep-interior corners whose 8 adjacent coarse cells all lie strictly in interior. */
    if ((i - 1) * sd.r0 - sd.off0 >= sd.gs0 && i * sd.r0 + sd.r0 - 1 - sd.off0 <= sd.ge0 &&
        (j - 1) * sd.r1 - sd.off1 >= sd.gs1 && j * sd.r1 + sd.r1 - 1 - sd.off1 <= sd.ge1 &&
        (k - 1) * sd.r2 - sd.off2 >= sd.gs2 && k * sd.r2 + sd.r2 - 1 - sd.off2 <= sd.ge2) {
      continue;
    }

    const int pi = sd.psc0 + i;
    const int pj = sd.psc1 + j;
    const int pk = sd.psc2 + k;
    const InterpField3DLoader at_p{
        sd.d_ptemp + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ptsz),
        static_cast<std::size_t>(sd.ptd0), static_cast<std::size_t>(sd.ptplane)};
    const Real p_ijk = at_p(pi, pj, pk);
    if (p_ijk != p_ijk) {
      enzo::exec::latch_device_error(d_err, 1);
    }
    sd.d_work[static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ncorners) +
              static_cast<std::size_t>(idx)] =
        Real(0.125) * (at_p(pi - 1, pj - 1, pk - 1) + at_p(pi - 1, pj - 1, pk) +
                       at_p(pi - 1, pj, pk - 1) + at_p(pi - 1, pj, pk) + at_p(pi, pj - 1, pk - 1) +
                       at_p(pi, pj - 1, pk) + at_p(pi, pj, pk - 1) + p_ijk);
  }
}

// Conservative GPU Stage 3: coarse-to-ghost-shell prolongation from `d_ptemp` / `d_work`.
void launch_gpu_conservative_prolong_shell(const InterpSubDesc *d_subs,
                                           const InterpFieldMeta *d_metas, std::int32_t *d_err,
                                           int nb, int max_nbf_ncoarse, [[maybe_unused]] int dev) {
  if (max_nbf_ncoarse <= 0) {
    return;
  }
  const Real tiny_val = static_cast<Real>(tiny_number);
  const Real eps_denom = static_cast<Real>(1.0e-35);
  const std::int64_t stride = static_cast<std::int64_t>(max_nbf_ncoarse);
  const std::int64_t n_work = static_cast<std::int64_t>(nb) * stride;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_subs, d_metas, d_err)
#endif
  for (std::int64_t w = 0; w < n_work; ++w) {
    const int s = static_cast<int>(w / stride);
    const InterpSubDesc &sd = d_subs[s];
    const int local = static_cast<int>(w - static_cast<std::int64_t>(s) * stride);
    if (local >= sd.nbf * sd.ncoarse) {
      continue;
    }
    const int f = local / sd.ncoarse;
    const InterpFieldMeta fm = d_metas[sd.meta_off + f];
    if (fm.method == kMethodSkip) {
      continue;
    }
    const int idx = local - f * sd.ncoarse;
    int i = 0, j = 0, k = 0;
    enzo::geo::unflatten_3d_plane(idx, sd.cdim0, sd.cplane, i, j, k);

    const int ci_lo = i * sd.r0 - sd.off0;
    const int ci_hi = ci_lo + sd.r0 - 1;
    const int cj_lo = j * sd.r1 - sd.off1;
    const int cj_hi = cj_lo + sd.r1 - 1;
    const int ck_lo = k * sd.r2 - sd.off2;
    const int ck_hi = ck_lo + sd.r2 - 1;

    /* Skip coarse cells completely inside the active interior or outside the child grid. */
    if (ci_lo >= sd.gs0 && ci_hi <= sd.ge0 && cj_lo >= sd.gs1 && cj_hi <= sd.ge1 &&
        ck_lo >= sd.gs2 && ck_hi <= sd.ge2) {
      continue;
    }
    if (ci_hi < 0 || ci_lo >= sd.gd0 || cj_hi < 0 || cj_lo >= sd.gd1 || ck_hi < 0 ||
        ck_lo >= sd.gd2) {
      continue;
    }

    Real *dst_f =
        sd.d_child + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.child_stride);
    const ProlongCoarseShellGeom geom =
        make_prolong_coarse_shell_geom_from_sub(sd, /*zero_parent_start=*/true);
    const Real *parent =
        sd.d_ptemp + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ptsz);
    const InterpField3DLoader at_p{parent, static_cast<std::size_t>(sd.ptd0),
                                   static_cast<std::size_t>(sd.ptplane)};

    if (fm.method == kMethodSecondOrderA) {
      const Real fbar = parent[enzo::geo::grid_offset_3d(sd.psc0 + i, sd.psc1 + j, sd.psc2 + k,
                                                         sd.ptd0, sd.ptd1)];
      const InterpField3DLoader at_w{
          sd.d_work + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ncorners),
          static_cast<std::size_t>(sd.w0), static_cast<std::size_t>(sd.wplane)};
      Real fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
      enzo::prolong::compute_second_order_a_slopes_from_corners(
          fbar, at_w(i, j, k), at_w(i + 1, j, k), at_w(i, j + 1, k), at_w(i + 1, j + 1, k),
          at_w(i, j, k + 1), at_w(i + 1, j, k + 1), at_w(i, j + 1, k + 1),
          at_w(i + 1, j + 1, k + 1), tiny_val, eps_denom, d_err, fx, fy, fz);
      if (fm.is_conservative && sd.dens_f >= 0 &&
          d_metas[sd.meta_off + sd.dens_f].method == kMethodSecondOrderA) {
        // Limit conservative slopes via density corners and 3-cell `U/rho` stencil bounds.
        const Real *prho =
            sd.d_ptemp + static_cast<std::size_t>(sd.dens_f) * static_cast<std::size_t>(sd.ptsz);
        const int pi_c = sd.psc0 + i;
        const int pj_c = sd.psc1 + j;
        const int pk_c = sd.psc2 + k;
        const Real rho_bar = prho[enzo::geo::grid_offset_3d(pi_c, pj_c, pk_c, sd.ptd0, sd.ptd1)];
        const InterpField3DLoader at_w_rho{
            sd.d_work + static_cast<std::size_t>(sd.dens_f) * static_cast<std::size_t>(sd.ncorners),
            static_cast<std::size_t>(sd.w0), static_cast<std::size_t>(sd.wplane)};
        Real rhox = Real(0.0), rhoy = Real(0.0), rhoz = Real(0.0);
        enzo::prolong::compute_second_order_a_slopes_from_corners(
            rho_bar, at_w_rho(i, j, k), at_w_rho(i + 1, j, k), at_w_rho(i, j + 1, k),
            at_w_rho(i + 1, j + 1, k), at_w_rho(i, j, k + 1), at_w_rho(i + 1, j, k + 1),
            at_w_rho(i, j + 1, k + 1), at_w_rho(i + 1, j + 1, k + 1), tiny_val, eps_denom, d_err,
            rhox, rhoy, rhoz);
        const std::size_t p0 = static_cast<std::size_t>(sd.ptd0);
        const std::size_t pplane = static_cast<std::size_t>(sd.ptplane);
        auto load_q = [=](int px, int py, int pz) -> Real {
          const std::size_t pidx = static_cast<std::size_t>(pz) * pplane +
                                   static_cast<std::size_t>(py) * p0 + static_cast<std::size_t>(px);
          const Real r = prho[pidx];
          return (r > Real(0.0)) ? (parent[pidx] / r) : Real(0.0);
        };
        Real q_bar = Real(0.0), q_min = Real(0.0), q_max = Real(0.0);
        enzo::prolong::compute_specific_stencil_bounds_3d(load_q, pi_c, pj_c, pk_c, 3, q_bar, q_min,
                                                          q_max);
        enzo::prolong::limit_conservative_second_order_a_slopes_3d(
            rho_bar, rhox, rhoy, rhoz, q_bar, q_min, q_max, sd.r0, sd.r1, sd.r2, fx, fy, fz);
      }
      write_soa_fine_ghost_block_3d(dst_f, geom, ci_lo, cj_lo, ck_lo, fbar, fx, fy, fz);
    } else {
      prolong_coarse_cell_to_ghost_shell_3d(at_p, dst_f, fm.method, fm.posflag,
                                            /*valid_ptr=*/true, geom, i, j, k, ci_lo, cj_lo, ck_lo,
                                            tiny_val, eps_denom, d_err);
    }
  }
}

// Conservative GPU Stage 4: divide conservative fields by prolonged density and restore
// `DualEnergyFormalism` total energy on the child ghost shell.
void launch_gpu_conservative_div_and_def_restore(const InterpSubDesc *d_subs,
                                                 const InterpFieldMeta *d_metas, int nb,
                                                 bool any_post_pass, int max_n_shell,
                                                 [[maybe_unused]] int dev) {
  if (!any_post_pass || max_n_shell <= 0) {
    return;
  }
  const std::int64_t stride = static_cast<std::int64_t>(max_n_shell);
  const std::int64_t n_work = static_cast<std::int64_t>(nb) * stride;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_subs, d_metas)
#endif
  for (std::int64_t w = 0; w < n_work; ++w) {
    const int s = static_cast<int>(w / stride);
    const InterpSubDesc &sd = d_subs[s];
    if (!sd.conservative_interp && !sd.dual_energy) {
      continue;
    }
    const int sh = static_cast<int>(w - static_cast<std::int64_t>(s) * stride);
    if (sh >= sd.n_shell) {
      continue;
    }
    const int nz_lo = sd.gs2;
    const int nz_hi = sd.gd2 - 1 - sd.ge2;
    const int nz_mid = sd.ge2 - sd.gs2 + 1;
    const int ny_lo = sd.gs1;
    const int ny_hi = sd.gd1 - 1 - sd.ge1;
    const int ny_mid = sd.ge1 - sd.gs1 + 1;
    const int nx_lo = sd.gs0;
    const int n_z = (nz_lo + nz_hi) * sd.gplane;
    const int n_y = (ny_lo + ny_hi) * sd.gd0 * nz_mid;

    // Map linear shell index `sh` across disjoint z-, interior-z y-, and interior-yz x-slabs.
    int ci = 0;
    int cj = 0;
    int ck = 0;
    if (sh < n_z) {
      int kz = 0;
      enzo::geo::unflatten_3d_plane(sh, sd.gd0, sd.gplane, ci, cj, kz);
      ck = (kz < nz_lo) ? kz : (sd.ge2 + 1 + (kz - nz_lo));
    } else if (sh < n_z + n_y) {
      const int r = sh - n_z;
      const int slab_y = sd.gd0 * nz_mid;
      int jy = 0, kk = 0;
      enzo::geo::unflatten_3d_plane(r, sd.gd0, slab_y, ci, kk, jy);
      ck = sd.gs2 + kk;
      cj = (jy < ny_lo) ? jy : (sd.ge1 + 1 + (jy - ny_lo));
    } else {
      const int r = sh - n_z - n_y;
      const int slab_x = ny_mid * nz_mid;
      int ix = 0, jj = 0, kk = 0;
      enzo::geo::unflatten_3d_plane(r, ny_mid, slab_x, jj, kk, ix);
      ck = sd.gs2 + kk;
      cj = sd.gs1 + jj;
      ci = (ix < nx_lo) ? ix : (sd.ge0 + 1 + (ix - nx_lo));
    }

    // Divide conservative ghosts by prolonged `rho_g`, then restore `DualEnergyFormalism`.
    const std::size_t cidx = enzo::geo::grid_offset_3d(ci, cj, ck, sd.gd0, sd.gd1);
    const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);

    if (sd.conservative_interp && sd.dens_f >= 0) {
      const Real rho_g = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cstr + cidx];
      for (int f = 0; f < sd.nbf; ++f) {
        if (d_metas[sd.meta_off + f].is_conservative) {
          sd.d_child[static_cast<std::size_t>(f) * cstr + cidx] /= rho_g;
        }
      }
    }
    if (sd.dual_energy) {
      enzo::prolong::restore_def_total_energy_cell(sd.d_child, cstr, cidx, sd.dens_f, sd.ge_f,
                                                   sd.te_f, sd.v1_f, sd.v2_f, sd.v3_f, sd.b1_f,
                                                   sd.b2_f, sd.b3_f, sd.use_mhd_rk != 0);
    }
  }
}

// Runs the 4-stage conservative GPU parent-boundary prolongation pipeline using pooled scratch.
std::int32_t launch_gpu_interp_conservative_4stage(GpuInterpBatchPlan &plan) {
  const int nb = static_cast<int>(plan.h_subs.size());
  const std::size_t ptemp_bytes = enzo::staging::align128(plan.total_ptemp_elems * sizeof(Real));
  const std::size_t work_bytes = enzo::staging::align128(plan.total_work_elems * sizeof(Real));
  const std::size_t scratch_bytes = ptemp_bytes + work_bytes;

  std::uint8_t *d_scratch =
      (scratch_bytes > 0)
          ? static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(scratch_bytes))
          : nullptr;
  Real *d_ptemp_base = (ptemp_bytes > 0) ? reinterpret_cast<Real *>(d_scratch) : nullptr;
  Real *d_work_base =
      (work_bytes > 0) ? reinterpret_cast<Real *>(d_scratch + ptemp_bytes) : nullptr;

  for (int s = 0; s < nb; ++s) {
    plan.h_subs[static_cast<std::size_t>(s)].d_ptemp =
        d_ptemp_base + plan.ptemp_offs[static_cast<std::size_t>(s)];
    plan.h_subs[static_cast<std::size_t>(s)].d_work =
        d_work_base + plan.work_offs[static_cast<std::size_t>(s)];
  }

  enzo::staging::StagingPack pack;
  const auto s_err = pack.reserve<std::int32_t>(1);
  const auto s_subs = pack.reserve<InterpSubDesc>(plan.h_subs);
  const auto s_metas = pack.reserve<InterpFieldMeta>(plan.h_metas);
  pack.allocate();
  pack.zero_in(s_err);
  pack.copy_in(s_subs, plan.h_subs);
  pack.copy_in(s_metas, plan.h_metas);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);
  enzo::exec::detail::invoke_pre_omp_offload_hook();

  std::int32_t *d_err = pack.device_ptr(s_err);
  const InterpSubDesc *d_subs = pack.device_ptr(s_subs);
  const InterpFieldMeta *d_metas = pack.device_ptr(s_metas);
  const int dev = enzo::target::target_device();

  launch_gpu_conservative_blend_and_mult(d_subs, d_metas, nb, plan.max_ptsz, dev);
  launch_gpu_conservative_soa_corners(d_subs, d_metas, d_err, nb, plan.any_second_order_a,
                                      plan.max_nbf_ncorners, dev);
  launch_gpu_conservative_prolong_shell(d_subs, d_metas, d_err, nb, plan.max_nbf_ncoarse, dev);
  launch_gpu_conservative_div_and_def_restore(d_subs, d_metas, nb, plan.any_post_pass,
                                              plan.max_n_shell, dev);

  const std::int32_t h_err = pack.download_scalar(s_err, 0, enzo::target::FieldGroupIndex::kCount);
  if (d_scratch != nullptr) {
    enzo::device_pool::free_device_slab(d_scratch, scratch_bytes);
  }
  return h_err;
}

// Top-level GPU parent-boundary prolongation batch driver.
int run_interp_boundary_batch_gpu(const InterpPrepInput *inputs, int nsub,
                                  bool enable_cache = false) {
  if (nsub <= 0) {
    return SUCCESS;
  }

  static thread_local GpuInterpBatchPlan plan;
  build_gpu_interp_batch_plan(inputs, nsub, plan);

  const std::int32_t h_err = plan.any_conservative ? launch_gpu_interp_conservative_4stage(plan)
                                                   : launch_gpu_interp_nonconservative_hollow_shell(
                                                         plan, inputs, enable_cache);
  plan.release_temp_recvs();

  if (h_err != 0) {
    ENZO_VFAIL("P{}: Device error ({}) interpolating boundary for Grid ID {}.\n", MyProcessorNumber,
               h_err, inputs[0].child->GetGridID())
  }

  for (int s = 0; s < nsub; ++s) {
    grid *child = inputs[s].child;
    propagate_parent_rt_dirty_flags(child, inputs[s].parent, inputs[s].target);
    child->DebugCheck("InterpolateBoundaryFromParent (after)");
  }
  return SUCCESS;
}

enum class LocalBatchPrepStatus : std::uint8_t {
  kSkipExit = 0,
  kReadyGpu = 1,
  kFallbackHost = 2,
  kErrNoDensity = 3,
  kErrBadTime = 4,
  kErrParentTooSmall = 5,
};

// Shared rank-local GPU batch item preparation (used by both OpenMP-parallel and serial paths in
// `grid::InterpolateBoundaryFromParentBatch`).
LocalBatchPrepStatus prepare_local_batch_interp_item(grid *child, grid *parent,
                                                     enzo::amr::BoundaryFieldTarget target,
                                                     int *cached_dens_f, InterpPrepInput &prep,
                                                     int *bad_dim_out = nullptr) {
  prep = InterpPrepInput{};
  if (child->CommunicationMethodShouldExit(parent)) {
    return LocalBatchPrepStatus::kSkipExit;
  }
  const int nbf = child->GetBoundaryTargetNumFields(target);
  const int child_nbf = child->ReturnNumberOfBaryonFields();
  if (child_nbf <= 0 || nbf <= 0 || child->ReturnProcessorNumber() != MyProcessorNumber ||
      parent->ReturnProcessorNumber() != MyProcessorNumber) {
    return LocalBatchPrepStatus::kFallbackHost;
  }

  parent->ComputeRefinementFactors(child, prep.Refinement);

  int densfield = -1;
  if (!enzo::amr::is_accel_target(target)) {
    if (cached_dens_f != nullptr && *cached_dens_f >= 0 && *cached_dens_f < child_nbf &&
        child->getField(*cached_dens_f) == Density) {
      densfield = *cached_dens_f;
    } else {
      densfield = child->FindBaryonFieldIndex(Density);
      if (densfield < 0) {
        return LocalBatchPrepStatus::kErrNoDensity;
      }
      if (cached_dens_f != nullptr) {
        *cached_dens_f = densfield;
      }
    }
  }

  populate_target_fields_and_s2b_flags(child, target, 0, nbf, prep.FieldTypes,
                                       prep.SecondOrderBFlag);

  if (!check_subgrid_gpu_eligible(child->GetGridRank(), nbf, target, prep.FieldTypes,
                                  prep.SecondOrderBFlag)) {
    return LocalBatchPrepStatus::kFallbackHost;
  }

  if (!compute_temporal_interp_coefs(child->ReturnTime(), parent->ReturnTime(),
                                     parent->ReturnOldTime(), prep.coef1, prep.coef2)) {
    return LocalBatchPrepStatus::kErrBadTime;
  }

  int TempDim[MAX_DIMENSION] = {1, 1, 1};
  int dummy_tsz = 1;
  if (!compute_parent_temp_geometry(child, parent, prep.Refinement, /*allow_hp_pad2=*/false,
                                    prep.Offset, prep.ParentStartIndex, prep.ParentTempDim,
                                    prep.ParentDim, prep.ParentTempStartIndex,
                                    prep.ParentTempEndIndex, TempDim, prep.ParentTempSize,
                                    dummy_tsz, prep.WorkSize, bad_dim_out)) {
    return LocalBatchPrepStatus::kErrParentTooSmall;
  }

  prep.child = child;
  prep.parent = parent;
  prep.direct_recv_buf = nullptr;
  prep.target = target;
  prep.densfield = densfield;
  prep.nbf = nbf;
  populate_interp_prep_field_presence(parent, /*direct_recv_buf=*/nullptr, target, nbf,
                                      child->ReturnTime() == parent->ReturnTime(), prep.has_new,
                                      prep.has_old);
  return LocalBatchPrepStatus::kReadyGpu;
}

// Copies the 6 ghost-boundary slabs (`j/k`, `k/i`, `i/j`) from a prolonged temporary sub-box
// `src` (`src_dim`, `Offset`) into `dst` (`dst_dim`, active `[active_start..active_end]`).
void copy_temp_subbox_to_ghost_shell_3d(const Real *src, const int src_dim[3],
                                        const int Offset[MAX_DIMENSION], Real *dst,
                                        const int dst_dim[3], const int active_start[3],
                                        const int active_end[3], int src_size_bound = -1,
                                        int dst_size_bound = -1) {
  auto check_bounds = [&](int fidx, int tidx) {
    if (dst_size_bound > 0 && (fidx >= dst_size_bound || tidx >= src_size_bound)) {
      ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
    }
  };

  /* a) Left/right i ghost slabs */
  for (int kk = 0; kk < dst_dim[2]; ++kk) {
    for (int jj = 0; jj < dst_dim[1]; ++jj) {
      const int tidx = ((kk + Offset[2]) * src_dim[1] + (jj + Offset[1])) * src_dim[0] + Offset[0];
      const int fidx = (kk * dst_dim[1] + jj) * dst_dim[0];
      for (int ii = 0; ii < active_start[0]; ++ii) {
        check_bounds(fidx + ii, tidx + ii);
        dst[fidx + ii] = src[tidx + ii];
      }
      for (int ii = active_end[0] + 1; ii < dst_dim[0]; ++ii) {
        check_bounds(fidx + ii, tidx + ii);
        dst[fidx + ii] = src[tidx + ii];
      }
    }
  }

  /* b) Left/right j ghost slabs */
  auto copy_j_slab = [&](int j_lo, int j_hi) {
    for (int jj = j_lo; jj < j_hi; ++jj) {
      for (int kk = 0; kk < dst_dim[2]; ++kk) {
        int tidx = ((kk + Offset[2]) * src_dim[1] + (jj + Offset[1])) * src_dim[0] + Offset[0];
        int fidx = (kk * dst_dim[1] + jj) * dst_dim[0];
        for (int ii = 0; ii < dst_dim[0]; ++ii, ++fidx, ++tidx) {
          check_bounds(fidx, tidx);
          dst[fidx] = src[tidx];
        }
      }
    }
  };
  copy_j_slab(0, active_start[1]);
  copy_j_slab(active_end[1] + 1, dst_dim[1]);

  /* c) Left/right k ghost slabs */
  auto copy_k_slab = [&](int k_lo, int k_hi) {
    for (int kk = k_lo; kk < k_hi; ++kk) {
      for (int jj = 0; jj < dst_dim[1]; ++jj) {
        int tidx = ((kk + Offset[2]) * src_dim[1] + (jj + Offset[1])) * src_dim[0] + Offset[0];
        int fidx = (kk * dst_dim[1] + jj) * dst_dim[0];
        for (int ii = 0; ii < dst_dim[0]; ++ii, ++fidx, ++tidx) {
          check_bounds(fidx, tidx);
          dst[fidx] = src[tidx];
        }
      }
    }
  };
  copy_k_slab(0, active_start[2]);
  copy_k_slab(active_end[2] + 1, dst_dim[2]);
}

// Transitions parent and child slabs to host residency when falling back to host prolongation.
void require_host_residency_for_parent_interp(grid *child, grid *parent,
                                              const Real *direct_recv_buf, bool accel_mode) {
  if (!enzo::target::gpu_active()) {
    return;
  }
  const bool same_time = (child->ReturnTime() == parent->ReturnTime());
  const bool local_parent =
      (direct_recv_buf == nullptr && parent->ReturnProcessorNumber() == MyProcessorNumber);
  if (!accel_mode) {
    if (local_parent) {
      const std::uint32_t pmask =
          same_time ? enzo::target::kBaryons : (enzo::target::kBaryons | enzo::target::kOldBaryons);
      parent->RequireOnHost(pmask, enzo::target::AccessMode::kReadOnly);
    }
    child->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  } else {
    if (local_parent) {
      const bool has_old_acc = (parent->GetOldAccelerationFieldHost(0) != NULL);
      const std::uint32_t pmask = (same_time || !has_old_acc)
                                      ? enzo::target::kAccel
                                      : (enzo::target::kAccel | enzo::target::kOldAccel);
      parent->RequireOnHost(pmask, enzo::target::AccessMode::kReadOnly);
    }
    child->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
  }
}

// Prints diagnostic processor ID, parent/child grid IDs, and bounding edges before aborting via
// `ENZO_FAIL`. Labels `failed_field` from `DataLabel` or `"Acceleration"` in accel mode.
void report_parent_interp_grid_error(grid *child, grid *parent, bool is_density_err,
                                     bool accel_mode, int failed_field) {
  if (is_density_err) {
    enzo::print(
        "P{}: Error interpolating density.\nParentGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
        "{:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
        "{:f}\n\t RightEdge = {:f} {:f} {:f}\n",
        MyProcessorNumber, parent->GetGridID(), parent->GetGridLeftEdge(0),
        parent->GetGridLeftEdge(1), parent->GetGridLeftEdge(2), parent->GetGridRightEdge(0),
        parent->GetGridRightEdge(1), parent->GetGridRightEdge(2), child->GetGridID(),
        child->GetGridLeftEdge(0), child->GetGridLeftEdge(1), child->GetGridLeftEdge(2),
        child->GetGridRightEdge(0), child->GetGridRightEdge(1), child->GetGridRightEdge(2));
    ENZO_FAIL("");
  }
  const char *flabel =
      (!accel_mode && DataLabel[failed_field] != NULL) ? DataLabel[failed_field] : "Acceleration";
  enzo::print(
      "P{}: Error interpolating field {} ({}).\nParentGrid ID = {}\n\t LeftEdge  = {:f} "
      "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} "
      "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\n",
      MyProcessorNumber, failed_field, flabel, parent->GetGridID(), parent->GetGridLeftEdge(0),
      parent->GetGridLeftEdge(1), parent->GetGridLeftEdge(2), parent->GetGridRightEdge(0),
      parent->GetGridRightEdge(1), parent->GetGridRightEdge(2), child->GetGridID(),
      child->GetGridLeftEdge(0), child->GetGridLeftEdge(1), child->GetGridLeftEdge(2),
      child->GetGridRightEdge(0), child->GetGridRightEdge(1), child->GetGridRightEdge(2));
  ENZO_FAIL("");
}

// General host temporary-buffer prolongation pipeline (`combine3d` -> optional conservative
// `* rho` -> Fortran `interpolate` / high-order `prolong_field_hp` -> `/= rho` -> ghost copy ->
// `RestoreEnergyConsistency`).
void run_host_temp_prolongation_pipeline(
    grid *child, grid *parent, Real *direct_recv_buf, enzo::amr::BoundaryFieldTarget target,
    int ParentDim[MAX_DIMENSION], int ParentStartIndex[MAX_DIMENSION],
    int ParentTempDim[MAX_DIMENSION], int ParentTempStartIndex[MAX_DIMENSION],
    int ParentTempEndIndex[MAX_DIMENSION], int TempDim[MAX_DIMENSION],
    int Refinement[MAX_DIMENSION], const int Offset[MAX_DIMENSION], int ParentTempSize,
    int TempSize, int WorkSize, int densfield, int nbf, const int TargetFieldTypes[],
    int SecondOrderBFlag[], Real coef1, Real coef2, bool recv_is_preblended = false) {
  const bool accel_mode = enzo::amr::is_accel_target(target);
  const bool same_time = recv_is_preblended || (child->ReturnTime() == parent->ReturnTime());
  int GridRank = child->GetGridRank();
  const int child_dim[3] = {child->GetGridDimension(0), child->GetGridDimension(1),
                            child->GetGridDimension(2)};
  const int child_start[3] = {child->GetGridStartIndex(0), child->GetGridStartIndex(1),
                              child->GetGridStartIndex(2)};
  const int child_end[3] = {child->GetGridEndIndex(0), child->GetGridEndIndex(1),
                            child->GetGridEndIndex(2)};
  int ZeroVector[MAX_DIMENSION] = {0, 0, 0};
  int One = 1, Zero = 0;

  // Reuse `thread_local` scratch across calls; `ParentTemp[f]` slices `ibfp_parent_temp`.
  thread_local std::vector<Real> ibfp_temp_field;
  thread_local std::vector<Real> ibfp_temp_dens;
  thread_local std::vector<Real> ibfp_work;
  thread_local std::vector<Real> ibfp_parent_temp;
  const std::size_t u_temp = static_cast<std::size_t>(TempSize);
  const std::size_t u_work = static_cast<std::size_t>(WorkSize);
  const std::size_t u_ptemp = static_cast<std::size_t>(ParentTempSize);
  const std::size_t u_all_ptemp = u_ptemp * static_cast<std::size_t>(nbf);
  if (ibfp_temp_field.size() < u_temp)
    ibfp_temp_field.resize(u_temp);
  if (ibfp_temp_dens.size() < u_temp)
    ibfp_temp_dens.resize(u_temp);
  if (ibfp_work.size() < u_work)
    ibfp_work.resize(u_work);
  if (ibfp_parent_temp.size() < u_all_ptemp)
    ibfp_parent_temp.resize(u_all_ptemp);
  Real *TemporaryField = ibfp_temp_field.data();
  Real *TemporaryDensityField = ibfp_temp_dens.data();
  Real *Work = ibfp_work.data();
  Real *ParentTemp[MAX_NUMBER_OF_BARYON_FIELDS];
  for (int field = 0; field < nbf; ++field) {
    ParentTemp[field] = ibfp_parent_temp.data() + static_cast<std::size_t>(field) * u_ptemp;
  }

  // Allocate per-thread work slabs when nested field parallelism runs (`TempSize >= 32768`).
  const int inner_nt = enzo_omp::inner_threads();
  const bool parallel_fields = (inner_nt > 1 && nbf > 1 && TempSize >= 32768);
  thread_local std::vector<Real> ibfp_par_temp;
  thread_local std::vector<Real> ibfp_par_work;
  Real *ibfp_par_temp_ptr = nullptr;
  Real *ibfp_par_work_ptr = nullptr;
  if (parallel_fields) {
    const std::size_t u_all_temp = static_cast<std::size_t>(inner_nt) * u_temp;
    const std::size_t u_all_work = static_cast<std::size_t>(inner_nt) * u_work;
    if (ibfp_par_temp.size() < u_all_temp)
      ibfp_par_temp.resize(u_all_temp);
    if (ibfp_par_work.size() < u_all_work)
      ibfp_par_work.resize(u_all_work);
    ibfp_par_temp_ptr = ibfp_par_temp.data();
    ibfp_par_work_ptr = ibfp_par_work.data();
  }

  int interp_error = FALSE;
  int failed_field = -1;
  const bool use_conservative = (!accel_mode && ConservativeInterpolation != FALSE);
  interpolation_type DensInterpolationMethod = InterpolationMethod;
  if (HydroMethod == Zeus_Hydro && !accel_mode) {
    DensInterpolationMethod = (SecondOrderBFlag[densfield] == 0) ? SecondOrderA : SecondOrderC;
  }

  const bool use_host_dense_slopes = (!accel_mode && !same_time && direct_recv_buf == NULL &&
                                      HighOrderParams.amr_high_order_time_interp != 0 &&
                                      parent != NULL && parent->HasValidDenseOutputSlopes());
  const Real *host_s0_slab = nullptr;
  const Real *host_s1_slab = nullptr;
  std::size_t host_ds_stride = 0;
  if (use_host_dense_slopes) {
    parent->EnsureDenseOutputSlopesOnHost();
    host_s0_slab = parent->GetDenseOutputSlope0Host();
    host_s1_slab = parent->GetDenseOutputSlope1Host();
    host_ds_stride = static_cast<std::size_t>(parent->GetDenseOutputSlopeStride());
  }

#ifdef _OPENMP
#pragma omp parallel if (parallel_fields) num_threads(inner_nt)
#endif
  {
    /* Step 1: temporal blend for every field in parallel (cubic Hermite when slopes present). */
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int f = 0; f < nbf; ++f) {
      int VelocityShiftFlag = 0;
      Real *ParentNew = (direct_recv_buf != NULL) ? &direct_recv_buf[f * ParentTempSize]
                                                  : parent->GetBoundaryTargetFieldHost(target, f);
      Real *ParentOld =
          (direct_recv_buf != NULL)
              ? (same_time ? ParentNew : &direct_recv_buf[(nbf + f) * ParentTempSize])
              : (same_time ? ParentNew : parent->GetBoundaryTargetOldFieldHost(target, f));
      if (accel_mode && ParentOld == NULL) {
        ParentOld = ParentNew;
      }

      if (ParentOld != NULL && ParentNew != NULL) {
        if (use_host_dense_slopes && host_s0_slab != nullptr && host_s1_slab != nullptr &&
            host_ds_stride > 0 && coef1 > Real(0.0) && coef2 > Real(0.0)) {
          // Evaluate monotone cubic Hermite temporal blend from parent dense-output slopes.
          const Real *ps0_f = host_s0_slab + static_cast<std::size_t>(f) * host_ds_stride;
          const Real *ps1_f = host_s1_slab + static_cast<std::size_t>(f) * host_ds_stride;
          const bool is_pos = enzo::prolong::is_positive_baryon_field_type(TargetFieldTypes[f]);
          const std::size_t pd0_s = static_cast<std::size_t>(ParentDim[0]);
          const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(ParentDim[1]);
          std::size_t out_off = 0;
          for (int kk = 0; kk < ParentTempDim[2]; ++kk) {
            const std::size_t kbase = static_cast<std::size_t>(ParentStartIndex[2] + kk) * pplane_s;
            for (int jj = 0; jj < ParentTempDim[1]; ++jj) {
              const std::size_t row = kbase +
                                      static_cast<std::size_t>(ParentStartIndex[1] + jj) * pd0_s +
                                      static_cast<std::size_t>(ParentStartIndex[0]);
              for (int ii = 0; ii < ParentTempDim[0]; ++ii) {
                const std::size_t pidx = row + static_cast<std::size_t>(ii);
                ParentTemp[f][out_off++] = enzo::prolong::eval_temporal_parent_cell(
                    ParentOld[pidx], ParentNew[pidx], ps0_f[pidx], ps1_f[pidx], true, coef1, coef2,
                    is_pos);
              }
            }
          }
        } else {
          FORTRAN_NAME(combine3d)(ParentOld, &coef1, ParentNew, &coef2, ParentTemp[f], ParentDim,
                                  ParentDim + 1, ParentDim + 2, ParentTempDim, ParentTempDim + 1,
                                  ParentTempDim + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                                  ParentStartIndex + 1, ParentStartIndex + 2, &VelocityShiftFlag,
                                  Refinement);
        }
      } else {
        std::fill_n(ParentTemp[f], u_ptemp, Real(0));
      }
    }

    /* Step 2: multiply conservative ParentTemp fields by ParentTemp[densfield] in parallel. */
    if (use_conservative) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int f = 0; f < nbf; ++f) {
        if (MakeFieldConservative(static_cast<field_type>(TargetFieldTypes[f]))) {
          FORTRAN_NAME(mult3d)(ParentTemp[densfield], ParentTemp[f], &ParentTempSize, &One, &One,
                               &ParentTempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero,
                               &Zero);
        }
      }
    }

    /* Step 3: interpolate density field on one thread (must precede div3d on other fields). */
    if (!accel_mode) {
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
    }

    /* Step 4: interpolate remaining fields, divide by prolonged density, and scatter ghost
     * zones. */
    if (!interp_error) {
      Real *LocalTempField = TemporaryField;
      Real *LocalWork = Work;
      if (parallel_fields) {
#ifdef _OPENMP
        const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
        const std::size_t tid = 0;
#endif
        LocalTempField = ibfp_par_temp_ptr + tid * u_temp;
        LocalWork = ibfp_par_work_ptr + tid * u_work;
      }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
      for (int f = 0; f < nbf; ++f) {
        const field_type ft = static_cast<field_type>(TargetFieldTypes[f]);
        interpolation_type LocalInterpMethod = InterpolationMethod;
        if (HydroMethod == Zeus_Hydro) {
          LocalInterpMethod = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
        }
        if (FieldTypeNoInterpolate(ft) == TRUE) {
          LocalInterpMethod = FirstOrderA;
          if (ft == RaySegments) {
            continue;
          }
        }

        // Prolong `DebugField` (zero), floored PPM5/WENOZ, or Fortran `interpolate`.
        int local_err = FALSE;
        if (ft == DebugField) {
          std::fill_n(LocalTempField, u_temp, Real(0));
        } else if (accel_mode || ft != Density) {
          if (!enzo::hydro::is_mhd_ct(HydroMethod) &&
              (LocalInterpMethod == FourthOrderPPM5 || LocalInterpMethod == FifthOrderWENOZ)) {
            int p_sub[3] = {0, 0, 0};
            for (int d = 0; d < GridRank; ++d) {
              p_sub[d] = (ParentTempDim[d] - TempDim[d] / Refinement[d]) / 2;
            }
            const bool is_energy = !accel_mode && (ft == InternalEnergy || ft == TotalEnergy);
            const bool is_passive = !accel_mode && enzo::chem::is_passive_mass_scalar(ft);
            const bool pos_floor =
                !accel_mode && (is_energy || is_passive || FieldTypeIsDensity(ft));
            const Real floor_val = is_energy ? Real(tiny_number) : Real(0.0);
            enzo::rk::hp::prolong_field_hp(GridRank, ParentTemp[f], ParentTempDim, p_sub,
                                           Refinement, LocalTempField, TempDim, LocalInterpMethod,
                                           pos_floor, floor_val);
          } else {
            FORTRAN_NAME(interpolate)(&GridRank, ParentTemp[f], ParentTempDim, ParentTempStartIndex,
                                      ParentTempEndIndex, Refinement, LocalTempField, TempDim,
                                      ZeroVector, LocalWork, &LocalInterpMethod,
                                      &SecondOrderBFlag[f], &local_err);
          }
          if (local_err) {
#ifdef _OPENMP
#pragma omp critical(interp_boundary_err)
#endif
            {
              if (failed_field < 0 || f < failed_field) {
                failed_field = f;
              }
            }
            continue;
          }
        }

        // Divide conservative fields by prolonged density, limit specific bounds, and scatter.
        if (use_conservative && MakeFieldConservative(ft)) {
          FORTRAN_NAME(div3d)(TemporaryDensityField, LocalTempField, &TempSize, &One, &One,
                              &TempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                              &Zero, &Zero, &Zero, &TempSize, &Zero, &Zero);
          if (!accel_mode && densfield >= 0) {
            enzo::prolong::limit_conservative_prolonged_specific_grid(
                GridRank, ParentTemp[f], ParentTemp[densfield], ParentTempDim, ParentTempStartIndex,
                Refinement, LocalTempField, TempDim);
          }
        }

        const Real *LocalFieldPtr =
            (!accel_mode && ft == Density) ? TemporaryDensityField : LocalTempField;
        Real *DstField = child->GetBoundaryTargetFieldHost(target, f);
        if (DstField != NULL) {
          copy_temp_subbox_to_ghost_shell_3d(LocalFieldPtr, TempDim, Offset, DstField, child_dim,
                                             child_start, child_end);
        }
      }
    }
  }

  if (interp_error) {
    report_parent_interp_grid_error(child, parent, /*is_density_err=*/true, accel_mode, -1);
  }
  if (failed_field >= 0) {
    report_parent_interp_grid_error(child, parent, /*is_density_err=*/false, accel_mode,
                                    failed_field);
  }
  if (!accel_mode && DualEnergyFormalism) {
    if (child->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
      ENZO_FAIL("Error in grid->RestoreEnergyConsisitency.\n");
    }
  }
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
ENZO_BEGIN_DECLARE_TARGET
inline Real balsara_minmod(Real a, Real b) noexcept {
  if (a * b <= Real(0.0)) {
    return Real(0.0);
  }
  return (enzo::abs(a) < enzo::abs(b)) ? a : b;
}

inline Real load_parent_mhd_face(const Real *pold, const Real *pnew, const Real *ms0,
                                 const Real *ms1, int md0, int md1, int pi, int pj, int pk,
                                 int mode, Real c1, Real c2, Real h00, Real h01, Real h10,
                                 Real h11) noexcept {
  const std::size_t idx =
      static_cast<std::size_t>(pi) +
      static_cast<std::size_t>(md0) *
          (static_cast<std::size_t>(pj) + static_cast<std::size_t>(md1) * static_cast<std::size_t>(pk));
  if (mode == 0) {
    return pnew[idx];
  }
  if (mode == 2) {
    return h00 * pold[idx] + h01 * pnew[idx] + h10 * ms0[idx] + h11 * ms1[idx];
  }
  return c1 * pold[idx] + c2 * pnew[idx];
}
ENZO_END_DECLARE_TARGET

// GPU Balsara (2001) divergence-free face prolongation (`face == 0`) directly onto `child`'s
// staggered MagneticField[0..2] ghost shell without host staging or temporary buffers.
// Returns true if executed on GPU, false to fall back to `run_host_mhd_ct_boundary_prolongation`.
bool try_run_gpu_mhd_ct_boundary_prolongation(
    grid *child, grid *parent, const int ParentDim[MAX_DIMENSION],
    const int ParentStartIndex[MAX_DIMENSION], const int ParentTempDim[MAX_DIMENSION],
    const int TempDim[MAX_DIMENSION], const int Refinement[MAX_DIMENSION],
    const int Offset[MAX_DIMENSION], Real coef1, Real coef2, bool recv_is_preblended = false) {
  if (!enzo::target::gpu_active() || child->GetGridRank() != 3 ||
      parent->ReturnProcessorNumber() != MyProcessorNumber) {
    return false;
  }
  int offset2[3] = {}, pend0[3] = {};
  for (int d = 0; d < 3; ++d) {
    if (Refinement[d] <= 0) {
      return false;
    }
    offset2[d] = (Refinement[d] * ParentTempDim[d] - TempDim[d]) / 2 - Refinement[d];
    if (offset2[d] < 0) {
      return false;
    }
    const int pstart0 = offset2[d] / Refinement[d];
    const int prdim = std::max((TempDim[d] + 1) / Refinement[d], 1);
    pend0[d] = pstart0 + prdim - 1;
    // Ensure parent stencil [ParentStartIndex[d] + pstart0, ParentStartIndex[d] + pend0 + 2] fits.
    if (ParentStartIndex[d] + pstart0 < 0 || ParentStartIndex[d] + pend0[d] + 2 >= ParentDim[d]) {
      return false;
    }
  }

  auto resolve_parent_cw = [&](int d) -> FLOAT {
    const FLOAT pcw = parent->GetCellWidthSafe(d);
    if (pcw > FLOAT(0)) {
      return pcw;
    }
    const FLOAT ccw = child->GetCellWidthSafe(d);
    return (ccw > FLOAT(0)) ? (ccw * Refinement[d]) : FLOAT(1.0);
  };
  const Real dx = static_cast<Real>(resolve_parent_cw(0));
  const Real dy = static_cast<Real>(resolve_parent_cw(1));
  const Real dz = static_cast<Real>(resolve_parent_cw(2));
  const Real dxi = Real(1.0) / dx;
  const Real dyi = Real(1.0) / dy;
  const Real dzi = Real(1.0) / dz;

  const bool same_time = recv_is_preblended || (child->ReturnTime() == parent->ReturnTime());
  const bool use_mag_slopes =
      (!same_time && HighOrderParams.amr_high_order_time_interp != 0 &&
       parent->HasValidDenseMagSlopes() && coef1 > Real(0.0) && coef2 > Real(0.0));
  parent->EnsureMHDSlabAdopted();
  child->EnsureMHDSlabAdopted();
  if (!same_time) {
    parent->EnsureOldMHDSlab();
  }
  const std::uint32_t mhd_pmask =
      same_time ? enzo::target::kMhdCt : (enzo::target::kMhdCt | enzo::target::kOldMhdCt);
  parent->RequireOnDevice(mhd_pmask, enzo::target::AccessMode::kReadOnly);
  child->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
  if (use_mag_slopes) {
    parent->EnsureDenseOutputSlopesOnDevice();
  }

  const Real *d_pmhd = parent->GetDeviceMHDSlab();
  const Real *d_pold_mhd = same_time ? d_pmhd : parent->GetDeviceOldMHDSlab();
  Real *d_cmhd = child->GetDeviceMHDSlab();
  if (d_pmhd == nullptr || d_pold_mhd == nullptr || d_cmhd == nullptr) {
    return false;
  }

  const Real *d_pnew0 = d_pmhd + parent->GetMHDFieldOffset(0);
  const Real *d_pnew1 = d_pmhd + parent->GetMHDFieldOffset(1);
  const Real *d_pnew2 = d_pmhd + parent->GetMHDFieldOffset(2);
  const Real *d_pold0 = same_time ? d_pnew0 : (d_pold_mhd + parent->GetOldMHDFieldOffset(0));
  const Real *d_pold1 = same_time ? d_pnew1 : (d_pold_mhd + parent->GetOldMHDFieldOffset(1));
  const Real *d_pold2 = same_time ? d_pnew2 : (d_pold_mhd + parent->GetOldMHDFieldOffset(2));
  const Real *d_ms0_0 = use_mag_slopes ? parent->GetDeviceDenseMagSlope0(0) : d_pnew0;
  const Real *d_ms0_1 = use_mag_slopes ? parent->GetDeviceDenseMagSlope0(1) : d_pnew1;
  const Real *d_ms0_2 = use_mag_slopes ? parent->GetDeviceDenseMagSlope0(2) : d_pnew2;
  const Real *d_ms1_0 = use_mag_slopes ? parent->GetDeviceDenseMagSlope1(0) : d_pnew0;
  const Real *d_ms1_1 = use_mag_slopes ? parent->GetDeviceDenseMagSlope1(1) : d_pnew1;
  const Real *d_ms1_2 = use_mag_slopes ? parent->GetDeviceDenseMagSlope1(2) : d_pnew2;
  const int time_mode =
      same_time ? 0
                : ((use_mag_slopes && d_ms0_0 != nullptr && d_ms0_1 != nullptr &&
                    d_ms0_2 != nullptr && d_ms1_0 != nullptr && d_ms1_1 != nullptr &&
                    d_ms1_2 != nullptr)
                       ? 2
                       : 1);
  if (time_mode != 2) {
    d_ms0_0 = d_pnew0;
    d_ms0_1 = d_pnew1;
    d_ms0_2 = d_pnew2;
    d_ms1_0 = d_pnew0;
    d_ms1_1 = d_pnew1;
    d_ms1_2 = d_pnew2;
  }

  Real *d_c0 = d_cmhd + child->GetMHDFieldOffset(0);
  Real *d_c1 = d_cmhd + child->GetMHDFieldOffset(1);
  Real *d_c2 = d_cmhd + child->GetMHDFieldOffset(2);

  const Real th = coef2;
  const Real th2 = th * th;
  const Real th3 = th2 * th;
  const Real h00 = Real(1.0) - Real(3.0) * th2 + Real(2.0) * th3;
  const Real h01 = Real(3.0) * th2 - Real(2.0) * th3;
  const Real h10 = th - Real(2.0) * th2 + th3;
  const Real h11 = -th2 + th3;

  const int pd00 = ParentDim[0] + 1, pd01 = ParentDim[1];
  const int pd10 = ParentDim[0], pd11 = ParentDim[1] + 1;
  const int pd20 = ParentDim[0], pd21 = ParentDim[1];
  const int ps0 = ParentStartIndex[0], ps1 = ParentStartIndex[1], ps2 = ParentStartIndex[2];
  const int rf0 = Refinement[0], rf1 = Refinement[1], rf2 = Refinement[2];
  const int off0 = Offset[0], off1 = Offset[1], off2 = Offset[2];
  const int o2_0 = offset2[0], o2_1 = offset2[1], o2_2 = offset2[2];
  const int pe0 = pend0[0], pe1 = pend0[1], pe2 = pend0[2];

  const int cd00 = child->GetMagneticDim(0, 0), cd01 = child->GetMagneticDim(0, 1),
            cd02 = child->GetMagneticDim(0, 2);
  const int cd10 = child->GetMagneticDim(1, 0), cd11 = child->GetMagneticDim(1, 1),
            cd12 = child->GetMagneticDim(1, 2);
  const int cd20 = child->GetMagneticDim(2, 0), cd21 = child->GetMagneticDim(2, 1),
            cd22 = child->GetMagneticDim(2, 2);
  const int cs00 = child->MHDStartIndex[0][0], cs01 = child->MHDStartIndex[0][1],
            cs02 = child->MHDStartIndex[0][2];
  const int ce00 = child->MHDEndIndex[0][0], ce01 = child->MHDEndIndex[0][1],
            ce02 = child->MHDEndIndex[0][2];
  const int cs10 = child->MHDStartIndex[1][0], cs11 = child->MHDStartIndex[1][1],
            cs12 = child->MHDStartIndex[1][2];
  const int ce10 = child->MHDEndIndex[1][0], ce11 = child->MHDEndIndex[1][1],
            ce12 = child->MHDEndIndex[1][2];
  const int cs20 = child->MHDStartIndex[2][0], cs21 = child->MHDStartIndex[2][1],
            cs22 = child->MHDStartIndex[2][2];
  const int ce20 = child->MHDEndIndex[2][0], ce21 = child->MHDEndIndex[2][1],
            ce22 = child->MHDEndIndex[2][2];

  const std::size_t n0 = static_cast<std::size_t>(cd00) * static_cast<std::size_t>(cd01) *
                         static_cast<std::size_t>(cd02);
  const std::size_t n1 = static_cast<std::size_t>(cd10) * static_cast<std::size_t>(cd11) *
                         static_cast<std::size_t>(cd12);
  const std::size_t n2 = static_cast<std::size_t>(cd20) * static_cast<std::size_t>(cd21) *
                         static_cast<std::size_t>(cd22);
  const std::size_t ntot = n0 + n1 + n2;
  const int dev = enzo::target::target_device();
  enzo::exec::detail::invoke_pre_omp_offload_hook();

#pragma omp target teams distribute parallel for thread_limit(256) device(dev) is_device_ptr( \
        d_pold0, d_pold1, d_pold2, d_pnew0, d_pnew1, d_pnew2, d_ms0_0, d_ms0_1, d_ms0_2,       \
        d_ms1_0, d_ms1_1, d_ms1_2, d_c0, d_c1, d_c2)
  for (std::size_t idx = 0; idx < ntot; ++idx) {
    if (idx < n0) {
      const std::size_t pl = static_cast<std::size_t>(cd00) * static_cast<std::size_t>(cd01);
      const int ck = static_cast<int>(idx / pl);
      const std::size_t rem = idx - static_cast<std::size_t>(ck) * pl;
      const int cj = static_cast<int>(rem / static_cast<std::size_t>(cd00));
      const int ci = static_cast<int>(rem - static_cast<std::size_t>(cj) * static_cast<std::size_t>(cd00));
      if (ci >= cs00 && ci <= ce00 && cj >= cs01 && cj <= ce01 && ck >= cs02 && ck <= ce02) {
        continue;
      }
      const int ti = ci + off0, tj = cj + off1, tk = ck + off2;
      const int Pk0 = (tk + o2_2) / rf2;
      const int Lk = (tk + o2_2) - Pk0 * rf2;
      const Real Lz = dz * (Real(Lk) / Real(rf2) - Real(0.5) + Real(0.5) / Real(rf2));
      const int Pj0 = (tj + o2_1) / rf1;
      const int Lj = (tj + o2_1) - Pj0 * rf1;
      const Real Ly = dy * (Real(Lj) / Real(rf1) - Real(0.5) + Real(0.5) / Real(rf1));
      int Pi0 = (ti + o2_0) / rf0;
      Real Lx;
      if (Pi0 == pe0 + 1) {
        Pi0 = pe0;
        Lx = Real(0.5) * dx;
      } else {
        const int Li = (ti + o2_0) - Pi0 * rf0;
        Lx = dx * (Real(Li) / Real(rf0) - Real(0.5));
      }
      const int pi = ps0 + Pi0 + 1, pj = ps1 + Pj0 + 1, pk = ps2 + Pk0 + 1;
      const Real bx_l = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi, pj,
                                             pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                             pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_l_ym = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi,
                                                pj - 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_l_yp = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r_ym = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                                pj - 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r_yp = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_l_zm = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi,
                                                pj, pk - 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_l_zp = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r_zm = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                                pj, pk - 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r_zp = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real dybx_l = balsara_minmod(bx_l - bx_l_ym, bx_l_yp - bx_l) * dyi;
      const Real dybx_r = balsara_minmod(bx_r - bx_r_ym, bx_r_yp - bx_r) * dyi;
      const Real dzbx_l = balsara_minmod(bx_l - bx_l_zm, bx_l_zp - bx_l) * dzi;
      const Real dzbx_r = balsara_minmod(bx_r - bx_r_zm, bx_r_zp - bx_r) * dzi;

      const Real by_l = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi, pj,
                                             pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_l_xm = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi - 1,
                                                pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_l_xp = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi + 1,
                                                pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                             pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r_xm = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi - 1,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r_xp = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi + 1,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real dxby_l = balsara_minmod(by_l - by_l_xm, by_l_xp - by_l) * dxi;
      const Real dxby_r = balsara_minmod(by_r - by_r_xm, by_r_xp - by_r) * dxi;

      const Real bz_l = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi, pj,
                                             pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_l_xm = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi - 1,
                                                pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_l_xp = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi + 1,
                                                pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi, pj,
                                             pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r_xm = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi - 1,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r_xp = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi + 1,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real dxbz_l = balsara_minmod(bz_l - bz_l_xm, bz_l_xp - bz_l) * dxi;
      const Real dxbz_r = balsara_minmod(bz_r - bz_r_xm, bz_r_xp - bz_r) * dxi;

      const Real b6 = (dxby_r - dxby_l) * dyi;
      const Real c6 = (dxbz_r - dxbz_l) * dzi;
      const Real a2 = (bx_r - bx_l) * dxi;
      const Real a3 = Real(0.5) * (dybx_r + dybx_l);
      const Real a4 = Real(0.5) * (dzbx_r + dzbx_l);
      const Real a5 = Real(-0.5) * (b6 + c6);
      const Real a6 = (dybx_r - dybx_l) * dxi;
      const Real a7 = (dzbx_r - dzbx_l) * dxi;
      const Real a1 = Real(0.5) * (bx_r + bx_l) - a5 * dx * dx * Real(0.25);
      d_c0[idx] = a1 + a2 * Lx + a3 * Ly + a4 * Lz + a5 * Lx * Lx + a6 * Lx * Ly + a7 * Lx * Lz;
    } else if (idx < n0 + n1) {
      const std::size_t l = idx - n0;
      const std::size_t pl = static_cast<std::size_t>(cd10) * static_cast<std::size_t>(cd11);
      const int ck = static_cast<int>(l / pl);
      const std::size_t rem = l - static_cast<std::size_t>(ck) * pl;
      const int cj = static_cast<int>(rem / static_cast<std::size_t>(cd10));
      const int ci = static_cast<int>(rem - static_cast<std::size_t>(cj) * static_cast<std::size_t>(cd10));
      if (ci >= cs10 && ci <= ce10 && cj >= cs11 && cj <= ce11 && ck >= cs12 && ck <= ce12) {
        continue;
      }
      const int ti = ci + off0, tj = cj + off1, tk = ck + off2;
      const int Pk0 = (tk + o2_2) / rf2;
      const int Lk = (tk + o2_2) - Pk0 * rf2;
      const Real Lz = dz * (Real(Lk) / Real(rf2) - Real(0.5) + Real(0.5) / Real(rf2));
      int Pj0 = (tj + o2_1) / rf1;
      Real Ly;
      if (Pj0 == pe1 + 1) {
        Pj0 = pe1;
        Ly = Real(0.5) * dy;
      } else {
        const int Lj = (tj + o2_1) - Pj0 * rf1;
        Ly = dy * (Real(Lj) / Real(rf1) - Real(0.5));
      }
      const int Pi0 = (ti + o2_0) / rf0;
      const int Li = (ti + o2_0) - Pi0 * rf0;
      const Real Lx = dx * (Real(Li) / Real(rf0) - Real(0.5) + Real(0.5) / Real(rf0));
      const int pi = ps0 + Pi0 + 1, pj = ps1 + Pj0 + 1, pk = ps2 + Pk0 + 1;

      const Real by_l = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi, pj,
                                             pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                             pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_l_xm = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi - 1,
                                                pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_l_xp = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi + 1,
                                                pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r_xm = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi - 1,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r_xp = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi + 1,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_l_zm = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                                pj, pk - 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_l_zp = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r_zm = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                                pj + 1, pk - 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r_zp = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                                pj + 1, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real dxby_l = balsara_minmod(by_l - by_l_xm, by_l_xp - by_l) * dxi;
      const Real dxby_r = balsara_minmod(by_r - by_r_xm, by_r_xp - by_r) * dxi;
      const Real dzby_l = balsara_minmod(by_l - by_l_zm, by_l_zp - by_l) * dzi;
      const Real dzby_r = balsara_minmod(by_r - by_r_zm, by_r_zp - by_r) * dzi;

      const Real bx_l = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi, pj,
                                             pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_l_ym = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi,
                                                pj - 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_l_yp = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                             pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r_ym = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                                pj - 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r_yp = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real dybx_l = balsara_minmod(bx_l - bx_l_ym, bx_l_yp - bx_l) * dyi;
      const Real dybx_r = balsara_minmod(bx_r - bx_r_ym, bx_r_yp - bx_r) * dyi;

      const Real bz_l = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi, pj,
                                             pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_l_ym = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi,
                                                pj - 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_l_yp = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi, pj,
                                             pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r_ym = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi,
                                                pj - 1, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r_yp = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi,
                                                pj + 1, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real dybz_l = balsara_minmod(bz_l - bz_l_ym, bz_l_yp - bz_l) * dyi;
      const Real dybz_r = balsara_minmod(bz_r - bz_r_ym, bz_r_yp - bz_r) * dyi;

      const Real a6 = (dybx_r - dybx_l) * dxi;
      const Real c7 = (dybz_r - dybz_l) * dzi;
      const Real b2 = Real(0.5) * (dxby_r + dxby_l);
      const Real b3 = (by_r - by_l) * dyi;
      const Real b4 = Real(0.5) * (dzby_r + dzby_l);
      const Real b5 = Real(-0.5) * (a6 + c7);
      const Real b6 = (dxby_r - dxby_l) * dyi;
      const Real b7 = (dzby_r - dzby_l) * dyi;
      const Real b1 = Real(0.5) * (by_r + by_l) - b5 * dy * dy * Real(0.25);
      d_c1[l] = b1 + b2 * Lx + b3 * Ly + b4 * Lz + b5 * Ly * Ly + b6 * Lx * Ly + b7 * Lz * Ly;
    } else {
      const std::size_t l = idx - n0 - n1;
      const std::size_t pl = static_cast<std::size_t>(cd20) * static_cast<std::size_t>(cd21);
      const int ck = static_cast<int>(l / pl);
      const std::size_t rem = l - static_cast<std::size_t>(ck) * pl;
      const int cj = static_cast<int>(rem / static_cast<std::size_t>(cd20));
      const int ci = static_cast<int>(rem - static_cast<std::size_t>(cj) * static_cast<std::size_t>(cd20));
      if (ci >= cs20 && ci <= ce20 && cj >= cs21 && cj <= ce21 && ck >= cs22 && ck <= ce22) {
        continue;
      }
      const int ti = ci + off0, tj = cj + off1, tk = ck + off2;
      int Pk0 = (tk + o2_2) / rf2;
      Real Lz;
      if (Pk0 == pe2 + 1) {
        Pk0 = pe2;
        Lz = Real(0.5) * dz;
      } else {
        const int Lk = (tk + o2_2) - Pk0 * rf2;
        Lz = dz * (Real(Lk) / Real(rf2) - Real(0.5));
      }
      const int Pj0 = (tj + o2_1) / rf1;
      const int Lj = (tj + o2_1) - Pj0 * rf1;
      const Real Ly = dy * (Real(Lj) / Real(rf1) - Real(0.5) + Real(0.5) / Real(rf1));
      const int Pi0 = (ti + o2_0) / rf0;
      const int Li = (ti + o2_0) - Pi0 * rf0;
      const Real Lx = dx * (Real(Li) / Real(rf0) - Real(0.5) + Real(0.5) / Real(rf0));
      const int pi = ps0 + Pi0 + 1, pj = ps1 + Pj0 + 1, pk = ps2 + Pk0 + 1;

      const Real bz_l = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi, pj,
                                             pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi, pj,
                                             pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_l_xm = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi - 1,
                                                pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_l_xp = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi + 1,
                                                pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r_xm = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi - 1,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r_xp = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi + 1,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_l_ym = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi,
                                                pj - 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_l_yp = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi,
                                                pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r_ym = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi,
                                                pj - 1, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bz_r_yp = load_parent_mhd_face(d_pold2, d_pnew2, d_ms0_2, d_ms1_2, pd20, pd21, pi,
                                                pj + 1, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real dxbz_l = balsara_minmod(bz_l - bz_l_xm, bz_l_xp - bz_l) * dxi;
      const Real dxbz_r = balsara_minmod(bz_r - bz_r_xm, bz_r_xp - bz_r) * dxi;
      const Real dybz_l = balsara_minmod(bz_l - bz_l_ym, bz_l_yp - bz_l) * dyi;
      const Real dybz_r = balsara_minmod(bz_r - bz_r_ym, bz_r_yp - bz_r) * dyi;

      const Real bx_l = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi, pj,
                                             pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_l_zm = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi,
                                                pj, pk - 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_l_zp = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                             pj, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r_zm = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                                pj, pk - 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real bx_r_zp = load_parent_mhd_face(d_pold0, d_pnew0, d_ms0_0, d_ms1_0, pd00, pd01, pi + 1,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real dzbx_l = balsara_minmod(bx_l - bx_l_zm, bx_l_zp - bx_l) * dzi;
      const Real dzbx_r = balsara_minmod(bx_r - bx_r_zm, bx_r_zp - bx_r) * dzi;

      const Real by_l = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi, pj,
                                             pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_l_zm = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                                pj, pk - 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_l_zp = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                                pj, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                             pj + 1, pk, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r_zm = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                                pj + 1, pk - 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real by_r_zp = load_parent_mhd_face(d_pold1, d_pnew1, d_ms0_1, d_ms1_1, pd10, pd11, pi,
                                                pj + 1, pk + 1, time_mode, coef1, coef2, h00, h01, h10, h11);
      const Real dzby_l = balsara_minmod(by_l - by_l_zm, by_l_zp - by_l) * dzi;
      const Real dzby_r = balsara_minmod(by_r - by_r_zm, by_r_zp - by_r) * dzi;

      const Real a7 = (dzbx_r - dzbx_l) * dxi;
      const Real b7 = (dzby_r - dzby_l) * dyi;
      const Real c2 = Real(0.5) * (dxbz_r + dxbz_l);
      const Real c3 = Real(0.5) * (dybz_r + dybz_l);
      const Real c4 = (bz_r - bz_l) * dzi;
      const Real c5 = Real(-0.5) * (a7 + b7);
      const Real c6 = (dxbz_r - dxbz_l) * dzi;
      const Real c7 = (dybz_r - dybz_l) * dzi;
      const Real c1 = Real(0.5) * (bz_r + bz_l) - c5 * dz * dz * Real(0.25);
      d_c2[l] = c1 + c2 * Lx + c3 * Ly + c4 * Lz + c5 * Lz * Lz + c6 * Lz * Lx + c7 * Lz * Ly;
    }
  }
  return true;
}
#endif

// Prolongs face-centered `MHD_CT` magnetic fields from `parent` onto `child`'s magnetic ghost
// faces, using un-limited linear cubic Hermite in time when divergence-free staggered slopes
// `(S0_B, S1_B)` are present (preserving discrete div(B) = 0 to machine precision).
void run_host_mhd_ct_boundary_prolongation(
    grid *child, grid *parent, int ParentDim[MAX_DIMENSION], int ParentStartIndex[MAX_DIMENSION],
    int ParentTempDim[MAX_DIMENSION], int TempDim[MAX_DIMENSION], int Refinement[MAX_DIMENSION],
    const int Offset[MAX_DIMENSION], Real coef1, Real coef2, bool recv_is_preblended = false) {
  Real *MHDChildTemp[3] = {NULL, NULL, NULL};
  Real dummy_val = 1.0;
  int ZeroVector[MAX_DIMENSION] = {0, 0, 0};
  int Zero = 0;
  int MHDParentTempDims[3][3], MHDChildTempDims[3][3], MHDParentDims[3][3];
  int MHDParentTempSize[3] = {1, 1, 1}, MHDChildTempSize[3] = {1, 1, 1};

  const int rank = child->GetGridRank();
  auto resolve_parent_cw = [&](int d) -> FLOAT {
    const FLOAT pcw = parent->GetCellWidthSafe(d);
    if (pcw > FLOAT(0)) {
      return pcw;
    }
    const FLOAT ccw = child->GetCellWidthSafe(d);
    return (rank > d && ccw > FLOAT(0)) ? (ccw * Refinement[d]) : FLOAT(1.0);
  };
  child->ParentDx = resolve_parent_cw(0);
  child->ParentDy = resolve_parent_cw(1);
  child->ParentDz = resolve_parent_cw(2);

  // Sync parent and child `MHD_CT` face-centered slabs to host when GPU offload is active.
  const bool same_time = recv_is_preblended || (child->ReturnTime() == parent->ReturnTime());
  const bool use_mag_slopes =
      (!same_time && HighOrderParams.amr_high_order_time_interp != 0 &&
       parent->ReturnProcessorNumber() == MyProcessorNumber && parent->HasValidDenseMagSlopes() &&
       coef1 > Real(0.0) && coef2 > Real(0.0));
  if (enzo::target::gpu_active()) {
    if (parent->ReturnProcessorNumber() == MyProcessorNumber) {
      const std::uint32_t mhd_pmask =
          same_time ? enzo::target::kMhdCt : (enzo::target::kMhdCt | enzo::target::kOldMhdCt);
      parent->RequireOnHost(mhd_pmask, enzo::target::AccessMode::kReadOnly);
    }
    child->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
  }
  if (use_mag_slopes) {
    parent->EnsureDenseOutputSlopesOnHost();
  }

  // Precompute cubic Hermite temporal basis weights at theta = coef2 for staggered CT faces.
  const Real th = coef2;
  const Real th2 = th * th;
  const Real th3 = th2 * th;
  const Real h00 = Real(1.0) - Real(3.0) * th2 + Real(2.0) * th3;
  const Real h01 = Real(3.0) * th2 - Real(2.0) * th3;
  const Real h10 = th - Real(2.0) * th2 + th3;
  const Real h11 = -th2 + th3;

  for (int field = 0; field < 3; ++field) {
    for (int dim = 0; dim < 3; ++dim) {
      child->MHDParentTempPermanent[dim] = ParentTempDim[dim];
      child->MHDRefinementFactors[dim] = Refinement[dim];
      MHDParentDims[field][dim] = ParentDim[dim] + child->MHDAdd[field][dim];
      MHDParentTempDims[field][dim] = ParentTempDim[dim] + child->MHDAdd[field][dim];
      MHDChildTempDims[field][dim] = TempDim[dim] + child->MHDAdd[field][dim];
      MHDParentTempSize[field] *= MHDParentTempDims[field][dim];
      MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
    }

    delete[] child->MHDParentTemp[field];
    child->MHDParentTemp[field] = new Real[MHDParentTempSize[field]];
    MHDChildTemp[field] = new Real[MHDChildTempSize[field]]();
    std::fill_n(child->MHDParentTemp[field], MHDParentTempSize[field], Real(-10000000.0));

    // Blend staggered face field in time via un-limited cubic Hermite (div-free) or combine3d.
    Real *ParentOld = same_time ? parent->MagneticField[field] : parent->OldMagneticField[field];
    const Real *ms0 = use_mag_slopes ? parent->GetDenseMagSlope0Host(field) : nullptr;
    const Real *ms1 = use_mag_slopes ? parent->GetDenseMagSlope1Host(field) : nullptr;
    if (use_mag_slopes && ParentOld != NULL && parent->MagneticField[field] != NULL &&
        ms0 != nullptr && ms1 != nullptr) {
      const Real *pnew = parent->MagneticField[field];
      const std::size_t md0 = static_cast<std::size_t>(MHDParentDims[field][0]);
      const std::size_t mplane = md0 * static_cast<std::size_t>(MHDParentDims[field][1]);
      Real *dst = child->MHDParentTemp[field];
      std::size_t out_off = 0;
      for (int kk = 0; kk < MHDParentTempDims[field][2]; ++kk) {
        const std::size_t kbase = static_cast<std::size_t>(ParentStartIndex[2] + kk) * mplane;
        for (int jj = 0; jj < MHDParentTempDims[field][1]; ++jj) {
          const std::size_t row = kbase + static_cast<std::size_t>(ParentStartIndex[1] + jj) * md0 +
                                  static_cast<std::size_t>(ParentStartIndex[0]);
          for (int ii = 0; ii < MHDParentTempDims[field][0]; ++ii) {
            const std::size_t pidx = row + static_cast<std::size_t>(ii);
            dst[out_off++] =
                h00 * ParentOld[pidx] + h01 * pnew[pidx] + h10 * ms0[pidx] + h11 * ms1[pidx];
          }
        }
      }
    } else {
      FORTRAN_NAME(combine3d)(ParentOld, &coef1, parent->MagneticField[field], &coef2,
                              child->MHDParentTemp[field], MHDParentDims[field],
                              MHDParentDims[field] + 1, MHDParentDims[field] + 2,
                              MHDParentTempDims[field], MHDParentTempDims[field] + 1,
                              MHDParentTempDims[field] + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                              ParentStartIndex + 1, ParentStartIndex + 2, &Zero, &Zero);
    }
  }

  // Two-step divergence-free `mhd_interpolate` face prolongation across the sub-box.
  child->MHD_ProlongAllocate(TempDim);
  int mhd_interpolate_face = 0;
  for (int Step = 1; Step <= 2; ++Step) {
    FORTRAN_NAME(mhd_interpolate)(
        child->MHDParentTemp[0], child->MHDParentTemp[1], child->MHDParentTemp[2], ParentTempDim,
        Refinement, MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim,
        &dummy_val, &dummy_val, &dummy_val, ZeroVector, ZeroVector, child->DyBx, child->DzBx,
        child->DyzBx, child->DxBy, child->DzBy, child->DxzBy, child->DxBz, child->DyBz,
        child->DxyBz, child->DBxFlag, child->DByFlag, child->DBzFlag, &child->ParentDx,
        &child->ParentDy, &child->ParentDz, &mhd_interpolate_face, &Step, &Step);
  }

  for (int field = 0; field < 3; ++field) {
    copy_temp_subbox_to_ghost_shell_3d(MHDChildTemp[field], MHDChildTempDims[field], Offset,
                                       child->MagneticField[field], child->MagneticDims[field],
                                       child->MHDStartIndex[field], child->MHDEndIndex[field],
                                       MHDChildTempSize[field], child->MagneticSize[field]);
  }

  for (int field = 0; field < 3; ++field) {
    delete[] child->MHDParentTemp[field];
    child->MHDParentTemp[field] = NULL;
    delete[] MHDChildTemp[field];
    if (parent->ReturnProcessorNumber() != MyProcessorNumber) {
      parent->FreeMagneticFieldSlot(field);
      parent->FreeOldMagneticFieldSlot(field);
      parent->FreeElectricFieldSlot(field);
    }
  }
  child->MHD_ProlongFree();
}

}  // namespace

// Batched GPU prolongation of parent ghost boundaries for `local_indices[0..count-1]` on
// rank-local (parent, child) pairs for field group `target`.
//
// Algorithm Steps:
//   Step 1: Fall back per-grid to `InterpolateBoundaryFromParent` when GPU is inactive or MHD_CT.
//   Step 2: Prepare `InterpPrepInput` items in parallel (for `count >= 64`) or serially,
//           routing ineligible grids to host fallback and reporting first validation error.
//   Step 3: Dispatch all GPU-ready items in one fused `run_interp_boundary_batch_gpu` launch.
//
// Residency: keeps parent/child baryon or acceleration slabs device-resident across the batch.
int grid::InterpolateBoundaryFromParentBatch(HierarchyEntry *Grids[], const int *local_indices,
                                             int count, enzo::amr::BoundaryFieldTarget target) {
  if (count <= 0 || Grids == NULL || local_indices == NULL) {
    return SUCCESS;
  }
  const bool accel_mode = enzo::amr::is_accel_target(target);
  if (!enzo::target::gpu_active() || (!accel_mode && enzo::hydro::is_mhd_ct(HydroMethod))) {
    for (int idx = 0; idx < count; ++idx) {
      const int g1 = local_indices[idx];
      if (Grids[g1]->GridData->InterpolateBoundaryFromParent(Grids[g1]->ParentGrid->GridData,
                                                             target) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  // Fast associative LRU persistent VRAM cache hit check for non-conservative r=2 prolongation
  // (baryons and accelerations): skips per-grid host prep, GpuInterpBatchPlan rebuild, tile
  // offsets, and StagingPack H2D whenever grid/parent pointers, dimensions, field layout, and
  // device slab addresses are unchanged within the current RebuildHierarchy epoch.
  const int dev = enzo::target::target_device();
  grid *const first_child = Grids[local_indices[0]]->GridData;
  grid *const first_parent = Grids[local_indices[0]]->ParentGrid->GridData;
  const int child_lvl = first_child->GetLevel();
  const int parent_lvl = std::max(0, child_lvl - 1);
  const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(child_lvl);
  const std::uint64_t cur_parent_cache_gen =
      enzo::device_pool::level_epoch_cache_generation(parent_lvl);
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kSbcParentCacheSlots);
  const bool use_sbc_cache =
      (accel_mode || (count <= 16384 && HighOrderParams.amr_high_order_time_interp == 0));
  int cache_hit_slot = -1;
  if (use_sbc_cache && !first_child->CommunicationMethodShouldExit(first_parent)) {
    for (int k = 0; k < active_slots; ++k) {
      const SbcParentLevelCache &cand = g_sbc_parent_cache[k];
      if (cand.valid && cand.dev == dev && cand.cache_gen == cur_cache_gen &&
          cand.parent_cache_gen == cur_parent_cache_gen && cand.target == target &&
          cand.count == count && !cand.children.empty() && cand.children[0] == first_child &&
          cand.child_ids[0] == first_child->GetGridInstanceID()) {
        cache_hit_slot = k;
        break;
      }
    }
  }
  if (cache_hit_slot >= 0) {
    SbcParentLevelCache &c = g_sbc_parent_cache[cache_hit_slot];
    Real lvl_c1 = Real(0.0), lvl_c2 = Real(1.0);
    const FLOAT t_ch0 = first_child->ReturnTime();
    const FLOAT t_pa0 = first_parent->ReturnTime();
    const FLOAT t_pa_old0 = first_parent->ReturnOldTime();
    bool hit = compute_temporal_interp_coefs(t_ch0, t_pa0, t_pa_old0, lvl_c1, lvl_c2);
    const bool all_only_new = (lvl_c1 == Real(0.0) && lvl_c2 == Real(1.0));
    if (hit) {
      // Fast O(N) pointer/time/slab verification: matching child & parent level epochs
      // guarantee immutable grid topology, dimensions, edges, and field schemas.
      grid *prev_parent = nullptr;
      std::uint32_t prev_pmask = 0u;
      for (int idx = 0; idx < count; ++idx) {
        const std::size_t su = static_cast<std::size_t>(idx);
        const int g1 = local_indices[idx];
        grid *child = Grids[g1]->GridData;
        grid *parent = Grids[g1]->ParentGrid->GridData;
        if (child != c.children[su] || parent != c.parents[su] ||
            child->ReturnTime() != t_ch0 || parent->ReturnTime() != t_pa0 ||
            (!all_only_new && parent->ReturnOldTime() != t_pa_old0)) {
          hit = false;
          break;
        }
        if (accel_mode) {
          if (child->GetAccelerationFieldHost(0) == NULL) {
            hit = false;
            break;
          }
          const bool has_old_acc = (parent->GetOldAccelerationFieldHost(0) != NULL);
          const std::uint32_t pmask = (all_only_new || !has_old_acc)
                                          ? enzo::target::kAccel
                                          : (enzo::target::kAccel | enzo::target::kOldAccel);
          child->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
          if (parent != prev_parent || pmask != prev_pmask) {
            parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
            prev_parent = parent;
            prev_pmask = pmask;
          }
          const Real *pnew = parent->GetDeviceAccelSlab();
          const Real *pold =
              (all_only_new || !has_old_acc) ? pnew : parent->GetDeviceOldAccelSlab();
          if (pold == nullptr) {
            pold = pnew;
          }
          if (child->GetDeviceAccelSlab() != c.d_child[su] || pnew != c.d_pnew[su] ||
              (!all_only_new && pold != c.d_pold[su])) {
            hit = false;
            break;
          }
        } else {
          const std::uint32_t pmask = all_only_new
                                          ? enzo::target::kBaryons
                                          : (enzo::target::kBaryons | enzo::target::kOldBaryons);
          child->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
          if (parent != prev_parent || pmask != prev_pmask) {
            parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
            prev_parent = parent;
            prev_pmask = pmask;
          }
          const Real *pnew = parent->GetDeviceBaryonSlab();
          const Real *pold = all_only_new ? pnew : parent->GetDeviceOldBaryonSlab();
          if (pold == nullptr) {
            pold = pnew;
          }
          if (child->GetDeviceBaryonSlab() != c.d_child[su] || pnew != c.d_pnew[su] ||
              (!all_only_new && pold != c.d_pold[su])) {
            hit = false;
            break;
          }
        }
      }
    }
    if (hit) {
      c.lru_tick = ++g_sbc_parent_lru_clock;
      g_sbc_err_flag.ensure(dev);
      c.d_err = g_sbc_err_flag.device_ptr();
      bool used_graph = false;
#if defined(ENZO_GPU_GRAPHS)
      used_graph =
          sbc_graph_detail::try_launch_sbc_cached_graph(c, all_only_new, lvl_c1, lvl_c2);
#endif
      if (!used_graph) {
        launch_gpu_interp_r2_fast_kernels(c.d_subs, c.d_metas, c.d_toffs, c.d_toffs_f, c.d_err,
                                          count, c.ntiles_f, c.ntiles_de, all_only_new, c.any_de,
                                          !all_only_new, lvl_c1, lvl_c2);
      }
      c.calls_since_err_check += 1;
      if (g_sbc_err_flag.is_zero_copy() || !enzo::device_pool::in_deferred_gpu_error_window() ||
          c.calls_since_err_check >= 16) {
        flush_sbc_parent_deferred_error_slot(c);
      }
#ifdef _OPENMP
#pragma omp parallel for if (count >= 256) schedule(static)
#endif
      for (int idx = 0; idx < count; ++idx) {
        const std::size_t su = static_cast<std::size_t>(idx);
        propagate_parent_rt_dirty_flags(c.children[su], c.parents[su], target);
        c.children[su]->DebugCheck("InterpolateBoundaryFromParent (after)");
      }
      return SUCCESS;
    }
  }

  static thread_local std::vector<InterpPrepInput> batch_inputs;
  batch_inputs.clear();
  batch_inputs.reserve(static_cast<std::size_t>(count));

  const int par_prep_nt = enzo_omp::max_threads();
  if (count >= 64 && par_prep_nt > 1) {
    static thread_local std::vector<InterpPrepInput> par_preps;
    static thread_local std::vector<LocalBatchPrepStatus> par_status;
    par_preps.resize(static_cast<std::size_t>(count));
    par_status.assign(static_cast<std::size_t>(count), LocalBatchPrepStatus::kSkipExit);
    int par_err_idx = -1;
    LocalBatchPrepStatus par_err = LocalBatchPrepStatus::kSkipExit;

    InterpPrepInput *const preps_ptr = par_preps.data();
    LocalBatchPrepStatus *const status_ptr = par_status.data();

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int idx = 0; idx < count; ++idx) {
      const int g1 = local_indices[idx];
      const LocalBatchPrepStatus st =
          prepare_local_batch_interp_item(Grids[g1]->GridData, Grids[g1]->ParentGrid->GridData,
                                          target, /*cached_dens_f=*/nullptr, preps_ptr[idx]);
      if (st == LocalBatchPrepStatus::kErrNoDensity || st == LocalBatchPrepStatus::kErrBadTime ||
          st == LocalBatchPrepStatus::kErrParentTooSmall) {
#ifdef _OPENMP
#pragma omp critical(sbc_parent_prep_err)
#endif
        {
          if (par_err == LocalBatchPrepStatus::kSkipExit) {
            par_err = st;
            par_err_idx = idx;
          }
        }
        continue;
      }
      status_ptr[idx] = st;
    }

    if (par_err == LocalBatchPrepStatus::kErrNoDensity) {
      ENZO_FAIL("No density field!\n");
    } else if (par_err == LocalBatchPrepStatus::kErrBadTime) {
      ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
    } else if (par_err == LocalBatchPrepStatus::kErrParentTooSmall) {
      const int g1 = local_indices[par_err_idx];
      ENZO_VFAIL("Parent grid not big enough for interpolation! Grid ID {}\n",
                 Grids[g1]->GridData->GetGridID());
    }

    // Partition parallel-prepared items into GPU batch inputs and per-grid host fallbacks.
    for (int idx = 0; idx < count; ++idx) {
      if (status_ptr[idx] == LocalBatchPrepStatus::kReadyGpu) {
        batch_inputs.push_back(preps_ptr[idx]);
      } else if (status_ptr[idx] == LocalBatchPrepStatus::kFallbackHost) {
        const int g1 = local_indices[idx];
        if (Grids[g1]->GridData->InterpolateBoundaryFromParent(Grids[g1]->ParentGrid->GridData,
                                                               target) == FAIL) {
          return FAIL;
        }
      }
    }
    return batch_inputs.empty()
               ? SUCCESS
               : run_interp_boundary_batch_gpu(
                     batch_inputs.data(), static_cast<int>(batch_inputs.size()),
                     use_sbc_cache && static_cast<int>(batch_inputs.size()) == count);
  }

  // Serial preparation path for small levels (`count < 64` or single host thread).
  int cached_dens_f = -1;
  for (int idx = 0; idx < count; ++idx) {
    const int g1 = local_indices[idx];
    grid *child = Grids[g1]->GridData;
    grid *parent = Grids[g1]->ParentGrid->GridData;
    InterpPrepInput prep{};
    int bad_dim = 0;
    const LocalBatchPrepStatus st =
        prepare_local_batch_interp_item(child, parent, target, &cached_dens_f, prep, &bad_dim);
    if (st == LocalBatchPrepStatus::kSkipExit) {
      continue;
    } else if (st == LocalBatchPrepStatus::kFallbackHost) {
      if (child->InterpolateBoundaryFromParent(parent, target) == FAIL) {
        return FAIL;
      }
    } else if (st == LocalBatchPrepStatus::kReadyGpu) {
      batch_inputs.push_back(prep);
    } else if (st == LocalBatchPrepStatus::kErrNoDensity) {
      ENZO_FAIL("No density field!\n");
    } else if (st == LocalBatchPrepStatus::kErrBadTime) {
      ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
    } else if (st == LocalBatchPrepStatus::kErrParentTooSmall) {
      ENZO_VFAIL(
          "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
          "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
          bad_dim, prep.ParentStartIndex[bad_dim], prep.ParentTempDim[bad_dim],
          parent->GridDimension[bad_dim])
    }
  }

  return batch_inputs.empty()
             ? SUCCESS
             : run_interp_boundary_batch_gpu(
                   batch_inputs.data(), static_cast<int>(batch_inputs.size()),
                   use_sbc_cache && static_cast<int>(batch_inputs.size()) == count);
}

// Prolongs parent boundary ghost zones onto this child grid for field group `target`
// (baryons or gravitational accelerations), interpolating linearly in time between
// `ParentGrid->OldTime` and `ParentGrid->Time` (`coef1 * Old + coef2 * New`).
//
// Algorithm Steps:
//   Step 1: Compute refinement factors, temporal interpolation weights, and parent sub-box bounds.
//   Step 2: Stage or execute cross-rank MPI parent-slice transfer (direct recv or SendRegion).
//   Step 3: Dispatch GPU direct prolongation, host hollow-shell prolongation, or general host
//           temp-buffer prolongation (plus optional divergence-free `MHD_CT` face prolongation).
//   Step 4: Propagate RT dirty flags and release temporary cross-rank parent fields.
//
// MPI / GPU Residency: Supports non-blocking `ExchangeContext` direct receive buffers and
// keeps GPU-eligible grids device-resident on Fast Path 1.
int grid::InterpolateBoundaryFromParent(grid *ParentGrid, enzo::amr::BoundaryFieldTarget target) {
  if (this->CommunicationMethodShouldExit(ParentGrid)) {
    return SUCCESS;
  }

  const bool accel_mode = enzo::amr::is_accel_target(target);
  const bool can_direct_recv = accel_mode || !enzo::hydro::is_mhd_ct(HydroMethod);
  const int nbf = this->GetBoundaryTargetNumFields(target);

  if (NumberOfBaryonFields > 0 && nbf > 0) {
    if (accel_mode && ProcessorNumber == MyProcessorNumber && AccelerationField[0] == NULL) {
      this->AllocateAccelSlab(this->GetGridSize(), true);
    }

    int TargetFieldTypes[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
    int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
    populate_target_fields_and_s2b_flags(this, target, 0, nbf, TargetFieldTypes, SecondOrderBFlag);

    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    ParentGrid->ComputeRefinementFactors(this, Refinement);

    int densfield = -1;
    if (!accel_mode) {
      densfield = FindField(Density, FieldType, NumberOfBaryonFields);
      if (densfield < 0) {
        ENZO_FAIL("No density field!\n");
      }
    }

    Real coef1 = Real(0.0), coef2 = Real(1.0);
    if (!compute_temporal_interp_coefs(Time, ParentGrid->Time, ParentGrid->OldTime, coef1, coef2)) {
      ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
    }

    // Compute coarse parent sub-box indices and workspace sizes (2-cell pad for PPM5/WENOZ).
    int Offset[MAX_DIMENSION], ParentStartIndex[MAX_DIMENSION], ParentTempDim[MAX_DIMENSION];
    int ParentDim[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
    int ParentTempEndIndex[MAX_DIMENSION], TempDim[MAX_DIMENSION];
    int ParentTempSize = 1, TempSize = 1, WorkSize = 1, bad_dim = 0;
    const bool use_hp_prolong =
        !enzo::hydro::is_mhd_ct(HydroMethod) &&
        (InterpolationMethod == FourthOrderPPM5 || InterpolationMethod == FifthOrderWENOZ);
    if (!compute_parent_temp_geometry(this, ParentGrid, Refinement, use_hp_prolong, Offset,
                                      ParentStartIndex, ParentTempDim, ParentDim,
                                      ParentTempStartIndex, ParentTempEndIndex, TempDim,
                                      ParentTempSize, TempSize, WorkSize, &bad_dim)) {
      ENZO_VFAIL(
          "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
          "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
          bad_dim, ParentStartIndex[bad_dim], ParentTempDim[bad_dim],
          ParentGrid->GridDimension[bad_dim])
    }

#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
        ProcessorNumber != ParentGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
      grid *self = this;
      enzo::mpi::stage_grid_receive(
          self, ParentGrid, 1, /*parallel_safe=*/true,
          /*g2_readonly=*/can_direct_recv,
          [self, ParentGrid, target](fluxes **[], int[], TopGridData *) -> int {
            return self->InterpolateBoundaryFromParent(ParentGrid, target);
          });
    }
#endif /* USE_MPI */

    Real *direct_recv_buf = NULL;
    bool recv_is_preblended = false;
    if (ProcessorNumber != ParentGrid->ProcessorNumber) {
      // Pre-blend on the parent's owner rank when high-order AMR time interpolation is active
      // so cross-rank MHD-CT and direct-recv children match 1-rank cubic Hermite identically.
      const bool use_ho_preblend =
          (!accel_mode && HighOrderParams.amr_high_order_time_interp != 0 &&
           Time != ParentGrid->Time);
      const int NewOrOld = (Time == ParentGrid->Time || use_ho_preblend) ? NEW_ONLY : NEW_AND_OLD;
      const int send_field = accel_mode ? ACCELERATION_FIELDS : ALL_FIELDS;
#ifdef USE_MPI
      if (can_direct_recv && CommunicationDirection == COMMUNICATION_RECEIVE) {
        direct_recv_buf = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
      } else
#endif
      {
        ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, send_field, NewOrOld,
                                            ParentStartIndex, ParentTempDim, use_ho_preblend, coef1,
                                            coef2);
        if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
            CommunicationDirection == COMMUNICATION_SEND) {
          return SUCCESS;
        }
      }
      if (use_ho_preblend) {
        coef1 = Real(0.0);
        coef2 = Real(1.0);
        recv_is_preblended = true;
      }
      for (int dim = 0; dim < GridRank; ++dim) {
        ParentDim[dim] = ParentTempDim[dim];
        ParentStartIndex[dim] = 0;
      }
    }

    if (ProcessorNumber != MyProcessorNumber) {
      return SUCCESS;
    }

    /* Fast Path 1: GPU direct parent-boundary prolongation (non-MHD_CT or local 3D MHD_CT). */
    const bool mhd_ct_gpu_ok =
        !accel_mode && enzo::hydro::is_mhd_ct(HydroMethod) && GridRank == 3 &&
        ParentGrid->ProcessorNumber == MyProcessorNumber && direct_recv_buf == NULL;
    if ((ParentGrid->ProcessorNumber == MyProcessorNumber || direct_recv_buf != NULL) &&
        check_subgrid_gpu_eligible(GridRank, nbf, target, TargetFieldTypes, SecondOrderBFlag,
                                   mhd_ct_gpu_ok)) {
      InterpPrepInput prep{};
      populate_interp_prep_input(this, ParentGrid, direct_recv_buf, target, ParentStartIndex,
                                 ParentTempStartIndex, ParentTempEndIndex, ParentTempDim, ParentDim,
                                 Refinement, Offset, ParentTempSize, WorkSize, densfield, nbf,
                                 coef1, coef2, TargetFieldTypes, SecondOrderBFlag, prep);
      prep.preblended_recv = recv_is_preblended;
      if (run_interp_boundary_batch_gpu(&prep, 1) == FAIL) {
        return FAIL;
      }
      if (mhd_ct_gpu_ok) {
        bool done_mhd_gpu = false;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
        done_mhd_gpu = try_run_gpu_mhd_ct_boundary_prolongation(
            this, ParentGrid, ParentDim, ParentStartIndex, ParentTempDim, TempDim, Refinement,
            Offset, coef1, coef2, recv_is_preblended);
#endif
        if (!done_mhd_gpu) {
          run_host_mhd_ct_boundary_prolongation(this, ParentGrid, ParentDim, ParentStartIndex,
                                                ParentTempDim, TempDim, Refinement, Offset, coef1,
                                                coef2, recv_is_preblended);
        }
        const bool is_rk_uct = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
        if (ProperNestingBufferZones != 0 || is_rk_uct) {
          const bool preserve_te = is_rk_uct || (MHDCTUseSpecificEnergy != FALSE);
          if (this->CenterMagneticFieldGhostOnly(preserve_te) == FAIL) {
            ENZO_FAIL("Error in grid->CenterMagneticFieldGhostOnly.");
          }
          if (DualEnergyFormalism) {
            if (this->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
              ENZO_FAIL("Error in grid->RestoreEnergyConsistency.");
            }
          }
        }
      }
      return SUCCESS;
    }

    /* Fast Path 2: Host hollow-shell-only prolongation (non-conservative 3D grids). */
    const bool shell_conservative = (!accel_mode && ConservativeInterpolation != FALSE);
    if (!shell_conservative && !enzo::target::gpu_active() &&
        (ParentGrid->ProcessorNumber == MyProcessorNumber || direct_recv_buf != NULL) &&
        check_subgrid_shell_eligible(GridRank, nbf, target, TargetFieldTypes, SecondOrderBFlag)) {
      if (run_interp_boundary_host_shell_only(
              this, ParentGrid, direct_recv_buf, recv_is_preblended, target, ParentStartIndex,
              ParentTempStartIndex, ParentTempEndIndex, ParentDim, Refinement, Offset,
              ParentTempSize, nbf, TargetFieldTypes, SecondOrderBFlag, coef1, coef2,
              (Time == ParentGrid->Time || recv_is_preblended),
              enzo_omp::inner_threads()) == FAIL) {
        return FAIL;
      }
      propagate_parent_rt_dirty_flags(this, ParentGrid, target);
      this->DebugCheck("InterpolateBoundaryFromParent (after)");
      return SUCCESS;
    }

    /* Fallback Path: General host temporary-buffer prolongation + optional MHD_CT face
     * prolongation. */
    require_host_residency_for_parent_interp(this, ParentGrid, direct_recv_buf, accel_mode);
    run_host_temp_prolongation_pipeline(
        this, ParentGrid, direct_recv_buf, target, ParentDim, ParentStartIndex, ParentTempDim,
        ParentTempStartIndex, ParentTempEndIndex, TempDim, Refinement, Offset, ParentTempSize,
        TempSize, WorkSize, densfield, nbf, TargetFieldTypes, SecondOrderBFlag, coef1, coef2,
        recv_is_preblended);

    if (!accel_mode && enzo::hydro::is_mhd_ct(HydroMethod) == TRUE) {
      run_host_mhd_ct_boundary_prolongation(this, ParentGrid, ParentDim, ParentStartIndex,
                                            ParentTempDim, TempDim, Refinement, Offset, coef1,
                                            coef2, recv_is_preblended);
      // Sync ghost cell-centered B1..B3 with prolonged staggered MagneticField before sibling
      // copies, shifting specific TotalEnergy so parent-prolonged low-beta ghost cells preserve
      // thermal pressure when DualEnergyFormalism == 0 (skipped for legacy
      // ProperNestingBufferZones == 0 non-RK-UCT decks to preserve gold-standard-v18 parity).
      const bool is_rk_uct = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
      if (ProperNestingBufferZones != 0 || is_rk_uct) {
        const bool preserve_te = is_rk_uct || (MHDCTUseSpecificEnergy != FALSE);
        if (this->CenterMagneticFieldGhostOnly(preserve_te) == FAIL) {
          ENZO_FAIL("Error in grid->CenterMagneticFieldGhostOnly.");
        }
        if (DualEnergyFormalism) {
          if (this->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
            ENZO_FAIL("Error in grid->RestoreEnergyConsistency.");
          }
        }
      }
    }
  }

  propagate_parent_rt_dirty_flags(this, ParentGrid, target);
  this->DebugCheck("InterpolateBoundaryFromParent (after)");

  if (MyProcessorNumber != ParentGrid->ProcessorNumber &&
      !(CommunicationDirection == COMMUNICATION_RECEIVE && can_direct_recv)) {
    if (accel_mode) {
      ParentGrid->ReleaseAccelSlab();
      ParentGrid->ReleaseOldAccelSlab();
    } else {
      ParentGrid->DeleteAllFields();
    }
  }

  return SUCCESS;
}

namespace enzo::amr {

#if !defined(BITWISE_IDENTICALITY) && !defined(FORCE_MSG_PROGRESS)
namespace {

struct RemoteParentItem {
  grid *child = nullptr;
  grid *parent = nullptr;
  int peer_proc = 0;
  int nbf = 0;
  int ParentStartIndex[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempStartIndex[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempEndIndex[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempDim[MAX_DIMENSION] = {1, 1, 1};
  int ParentDim[MAX_DIMENSION] = {1, 1, 1};
  int TempDim[MAX_DIMENSION] = {1, 1, 1};
  int Refinement[MAX_DIMENSION] = {1, 1, 1};
  int Offset[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempSize = 1;
  int TempSize = 1;
  int WorkSize = 1;
  int shell_elems = 1;
  int hollow_in_lo[MAX_DIMENSION] = {0, 0, 0};
  int hollow_in_hi[MAX_DIMENSION] = {-1, -1, -1};
  bool use_hollow_shell = false;
  Real coef1 = Real(0.0);
  Real coef2 = Real(1.0);
  bool same_time = true;
  std::size_t buf_offset = 0;
  std::size_t total_elems = 0;
};

// Probes global hydro/interpolation configuration and level grids for batch eligibility.
bool can_exchange_parent_boundaries(HierarchyEntry *Grids[], int NumberOfGrids,
                                    BoundaryFieldTarget target, bool for_gpu,
                                    bool *out_shell_eligible = nullptr) {
  if (out_shell_eligible != nullptr) {
    *out_shell_eligible = false;
  }
  if (NumberOfGrids <= 0) {
    return false;
  }
  const bool accel_mode = is_accel_target(target);
  const bool ho_time_host_fallback =
      (!for_gpu && !accel_mode && HighOrderParams.amr_high_order_time_interp != 0 &&
       !enzo::hydro::is_mhd_ct(HydroMethod));
  if (for_gpu) {
    if (NumberOfProcessors <= 1 || !enzo::target::gpu_active()) {
      return false;
    }
  } else if (enzo::target::gpu_active() && !(ho_time_host_fallback && NumberOfProcessors > 1)) {
    return false;
  }
  if (!accel_mode && (enzo::hydro::is_mhd_ct(HydroMethod) ||
                      (!for_gpu && !ho_time_host_fallback && ConservativeInterpolation != FALSE))) {
    return false;
  }

  // Inspect first valid child grid on this level to validate rank, field count, and methods.
  grid *probe_g = nullptr;
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] != nullptr && Grids[g1]->GridData != nullptr &&
        Grids[g1]->ParentGrid != nullptr && Grids[g1]->ParentGrid->GridData != nullptr) {
      probe_g = Grids[g1]->GridData;
      break;
    }
  }
  if (probe_g == nullptr) {
    return false;
  }
  const int probe_rank = probe_g->GetGridRank();
  const int probe_nbf = probe_g->GetBoundaryTargetNumFields(target);
  if (probe_g->ReturnNumberOfBaryonFields() <= 0 || probe_nbf <= 0) {
    return false;
  }
  int probe_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int probe_s2b[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  populate_target_fields_and_s2b_flags(probe_g, target, 0, probe_nbf, probe_ft, probe_s2b);
  if (for_gpu) {
    return probe_rank == 3 && check_subgrid_gpu_eligible(3, probe_nbf, target, probe_ft, probe_s2b);
  }
  const bool shell_ok = (accel_mode || ConservativeInterpolation == FALSE) && probe_rank == 3 &&
                        check_subgrid_shell_eligible(3, probe_nbf, target, probe_ft, probe_s2b);
  if (out_shell_eligible != nullptr) {
    *out_shell_eligible = shell_ok;
  }
  if (ho_time_host_fallback) {
    // When GPU is active, let rank-local 3D GPU-eligible batches stay on the GPU batch path;
    // handle all other cases (1D/2D, PPM5/WENOZ, conservative, CPU) via pre-blended host path.
    if (enzo::target::gpu_active() && probe_rank == 3 &&
        check_subgrid_gpu_eligible(3, probe_nbf, target, probe_ft, probe_s2b)) {
      return false;
    }
    return true;
  }
  return shell_ok;
}

// Computes parent sub-box geometry and time-interpolation weights for a host batch item.
bool compute_remote_parent_item_geom(grid *child, grid *parent, int peer_proc,
                                     BoundaryFieldTarget target, RemoteParentItem &item,
                                     bool allow_hollow_shell = false) {
  const int nbf = child->GetBoundaryTargetNumFields(target);
  if (child->ReturnNumberOfBaryonFields() <= 0 || nbf <= 0) {
    return false;
  }
  item.child = child;
  item.parent = parent;
  item.peer_proc = peer_proc;
  item.nbf = nbf;
  parent->ComputeRefinementFactors(child, item.Refinement);
  item.same_time = (child->ReturnTime() == parent->ReturnTime());
  if (!compute_temporal_interp_coefs(child->ReturnTime(), parent->ReturnTime(),
                                     parent->ReturnOldTime(), item.coef1, item.coef2)) {
    ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
  }

  int bad_dim = 0;
  const bool use_hp_prolong =
      (InterpolationMethod == FourthOrderPPM5 || InterpolationMethod == FifthOrderWENOZ);
  if (!compute_parent_temp_geometry(
          child, parent, item.Refinement, /*allow_hp_pad2=*/use_hp_prolong, item.Offset,
          item.ParentStartIndex, item.ParentTempDim, item.ParentDim, item.ParentTempStartIndex,
          item.ParentTempEndIndex, item.TempDim, item.ParentTempSize, item.TempSize, item.WorkSize,
          &bad_dim)) {
    ENZO_VFAIL(
        "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
        "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
        bad_dim, item.ParentStartIndex[bad_dim], item.ParentTempDim[bad_dim],
        parent->GetGridDimension(bad_dim));
  }
  item.use_hollow_shell = false;
  item.shell_elems = item.ParentTempSize;
  if (allow_hollow_shell && child->GetGridRank() == 3) {
    bool ok_hollow = true;
    int inner_vol = 1;
    for (int d = 0; d < 3; ++d) {
      const int r = item.Refinement[d];
      const int psc = item.ParentTempStartIndex[d] / r;
      const int gs = child->GetGridStartIndex(d);
      const int ge = child->GetGridEndIndex(d);
      const int ilo = psc + (gs - 1 + item.Offset[d]) / r + 2;
      const int ihi = psc + (ge + 1 + item.Offset[d]) / r - 2;
      if (ilo <= ihi && ilo >= 1 && ihi <= item.ParentTempDim[d] - 2) {
        item.hollow_in_lo[d] = ilo;
        item.hollow_in_hi[d] = ihi;
        inner_vol *= (ihi - ilo + 1);
      } else {
        ok_hollow = false;
        break;
      }
    }
    if (ok_hollow && inner_vol > 0 && inner_vol < item.ParentTempSize) {
      item.use_hollow_shell = true;
      item.shell_elems = item.ParentTempSize - inner_vol;
    }
  }
  item.total_elems = static_cast<std::size_t>(nbf) * static_cast<std::size_t>(item.shell_elems);
  return item.total_elems > 0;
}

// Classifies level grids into rank-local items, outgoing remote-child sends, and incoming receives.
void partition_host_parent_boundary_items(HierarchyEntry *Grids[], int NumberOfGrids,
                                          BoundaryFieldTarget target,
                                          std::vector<RemoteParentItem> &local_items,
                                          std::vector<std::vector<RemoteParentItem>> &send_by_peer,
                                          std::vector<std::vector<RemoteParentItem>> &recv_by_peer,
                                          std::vector<int> &send_peers,
                                          std::vector<int> &recv_peers,
                                          bool allow_hollow_shell = false) {
  local_items.clear();
  local_items.reserve(static_cast<std::size_t>(NumberOfGrids));
  send_peers.clear();
  recv_peers.clear();
  const int nranks = std::max(1, NumberOfProcessors);
  if (static_cast<int>(send_by_peer.size()) < nranks) {
    send_by_peer.resize(static_cast<std::size_t>(nranks));
  }
  if (static_cast<int>(recv_by_peer.size()) < nranks) {
    recv_by_peer.resize(static_cast<std::size_t>(nranks));
  }

  // Partition each grid into local, outgoing-send, or incoming-recv peer buckets.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *child = Grids[g1]->GridData;
    grid *parent = Grids[g1]->ParentGrid->GridData;
    const int child_proc = child->ReturnProcessorNumber();
    const int parent_proc = parent->ReturnProcessorNumber();
    if (child_proc == MyProcessorNumber && parent_proc == MyProcessorNumber) {
      RemoteParentItem item{};
      if (compute_remote_parent_item_geom(child, parent, MyProcessorNumber, target, item)) {
        local_items.push_back(item);
      }
    } else if (parent_proc == MyProcessorNumber && child_proc != MyProcessorNumber) {
      RemoteParentItem item{};
      if (compute_remote_parent_item_geom(child, parent, child_proc, target, item,
                                          allow_hollow_shell)) {
        auto &vec = send_by_peer[static_cast<std::size_t>(child_proc)];
        if (vec.empty()) {
          send_peers.push_back(child_proc);
        }
        vec.push_back(item);
      }
    } else if (child_proc == MyProcessorNumber && parent_proc != MyProcessorNumber) {
      RemoteParentItem item{};
      if (compute_remote_parent_item_geom(child, parent, parent_proc, target, item,
                                          allow_hollow_shell)) {
        auto &vec = recv_by_peer[static_cast<std::size_t>(parent_proc)];
        if (vec.empty()) {
          recv_peers.push_back(parent_proc);
        }
        vec.push_back(item);
      }
    }
  }
}

#ifdef USE_MPI
// Posts non-blocking receives, packs pre-blended outgoing parent slices in parallel, and posts
// sends using pooled uninitialized ScratchScope buffers (zero per-call mmap/zero-fill churn).
void pack_and_post_remote_parent_slices_mpi(
    BoundaryFieldTarget target, int sbc_max_t,
    std::vector<std::vector<RemoteParentItem>> &send_by_peer,
    std::vector<std::vector<RemoteParentItem>> &recv_by_peer, std::vector<int> &send_peers,
    std::vector<int> &recv_peers, std::vector<RemoteParentItem> &flat_recvs,
    enzo::ScratchScope &mpi_scratch, Real *&send_buf_ptr, Real *&recv_buf_ptr,
    std::vector<MPI_Request> &recv_reqs, std::vector<MPI_Request> &send_reqs,
    std::vector<enzo::mpi::ShmP2PRecvSpan> &shm_recvs) {
  const bool accel_mode = is_accel_target(target);
  std::sort(send_peers.begin(), send_peers.end());
  std::sort(recv_peers.begin(), recv_peers.end());

  struct PeerSpan {
    int peer = 0;
    std::size_t offset = 0;
    std::size_t count = 0;
  };
  std::vector<PeerSpan> send_spans;
  std::vector<RemoteParentItem> flat_sends;
  std::size_t total_send_elems = 0;
  send_spans.reserve(send_peers.size());
  for (int p : send_peers) {
    const std::size_t p_off = total_send_elems;
    auto &vec = send_by_peer[static_cast<std::size_t>(p)];
    for (RemoteParentItem &it : vec) {
      it.buf_offset = total_send_elems;
      total_send_elems += it.total_elems;
      flat_sends.push_back(it);
    }
    vec.clear();
    send_spans.push_back({p, p_off, total_send_elems - p_off});
  }

  // Lay out incoming peer spans and claim uninitialized scratch slices.
  std::vector<PeerSpan> recv_spans;
  flat_recvs.clear();
  std::size_t total_recv_elems = 0;
  recv_spans.reserve(recv_peers.size());
  for (int p : recv_peers) {
    const std::size_t p_off = total_recv_elems;
    auto &vec = recv_by_peer[static_cast<std::size_t>(p)];
    for (RemoteParentItem &it : vec) {
      it.buf_offset = total_recv_elems;
      total_recv_elems += it.total_elems;
      flat_recvs.push_back(it);
    }
    vec.clear();
    recv_spans.push_back({p, p_off, total_recv_elems - p_off});
  }

  send_buf_ptr = (total_send_elems > 0) ? mpi_scratch.alloc<Real>(total_send_elems) : nullptr;
  recv_buf_ptr = (total_recv_elems > 0) ? mpi_scratch.alloc<Real>(total_recv_elems) : nullptr;

  // Pre-post non-blocking receives on `kParentBoundary` (or SHM), then pack outgoing slices.
  recv_reqs.clear();
  send_reqs.clear();
  shm_recvs.clear();
  recv_reqs.reserve(recv_spans.size());
  send_reqs.reserve(send_spans.size());
  shm_recvs.reserve(recv_spans.size());
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  constexpr int kTag = enzo::mpi::Tag::kParentBoundary;
  auto &shm = enzo::mpi::NodeShmP2PChannel::get(enzo::mpi::ShmP2PChannelId::kParentBoundary);
  shm.ensure_initialized();

  for (const PeerSpan &rs : recv_spans) {
    if (shm.can_fit_bytes(rs.count * sizeof(Real))) {
      shm_recvs.push_back({rs.peer, rs.offset, rs.count});
    } else {
      enzo::mpi::irecv_large(recv_buf_ptr + rs.offset, rs.count, mpi_real, rs.peer, kTag,
                             MPI_COMM_WORLD, recv_reqs);
    }
  }

  const int n_sends = static_cast<int>(flat_sends.size());
  if (n_sends > 0) {
    struct SendSlice {
      int idx;
      int f0;
      int f1;
    };
    const bool split_s = (sbc_max_t > 1 && n_sends < 2 * sbc_max_t);
    std::vector<SendSlice> sslices;
    sslices.reserve(static_cast<std::size_t>(n_sends) * (split_s ? 6 : 1));
    for (int idx = 0; idx < n_sends; ++idx) {
      const RemoteParentItem &it = flat_sends[static_cast<std::size_t>(idx)];
      if (split_s && it.nbf > 2 && it.ParentTempSize >= 512) {
        const int chunk = enzo::max(1, (it.nbf + sbc_max_t - 1) / sbc_max_t);
        for (int fs = 0; fs < it.nbf; fs += chunk) {
          sslices.push_back({idx, fs, enzo::min(fs + chunk, it.nbf)});
        }
      } else {
        sslices.push_back({idx, 0, it.nbf});
      }
    }
    // Ensure source parent fields and dense-output slopes are host-coherent before OpenMP packing.
    for (int idx = 0; idx < n_sends; ++idx) {
      const RemoteParentItem &it = flat_sends[static_cast<std::size_t>(idx)];
      if (it.parent == nullptr) {
        continue;
      }
      if (enzo::target::gpu_active()) {
        const std::uint32_t pmask =
            accel_mode ? (it.same_time ? enzo::target::kAccel
                                       : (enzo::target::kAccel | enzo::target::kOldAccel))
                       : (it.same_time ? enzo::target::kBaryons
                                       : (enzo::target::kBaryons | enzo::target::kOldBaryons));
        it.parent->RequireOnHost(pmask, enzo::target::AccessMode::kReadOnly);
      }
      if (!accel_mode && HighOrderParams.amr_high_order_time_interp != 0 && !it.same_time &&
          it.parent->HasValidDenseOutputSlopes()) {
        it.parent->EnsureDenseOutputSlopesOnHost();
      }
    }
    // Parallel OpenMP pack of time-blended (or same-time `memcpy`) parent sub-boxes.
    const int nss = static_cast<int>(sslices.size());
    const SendSlice *sslices_ptr = sslices.data();
    const RemoteParentItem *sends_ptr = flat_sends.data();
    Real *const send_base = send_buf_ptr;
#ifdef _OPENMP
#pragma omp parallel for if (nss > 1) schedule(dynamic, 1)
#endif
    for (int si = 0; si < nss; ++si) {
      const SendSlice sl = sslices_ptr[si];
      const RemoteParentItem &it = sends_ptr[sl.idx];
      grid *parent = it.parent;
      const int ptd0 = it.ParentTempDim[0];
      const int ptd1 = it.ParentTempDim[1];
      const int ptd2 = it.ParentTempDim[2];
      const std::size_t pd0_s = static_cast<std::size_t>(it.ParentDim[0]);
      const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(it.ParentDim[1]);
      const int ps0 = it.ParentStartIndex[0];
      const int ps1 = it.ParentStartIndex[1];
      const int ps2 = it.ParentStartIndex[2];
      const std::size_t f_stride_s = static_cast<std::size_t>(it.shell_elems);
      const std::size_t ptd0_s = static_cast<std::size_t>(ptd0);
      const Real c1 = it.coef1;
      const Real c2 = it.coef2;
      Real *dst_base = send_base + it.buf_offset;
      const bool hollow = it.use_hollow_shell;
      const int il0 = it.hollow_in_lo[0], ih0 = it.hollow_in_hi[0];
      const int il1 = it.hollow_in_lo[1], ih1 = it.hollow_in_hi[1];
      const int il2 = it.hollow_in_lo[2], ih2 = it.hollow_in_hi[2];
      const int rcnt = ptd0 - 1 - ih0;
      const bool use_sl =
          (!accel_mode && !it.same_time && HighOrderParams.amr_high_order_time_interp != 0 &&
           parent->HasValidDenseOutputSlopes() && c1 > Real(0.0) && c2 > Real(0.0));
      const Real *ps0_slab = use_sl ? parent->GetDenseOutputSlope0Host() : nullptr;
      const Real *ps1_slab = use_sl ? parent->GetDenseOutputSlope1Host() : nullptr;
      const std::size_t ds_stride =
          use_sl ? static_cast<std::size_t>(parent->GetDenseOutputSlopeStride()) : 0u;

      // Resolve per-field parent slices and pack each field in [sl.f0, sl.f1).
      for (int f = sl.f0; f < sl.f1; ++f) {
        Real *dst_f = dst_base + static_cast<std::size_t>(f) * f_stride_s;
        const Real *pnew = parent->GetBoundaryTargetFieldHost(target, f);
        const Real *pold = it.same_time ? pnew : parent->GetBoundaryTargetOldFieldHost(target, f);
        if (accel_mode && pold == nullptr) {
          pold = pnew;
        }
        if (pnew == nullptr || pold == nullptr) {
          std::fill_n(dst_f, f_stride_s, Real(0.0));
          continue;
        }
        // Copy contiguous x-rows (or hollow-shell strips) directly when `pold == pnew`,
        // else blend linearly or via monotone cubic Hermite.
        std::size_t out_off = 0;
        if (pold == pnew) {
          for (int k = 0; k < ptd2; ++k) {
            const std::size_t kbase = static_cast<std::size_t>(ps2 + k) * pplane_s;
            const bool k_mid = hollow && (k >= il2 && k <= ih2);
            for (int j = 0; j < ptd1; ++j) {
              const std::size_t row =
                  kbase + static_cast<std::size_t>(ps1 + j) * pd0_s + static_cast<std::size_t>(ps0);
              if (k_mid && j >= il1 && j <= ih1) {
                std::memcpy(dst_f + out_off, pnew + row,
                            static_cast<std::size_t>(il0) * sizeof(Real));
                out_off += static_cast<std::size_t>(il0);
                std::memcpy(dst_f + out_off, pnew + row + static_cast<std::size_t>(ih0 + 1),
                            static_cast<std::size_t>(rcnt) * sizeof(Real));
                out_off += static_cast<std::size_t>(rcnt);
              } else {
                std::memcpy(dst_f + out_off, pnew + row, ptd0_s * sizeof(Real));
                out_off += ptd0_s;
              }
            }
          }
        } else if (ps0_slab != nullptr && ps1_slab != nullptr && ds_stride > 0) {
          // Pack monotone cubic Hermite pre-blended parent sub-box (or hollow shell) on source rank.
          const Real *ps0_f = ps0_slab + static_cast<std::size_t>(f) * ds_stride;
          const Real *ps1_f = ps1_slab + static_cast<std::size_t>(f) * ds_stride;
          const bool is_pos = enzo::prolong::is_positive_baryon_field_type(
              static_cast<int>(parent->GetBoundaryTargetFieldType(target, f)));
          for (int k = 0; k < ptd2; ++k) {
            const std::size_t kbase = static_cast<std::size_t>(ps2 + k) * pplane_s;
            const bool k_mid = hollow && (k >= il2 && k <= ih2);
            for (int j = 0; j < ptd1; ++j) {
              const std::size_t row =
                  kbase + static_cast<std::size_t>(ps1 + j) * pd0_s + static_cast<std::size_t>(ps0);
              if (k_mid && j >= il1 && j <= ih1) {
                for (int i = 0; i < il0; ++i) {
                  const std::size_t pidx = row + static_cast<std::size_t>(i);
                  dst_f[out_off + static_cast<std::size_t>(i)] =
                      enzo::prolong::eval_temporal_parent_cell(pold[pidx], pnew[pidx], ps0_f[pidx],
                                                               ps1_f[pidx], true, c1, c2, is_pos);
                }
                out_off += static_cast<std::size_t>(il0);
                for (int i = 0; i < rcnt; ++i) {
                  const std::size_t pidx = row + static_cast<std::size_t>(ih0 + 1 + i);
                  dst_f[out_off + static_cast<std::size_t>(i)] =
                      enzo::prolong::eval_temporal_parent_cell(pold[pidx], pnew[pidx], ps0_f[pidx],
                                                               ps1_f[pidx], true, c1, c2, is_pos);
                }
                out_off += static_cast<std::size_t>(rcnt);
              } else {
                for (int i = 0; i < ptd0; ++i) {
                  const std::size_t pidx = row + static_cast<std::size_t>(i);
                  dst_f[out_off + static_cast<std::size_t>(i)] =
                      enzo::prolong::eval_temporal_parent_cell(pold[pidx], pnew[pidx], ps0_f[pidx],
                                                               ps1_f[pidx], true, c1, c2, is_pos);
                }
                out_off += ptd0_s;
              }
            }
          }
        } else {
          // Linear temporal blend (c1 * Old + c2 * New) packed as full box or hollow shell.
          for (int k = 0; k < ptd2; ++k) {
            const std::size_t kbase = static_cast<std::size_t>(ps2 + k) * pplane_s;
            const bool k_mid = hollow && (k >= il2 && k <= ih2);
            for (int j = 0; j < ptd1; ++j) {
              const std::size_t row =
                  kbase + static_cast<std::size_t>(ps1 + j) * pd0_s + static_cast<std::size_t>(ps0);
              enzo::RestrictPtr<const Real> r_old = pold + row;
              enzo::RestrictPtr<const Real> r_new = pnew + row;
              if (k_mid && j >= il1 && j <= ih1) {
                enzo::RestrictPtr<Real> r_dst_l = dst_f + out_off;
                for (int i = 0; i < il0; ++i) {
                  r_dst_l[i] = c1 * r_old[i] + c2 * r_new[i];
                }
                out_off += static_cast<std::size_t>(il0);
                enzo::RestrictPtr<Real> r_dst_r = dst_f + out_off;
                for (int i = 0; i < rcnt; ++i) {
                  const int ii = ih0 + 1 + i;
                  r_dst_r[i] = c1 * r_old[ii] + c2 * r_new[ii];
                }
                out_off += static_cast<std::size_t>(rcnt);
              } else {
                enzo::RestrictPtr<Real> r_dst = dst_f + out_off;
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int i = 0; i < ptd0; ++i) {
                  r_dst[i] = c1 * r_old[i] + c2 * r_new[i];
                }
                out_off += ptd0_s;
              }
            }
          }
        }
      }
    }
  }

  // Dispatch packed peer spans via /dev/shm P2P when within slot size, else MPI_Isend.
  for (const PeerSpan &ss : send_spans) {
    if (shm.can_fit_bytes(ss.count * sizeof(Real))) {
      shm.send_bytes(ss.peer, send_buf_ptr + ss.offset, ss.count * sizeof(Real));
    } else {
      enzo::mpi::isend_large(send_buf_ptr + ss.offset, ss.count, mpi_real, ss.peer, kTag,
                             MPI_COMM_WORLD, send_reqs);
    }
  }
}
#endif  // USE_MPI

// Runs field-sliced OpenMP shell-only prolongation (or general host temporary-buffer prolongation
// for 1D/2D, PPM5/WENOZ, or conservative host fallback), boundary dual-energy restore, and RT dirty
// flags.
void prolong_host_parent_boundary_items(const std::vector<RemoteParentItem> &items, Real *recv_base,
                                        bool is_remote, BoundaryFieldTarget target, int sbc_max_t) {
  const int n_it = static_cast<int>(items.size());
  if (n_it <= 0) {
    return;
  }
  const bool accel_mode = is_accel_target(target);
  if (accel_mode) {
    for (int idx = 0; idx < n_it; ++idx) {
      grid *child = items[static_cast<std::size_t>(idx)].child;
      if (child->GetAccelerationFieldHost(0) == nullptr) {
        child->AllocateAccelSlab(child->GetGridSize(), true);
      }
    }
  }

  // Check whether this batch can use the 3D non-conservative shell-only fast path.
  bool use_shell_fast_path = !(!accel_mode && ConservativeInterpolation != FALSE);
  if (use_shell_fast_path) {
    const RemoteParentItem &first = items[0];
    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int s2b[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    populate_target_fields_and_s2b_flags(first.child, target, 0, first.nbf, ft, s2b);
    use_shell_fast_path =
        check_subgrid_shell_eligible(first.child->GetGridRank(), first.nbf, target, ft, s2b);
  }
  if (!use_shell_fast_path) {
    for (int idx = 0; idx < n_it; ++idx) {
      const RemoteParentItem &it = items[static_cast<std::size_t>(idx)];
      int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      int s2b[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      populate_target_fields_and_s2b_flags(it.child, target, 0, it.nbf, ft, s2b);
      int densfield = -1;
      if (!accel_mode) {
        for (int f = 0; f < it.nbf; ++f) {
          if (ft[f] == Density) {
            densfield = f;
            break;
          }
        }
        if (densfield < 0) {
          ENZO_FAIL("No density field in prolong_host_parent_boundary_items!\n");
        }
      }
      Real *recv_ptr = is_remote ? (recv_base + it.buf_offset) : nullptr;
      int pdim[MAX_DIMENSION], pstart[MAX_DIMENSION], ptdim[MAX_DIMENSION];
      int ptstart[MAX_DIMENSION], ptend[MAX_DIMENSION], tdim[MAX_DIMENSION], ref[MAX_DIMENSION];
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        pdim[d] = is_remote ? it.ParentTempDim[d] : it.ParentDim[d];
        pstart[d] = is_remote ? 0 : it.ParentStartIndex[d];
        ptdim[d] = it.ParentTempDim[d];
        ptstart[d] = it.ParentTempStartIndex[d];
        ptend[d] = it.ParentTempEndIndex[d];
        tdim[d] = it.TempDim[d];
        ref[d] = it.Refinement[d];
      }
      require_host_residency_for_parent_interp(it.child, it.parent, recv_ptr, accel_mode);
      run_host_temp_prolongation_pipeline(
          it.child, it.parent, recv_ptr, target, pdim, pstart, ptdim, ptstart, ptend, tdim, ref,
          it.Offset, it.ParentTempSize, it.TempSize, it.WorkSize, densfield, it.nbf, ft, s2b,
          is_remote ? Real(0.0) : it.coef1, is_remote ? Real(1.0) : it.coef2,
          /*recv_is_preblended=*/is_remote);
      propagate_parent_rt_dirty_flags(it.child, it.parent, target, /*force_remote=*/is_remote);
    }
    return;
  }

  // Build field-chunked LPT-sorted prolongation tasks for balanced OpenMP execution.
  struct ProlongTask {
    int idx;
    int f0;
    int f1;
    bool full_grid;
    std::size_t work;
  };
  const bool split_f = (sbc_max_t > 1 && n_it < 2 * sbc_max_t);
  std::vector<ProlongTask> ptasks;
  ptasks.reserve(static_cast<std::size_t>(n_it) * (split_f ? 6 : 1));
  bool any_split = false;
  for (int idx = 0; idx < n_it; ++idx) {
    const RemoteParentItem &it = items[static_cast<std::size_t>(idx)];
    if (split_f && it.nbf > 2 && it.ParentTempSize >= 512) {
      any_split = true;
      const int target_chunks = enzo::max(2, (2 * sbc_max_t + n_it - 1) / n_it);
      const int chunk = enzo::max(1, (it.nbf + target_chunks - 1) / target_chunks);
      for (int fs = 0; fs < it.nbf; fs += chunk) {
        const int fe = enzo::min(fs + chunk, it.nbf);
        ptasks.push_back(
            {idx, fs, fe, false,
             static_cast<std::size_t>(it.ParentTempSize) * static_cast<std::size_t>(fe - fs)});
      }
    } else {
      ptasks.push_back({idx, 0, it.nbf, true, it.total_elems});
    }
  }
  if (ptasks.size() > 1) {
    std::sort(ptasks.begin(), ptasks.end(),
              [](const ProlongTask &a, const ProlongTask &b) { return a.work > b.work; });
  }
  // Execute shell-only prolongation tasks in parallel with exception guard.
  const int npt = static_cast<int>(ptasks.size());
  const ProlongTask *ptasks_ptr = ptasks.data();
  const RemoteParentItem *items_ptr = items.data();
  const int zero_ps[MAX_DIMENSION] = {0, 0, 0};

  enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (npt > 1) schedule(dynamic, 1)
#endif
  for (int ti = 0; ti < npt; ++ti) {
    const ProlongTask pt = ptasks_ptr[ti];
    const RemoteParentItem &it = items_ptr[pt.idx];
    exc_guard.run([&]() -> int {
      int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      int s2b[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      populate_target_fields_and_s2b_flags(it.child, target, pt.f0, pt.f1, ft, s2b);
      return run_interp_boundary_host_shell_only(
          it.child, it.parent, is_remote ? (recv_base + it.buf_offset) : nullptr,
          /*recv_is_preblended=*/is_remote, target, is_remote ? zero_ps : it.ParentStartIndex,
          it.ParentTempStartIndex, it.ParentTempEndIndex,
          is_remote ? it.ParentTempDim : it.ParentDim, it.Refinement, it.Offset, it.ParentTempSize,
          it.nbf, ft, s2b, is_remote ? Real(0.0) : it.coef1, is_remote ? Real(1.0) : it.coef2,
          is_remote ? true : it.same_time, /*inner_nt=*/1, pt.f0, pt.f1,
          /*do_restore_energy=*/pt.full_grid,
          (is_remote && it.use_hollow_shell) ? it.hollow_in_lo : nullptr,
          (is_remote && it.use_hollow_shell) ? it.hollow_in_hi : nullptr,
          (is_remote && it.use_hollow_shell) ? it.shell_elems : 0);
    });
  }
  if (exc_guard.check_or_rethrow() == FAIL) {
    ENZO_FAIL("Error in parallel InterpolateBoundaryFromParent (host batch).");
  }

  if (any_split && !accel_mode && DualEnergyFormalism) {
    enzo_omp::ParallelExceptionGuard de_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_it > 1) schedule(dynamic, 1)
#endif
    for (int idx = 0; idx < n_it; ++idx) {
      de_exc.run(
          [&]() -> int { return items_ptr[idx].child->RestoreEnergyConsistency(ONLY_BOUNDARY); });
    }
    if (de_exc.check_or_rethrow() == FAIL) {
      ENZO_FAIL("Error in grid->RestoreEnergyConsistency (host batch).");
    }
  }

  for (int idx = 0; idx < n_it; ++idx) {
    propagate_parent_rt_dirty_flags(items_ptr[idx].child, items_ptr[idx].parent, target,
                                    /*force_remote=*/is_remote);
  }
}

}  // namespace
#endif  // !defined(BITWISE_IDENTICALITY) && !defined(FORCE_MSG_PROGRESS)

bool ExchangeAndInterpolateParentBoundariesHost([[maybe_unused]] HierarchyEntry *Grids[],
                                                [[maybe_unused]] int NumberOfGrids,
                                                [[maybe_unused]] int level,
                                                [[maybe_unused]] BoundaryFieldTarget target) {
#if defined(BITWISE_IDENTICALITY) || defined(FORCE_MSG_PROGRESS)
  return false;
#else
  bool allow_hollow_shell = false;
  if (!can_exchange_parent_boundaries(Grids, NumberOfGrids, target, /*for_gpu=*/false,
                                      &allow_hollow_shell)) {
    return false;
  }

  std::vector<RemoteParentItem> local_items;
  std::vector<std::vector<RemoteParentItem>> send_by_peer;
  std::vector<std::vector<RemoteParentItem>> recv_by_peer;
  std::vector<int> send_peers;
  std::vector<int> recv_peers;
  partition_host_parent_boundary_items(Grids, NumberOfGrids, target, local_items, send_by_peer,
                                       recv_by_peer, send_peers, recv_peers, allow_hollow_shell);

  const int sbc_max_t = static_cast<int>(enzo_omp::max_threads());

#ifdef USE_MPI
  enzo::ScratchScope mpi_scratch;
  Real *parent_send_ptr = nullptr;
  Real *parent_recv_ptr = nullptr;
  std::vector<RemoteParentItem> flat_recvs;
  std::vector<MPI_Request> recv_reqs;
  std::vector<MPI_Request> send_reqs;
  std::vector<enzo::mpi::ShmP2PRecvSpan> shm_recvs;
  pack_and_post_remote_parent_slices_mpi(target, sbc_max_t, send_by_peer, recv_by_peer, send_peers,
                                         recv_peers, flat_recvs, mpi_scratch, parent_send_ptr,
                                         parent_recv_ptr, recv_reqs, send_reqs, shm_recvs);
#else
  for (int p : send_peers) {
    send_by_peer[static_cast<std::size_t>(p)].clear();
  }
  for (int p : recv_peers) {
    recv_by_peer[static_cast<std::size_t>(p)].clear();
  }
#endif  // USE_MPI

  // Overlap rank-local shell-only prolongation while remote parent slices are in flight.
  prolong_host_parent_boundary_items(local_items, nullptr, /*is_remote=*/false, target, sbc_max_t);

#ifdef USE_MPI
  // Wait on inbound receives first so remote prolongation overlaps outbound send drainage.
  if (!shm_recvs.empty()) {
    auto &shm = enzo::mpi::NodeShmP2PChannel::get(enzo::mpi::ShmP2PChannelId::kParentBoundary);
    shm.wait_and_copy_recvs(shm_recvs, parent_recv_ptr);
    shm_recvs.clear();
  }
  if (!recv_reqs.empty()) {
    MPI_Waitall(static_cast<int>(recv_reqs.size()), recv_reqs.data(), MPI_STATUSES_IGNORE);
  }
  prolong_host_parent_boundary_items(flat_recvs, parent_recv_ptr, /*is_remote=*/true, target,
                                     sbc_max_t);
  if (!send_reqs.empty()) {
    MPI_Waitall(static_cast<int>(send_reqs.size()), send_reqs.data(), MPI_STATUSES_IGNORE);
  }
#endif  // USE_MPI

  return true;
#endif
}

// GPU-resident coalesced cross-rank parent-boundary exchange and prolongation.
// Reuses RemoteParentItem and partition_host_parent_boundary_items, packs and
// time-blends outgoing parent sub-boxes on GPU, overlaps local prolongation with
// MPI on kParentBoundary, and prolongs received device slices in one batch.
bool ExchangeAndInterpolateParentBoundariesDevice([[maybe_unused]] HierarchyEntry *Grids[],
                                                  [[maybe_unused]] int NumberOfGrids,
                                                  [[maybe_unused]] int level,
                                                  [[maybe_unused]] BoundaryFieldTarget target) {
#if defined(BITWISE_IDENTICALITY) || defined(FORCE_MSG_PROGRESS)
  return false;
#else
  if (!can_exchange_parent_boundaries(Grids, NumberOfGrids, target, /*for_gpu=*/true)) {
    return false;
  }

  std::vector<RemoteParentItem> local_items;
  std::vector<std::vector<RemoteParentItem>> send_by_peer;
  std::vector<std::vector<RemoteParentItem>> recv_by_peer;
  std::vector<int> send_peers;
  std::vector<int> recv_peers;
  partition_host_parent_boundary_items(Grids, NumberOfGrids, target, local_items, send_by_peer,
                                       recv_by_peer, send_peers, recv_peers,
                                       /*allow_hollow_shell=*/false);

  std::vector<int> local_grids;
  local_grids.reserve(local_items.size());
  // Collect grid indices whose parent and child are both owned by MyProcessorNumber.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
        Grids[g1]->ParentGrid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      local_grids.push_back(g1);
    }
  }

  // Fast-path when no remote parent/child pairs exist: run local GPU batch directly.
  if (send_peers.empty() && recv_peers.empty()) {
    if (!local_grids.empty()) {
      if (grid::InterpolateBoundaryFromParentBatch(
              Grids, local_grids.data(), static_cast<int>(local_grids.size()), target) == FAIL) {
        ENZO_FAIL("Error in grid::InterpolateBoundaryFromParentBatch.");
      }
    }
    return true;
  }

#ifdef USE_MPI
  const bool accel_mode = is_accel_target(target);
  std::sort(send_peers.begin(), send_peers.end());
  std::sort(recv_peers.begin(), recv_peers.end());

  struct ParentPackDesc {
    const Real *d_pnew = nullptr;
    const Real *d_pold = nullptr;
    const Real *d_ps0 = nullptr;
    const Real *d_ps1 = nullptr;
    int pnew_stride = 0;
    int pold_stride = 0;
    int ps_stride = 0;
    int pd0 = 1, pd1 = 1;
    int ps0 = 0, ps1 = 0, ps2 = 0;
    int ptd0 = 1, ptd1 = 1, ptd2 = 1;
    int ptplane = 1;
    int ptsz = 1;
    int nbf = 0;
    Real coef1 = Real(0.0);
    Real coef2 = Real(1.0);
    std::uint64_t pos_field_mask0 = 0u;
    std::uint64_t pos_field_mask1 = 0u;
    std::size_t buf_offset = 0;
  };
  struct PeerSpan {
    int peer = 0;
    std::size_t offset = 0;
    std::size_t count = 0;
  };

  // Flatten sorted peer buckets into contiguous `PeerSpan` offsets and allocate slab pairs.
  std::vector<PeerSpan> send_spans;
  std::vector<RemoteParentItem> flat_sends;
  std::size_t total_send_elems = 0;
  for (int p : send_peers) {
    const std::size_t p_off = total_send_elems;
    for (RemoteParentItem &it : send_by_peer[static_cast<std::size_t>(p)]) {
      it.buf_offset = total_send_elems;
      total_send_elems += it.total_elems;
      flat_sends.push_back(it);
    }
    send_spans.push_back({p, p_off, total_send_elems - p_off});
  }

  // Compute incoming peer spans and allocate paired host/device MPI staging slabs.
  std::vector<PeerSpan> recv_spans;
  std::vector<RemoteParentItem> flat_recvs;
  std::size_t total_recv_elems = 0;
  for (int p : recv_peers) {
    const std::size_t p_off = total_recv_elems;
    for (RemoteParentItem &it : recv_by_peer[static_cast<std::size_t>(p)]) {
      it.buf_offset = total_recv_elems;
      total_recv_elems += it.total_elems;
      flat_recvs.push_back(it);
    }
    recv_spans.push_back({p, p_off, total_recv_elems - p_off});
  }

  const enzo::target::FieldGroupIndex xfer_grp =
      accel_mode ? enzo::target::FieldGroupIndex::kAccel : enzo::target::FieldGroupIndex::kBaryons;
  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send_elems, /*on_dev=*/true);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv_elems, /*on_dev=*/true);

  std::vector<MPI_Request> recv_reqs;
  std::vector<MPI_Request> send_reqs;
  recv_reqs.reserve(recv_spans.size());
  send_reqs.reserve(send_spans.size());
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  constexpr int kTag = enzo::mpi::Tag::kParentBoundary;

  // Step 1: Pre-post non-blocking receives before GPU pack+D2H.
  for (const PeerSpan &rs : recv_spans) {
    enzo::mpi::irecv_large(recv_slab.mpi_ptr() + rs.offset, rs.count, mpi_real, rs.peer, kTag,
                           MPI_COMM_WORLD, recv_reqs);
  }

  // Step 2: GPU-pack and time-blend outgoing parent sub-boxes, D2H once, and send.
  if (!flat_sends.empty()) {
    std::vector<ParentPackDesc> h_descs;
    h_descs.reserve(flat_sends.size());
    grid *prev_parent = nullptr;
    std::uint32_t prev_pmask = 0;

    // Resolve device parent slabs (with memoized residency) and build flat `ParentPackDesc` list.
    for (const RemoteParentItem &it : flat_sends) {
      grid *parent = it.parent;
      const Real *d_pnew = nullptr;
      const Real *d_pold = nullptr;
      int pnew_stride = 0;
      int pold_stride = 0;
      Real c1 = it.coef1;
      Real c2 = it.coef2;

      if (accel_mode) {
        const bool has_old_acc = (parent->GetOldAccelerationFieldHost(0) != nullptr);
        const std::uint32_t pmask = (it.same_time || !has_old_acc)
                                        ? enzo::target::kAccel
                                        : (enzo::target::kAccel | enzo::target::kOldAccel);
        if (parent != prev_parent || pmask != prev_pmask) {
          parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
          prev_parent = parent;
          prev_pmask = pmask;
        }
        d_pnew = parent->GetDeviceAccelSlab();
        pnew_stride = parent->GetAccelFieldStride();
        d_pold = (it.same_time || !has_old_acc) ? d_pnew : parent->GetDeviceOldAccelSlab();
        pold_stride =
            (it.same_time || !has_old_acc) ? pnew_stride : parent->GetOldAccelFieldStride();
      } else {
        const std::uint32_t pmask = it.same_time
                                        ? enzo::target::kBaryons
                                        : (enzo::target::kBaryons | enzo::target::kOldBaryons);
        if (parent != prev_parent || pmask != prev_pmask) {
          parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
          prev_parent = parent;
          prev_pmask = pmask;
        }
        d_pnew = parent->GetDeviceBaryonSlab();
        pnew_stride = parent->GetBaryonFieldStride();
        d_pold = it.same_time ? d_pnew : parent->GetDeviceOldBaryonSlab();
        pold_stride = it.same_time ? pnew_stride : parent->GetOldBaryonFieldStride();
      }
      if (d_pold == nullptr || d_pold == d_pnew) {
        d_pold = d_pnew;
        pold_stride = pnew_stride;
        c1 = Real(0.0);
        c2 = Real(1.0);
      }

      // Populate sub-box geometry, temporal weights, and destination offset in `send_slab`.
      ParentPackDesc pd{};
      pd.d_pnew = d_pnew;
      pd.d_pold = d_pold;
      pd.pnew_stride = pnew_stride;
      pd.pold_stride = pold_stride;
      if (!accel_mode && !it.same_time && HighOrderParams.amr_high_order_time_interp != 0 &&
          parent->HasValidDenseOutputSlopes() && c1 > Real(0.0) && c2 > Real(0.0)) {
        parent->EnsureDenseOutputSlopesOnDevice();
        pd.d_ps0 = parent->GetDeviceDenseOutputSlope0();
        pd.d_ps1 = parent->GetDeviceDenseOutputSlope1();
        pd.ps_stride = parent->GetDenseOutputSlopeStride();
        std::uint64_t pmask_bits0 = 0u;
        std::uint64_t pmask_bits1 = 0u;
        for (int ff = 0; ff < it.nbf && ff < 128; ++ff) {
          if (enzo::prolong::is_positive_baryon_field_type(
                  static_cast<int>(parent->GetBoundaryTargetFieldType(target, ff)))) {
            if (ff < 64) {
              pmask_bits0 |= (std::uint64_t(1) << static_cast<unsigned>(ff));
            } else {
              pmask_bits1 |= (std::uint64_t(1) << static_cast<unsigned>(ff - 64));
            }
          }
        }
        pd.pos_field_mask0 = pmask_bits0;
        pd.pos_field_mask1 = pmask_bits1;
      }
      pd.pd0 = it.ParentDim[0];
      pd.pd1 = it.ParentDim[1];
      pd.ps0 = it.ParentStartIndex[0];
      pd.ps1 = it.ParentStartIndex[1];
      pd.ps2 = it.ParentStartIndex[2];
      pd.ptd0 = it.ParentTempDim[0];
      pd.ptd1 = it.ParentTempDim[1];
      pd.ptd2 = it.ParentTempDim[2];
      pd.ptplane = it.ParentTempDim[0] * it.ParentTempDim[1];
      pd.ptsz = it.ParentTempSize;
      pd.nbf = it.nbf;
      pd.coef1 = c1;
      pd.coef2 = c2;
      pd.buf_offset = it.buf_offset;
      h_descs.push_back(pd);
    }

    // Stage pack descriptors + tile offsets and launch fused GPU pack/time-blend kernel.
    const auto h_toffs = enzo::batch::build_tile_offsets(
        h_descs.size(),
        [&](std::size_t idx) {
          return static_cast<std::int64_t>(h_descs[idx].nbf) *
                 static_cast<std::int64_t>(h_descs[idx].ptsz);
        },
        256);

    if (h_toffs.back() > 0) {
      enzo::staging::StagingPack pack;
      const auto s_descs = pack.reserve<ParentPackDesc>(h_descs);
      const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
      pack.allocate();
      pack.copy_in(s_descs, h_descs);
      pack.copy_in(s_toffs, h_toffs);
      pack.upload(level, enzo::target::FieldGroupIndex::kCount);

      const ParentPackDesc *d_descs = pack.device_ptr(s_descs);
      const std::int32_t *d_toffs = pack.device_ptr(s_toffs);
      Real *d_send = send_slab.device_ptr();

      // Launch 256-thread tiled pack kernel writing pre-blended parent slices into `d_send`.
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, h_descs.size(), h_toffs.back(), [=](std::int32_t item_idx, std::int32_t lin) {
            const ParentPackDesc pd = d_descs[item_idx];
            const int ptsz = pd.ptsz;
            if (lin >= pd.nbf * ptsz) {
              return;
            }
            const int f = lin / ptsz;
            const int cell = lin - f * ptsz;
            const int k = cell / pd.ptplane;
            const int rem = cell - k * pd.ptplane;
            const int j = rem / pd.ptd0;
            const int i = rem - j * pd.ptd0;
            Real val = Real(0.0);
            if (pd.d_pnew != nullptr) {
              const std::size_t p_idx =
                  enzo::geo::grid_offset_3d(pd.ps0 + i, pd.ps1 + j, pd.ps2 + k, pd.pd0, pd.pd1);
              const Real vnew =
                  pd.d_pnew[static_cast<std::size_t>(f) * static_cast<std::size_t>(pd.pnew_stride) +
                            p_idx];
              if (pd.coef1 == Real(0.0)) {
                val = vnew;
              } else {
                // Blend parent cell temporally on GPU (cubic Hermite when slopes are valid).
                const Real vold = pd.d_pold[static_cast<std::size_t>(f) *
                                                static_cast<std::size_t>(pd.pold_stride) +
                                            p_idx];
                const bool has_sl =
                    (pd.d_ps0 != nullptr && pd.d_ps1 != nullptr && pd.ps_stride > 0);
                const Real s0 = has_sl ? pd.d_ps0[static_cast<std::size_t>(f) *
                                                      static_cast<std::size_t>(pd.ps_stride) +
                                                  p_idx]
                                       : Real(0.0);
                const Real s1 = has_sl ? pd.d_ps1[static_cast<std::size_t>(f) *
                                                      static_cast<std::size_t>(pd.ps_stride) +
                                                  p_idx]
                                       : Real(0.0);
                const bool is_pos =
                    (f < 64)
                        ? (((pd.pos_field_mask0 >> static_cast<unsigned>(f)) & std::uint64_t(1)) !=
                           0u)
                        : ((f < 128) && (((pd.pos_field_mask1 >> static_cast<unsigned>(f - 64)) &
                                          std::uint64_t(1)) != 0u));
                val = enzo::prolong::eval_temporal_parent_cell(vold, vnew, s0, s1, has_sl, pd.coef1,
                                                               pd.coef2, is_pos);
              }
            }
            d_send[pd.buf_offset + static_cast<std::size_t>(lin)] = val;
          });
    }

    send_slab.sync_d2h(level, xfer_grp);
    // Post non-blocking MPI sends for each packed peer span from the GPU staging slab.
    for (const PeerSpan &ss : send_spans) {
      enzo::mpi::isend_large(send_slab.mpi_ptr() + ss.offset, ss.count, mpi_real, ss.peer, kTag,
                             MPI_COMM_WORLD, send_reqs);
    }
  }

  // Step 3: Overlap rank-local GPU prolongation while MPI transfers are in flight.
  if (!local_grids.empty()) {
    if (grid::InterpolateBoundaryFromParentBatch(
            Grids, local_grids.data(), static_cast<int>(local_grids.size()), target) == FAIL) {
      ENZO_FAIL("Error in grid::InterpolateBoundaryFromParentBatch (local overlap).");
    }
  }

  // Step 4: Wait on inbound receives first, upload and prolong overlapped with send drain.
  if (!recv_reqs.empty()) {
    MPI_Waitall(static_cast<int>(recv_reqs.size()), recv_reqs.data(), MPI_STATUSES_IGNORE);
  }
  if (!flat_recvs.empty()) {
    recv_slab.sync_h2d(level, xfer_grp);
    std::vector<InterpPrepInput> remote_preps;
    remote_preps.reserve(flat_recvs.size());
    int cached_dens_f = -1;
    Real *d_recv_base = recv_slab.device_ptr();

    for (const RemoteParentItem &it : flat_recvs) {
      grid *child = it.child;
      InterpPrepInput prep{};
      prep.child = child;
      prep.parent = it.parent;
      prep.direct_recv_buf = nullptr;
      prep.direct_recv_device_buf = d_recv_base + it.buf_offset;
      prep.preblended_recv = true;
      prep.target = target;
      prep.nbf = it.nbf;
      prep.ParentTempSize = it.ParentTempSize;
      prep.WorkSize = it.ParentTempSize;
      prep.coef1 = Real(0.0);
      prep.coef2 = Real(1.0);
      for (int d = 0; d < 3; ++d) {
        prep.ParentStartIndex[d] = 0;
        prep.ParentTempStartIndex[d] = it.ParentTempStartIndex[d];
        prep.ParentTempEndIndex[d] = it.ParentTempEndIndex[d];
        prep.ParentTempDim[d] = it.ParentTempDim[d];
        prep.ParentDim[d] = it.ParentTempDim[d];
        prep.Refinement[d] = it.Refinement[d];
        prep.Offset[d] = it.Offset[d];
      }
      // Resolve density field index (memoized across uniform-field grids) and field flags.
      if (!accel_mode) {
        if (cached_dens_f >= 0 && cached_dens_f < child->ReturnNumberOfBaryonFields() &&
            child->GetBoundaryTargetFieldType(target, cached_dens_f) == Density) {
          prep.densfield = cached_dens_f;
        } else {
          int df = -1;
          for (int f = 0; f < it.nbf; ++f) {
            if (child->GetBoundaryTargetFieldType(target, f) == Density) {
              df = f;
              break;
            }
          }
          if (df < 0) {
            ENZO_FAIL("No density field in ExchangeAndInterpolateParentBoundariesDevice!\n");
          }
          prep.densfield = df;
          cached_dens_f = df;
        }
      }
      populate_target_fields_and_s2b_flags(child, target, 0, it.nbf, prep.FieldTypes,
                                           prep.SecondOrderBFlag);
      for (int f = 0; f < it.nbf; ++f) {
        prep.has_new[f] = 1;
        prep.has_old[f] = 1;
      }
      remote_preps.push_back(prep);
    }

    if (run_interp_boundary_batch_gpu(remote_preps.data(), static_cast<int>(remote_preps.size())) ==
        FAIL) {
      ENZO_FAIL("Error in run_interp_boundary_batch_gpu (remote parent batch).");
    }
  }
  if (!send_reqs.empty()) {
    MPI_Waitall(static_cast<int>(send_reqs.size()), send_reqs.data(), MPI_STATUSES_IGNORE);
  }
#endif  // USE_MPI

  return true;
#endif
}

}  // namespace enzo::amr
