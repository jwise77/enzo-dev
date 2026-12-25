/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY MASS)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <optional>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "fortran.def"
#include "phys_constants.h"

int FindField(int f, int farray[], int n);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int IdentifyNewSubgridsBySignature(std::vector<ProtoSubgrid *> &SubgridList, int &NumberOfSubgrids);

int grid::FlagCellsToBeRefinedByMass(int level, int method, int RestrictFlag) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* error check */

  int ThisFlaggingMethod = CellFlaggingMethod[method];

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  /* compute size */

  int i, size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Compute the ModifiedMinimumMass */

  Real ModifiedMinimumMassForRefinement =
      MinimumMassForRefinement[method] *
      enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[method]);
  if (ProblemType == 28)
    ModifiedMinimumMassForRefinement = 0;

  /* Direct device fast path for Method 2 (baryon mass) when MassFlaggingField is omitted. */
  if (enzo::target::gpu_active() && !enzo_omp::in_parallel() && ThisFlaggingMethod == 2 &&
      MassFlaggingField == NULL && NumberOfBaryonFields > 0) {
    const int DensField = FindField(Density, FieldType, NumberOfBaryonFields);
    if (DensField < 0) {
      ENZO_FAIL("Cannot find density.\n");
    }
    Real CellVolume = Real(1.0);
    for (int dim = 0; dim < GridRank; dim++)
      CellVolume *= static_cast<Real>(CellWidth[dim][0]);

    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
    const Real *d_rho =
        this->GetDeviceBaryonSlab() + static_cast<std::size_t>(DensField) *
                                          static_cast<std::size_t>(this->GetBaryonFieldStride());
    int *d_flag = this->GetDeviceFlaggingField();
    const Real thresh = ModifiedMinimumMassForRefinement;
    const bool restrict_flag = (RestrictFlag != 0);
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    const int NumberOfFlaggedCells =
        enzo::exec::parallel_reduce_sum<int>(size, int(0), pol, [=](int idx) -> int {
          const bool over = (d_rho[idx] * CellVolume > thresh);
          if (restrict_flag) {
            d_flag[idx] = (over && (d_flag[idx] > 0)) ? 1 : 0;
          } else if (over) {
            d_flag[idx] += 1;
          }
          return (d_flag[idx] > 0) ? int(1) : int(0);
        });
    return NumberOfFlaggedCells;
  }

  if (MassFlaggingField == NULL && ThisFlaggingMethod == 2) {
    enzo::print(stderr, "Mass Flagging Field is undefined.\n");
    return -1;
  }

  if (ParticleMassFlaggingField == NULL && ThisFlaggingMethod == 4) {
    enzo::print(stderr, "Mass Flagging Field is undefined.\n");
    return -1;
  }

  if (enzo::target::gpu_active()) {
    this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
  }

  /* Flag points */

  Real *ffield;
  if (ThisFlaggingMethod == 2)
    ffield = MassFlaggingField;
  else if (ThisFlaggingMethod == 4)
    ffield = ParticleMassFlaggingField;
  else {
    ENZO_VFAIL("Unrecognized mass refinement flagging method ({})\n", method)
  }

  /* If RestrictFlag is true, then cells will only be flagged if they
     are flagged by mass.  This happens when using must-refine
     particles and must happen after all of the other flagging
     methods. */

  if (RestrictFlag) {
    for (i = 0; i < size; i++)
      FlaggingField[i] =
          ((ffield[i] > ModifiedMinimumMassForRefinement) && (FlaggingField[i] > 0)) ? 1 : 0;
  } else {
    for (i = 0; i < size; i++)
      FlaggingField[i] += (ffield[i] > ModifiedMinimumMassForRefinement) ? 1 : 0;
  }

  /* Count number of flagged Cells. */

  int NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i] > 0)
      NumberOfFlaggedCells++;

  /* remove MassFlaggingField. */

  if (ThisFlaggingMethod == 2) {
    delete[] MassFlaggingField;
    MassFlaggingField = NULL;
  } else if (ThisFlaggingMethod == 4) {
    delete[] ParticleMassFlaggingField;
    ParticleMassFlaggingField = NULL;
  }

  return NumberOfFlaggedCells;
}

namespace {

ENZO_BEGIN_DECLARE_TARGET

constexpr int kMaxGpuStaticBoxes = 8;
constexpr int kMaxTeamSigInts = 1536;
constexpr int kMaxGpuSubtreeSigInts = 128;
constexpr int kMaxGpuSubtreeAxisDim = 64;
constexpr int kMaxGpuSubtreeNodes = 16;

struct GpuProtoBoxDesc {
  std::size_t act_off = 0;
  int p_nx = 1;
  int p_aplane = 1;
  int lo0 = 0, lo1 = 0, lo2 = 0;
  int dim0 = 1, dim1 = 1, dim2 = 1;
  int sig_off0 = 0, sig_off1 = 0, sig_off2 = 0;
  int num_teams = 1;
};

struct GpuSubtreeNode {
  std::size_t act_off = 0;
  int p_nx = 1;
  int p_aplane = 1;
  int parent_k = 0;
  int lo[3] = {0, 0, 0};
  int dim[3] = {1, 1, 1};
  int start_idx[3] = {0, 0, 0};
  int end_idx[3] = {0, 0, 0};
  FLOAT left[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
  FLOAT right[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
};

struct GpuSubtreeParams {
  Real min_edge_cubed = Real(1);
  Real min_efficiency = Real(0.2);
  Real critical_grid_ratio = Real(3.0);
  int half_max_dir = 1024;
  int max_subgrid_size = 2000;
  int num_procs = 1;
  int min_subgrid_edge = 4;
};

struct HostSplitNode {
  int parent_k = 0;
  int lo[3] = {0, 0, 0};
  int dim[3] = {1, 1, 1};
  int start_idx[3] = {0, 0, 0};
  int end_idx[3] = {0, 0, 0};
  FLOAT left[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
  FLOAT right[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
  int first_child = -1;
  int num_children = 0;
};

inline void proto_box_sig_lookup_team(int team_id, const GpuProtoBoxDesc *d_boxes,
                                      const std::int32_t *d_team_offs, int num_boxes,
                                      GpuProtoBoxDesc &bd_out, int &local_team_out) noexcept {
  int lo = 0;
  int hi = num_boxes;
  while (lo + 1 < hi) {
    const int mid = lo + ((hi - lo) >> 1);
    if (d_team_offs[mid] <= team_id) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  bd_out = d_boxes[lo];
  local_team_out = team_id - d_team_offs[lo];
}

inline void proto_box_sig_thread_accumulate(int tid, int nthr, const std::uint8_t *d_act,
                                            const GpuProtoBoxDesc &bd, int local_team, int *sx,
                                            int *sy, int *sz) noexcept {
  const int n_rows = bd.dim1 * bd.dim2;
  const int row_beg =
      static_cast<int>((static_cast<std::int64_t>(n_rows) * local_team) / bd.num_teams);
  const int row_end =
      static_cast<int>((static_cast<std::int64_t>(n_rows) * (local_team + 1)) / bd.num_teams);
  const std::uint8_t *const act_base = d_act + bd.act_off + static_cast<std::size_t>(bd.lo0);
#if defined(__NVPTX__)
  const int warp_id = tid >> 5;
  const int lane = tid & 31;
  const int num_warps = nthr >> 5;
  for (int row = row_beg + warp_id; row < row_end; row += num_warps) {
    const int dz = row / bd.dim1;
    const int dy = row - dz * bd.dim1;
    const std::uint8_t *const row_ptr =
        act_base + static_cast<std::size_t>(bd.lo2 + dz) * static_cast<std::size_t>(bd.p_aplane) +
        static_cast<std::size_t>(bd.lo1 + dy) * static_cast<std::size_t>(bd.p_nx);
    int row_sum = 0;
    for (int dx = lane; dx < bd.dim0; dx += 32) {
      if (row_ptr[dx] != 0) {
        row_sum += 1;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        sx[dx] += 1;
      }
    }
    for (int off = 16; off > 0; off >>= 1) {
      row_sum += __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, row_sum, off, 31);
    }
    if (lane == 0 && row_sum > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      sy[dy] += row_sum;
#ifdef _OPENMP
#pragma omp atomic update
#endif
      sz[dz] += row_sum;
    }
  }
#else
  for (int row = row_beg + tid; row < row_end; row += nthr) {
    const int dz = row / bd.dim1;
    const int dy = row - dz * bd.dim1;
    const std::uint8_t *const row_ptr =
        act_base + static_cast<std::size_t>(bd.lo2 + dz) * static_cast<std::size_t>(bd.p_aplane) +
        static_cast<std::size_t>(bd.lo1 + dy) * static_cast<std::size_t>(bd.p_nx);
    int row_sum = 0;
    for (int dx = 0; dx < bd.dim0; ++dx) {
      if (row_ptr[dx] != 0) {
        row_sum += 1;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        sx[dx] += 1;
      }
    }
    if (row_sum > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      sy[dy] += row_sum;
#ifdef _OPENMP
#pragma omp atomic update
#endif
      sz[dz] += row_sum;
    }
  }
#endif
}

inline void proto_box_sig_thread_flush(int tid, int nthr, const GpuProtoBoxDesc &bd,
                                       const int *sx, const int *sy, const int *sz,
                                       int *d_sigs) noexcept {
  if (bd.num_teams == 1) {
    for (int t = tid; t < bd.dim0; t += nthr) {
      d_sigs[bd.sig_off0 + t] = sx[t];
    }
    for (int t = tid; t < bd.dim1; t += nthr) {
      d_sigs[bd.sig_off1 + t] = sy[t];
    }
    for (int t = tid; t < bd.dim2; t += nthr) {
      d_sigs[bd.sig_off2 + t] = sz[t];
    }
  } else {
    for (int t = tid; t < bd.dim0; t += nthr) {
      const int v = sx[t];
      if (v != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sigs[bd.sig_off0 + t] += v;
      }
    }
    for (int t = tid; t < bd.dim1; t += nthr) {
      const int v = sy[t];
      if (v != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sigs[bd.sig_off1 + t] += v;
      }
    }
    for (int t = tid; t < bd.dim2; t += nthr) {
      const int v = sz[t];
      if (v != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sigs[bd.sig_off2 + t] += v;
      }
    }
  }
}

inline GpuSubtreeNode make_gpu_split_child(const GpuSubtreeNode &src, int sdim, int gstart,
                                           int gend) noexcept {
  GpuSubtreeNode ch = src;
  const FLOAT cw = (src.right[sdim] - src.left[sdim]) / static_cast<FLOAT>(src.dim[sdim]);
  ch.dim[sdim] = gend - gstart + 1;
  ch.left[sdim] = src.left[sdim] + static_cast<FLOAT>(gstart - src.start_idx[sdim]) * cw;
  ch.right[sdim] = ch.left[sdim] + static_cast<FLOAT>(ch.dim[sdim]) * cw;
  ch.lo[sdim] = src.lo[sdim] + (gstart - src.start_idx[sdim]);
  ch.start_idx[sdim] = gstart;
  ch.end_idx[sdim] = gend;
  return ch;
}

inline int gpu_subtree_split_step(GpuSubtreeNode *q_base, int qi, int &q_size, int &overflow,
                                  const int *s_sig, int *d2_scratch,
                                  const GpuSubtreeParams &prm) noexcept {
  GpuSubtreeNode u = q_base[qi];
  const int *sig_ptr[3] = {s_sig, s_sig + u.dim[0], s_sig + u.dim[0] + u.dim[1]};

  bool move_flag = false;
  int start_new[3] = {0, 0, 0};
  int end_new[3] = {0, 0, 0};
  int first_nz[3] = {0, 0, 0};
  for (int d = 0; d < 3; ++d) {
    const int *sd = sig_ptr[d];
    int i0 = 0;
    while (i0 < u.dim[d] && sd[i0] == 0) {
      ++i0;
    }
    if (i0 == u.dim[d]) {
      overflow = 1;
      return 1;
    }
    int i1 = u.dim[d] - 1;
    while (i1 >= 0 && sd[i1] == 0) {
      --i1;
    }
    if (i0 != 0 || i1 != u.dim[d] - 1) {
      move_flag = true;
    }
    first_nz[d] = i0;
    start_new[d] = i0 + u.start_idx[d];
    end_new[d] = i1 + u.start_idx[d];
  }
  if (move_flag) {
    for (int d = 0; d < 3; ++d) {
      const int new_dim = end_new[d] - start_new[d] + 1;
      const FLOAT cw = (u.right[d] - u.left[d]) / static_cast<FLOAT>(u.dim[d]);
      u.dim[d] = new_dim;
      u.left[d] = u.left[d] + static_cast<FLOAT>(start_new[d] - u.start_idx[d]) * cw;
      u.right[d] = u.left[d] + static_cast<FLOAT>(u.dim[d]) * cw;
      sig_ptr[d] += first_nz[d];
      u.lo[d] += first_nz[d];
      u.start_idx[d] = start_new[d];
      u.end_idx[d] = end_new[d];
    }
  }

  int num_flagged = 0;
  for (int i = 0; i < u.dim[0]; ++i) {
    num_flagged += sig_ptr[0][i];
  }
  int size = 1;
  bool too_wide = false;
  for (int d = 0; d < 3; ++d) {
    size *= u.dim[d];
    if (u.dim[d] >= prm.half_max_dir) {
      too_wide = true;
    }
  }
  bool acceptable = false;
  if (!too_wide) {
    const Real efficiency = static_cast<Real>(num_flagged) / static_cast<Real>(size);
    if (static_cast<Real>(size) <= prm.min_edge_cubed) {
      acceptable = true;
    } else if (size > prm.max_subgrid_size && prm.num_procs > 1) {
      acceptable = false;
    } else if (efficiency > prm.min_efficiency) {
      acceptable = true;
    }
  }
  if (acceptable) {
    q_base[qi] = u;
    return 1;
  }

  int temp_dim[3] = {u.dim[0], u.dim[1], u.dim[2]};
  int order[3] = {0, 1, 2};
  for (int pass = 0; pass < 2; ++pass) {
    for (int d = 0; d < 2; ++d) {
      if (temp_dim[d] < temp_dim[d + 1]) {
        const int td = temp_dim[d];
        temp_dim[d] = temp_dim[d + 1];
        temp_dim[d + 1] = td;
        const int to = order[d];
        order[d] = order[d + 1];
        order[d + 1] = to;
      }
    }
  }

  int zr_s[96];
  int zr_e[96];
  int n_zr = 0;
  int split_zero_dim = -1;
  for (int oi = 0; oi < 3; ++oi) {
    const int dim = order[oi];
    const int *sd = sig_ptr[dim];
    const int dlen = u.dim[dim];
    n_zr = 0;
    int idx = 0;
    while (idx < dlen) {
      if (sd[idx] != 0) {
        const int r_start = u.start_idx[dim] + idx;
        while (idx < dlen && sd[idx] != 0) {
          ++idx;
        }
        if (n_zr < 96) {
          zr_s[n_zr] = r_start;
          zr_e[n_zr] = u.start_idx[dim] + idx - 1;
        }
        ++n_zr;
      }
      ++idx;
    }
    if (n_zr > 1) {
      split_zero_dim = dim;
      break;
    }
  }

  if (split_zero_dim >= 0) {
    if (n_zr > 96 || q_size + (n_zr - 1) > kMaxGpuSubtreeNodes) {
      overflow = 1;
      return 1;
    }
    for (int j = 1; j < n_zr; ++j) {
      q_base[q_size++] = make_gpu_split_child(u, split_zero_dim, zr_s[j], zr_e[j]);
    }
    q_base[qi] = make_gpu_split_child(u, split_zero_dim, zr_s[0], zr_e[0]);
    return 0;
  }

  const int dim_long = order[0];
  const int dim_short = order[2];
  int strongest_dim = -1;
  int split_ends[6][2] = {};

  if (static_cast<Real>(u.dim[dim_long]) / static_cast<Real>(u.dim[dim_short]) >
      prm.critical_grid_ratio) {
    strongest_dim = dim_long;
    const int center = (u.dim[dim_long] - 1) / 2;
    split_ends[dim_long * 2][0] = u.start_idx[dim_long];
    split_ends[dim_long * 2][1] = u.start_idx[dim_long] + center;
    split_ends[dim_long * 2 + 1][0] =
        enzo::min(split_ends[dim_long * 2][1] + 1, u.end_idx[dim_long]);
    split_ends[dim_long * 2 + 1][1] = u.end_idx[dim_long];
  } else {
    const int dim = order[0];
    if (u.dim[dim] > kMaxGpuSubtreeAxisDim) {
      overflow = 1;
      return 1;
    }
    int zc_strength = 0;
    const int center = (u.dim[dim] - 1) / 2;
    int zc_pos = center;
    split_ends[dim * 2][0] = u.start_idx[dim];
    split_ends[dim * 2 + 1][1] = u.end_idx[dim];
    if (u.dim[dim] < 4) {
      split_ends[dim * 2][1] = u.start_idx[dim] + center;
      split_ends[dim * 2 + 1][0] = enzo::min(split_ends[dim * 2][1] + 1, u.end_idx[dim]);
    } else {
      const int *sd = sig_ptr[dim];
      for (int i = 1; i < u.dim[dim] - 1; ++i) {
        d2_scratch[i] = sd[i - 1] - 2 * sd[i] + sd[i + 1];
      }
      for (int i = 1; i < u.dim[dim] - 2; ++i) {
        const int a = d2_scratch[i];
        const int b = d2_scratch[i + 1];
        if (static_cast<std::int64_t>(a) * static_cast<std::int64_t>(b) <= 0) {
          const int strength = enzo::abs(a - b);
          if (strength > zc_strength ||
              (strength == zc_strength && enzo::abs(center - i) < enzo::abs(center - zc_pos))) {
            zc_strength = strength;
            zc_pos = i;
          }
        }
      }
      split_ends[dim * 2][1] = split_ends[dim * 2][0] + zc_pos;
      split_ends[dim * 2 + 1][0] = split_ends[dim * 2][0] + zc_pos + 1;
    }
    const int min_new_w = enzo::min(split_ends[dim * 2][1] - split_ends[dim * 2][0],
                                    split_ends[dim * 2 + 1][1] - split_ends[dim * 2 + 1][0]);
    if (zc_strength > -1 && min_new_w > prm.min_subgrid_edge) {
      strongest_dim = dim;
    }
    if (strongest_dim < 0 &&
        static_cast<Real>(u.dim[dim_long]) / static_cast<Real>(u.dim[dim_short]) > Real(0.0)) {
      strongest_dim = dim_long;
      const int c2 = (u.dim[dim_long] - 1) / 2;
      split_ends[dim_long * 2][0] = u.start_idx[dim_long];
      split_ends[dim_long * 2][1] = u.start_idx[dim_long] + c2;
      split_ends[dim_long * 2 + 1][0] =
          enzo::min(split_ends[dim_long * 2][1] + 1, u.end_idx[dim_long]);
      split_ends[dim_long * 2 + 1][1] = u.end_idx[dim_long];
    }
    if (strongest_dim < 0) {
      overflow = 1;
      return 1;
    }
  }

  if (q_size + 1 > kMaxGpuSubtreeNodes) {
    overflow = 1;
    return 1;
  }
  q_base[q_size++] = make_gpu_split_child(u, strongest_dim, split_ends[strongest_dim * 2 + 1][0],
                                          split_ends[strongest_dim * 2 + 1][1]);
  q_base[qi] = make_gpu_split_child(u, strongest_dim, split_ends[strongest_dim * 2][0],
                                    split_ends[strongest_dim * 2][1]);
  return 0;
}
inline void gpu_subtree_warp_spmd_body(int gtid, int num_boxes, const std::uint8_t *d_act,
                                       const GpuSubtreeNode *d_roots, GpuSubtreeParams prm,
                                       GpuSubtreeNode *d_q_all, int *d_sig_all, int *d_d2_all,
                                       int *d_out_cnt) noexcept {
#if defined(__NVPTX__)
  const int bi = gtid >> 5;
  const int lane = gtid & 31;
  if (bi >= num_boxes) {
    return;
  }
  GpuSubtreeNode *const q_base =
      d_q_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeNodes);
  int *const my_sig =
      d_sig_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeSigInts);
  int *const d2_scratch =
      d_d2_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeAxisDim);
  if (lane == 0) {
    q_base[0] = d_roots[bi];
  }
  __nvvm_bar_warp_sync(0xFFFFFFFFu);

  int q_sz = 1;
  int ovf = 0;
  int iter_guard = 0;
  for (int qi = 0; qi < q_sz && ovf == 0; ++qi) {
    for (;;) {
      if (++iter_guard > 128) {
        ovf = 1;
        break;
      }
      const GpuSubtreeNode cur = q_base[qi];
      const int dim0 = cur.dim[0];
      const int dim1 = cur.dim[1];
      const int dim2 = cur.dim[2];
      const int sig_len = dim0 + dim1 + dim2;
      if (sig_len > kMaxGpuSubtreeSigInts) {
        ovf = 1;
        break;
      }
      for (int t = lane; t < sig_len; t += 32) {
        my_sig[t] = 0;
      }
      __nvvm_bar_warp_sync(0xFFFFFFFFu);

      int *const sx = my_sig;
      int *const sy = my_sig + dim0;
      int *const sz = my_sig + dim0 + dim1;
      const std::uint8_t *const act_base =
          d_act + cur.act_off + static_cast<std::size_t>(cur.lo[0]);
      for (int dz = 0; dz < dim2; ++dz) {
        int z_acc = 0;
        const std::size_t z_off =
            static_cast<std::size_t>(cur.lo[2] + dz) * static_cast<std::size_t>(cur.p_aplane);
        for (int dy = 0; dy < dim1; ++dy) {
          const std::uint8_t *const row_ptr =
              act_base + z_off +
              static_cast<std::size_t>(cur.lo[1] + dy) * static_cast<std::size_t>(cur.p_nx);
          int y_acc = 0;
          for (int base = 0; base < dim0; base += 32) {
            const int dx = base + lane;
            const int f = (dx < dim0 && row_ptr[dx] != 0) ? 1 : 0;
            if (f != 0) {
              sx[dx] += 1;
            }
            const unsigned int mask =
                static_cast<unsigned int>(__nvvm_vote_ballot_sync(0xFFFFFFFFu, f != 0));
            y_acc += __builtin_popcount(mask);
          }
          if (lane == 0 && y_acc > 0) {
            sy[dy] = y_acc;
          }
          z_acc += y_acc;
        }
        if (lane == 0 && z_acc > 0) {
          sz[dz] = z_acc;
        }
      }
      __nvvm_bar_warp_sync(0xFFFFFFFFu);

      int done = 0;
      if (lane == 0) {
        done = gpu_subtree_split_step(q_base, qi, q_sz, ovf, my_sig, d2_scratch, prm);
      }
      q_sz = __nvvm_shfl_sync_idx_i32(0xFFFFFFFFu, q_sz, 0, 31);
      ovf = __nvvm_shfl_sync_idx_i32(0xFFFFFFFFu, ovf, 0, 31);
      done = __nvvm_shfl_sync_idx_i32(0xFFFFFFFFu, done, 0, 31);
      __nvvm_bar_warp_sync(0xFFFFFFFFu);
      if (done != 0 || ovf != 0) {
        break;
      }
    }
  }
  if (lane == 0) {
    d_out_cnt[bi] = (ovf != 0) ? -1 : q_sz;
  }
#else
  const int blk = gtid >> 7;
  const int tid = gtid & 127;
  if (tid != 0) {
    return;
  }
  for (int lw = 0; lw < 4; ++lw) {
    const int bi = blk * 4 + lw;
    if (bi >= num_boxes) {
      continue;
    }
    GpuSubtreeNode *const q_base =
        d_q_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeNodes);
    int *const my_sig =
        d_sig_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeSigInts);
    int *const d2_scratch =
        d_d2_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeAxisDim);
    q_base[0] = d_roots[bi];
    int q_sz = 1;
    int ovf = 0;
    int iter_guard = 0;
    for (int qi = 0; qi < q_sz && ovf == 0; ++qi) {
      for (;;) {
        if (++iter_guard > 128) {
          ovf = 1;
          break;
        }
        const GpuSubtreeNode cur = q_base[qi];
        const int sig_len = cur.dim[0] + cur.dim[1] + cur.dim[2];
        for (int t = 0; t < sig_len; ++t) {
          my_sig[t] = 0;
        }
        GpuProtoBoxDesc bd{};
        bd.act_off = cur.act_off;
        bd.p_nx = cur.p_nx;
        bd.p_aplane = cur.p_aplane;
        bd.lo0 = cur.lo[0];
        bd.lo1 = cur.lo[1];
        bd.lo2 = cur.lo[2];
        bd.dim0 = cur.dim[0];
        bd.dim1 = cur.dim[1];
        bd.dim2 = cur.dim[2];
        bd.num_teams = 1;
        proto_box_sig_thread_accumulate(0, 1, d_act, bd, 0, my_sig, my_sig + bd.dim0,
                                        my_sig + bd.dim0 + bd.dim1);
        if (gpu_subtree_split_step(q_base, qi, q_sz, ovf, my_sig, d2_scratch, prm) != 0) {
          break;
        }
      }
    }
    d_out_cnt[bi] = (ovf != 0) ? -1 : q_sz;
  }
#endif
}
ENZO_END_DECLARE_TARGET

void complete_proto_subtrees_device(const std::uint8_t *d_act, const GpuSubtreeNode *d_roots,
                                    int num_boxes, GpuSubtreeParams prm, GpuSubtreeNode *d_q_all,
                                    int *d_sig_all, int *d_d2_all, int *d_out_cnt) {
  if (num_boxes <= 0) {
    return;
  }
  const int n_blocks = (num_boxes + 3) / 4;
  const int n_thr = n_blocks * 128;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for num_teams(n_blocks) thread_limit(128) device(dev) \
    is_device_ptr(d_act, d_roots, d_q_all, d_sig_all, d_d2_all, d_out_cnt)                         \
    firstprivate(n_thr, num_boxes, prm)
    for (int gtid = 0; gtid < n_thr; ++gtid) {
      gpu_subtree_warp_spmd_body(gtid, num_boxes, d_act, d_roots, prm, d_q_all, d_sig_all, d_d2_all,
                                 d_out_cnt);
    }
    return;
  }
#endif
  for (int gtid = 0; gtid < n_thr; ++gtid) {
    gpu_subtree_warp_spmd_body(gtid, num_boxes, d_act, d_roots, prm, d_q_all, d_sig_all, d_d2_all,
                               d_out_cnt);
  }
}

void compute_proto_box_signatures_device(const std::uint8_t *d_act, const GpuProtoBoxDesc *d_boxes,
                                         const std::int32_t *d_team_offs, int num_boxes,
                                         int total_teams, int *d_sigs) {
  if (num_boxes <= 0 || total_teams <= 0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute num_teams(total_teams) thread_limit(256) device(dev) \
    is_device_ptr(d_act, d_boxes, d_team_offs, d_sigs) firstprivate(num_boxes, total_teams)
    for (int team_id = 0; team_id < total_teams; ++team_id) {
      int s_sig[kMaxTeamSigInts];
      GpuProtoBoxDesc bd{};
      int local_team = 0;
      proto_box_sig_lookup_team(team_id, d_boxes, d_team_offs, num_boxes, bd, local_team);
      const int sig_len = bd.dim0 + bd.dim1 + bd.dim2;
      const bool use_shared = (sig_len <= kMaxTeamSigInts);
      int *const sx = use_shared ? s_sig : (d_sigs + bd.sig_off0);
      int *const sy = use_shared ? (s_sig + bd.dim0) : (d_sigs + bd.sig_off1);
      int *const sz = use_shared ? (s_sig + bd.dim0 + bd.dim1) : (d_sigs + bd.sig_off2);
#pragma omp parallel num_threads(256)
      {
        const int tid = omp_get_thread_num();
        if (use_shared) {
          for (int t = tid; t < sig_len; t += 256) {
            s_sig[t] = 0;
          }
#pragma omp barrier
        }
        proto_box_sig_thread_accumulate(tid, 256, d_act, bd, local_team, sx, sy, sz);
        if (use_shared) {
#pragma omp barrier
          proto_box_sig_thread_flush(tid, 256, bd, sx, sy, sz, d_sigs);
        }
      }
    }
    return;
  }
#endif

  for (int bi = 0; bi < num_boxes; ++bi) {
    const GpuProtoBoxDesc &bd = d_boxes[bi];
    int *sx = d_sigs + bd.sig_off0;
    int *sy = d_sigs + bd.sig_off1;
    int *sz = d_sigs + bd.sig_off2;
    std::memset(sx, 0, static_cast<std::size_t>(bd.dim0) * sizeof(int));
    std::memset(sy, 0, static_cast<std::size_t>(bd.dim1) * sizeof(int));
    std::memset(sz, 0, static_cast<std::size_t>(bd.dim2) * sizeof(int));
    for (int dz = 0; dz < bd.dim2; ++dz) {
      int z_sum = 0;
      for (int dy = 0; dy < bd.dim1; ++dy) {
        const std::uint8_t *row_ptr =
            d_act + bd.act_off +
            static_cast<std::size_t>(bd.lo2 + dz) * static_cast<std::size_t>(bd.p_aplane) +
            static_cast<std::size_t>(bd.lo1 + dy) * static_cast<std::size_t>(bd.p_nx) +
            static_cast<std::size_t>(bd.lo0);
        int y_sum = 0;
        for (int dx = 0; dx < bd.dim0; ++dx) {
          const int v = (row_ptr[dx] != 0) ? 1 : 0;
          sx[dx] += v;
          y_sum += v;
        }
        sy[dy] += y_sum;
        z_sum += y_sum;
      }
      sz[dz] += z_sum;
    }
  }
}

struct StaticBoxDesc {
  int lo[3] = {0, 0, 0};
  int hi[3] = {0, 0, 0};
};

struct FlagGridDesc {
  const Real *d_baryon = nullptr;
  std::size_t bstride = 0;
  std::size_t raw_off = 0;
  std::size_t act_off = 0;
  std::int64_t pmff_word_off = -1;
  int gd0 = 1, gd1 = 1, gd2 = 1;
  int gplane = 1;
  int gs0 = 0, gs1 = 0, gs2 = 0;
  int nx = 1, ny = 1, nz = 1;
  int aplane = 1, nact = 1;
  int r0_lo = 0, r1_lo = 0, r2_lo = 0;
  int rx = 1, rplane = 1, rsize = 1;
  int static_off = 0, n_static = 0;
  Real cell_vol = Real(1.0);
  Real temp_units = Real(1.0);
  FLOAT dx2 = FLOAT(0.0);
  FLOAT jl_sq = FLOAT(0.0);
  FLOAT cle0 = FLOAT(0.0), cle1 = FLOAT(0.0), cle2 = FLOAT(0.0);
  FLOAT cw0 = FLOAT(1.0), cw1 = FLOAT(1.0), cw2 = FLOAT(1.0);
  std::int8_t dens_f = -1, ge_f = -1, te_f = -1;
  std::int8_t v1_f = -1, v2_f = -1, v3_f = -1;
  std::int8_t de_f = -1, hi_f = -1, hii_f = -1;
  std::int8_t hei_f = -1, heii_f = -1, heiii_f = -1;
  std::int8_t hm_f = -1, h2i_f = -1, h2ii_f = -1;
  std::int8_t metal_f = -1;
  std::uint8_t skip_k1 = 0;
  std::uint8_t pad[3] = {0, 0, 0};
};

}  // namespace

void enzo::level::LevelPipeline::InitProtoSubgridFromMask(ProtoSubgrid *ps, const grid *g,
                                                          const std::uint8_t *mask) {
  ps->GridRank = g->GridRank;
  int size = 1;
  for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
    ps->GridLeftEdge[dim] = g->GridLeftEdge[dim];
    ps->GridRightEdge[dim] = g->GridRightEdge[dim];
    ps->StartIndex[dim] = g->GridStartIndex[dim];
    ps->EndIndex[dim] = g->GridEndIndex[dim];
    ps->GridDimension[dim] = ps->EndIndex[dim] - ps->StartIndex[dim] + 1;
    size *= ps->GridDimension[dim];
  }
  ps->GridFlaggingField = new int[size];
  for (int i = 0; i < size; ++i) {
    ps->GridFlaggingField[i] = static_cast<int>(mask[i]);
  }
}

bool enzo::level::LevelPipeline::FindSubgridsLevelDevice(HierarchyEntry *Grids[], int count,
                                                         int level, std::int64_t &TotalFlaggedCells,
                                                         int &FlaggedGrids) {
  if (!enzo::target::gpu_active() || count <= 0 || Grids == NULL) {
    return false;
  }
  if (level >= MaximumRefinementLevel) {
    for (int j = 0; j < count; ++j) {
      Grids[j]->NextGridNextLevel = NULL;
    }
    return true;
  }
  if (MultiRefineRegionGeometry[0] >= 0) {
    return false;
  }
  if (ProblemType == 60 || ProblemType == 61 || ProblemType == 7 || ProblemType == 28 ||
      ProblemType == 31) {
    return false;
  }
  if (EOSType != 0 || (HydroMethod == MHD_Li && EOSType == 3) || GadgetEquilibriumCooling ||
      CRModel || HydroMethod == Zeus_Hydro || enzo::hydro::is_mhd(HydroMethod)) {
    return false;
  }
  if (NumberOfBufferZones < 0 || NumberOfBufferZones > 2) {
    return false;
  }

  /* Verify all active CellFlaggingMethods are in {0, 2, 4, 6, 8}. */
  int m2_idx = -1, m4_idx = -1;
  bool has_m6 = false, has_valid = false;
  bool ParticleRefinementOnly = true;
  for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
    const int cm = CellFlaggingMethod[m];
    if (cm == INT_UNDEFINED) {
      continue;
    }
    ParticleRefinementOnly &= (cm == 4 || cm == 8);
    if (cm == 0) {
      has_valid = true;
    } else if (cm == 2) {
      m2_idx = m;
      has_valid = true;
    } else if (cm == 4) {
      m4_idx = m;
      has_valid = true;
    } else if (cm == 6) {
      has_m6 = true;
      has_valid = true;
    } else if (cm == 8) {
      has_valid = true;
    } else {
      return false;
    }
  }
  if (!has_valid) {
    return false;
  }

  const bool RestrictFlaggingToMustRefineParticles = (level == MustRefineParticlesRefineToLevel) &&
                                                     (MustRefineParticlesCreateParticles > 0) &&
                                                     (!ParticleRefinementOnly);
  const bool allow_non_m4 =
      (level >= MustRefineParticlesRefineToLevel || MustRefineParticlesCreateParticles == 0);
  const bool run_m2 = (m2_idx >= 0) && allow_non_m4;
  const bool run_m6 = has_m6 && allow_non_m4;
  const bool run_m4_or = (m4_idx >= 0) && !RestrictFlaggingToMustRefineParticles;
  const bool run_m4_and = (m4_idx >= 0) && RestrictFlaggingToMustRefineParticles;
  const bool need_pmff = run_m4_or || run_m4_and;
  const bool do_static =
      (MustRefineParticlesCreateParticles != 3 && MustRefineParticlesCreateParticles != 4);

  /* Validate all local grids before mutating any state. */
  std::vector<HierarchyEntry *> local_entries;
  std::vector<grid *> local_grid_ptrs;
  local_entries.reserve(static_cast<std::size_t>(count));
  local_grid_ptrs.reserve(static_cast<std::size_t>(count));
  for (int j = 0; j < count; ++j) {
    grid *g = Grids[j]->GridData;
    if (g->ProcessorNumber != MyProcessorNumber) {
      continue;
    }
    if (g->GridRank != 3 || g->NumberOfBaryonFields <= 0) {
      enzo::level::LevelPipeline::ReleaseDevicePMFFBitmask();
      return false;
    }
    if (NumberOfBufferZones > 1) {
      for (int d = 0; d < 3; ++d) {
        if (g->GridStartIndex[d] < NumberOfBufferZones + 1 ||
            g->GridEndIndex[d] + NumberOfBufferZones + 1 >= g->GridDimension[d]) {
          enzo::level::LevelPipeline::ReleaseDevicePMFFBitmask();
          return false;
        }
      }
    }
    local_entries.push_back(Grids[j]);
    local_grid_ptrs.push_back(g);
  }

  const int nloc = static_cast<int>(local_entries.size());
  const std::uint32_t *d_pmff_bits_ext = nullptr;
  std::vector<std::int64_t> dev_pmff_word_offs(static_cast<std::size_t>(nloc), -1);
  const bool use_dev_pmff = need_pmff && enzo::level::LevelPipeline::TryConsumeDevicePMFFBitmask(
                                             level, local_grid_ptrs.data(), nloc, d_pmff_bits_ext,
                                             dev_pmff_word_offs.data());
  struct ScopedDevPmffGuard {
    ~ScopedDevPmffGuard() noexcept { enzo::level::LevelPipeline::ReleaseDevicePMFFBitmask(); }
  } dev_pmff_guard;

  if (need_pmff && !use_dev_pmff) {
    for (int gi = 0; gi < nloc; ++gi) {
      if (local_grid_ptrs[static_cast<std::size_t>(gi)]->ParticleMassFlaggingField == NULL) {
        return false;
      }
    }
  }

  for (int j = 0; j < count; ++j) {
    Grids[j]->NextGridNextLevel = NULL;
  }

  if (nloc == 0) {
    return true;
  }

  const Real thresh2 =
      run_m2 ? static_cast<Real>(
                   MinimumMassForRefinement[m2_idx] *
                   enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[m2_idx]))
             : Real(0.0);
  const Real thresh4 =
      need_pmff ? static_cast<Real>(
                      MinimumMassForRefinement[m4_idx] *
                      enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[m4_idx]))
                : Real(0.0);

  /* Pack ParticleMassFlaggingField into a 1-bit-per-cell mask on host (32x smaller H2D) only
     when GPU-deposited device PMFF bitmask was not already produced by RH_FlagDep. */
  std::vector<std::vector<std::uint32_t>> per_grid_bits(static_cast<std::size_t>(nloc));
  std::vector<std::uint8_t> per_grid_any_pmff(static_cast<std::size_t>(nloc), 0);
  if (need_pmff && !use_dev_pmff) {
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1) schedule(dynamic, 1)
#endif
    for (int gi = 0; gi < nloc; ++gi) {
      grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
      const int gsize = g->GridDimension[0] * g->GridDimension[1] * g->GridDimension[2];
      const Real *pmff = g->ParticleMassFlaggingField;
      bool any_hit = false;
      for (int c = 0; c < gsize; ++c) {
        if (pmff[c] > thresh4) {
          any_hit = true;
          break;
        }
      }
      if (any_hit) {
        const std::size_t nwords = static_cast<std::size_t>((gsize + 31) >> 5);
        auto &bits = per_grid_bits[static_cast<std::size_t>(gi)];
        bits.assign(nwords, 0u);
        for (int c = 0; c < gsize; ++c) {
          if (pmff[c] > thresh4) {
            bits[static_cast<std::size_t>(c >> 5)] |= (1u << (c & 31));
          }
        }
        per_grid_any_pmff[static_cast<std::size_t>(gi)] = 1;
      }
      delete[] g->ParticleMassFlaggingField;
      g->ParticleMassFlaggingField = NULL;
    }
  }

  const int nbuf = NumberOfBufferZones;
  std::vector<FlagGridDesc> h_grids(static_cast<std::size_t>(nloc));
  std::vector<StaticBoxDesc> h_static_boxes;
  std::vector<std::uint32_t> h_pmff_bits;
  std::vector<std::int32_t> h_toffs1;
  std::vector<std::int32_t> h_toffs2;
  h_toffs1.reserve(static_cast<std::size_t>(nloc) + 1);
  h_toffs2.reserve(static_cast<std::size_t>(nloc) + 1);
  h_toffs1.push_back(0);
  h_toffs2.push_back(0);

  std::size_t total_raw_bytes = 0;
  std::size_t total_act_bytes = 0;

  bool have_units = false;
  FLOAT cached_time = FLOAT(-1.0);
  Real cached_Tunits = Real(1.0);
  FLOAT cached_jlsq = FLOAT(0.0);

  const grid *schema_grid = nullptr;
  std::int8_t c_dens = -1, c_ge = -1, c_te = -1, c_v1 = -1, c_v2 = -1, c_v3 = -1;
  std::int8_t c_de = -1, c_hi = -1, c_hii = -1, c_hei = -1, c_heii = -1, c_heiii = -1;
  std::int8_t c_hm = -1, c_h2i = -1, c_h2ii = -1, c_metal = -1;

  bool any_static_region_at_lvl = false;
  if (do_static) {
    for (int reg = 0; reg < MAX_STATIC_REGIONS; ++reg) {
      if (StaticRefineRegionLevel[reg] >= level) {
        any_static_region_at_lvl = true;
        break;
      }
    }
  }

  for (int gi = 0; gi < nloc; ++gi) {
    grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
    FlagGridDesc &gd = h_grids[static_cast<std::size_t>(gi)];
    gd.gd0 = g->GridDimension[0];
    gd.gd1 = g->GridDimension[1];
    gd.gd2 = g->GridDimension[2];
    gd.gplane = gd.gd0 * gd.gd1;
    gd.gs0 = g->GridStartIndex[0];
    gd.gs1 = g->GridStartIndex[1];
    gd.gs2 = g->GridStartIndex[2];
    gd.nx = g->GridEndIndex[0] - gd.gs0 + 1;
    gd.ny = g->GridEndIndex[1] - gd.gs1 + 1;
    gd.nz = g->GridEndIndex[2] - gd.gs2 + 1;
    gd.aplane = gd.nx * gd.ny;
    gd.nact = gd.aplane * gd.nz;

    /* Tight stencil sub-box actually read by Kernel 2 (eliminates unused outer ghost layers). */
    gd.r0_lo = std::max(0, gd.gs0 - nbuf);
    const int r0_hi = std::min(gd.gd0 - 1, gd.gs0 + gd.nx - 1 + nbuf);
    gd.r1_lo = std::max(0, gd.gs1 - nbuf);
    const int r1_hi = std::min(gd.gd1 - 1, gd.gs1 + gd.ny - 1 + nbuf);
    gd.r2_lo = std::max(0, gd.gs2 - nbuf);
    const int r2_hi = std::min(gd.gd2 - 1, gd.gs2 + gd.nz - 1 + nbuf);
    gd.rx = r0_hi - gd.r0_lo + 1;
    const int ry = r1_hi - gd.r1_lo + 1;
    const int rz = r2_hi - gd.r2_lo + 1;
    gd.rplane = gd.rx * ry;
    gd.rsize = gd.rplane * rz;

    gd.cle0 = g->CellLeftEdge[0][0];
    gd.cle1 = g->CellLeftEdge[1][0];
    gd.cle2 = g->CellLeftEdge[2][0];
    gd.cw0 = g->CellWidth[0][0];
    gd.cw1 = g->CellWidth[1][0];
    gd.cw2 = g->CellWidth[2][0];
    gd.cell_vol = static_cast<Real>(gd.cw0) * static_cast<Real>(gd.cw1) * static_cast<Real>(gd.cw2);
    gd.dx2 = gd.cw0 * gd.cw0;

    /* Static refinement region boxes overlapping this grid (when active). */
    gd.static_off = static_cast<int>(h_static_boxes.size());
    gd.n_static = 0;
    if (any_static_region_at_lvl) {
      for (int reg = 0; reg < MAX_STATIC_REGIONS; ++reg) {
        if (StaticRefineRegionLevel[reg] < level) {
          continue;
        }
        FLOAT Left[3], Right[3];
        bool ov = true;
        for (int d = 0; d < 3; ++d) {
          Left[d] = enzo::max(StaticRefineRegionLeftEdge[reg][d], g->GridLeftEdge[d]);
          Right[d] = enzo::min(StaticRefineRegionRightEdge[reg][d], g->GridRightEdge[d]);
          if (Left[d] >= Right[d]) {
            ov = false;
            break;
          }
        }
        if (ov) {
          if (gd.n_static >= kMaxGpuStaticBoxes) {
            return false;
          }
          StaticBoxDesc sb_desc{};
          for (int d = 0; d < 3; ++d) {
            sb_desc.lo[d] = enzo::nint((Left[d] - g->CellLeftEdge[d][0]) / g->CellWidth[d][0]);
            sb_desc.hi[d] = enzo::nint((Right[d] - g->CellLeftEdge[d][0]) / g->CellWidth[d][0]) - 1;
          }
          h_static_boxes.push_back(sb_desc);
          gd.n_static++;
        }
      }
    }

    if (need_pmff && use_dev_pmff) {
      gd.pmff_word_off = dev_pmff_word_offs[static_cast<std::size_t>(gi)];
    } else if (need_pmff && per_grid_any_pmff[static_cast<std::size_t>(gi)]) {
      gd.pmff_word_off = static_cast<std::int64_t>(h_pmff_bits.size());
      const auto &bits = per_grid_bits[static_cast<std::size_t>(gi)];
      h_pmff_bits.insert(h_pmff_bits.end(), bits.begin(), bits.end());
    } else {
      gd.pmff_word_off = -1;
    }

    /* Check if Kernel 1 is guaranteed all-zero for this grid (e.g., AND-mode with 0 PMFF hits,
       or Method-4-only level with 0 PMFF hits). */
    const bool k1_all_zero =
        (run_m4_and && gd.pmff_word_off < 0) || (!run_m2 && !run_m6 && gd.pmff_word_off < 0);
    gd.skip_k1 = k1_all_zero ? 1 : 0;

    if (!k1_all_zero && (run_m2 || run_m6)) {
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      gd.d_baryon = g->GetDeviceBaryonSlab();
      gd.bstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
      if (gd.d_baryon == nullptr) {
        return false;
      }

      const bool same_schema =
          (schema_grid != nullptr && g->NumberOfBaryonFields == schema_grid->NumberOfBaryonFields &&
           std::memcmp(g->FieldType, schema_grid->FieldType,
                       static_cast<std::size_t>(g->NumberOfBaryonFields) * sizeof(int)) == 0);
      if (!same_schema) {
        if (run_m6) {
          int d_n = -1, ge_n = -1, v1_n = -1, v2_n = -1, v3_n = -1, te_n = -1;
          if (g->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n) == FAIL) {
            ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
          }
          c_dens = static_cast<std::int8_t>(d_n);
          c_ge = static_cast<std::int8_t>(ge_n);
          c_te = static_cast<std::int8_t>(te_n);
          c_v1 = static_cast<std::int8_t>(v1_n);
          c_v2 = static_cast<std::int8_t>(v2_n);
          c_v3 = static_cast<std::int8_t>(v3_n);
          if (JeansRefinementColdTemperature <= 0.0 && MultiSpecies > 0) {
            int de_n = -1, hi_n = -1, hii_n = -1, hei_n = -1, heii_n = -1, heiii_n = -1;
            int hm_n = -1, h2i_n = -1, h2ii_n = -1, di_n = -1, dii_n = -1, hdi_n = -1;
            g->IdentifySpeciesFields(de_n, hi_n, hii_n, hei_n, heii_n, heiii_n, hm_n, h2i_n, h2ii_n,
                                     di_n, dii_n, hdi_n);
            c_de = static_cast<std::int8_t>(de_n);
            c_hi = static_cast<std::int8_t>(hi_n);
            c_hii = static_cast<std::int8_t>(hii_n);
            c_hei = static_cast<std::int8_t>(hei_n);
            c_heii = static_cast<std::int8_t>(heii_n);
            c_heiii = static_cast<std::int8_t>(heiii_n);
            c_hm = static_cast<std::int8_t>(hm_n);
            c_h2i = static_cast<std::int8_t>(h2i_n);
            c_h2ii = static_cast<std::int8_t>(h2ii_n);
            int mf = FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields);
            if (mf == -1) {
              mf = FindField(SNColour, g->FieldType, g->NumberOfBaryonFields);
            }
            c_metal = static_cast<std::int8_t>(mf);
          }
        } else if (run_m2) {
          const int df = FindField(Density, g->FieldType, g->NumberOfBaryonFields);
          if (df < 0) {
            ENZO_FAIL("Cannot find density.\n");
          }
          c_dens = static_cast<std::int8_t>(df);
        }
        schema_grid = g;
      }

      gd.dens_f = c_dens;
      if (run_m6) {
        gd.ge_f = c_ge;
        gd.te_f = c_te;
        gd.v1_f = c_v1;
        gd.v2_f = c_v2;
        gd.v3_f = c_v3;
        gd.de_f = c_de;
        gd.hi_f = c_hi;
        gd.hii_f = c_hii;
        gd.hei_f = c_hei;
        gd.heii_f = c_heii;
        gd.heiii_f = c_heiii;
        gd.hm_f = c_hm;
        gd.h2i_f = c_h2i;
        gd.h2ii_f = c_h2ii;
        gd.metal_f = c_metal;
        if (!have_units || g->Time != cached_time) {
          Real du = 1, lu = 1, tu = 1, tiu = 1, vu = 1;
          if (GetUnits(&du, &lu, &tu, &tiu, &vu, g->Time) == FAIL) {
            ENZO_FAIL("Error in GetUnits.\n");
          }
          FLOAT jlsq = static_cast<FLOAT>(
              (double(Gamma * pi * kboltz / GravConst) / (double(du) * double(Mu) * double(mh))) /
              (double(lu) * double(lu)));
          jlsq /= enzo::pow(RefineByJeansLengthSafetyFactor, 2);
          cached_time = g->Time;
          cached_Tunits = tu;
          cached_jlsq = jlsq;
          have_units = true;
        }
        gd.temp_units = cached_Tunits;
        gd.jl_sq = cached_jlsq;
      }
    }

    if (!k1_all_zero) {
      gd.raw_off = total_raw_bytes;
      total_raw_bytes += static_cast<std::size_t>(gd.rsize);
      enzo::batch::append_tile_offset(h_toffs1, static_cast<std::int64_t>(gd.rsize), 256);
    } else {
      enzo::batch::append_tile_offset(h_toffs1, 0, 256);
    }

    if (!k1_all_zero || gd.n_static > 0) {
      gd.act_off = total_act_bytes;
      total_act_bytes += static_cast<std::size_t>(gd.nact);
      enzo::batch::append_tile_offset(h_toffs2, static_cast<std::int64_t>(gd.nact), 256);
    } else {
      enzo::batch::append_tile_offset(h_toffs2, 0, 256);
    }
  }

  if (h_toffs2.back() <= 0) {
    return true;
  }

  enzo::staging::StagingPack h2d_pack;
  const auto s_grids = h2d_pack.reserve(h_grids);
  const auto s_stboxes =
      h2d_pack.reserve<StaticBoxDesc>(h_static_boxes.empty() ? 1 : h_static_boxes.size());
  const auto s_bits = h2d_pack.reserve<std::uint32_t>(h_pmff_bits.empty() ? 1 : h_pmff_bits.size());
  const auto s_t1 = h2d_pack.reserve(h_toffs1);
  const auto s_t2 = h2d_pack.reserve(h_toffs2);
  const auto s_counts = h2d_pack.reserve<int>(static_cast<std::size_t>(nloc));
  h2d_pack.allocate();
  h2d_pack.copy_in(s_grids, h_grids);
  if (!h_static_boxes.empty()) {
    h2d_pack.copy_in(s_stboxes, h_static_boxes);
  }
  h2d_pack.copy_in(s_bits, h_pmff_bits);
  h2d_pack.copy_in(s_t1, h_toffs1);
  h2d_pack.copy_in(s_t2, h_toffs2);
  h2d_pack.zero_in(s_counts);
  h2d_pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const std::size_t raw_aligned =
      enzo::staging::align128(std::max<std::size_t>(total_raw_bytes, 16));
  const std::size_t act_aligned =
      enzo::staging::align128(std::max<std::size_t>(total_act_bytes, 16));
  const std::size_t dev_scratch_bytes = raw_aligned + act_aligned;
  struct ScopedRawActSlab {
    std::uint8_t *ptr = nullptr;
    std::size_t bytes = 0;
    explicit ScopedRawActSlab(std::size_t b) : bytes(b) {
      ptr = static_cast<std::uint8_t *>(enzo::target::unified_memory_compiled()
                                            ? enzo::device_pool::alloc_host_slab(bytes)
                                            : enzo::device_pool::alloc_device_slab(bytes));
    }
    ~ScopedRawActSlab() noexcept {
      if (ptr != nullptr) {
        if (enzo::target::unified_memory_compiled()) {
          enzo::device_pool::free_host_slab(ptr, bytes);
        } else {
          enzo::device_pool::free_device_slab(ptr, bytes);
        }
      }
    }
  } scratch_slab(dev_scratch_bytes);

  const auto *d_grids = h2d_pack.device_ptr(s_grids);
  const auto *d_stboxes = h2d_pack.device_ptr(s_stboxes);
  const auto *d_bits =
      (use_dev_pmff && d_pmff_bits_ext != nullptr) ? d_pmff_bits_ext : h2d_pack.device_ptr(s_bits);
  const auto *d_t1 = h2d_pack.device_ptr(s_t1);
  const auto *d_t2 = h2d_pack.device_ptr(s_t2);
  auto *d_counts = h2d_pack.device_ptr(s_counts);
  auto *d_raw = scratch_slab.ptr;
  auto *d_act = scratch_slab.ptr + raw_aligned;

  /* Kernel 1: Evaluate Methods 2, 4, 6, 8 on tight [gs-nbuf .. ge+nbuf] box into compact 1-byte d_raw. */
  if (h_toffs1.back() > 0) {
    const Real gamma_m1 = static_cast<Real>(Gamma - 1.0);
    const Real gamma_inv = Real(1.0) / gamma_m1;
    const Real mu_val = static_cast<Real>(Mu);
    const Real tiny_v = static_cast<Real>(tiny_number);
    const Real cold_T = static_cast<Real>(JeansRefinementColdTemperature);
    const FLOAT min_jeans_T = static_cast<FLOAT>(enzo::max(cold_T, Real(1.0)));
    const int dual_e = DualEnergyFormalism;
    const int ms = MultiSpecies;
    const Real inv_metal_mol = Real(1.0) / Real(16.0);
    const int do_m2 = run_m2 ? 1 : 0;
    const int do_m6 = run_m6 ? 1 : 0;
    const int do_m4_or = run_m4_or ? 1 : 0;
    const int do_m4_and = run_m4_and ? 1 : 0;

    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t1, static_cast<std::size_t>(nloc), h_toffs1.back(),
        [=](std::int32_t grid_idx, std::int32_t ridx_i32) noexcept {
          const FlagGridDesc &gd = d_grids[grid_idx];
          const int ridx = static_cast<int>(ridx_i32);
          if (ridx >= gd.rsize) {
            return;
          }

          const int rk = ridx / gd.rplane;
          const int rrem = ridx - rk * gd.rplane;
          const int rj = rrem / gd.rx;
          const int ri = rrem - rj * gd.rx;
          const int idx = (gd.r2_lo + rk) * gd.gplane + (gd.r1_lo + rj) * gd.gd0 + (gd.r0_lo + ri);
          const std::size_t ur = static_cast<std::size_t>(ridx);

          if (do_m4_and) {
            if (!enzo::batch::bitmask_test(d_bits + gd.pmff_word_off,
                                           static_cast<std::size_t>(idx))) {
              d_raw[gd.raw_off + ur] = 0;
              return;
            }
          }

          bool flagged = false;
          Real rho = Real(0.0);
          const std::size_t ui = static_cast<std::size_t>(idx);
          const std::size_t bs = gd.bstride;

          if (do_m2 || do_m6) {
            rho = gd.d_baryon[static_cast<std::size_t>(gd.dens_f) * bs + ui];
          }
          if (do_m2 && (rho * gd.cell_vol > thresh2)) {
            flagged = true;
          }
          if (!flagged && do_m4_or && gd.pmff_word_off >= 0) {
            if (enzo::batch::bitmask_test(d_bits + gd.pmff_word_off,
                                          static_cast<std::size_t>(idx))) {
              flagged = true;
            }
          }
          /* Exact IEEE-754 lower-bound density pre-filter: since temp_val >= max(cold_T, 1.0)
             unconditionally, cells with dx^2 <= jl_sq * min_jeans_T / rho can never trigger
             Jeans refinement — skipping 12 strided field loads + exp() on >99% of cells! */
          if (!flagged && do_m6 && rho > Real(0.0) &&
              gd.dx2 > gd.jl_sq * min_jeans_T / static_cast<FLOAT>(rho)) {
            Real temp_val = cold_T;
            if (cold_T <= Real(0.0)) {
              Real ge = Real(0.0);
              if (dual_e) {
                ge = gd.d_baryon[static_cast<std::size_t>(gd.ge_f) * bs + ui];
              } else {
                const Real te = gd.d_baryon[static_cast<std::size_t>(gd.te_f) * bs + ui];
                const Real vx = gd.d_baryon[static_cast<std::size_t>(gd.v1_f) * bs + ui];
                const Real vy = gd.d_baryon[static_cast<std::size_t>(gd.v2_f) * bs + ui];
                const Real vz = gd.d_baryon[static_cast<std::size_t>(gd.v3_f) * bs + ui];
                ge = te - Real(0.5) * (vx * vx + vy * vy + vz * vz);
              }
              Real p = gamma_m1 * rho * ge;
              if (p < tiny_v) {
                p = tiny_v;
              }
              if (ms == 0) {
                temp_val =
                    enzo::max(gd.temp_units * p * mu_val / enzo::max(rho, tiny_v), Real(1.0));
              } else {
                const Real he_sum = gd.d_baryon[static_cast<std::size_t>(gd.hei_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.heii_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.heiii_f) * bs + ui];
                const Real hi_sum = gd.d_baryon[static_cast<std::size_t>(gd.hi_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.hii_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.de_f) * bs + ui];
                Real nd_base = Real(0.25) * he_sum + hi_sum;
                Real nH2 = Real(0.0);
                if (ms > 1) {
                  nH2 = Real(0.5) * (gd.d_baryon[static_cast<std::size_t>(gd.h2i_f) * bs + ui] +
                                     gd.d_baryon[static_cast<std::size_t>(gd.h2ii_f) * bs + ui]);
                  const Real nd_safe = (nd_base == Real(0.0)) ? tiny_v : nd_base;
                  const Real t_approx = enzo::max(gd.temp_units * p / (nd_safe + nH2), Real(1.0));
                  Real gamma_h2_inv = Real(2.5);
                  if (nH2 / nd_safe > Real(1e-3)) {
                    const Real x = Real(6100.0) / t_approx;
                    if (x < Real(10.0)) {
                      const Real ex = enzo::exp(x);
                      const Real exm1 = ex - Real(1.0);
                      gamma_h2_inv =
                          Real(0.5) * (Real(5.0) + Real(2.0) * x * x * ex / (exm1 * exm1));
                    }
                  }
                  const Real gamma1 =
                      Real(1.0) + (nH2 + nd_safe) / (nH2 * gamma_h2_inv + nd_safe * gamma_inv);
                  p *= (gamma1 - Real(1.0)) / gamma_m1;
                }
                Real nd_tot = nd_base;
                if (ms > 1) {
                  nd_tot += gd.d_baryon[static_cast<std::size_t>(gd.hm_f) * bs + ui] + nH2;
                }
                if (gd.metal_f >= 0) {
                  nd_tot +=
                      gd.d_baryon[static_cast<std::size_t>(gd.metal_f) * bs + ui] * inv_metal_mol;
                }
                temp_val = enzo::max(p * gd.temp_units / enzo::max(nd_tot, tiny_v), Real(1.0));
              }
              temp_val = enzo::max(cold_T, temp_val);
            }
            if (rho > Real(0.0) && gd.dx2 > gd.jl_sq * temp_val / rho) {
              flagged = true;
            }
          }

          d_raw[gd.raw_off + ur] = flagged ? std::uint8_t(1) : std::uint8_t(0);
        });
  }

  /* Kernel 2: Fused FlagBufferZones + RefineRegion + StaticRegions + Active Mask + Per-Grid Count. */
  {
    const FLOAT rr_l0 = RefineRegionLeftEdge[0];
    const FLOAT rr_l1 = RefineRegionLeftEdge[1];
    const FLOAT rr_l2 = RefineRegionLeftEdge[2];
    const FLOAT rr_r0 = RefineRegionRightEdge[0];
    const FLOAT rr_r1 = RefineRegionRightEdge[1];
    const FLOAT rr_r2 = RefineRegionRightEdge[2];

    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t2, static_cast<std::size_t>(nloc), h_toffs2.back(),
        [=](std::int32_t grid_idx, std::int32_t aidx_i32) noexcept {
          const FlagGridDesc &gd = d_grids[grid_idx];
          const int aidx = static_cast<int>(aidx_i32);
          int hit_val = 0;
          if (aidx < gd.nact) {
            const int kk = aidx / gd.aplane;
            const int rem = aidx - kk * gd.aplane;
            const int jj = rem / gd.nx;
            const int ii = rem - jj * gd.nx;
            const int gi_x = gd.gs0 + ii;
            const int gi_y = gd.gs1 + jj;
            const int gi_z = gd.gs2 + kk;

            std::uint8_t out_f = 0;
            if (!gd.skip_k1) {
              const FLOAT cx = gd.cle0 + (static_cast<FLOAT>(gi_x) + FLOAT(0.5)) * gd.cw0;
              const FLOAT cy = gd.cle1 + (static_cast<FLOAT>(gi_y) + FLOAT(0.5)) * gd.cw1;
              const FLOAT cz = gd.cle2 + (static_cast<FLOAT>(gi_z) + FLOAT(0.5)) * gd.cw2;
              if (cx >= rr_l0 && cx <= rr_r0 && cy >= rr_l1 && cy <= rr_r1 && cz >= rr_l2 &&
                  cz <= rr_r2) {
                const std::uint8_t *raw = d_raw + gd.raw_off;
                if (nbuf == 0) {
                  out_f = raw[static_cast<std::size_t>((gi_z - gd.r2_lo) * gd.rplane +
                                                       (gi_y - gd.r1_lo) * gd.rx +
                                                       (gi_x - gd.r0_lo))];
                } else if (gi_x >= 1 && gi_x < gd.gd0 - 1 && gi_y >= 1 && gi_y < gd.gd1 - 1 &&
                           gi_z >= 1 && gi_z < gd.gd2 - 1) {
                  const int k_lo = enzo::max(int(1), gi_z - nbuf) - gd.r2_lo;
                  const int k_hi = enzo::min(gd.gd2 - 2, gi_z + nbuf) - gd.r2_lo;
                  const int j_lo = enzo::max(int(1), gi_y - nbuf) - gd.r1_lo;
                  const int j_hi = enzo::min(gd.gd1 - 2, gi_y + nbuf) - gd.r1_lo;
                  const int i_lo = enzo::max(int(0), gi_x - nbuf) - gd.r0_lo;
                  const int i_hi = enzo::min(gd.gd0 - 1, gi_x + nbuf) - gd.r0_lo;
                  for (int nz_i = k_lo; nz_i <= k_hi && !out_f; ++nz_i) {
                    const std::size_t z_off = static_cast<std::size_t>(nz_i) * gd.rplane;
                    for (int ny_i = j_lo; ny_i <= j_hi && !out_f; ++ny_i) {
                      const std::size_t yz_off = z_off + static_cast<std::size_t>(ny_i) * gd.rx;
                      for (int nx_i = i_lo; nx_i <= i_hi; ++nx_i) {
                        if (raw[yz_off + static_cast<std::size_t>(nx_i)] != 0) {
                          out_f = 1;
                          break;
                        }
                      }
                    }
                  }
                }
              }
            }

            if (!out_f && gd.n_static > 0) {
              const StaticBoxDesc *st = d_stboxes + gd.static_off;
              for (int sr = 0; sr < gd.n_static; ++sr) {
                if (gi_x >= st[sr].lo[0] && gi_x <= st[sr].hi[0] && gi_y >= st[sr].lo[1] &&
                    gi_y <= st[sr].hi[1] && gi_z >= st[sr].lo[2] && gi_z <= st[sr].hi[2]) {
                  out_f = 1;
                  break;
                }
              }
            }

            d_act[gd.act_off + static_cast<std::size_t>(aidx)] = out_f;
            hit_val = (out_f != 0) ? 1 : 0;
          }
#if defined(__NVPTX__)
          for (int off = 16; off > 0; off >>= 1) {
            hit_val += __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, hit_val, off, 31);
          }
          if (__nvvm_read_ptx_sreg_laneid() == 0 && hit_val > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            d_counts[grid_idx] += hit_val;
          }
#else
          if (hit_val != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            d_counts[grid_idx] += 1;
          }
#endif
        });
  }

  /* Download tiny per-grid flagged counts (4 * nloc bytes). */
  std::vector<int> h_counts(static_cast<std::size_t>(nloc), 0);
  h2d_pack.download_into(s_counts, h_counts.data(), static_cast<std::size_t>(nloc), 0,
                         enzo::target::FieldGroupIndex::kCount);

  std::vector<int> flagged_idx;
  flagged_idx.reserve(static_cast<std::size_t>(nloc));
  for (int gi = 0; gi < nloc; ++gi) {
    const int fc = h_counts[static_cast<std::size_t>(gi)];
    TotalFlaggedCells += fc;
    if (fc > 0) {
      FlaggedGrids += 1;
      flagged_idx.push_back(gi);
    }
  }

  /* Batched GPU wave-BFS signature projection & recursive splitting directly on GPU-resident
     d_act (0 B Flagging D2H!). Preserves exact ProtoSubgrid ShrinkToMinimumSize, zero-signature,
     axis-ratio, second-derivative inflection cuts, FLOAT edge coordinates, and serial leaf order. */
  const int nflag = static_cast<int>(flagged_idx.size());
  if (nflag > 0) {
    std::vector<HostSplitNode> nodes;
    nodes.reserve(static_cast<std::size_t>(nflag) * 8u);
    std::vector<int> child_ids;
    child_ids.reserve(static_cast<std::size_t>(nflag) * 8u);
    std::vector<int> frontier(static_cast<std::size_t>(nflag));

    for (int k = 0; k < nflag; ++k) {
      const int gi = flagged_idx[static_cast<std::size_t>(k)];
      grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
      HostSplitNode root{};
      root.parent_k = k;
      for (int d = 0; d < 3; ++d) {
        root.lo[d] = 0;
        root.start_idx[d] = g->GridStartIndex[d];
        root.end_idx[d] = g->GridEndIndex[d];
        root.dim[d] = root.end_idx[d] - root.start_idx[d] + 1;
        root.left[d] = g->GridLeftEdge[d];
        root.right[d] = g->GridRightEdge[d];
      }
      nodes.push_back(root);
      frontier[static_cast<std::size_t>(k)] = k;
    }

    const Real min_edge_cubed = enzo::pow(Real(MinimumSubgridEdge), 3);
    const int half_max_dir = static_cast<int>(0.5 * MAX_ANY_SINGLE_DIRECTION);

    std::vector<GpuProtoBoxDesc> h_boxes;
    std::vector<std::int32_t> h_team_offs;
    std::vector<int> next_frontier;
    std::vector<std::array<int, 2>> zero_runs;
    std::vector<int> d2_buf;
    zero_runs.reserve(64);
    d2_buf.reserve(512);

    std::optional<enzo::device_pool::ScopedStagingBuffer> wave_in_buf;
    std::size_t wave_in_cap = 0;
    std::optional<enzo::device_pool::ScopedStagingBuffer> wave_sig_buf;
    std::size_t wave_sig_cap = 0;

    auto make_split_child = [](const HostSplitNode &src, int sdim, int gstart,
                               int gend) noexcept -> HostSplitNode {
      HostSplitNode ch = src;
      ch.first_child = -1;
      ch.num_children = 0;
      const FLOAT cw = (src.right[sdim] - src.left[sdim]) / static_cast<FLOAT>(src.dim[sdim]);
      ch.dim[sdim] = gend - gstart + 1;
      ch.left[sdim] = src.left[sdim] + static_cast<FLOAT>(gstart - src.start_idx[sdim]) * cw;
      ch.right[sdim] = ch.left[sdim] + static_cast<FLOAT>(ch.dim[sdim]) * cw;
      ch.lo[sdim] = src.lo[sdim] + (gstart - src.start_idx[sdim]);
      ch.start_idx[sdim] = gstart;
      ch.end_idx[sdim] = gend;
      return ch;
    };

    GpuSubtreeParams subtree_prm{};
    subtree_prm.min_edge_cubed = min_edge_cubed;
    subtree_prm.min_efficiency = MinimumEfficiency;
    subtree_prm.critical_grid_ratio = CriticalGridRatio;
    subtree_prm.half_max_dir = half_max_dir;
    subtree_prm.max_subgrid_size = MaximumSubgridSize;
    subtree_prm.num_procs = NumberOfProcessors;
    subtree_prm.min_subgrid_edge = MinimumSubgridEdge;
    std::vector<GpuSubtreeNode> h_sub_roots;
    bool allow_gpu_subtree = true;

    while (!frontier.empty()) {
      const int nb = static_cast<int>(frontier.size());
      bool all_fit_gpu_subtree = allow_gpu_subtree && (nb <= 2048);
      for (int bi = 0; bi < nb && all_fit_gpu_subtree; ++bi) {
        const HostSplitNode &u =
            nodes[static_cast<std::size_t>(frontier[static_cast<std::size_t>(bi)])];
        const int sig_sum = u.dim[0] + u.dim[1] + u.dim[2];
        const std::int64_t vol = static_cast<std::int64_t>(u.dim[0]) *
                                 static_cast<std::int64_t>(u.dim[1]) *
                                 static_cast<std::int64_t>(u.dim[2]);
        if (sig_sum > kMaxGpuSubtreeSigInts || u.dim[0] > kMaxGpuSubtreeAxisDim ||
            u.dim[1] > kMaxGpuSubtreeAxisDim || u.dim[2] > kMaxGpuSubtreeAxisDim ||
            vol > 8192) {
          all_fit_gpu_subtree = false;
        }
      }

      if (all_fit_gpu_subtree) {
        h_sub_roots.resize(static_cast<std::size_t>(nb));
        for (int bi = 0; bi < nb; ++bi) {
          const HostSplitNode &u =
              nodes[static_cast<std::size_t>(frontier[static_cast<std::size_t>(bi)])];
          const FlagGridDesc &gd =
              h_grids[static_cast<std::size_t>(flagged_idx[static_cast<std::size_t>(u.parent_k)])];
          GpuSubtreeNode &rn = h_sub_roots[static_cast<std::size_t>(bi)];
          rn.act_off = gd.act_off;
          rn.p_nx = gd.nx;
          rn.p_aplane = gd.aplane;
          rn.parent_k = u.parent_k;
          for (int d = 0; d < 3; ++d) {
            rn.lo[d] = u.lo[d];
            rn.dim[d] = u.dim[d];
            rn.start_idx[d] = u.start_idx[d];
            rn.end_idx[d] = u.end_idx[d];
            rn.left[d] = u.left[d];
            rn.right[d] = u.right[d];
          }
        }
        const std::size_t roots_bytes =
            enzo::staging::align128(static_cast<std::size_t>(nb) * sizeof(GpuSubtreeNode));
        if (roots_bytes > wave_in_cap) {
          wave_in_cap = std::max(roots_bytes, wave_in_cap * 2u);
          wave_in_buf.emplace(wave_in_cap);
        }
        std::memcpy(wave_in_buf->host(), h_sub_roots.data(),
                    static_cast<std::size_t>(nb) * sizeof(GpuSubtreeNode));
        wave_in_buf->upload(roots_bytes, level, enzo::target::FieldGroupIndex::kCount);

        const std::size_t off_cnt = 0;
        const std::size_t bytes_cnt = static_cast<std::size_t>(nb) * sizeof(int);
        const std::size_t off_q = enzo::staging::align128(bytes_cnt);
        const std::size_t bytes_q = static_cast<std::size_t>(nb) *
                                    static_cast<std::size_t>(kMaxGpuSubtreeNodes) *
                                    sizeof(GpuSubtreeNode);
        const std::size_t dl_bytes = off_q + bytes_q;
        const std::size_t off_sig = enzo::staging::align128(dl_bytes);
        const std::size_t bytes_sig = static_cast<std::size_t>(nb) *
                                      static_cast<std::size_t>(kMaxGpuSubtreeSigInts) * sizeof(int);
        const std::size_t off_d2 = enzo::staging::align128(off_sig + bytes_sig);
        const std::size_t bytes_d2 = static_cast<std::size_t>(nb) *
                                     static_cast<std::size_t>(kMaxGpuSubtreeAxisDim) * sizeof(int);
        const std::size_t tot_out_bytes = enzo::staging::align128(off_d2 + bytes_d2);
        if (tot_out_bytes > wave_sig_cap) {
          wave_sig_cap = std::max(tot_out_bytes, wave_sig_cap * 2u);
          wave_sig_buf.emplace(wave_sig_cap);
        }

        const auto *d_roots = reinterpret_cast<const GpuSubtreeNode *>(
            enzo::target::unified_memory_compiled() ? wave_in_buf->host() : wave_in_buf->device());
        std::uint8_t *d_out_base =
            enzo::target::unified_memory_compiled() ? wave_sig_buf->host() : wave_sig_buf->device();
        auto *d_out_cnt = reinterpret_cast<int *>(d_out_base + off_cnt);
        auto *d_q_all = reinterpret_cast<GpuSubtreeNode *>(d_out_base + off_q);
        auto *d_sig_all = reinterpret_cast<int *>(d_out_base + off_sig);
        auto *d_d2_all = reinterpret_cast<int *>(d_out_base + off_d2);

        complete_proto_subtrees_device(d_act, d_roots, nb, subtree_prm, d_q_all, d_sig_all,
                                       d_d2_all, d_out_cnt);
        wave_sig_buf->download_slice(0, dl_bytes, level, enzo::target::FieldGroupIndex::kCount);

        const auto *h_out_cnt = reinterpret_cast<const int *>(wave_sig_buf->host() + off_cnt);
        const auto *h_q_all =
            reinterpret_cast<const GpuSubtreeNode *>(wave_sig_buf->host() + off_q);
        next_frontier.clear();
        for (int bi = 0; bi < nb; ++bi) {
          const int nid = frontier[static_cast<std::size_t>(bi)];
          const int lcnt = h_out_cnt[bi];
          if (lcnt < 0) {
            next_frontier.push_back(nid);
            continue;
          }
          const GpuSubtreeNode *q_leaves =
              h_q_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeNodes);
          auto to_host_leaf = [](const GpuSubtreeNode &gn) noexcept -> HostSplitNode {
            HostSplitNode hn{};
            hn.parent_k = gn.parent_k;
            for (int d = 0; d < 3; ++d) {
              hn.lo[d] = gn.lo[d];
              hn.dim[d] = gn.dim[d];
              hn.start_idx[d] = gn.start_idx[d];
              hn.end_idx[d] = gn.end_idx[d];
              hn.left[d] = gn.left[d];
              hn.right[d] = gn.right[d];
            }
            hn.first_child = -1;
            hn.num_children = 0;
            return hn;
          };
          if (lcnt == 1) {
            nodes[static_cast<std::size_t>(nid)] = to_host_leaf(q_leaves[0]);
          } else {
            HostSplitNode &un = nodes[static_cast<std::size_t>(nid)];
            un.first_child = static_cast<int>(child_ids.size());
            un.num_children = lcnt;
            for (int li = 0; li < lcnt; ++li) {
              const int cid = static_cast<int>(nodes.size());
              nodes.push_back(to_host_leaf(q_leaves[li]));
              child_ids.push_back(cid);
            }
          }
        }
        if (next_frontier.empty()) {
          frontier.clear();
          break;
        }
        allow_gpu_subtree = false;
        frontier.swap(next_frontier);
        continue;
      }
      allow_gpu_subtree = true;

      h_boxes.resize(static_cast<std::size_t>(nb));
      h_team_offs.resize(static_cast<std::size_t>(nb) + 1u);
      h_team_offs[0] = 0;

      int total_sig_ints = 0;
      bool need_zero_sigs = false;
      for (int bi = 0; bi < nb; ++bi) {
        const HostSplitNode &u = nodes[static_cast<std::size_t>(frontier[static_cast<std::size_t>(bi)])];
        const FlagGridDesc &gd =
            h_grids[static_cast<std::size_t>(flagged_idx[static_cast<std::size_t>(u.parent_k)])];
        GpuProtoBoxDesc &bd = h_boxes[static_cast<std::size_t>(bi)];
        bd.act_off = gd.act_off;
        bd.p_nx = gd.nx;
        bd.p_aplane = gd.aplane;
        bd.lo0 = u.lo[0];
        bd.lo1 = u.lo[1];
        bd.lo2 = u.lo[2];
        bd.dim0 = u.dim[0];
        bd.dim1 = u.dim[1];
        bd.dim2 = u.dim[2];
        bd.sig_off0 = total_sig_ints;
        total_sig_ints += bd.dim0;
        bd.sig_off1 = total_sig_ints;
        total_sig_ints += bd.dim1;
        bd.sig_off2 = total_sig_ints;
        total_sig_ints += bd.dim2;

        const int n_rows = bd.dim1 * bd.dim2;
        const std::int64_t vol = static_cast<std::int64_t>(bd.dim0) * static_cast<std::int64_t>(n_rows);
        int nt = 1;
        if (vol > 16384 && n_rows > 1) {
          const int want = static_cast<int>((vol + 16383) / 16384);
          nt = std::min(n_rows, std::min(want, 256));
        }
        bd.num_teams = nt;
        if (nt > 1 || (bd.dim0 + bd.dim1 + bd.dim2) > kMaxTeamSigInts) {
          need_zero_sigs = true;
        }
        h_team_offs[static_cast<std::size_t>(bi) + 1u] =
            h_team_offs[static_cast<std::size_t>(bi)] + nt;
      }

      const int total_teams = h_team_offs.back();
      const std::size_t off_boxes = 0;
      const std::size_t bytes_boxes = static_cast<std::size_t>(nb) * sizeof(GpuProtoBoxDesc);
      const std::size_t off_toffs = enzo::staging::align128(bytes_boxes);
      const std::size_t bytes_toffs =
          (static_cast<std::size_t>(nb) + 1u) * sizeof(std::int32_t);
      const std::size_t in_bytes = enzo::staging::align128(off_toffs + bytes_toffs);
      if (in_bytes > wave_in_cap) {
        wave_in_cap = std::max(in_bytes, wave_in_cap * 2u);
        wave_in_buf.emplace(wave_in_cap);
      }
      std::uint8_t *h_in = wave_in_buf->host();
      std::memcpy(h_in + off_boxes, h_boxes.data(), bytes_boxes);
      std::memcpy(h_in + off_toffs, h_team_offs.data(), bytes_toffs);
      wave_in_buf->upload(in_bytes, level, enzo::target::FieldGroupIndex::kCount);

      const std::size_t sig_bytes =
          static_cast<std::size_t>(std::max(1, total_sig_ints)) * sizeof(int);
      const std::size_t aligned_sig_bytes = enzo::staging::align128(sig_bytes);
      if (aligned_sig_bytes > wave_sig_cap) {
        wave_sig_cap = std::max(aligned_sig_bytes, wave_sig_cap * 2u);
        wave_sig_buf.emplace(wave_sig_cap);
      }
      std::uint8_t *d_in_base =
          enzo::target::unified_memory_compiled() ? wave_in_buf->host() : wave_in_buf->device();
      int *d_sigs = reinterpret_cast<int *>(
          enzo::target::unified_memory_compiled() ? wave_sig_buf->host() : wave_sig_buf->device());
      if (need_zero_sigs) {
        if (enzo::target::unified_memory_compiled()) {
          std::memset(d_sigs, 0, sig_bytes);
        } else {
          enzo::device_pool::zero_device_slab(d_sigs, sig_bytes);
        }
      }

      const auto *d_boxes = reinterpret_cast<const GpuProtoBoxDesc *>(d_in_base + off_boxes);
      const auto *d_toffs = reinterpret_cast<const std::int32_t *>(d_in_base + off_toffs);
      compute_proto_box_signatures_device(d_act, d_boxes, d_toffs, nb, total_teams, d_sigs);

      wave_sig_buf->download_slice(0, sig_bytes, level, enzo::target::FieldGroupIndex::kCount);
      const int *h_sigs = reinterpret_cast<const int *>(wave_sig_buf->host());

      next_frontier.clear();
      for (int bi = 0; bi < nb; ++bi) {
        const int nid = frontier[static_cast<std::size_t>(bi)];
        HostSplitNode u = nodes[static_cast<std::size_t>(nid)];
        const GpuProtoBoxDesc &bd = h_boxes[static_cast<std::size_t>(bi)];
        const int *sig_ptr[3] = {h_sigs + bd.sig_off0, h_sigs + bd.sig_off1, h_sigs + bd.sig_off2};

        /* 1) ShrinkToMinimumSize(): strip leading/trailing zero-signature planes. */
        bool move_flag = false;
        int start_new[3] = {0, 0, 0};
        int end_new[3] = {0, 0, 0};
        int first_nz[3] = {0, 0, 0};
        for (int d = 0; d < 3; ++d) {
          const int *sd = sig_ptr[d];
          int i0 = 0;
          while (i0 < u.dim[d] && sd[i0] == 0) {
            ++i0;
          }
          if (i0 == u.dim[d]) {
            ENZO_FAIL("No flagged cells in ProtoSubgrid!");
          }
          int i1 = u.dim[d] - 1;
          while (i1 >= 0 && sd[i1] == 0) {
            --i1;
          }
          if (i0 != 0 || i1 != u.dim[d] - 1) {
            move_flag = true;
          }
          first_nz[d] = i0;
          start_new[d] = i0 + u.start_idx[d];
          end_new[d] = i1 + u.start_idx[d];
        }
        if (move_flag) {
          for (int d = 0; d < 3; ++d) {
            const int new_dim = end_new[d] - start_new[d] + 1;
            const FLOAT cw = (u.right[d] - u.left[d]) / static_cast<FLOAT>(u.dim[d]);
            u.dim[d] = new_dim;
            u.left[d] = u.left[d] + static_cast<FLOAT>(start_new[d] - u.start_idx[d]) * cw;
            u.right[d] = u.left[d] + static_cast<FLOAT>(u.dim[d]) * cw;
            sig_ptr[d] += first_nz[d];
            u.lo[d] += first_nz[d];
            u.start_idx[d] = start_new[d];
            u.end_idx[d] = end_new[d];
          }
        }

        /* 2) AcceptableSubgrid() check on shrunk box. */
        int num_flagged = 0;
        for (int i = 0; i < u.dim[0]; ++i) {
          num_flagged += sig_ptr[0][i];
        }
        int size = 1;
        bool too_wide = false;
        for (int d = 0; d < 3; ++d) {
          size *= u.dim[d];
          if (u.dim[d] >= half_max_dir) {
            too_wide = true;
          }
        }
        bool acceptable = false;
        if (!too_wide) {
          const Real efficiency = static_cast<Real>(num_flagged) / static_cast<Real>(size);
          if (static_cast<Real>(size) <= min_edge_cubed) {
            acceptable = true;
          } else if (size > MaximumSubgridSize && NumberOfProcessors > 1) {
            acceptable = false;
          } else if (efficiency > MinimumEfficiency) {
            acceptable = true;
          }
        }

        if (acceptable) {
          nodes[static_cast<std::size_t>(nid)] = u;
          continue;
        }

        /* 3) Sort dimensions descending (exact ReturnNthLongestDimension tie-breaking). */
        int temp_dim[3] = {u.dim[0], u.dim[1], u.dim[2]};
        int order[3] = {0, 1, 2};
        for (int pass = 0; pass < 2; ++pass) {
          for (int d = 0; d < 2; ++d) {
            if (temp_dim[d] < temp_dim[d + 1]) {
              std::swap(temp_dim[d], temp_dim[d + 1]);
              std::swap(order[d], order[d + 1]);
            }
          }
        }

        /* 4) Zero-signature partitioning from longest to shortest dimension. */
        int split_zero_dim = -1;
        for (int oi = 0; oi < 3; ++oi) {
          const int dim = order[oi];
          const int *sd = sig_ptr[dim];
          const int dlen = u.dim[dim];
          zero_runs.clear();
          int idx = 0;
          while (idx < dlen) {
            if (sd[idx] != 0) {
              const int r_start = u.start_idx[dim] + idx;
              while (idx < dlen && sd[idx] != 0) {
                ++idx;
              }
              zero_runs.push_back({r_start, u.start_idx[dim] + idx - 1});
            }
            ++idx;
          }
          if (zero_runs.size() > 1u) {
            split_zero_dim = dim;
            break;
          }
        }

        if (split_zero_dim >= 0) {
          u.first_child = static_cast<int>(child_ids.size());
          u.num_children = static_cast<int>(zero_runs.size());
          nodes[static_cast<std::size_t>(nid)] = u;
          for (const auto &zr : zero_runs) {
            const int cid = static_cast<int>(nodes.size());
            nodes.push_back(make_split_child(u, split_zero_dim, zr[0], zr[1]));
            child_ids.push_back(cid);
            next_frontier.push_back(cid);
          }
          continue;
        }

        /* 5) LargeAxisRatioCheck + SecondDerivative inflection cut + half-split fallback. */
        const int dim_long = order[0];
        const int dim_short = order[2];
        int strongest_dim = -1;
        int split_ends[6][2] = {};

        if (static_cast<Real>(u.dim[dim_long]) / static_cast<Real>(u.dim[dim_short]) >
            CriticalGridRatio) {
          strongest_dim = dim_long;
          const int center = (u.dim[dim_long] - 1) / 2;
          split_ends[dim_long * 2][0] = u.start_idx[dim_long];
          split_ends[dim_long * 2][1] = u.start_idx[dim_long] + center;
          split_ends[dim_long * 2 + 1][0] =
              enzo::min(split_ends[dim_long * 2][1] + 1, u.end_idx[dim_long]);
          split_ends[dim_long * 2 + 1][1] = u.end_idx[dim_long];
        } else {
          const int dim = order[0];
          int zc_strength = 0;
          const int center = (u.dim[dim] - 1) / 2;
          int zc_pos = center;
          split_ends[dim * 2][0] = u.start_idx[dim];
          split_ends[dim * 2 + 1][1] = u.end_idx[dim];
          if (u.dim[dim] < 4) {
            split_ends[dim * 2][1] = u.start_idx[dim] + center;
            split_ends[dim * 2 + 1][0] = enzo::min(split_ends[dim * 2][1] + 1, u.end_idx[dim]);
          } else {
            const int *sd = sig_ptr[dim];
            d2_buf.resize(static_cast<std::size_t>(u.dim[dim]));
            for (int i = 1; i < u.dim[dim] - 1; ++i) {
              d2_buf[static_cast<std::size_t>(i)] = sd[i - 1] - 2 * sd[i] + sd[i + 1];
            }
            for (int i = 1; i < u.dim[dim] - 2; ++i) {
              const int a = d2_buf[static_cast<std::size_t>(i)];
              const int b = d2_buf[static_cast<std::size_t>(i + 1)];
              if (static_cast<std::int64_t>(a) * static_cast<std::int64_t>(b) <= 0) {
                const int strength = enzo::abs(a - b);
                if (strength > zc_strength ||
                    (strength == zc_strength &&
                     enzo::abs(center - i) < enzo::abs(center - zc_pos))) {
                  zc_strength = strength;
                  zc_pos = i;
                }
              }
            }
            split_ends[dim * 2][1] = split_ends[dim * 2][0] + zc_pos;
            split_ends[dim * 2 + 1][0] = split_ends[dim * 2][0] + zc_pos + 1;
          }
          const int min_new_w = enzo::min(split_ends[dim * 2][1] - split_ends[dim * 2][0],
                                          split_ends[dim * 2 + 1][1] - split_ends[dim * 2 + 1][0]);
          if (zc_strength > -1 && min_new_w > MinimumSubgridEdge) {
            strongest_dim = dim;
          }
          if (strongest_dim < 0 &&
              static_cast<Real>(u.dim[dim_long]) / static_cast<Real>(u.dim[dim_short]) >
                  Real(0.0)) {
            strongest_dim = dim_long;
            const int c2 = (u.dim[dim_long] - 1) / 2;
            split_ends[dim_long * 2][0] = u.start_idx[dim_long];
            split_ends[dim_long * 2][1] = u.start_idx[dim_long] + c2;
            split_ends[dim_long * 2 + 1][0] =
                enzo::min(split_ends[dim_long * 2][1] + 1, u.end_idx[dim_long]);
            split_ends[dim_long * 2 + 1][1] = u.end_idx[dim_long];
          }
          if (strongest_dim < 0) {
            ENZO_FAIL("Error in IdentifyNewSubgridsBySignature.");
          }
        }

        u.first_child = static_cast<int>(child_ids.size());
        u.num_children = 2;
        nodes[static_cast<std::size_t>(nid)] = u;
        const int cid0 = static_cast<int>(nodes.size());
        nodes.push_back(make_split_child(u, strongest_dim, split_ends[strongest_dim * 2][0],
                                         split_ends[strongest_dim * 2][1]));
        const int cid1 = static_cast<int>(nodes.size());
        nodes.push_back(make_split_child(u, strongest_dim, split_ends[strongest_dim * 2 + 1][0],
                                         split_ends[strongest_dim * 2 + 1][1]));
        child_ids.push_back(cid0);
        child_ids.push_back(cid1);
        next_frontier.push_back(cid0);
        next_frontier.push_back(cid1);
      }

      frontier.swap(next_frontier);
    }

    /* Emit leaf subgrids per parent grid in exact identify_subgrids_serial queue order, then
       construct all HierarchyEntry + grid objects in parallel across all host OpenMP threads! */
    std::vector<int> flat_leaf_nodes;
    flat_leaf_nodes.reserve(nodes.size());
    std::vector<int> parent_leaf_offs(static_cast<std::size_t>(nflag) + 1u, 0);
    std::vector<int> serial_q;
    serial_q.reserve(256);

    for (int k = 0; k < nflag; ++k) {
      serial_q.assign(1u, k);
      for (std::size_t qi = 0; qi < serial_q.size(); ++qi) {
        int cur = serial_q[qi];
        while (nodes[static_cast<std::size_t>(cur)].num_children > 0) {
          const HostSplitNode &cn = nodes[static_cast<std::size_t>(cur)];
          for (int j = 1; j < cn.num_children; ++j) {
            serial_q.push_back(child_ids[static_cast<std::size_t>(cn.first_child + j)]);
          }
          cur = child_ids[static_cast<std::size_t>(cn.first_child)];
          serial_q[qi] = cur;
        }
        flat_leaf_nodes.push_back(cur);
      }
      parent_leaf_offs[static_cast<std::size_t>(k) + 1u] = static_cast<int>(flat_leaf_nodes.size());
    }

    const int total_subgrids = static_cast<int>(flat_leaf_nodes.size());
    if (total_subgrids > 0) {
      std::vector<HierarchyEntry *> created_entries(static_cast<std::size_t>(total_subgrids),
                                                    nullptr);
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (total_subgrids >= 16) schedule(static)
#endif
      for (int si = 0; si < total_subgrids; ++si) {
        exc_guard.run([&]() -> int {
          const HostSplitNode &leaf =
              nodes[static_cast<std::size_t>(flat_leaf_nodes[static_cast<std::size_t>(si)])];
          const int gi = flagged_idx[static_cast<std::size_t>(leaf.parent_k)];
          HierarchyEntry *ParentHE = local_entries[static_cast<std::size_t>(gi)];
          grid *ParentGrid = ParentHE->GridData;

          int refined_dims[MAX_DIMENSION] = {1, 1, 1};
          FLOAT left_edge[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
          FLOAT right_edge[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
          for (int d = 0; d < 3; ++d) {
            refined_dims[d] = leaf.dim[d] * RefineBy + 2 * NumberOfGhostZones;
            left_edge[d] = leaf.left[d];
            right_edge[d] = leaf.right[d];
          }

          HierarchyEntry *ThisGrid = new HierarchyEntry;
          ThisGrid->NextGridNextLevel = NULL;
          ThisGrid->NextGridThisLevel = NULL;
          ThisGrid->ParentGrid = ParentHE;
          ThisGrid->GridData = new grid;
          ThisGrid->GridData->InheritProperties(ParentGrid);
          ThisGrid->GridData->PrepareGrid(3, refined_dims, left_edge, right_edge, 0);
          ThisGrid->GridData->SetProcessorNumber(MyProcessorNumber);
          created_entries[static_cast<std::size_t>(si)] = ThisGrid;
          return SUCCESS;
        });
      }
      exc_guard.check_or_rethrow();

      for (int k = 0; k < nflag; ++k) {
        const int sbeg = parent_leaf_offs[static_cast<std::size_t>(k)];
        const int send = parent_leaf_offs[static_cast<std::size_t>(k) + 1u];
        if (send <= sbeg) {
          continue;
        }
        const int gi = flagged_idx[static_cast<std::size_t>(k)];
        HierarchyEntry *ParentHE = local_entries[static_cast<std::size_t>(gi)];
        ParentHE->NextGridNextLevel = created_entries[static_cast<std::size_t>(sbeg)];
        for (int si = sbeg; si + 1 < send; ++si) {
          created_entries[static_cast<std::size_t>(si)]->NextGridThisLevel =
              created_entries[static_cast<std::size_t>(si + 1)];
        }
      }
    }
  }

  return true;
}
