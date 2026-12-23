/***********************************************************************
/
/  MORAY RADIATIVE TRANSFER SCALAR WORK PRIOR & 2-STATE KALMAN COST MODEL
/  (PR 12: perf/moray-rt-load-balancing)
/
/  PURPOSE:
/    1. Retires the permanent 3D BaryonField[RaySegments] memory tax (~3 GiB
/       RAM + ~3 GiB VRAM) in favor of per-grid scalar uint64_t segment counts
/       inherited via volume-overlap weighting across RebuildHierarchy.
/    2. Clustering-aware analytical cold-start prior (EstimateColdStartRaySegments)
/       accounting for sub-cell birth coalescing and PauseRadius solid-angle
/       saturation (<= RaysPerCell * N_cells outside r_merge) on step 1,
/       restarts, and fresh star-cluster birth bursts.
/    3. 2-state online RLS / Kalman cost predictor (RTCostKalman) mapping
/       predicted ray segments and active H II coupled-chemistry cells into
/       calibrated wall-clock seconds [theta_seg, theta_cpl] > 0 from rank-level
/       timings (with zero per-grid GPU synchronizations and a deterministic
/       structural mode under CostModel = 0 or ENZO_DETERMINISTIC_LB = 1).
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_RT_COST_MODEL_H_
#define ENZO_RT_COST_MODEL_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTypes.h"

struct LevelHierarchyEntry;
struct HierarchyEntry;
struct TopGridData;
struct ChainingMeshStructure;

namespace enzo::rt {

inline constexpr double kDefaultThetaSegCpuSec = 3.5e-8;
inline constexpr double kDefaultThetaSegGpuSec = 2.0e-9;
inline constexpr double kDefaultThetaCplCpuSec = 1.2e-6;
inline constexpr double kDefaultThetaCplGpuSec = 4.5e-8;

inline constexpr double kMinThetaSegSec = 1.0e-11;
inline constexpr double kMaxThetaSegSec = 1.0e-3;
inline constexpr double kMinThetaCplSec = 1.0e-10;
inline constexpr double kMaxThetaCplSec = 1.0e-2;

struct RTGridGeomPOD {
  int level = 0;
  int active_dims[3] = {1, 1, 1};
  enzo::Coord left_edge[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                              static_cast<enzo::Coord>(0)};
  enzo::Coord right_edge[3] = {static_cast<enzo::Coord>(1), static_cast<enzo::Coord>(1),
                               static_cast<enzo::Coord>(1)};
  enzo::Real dx = static_cast<enzo::Real>(1);

  std::int64_t active_cells() const noexcept {
    const std::int64_t nx = (active_dims[0] > 1) ? active_dims[0] : 1;
    const std::int64_t ny = (active_dims[1] > 1) ? active_dims[1] : 1;
    const std::int64_t nz = (active_dims[2] > 1) ? active_dims[2] : 1;
    return nx * ny * nz;
  }
};

struct RTSourcePriorPOD {
  enzo::Coord pos[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                        static_cast<enzo::Coord>(0)};
  double lum_eff = 0.0;
  enzo::Real r_merge = static_cast<enzo::Real>(1.0e30);
  int host_grid = -1;
  int cluster_id = -1;
};

struct RTRankTimingSample {
  double t_transport_sec = 0.0;
  double t_coupled_sec = 0.0;
  double sum_ray_segments = 0.0;
  double sum_coupled_cells = 0.0;
};

// Returns true when ENZO_DETERMINISTIC_LB=1 is set in the environment.
bool IsDeterministicRTLB() noexcept;

// Clustering-aware analytical cold-start & new-source segment estimator.
// Combines observed `prior_ray_segments[g]` (from the previous RT step or overlap-inherited across
// RebuildHierarchy) with analytical near-field HEALPix splitting inside hosted source patches and
// solid-angle-saturated far-field shell estimates (<= rays_per_cell * N_cells(g) outside r_merge).
void EstimatePredictedRaySegments(const RTGridGeomPOD *grids, int num_grids,
                                  const std::uint64_t *prior_ray_segments,
                                  const std::uint8_t *prior_has_radiation,
                                  const RTSourcePriorPOD *sources, int num_sources,
                                  int initial_healpix_level, enzo::Real rays_per_cell,
                                  enzo::Coord max_ray_radius, const enzo::Real dom_width[3],
                                  bool periodic_bc, std::vector<double> &out_pred_segments);

// 2-state online RLS / Kalman filter estimating [theta_seg, theta_cpl] > 0 in wall-clock seconds.
class RTCostKalman {
 public:
  RTCostKalman() noexcept { Reset(false); }

  void Reset(bool gpu_active) noexcept;

  void UpdateFromRankSamples(const RTRankTimingSample *samples, int num_ranks,
                             bool gpu_active) noexcept;

  double PredictTransportSec(double pred_ray_segments, bool deterministic,
                             bool gpu_active) const noexcept;

  double PredictCoupledSec(double active_cells, bool has_radiation, bool coupled_enabled,
                           bool deterministic, bool gpu_active) const noexcept;

  double PredictTotalSec(double pred_ray_segments, double active_cells, bool has_radiation,
                         bool coupled_enabled, bool deterministic, bool gpu_active) const noexcept {
    return PredictTransportSec(pred_ray_segments, deterministic, gpu_active) +
           PredictCoupledSec(active_cells, has_radiation, coupled_enabled, deterministic,
                             gpu_active);
  }

  double theta_seg() const noexcept { return theta_seg_; }
  double theta_cpl() const noexcept { return theta_cpl_; }
  std::uint64_t update_count() const noexcept { return updates_; }

 private:
  double theta_seg_ = kDefaultThetaSegCpuSec;
  double theta_cpl_ = kDefaultThetaCplCpuSec;
  double var_seg_ = 1.0e-14;
  double var_cpl_ = 1.0e-11;
  std::uint64_t updates_ = 0;
  bool initialized_ = false;
  bool last_gpu_active_ = false;
};

RTCostKalman &GlobalRTCostKalman() noexcept;

// Volume-overlap-weighted inheritance of scalar RTRaySegmentsLastStep from old fine grids onto
// newly rebuilt subgrids during RebuildHierarchy (active across all LoadBalancing modes).
void InheritRTRaySegmentsOnRebuild(LevelHierarchyEntry *old_grids,
                                   HierarchyEntry *const *new_subgrids, int num_subgrids,
                                   TopGridData *meta_data, ChainingMeshStructure &chaining_mesh);

}  // namespace enzo::rt

#endif  // ENZO_RT_COST_MODEL_H_
