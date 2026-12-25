/***********************************************************************
/
/  PARTICLE-AGNOSTIC DISTRIBUTED MULTI-GRID SPHERE ENGINE
/
/  PURPOSE:
/    Eliminates per-star blocking MPI_Allreduce shell loops, O(N_fb * N_grids)
/    feedback scans, serial per-(star, grid) GPU launches, and O(N^2) global
/    Allgatherv candidate merges across Star and ActiveParticle
/    (SmartStar / AccretingParticle) via three protocols:
/
/      1. Multi-Grid Sinks (GatherMultiGridRadialShells & ExecuteMultiGridSinks):
/         - 1-pass K-bin (K <= 16) radial shell histogram gather using
/           HierarchyAABBIndex + SparseExchangeNBX (<5% seam spheres).
/         - 2-phase fractional-claim conserved mass/momentum/metal drain
/           clamping overlapping sinks by w_c = min(1, m_avail / sum dm_a)
/           at fixed magnetic 0.5*B^2 (or ascending-PINT replay when
/           StarOverlapMode == 1).
/      2. Multi-Grid Sources (ExecuteMultiGridSources):
/         - 1-way SparseExchangeNBX scatter of compact SphereSourceProxyPODs
/           + per-grid PINT-sorted CSR proxy lists + tight sub-brick tiles
/           + 1 cell-parallel GPU/OpenMP kernel per level (zero float atomics,
/           maxLOCAL=0, MALLOC_FREE=0, maxSTACK=0).
/      3. Spatial-Hash Candidate Merging (MergeClusteredCandidates):
/         - Linear-time O(N_local) spatial hash (h = r_merge_max) + 1-hop
/           SparseExchangeNBX boundary halo + deterministic PINT Union-Find.
/
************************************************************************/

#ifndef ENZO_PARTICLES_DISTRIBUTED_SPHERE_ENGINE_H_
#define ENZO_PARTICLES_DISTRIBUTED_SPHERE_ENGINE_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoSubgridKernels.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

struct LevelHierarchyEntry;
struct TopGridData;

namespace enzo::particles {

inline constexpr int kMaxRadialBins = 16;
ENZO_BEGIN_DECLARE_TARGET
inline constexpr int kNumColourChannels = enzo::subgrid::kNumColourChannels;
ENZO_END_DECLARE_TARGET

// =====================================================================
// Protocol 1A: Batched K-Bin Radial Shell Histogram Gather
// =====================================================================

struct RadialShellRequest {
  PINT source_id = -1;
  Coord pos[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  int min_level = 0;
  int max_level = MAX_DEPTH_OF_HIERARCHY - 1;
  int num_bins = 0;  // 1 .. kMaxRadialBins; bin b covers [bin_edges[b], bin_edges[b+1])
  Real bin_edges[kMaxRadialBins + 1] = {};
  bool need_inv_r2 = true;  // set false when caller does not read inv_r2_sum[]
};

struct RadialShellHistogram {
  double vol_code[kMaxRadialBins] = {};
  double mass_msun[kMaxRadialBins] = {};
  double cold_mass_msun[kMaxRadialBins] = {};
  double metal_z2_msun[kMaxRadialBins] = {};
  double colour_z3_msun[kMaxRadialBins] = {};
  double colour_mass_msun[kNumColourChannels][kMaxRadialBins] = {};
  double mom_msun_codevel[3][kMaxRadialBins] = {};
  double inv_r2_sum[kMaxRadialBins] = {};
};

// Evaluates `local_requests` (which may differ in count across ranks, including 0 on some ranks)
// collectively across all MPI ranks with 0 global Allreduce collectives (1 NBX query/reply round
// trip when NumberOfProcessors > 1).
int GatherMultiGridRadialShells(LevelHierarchyEntry *LevelArray[], int call_level,
                                const std::vector<RadialShellRequest> &local_requests,
                                std::vector<RadialShellHistogram> &local_results_out);

// =====================================================================
// Protocol 1B: 2-Phase Fractional-Claim Conserved Multi-Grid Sink Drain
// =====================================================================

enum class SinkDrainKinematics : std::uint8_t {
  kComovingMomentumTransfer = 0,    // v_gas unchanged; drained momentum returned to sink
  kLegacyMbhZeroMomentumBoost = 1,  // v_gas *= rho_old / rho_new (Grid_SubtractAccretedMass)
};

enum class SinkDrainProfile : std::uint8_t {
  kFractionalOfCellMass = 0,  // requested drho = rho_old * min(drain_fraction, max_cell_frac)
  kUniformDensityDelta = 1,   // requested drho = min(uniform_drho, rho_old * max_cell_frac)
  kGaussianKernelMass = 2,    // SmartStar: w = (rho * V_cell) * exp(-r^2/r_k^2) * kernel_norm
  kGaussianKernelVolume = 3,  // AccretingParticle: w = exp(-r^2/r_k^2) * kernel_norm
};

struct SphereSinkRequest {
  PINT sink_id = -1;
  Coord pos[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Real radius = static_cast<Real>(0);
  Real drain_fraction = static_cast<Real>(0);  // used by kFractionalOfCellMass
  Real uniform_drho = static_cast<Real>(0);    // used by kUniformDensityDelta [code density]
  Real kernel_radius = static_cast<Real>(0);   // used by kGaussianKernel*
  double kernel_norm = 0.0;                    // used by kGaussianKernel*
  double requested_mass_code = 0.0;            // mdot * dt [code mass], used by kGaussianKernel*
  Real max_cell_fraction =
      static_cast<Real>(0.9);  // e.g., 0.1 for MBH max(1-Sub, 0.9), 0.9-1.0 general
  Real rho_floor_override = static_cast<Real>(0);  // <= 0 uses max(DensityFloor, tiny_number)
  int min_level = 0;
  int max_level = MAX_DEPTH_OF_HIERARCHY - 1;
  bool include_ghost_zones = true;
  bool skip_under_subgrid_for_accounting = true;
  SinkDrainProfile profile = SinkDrainProfile::kFractionalOfCellMass;
  SinkDrainKinematics kinematics = SinkDrainKinematics::kComovingMomentumTransfer;
};

struct SphereSinkResult {
  double drained_mass_msun = 0.0;
  double drained_mom_msun_codevel[3] = {0.0, 0.0, 0.0};
  double drained_metal_msun = 0.0;
  std::int64_t cells_modified = 0;
  bool any_cell_clamped = false;
};

int ExecuteMultiGridSinks(LevelHierarchyEntry *LevelArray[], int call_level,
                          const std::vector<SphereSinkRequest> &local_requests,
                          std::vector<SphereSinkResult> &local_results_out,
                          int overlap_mode_override = -1);

struct AccretionSphereQuery {
  PINT sink_id = -1;
  Coord pos[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Real vel[3] = {static_cast<Real>(0), static_cast<Real>(0), static_cast<Real>(0)};
  Real radius = static_cast<Real>(0);
  Real kernel_radius = static_cast<Real>(0);
  int level = 0;
};

struct AccretionSphereStats {
  double weight_sum = 0.0;
  double weighted_density_sum = 0.0;
  double weighted_temp_sum = 0.0;
  double unweighted_temp_sum = 0.0;
  double total_gas_mass_code = 0.0;
  double gauss_inward_mdot_code = 0.0;
  double surface_inflow_sum = 0.0;
  double vorticity_shell_sum[3] = {0.0, 0.0, 0.0};
  std::int64_t active_cells = 0;
  std::int64_t surface_cells = 0;
  std::int64_t vorticity_shell_cells = 0;
};

int GatherMultiGridAccretionSpheres(LevelHierarchyEntry *LevelArray[], int level,
                                    const std::vector<AccretionSphereQuery> &local_queries,
                                    std::vector<AccretionSphereStats> &local_stats_out);

// =====================================================================
// Protocol 2: 1-Way NBX Proxy Scatter + Cell-Parallel Multi-Grid Sources
// =====================================================================

ENZO_BEGIN_DECLARE_TARGET

enum class DistributedSourceMode : std::int32_t {
  kSupernova = 0,         // SUPERNOVA or CONT_SUPERNOVA
  kMbhThermal = 1,        // MBH_THERMAL (volumetric thermal energy d(rho*e_int))
  kStroemgren = 2,        // STROEMGREN
  kFormation = 3,         // FORMATION
  kColorField = 4,        // COLOR_FIELD
  kThermalSpecific = 5,   // Specific thermal energy injection d(e_int) = ramp * factor * u_spec
  kThermalOverwrite = 6,  // Legacy HII thermal overwrite e_int = min(max_ge, u_target) inside 1.2*R
  kIndividualStarFeedback =
      7,  // Exact normalized overlap + conserved momentum & multi-element yields
};

struct SphereSourceProxyPOD {
  Coord pos[3];
  Real vel[3];
  double ejecta_density;        // kIndividualStarFeedback: total ejecta mass [code mass]
  double ejecta_metal_density;  // kIndividualStarFeedback: total metal mass [code mass]
  double
      ejecta_thermal_energy;  // kIndividualStarFeedback: thermal share (1-f_kin)*E_fb [code energy]
  double mass_volume_scale;   // <= 0 => auto-calibrated V0 / V_leaf across [min_level, max_level]
  double energy_volume_scale;  // <= 0 => auto-calibrated V0 / V_ramp across [min_level, max_level]
  double formation_colour_dens[kNumColourChannels];
  double ejecta_h_mass;         // kIndividualStarFeedback: H ejecta mass [code mass]
  double ejecta_he_mass;        // kIndividualStarFeedback: He ejecta mass [code mass]
  double ejecta_vrad;           // kIndividualStarFeedback: radial ejecta speed [code vel]
  double inv_effective_volume;  // kIndividualStarFeedback: 1 / sum_{leaf} V_c f_ov(c) [code len^-3]
  double mean_u[3];             // zero-net-momentum unit-vector shift across leaf stencil
  double inv_rms_u;             // 1 / sqrt(mean |u - mean_u|^2) across leaf stencil
  Real radius;
  PINT source_id;
  std::int32_t star_type;
  std::int32_t mode;       // DistributedSourceMode
  std::int32_t min_level;  // applies to levels [min_level, max_level]
  std::int32_t max_level;
  std::int32_t use_homogenized_formation_metals;
  std::int32_t yield_offset;     // -1 when none; else offset into flat proxy_yields (code masses)
  std::int32_t overlap_nsample;  // sub-cell midpoint quadrature samples per axis (e.g. 16)
  std::int32_t pad32;
};

struct SourceGridDescriptorPOD {
  Real *baryon_slab;
  std::int64_t field_stride;
  Coord grid_left[3];
  Coord dx[3];
  std::int32_t dims[3];
  std::int32_t gs[3];
  std::int32_t proxy_begin;
  std::int32_t proxy_end;
  Real max_ge;
  Real fh;
  Real d_to_h;
  Real velocity_units;
  Real whalen_max_vel;
  Real tiny_val;
  std::int32_t dual_energy;
  std::int32_t is_zeus;
  std::int32_t use_mhd;
  std::int32_t multi_species;
  std::int32_t metallicity_field;
  std::int16_t f_dens;
  std::int16_t f_te;
  std::int16_t f_ge;
  std::int16_t f_vx;
  std::int16_t f_vy;
  std::int16_t f_vz;
  std::int16_t f_bx;
  std::int16_t f_by;
  std::int16_t f_bz;
  std::int16_t f_de;
  std::int16_t f_hi;
  std::int16_t f_hii;
  std::int16_t f_hei;
  std::int16_t f_heii;
  std::int16_t f_heiii;
  std::int16_t f_hm;
  std::int16_t f_h2i;
  std::int16_t f_h2ii;
  std::int16_t f_di;
  std::int16_t f_dii;
  std::int16_t f_hdi;
  std::int16_t f_metal;
  std::int16_t f_sn_colour;
  std::int16_t f_mbh_col;
  std::int16_t f_color_forbid;
  std::int16_t legacy_colour_fields[kNumColourChannels];
  std::int16_t pad16;
  std::int32_t num_color_fields;
  std::int16_t color_fields[MAX_NUMBER_OF_BARYON_FIELDS];
  std::int32_t num_yield_fields;
  std::int16_t yield_fields[MAX_NUMBER_OF_BARYON_FIELDS];
};

struct SourceSubBrickTilePOD {
  std::int64_t cell_offset;
  std::int32_t grid_desc_idx;
  std::int32_t i0, j0, k0;
  std::int32_t nx, ny, nz;
  std::int32_t pad32;
};

ENZO_END_DECLARE_TARGET

enzo::subgrid::DiscreteSphereVolumeStats ComputeUncoveredSphereVolumeLBVH(
    LevelHierarchyEntry *LevelArray[], const Coord pos[3], Real radius, int min_level,
    int max_level, Real reach_multiplier = static_cast<Real>(1.2));

// Precomputes exact discrete leaf-cell normalization (`inv_effective_volume`), zero-net-momentum
// radial unit-vector shift (`mean_u`, `inv_rms_u`), and Galilean-invariant thermal/kinetic split
// for a `kIndividualStarFeedback` proxy using `HierarchyAABBIndex` (0 MPI messages, 0 GPU D2H).
// Returns true if the sphere overlaps at least one uncovered leaf cell in [min_level, max_level].
bool NormalizeIndividualStarSourceProxy(LevelHierarchyEntry *LevelArray[],
                                        SphereSourceProxyPOD &prx, double total_energy_code,
                                        double kinetic_fraction);

int ExecuteMultiGridSources(LevelHierarchyEntry *LevelArray[], int call_level,
                            const std::vector<SphereSourceProxyPOD> &local_sources,
                            int overlap_mode_override = -1,
                            const std::vector<field_type> *yield_channel_fields = nullptr,
                            const std::vector<double> *local_proxy_yields = nullptr);

// =====================================================================
// Protocol 3: Spatial-Hash + 1-Hop NBX Halo Candidate Merging
// =====================================================================

enum class MergeRuleKind : std::uint8_t {
  kUnbornSameType = 0,         // StarParticleMergeNew Phase 1 (unborn same negative type)
  kPop3BinarySuppression = 1,  // StarParticleMergeNew Phase 2 (NO_POP3_BINARIES)
  kMbhBoundPair = 2,           // StarParticleMergeMBH (dist < R_mbh && dv^2 < v_circ^2)
  kSinkSmallToBigAndFof = 3,   // Sink particles on max level (SmallToBig + SmallGroup FOF)
  kGeneralFof = 4,             // ActiveParticle general FOF within base_merge_radius
};

struct MergeCandidatePOD {
  PINT id = -1;
  Coord pos[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Real vel[3] = {static_cast<Real>(0), static_cast<Real>(0), static_cast<Real>(0)};
  Real mass = static_cast<Real>(0);         // Msun for Star; code/physical mass for Sink
  Real metallicity = static_cast<Real>(0);  // Z for Star; attr[2] (dm) for Sink
  Real accreted_angmom[3] = {static_cast<Real>(0), static_cast<Real>(0), static_cast<Real>(0)};
  Real delta_mass = static_cast<Real>(0);
  Real last_accretion_rate = static_cast<Real>(0);
  Real not_ejected_mass = static_cast<Real>(0);
  Real search_radius = static_cast<Real>(0);
  std::int32_t type = 0;
  std::int32_t level = 0;
  std::int32_t home_rank = 0;
  std::uint8_t is_unborn = 0;
  std::uint8_t pad[3] = {0, 0, 0};
};

struct MergeRuleParams {
  MergeRuleKind kind = MergeRuleKind::kUnbornSameType;
  Real base_merge_radius = static_cast<Real>(0);
  Real sink_merge_mass_threshold = static_cast<Real>(0);
  double grav_vcirc_prefactor = 0.0;  // G * Msun / (LengthUnits * VelocityUnits^2) for MBH
  int min_level = 0;
  int max_level = MAX_DEPTH_OF_HIERARCHY - 1;
  bool periodic_wrap = true;
};

struct MergedSurvivorUpdate {
  PINT winner_id = -1;
  Coord pos[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Real vel[3] = {static_cast<Real>(0), static_cast<Real>(0), static_cast<Real>(0)};
  Real mass = static_cast<Real>(0);
  Real metallicity = static_cast<Real>(0);
  Real accreted_angmom[3] = {static_cast<Real>(0), static_cast<Real>(0), static_cast<Real>(0)};
  Real delta_mass = static_cast<Real>(0);
  Real last_accretion_rate = static_cast<Real>(0);
  Real not_ejected_mass = static_cast<Real>(0);
};

struct MergedLoserOutcome {
  PINT loser_id = -1;
  PINT winner_id = -1;
};

int MergeClusteredCandidates(LevelHierarchyEntry *LevelArray[],
                             const std::vector<MergeCandidatePOD> &local_candidates,
                             const MergeRuleParams &params,
                             std::vector<MergedSurvivorUpdate> &local_survivor_updates_out,
                             std::vector<MergedLoserOutcome> &local_losers_out);

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_DISTRIBUTED_SPHERE_ENGINE_H_
