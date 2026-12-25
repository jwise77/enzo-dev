/***********************************************************************
/
/  HYBRID STAR FORMATION & FEEDBACK GPU/CPU KERNELS
/
/  PURPOSE:
/    Single-source C++ POD descriptors and portable OpenMP GPU/CPU
/    drivers for:
/      1. GPU candidate cell filtering with compact <4 KB D2H compaction
/         and 4-byte zero-candidate fast path (no host SubgridField).
/      2. GPU active normal-star counting (4-byte D2H).
/      3. Single-source conserved NORMAL_STAR (star_feedback2) Manhattan
/         stencil deposition preserving DualEnergyFormalism & MHD B^2.
/      4. Single-source spherical feedback deposition (SUPERNOVA,
/         CONT_SUPERNOVA, MBH_THERMAL, STROEMGREN, FORMATION,
/         COLOR_FIELD) preserving DualEnergyFormalism & MHD B^2.
/
************************************************************************/
#ifndef ENZO_STAR_FEEDBACK_KERNELS_H_
#define ENZO_STAR_FEEDBACK_KERNELS_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoSubgridKernels.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"

namespace enzo::particles {
struct DeviceAppendRecordPOD;
}

namespace enzo::star {

inline constexpr std::int32_t kMaxCompactCandidates = 64;

struct SubgridBox {
  std::int32_t is0 = 0, ie0 = -1;
  std::int32_t is1 = 0, ie1 = -1;
  std::int32_t is2 = 0, ie2 = -1;
};

// Compact 48-byte (FP32) / 80-byte (FP64) candidate record (< 4 KB for 64 cells in FP32).
struct StarCandidateCell {
  std::int32_t i = 0;
  std::int32_t j = 0;
  std::int32_t k = 0;
  std::int32_t pad = 0;
  enzo::Real rho = enzo::Real(0);
  enzo::Real vx = enzo::Real(0);
  enzo::Real vy = enzo::Real(0);
  enzo::Real vz = enzo::Real(0);
  enzo::Real ge = enzo::Real(0);
  enzo::Real metal_frac = enzo::Real(0);
  enzo::Real h2_frac = enzo::Real(0);
};

struct StarCandidateFilterParams {
  std::int32_t dim0 = 0, dim1 = 0, dim2 = 0;
  std::int32_t gs0 = 0, ge0 = 0;
  std::int32_t gs1 = 0, ge1 = 0;
  std::int32_t gs2 = 0, ge2 = 0;
  std::int16_t f_dens = -1;
  std::int16_t f_te = -1;
  std::int16_t f_ge = -1;
  std::int16_t f_vx = -1, f_vy = -1, f_vz = -1;
  std::int16_t f_bx = -1, f_by = -1, f_bz = -1;
  std::int16_t f_metal = -1;
  std::int16_t f_h2i = -1;
  std::uint8_t check_div = 0;
  std::uint8_t is_zeus = 0;
  std::uint8_t dual_energy = 0;
  std::uint8_t use_mhd = 0;
  enzo::Real rho_thresh = enzo::Real(0);
  enzo::Real h2_crit = enzo::Real(0);
  enzo::Real metal_max = enzo::Real(1.0e20);
  enzo::Real metal_min = enzo::Real(-1.0);
  std::int32_t max_candidates = kMaxCompactCandidates;
};

struct NormalStarFeedbackParams {
  std::int32_t dim0 = 0, dim1 = 0, dim2 = 0;
  std::int32_t gs0 = 0, ge0 = 0;
  std::int32_t gs1 = 0, ge1 = 0;
  std::int32_t gs2 = 0, ge2 = 0;
  std::int32_t ghost_zones = 3;
  enzo::Coord xstart = enzo::Coord(0);
  enzo::Coord ystart = enzo::Coord(0);
  enzo::Coord zstart = enzo::Coord(0);
  enzo::Coord dx = enzo::Coord(1);
  enzo::Coord time = enzo::Coord(0);
  enzo::Real dt = enzo::Real(0);
  enzo::Real velocity_units = enzo::Real(1);
  enzo::Real sn_param = enzo::Real(0);
  enzo::Real m_eject = enzo::Real(0);
  enzo::Real yield = enzo::Real(0);
  enzo::Real cr_feedback = enzo::Real(0);
  std::int32_t distrad = 0;
  std::int32_t diststep = 0;
  std::int32_t distcells = 1;
  std::int32_t dual_energy = 0;
  std::int32_t hydro_method = 0;
  std::int32_t use_mhd = 0;
  std::int32_t imetal = 0;
  std::int32_t crmodel = 0;
  std::int32_t star_type = 2;
  std::int16_t f_dens = -1, f_te = -1, f_ge = -1;
  std::int16_t f_vx = -1, f_vy = -1, f_vz = -1;
  std::int16_t f_bx = -1, f_by = -1, f_bz = -1;
  std::int16_t f_metal = -1, f_cr = -1;
  std::int16_t scale_fields[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  std::int32_t n_scale_fields = 0;
};

// Mode enum for single-source spherical feedback deposition (mirrors Grid_AddFeedbackSphere.C).
enum class SphereFeedbackMode : std::int32_t {
  kSupernova = 0,   // SUPERNOVA or CONT_SUPERNOVA
  kMbhThermal = 1,  // MBH_THERMAL
  kStroemgren = 2,  // STROEMGREN
  kFormation = 3,   // FORMATION
  kColorField = 4   // COLOR_FIELD
};

struct FeedbackSphereParams {
  SphereFeedbackMode mode = SphereFeedbackMode::kSupernova;
  std::int32_t dim0 = 0, dim1 = 0, dim2 = 0;
  enzo::Coord grid_left[3] = {0, 0, 0};
  enzo::Coord dx[3] = {1, 1, 1};
  std::int32_t gs[3] = {0, 0, 0};
  enzo::Coord domain_width[3] = {1, 1, 1};
  enzo::Coord star_pos[3] = {0, 0, 0};
  enzo::Real star_vel[3] = {0, 0, 0};

  enzo::Real radius = enzo::Real(0);
  enzo::Real metal_radius = enzo::Real(1);
  double ejecta_density = 0.0;
  double ejecta_metal_density = 0.0;
  double ejecta_thermal_energy = 0.0;
  double mass_volume_scale = 0.578704;
  double energy_volume_scale = 0.578704;
  double formation_colour_dens[enzo::subgrid::kNumColourChannels] = {};
  enzo::Real max_ge = enzo::Real(1.0e20);
  enzo::Real fh = enzo::Real(0.76);
  enzo::Real d_to_h = enzo::Real(3.4e-5);
  enzo::Real velocity_units = enzo::Real(1);
  enzo::Real whalen_max_vel = enzo::Real(35.0);

  std::int32_t dual_energy = 0;
  std::int32_t hydro_method = 0;
  std::int32_t use_mhd = 0;
  std::int32_t multi_species = 0;
  std::int32_t metallicity_field = 0;
  std::int32_t star_type = 0;
  std::int32_t use_homogenized_formation_metals = 0;
  std::uint8_t periodic_axis[3] = {1, 1, 1};

  std::int16_t f_dens = -1, f_te = -1, f_ge = -1;
  std::int16_t f_vx = -1, f_vy = -1, f_vz = -1;
  std::int16_t f_bx = -1, f_by = -1, f_bz = -1;
  std::int16_t f_de = -1, f_hi = -1, f_hii = -1;
  std::int16_t f_hei = -1, f_heii = -1, f_heiii = -1;
  std::int16_t f_hm = -1, f_h2i = -1, f_h2ii = -1;
  std::int16_t f_di = -1, f_dii = -1, f_hdi = -1;
  std::int16_t f_metal = -1, f_sn_colour = -1, f_mbh_col = -1, f_color_forbid = -1;
  std::int16_t legacy_colour_fields[enzo::subgrid::kNumColourChannels] = {-1, -1, -1, -1,
                                                                          -1, -1, -1};
  std::int16_t color_fields[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  std::int32_t n_color_fields = 0;
};

// 1. Filter candidate star-forming cells on device (or host).
// Returns total candidate count; populates `candidates_out` with up to `prm.max_candidates` entries.
std::int32_t FilterStarCandidatesDevice(const enzo::Real *bslab, std::size_t fstride,
                                        const StarCandidateFilterParams &prm,
                                        const std::vector<SubgridBox> &subgrids,
                                        std::vector<StarCandidateCell> &candidates_out,
                                        bool on_device);

// 2. Count active normal star particles eligible for star_feedback2 (4-byte scalar D2H).
std::int32_t CountActiveNormalStarsDevice(const enzo::Real *d_pmass, const int *d_ptype,
                                          const enzo::Real *d_pattr0, const enzo::Real *d_pattr1,
                                          std::int32_t npart, enzo::Coord time,
                                          std::int32_t star_type, bool on_device);

// 3. Execute conserved NORMAL_STAR (star_feedback2) Manhattan stencil feedback on device (or host).
// Updates baryon slab and decrements ParticleMass in-place; returns justburn contribution.
enzo::Real RunNormalStarFeedbackDevice(enzo::Real *bslab, std::size_t fstride,
                                       const enzo::Coord *ppos0, const enzo::Coord *ppos1,
                                       const enzo::Coord *ppos2, const enzo::Real *pvel0,
                                       const enzo::Real *pvel1, const enzo::Real *pvel2,
                                       enzo::Real *pmass, const int *ptype,
                                       const enzo::Real *pattr0, const enzo::Real *pattr1,
                                       const enzo::Real *pattr2, std::int32_t npart,
                                       const NormalStarFeedbackParams &prm, bool on_device);

// 4. Execute single-source spherical feedback deposition on device (or host).
// Returns number of cells modified.
std::int32_t ApplyFeedbackSphereDevice(enzo::Real *bslab, std::size_t fstride,
                                       const FeedbackSphereParams &prm, bool on_device);

// 5. Batched multi-grid GPU star-candidate pre-filter (1 kernel launch per level,
//    1-byte-per-grid D2H flag, 0 B baryon D2H).
struct StarCandidateBatchGrid {
  const enzo::Real *bslab = nullptr;
  std::size_t fstride = 0;
  std::int32_t dim0 = 0, dim1 = 0, dim2 = 0;
  std::int32_t gs0 = 0, ge0 = 0;
  std::int32_t gs1 = 0, ge1 = 0;
  std::int32_t gs2 = 0, ge2 = 0;
  std::int32_t sub_start = 0, sub_count = 0;
  std::int16_t f_dens = -1;
  std::int16_t f_vx = -1, f_vy = -1, f_vz = -1;
  std::uint8_t check_div = 1;
  std::uint8_t is_zeus = 0;
  enzo::Real rho_thresh = enzo::Real(0);
};

void FilterStarCandidatesBatchDevice(const std::vector<StarCandidateBatchGrid> &grids,
                                     const std::vector<SubgridBox> &all_subgrids,
                                     std::vector<std::uint8_t> &has_candidate_out);

struct NormalStarFormationParams {
  std::int32_t dim0 = 0, dim1 = 0, dim2 = 0;
  std::int32_t gs0 = 0, ge0 = 0;
  std::int32_t gs1 = 0, ge1 = 0;
  std::int32_t gs2 = 0, ge2 = 0;
  std::int32_t dm_dim0 = 0, dm_dim1 = 0, dm_dim2 = 0;
  std::int32_t dm_off0 = 0, dm_off1 = 0, dm_off2 = 0;
  enzo::Coord xstart = enzo::Coord(0);
  enzo::Coord ystart = enzo::Coord(0);
  enzo::Coord zstart = enzo::Coord(0);
  enzo::Real dx = enzo::Real(1);
  enzo::Coord time = enzo::Coord(0);
  enzo::Real dt = enzo::Real(0);
  enzo::Real d1 = enzo::Real(1);
  enzo::Real x1 = enzo::Real(1);
  enzo::Real v1 = enzo::Real(1);
  enzo::Real t1 = enzo::Real(1);
  enzo::Real temp_units = enzo::Real(1);
  enzo::Real gamma = enzo::Real(5.0 / 3.0);
  enzo::Real mu = enzo::Real(0.6);
  enzo::Real min_temp = enzo::Real(1.0);
  enzo::Real tiny_val = enzo::Real(1.0e-20);
  enzo::Real odthresh = enzo::Real(0);
  enzo::Real masseff = enzo::Real(0);
  enzo::Real smthresh = enzo::Real(0);
  enzo::Real mintdyn = enzo::Real(0);
  std::int32_t level = 0;
  std::int32_t local_grid_idx = 0;
  std::int32_t star_type = 2;
  std::int32_t hydro_method = 0;
  std::int32_t dual_energy = 0;
  std::int32_t use_mhd = 0;
  std::int32_t multi_species = 0;
  std::int32_t imetal = 0;
  std::int32_t tindsf = 0;
  std::int32_t vel_div_crit = 1;
  std::int32_t self_bound_crit = 1;
  std::int32_t use_jeans = 1;
  std::int16_t f_dens = -1, f_te = -1, f_ge = -1;
  std::int16_t f_vx = -1, f_vy = -1, f_vz = -1;
  std::int16_t f_bx = -1, f_by = -1, f_bz = -1;
  std::int16_t f_de = -1, f_hi = -1, f_hii = -1;
  std::int16_t f_hei = -1, f_heii = -1, f_heiii = -1;
  std::int16_t f_metal = -1;
  std::int16_t drain_fields[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  std::int32_t n_drain_fields = 0;
};

// 6. Execute direct GPU/CPU NORMAL_STAR (star_maker2) formation into RankParticleStore's
//    atomic DeviceAppendRecordPOD buffer without host baryon/particle D2H bounce.
//    Returns number of new stars appended by this grid (`[app_begin_out, app_begin_out + ret)`).
std::int32_t RunNormalStarFormationDevice(
    enzo::Real *bslab, std::size_t fstride, const enzo::Real *dm_grav_slab,
    const NormalStarFormationParams &prm, const std::vector<SubgridBox> &subgrids,
    enzo::particles::DeviceAppendRecordPOD *d_append_records, std::int32_t *d_append_count,
    std::int32_t append_capacity, std::int32_t &app_begin_out, bool on_device);

// 7. Execute birth-step NORMAL_STAR (star_feedback2) feedback for newly appended
//    DeviceAppendRecordPOD records in `[app_begin, app_end)`, updating their mass in-place.
enzo::Real RunNormalStarFeedbackAppendedDevice(
    enzo::Real *bslab, std::size_t fstride,
    enzo::particles::DeviceAppendRecordPOD *d_append_records, std::int32_t app_begin,
    std::int32_t app_end, const NormalStarFeedbackParams &prm, bool on_device);

}  // namespace enzo::star

#endif  // ENZO_STAR_FEEDBACK_KERNELS_H_
