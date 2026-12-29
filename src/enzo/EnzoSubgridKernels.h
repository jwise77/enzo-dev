/***********************************************************************
/
/  SHARED SUBGRID ACCRETION, SPHERICAL FEEDBACK, AND JET KERNELS
/
/  Header-only math and array kernels shared across sink/Bondi-Hoyle
/  accretion, spherical feedback, supercell jet injection, and bipolar
/  cluster SMBH jets (unit-testable against enzo_core).
/
************************************************************************/

#ifndef ENZO_SUBGRID_KERNELS_H_
#define ENZO_SUBGRID_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <algorithm>
#include <cmath>
#include <cstdint>
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "phys_constants.h"

Real bondi_alpha(Real x);
#else
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#ifndef PARTICLE_TYPE_SINGLE_STAR
#define PARTICLE_TYPE_SINGLE_STAR 5
#endif
#endif

namespace enzo {
namespace subgrid {

ENZO_BEGIN_DECLARE_TARGET
/* 1 / 1.2^3 dilution factor for uniform deposition in a 1.2 * R sphere. */
inline constexpr double kFeedbackSphereDilution = 0.578704;
inline constexpr double kFeedbackSphereRampNorm = 0.98;
inline constexpr int kNumColourChannels = 7;

/* Shared relative tolerance (16 * real_epsilon) for unborn PopII/PopIII mass-threshold
   snap and skip_mass_removal parity across StarParticleAddFeedback and Star::ActivateNewStar. */
inline constexpr Real kStarMassThresholdSnapTol = static_cast<Real>(16) * enzo::real_epsilon;

/* Target metal field resolver: PopIII -> SNColour (fallback Metallicity);
   all other star types -> Metallicity (fallback SNColour). */
ENZO_HD inline int ResolveStarMetalField(int metal_num, int sn_colour_num, int star_type) noexcept {
  const int abs_t = (star_type < 0) ? -star_type : star_type;
  if (abs_t == PARTICLE_TYPE_SINGLE_STAR) {
    return (sn_colour_num >= 0) ? sn_colour_num : metal_num;
  }
  return (metal_num >= 0) ? metal_num : sn_colour_num;
}

/* Exact sigmoid identity for 0.98 * (0.5 - 0.5 * tanh(10 * (r/R - 1))),
   shared by volume calibration and CPU/GPU deposition kernels without NVPTX
   __nv_tanh call stack frames. */
ENZO_HD inline double FeedbackSphereRampDouble(double r_over_r0) noexcept {
  const double two_x = 20.0 * (r_over_r0 - 1.0);
#if defined(ENZO_GPU_GRAPH_DEVICE)
  const double sig =
      (two_x > 80.0) ? 0.0 : ((two_x < -80.0) ? 1.0 : (1.0 / (1.0 + exp(two_x))));
#else
  const double sig =
      (two_x > 80.0) ? 0.0 : ((two_x < -80.0) ? 1.0 : (1.0 / (1.0 + std::exp(two_x))));
#endif
  return kFeedbackSphereRampNorm * sig;
}
ENZO_END_DECLARE_TARGET

#if !defined(ENZO_GPU_GRAPH_DEVICE)

struct DiscreteSphereVolumeStats {
  double leaf_volume_code = 0.0;
  double ramp_volume_code = 0.0;
  double ramp_inv_r2_volume_code = 0.0;
  std::int64_t leaf_cells = 0;
};

/* Accumulate discrete active-zone volume and ramp-weighted volumes on a single
   grid for spherical feedback deposition inside r <= reach_multiplier * radius. */
inline DiscreteSphereVolumeStats AccumulateSingleGridFeedbackSphereVolume(
    int grid_rank, const int gs[MAX_DIMENSION], const int ge[MAX_DIMENSION],
    const FLOAT *const cell_left[MAX_DIMENSION], const FLOAT *const cell_width[MAX_DIMENSION],
    const FLOAT domain_width[MAX_DIMENSION], const bool periodic_axis[3],
    const FLOAT star_pos[MAX_DIMENSION], Real radius,
    Real reach_multiplier = static_cast<Real>(1.2)) noexcept {
  DiscreteSphereVolumeStats stats;
  if (radius <= static_cast<Real>(0) || grid_rank <= 0 || cell_width[0] == nullptr) {
    return stats;
  }
  const double r_d = static_cast<double>(radius);
  const double reach_d = static_cast<double>(reach_multiplier) * r_d;
  const double max_r2 = reach_d * reach_d;
  const double dx0 = static_cast<double>(cell_width[0][0]);
  const double inv_r2_cap = 1.0 / std::max(4.0 * dx0 * dx0, 1.0e-60);

  const int k_lo = (grid_rank > 2) ? gs[2] : 0;
  const int k_hi = (grid_rank > 2) ? ge[2] : 0;
  const int j_lo = (grid_rank > 1) ? gs[1] : 0;
  const int j_hi = (grid_rank > 1) ? ge[1] : 0;
  const int i_lo = gs[0];
  const int i_hi = ge[0];

  /* Sweep active grid zones using periodic minimum-image cell-center offsets. */
  for (int k = k_lo; k <= k_hi; ++k) {
    FLOAT delz = (grid_rank > 2)
                     ? std::fabs(cell_left[2][k] + FLOAT(0.5) * cell_width[2][k] - star_pos[2])
                     : FLOAT(0.0);
    if (grid_rank > 2 && periodic_axis[2]) {
      delz = enzo::min(delz, domain_width[2] - delz);
    }
    const double dz2 = static_cast<double>(delz * delz);
    if (dz2 > max_r2) {
      continue;
    }
    const double dz_w = (grid_rank > 2) ? static_cast<double>(cell_width[2][k]) : dx0;

    for (int j = j_lo; j <= j_hi; ++j) {
      FLOAT dely = (grid_rank > 1)
                       ? std::fabs(cell_left[1][j] + FLOAT(0.5) * cell_width[1][j] - star_pos[1])
                       : FLOAT(0.0);
      if (grid_rank > 1 && periodic_axis[1]) {
        dely = enzo::min(dely, domain_width[1] - dely);
      }
      const double dyz2 = dz2 + static_cast<double>(dely * dely);
      if (dyz2 > max_r2) {
        continue;
      }
      const double dy_w = (grid_rank > 1) ? static_cast<double>(cell_width[1][j]) : dx0;

      for (int i = i_lo; i <= i_hi; ++i) {
        FLOAT delx = std::fabs(cell_left[0][i] + FLOAT(0.5) * cell_width[0][i] - star_pos[0]);
        if (periodic_axis[0]) {
          delx = enzo::min(delx, domain_width[0] - delx);
        }
        const double r2 = dyz2 + static_cast<double>(delx * delx);
        /* Accumulate raw, ramp-weighted, and capped 1/r^2-weighted volumes
           inside r <= reach_multiplier * radius. */
        if (r2 <= max_r2) {
          const double vcell = static_cast<double>(cell_width[0][i]) * dy_w * dz_w;
          const double ramp = FeedbackSphereRampDouble(std::sqrt(r2) / r_d);
          const double inv_r2 = (r2 > 0.0) ? std::min(1.0 / r2, inv_r2_cap) : inv_r2_cap;
          stats.leaf_volume_code += vcell;
          stats.ramp_volume_code += ramp * vcell;
          stats.ramp_inv_r2_volume_code += ramp * inv_r2 * vcell;
          ++stats.leaf_cells;
        }
      }
    }
  }
  return stats;
}

/* Dimensionless isothermal Bondi accretion constant lambda_c = e^(3/2) / 4. */
inline Real BondiLambdaC() {
  return static_cast<Real>(0.25 * std::exp(1.5));
}

/* Bondi-Hoyle radius r_BH = G * M / (v_inf^2 + c_inf^2). */
inline FLOAT ComputeBondiHoyleRadius(Real g_code, Real msink, Real v_inf, Real c_inf) {
  return static_cast<FLOAT>(g_code) * static_cast<FLOAT>(msink) /
         (std::pow(static_cast<double>(v_inf), 2) + std::pow(static_cast<double>(c_inf), 2));
}

/* Krumholz, McKee & Klein (2004) Eqns. 11-12 Bondi-Hoyle accretion rate. */
inline Real ComputeBondiHoyleAccretionRate(Real average_density, FLOAT dx, FLOAT r_bh, Real c_inf,
                                           Real v_inf) {
  const Real lambda_c = BondiLambdaC();
  const Real rho_inf = average_density / bondi_alpha(static_cast<Real>(1.2 * dx / r_bh));
  return static_cast<Real>(4.0 * pi * rho_inf * enzo::pow(r_bh, 2) *
                           std::sqrt(enzo::pow(lambda_c * c_inf, 2) + enzo::pow(v_inf, 2)));
}

/* Eddington mass accretion rate in g/s: 4 * pi * G * M * m_H / (eta * c * sigma_T). */
inline double ComputeEddingtonAccretionRateCGS(double mass_grams, double eta_disk) {
  return 4.0 * M_PI * GravConst * mass_grams * mh / (eta_disk * clight * sigma_thompson);
}

/* Jeans length in cm for a gas cell of temperature T (K) and code density dens. */
inline double ComputeJeansLengthCGS(Real temperature_k, Real code_density, Real density_units) {
  const double jlen2 = 15.0 * kboltz * static_cast<double>(temperature_k) /
                       (4.0 * pi * GravConst * mh * static_cast<double>(code_density) *
                        static_cast<double>(density_units));
  return std::sqrt(jlen2);
}

struct GaussianAccretionSphereStats {
  Real weighted_density_sum = 0.0;
  FLOAT weight_sum = 0.0;
  Real temp_sum = 0.0;
  Real weighted_temp_sum = 0.0;
  Real total_gas_mass = 0.0;
  int num_cells = 0;
};

/* Accumulate Gaussian-weighted density and optional temperature/mass statistics
   over cells inside accretion_radius around pos[0..2]. */
inline GaussianAccretionSphereStats AccumulateGaussianAccretionSphere(
    const int grid_start[3], const int grid_end[3], const int grid_dim[3],
    const FLOAT *const cell_left[3], const FLOAT *const cell_width[3], const Real *density,
    const Real *temperature, const FLOAT pos[3], FLOAT accretion_radius, FLOAT kernel_radius,
    Real cell_volume) {
  GaussianAccretionSphereStats stats;
  const FLOAT r_acc2 = accretion_radius * accretion_radius;
  const FLOAT rk2 = kernel_radius * kernel_radius;

  for (int k = grid_start[2]; k <= grid_end[2]; k++) {
    const FLOAT dz = (cell_left[2][k] + 0.5 * cell_width[2][k]) - pos[2];
    const FLOAT dz2 = enzo::pow(dz, 2);
    for (int j = grid_start[1]; j <= grid_end[1]; j++) {
      const FLOAT dy = (cell_left[1][j] + 0.5 * cell_width[1][j]) - pos[1];
      const FLOAT dy2 = enzo::pow(dy, 2);
      int index = grid_start[0] + (j + k * grid_dim[1]) * grid_dim[0];
      for (int i = grid_start[0]; i <= grid_end[0]; i++, index++) {
        const FLOAT dx = (cell_left[0][i] + 0.5 * cell_width[0][i]) - pos[0];
        const FLOAT radius2 = enzo::pow(dx, 2) + dy2 + dz2;
        if (r_acc2 > radius2) {
          const FLOAT w = std::exp(-radius2 / rk2);
          stats.weighted_density_sum += static_cast<Real>(density[index] * w);
          stats.weight_sum += w;
          if (temperature != nullptr) {
            stats.temp_sum += temperature[index];
            stats.weighted_temp_sum += static_cast<Real>(temperature[index] * w);
          }
          stats.total_gas_mass += density[index] * cell_volume;
          stats.num_cells++;
        }
      }
    }
  }
  return stats;
}

/* Smooth spherical feedback ramp: 0.98 * (0.5 - 0.5 * tanh(10 * (r/R - 1))). */
inline Real SphericalTanhRamp(Real r_over_r0) {
  return static_cast<Real>(FeedbackSphereRampDouble(static_cast<double>(r_over_r0)));
}

struct SpeciesIndices {
  int de = 0;
  int hi = 0;
  int hii = 0;
  int hei = 0;
  int heii = 0;
  int heiii = 0;
  int hm = 0;
  int h2i = 0;
  int h2ii = 0;
  int di = 0;
  int dii = 0;
  int hdi = 0;
};

/* Scale all active MultiSpecies density fields at a single cell by `scale`. */
inline void ScaleMultiSpeciesAtCell(Real *const *baryon_field, int index, int multi_species,
                                    const SpeciesIndices &sp, double scale) {
  if (multi_species > 0) {
    baryon_field[sp.de][index] = static_cast<Real>(baryon_field[sp.de][index] * scale);
    baryon_field[sp.hi][index] = static_cast<Real>(baryon_field[sp.hi][index] * scale);
    baryon_field[sp.hii][index] = static_cast<Real>(baryon_field[sp.hii][index] * scale);
    baryon_field[sp.hei][index] = static_cast<Real>(baryon_field[sp.hei][index] * scale);
    baryon_field[sp.heii][index] = static_cast<Real>(baryon_field[sp.heii][index] * scale);
    baryon_field[sp.heiii][index] = static_cast<Real>(baryon_field[sp.heiii][index] * scale);
  }
  if (multi_species > 1) {
    baryon_field[sp.hm][index] = static_cast<Real>(baryon_field[sp.hm][index] * scale);
    baryon_field[sp.h2i][index] = static_cast<Real>(baryon_field[sp.h2i][index] * scale);
    baryon_field[sp.h2ii][index] = static_cast<Real>(baryon_field[sp.h2ii][index] * scale);
  }
  if (multi_species > 2) {
    baryon_field[sp.di][index] = static_cast<Real>(baryon_field[sp.di][index] * scale);
    baryon_field[sp.dii][index] = static_cast<Real>(baryon_field[sp.dii][index] * scale);
    baryon_field[sp.hdi][index] = static_cast<Real>(baryon_field[sp.hdi][index] * scale);
  }
}

struct SupercellJetEdge {
  int index = 0;
  Real nx = 0.0;
  Real ny = 0.0;
  Real nz = 0.0;
};

/* Collect outer-shell cells of the (2*supercell_radius + 1)^3 supercell around
   (i_c, j_c, k_c) whose unit displacement falls within the bipolar opening cone
   |r_hat . n_axis| > cos_theta. */
inline int CollectSupercellJetEdges(int i_c, int j_c, int k_c, int dim0, int dim1,
                                    int supercell_radius, Real nx_axis, Real ny_axis, Real nz_axis,
                                    Real cos_theta, int max_edges, SupercellJetEdge *edges,
                                    int *n_inside_out = nullptr) {
  int n_edge = 0;
  int n_inside = 0;
  for (int kk = -supercell_radius; kk <= supercell_radius; kk++) {
    for (int jj = -supercell_radius; jj <= supercell_radius; jj++) {
      for (int ii = -supercell_radius; ii <= supercell_radius; ii++) {
        const bool on_edge =
            (enzo::abs(ii) == supercell_radius || enzo::abs(jj) == supercell_radius ||
             enzo::abs(kk) == supercell_radius);
        if (!on_edge) {
          n_inside++;
          continue;
        }
        const Real r_s =
            static_cast<Real>(std::sqrt(static_cast<double>(ii * ii + jj * jj + kk * kk)));
        const Real cos_cell =
            std::fabs((static_cast<Real>(ii) * nx_axis + static_cast<Real>(jj) * ny_axis +
                       static_cast<Real>(kk) * nz_axis) /
                      r_s);
        if (cos_cell > cos_theta && n_edge < max_edges) {
          edges[n_edge].index = i_c + ii + (j_c + jj + (k_c + kk) * dim1) * dim0;
          edges[n_edge].nx = static_cast<Real>(ii) / r_s;
          edges[n_edge].ny = static_cast<Real>(jj) / r_s;
          edges[n_edge].nz = static_cast<Real>(kk) / r_s;
          n_edge++;
        }
      }
    }
  }
  if (n_inside_out != nullptr) {
    *n_inside_out = n_inside;
  }
  return n_edge;
}

struct ClusterSMBHJetAxes {
  int norm_outer;
  int norm_inner;
  int inj_outer;
  int inj_inner;
  int t0;  // transverse axis multiplied by cos(phi)
  int t1;  // transverse axis multiplied by sin(phi)
};

/* Axis mapping for ClusterSMBHFeedback jet_dim in {0, 1, 2}, preserving
   exact normalization summation order and transverse (cos, sin) orientation. */
inline ClusterSMBHJetAxes GetClusterSMBHJetAxes(int jet_dim) {
  static constexpr ClusterSMBHJetAxes kAxes[3] = {
      {1, 2, 1, 2, 2, 1},  // jet_dim == 0 (x): norm/inj (j, k), t0 = z, t1 = y
      {2, 0, 0, 2, 2, 0},  // jet_dim == 1 (y): norm (k, i), inj (i, k), t0 = z, t1 = x
      {1, 0, 1, 0, 0, 1},  // jet_dim == 2 (z): norm/inj (j, i), t0 = x, t1 = y
  };
  return kAxes[jet_dim % 3];
}

/* Extract cell-centered gas velocity for PPM/MHD_Li (cell-centered) or Zeus (face-averaged).
   Returns false for unsupported HydroMethod values. */
inline bool ExtractCellCenteredGasVelocity(int hydro_method, Real *const *baryon_field,
                                           int vel1_num, int vel2_num, int vel3_num, int index,
                                           const int offset[3], Real vgas[3]) {
  if (hydro_method == PPM_DirectEuler || hydro_method == MHD_Li) {
    vgas[0] = baryon_field[vel1_num][index];
    vgas[1] = baryon_field[vel2_num][index];
    vgas[2] = baryon_field[vel3_num][index];
    return true;
  }
  if (hydro_method == Zeus_Hydro) {
    vgas[0] = static_cast<Real>(0.5) *
              (baryon_field[vel1_num][index] + baryon_field[vel1_num][index + offset[0]]);
    vgas[1] = static_cast<Real>(0.5) *
              (baryon_field[vel2_num][index] + baryon_field[vel2_num][index + offset[1]]);
    vgas[2] = static_cast<Real>(0.5) *
              (baryon_field[vel3_num][index] + baryon_field[vel3_num][index + offset[2]]);
    return true;
  }
  return false;
}

/* Compute uniform grid cell volume across active GridRank dimensions. */
Real ComputeGridCellVolume(int grid_rank, const FLOAT *const cell_width[MAX_DIMENSION]);

#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

}  // namespace subgrid
}  // namespace enzo

#endif  // ENZO_SUBGRID_KERNELS_H_
