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

#include <cmath>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "phys_constants.h"

Real bondi_alpha(Real x);

namespace enzo {
namespace subgrid {

/* 1 / 1.2^3 dilution factor for uniform deposition in a 1.2 * R sphere. */
inline constexpr double kFeedbackSphereDilution = 0.578704;
inline constexpr double kFeedbackSphereRampNorm = 0.98;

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
  Eint num_cells = 0;
};

/* Accumulate Gaussian-weighted density and optional temperature/mass statistics
   over cells inside accretion_radius around pos[0..2]. */
inline GaussianAccretionSphereStats AccumulateGaussianAccretionSphere(
    const Eint grid_start[3], const Eint grid_end[3], const Eint grid_dim[3],
    const FLOAT *const cell_left[3], const FLOAT *const cell_width[3], const Real *density,
    const Real *temperature, const FLOAT pos[3], FLOAT accretion_radius, FLOAT kernel_radius,
    Real cell_volume) {
  GaussianAccretionSphereStats stats;
  const FLOAT r_acc2 = accretion_radius * accretion_radius;
  const FLOAT rk2 = kernel_radius * kernel_radius;

  for (Eint k = grid_start[2]; k <= grid_end[2]; k++) {
    const FLOAT dz = (cell_left[2][k] + 0.5 * cell_width[2][k]) - pos[2];
    const FLOAT dz2 = enzo::pow(dz, 2);
    for (Eint j = grid_start[1]; j <= grid_end[1]; j++) {
      const FLOAT dy = (cell_left[1][j] + 0.5 * cell_width[1][j]) - pos[1];
      const FLOAT dy2 = enzo::pow(dy, 2);
      Eint index = grid_start[0] + (j + k * grid_dim[1]) * grid_dim[0];
      for (Eint i = grid_start[0]; i <= grid_end[0]; i++, index++) {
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
  return static_cast<Real>(kFeedbackSphereRampNorm *
                           (0.5 - 0.5 * std::tanh(10.0 * (r_over_r0 - 1.0))));
}

struct SpeciesIndices {
  Eint de = 0;
  Eint hi = 0;
  Eint hii = 0;
  Eint hei = 0;
  Eint heii = 0;
  Eint heiii = 0;
  Eint hm = 0;
  Eint h2i = 0;
  Eint h2ii = 0;
  Eint di = 0;
  Eint dii = 0;
  Eint hdi = 0;
};

/* Scale all active MultiSpecies density fields at a single cell by `scale`. */
inline void ScaleMultiSpeciesAtCell(Real *const *baryon_field, Eint index, Eint multi_species,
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
  Eint index = 0;
  Real nx = 0.0;
  Real ny = 0.0;
  Real nz = 0.0;
};

/* Collect outer-shell cells of the (2*supercell_radius + 1)^3 supercell around
   (i_c, j_c, k_c) whose unit displacement falls within the bipolar opening cone
   |r_hat . n_axis| > cos_theta. */
inline Eint CollectSupercellJetEdges(Eint i_c, Eint j_c, Eint k_c, Eint dim0, Eint dim1,
                                     Eint supercell_radius, Real nx_axis, Real ny_axis,
                                     Real nz_axis, Real cos_theta, Eint max_edges,
                                     SupercellJetEdge *edges, Eint *n_inside_out = nullptr) {
  Eint n_edge = 0;
  Eint n_inside = 0;
  for (Eint kk = -supercell_radius; kk <= supercell_radius; kk++) {
    for (Eint jj = -supercell_radius; jj <= supercell_radius; jj++) {
      for (Eint ii = -supercell_radius; ii <= supercell_radius; ii++) {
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
  Eint norm_outer;
  Eint norm_inner;
  Eint inj_outer;
  Eint inj_inner;
  Eint t0;  // transverse axis multiplied by cos(phi)
  Eint t1;  // transverse axis multiplied by sin(phi)
};

/* Axis mapping for ClusterSMBHFeedback jet_dim in {0, 1, 2}, preserving
   exact normalization summation order and transverse (cos, sin) orientation. */
inline ClusterSMBHJetAxes GetClusterSMBHJetAxes(Eint jet_dim) {
  static constexpr ClusterSMBHJetAxes kAxes[3] = {
      {1, 2, 1, 2, 2, 1},  // jet_dim == 0 (x): norm/inj (j, k), t0 = z, t1 = y
      {2, 0, 0, 2, 2, 0},  // jet_dim == 1 (y): norm (k, i), inj (i, k), t0 = z, t1 = x
      {1, 0, 1, 0, 0, 1},  // jet_dim == 2 (z): norm/inj (j, i), t0 = x, t1 = y
  };
  return kAxes[jet_dim % 3];
}

/* Extract cell-centered gas velocity for PPM/MHD_Li (cell-centered) or Zeus (face-averaged).
   Returns false for unsupported HydroMethod values. */
inline bool ExtractCellCenteredGasVelocity(Eint hydro_method, Real *const *baryon_field,
                                           Eint vel1_num, Eint vel2_num, Eint vel3_num, Eint index,
                                           const Eint offset[3], Real vgas[3]) {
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
Real ComputeGridCellVolume(Eint grid_rank, const FLOAT *const cell_width[MAX_DIMENSION]);

}  // namespace subgrid
}  // namespace enzo

#endif  // ENZO_SUBGRID_KERNELS_H_
