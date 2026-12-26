/***********************************************************************
/
/  RECALIBRATE MBH FEEDBACK THERMAL RADIUS VIA GatherMultiGridRadialShells
/
************************************************************************/

#include <cmath>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "StarParticleData.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "phys_constants.h"

// Iteratively expands MBH thermal feedback spheres (MBHFeedback == 1 and
// MBHFeedbackThermalRadius < 0) via batched GatherMultiGridRadialShells passes until each
// encloses target_mass = (4*pi/3)*|MBHFeedbackThermalRadius|^3 [Msun], rescaling code-unit
// ejecta_dens, ejecta_metal_dens, and ejecta_thermal_energy by (init_r / radii)^3 (plus
// optional 1/r^2 or constant-specific-energy weighting). Collective across all MPI ranks.
int RecalibrateMBHFeedbackThermalRadiusBatch(
    LevelHierarchyEntry *LevelArray[], int level, const std::vector<int> &star_indices,
    std::vector<Real> &radii, std::vector<double> &ejecta_dens,
    std::vector<double> &ejecta_metal_dens, std::vector<double> &ejecta_thermal_energy,
    const std::vector<PINT> &ids, const std::vector<Coord> &pos_xyz) {
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);
  const Real dx = static_cast<Real>(aabb.level_cell_width(level));
  const int max_pop = std::max(0, aabb.max_populated_level());
  const double target_mass =
      (4.0 * pi / 3.0) * std::pow(static_cast<double>(-MBHFeedbackThermalRadius), 3.0);

  // Initialize target enclosed mass [Msun] and per-star shell accumulation state.
  const std::size_t n = star_indices.size();
  std::vector<Real> init_r = radii;
  std::vector<double> cum_mass(n, 0.0);
  std::vector<double> cum_inv_r2(n, 0.0);
  std::vector<std::uint8_t> done(n, (MBHFeedback != 1 || MBHFeedbackThermalRadius >= 0) ? 1U : 0U);

  // Expand spheres outward in up to 8 batches of kMaxRadialBins * dx radial shells per pass.
  for (int pass = 0; pass < 8; ++pass) {
    std::vector<enzo::particles::RadialShellRequest> reqs;
    std::vector<std::size_t> req_owner;
    for (std::size_t i = 0; i < n; ++i) {
      if (done[i] != 0U) {
        continue;
      }
      enzo::particles::RadialShellRequest q{};
      q.source_id = ids[i];
      for (int d = 0; d < 3; ++d) {
        q.pos[d] = pos_xyz[3 * i + static_cast<std::size_t>(d)];
      }
      q.min_level = 0;
      q.max_level = max_pop;
      q.num_bins = enzo::particles::kMaxRadialBins;
      const Real base_r = (pass == 0) ? static_cast<Real>(0) : radii[i];
      q.bin_edges[0] = base_r;
      for (int b = 1; b <= q.num_bins; ++b) {
        q.bin_edges[b] = radii[i] + static_cast<Real>(b) * dx;
      }
      reqs.push_back(q);
      req_owner.push_back(i);
    }

    // Gather shell masses collectively and freeze each star once enclosed mass >= target_mass.
    std::vector<enzo::particles::RadialShellHistogram> hists;
    if (enzo::particles::GatherMultiGridRadialShells(LevelArray, 0, reqs, hists) == FAIL) {
      return FAIL;
    }

    int local_pending = 0;
    for (std::size_t qi = 0; qi < reqs.size(); ++qi) {
      const std::size_t i = req_owner[qi];
      const auto &q = reqs[qi];
      const auto &h = hists[qi];
      for (int b = 0; b < q.num_bins; ++b) {
        cum_mass[i] += h.mass_msun[b];
        cum_inv_r2[i] += h.inv_r2_sum[b];
        radii[i] = q.bin_edges[b + 1];
        if (!(cum_mass[i] > 0.0)) {
          ENZO_FAIL("RecalibrateMFTR: MassEnclosed = 0, something is wrong!\n");
        }
        if (cum_mass[i] >= target_mass) {
          done[i] = 1U;
          break;
        }
      }
      if (done[i] == 0U) {
        local_pending = 1;
      }
    }

    // Synchronize convergence across all MPI ranks before launching another shell pass.
    int global_pending = local_pending;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&local_pending, &global_pending, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    if (global_pending == 0) {
      break;
    }
  }

  // Rescale code-unit ejecta densities and thermal energy to the calibrated feedback radius.
  for (std::size_t i = 0; i < n; ++i) {
    if (MBHFeedback == 1 && MBHFeedbackThermalRadius < 0 && radii[i] > static_cast<Real>(0)) {
      const double scale3 =
          std::pow(static_cast<double>(init_r[i]) / static_cast<double>(radii[i]), 3.0);
      ejecta_dens[i] *= scale3;
      ejecta_metal_dens[i] *= scale3;
      ejecta_thermal_energy[i] *= scale3;
#ifdef USE_ONE_OVER_RSQUARED
      if (cum_inv_r2[i] > 0.0) {
        ejecta_thermal_energy[i] *= scale3 / cum_inv_r2[i];
      }
#endif
#ifdef CONSTANT_SPECIFIC
      if (cum_mass[i] > 0.0) {
        ejecta_thermal_energy[i] *= target_mass / cum_mass[i];
      }
#endif
    }
  }
  return SUCCESS;
}
