/***********************************************************************
/
/  RECALIBRATE BONDI ACCRETING MASS VIA GatherMultiGridRadialShells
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

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, double *MassUnits, FLOAT Time);

// Batch-calibrates Bondi accretion rates for rank-local MBH particles when
// MBHAccretingMassRatio == BONDI_ACCRETION_CORRECT_NUMERICAL using a single collective
// GatherMultiGridRadialShells pass across levels 0..max_populated_level. Inputs pos_xyz,
// bondi_radii [code length], and densities [code density] yield shifted bondi_radii (+2*dx)
// and ratios_out = shell_avg_density / densities[i] (1.0 if skipped); collective on MPI ranks.
int RecalibrateAccretingMassBatch(LevelHierarchyEntry *LevelArray[], int level,
                                  const std::vector<PINT> &ids, const std::vector<Coord> &pos_xyz,
                                  std::vector<Real> &bondi_radii,
                                  const std::vector<Real> &densities,
                                  std::vector<Real> &ratios_out) {
  const std::size_t n = ids.size();
  ratios_out.assign(n, static_cast<Real>(1.0));

  // Ensure the hierarchy AABB index is built and fetch CGS mass units at current Time.
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);
  const Real dx = static_cast<Real>(aabb.level_cell_width(level));
  const int max_pop = std::max(0, aabb.max_populated_level());

  const FLOAT Time = LevelArray[level]->GridData->ReturnTime();
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  double MassUnits = 1.0;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
           Time);

  // Queue 2-bin radial shell requests [0, r_B) and [r_B, r_B+dx) for resolved MBHs (r_B > dx).
  std::vector<enzo::particles::RadialShellRequest> reqs;
  std::vector<std::size_t> req_owner;
  for (std::size_t i = 0; i < n; ++i) {
    if (MBHAccretion <= 0 || bondi_radii[i] <= static_cast<Real>(0) ||
        densities[i] <= static_cast<Real>(0) ||
        MBHAccretingMassRatio != BONDI_ACCRETION_CORRECT_NUMERICAL) {
      continue;
    }
    if (dx >= bondi_radii[i]) {
      continue;
    }
    enzo::particles::RadialShellRequest q{};
    q.source_id = ids[i];
    for (int d = 0; d < 3; ++d) {
      q.pos[d] = pos_xyz[3 * i + static_cast<std::size_t>(d)];
    }
    q.min_level = 0;
    q.max_level = max_pop;
    q.num_bins = 2;
    q.bin_edges[0] = static_cast<Real>(0);
    q.bin_edges[1] = bondi_radii[i];
    q.bin_edges[2] = bondi_radii[i] + dx;
    reqs.push_back(q);
    req_owner.push_back(i);
  }

  // Execute collective NBX radial-shell gather, then evaluate shell-averaged density ratios.
  std::vector<enzo::particles::RadialShellHistogram> hists;
  if (enzo::particles::GatherMultiGridRadialShells(LevelArray, 0, reqs, hists) == FAIL) {
    return FAIL;
  }

  for (std::size_t qi = 0; qi < reqs.size(); ++qi) {
    const std::size_t i = req_owner[qi];
    const double m0 = hists[qi].mass_msun[0];
    const double m1 = m0 + hists[qi].mass_msun[1];
    if (!(m0 > 0.0) || !(m1 > 0.0)) {
      ENZO_FAIL("RecalibrateAM: MassEnclosed = 0; something is wrong!\n");
    }
    bondi_radii[i] += static_cast<Real>(2) * dx;
    const double r_eval = static_cast<double>(bondi_radii[i]);
    const double avg_rho = ((m1 - m0) * SolarMass / MassUnits) /
                           (4.0 * PI * r_eval * r_eval * static_cast<double>(dx));
    ratios_out[i] = static_cast<Real>(avg_rho / static_cast<double>(densities[i]));
  }
  return SUCCESS;
}
