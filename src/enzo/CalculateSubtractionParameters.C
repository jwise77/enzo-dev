/***********************************************************************
/
/  CALCULATE MBH MASS SUBTRACTION PARAMETERS VIA GatherMultiGridRadialShells
/
************************************************************************/

#include <algorithm>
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
             Real *VelocityUnits, FLOAT Time);

// Batch-compute MBH mass-subtraction radii, enclosed gas masses, and fractional
// density subtraction factors via `GatherMultiGridRadialShells` for `ids`.
// Inputs: `root_cell_width` and `pos_xyz` (code length), `dt_for_star` (code
// time), `masses_msun` (Msun), `last_accr_rates` (Msun/s).
// Outputs: `radii_out` (code length), `subtractions_out` (dimensionless),
// `accreted_masses_out` (Msun). Collective over MPI ranks in `GatherMultiGridRadialShells`.
int CalculateSubtractionParametersBatch(
    LevelHierarchyEntry *LevelArray[], int level, Real root_cell_width, Real dt_for_star,
    const std::vector<PINT> &ids, const std::vector<Coord> &pos_xyz,
    const std::vector<Real> &masses_msun, const std::vector<Real> &last_accr_rates,
    const std::vector<int> &star_levels, std::vector<Real> &radii_out,
    std::vector<double> &subtractions_out, std::vector<double> &accreted_masses_out) {
  const std::size_t n = ids.size();
  radii_out.assign(n, static_cast<Real>(0));
  subtractions_out.assign(n, 0.0);
  accreted_masses_out.assign(n, 0.0);

  if (MBHAccretion <= 0 || MBHAccretionRadius == static_cast<Real>(0)) {
    return SUCCESS;
  }

  // Query CGS unit conversions, ensure AABB index is built, and compute fixed-T sound speed.
  const FLOAT Time = LevelArray[level]->GridData->ReturnTime();
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);
  const int max_pop = std::max(0, aabb.max_populated_level());

  const int cs_int =
      static_cast<int>(std::sqrt(Gamma * kboltz * MBHAccretionFixedTemperature / (Mu * mh)));
  const double cs_sq = static_cast<double>(cs_int) * static_cast<double>(cs_int);

  // Assemble radial shell requests: positive `MBHAccretionRadius` is in pc,
  // negative encodes a safety multiplier on the Bondi radius, clamped to [4, 100] dx.
  std::vector<enzo::particles::RadialShellRequest> reqs;
  reqs.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    const Real star_cw =
        root_cell_width / std::pow(static_cast<Real>(RefineBy), static_cast<Real>(star_levels[i]));
    const Real mdot = std::isnan(last_accr_rates[i]) ? static_cast<Real>(0) : last_accr_rates[i];
    const double accr_msun = static_cast<double>(mdot) * static_cast<double>(dt_for_star) *
                             static_cast<double>(TimeUnits);
    accreted_masses_out[i] = accr_msun;

    Real rad = static_cast<Real>(0);
    if (MBHAccretionRadius > static_cast<Real>(0)) {
      rad = MBHAccretionRadius * static_cast<Real>(pc_cm) / LengthUnits;
    } else if (cs_sq > 0.0) {
      const double safety = static_cast<double>(-MBHAccretionRadius);
      rad = static_cast<Real>(safety * 2.0 * GravConst * static_cast<double>(masses_msun[i]) *
                              SolarMass / cs_sq / static_cast<double>(LengthUnits));
    }
    rad =
        enzo::min(enzo::max(rad, static_cast<Real>(4) * star_cw), static_cast<Real>(100) * star_cw);
    radii_out[i] = rad;

    enzo::particles::RadialShellRequest q{};
    q.source_id = ids[i];
    for (int d = 0; d < 3; ++d) {
      q.pos[d] = pos_xyz[3 * i + static_cast<std::size_t>(d)];
    }
    q.min_level = 0;
    q.max_level = max_pop;
    q.num_bins = 1;
    q.bin_edges[0] = static_cast<Real>(0);
    q.bin_edges[1] = rad;
    reqs.push_back(q);
  }

  // Perform collective multi-grid radial shell mass gather and convert to subtraction fractions.
  std::vector<enzo::particles::RadialShellHistogram> hists;
  if (enzo::particles::GatherMultiGridRadialShells(LevelArray, 0, reqs, hists) == FAIL) {
    return FAIL;
  }

  for (std::size_t i = 0; i < n; ++i) {
    const double m_enc = hists[i].mass_msun[0];
    if (!(m_enc > 0.0)) {
      ENZO_FAIL("CSP: MassEnclosed = 0; something is wrong!\n");
    }
    const double sub = accreted_masses_out[i] / m_enc;
    if (sub < 0.0) {
      ENZO_FAIL("CSP: parameters (most likely MBHAccretionRadius) set wrongly.\n");
    }
    subtractions_out[i] = sub;
  }
  return SUCCESS;
}
