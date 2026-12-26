/***********************************************************************
/
/  CONVERT LOCAL SHINING STARS INTO RANK-LOCAL RADIATIVE TRANSFER SOURCES
/
/  PURPOSE:
/    Populates rank-local `GlobalRadiationSources` directly from active
/    shining entries in `RankStarTable` (preserving any rank-local
/    `IsActiveParticle` entries initialized by `ActiveParticleInitialize`)
/    with zero `Star *AllStars` global gathers.
/
************************************************************************/

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"

#define NO_MEAN_ENERGY

RadiationSourceEntry *DeleteRadiationSource(RadiationSourceEntry *RS);

/*
 * StarParticleRadTransfer
 *
 * Purpose & pipeline role:
 *   Rebuilds rank-local star entries in GlobalRadiationSources directly from
 *   active shining stars in RankStarTable prior to radiative transfer
 *   (EvolvePhotons), without any global star gather.
 *
 * Governing physics & units:
 *   Evaluates multi-group stellar photon rates Q[0..nbins-1] [photons/s] via
 *   Star::ComputePhotonRates, converts total luminosity into code photon
 *   density rate using LConv = TimeUnits / LengthUnits^3, normalizes the SED
 *   weights, and sets source ramp times in code time (yr_s / TimeUnits) for
 *   PopII, PopIII (10 kyr), and SimpleSource (SimpleRampTime Myr). When
 *   RadiativeTransferOpticallyThinH2 is enabled, stores Lyman-Werner Q[3] *
 *   LConv in LWLuminosity.
 *
 * Algorithm steps:
 *   Step 1: Initialize GlobalRadiationSources sentinel or purge non-AP star
 *     sources while preserving rank-local ActiveParticle radiation entries.
 *   Step 2: Fetch unit conversions at PhotonTime and iterate over local
 *     shining stars in RankStarTable.
 *   Step 3: Compute and normalize multi-bin photon rates, compute ramp time,
 *     and prepend the RadiationSourceEntry to GlobalRadiationSources.
 *
 * MPI / residency invariants:
 *   Purely rank-local (zero MPI communication); skips modification when
 *   ProblemType == 50. Sets GridID and GridLevel to INT_UNDEFINED so
 *   EvolvePhotons resolves exact local grid indices.
 */
int StarParticleRadTransfer([[maybe_unused]] LevelHierarchyEntry *LevelArray[],
                            [[maybe_unused]] int level) {
  /* If photon test simulation, don't change the static radiation sources. */
  if (ProblemType == 50) {
    return SUCCESS;
  }

  // Step 1: Initialize list sentinel or purge stale star entries, preserving AP sources.
  if (GlobalRadiationSources == NULL) {
    GlobalRadiationSources = new RadiationSourceEntry;
    GlobalRadiationSources->NextSource = NULL;
    GlobalRadiationSources->PreviousSource = NULL;
  } else {
    // Purge only non-ActiveParticle entries so rank-local AP radiation sources
    // enrolled during ActiveParticleInitialize remain intact.
    RadiationSourceEntry *rs = GlobalRadiationSources->NextSource;
    while (rs != NULL) {
      if (!rs->IsActiveParticle) {
        rs = DeleteRadiationSource(rs);
      } else {
        rs = rs->NextSource;
      }
    }
  }

  // Step 2: Fetch CGS-to-code unit factors at PhotonTime and scan local RankStarTable stars.
  auto &table = enzo::particles::RankStarTable::instance();
  const int nloc = table.num_local_stars();
  if (nloc <= 0) {
    return SUCCESS;
  }

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, PhotonTime);

  const double LConv =
      static_cast<double>(TimeUnits) / std::pow(static_cast<double>(LengthUnits), 3);
  const Real TimeInYears = yr_s / TimeUnits;

  int nbins = 0;
  double Q[MAX_ENERGY_BINS];
  Real energies[MAX_ENERGY_BINS];

  for (int i = 0; i < nloc; ++i) {
    Star cstar;
    table.record_to_star(i, cstar);
    if (!cstar.IsARadiationSource(PhotonTime)) {
      continue;
    }

    for (int b = 0; b < MAX_ENERGY_BINS; ++b) {
      energies[b] = Real(0.0);
      Q[b] = 0.0;
    }
    if (cstar.ComputePhotonRates(TimeUnits, nbins, energies, Q) == FAIL) {
      ENZO_FAIL("Error in ComputePhotonRates.\n");
    }

    // Step 3: Normalize SED, compute luminosity (code units) and ramp time, and prepend source.
    const double raw_q_lw = Q[3];
    double QTotal = 0.0;
    for (int j = 0; j < nbins; ++j) {
      QTotal += Q[j];
    }
    if (QTotal < tiny_number || QTotal == 0.0) {
      continue;
    }
    for (int j = 0; j < nbins; ++j) {
      Q[j] /= QTotal;
    }

#ifdef USE_MEAN_ENERGY
    double meanEnergy = 0.0;
    for (int j = 0; j < nbins; ++j) {
      meanEnergy += energies[j] * Q[j];
    }
    nbins = 1;
    energies[0] = meanEnergy;
    Q[0] = 1.0;
#endif /* USE_MEAN_ENERGY */

    Real ramptime = Real(0.0);
    if (cstar.ReturnType() == PopII) {
      if (StarClusterUnresolvedModel) {
        ramptime = cstar.ReturnLifetime();
      } else {
        ramptime = TimeInYears * StarClusterMinDynamicalTime;
      }
    } else if (cstar.ReturnType() == PopIII) {
      ramptime = TimeInYears * Real(10.0e3);
    } else if (cstar.ReturnType() == SimpleSource) {
      ramptime = TimeInYears * Real(1.0e6) * SimpleRampTime;
    }

    RadiationSourceEntry *RadSource = cstar.RadiationSourceInitialize();
    // Force EvolvePhotons to resolve exact (GridLevel, GridID) index into LevelArray Grids[][].
    RadSource->GridID = INT_UNDEFINED;
    RadSource->GridLevel = INT_UNDEFINED;
    RadSource->IsActiveParticle = false;
    RadSource->Luminosity = QTotal * LConv;
    RadSource->RampTime = ramptime;
    RadSource->EnergyBins = nbins;
    RadSource->Energy = new Real[nbins];
    RadSource->SED = new Real[nbins];
    if (RadiativeTransferOpticallyThinH2) {
      RadSource->LWLuminosity = static_cast<Real>(raw_q_lw * LConv);
    } else {
      RadSource->LWLuminosity = Real(0.0);
    }

    for (int j = 0; j < nbins; ++j) {
      RadSource->Energy[j] = energies[j];
      RadSource->SED[j] = static_cast<Real>(Q[j]);
    }
    RadSource->Orientation = NULL;

    if (GlobalRadiationSources->NextSource != NULL) {
      GlobalRadiationSources->NextSource->PreviousSource = RadSource;
    }
    GlobalRadiationSources->NextSource = RadSource;
  }

  return SUCCESS;
}
