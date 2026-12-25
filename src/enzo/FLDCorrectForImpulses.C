/***********************************************************************
/
/  ADD 1/R^2 RADIATION IMPULSES FOR SOURCES CREATED SINCE LAST FLD CALL
/
/  PURPOSE:
/    Scans rank-local `RankStarTable` for newly born sources in
/    [FLDTime - dtFLD, FLDTime] with `!added_emissivity`, exchanges ONLY
/    the delta of newly born compact impulse descriptors across ranks (zero
/    payload communication on steps with 0 newly born sources), marks
/    `added_emissivity = 1` directly in `RankStarTable`, and deposits the
/    1/r^2 radiation impulse onto local grids.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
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
#include "StarParticleData.h"
#include "ImplicitProblemABC.h"
#include "mpi/EnzoMpi.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"

namespace {

struct FLDImpulseWirePOD {
  Coord pos[3];
  Coord birth_time;
  double luminosity;
  PINT id;
};

}  // namespace

int FLDCorrectForImpulses(int field, LevelHierarchyEntry *LevelArray[], [[maybe_unused]] int level,
                          FLOAT FLDTime, Real dtFLD) {
  double sigma = 0.0;
  switch (field) {
    case kdissH2I:
      sigma = sigmaH2I_LW;
      break;
    default:
      if (debug) {
        enzo::print(stderr, "radiation field = {}\n", field);
      }
      ENZO_FAIL("Free-streaming radiation field not recognized.");
      break;
  }

  if (dtFLD <= Real(0.0)) {
    return SUCCESS;
  }

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, PhotonTime);

  if (ProblemType == 50) {
    const double LConv =
        static_cast<double>(TimeUnits) / std::pow(static_cast<double>(LengthUnits), 3);
    for (RadiationSourceEntry *RS =
             (GlobalRadiationSources != NULL) ? GlobalRadiationSources->NextSource : NULL;
         RS != NULL; RS = RS->NextSource) {
      if (RS->AddedEmissivity || RS->CreationTime < FLDTime - dtFLD) {
        continue;
      }
      const Real TimeFraction = (enzo::min(RS->CreationTime + RS->LifeTime, FLDTime) -
                                 enzo::max(RS->CreationTime, FLDTime - dtFLD)) /
                                dtFLD;
      RS->AddedEmissivity = true;
      const double Luminosity = (RS->Luminosity * RS->SED[3] / LConv) * TimeFraction;
      for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
        for (LevelHierarchyEntry *Temp = LevelArray[lvl]; Temp != NULL;
             Temp = Temp->NextGridThisLevel) {
          Temp->GridData->AddRadiationImpulse(field, Luminosity, sigma, RS->CreationTime,
                                              RS->Position);
        }
      }
    }
    return SUCCESS;
  }

  auto &table = enzo::particles::RankStarTable::instance();
  auto &mut_recs = table.mutable_records();
  const int nloc = table.num_local_stars();

  std::vector<FLDImpulseWirePOD> local_impulses;
  int nbins = 0;
  Real energies[MAX_ENERGY_BINS];
  double LL[MAX_ENERGY_BINS];

  for (int i = 0; i < nloc; ++i) {
    auto &rec = mut_recs[static_cast<std::size_t>(i)];
    if (rec.added_emissivity != 0U || rec.birth_time < FLDTime - dtFLD ||
        rec.birth_time >= FLDTime) {
      continue;
    }
    Star s;
    table.record_to_star(i, s);
    for (int eb = 0; eb < MAX_ENERGY_BINS; ++eb) {
      energies[eb] = Real(0.0);
      LL[eb] = 0.0;
    }
    if (s.ComputePhotonRates(TimeUnits, nbins, energies, LL) == FAIL) {
      continue;
    }
    const Real TimeFraction =
        (enzo::min(rec.birth_time + static_cast<Coord>(rec.lifetime), FLDTime) -
         enzo::max(rec.birth_time, FLDTime - dtFLD)) /
        dtFLD;
    rec.added_emissivity = 1U;
    if (TimeFraction <= Real(0.0) || LL[3] <= 0.0) {
      continue;
    }
    FLDImpulseWirePOD imp{};
    imp.pos[0] = rec.pos[0];
    imp.pos[1] = rec.pos[1];
    imp.pos[2] = rec.pos[2];
    imp.birth_time = rec.birth_time;
    imp.luminosity = LL[3] * static_cast<double>(TimeFraction);
    imp.id = rec.id;
    local_impulses.push_back(imp);
  }

  int loc_cnt = static_cast<int>(local_impulses.size());
  int glb_cnt = loc_cnt;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_cnt, &glb_cnt, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  if (glb_cnt <= 0) {
    return SUCCESS;
  }

  std::vector<FLDImpulseWirePOD> all_impulses;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<int> cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_cnt, 1, MPI_INT, cnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    for (int r = 1; r < NumberOfProcessors; ++r) {
      displs[static_cast<std::size_t>(r)] =
          displs[static_cast<std::size_t>(r - 1)] + cnts[static_cast<std::size_t>(r - 1)];
    }
    all_impulses.resize(static_cast<std::size_t>(glb_cnt));
    const MPI_Datatype dt = enzo::mpi::contiguous_type<FLDImpulseWirePOD>();
    MPI_Allgatherv(loc_cnt > 0 ? local_impulses.data() : nullptr, loc_cnt, dt, all_impulses.data(),
                   cnts.data(), displs.data(), dt, MPI_COMM_WORLD);
  } else
#endif
  {
    all_impulses.swap(local_impulses);
  }

  if (all_impulses.size() > 1) {
    std::sort(all_impulses.begin(), all_impulses.end(),
              [](const FLDImpulseWirePOD &a, const FLDImpulseWirePOD &b) { return a.id < b.id; });
  }

  for (auto &imp : all_impulses) {
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
      for (LevelHierarchyEntry *Temp = LevelArray[lvl]; Temp != NULL;
           Temp = Temp->NextGridThisLevel) {
        Temp->GridData->AddRadiationImpulse(field, imp.luminosity, sigma, imp.birth_time, imp.pos);
      }
    }
  }

  return SUCCESS;
}
