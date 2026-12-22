/***********************************************************************
/
/  RESTART RADIATIVE TRANSFER (RANK-LOCAL MORAY + DistributedSourceLET)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "phys_constants.h"
#include "rt/DistributedSourceLET.h"

#define CONVERGE 0.001

int EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], FLOAT GridTime,
                  int level, int LoopTime = TRUE);
int StarParticleRadTransfer(LevelHierarchyEntry *LevelArray[], int level);

int RestartPhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level) {
  if (!RadiativeTransfer) {
    return SUCCESS;
  }

  enzo_omp::ScopedProfile prof_rt_restart(enzo_omp::PROF_RT_RESTART, level);

  Real LengthUnits = 1, TimeUnits = 1, TemperatureUnits = 1, VelocityUnits = 1, DensityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           MetaData->Time);

  StarParticleRadTransfer(LevelArray, level);

  const Real LightCrossingTime =
      VelocityUnits / (clight * RadiativeTransferPropagationSpeedFraction);
  const FLOAT SavedPhotonTime = PhotonTime;
  const Real SavedPhotonTimestep = dtPhoton;
  const int savedCoupledChemistrySolver = RadiativeTransferCoupledRateSolver;
  const int savedAdaptiveTimestep = RadiativeTransferAdaptiveTimestep;
  PhotonTime -= LightCrossingTime;
  if (RadiativeTransferAdaptiveTimestep == FALSE) {
    dtPhoton = enzo::min(dtPhoton, LightCrossingTime);
  } else {
    dtPhoton = LightCrossingTime;
  }

  int local_has_sources =
      (GlobalRadiationSources != NULL && GlobalRadiationSources->NextSource != NULL) ? 1 : 0;
  int global_has_sources = local_has_sources;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_has_sources, &global_has_sources, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (global_has_sources == 0) {
    RadiativeTransferCoupledRateSolver = savedCoupledChemistrySolver;
    RadiativeTransferAdaptiveTimestep = savedAdaptiveTimestep;
    dtPhoton = SavedPhotonTimestep;
    PhotonTime = SavedPhotonTime;
    return SUCCESS;
  }

  if (debug) {
    enzo::print("Restarting radiative transfer.  Light-crossing time = {:g}\n", LightCrossingTime);
  }

  int PhotonCount = 0;
  int LastPhotonCount = 0;
  RadiativeTransferCoupledRateSolver = FALSE;
  RadiativeTransferAdaptiveTimestep = FALSE;

  while ((dtPhoton > 0.0) && RadiativeTransfer && (MetaData->Time >= PhotonTime)) {
    if (debug) {
      enzo::print("EvolvePhotons[restart]: dt = {:g}, Time = {:f}, ", dtPhoton, PhotonTime);
    }
    EvolvePhotons(MetaData, LevelArray, MetaData->Time, 0, FALSE);

    PhotonCount = 0;
    for (int _level = 0; _level < MAX_DEPTH_OF_HIERARCHY; ++_level) {
      for (LevelHierarchyEntry *Temp = LevelArray[_level]; Temp != NULL;
           Temp = Temp->NextGridThisLevel) {
        PhotonCount += Temp->GridData->CountPhotonNumber();
      }
    }

#ifdef USE_MPI
    int value = PhotonCount;
    MPI_Allreduce(&value, &PhotonCount, 1, enzo::mpi_type<int>(), MPI_SUM, MPI_COMM_WORLD);
#endif /* USE_MPI */

    if (LastPhotonCount > 0 &&
        enzo::abs(Real(PhotonCount - LastPhotonCount)) / Real(LastPhotonCount) < CONVERGE) {
      PhotonTime = SavedPhotonTime + enzo::coord_epsilon;
      break;
    }

    if ((PhotonCount == 0 && LastPhotonCount == 0) || RadiativeTransferAdaptiveTimestep > 0) {
      PhotonTime = SavedPhotonTime + enzo::coord_epsilon;
      break;
    }

    LastPhotonCount = PhotonCount;
  }

  for (int _level = 0; _level < MAX_DEPTH_OF_HIERARCHY; ++_level) {
    for (LevelHierarchyEntry *Temp = LevelArray[_level]; Temp != NULL;
         Temp = Temp->NextGridThisLevel) {
      Temp->GridData->DeletePhotonPackages();
    }
  }

  RadiativeTransferAdaptiveTimestep = savedAdaptiveTimestep;
  RadiativeTransferCoupledRateSolver = savedCoupledChemistrySolver;
  dtPhoton = SavedPhotonTimestep;

  /* Optically thin Lyman-Werner (H2) radiation field via DistributedSourceLET */
  if (RadiativeTransferOpticallyThinH2) {
    std::vector<grid *> lw_grids;
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
      for (LevelHierarchyEntry *Temp = LevelArray[lvl]; Temp != NULL;
           Temp = Temp->NextGridThisLevel) {
        if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          lw_grids.push_back(Temp->GridData);
        }
      }
    }

    int NumberOfSources = 0;
    if (ProblemType == 50) {
      for (RadiationSourceEntry *rs =
               (GlobalRadiationSources != NULL) ? GlobalRadiationSources->NextSource : NULL;
           rs != NULL; rs = rs->NextSource) {
        ++NumberOfSources;
      }
    } else {
      enzo::rt::DistributedSourceLET::instance().ensure_built(
          lw_grids.empty() ? nullptr : lw_grids.data(), static_cast<int>(lw_grids.size()),
          PhotonTime);
      NumberOfSources = enzo::rt::DistributedSourceLET::instance().global_source_count();
    }

    if (NumberOfSources > 0) {
      for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
        for (LevelHierarchyEntry *Temp = LevelArray[lvl]; Temp != NULL;
             Temp = Temp->NextGridThisLevel) {
          Temp->GridData->InitializeTemperatureFieldForH2Shield();
        }
      }
      if (enzo::target::gpu_active()) {
        if (!lw_grids.empty()) {
          grid::AddH2DissociationBatch(lw_grids.data(), static_cast<int>(lw_grids.size()),
                                       NumberOfSources);
        }
      } else {
        for (grid *g : lw_grids) {
          g->AddH2Dissociation(NumberOfSources);
        }
      }
      for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
        for (LevelHierarchyEntry *Temp = LevelArray[lvl]; Temp != NULL;
             Temp = Temp->NextGridThisLevel) {
          Temp->GridData->FinalizeTemperatureFieldForH2Shield();
        }
      }
    }
  }

  return SUCCESS;
}
