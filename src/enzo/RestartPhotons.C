/***********************************************************************

  RESTART RADIATIVE TRANSFER
  written by:  John H. Wise
  date:        30 Mar 2006
  modified1:   
  
  Purpose: When we restart with radiation sources already in place, we
           must calculate the pre-existing radiation field before any
           other physics is cacluated.  We subtract a light-crossing
           time of the box from PhotonTime and run EvolvePhotons until
           the current time is reached.  This should populate the
           entire box with the correct radiation field.

 ***********************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <stdlib.h>
#include <stdio.h>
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
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "phys_constants.h"

#define CONVERGE 0.001

Eint EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Star *&AllStars,
                   FLOAT GridTime, Eint level, Eint LoopTime = TRUE);
Eint StarParticleRadTransfer(LevelHierarchyEntry *LevelArray[], Eint level, Star *AllStars);

Eint RestartPhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                    Star *AllStars) {
  Eint _level;
  LevelHierarchyEntry *Temp;

  //MetaData->FirstTimestepAfterRestart = FALSE;

  if (!RadiativeTransfer)
    return SUCCESS;

  enzo_omp::ScopedProfile prof_rt_restart(enzo_omp::PROF_RT_RESTART, level);

  /* Get units. */

  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           MetaData->Time);

  StarParticleRadTransfer(LevelArray, level, AllStars);

  /* Light crossing time */

  Real LightCrossingTime = (VelocityUnits) / (clight * RadiativeTransferPropagationSpeedFraction);
  FLOAT SavedPhotonTime = PhotonTime;
  Real SavedPhotonTimestep = dtPhoton;
  Eint savedCoupledChemistrySolver = RadiativeTransferCoupledRateSolver;
  Eint savedAdaptiveTimestep = RadiativeTransferAdaptiveTimestep;
  PhotonTime -= LightCrossingTime;
  if (RadiativeTransferAdaptiveTimestep == FALSE)
    dtPhoton = enzo::min(dtPhoton, LightCrossingTime);
  else
    dtPhoton = 1.0 * LightCrossingTime;

  if (GlobalRadiationSources->NextSource == NULL) {
    RadiativeTransferCoupledRateSolver = savedCoupledChemistrySolver;
    RadiativeTransferAdaptiveTimestep = savedAdaptiveTimestep;
    dtPhoton = SavedPhotonTimestep;
    PhotonTime = SavedPhotonTime;
    return SUCCESS;
  }

  if (debug)
    enzo::print("Restarting radiative transfer.  Light-crossing time = {:g}\n", LightCrossingTime);

  /* Solve radiative transfer */

  Eint PhotonCount, LastPhotonCount = 0;
  RadiativeTransferCoupledRateSolver = FALSE;
  RadiativeTransferAdaptiveTimestep = FALSE;

  while ((dtPhoton > 0.) && RadiativeTransfer && (MetaData->Time >= PhotonTime)) {
    if (debug)
      enzo::print("EvolvePhotons[restart]: dt = {:g}, Time = {:f}, ", dtPhoton, PhotonTime);
    EvolvePhotons(MetaData, LevelArray, AllStars, MetaData->Time, 0, FALSE);

    PhotonCount = 0;
    for (_level = 0; _level < MAX_DEPTH_OF_HIERARCHY; _level++) {
      Temp = LevelArray[_level];
      while (Temp != NULL) {
        PhotonCount += Temp->GridData->CountPhotonNumber();
        Temp = Temp->NextGridThisLevel;
      }
    }

#ifdef USE_MPI
    Eint value = PhotonCount;
    MPI_Allreduce(&value, &PhotonCount, 1, enzo::mpi_type<Eint>(), MPI_SUM, MPI_COMM_WORLD);
#endif /* USE_MPI */

    if (LastPhotonCount > 0)
      if (enzo::abs(Real(PhotonCount - LastPhotonCount)) / Real(LastPhotonCount) < CONVERGE) {
        PhotonTime = SavedPhotonTime + enzo::coord_epsilon;
        break;
      }

    if ((PhotonCount == 0 && LastPhotonCount == 0) || RadiativeTransferAdaptiveTimestep > 0) {
      PhotonTime = SavedPhotonTime + enzo::coord_epsilon;
      break;
    }

    LastPhotonCount = PhotonCount;

  } /* ENDWHILE evolve photon */

  /* Delete restart photons */

  for (_level = 0; _level < MAX_DEPTH_OF_HIERARCHY; _level++)
    for (Temp = LevelArray[_level]; Temp; Temp = Temp->NextGridThisLevel)
      Temp->GridData->DeletePhotonPackages();

  RadiativeTransferAdaptiveTimestep = savedAdaptiveTimestep;
  RadiativeTransferCoupledRateSolver = savedCoupledChemistrySolver;
  dtPhoton = SavedPhotonTimestep;

  /* Optically thin Lyman-Werner (H2) radiation field */

  if (AllStars == NULL)
    return SUCCESS;

  Eint NumberOfSources = 0;
  Star *cstar = AllStars->NextStar;
  while (cstar != NULL) {
    cstar = cstar->NextStar;
    NumberOfSources++;
  }

  if (RadiativeTransferOpticallyThinH2) {
    if (enzo::target::gpu_active()) {
      std::vector<grid *> lw_grids;
      for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
        for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
          Temp->GridData->InitializeTemperatureFieldForH2Shield();
          if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber)
            lw_grids.push_back(Temp->GridData);
        }
      if (!lw_grids.empty()) {
        grid::AddH2DissociationBatch(lw_grids.data(), static_cast<Eint>(lw_grids.size()), AllStars,
                                     NumberOfSources);
      }
      for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
        for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
          Temp->GridData->FinalizeTemperatureFieldForH2Shield();
    } else {
      for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
        for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
          Temp->GridData->InitializeTemperatureFieldForH2Shield();
          Temp->GridData->AddH2Dissociation(AllStars, NumberOfSources);
          Temp->GridData->FinalizeTemperatureFieldForH2Shield();
        }
    }
  }

  return SUCCESS;
}
