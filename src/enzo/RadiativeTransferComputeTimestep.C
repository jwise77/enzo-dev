/***********************************************************************
/
/  PREPARE THE RADIATIVE TRANSFER MODULE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
/ PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "Star.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiCollectives.h"
#include "phys_constants.h"

extern int LevelCycleCount[MAX_DEPTH_OF_HIERARCHY];
#ifdef TRANSFER
extern int FindMaxRadiationLevelDevice(LevelHierarchyEntry *LevelArray[]);
#endif
//int LastTimestepUseHII = FALSE;
Real LastPhotonDT[2] = {-1, -1};

int RadiativeTransferComputeTimestep(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                     Real dtLevelAbove, int level) {
  if (RadiativeTransferAdaptiveTimestep == FALSE && dtPhoton != FLOAT_UNDEFINED && dtPhoton > 0.0)
    return SUCCESS;

  const int MaxStepsPerHydroStep = 8;
  Real PhotonCourantFactor;

  switch (RadiativeTransferAdaptiveTimestep) {
    case 1:
      PhotonCourantFactor = 1.0;
      break;
    case 2:
      PhotonCourantFactor = 0.2;
      break;
    default:
      PhotonCourantFactor = 1.0;
  }

  // Restrict the increase in dtPhoton to this factor
  const Real MaxDTChange = 30.0;
  // Restrict the decrease in dtPhoton to this factor
  const Real MaxDTDecrease = 1e-10;

  LevelHierarchyEntry *Temp;
  int l, maxLevel, ncells_rad;
  FLOAT HydroTime;
  const Real unchangedLimit = 0.1 * PhotonCourantFactor * huge_number;
  const Real lowerLimit = MaxDTDecrease * LastPhotonDT[0];

  // Search for the maximum level with radiation
  maxLevel = -1;
#ifdef TRANSFER
  if (enzo::target::gpu_active()) {
    maxLevel = FindMaxRadiationLevelDevice(LevelArray);
  } else
#endif
  {
    for (l = MAX_DEPTH_OF_HIERARCHY - 1; l >= 0; l--) {
      ncells_rad = 0;
      for (Temp = LevelArray[l]; Temp; Temp = Temp->NextGridThisLevel) {
        ncells_rad = Temp->GridData->CountRadiationCells();
        if (ncells_rad > 0)
          break;
      }
      if (ncells_rad > 0) {
        maxLevel = l;
        break;
      }
    }
  }
  // Launch maxLevel MPI_Iallreduce overlapped with GetUnits and CosmologyComputeExpansionFactor
  int global_max_level = maxLevel;
  enzo::mpi::AsyncReduction<int> max_level_red;
#ifdef USE_MPI
  max_level_red.start_allreduce(&maxLevel, &global_max_level, 1, MPI_MAX, MPI_COMM_WORLD);
#endif

  // Determine if this is the first timestep (not in restart)
  for (l = 0; l < MAX_DEPTH_OF_HIERARCHY - 1; l++)
    if (LevelCycleCount[l] > 0) {
      break;
    }

  dtPhoton = 10 * huge_number;

  Real AvgLastTimestep;
  FLOAT TimeNow = LevelArray[level]->GridData->ReturnTime();
  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, TimeNow);

  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    CosmologyComputeExpansionFactor(TimeNow, &a, &dadt);
  Real afloat = Real(a);

#ifdef USE_MPI
  max_level_red.wait();
#endif
  maxLevel = global_max_level;
  if (debug)
    enzo::print(stdout, "EvolvePhotons: Maximum level with radiation = {}\n", maxLevel);
  // If no radiation, find the maximum level
  if (maxLevel < 0) {
    for (l = MAX_DEPTH_OF_HIERARCHY - 1; l >= 0; l--) {
      if (LevelArray[l] != NULL) {
        maxLevel = l;
        break;
      }
    }
  }

  // Collect local grids once across levels and sort LPT by active size
  std::vector<grid *> all_local_grids;
  all_local_grids.reserve(256);
  for (l = 0; l < MAX_DEPTH_OF_HIERARCHY - 1; l++)
    for (Temp = LevelArray[l]; Temp; Temp = Temp->NextGridThisLevel)
      if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber)
        all_local_grids.push_back(Temp->GridData);
  if (all_local_grids.size() > 1) {
    std::sort(all_local_grids.begin(), all_local_grids.end(),
              [](grid *a, grid *b) { return a->GetActiveSize() > b->GetActiveSize(); });
  }

  if (RadiativeTransferHIIRestrictedTimestep || RadiativeTransferAdaptiveTimestep == 2) {
    const int nloc = static_cast<int>(all_local_grids.size());
    // Calculate timestep by limiting to a max change in HII
    if (RadiativeTransferHIIRestrictedTimestep && nloc > 0) {
      Real local_dt = dtPhoton;
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1 && !enzo::target::gpu_active()) schedule(dynamic, 1) \
    reduction(min : local_dt)
#endif
      for (int gi = 0; gi < nloc; gi++) {
        Real gdt = all_local_grids[gi]->ComputePhotonTimestepHII(
            DensityUnits, LengthUnits, VelocityUnits, afloat, MetaData->GlobalMaximumkphIfront);
        if (gdt > lowerLimit && gdt < local_dt)
          local_dt = gdt;
      }
      dtPhoton = enzo::min(dtPhoton, local_dt);
    }

    // Calculate timestep by limiting to a max change in intensity
    // (proportional to the I-front speed)
    if (RadiativeTransferAdaptiveTimestep == 2 && nloc > 0) {
      Real local_dt = dtPhoton;
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1 && !enzo::target::gpu_active()) schedule(dynamic, 1) \
    reduction(min : local_dt)
#endif
      for (int gi = 0; gi < nloc; gi++) {
        Real gdt = all_local_grids[gi]->ComputePhotonTimestepTau(DensityUnits, LengthUnits,
                                                                 VelocityUnits, afloat);
        if (gdt > lowerLimit && gdt < local_dt)
          local_dt = gdt;
      }
      dtPhoton = enzo::min(dtPhoton, local_dt);
    }

    dtPhoton = PhotonCourantFactor * CommunicationMinValue(dtPhoton);

    /* Use the average because the minimum ionization timescale can
       fluctuate significantly.  It gets even worse if the dtPhoton is
       allowed to vary a lot (>factor of a few). */

    if (debug)
      enzo::print("dtPhoton={:g}, LastPhotonDT={:g} {:g}, dtHydro/dtPhoton={:g}\n", dtPhoton,
                  LastPhotonDT[0], LastPhotonDT[1], dtLevelAbove / dtPhoton);

    if (RadiativeTransferHIIRestrictedTimestep)
      if (LastPhotonDT[0] > 0 && LastPhotonDT[1] > 0 && dtPhoton < unchangedLimit) {
        AvgLastTimestep = sqrt(LastPhotonDT[0] * LastPhotonDT[1]);
        if (dtPhoton > MaxDTChange * AvgLastTimestep)
          dtPhoton = MaxDTChange * AvgLastTimestep;
      }

    if (dtPhoton < unchangedLimit) {
      // Store dtPhoton before modifying it based on the next topgrid timestep
      LastPhotonDT[1] = LastPhotonDT[0];
      LastPhotonDT[0] = dtPhoton;
    }

  }  // ENDIF

  // if we didn't find any cells that restrict timestep or the option
  // isn't requested, use hydro timestep on finest level
  if (dtPhoton >= unchangedLimit) {
    std::vector<grid *> maxlev_grids;
    for (Temp = LevelArray[maxLevel]; Temp; Temp = Temp->NextGridThisLevel)
      if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber)
        maxlev_grids.push_back(Temp->GridData);
    const int nml = static_cast<int>(maxlev_grids.size());
    Real local_dt = dtPhoton;
#ifdef _OPENMP
#pragma omp parallel for if (nml > 1 && !enzo::target::gpu_active()) schedule(dynamic, 1) \
    reduction(min : local_dt)
#endif
    for (int gi = 0; gi < nml; gi++) {
      Real gdt = maxlev_grids[gi]->ComputePhotonTimestep();
      if (gdt < local_dt)
        local_dt = gdt;
    }
    dtPhoton = CommunicationMinValue(local_dt);

    // Ensure that not too many photon timesteps are taken per hydro step
    HydroTime = LevelArray[maxLevel]->GridData->ReturnTime();
    dtPhoton = enzo::max(dtPhoton, (HydroTime - PhotonTime) / MaxStepsPerHydroStep);
    //LastTimestepUseHII = FALSE;
  }  // ENDIF

  /* Do not go past the level-0 time (+timestep) */

  Real Saved_dtPhoton = dtPhoton;
  HydroTime = LevelArray[0]->GridData->ReturnTime();
  if (level == 0)
    HydroTime += LevelArray[0]->GridData->ReturnTimeStep();
  Real dtTol = enzo::coord_epsilon * HydroTime;
  if ((HydroTime + dtTol - PhotonTime) < dtPhoton) {
    if (debug)
      enzo::print("HydroTime = {:f}, PhotonTime = {:f}, dtPhoton = {:g}, dtPhoton0 = {:g}\n",
                  HydroTime, PhotonTime, dtPhoton, Saved_dtPhoton);
    dtPhoton = enzo::min(1.01 * (HydroTime - PhotonTime), Saved_dtPhoton);
    dtPhoton = enzo::max(dtPhoton, 1e-4 * Saved_dtPhoton);
    //LastTimestepUseHII = FALSE;
  }

  //LastTimestepUseHII = CommunicationMaxValue(LastTimestepUseHII);

  //if (InitialTimestep && !MetaData->FirstTimestepAfterRestart)
  //  dtPhoton = min(dtPhoton, dtLevelAbove);

  if (RadiativeTransferAdaptiveTimestep == FALSE && debug)
    enzo::print("RadiativeTransfer: Setting dtPhoton = {:g} = {:g} years\n", dtPhoton,
                dtPhoton * TimeUnits / yr_s);

  return SUCCESS;
}
