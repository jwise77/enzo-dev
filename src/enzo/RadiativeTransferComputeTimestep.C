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
int FindMaxRadiationLevelDevice(LevelHierarchyEntry *LevelArray[]);
#endif
//int LastTimestepUseHII = FALSE;
Real LastPhotonDT[2] = {-1, -1};

// Compute the global adaptive radiative-transfer timestep dtPhoton (code time
// units) for EvolvePhotons and update the geometric-mean history LastPhotonDT.
//
// Physics and criteria:
//   Combines HII ionization-fraction change limits (ComputePhotonTimestepHII)
//   and optical-depth/I-front intensity limits (ComputePhotonTimestepTau),
//   scaled by PhotonCourantFactor (1.0 in mode 1, 0.2 in mode 2). Upward jumps
//   in HII-restricted steps are capped at MaxDTChange * sqrt(LastPhotonDT[0] *
//   LastPhotonDT[1]) to damp ionization-timescale jitter. When no cell limits
//   dtPhoton, falls back to ComputePhotonTimestep on the finest radiation (or
//   occupied) level, bounded below by (HydroTime - PhotonTime) / 8.
//
// Algorithm:
//   Step 1: Set PhotonCourantFactor, growth/decrease caps, and lowerLimit.
//   Step 2: Find finest level with radiation cells and overlap its MPI_MAX
//           Iallreduce with GetUnits and expansion-factor evaluation.
//   Step 3: Sort local grids LPT by active size, evaluate HII/tau timestep
//           limits in parallel (CPU-only OpenMP), reduce globally, and record
//           LastPhotonDT history.
//   Step 4: If unconstrained, fall back to finest-level ComputePhotonTimestep
//           with the MaxStepsPerHydroStep floor.
//   Step 5: Clamp dtPhoton to align PhotonTime with level-0 HydroTime (+dt on
//           level 0) within coord_epsilon * HydroTime.
//
// Concurrency and residency:
//   Collective across MPI ranks (AsyncReduction and CommunicationMinValue).
//   OpenMP loops guard with !enzo::target::gpu_active() to prevent nested
//   host-device contention. LastPhotonDT is host-static state updated once per
//   call outside parallel regions.
int RadiativeTransferComputeTimestep(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                     Real dtLevelAbove, int level) {
  if (RadiativeTransferAdaptiveTimestep == FALSE && dtPhoton != FLOAT_UNDEFINED && dtPhoton > 0.0)
    return SUCCESS;

  // Step 1: Configure Courant factor and relative step-change bounds.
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

  // Step 2: Search for the finest level with radiation (GPU path reduces per level to exit early).
  maxLevel = -1;
#ifdef USE_MPI
  bool max_level_is_global = false;
#endif
#ifdef TRANSFER
  if (enzo::target::gpu_active()) {
    maxLevel = FindMaxRadiationLevelDevice(LevelArray);
#ifdef USE_MPI
    max_level_is_global = true;
#endif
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
  // Use blocking coll/tuned MPI_Allreduce only when maxLevel was computed rank-locally.
  int global_max_level = maxLevel;
#ifdef USE_MPI
  if (NumberOfProcessors > 1 && !max_level_is_global) {
    MPI_Allreduce(&maxLevel, &global_max_level, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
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

  // Step 3: Collect local grids once across levels, sort LPT by active size,
  // and compute HII/tau timestep limits only when either limiter is enabled.
  if (RadiativeTransferHIIRestrictedTimestep || RadiativeTransferAdaptiveTimestep == 2) {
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

  // Step 4: If unconstrained (no restricting cells or option disabled), fall
  // back to ComputePhotonTimestep on the finest level.
  if (dtPhoton >= unchangedLimit) {
    Real local_dt = dtPhoton;
    bool used_gpu_batch = false;
    if (enzo::target::gpu_active() && HydroMethod >= 0 && !UseGasDrag && !RadiativeTransferFLD) {
      std::vector<HierarchyEntry *> maxlev_entries;
      bool all_have_he = true;
      for (Temp = LevelArray[maxLevel]; Temp; Temp = Temp->NextGridThisLevel) {
        if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          if (Temp->GridHierarchyEntry == NULL) {
            all_have_he = false;
            break;
          }
          maxlev_entries.push_back(Temp->GridHierarchyEntry);
        }
      }
      if (all_have_he) {
        used_gpu_batch = true;
        const int nml = static_cast<int>(maxlev_entries.size());
        if (nml > 0) {
          grid *g0 = maxlev_entries[0]->GridData;
          Real bdt = g0->ComputeTimeStepBatched(maxlev_entries.data(), nml, maxLevel);
          const FLOAT g0_time = g0->ReturnTime();
          Real g0_du = 1, g0_lu = 1, g0_tu = 1, g0_timeu = 1, g0_vu = 1;
          GetUnits(&g0_du, &g0_lu, &g0_tu, &g0_timeu, &g0_vu, g0_time);
          FLOAT g0_a = 1, g0_dadt = 0;
          if (ComovingCoordinates)
            CosmologyComputeExpansionFactor(g0_time, &g0_a, &g0_dadt);
          const Real dx0 = g0->GetCellWidthSafe(0);
          Real dtPhotonSafety = tiny_number;
          if (RadiativeTransferTimestepVelocityLimit > 0)
            dtPhotonSafety = g0_a * dx0 / (RadiativeTransferTimestepVelocityLimit * 1e5 / g0_vu);
          if (RadiativeTransferTimestepVelocityLevel >= 0) {
            const Real dx_level =
                TopGridDx[0] * enzo::pow(RefineBy, -RadiativeTransferTimestepVelocityLevel);
            const Real dx_ratio = dx_level / dx0;
            if (dx_ratio > 1)
              dtPhotonSafety *= dx_ratio;
          }
          bdt = enzo::max(bdt, g0->GetCourantSafetyNumber() * dtPhotonSafety);
          if (bdt < local_dt)
            local_dt = bdt;
        }
      }
    }
    if (!used_gpu_batch) {
      std::vector<grid *> maxlev_grids;
      for (Temp = LevelArray[maxLevel]; Temp; Temp = Temp->NextGridThisLevel)
        if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber)
          maxlev_grids.push_back(Temp->GridData);
      const int nml = static_cast<int>(maxlev_grids.size());
#ifdef _OPENMP
#pragma omp parallel for if (nml > 1 && !enzo::target::gpu_active()) schedule(dynamic, 1) \
    reduction(min : local_dt)
#endif
      for (int gi = 0; gi < nml; gi++) {
        Real gdt = maxlev_grids[gi]->ComputePhotonTimestep();
        if (gdt < local_dt)
          local_dt = gdt;
      }
    }
    dtPhoton = CommunicationMinValue(local_dt);

    // Ensure that not too many photon timesteps are taken per hydro step
    HydroTime = LevelArray[maxLevel]->GridData->ReturnTime();
    dtPhoton = enzo::max(dtPhoton, (HydroTime - PhotonTime) / MaxStepsPerHydroStep);
    //LastTimestepUseHII = FALSE;
  }  // ENDIF

  // Step 5: Clamp dtPhoton so PhotonTime stays aligned with level-0 HydroTime.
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
