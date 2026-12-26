/***********************************************************************
/
/  GRID CLASS ()
/
/  written by: David Collins
/  date:       2004-2013
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
/  Originally, MHDCT was written to use conserved energy throughout, while the rest of the
/  sovlers in Enzo dealt with specific energy.  Converting from one to the other unfortunately
/  yeilds minor differences in the solution.  This is due to the time interpolation in InterpolateBoundaryFromParent. 
/  In order to maintain contact with older solutions, I have provided two sets of conversion routines.  
/  
/  In all cases, use MHDCTUseSpecificEnergy == TRUE (the default).  
/ 
/  For all cases, specific energy is used for initialization and IO, just like the rest of enzo.
/ 
/  MHDCT_ConvertEnergyToConservedS
/  MHDCT_ConvertEnergyToSpecificS
/   When MHDCTUseSpecificEnergy == TRUE, these two routines convert from specific to conserved and back
/   inside Grid_SolveMHDEquations in order to prepare the energy for the MHD solver.  This should be the
/   default usage.
/  
/  MHDCT_ConvertEnergyToSpecificC
/  MHDCT_ConvertEnergyToConservedC
/   When MHDCTUseSpecificEnergy == FALSE, these routines convert from conserved to specific.  This is done 
/   with an extra copy of the energy field, in order to reduce noise.  This is done for pressure computation
/   and IO.
/ 
/  MHDCT_EnergyToggle
/   When MHDCTUseSpecificEnergy == FALSE, this converts the specific energy used in initialization to 
/   conserved.
/ 
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "EnzoTiming.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"

int dbg = FALSE;

// Stopgap startup helper for legacy MHDCTUseSpecificEnergy == FALSE runs: walks every
// level in LevelArray and multiplies TotalEnergy by density in place to convert from
// specific energy (used by initialization/IO) to conserved energy density. Host-only.
int MHDCT_EnergyToggle(HierarchyEntry &TopGrid, TopGridData &MetaData, ExternalBoundary *Exterior,
                       LevelHierarchyEntry *LevelArray[]) {
  if (MHDCTUseSpecificEnergy)
    return SUCCESS;
  LevelHierarchyEntry *Temp;
  MHDCTUseSpecificEnergy = TRUE;  //just this once...
  for (int i = 0; i < MAX_DEPTH_OF_HIERARCHY; i++) {
    Temp = LevelArray[i];
    while (Temp != NULL) {
      Temp->GridData->MHDCT_ConvertEnergyToConservedS();
      Temp = Temp->NextGridThisLevel;
    }
  }
  MHDCTUseSpecificEnergy = FALSE;
  return SUCCESS;
}

// Convert BaryonField[TENum] in place from specific total energy to conserved energy
// density (multiplying by density) for non-isothermal MHD_Li when
// MHDCTUseSpecificEnergy is TRUE. Owning rank only; syncs kBaryons to host first.
int grid::MHDCT_ConvertEnergyToConservedS() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  const bool iso = (EOSType == 3);
  if (HydroMethod != MHD_Li || iso || ProcessorNumber != MyProcessorNumber ||
      MHDCTUseSpecificEnergy == FALSE)
    return SUCCESS;

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num, size = 1;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  for (int i = 0; i < size; i++) {
    BaryonField[TENum][i] *= BaryonField[DensNum][i];
  }

  return SUCCESS;
}

// Restore conserved TotalEnergy density from MHDCT_temp_conserved_energy in place (so
// BaryonField[TENum] remains slab-owned) and release the backup buffer for
// non-isothermal MHD_Li when MHDCTUseSpecificEnergy is FALSE. Host-only, owning rank.
int grid::MHDCT_ConvertEnergyToConservedC() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  const bool iso = (EOSType == 3);
  if (HydroMethod != MHD_Li || iso || ProcessorNumber != MyProcessorNumber ||
      MHDCTUseSpecificEnergy == TRUE)
    return SUCCESS;

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num, size = 1;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  // Restore conserved total energy in place so BaryonField[TENum] stays slab-owned.
  if (MHDCT_temp_conserved_energy != NULL) {
    for (int i = 0; i < size; i++)
      BaryonField[TENum][i] = MHDCT_temp_conserved_energy[i];
    delete[] MHDCT_temp_conserved_energy;
    MHDCT_temp_conserved_energy = NULL;
  }

  return SUCCESS;
}

// Save conserved TotalEnergy density into MHDCT_temp_conserved_energy and overwrite
// BaryonField[TENum] with specific total energy (E/rho) for pressure/IO in legacy
// non-isothermal MHD_Li runs (MHDCTUseSpecificEnergy == FALSE). Host-only, owning rank.
int grid::MHDCT_ConvertEnergyToSpecificC() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }

  const bool iso = (EOSType == 3);
  if (HydroMethod != MHD_Li || iso || ProcessorNumber != MyProcessorNumber ||
      MHDCTUseSpecificEnergy == TRUE)
    return SUCCESS;

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num, size = 1;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL)
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");

  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  if (MHDCT_temp_conserved_energy != NULL) {
    delete[] MHDCT_temp_conserved_energy;
  }
  MHDCT_temp_conserved_energy = new Real[size];
  for (int i = 0; i < size; i++) {
    MHDCT_temp_conserved_energy[i] = BaryonField[TENum][i];
    BaryonField[TENum][i] = MHDCT_temp_conserved_energy[i] / BaryonField[DensNum][i];
  }

  return SUCCESS;
}

// Convert BaryonField[TENum] in place from conserved energy density to specific total
// energy (dividing by density) for non-isothermal MHD_Li when MHDCTUseSpecificEnergy
// is TRUE (no backup copy is created). Host-only, owning rank.
int grid::MHDCT_ConvertEnergyToSpecificS() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }

  const bool iso = (EOSType == 3);
  if (HydroMethod != MHD_Li || iso || ProcessorNumber != MyProcessorNumber ||
      MHDCTUseSpecificEnergy == FALSE)
    return SUCCESS;

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num, size = 1;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL)
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");

  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  for (int i = 0; i < size; i++)
    BaryonField[TENum][i] /= BaryonField[DensNum][i];

  return SUCCESS;
}
