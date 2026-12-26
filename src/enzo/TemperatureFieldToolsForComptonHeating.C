/***********************************************************************
/
/  GRID CLASS (CREATE / CLEAN UP TEMPERATURE FIELD FOR COMPTON HEATING)
/
/  written by: Ji-hoon Kim
/  date:       December, 2009
/  modified1:
/
/  PURPOSE: create or clean up temperature field for the use 
/           in Compton heating in Grid_WalkPhotonPackage.C 
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"

// Allocate (if needed) and populate temporary BaryonField[slot] with gas
// temperature in Kelvin for Compton heating during photon transport on the
// owning MPI rank. Validates slot bounds, ensures host baryon residency
// (ReadWrite), expands baryon slab capacity if needed, and invokes
// ComputeTemperatureField(). No-op on non-owning ranks; host-memory only.
int grid::InitializeTemporaryTemperatureField(int slot) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (slot < 0 || slot >= MAX_NUMBER_OF_BARYON_FIELDS) {
    ENZO_VFAIL("Invalid temporary temperature field slot {} (max={}).\n", slot,
               MAX_NUMBER_OF_BARYON_FIELDS);
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  if (BaryonField[slot] != NULL) {
    this->FreeBaryonFieldSlot(slot);
  }

  int size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  const int req_fields = (slot + 1 > NumberOfBaryonFields) ? (slot + 1) : NumberOfBaryonFields;
  this->EnsureBaryonSlabCapacity(req_fields, size, NumberOfBaryonFields);
  if (BaryonField[slot] == NULL) {
    BaryonField[slot] = new Real[size];
  }

  if (this->ComputeTemperatureField(BaryonField[slot]) == FAIL) {
    this->FreeBaryonFieldSlot(slot);
    enzo::print(stderr, "Error in grid->ComputeTemperatureField.\n");
    return FAIL;
  }

  return SUCCESS;
}

// Release temporary Compton-heating temperature field BaryonField[slot] on the
// owning MPI rank (no-op on other ranks, invalid slots, or null pointers).
int grid::FinalizeTemporaryTemperatureField(int slot) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (slot >= 0 && slot < MAX_NUMBER_OF_BARYON_FIELDS && BaryonField[slot] != NULL) {
    this->FreeBaryonFieldSlot(slot);
  }

  return SUCCESS;
}

int grid::InitializeTemperatureFieldForComptonHeating() {
  if (RadiationXRayComptonHeating == FALSE)
    return SUCCESS;

  return this->InitializeTemporaryTemperatureField(
      this->GetTemperatureFieldNumberForComptonHeating());
}

int grid::FinalizeTemperatureFieldForComptonHeating() {
  if (RadiationXRayComptonHeating == FALSE)
    return SUCCESS;

  return this->FinalizeTemporaryTemperatureField(
      this->GetTemperatureFieldNumberForComptonHeating());
}

int grid::GetTemperatureFieldNumberForComptonHeating() {
  return (NumberOfBaryonFields < MAX_NUMBER_OF_BARYON_FIELDS) ? NumberOfBaryonFields : -1;
}
