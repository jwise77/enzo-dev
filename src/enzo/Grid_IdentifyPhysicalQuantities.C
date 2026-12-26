/***********************************************************************
/
/  GRID CLASS (IDENTIFY CERTAIN COMMONLY USED VARIABLES FROM THE LIST)
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Resolves standard hydro baryon-slot indices (Density, TotalEnergy, InternalEnergy
// when DualEnergyFormalism is active, and Velocity1..3 up to MaxVelocityIndex) in
// FieldType, failing via ENZO_FAIL if a required field is absent (TotalEnergy is
// optional when HydroMethod == MHD_Li and EOSType == 3).
int grid::IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num,
                                     int &Vel3Num, int &TENum) {
  DensNum = GENum = Vel1Num = Vel2Num = Vel3Num = TENum = 0;

  /* Find Density, if possible. */

  if ((DensNum = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("GIPQ: Cannot find density.");
  }

  /* Find Total energy, if possible. */

  if ((TENum = FindField(TotalEnergy, FieldType, NumberOfBaryonFields)) < 0) {
    if (((HydroMethod == MHD_Li && EOSType == 3) ? 1 : 0) != 1)
      ENZO_FAIL("Cannot find total energy.");
  }

  /* Find gas energy, if possible. */

  if (DualEnergyFormalism == TRUE)
    if ((GENum = FindField(InternalEnergy, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find gas energy.");
    }

  /* Find Velocity1, if possible. */

  if ((Vel1Num = FindField(Velocity1, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Velocity1.");
  }

  /* Find Velocity2, if possible. */

  if (MaxVelocityIndex > 1)
    if ((Vel2Num = FindField(Velocity2, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find Velocity2.");
    }

  /* Find Velocity3, if possible. */

  if (MaxVelocityIndex > 2)
    if ((Vel3Num = FindField(Velocity3, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find Velocity3.");
    }

  return SUCCESS;
}

// Resolves magnetic field baryon-slot indices (Bfield1..3) into B1Num..B3Num
// when HydroMethod is an MHD solver (0 otherwise), failing on missing fields.
int grid::IdentifyMHDQuantities(int &B1Num, int &B2Num, int &B3Num) {
  B1Num = B2Num = B3Num = 0;

  if (!enzo::hydro::is_mhd(HydroMethod) && HydroMethod != MHD_RK) {
    return SUCCESS;
  }

  /* Find magnetic field components */

  if ((B1Num = FindField(Bfield1, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Bfield1.");
  }

  if ((B2Num = FindField(Bfield2, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Bfield2.");
  }

  if ((B3Num = FindField(Bfield3, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Bfield3.");
  }

  return SUCCESS;
}

// Resolves Bfield1..3 and, for HydroMethod == MHD_RK, the divergence-cleaning
// scalar potential PhiField into PhiNum (0 otherwise).
int grid::IdentifyMHDQuantities(int &B1Num, int &B2Num, int &B3Num, int &PhiNum) {
  PhiNum = 0;
  this->IdentifyMHDQuantities(B1Num, B2Num, B3Num);

  if (!enzo::hydro::is_mhd(HydroMethod) && HydroMethod != MHD_RK) {
    return SUCCESS;
  }

  if (HydroMethod == MHD_RK) {
    if ((PhiNum = FindField(PhiField, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find Phi field.");
    }
  }

  return SUCCESS;
}

// Resolves core hydro field indices plus CRDensity into CRNum when CRModel
// is enabled (0 otherwise), failing if CRDensity is missing.
int grid::IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num,
                                     int &Vel3Num, int &TENum, int &CRNum) {
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);

  /* Find Cosmic Rays, if possible */

  CRNum = 0;
  if (CRModel)
    if ((CRNum = FindField(CRDensity, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot Find Cosmic Rays");
    }

  return SUCCESS;
}

int grid::IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num,
                                     int &Vel3Num, int &TENum, int &B1Num, int &B2Num, int &B3Num) {
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);
  return this->IdentifyMHDQuantities(B1Num, B2Num, B3Num);
}

int grid::IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num,
                                     int &Vel3Num, int &TENum, int &B1Num, int &B2Num, int &B3Num,
                                     int &PhiNum) {
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);
  return this->IdentifyMHDQuantities(B1Num, B2Num, B3Num, PhiNum);
}

// Resolves hydro, MHD (B1..B3, Phi), and cosmic-ray (CRDensity when CRModel
// is active) field indices from FieldType.
int grid::IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num,
                                     int &Vel3Num, int &TENum, int &B1Num, int &B2Num, int &B3Num,
                                     int &PhiNum, int &CRNum) {
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                   B3Num, PhiNum);

  CRNum = 0;
  if (CRModel)
    if ((CRNum = FindField(CRDensity, FieldType, NumberOfBaryonFields)) < 0)
      ENZO_FAIL("Cannot Find Cosmic Rays");

  return SUCCESS;
}

// Resolves turbulence driving acceleration field indices (DrivingField1..3)
// in FieldType into Drive1Num..Drive3Num, failing via ENZO_FAIL if missing.
int grid::IdentifyDrivingFields(int &Drive1Num, int &Drive2Num, int &Drive3Num) {
  Drive1Num = Drive2Num = Drive3Num = 0;

  if ((Drive1Num = FindField(DrivingField1, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find DriveField1.");
  }

  if ((Drive2Num = FindField(DrivingField2, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find DriveField2.");
  }

  if ((Drive3Num = FindField(DrivingField3, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find DriveField3.");
  }

  return SUCCESS;
}

// Resolves baryon-slot indices for GravPotential (PotenNum) and
// AccelerationField1..3 (Acce1Num..Acce3Num) in FieldType, failing if missing.
// Ensures host residency (RequireOnHost kPotential | kAccel, kReadOnly) on the
// owning MPI rank before callers index PotentialField or AccelerationField.
int grid::IdentifyPotentialField(int &PotenNum, int &Acce1Num, int &Acce2Num, int &Acce3Num) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kPotential | enzo::target::kAccel,
                        enzo::target::AccessMode::kReadOnly);
  }
  PotenNum = Acce1Num = Acce2Num = Acce3Num = 0;

  if ((PotenNum = FindField(GravPotential, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find PotentialField.");
  }

  if ((Acce1Num = FindField(AccelerationField1, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find AccelerationField.");
  }

  if ((Acce2Num = FindField(AccelerationField2, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find AccelerationField.");
  }

  if ((Acce3Num = FindField(AccelerationField3, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find AccelerationField.");
  }

  return SUCCESS;
}

// Resolves GravPotential index into PotenNum and ensures host residency of
// kPotential (kReadOnly) on the owning MPI rank.
int grid::IdentifyPotentialField(int &PotenNum) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
  }
  PotenNum = 0;

  if ((PotenNum = FindField(GravPotential, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find PotentialField.");
  }
  return SUCCESS;
}
