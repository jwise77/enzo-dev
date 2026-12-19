/***********************************************************************
/
/  GET ENCLOSED MASS WITHIN SOME RADIUS
/
/  written by: John Wise
/  date:       September, 2006
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#include <cmath>
#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

Eint grid::GetEnclosedMass(Star *star, Real radius, Real &mass, Real &metallicity,
                           Real &coldgas_mass, Real AvgVelocity[]) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* Quick check to see if sphere overlaps this grid (periodic-aware on periodic axes). */

  Eint i, j, k, index, dim;
  FLOAT DomainWidth[MAX_DIMENSION];
  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++) {
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    size *= GridDimension[dim];
  }

  const bool periodic_axis[3] = {
      IsDomainPeriodicAxis(0),
      GridRank > 1 && IsDomainPeriodicAxis(1),
      GridRank > 2 && IsDomainPeriodicAxis(2),
  };

  for (dim = 0; dim < GridRank; dim++) {
    bool overlap_dim = false;
    const Eint max_shift = periodic_axis[dim] ? 1 : 0;
    for (Eint shift = -max_shift; shift <= max_shift; shift++) {
      const FLOAT p = star->pos[dim] + shift * DomainWidth[dim];
      if (p - radius <= GridRightEdge[dim] && p + radius >= GridLeftEdge[dim]) {
        overlap_dim = true;
        break;
      }
    }
    if (!overlap_dim)
      return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons, star->ReturnFeedbackFlag() == COLOR_FIELD
                                                  ? enzo::target::AccessMode::kReadWrite
                                                  : enzo::target::AccessMode::kReadOnly);

  this->DebugCheck((char *)"Grid_GetEnclosedMass");

  /* Set the units. */

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  Real CellWidthTemp = Real(CellWidth[0][0]);

  Real MassConversion =
      (Real)(double(LengthUnits * CellWidthTemp) * double(LengthUnits * CellWidthTemp) *
             double(LengthUnits * CellWidthTemp) * double(DensityUnits) / SolarMass);

  Eint DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
  Eint Vel1Num = FindField(Velocity1, FieldType, NumberOfBaryonFields);
  Eint GENum = FindField(InternalEnergy, FieldType, NumberOfBaryonFields);
  Eint ColorField = FindField(ForbiddenRefinement, FieldType, NumberOfBaryonFields);
  if ((ColorField < 0) && (star->ReturnFeedbackFlag() == COLOR_FIELD))
    ENZO_FAIL("Couldn't Find Color Field!");

  /* Find metallicity field and set flag. */

  Eint MetallicityField = FALSE, MetalNum;
  if ((MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields)) != -1)
    MetallicityField = TRUE;
  else
    MetalNum = 0;

  /* Find SN colour field */

  Eint UseColour = FALSE, SNColourNum;
  if ((SNColourNum = FindField(SNColour, FieldType, NumberOfBaryonFields)) != -1)
    UseColour = TRUE;
  else
    SNColourNum = 0;

  /* Calculate temperature for cold gas accretion (use
     ComputeTemperatureField for non-DualEnergyFormalism).  Divide by
     TemperatureUnits for DualEnergyFormalism.
     ComputeTemperatureField is slow if used repeatedly as in the loop
     in finding a sphere with an enclosed gas mass. */

  // Cold gas temperature threshold = 10^4 for no H2 cooling and 10^3
  // with H2 cooling
  Real ColdTemperature = (MultiSpecies > 1) ? 1e3 : 1e4;

  Real *ThresholdField = NULL;
  Real ColdThreshold;
  if (DualEnergyFormalism) {
    ColdThreshold = ColdTemperature / (TemperatureUnits * (Gamma - 1.0) * 0.6);
    ThresholdField = BaryonField[GENum];
  } else {
    ColdThreshold = ColdTemperature;
    ThresholdField = new Real[size];  // i.e. temperature
    this->ComputeTemperatureField(ThresholdField);
  }

  /* Set under subgrid field to zero */

  FLOAT delx, dely, delz;
  Real gasmass, dr2, radius2 = radius * radius;

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    delz = (GridRank > 2) ? std::fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - star->pos[2])
                          : FLOAT(0.0);
    if (periodic_axis[2])
      delz = enzo::min(delz, DomainWidth[2] - delz);
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      dely = (GridRank > 1) ? std::fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - star->pos[1])
                            : FLOAT(0.0);
      if (periodic_axis[1])
        dely = enzo::min(dely, DomainWidth[1] - dely);
      index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        if (BaryonField[NumberOfBaryonFields] != NULL &&
            BaryonField[NumberOfBaryonFields][index] != 0.0)
          continue;

        delx = std::fabs(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - star->pos[0]);
        if (periodic_axis[0])
          delx = enzo::min(delx, DomainWidth[0] - delx);

        dr2 = delx * delx + dely * dely + delz * delz;

        if (dr2 < radius2) {
          gasmass = BaryonField[DensNum][index] * MassConversion;
          mass += gasmass;
          if (star->ReturnFeedbackFlag() == COLOR_FIELD)
            BaryonField[ColorField][index] = BaryonField[DensNum][index];
          for (dim = 0; dim < GridRank; dim++)
            AvgVelocity[dim] += BaryonField[Vel1Num + dim][index] * gasmass;
          if (ThresholdField[index] < ColdThreshold)
            coldgas_mass += gasmass;
          if (MetallicityField)
            metallicity += BaryonField[MetalNum][index] * MassConversion;
          if (UseColour)
            metallicity += BaryonField[SNColourNum][index] * MassConversion;
        }
      }
    }
  }

  if (!DualEnergyFormalism)
    delete[] ThresholdField;

  return SUCCESS;
}

// GetEnclosedMass when not using Star object - Ji-hoon Kim, Jan, 2010

Eint grid::GetEnclosedMass(FLOAT star_pos[], Real radius, Real &mass, Real &metallicity,
                           Real &coldgas_mass, Real AvgVelocity[], Real &OneOverRSquaredSum) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* Quick check to see if sphere overlaps this grid (periodic-aware on periodic axes). */

  Eint i, j, k, index, dim;
  FLOAT DomainWidth[MAX_DIMENSION];
  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++) {
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    size *= GridDimension[dim];
  }

  const bool periodic_axis[3] = {
      IsDomainPeriodicAxis(0),
      GridRank > 1 && IsDomainPeriodicAxis(1),
      GridRank > 2 && IsDomainPeriodicAxis(2),
  };

  for (dim = 0; dim < GridRank; dim++) {
    bool overlap_dim = false;
    const Eint max_shift = periodic_axis[dim] ? 1 : 0;
    for (Eint shift = -max_shift; shift <= max_shift; shift++) {
      const FLOAT p = star_pos[dim] + shift * DomainWidth[dim];
      if (p - radius <= GridRightEdge[dim] && p + radius >= GridLeftEdge[dim]) {
        overlap_dim = true;
        break;
      }
    }
    if (!overlap_dim)
      return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  this->DebugCheck((char *)"Grid_GetEnclosedMass");

  /* Set the units. */

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  Real CellWidthTemp = Real(CellWidth[0][0]);

  Real MassConversion =
      (Real)(double(LengthUnits * CellWidthTemp) * double(LengthUnits * CellWidthTemp) *
             double(LengthUnits * CellWidthTemp) * double(DensityUnits) / SolarMass);

  Eint DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
  Eint Vel1Num = FindField(Velocity1, FieldType, NumberOfBaryonFields);
  Eint GENum = FindField(InternalEnergy, FieldType, NumberOfBaryonFields);

  /* Find metallicity field and set flag. */

  Eint MetallicityField = FALSE, MetalNum;
  if ((MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields)) != -1)
    MetallicityField = TRUE;
  else
    MetalNum = 0;

  /* Find SN colour field */

  Eint UseColour = FALSE, SNColourNum;
  if ((SNColourNum = FindField(SNColour, FieldType, NumberOfBaryonFields)) != -1)
    UseColour = TRUE;
  else
    SNColourNum = 0;

  /* Calculate temperature for cold gas accretion (use
     ComputeTemperatureField for non-DualEnergyFormalism).  Divide by
     TemperatureUnits for DualEnergyFormalism.
     ComputeTemperatureField is slow if used repeatedly as in the loop
     in finding a sphere with an enclosed gas mass. */

  // Cold gas temperature threshold = 10^4 for no H2 cooling and 10^3
  // with H2 cooling
  Real ColdTemperature = (MultiSpecies > 1) ? 1e3 : 1e4;

  Real *ThresholdField = NULL;
  Real ColdThreshold;
  if (DualEnergyFormalism) {
    ColdThreshold = ColdTemperature / (TemperatureUnits * (Gamma - 1.0) * 0.6);
    ThresholdField = BaryonField[GENum];
  } else {
    ColdThreshold = ColdTemperature;
    ThresholdField = new Real[size];  // i.e. temperature
    this->ComputeTemperatureField(ThresholdField);
  }

  /* Set under subgrid field to zero */

  FLOAT delx, dely, delz;
  Real gasmass, dr2, radius2 = radius * radius;

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    delz = (GridRank > 2) ? std::fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - star_pos[2])
                          : FLOAT(0.0);
    if (periodic_axis[2])
      delz = enzo::min(delz, DomainWidth[2] - delz);
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      dely = (GridRank > 1) ? std::fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - star_pos[1])
                            : FLOAT(0.0);
      if (periodic_axis[1])
        dely = enzo::min(dely, DomainWidth[1] - dely);
      index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        if (BaryonField[NumberOfBaryonFields] != NULL &&
            BaryonField[NumberOfBaryonFields][index] != 0.0)
          continue;

        delx = std::fabs(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - star_pos[0]);
        if (periodic_axis[0])
          delx = enzo::min(delx, DomainWidth[0] - delx);

        dr2 = delx * delx + dely * dely + delz * delz;

        if (dr2 < radius2) {
          gasmass = BaryonField[DensNum][index] * MassConversion;
          mass += gasmass;
          for (dim = 0; dim < GridRank; dim++)
            AvgVelocity[dim] += BaryonField[Vel1Num + dim][index] * gasmass;
          if (ThresholdField[index] < ColdThreshold)
            coldgas_mass += gasmass;
          if (MetallicityField)
            metallicity += BaryonField[MetalNum][index] * MassConversion;
          if (UseColour)
            metallicity += BaryonField[SNColourNum][index] * MassConversion;
          //OneOverRSqauredSum used in Grid_AddFeedbackSphere for MBHFeedback=1
          //imposed upperbound of 1/(2*CellWidth)^2
          OneOverRSquaredSum += enzo::min(1.0 / dr2, 1.0 / (4.0 * CellWidthTemp * CellWidthTemp));
        }
      }
    }
  }

  if (!DualEnergyFormalism)
    delete[] ThresholdField;

  return SUCCESS;
}
