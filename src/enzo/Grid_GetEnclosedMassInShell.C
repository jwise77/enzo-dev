/***********************************************************************
/
/  GET ENCLOSED MASS IN A SHELL
/
/  written by: John Wise
/  date:       September, 2006
/  modified1:  March, 2010 by JHW -- modified from sphere to shell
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

Eint grid::GetEnclosedMassInShell(Star *star, Real radius0, Real radius1, Real &mass,
                                  Real &metallicity2, Real &metallicity3, Real &coldgas_mass,
                                  Real AvgVelocity[]) {
  return this->GetEnclosedMassInShell(star->pos, radius0, radius1, mass, metallicity2, metallicity3,
                                      coldgas_mass, AvgVelocity, star->ReturnFeedbackFlag());
}

Eint grid::GetEnclosedMassInShell(FLOAT *pos, Real radius0, Real radius1, Real &mass,
                                  Real &metallicity2, Real &metallicity3, Real &coldgas_mass,
                                  Real AvgVelocity[], Eint feedback_flag) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* Quick check to see if shell overlaps this grid.  Grid must
     overlap with a sphere of radius=radius1 but not be completely
     contained in a sphere with radius=radius0 */

  Eint i, j, k, index, dim;
  FLOAT DomainWidth[MAX_DIMENSION];
  for (dim = 0; dim < GridRank; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

  const bool periodic_axis[3] = {
      IsDomainPeriodicAxis(0),
      GridRank > 1 && IsDomainPeriodicAxis(1),
      GridRank > 2 && IsDomainPeriodicAxis(2),
  };

  bool inside_outer = true, contained_inner = true;

  FLOAT max_dist2 = FLOAT(0);
  for (dim = 0; dim < GridRank; dim++) {
    bool outer_dim = false;
    FLOAT min_max_d = FLOAT(0);
    bool first_shift = true;
    const Eint max_shift = periodic_axis[dim] ? 1 : 0;
    for (Eint shift = -max_shift; shift <= max_shift; shift++) {
      const FLOAT p = pos[dim] + shift * DomainWidth[dim];
      if (p - radius1 <= GridRightEdge[dim] && p + radius1 >= GridLeftEdge[dim])
        outer_dim = true;
      const FLOAT max_d =
          enzo::max(std::fabs(GridLeftEdge[dim] - p), std::fabs(GridRightEdge[dim] - p));
      if (first_shift || max_d < min_max_d) {
        min_max_d = max_d;
        first_shift = false;
      }
    }
    inside_outer &= outer_dim;
    max_dist2 += min_max_d * min_max_d;
  }
  contained_inner = (radius0 > 0) && (max_dist2 < FLOAT(radius0) * FLOAT(radius0));

  if (!inside_outer || contained_inner)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, feedback_flag == COLOR_FIELD
                                                  ? enzo::target::AccessMode::kReadWrite
                                                  : enzo::target::AccessMode::kReadOnly);
  this->DebugCheck((char *)"Grid_GetEnclosedMass");

  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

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
  if ((ColorField < 0) && (feedback_flag == COLOR_FIELD))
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

  Real *ThresholdField = NULL;
  Real ColdThreshold;
  Real MinimumTemperature = (MultiSpecies > 1) ? 1e3 : 1e4;
  if (DualEnergyFormalism) {
    ColdThreshold = MinimumTemperature / (TemperatureUnits * (Gamma - 1.0) * 0.6);
    ThresholdField = BaryonField[GENum];
  } else {
    ColdThreshold = MinimumTemperature;
    ThresholdField = new Real[size];  // i.e. temperature
    this->ComputeTemperatureField(ThresholdField);
  }

  /* Set under subgrid field to zero */

  FLOAT delx, dely, delz;
  Real gasmass, dr2, radius0_2, radius1_2;

  radius0_2 = radius0 * radius0;
  radius1_2 = radius1 * radius1;

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    delz = (GridRank > 2) ? std::fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - pos[2])
                          : FLOAT(0.0);
    if (periodic_axis[2])
      delz = enzo::min(delz, DomainWidth[2] - delz);
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      dely = (GridRank > 1) ? std::fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - pos[1])
                            : FLOAT(0.0);
      if (periodic_axis[1])
        dely = enzo::min(dely, DomainWidth[1] - dely);
      index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        if (BaryonField[NumberOfBaryonFields] != NULL &&
            BaryonField[NumberOfBaryonFields][index] != 0.0)
          continue;

        delx = std::fabs(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - pos[0]);
        if (periodic_axis[0])
          delx = enzo::min(delx, DomainWidth[0] - delx);

        dr2 = delx * delx + dely * dely + delz * delz;

        if (dr2 >= radius0_2 && dr2 < radius1_2) {
          gasmass = BaryonField[DensNum][index] * MassConversion;
          mass += gasmass;
          if (feedback_flag == COLOR_FIELD)
            BaryonField[ColorField][index] = BaryonField[DensNum][index];
          for (dim = 0; dim < GridRank; dim++)
            AvgVelocity[dim] += BaryonField[Vel1Num + dim][index] * gasmass;
          if (ThresholdField[index] < ColdThreshold)
            coldgas_mass += gasmass;
          if (MetallicityField)
            metallicity2 += BaryonField[MetalNum][index] * MassConversion;
          if (UseColour)
            metallicity3 += BaryonField[SNColourNum][index] * MassConversion;
        }
      }
    }
  }

  if (!DualEnergyFormalism)
    delete[] ThresholdField;

  return SUCCESS;
}
