/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY THE JEAN'S CRITERION)
/
/  written by: Greg Bryan
/  date:       February, 1998
/  modified1:  Alexei Kritsuk, Feb. 2004 mods for isothermal EOS.
/
/  PURPOSE:
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "hydro_rk/EOS.h"
#include "phys_constants.h"

/* function prototypes */

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint grid::FlagCellsToBeRefinedByJeansLength() {
  /* declarations */

  Eint i, dim;

  /* error check */

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  /* compute size */

  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Compute the temperature field. */

  Real *temperature = NULL;
  temperature = new Real[size];
  for (i = 0; i < size; i++) {
    temperature[i] = 1;
  }
  if (ProblemType != 60 && ProblemType != 61 && (EOSType == 0)) {  //AK

    if (JeansRefinementColdTemperature > 0.0) {
      for (i = 0; i < size; i++)
        temperature[i] = JeansRefinementColdTemperature;
    } else {
      if (this->ComputeTemperatureField(temperature) == FAIL)
        ENZO_FAIL("Error in grid->ComputeTemperature.");
      for (i = 0; i < size; i++)
        temperature[i] = enzo::max(JeansRefinementColdTemperature, temperature[i]);
    }
  }

  /* Find fields: density, total energy, velocity1-3. */

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  /* Get density units. */

  Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1, TemperatureUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  /* Compute constant for Jean's length computation.
      l_j = sqrt((Gamma*pi*k*T) / (G rho mu m_h))  . */

  FLOAT JLSquared =
      (double(Gamma * pi * kboltz / GravConst) / (double(DensityUnits) * double(Mu) * double(mh))) /
      (double(LengthUnits) * double(LengthUnits));

  if (ProblemType == 60 || ProblemType == 61)
    JLSquared = double(4.0 * pi * pi) / GravitationalConstant;  //AK

  if (EOSType > 0) {
    Real cs = 0.0, dpdrho = 0.0, dpde = 0.0, eint = 0.0, h = 0.0, rho = 1.0, p = 1.0;
    EOS(p, rho, eint, h, cs, dpdrho, dpde, EOSType, 1);
    JLSquared = cs * cs * pi / GravConst / DensityUnits * VelocityUnits * VelocityUnits /
                LengthUnits / LengthUnits;  // TA
  }

  /* This is the safety factor to decrease the Jean's length by. */

  JLSquared /= enzo::pow(RefineByJeansLengthSafetyFactor, 2);

  /* printf("jl: JL, dx, t, d = %" GSYM" %" GSYM" %" GSYM" %" GSYM"\n", sqrt(JLSquared), CellWidth[0][3],
     temperature[(3 + 3*GridDimension[1])*GridDimension[0]+3],
     BaryonField[DensNum][(3 + 3*GridDimension[1])*GridDimension[0]+3]);*/

  /* Loop over grid. */

#ifdef UNUSED
  Eint j, k, index;
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = (j + k * GridDimension[1]) * GridDimension[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
        if ((CellWidth[0][i]) * (CellWidth[0][i]) >
            JLSquared * temperature[index + i] / BaryonField[DensNum][index + i])
          FlaggingField[index + i]++;
    }
#endif /* UNUSED */

  FLOAT CellWidthSquared = CellWidth[0][0] * CellWidth[0][0];
  for (i = 0; i < size; i++) {
    if (EOSType == 0) {
      if (CellWidthSquared > JLSquared * temperature[i] / BaryonField[DensNum][i]) {
        FlaggingField[i]++;
      }
    } else  // isothermal and ploytropic sound speed version
      if (CellWidthSquared > JLSquared / BaryonField[DensNum][i])
        FlaggingField[i]++;
  }

  /* clean up */

  delete[] temperature;

  /* Count number of flagged Cells. */

  Eint NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++) {
    FlaggingField[i] = (FlaggingField[i] >= 1) ? 1 : 0;
    NumberOfFlaggedCells += FlaggingField[i];
  }

  return NumberOfFlaggedCells;
}
