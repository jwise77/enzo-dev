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

  /* Find fields: density, total energy, velocity1-3, magnetic fields. */

  Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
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

  /* This is the safety factor to decrease the Jean's length by. */

  const FLOAT safety_sq = enzo::pow(RefineByJeansLengthSafetyFactor, 2);
  JLSquared /= safety_sq;

  const FLOAT jl_cs2_factor = (double(pi) / (double(GravConst) * double(DensityUnits))) *
                              (double(VelocityUnits) * double(VelocityUnits)) /
                              (double(LengthUnits) * double(LengthUnits) * double(safety_sq));
  const bool is_mhd =
      (UseMHD != 0) || (UseMHDCT != 0) || (HydroMethod == MHD_RK) || (HydroMethod == MHD_Li);
  const bool is_zeus = (HydroMethod == Zeus_Hydro);
  const bool is_barotropic_eos = (EOSType >= 1 && EOSType <= 5) || (EOSType == 7);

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
    const Real rho_cell = BaryonField[DensNum][i];
    if (EOSType == 0) {
      if (CellWidthSquared > JLSquared * temperature[i] / rho_cell) {
        FlaggingField[i]++;
      }
    } else {
      // Isothermal, polytropic, and EOS=6 sound speed evaluated per cell at cell density.
      Real rho_eval = rho_cell;
      Real p = Real(0), eint = Real(0), h = Real(0), cs = Real(0), dpdrho = Real(0), dpde = Real(0);
      if (is_barotropic_eos) {
        EOS(p, rho_eval, eint, h, cs, dpdrho, dpde, EOSType, 0, Time);
      } else {
        if (is_zeus) {
          eint = BaryonField[TENum][i];
        } else if (DualEnergyFormalism) {
          eint = BaryonField[GENum][i];
        } else {
          const Real vx = BaryonField[Vel1Num][i];
          const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][i] : Real(0);
          const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][i] : Real(0);
          Real b2_over_rho = Real(0);
          if (is_mhd) {
            b2_over_rho = (BaryonField[B1Num][i] * BaryonField[B1Num][i] +
                           BaryonField[B2Num][i] * BaryonField[B2Num][i] +
                           BaryonField[B3Num][i] * BaryonField[B3Num][i]) /
                          rho_cell;
          }
          eint = BaryonField[TENum][i] - Real(0.5) * (vx * vx + vy * vy + vz * vz) -
                 Real(0.5) * b2_over_rho;
        }
        EOS(p, rho_eval, eint, h, cs, dpdrho, dpde, EOSType, 2, Time);
      }
      if (CellWidthSquared > (jl_cs2_factor * cs * cs) / rho_cell)
        FlaggingField[i]++;
    }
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
