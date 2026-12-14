/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY THE JEAN'S CRITERION)
/
/  written by: Tom Abel 
/  date:       October 2010
/  modified1:  
/
/  PURPOSE: Refine on the Jeans length determined from the inertial tensor
/           rather than purely the baryons own self-gravity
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
#include "EnzoEOS.h"
#include "phys_constants.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(smooth2)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                      Eint *sdim2, Eint *sdim3);

Eint grid::FlagCellsToBeRefinedByTotalJeansLength() {
  /* declarations */

  Eint i, dim;

  /* error check */

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  /* compute size */

  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Compute the temperature field. */

  Real *temperature = NULL;
  if (ProblemType != 60 && ProblemType != 61 && EOSType == 0) {  //AK
    temperature = new Real[size];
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

  Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, GPotNum = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  // set up temporary array to hold maximal relevant densities as computed from acceleration gradients
  Real *MaxDensity = NULL;
  MaxDensity = new Real[size];
  for (i = 0; i < size; i++) {
    MaxDensity[i] = BaryonField[DensNum][i];
    BaryonField[NumberOfBaryonFields - 1][i] = MaxDensity[i];
  }

  FLOAT CellWidthSquared = CellWidth[0][0] * CellWidth[0][0];
  Eint j, jj, k, index;
  Real rhox, rhoy, rhoz, rhoxy, rhoxz, rhoyz;

  if ((GPotNum = FindField(GravPotential, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Gravitational Potential. Set WritePotential = 1 ... hack");
  };

  // make a copy
  Real *Phi = NULL;
  Phi = new Real[size];
  for (i = 0; i < size; i++)
    Phi[i] = BaryonField[GPotNum][i];
  //    Phi[i] = BaryonField[GPotNum][i];

  Eint Off[3];
  for (Eint dim = 0; dim < GridRank; dim++)
    Off[dim] = (GravitatingMassFieldDimension[dim] - GridDimension[dim]) / 2;

  jj = 0;
  if (PotentialField != NULL)
    for (k = 0; k < GridDimension[2]; k++)
      for (j = 0; j < GridDimension[1]; j++) {
        index = (((k + Off[2]) * GravitatingMassFieldDimension[1]) + (j + Off[1])) *
                    GravitatingMassFieldDimension[0] +
                Off[0];
        for (i = 0; i < GridDimension[0]; i++, index++)
          Phi[jj++] = PotentialField[index];
      }

  //  FORTRAN_NAME(smooth2)(BaryonField[GPotNum] ,Phi, &GridRank, GridDimension, GridDimension+1, GridDimension+2);

  //  printf("GpotNum : %" ISYM "\n", GPotNum);
  rhox = rhoy = rhoz = 0.;
  Eint ci, cj, ck, cind;
  for (k = GridStartIndex[2] + 1; k < GridEndIndex[2]; k++) {
    for (j = GridStartIndex[1] + 1; j < GridEndIndex[1]; j++) {
      for (i = GridStartIndex[0] + 1; i < GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);

        ci = i;
        cj = j;
        ck = k;
        cind = index;  //  <-  would do this if BC would be correct

        rhox = (Phi[GRIDINDEX_NOGHOST(ci + 1, cj, ck)] + Phi[GRIDINDEX_NOGHOST(ci - 1, cj, ck)] -
                2. * Phi[cind]);
        rhoy = (Phi[GRIDINDEX_NOGHOST(ci, cj + 1, ck)] + Phi[GRIDINDEX_NOGHOST(ci, cj - 1, ck)] -
                2. * Phi[cind]);
        rhoz = (Phi[GRIDINDEX_NOGHOST(ci, cj, ck + 1)] + Phi[GRIDINDEX_NOGHOST(ci, cj, ck - 1)] -
                2. * Phi[cind]);
        rhoxy = (Phi[GRIDINDEX_NOGHOST(ci + 1, cj + 1, ck)] +
                 Phi[GRIDINDEX_NOGHOST(ci - 1, cj - 1, ck)] -
                 Phi[GRIDINDEX_NOGHOST(ci + 1, cj - 1, ck)] -
                 Phi[GRIDINDEX_NOGHOST(ci - 1, cj + 1, ck)]) /
                4;
        rhoyz = (Phi[GRIDINDEX_NOGHOST(ci, cj + 1, ck + 1)] +
                 Phi[GRIDINDEX_NOGHOST(ci, cj - 1, ck - 1)] -
                 Phi[GRIDINDEX_NOGHOST(ci, cj - 1, ck + 1)] -
                 Phi[GRIDINDEX_NOGHOST(ci, cj + 1, ck - 1)]) /
                4;
        rhoxz = (Phi[GRIDINDEX_NOGHOST(ci + 1, cj, ck + 1)] +
                 Phi[GRIDINDEX_NOGHOST(ci - 1, cj, ck - 1)] +
                 Phi[GRIDINDEX_NOGHOST(ci + 1, cj, ck - 1)] -
                 Phi[GRIDINDEX_NOGHOST(ci - 1, cj, ck + 1)]) /
                4;

        double det = 0.;
        det = rhox * rhoy * rhoz + rhoxy * rhoyz * rhoxz + rhoxz * rhoxy * rhoyz -
              rhoxz * rhoy * rhoxz - rhoxy * rhoxy * rhoz - rhox * rhoyz * rhoyz;
        //	MaxDensity[index] = max(max(rhox, max(rhoy, rhoz)), tiny_number)/ GravitationalConstant/CellWidthSquared;
        if (det > 0.)
          MaxDensity[index] = pow(det, 0.33334) / GravitationalConstant / CellWidthSquared;

        // divergence without negative values
        //	MaxDensity[index] = (max(rhox, 0)+max(rhoy, 0)+max(rhoz, 0))/ GravitationalConstant/CellWidthSquared ;

        // largest component
        //MaxDensity[index] = max(rhoxz, max(rhoyz, max(rhoxy,max(max(rhox, max(rhoy, rhoz)),tiny_number))))/ GravitationalConstant/CellWidthSquared ;

        BaryonField[NumberOfBaryonFields - 1][index] =
            MaxDensity[index];  // for debugging copy into Debug field
        //	BaryonField[NumberOfBaryonFields-1][index] = Phi[index]; // for debugging copy into Debug field
        MaxDensity[index] = enzo::max(MaxDensity[index], BaryonField[DensNum][index]);
      }
    }
  };

  delete[] Phi;

  /* Get density units. */

  Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1, TemperatureUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  /* Compute constant for Jean's length computation.
     l_j = sqrt((pi*k*T) / (G \rho m_p))  . */

  FLOAT JLSquared = (double(pi * kboltz / GravConst) / (double(DensityUnits) * double(mh))) /
                    (double(LengthUnits) * double(LengthUnits));

  if (ProblemType == 60 || ProblemType == 61)
    JLSquared = double(4.0 * pi * pi) / GravitationalConstant;  //AK

  /* This is the safety factor to decrease the Jean's length by. */

  const FLOAT safety_sq = enzo::pow(RefineByJeansLengthSafetyFactor, 2);
  JLSquared /= safety_sq;

  const FLOAT jl_cs2_factor = (double(pi) / (double(GravConst) * double(DensityUnits))) *
                              (double(VelocityUnits) * double(VelocityUnits)) /
                              (double(LengthUnits) * double(LengthUnits) * double(safety_sq));
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool is_barotropic_eos = enzo::eos::is_barotropic(EOSType);
  const bool use_dual = (DualEnergyFormalism != 0);
  const enzo::eos::Params eos_params = enzo::eos::make_params(
      EOSType,
      enzo::eos::UnitScale{static_cast<double>(DensityUnits), static_cast<double>(VelocityUnits)});

  /* printf("jl: JL, dx, t, d = %" GSYM" %" GSYM" %" GSYM" %" GSYM"\n", sqrt(JLSquared), CellWidth[0][3],
     temperature[(3 + 3*GridDimension[1])*GridDimension[0]+3],
     BaryonField[DensNum][(3 + 3*GridDimension[1])*GridDimension[0]+3]);*/

  /* Loop over grid. */

  for (k = GridStartIndex[2]; k < GridEndIndex[2]; k++) {
    for (j = GridStartIndex[1]; j < GridEndIndex[1]; j++) {
      for (i = GridStartIndex[0]; i < GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);
        if (EOSType == 0) {
          const Real temp_val = (temperature != NULL) ? temperature[index] : Real(1);
          if (CellWidthSquared > JLSquared * temp_val / MaxDensity[index])
            FlaggingField[index]++;
        } else {
          // Isothermal, polytropic, and EOS=6 sound speed evaluated per cell at cell density.
          const Real rho_eval = BaryonField[DensNum][index];
          Real p = Real(0), eint = Real(0), h = Real(0), cs = Real(0), dpdrho = Real(0),
               dpde = Real(0);
          if (is_barotropic_eos) {
            enzo::eos::eval(p, rho_eval, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic,
                            eos_params);
          } else {
            const Real vx = BaryonField[Vel1Num][index];
            const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][index] : Real(0);
            const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][index] : Real(0);
            const Real bx = is_mhd ? BaryonField[B1Num][index] : Real(0);
            const Real by = is_mhd ? BaryonField[B2Num][index] : Real(0);
            const Real bz = is_mhd ? BaryonField[B3Num][index] : Real(0);
            const Real ge_field = use_dual ? BaryonField[GENum][index] : Real(0);
            eint = enzo::eos::extract_internal_energy(BaryonField[TENum][index], ge_field, rho_eval,
                                                      vx, vy, vz, bx, by, bz, use_dual, is_mhd,
                                                      is_zeus);
            enzo::eos::eval(p, rho_eval, eint, h, cs, dpdrho, dpde,
                            enzo::eos::Mode::FromInternalEnergyRho, eos_params);
          }
          if (CellWidthSquared > (jl_cs2_factor * cs * cs) / MaxDensity[index])
            FlaggingField[index]++;
        }
      }
    };
  };

  /* clean up */
  delete[] MaxDensity;

  if (ProblemType != 60 && ProblemType != 61 && EOSType == 0)  //AK
    delete[] temperature;

  /* Count number of flagged Cells. */

  Eint NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++) {
    FlaggingField[i] = (FlaggingField[i] >= 1) ? 1 : 0;
    NumberOfFlaggedCells += FlaggingField[i];
  };
  //  printf("NumberOfFlaggedCells %" ISYM "\n", NumberOfFlaggedCells);

  return NumberOfFlaggedCells;
}
