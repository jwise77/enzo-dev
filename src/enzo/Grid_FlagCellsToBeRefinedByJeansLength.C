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
#include "EnzoGridContext.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "phys_constants.h"

/* function prototypes */

Eint grid::FlagCellsToBeRefinedByJeansLength() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  /* declarations */

  Eint i;

  /* error check */

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(true, false, true));
  const Eint size = ctx.size;
  const Eint DensNum = ctx.hydro.Dens;
  const Eint GENum = ctx.hydro.GE;
  const Eint TENum = ctx.hydro.TE;
  const Eint Vel1Num = ctx.hydro.Vel1;
  const Eint Vel2Num = ctx.hydro.Vel2;
  const Eint Vel3Num = ctx.hydro.Vel3;
  const Eint B1Num = ctx.mhd.B1;
  const Eint B2Num = ctx.mhd.B2;
  const Eint B3Num = ctx.mhd.B3;
  const Real DensityUnits = ctx.units.DensityUnits;
  const Real LengthUnits = ctx.units.LengthUnits;
  const Real VelocityUnits = ctx.units.VelocityUnits;

  /* Compute the temperature field. */

  enzo::ScratchScope scratch;
  Real *temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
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
      Real p = Real(0), eint = Real(0), h = Real(0), cs = Real(0), dpdrho = Real(0), dpde = Real(0);
      if (is_barotropic_eos) {
        enzo::eos::eval(p, rho_cell, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic,
                        eos_params);
      } else {
        const Real vx = BaryonField[Vel1Num][i];
        const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][i] : Real(0);
        const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][i] : Real(0);
        const Real bx = is_mhd ? BaryonField[B1Num][i] : Real(0);
        const Real by = is_mhd ? BaryonField[B2Num][i] : Real(0);
        const Real bz = is_mhd ? BaryonField[B3Num][i] : Real(0);
        const Real ge_field = use_dual ? BaryonField[GENum][i] : Real(0);
        eint = enzo::eos::extract_internal_energy(BaryonField[TENum][i], ge_field, rho_cell, vx, vy,
                                                  vz, bx, by, bz, use_dual, is_mhd, is_zeus);
        enzo::eos::eval(p, rho_cell, eint, h, cs, dpdrho, dpde,
                        enzo::eos::Mode::FromInternalEnergyRho, eos_params);
      }
      if (CellWidthSquared > (jl_cs2_factor * cs * cs) / rho_cell)
        FlaggingField[i]++;
    }
  }

  /* clean up */

  /* Count number of flagged Cells. */

  Eint NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++) {
    FlaggingField[i] = (FlaggingField[i] >= 1) ? 1 : 0;
    NumberOfFlaggedCells += FlaggingField[i];
  }

  return NumberOfFlaggedCells;
}
