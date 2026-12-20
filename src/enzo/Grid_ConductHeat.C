/***********************************************************************
/
/  GRID CLASS (Compute and apply thermal conduction)
/
/  written by:  David A. Ventimiglia and Brian O'Shea
/  date:        November, 2009
/
/  PURPOSE:  Calculates and applies heat fluxes due to thermal 
/  conduction
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "fortran.def"
#include "phys_constants.h"
#include "CosmologyParameters.h"
#include "EnzoScratchPool.h"

Eint grid::ConductHeat() {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("ConductHeat");

  // Some locals
  Eint idx, i, j, k, Nsub = 0;
  Real *e, eold;
  Real dtSubcycle, dtSoFar;

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(true, false, false));
  const Eint size = ctx.size;
  const Eint DensNum = ctx.hydro.Dens;
  const Eint TENum = ctx.hydro.TE;
  const Eint GENum = ctx.hydro.GE;
  const Eint Vel1Num = ctx.hydro.Vel1;
  const Eint Vel2Num = ctx.hydro.Vel2;
  const Eint Vel3Num = ctx.hydro.Vel3;

  enzo::ScratchScope scratch;
  Real *dedt = scratch.alloc<Real>(static_cast<std::size_t>(size));

  const Eint b1_idx = ctx.mhd.B1;
  const Eint b2_idx = ctx.mhd.B2;
  const Eint b3_idx = ctx.mhd.B3;

  // figure out what is actually internal energy and set it.  If we
  // use PPM, convert total energy into internal energy regardless,
  // because it has to be updated to keep everything consistent.

  if (HydroMethod == Zeus_Hydro) {
    e = BaryonField[TENum];  // 'total energy' is really gas internal energy in zeus
  } else if (HydroMethod == PPM_DirectEuler) {
    if (DualEnergyFormalism) {
      e = BaryonField[GENum];  // if DEF, gas energy is really gas energy.
    } else {
      // energy will be calculated below inside time loop.
      e = scratch.alloc<Real>(static_cast<std::size_t>(size));
    }
  } else if (UseMHD) {
    e = scratch.alloc<Real>(static_cast<std::size_t>(size));
  } else {  // fails for PPM_LR, HD_RK
    ENZO_FAIL("Error in Grid::ConductHeat - your Hydro/MHD method is not supported!\n");
  }

  // Sub-cycle, computing and applying heat

  // dtSubcycle = timestep of this subcycle
  // dtSoFar = overall timestep taken in heat equation
  // dtFixed = fixed timestep for the entire level.

  dtSoFar = 0.0;

  Nsub = 0;  // number of subcycles

  while (dtSoFar < dtFixed) {
    // convert total energy into internal energy
    if (HydroMethod == PPM_DirectEuler && DualEnergyFormalism == 0) {
      for (i = 0; i < size; i++) {
        e[i] = BaryonField[TENum][i] - 0.5 * enzo::pow(BaryonField[Vel1Num][i], 2.0);
        if (GridRank > 1)
          e[i] -= 0.5 * enzo::pow(BaryonField[Vel2Num][i], 2.0);
        if (GridRank > 2)
          e[i] -= 0.5 * enzo::pow(BaryonField[Vel3Num][i], 2.0);
      }
    }

    if (UseMHD) {  // convert total energy into internal energy: subract off kinetic, magnetic energy

      for (i = 0; i < size; i++) {
        e[i] = BaryonField[TENum][i] - 0.5 * enzo::pow(BaryonField[Vel1Num][i], 2.0);
        if (GridRank > 1 || UseMHD)
          e[i] -= 0.5 * enzo::pow(BaryonField[Vel2Num][i], 2.0);
        if (GridRank > 2 || UseMHD)
          e[i] -= 0.5 * enzo::pow(BaryonField[Vel3Num][i], 2.0);

        if (BaryonField[DensNum][i] > tiny_number) {
          e[i] -= 0.5 *
                  (enzo::pow(BaryonField[b1_idx][i], 2.0) + enzo::pow(BaryonField[b2_idx][i], 2.0) +
                   enzo::pow(BaryonField[b3_idx][i], 2.0)) /
                  BaryonField[DensNum][i];
        }
      }
    }

    // compute this subcycle timestep
    if (this->ComputeConductionTimeStep(dtSubcycle) == FAIL)
      ENZO_FAIL("Error in ComputeConductionTimeStep.\n");

    // make sure we don't extend past dtFixed
    dtSubcycle = enzo::min(dtSubcycle, dtFixed - dtSoFar);

    // compute de/dt for each cell.
    if (this->ComputeHeat(dedt) == FAIL) {
      ENZO_FAIL("Error in ComputeHeat.");
    }

    /* We loop over the whole grid, except for the first and last 
       cell in any given 1-D sweep.*/
    Eint GridStart[] = {0, 0, 0}, GridEnd[] = {0, 0, 0};

    for (Eint dim = 0; dim < GridRank; dim++) {
      GridStart[dim] = 0;
      GridEnd[dim] = GridDimension[dim] - 1;
    }

    for (k = GridStart[2]; k <= GridEnd[2]; k++)
      for (j = GridStart[1]; j <= GridEnd[1]; j++)
        for (i = GridStart[0]; i <= GridEnd[0]; i++) {
          idx = ELT(i, j, k);

          eold = e[idx];

          e[idx] += dedt[idx] * dtSubcycle;

          if (e[idx] < 0) {
            ENZO_VFAIL(
                "Grid_ConductHeat: e={:g} dedt={:g} (eold={:g}) i,j,k={},{},{}  dtFixed,dtSub: "
                "{:e}, {:e}\n",
                e[ELT(i, j, k)], dedt[idx], eold, i, j, k, dtFixed, dtSubcycle);
          }

          // energy needs to be updated here if hydro is PPM or MHD
          if (HydroMethod != Zeus_Hydro) {
            BaryonField[TENum][idx] = e[idx] + 0.5 * enzo::pow(BaryonField[Vel1Num][idx], 2.0);
            if (GridRank > 1 || UseMHD)
              BaryonField[TENum][idx] += 0.5 * enzo::pow(BaryonField[Vel2Num][idx], 2.0);
            if (GridRank > 2 || UseMHD)
              BaryonField[TENum][idx] += 0.5 * enzo::pow(BaryonField[Vel3Num][idx], 2.0);

            if (UseMHD) {
              if (BaryonField[DensNum][idx] > tiny_number) {
                BaryonField[TENum][idx] += 0.5 *
                                           (enzo::pow(BaryonField[b1_idx][idx], 2.0) +
                                            enzo::pow(BaryonField[b2_idx][idx], 2.0) +
                                            enzo::pow(BaryonField[b3_idx][idx], 2.0)) /
                                           BaryonField[DensNum][idx];
              }
              if (DualEnergyFormalism && GENum >= 0) {
                BaryonField[GENum][idx] = e[idx];
              }
            }

          }  // if(HydroMethod != Zeus_Hydro)

        }  // triple for loop

    // increment timestep
    dtSoFar += dtSubcycle;
    Nsub++;

  }  // while(dtSoFar < dtFixed)

  if (debug1)
    enzo::print("Grid::ConductHeat:  Nsubcycles = {}\n", Nsub);

  return SUCCESS;
}
