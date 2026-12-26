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
#include "EnzoHydroConfig.h"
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

// Sub-cycled explicit thermal conduction driver that advances gas specific internal energy e
// across the level timestep dtFixed (code units) and updates BaryonField[TENum] and GENum.
//
// Physics and discretization: integrates de/dt = -(1/rho) div(F_cond) (from ComputeHeat(dedt))
// via explicit forward-Euler substeps dtSubcycle <= dtFixed - dtSoFar limited by
// ComputeConductionTimeStep. Supports Zeus_Hydro (TENum stores internal energy), PPM_DirectEuler
// (with or without DualEnergyFormalism), and MHD solvers (subtracting/restoring specific
// magnetic energy 0.5 * B^2 / rho alongside kinetic energy); aborts on unsupported methods.
//
// Algorithm:
//   Step 1: Skip remote/empty grids, bind physics context, and select/allocate internal energy.
//   Step 2: Sub-cycle over dtFixed: recover e, get dtSubcycle, and evaluate dedt via ComputeHeat.
//   Step 3: Apply e += dedt * dtSubcycle over all GridDimension cells and sync TENum/GENum.
//
// Residency and invariants: executes serially on the owning MPI rank after
// RequireOnHost(kBaryons, kReadWrite), using EnzoScratchPool for dedt and temporary e. Leaves
// velocities and magnetic fields unchanged and aborts via ENZO_VFAIL if e becomes negative.
int grid::ConductHeat() {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("ConductHeat");

  // Step 1: Build physics context and bind or scratch-allocate internal energy e.
  int idx, i, j, k, Nsub = 0;
  Real *e, eold;
  Real dtSubcycle, dtSoFar;

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(true, false, false));
  const int size = ctx.size;
  const int DensNum = ctx.hydro.Dens;
  const int TENum = ctx.hydro.TE;
  const int GENum = ctx.hydro.GE;
  const int Vel1Num = ctx.hydro.Vel1;
  const int Vel2Num = ctx.hydro.Vel2;
  const int Vel3Num = ctx.hydro.Vel3;

  enzo::ScratchScope scratch;
  Real *dedt = scratch.alloc<Real>(static_cast<std::size_t>(size));

  const int b1_idx = ctx.mhd.B1;
  const int b2_idx = ctx.mhd.B2;
  const int b3_idx = ctx.mhd.B3;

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
  } else if (enzo::hydro::is_mhd(HydroMethod)) {
    e = scratch.alloc<Real>(static_cast<std::size_t>(size));
  } else {  // fails for PPM_LR, HD_RK
    ENZO_FAIL("Error in Grid::ConductHeat - your Hydro/MHD method is not supported!\n");
  }

  // Step 2: Sub-cycle explicit conduction over dtFixed (dtSoFar tracks elapsed code time).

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

    if (enzo::hydro::is_mhd(
            HydroMethod)) {  // convert total energy into internal energy: subract off kinetic, magnetic energy

      for (i = 0; i < size; i++) {
        e[i] = BaryonField[TENum][i] - 0.5 * enzo::pow(BaryonField[Vel1Num][i], 2.0);
        if (GridRank > 1 || enzo::hydro::is_mhd(HydroMethod))
          e[i] -= 0.5 * enzo::pow(BaryonField[Vel2Num][i], 2.0);
        if (GridRank > 2 || enzo::hydro::is_mhd(HydroMethod))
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

    // Step 3: Apply e += dedt * dtSubcycle over all GridDimension cells and sync TENum/GENum.
    int GridStart[] = {0, 0, 0}, GridEnd[] = {0, 0, 0};

    for (int dim = 0; dim < GridRank; dim++) {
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
            if (GridRank > 1 || enzo::hydro::is_mhd(HydroMethod))
              BaryonField[TENum][idx] += 0.5 * enzo::pow(BaryonField[Vel2Num][idx], 2.0);
            if (GridRank > 2 || enzo::hydro::is_mhd(HydroMethod))
              BaryonField[TENum][idx] += 0.5 * enzo::pow(BaryonField[Vel3Num][idx], 2.0);

            if (enzo::hydro::is_mhd(HydroMethod)) {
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
