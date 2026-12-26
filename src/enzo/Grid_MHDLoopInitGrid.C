#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "DebugTools.h"
#include "phys_constants.h"

// Initialize an advected magnetic field loop (Gardiner & Stone 2005; Collins et al. 2010)
// for both staggered MHD-CT (MHD_Li) and Dedner (MHD_RK) solvers.
//
// Physics & Discretization:
//   Sets the edge-centered vector potential component A_{CurrentAxis} = B0 * (R0 - R) for
//   cylindrical radius R < R0 (zero outside) relative to Center[], computes face-centered
//   B = curl(A) via MHD_Curl(..., 0) for exact discrete div(B) = 0, and averages to cell
//   centers via CenterMagneticField(). Uniform density, velocity (Vx, Vy, Vz), and thermal
//   pressure P define specific internal energy e = P / ((Gamma - 1) * rho) and specific
//   total energy e + 0.5 * v^2 + 0.5 * B^2 / rho in code units (TENum omitted for
//   isothermal MHD_Li with EOSType == 3).
//
// Algorithm Steps:
//   Step 1: Register field schema on all ranks, look up field indices, and ensure host
//           residency on the owning rank.
//   Step 2: Temporarily select MHD_Li under an RAII guard so MHD_RK shares the exact
//           staggered CT initialization, then allocate grid storage and compute dx Scale.
//   Step 3: Populate edge-centered vector potential A in ElectricField[CurrentAxis].
//   Step 4: Take discrete curl B = curl(A) and average staggered faces to cell centers.
//   Step 5: Fill density, velocity, and specific energies, then release temporary CT slab
//           if running Dedner MHD_RK.
//
// Residency & MPI:
//   ApplyFieldSchema and IdentifyPhysicalQuantities execute on all ranks; allocation and
//   field initialization run only on the owning rank after RequireOnHost(kMhdCt|kBaryons).
int grid::MHDLoopInitGrid(Real LoopDensity, Real Pressure, Real Vx, Real Vy, Real Vz, Real B0,
                          FLOAT R0, FLOAT Center[], int CurrentAxis) {
  enzo::print(stderr, "GridDim {} {} {}\n", GridDimension[0], GridDimension[1], GridDimension[2]);
  int field = 0;

  // Step 1: Register schema on all ranks and resolve physical field indices.
  this->ApplyFieldSchema(enzo::init::BuildMHDBlastLoopFieldSchema(false, false));

  int Eeng, Eden, Ev[3], Egas, BxNum = 0, ByNum = 1, BzNum = 2;
  if (this->IdentifyPhysicalQuantities(Eden, Egas, Ev[0], Ev[1], Ev[2], Eeng, BxNum, ByNum,
                                       BzNum) == FAIL) {
    enzo::print(stderr, "Error in IdentifyPhysicalQuantities.\n");
    return FAIL;
  }

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kMhdCt | enzo::target::kBaryons,
                      enzo::target::AccessMode::kReadWrite);
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "======== Loop ===================\n");
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "=================================\n");
  enzo::print(stderr, "=================================\n");

  Real R, X, Y, GasEnergy = Pressure / (Gamma - 1), LoopTotalEnergy = 0;
  int index, i, j, k;
  Real Scale[3];

  // Step 2: Temporarily select MHD_Li under an RAII guard so AllocateGrids allocates CT
  // buffers for both MHD-CT and Dedner MHD_RK, ensuring identical initial conditions.
  const hydro_method saved_hydro_method = HydroMethod;
  const bool temp_mhdct = (HydroMethod == MHD_RK);
  struct RestoreMhdctGuard {
    grid *self;
    bool active;
    hydro_method saved;
    bool released = false;
    ~RestoreMhdctGuard() {
      if (active) {
        HydroMethod = saved;
        if (!released) {
          self->ReleaseMHDSlab();
          for (int f = 0; f < 3; f++) {
            self->MagneticSize[f] = 0;
            self->ElectricSize[f] = 0;
          }
        }
      }
    }
  } restore_mhdct{this, temp_mhdct, saved_hydro_method, false};
  if (temp_mhdct) {
    HydroMethod = MHD_Li;
    MHD_SetupDims();  //this only sets some variables that won't be used
  }
  this->AllocateGrids();

  for (i = 0; i < GridRank; i++) {
    Scale[i] = (GridRightEdge[i] - GridLeftEdge[i]) / (GridDimension[i] - 2 * NumberOfGhostZones);
  }
  for (i = GridRank; i < 3; i++) {
    Scale[i] = 0;
    Center[i] = 0;
  }

  // Step 3: Populate edge-centered vector potential A in ElectricField (reused here
  // purely for matching edge centering, not as a physical electric field).

  for (field = 0; field < 3; field++)
    for (k = 0; k < ElectricDims[field][2]; k++)
      for (j = 0; j < ElectricDims[field][1]; j++)
        for (i = 0; i < ElectricDims[field][0]; i++) {
          index = i + ElectricDims[field][0] * (j + ElectricDims[field][1] * k);

          if (field == CurrentAxis) {
            switch (CurrentAxis) {
              case 0:
                X = (j - GridStartIndex[1]) * Scale[1] - (Center[1] - DomainLeftEdge[1]);
                Y = (k - GridStartIndex[2]) * Scale[2] - (Center[2] - DomainLeftEdge[2]);
                break;
              case 1:
                X = (k - GridStartIndex[2]) * Scale[2] - (Center[2] - DomainLeftEdge[2]);
                Y = (i - GridStartIndex[0]) * Scale[0] - (Center[0] - DomainLeftEdge[0]);
                break;
              case 2:
                X = (i - GridStartIndex[0]) * Scale[0] - (Center[0] - DomainLeftEdge[0]);
                Y = (j - GridStartIndex[1]) * Scale[1] - (Center[1] - DomainLeftEdge[1]);
                break;
            }  //Current Axis switch.
            R = sqrt(X * X + Y * Y);
            ElectricField[field][index] = (R < R0) ? B0 * (R0 - R) : 0.0;

          } else {
            ElectricField[field][index] = 0.0;
          }
        }

  // Step 4: Compute staggered B = curl(A) (last arg 0 marks initialization, not dt update)
  // and average face values to cell centers.
  if (this->MHD_Curl(GridStartIndex, GridEndIndex, 0) == FAIL) {
    enzo::print(stderr, " error occored in MHD_Curl\n");
    return FAIL;
  }

  if (this->CenterMagneticField() == FAIL) {
    enzo::print(stderr, " error with CenterMagneticField , second call\n");
    return FAIL;
  }

  // Step 5: Fill uniform hydro state and specific total/gas energies in code units.
  for (k = 0; k < GridDimension[2]; k++)
    for (j = 0; j < GridDimension[1]; j++)
      for (i = 0; i < GridDimension[0]; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);
        X = (i - GridStartIndex[0]) * Scale[0];
        Y = (j - GridStartIndex[1]) * Scale[1];

        LoopTotalEnergy = GasEnergy / LoopDensity + 0.5 * (Vx * Vx + Vy * Vy + Vz * Vz) +
                          0.5 *
                              (BaryonField[BxNum][index] * BaryonField[BxNum][index] +
                               BaryonField[ByNum][index] * BaryonField[ByNum][index] +
                               BaryonField[BzNum][index] * BaryonField[BzNum][index]) /
                              LoopDensity;

        BaryonField[Eden][index] = LoopDensity;
        if (!(saved_hydro_method == MHD_Li && EOSType == 3))
          BaryonField[Eeng][index] = LoopTotalEnergy;
        if (DualEnergyFormalism)
          BaryonField[Egas][index] = GasEnergy / LoopDensity;
        BaryonField[Ev[0]][index] = Vx;
        BaryonField[Ev[1]][index] = Vy;
        BaryonField[Ev[2]][index] = Vz;
      }

  if (saved_hydro_method == MHD_RK) {
    HydroMethod = saved_hydro_method;
    this->ReleaseMHDSlab();
    for (int field = 0; field < 3; field++) {
      MagneticSize[field] = 0;
      ElectricSize[field] = 0;
    }
    restore_mhdct.released = true;
  }  //HydroRK

  return SUCCESS;
}
