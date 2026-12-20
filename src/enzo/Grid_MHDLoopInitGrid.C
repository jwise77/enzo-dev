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

int grid::MHDLoopInitGrid(Real LoopDensity, Real Pressure, Real Vx, Real Vy, Real Vz, Real B0,
                          FLOAT R0, FLOAT Center[], int CurrentAxis) {
  enzo::print(stderr, "GridDim {} {} {}\n", GridDimension[0], GridDimension[1], GridDimension[2]);
  int field = 0;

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

  //In order to ensure a good comparison, we use the MHD-CT initialization
  // For both MHDCT and Dedner, temporarily select MHD_Li so AllocateGrids allocates CT buffers.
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

  //Vector Potential.
  //Due to the similarity in centering, and lack of foresight in naming,
  //I'm using the Electric Field as a Vector Potential to initialize the Magnetic Field.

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

  //
  //Curl is B=Curl(A)
  //

  //the last argument indicates that this isn't a time update.  See the source for details.
  if (this->MHD_Curl(GridStartIndex, GridEndIndex, 0) == FAIL) {
    enzo::print(stderr, " error occored in MHD_Curl\n");
    return FAIL;
  }

  if (this->CenterMagneticField() == FAIL) {
    enzo::print(stderr, " error with CenterMagneticField , second call\n");
    return FAIL;
  }

  //Set the rest of the fields.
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
