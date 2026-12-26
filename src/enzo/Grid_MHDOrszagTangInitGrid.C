/***********************************************************************
/
/  GRID CLASS (Initialize Orszag Tang Vortex)
/
/  written by: David Collins
/  date:       2004-2013
/  modified1:
/
/  PURPOSE:  Sets up the test problem.  Results can be found in most MHD 
/            method papers, such as Collins et al 2010.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"
//start

extern "C" void FORTRAN_NAME(curl_of_e)(Real *bx, Real *by, Real *bz, Real *ex, Real *ey, Real *ez,
                                        Real *dx, Real *dy, Real *dz, int *idim, int *jdim,
                                        int *kdim, int *i1, int *i2, int *j1, int *j2, int *k1,
                                        int *k2, Real *dt, int *method);

// Initialize the 2D Orszag-Tang MHD vortex (Collins et al. 2010) in code units using
// vector potential A_z = B0 * (cos(4*pi*X)/(4*pi) + cos(2*pi*Y)/(2*pi)) stored in
// ElectricField[2] and curled via MHD_Curl(..., 0) to guarantee discrete div(B) = 0.
// Sets uniform DensityIn, Vx = -V0*sin(2*pi*Y), Vy = V0*sin(2*pi*X), and specific total
// energy (omitting TENum for isothermal MHD_Li with EOSType == 3). ApplyFieldSchema runs
// on all ranks; allocation and field writes run only on the owning host rank.
int grid::MHDOrszagTangInitGrid(Real DensityIn, Real Pressure, Real V0, Real B0) {
  //Every processor needs to know this for every grid,
  //WHETHER OR NOT IT HAS THE DATA.

  this->ApplyFieldSchema(enzo::init::BuildMHDOrszagTangFieldSchema());

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kMhdCt | enzo::target::kBaryons,
                      enzo::target::AccessMode::kReadWrite);
  Real X, Y, Vx, Vy, GasEnergy = Pressure / (Gamma - 1), TotalEnergy = 0;
  int index, i, j, k, field;
  Real Scale[3];

  // In order to ensure a good comparison, temporarily select MHD_Li so AllocateGrids
  // allocates staggered CT buffers for both MHDCT and Dedner.
  const hydro_method saved_hydro_method = HydroMethod;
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
  } restore_mhdct{this, saved_hydro_method == MHD_RK, saved_hydro_method, false};
  if (saved_hydro_method == MHD_RK) {
    HydroMethod = MHD_Li;
    MHD_SetupDims();  //this only sets some variables that won't be used
  }

  this->AllocateGrids();

  for (i = 0; i < GridRank; i++) {
    Scale[i] = (GridRightEdge[i] - GridLeftEdge[i]) / (GridDimension[i] - 2 * NumberOfGhostZones);
  }

  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num);

  enzo::print(stderr, "Density {:f} Pressure {:f} V0 {:f} B0 {:f} \n", DensityIn, Pressure, V0, B0);
  enzo::print(stderr, "Scale: {:f} {:f} {:f}\n", Scale[0], Scale[1], Scale[2]);

  //Vector Potential.
  //Due to the similarity in centering, and lack of foresight in naming,
  //I'm using the Electric Field as a Vector Potential to initialize the Magnetic Field.

  field = 2;
  for (k = 0; k < ElectricDims[field][2]; k++)
    for (j = 0; j < ElectricDims[field][1]; j++)
      for (i = 0; i < ElectricDims[field][0]; i++) {
        index = i + ElectricDims[field][0] * (j + ElectricDims[field][1] * k);
        X = (i - GridStartIndex[0]) * Scale[0];
        Y = (j - GridStartIndex[1]) * Scale[1];

        ElectricField[field][index] =
            B0 * (cos(4.0 * pi * X) / (4.0 * pi) + cos(2.0 * pi * Y) / (2.0 * pi));
      }

  //
  //Curl is B=Curl(A)
  //

  //the last argument indicates that this isn't a time update.
  if (this->MHD_Curl(GridStartIndex, GridEndIndex, 0) == FAIL) {
    enzo::print(stderr, " error occored in MHD_Curl\n");
    return FAIL;
  }

  if (this->CenterMagneticField() == FAIL) {
    enzo::print(stderr, " error with CenterMagneticField\n");
    return FAIL;
  }

  // Evaluate vortex velocities at cell centers (+0.5*Scale), and store specific energies
  // (omitting TENum for isothermal MHD_Li EOSType == 3; GasEnergy when DualEnergy is on).
  for (k = 0; k < GridDimension[2]; k++)
    for (j = 0; j < GridDimension[1]; j++)
      for (i = 0; i < GridDimension[0]; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);
        X = (i - GridStartIndex[0] + 0.5) * Scale[0];
        Y = (j - GridStartIndex[1] + 0.5) * Scale[1];

        Vx = -V0 * sin(2.0 * pi * Y);
        Vy = V0 * sin(2.0 * pi * X);

        BaryonField[DensNum][index] = DensityIn;

        if (!(saved_hydro_method == MHD_Li && EOSType == 3)) {
          TotalEnergy = GasEnergy + 0.5 * DensityIn * (Vx * Vx + Vy * Vy) +
                        0.5 * (BaryonField[B1Num][index] * BaryonField[B1Num][index] +
                               BaryonField[B2Num][index] * BaryonField[B2Num][index] +
                               BaryonField[B3Num][index] * BaryonField[B3Num][index]);
          BaryonField[TENum][index] = TotalEnergy / DensityIn;
        }
        if (DualEnergyFormalism)
          BaryonField[GENum][index] = GasEnergy / DensityIn;
        BaryonField[Vel1Num][index] = Vx;
        BaryonField[Vel2Num][index] = Vy;
        BaryonField[Vel3Num][index] = 0.0;
      }

  if (saved_hydro_method == MHD_RK) {
    //Clean up.
    HydroMethod = saved_hydro_method;
    this->ReleaseMHDSlab();
    for (int field = 0; field < 3; field++) {
      MagneticSize[field] = 0;
      ElectricSize[field] = 0;
    }
    restore_mhdct.released = true;
  }

  return SUCCESS;
}
