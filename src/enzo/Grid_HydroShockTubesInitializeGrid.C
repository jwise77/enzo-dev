#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "CosmologyParameters.h"

// Initializes a 1D (or quasi-1D along x) two-state Riemann shock-tube problem split at
// x0 into left (rhol, [vxl,vyl,vzl], pl) and right (rhor, [vxr,vyr,vzr], pr) states in
// dimensionless code units, plus optional shock-finder fields. Applies the field schema
// on all ranks and allocates/populates BaryonField on the owning MPI rank (host CPU).
int grid::HydroShockTubesInitializeGrid(Real x0, Real rhol, Real rhor, Real vxl, Real vxr, Real vyl,
                                        Real vyr, Real vzl, Real vzr, Real pl, Real pr) {
  const enzo::init::FieldSchema schema = enzo::init::BuildHydroShockTubesFieldSchema(GridRank);
  this->ApplyFieldSchema(schema);
  const int DensNum = schema.find(Density);
  const int Vel1Num = schema.find(Velocity1);
  const int Vel2Num = schema.find(Velocity2);
  const int Vel3Num = schema.find(Velocity3);
  const int TENum = schema.find(TotalEnergy);
  const int IENum = schema.find(InternalEnergy);
  const int MachNum = schema.find(Mach);
  const int PSTempNum = schema.find(PreShockTemperature);
  const int PSDenNum = schema.find(PreShockDensity);

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  int index;
  this->AllocateGrids();

  /* transform pressure to total energy */
  Real etotl, etotr, v2;
  v2 = vxl * vxl + vyl * vyl + vzl * vzl;
  etotl = pl / ((Gamma - 1.0) * rhol) + 0.5 * v2;

  v2 = vxr * vxr + vyr * vyr + vzr * vzr;
  etotr = pr / ((Gamma - 1.0) * rhor) + 0.5 * v2;

  FLOAT x;
  int i;
  for (int k = 0; k < GridDimension[2]; k++) {
    for (int j = 0; j < GridDimension[1]; j++) {
      for (i = 0; i < GridDimension[0]; i++) {
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        index = GRIDINDEX_NOGHOST(i, j, k);

        // Assign piecewise-constant left (x <= x0) and right (x > x0) Riemann states,
        // subtracting specific kinetic energy when DualEnergyFormalism stores InternalEnergy.
        if (x <= x0) {
          BaryonField[DensNum][index] = rhol;
          BaryonField[Vel1Num][index] = vxl;
          if (Vel2Num > -1) {
            BaryonField[Vel2Num][index] = vyl;
          }
          if (Vel3Num > -1) {
            BaryonField[Vel3Num][index] = vzl;
          }
          BaryonField[TENum][index] = etotl;
          if (DualEnergyFormalism) {
            BaryonField[IENum][index] = etotl - 0.5 * (vxl * vxl + vyl * vyl + vzl * vzl);
          }
        } else {
          BaryonField[DensNum][index] = rhor;
          BaryonField[Vel1Num][index] = vxr;
          if (Vel2Num > -1) {
            BaryonField[Vel2Num][index] = vyr;
          }
          if (Vel3Num > -1) {
            BaryonField[Vel3Num][index] = vzr;
          }
          BaryonField[TENum][index] = etotr;
          if (DualEnergyFormalism) {
            BaryonField[IENum][index] = etotr - 0.5 * (vxr * vxr + vyr * vyr + vzr * vzr);
          }
        }

        // Seed shock-finder Mach and optional pre-shock fields with tiny_number floors.
        if (ShockMethod) {
          BaryonField[MachNum][index] = tiny_number;
          if (StorePreShockFields) {
            BaryonField[PSTempNum][index] = tiny_number;
            BaryonField[PSDenNum][index] = tiny_number;
          }
        }
      }
    }
  }

  return SUCCESS;
}

// Three-region overload initializing left (x <= x0), central (x0 < x <= x1), and right
// (x > x1) Riemann shock-tube states with densities (rhol, rhoc, rhor), velocities
// (v*[l,c,r]), and pressures (pl, pc, pr) in code units, plus optional shock-finder
// fields. Registers schema on all ranks; allocates and populates on the owning rank
// (host CPU).
int grid::HydroShockTubesInitializeGrid(Real x0, Real x1, Real rhol, Real rhor, Real rhoc, Real vxl,
                                        Real vxr, Real vxc, Real vyl, Real vyr, Real vyc, Real vzl,
                                        Real vzr, Real vzc, Real pl, Real pr, Real pc) {
  const enzo::init::FieldSchema schema = enzo::init::BuildHydroShockTubesFieldSchema(GridRank);
  this->ApplyFieldSchema(schema);
  const int DensNum = schema.find(Density);
  const int Vel1Num = schema.find(Velocity1);
  const int Vel2Num = schema.find(Velocity2);
  const int Vel3Num = schema.find(Velocity3);
  const int TENum = schema.find(TotalEnergy);
  const int IENum = schema.find(InternalEnergy);
  const int MachNum = schema.find(Mach);
  const int PSTempNum = schema.find(PreShockTemperature);
  const int PSDenNum = schema.find(PreShockDensity);

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  int index;
  this->AllocateGrids();

  /* transform pressure to total energy */
  Real etotl, etotr, etotc, v2;
  v2 = vxl * vxl + vyl * vyl + vzl * vzl;
  etotl = pl / ((Gamma - 1.0) * rhol) + 0.5 * v2;

  v2 = vxr * vxr + vyr * vyr + vzr * vzr;
  etotr = pr / ((Gamma - 1.0) * rhor) + 0.5 * v2;

  v2 = vxc * vxc + vyc * vyc + vzc * vzc;
  etotc = pc / ((Gamma - 1.0) * rhoc) + 0.5 * v2;

  FLOAT x;
  int i;
  for (int k = 0; k < GridDimension[2]; k++) {
    for (int j = 0; j < GridDimension[1]; j++) {
      for (i = 0; i < GridDimension[0]; i++) {
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        index = GRIDINDEX_NOGHOST(i, j, k);

        // Assign piecewise-constant left (x <= x0), center (x0 < x <= x1), and right
        // (x > x1) states, computing specific InternalEnergy under DualEnergyFormalism.
        if (x <= x0) {
          BaryonField[DensNum][index] = rhol;
          BaryonField[Vel1Num][index] = vxl;
          if (Vel2Num > -1) {
            BaryonField[Vel2Num][index] = vyl;
          }
          if (Vel3Num > -1) {
            BaryonField[Vel3Num][index] = vzl;
          }
          BaryonField[TENum][index] = etotl;
          if (DualEnergyFormalism) {
            BaryonField[IENum][index] = etotl - 0.5 * (vxl * vxl + vyl * vyl + vzl * vzl);
          }
        } else if (x <= x1) {
          // Populate central (x0 < x <= x1) Riemann state.
          BaryonField[DensNum][index] = rhoc;
          BaryonField[Vel1Num][index] = vxc;
          if (Vel2Num > -1) {
            BaryonField[Vel2Num][index] = vyc;
          }
          if (Vel3Num > -1) {
            BaryonField[Vel3Num][index] = vzc;
          }
          BaryonField[TENum][index] = etotc;
          if (DualEnergyFormalism) {
            BaryonField[IENum][index] = etotc - 0.5 * (vxc * vxc + vyc * vyc + vzc * vzc);
          }
        } else {
          BaryonField[DensNum][index] = rhor;
          BaryonField[Vel1Num][index] = vxr;
          if (Vel2Num > -1) {
            BaryonField[Vel2Num][index] = vyr;
          }
          if (Vel3Num > -1) {
            BaryonField[Vel3Num][index] = vzr;
          }
          BaryonField[TENum][index] = etotr;
          if (DualEnergyFormalism) {
            BaryonField[IENum][index] = etotr - 0.5 * (vxr * vxr + vyr * vyr + vzr * vzr);
          }
        }

        // Seed shock-finder Mach and optional pre-shock fields with tiny_number floors.
        if (ShockMethod) {
          BaryonField[MachNum][index] = tiny_number;
          if (StorePreShockFields) {
            BaryonField[PSTempNum][index] = tiny_number;
            BaryonField[PSDenNum][index] = tiny_number;
          }
        }
      }
    }
  }

  return SUCCESS;
}
