/***********************************************************************
/
/  GRID CLASS (INITIALIZE MAGNETIZED TURBULENT CLOUD)
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1: Tom Abel adopted  (2009)
/
/
************************************************************************/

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
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoEOS.h"

void Turbulence_Generator(Real **vel, int dim0, int dim1, int dim2, int ind, Real kmin, Real kmax,
                          Real dk, FLOAT **LeftEdge, FLOAT **CellWidth, int seed);

/*
 * Purpose: Initializes a 3D magnetized turbulent cloud/ambient box with an initial turbulent
 *   velocity spectrum and optional continuous solenoidal/compressive driving acceleration.
 *
 * Physics & Discretization: Sets an isothermal spherical cloud (r < rs = 1.0 around box center)
 *   in pressure equilibrium with an ambient medium 10x lower in density, threaded by a uniform
 *   guide field Bz = Bnaught. Synthesizes power-law velocity (k = 1..5, slope 4.0) and optional
 *   zero-mean driving (k = 3..4, slope 4.0) fields in code units via Turbulence_Generator.
 *
 * Algorithm Steps:
 *   Step 1: Register hydro/MHD and driving fields on the grid schema and cache indices.
 *   Step 2: Check rank ownership, SetBaryonFields, units, grid allocation, and forcing arrays.
 *   Step 3: Synthesize and normalize the initial 3D turbulent velocity spectrum.
 *   Step 4: Initialize radial cloud/ambient hydro state, guide field Bz, and driving buffers.
 *   Step 5: Superimpose turbulent velocities inside r < rs and add kinetic energy to TotalEnergy.
 *   Step 6: If UseDrivingField is enabled, generate zero-mean driving acceleration fields.
 *
 * Residency & Invariants: Schema registration occurs on all MPI ranks; grid allocation and field
 *   population run only where ProcessorNumber == MyProcessorNumber and SetBaryonFields != 0.
 *   On level > 0 grids, `mach` acts as the velocity normalization factor.
 */
int grid::MHDTurbulenceInitializeGrid(Real rho_medium, Real cs_medium, Real mach, Real Bnaught,
                                      int seed, int level, int SetBaryonFields) {
  // Step 1: Register hydro/MHD and driving fields on the grid schema and cache indices.
  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_mhd = true;
  schema_opts.include_driving = true;
  schema_opts.driving_requires_rk = true;
  const enzo::init::FieldSchema schema = enzo::init::BuildHydroRKFieldSchema(schema_opts);
  this->ApplyFieldSchema(schema);
  [[maybe_unused]] const int iden = schema.find_or_zero(Density);
  [[maybe_unused]] const int ivx = schema.find_or_zero(Velocity1);
  [[maybe_unused]] const int ivy = schema.find_or_zero(Velocity2);
  [[maybe_unused]] const int ivz = schema.find_or_zero(Velocity3);
  [[maybe_unused]] const int ietot = schema.find_or_zero(TotalEnergy);
  [[maybe_unused]] const int ieint = schema.find_or_zero(InternalEnergy);
  [[maybe_unused]] const int iBx = schema.find_or_zero(Bfield1);
  [[maybe_unused]] const int iBy = schema.find_or_zero(Bfield2);
  [[maybe_unused]] const int iBz = schema.find_or_zero(Bfield3);
  [[maybe_unused]] const int iPhi = schema.find_or_zero(PhiField);
  const int idrivex = schema.find_or_zero(DrivingField1);
  const int idrivey = schema.find_or_zero(DrivingField2);
  const int idrivez = schema.find_or_zero(DrivingField3);

  // Step 2: Check rank ownership, SetBaryonFields, units, grid allocation, and forcing arrays.
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (SetBaryonFields == 0)
    return SUCCESS;

  Real rhou = 1.0, lenu = 1.0, tempu = 1.0, tu = 1.0, velu = 1.0;
  if (UsePhysicalUnit)
    GetUnits(&rhou, &lenu, &tempu, &tu, &velu, Time);

  this->AllocateGrids();

  for (int dim = 0; dim < GridRank; dim++)
    if (UseDrivingField && (HydroMethod < 3) && RandomForcingField[dim] == NULL) {
      enzo::print(stderr, "Driving turbulence only implemented for Hydromethod > 2 !\n");
      enzo::print(stderr, "Or turn UseDrivingField off to study decaying turbulence \n");
      enzo::print(stderr, "with this hydro solver. \n");
      ERROR_MESSAGE;
      //      RandomForcingField[dim] = new float[size];
    }

  // Step 3: Synthesize and normalize the initial 3D turbulent velocity spectrum.
  int activesize = 1, n = 0;
  for (int dim = 0; dim < GridRank; dim++) {
    activesize *= (GridDimension[dim] - 2 * NumberOfGhostZones);
  }

  Real *TurbulenceVelocity[3] = {NULL, NULL, NULL}, *DrivingField[3] = {NULL, NULL, NULL};
  for (int dim = 0; dim < 3; dim++) {
    TurbulenceVelocity[dim] = new Real[activesize];
    if (UseDrivingField)
      DrivingField[dim] = new Real[activesize];
    for (n = 0; n < activesize; n++) {
      TurbulenceVelocity[dim][n] = 0.0;
      if (UseDrivingField)
        DrivingField[dim][n] = 0.0;
    }
  }

  if (debug)
    enzo::print("Begin generating turbulent velocity spectrum... {} {} {}\n",
                GridDimension[0] - 2 * NumberOfGhostZones,
                GridDimension[1] - 2 * NumberOfGhostZones,
                GridDimension[2] - 2 * NumberOfGhostZones);

  Turbulence_Generator(TurbulenceVelocity, GridDimension[0] - 2 * NumberOfGhostZones,
                       GridDimension[1] - 2 * NumberOfGhostZones,
                       GridDimension[2] - 2 * NumberOfGhostZones, 4.0, 1, 5, 1, CellLeftEdge,
                       CellWidth, seed);
  enzo::print("Turbulent spectrum generated\n");

  Real VelocityNormalization = 1;
  // for level > 0 grids the CloudMachNumber passed in is actuall the Velocity normalization factor
  if (level > 0)
    VelocityNormalization = mach;

  for (int i = 0; i < 3; i++) {
    for (n = 0; n < activesize; n++) {
      TurbulenceVelocity[i][n] *= VelocityNormalization;
    }
  }

  // Step 4: Initialize radial cloud/ambient hydro state, guide field Bz, and driving buffers.
  Real eint;
  eint = cs_medium * cs_medium / (Gamma - 1.0);
  FLOAT xc = 0.5, yc = 0.5, zc = 0.5, x, y, z, r;
  FLOAT rs = 1.;  // 0.3;
  n = 0;
  for (int k = 0; k < GridDimension[2]; k++) {
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++, n++) {
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];
        r = sqrt(pow(fabs(x - xc), 2) + pow(fabs(y - yc), 2) + pow(fabs(z - zc), 2));
        r = enzo::max(r, 0.1 * CellWidth[0][0]);

        if (r < rs) {
          BaryonField[iden][n] = rho_medium;
          BaryonField[ivx][n] = 0.0;
          BaryonField[ivy][n] = 0.0;
          BaryonField[ivz][n] = 0.0;
          BaryonField[ietot][n] = eint + 0.5 * Bnaught * Bnaught / rho_medium;
          if (DualEnergyFormalism) {
            BaryonField[ieint][n] = eint;
          }
        } else {
          Real rho_out = rho_medium / 10.0;
          Real eint_out = eint * 10.0;
          BaryonField[iden][n] = rho_out;
          BaryonField[ivx][n] = 0.0;
          BaryonField[ivy][n] = 0.0;
          BaryonField[ivz][n] = 0.0;
          BaryonField[ietot][n] = eint_out + 0.5 * Bnaught * Bnaught / rho_out;
          if (DualEnergyFormalism) {
            BaryonField[ieint][n] = eint_out;
          }
        }

        // Populate uniform Bz guide field and zero driving/forcing buffers.
        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][n] = 0.0;
          BaryonField[iBy][n] = 0.0;
          BaryonField[iBz][n] = Bnaught;
          BaryonField[iPhi][n] = 0.0;
          //	  BaryonField[ietot][n] += 0.5 * Bnaught*Bnaught / BaryonField[iden ][n] ;
        }
        if (UseDrivingField && (HydroMethod == HD_RK || HydroMethod == MHD_RK)) {
          BaryonField[idrivex][n] = 0.0;
          BaryonField[idrivey][n] = 0.0;
          BaryonField[idrivez][n] = 0.0;
        }
        if (UseDrivingField && (HydroMethod < 3)) {
          RandomForcingField[0][n] = 0.;
          RandomForcingField[1][n] = 0.;
          RandomForcingField[2][n] = 0.;
        }
      }
    }
  }

  // Step 5: Superimpose turbulent velocities inside r < rs and add kinetic energy to TotalEnergy.

  int igrid;
  n = 0;
  for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
        igrid = i + GridDimension[0] * (j + k * GridDimension[1]);
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];
        r = sqrt(pow(fabs(x - xc), 2) + pow(fabs(y - yc), 2) + pow(fabs(z - zc), 2));
        r = enzo::max(r, 0.1 * CellWidth[0][0]);

        if (r < rs) {
          BaryonField[ivx][igrid] = TurbulenceVelocity[0][n];
          BaryonField[ivy][igrid] = TurbulenceVelocity[1][n];
          BaryonField[ivz][igrid] = TurbulenceVelocity[2][n];
          BaryonField[ietot][igrid] += 0.5 * (TurbulenceVelocity[0][n] * TurbulenceVelocity[0][n] +
                                              TurbulenceVelocity[1][n] * TurbulenceVelocity[1][n] +
                                              TurbulenceVelocity[2][n] * TurbulenceVelocity[2][n]);
        }
      }
    }
  }

  for (int i = 0; i < 3; i++) {
    delete[] TurbulenceVelocity[i];
  }

  // Step 6: If UseDrivingField is enabled, generate zero-mean driving acceleration fields.
  enzo::print("UseDrivingField ={}\n", UseDrivingField);
  if (UseDrivingField) {
    Real k1, k2, dk;
    k1 = 3.0;
    k2 = 4.0;
    dk = 1.0;
    enzo::print("Begin generating driving force field ...\n");
    Turbulence_Generator(DrivingField, GridDimension[0] - 2 * NumberOfGhostZones,
                         GridDimension[1] - 2 * NumberOfGhostZones,
                         GridDimension[2] - 2 * NumberOfGhostZones, 4.0, k1, k2, dk, CellLeftEdge,
                         CellWidth, seed);
    enzo::print("Driving force field generated\n");

    /* Renormalize to ensure <F>=0 */

    double Fx = 0.0, Fy = 0.0, Fz = 0.0;
    for (n = 0; n < activesize; n++) {
      Fx += DrivingField[0][n];
      Fy += DrivingField[1][n];
      Fz += DrivingField[2][n];
    }

    Fx /= activesize;
    Fy /= activesize;
    Fz /= activesize;

    for (n = 0; n < activesize; n++) {
      DrivingField[0][n] -= Fx;
      DrivingField[1][n] -= Fy;
      DrivingField[2][n] -= Fz;
    }

    n = 0;
    for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
          igrid = i + GridDimension[0] * (j + k * GridDimension[1]);
          if (HydroMethod == HD_RK || HydroMethod == MHD_RK) {
            BaryonField[idrivex][igrid] = DrivingField[0][n];
            BaryonField[idrivey][igrid] = DrivingField[1][n];
            BaryonField[idrivez][igrid] = DrivingField[2][n];
          } else {
            RandomForcingField[0][igrid] = DrivingField[0][n] * DrivingEfficiency;
            RandomForcingField[1][igrid] = DrivingField[1][n] * DrivingEfficiency;
            RandomForcingField[2][igrid] = DrivingField[2][n] * DrivingEfficiency;
            //	     fprintf(stderr, "%" GSYM"\t",RandomForcingField[0][igrid]);
          }
        }
      }
    }

    for (int dim = 0; dim < GridRank; dim++) {
      delete[] DrivingField[dim];
    }
  }

  //printf("Grid_MHDTurb: COMPLETED\n");
  return SUCCESS;
}
