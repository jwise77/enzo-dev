/***********************************************************************
/
/  GRID CLASS (INITIALIZE RANDOM MAGNETIC FIELD )
/
/  written by: Tom Abel
/  date:       June, 2011, adopted form MHDTurbulenceInitializeGrid
/  modified1: 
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
 * Purpose: Initializes a 3D magnetized gas grid with a uniform background density and guide
 *   field superimposed with a decaying random magnetic-field power spectrum.
 *
 * Physics & Discretization: Synthesizes a 3D random magnetic field with power-law index Sindex
 *   over wavenumber band [Skmin, Skmax] via Turbulence_Generator. Initializes an isothermal
 *   background (e_int = cs_medium^2, Bz = Bnaught) and updates TotalEnergy by the exact
 *   magnetic energy density increment 0.5 * (|B_new|^2 - |B_old|^2) / rho in code units.
 *
 * Algorithm Steps:
 *   Step 1: Register hydro/MHD fields on the grid schema and extract field indices.
 *   Step 2: Skip non-owning ranks or metadata-only passes, query units, and allocate grids.
 *   Step 3: Synthesize and normalize the 3D random magnetic field across active zones.
 *   Step 4: Initialize uniform background density, internal energy, and guide field Bz.
 *   Step 5: Superimpose RandomBField on active zones, update TotalEnergy, and free buffers.
 *
 * Residency & Invariants: Field metadata is registered on all MPI ranks; allocation and field
 *   initialization run only where ProcessorNumber == MyProcessorNumber and SetBaryonFields != 0.
 *   For level > 0 grids, the `mach` parameter acts as the B-field normalization factor.
 */
int grid::MHDDecayingRandomFieldInitializeGrid(Real rho_medium, Real cs_medium, Real mach,
                                               Real Bnaught, int seed, Real Sindex, Real Skmin,
                                               Real Skmax, int level, int SetBaryonFields) {
  // Step 1: Register hydro/MHD fields on the grid schema and extract field indices.
  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_mhd = true;
  const auto schema = enzo::init::BuildHydroRKFieldSchema(schema_opts);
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

  // Step 2: Skip non-owning ranks or metadata-only passes, query units, and allocate grids.
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (SetBaryonFields == 0)
    return SUCCESS;

  Real rhou = 1.0, lenu = 1.0, tempu = 1.0, tu = 1.0, velu = 1.0;
  if (UsePhysicalUnit)
    GetUnits(&rhou, &lenu, &tempu, &tu, &velu, Time);

  this->AllocateGrids();

  // Step 3: Synthesize and normalize the 3D random magnetic field across active zones.
  int activesize = 1, n = 0;
  for (int dim = 0; dim < GridRank; dim++) {
    activesize *= (GridDimension[dim] - 2 * NumberOfGhostZones);
  }

  Real *RandomBField[3];
  for (int dim = 0; dim < 3; dim++) {
    RandomBField[dim] = new Real[activesize];
    for (n = 0; n < activesize; n++) {
      RandomBField[dim][n] = 0.0;
    }
  }

  if (debug && (MyProcessorNumber == ROOT_PROCESSOR))
    enzo::print("Begin generating random magnetic field  spectrum... {} {} {}\n",
                GridDimension[0] - 2 * NumberOfGhostZones,
                GridDimension[1] - 2 * NumberOfGhostZones,
                GridDimension[2] - 2 * NumberOfGhostZones);

  Turbulence_Generator(RandomBField, GridDimension[0] - 2 * NumberOfGhostZones,
                       GridDimension[1] - 2 * NumberOfGhostZones,
                       GridDimension[2] - 2 * NumberOfGhostZones, Sindex, Skmin, Skmax, 1,
                       CellLeftEdge, CellWidth, seed);
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("Random B field spectrum generated\n");

  Real BFieldNormalization = 1;
  // for level > 0 grids the MachNumber passed in is actuall the Bfield normalization factor
  if (level > 0)
    BFieldNormalization = mach;

  for (int i = 0; i < 3; i++) {
    for (n = 0; n < activesize; n++) {
      RandomBField[i][n] *= BFieldNormalization;
    }
  }

  // Step 4: Initialize uniform background density, internal energy, and guide field Bz.
  Real eint;
  eint = cs_medium * cs_medium;
  n = 0;
  for (int k = 0; k < GridDimension[2]; k++) {
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++, n++) {
        BaryonField[iden][n] = rho_medium;
        BaryonField[ivx][n] = 0.0;
        BaryonField[ivy][n] = 0.0;
        BaryonField[ivz][n] = 0.0;
        BaryonField[ietot][n] = eint;  // + 0.5*(BaryonField[ivx  ][n]*BaryonField[ivx  ][n]);
        if (DualEnergyFormalism) {
          BaryonField[ieint][n] = eint;
        }

        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][n] = 0.0;
          BaryonField[iBy][n] = 0.0;
          BaryonField[iBz][n] = Bnaught;
          BaryonField[iPhi][n] = 0.0;
          if (BaryonField[iden][n] > Real(0.0)) {
            BaryonField[ietot][n] += Real(0.5) * Bnaught * Bnaught / BaryonField[iden][n];
          }
        }
      }
    }
  }

  // Step 5: Superimpose RandomBField on active zones, update TotalEnergy, and free buffers.
  int igrid;
  n = 0;
  for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
        igrid = i + GridDimension[0] * (j + k * GridDimension[1]);

        const Real old_b2 = BaryonField[iBx][igrid] * BaryonField[iBx][igrid] +
                            BaryonField[iBy][igrid] * BaryonField[iBy][igrid] +
                            BaryonField[iBz][igrid] * BaryonField[iBz][igrid];
        BaryonField[iBx][igrid] += RandomBField[0][n];
        BaryonField[iBy][igrid] += RandomBField[1][n];
        BaryonField[iBz][igrid] += RandomBField[2][n];
        const Real new_b2 = BaryonField[iBx][igrid] * BaryonField[iBx][igrid] +
                            BaryonField[iBy][igrid] * BaryonField[iBy][igrid] +
                            BaryonField[iBz][igrid] * BaryonField[iBz][igrid];
        BaryonField[ietot][igrid] += Real(0.5) * (new_b2 - old_b2) / BaryonField[iden][igrid];
      }
    }
  }

  for (int i = 0; i < 3; i++) {
    delete[] RandomBField[i];
  }

  //printf("Grid_MHDDecayingRandomField: COMPLETED\n");
  return SUCCESS;
}
