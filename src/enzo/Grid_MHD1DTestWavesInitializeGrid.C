/***********************************************************************
/
/  GRID CLASS (INITIALIZE MHD 1D WAVE TEST)
/
/  written by: J. S. Oishi
/  date:       April 2011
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

/*
 * Initializes a 1D linear MHD wave test with a uniform background (rho = 1, B = [1, sqrt(2), 0.5]
 * for MHD_RK) plus a small-amplitude (1e-6) sine wave scaled by the input eigenvector
 * perturbations (code units). Registers field metadata on all ranks and allocates/populates grid
 * arrays only on the owning rank (ProcessorNumber == MyProcessorNumber).
 */
int grid::MHD1DTestWavesInitializeGrid(Real rhol, Real vxl, Real vyl, Real vzl, Real etotl,
                                       Real Bxl, Real Byl, Real Bzl) {
  /* create fields */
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

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  this->AllocateGrids();

  FLOAT x, rhobg, bxbg, bybg, bzbg, etotbg, B2 = 0., ampl = 1.e-6;
  int i;

  rhobg = 1.;
  if (HydroMethod == MHD_RK) {
    bxbg = 1.;
    bybg = sqrt(2.);
    bzbg = 0.5;
    B2 = bxbg * bxbg + bybg * bybg + bzbg * bzbg;
  }
  etotbg = rhobg / ((Gamma - 1.0) * rhobg) + 0.5 * B2 / rhobg;

  for (i = 0; i < GridDimension[0]; i++) {
    /* Compute position */
    x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];

    // the following is for a sine wave
    BaryonField[iden][i] = rhobg + rhol * ampl * sin(2 * PI * x);
    BaryonField[ivx][i] = vxl * ampl * sin(2 * PI * x);
    BaryonField[ivy][i] = vyl * ampl * sin(2 * PI * x);
    BaryonField[ivz][i] = vzl * ampl * sin(2 * PI * x);
    BaryonField[ietot][i] = etotbg + etotl * ampl * sin(2 * PI * x);
    if (DualEnergyFormalism) {
      enzo::print(stderr, "MHD1DTestWavesInitializeGrids: Dual Energy NOT IMPLEMENTED!!\n");
      //BaryonField[ieint][i] = pl / ((Gamma-1.0)*rhol);
    }
    if (HydroMethod == MHD_RK) {
      BaryonField[iBx][i] = bxbg + Bxl * ampl * sin(2 * PI * x);
      BaryonField[iBy][i] = bybg + Byl * ampl * sin(2 * PI * x);
      BaryonField[iBz][i] = bzbg + Bzl * ampl * sin(2 * PI * x);
      BaryonField[iPhi][i] = 0.0;
    }
  }

  // the following is for a square wave test

  // BaryonField[iden ][i] = rhobg;
  // BaryonField[ivx  ][i] = 0.;
  // BaryonField[ivy  ][i] = 0.;
  // BaryonField[ivz  ][i] = 0.;
  // BaryonField[ietot][i] = etotbg;
  // if (HydroMethod == MHD_RK) {
  //   BaryonField[iBx  ][i] = bxbg;
  //   BaryonField[iBy  ][i] = bybg;
  //   BaryonField[iBz  ][i] = bzbg;
  //   BaryonField[iPhi ][i] = 0.0;
  // }

  // if ((x < 0.75) && (x > 0.25)) {
  //   BaryonField[iden ][i] += rhol * ampl;
  //   BaryonField[ivx  ][i] += vxl * ampl;
  //   BaryonField[ivy  ][i] += vyl * ampl;
  //   BaryonField[ivz  ][i] += vzl * ampl;
  //   BaryonField[ietot][i] += etotl * ampl;
  //   if (DualEnergyFormalism) {
  //     fprintf(stderr, "MHD1DTestWavesInitializeGrids: Dual Energy NOT IMPLEMENTED!!\n");
  //     //BaryonField[ieint][i] = pl / ((Gamma-1.0)*rhol);
  //   }
  //   if (HydroMethod == MHD_RK) {
  //     BaryonField[iBx  ][i] += Bxl * ampl;
  //     BaryonField[iBy  ][i] += Byl * ampl;
  //     BaryonField[iBz  ][i] += Bzl * ampl;
  //   }
  //}

  return SUCCESS;
}
