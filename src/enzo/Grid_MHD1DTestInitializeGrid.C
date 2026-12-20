/***********************************************************************
/
/  GRID CLASS (INITIALIZE MHD 1D TEST)
/
/  written by: Peng Wang
/  date:       June, 2007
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
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"

int grid::MHD1DTestInitializeGrid(Real rhol, Real rhor, Real vxl, Real vxr, Real vyl, Real vyr,
                                  Real vzl, Real vzr, Real pl, Real pr, Real Bxl, Real Bxr,
                                  Real Byl, Real Byr, Real Bzl, Real Bzr) {
  /* create fields */
  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_mhd = true;
  schema_opts.mhd_when_use_mhd = true;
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

  /* transform pressure to total energy */
  Real etotl, etotr, v2, B2 = 0;
  v2 = vxl * vxl + vyl * vyl + vzl * vzl;
  if (enzo::hydro::is_mhd(HydroMethod))
    B2 = Bxl * Bxl + Byl * Byl + Bzl * Bzl;
  etotl = pl / ((Gamma - 1.0) * rhol) + 0.5 * v2 + 0.5 * B2 / rhol;

  v2 = vxr * vxr + vyr * vyr + vzr * vzr;
  if (enzo::hydro::is_mhd(HydroMethod))
    B2 = Bxr * Bxr + Byr * Byr + Bzr * Bzr;
  else
    B2 = 0.;
  etotr = pr / ((Gamma - 1.0) * rhor) + 0.5 * v2 + 0.5 * B2 / rhor;

  FLOAT x;
  int i;

#ifdef NOUSE
  /* Initial condition for Gaussian profile for the resistivity test */

  for (i = 0; i < GridDimension[0]; i++) {
    /* Compute position */

    x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
    if (x <= 0.5) {
      BaryonField[iden][i] = 1.0;
      BaryonField[ivx][i] = 0.0;
      BaryonField[ivy][i] = 0.0;
      BaryonField[ivz][i] = 0.0;
      BaryonField[ietot][i] = 1.0;
      if (enzo::hydro::is_mhd(HydroMethod)) {
        BaryonField[iBx][i] = 0.0;
        BaryonField[iBy][i] = 0.0;
        BaryonField[iBz][i] =
            1.0 / sqrt(4.0 * Pi * 0.01) * exp(-(x - 0.5) * (x - 0.5) / (4.0 * 0.01));
        if (HydroMethod == MHD_RK) {
          BaryonField[iPhi][i] = 0.0;
        }
      }
    } else {
      BaryonField[iden][i] = 1.0;
      BaryonField[ivx][i] = 0.0;
      BaryonField[ivy][i] = 0.0;
      BaryonField[ivz][i] = 0.0;
      BaryonField[ietot][i] = 1.0;
      if (enzo::hydro::is_mhd(HydroMethod)) {
        BaryonField[iBx][i] = 0.0;
        BaryonField[iBy][i] = 0.0;
        BaryonField[iBz][i] =
            1.0 / sqrt(4.0 * Pi * 0.01) * exp(-(x - 0.5) * (x - 0.5) / (4.0 * 0.01));
        if (HydroMethod == MHD_RK) {
          BaryonField[iPhi][i] = 0.0;
        }
      }
    }
  }
#endif

  for (i = 0; i < GridDimension[0]; i++) {
    /* Compute position */

    x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];  // put inerface in the middle of the Domain
    if (x <= DomainLeftEdge[0] + 0.5 * (DomainRightEdge[0] - DomainLeftEdge[0])) {
      BaryonField[iden][i] = rhol;
      BaryonField[ivx][i] = vxl;
      BaryonField[ivy][i] = vyl;
      BaryonField[ivz][i] = vzl;
      BaryonField[ietot][i] = etotl;
      if (DualEnergyFormalism) {
        BaryonField[ieint][i] = pl / ((Gamma - 1.0) * rhol);
      }
      if (enzo::hydro::is_mhd(HydroMethod)) {
        BaryonField[iBx][i] = Bxl;
        BaryonField[iBy][i] = Byl;
        BaryonField[iBz][i] = Bzl;
      }
      if (HydroMethod == MHD_RK) {
        BaryonField[iPhi][i] = 0.0;
      }
      if (enzo::hydro::is_mhd_ct(HydroMethod)) {
        //While the MagneticField is larger along each axis,
        //here we can exploit the symmetry of the problem and let
        //the boundary conditions take care of the extra zones.
        MagneticField[0][i] = Bxl;
        for (int k = 0; k < 2; k++)
          for (int j = 0; j < 2; j++) {
            MagneticField[1][i + MagneticDims[1][0] * (j + MagneticDims[1][1] * k)] = Byl;
            MagneticField[2][i + MagneticDims[2][0] * (j + MagneticDims[2][1] * k)] = Bzl;
          }
      }
    } else {
      BaryonField[iden][i] = rhor;
      BaryonField[ivx][i] = vxr;
      BaryonField[ivy][i] = vyr;
      BaryonField[ivz][i] = vzr;
      BaryonField[ietot][i] = etotr;
      if (DualEnergyFormalism) {
        BaryonField[ieint][i] = pr / ((Gamma - 1.0) * rhor);
      }
      if (enzo::hydro::is_mhd(HydroMethod)) {
        BaryonField[iBx][i] = Bxr;
        BaryonField[iBy][i] = Byr;
        BaryonField[iBz][i] = Bzr;
      }
      if (HydroMethod == MHD_RK) {
        BaryonField[iPhi][i] = 0.0;
      }
      if (enzo::hydro::is_mhd_ct(HydroMethod)) {
        //While the MagneticField is larger along each axis,
        //here we can exploit the symmetry of the problem and let
        //the boundary conditions take care of the extra zones.
        MagneticField[0][i] = Bxr;
        for (int k = 0; k < 2; k++)
          for (int j = 0; j < 2; j++) {
            MagneticField[1][i + MagneticDims[1][0] * (j + MagneticDims[1][1] * k)] = Byr;
            MagneticField[2][i + MagneticDims[2][0] * (j + MagneticDims[2][1] * k)] = Bzr;
          }
      }
    }
  }

  return SUCCESS;
}
