#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "phys_constants.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "CosmologyParameters.h"

// Initializes a two-region 1D cosmic-ray shock tube across x = x0 in code units,
// registering hydro, CRDensity, and optional MHD_RK fields and populating
// left/right states (with magnetic pressure added to TotalEnergy) on the owning rank.
int grid::CRShockTubesInitializeGrid(Real x0, Real rhol, Real rhor, Real vxl, Real vxr, Real vyl,
                                     Real vyr, Real vzl, Real vzr, Real pl, Real pr, Real crl,
                                     Real crr, Real bxl, Real bxr, Real byl, Real byr, Real bzl,
                                     Real bzr) {
  const enzo::init::FieldSchema schema = enzo::init::BuildCRTestFieldSchema();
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
  const int iCRD = schema.find(CRDensity);

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  int size = 1, dim;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  for (dim = 0; dim < GridRank; dim++)
    ;

  if (BaryonField[0] == NULL) {
    this->AllocateBaryonSlab(NumberOfBaryonFields, size, true);
  }

  /* transform pressure to total energy */

  Real etotl, etotr, v2, B2;
  v2 = vxl * vxl + vyl * vyl + vzl * vzl;
  etotl = pl / ((Gamma - 1.0) * rhol) + 0.5 * v2;

  v2 = vxr * vxr + vyr * vyr + vzr * vzr;
  etotr = pr / ((Gamma - 1.0) * rhor) + 0.5 * v2;

  FLOAT x;
  int i, j, k, idx;
  for (k = 0; k < GridDimension[2]; k++) {
    for (j = 0; j < GridDimension[1]; j++) {
      for (i = 0; i < GridDimension[0]; i++) {
        idx = i + GridDimension[0] * (j + GridDimension[1] * k);
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];

        if (x <= x0) {
          // Left state (x <= x0): code-unit hydro, CR energy, and optional MHD.
          BaryonField[iden][idx] = rhol;
          BaryonField[ivx][idx] = vxl;
          BaryonField[ivy][idx] = vyl;
          BaryonField[ivz][idx] = vzl;
          BaryonField[ietot][idx] = etotl;
          BaryonField[iCRD][idx] = crl;
          if (DualEnergyFormalism) {
            BaryonField[ieint][idx] = pl / ((Gamma - 1.0) * rhol);
          }
          if (HydroMethod == MHD_RK) {
            B2 = bxl * bxl + byl * byl + bzl * bzl;
            BaryonField[ietot][idx] += 0.5 * B2 / rhol;
            BaryonField[iBx][idx] = bxl;
            BaryonField[iBy][idx] = byl;
            BaryonField[iBz][idx] = bzl;
            BaryonField[iPhi][idx] = 0.0;
          }
        } else {
          // Right state (x > x0): code-unit hydro, CR energy, and optional MHD.
          BaryonField[iden][idx] = rhor;
          BaryonField[ivx][idx] = vxr;
          BaryonField[ivy][idx] = vyr;
          BaryonField[ivz][idx] = vzr;
          BaryonField[ietot][idx] = etotr;
          BaryonField[iCRD][idx] = crr;
          if (DualEnergyFormalism) {
            BaryonField[ieint][idx] = pr / ((Gamma - 1.0) * rhor);
          }
          if (HydroMethod == MHD_RK) {
            B2 = bxr * bxr + byr * byr + bzr * bzr;
            BaryonField[ietot][idx] += 0.5 * B2 / rhor;
            BaryonField[iBx][idx] = bxr;
            BaryonField[iBy][idx] = byr;
            BaryonField[iBz][idx] = bzr;
            BaryonField[iPhi][idx] = 0.0;
          }
        }
      }
    }
  }

  return SUCCESS;
}

// Initializes a three-region 1D cosmic-ray shock tube (across x0 and x1) or
// specialized CR diffusion test (linear ramp for crc == 123.4; Gaussian pulse
// for crc == 567.8 and CRkappa > 0) in code units on the owning MPI rank.
int grid::CRShockTubesInitializeGrid(Real x0, Real x1, Real rhol, Real rhor, Real rhoc, Real vxl,
                                     Real vxr, Real vxc, Real vyl, Real vyr, Real vyc, Real vzl,
                                     Real vzr, Real vzc, Real pl, Real pr, Real pc, Real crl,
                                     Real crr, Real crc, Real bxl, Real bxr, Real bxc, Real byl,
                                     Real byr, Real byc, Real bzl, Real bzr, Real bzc) {
  const enzo::init::FieldSchema schema = enzo::init::BuildCRTestFieldSchema();
  this->ApplyFieldSchema(schema);
  const int iCRD = schema.find(CRDensity);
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

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  int size = 1, dim;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  for (dim = 0; dim < GridRank; dim++)
    ;

  if (BaryonField[0] == NULL) {
    this->AllocateBaryonSlab(NumberOfBaryonFields, size, true);
  }

  /* transform pressure to total energy */

  Real etotl, etotr, etotc, v2, B2;
  v2 = vxl * vxl + vyl * vyl + vzl * vzl;
  etotl = pl / ((Gamma - 1.0) * rhol) + 0.5 * v2;

  v2 = vxr * vxr + vyr * vyr + vzr * vzr;
  etotr = pr / ((Gamma - 1.0) * rhor) + 0.5 * v2;

  v2 = vxc * vxc + vyc * vyc + vzc * vzc;
  etotc = pc / ((Gamma - 1.0) * rhoc) + 0.5 * v2;

  FLOAT x;
  int i, j, k, idx;
  for (k = 0; k < GridDimension[2]; k++) {
    for (j = 0; j < GridDimension[1]; j++) {
      for (i = 0; i < GridDimension[0]; i++) {
        idx = i + GridDimension[0] * (j + GridDimension[1] * k);
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];

        if (x <= x0) {
          // Left region (x <= x0): hydro, CR, and optional MHD_RK state.
          BaryonField[iden][idx] = rhol;
          BaryonField[ivx][idx] = vxl;
          BaryonField[ivy][idx] = vyl;
          BaryonField[ivz][idx] = vzl;
          BaryonField[ietot][idx] = etotl;
          BaryonField[iCRD][idx] = crl;
          if (DualEnergyFormalism) {
            BaryonField[ieint][idx] = pl / ((Gamma - 1.0) * rhol);
          }
          if (HydroMethod == MHD_RK) {
            B2 = bxl * bxl + byl * byl + bzl * bzl;
            BaryonField[ietot][idx] += 0.5 * B2 / rhol;
            BaryonField[iBx][idx] = bxl;
            BaryonField[iBy][idx] = byl;
            BaryonField[iBz][idx] = bzl;
            BaryonField[iPhi][idx] = 0.0;
          }
        } else if (x <= x1) {
          // Central region (x0 < x <= x1): hydro, CR, and optional MHD_RK state.
          BaryonField[iden][idx] = rhoc;
          BaryonField[ivx][idx] = vxc;
          BaryonField[ivy][idx] = vyc;
          BaryonField[ivz][idx] = vzc;
          BaryonField[ietot][idx] = etotc;
          BaryonField[iCRD][idx] = crc;
          if (DualEnergyFormalism) {
            BaryonField[ieint][idx] = pc / ((Gamma - 1.0) * rhoc);
          }
          if (HydroMethod == MHD_RK) {
            B2 = bxc * bxc + byc * byc + bzc * bzc;
            BaryonField[ietot][idx] += 0.5 * B2 / rhoc;
            BaryonField[iBx][idx] = bxc;
            BaryonField[iBy][idx] = byc;
            BaryonField[iBz][idx] = bzc;
            BaryonField[iPhi][idx] = 0.0;
          }
        } else {
          // Right region (x > x1): hydro, CR, and optional MHD_RK state.
          BaryonField[iden][idx] = rhor;
          BaryonField[ivx][idx] = vxr;
          BaryonField[ivy][idx] = vyr;
          BaryonField[ivz][idx] = vzr;
          BaryonField[ietot][idx] = etotr;
          BaryonField[iCRD][idx] = crr;
          if (DualEnergyFormalism) {
            BaryonField[ieint][idx] = pr / ((Gamma - 1.0) * rhor);
          }
          if (HydroMethod == MHD_RK) {
            B2 = bxr * bxr + byr * byr + bzr * bzr;
            BaryonField[ietot][idx] += 0.5 * B2 / rhor;
            BaryonField[iBx][idx] = bxr;
            BaryonField[iBy][idx] = byr;
            BaryonField[iBz][idx] = bzr;
            BaryonField[iPhi][idx] = 0.0;
          }
        }
        if (debug && DualEnergyFormalism && j == 0 && k == 0)
          enzo::print("{:f}\t{:f}\t{:f}\n", x, BaryonField[ieint][idx], BaryonField[iCRD][idx]);
      }
    }
  }

  // --------------- FOR DIFFUSION PROBLEM --
  // This sets of a linear ramp

  if (crc == Real(123.4)) {
    int i0, i1, i2;
    i0 = GridDimension[0] / 4;
    i1 = i0 * 2;
    i2 = i0 * 3;

    double mCR = (i2 > i1) ? (crc - crl) / (i2 - i1) : 0.0;

    for (k = 0; k < GridDimension[2]; k++) {
      for (j = 0; j < GridDimension[1]; j++) {
        for (i = 0; i < GridDimension[0]; i++) {
          idx = i + GridDimension[0] * (j + GridDimension[1] * k);
          if (i < i0)
            BaryonField[iCRD][idx] = crl;
          else if (i < i1)
            BaryonField[iCRD][idx] = crl + mCR * (i - i0);
          else if (i < i2)
            BaryonField[iCRD][idx] = crc - mCR * (i - i1);
          else
            BaryonField[iCRD][idx] = crl;
        }
      }
    }
  }  // end if

  /*--- FOR NEW CR DIFFUSION PROBLEM --- */
  // This sets up a Gaussian

  if (crc == Real(567.8) && CRkappa > 0.0) {
    double t0 = 1.0;  // STARTING TIME
    for (k = 0; k < GridDimension[2]; k++) {
      for (j = 0; j < GridDimension[1]; j++) {
        for (i = 0; i < GridDimension[0]; i++) {
          idx = i + GridDimension[0] * (j + GridDimension[1] * k);
          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
          x = x - x0;  // translate gaussian to center
          BaryonField[iCRD][idx] =
              1.0 / sqrt(4.0 * pi * CRkappa * t0) * enzo::exp(-x * x / (4.0 * CRkappa * t0));
        }
      }
    }
  }  // end if

  return SUCCESS;
}
