/***********************************************************************
/
/  GRID CLASS (INITIALIZE MHD 2D TEST)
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
#include "EnzoEOS.h"

int grid::MHD2DTestInitializeGrid(int MHD2DProblemType, int UseColour, Real RampWidth, Real rhol,
                                  Real rhou, Real vxl, Real vxu, Real vyl, Real vyu, Real pl,
                                  Real pu, Real Bxl, Real Bxu, Real Byl, Real Byu,
                                  int SetBaryonFields) {
  /* create fields */

  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_mhd = true;
  schema_opts.mhd_when_use_mhd = true;
  schema_opts.include_phip = true;
  schema_opts.include_sn_colour = (UseColour != 0);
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
  const int iZ = schema.find_or_zero(SNColour);

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  if (SetBaryonFields == 0)
    return SUCCESS;

  AllocateGrids();

  /* transform pressure to total energy */
  Real etotl, etotu, v2, B2;
  v2 = vxl * vxl + vyl * vyl;
  B2 = Bxl * Bxl + Byl * Byl;
  etotl = pl / ((Gamma - 1.0) * rhol) + 0.5 * v2 + 0.5 * B2 / rhol;

  v2 = vxu * vxu + vyu * vyu;
  B2 = Bxu * Bxu + Byu * Byu;
  etotu = pu / ((Gamma - 1.0) * rhou) + 0.5 * v2 + 0.5 * B2 / rhou;

  if (MHD2DProblemType == 0 && !UniformGravity) {
    enzo::print("Rayleigh-Taylor problem must have UniformGravity = 1\n");
    return FAIL;
  }

  int igrid, igrid2, field;
  FLOAT x, y;

  /* MHD2DProblemType == 0: Rayleigh-Taylor problem */

  if (MHD2DProblemType == 0) {
    Real pres, eintl, eintu, h, cs, dpdrho, dpde;
    Real delx = 0.00005;  // range in y over which to apply the ramp
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        /* Compute position */
        igrid = i + j * GridDimension[0];

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        Real ramp, rho;
        ramp = 1. / ((1. + exp(-2 / delx * (y - 0.))));
        rho = rhol + ramp * (rhou - rhol);
        if (y <= 0.) {
          // Rayleigh-Taylor problem, calculate pressure from hydro equilibrium
          Real g = UniformGravityConstant[1];
          pres = pl + g * rhol * (y);
          EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
          // impose mode perturbation
          vyl = .01 * (1.0 + cos(4.0 * M_PI * (x))) * (1.0 + cos(2.0 / 1.5 * M_PI * (y))) * 0.25;
          etotl = eintl + 0.5 * (vxl * vxl + vyl * vyl) + 0.5 * (Bxl * Bxl + Byl * Byl) / rho;

          BaryonField[iden][igrid] = rho;
          BaryonField[ivx][igrid] = vxl;
          BaryonField[ivy][igrid] = vyl;
          BaryonField[ivz][igrid] = 0.0;

          BaryonField[ietot][igrid] = etotl;
          if (DualEnergyFormalism) {
            BaryonField[ieint][igrid] = pl / ((Gamma - 1.0) * rho);
          }
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bxl;
            BaryonField[iBy][igrid] = Byl;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //Here we exploit the symmetry of the problem set up
            //to skip setting the extra dimensions for Bx and By, letting
            //the boundary conditions set the values.  This cannot be done for Bz in 2d
            //so that field is done manually.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxl;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Byl;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
          if (UseColour)
            BaryonField[iZ][igrid] = 1.0;
        } else {  // endif y<0
          /* calculate pressure from hydro equilibrium */
          Real g = UniformGravityConstant[1];
          pres = pl + g * rho * (y);
          EOS(pres, rho, eintu, h, cs, dpdrho, dpde, 0, 1);
          /* impose mode perturbation */
          vyu = 0.01 * (1.0 + cos(4.0 * M_PI * (x))) * (1.0 + cos(2.0 / 1.5 * M_PI * (y))) * 0.25;
          etotu = eintu + 0.5 * (vxu * vxu + vyu * vyu) + 0.5 * (Bxu * Bxu + Byu * Byu) / rho;
          BaryonField[iden][igrid] = rho;
          BaryonField[ivx][igrid] = vxu;
          BaryonField[ivy][igrid] = vyu;
          BaryonField[ivz][igrid] = 0.0;
          BaryonField[ietot][igrid] = etotu;
          if (DualEnergyFormalism) {
            BaryonField[ieint][igrid] = pu / ((Gamma - 1.0) * rho);
          }
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bxu;
            BaryonField[iBy][igrid] = Byu;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //regarding the extra zones, see the comment above.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxu;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Byu;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
          if (UseColour)
            BaryonField[iZ][igrid] = tiny_number;
        }
      }  // endfor i
    }  // endfor j
  }  // if MHD2DProblemType == 0

  /* MHD2DProblemType = 1: MHD rotor 
   Reference: G. Toth, J. Comput. Phys. 161 (2000) 605. */

  if (MHD2DProblemType == 1) {
    FLOAT r;
    FLOAT r0 = 0.1, r1 = 0.115;
    Real eint, h, cs, dpdrho, dpde, etot;
    //  float rho0 = 10.0, rho1 = 1.0, pres = 1.0, v0 = 2.0, Bx0 = 5.;
    Real rho0 = 10.0, rho1 = 1.0, pres = 1.0, v0 = 2.0, Bx0 = 5. / sqrt(4. * M_PI);

    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        igrid = i + j * GridDimension[0];

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        r = sqrt(pow(x - 0.5, 2) + pow(y - 0.5, 2));

        if (r < r0) {
          BaryonField[iden][igrid] = rho0;
          BaryonField[ivx][igrid] = -v0 * (y - 0.5) / r0;
          BaryonField[ivy][igrid] = v0 * (x - 0.5) / r0;
          BaryonField[ivz][igrid] = 0.0;
          EOS(pres, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          etot = eint + 0.5 * (pow(BaryonField[ivx][igrid], 2) + pow(BaryonField[ivy][igrid], 2)) +
                 0.5 * Bx0 * Bx0 / rho0;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism) {
            BaryonField[ieint][igrid] = eint;
          }
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bx0;
            BaryonField[iBy][igrid] = 0.0;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //See the comment at the top regarding extra dimensions.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxl;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Byl;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
          if (UseColour)
            BaryonField[iZ][igrid] = 1.0;

        } else if (r < r1) {
          /* Toth's "Taper" function */
          FLOAT f = (r1 - r) / (r1 - r0);

          BaryonField[iden][igrid] = 1.0 + 9.0 * f;
          BaryonField[ivx][igrid] = -f * v0 * (y - 0.5) / r;
          BaryonField[ivy][igrid] = f * v0 * (x - 0.5) / r;
          BaryonField[ivz][igrid] = 0.0;
          EOS(pres, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          etot = eint + 0.5 * (pow(BaryonField[ivx][igrid], 2) + pow(BaryonField[ivy][igrid], 2)) +
                 0.5 * Bx0 * Bx0 / (1.0 + 9.0 * f);
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism) {
            BaryonField[ieint][igrid] = eint;
          }
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bx0;
            BaryonField[iBy][igrid] = 0.0;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //regarding the extra zones, see the comment above.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxl;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0.0;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0.0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
          if (UseColour)
            BaryonField[iZ][igrid] = tiny_number;

        } else {
          BaryonField[iden][igrid] = rho1;
          BaryonField[ivx][igrid] = 0.0;
          BaryonField[ivy][igrid] = 0.0;
          BaryonField[ivz][igrid] = 0.0;
          EOS(pres, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          etot = eint + 0.5 * Bx0 * Bx0 / rho1;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism) {
            BaryonField[ieint][igrid] = eint;
          }
          BaryonField[iBx][igrid] = Bx0;
          BaryonField[iBy][igrid] = 0.0;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
          if (UseColour)
            BaryonField[iZ][igrid] = tiny_number;
        }
      }
    }
  }

  /* MHD2DProblemType = 2: MHD blast wave
   Reference: T. A. Gardiner & J. M. Stone, J. Comput. Phys. 205 (2005) 509. */

  if (MHD2DProblemType == 2) {
    FLOAT r;
    Real eint, h, cs, dpdrho, dpde, etot;
    /*
    FLOAT r0 = 0.1;
    float rho0 = 1.0, pres0 = 10.0, pres1 = 1.0, Bx0 = 1.0/sqrt(2), By0 = 1.0/sqrt(2);
    */
    FLOAT r0 = 0.125;
    Real rho0 = 1.0, pres0 = 100.0, pres1 = 1.0, Bx0 = 10.0 / sqrt(2), By0 = 10.0 / sqrt(2);

    if (!enzo::hydro::is_mhd(HydroMethod)) {
      Bx0 = By0 = 0.;
    }

    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        igrid = i + j * GridDimension[0];

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        r = sqrt(pow(x, 2) + pow(y, 2));

        BaryonField[iden][igrid] = rho0;
        BaryonField[ivx][igrid] = 0.0;
        BaryonField[ivy][igrid] = 0.0;
        BaryonField[ivz][igrid] = 0.0;
        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bx0;
          BaryonField[iBy][igrid] = By0;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxu;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byu;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
        if (r < r0) {
          EOS(pres0, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          etot = eint + 0.5 * (Bx0 * Bx0 + By0 * By0) / rho0;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
          if (UseColour)
            BaryonField[iZ][igrid] = 1.0;

        } else {
          EOS(pres1, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          etot = eint + 0.5 * (Bx0 * Bx0 + By0 * By0) / rho0;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
          if (UseColour)
            BaryonField[iZ][igrid] = tiny_number;
        }
      }
    }
  }

  /* MHD2DProblemType = 3: MHD Kelvin-Helmholtz instability.
   Reference: T. A. Gardiner & J. M. Stone, J. Comput. Phys. 205 (2005) 509. */

  if (MHD2DProblemType == 3) {
    Real eint, h, cs, dpdrho, dpde, etot;
    Real rho0 = 2.0, pres = 2.5, rho1 = 1.0, vx0 = 0.5, vx1 = -0.5, Bx = 0.5;

    srand(1564);

    Real eps1, eps2;
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        igrid = i + j * GridDimension[0];

        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

        eps1 = rand();
        eps1 /= RAND_MAX;
        eps1 *= 0.01;
        eps2 = rand();
        eps2 /= RAND_MAX;
        eps2 *= 0.01;

        if (y <= 0.75 && y >= 0.25) {
          BaryonField[iden][igrid] = rho0;
          BaryonField[ivx][igrid] = vx0 + eps1;
          BaryonField[ivy][igrid] = eps2;
          BaryonField[ivz][igrid] = 0.0;
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bx;
            BaryonField[iBy][igrid] = 0.0;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //regarding the extra zones, see the comment above.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxl;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Byl;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
          EOS(pres, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          etot = eint + 0.5 * vx0 * vx0 + 0.5 * (Bx * Bx) / rho0;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
          if (UseColour)
            BaryonField[iZ][igrid] = 1.0;
        } else {
          BaryonField[iden][igrid] = rho1;
          BaryonField[ivx][igrid] = vx1 + eps1;
          BaryonField[ivy][igrid] = eps2;
          BaryonField[ivz][igrid] = 0.0;
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bx;
            BaryonField[iBy][igrid] = 0.0;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //regarding the extra zones, see the comment above.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxl;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0.0;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0.0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
          EOS(pres, rho1, eint, h, cs, dpdrho, dpde, 0, 1);
          etot = eint + 0.5 * vx1 * vx1 + 0.5 * (Bx * Bx) / rho1;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
          if (UseColour)
            BaryonField[iZ][igrid] = tiny_number;
        }
      }
    }
  }

  /* MHD2DProblemType = 4: MHD Kelvin-Helmholtz instability for the 
     cold/warm ISM interface. */

  if (MHD2DProblemType == 4) {
    Real DensityUnits = enzo::phys::mh;
    Real LengthUnits = 10.0 * enzo::phys::pc_cm;
    Real TimeUnits = 1.0 / sqrt(enzo::phys::GravConst * DensityUnits);
    Real VelocityUnits = LengthUnits / TimeUnits;

    Real eint, h, cs, dpdrho, dpde, etot;

    Real rho0 = 100.0 * enzo::phys::mh / DensityUnits, rho1 = enzo::phys::mh / DensityUnits,
         cs0 = enzo::phys::km_cm / VelocityUnits, cs1 = 1e6 / VelocityUnits, vx0 = 0,
         vx1 = 1e6 / VelocityUnits, Bx = 0.0;
    Real pres0 = rho0 * cs0 * cs0, pres1 = rho1 * cs1 * cs1;

    srand(1564);

    Real eps1, eps2;
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        igrid = i + j * GridDimension[0];

        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

        eps1 = rand();
        eps1 /= RAND_MAX;
        eps1 *= 0.01;
        eps2 = rand();
        eps2 /= RAND_MAX;
        eps2 *= 0.01;

        if (y >= 0.5) {
          BaryonField[iden][igrid] = rho0;
          BaryonField[ivx][igrid] = vx0 + eps1;
          BaryonField[ivy][igrid] = eps2;
          BaryonField[ivz][igrid] = 0.0;
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bx;
            BaryonField[iBy][igrid] = 0.0;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //regarding the extra zones, see the comment above.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxl;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Byl;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0.0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
          EOS(pres0, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          etot = eint + 0.5 * vx0 * vx0 + 0.5 * (Bx * Bx) / rho0;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
        } else {
          BaryonField[iden][igrid] = rho1;
          BaryonField[ivx][igrid] = vx1 + eps1;
          BaryonField[ivy][igrid] = eps2;
          BaryonField[ivz][igrid] = 0.0;
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bx;
            BaryonField[iBy][igrid] = 0.0;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //regarding the extra zones, see the comment above.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxl;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0.0;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0.0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
          EOS(pres1, rho1, eint, h, cs, dpdrho, dpde, 0, 1);
          etot = eint + 0.5 * vx1 * vx1 + 0.5 * (Bx * Bx) / rho1;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
        }
      }
    }
  }

  /* MHD2DProblemType = 5: 
   *   Shock-vortex interaction. 
   *   Reference: Rault, Chiavassa & Donat, 2003, J. Scientific Computing, 19, 1.
   */

  if (MHD2DProblemType == 5) {
    Real rho0 = 1.0, cs = 1.0, eint, etot;
    Real p0 = rho0 * cs * cs;
    Real eint0 = p0 / ((Gamma - 1.0) * rho0);
    eint = eint0;
    Real Bx = 0.0;

    FLOAT b = 0.175, a = 0.075;
    //FLOAT b = 0, a = 0;

    /* parameters for the composite vortex tube */
    Real Mv = 1.7;
    Real a2 = a * a, b2 = b * b;
    Real c2 = rho0 * pow(b, 2.0 * Mv * Mv * a2 * b2 / pow(a2 - b2, 2));
    Real c1 = c2 * exp(-0.5 * Mv * Mv + Mv * Mv * a2 / pow(a2 - b2, 2) *
                                            (0.5 * a2 - 2.0 * b2 * log(a) - 0.5 * b2 * b2 / a2));
    //float c1 = rho0*exp(-0.5*Mv*Mv);

    /* parameters for the shock */
    Real Ms = 2;
    Real rho1 = rho0 / ((Gamma - 1.0) / (Gamma + 1.0) + 2.0 / ((Gamma + 1.0) * Ms * Ms));
    Real v1 = cs * sqrt((2.0 + (Gamma - 1.0) * Ms * Ms) / (2.0 * Gamma * Ms * Ms - Gamma + 1));
    Real v0 = Ms * cs;

    FLOAT x, y, r, xc = 0.2, yc = 0.5, xs = 0.4;
    int igrid;
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        igrid = i + j * GridDimension[0];

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

        r = sqrt(pow(x - xc, 2) + pow(y - yc, 2));

        Real sintheta = (y - yc) / r;
        Real costheta = (x - xc) / r;

        if (r > b && x < xs) {
          BaryonField[iden][igrid] = rho0;
          BaryonField[ivx][igrid] = v0;
          BaryonField[ivy][igrid] = 0.0;
          BaryonField[ivz][igrid] = 0.0;
          etot = eint0 + 0.5 * v0 * v0;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
          if (enzo::hydro::is_mhd(HydroMethod))
            BaryonField[ietot][igrid] += 0.5 * (Bx * Bx) / rho0;
        }

        if (r > b && x > xs) {
          BaryonField[iden][igrid] = rho1;
          BaryonField[ivx][igrid] = v1;
          BaryonField[ivy][igrid] = 0.0;
          BaryonField[ivz][igrid] = 0.0;
          etot = eint0 + 0.5 * v1 * v1;
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
          if (enzo::hydro::is_mhd(HydroMethod))
            BaryonField[ietot][igrid] += 0.5 * (Bx * Bx) / rho0;
        }

        if (r <= b && r >= a) {
          BaryonField[iden][igrid] =
              c2 * exp(Mv * Mv * a2 / pow(a2 - b2, 2) *
                       (0.5 * r * r - 2.0 * b2 * log(r) - 0.5 * b2 * b2 / (r * r)));
          Real vth = Mv * cs * a / (a2 - b2) * (r - b2 / r);
          BaryonField[ivx][igrid] = -vth * sintheta + v0;
          BaryonField[ivy][igrid] = vth * costheta;
          BaryonField[ivz][igrid] = 0.0;
          etot =
              eint0 + 0.5 * pow(BaryonField[ivx][igrid], 2) + 0.5 * pow(BaryonField[ivy][igrid], 2);
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
          if (enzo::hydro::is_mhd(HydroMethod))
            BaryonField[ietot][igrid] += 0.5 * (Bx * Bx) / BaryonField[iden][igrid];
        }
        if (r < a) {
          BaryonField[iden][igrid] = c1 * exp(0.5 * Mv * Mv * r * r / a2);
          Real vth = Mv * cs * r / a;
          BaryonField[ivx][igrid] = -vth * sintheta + v0;
          BaryonField[ivy][igrid] = vth * costheta;
          BaryonField[ivz][igrid] = 0.0;
          etot =
              eint0 + 0.5 * pow(BaryonField[ivx][igrid], 2) + 0.5 * pow(BaryonField[ivy][igrid], 2);
          BaryonField[ietot][igrid] = etot;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
          if (enzo::hydro::is_mhd(HydroMethod))
            BaryonField[ietot][igrid] += 0.5 * (Bx * Bx) / BaryonField[iden][igrid];
        }

        /*if (x < 0.05) {
	  BaryonField[iden][igrid] = rho1;
	  BaryonField[ivx ][igrid] = v1;
          BaryonField[ivy ][igrid] = 0.0;
          BaryonField[ivz ][igrid] = 0.0;
	  BaryonField[ietot][igrid] += 0.5*v1*v1;
	  if (HydroMethod == MHD_RK) {
	    BaryonField[ietot][igrid] -= 0.5*(Bx*Bx)/rho0;
	    BaryonField[ietot][igrid] += 0.5*(Bx*Bx)/rho1;
	  }
	  }*/

        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bx;
          BaryonField[iBy][igrid] = 0.0;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxl;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byl;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0.0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
      }
    }
  }

  /* MHD2DProblemType 6: Sedov-Taylor Blast Wave 
   * Reference: Fryxell et al, 2000, ApJS, 131, 273
   * (I don't think this could be used in 2D test - comments by Ji-hoon Kim, Apr.2010)
   */

  if (MHD2DProblemType == 6) {
    Real E0 = 1.0;
    const FLOAT r0 = 0.06;
    Real P0 = 3.0 * (Gamma - 1.0) * E0 / (4.0 * M_PI * pow(r0, 3));
    Real rho0 = 1.0;
    Real P1 = 1e-5;
    Real eint, h, cs, dpdrho, dpde;

    for (int j = 0; j < GridDimension[1]; j++) {
      FLOAT y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - 0.5;
      for (int i = 0; i < GridDimension[0]; i++) {
        int igrid = i + j * GridDimension[0];
        FLOAT x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - 0.5;
        FLOAT r = sqrt(x * x + y * y);

        if (r <= r0) {
          BaryonField[iden][igrid] = rho0;
          BaryonField[ivx][igrid] = 0.0;
          BaryonField[ivy][igrid] = 0.0;
          BaryonField[ivz][igrid] = 0.0;
          EOS(P0, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          BaryonField[ietot][igrid] = eint;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
        } else {
          BaryonField[iden][igrid] = rho0;
          BaryonField[ivx][igrid] = 0.0;
          BaryonField[ivy][igrid] = 0.0;
          BaryonField[ivz][igrid] = 0.0;
          EOS(P1, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          BaryonField[ietot][igrid] = eint;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
        }

        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bxl;
          BaryonField[iBy][igrid] = Byl;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
          BaryonField[ietot][igrid] += 0.5 * (Bxl * Bxl + Byl * Byl) / BaryonField[iden][igrid];
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxl;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byl;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
      }
    }
  }

  /* MHD2DProblemType 7: Cylindrical Sedov-Taylor Blast Wave 
   * Reference: Fryxell et al, 2000, ApJS, 131, 273
   * (I don't think this could be used in 2D test - comments by
   *  Ji-hoon Kim, Apr.2010)
   * (Some parameters fixed - comments by Ji-hoon Kim, Jul.2010)
   */

  if (MHD2DProblemType == 7) {
    Real E0 = 1.0;
    const FLOAT r0 = 0.02;
    //    const FLOAT r0 = 0.1;
    Real P0 = 3.0 * (Gamma - 1.0) * E0 / (3.0 * M_PI * pow(r0, 2));
    Real rho0 = 1.0;
    Real P1 = 1e-5;
    Real eint, h, cs, dpdrho, dpde;

    for (int j = 0; j < GridDimension[1]; j++) {
      FLOAT y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - 0.5;
      for (int i = 0; i < GridDimension[0]; i++) {
        int igrid = i + j * GridDimension[0];
        FLOAT x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - 0.5;
        FLOAT r = sqrt(x * x + y * y);

        if (r <= r0) {
          BaryonField[iden][igrid] = rho0;
          BaryonField[ivx][igrid] = 0.0;
          BaryonField[ivy][igrid] = 0.0;
          BaryonField[ivz][igrid] = 0.0;
          EOS(P0, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          BaryonField[ietot][igrid] = eint;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
        } else {
          BaryonField[iden][igrid] = rho0;
          BaryonField[ivx][igrid] = 0.0;
          BaryonField[ivy][igrid] = 0.0;
          BaryonField[ivz][igrid] = 0.0;
          EOS(P1, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          BaryonField[ietot][igrid] = eint;
          if (DualEnergyFormalism)
            BaryonField[ieint][igrid] = eint;
        }

        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bxl;
          BaryonField[iBy][igrid] = Byl;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxl;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byl;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
      }
    }
  }

  /* Standing shock like in MHD2SProblemtype 5 but with small density perturbation
     upstream from the shock to look at odd-even coupling. */

  if (MHD2DProblemType == 8) {
    Real rho0 = 1.0, cs = 1.0, eint0, eint1, etot;
    Real p0 = rho0 * cs * cs;
    Real Bx = Bxl;

    /* parameters for the shock */
    Real Ms = 2;
    Real rho1 = rho0 / (1 - 2 / (Gamma + 1) * (1 - 1 / Ms / Ms));
    Real v1 = cs * sqrt((2.0 + (Gamma - 1.0) * Ms * Ms) / (2.0 * Gamma * Ms * Ms - Gamma + 1));
    Real v0 = Ms * cs;
    eint0 = p0 / ((Gamma - 1.0) * rho0);
    eint1 = eint0;  // isothermal so same specific energy

    FLOAT x, y, xs = 0.6, delx = 0.001;
    int igrid;

    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        igrid = i + j * GridDimension[0];

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bx;
          BaryonField[iBy][igrid] = 0.0;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxl;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0.0;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0.0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }

        Real ramp = 1. / ((1. + exp(-2 / delx * (x - xs))));
        BaryonField[iden][igrid] = rho0 + ramp * (rho1 - rho0);
        BaryonField[ivx][igrid] = v0 + ramp * (v1 - v0);
        BaryonField[ivy][igrid] = 0.0;
        BaryonField[ivz][igrid] = 0.0;
        etot = eint0 + 0.5 * pow(v0 + ramp * (v1 - v0), 2);
        BaryonField[ietot][igrid] = etot;
        if (DualEnergyFormalism)
          BaryonField[ieint][igrid] = eint0 + ramp * (eint1 - eint0);
        if (enzo::hydro::is_mhd(HydroMethod))
          BaryonField[ietot][igrid] += 0.5 * (Bx * Bx) / BaryonField[iden][igrid];

        // perturb ahead of shock
        if ((y > .45) && (y < .55) && (x < 0.9 * xs) && (x > 0.8 * xs))
          BaryonField[iden][igrid] += 1e-4 * rho0;
      }
    }
  }

  /* Kelvin Helmholtz Problem as in Robertson, Kravstov, Gnedin & Abel */
  if (MHD2DProblemType == 9) {
    FLOAT x, y;
    Real omega = vyu;  // reusing UpperVelocityY as perturbation amplitude

    Real ramp, eint;
    Real delx = 0.05;  // range in y over which to apply the ramp

    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        igrid = i + j * GridDimension[0];

        /* Compute position */

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

        ramp = 1. / ((1. + exp(-2 / delx * (y - 0.25))) * (1. + exp(-2 / delx * (0.75 - y))));
        BaryonField[iden][igrid] = rhou + ramp * (rhol - rhou);
        BaryonField[ivx][igrid] = vxu + ramp * (vxl - vxu);
        BaryonField[ivy][igrid] = 0.0;
        BaryonField[ivz][igrid] = 0.0;

        // y-velocity perturbation:
        BaryonField[ivy][igrid] += omega * sin(2. * M_PI * x);

        eint = (pu + ramp * (pl - pu)) / ((Gamma - 1.0) * BaryonField[iden][igrid]);
        BaryonField[ietot][igrid] =
            eint + 0.5 * (pow(BaryonField[ivx][igrid], 2) + pow(BaryonField[ivy][igrid], 2) +
                          pow(BaryonField[ivz][igrid], 2));
        if (DualEnergyFormalism) {
          BaryonField[ieint][igrid] = eint;
        }
        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bxu + ramp * (Bxl - Bxu);
          BaryonField[iBy][igrid] = Byu + ramp * (Byl - Byu);
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxu + ramp * (Bxl - Bxu);
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byu + ramp * (Byl - Byu);
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
      }
    }
  }  // endif MHD2DProblemType == 9

  /* MHD2DProblemType == 10: Modified Rayleigh-Taylor problem */
  /* Domain goes from 0 0.1 to 0.5 0.9 */
  if (MHD2DProblemType == 10) {
    Real pres, eintl, eintu, h, cs, dpdrho, dpde;
    Real delx = 0.05;  // range in y over which to apply the ramp
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        /* Compute position */
        igrid = i + j * GridDimension[0];

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        Real ramp, rho;
        ramp = 1. / ((1. + exp(-2 / delx * (y - 0.5))));
        rho = rhol + ramp * (rhou - rhol);
        if (y <= 0.5) {
          // Rayleigh-Taylor problem, calculate pressure from hydro equilibrium
          Real g = UniformGravityConstant[1];
          pres = pl + g * rho * (y - 0.5);
          EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
          // impose mode perturbation
          vyl = 0.7 * (1.0 + cos(4.0 * M_PI * (x + .25))) *
                (1.0 + cos(2.0 / .8 * M_PI * (y - 0.5))) * 0.25;
          etotl = eintl + 0.5 * (vxl * vxl + vyl * vyl) + 0.5 * (Bxl * Bxl + Byl * Byl) / rho;

          BaryonField[iden][igrid] = rho;
          BaryonField[ivx][igrid] = vxl;
          BaryonField[ivy][igrid] = vyl;
          BaryonField[ivz][igrid] = 0.0;

          BaryonField[ietot][igrid] = etotl;
          if (DualEnergyFormalism) {
            BaryonField[ieint][igrid] = pl / ((Gamma - 1.0) * rho);
          }
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bxl;
            BaryonField[iBy][igrid] = Byl;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //regarding the extra zones, see the comment above.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxl;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Byl;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
        } else {  // endif y<0
          /* calculate pressure from hydro equilibrium */
          Real g = UniformGravityConstant[1];
          pres = pl + g * rho * (y - 0.5);
          EOS(pres, rho, eintu, h, cs, dpdrho, dpde, 0, 1);
          /* impose mode perturbation */
          vyu = 0.7 * (1.0 + cos(4.0 * M_PI * (x + .25))) *
                (1.0 + cos(2.0 / .8 * M_PI * (y - 0.5))) * 0.25;
          etotu = eintu + 0.5 * (vxu * vxu + vyu * vyu) + 0.5 * (Bxu * Bxu + Byu * Byu) / rho;
          BaryonField[iden][igrid] = rho;
          BaryonField[ivx][igrid] = vxu;
          BaryonField[ivy][igrid] = vyu;
          BaryonField[ivz][igrid] = 0.0;
          BaryonField[ietot][igrid] = etotu;
          if (DualEnergyFormalism) {
            BaryonField[ieint][igrid] = pu / ((Gamma - 1.0) * rho);
          }
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bxu;
            BaryonField[iBy][igrid] = Byu;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod)) {
            //regarding the extra zones, see the comment above.
            field = 0;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Bxl;
            field = 1;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = Byl;
            field = 2;
            igrid2 = i + MagneticDims[field][0] * j;
            MagneticField[field][igrid2] = 0;
            igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
            MagneticField[field][igrid2] = 0;
          }
        }
      }  // endfor i
    }  // endfor j
  }  // if MHD2DProblemType == 10

  /* MHD2DProblemType == 11: Uniform density with a sinusoidal shear velocity */
  /* Domain goes from 0 0 to 1 1 */
  // Absolutely nothing happens inthis test case. Compare to SPH ...
  if (MHD2DProblemType == 11) {
    Real pres, eintl, h, cs, dpdrho, dpde;

    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        /* Compute position */
        igrid = i + j * GridDimension[0];

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        Real rho;
        rho = 1.;
        pres = rho / Gamma;  // sound speed = 1
        EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
        // impose mode perturbation
        vxl = 0.5 * cos(2.0 * M_PI * y);
        vyl = 0.;
        etotl = eintl + 0.5 * (vxl * vxl + vyl * vyl) + 0.5 * (Bxl * Bxl + Byl * Byl) / rho;
        BaryonField[iden][igrid] = rho;
        BaryonField[ivx][igrid] = vxl;
        BaryonField[ivy][igrid] = vyl;
        BaryonField[ivz][igrid] = 0.0;

        BaryonField[ietot][igrid] = etotl;
        if (DualEnergyFormalism) {
          BaryonField[ieint][igrid] = pl / ((Gamma - 1.0) * rho);
        }
        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bxl;
          BaryonField[iBy][igrid] = Byl;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxl;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byl;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
      }  // endfor i
    }  // endfor j
  }  // if MHD2DProblemType == 11

  /* MHD2DProblemType == 12: Uniform density with two spherical central
   overpressured regions launching sound waves. Periodic boundaries. */
  /* Domain goes from 0 0 to 1 1 */
  if (MHD2DProblemType == 12) {
    Real pres, eintl, h, cs, dpdrho, dpde;
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        /* Compute position */
        igrid = i + j * GridDimension[0];

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

        Real rho, ramp, rad, r0 = 0.05, P0;
        rad = sqrt(pow(y - 0.5, 2) + pow(x - 0.3, 2));
        ramp = 1. / ((1. + exp((-2 * (rad - r0) / RampWidth))));
        rad = sqrt(pow(y - 0.5, 2) + pow(x - 0.7, 2));
        ramp *= 1. / ((1. + exp((-2 * (rad - r0) / RampWidth))));
        rho = 1.;
        // reused pu below as a fractional perturbation keeping sound speed =1
        // everywhere but the central perturbations
        P0 = rho / Gamma;  // sound speed = 1
        pres = pu * P0 + ramp * (P0 - pu * P0);
        EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
        // impose mode perturbation
        vxl = 0.5 * cos(2.0 * M_PI * y);
        vyl = 0.;
        etotl = eintl + 0.5 * (vxl * vxl + vyl * vyl) + 0.5 * (Bxl * Bxl + Byl * Byl) / rho;
        BaryonField[iden][igrid] = rho;
        BaryonField[ivx][igrid] = vxl;
        BaryonField[ivy][igrid] = vyl;
        BaryonField[ivz][igrid] = 0.0;

        BaryonField[ietot][igrid] = etotl;
        if (DualEnergyFormalism) {
          BaryonField[ieint][igrid] = pl / ((Gamma - 1.0) * rho);
        }
        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bxl;
          BaryonField[iBy][igrid] = Byl;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxl;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byl;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
      }  // endfor i
    }  // endfor j
  }  // if MHD2DProblemType == 12

  /* MHD2DProblemType == 13: A Blob Test (not finished yet) */
  /* Spherical Cloud gets overrun by Mach 10 shock */
  /* Domain goes from 0 0 to 2 1 */
  if (MHD2DProblemType == 13) {
    Real pres, eintl, h, cs, dpdrho, dpde, ramp;

    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        /* Compute position */
        igrid = i + j * GridDimension[0];

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        Real rho, rad, r0 = 0.075, vx, vy;
        rad = sqrt(pow(y - 0.5, 2) + pow(x - 0.5, 2));
        ramp = 1. / ((1. + exp((-2 * (rad - r0) / RampWidth))));
        rho = rhol + ramp * (rhou - rhol);
        pres = rhol / Gamma;  // sound speed = 1 in medium
        EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
        // impose mode perturbation
        vx = vxl + ramp * (vxu - vxl);
        vy = vyl * (x - 0.5);
        etotl = eintl + 0.5 * (vx * vx + vy * vy) + 0.5 * (Bxl * Bxl + Byl * Byl) / rho;
        BaryonField[iden][igrid] = rho;
        BaryonField[ivx][igrid] = vx;
        BaryonField[ivy][igrid] = vy;
        BaryonField[ivz][igrid] = 0.0;

        BaryonField[ietot][igrid] = etotl;
        if (DualEnergyFormalism) {
          BaryonField[ieint][igrid] = pres / ((Gamma - 1.0) * rho);
        }
        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bxl;
          BaryonField[iBy][igrid] = Byl;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxl;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byl;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
      }  // endfor i
    }  // endfor j
  }  // if MHD2DProblemType == 13

  /* Wengen 2 test */
  /* Tom Abel Sept 2010 */

  if (MHD2DProblemType == 14) {
    Real pres, eintl, h, cs, dpdrho, dpde, ramp, bx, by;

    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        /* Compute position */
        igrid = i + j * GridDimension[0];
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        ramp = 1. / (1. + exp(-2 / RampWidth * (y - 0.5)));
        Real rho, vx, vy, f;
        rho = rhol + ramp * (rhou - rhol);

        pres = (EOSType > 0) ? IsothermalSoundSpeed * IsothermalSoundSpeed * rho
                             :  // isothermal sound speed = 0.112611
                   IsothermalSoundSpeed * IsothermalSoundSpeed * rho;
        EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
        // impose mode perturbation
        //	f = cos(2.*M_PI*x*10.)*exp(-fabs(y-0.5)*10.);
        f = cos(2. * M_PI * x * 10.) * exp(-fabs(y - 0.5) * 10.) * cos(2. * M_PI * x * 3);
        vx = f * (vxl + ramp * (vxu - vxl));
        vy = vyl + ramp * (vyu - vyl);
        bx = (Bxl + ramp * (Bxu - Bxl));
        by = (Byl + ramp * (Byu - Byl));
        etotl = eintl + 0.5 * (vx * vx + vy * vy) + 0.5 * (bx * bx + by * by) / rho;
        BaryonField[iden][igrid] = rho;
        BaryonField[ivx][igrid] = vx;
        BaryonField[ivy][igrid] = vy;
        BaryonField[ivz][igrid] = 0.0;

        BaryonField[ietot][igrid] = etotl;
        if (DualEnergyFormalism) {
          BaryonField[ieint][igrid] = pres / ((Gamma - 1.0) * rho);
        }
        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = bx;
          BaryonField[iBy][igrid] = by;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxl;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byl;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
      }  // endfor i
    }  // endfor j
  }  // if MHD2DProblemType == 14

  /* Tom Abel June 2011 */
  /* Simple Sinusoidal B field */

  if (MHD2DProblemType == 15) {
    Real pres, eintl, h, cs, dpdrho, dpde, bx, by;

    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        /* Compute position */
        igrid = i + j * GridDimension[0];
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        Real rho, vx, vy, f;
        rho = rhol;

        pres = (EOSType > 0) ? IsothermalSoundSpeed * IsothermalSoundSpeed * rho
                             :   // isothermal sound speed = 0.112611
                   rho / Gamma;  // for ideal equation of state set sounds speed = 1
        EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
        // impose mode perturbation
        f = (cos(2. * M_PI * x) + 1.);

        vx = 0.;
        vy = 0.;
        bx = Bxl * f;
        by = Byl * f;

        etotl = eintl + 0.5 * (vx * vx + vy * vy) + 0.5 * (bx * bx + by * by) / rho;

        BaryonField[iden][igrid] = rho;
        BaryonField[ivx][igrid] = vx;
        BaryonField[ivy][igrid] = vy;
        BaryonField[ivz][igrid] = 0.0;

        BaryonField[ietot][igrid] = etotl;
        if (DualEnergyFormalism) {
          BaryonField[ieint][igrid] = pres / ((Gamma - 1.0) * rho);
        }
        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = bx;
          BaryonField[iBy][igrid] = by;
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          //regarding the extra zones, see the comment above.
          field = 0;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Bxl;
          field = 1;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = Byl;
          field = 2;
          igrid2 = i + MagneticDims[field][0] * j;
          MagneticField[field][igrid2] = 0;
          igrid2 = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * 1);
          MagneticField[field][igrid2] = 0;
        }
      }  // endfor i
    }  // endfor j
  }  // if MHD2DProblemType == 15
  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    CenterMagneticField();
  }

  /* Kelvin Helmholtz Problem as in D. Lecoanet et al. 2015 */
  // rhol = rho_0
  // rhou = delta rho
  // vxl = u_flow
  // vyl = A
  // RampWidth = a

  if (MHD2DProblemType == 16) {
    FLOAT x, y;
    Real y1 = 0.5;
    Real y2 = 1.5;
    Real eint;
    Real a = RampWidth;
    Real sigma2 = 0.2 * 0.2;
    Real dpde, dpdrho, h, cs;
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        igrid = i + j * GridDimension[0];

        /* Compute position */

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

        Real rhoramp = 0.5 * (tanh((y - y1) / a) - tanh((y - y2) / a));
        Real rho = rhol + rhoramp * (rhou / rhol - 1.);
        BaryonField[iden][igrid] = rho;
        BaryonField[ivx][igrid] = vxl * (2. * rhoramp - 1);
        BaryonField[ivy][igrid] =
            vyl * sin(2. * M_PI * x) *
            (exp(-(y - y1) * (y - y1) / sigma2) + exp(-(y - y2) * (y - y2) / sigma2));
        BaryonField[ivz][igrid] = 0.0;

        Real P0 = 10;
        Real eint0 = 0.;
        EOS(P0, rho, eint0, h, cs, dpdrho, dpde, 0, 1);

        eint = eint0;
        BaryonField[ietot][igrid] =
            eint + 0.5 * (pow(BaryonField[ivx][igrid], 2) + pow(BaryonField[ivy][igrid], 2) +
                          pow(BaryonField[ivz][igrid], 2));
        if (DualEnergyFormalism) {
          BaryonField[ieint][igrid] = eint;
        }
        if (HydroMethod == MHD_RK) {
          BaryonField[iBx][igrid] = Bxu + rhoramp * (Bxl - Bxu);
          BaryonField[iBy][igrid] = Byu + rhoramp * (Byl - Byu);
          BaryonField[iBz][igrid] = 0.0;
          BaryonField[iPhi][igrid] = 0.0;
        }
        if (UseColour)
          BaryonField[iZ][igrid] = 1. - rhoramp;
      }
    }
  }  // endif MHD2DProblemType == 16

  return SUCCESS;
}
