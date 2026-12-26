/***********************************************************************
/
/  INITIALIZE A SHEARING BOX TEST ON A GRID
/
/  written by: Fen Zhao
/  date:       June, 2009
/  modified1:
/
/  PURPOSE:
/    Set up exither an advecting sphere or the standard shearing box simluation
/
/  RETURNS: SUCCESS or FAIL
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
#include "EnzoProblemInitHelpers.h"
#include "CosmologyParameters.h"
#include "EnzoEOS.h"
#include "phys_constants.h"

double Gaussian(double cs);

/*
 * Purpose: Initializes a 3D or 2D local shearing-box hydrodynamic or MHD grid
 * for advected overdensities, shear modes, shearing waves, or epicycles.
 *
 * Governing physics & references: Adds the linear azimuthal shear profile
 * v_shearing -= q * Omega * x_boundary onto problem-specific perturbations:
 * 0 = two-tier central overdensity, 1 = sinusoidal shear waves, 2 = linear
 * density gradient, 3 = Balbus & Hawley (2006, ApJ 652, 1020) 3D shearing
 * wave, 4 = uniform epicyclic oscillation. Magnetic fields along
 * ShearingOtherDirection are scaled by sqrt(8*pi*P / ThermalMagneticRatio).
 *
 * Algorithm steps:
 *   Step 1: Register shearing-box fields, check grid ownership, map MHD
 *           axis indices, allocate grids, and compute unit conversions.
 *   Step 2: Loop over cells to set density and perturbation velocities for
 *           ShearingBoxProblemType 0-4.
 *   Step 3: Evaluate thermal energy via EOS (or Gamma - 1), add background
 *           shear, initialize MHD B-field if active, and store TotalEnergy.
 *
 * Residency & invariants: Registers fields on all ranks via ApplyFieldSchema
 * before returning early when ProcessorNumber != MyProcessorNumber.
 */
int grid::ShearingBoxInitializeGrid(Real ThermalMagneticRatio, Real fraction, Real ShearingGeometry,
                                    int InitialMagneticFieldConfiguration) {
  // Step 1: Register shearing-box fields and map optional MHD components.
  const enzo::init::FieldSchema schema = enzo::init::BuildShearingBox3DFieldSchema();
  this->ApplyFieldSchema(schema);
  int iden = schema.find_or_zero(Density);
  int ivx = schema.find_or_zero(Velocity1);
  int ivy = schema.find_or_zero(Velocity2);
  int ivz = schema.find_or_zero(Velocity3);
  int ietot = schema.find_or_zero(TotalEnergy);
  [[maybe_unused]] int ieint = 0, iBx = 0, iBy = 0, iBz = 0;
  if (DualEnergyFormalism) {
    ieint = schema.find_or_zero(InternalEnergy);
  }
  if (enzo::hydro::is_mhd(HydroMethod)) {
    iBx = schema.find_or_zero(Bfield1);
    iBy = schema.find_or_zero(Bfield2);
    iBz = schema.find_or_zero(Bfield3);
  }

  /* Return if this doesn't concern us. */
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  int iB[3] = {-1, -1, -1};
  if (enzo::hydro::is_mhd(HydroMethod)) {
    iB[0] = iBx;
    iB[1] = iBy;
    if (GridRank == 3) {
      iB[2] = iBz;
    }
  }

  this->AllocateGrids();

  srand(110182 * ProcessorNumber);

  int i, j, k;
  int n = 0;
  Real eint, v2;

  // Compute CGS-to-code pressure and magnetic field unit conversions.
  Real rhou, lenu, tempu, tu, velu;
  GetUnits(&rhou, &lenu, &tempu, &tu, &velu, Time);
  Real PressureUnits = rhou * pow(velu, 2);

  Real magnitude = AngularVelocity * fraction;
  Real rho = 1.0;
  Real c_s = 1e-3;

  Real lengthx = DomainRightEdge[0] - DomainLeftEdge[0];
  Real lengthy = DomainRightEdge[1] - DomainLeftEdge[1];
  Real lengthz = DomainRightEdge[2] - DomainLeftEdge[2];

  Real h = 0.0, cs = 0.0, dpdrho = 0.0, dpde = 0.0, pressure = c_s * c_s * rho / Gamma;
  Real bunit = sqrt(4.0 * pi * rhou * velu * velu);

  FLOAT x, y, z;

  // Step 2: Set cell coordinates and ShearingBoxProblemType 0-4 state.
  for (k = 0; k < GridDimension[2]; k++) {
    for (j = 0; j < GridDimension[1]; j++) {
      for (i = 0; i < GridDimension[0]; i++, n++) {
        FLOAT xPos[3] = {(FLOAT)(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - lengthx / 2.0),
                         (FLOAT)(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - lengthy / 2.0), 0.0};

        x = xPos[0];
        y = xPos[1];
        z = 0.0;

        if (GridRank == 3) {
          xPos[2] = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - lengthz / 2.0;
          z = xPos[2];
        }

        Real xVel[3] = {0, 0, 0};

        if (ShearingBoxProblemType == 0) {
          /* put the overdensity in pressure equilibrium */
          if (x * x + y * y + z * z < 0.25 * ShearingGeometry * ShearingGeometry) {
            BaryonField[iden][n] = 500.0 * rho;
          } else if (x * x + y * y + z * z < ShearingGeometry * ShearingGeometry) {
            BaryonField[iden][n] = 50.0 * rho;

          } else
            BaryonField[iden][n] = rho;
          xVel[ShearingBoundaryDirection] = 10 * AngularVelocity;
          pressure = c_s * c_s * rho / Gamma;
        } else if (ShearingBoxProblemType == 1) {
          xVel[ShearingBoundaryDirection] =
              magnitude * sin(xPos[ShearingOtherDirection] * 2.0 * ShearingGeometry * pi);
          xVel[ShearingVelocityDirection] =
              magnitude / 3. * sin(xPos[ShearingVelocityDirection] * 2.0 * ShearingGeometry * pi);
          BaryonField[iden][n] = rho;
        } else if (ShearingBoxProblemType == 2) {
          BaryonField[iden][n] = 50.0 * rho * xPos[ShearingVelocityDirection];
        } else if (ShearingBoxProblemType == 3) {
          /* Balbus & Hawley 2006 3D Shearing wave test. 
             ApJ, 652:1020-1027, 2006 December 1
           */
          Real N_x = 0., N_y = 1., N_z = 4.;
          c_s = 4.08 * AngularVelocity;
          xVel[ShearingBoundaryDirection] = magnitude * sin(2.0 * pi *
                                                            (N_x * xPos[ShearingBoundaryDirection] +
                                                             N_y * xPos[ShearingVelocityDirection] +
                                                             N_z * xPos[ShearingOtherDirection]));
          BaryonField[iden][n] = rho;
          if (EOSType == 3)
            pressure = c_s * c_s * rho / Gamma;
          else
            pressure = 1e-6;
        } else if (ShearingBoxProblemType == 4) {
          /* simple epicyclic motion test */
          c_s = AngularVelocity;
          xVel[ShearingBoundaryDirection] = magnitude * c_s;
          BaryonField[iden][n] = rho;
          pressure = c_s * c_s * rho / Gamma;
        }

        // Step 3: Compute EOS internal energy, background shear, and MHD field.
        Real realpressure = pressure * PressureUnits;
        Real InitialBField = sqrt((8.0 * pi * realpressure / (ThermalMagneticRatio))) / bunit;
        Real rhoActual = BaryonField[iden][n];

        eint = 0.0;

        if (HydroMethod == MHD_RK || HydroMethod == HD_RK)
          EOS(pressure, rhoActual, eint, h, cs, dpdrho, dpde, EOSType, 1);
        else
          eint = pressure / (rhoActual * (Gamma - 1.0));

        xVel[ShearingVelocityDirection] +=
            (-(xPos[ShearingBoundaryDirection]) * AngularVelocity * VelocityGradient);

        BaryonField[ivx][n] = xVel[0];
        BaryonField[ivy][n] = xVel[1];
        BaryonField[ivz][n] = xVel[2];

        if (DualEnergyFormalism) {
          BaryonField[ieint][n] = eint;
        }

        v2 = xVel[0] * xVel[0] + xVel[1] * xVel[1] + xVel[2] * xVel[2];

        if (enzo::hydro::is_mhd(HydroMethod)) {
          BaryonField[iBx][n] = 0.0;
          BaryonField[iBy][n] = 0.0;
          BaryonField[iBz][n] = 0.0;

          if (InitialMagneticFieldConfiguration == 0)
            BaryonField[iB[ShearingOtherDirection]][n] = InitialBField;
          else if (InitialMagneticFieldConfiguration == 1)
            BaryonField[iB[ShearingOtherDirection]][n] =
                InitialBField * sin(2 * pi * xPos[ShearingBoundaryDirection]);

          BaryonField[ietot][n] = eint + 0.5 * v2 +
                                  0.5 *
                                      (BaryonField[iB[ShearingOtherDirection]][n] *
                                       BaryonField[iB[ShearingOtherDirection]][n]) /
                                      rhoActual;
        } else
          BaryonField[ietot][n] = eint + 0.5 * v2;

      }  // end loop over grid
    }
  }

  return SUCCESS;
}
