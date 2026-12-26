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
 * Purpose: Initializes a stratified shearing-box hydrodynamic or MHD grid
 * with either a central overdensity or sinusoidal shear-wave perturbation.
 *
 * Governing physics & references: Initializes ShearingBoxProblemType 0 (two-
 * tier central overdensity at 500x and 50x background density moving along
 * ShearingBoundaryDirection) or 1 (sinusoidal velocity modes) superposed on
 * linear shear v_shearing -= q * Omega * x_boundary with isothermal pressure
 * P = c_s^2 * rho / Gamma and magnetic field scaled by ThermalMagneticRatio.
 *
 * Algorithm steps:
 *   Step 1: Register shearing-box fields, check grid ownership, map MHD
 *           axis indices, allocate grids, and compute unit conversions.
 *   Step 2: Loop over cells to assign density and initial velocities for
 *           ShearingBoxProblemType 0 or 1.
 *   Step 3: Evaluate EOS internal energy, add background shear, and populate
 *           MHD B-field (along ShearingOtherDirection) and TotalEnergy.
 *
 * Residency & invariants: Registers fields on all ranks via ApplyFieldSchema
 * before returning early when ProcessorNumber != MyProcessorNumber.
 */
int grid::ShearingBoxStratifiedInitializeGrid(Real ThermalMagneticRatio, Real fraction,
                                              Real ShearingGeometry,
                                              int InitialMagneticFieldConfiguration) {
  // Step 1: Register shearing-box fields and check local grid ownership.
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

  // Map directional MHD field indices and allocate grid storage.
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

  Real rhou, lenu, tempu, tu, velu;
  GetUnits(&rhou, &lenu, &tempu, &tu, &velu, Time);
  Real PressureUnits = rhou * pow(velu, 2);

  Real magnitude = AngularVelocity * fraction;
  Real rho = 1.0;

  Real c_s = 1e-3;

  Real lengthx = DomainRightEdge[0] - DomainLeftEdge[0];
  Real lengthy = DomainRightEdge[1] - DomainLeftEdge[1];
  Real lengthz = DomainRightEdge[2] - DomainLeftEdge[2];

  Real h, cs, dpdrho, dpde, pressure;
  Real bunit = sqrt(4.0 * pi * rhou * velu * velu);

  FLOAT x, y, z;

  // Step 2: Populate cell coordinates and ShearingBoxProblemType 0/1 state.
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
          if (x * x + y * y + z * z < 0.25 * ShearingGeometry * ShearingGeometry) {
            BaryonField[iden][n] = 500.0 * rho;

          } else if (x * x + y * y + z * z < ShearingGeometry * ShearingGeometry) {
            BaryonField[iden][n] = 50.0 * rho;

          } else
            BaryonField[iden][n] = rho;
          xVel[ShearingBoundaryDirection] = 10 * AngularVelocity;

        } else if (ShearingBoxProblemType == 1) {
          xVel[ShearingBoundaryDirection] =
              magnitude * sin(xPos[ShearingOtherDirection] * 2.0 * ShearingGeometry * pi);
          xVel[ShearingVelocityDirection] =
              magnitude / 3. * sin(xPos[ShearingVelocityDirection] * 2.0 * ShearingGeometry * pi);
          BaryonField[iden][n] = rho;
        }

        // Step 3: Compute pressure, EOS internal energy, and background shear.
        Real rhoActual = BaryonField[iden][n];
        pressure = c_s * c_s * rhoActual / Gamma;
        Real realpressure = pressure * PressureUnits;
        Real InitialBField = sqrt((8 * pi * realpressure / (ThermalMagneticRatio))) / bunit;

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

        // Store total energy, adding transverse B-field energy for MHD runs.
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
