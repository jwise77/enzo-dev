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

int grid::ShearingBox2DInitializeGrid(Real ThermalMagneticRatio, Real fraction,
                                      Real ShearingGeometry,
                                      int InitialMagneticFieldConfiguration) {
  // 1 to 5 :2D shearing box
  // 1 = hydro shearing box
  // 2 = KH instablity (v_y= Omega*sin(2.*pi*ShearingGeometry*y)*fraction)
  // 3 = sheared sphere (radius= ShearingGeometry)
  // 4 = rotating sphere, uniform density  (radius= ShearingGeometry)
  // 5 = rotating sphere, ramped density  (radius= ShearingGeometry)

  /* declarations */

  const enzo::init::FieldSchema schema = enzo::init::BuildShearingBox2DFieldSchema();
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
  if (HydroMethod == MHD_RK) {
    iBx = schema.find_or_zero(Bfield1);
    iBy = schema.find_or_zero(Bfield2);
    iBz = schema.find_or_zero(Bfield3);
  }

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  this->AllocateGrids();

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  if (UsePhysicalUnit)
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  /* Problem parameters */
  Real rho = 1.0;
  Real cs = 1e-3;
  Real pres = rho * cs * cs;
  Real Bnaught = 0.0;
  Real c_s = 1e-3;

  Real rhou, lenu, tempu, tu, velu;
  GetUnits(&rhou, &lenu, &tempu, &tu, &velu, Time);
  Real PressureUnits = rhou * pow(velu, 2);
  Real bunit = sqrt(4.0 * pi * rhou * velu * velu);

  const Real q = VelocityGradient;
  const Real Omega = AngularVelocity;

  const FLOAT Lx = DomainRightEdge[0] - DomainLeftEdge[0];
  const FLOAT Ly = DomainRightEdge[1] - DomainLeftEdge[1];
  /* Set up the background */

  int n = 0;
  for (int k = 0; k < GridDimension[2]; k++) {
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++, n++) {
        FLOAT x;
        if (ShearingBoxProblemType == 1)
          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        else
          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - Lx / 2;

        FLOAT y;
        if (ShearingBoxProblemType == 3 || ShearingBoxProblemType == 4 ||
            ShearingBoxProblemType == 5)
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - Ly / 2;
        else
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

        BaryonField[iden][n] = rho;

        Real vx = 0.0;
        Real vy = -x * q * Omega;
        Real vz = 0.0;

        BaryonField[ivx][n] = vx;
        BaryonField[ivy][n] = vy;
        BaryonField[ivz][n] = vz;

        if (ShearingBoxProblemType == 2) {  //KH instability
          Real deltaRho = 1.0;
          FLOAT x1 = 0.3 * Lx / 2.0;
          FLOAT delx = x1 * 0.1;
          FLOAT ramp = 1. / ((1. + exp(-2 / delx * (x + x1))) * (1. + exp(-2 / delx * (x1 - x))));
          Real drho = deltaRho * ramp;

          BaryonField[ivy][n] += (x * q * Omega) * ramp;
          BaryonField[ivx][n] += Omega * sin(2. * pi * ShearingGeometry * y) * fraction;
          BaryonField[iden][n] += drho;
        }

        if (ShearingBoxProblemType == 3) {  //sheared sphere
          Real radius = ShearingGeometry;
          Real deltaRho = 1.0;
          FLOAT delx = radius * 0.1;
          Real r = sqrt(x * x + y * y);
          FLOAT ramp = 1. / (1. + exp(-2 / delx * (radius - r)));
          Real drho = deltaRho * ramp;

          BaryonField[iden][n] += drho;
        }

        if (ShearingBoxProblemType == 4) {  //rotating sphere, no density difference
          Real radius = ShearingGeometry;
          //float deltaRho=1.0;
          FLOAT delx = radius * 0.1;
          Real r = sqrt(x * x + y * y);
          Real theta = atan2(y, x);
          //if (theta<0) theta=theta+pi*2;

          Real vx = r * sin(theta);
          Real vy = r * cos(theta);

          FLOAT ramp = 1. / (1. + exp(-2 / delx * (radius - r)));
          Real dvx = vx * ramp;
          Real dvy = vy * ramp;

          BaryonField[ivx][n] += dvx;
          BaryonField[ivy][n] += dvy;
        }

        if (ShearingBoxProblemType == 5) {  //rotating sphere, density difference
          FLOAT radius = (FLOAT)ShearingGeometry;
          Real deltaRho = 1.0;
          FLOAT delx = radius * 0.1;

          Real r = sqrt(x * x + y * y);
          Real theta = atan2(y, x);

          Real vx = r * sin(theta);
          Real vy = r * cos(theta);

          FLOAT ramp = 1. / (1. + exp(-2 / delx * (radius - r)));
          Real dvx = vx * ramp;
          Real dvy = vy * ramp;
          Real drho = deltaRho * ramp;

          BaryonField[ivx][n] += dvx;
          BaryonField[ivy][n] += dvy;
          BaryonField[iden][n] += drho;
        }

        vx = BaryonField[ivx][n];
        vy = BaryonField[ivy][n];
        vz = BaryonField[ivz][n];

        Real eint = 0.0, h = 0.0, cs_temp = 0.0, dpdrho = 0.0, dpde = 0.0;
        EOS(pres, BaryonField[iden][n], eint, h, cs_temp, dpdrho, dpde, EOSType, 1);
        //EOS(pres, rho, eint, h, cs_temp, dpdrho, dpde, EOSType, 1);

        BaryonField[ietot][n] = eint + 0.5 * (vx * vx + vy * vy + vz * vz);

        if (DualEnergyFormalism) {
          BaryonField[ieint][n] = eint;
        }

        if (HydroMethod == MHD_RK) {
          Real rhoActual = BaryonField[iden][n];
          Real pressure = c_s * c_s * rhoActual / Gamma;
          Real realpressure = pressure * PressureUnits;
          Real InitialBField = sqrt((8 * pi * realpressure / (ThermalMagneticRatio))) / bunit;
          if (InitialMagneticFieldConfiguration == 0)
            Bnaught = InitialBField;
          else if (InitialMagneticFieldConfiguration == 1)
            Bnaught = InitialBField * sin(2 * pi * x);

          BaryonField[iBz][n] = Bnaught;
          BaryonField[ietot][n] += 0.5 * pow(Bnaught, 2) / rhoActual;
        }

      }  // end loop over grid
    }
  }

  if (ShearingBoxProblemType == 1) {
    /* ProblemType 1: Vortex wave.
       Reference: B. M. Johnson & C. F. Gammie, ApJ, 2005, 626, 978. */

    const FLOAT kx0 = (-8.0 * 2.0 * pi / Lx) / (8.0);
    const FLOAT ky = 2.0 * 2.0 * pi / Ly;
    const Real vx0 = 1e-4;  // in unit of cs
    n = 0;
    for (int k = 0; k < GridDimension[2]; k++) {
      for (int j = 0; j < GridDimension[1]; j++) {
        for (int i = 0; i < GridDimension[0]; i++, n++) {
          int igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
          FLOAT x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
          FLOAT y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

          Real dvx = vx0 * cs * cos(kx0 * x + ky * y);
          Real dvy = -kx0 / ky * dvx;

          //BaryonField[iden][igrid] += drho;

          const Real old_ke = 0.5 * (BaryonField[ivx][igrid] * BaryonField[ivx][igrid] +
                                     BaryonField[ivy][igrid] * BaryonField[ivy][igrid]);
          BaryonField[ivx][igrid] += dvx;
          BaryonField[ivy][igrid] += dvy;
          const Real new_ke = 0.5 * (BaryonField[ivx][igrid] * BaryonField[ivx][igrid] +
                                     BaryonField[ivy][igrid] * BaryonField[ivy][igrid]);
          BaryonField[ietot][igrid] += (new_ke - old_ke);
        }
      }
    }
  }

  //PrintToScreenBoundaries(BaryonField[ivy], "Vy (Initial)\n" ,2, 0);
  // PrintToScreenBoundaries(BaryonField[iden], "Dens (Initial)\n",  2, 0);

  return SUCCESS;
}
