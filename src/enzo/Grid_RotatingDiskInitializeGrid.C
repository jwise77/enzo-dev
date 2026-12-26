/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A ROTATING DISK SIMULATION)
/
/  written by: Elizabeth Tasker
/  date:       May 2012
/  modified1:  
/              
/  
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"
#include "units.h"

/* External routines */

/* Internal routines */

Real gas_velocity(FLOAT r, FLOAT cdensity, FLOAT totaldmmass, FLOAT rs, FLOAT hs, FLOAT dmc,
                  FLOAT router);

Real average_density(FLOAT r, Real cdensity, Real rs, Real hs, FLOAT cellwidth, FLOAT xpos,
                     FLOAT ypos, FLOAT zpos);

/*
 * Initializes an exponential-sech^2 isothermal gas disk embedded in an NFW
 * dark-matter halo (PointSourceGravity = 2 centered on the domain midpoint).
 *
 * Inputs: RDScaleRadius, RDScaleHeight, and RDOuterRadius in code length;
 * RDTemperature in K; dimensionless RDDMConcentration; RDTotalDMMass in solar
 * masses; RDCentralDensity in code density. Sets GravitationalConstant in code
 * units and staggers velocities onto cell faces when HydroMethod == Zeus_Hydro.
 * Residency: Registers baryon fields on all ranks via ApplyFieldSchema, then
 * exits early if MyProcessorNumber != ProcessorNumber before grid allocation.
 */
int grid::RotatingDiskInitializeGrid(Real RDScaleRadius, Real RDScaleHeight, Real RDTemperature,
                                     Real RDDMConcentration, Real RDTotalDMMass,
                                     Real RDCentralDensity, Real RDOuterRadius) {
  /* create fields */

  const enzo::init::FieldSchema schema =
      enzo::init::BuildBasicHydroFieldSchema(GridRank, DualEnergyFormalism != 0);
  this->ApplyFieldSchema(schema);

  /* Set various units. */

  Real DensityUnits, LengthUnits, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  double MassUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
           Time);

  GravitationalConstant =
      4.0 * pi * GravConst * MassUnits * pow(TimeUnits, 2) / pow(LengthUnits, 3);

  // NFW external potential required for this test problem
  PointSourceGravity = 2;

  /* Return if this grid is not being computed on this processor */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* declarations */

  int dim, i, j, k;
  FLOAT density, velocity[MAX_DIMENSION], temperature;
  FLOAT x, y = 0, z = 0, velocity_mag;
  int n = 0;

  /* allocate memory for baryon fields */

  this->AllocateGrids();

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }

  /* make disk position the same as external gravity center */

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    PointSourceGravityPosition[dim] = 0.5 * (DomainRightEdge[dim] - DomainLeftEdge[dim]);

  /* Loop over the mesh. */

  for (k = 0; k < GridDimension[2]; k++)
    for (j = 0; j < GridDimension[1]; j++)
      for (i = 0; i < GridDimension[0]; i++, n++) {
        /* Compute physical position of each cell */

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        if (GridRank > 1)
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        if (GridRank > 2)
          z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

        /* Background properties */
        density = 1e-10;
        temperature = RDTemperature;
        for (dim = 0; dim < MAX_DIMENSION; dim++)
          velocity[dim] = 0;

        FLOAT xpos, ypos, zpos, drad;

        /* Loop over dims if using Zeus (since vel's face-centered). */
        for (dim = 0; dim < 1 + (HydroMethod == Zeus_Hydro ? GridRank : 0); dim++) {
          /* Compute position from centre of galaxy */
          xpos = x - PointSourceGravityPosition[0] - (dim == 1 ? 0.5 * CellWidth[0][0] : 0.0);
          ypos = y - PointSourceGravityPosition[1] - (dim == 2 ? 0.5 * CellWidth[1][0] : 0.0);
          zpos = z - PointSourceGravityPosition[2] - (dim == 3 ? 0.5 * CellWidth[2][0] : 0.0);

          /* position in plane of disk */
          drad = sqrt(xpos * xpos + ypos * ypos);

          if (drad > 0.0) {
            const FLOAT inv_drad = 1.0 / drad;
            const FLOAT ux = xpos * inv_drad;
            const FLOAT uy = ypos * inv_drad;

            if (drad < RDOuterRadius && dim == 0) {
              if (RDScaleHeight > CellWidth[0][0])
                // calculate average density of cell in code units
                density = average_density(drad, RDCentralDensity, RDScaleRadius, RDScaleHeight,
                                          CellWidth[0][0], xpos, ypos, zpos);
              else
                density = RDCentralDensity * enzo::exp(-drad / RDScaleRadius) /
                          enzo::pow(cosh(zpos / CellWidth[0][0]), 2);
            }

            velocity_mag = gas_velocity(drad, RDCentralDensity, RDTotalDMMass, RDScaleRadius,
                                        RDScaleHeight, RDDMConcentration, RDOuterRadius);

            /* Compute velocty: L x r_perp. */
            if (dim == 0 || dim == 1)
              velocity[0] = -velocity_mag * uy;
            if (dim == 0 || dim == 2)
              velocity[1] = velocity_mag * ux;
            if (dim == 0 || dim == 3)
              velocity[2] = 0.0;
          } else {
            if (drad < RDOuterRadius && dim == 0) {
              if (RDScaleHeight > CellWidth[0][0])
                density = average_density(0.0, RDCentralDensity, RDScaleRadius, RDScaleHeight,
                                          CellWidth[0][0], 0.0, 0.0, zpos);
              else
                density = RDCentralDensity / enzo::pow(cosh(zpos / CellWidth[0][0]), 2);
            }
            if (dim == 0 || dim == 1)
              velocity[0] = 0.0;
            if (dim == 0 || dim == 2)
              velocity[1] = 0.0;
            if (dim == 0 || dim == 3)
              velocity[2] = 0.0;
          }

        }  // end: loop over dims

        const Real e_internal = temperature / TemperatureUnits / ((Gamma - 1.0) * Mu);
        enzo::init::WriteCellHydroMHDState(*this, hf, n, enzo::max(density, 1e-10), e_internal,
                                           velocity[0], velocity[1], velocity[2]);

      }  // end loop over grid

  return SUCCESS;
}

/*
 * Sub-samples the midplane exponential-sech^2 density profile at 100 random
 * (nx, ny) offsets within a cell of width cellwidth (all inputs/outputs in
 * code units) and returns the cell-averaged gas density.
 */
Real average_density(FLOAT r, Real cdensity, Real rs, Real hs, FLOAT cellwidth, FLOAT xpos,
                     FLOAT ypos, FLOAT zpos) {
  int i, points;
  double den, r1, nx, ny;

  points = 100;
  den = cdensity * enzo::exp(-r / rs) / (enzo::pow(cosh(zpos / (hs)), 2));

  for (i = 0; i < points; i++) {
    nx = drand48() * cellwidth - cellwidth / 2.0;
    ny = drand48() * cellwidth - cellwidth / 2.0;
    r1 = sqrt(enzo::pow((xpos + nx), 2) + enzo::pow((ypos + ny), 2));
    den = den + cdensity * enzo::exp(-r1 / rs) / (enzo::pow(cosh(zpos / (hs)), 2));
  }

  double av_den = den / points;

  return av_den;  //code units
}

/*
 * Computes the circular orbital velocity (code velocity units) at cylindrical
 * radius (code length) from an NFW dark-matter halo (fixed z = 1, Omega_m = 0.3,
 * Omega_L = 0.7, h = 0.73) plus enclosed exponential gas disk mass when
 * SelfGravity == 1. Side effect: sets global PointSourceGravityConstant and
 * PointSourceGravityCoreRadius in CGS units; fails if GetUnits fails.
 */
Real gas_velocity(FLOAT radius, FLOAT cdensity, FLOAT totaldmmass, FLOAT rscale, FLOAT hscale,
                  FLOAT DMC, FLOAT router) {
  // cosmology values for dark matter halo
  double Redshift = 1.0;
  double ExpansionFactor = 1.0 / (1.0 + Redshift);
  double OmegaLambda = 0.7;
  double OmegaMatter = 0.3;
  double HubbleConstant = 0.73;
  double OMEGA = OmegaLambda + OmegaMatter;  // Flat Universe

  // units

  Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1, TemperatureUnits = 1,
       time1 = 0.0;
  double MassUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, time1) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  double r_cgs = double(radius * LengthUnits);     // Radius [cm]
  double M_200 = double(totaldmmass * SolarMass);  // Virial Mass [g]

  // Hubble constant at z = Redshift
  double H = sqrt(HubbleConstant * 100 * HubbleConstant * 100 *
                  (OmegaLambda + OmegaMatter * enzo::pow(ExpansionFactor, -3) -
                   (OMEGA - 1.) * enzo::pow(ExpansionFactor, -2)));

  // Virial radius: equation from Navarro, Frank and White, 1997 gives r_200 in kpc. Convert to cm.
  double r_200 = (1.63e-2 * enzo::pow(totaldmmass * MassUnits / SolarMass, 1. / 3.) *
                  enzo::pow((OmegaLambda + OmegaMatter * enzo::pow(ExpansionFactor, -3) -
                             (OMEGA - 1.0) * enzo::pow(ExpansionFactor, -2)),
                            -1.0 / 3.0) *
                  ExpansionFactor * enzo::pow(H, -2.0 / 3.0) * enzo::pow(100, 2.0 / 3.0)) *
                 kpc_cm;

  double massgas, massdm, masstotal, accel, vcirc;
  double fC = log(1.0 + DMC) - DMC / (1.0 + DMC);
  double rs = r_200 / DMC;  //[m]

  if (radius < router)
    massgas = 4.0 * pi * double(hscale) * enzo::pow(double(rscale), 2.0) * double(cdensity) *
              enzo::exp(-double(radius / rscale)) *
              (enzo::exp(double(radius / rscale)) - double(radius / rscale) - 1.0) * MassUnits;

  else  // if we're past outer radius
    massgas = 4.0 * pi * double(hscale) * enzo::pow(double(rscale), 2.0) * double(cdensity) *
              enzo::exp(-double(router / rscale)) *
              (enzo::exp(double(router / rscale)) - double(router / rscale) - 1.0) * MassUnits;

  massdm = (M_200 / fC) * (log(1.0 + r_cgs / rs) - (r_cgs / rs) / (1.0 + r_cgs / rs));

  if (SelfGravity == 1)
    masstotal = massdm + massgas;
  else
    masstotal = massdm;

  PointSourceGravityConstant = FLOAT((M_200 / fC) * (log(1.0 + 1.0) - 1.0 / (1.0 + 1.0)));
  PointSourceGravityCoreRadius = FLOAT(rs);

  accel = double(GravConst) * masstotal / (double(r_cgs) * double(r_cgs));
  vcirc = sqrt(r_cgs * accel);

  return (FLOAT(vcirc / VelocityUnits));  //code units
}
