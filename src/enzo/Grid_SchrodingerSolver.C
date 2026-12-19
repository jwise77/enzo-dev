/***********************************************************************
/
/  GRID CLASS (WRAPPER FOR RK-TVD Schrodinger Eqn)
/
/  written by: Xinyu Li
/  date:       May, 2017
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
c
c  INPUTS:
c     d       - density field (includes boundary zones)
c     dx,y,z  - zone width arrays for each dimension
c     e       - total specific energy field
c     end     - array (of dimension 3) specifying the end of the active
c               region for reach dimension (zero based)
c     eta1    - (dual) selection parameter for gas energy (typically ~0.1)
c     eta2    - (dual) selection parameter for total energy (typically ~0.001)
c     ge      - gas energy (used when idual = 1)
c     gr_x,y,zacc - gravitational acceleration fields
c     gravity - flag indicating whether or not to use gravity field (1 = yes)
c     gridvel - bulk grid velocity (vector of length 3)
c     i,j,kn  - dimensions of field arrays
c     idiff   - diffusion flag (0 = off)
c     idual   - dual energy formalism flag (0 = off)
c     ipresfree - pressure free flag (0 = off, 1 = on, i.e. p=0)
c     nhy     - cycle number (for better operator splitting)
c     rank    - dimension of problem (not currently used)
c     start   - array (of dimension 3) specifying the start of the active
c               region fo reach dimension (zero based)
c     tmp     - temporary work space (30 * largest_slice)
c     u       - x-velocity field
c     v       - y-velocity field
c     w       - z-velocity field
c     bottom  - true (1) if this is the lowest level
c     minsupecoef - coefficient for minimum pressure support (0 - not used)
/
************************************************************************/

// Solve the hydro equations with the solver, saving the subgrid fluxes
//

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "phys_constants.h"
#include "EnzoScratchPool.h"

Eint rk3tvd(Real *repsi, Real *impsi, Real *repsi0, Real *impsi0, Real alpha, Real beta, Eint in,
            Eint jn, Eint kn, Eint rank, Eint is, Eint ie, Eint js, Eint je, Eint ks, Eint ke,
            Real dt, Real dx[], Real dy[], Real dz[], Real hmcoef, Eint gravity, double *p);

Eint rk4(Real *repsi, Real *impsi, Eint in, Eint jn, Eint kn, Eint rank, Real dt, Real dx[],
         Real dy[], Real dz[], double hmcoef);

Eint SchrodingerAddPotential(Real *repsi, Real *impsi, Eint in, Eint jn, Eint kn, Eint rank,
                             Eint gin, Eint gjn, Eint gkn, Real dt, double hmcoef, Real *p,
                             Eint start1, Eint start2, Eint start3);

Eint grid::SchrodingerSolver(Eint nhy) {
  /*  Locals */
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kPotential,
                      enzo::target::AccessMode::kReadWrite);
  Eint i, j, k;
  Eint dim;

  /* fix grid quantities so they are defined to at least 3 dims */

  for (i = GridRank; i < 3; i++) {
    GridDimension[i] = 1;
    GridStartIndex[i] = 0;
    GridEndIndex[i] = 0;
    GridVelocity[i] = 0.0;
  }

  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
    }

  /* Create a cell width array to pass (and convert to absolute coords). */

  enzo::ScratchScope cell_width_scratch;
  Real *CellWidthTemp[MAX_DIMENSION];
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    CellWidthTemp[dim] =
        cell_width_scratch.alloc<Real>(static_cast<std::size_t>(GridDimension[dim]));
    for (i = 0; i < GridDimension[dim]; i++)
      if (dim < GridRank)
        CellWidthTemp[dim][i] = Real(a * CellWidth[dim][i]);
      else
        CellWidthTemp[dim][i] = 1.0;
  }

  /* Prepare Gravity. */

  Eint GravityOn = 0;
  if (SelfGravity || UniformGravity || PointSourceGravity || DiskGravity || ExternalGravity)
    GravityOn = 1;
#ifdef TRANSFER
  if (RadiationPressure)
    GravityOn = 1;
#endif

  /* Error Check */

  for (i = 0; i < GridRank; i++)
    if (GridDimension[i] > MAX_ANY_SINGLE_DIRECTION) {
      ENZO_FAIL(
          "Schrodinger_MAIN: A grid dimension is too long (increase max_any_single_direction.)\n");
    }

  /* Allocate temporary space for Zeus_Hydro. */

  Eint size = GridDimension[0] * GridDimension[1] * GridDimension[2];

  /*   1) Add source terms */

  /* get code units */

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  // set potential offset

  Eint Offset[MAX_DIMENSION] = {0, 0, 0};
  for (Eint dim = 0; dim < GridRank; dim++) {
    Offset[dim] =
        enzo::nint((CellLeftEdge[dim][0] - GravitatingMassFieldLeftEdge[dim]) / CellWidth[dim][0]);
    //printf("offset %" ISYM " %" ISYM "\n", dim , GravitatingMassFieldDimension[dim]);
  }

  // calculate hbar/m
  if (FDMMass <= 0.0) {
    ENZO_FAIL("Grid_SchrodingerSolver: FDMMass must be positive.");
  }
  const double hbar_over_m22 = (enzo::phys::h_planck / (2.0 * enzo::phys::pi)) *
                               (enzo::phys::clight * enzo::phys::clight) /
                               (1.0e-22 * enzo::phys::erg_eV);
  double afloat = double(a);
  double hmcoef = hbar_over_m22 * TimeUnits / enzo::pow(LengthUnits / afloat, 2) / FDMMass;

  //printf("hmcoef %f \n", hmcoef);

  Eint RePsiNum, ImPsiNum, FDMDensNum;
  RePsiNum = FindField(RePsi, FieldType, NumberOfBaryonFields);
  ImPsiNum = FindField(ImPsi, FieldType, NumberOfBaryonFields);
  FDMDensNum = FindField(FDMDensity, FieldType, NumberOfBaryonFields);
  if (RePsiNum < 0 || ImPsiNum < 0 || FDMDensNum < 0) {
    ENZO_FAIL("Grid_SchrodingerSolver: missing FDM fields.");
  }

  Real *repsi, *impsi, *d;
  repsi = BaryonField[RePsiNum];
  impsi = BaryonField[ImPsiNum];
  d = BaryonField[FDMDensNum];

  // Add half gravity before the TVD-RK

  if (GravityOn && (PotentialField != NULL)) {
    if (nhy == 0) {  // Add half step of potential at the beginning
      if (SchrodingerAddPotential(repsi, impsi, GridDimension[0], GridDimension[1],
                                  GridDimension[2], GridRank, GravitatingMassFieldDimension[0],
                                  GravitatingMassFieldDimension[1],
                                  GravitatingMassFieldDimension[2], dtFixed / 2., hmcoef,
                                  PotentialField, Offset[0], Offset[1], Offset[2]) == FAIL) {
        ENZO_FAIL("Error in Add poteitial before RK!\n");
      }
    } else {
      if (SchrodingerAddPotential(repsi, impsi, GridDimension[0], GridDimension[1],
                                  GridDimension[2], GridRank, GravitatingMassFieldDimension[0],
                                  GravitatingMassFieldDimension[1],
                                  GravitatingMassFieldDimension[2], dtFixed, hmcoef, PotentialField,
                                  Offset[0], Offset[1], Offset[2]) == FAIL) {
        ENZO_FAIL("Error in Add poteitial before RK!\n");
      }
    }
  }

  // Add point source potential

  if (PointSourceGravity > 0) {
    FLOAT potential, auxre, auxim, radius, rsquared, xpos, ypos = 0.0, zpos = 0.0;
    FLOAT r0squared, r0, xh, yh, rproj, worb2;

    Eint n = 0;

    r0squared = (PointSourceGravityPosition[0] - 0.5) * (PointSourceGravityPosition[0] - 0.5) +
                (PointSourceGravityPosition[1] - 0.5) * (PointSourceGravityPosition[1] - 0.5) +
                (PointSourceGravityPosition[2] - 0.5) * (PointSourceGravityPosition[2] - 0.5);
    r0 = sqrt(r0squared);

    if (r0 <= tiny_number) {
      worb2 = FLOAT(0.0);
      xh = FLOAT(0.0);
      yh = FLOAT(0.0);
    } else {
      worb2 = PointSourceGravityConstant / enzo::pow(r0, 3);
      xh = r0 * cos(sqrt(worb2) * Time);
      yh = r0 * sin(sqrt(worb2) * Time);
    }
    const FLOAT r_host = sqrt(xh * xh + yh * yh);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "orbital freq w, host position x,y ={}, {},{}\n", enzo::full_prec(worb2),
                  enzo::full_prec(xh), enzo::full_prec(yh));
    }

    for (k = 0; k < GridDimension[2]; k++) {
      if (GridRank > 2)
        //zpos = CellLeftEdge[2][k] + 0.5*CellWidth[2][k] - PointSourceGravityPosition[2];
        zpos = CellLeftEdge[2][k] - 0.5;

      for (j = 0; j < GridDimension[1]; j++) {
        if (GridRank > 1)
          //ypos = CellLeftEdge[1][j] + 0.5*CellWidth[1][j] - PointSourceGravityPosition[1];
          ypos = CellLeftEdge[1][j] - 0.5;

        for (i = 0; i < GridDimension[0]; i++, n++) {
          //xpos = CellLeftEdge[0][i] + 0.5*CellWidth[0][i] - PointSourceGravityPosition[0];
          xpos = CellLeftEdge[0][i] - 0.5;

          /* Compute distance from center. */

          rsquared = xpos * xpos + ypos * ypos + zpos * zpos;
          radius = sqrt(rsquared);
          rproj = (r_host > tiny_number) ? ((xpos * xh + ypos * yh) / r_host) : FLOAT(0.0);

          /* Compute potential from point source */

          //potential = -min(PointSourceGravityConstant/radius, PointSourceGravityConstant/rcore);
          potential = worb2 / 2. * (radius * radius - 3 * rproj * rproj);

          auxre = cos(potential / hmcoef * dtFixed) * repsi[n] +
                  sin(potential / hmcoef * dtFixed) * impsi[n];

          auxim = cos(potential / hmcoef * dtFixed) * impsi[n] -
                  sin(potential / hmcoef * dtFixed) * repsi[n];

          repsi[n] = auxre;
          impsi[n] = auxim;

        }  // end: loop over i
      }  // end: loop over j
    }  // end: loop over k
  }  // end: if point source

  // Runge-Kutta 4th order

  if (rk4(repsi, impsi, GridDimension[0], GridDimension[1], GridDimension[2], GridRank, dtFixed,
          CellWidthTemp[0], CellWidthTemp[1], CellWidthTemp[2], hmcoef) == FAIL) {
    enzo::print(stderr, "P({}): Error in rk4 on step {} (dt={:g})\n", MyProcessorNumber, nhy,
                dtFixed);
    enzo::print(stderr, "  grid dims = {} {} {}\n", GridDimension[0], GridDimension[1],
                GridDimension[2]);
    ENZO_FAIL("Error in 4th runge kutta advance\n");
  }

  // Stormer-Verlet 2nd order (This should be kept for testing purposes - replaces rk4 above)

  /*if ( sv2(nhy,repsi, impsi, 
          GridDimension[0], GridDimension[1], GridDimension[2], GridRank, 
          dtFixed, CellWidthTemp[0], CellWidthTemp[1], CellWidthTemp[2], hmcoef) == FAIL){
    fprintf(stderr, "P(%" ISYM"): Error in rk4 on step %" ISYM" (dt=%" GSYM")\n", MyProcessorNumber,
      nhy, dtFixed);
    fprintf(stderr, "  grid dims = %" ISYM" %" ISYM" %" ISYM"\n", GridDimension[0], GridDimension[1], GridDimension[2]);
    ENZO_FAIL("Error in 4th runge kutta advance\n");
    }*/

  // Add half gravity after the TVD-RK

  /*if (GravityOn && (PotentialField != NULL) ){
    if(SchrodingerAddPotential(repsi, impsi,
         GridDimension[0], GridDimension[1], GridDimension[2],
         GridRank, 
         GravitatingMassFieldDimension[0],GravitatingMassFieldDimension[1],GravitatingMassFieldDimension[2],
         is, ie, js, je, ks, ke, 
         dtFixed/2., hmcoef,
         PotentialField, 
         Offset[0], Offset[1], Offset[2]) == FAIL){
         ENZO_FAIL("Error in Add poteitial after TVD-RK!\n");
    }
  }*/
  // add a few dissipation, dens acts as absorbing layer, only work for FDMCollapse !!
  if (FDMCollapseAbsorbingBoundary) {
    Eint DensNum;
    Real *dens;
    DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
    dens = BaryonField[DensNum];

    for (Eint i = 0; i < size; i++) {
      repsi[i] = repsi[i] - repsi[i] * dtFixed * dens[i];
      impsi[i] = impsi[i] - impsi[i] * dtFixed * dens[i];
    }
  }

  // Update New Density

  for (Eint i = 0; i < size; i++) {
    d[i] = repsi[i] * repsi[i] + impsi[i] * impsi[i];
  }

  return SUCCESS;
}
