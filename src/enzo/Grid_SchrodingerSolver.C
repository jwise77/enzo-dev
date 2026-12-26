/***********************************************************************
/
/  GRID CLASS (WRAPPER FOR RK-TVD Schrodinger Eqn)
/
/  written by: Xinyu Li
/  date:       May, 2017
/  modified1:
/
************************************************************************/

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

int rk3tvd(Real *repsi, Real *impsi, Real *repsi0, Real *impsi0, Real alpha, Real beta, int in,
           int jn, int kn, int rank, int is, int ie, int js, int je, int ks, int ke, Real dt,
           Real dx[], Real dy[], Real dz[], Real hmcoef, int gravity, double *p);

int rk4(Real *repsi, Real *impsi, int in, int jn, int kn, int rank, Real dt, Real dx[], Real dy[],
        Real dz[], double hmcoef);

int SchrodingerAddPotential(Real *repsi, Real *impsi, int in, int jn, int kn, int rank, int gin,
                            int gjn, int gkn, Real dt, double hmcoef, Real *p, int start1,
                            int start2, int start3);

// Purpose: Advances the Fuzzy Dark Matter (FDM) wavefunction (RePsi,
// ImPsi) over one timestep dtFixed and updates FDMDensity = |psi|^2.
//
// Governing Equations & Units:
//   Solves i hbar d(psi)/dt = [-(hbar^2 / (2 m a^2)) grad^2 + V] psi in
//   code units using hmcoef = (hbar / m) * TimeUnits / (LengthUnits / a)^2
//   with FDMMass in units of 1e-22 eV and a = a(Time + 0.5 * dtFixed).
//   Cell widths are scaled by a into CellWidthTemp. Operator splitting
//   applies SchrodingerAddPotential (dt/2 on nhy == 0, dt thereafter), an
//   optional rotating tidal point-source potential phase kick, a 4th-order
//   Runge-Kutta kinetic step (rk4), and optional absorbing-layer damping
//   when FDMCollapseAbsorbingBoundary is enabled. (The trailing half-kick
//   and Stormer-Verlet sv2 path remain commented out in this routine.)
//
// Algorithm Steps:
//   Step 1: Pad inactive dimensions, evaluate a(t + 0.5*dtFixed), scale
//           CellWidthTemp, fetch units, compute potential Offset and hmcoef.
//   Step 2: Apply gravitational potential phase kick (dt/2 if nhy == 0,
//           else dt) and optional rotating tidal point-source phase kick.
//   Step 3: Advance kinetic operator with rk4, apply optional absorbing
//           damping proportional to Density, and recompute FDMDensity.
//
// Residency & Invariants: Host-only (RequireOnHost kBaryons | kPotential
// read-write on the owning rank; no-op elsewhere). CellWidthTemp uses
// enzo::ScratchScope.
int grid::SchrodingerSolver(int nhy) {
  /*  Locals */
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kPotential,
                      enzo::target::AccessMode::kReadWrite);
  int i, j, k;
  int dim;

  // Step 1: Pad inactive dimensions and evaluate midpoint scale factor.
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

  int GravityOn = 0;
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

  int size = GridDimension[0] * GridDimension[1] * GridDimension[2];

  /*   1) Add source terms */

  /* get code units */

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  // set potential offset

  int Offset[MAX_DIMENSION] = {0, 0, 0};
  for (int dim = 0; dim < GridRank; dim++) {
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

  int RePsiNum, ImPsiNum, FDMDensNum;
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

  // Step 2: Apply gravitational potential phase kick before RK4.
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

    int n = 0;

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

  // Step 3: Advance kinetic term with 4th-order Runge-Kutta (rk4).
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
    int DensNum;
    Real *dens;
    DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
    dens = BaryonField[DensNum];

    for (int i = 0; i < size; i++) {
      repsi[i] = repsi[i] - repsi[i] * dtFixed * dens[i];
      impsi[i] = impsi[i] - impsi[i] * dtFixed * dens[i];
    }
  }

  // Update New Density

  for (int i = 0; i < size; i++) {
    d[i] = repsi[i] * repsi[i] + impsi[i] * impsi[i];
  }

  return SUCCESS;
}
