/***********************************************************************
/
/  GRID CLASS (WRAPPER FOR ZEUS HYDRO)
/
/  written by: Greg Bryan
/  date:       November, 1994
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
#include "EnzoScratchPool.h"

int Zeus_xTransport(Real *d, Real *e, Real *u, Real *v, Real *w, int in, int jn, int kn, int rank,
                    int is, int ie, int js, int je, int ks, int ke, Real dt, Real dx[], Real *f1,
                    int bottom, int nsubgrids, std::int64_t GridGlobalStart[],
                    fluxes *SubgridFluxes[], int DensNum, int TENum, int Vel1Num, int Vel2Num,
                    int Vel3Num, Real *BaryonField[], int NumberOfColours, int colnum[]);

int Zeus_yTransport(Real *d, Real *e, Real *u, Real *v, Real *w, int in, int jn, int kn, int rank,
                    int is, int ie, int js, int je, int ks, int ke, Real dt, Real dy[], Real *f1,
                    int bottom, int nsubgrids, std::int64_t GridGlobalStart[],
                    fluxes *SubgridFluxes[], int DensNum, int TENum, int Vel1Num, int Vel2Num,
                    int Vel3Num, Real *BaryonField[], int NumberOfColours, int colnum[]);

int Zeus_zTransport(Real *d, Real *e, Real *u, Real *v, Real *w, int in, int jn, int kn, int rank,
                    int is, int ie, int js, int je, int ks, int ke, Real dt, Real dz[], Real *f1,
                    int bottom, int nsubgrids, std::int64_t GridGlobalStart[],
                    fluxes *SubgridFluxes[], int DensNum, int TENum, int Vel1Num, int Vel2Num,
                    int Vel3Num, Real *BaryonField[], int NumberOfColours, int colnum[]);

int ZeusSource(Real *d, Real *e, Real *u, Real *v, Real *w, Real *p, Real *cr, int in, int jn,
               int kn, int rank, int igamfield, int is, int ie, int js, int je, int ks, int ke,
               Real C1, Real C2, int ipresfree, Real *gamma, Real dt, Real pmin, Real dx[],
               Real dy[], Real dz[], int gravity, Real *gr_xacc, Real *gr_yacc, Real *gr_zacc,
               int bottom, Real minsupecoef, int CRModel, Real CRgamma);

int ZeusFDM(Real *d, Real *e, Real *u, Real *v, Real *w, Real *p, int in, int jn, int kn, int rank,
            int is, int ie, int js, int je, int ks, int ke, Real C1, Real C2, Real *gamma, Real dt,
            Real dx[], Real dy[], Real dz[], int gravity, Real *gr_xacc, Real *gr_yacc,
            Real *gr_zacc, Real minsupecoef, Real lapcoef);

// Purpose: Execute one operator-split ZEUS hydrodynamics step on this grid
//   over dtFixed, optionally coupling cosmic rays (CRModel) or fuzzy dark
//   matter quantum pressure (QuantumPressure), and recording subgrid fluxes.
//
// Physics & discretization: Follows Stone & Norman (1992) operator splitting:
//   source update (ZeusFDM with lapcoef = 0.5 * (hbar / m)^2 converted from
//   cgs using FDMMass in 10^-22 eV and expansion factor a at Time + 0.5*dtFixed,
//   or ZeusSource with linear/quadratic artificial viscosity and gravity)
//   followed by cyclically permuted directional advection sweeps starting along
//   axis nhy % GridRank.
//
// Inputs/outputs:
//   gamma, igamfield     - adiabatic index field (or scalar) and field flag.
//   nhy                  - hydro cycle index controlling sweep permutation.
//   dx, dy, dz           - cell widths in code length units.
//   gravity, bottom      - gravity toggle and finest-level flag.
//   NumberOfSubgrids, GridGlobalStart, SubgridFluxes - AMR flux correction state.
//   NumberOfColours, colnum - passive color count and field indices.
//   minsupecoef          - minimum pressure-support coefficient.
//   Returns SUCCESS (aborts via ENZO_FAIL on CFL violation or solver failure).
//
// Algorithm steps:
//   Step 1: Validate dims, allocate pooled scratch, bind fields, check pre-CFL.
//   Step 2: Advance source terms (FDM or hydro/CR), check post-CFL and CR floors.
//   Step 3: Perform cyclic x/y/z transport sweeps and accumulate subgrid fluxes.
//
// Residency/MPI: Rank-local on ProcessorNumber; pulls kBaryons (kReadWrite) and
//   kAccel (kReadOnly) to host. Pressure and zeroed 1D/2D velocities live in
//   enzo::ScratchScope and do not escape this function.
int grid::ZeusSolver(Real *gamma, int igamfield, int nhy, Real dx[], Real dy[], Real dz[],
                     int gravity, int NumberOfSubgrids, std::int64_t GridGlobalStart[],
                     fluxes *SubgridFluxes[], int NumberOfColours, int colnum[], int bottom,
                     Real minsupecoef) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
  }
  /*  Locals */

  int i, ie, is, je, js, ks, ke, n, ixyz, ret = SUCCESS;
  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, CRNum = 0;
  Real pmin;
  Real *d = NULL, *e = NULL, *u = NULL, *v = NULL, *w = NULL, *cr = NULL;

  // Step 1: Validate dims, bind fields, widen stencil if needed, check pre-CFL.

  for (i = 0; i < GridRank; i++)
    if (GridDimension[i] > MAX_ANY_SINGLE_DIRECTION) {
      ENZO_FAIL("ZEUS_MAIN: A grid dimension is too long (increase max_any_single_direction.)\n");
    }

  /* Allocate temporary space for Zeus_Hydro. */

  const int size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  enzo::ScratchScope scratch;
  Real *p = scratch.alloc<Real>(static_cast<std::size_t>(size));

  /* Find fields: density, total energy, velocity1-3 and set pointers to them
     Create zero fields for velocity2-3 for low-dimension runs because solver
     assumes they exist. */

  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);
  if (CRModel) {
    if ((CRNum = FindField(CRDensity, FieldType, NumberOfBaryonFields)) < 0)
      ENZO_FAIL("Cannot Find Cosmic Rays");
    cr = BaryonField[CRNum];
  }

  d = BaryonField[DensNum];
  e = BaryonField[TENum];
  u = BaryonField[Vel1Num];
  v = BaryonField[Vel2Num];
  w = BaryonField[Vel3Num];
  if (GridRank < 2) {
    v = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(size));
  }
  if (GridRank < 3) {
    w = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(size));
  }

  /*  Set grid start and end indicies */

  is = GridStartIndex[0];
  js = GridStartIndex[1];
  ks = GridStartIndex[2];
  ie = GridEndIndex[0];
  je = GridEndIndex[1];
  ke = GridEndIndex[2];

  //  If NumberOfGhostZones is set to 4, then use the extra space

  if (is == 4) {
    is = is - 1;
    ie = ie + 1;
  }
  if (js == 4) {
    js = js - 1;
    je = je + 1;
  }
  if (ks == 4) {
    ks = ks - 1;
    ke = ke + 1;
  }

  /* FDM: if use more ghost zones */
  if (QuantumPressure) {
    ie = ie + enzo::max(0, is - 3);
    je = je + enzo::max(0, js - 3);
    ke = ke + enzo::max(0, ks - 3);
    is = is - enzo::max(0, is - 3);
    js = js - enzo::max(0, js - 3);
    ks = ks - enzo::max(0, ks - 3);
  }

  /* Set minimum pressure (better if it were a parameter) */

  pmin = tiny_number;

  /* Error check */

  for (i = 0; i < size; i++) {
    if (fabs(u[i]) > dx[0] / dtFixed || fabs(v[i]) > dy[0] / dtFixed ||
        fabs(w[i]) > dz[0] / dtFixed) {
      enzo::print(stderr, "u,v,w,d,e={:g},{:g},{:g},{:g},{:g}  dx={:g}  dt={:g}\n", u[i], v[i],
                  w[i], d[i], e[i], dx[0], dtFixed);
      ENZO_FAIL("Velocity too fast! (pre-call)\n");
    }
  }

  // Step 2: Advance source terms (FDM quantum pressure, or hydro/CR/gravity).

  if (QuantumPressure) {
    Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;

    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 Time) == FAIL) {
      ENZO_FAIL("Error in GetUnits.");
    }

    FLOAT a = 1, dadt;
    if (ComovingCoordinates)
      if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
      }
    // calculate hbar/m
    Real afloat = Real(a);
    Real hmcoef = 5.9157166856e27 * TimeUnits / pow(LengthUnits / afloat, 2) / FDMMass;
    //(hbar/m)^2/2
    double lapcoef = enzo::pow(hmcoef, 2) / 2.;

    if (ZeusFDM(d, e, u, v, w, p, GridDimension[0], GridDimension[1], GridDimension[2], GridRank,
                is, ie, js, je, ks, ke, ZEUSLinearArtificialViscosity,
                ZEUSQuadraticArtificialViscosity, gamma, dtFixed, dx, dy, dz, gravity,
                AccelerationField[0], AccelerationField[1], AccelerationField[2], minsupecoef,
                lapcoef) == FAIL) {
      enzo::print(stderr, "P({}): Error in ZeusFDM on step {} (dt={:g})\n", MyProcessorNumber, nhy,
                  dtFixed);
      enzo::print(stderr, "  grid dims = {} {} {}\n", GridDimension[0], GridDimension[1],
                  GridDimension[2]);
      ENZO_FAIL("Error in ZeusFDM!\n");
    }

  } else {
    if (ZeusSource(d, e, u, v, w, p, cr, GridDimension[0], GridDimension[1], GridDimension[2],
                   GridRank, igamfield, is, ie, js, je, ks, ke, ZEUSLinearArtificialViscosity,
                   ZEUSQuadraticArtificialViscosity, PressureFree, gamma, dtFixed, pmin, dx, dy, dz,
                   gravity, AccelerationField[0], AccelerationField[1], AccelerationField[2],
                   bottom, minsupecoef, CRModel, CRgamma) == FAIL) {
      enzo::print(stderr, "P({}): Error in ZeusSource on step {} (dt={:g})\n", MyProcessorNumber,
                  nhy, dtFixed);
      enzo::print(stderr, "  grid dims = {} {} {}\n", GridDimension[0], GridDimension[1],
                  GridDimension[2]);
      ENZO_FAIL("Error in ZeusSource!\n");
    }
  }

  /* Error check */

  Real CRcs = 0.0;
  if (CRmaxSoundSpeed != 0.0) {
    // Get system of units
    Real CRsound, DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 Time) == FAIL) {
      ENZO_FAIL("Error in GetUnits.");
    }

    CRsound = CRmaxSoundSpeed / VelocityUnits;
    CRcs = (CRgamma - 1.0) / (CRsound * CRsound);
  }

  for (i = 0; i < size; i++) {
    if (fabs(u[i]) > dx[0] / dtFixed || fabs(v[i]) > dy[0] / dtFixed ||
        fabs(w[i]) > dz[0] / dtFixed) {
      enzo::print(stderr, "u,v,w,d,e={:g},{:g},{:g},{:g},{:g}  dx={:g}  dt={:g}\n", u[i], v[i],
                  w[i], d[i], e[i], dx[0], dtFixed);
      ENZO_FAIL("Velocity too fast! (post-call)\n");
    }

    /* -- density/TE floor for CR model -- */

    if (CRModel) {
      if (CRdensFloor != 0.0 && d[i] < CRdensFloor)
        d[i] = CRdensFloor;
      if (CRcs != 0.0 && d[i] < CRcs * cr[i])
        d[i] = CRcs * cr[i];  // Limits sound-speed
      if (e[i] < tiny_number * 1e-5)
        e[i] = tiny_number * 1e-5;
    }  // end cr model if
  }  // end i for

  // Step 3: Run directionally split transport sweeps starting at nhy % GridRank.

  ixyz = nhy % GridRank;
  for (n = ixyz; n <= ixyz + GridRank - 1; n++) {
    /* Transport step - x direction */

    if ((n % GridRank) == 0)
      ret = Zeus_xTransport(d, e, u, v, w, GridDimension[0], GridDimension[1], GridDimension[2],
                            GridRank, is, ie, js, je, ks, ke, dtFixed, dx, p, bottom,
                            NumberOfSubgrids, GridGlobalStart, SubgridFluxes, DensNum, TENum,
                            Vel1Num, Vel2Num, Vel3Num, BaryonField, NumberOfColours, colnum);

    /*  Transport step - y direction */

    if ((n % GridRank) == 1 && GridRank > 1)
      ret = Zeus_yTransport(d, e, u, v, w, GridDimension[0], GridDimension[1], GridDimension[2],
                            GridRank, is, ie, js, je, ks, ke, dtFixed, dy, p, bottom,
                            NumberOfSubgrids, GridGlobalStart, SubgridFluxes, DensNum, TENum,
                            Vel1Num, Vel2Num, Vel3Num, BaryonField, NumberOfColours, colnum);

    /*  Transport step - z direction */

    if ((n % GridRank) == 2 && GridRank > 2)
      ret = Zeus_zTransport(d, e, u, v, w, GridDimension[0], GridDimension[1], GridDimension[2],
                            GridRank, is, ie, js, je, ks, ke, dtFixed, dz, p, bottom,
                            NumberOfSubgrids, GridGlobalStart, SubgridFluxes, DensNum, TENum,
                            Vel1Num, Vel2Num, Vel3Num, BaryonField, NumberOfColours, colnum);

    if (ret == FAIL) {
      enzo::print(stderr, "P({}): Error on ZeusTransport dim={} (Cycle = {}, dt={:g})\n",
                  MyProcessorNumber, n % GridRank, nhy, dtFixed);
      enzo::print(stderr, "  grid dims = {} {} {}\n", GridDimension[0], GridDimension[1],
                  GridDimension[2]);
      ENZO_FAIL("Error in ZeusSource!\n");
    }

  }  // end loop over n

  return SUCCESS;
}
