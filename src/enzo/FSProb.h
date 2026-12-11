/*****************************************************************************
 *                                                                           *
 * Copyright 2009 Daniel R. Reynolds                                         *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  Free-streaming Radiation Implicit Problem Class
/
/  written by: Daniel Reynolds
/  date:       March, 2009
/  modified:   
/
/  PURPOSE: This class defines problem-specific functions for an
/           implicit free-streaming radiation solve.
/
************************************************************************/

#ifdef TRANSFER
#ifndef FS_IMPLICIT_PROBLEM_DEFINED__
#define FS_IMPLICIT_PROBLEM_DEFINED__

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "EnzoVector.h"
#include "ImplicitProblemABC.h"


class FSProb : public virtual ImplicitProblemABC {

 private:

  // overall time spent in solver
  Real FStime;

  // HYPRE Struct-specific data
  std::int32_t mattype;                // HYPRE matrix type for solve
  std::int32_t stSize;                 // stencil size
#ifdef USE_HYPRE
  HYPRE_StructGrid grid;         // HYPRE grid object for setup
  HYPRE_StructStencil stencil;   // stencil object
#endif

  // HYPRE Solver-specific data
  float sol_tolerance;          // desired solver tolerance
  std::int32_t sol_maxit;              // maximum number of iterations
  std::int32_t sol_rlxtype;            // relaxation type:
                                 //    0,1 -> weighted Jacobi
                                 //    2,3 -> red-black Gauss-Seidel
  std::int32_t sol_npre;               // num. pre-relaxation sweeps
  std::int32_t sol_npost;              // num. post-relaxation sweeps
  std::int32_t sol_printl;             // print output level
  std::int32_t sol_log;                // amount of logging
  std::int32_t SolvIndices[3][2];      // L/R edge indices of subdomain in global mesh
                                 // Note: these INCLUDE Dirichlet zones, even 
                                 //   though those are not included as active 
                                 //   data in the vectors or physics routines.
  Eint SolvOff[3];                // offset between HYPRE mesh and active mesh; 
                                 //   typically 0, but will be 1 for inclusion 
                                 //   of Dirichlet zones in HYPRE grid.

  // HYPRE interface temporary data
#ifdef USE_HYPRE
  HYPRE_StructMatrix J;          // holds free-streaming matrix
  HYPRE_StructVector rhsvec;     // holds free-streaming rhs vector
  HYPRE_StructVector solvec;     // holds free-streaming solution vector
#endif
  double *matentries;            // holds matrix entries
  double *rhsentries;            // linear system right-hand side
  double *HYPREbuff;             // holds contiguous sections of solution

  // HYPRE solver diagnostics
  Eint totIters;                  // total MG iterations for solves

  // General problem grid information
  bool OnBdry[3][2]; // denotes if proc owns piece of boundary
  Eint rank;          // Rank of problem
  Eint layout[3];     // number of procs in each dim (1-based)
  Eint location[3];   // location of this proc in each dim (0-based)
  Eint NBors[3][2];   // process IDs of L/R neighbors in each dim
  Eint LocDims[3];    // implicit problem local dims (no ghost or bdry cells)
  Eint ArrDims[3];    // local array sizes (includes ghost and bdry cells)
  Eint GhDims[3][2];  // ghost cells at each face (includes Dirichlet bdry zones)
  Eint GlobDims[3];   // implicit problem global dimensions (active cells only)
  Real dx[3];             // mesh size in each dimension
  Real EdgeVals[3][2];    // L/R edges of this proc's subdomain
  Real *BdryVals[3][2];   // boundary condition values 

  // time-stepping related data
  Eint initial_guess;   // method for initial guess calculation
  Real maxdt;         // maximum FS radiation time step size
  Real tnew;          // new time
  Real told;          // old time
  Real dt;            // time step size
  Real dt_suggest;    // suggested time step size for next iteration
  Real theta;         // implicitness parameter (1->BE, 0.5->CN, 0->FE)
  Real kappa0;        // background opacity
  Eint kappa_h2on;      // spatially dependent opacity (1=on, 0=off)
  Eint LimType;         // flux limiter formulation:
                       //    0 -> standard Levermore-Pomraning limiter (LP, 1981)
                       //    1 -> rational approx. to LP limiter (LP, 1981)
                       //    2 -> Reynolds approx. to LP limiter
                       //    3 -> no limiter
                       //    4 -> ZEUS limiter (like 1, but no 'albedo')
  EnzoVector *U0;      // old time-level state
  EnzoVector *extsrc;  // temporary vector holding external forcing sources
  EnzoVector *sol;     // linear system solution
  EnzoVector *kappa;   // Spatially dependent opacity

  // cosmology and scaling constants
  FLOAT a;             // cosmology expansion coefficient (new time)
  FLOAT a0;            // cosmology expansion coefficient (old time)
  FLOAT adot;          // time-derivative of a (new time)
  FLOAT adot0;         // time-derivative of a (old time)
  Real aUnits;        // expansion parameter scaling
  Real EScale;        // radiation energy density scaling factor
  Real EUnits;        // radiation energy density unit conversion factor (new)
  Real EUnits0;       // radiation energy density unit conversion factor (old)
  Real LenUnits;      // length scaling factor (new)
  Real LenUnits0;     // length scaling factor (old)
  Real TimeUnits;     // time scaling factor (new)
  Real TimeUnits0;    // time scaling factor (old)
  Real DenUnits;      // density scaling factor (new)
  Real DenUnits0;     // density scaling factor (old)

  // ionization parameters
  double NGammaDot;     // ionization strength (photons/sec)
  Real EtaRadius;     // ionization source radius
  Real EtaCenter[3];  // ionization source location

  // private computation routines
  Eint EnforceBoundary(EnzoVector *vec);
  Eint SetupSystem(double *mat, double *rhs, Real *rhsnorm, 
		  Real *E, Real *E0, Real *eta, Real *opacity);
  Eint RadiationSource(Real *Efsrc);
  Eint InitialGuess(EnzoVector *Ef, EnzoVector *Ef0, EnzoVector *Efsrc);


 public:

  // boundary type in each dimension, face:
  //    0->periodic
  //    1->dirichlet
  //    2->neumann
  Eint BdryType[3][2];

  ///////////////////////////////////////
  // Module-Specific Routines

  // Constructor
  FSProb();
  
  // Destructor
  ~FSProb();

  // Problem Initializer
  Eint Initialize(HierarchyEntry &TopGrid, TopGridData &MetaData);
  
  // Re-sets emissivity source magnitude (look in FSProb_Initialize.C)
  Eint SetEmissivity(Real NGammaDot);
  
  // Problem setup/solver
  Eint Evolve(HierarchyEntry *ThisGrid, Real deltat);

  // Write module parameters to file
  Eint WriteParameters(FILE *fptr);

  // Problem debug (for output upon failure)
  Eint Dump(EnzoVector *ucur);
  
  // Problem Boundary Condition setup (called once or at each time step, 
  //    must be called for each locally-owned external face separately)
  Eint SetupBoundary(Eint Dimension, Eint Face, Eint BdryConst, Real *BdryData);

  Eint ComputeOpacityLW(Real *H2Density);

};


#endif
#endif
