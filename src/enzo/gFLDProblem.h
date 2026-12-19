/*****************************************************************************
 *                                                                           *
 * Copyright 2006 Daniel R. Reynolds                                         *
 * Copyright 2006 Laboratory for Computational Astrophysics                  *
 * Copyright 2006 Regents of the University of California                    *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  Single-Group, Multi-species, Gray Flux-Limited Diffusion Implicit 
/  Problem Class
/
/  written by: Daniel Reynolds
/  date:       August, 2006
/  modified1:  June 12, 2007 by John Hayes; added MarshakParms pointer
/
/  PURPOSE: This class defines problem-specific functions for an 
/           implicit gray flux-limited diffusion solve.
/
/           The variables are stored in the following order: 
/              0 -> radiation energy density
/              1 -> fluid energy correction
/              2:Nspecies+1 -> chemical species (Nspecies may be 0)
/
************************************************************************/

#ifdef TRANSFER
#ifndef FLD_NONLINEAR_PROBLEM_DEFINED__
#define FLD_NONLINEAR_PROBLEM_DEFINED__

#include <vector>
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
#include "InexactNewton.h"
#include "NonlinearProblemABC.h"

class gFLDProblem : public virtual NonlinearProblemABC {
 private:
  // flag denoted problem preparedness
  bool prepared;

  // overall time spent in solver
  Real RTtime;

  // HYPRE Struct-specific data
  std::int32_t mattype;  // HYPRE matrix type for solve
  std::int32_t stSize;   // stencil size
#ifdef USE_HYPRE
  HYPRE_StructGrid grid;        // HYPRE grid object for setup
  HYPRE_StructStencil stencil;  // stencil object
#endif

  // HYPRE Solver-specific data
  std::int32_t sol_zeroguess;      // use a zero initial guess
  std::int32_t sol_maxit;          // maximum number of iterations
  std::int32_t sol_relch;          // relative change stopping criteria
  std::int32_t sol_rlxtype;        // relaxation type:
                                   //    0,1 -> weighted Jacobi
                                   //    2,3 -> red-black Gauss-Seidel
  std::int32_t sol_npre;           // num. pre-relaxation sweeps
  std::int32_t sol_npost;          // num. post-relaxation sweeps
  std::int32_t sol_printl;         // print output level
  std::int32_t sol_log;            // amount of logging
  std::int32_t SolvIndices[3][2];  // L/R edge indices of subdomain in global mesh
                                   // Note: these INCLUDE Dirichlet zones, even
                                   //   though those are not included as active
                                   //   data in the vectors or physics routines.
  Eint SolvOff[3];                 // offset between HYPRE mesh and active mesh;
                                   //   typically 0, but will be 1 for inclusion
                                   //   of Dirichlet zones in HYPRE grid.

  // HYPRE interface temporary data
#ifdef USE_HYPRE
  HYPRE_StructMatrix P;       // holds Schur complement matrix
  HYPRE_StructVector rhsvec;  // holds Schur complement rhs vector
  HYPRE_StructVector solvec;  // holds Schur complement solution vector
#endif
  double *Ptmpvec;    // holds Schur complement matrix entries
  double *HYPREbuff;  // holds contiguous sections of rhs/sol

  // HYPRE solver diagnostics
  Eint totIters;  // total MG iterations for solves

  // Inexact Newton solver-specific data
  InexactNewtonSolver *INSolve;  // Inexact Newton solver
  Eint approx_jac;               // param to approximate the local jacobian:
                                 //    0 -> use the analytical jac (default)
                                 //    1 -> approximate the jac
  Eint initial_guess;            // parameter for setting the initial guess:
                                 //    0 -> use previous time step
                                 //    1 -> full fwd Euler (local sources)
                                 //    2 -> full fwd Euler (all rhs)
                                 //    3 -> partial fwd Euler (local sources)
                                 //    4 -> partial fwd Euler (all rhs)
                                 //    5 -> local analytic guess (Rx only)
  Eint newt_linesearch;          // use a linesearch in the Newton method
                                 //    0 -> no linesearch
                                 //  !=0 -> linesearch (i.e. damped Newton)
  Eint newt_maxit;               // maximum number of iterations
  Eint newt_norm;                // norm for convergence measurement
  Real newt_INconst;             // Inexact-Newton constant
  Real newt_tol;                 // Newton tolerance
  Real newt_MinLinesearch;       // minimum allowed line-search length

  // General problem grid information
  bool OnBdry[3][2];      // denotes if proc owns piece of boundary
  Eint rank;              // Rank of self-gravity problem
  Eint layout[3];         // number of procs in each dim (1-based)
  Eint location[3];       // location of this proc in each dim (0-based)
  Eint NBors[3][2];       // process IDs of L/R neighbors in each dim
  Eint LocDims[3];        // implicit problem local dims (no ghost or bdry cells)
  Eint ArrDims[3];        // local array sizes (includes ghost and bdry cells)
  Eint GhDims[3][2];      // ghost cells at each face (includes Dirichlet bdry zones)
  Eint GlobDims[3];       // implicit problem global dimensions (active cells only)
  Real dx[3];             // mesh size in each dimension
  Real EdgeVals[3][2];    // L/R edges of this proc's subdomain
  Real *EBdryVals[3][2];  // boundary values for radiation BCs
  Real *FBdryVals[3][2];  // additional boundary values for mixed BCs

  // time-stepping related data
  Real initdt;         // initial radiation time step size
  Real maxdt;          // maximum radiation time step size
  Real mindt;          // minimum radiation time step size
  Real dtfac[3];       // desired relative change in fields per step
  Real dtnorm;         // norm choice for computing relative change:
                       //    0 -> max pointwise norm (default)
                       //   >0 -> rms p-norm over entire domain
  Eint dtsolver;       // enable solver heuristic-based time step selection
  Real tnew;           // new time
  Real told;           // old time
  Real dt;             // time step size
  Real theta;          // implicitness parameter (1->BE, 0.5->CN, 0->FE)
  Eint LimType;        // flux limiter formulation:
                       //    0 -> standard Levermore-Pomraning limiter (LP, 1981)
                       //    1 -> rational approx. to LP limiter (LP, 1981)
                       //    2 -> Larsen n=2 limiter
                       //    3 -> no limiter
                       //    4 -> ZEUS limiter (like 1, but no 'albedo')
  EnzoVector *sol;     // solution vector
  EnzoVector *U0;      // old time-level state
  EnzoVector *rhs;     // current time-level rhs
  EnzoVector *rhs0;    // old time-level rhs
  EnzoVector *extsrc;  // temporary vector holding external forcing sources
  EnzoVector *tmp1;    // temporary
  EnzoVector *tmp2;    // temporary
  EnzoVector *tmp3;    // temporary

  Eint AnalyticChem;  // use analytical reaction solver instead of theta-method

  // problem defining data
  Real *UTypVals;           // constants giving typical values for each species
  Eint Nchem;               // number of chemical species (non-negative integer)
  Eint Model;               // model choice, 0=>decoupled ODE test case
                            //               1=>case B HII recomb, no emissivity
                            //               2=>case A HII recomb, with emissivity
                            //               3=>coupled ODE test case
                            //               4=>isothermal ionization, pt. src. rad.
                            //               5=>isothermal model, pt. source radiation
                            //              10=>ZEUS couplings, constant opacity
                            //              20=>Marshak-style (Su & Olson) coupling
                            //                  specific heat ~ T^3;
                            //                  constant opacity
  Real *MarshakParms;       // parameters used to configure Marshak-type problems
  Real IonizationParms[5];  // parameters for configuring ionization problems

  // cosmology and scaling constants
  FLOAT a;       // cosmology expansion coefficient
  FLOAT adot;    // time-derivative of a
  Real aUnits;   // expansion parameter scaling
  Real ErScale;  // radiation energy density scaling factor
  Real ecScale;  // specific energy correction scaling factor
  Real NiScale;  // species density scaling factor
  Real ErUnits;  // radiation energy density unit conversion factor
  Real ecUnits;  // specific energy correction unit conversion factor
  Real NiUnits;  // species density unit conversion factor

  Real DenUnits;     // density scaling factor
  Real LenUnits;     // length scaling factor
  Real TimeUnits;    // time scaling factor
  Real TempUnits;    // temperature scaling factor
  Real VelUnits;     // velocity scaling factor
  double MassUnits;  // mass scaling factor

  // chemistry constants
  Real HFrac;  // Fraction of matter composed of Hydrogen

  // opacity constants
  //   opacities computed as C0 * (rho/C1)^C2 & (T/C3)^C4
  Real PlanckOpacityC0;
  Real PlanckOpacityC1;
  Real PlanckOpacityC2;
  Real PlanckOpacityC3;
  Real PlanckOpacityC4;
  Real EnergyOpacityC0;
  Real EnergyOpacityC1;
  Real EnergyOpacityC2;
  Real EnergyOpacityC3;
  Real EnergyOpacityC4;

  // storage for integrals over radiation spectrum (set during initialization)
  Real hnu0_HI;           // HI ionization threshold (eV)
  Real hnu0_HeI;          // HeI ionization threshold (eV)
  Real hnu0_HeII;         // HeII ionization threshold (eV)
  Eint ESpectrum;         // integer flag determining spectrum choice
                          //   1 -> 1e5 black body spectrum
                          //   0 -> simple power law spectrum
                          //  -1 -> monochromatic spectrum
  Real intSigE;           // int_{nu0}^{inf} sigma_E(nu) d nu
  Real intSigESigHI;      // int_{nu0}^{inf} sigma_E(nu)*sigma_HI(nu) d nu
  Real intSigESigHeI;     // int_{nu0}^{inf} sigma_E(nu)*sigma_HeI(nu) d nu
  Real intSigESigHeII;    // int_{nu0}^{inf} sigma_E(nu)*sigma_HeII(nu) d nu
  Real intSigESigHInu;    // int_{nu0}^{inf} sigma_E(nu)*sigma_HI(nu)/nu d nu
  Real intSigESigHeInu;   // int_{nu0}^{inf} sigma_E(nu)*sigma_HeI(nu)/nu d nu
  Real intSigESigHeIInu;  // int_{nu0}^{inf} sigma_E(nu)*sigma_HeII(nu)/nu d nu

  // linear solver/Jacobian arrays
  EnzoVector **L;  // local Jacobian components

  // access to Enzo data
  Real *vx;   // x0-directional velocity
  Real *vy;   // x1-directional velocity
  Real *vz;   // x2-directional velocity
  Real *rho;  // density
  Real *eh;   // fluid energy (total or internal, depending on DualEnergyFormalism)

  // stored arrays for increased efficiency
  Real *FluidEnergyCorrection;  // gas energy correction
  Real *Temp;                   // gas temperature
  Real *OpacityP;               // Planck mean opacity
  Real *OpacityE;               // Energy mean opacity

  // CGS-rescaled private copies of CoolData/RateData tables (never mutate globals)
  std::vector<Real> cgs_k1, cgs_k2, cgs_k3, cgs_k4, cgs_k5, cgs_k6;
  std::vector<Real> cgs_ceHI, cgs_ceHeI, cgs_ceHeII;
  std::vector<Real> cgs_ciHI, cgs_ciHeI, cgs_ciHeIS, cgs_ciHeII;
  std::vector<Real> cgs_reHII, cgs_reHeII1, cgs_reHeII2, cgs_reHeIII, cgs_brem;
  Real cgs_comp = Real(0.0);
  Real cgs_piHI = Real(0.0);
  Real cgs_piHeI = Real(0.0);
  Real cgs_piHeII = Real(0.0);

  // private computation routines
  Eint LocRHS(EnzoVector *locrhs, Real time, EnzoVector *u);
  Eint ComputeRHS(EnzoVector *rhsval, Real time, EnzoVector *u);
  Eint ComputeTemperature(Real *Temperature, Real time, FLOAT a, EnzoVector *u);
  Eint MatrixEntries(double *matentries, Real *Eg, Real *Eg0, Real *Temperature, Real *OpacityE,
                     Real *adjvec);
  Eint SetNewtonBCs(double *matentries, Real *rhsentries);
  Eint DiffRHS(Real *drhs, Real *Eg, Real *Eg0, Real *Temperature, Real *OpacityE);
  Eint LocalRHS(Real *Egrhs, Real *ecrhs, Real *HIrhs, Real *HeIrhs, Real *HeIIrhs, Real *Egsrc,
                Real *ecsrc, Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, Real *ec,
                Real *Eg, Real *Temperature, Real *kappaP, Real *kappaE, Real *nHI, Real *nHeI,
                Real *nHeII);
  Eint LocalJac(Real *Egjac_Eg, Real *Egjac_ec, Real *Egjac_HI, Real *Egjac_HeI, Real *Egjac_HeII,
                Real *ecjac_Eg, Real *ecjac_ec, Real *ecjac_HI, Real *ecjac_HeI, Real *ecjac_HeII,
                Real *HIjac_Eg, Real *HIjac_ec, Real *HIjac_HI, Real *HIjac_HeI, Real *HIjac_HeII,
                Real *HeIjac_Eg, Real *HeIjac_ec, Real *HeIjac_HI, Real *HeIjac_HeI,
                Real *HeIjac_HeII, Real *HeIIjac_Eg, Real *HeIIjac_ec, Real *HeIIjac_HI,
                Real *HeIIjac_HeI, Real *HeIIjac_HeII, Real *time, Real *ec, Real *Eg, Real *nHI,
                Real *nHeI, Real *nHeII);
  Eint BlockSolve(Real *Amat, Real *xvec, Real *bvec, Eint *N, Eint *M);
  Eint Opacity(Real *OpacityP, Real *OpacityE, Real *time, Real *n_HI, Real *n_HeI, Real *n_HeII,
               Real *Temperature);
  Eint RadiationSource(Real *Egsrc, Real *time, Real *Eg, Real *ec, Real *n_HI, Real *n_HeI,
                       Real *n_HeII, Real *Temperature);
  Eint GasEnergySource(Real *ecsrc, Real *time, Real *Eg, Real *ec, Real *n_HI, Real *n_HeI,
                       Real *n_HeII, Real *Temperature);
  Eint ChemistrySource(Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, Real *Eg, Real *ec,
                       Real *n_HI, Real *n_HeI, Real *n_HeII, Real *Temperature);
  Real RadiationSpectrum(Real nu);
  Real CrossSections(Real nu, Eint species);
  Eint ComputeRadiationIntegrals();
  Eint AnalyticInitGuess(EnzoVector *u, Real dt);
  Eint AnalyticInitGuess2(EnzoVector *u, Real dt);
  Eint AnalyticResid(EnzoVector *u0, EnzoVector *u, EnzoVector *fu, Real dt);

 public:
  // boundary type in each dimension, face:
  //    0->periodic
  //    1->dirichlet
  //    2->neumann
  Eint BdryType[3][2];

  ///////////////////////////////////////
  // FLD-Specific Routines

  // Constructor
  gFLDProblem();

  // Destructor
  ~gFLDProblem();

  // Problem Initializer
  Eint Initialize(HierarchyEntry &TopGrid, TopGridData &MetaData);

  // Problem Evolver
  Eint Evolve(HierarchyEntry *ThisGrid, Real deltat);

  // Write module parameters to file
  Eint WriteParameters(FILE *fptr);

  // Problem debug (for output upon failure)
  Eint Dump(EnzoVector *ucur);

  // Problem Boundary Condition setup (called once or at each time step,
  //    must be called for each locally-owned external face separately)
  Eint SetupBoundary(Eint Dimension, Eint Face, Eint BdryConst, Real *BdryData);

  // Enforce boundary conditions onto a vector
  Eint EnforceBoundary(EnzoVector *vec, Eint flag);

  // Update boundary conditions (for time-dependent BCs)
  Eint UpdateBoundary(EnzoVector *vec, Real time, Eint flag);

  // Fill in initial guess for time-evolved solution
  Eint InitialGuess(EnzoVector *uvec);

  // Return the maximum rad-hydro time step size
  Real ComputeTimeStep(EnzoVector *uold, EnzoVector *unew, Eint NewtIts, Real FStep, Real FResid);

  ///////////////////////////////////////
  // Nonlinear Solver Interface Routines

  // Problem-defining nonlinear residual operations (called repeatedly)
  Eint nlresid(EnzoVector *fu, EnzoVector *u);

  // Problem-specific Linear system setup function, sets up the
  //   linear Newton system matrix J(u) given an updated state u
  //   (called once per Newton iteration)
  Eint lsetup(EnzoVector *u);

  // Problem-specific Linear solver function
  //   solves J(u)*s = b to tolerance delta
  //   (called once per Newton iteration)
  Eint lsolve(EnzoVector *s, EnzoVector *b, EnzoVector *u, Real delta);
};

#endif
#endif
