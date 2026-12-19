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
/  Single-Group, Multi-species, Gray Flux-Limited Diffusion Implicit 
/  Problem Class
/
/  written by: Daniel Reynolds
/  date:       July 2009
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
#ifndef FLD_SPLIT_PROBLEM_DEFINED__
#define FLD_SPLIT_PROBLEM_DEFINED__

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
#include "ImplicitProblemABC.h"

class gFLDSplit : public virtual ImplicitProblemABC {
 private:
  // overall time spent in solver and components
  Real RTtime;
  Real HYPREtime;
  Real ChemTime;

  // HYPRE Struct-specific data
  std::int32_t mattype;  // HYPRE matrix type for solve
  std::int32_t stSize;   // stencil size
#ifdef USE_HYPRE
  HYPRE_StructGrid grid;        // HYPRE grid object for setup
  HYPRE_StructStencil stencil;  // stencil object
#endif

  // HYPRE Solver-specific data
  Real sol_tolerance;              // desired solver tolerance
  std::int32_t sol_maxit;          // maximum number of iterations
  std::int32_t sol_rlxtype;        // relaxation type:
                                   //    0,1 -> weighted Jacobi
                                   //    2,3 -> red-black Gauss-Seidel
  std::int32_t sol_npre;           // num. pre-relaxation sweeps
  std::int32_t sol_npost;          // num. post-relaxation sweeps
  std::int32_t sol_printl;         // print output level
  std::int32_t sol_log;            // amount of logging
  Eint Krylov_method;              // flag denoting which outer solver to use:
                                   //    0 => PCG
                                   //    1 => BiCGStab (default)
                                   //    2 => GMRES
  std::int32_t SolvIndices[3][2];  // L/R edge indices of subdomain in global mesh
                                   // Note: these INCLUDE Dirichlet zones, even
                                   //   though those are not included as active
                                   //   data in the vectors or physics routines.
  Eint SolvOff[3];                 // offset between HYPRE mesh and active mesh;
                                   //   typically 0, but will be 1 for inclusion
                                   //   of Dirichlet zones in HYPRE grid.

  // HYPRE interface temporary data
#ifdef USE_HYPRE
  HYPRE_StructMatrix P;       // holds radiation matrix
  HYPRE_StructVector rhsvec;  // holds radiation rhs vector
  HYPRE_StructVector solvec;  // holds radiation solution vector
#endif
  double *matentries;  // holds radiation matrix entries
  double *rhsentries;  // linear system rhs entries
  double *HYPREbuff;   // holds contiguous sections of rhs/sol

  // HYPRE solver diagnostics
  Eint totIters;  // total MG iterations for solves

  // General problem grid information
  bool OnBdry[3][2];     // denotes if proc owns piece of boundary
  Eint rank;             // Rank of self-gravity problem
  Eint layout[3];        // number of procs in each dim (1-based)
  Eint location[3];      // location of this proc in each dim (0-based)
  Eint NBors[3][2];      // process IDs of L/R neighbors in each dim
  Eint LocDims[3];       // implicit problem local dims (no ghost or bdry cells)
  Eint ArrDims[3];       // local array sizes (includes ghost and bdry cells)
  Eint GhDims[3][2];     // ghost cells at each face (includes Dirichlet bdry zones)
  Eint GlobDims[3];      // implicit problem global dimensions (active cells only)
  Real dx[3];            // mesh size in each dimension
  Real EdgeVals[3][2];   // L/R edges of this proc's subdomain
  Real *BdryVals[3][2];  // boundary values for radiation BCs

  // time-stepping related data
  Eint initial_guess;  // parameter for setting the initial guess:
  Real initdt;         // initial radiation time step size
  Real maxdt;          // maximum radiation/chemistry/heating time step size
  Real mindt;          // minimum radiation/chemistry/heating time step size
  Real maxsubcycles;   // max subcycle factor for rad time step within hydro step
  Real maxchemsub;     // max subcycle factor for chem time step within rad step
  Real dtfac[3];       // desired relative change in fields per step
  Real dtnorm;         // norm choice for computing relative change:
                       //    0 -> max pointwise norm (default)
                       //   >0 -> rms p-norm over entire domain
  Real dtgrowth;       // time step growth factor (1 < dtgrowth < 10)
  Real tnew;           // new time
  Real told;           // old time
  Real dt;             // time step size
  Real dtrad;          // radiation time step size (subcycled)
  Real dtchem;         // chemistry/gas time step size (subcycled)
  Real theta;          // implicitness parameter (1->BE, 0.5->CN, 0->FE)
  EnzoVector *sol;     // solution vector
  EnzoVector *U0;      // old time-level state
  EnzoVector *extsrc;  // temporary vector holding external forcing sources

  // problem defining data
  Eint Nchem;         // number of chemical species (non-negative integer)
  Eint Model;         // model choice:
                      //    1 => case B HII recombination rates
                      //    4 => isothermal, case B HII recombination
                      //   10 => LTE couplings (ZEUS), constant opacity
  Real NGammaDot;     // ionization strength (photons/sec)
  Real EtaRadius;     // ionization source radius
  Real EtaCenter[3];  // ionization source location

  // cosmology and scaling constants
  FLOAT a;              // cosmology expansion coefficient
  FLOAT a0;             // cosmology expansion coefficient (old time)
  FLOAT adot;           // time-derivative of a
  FLOAT adot0;          // time-derivative of a (old time)
  Real aUnits;          // expansion parameter scaling
  Real ErScale;         // radiation energy density scaling factor
  Real ecScale;         // specific energy correction scaling factor
  Real NiScale;         // species density scaling factor
  bool autoScale;       // flag to enable/disable automatic scaling factors
  bool StartAutoScale;  // flag to turn begin automatic scaling in a run
  Real ErUnits;         // radiation energy density unit conversion factor
  Real ecUnits;         // specific energy correction unit conversion factor
  Real NiUnits;         // species density unit conversion factor
  Real ErUnits0;        // radiation energy density unit conversion factor
  Real NiUnits0;        // species density unit conversion factor

  Real DenUnits;   // density scaling factor
  Real LenUnits;   // length scaling factor
  Real TimeUnits;  // time scaling factor
  Real VelUnits;   // velocity scaling factor
  Real DenUnits0;  // density scaling factor
  Real LenUnits0;  // length scaling factor

  // chemistry constants
  Real HFrac;  // Fraction of matter composed of Hydrogen

  // opacity constants
  //   opacity computed as C0 * (rho/C1)^C2
  Real EnergyOpacityC0;
  Real EnergyOpacityC1;
  Real EnergyOpacityC2;

  // storage for integrals over radiation spectrum (set during initialization)
  Real hnu0_HI;           // HI ionization threshold (eV)
  Real hnu0_HeI;          // HeI ionization threshold (eV)
  Real hnu0_HeII;         // HeII ionization threshold (eV)
  Eint ESpectrum;         // integer flag determining spectrum choice,
                          // negative values imply monochromatic SED
                          //   1 -> 1e5 black body spectrum
                          //   0 -> simple power law spectrum
                          //  -1 -> monochromatic spectrum @ hnu0_HI
                          //  -2 -> monochromatic spectrum @ hnu0_HeI
                          //  -3 -> monochromatic spectrum @ hnu0_HeII
  Real intSigE;           // int_{nu0}^{inf} sigma_E(nu) d nu
  Real intSigESigHI;      // int_{nu0}^{inf} sigma_E(nu)*sigma_HI(nu) d nu
  Real intSigESigHeI;     // int_{nu0}^{inf} sigma_E(nu)*sigma_HeI(nu) d nu
  Real intSigESigHeII;    // int_{nu0}^{inf} sigma_E(nu)*sigma_HeII(nu) d nu
  Real intSigESigHInu;    // int_{nu0}^{inf} sigma_E(nu)*sigma_HI(nu)/nu d nu
  Real intSigESigHeInu;   // int_{nu0}^{inf} sigma_E(nu)*sigma_HeI(nu)/nu d nu
  Real intSigESigHeIInu;  // int_{nu0}^{inf} sigma_E(nu)*sigma_HeII(nu)/nu d nu

  // access to Enzo data
  Real *vx;         // x0-directional velocity
  Real *vy;         // x1-directional velocity
  Real *vz;         // x2-directional velocity
  Real *Bx = NULL;  // x0-directional magnetic field (when UseMHD)
  Real *By = NULL;  // x1-directional magnetic field (when UseMHD)
  Real *Bz = NULL;  // x2-directional magnetic field (when UseMHD)
  Real *rho;        // density
  Real *eh;         // fluid energy (total or internal, see DualEnergyFormalism)

  // stored arrays for increased efficiency
  Real *Temperature;            // gas 'Temperature' (for black-body radiation)
  Real *Temperature0;           // gas 'Temperature' (old time)
  Real *FluidEnergyCorrection;  // gas energy correction
  Real *OpacityE;               // Energy mean opacity

  // CGS-rescaled private copies of CoolData/RateData tables (never mutate globals)
  std::vector<Real> cgs_k1, cgs_k2, cgs_k3, cgs_k4, cgs_k5, cgs_k6;
  std::vector<Real> cgs_ceHI, cgs_ceHeI, cgs_ceHeII;
  std::vector<Real> cgs_ciHI, cgs_ciHeI, cgs_ciHeIS, cgs_ciHeII;
  std::vector<Real> cgs_reHII, cgs_reHeII1, cgs_reHeII2, cgs_reHeIII, cgs_brem;
  Real cgs_comp = Real(0.0);

  // private computation routines
  Eint EnforceBoundary(EnzoVector *u);
  Eint ComputeTemperature(Real *Temperature, EnzoVector *u);
  Eint SetupSystem(double *matentries, double *rhsentries, Real *rhsnorm, Real *Eg0, Real *Eg,
                   Real *OpacityE, Real *Temp, Real *Temp0, Real *eta);
  Eint Opacity(Real *OpacityE, Real *time, EnzoVector *u);
  Eint RadiationSource(Real *Egsrc, Real *time);
  Eint GasEnergySource(Real *ecsrc, Real *time);
  Eint ChemistrySource(Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time);
  Real RadiationSpectrum(Real nu);
  Real CrossSections(Real nu, Eint species);
  Eint ComputeRadiationIntegrals();
  Eint AnalyticInitGuess(EnzoVector *u, Real dt);
  Eint AnalyticChemistry(EnzoVector *u0, EnzoVector *u, EnzoVector *src, Real dt);
  Eint FillRates(EnzoVector *u, EnzoVector *u0, Real *phHI, Real *phHeI, Real *phHeII,
                 Real *PhotoGamma, Real *dissH2I);
  Eint RadStep(HierarchyEntry *ThisGrid, Eint eta_set);
  Eint ChemStep(HierarchyEntry *ThisGrid, Real thisdt, Real tcur);
  Eint ChemBounds(HierarchyEntry *ThisGrid);

 public:
  // boundary type in each dimension, face:
  //    0->periodic
  //    1->dirichlet
  //    2->neumann
  Eint BdryType[3][2];

  ///////////////////////////////////////
  // FLD-Specific Routines

  // Constructor
  gFLDSplit();

  // Destructor
  ~gFLDSplit();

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

  // Fill in initial guess for time-evolved solution
  Eint InitialGuess(EnzoVector *uvec);

  // Return the maximum rad-hydro time step size
  Real ComputeTimeStep(EnzoVector *uold, EnzoVector *unew, Eint flag);
};

#endif
#endif
