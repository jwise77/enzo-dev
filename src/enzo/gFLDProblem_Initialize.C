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
/  Gray Flux-Limited Diffusion Implicit Problem Class problem 
/  initialization routine
/
/  written by: Daniel Reynolds
/  date:       September, 2006
/  modified1:  June 12, 2007 by John Hayes; added code to scan for MarshakParms
/              input data.
/
/  PURPOSE: Allocates all necessary internal memory for problem 
/           definition and associated linear solver.  This begins the
/           interface between Enzo and the FLD solver module, so any
/           and all grid/index transformations must be performed and 
/           stored here.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDProblem.h"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"

#include "phys_constants.h"
#include "EnzoParamIO.h"

// character strings
EXTERN char outfilename[];

// function prototypes
int InitializeRateData(FLOAT Time);

// Problem initializer prototypes
int CosmoIonizationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData, int local);
int RadHydroStreamTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                 TopGridData &MetaData, int local);
int RadHydroRadShockInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, int local);
int RadHydroPulseTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int RadHydroGreyMarshakWaveInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                      TopGridData &MetaData, int local);
int RadHydroConstTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int RHIonizationTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, int local);
int RHIonizationSteepInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int RHIonizationClumpInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);

// Initialize the gray flux-limited diffusion (gFLD) implicit problem and its solver state.
//
// Purpose & Pipeline Role:
//   Called once during problem setup prior to gFLDProblem::Evolve to bind this MPI rank's
//   top-level grid, ingest RadHydro runtime parameters, allocate solver vectors and HYPRE
//   Struct objects, cache CGS-rescaled chemistry/cooling tables, evaluate radiation spectrum
//   integrals, invoke the ProblemType initializer, and register radiation boundary conditions.
//
// Governing Physics, Discretization & References:
//   Couples single-group gray radiation energy density (Er), specific gas energy correction
//   (ec), and Nchem primordial species ({HI, HeI, HeII}) via theta-method implicit stepping
//   (theta = 1 backward Euler, 0.5 Crank-Nicolson, 0 forward Euler) with Levermore-Pomraning,
//   Larsen, or ZEUS flux limiters (LimType 0..4). Nonlinear systems are solved by an inexact
//   Newton-Krylov method with HYPRE Struct Schur-complement preconditioning (Reynolds et al.
//   2009, J. Comput. Phys. 228, 6833).
//
// Algorithm Steps:
//   Step 1: Locate this rank's top-level grid and set MPI layout, location, and NBors.
//   Step 2: Initialize default physics, opacity, chemistry, and nonlinear/HYPRE parameters.
//   Step 3: Broadcast and parse RadHydroParameterFname plus Marshak/ionization inputs.
//   Step 4: Validate BCs/parameters and compute local/global dimensions, dx, and HYPRE indices.
//   Step 5: Allocate EnzoVectors, workspace arrays, InexactNewtonSolver, and CGS rate tables.
//   Step 6: Compute radiation spectrum integrals and build HYPRE Struct grid/stencil/matrix.
//   Step 7: Dispatch ProblemType initializer, set face BCs, and log parameters on rank 0.
//
// Residency & Invariants:
//   Host-only setup assuming one top-level grid per MPI rank. Parameter file reads and output
//   logging run on ROOT_PROCESSOR only (broadcast via enzo::read_text_file_rank0_bcast).
//   Private cgs_* vectors never mutate global RateData/CoolData tables. Initializes dt = 0 and
//   stores initdt as the grid's initial MaxRadiationDt.
int gFLDProblem::Initialize(HierarchyEntry &TopGrid, TopGridData &MetaData) {
  if (debug)
    enzo::print("Entering gFLDProblem::Initialize routine\n");

  // Step 1: Locate the top-level grid owned by this MPI rank and cache Cartesian topology.
  // find the grid corresponding to this process from the Hierarcy
  HierarchyEntry *ThisGrid = &TopGrid;
  int i, dim, face, foundgrid = 0;
  for (; ThisGrid != NULL; ThisGrid = ThisGrid->NextGridThisLevel) {
    if (MyProcessorNumber == ThisGrid->GridData->ReturnProcessorNumber()) {
      foundgrid = 1;
      break;
    }
  }
  if (foundgrid == 0) {
    enzo::print("FLD Initialize ERROR: p{} could not locate his grid\n", MyProcessorNumber);
    ENZO_FAIL("Error in gFLDProblem_Initialize");
  }

#ifndef MPI_INT
  // in case MPI is not included
  int MPI_PROC_NULL = -3;
#ifdef USE_HYPRE
  int MPI_COMM_WORLD = 0;
#endif
#endif

  // set rank of self-gravity problem to 3
  //   rank = 3;
  rank = MetaData.TopGridRank;

  // get processor layout from Grid
  for (dim = 0; dim < rank; dim++)
    layout[dim] = ThisGrid->GridData->GetProcessorLayout(dim);

  // get processor location in MPI grid
  for (dim = 0; dim < rank; dim++)
    location[dim] = ThisGrid->GridData->GetProcessorLocation(dim);

  // get neighbor information from grid
  for (dim = 0; dim < rank; dim++)
    for (face = 0; face < 2; face++)
      NBors[dim][face] = ThisGrid->GridData->GetProcessorNeighbors(dim, face);

  //   if (debug)  printf("  Initialize: setting default parameters\n");

  // Step 2: Initialize default module, opacity, chemistry, and nonlinear/HYPRE parameters.
  Nchem = 1;                          // hydrogen only
  Model = 1;                          // case-B HII recombination coefficient
  HFrac = 1.0;                        // all Hydrogen
  ESpectrum = 1;                      // T=10^5 blackbody spectrum
  theta = 1.0;                        // backwards euler implicit time discret.
  dtnorm = 2.0;                       // use 2-norm for time step estimation
  LimType = 4;                        // ZEUS limiter
  ErScale = 1.0;                      // no radiation equation scaling
  ecScale = 1.0;                      // no energy equation scaling
  NiScale = 1.0;                      // no chemistry equation scaling
  for (dim = 0; dim < rank; dim++)    // set default radiation boundaries to
    for (face = 0; face < 2; face++)  //   periodic in each direction
      BdryType[dim][face] = 0;

  // set default opacity parameters
  //   opacities computed as C0 * (rho/C1)^C2 & (T/C3)^C4
  PlanckOpacityC0 = 1.0;
  PlanckOpacityC1 = 1.0;
  PlanckOpacityC2 = 0.0;
  PlanckOpacityC3 = 1.0;
  PlanckOpacityC4 = 0.0;
  EnergyOpacityC0 = 1.0;
  EnergyOpacityC1 = 1.0;
  EnergyOpacityC2 = 0.0;
  EnergyOpacityC3 = 1.0;
  EnergyOpacityC4 = 0.0;

  // set default solver parameters
  approx_jac = 0;                // analytical jacobian
  initial_guess = 0;             // previous time step
  AnalyticChem = 1;              // use analytical QSS approach
  newt_linesearch = 1;           // use a linesearch in the Newton solver
  newt_maxit = 20;               // 20 Newton iterations
  newt_norm = 0;                 // standard RMS norm
  newt_INconst = 1.0e-8;         // inexact Newton forcing constant
  newt_tol = 1.0e-6;             // default nonlinear tolerance
  newt_MinLinesearch = 1.0e-12;  // minimum linesearch step length
  sol_relch = 0;                 // HYPRE relative change stopping crit.
  sol_printl = 1;                // HYPRE print level
  sol_log = 1;                   // HYPRE logging level
  sol_zeroguess = 1;             // HYPRE uses a zero initial guess
  sol_maxit = 50;                // HYPRE max multigrid iters
  sol_rlxtype = 1;               // HYPRE relaxation type
  sol_npre = 1;                  // HYPRE num pre-smoothing steps
  sol_npost = 1;                 // HYPRE num post-smoothing steps

  // set default chemistry constants
  hnu0_HI = 13.6;    // ionization energy of HI   [eV]
  hnu0_HeI = 24.6;   // ionization energy of HeI  [eV]
  hnu0_HeII = 54.4;  // ionization energy of HeII [eV]

  //   if (debug)  printf("  Initialize: checking input file\n");

  // Step 3: Read RadHydroParameterFname on rank 0, broadcast it, and override defaults.
  ////////////////////////////////
  // if input file present, over-write defaults with module inputs
  char line[MAX_LINE_LENGTH];
  int numMarshakParms = 1;

  // check whether input file is non-null
  if (MetaData.RadHydroParameterFname != NULL) {
    std::string param_text;
    if (!enzo::read_text_file_rank0_bcast(MetaData.RadHydroParameterFname, param_text)) {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "Error opening RadHydro parameter file {}, using defaults\n",
                    MetaData.RadHydroParameterFname);
      }
    } else {
      enzo::MemoryLineReader reader(param_text);
      // read until out of lines
      while (reader.getline(line, MAX_LINE_LENGTH)) {
        enzo::read_param(line, "RadHydroESpectrum", ESpectrum);
        enzo::read_param(line, "RadHydroChemistry", Nchem);
        enzo::read_param(line, "RadHydroHFraction", HFrac);
        enzo::read_param(line, "RadHydroModel", Model);
        enzo::read_param(line, "RadHydroMaxDt", maxdt);
        enzo::read_param(line, "RadHydroMinDt", mindt);
        enzo::read_param(line, "RadHydroInitDt", initdt);
        enzo::read_param(line, "RadHydroDtNorm", dtnorm);
        enzo::read_param(line, "RadHydroDtRadFac", dtfac[0]);
        enzo::read_param(line, "RadHydroDtGasFac", dtfac[1]);
        enzo::read_param(line, "RadHydroDtChemFac", dtfac[2]);
        enzo::read_param(line, "RadiationScaling", ErScale);
        enzo::read_param(line, "EnergyCorrectionScaling", ecScale);
        enzo::read_param(line, "ChemistryScaling", NiScale);
        enzo::read_param(line, "RadHydroTheta", theta);
        enzo::read_param(line, "RadHydroLimiterType", LimType);
        enzo::read_param_array(line, "RadiationBoundaryX0Faces", BdryType[0], 2);
        if (rank > 1) {
          enzo::read_param_array(line, "RadiationBoundaryX1Faces", BdryType[1], 2);
          if (rank > 2) {
            enzo::read_param_array(line, "RadiationBoundaryX2Faces", BdryType[2], 2);
          }
        }
        // Nonlinear/inexact-Newton and HYPRE geometric-multigrid solver controls.
        enzo::read_param(line, "RadHydroAprxJacobian", approx_jac);
        enzo::read_param(line, "RadHydroInitialGuess", initial_guess);
        enzo::read_param(line, "RadHydroAnalyticChem", AnalyticChem);
        enzo::read_param(line, "RadHydroNewtLinesearch", newt_linesearch);
        enzo::read_param(line, "RadHydroNewtIters", newt_maxit);
        enzo::read_param(line, "RadHydroNewtNorm", newt_norm);
        enzo::read_param(line, "RadHydroINConst", newt_INconst);
        enzo::read_param(line, "RadHydroNewtTolerance", newt_tol);
        enzo::read_param(line, "RadHydroMinLinesearch", newt_MinLinesearch);
        enzo::read_param(line, "RadHydroMaxMGIters", sol_maxit);
        enzo::read_param(line, "RadHydroMGRelaxType", sol_rlxtype);
        enzo::read_param(line, "RadHydroMGPreRelax", sol_npre);
        enzo::read_param(line, "RadHydroMGPostRelax", sol_npost);
        // Power-law Planck and energy-mean opacity coefficients: C0*(rho/C1)^C2*(T/C3)^C4.
        enzo::read_param(line, "PlanckOpacityC0", PlanckOpacityC0);
        enzo::read_param(line, "PlanckOpacityC1", PlanckOpacityC1);
        enzo::read_param(line, "PlanckOpacityC2", PlanckOpacityC2);
        enzo::read_param(line, "PlanckOpacityC3", PlanckOpacityC3);
        enzo::read_param(line, "PlanckOpacityC4", PlanckOpacityC4);
        enzo::read_param(line, "EnergyOpacityC0", EnergyOpacityC0);
        enzo::read_param(line, "EnergyOpacityC1", EnergyOpacityC1);
        enzo::read_param(line, "EnergyOpacityC2", EnergyOpacityC2);
        enzo::read_param(line, "EnergyOpacityC3", EnergyOpacityC3);
        enzo::read_param(line, "EnergyOpacityC4", EnergyOpacityC4);

      }  // end loop over file lines

      // if doing a Marshak-type problem (20 <= Model < 30), input
      // additional Marshak parameters from the input file
      if (Model >= 20 && Model <= 29) {
        MarshakParms = new Real[numMarshakParms];
        reader.rewind();
        while (reader.getline(line, MAX_LINE_LENGTH)) {
          enzo::read_param(line, "SuOlsonGreyEps", MarshakParms[0]);
        }  // end loop over file lines
        //         if (debug) printf("gFLDProblem_Initialize: SuOlsonGreyEps = %g\n",MarshakParms[0]);
      }  // end Model IF statement

      // if doing an ionization problem (ProblemTypes 410-415),
      // input additional parameters
      reader.rewind();
      if ((ProblemType >= 410) && (ProblemType <= 415)) {
        IonizationParms[0] = 0.0;  // set defaults
        IonizationParms[1] = 0.0;
        IonizationParms[2] = 0.0;
        IonizationParms[3] = 0.0;
        IonizationParms[4] = 0.0;
        while (reader.getline(line, MAX_LINE_LENGTH)) {
          enzo::read_param(line, "NGammaDot", IonizationParms[0]);
          enzo::read_param(line, "EtaRadius", IonizationParms[1]);
          enzo::read_param_multi(line, "EtaCenter", IonizationParms[2], IonizationParms[3],
                                 IonizationParms[4]);
        }  // end loop over file lines
        if (debug) {
          enzo::print("gFLDProblem_Initialize: NGammaDot = {:g}\n", IonizationParms[0]);
          enzo::print("gFLDProblem_Initialize: EtaRadius = {:g}\n", IonizationParms[1]);
          enzo::print("gFLDProblem_Initialize: EtaCenter = {:g} {:g} {:g}\n", IonizationParms[2],
                      IonizationParms[3], IonizationParms[4]);
        }
      }  // end ProblemType IF statement
    }  // end successful file open
  }  // end if file name exists

  //   if (debug)  printf("  Initialize: verifying inputs\n");

  ////////////////////////////////

  // Step 4: Validate BCs/parameters and compute subdomain bounds, dx, and HYPRE indices.
  // check that these give appropriate values, otherwise set dim to periodic
  for (dim = 0; dim < rank; dim++)
    for (face = 0; face < 2; face++)
      /// ADD NEW BOUNDARY CONDITION TYPES HERE!
      if ((BdryType[dim][face] < 0) || (BdryType[dim][face] > 2)) {
        enzo::print(stderr,
                    "gFLDProblem_Initialize Warning: re-setting BC to periodic, dim {}, face {}\n",
                    dim, face);
        BdryType[dim][face] = 0;
      }

  // check that periodic faces match
  for (dim = 0; dim < rank; dim++)
    if ((BdryType[dim][0] * BdryType[dim][1] == 0) && (BdryType[dim][0] + BdryType[dim][1] != 0)) {
      enzo::print(stderr, "gFLDProblem_Initialize Warning: non-matching periodic BCs, dim {}\n",
                  dim);
      BdryType[dim][0] = 0;
      BdryType[dim][1] = 0;
    }

  // ensure that new EBdryVals array pointers are set to NULL
  for (dim = 0; dim < rank; dim++)
    for (face = 0; face < 2; face++)
      EBdryVals[dim][face] = NULL;

  //   if (debug)  printf("  Initialize: setting up subdomain information\n");

  // set up subdomain information
  //   EdgeVals gives the location of the left/right edge of the
  //      domain (no bdry) -- start with Enzo grid size
  for (dim = 0; dim < rank; dim++) {
    EdgeVals[dim][0] = ThisGrid->GridData->GetGridLeftEdge(dim);
    EdgeVals[dim][1] = ThisGrid->GridData->GetGridRightEdge(dim);
  }

  //   LocDims holds the dimensions of the local domain,
  //   active cells only (no ghost or boundary cells)
  for (dim = 0; dim < rank; dim++)
    LocDims[dim] =
        ThisGrid->GridData->GetGridEndIndex(dim) - ThisGrid->GridData->GetGridStartIndex(dim) + 1;

  // Nchem gives the number of chemical species
  if ((Nchem < 0) || (Nchem > 10)) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal Nchem = {}\n", Nchem);
    enzo::print(stderr, "   re-setting Nchem to 0\n");
    Nchem = 0;  // default is no chemistry
  }

  // RadHydroHFraction must be between 0 and 1
  if ((HFrac < 0.0) || (HFrac > 1.0)) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal RadHydroHFraction = {:g}\n", HFrac);
    enzo::print(stderr, "   re-setting to 1.0\n");
    HFrac = 1.0;  // default is all Hydrogen
  }

  // LimType gives the limiter formula to use (see header)
  // Note: warning text reports 4 (ZEUS) while the fallback assignment selects 0 (LP).
  if ((LimType < 0) || (LimType > 4)) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal LimType = {}\n", LimType);
    enzo::print(stderr, "   re-setting LimType to 4 (ZEUS)\n");
    LimType = 0;  // default is ZEUS limiter
  }

  // check that AnalyticChem is enabled for this Model
  if ((AnalyticChem) && (((Model != 1) && (Model != 4)) || (Nchem == 0))) {
    AnalyticChem = 0;  // disable AnalyticChem for this problem
  }

  // AnalyticChem requires an approximate Jacobian
  if ((AnalyticChem) && (approx_jac == 0)) {
    approx_jac = 1;  // turn on approximate Jacobian
  }

  // maxdt gives the maximum radiation time step size
  if (maxdt <= 0.0) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal MaxDt = {:g}\n", maxdt);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    maxdt = huge_number;  // default is no limit
  }

  // mindt gives the minimum radiation time step size
  if (mindt < 0.0) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal MinDt = {:g}\n", mindt);
    enzo::print(stderr, "   re-setting to {:g}\n", 0.0);
    mindt = 0.0;  // default is 0.0
  }

  // initdt gives the initial time step size
  if (initdt <= 0.0) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal InitDt = {:g}\n", initdt);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    initdt = huge_number;  // default is no limit
  }

  // dt gives the time step size (initialize to zero)
  dt = 0.0;

  // a, adot give cosmological expansion & rate
  a = 1.0;
  adot = 0.0;

  // *Scale give variable scalings for implicit solver
  if (ErScale <= 0.0) {
    enzo::print(stderr, "Initialize: illegal RadiationScaling = {:g}\n", ErScale);
    enzo::print(stderr, "   re-setting to 1.0\n");
    ErScale = 1.0;  // default is no scaling
  }
  if (ecScale <= 0.0) {
    enzo::print(stderr, "Initialize: illegal EnergyCorrectionScaling = {:g}\n", ecScale);
    enzo::print(stderr, "   re-setting to 1.0\n");
    ecScale = 1.0;  // default is no scaling
  }
  if (NiScale <= 0.0) {
    enzo::print(stderr, "Initialize: illegal ChemistryScaling = {:g}\n", NiScale);
    enzo::print(stderr, "   re-setting to 1.0\n");
    NiScale = 1.0;  // default is no scaling
  }
  if (debug)
    enzo::print("gFLDProblem::Initialize p{}: ErScale = {:g}, ecScale = {:g}, NiScale = {:g}\n",
                MyProcessorNumber, ErScale, ecScale, NiScale);

  // dtfac gives the desired percent change in values per step
  if (dtfac[0] <= 0.0) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal DtRadFac = {:g}\n", dtfac[0]);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    dtfac[0] = huge_number;  // default is no limit
  }
  if (dtfac[1] <= 0.0) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal DtGasFac = {:g}\n", dtfac[1]);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    dtfac[1] = huge_number;  // default is no limit
  }
  if (dtfac[2] <= 0.0) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal DtChemFac = {:g}\n", dtfac[2]);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    dtfac[2] = huge_number;  // default is no limit
  }

  // dtnorm gives the norm for calculating allowed relative change per step
  if (dtnorm < 0.0) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal DtNorm = {:g}\n", dtnorm);
    enzo::print(stderr, "   re-setting to 2.0 (2-norm)\n");
    dtnorm = 2.0;  // default is 2-norm
  }

  // Theta gives the implicit time-stepping method (1->BE, 0.5->CN, 0->FE)
  if ((theta < 0.0) || (theta > 1.0)) {
    enzo::print(stderr, "gFLDProblem Initialize: illegal theta = {:g}\n", theta);
    enzo::print(stderr, "   re-setting theta to 1.0 (Backwards Euler)\n");
    theta = 1.0;  // default is backwards Euler
  }

  // set flags denoting if this processor is on the external boundary
  for (dim = 0; dim < rank; dim++) {
    if (layout[dim] == 0) {
      OnBdry[dim][0] = OnBdry[dim][1] = true;
    } else {
      OnBdry[dim][0] = (location[dim] == 0);
      OnBdry[dim][1] = (location[dim] == layout[dim] - 1);
    }
  }
  if (debug) {
    enzo::print("gFLDProblem::Initialize p{}: rank = {}, Nchem = {}, HFrac = {:g}\n",
                MyProcessorNumber, rank, Nchem, HFrac);
    enzo::print("gFLDProblem::Initialize p{}: layout = ({},{},{})\n", MyProcessorNumber, layout[0],
                layout[1], layout[2]);
    enzo::print("gFLDProblem::Initialize p{}: location = ({},{},{})\n", MyProcessorNumber,
                location[0], location[1], location[2]);
  }

  //   for non-periodic domain, unset neighbor info.
  for (dim = 0; dim < rank; dim++) {
    if ((OnBdry[dim][0]) && (BdryType[dim][0] != 0))
      NBors[dim][0] = MPI_PROC_NULL;
    if ((OnBdry[dim][1]) && (BdryType[dim][1] != 0))
      NBors[dim][1] = MPI_PROC_NULL;
  }
  if (debug) {
    enzo::print("gFLDProblem::Initialize p{}: EdgeVals = ({:g}:{:g},{:g}:{:g},{:g}:{:g})\n",
                MyProcessorNumber, EdgeVals[0][0], EdgeVals[0][1], EdgeVals[1][0], EdgeVals[1][1],
                EdgeVals[2][0], EdgeVals[2][1]);
    enzo::print("gFLDProblem::Initialize p{}: OnBdry = ({}:{},{}:{},{}:{})\n", MyProcessorNumber,
                int(OnBdry[0][0]), int(OnBdry[0][1]), int(OnBdry[1][0]), int(OnBdry[1][1]),
                int(OnBdry[2][0]), int(OnBdry[2][1]));
    enzo::print("gFLDProblem::Initialize p{}: BdryType = ({}:{},{}:{},{}:{})\n", MyProcessorNumber,
                BdryType[0][0], BdryType[0][1], BdryType[1][0], BdryType[1][1], BdryType[2][0],
                BdryType[2][1]);
    enzo::print("gFLDProblem::Initialize p{}: NBors = ({}:{},{}:{},{}:{})\n", MyProcessorNumber,
                NBors[0][0], NBors[0][1], NBors[1][0], NBors[1][1], NBors[2][0], NBors[2][1]);
  }

  // set initial time step into TopGrid
  ThisGrid->GridData->SetMaxRadiationDt(initdt);

  // compute global dimension information
  for (dim = 0; dim < rank; dim++)
    GlobDims[dim] = MetaData.TopGridDims[dim];

  // dx gives grid cell size (comoving, normalized units)
  for (dim = 0; dim < rank; dim++)
    dx[dim] = (EdgeVals[dim][1] - EdgeVals[dim][0]) / LocDims[dim];

  // compute global index information for this subdomain
  Real fCellsLeft;
  for (dim = 0; dim < rank; dim++) {
    // the global indexing is easy if we're at the left edge
    if (location[dim] == 0)
      SolvIndices[dim][0] = 0;

    // otherwise we compute the number of intervening cells to left edge
    else {
      // get floating point value for number of cells
      fCellsLeft = (EdgeVals[dim][0] - DomainLeftEdge[dim]) / dx[dim];

      // round floating point value to closest integer
      SolvIndices[dim][0] =
          (long)(fCellsLeft >= 0.0) ? (trunc(fCellsLeft + 0.5)) : (trunc(fCellsLeft - 0.5));
    }

    // add on local size to obtain right edge indices
    SolvIndices[dim][1] = SolvIndices[dim][0] + LocDims[dim] - 1;
  }

  // adjust SolvIndices, SolvOff for Dirichlet boundary zones
  for (dim = 0; dim < rank; dim++) {
    SolvOff[dim] = 0;
    if (OnBdry[dim][0] && (BdryType[dim][0] == 1)) {
      SolvIndices[dim][0] -= 1;
      SolvOff[dim] = 1;
    }
    if (OnBdry[dim][1] && (BdryType[dim][1] == 1))
      SolvIndices[dim][1] += 1;
  }

  // store local array sizes (active + ghost)
  for (dim = 0; dim < rank; dim++)
    ArrDims[dim] = LocDims[dim] + 2 * NumberOfGhostZones;

  if (debug) {
    enzo::print("gFLDProblem::Initialize p{}: SolvIndices = ({}:{},{}:{},{}:{})\n",
                MyProcessorNumber, SolvIndices[0][0], SolvIndices[0][1], SolvIndices[1][0],
                SolvIndices[1][1], SolvIndices[2][0], SolvIndices[2][1]);
    enzo::print("gFLDProblem::Initialize p{}: SolvOff = ({},{},{})\n", MyProcessorNumber,
                SolvOff[0], SolvOff[1], SolvOff[2]);
    enzo::print("gFLDProblem::Initialize p{}: LocDims = ({},{},{})\n", MyProcessorNumber,
                LocDims[0], LocDims[1], LocDims[2]);
    enzo::print("gFLDProblem::Initialize p{}: ArrDims = ({},{},{})\n", MyProcessorNumber,
                ArrDims[0], ArrDims[1], ArrDims[2]);
  }

  //   if (debug)  printf("  Initialize: setting up EnzoVectors\n");

  // Step 5: Allocate EnzoVectors, workspace arrays, InexactNewtonSolver, and CGS rate tables.
  // set up vector container for previous time step (empty data)
  int xghosts = NumberOfGhostZones, yghosts = 0, zghosts = 0;
  if (rank > 1) {
    yghosts = NumberOfGhostZones;
    if (rank > 2) {
      zghosts = NumberOfGhostZones;
    }
  }
  int empty = 1;
  U0 = new EnzoVector(LocDims[0], LocDims[1], LocDims[2], xghosts, xghosts, yghosts, yghosts,
                      zghosts, zghosts, 2 + Nchem, NBors[0][0], NBors[0][1], NBors[1][0],
                      NBors[1][1], NBors[2][0], NBors[2][1], empty);
  GhDims[0][0] = xghosts;
  GhDims[0][1] = xghosts;
  GhDims[1][0] = yghosts;
  GhDims[1][1] = yghosts;
  GhDims[2][0] = zghosts;
  GhDims[2][1] = zghosts;

  if (debug)
    enzo::print("gFLDProblem::Initialize p{}: GhDims = ({}:{},{}:{},{}:{})\n", MyProcessorNumber,
                GhDims[0][0], GhDims[0][1], GhDims[1][0], GhDims[1][1], GhDims[2][0], GhDims[2][1]);

  // set up vectors for temporary storage and Jacobian components
  sol = U0->clone();
  tmp1 = U0->clone();
  tmp2 = U0->clone();
  tmp3 = U0->clone();
  rhs = U0->clone();
  rhs0 = U0->clone();
  extsrc = U0->clone();
  FluidEnergyCorrection = new Real[ArrDims[0] * ArrDims[1] * ArrDims[2]];
  Temp = new Real[ArrDims[0] * ArrDims[1] * ArrDims[2]];
  OpacityP = new Real[ArrDims[0] * ArrDims[1] * ArrDims[2]];
  OpacityE = new Real[ArrDims[0] * ArrDims[1] * ArrDims[2]];
  //   Eta = new float[ArrDims[0]*ArrDims[1]*ArrDims[2]];
  L = (EnzoVector **)new EnzoVector *[2 + Nchem];
  for (i = 0; i < (2 + Nchem); i++)
    L[i] = U0->clone();

  // set up InexactNewton solver
  INSolve = new InexactNewtonSolver(sol);

  //   if (debug)  printf("  Initialize: setting up CoolData object\n");

  // ensure that CoolData object has been set up
  if (CoolData.ceHI == NULL)
    if (InitializeRateData(MetaData.Time) == FAIL)
      ENZO_FAIL("Error in InitializeRateData.");
  // copy and rescale rates into private CGS tables (never mutate global RateData/CoolData)
  {
    DenUnits = LenUnits = TempUnits = TimeUnits = VelUnits = MassUnits = aUnits = 1.0;
    if (GetUnits(&DenUnits, &LenUnits, &TempUnits, &TimeUnits, &VelUnits, &MassUnits,
                 MetaData.Time) == FAIL)
      ENZO_FAIL("Error in GetUnits.");
    a = 1.0;
    adot = 0.0;
    if (ComovingCoordinates) {
      if (CosmologyComputeExpansionFactor(MetaData.Time, &a, &adot) == FAIL)
        ENZO_FAIL("Error in CosmologyComputeExpansionFactor.");
      aUnits = 1.0 / (1.0 + InitialRedshift);
    }
    // Compute code-to-CGS inverse factors at MetaData.Time: kunit [cm^3 s^-1] for
    // two-body chemistry rates and coolunit [erg cm^3 s^-1] for cooling tables.
    const Real tbase1 = TimeUnits;
    const Real xbase1 = LenUnits / (a * aUnits);
    const Real dbase1 = DenUnits * a * a * a * aUnits * aUnits * aUnits;
    const Real kunit = (aUnits * aUnits * aUnits * mh) / (dbase1 * tbase1);
    const Real coolunit = (aUnits * aUnits * aUnits * aUnits * aUnits * xbase1 * xbase1 * mh * mh) /
                          (tbase1 * tbase1 * tbase1 * dbase1);
    const std::size_t nbins = static_cast<std::size_t>(CoolData.NumberOfTemperatureBins);
    // Map each global RateData/CoolData array to its private cgs_* vector without
    // mutating shared globals, leaving tables invariant across subsequent steps.
    struct RateCopySpec {
      std::vector<Real> *dst;
      const Real *src;
      Real scale;
    };
    const RateCopySpec specs[] = {
        {&cgs_k1, RateData.k1, kunit},
        {&cgs_k2, RateData.k2, kunit},
        {&cgs_k3, RateData.k3, kunit},
        {&cgs_k4, RateData.k4, kunit},
        {&cgs_k5, RateData.k5, kunit},
        {&cgs_k6, RateData.k6, kunit},
        {&cgs_ceHI, CoolData.ceHI, coolunit},
        {&cgs_ceHeI, CoolData.ceHeI, coolunit},
        {&cgs_ceHeII, CoolData.ceHeII, coolunit},
        {&cgs_ciHI, CoolData.ciHI, coolunit},
        {&cgs_ciHeI, CoolData.ciHeI, coolunit},
        {&cgs_ciHeIS, CoolData.ciHeIS, coolunit},
        {&cgs_ciHeII, CoolData.ciHeII, coolunit},
        {&cgs_reHII, CoolData.reHII, coolunit},
        {&cgs_reHeII1, CoolData.reHeII1, coolunit},
        {&cgs_reHeII2, CoolData.reHeII2, coolunit},
        {&cgs_reHeIII, CoolData.reHeIII, coolunit},
        {&cgs_brem, CoolData.brem, coolunit},
    };
    // Resize and rescale every tabulated array, plus scalar Compton/photoheating terms.
    for (const RateCopySpec &sp : specs) {
      sp.dst->resize(nbins);
      for (std::size_t bi = 0; bi < nbins; ++bi) {
        (*sp.dst)[bi] = sp.src[bi] * sp.scale;
      }
    }
    cgs_comp = CoolData.comp * coolunit;
    cgs_piHI = CoolData.piHI * coolunit;
    cgs_piHeI = CoolData.piHeI * coolunit;
    cgs_piHeII = CoolData.piHeII * coolunit;
  }

  //   if (debug)  printf("  Initialize: computing radiation spectrum integrals\n");

  // Step 6: Compute radiation energy spectrum integrals and assemble HYPRE Struct objects.
  if (this->ComputeRadiationIntegrals() == FAIL)
    ENZO_FAIL("gFLDProblem::Initialize Error in computing radiation spectrum integrals");

  //   if (debug)  printf("  Initialize: initializing HYPRE data structures\n");

#ifdef USE_HYPRE
  // initialize HYPRE stuff
  //    initialize the diagnostic information
  totIters = 0;

  //   if (debug)  printf("     HYPRE_StructGridCreate\n");

  //    set up the grid
  //       create the grid object
  HYPRE_StructGridCreate(MPI_COMM_WORLD, rank, &grid);

  //   if (debug)  printf("     HYPRE_StructGridSetExtents\n");

  //       set my grid extents as if we have one part with multiple boxes.
  //       Have each processor describe it's own global extents
  std::int32_t ilower[3] = {SolvIndices[0][0], SolvIndices[1][0], SolvIndices[2][0]};
  std::int32_t iupper[3] = {SolvIndices[0][1], SolvIndices[1][1], SolvIndices[2][1]};
  HYPRE_StructGridSetExtents(grid, ilower, iupper);

  //   if (debug)  printf("     HYPRE_StructGridSetPeriodic\n");

  //       set grid periodicity
  std::int32_t periodicity[3] = {0, 0, 0};
  if (BdryType[0][0] == 0)
    periodicity[0] = GlobDims[0];
  if (BdryType[1][0] == 0)
    periodicity[1] = GlobDims[1];
  if (BdryType[2][0] == 0)
    periodicity[2] = GlobDims[2];
  HYPRE_StructGridSetPeriodic(grid, periodicity);

  //   if (debug)  printf("     HYPRE_StructGridAssemble\n");

  //       assemble the grid
  HYPRE_StructGridAssemble(grid);

  //   if (debug)  printf("     HYPRE_StructStencilCreate\n");

  //   set up the stencil
  if (rank == 1)
    stSize = 3;
  else if (rank == 2)
    stSize = 5;
  else
    stSize = 7;
  HYPRE_StructStencilCreate(rank, stSize, &stencil);

  //   if (debug)  printf("     HYPRE_StructStencilSetElement\n");

  //      set stencil entries
  std::int32_t offset[3];
  std::int32_t stentry = 0;
  //         dependency to x2 left
  if (rank == 3) {
    offset[0] = 0;
    offset[1] = 0;
    offset[2] = -1;
    HYPRE_StructStencilSetElement(stencil, stentry++, offset);
  }
  //         dependency to x1 left
  if (rank >= 2) {
    offset[0] = 0;
    offset[1] = -1;
    offset[2] = 0;
    HYPRE_StructStencilSetElement(stencil, stentry++, offset);
  }
  //         dependency to x0 left
  offset[0] = -1;
  offset[1] = 0;
  offset[2] = 0;
  HYPRE_StructStencilSetElement(stencil, stentry++, offset);
  //         dependency to self
  offset[0] = 0;
  offset[1] = 0;
  offset[2] = 0;
  HYPRE_StructStencilSetElement(stencil, stentry++, offset);
  //         dependency to x0 right
  offset[0] = 1;
  offset[1] = 0;
  offset[2] = 0;
  HYPRE_StructStencilSetElement(stencil, stentry++, offset);
  //         dependency to x1 right
  if (rank >= 2) {
    offset[0] = 0;
    offset[1] = 1;
    offset[2] = 0;
    HYPRE_StructStencilSetElement(stencil, stentry++, offset);
  }
  //         dependency to x2 right
  if (rank == 3) {
    offset[0] = 0;
    offset[1] = 0;
    offset[2] = 1;
    HYPRE_StructStencilSetElement(stencil, stentry++, offset);
  }

  //   if (debug)  printf("     HYPRE_Struct{Matrix/Vector}*\n");

  //   allocate temporary arrays
  int Nx = (SolvIndices[0][1] - SolvIndices[0][0] + 1);
  int Ny = (SolvIndices[1][1] - SolvIndices[1][0] + 1);
  int Nz = (SolvIndices[2][1] - SolvIndices[2][0] + 1);
  Ptmpvec = new double[stSize * Nx * Ny * Nz];
  HYPREbuff = new double[Nx];
  HYPRE_StructMatrixCreate(MPI_COMM_WORLD, grid, stencil, &P);
  HYPRE_StructMatrixInitialize(P);
  HYPRE_StructVectorCreate(MPI_COMM_WORLD, grid, &rhsvec);
  HYPRE_StructVectorInitialize(rhsvec);
  HYPRE_StructVectorCreate(MPI_COMM_WORLD, grid, &solvec);
  HYPRE_StructVectorInitialize(solvec);

#else  // ifdef USE_HYPRE

  ENZO_FAIL("gFLDProblem_Initialize ERROR: module requires USE_HYPRE to be set!");

#endif

  //   if (debug)  printf("  Initialize: checking MG solver parameters\n");

  //   check MG solver parameters
  if (sol_maxit < 0) {
    enzo::print(stderr, "Illegal RadHydroMaxMGIters = {}. Setting to 20\n", sol_maxit);
    sol_maxit = 20;
  }
  if ((sol_rlxtype < 0) || (sol_rlxtype > 3)) {
    enzo::print(stderr, "Illegal RadHydroMGRelaxType = {}. Setting to 1\n", sol_rlxtype);
    sol_rlxtype = 1;
  }
  if (sol_npre < 1) {
    enzo::print(stderr, "Illegal RadHydroMGPreRelax = {}. Setting to 1\n", sol_npre);
    sol_npre = 1;
  }
  if (sol_npost < 1) {
    enzo::print(stderr, "Illegal RadHydroMGPostRelax = {}. Setting to 1\n", sol_npost);
    sol_npost = 1;
  }

  //   if (debug)  printf("  Initialize: checking Newton solver parameters\n");

  //   check Newton solver parameters
  if (newt_maxit < 1) {
    enzo::print(stderr, "Illegal RadHydroNewtIters = {}. Setting to 20\n", newt_maxit);
    newt_maxit = 20;
  }
  if ((newt_norm < 0) || (newt_norm > 5)) {
    enzo::print(stderr, "Illegal RadHydroNewtNorm = {}. Setting to 0\n", newt_norm);
    newt_norm = 0;
  }
  if ((newt_tol < 1.0e-15) || (newt_tol > 1.0)) {
    enzo::print(stderr, "Illegal RadHydroNewtTolerance = {:g}. Setting to 1e-4\n", newt_tol);
    newt_tol = 1.0e-4;
  }
  if ((newt_INconst <= 0.0e0) || (newt_INconst >= 1.)) {
    enzo::print(stderr, "Illegal RadHydroINConst = {:g}. Setting to 1.0e-8\n", newt_INconst);
    newt_INconst = 1.0e-8;
  }
  if ((newt_MinLinesearch < 1.0e-15) || (newt_MinLinesearch > 1.0e-3)) {
    enzo::print(stderr, "Illegal RadHydroMinLinesearch = {:g}. Setting to 1e-12\n",
                newt_MinLinesearch);
    newt_MinLinesearch = 1.0e-12;
  }
  // if linesearch enabled (default), force INconst to be small
  if ((newt_linesearch) && (newt_INconst > 1e-4)) {
    if (debug)
      enzo::print(
          "Warning: when using linesearch, RadHydroINConst should be small.  Resettingto 1.0e-4\n");
    newt_INconst = 1.0e-4;
  }

  //   if (debug)  printf("  Initialize: calling local problem initializers\n");

  // Step 7: Dispatch ProblemType initializer, set face BCs, and log parameters on rank 0.
  ////////////////////////////////
  // set up the boundary conditions on the radiation field,
  // depending on the ProblemType
  Real ZERO = 0.0;
  Real ONE = 1.0;
  Real SMALL = 1.0e-6;
  FILE *fptr = NULL;

  // set boundary conditions based on problem type
  // (default to homogeneous Dirichlet)
  switch (ProblemType) {
    // ODE test problem, set BCs based on input.
    // 0 implies periodic, otherwise set to homogeneous Dirichlet
    case 400:
      // first call local problem initializer (to allocate/setup local data)
      if (RadHydroConstTestInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RadHydroConstTestInitialize.");

      if (BdryType[0][0] != 0) {
        if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 left radiation BCs.");
        if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 right radiation BCs.");
      }
      if (MetaData.TopGridRank >= 2) {
        if (BdryType[1][0] != 0) {
          if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
            ENZO_FAIL("Error setting x1 left radiation BCs.");
          if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
            ENZO_FAIL("Error setting x1 right radiation BCs.");
        }
      }
      if (MetaData.TopGridRank == 3) {
        if (BdryType[2][0] != 0) {
          if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
            ENZO_FAIL("Error setting x2 left radiation BCs.");
          if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
            ENZO_FAIL("Error setting x2 right radiation BCs.");
        }
      }
      break;

    // Streaming test problem: set Dirichlet BC to value of 1.0,
    // or Neumann BC to value of 0.0; leave Periodic BC alone
    case 401:
      // first call local problem initializer (to allocate/setup local data)
      if (RadHydroStreamTestInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RadHydroStreamTestInitialize.");

      //   x0, left
      if (BdryType[0][0] == 1) {
        if (this->SetupBoundary(0, 0, 1, &ONE) == FAIL)
          ENZO_FAIL("Error setting x0 left radiation BCs.");
      } else if (BdryType[0][0] == 2) {
        if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 left radiation BCs.");
      }

      //   x0, right
      if (BdryType[0][1] == 1) {
        if (this->SetupBoundary(0, 1, 1, &ONE) == FAIL)
          ENZO_FAIL("Error setting x0 right radiation BCs.");
      } else if (BdryType[0][1] == 2) {
        if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 right radiation BCs.");
      }

      // Apply Dirichlet (1.0 normalized) or zero-flux Neumann BCs on transverse x1 faces.
      //   x1, left
      if (BdryType[1][0] == 1) {
        if (this->SetupBoundary(1, 0, 1, &ONE) == FAIL)
          ENZO_FAIL("Error setting x1 left radiation BCs.");
      } else if (BdryType[1][0] == 2) {
        if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x1 left radiation BCs.");
      }

      //   x1, right
      if (BdryType[1][1] == 1) {
        if (this->SetupBoundary(1, 1, 1, &ONE) == FAIL)
          ENZO_FAIL("Error setting x1 right radiation BCs.");
      } else if (BdryType[1][1] == 2) {
        if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x1 right radiation BCs.");
      }

      // Apply identical Dirichlet/Neumann BCs on x2 faces only for 3D top grids.
      //   x2, left
      if (MetaData.TopGridRank == 3) {
        if (BdryType[2][0] == 1) {
          if (this->SetupBoundary(2, 0, 1, &ONE) == FAIL)
            ENZO_FAIL("Error setting x2 left radiation BCs.");
        } else if (BdryType[2][0] == 2) {
          if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
            ENZO_FAIL("Error setting x2 left radiation BCs.");
        }

        //   x2, right
        if (BdryType[2][1] == 1) {
          if (this->SetupBoundary(2, 1, 1, &ONE) == FAIL)
            ENZO_FAIL("Error setting x2 right radiation BCs.");
        } else if (BdryType[2][1] == 2) {
          if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
            ENZO_FAIL("Error setting x2 right radiation BCs.");
        }
      }
      break;

    // Pulse test problem: set Dirichlet BC to value of 1.0,
    // or Neumann BC to value of 0.0; leave Periodic BC alone
    case 402:
      // first call local problem initializer (to allocate/setup local data)
      if (RadHydroPulseTestInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RadHydroPulseTestInitialize.");

      //   x0, left
      if (BdryType[0][0] == 1) {
        if (this->SetupBoundary(0, 0, 1, &ONE) == FAIL)
          ENZO_FAIL("Error setting x0 left radiation BCs.");
      } else if (BdryType[0][0] == 2) {
        if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 left radiation BCs.");
      }

      //   x0, right
      if (BdryType[0][1] == 1) {
        if (this->SetupBoundary(0, 1, 1, &ONE) == FAIL)
          ENZO_FAIL("Error setting x0 right radiation BCs.");
      } else if (BdryType[0][1] == 2) {
        if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 right radiation BCs.");
      }

      // Apply Dirichlet (1.0 normalized) or zero-flux Neumann BCs on transverse x1 faces.
      //   x1, left
      if (BdryType[1][0] == 1) {
        if (this->SetupBoundary(1, 0, 1, &ONE) == FAIL)
          ENZO_FAIL("Error setting x1 left radiation BCs.");
      } else if (BdryType[1][0] == 2) {
        if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x1 left radiation BCs.");
      }

      //   x1, right
      if (BdryType[1][1] == 1) {
        if (this->SetupBoundary(1, 1, 1, &ONE) == FAIL)
          ENZO_FAIL("Error setting x1 right radiation BCs.");
      } else if (BdryType[1][1] == 2) {
        if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x1 right radiation BCs.");
      }

      // Apply identical Dirichlet/Neumann BCs on x2 faces only for 3D top grids.
      //   x2, left
      if (MetaData.TopGridRank == 3) {
        if (BdryType[2][0] == 1) {
          if (this->SetupBoundary(2, 0, 1, &ONE) == FAIL)
            ENZO_FAIL("Error setting x2 left radiation BCs.");
        } else if (BdryType[2][0] == 2) {
          if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
            ENZO_FAIL("Error setting x2 left radiation BCs.");
        }

        //   x2, right
        if (BdryType[2][1] == 1) {
          if (this->SetupBoundary(2, 1, 1, &ONE) == FAIL)
            ENZO_FAIL("Error setting x2 right radiation BCs.");
        } else if (BdryType[2][1] == 2) {
          if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
            ENZO_FAIL("Error setting x2 right radiation BCs.");
        }
      }
      break;

    // Grey Marshak test problem: set Dirichlet BC to value of 1.0,
    // or Neumann BC to value of 0.0; leave Periodic BC alone
    case 403:
      // first call local problem initializer (to allocate/setup local data)
      if (RadHydroGreyMarshakWaveInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RadHydroGreyMarshakWaveInitialize.");

      //   x0, left
      if (BdryType[0][0] == 1) {
        if (this->SetupBoundary(0, 0, 1, &ONE) == FAIL)
          ENZO_FAIL("Error setting x0 left radiation BCs.");
      } else if (BdryType[0][0] == 2) {
        if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 left radiation BCs.");
      }

      //   x0, right
      if (BdryType[0][1] == 1) {
        //if (this->SetupBoundary(0,1,1,&ONE) == FAIL)
        if (this->SetupBoundary(0, 1, 1, &SMALL) == FAIL)
          ENZO_FAIL("Error setting x0 right radiation BCs.");
      } else if (BdryType[0][1] == 2) {
        if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 right radiation BCs.");
      }
      break;

    // Astrophysical and Lowrie & Edwards Radiating shock test problems:
    // set Neumann value to 0.0; leave Periodic BC alone
    case 404:
    case 405:
      // first call local problem initializer (to allocate/setup local data)
      if (RadHydroRadShockInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RadHydroRadShockInitialize.");
      //   x0, left
      if (BdryType[0][0] == 2) {
        if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 left radiation BCs.");
      }

      //   x0, right
      if (BdryType[0][1] == 2) {
        if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 right radiation BCs.");
      }

      //   x1, left
      if (BdryType[1][0] == 2) {
        if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x1 left radiation BCs.");
      }

      //   x1, right
      if (BdryType[1][1] == 2) {
        if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x1 right radiation BCs.");
      }

      //   x2, left
      if (BdryType[2][0] == 2) {
        if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x2 left radiation BCs.");
      }

      //   x1, right
      if (BdryType[2][1] == 2) {
        if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x2 right radiation BCs.");
      }

      break;

    // Ionization tests 0 and 1: set zero-gradient (homogeneous Neumann)
    // boundary conditions on all faces.
    case 410:
    case 411:
      // first call local problem initializer (to allocate/setup local data)
      if (RHIonizationTestInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RHIonizationTestInitialize.");

      //   x0, left
      if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x0 left radiation BCs.");
      //   x0, right
      if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x0 right radiation BCs.");
      //   x1, left
      if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x1 left radiation BCs.");
      //   x1, right
      if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x1 right radiation BCs.");
      //   x2, left
      if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x2 left radiation BCs.");
      //   x2, right
      if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x2 right radiation BCs.");
      break;

    // Ionization test 2: set zero-gradient (homogeneous Neumann)
    // boundary conditions on all faces.
    case 412:
      // first call local problem initializer (to allocate/setup local data)
      if (RHIonizationClumpInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RHIonizationSteepInitialize.");

      //   x0, left
      if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x0 left radiation BCs.");
      //   x0, right
      if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x0 right radiation BCs.");
      //   x1, left
      if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x1 left radiation BCs.");
      //   x1, right
      if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x1 right radiation BCs.");
      //   x2, left
      if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x2 left radiation BCs.");
      //   x2, right
      if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x2 right radiation BCs.");
      break;

    // Ionization test 13: set zero-gradient (homogeneous Neumann)
    // boundary conditions on all faces.
    case 413:
      // first call local problem initializer (to allocate/setup local data)
      if (RHIonizationSteepInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RHIonizationSteepInitialize.");

      //   x0, left
      if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x0 left radiation BCs.");
      //   x0, right
      if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x0 right radiation BCs.");
      //   x1, left
      if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x1 left radiation BCs.");
      //   x1, right
      if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x1 right radiation BCs.");
      //   x2, left
      if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x2 left radiation BCs.");
      //   x2, right
      if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x2 right radiation BCs.");
      break;

    // Ionization test 14: periodic boundary conditions on all faces (store no data).
    case 414:
      // first call local problem initializer (to allocate/setup local data)
      if (CosmoIonizationInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in CosmoIonizationInitialize.");

      break;

    // Ionization test 15: set zero-gradient (homogeneous Neumann)
    // boundary conditions on all faces.
    case 415:
      // first call local problem initializer (to allocate/setup local data)
      if (CosmoIonizationInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in CosmoIonizationInitialize.");

      //   x0, left
      if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x0 left radiation BCs.");
      //   x0, right
      if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x0 right radiation BCs.");
      //   x1, left
      if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x1 left radiation BCs.");
      //   x1, right
      if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x1 right radiation BCs.");
      //   x2, left
      if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x2 left radiation BCs.");
      //   x2, right
      if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("Error setting x2 right radiation BCs.");
      break;

    // Temperature jump test 16: periodic BCs on all faces
    case 416:
      // first call local problem initializer (to allocate/setup local data)
      if (RadHydroConstTestInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RadHydroConstTestInitialize.");
      break;

      // Insert new problem intializers here...

    default:
      // set BC on all faces to homogeneous (if not periodic)
      if (BdryType[0][0] != 0)
        if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 left radiation BCs.");
      if (BdryType[0][1] != 0)
        if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x0 right radiation BCs.");
      if (BdryType[1][0] != 0)
        if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x1 left radiation BCs.");
      if (BdryType[1][1] != 0)
        if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x1 right radiation BCs.");
      if (BdryType[2][0] != 0)
        if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x2 left radiation BCs.");
      if (BdryType[2][1] != 0)
        if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("Error setting x2 right radiation BCs.");
      break;
  }
  ////////////////////////////////

  //   if (debug)  printf("  Initialize: outputting parameters to log file\n");

  // output RadHydro solver parameters to output log file
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *outfptr;
    if ((outfptr = fopen(outfilename, "a")) == NULL) {
      enzo::print(stderr, "Error opening parameter output file {}!!\n", outfilename);
      return FAIL;
    } else {
      enzo::print(outfptr, "RadHydroESpectrum = {}\n", ESpectrum);
      enzo::print(outfptr, "RadHydroChemistry = {}\n", Nchem);
      enzo::print(outfptr, "RadHydroModel = {}\n", Model);
      enzo::print(outfptr, "RadHydroMaxDt = {:g}\n", maxdt);
      enzo::print(outfptr, "RadHydroMinDt = {:g}\n", mindt);
      enzo::print(outfptr, "RadHydroInitDt = {:g}\n", initdt);
      enzo::print(outfptr, "RadHydroDtNorm = {:f}\n", dtnorm);
      enzo::print(outfptr, "RadHydroDtRadFac = {:g}\n", dtfac[0]);
      enzo::print(outfptr, "RadHydroDtGasFac = {:g}\n", dtfac[1]);
      enzo::print(outfptr, "RadHydroDtChemFac = {:g}\n", dtfac[2]);
      enzo::print(outfptr, "RadiationScaling = {:g}\n", ErScale);
      enzo::print(outfptr, "EnergyCorrectionScaling = {:g}\n", ecScale);
      enzo::print(outfptr, "ChemistryScaling = {:g}\n", NiScale);
      enzo::print(outfptr, "RadHydroTheta = {:g}\n", theta);
      enzo::print(outfptr, "RadHydroLimiterType = {}\n", LimType);
      enzo::print(outfptr, "RadiationBoundaryX0Faces = {} {}\n", BdryType[0][0], BdryType[0][1]);
      if (rank > 1) {
        enzo::print(outfptr, "RadiationBoundaryX1Faces = {} {}\n", BdryType[1][0], BdryType[1][1]);
        if (rank > 2) {
          enzo::print(outfptr, "RadiationBoundaryX2Faces = {} {}\n", BdryType[2][0],
                      BdryType[2][1]);
        }
      }
      // Log nonlinear/inexact-Newton and HYPRE geometric-multigrid solver settings.
      enzo::print(outfptr, "RadHydroAprxJacobian = {}\n", approx_jac);
      enzo::print(outfptr, "RadHydroInitialGuess = {}\n", initial_guess);
      enzo::print(outfptr, "RadHydroAnalyticChem = {}\n", AnalyticChem);
      enzo::print(outfptr, "RadHydroNewtLinesearch = {}\n", newt_linesearch);
      enzo::print(outfptr, "RadHydroNewtIters = {}\n", newt_maxit);
      enzo::print(outfptr, "RadHydroNewtNorm = {}\n", newt_norm);
      enzo::print(outfptr, "RadHydroINConst = {:g}\n", newt_INconst);
      enzo::print(outfptr, "RadHydroNewtTolerance = {:g}\n", newt_tol);
      enzo::print(outfptr, "RadHydroMinLinesearch = {:g}\n", newt_MinLinesearch);
      enzo::print(outfptr, "RadHydroMaxMGIters = {}\n", sol_maxit);
      enzo::print(outfptr, "RadHydroMGRelaxType = {}\n", sol_rlxtype);
      enzo::print(outfptr, "RadHydroMGPreRelax = {}\n", sol_npre);
      enzo::print(outfptr, "RadHydroMGPostRelax = {}\n", sol_npost);
      // Log power-law Planck and energy-mean opacity coefficients.
      enzo::print(outfptr, "PlanckOpacityC0 = {:g}\n", PlanckOpacityC0);
      enzo::print(outfptr, "PlanckOpacityC1 = {:g}\n", PlanckOpacityC1);
      enzo::print(outfptr, "PlanckOpacityC2 = {:g}\n", PlanckOpacityC2);
      enzo::print(outfptr, "PlanckOpacityC3 = {:g}\n", PlanckOpacityC3);
      enzo::print(outfptr, "PlanckOpacityC4 = {:g}\n", PlanckOpacityC4);
      enzo::print(outfptr, "EnergyOpacityC0 = {:g}\n", EnergyOpacityC0);
      enzo::print(outfptr, "EnergyOpacityC1 = {:g}\n", EnergyOpacityC1);
      enzo::print(outfptr, "EnergyOpacityC2 = {:g}\n", EnergyOpacityC2);
      enzo::print(outfptr, "EnergyOpacityC3 = {:g}\n", EnergyOpacityC3);
      enzo::print(outfptr, "EnergyOpacityC4 = {:g}\n", EnergyOpacityC4);

      // close parameter file
      fclose(outfptr);
    }
  }

  return SUCCESS;
}
#endif
