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
/  Gray Flux-Limited Diffusion Split Implicit Problem Class 
/  Initialization routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/
/  PURPOSE: Allocates all necessary internal memory for problem 
/           definition and associated linear solver.  This begins the
/           interface between Enzo and the FLD solver module, so any
/           and all grid/index transformations must be performed and 
/           stored here.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"

#include "phys_constants.h"
#include "EnzoParamIO.h"

// #ifdef _OPENMP
// #include <omp.h>
// #endif

// character strings
EXTERN char outfilename[];

// function prototypes
int InitializeRateData(FLOAT Time);
int FreezeRateData(FLOAT Time, HierarchyEntry &TopGrid);

// Function prototypes
int CosmoIonizationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData, int local);
int RadHydroStreamTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                 TopGridData &MetaData, int local);
int RadHydroRadShockInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, int local);
int RadHydroPulseTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int RadHydroConstTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int RHIonizationTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, int local);
int RHIonizationSteepInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int RHIonizationClumpInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);

// Purpose: Initialize the gFLDSplit implicit radiative transfer module for this MPI rank,
//   bridging Enzo's TopGrid hierarchy with the FLD state vectors, HYPRE structured linear
//   solver, problem-specific radiation boundary conditions, and private CGS rate tables.
//
// Governing Physics & Discretization:
//   Configures single-group grey flux-limited diffusion (Reynolds et al. 2009, JCP 228, 6833)
//   using theta-weighted implicit stepping (theta = 1 BE, 0.5 CN, 0 FE), power-law opacity
//   C0 * (rho / C1)^C2, and grey spectral integrals over ESpectrum for HI/HeI/HeII couplings.
//   Chemistry and cooling tables are rescaled and copied into private CGS std::vectors so
//   subsequent radiation updates never mutate Enzo's global RateData or CoolData arrays.
//
// Algorithm Steps:
//   Step 1: Locate this rank's TopGrid entry and copy MPI layout, location, and neighbors.
//   Step 2: Assign default physics, opacity, HYPRE solver, source, and threshold parameters.
//   Step 3: Read and broadcast RadHydroParameterFname from rank 0, then validate inputs.
//   Step 4: Set external boundary flags, cosmology/unit scales, timesteps, and solver indices.
//   Step 5: Allocate EnzoVector containers (U0, sol, extsrc) and cell-centered work arrays.
//   Step 6: Ensure CoolData is initialized and compute grey radiation spectrum integrals.
//   Step 7: Create and initialize the HYPRE StructGrid, stencil, matrix, and vectors.
//   Step 8: Validate HYPRE Krylov and multigrid solver control parameters.
//   Step 9: Dispatch ProblemType 400-418 initializers and configure face boundary values.
//   Step 10: Freeze rates for Model == 4 and populate private CGS-rescaled rate tables.
//   Step 11: Append active module parameters to outfilename on ROOT_PROCESSOR.
//
// MPI / OpenMP / Ownership Invariants:
//   Host-only setup; expects one TopGrid entry per MPI rank (breaks on first match). Only
//   rank 0 opens RadHydroParameterFname (broadcast via read_text_file_rank0_bcast) and writes
//   outfilename. HYPRE objects span MPI_COMM_WORLD over SolvIndices; global CoolData and
//   RateData arrays remain unmodified after private CGS copies are constructed.
int gFLDSplit::Initialize(HierarchyEntry &TopGrid, TopGridData &MetaData) {
  if (debug)
    enzo::print("Entering gFLDSplit::Initialize routine\n");

  // Step 1: find the grid corresponding to this process from the Hierarchy
  HierarchyEntry *ThisGrid = &TopGrid;
  int dim, face, foundgrid = 0;
  for (; ThisGrid != NULL; ThisGrid = ThisGrid->NextGridThisLevel) {
    if (MyProcessorNumber == ThisGrid->GridData->ReturnProcessorNumber()) {
      foundgrid = 1;
      break;
    }
  }
  if (foundgrid == 0) {
    enzo::print("FLD Initialize ERROR: p{} could not locate his grid\n", MyProcessorNumber);
    ENZO_FAIL("Error in gFLDSplit_Initialize");
  }

  // #ifdef _OPENMP
  //   // output number of OpenMP threads that will be used in this run
  //   int nthreads = omp_get_max_threads();
  //   printf("FLD Initialize: MPI task %" ISYM" has %" ISYM" available OpenMP threads\n",
  //	  MyProcessorNumber,nthreads);
  // #endif

#ifndef MPI_INT
  // in case MPI is not included
  int MPI_PROC_NULL = -3;
#ifdef USE_HYPRE
  int MPI_COMM_WORLD = 0;
#endif
#endif

  // set rank of self-gravity problem to 3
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

  // Step 2: set default module parameters
  Nchem = 1;                          // hydrogen only
  Model = 1;                          // case-B HII recombination coefficient
  ESpectrum = 1;                      // T=10^5 blackbody spectrum
  HFrac = 1.0;                        // all Hydrogen
  theta = 1.0;                        // backwards euler implicit time discret.
  maxsubcycles = 1.0;                 // step ratio between radiation and hydro
  maxchemsub = 1.0;                   // step ratio between chemistry and radiation
  dtnorm = 2.0;                       // use 2-norm for time step estimation
  dtgrowth = 1.1;                     // 10% allowed growth in dt per step
  ErScale = 1.0;                      // no radiation equation scaling
  ecScale = 1.0;                      // no energy equation scaling
  NiScale = 1.0;                      // no chemistry equation scaling
  int autoscale = 1;                  // enable automatic variable scaling
  for (dim = 0; dim < rank; dim++)    // set default radiation boundaries to
    for (face = 0; face < 2; face++)  //   periodic in each direction
      BdryType[dim][face] = 0;

  // set default opacity parameters
  //   opacity computed as C0 * (rho/C1)^C2
  EnergyOpacityC0 = 1.0;
  EnergyOpacityC1 = 1.0;
  EnergyOpacityC2 = 0.0;

  // set default solver parameters
  initial_guess = 0;       // previous time step
  sol_tolerance = 1.0e-8;  // HYPRE solver tolerance
  sol_printl = 1;          // HYPRE print level
  sol_log = 1;             // HYPRE logging level
  sol_maxit = 50;          // HYPRE max multigrid iters
  sol_rlxtype = 1;         // HYPRE relaxation type
  sol_npre = 1;            // HYPRE num pre-smoothing steps
  sol_npost = 1;           // HYPRE num post-smoothing steps
  Krylov_method = 1;       // BiCGStab outer solver

  // set default ionization parameters
  NGammaDot = 0.0;     // ionization strength
  EtaRadius = 0.0;     // single cell
  EtaCenter[0] = 0.0;  // x-location
  EtaCenter[1] = 0.0;  // y-location
  EtaCenter[2] = 0.0;  // z-location

  // set default chemistry constants
  hnu0_HI = 13.6;    // ionization energy of HI   [eV]
  hnu0_HeI = 24.6;   // ionization energy of HeI  [eV]
  hnu0_HeII = 54.4;  // ionization energy of HeII [eV]

  // Step 3: if input file present, broadcast from rank 0 and overwrite defaults
  char line[MAX_LINE_LENGTH];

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
        // Spectrum, chemistry model, and adaptive radiation/chemistry timestep controls.
        enzo::read_param(line, "RadHydroESpectrum", ESpectrum);
        enzo::read_param(line, "RadHydroChemistry", Nchem);
        enzo::read_param(line, "RadHydroHFraction", HFrac);
        enzo::read_param(line, "RadHydroModel", Model);
        enzo::read_param(line, "RadHydroMaxDt", maxdt);
        enzo::read_param(line, "RadHydroMinDt", mindt);
        enzo::read_param(line, "RadHydroInitDt", initdt);
        enzo::read_param(line, "RadHydroMaxSubcycles", maxsubcycles);
        enzo::read_param(line, "RadHydroMaxChemSubcycles", maxchemsub);
        enzo::read_param(line, "RadHydroDtNorm", dtnorm);
        enzo::read_param(line, "RadHydroDtGrowth", dtgrowth);
        enzo::read_param(line, "RadHydroDtRadFac", dtfac[0]);
        enzo::read_param(line, "RadHydroDtGasFac", dtfac[1]);
        enzo::read_param(line, "RadHydroDtChemFac", dtfac[2]);
        // Implicit variable scaling, theta time-centering, and radiation BC face types.
        enzo::read_param(line, "RadiationScaling", ErScale);
        enzo::read_param(line, "EnergyCorrectionScaling", ecScale);
        enzo::read_param(line, "ChemistryScaling", NiScale);
        enzo::read_param(line, "AutomaticScaling", autoscale);
        enzo::read_param(line, "RadHydroTheta", theta);
        enzo::read_param_array(line, "RadiationBoundaryX0Faces", BdryType[0], 2);
        if (rank > 1) {
          enzo::read_param_array(line, "RadiationBoundaryX1Faces", BdryType[1], 2);
          if (rank > 2) {
            enzo::read_param_array(line, "RadiationBoundaryX2Faces", BdryType[2], 2);
          }
        }
        // Nonlinear/linear solver settings, power-law opacity, and ionizing source terms.
        enzo::read_param(line, "RadHydroInitialGuess", initial_guess);
        enzo::read_param(line, "RadHydroKrylovMethod", Krylov_method);
        enzo::read_param(line, "RadHydroSolTolerance", sol_tolerance);
        enzo::read_param(line, "RadHydroMaxMGIters", sol_maxit);
        enzo::read_param(line, "RadHydroMGRelaxType", sol_rlxtype);
        enzo::read_param(line, "RadHydroMGPreRelax", sol_npre);
        enzo::read_param(line, "RadHydroMGPostRelax", sol_npost);
        enzo::read_param(line, "EnergyOpacityC0", EnergyOpacityC0);
        enzo::read_param(line, "EnergyOpacityC1", EnergyOpacityC1);
        enzo::read_param(line, "EnergyOpacityC2", EnergyOpacityC2);
        enzo::read_param(line, "NGammaDot", NGammaDot);
        enzo::read_param(line, "EtaRadius", EtaRadius);
        enzo::read_param_multi(line, "EtaCenter", (EtaCenter[0]), (EtaCenter[1]), (EtaCenter[2]));
      }  // end loop over file lines
    }  // end successful file open
  }  // end if file name exists

  //   if (debug)  printf("  Initialize: verifying inputs\n");

  ////////////////////////////////

  // check that these give appropriate values, otherwise set dim to periodic
  for (dim = 0; dim < rank; dim++)
    for (face = 0; face < 2; face++)
      /// ADD NEW BOUNDARY CONDITION TYPES HERE!
      if ((BdryType[dim][face] < 0) || (BdryType[dim][face] > 2)) {
        enzo::print(stderr,
                    "gFLDSplit_Initialize Warning: re-setting BC to periodic, dim {}, face {}\n",
                    dim, face);
        BdryType[dim][face] = 0;
      }

  // check that periodic faces match
  for (dim = 0; dim < rank; dim++)
    if ((BdryType[dim][0] * BdryType[dim][1] == 0) && (BdryType[dim][0] + BdryType[dim][1] != 0)) {
      enzo::print(stderr, "gFLDSplit_Initialize Warning: non-matching periodic BCs, dim {}\n", dim);
      BdryType[dim][0] = 0;
      BdryType[dim][1] = 0;
    }

  // ensure that new BdryVals array pointers are set to NULL
  for (dim = 0; dim < rank; dim++)
    for (face = 0; face < 2; face++)
      BdryVals[dim][face] = NULL;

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

  // Model gives the physical set of equations to use
  if ((Model != 1) && (Model != 10) && (Model != 4)) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal Model = {}\n", Model);
    ENZO_FAIL("   Model is unimplemented in this module, exiting.");
  }

  // Nchem gives the number of chemical species
  if ((Nchem < 0) || (Nchem > 10)) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal Nchem = {}\n", Nchem);
    enzo::print(stderr, "   re-setting Nchem to 0\n");
    Nchem = 1;  // default is Hydrogen only
  }

  // RadHydroHFraction must be between 0 and 1
  if ((HFrac < 0.0) || (HFrac > 1.0)) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal RadHydroHFraction = {:g}\n", HFrac);
    enzo::print(stderr, "   re-setting to 1.0\n");
    HFrac = 1.0;  // default is all Hydrogen
  }

  // maxdt gives the maximum radiation time step size
  if (maxdt <= 0.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal MaxDt = {:g}\n", maxdt);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    maxdt = huge_number;  // default is no limit
  }

  // mindt gives the minimum radiation time step size
  if (mindt < 0.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal MinDt = {:g}\n", mindt);
    enzo::print(stderr, "   re-setting to {:g}\n", 0.0);
    mindt = 0.0;  // default is 0.0
  }

  // initdt gives the initial time step size
  if (initdt <= 0.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal InitDt = {:g}\n", initdt);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    initdt = huge_number;  // default is no limit
  }

  // maxsubcycles gives the maximum desired ratio between hydro time step
  // size and radiation time step size (dt_rad <= dt_hydro)
  if (maxsubcycles < 1.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal RadHydroMaxSubcycles = {:g}\n",
                maxsubcycles);
    enzo::print(stderr, "   re-setting to 1.0\n");
    maxsubcycles = 1.0;  // default is to synchronize steps
  }

  // maxchemsub gives the maximum desired ratio between radiation time step
  // size and chemistry time step size (dt_chem <= dt_rad)
  if (maxchemsub < 1.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal RadHydroMaxChemSubcycles = {:g}\n",
                maxchemsub);
    enzo::print(stderr, "   re-setting to {:g}\n", 1.0);
    maxchemsub = 1.0;  // default is to synchronize steps
  }

  // if using Enzo's chemistry module, warn if subcycling radiation, and reset chemsub
  if (RadiativeCooling) {
    if (maxsubcycles > 1.0) {
      enzo::print(stderr, "\n**************************************************************\n");
      enzo::print(stderr, " WARNING: radiation subcycling (RadHydroMaxSubcycles = {:g} > 1.0)\n",
                  maxsubcycles);
      enzo::print(stderr, "          may not work properly with Enzo chemistry module!\n");
      enzo::print(stderr, "**************************************************************\n\n");
    }
    maxchemsub = 1.0;
  }

  // a, adot give cosmological expansion & rate
  a = 1.0;
  a0 = 1.0;
  adot = 0.0;
  adot0 = 0.0;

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
  autoScale = (autoscale != 0);  // set bool based on integer input
  if (debug)
    enzo::print(
        "gFLDSplit::Initialize p{}: ErScale = {:g}, ecScale = {:g}, NiScale = {:g}, autoScale = "
        "{}\n",
        MyProcessorNumber, ErScale, ecScale, NiScale, autoscale);

  // dtfac gives the desired percent change in values per step
  if (dtfac[0] <= 0.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal DtRadFac = {:g}\n", dtfac[0]);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    dtfac[0] = huge_number;  // default is no limit
  }
  if (dtfac[1] <= 0.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal DtGasFac = {:g}\n", dtfac[1]);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    dtfac[1] = huge_number;  // default is no limit
  }
  if (dtfac[2] <= 0.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal DtChemFac = {:g}\n", dtfac[2]);
    enzo::print(stderr, "   re-setting to {:g}\n", huge_number);
    dtfac[2] = huge_number;  // default is no limit
  }

  // dtnorm gives the norm for calculating allowed relative change per step
  if (dtnorm < 0.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal DtNorm = {:g}\n", dtnorm);
    enzo::print(stderr, "   re-setting to 2.0 (2-norm)\n");
    dtnorm = 2.0;  // default is 2-norm
  }

  // dtgrowth gives the maximum growth factor in dt per step
  if (dtgrowth < 1.0 || dtgrowth > 10.0) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal RadHydroDtGrowth = {:g}\n", dtgrowth);
    enzo::print(stderr, "   re-setting to 1.1\n");
    dtgrowth = 1.1;
  }

  // theta gives the implicit time-stepping method (1->BE, 0.5->CN, 0->FE)
  if ((theta < 0.0) || (theta > 1.0)) {
    enzo::print(stderr, "gFLDSplit Initialize: illegal theta = {:g}\n", theta);
    enzo::print(stderr, "   re-setting theta to 1.0 (Backwards Euler)\n");
    theta = 1.0;  // default is backwards Euler
  }

  // Step 4: set flags denoting if this processor is on the external boundary
  for (dim = 0; dim < rank; dim++) {
    if (layout[dim] == 0) {
      OnBdry[dim][0] = OnBdry[dim][1] = true;
    } else {
      OnBdry[dim][0] = (location[dim] == 0);
      OnBdry[dim][1] = (location[dim] == layout[dim] - 1);
    }
  }
  if (debug) {
    enzo::print("gFLDSplit::Initialize p{}: rank = {}, Nchem = {}, HFrac = {:g}\n",
                MyProcessorNumber, rank, Nchem, HFrac);
    enzo::print("gFLDSplit::Initialize p{}: layout = ({},{},{})\n", MyProcessorNumber, layout[0],
                layout[1], layout[2]);
    enzo::print("gFLDSplit::Initialize p{}: location = ({},{},{})\n", MyProcessorNumber,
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
    //     printf("gFLDSplit::Initialize p%" ISYM": EdgeVals = (%g:%g,%g:%g,%g:%g)\n",
    // 	   MyProcessorNumber, EdgeVals[0][0], EdgeVals[0][1], EdgeVals[1][0],
    // 	   EdgeVals[1][1], EdgeVals[2][0], EdgeVals[2][1]);
    //     printf("gFLDSplit::Initialize p%d: OnBdry = (%d:%d,%d:%d,%d:%d)\n",MyProcessorNumber,int(OnBdry[0][0]),int(OnBdry[0][1]),int(OnBdry[1][0]),int(OnBdry[1][1]),int(OnBdry[2][0]),int(OnBdry[2][1]));
    //     printf("gFLDSplit::Initialize p%d: BdryType = (%d:%d,%d:%d,%d:%d)\n",MyProcessorNumber,BdryType[0][0],BdryType[0][1],BdryType[1][0],BdryType[1][1],BdryType[2][0],BdryType[2][1]);
    //     printf("gFLDSplit::Initialize p%d: NBors = (%d:%d,%d:%d,%d:%d)\n",MyProcessorNumber,NBors[0][0],NBors[0][1],NBors[1][0],NBors[1][1],NBors[2][0],NBors[2][1]);
  }

  // get the current units values (used to help set the time step size)
  double MassUnits;
  Real TempUnits;
  DenUnits = LenUnits = TempUnits = MassUnits = TimeUnits = VelUnits = aUnits = 1.0;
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

  // copy initial units values into "old" units
  a0 = a;
  adot0 = adot;
  ErUnits0 = ErUnits;
  NiUnits0 = NiUnits;
  DenUnits0 = DenUnits;
  LenUnits0 = LenUnits;

  // dt* gives the time step sizes for each piece of physics
  dtrad = initdt;                                 // use the input value (scaled units)
  dtchem = enzo::max(dtrad / maxchemsub, mindt);  // use the subcycled input value

  // set a bound on the global initial dt as a factor of the radiation timestep
  dt = initdt * maxsubcycles;

  // set initial time step into TopGrid
  ThisGrid->GridData->SetMaxRadiationDt(dt);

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

  // store local array sizes (active + ghost)
  for (dim = 0; dim < rank; dim++)
    ArrDims[dim] = LocDims[dim] + 2 * NumberOfGhostZones;

  //   if (debug) {
  //     printf("gFLDSplit::Initialize p%" ISYM": SolvIndices = (%" ISYM ":%" ISYM ",%" ISYM ":%" ISYM ",%" ISYM ":%" ISYM ")\n",
  // 	   MyProcessorNumber, SolvIndices[0][0], SolvIndices[0][1], SolvIndices[1][0],
  // 	   SolvIndices[1][1], SolvIndices[2][0], SolvIndices[2][1]);
  //     printf("gFLDSplit::Initialize p%" ISYM": SolvOff = (%" ISYM",%" ISYM",%" ISYM")\n",
  // 	   MyProcessorNumber, SolvOff[0], SolvOff[1], SolvOff[2]);
  //     printf("gFLDSplit::Initialize p%" ISYM": LocDims = (%" ISYM",%" ISYM",%" ISYM")\n",
  // 	   MyProcessorNumber, LocDims[0], LocDims[1], LocDims[2]);
  //     printf("gFLDSplit::Initialize p%" ISYM": ArrDims = (%" ISYM",%" ISYM",%" ISYM")\n",
  // 	   MyProcessorNumber, ArrDims[0], ArrDims[1], ArrDims[2]);
  //   }

  //   if (debug)  printf("  Initialize: setting up EnzoVectors\n");

  // Step 5: set up vector container for previous time step (empty data)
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

  //   if (debug)
  //     printf("gFLDSplit::Initialize p%" ISYM": GhDims = (%" ISYM":%" ISYM",%" ISYM":%" ISYM",%" ISYM":%" ISYM")\n",
  // 	   MyProcessorNumber, GhDims[0][0], GhDims[0][1], GhDims[1][0],
  // 	   GhDims[1][1], GhDims[2][0], GhDims[2][1]);

  // set up vectors for temporary storage and Jacobian components
  sol = U0->clone();
  extsrc = U0->clone();
  FluidEnergyCorrection = new Real[ArrDims[0] * ArrDims[1] * ArrDims[2]];
  OpacityE = new Real[ArrDims[0] * ArrDims[1] * ArrDims[2]];
  Temperature = new Real[ArrDims[0] * ArrDims[1] * ArrDims[2]];
  Temperature0 = new Real[ArrDims[0] * ArrDims[1] * ArrDims[2]];

  //   if (debug)  printf("  Initialize: setting up CoolData object\n");

  // Step 6: ensure CoolData is initialized and reset Hydrogen fraction by mass
  if (CoolData.ceHI == NULL)
    if (InitializeRateData(MetaData.Time) == FAIL)
      ENZO_FAIL("Error in InitializeRateData.");
  CoolData.HydrogenFractionByMass = HFrac;

  //   if (debug)  printf("  Initialize: computing radiation spectrum integrals\n");

  // compute Radiation Energy spectrum integrals
  if (this->ComputeRadiationIntegrals() == FAIL)
    ENZO_FAIL("gFLDSplit::Initialize Error in computing radiation spectrum integrals");

  //   if (debug)  printf("  Initialize: initializing HYPRE data structures\n");

#ifdef USE_HYPRE

#ifdef USE_MPI
  Real stime = MPI_Wtime();
#else
  Real stime = 0.0;
#endif
  // Step 7: initialize HYPRE structured grid, stencil, matrix, and vector diagnostics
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
  matentries = new double[stSize * Nx * Ny * Nz];
  rhsentries = new double[Nx * Ny * Nz];
  HYPREbuff = new double[Nx];
  HYPRE_StructMatrixCreate(MPI_COMM_WORLD, grid, stencil, &P);
  HYPRE_StructMatrixInitialize(P);
  HYPRE_StructVectorCreate(MPI_COMM_WORLD, grid, &rhsvec);
  HYPRE_StructVectorInitialize(rhsvec);
  HYPRE_StructVectorCreate(MPI_COMM_WORLD, grid, &solvec);
  HYPRE_StructVectorInitialize(solvec);

#ifdef USE_MPI
  Real ftime = MPI_Wtime();
#else
  Real ftime = 0.0;
#endif
  HYPREtime += ftime - stime;

#else  // ifdef USE_HYPRE

  ENZO_FAIL("gFLDSplit_Initialize ERROR: module requires USE_HYPRE to be set!");

#endif

  // Step 8: check HYPRE Krylov and multigrid solver parameters
  if (Krylov_method < 0 || Krylov_method > 2) {
    enzo::print(stderr, "Illegal RadHydroKrylovMethod = {}. Setting to 1 (BiCGStab\n",
                Krylov_method);
    Krylov_method = 1;
  }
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
  if ((sol_tolerance < 1.0e-15) || (sol_tolerance > 1.0)) {
    enzo::print(stderr, "Illegal RadHydroSolTolerance = {:g}. Setting to 1e-4\n", sol_tolerance);
    sol_tolerance = 1.0e-4;
  }

  //   if (debug)  printf("  Initialize: calling local problem initializers\n");

  ////////////////////////////////
  // set up the boundary conditions on the radiation field,
  // depending on the ProblemType
  Real ZERO = 0.0;
  Real ONE = 1.0;
  FILE *fptr = NULL;

  // Step 9: call problem-type initializers and set radiation boundary conditions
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

      // Apply x0-face streaming BCs (Dirichlet 1.0 or homogeneous Neumann 0.0).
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

      // Apply x1-face streaming BCs (Dirichlet 1.0 or homogeneous Neumann 0.0).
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

      // Apply x2-face streaming BCs for 3D runs (Dirichlet 1.0 or Neumann 0.0).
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

      // Apply x0-face pulse BCs (Dirichlet 1.0 or homogeneous Neumann 0.0).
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

      // Apply x1-face pulse BCs (Dirichlet 1.0 or homogeneous Neumann 0.0).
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

      // Apply x2-face pulse BCs for 3D runs (Dirichlet 1.0 or Neumann 0.0).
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

    // Ionization tests 0,1,7,8: set zero-gradient (homogeneous Neumann)
    // boundary conditions on all faces.
    case 410:
    case 411:
    case 417:
    case 418:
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
    // boundary conditions on all non-periodic faces.
    case 412:
      // first call local problem initializer (to allocate/setup local data)
      if (RHIonizationClumpInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("Error in RHIonizationSteepInitialize.");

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
      // set BCs based on inputs, for non periodic set to 0-valued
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

  // Step 10: for isothermal Model == 4, freeze rate data now that ICs exist
  if (Model == 4)
    if (FreezeRateData(MetaData.Time, TopGrid) == FAIL)
      ENZO_FAIL("Error in FreezeRateData.");

  // Copy and rescale rates into private CGS tables (never mutate global RateData/CoolData).
  // kunit converts chemistry rates to [cm^3 s^-1]; coolunit converts to [erg cm^3 s^-1].
  {
    const Real tbase1 = TimeUnits;
    const Real xbase1 = LenUnits / (a * aUnits);
    const Real dbase1 = DenUnits * a * a * a * aUnits * aUnits * aUnits;
    const Real kunit = (aUnits * aUnits * aUnits * mh) / (dbase1 * tbase1);
    const Real coolunit = (aUnits * aUnits * aUnits * aUnits * aUnits * xbase1 * xbase1 * mh * mh) /
                          (tbase1 * tbase1 * tbase1 * dbase1);
    const std::size_t nbins = static_cast<std::size_t>(CoolData.NumberOfTemperatureBins);
    struct RateCopySpec {
      std::vector<Real> *dst;
      const Real *src;
      Real scale;
    };
    // Map global RateData collisional rates (k1..k6) and CoolData cooling tables to members.
    const RateCopySpec specs[] = {
        {&cgs_k1, RateData.k1, kunit},
        {&cgs_k2, RateData.k2, kunit},
        {&cgs_k3, RateData.k3, kunit},
        {&cgs_k4, RateData.k4, kunit},
        {&cgs_k5, RateData.k5, kunit},
        {&cgs_k6, RateData.k6, kunit},
        // Radiative excitation, ionization, recombination, and bremsstrahlung cooling tables.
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
    // Populate each private CGS table across all CoolData temperature bins, plus Compton.
    for (const RateCopySpec &sp : specs) {
      sp.dst->resize(nbins);
      for (std::size_t bi = 0; bi < nbins; ++bi) {
        (*sp.dst)[bi] = sp.src[bi] * sp.scale;
      }
    }
    cgs_comp = CoolData.comp * coolunit;
  }

  if (debug)
    enzo::print("  Initialize: outputting parameters to log file\n");

  // Step 11: output RadHydro solver parameters to output log file on ROOT_PROCESSOR
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *outfptr;
    if ((outfptr = fopen(outfilename, "a")) == NULL) {
      enzo::print(stderr, "Error opening parameter output file {}!!\n", outfilename);
      ENZO_FAIL("Error in gFLDSplit_Initialize");
    } else {
      // write parameters to log file and close
      this->WriteParameters(outfptr);
      fclose(outfptr);
    }
  }

  return SUCCESS;
}
#endif
