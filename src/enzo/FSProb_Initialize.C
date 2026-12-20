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
/  Problem initialization routine
/
/  written by: Daniel Reynolds
/  date:       March, 2009
/  modified:   
/
/  PURPOSE: Allocates all necessary internal memory for problem 
/           definition and associated linear solver.  This begins the
/           interface between Enzo and the FS solver module, so any
/           and all grid/index transformations must be performed and 
/           stored here.
/
/           This routine should only be called once (at the beginning 
/           of the simulation), so it is where necessary memory should 
/           be allocated (as opposed to the constructor, that is 
/           called prior to knowledge of the local grid sizes).
/
************************************************************************/
#ifdef TRANSFER
#include "FSProb.h"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"
#include "EnzoParamIO.h"

// character strings
EXTERN char outfilename[];

// Problem initializer prototypes
Eint FSMultiSourceInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData, Eint local);

// Short routine to reset emissivity source magnitude
Eint FSProb::SetEmissivity(Real NGammaDot_new) {
  NGammaDot = NGammaDot_new;
  return SUCCESS;
}

// Main initializer routine
Eint FSProb::Initialize(HierarchyEntry &TopGrid, TopGridData &MetaData) {
  //  if (debug)  printf("Entering FSProb::Initialize routine\n");

  // find the grid corresponding to this process from the Hierarcy
  HierarchyEntry *ThisGrid = &TopGrid;
  Eint i, dim, face, foundgrid = 0;
  for (i = 0; i <= MAX_NUMBER_OF_SUBGRIDS; i++) {
    if (MyProcessorNumber != ThisGrid->GridData->ReturnProcessorNumber())
      ThisGrid = ThisGrid->NextGridThisLevel;
    else {
      foundgrid = 1;
      break;
    }
  }
  if (foundgrid == 0) {
    enzo::print("FSProb Initialize ERROR: p{} could not locate his grid\n", MyProcessorNumber);
    return FAIL;
  }

  // set rank of problem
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

  // set default module parameters
  theta = 1.0;                        // backwards euler implicit time discret.
  LimType = 4;                        // Zeus limiter
  EScale = 1.0;                       // no radiation equation scaling
  kappa0 = 1.0e-31;                   // negligible opacity
  kappa_h2on = 0;                     // no spatially dependent (use background) opacity
  for (dim = 0; dim < rank; dim++)    // set default radiation boundaries to
    for (face = 0; face < 2; face++)  // periodic in each direction
      BdryType[dim][face] = 0;

  // set default solver parameters
  initial_guess = 0;     // previous time step
  sol_tolerance = 1e-5;  // solver tolerance
  sol_printl = 0;        // HYPRE print level
  sol_log = 0;           // HYPRE logging level
  sol_maxit = 50;        // HYPRE max multigrid iters
  sol_rlxtype = 2;       // HYPRE relaxation type
  sol_npre = 5;          // HYPRE num pre-smoothing steps
  sol_npost = 5;         // HYPRE num post-smoothing steps

  // set default ionization parameters
  NGammaDot = 0.0;     // ionization strength
  EtaRadius = 0.0;     // single cell
  EtaCenter[0] = 0.0;  // x-location
  EtaCenter[1] = 0.0;  // y-location
  EtaCenter[2] = 0.0;  // z-location

  ////////////////////////////////
  // if input file present, over-write defaults with module inputs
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
        enzo::read_param(line, "FSRadiationScaling", EScale);
        enzo::read_param(line, "FSRadiationTheta", theta);
        enzo::read_param(line, "FSRadiationOpacity", kappa0);
        enzo::read_param(line, "FSRadiationH2OpacityOn", kappa_h2on);
        enzo::read_param(line, "FSRadiationNGammaDot", NGammaDot);
        enzo::read_param(line, "FSRadiationEtaRadius", EtaRadius);
        enzo::read_param_multi(line, "FSRadiationEtaCenter", (EtaCenter[0]), (EtaCenter[1]),
                               (EtaCenter[2]));
        enzo::read_param(line, "FSRadiationLimiterType", LimType);
        enzo::read_param_array(line, "FSRadiationBoundaryX0Faces", BdryType[0], 2);
        if (rank > 1) {
          enzo::read_param_array(line, "FSRadiationBoundaryX1Faces", BdryType[1], 2);
          if (rank > 2) {
            enzo::read_param_array(line, "FSRadiationBoundaryX2Faces", BdryType[2], 2);
          }
        }
        enzo::read_param(line, "FSRadiationMaxDt", maxdt);
        enzo::read_param(line, "FSRadiationInitialGuess", initial_guess);
        enzo::read_param(line, "FSRadiationTolerance", sol_tolerance);
        enzo::read_param(line, "FSRadiationMaxMGIters", sol_maxit);
        enzo::read_param(line, "FSRadiationMGRelaxType", sol_rlxtype);
        enzo::read_param(line, "FSRadiationMGPreRelax", sol_npre);
        enzo::read_param(line, "FSRadiationMGPostRelax", sol_npost);
      }  // end loop over file lines
    }  // end successful file open
  }  // end if file name exists

  ////////////////////////////////

  // set maximum time step into TopGrid (if used)
  if (maxdt > 0.0)
    ThisGrid->GridData->SetMaxRadiationDt(maxdt);

  // check that these give appropriate values, otherwise set dim to periodic
  for (dim = 0; dim < rank; dim++)
    for (face = 0; face < 2; face++)
      /// ADD NEW BOUNDARY CONDITION TYPES HERE!
      if ((BdryType[dim][face] < 0) || (BdryType[dim][face] > 2)) {
        enzo::print(stderr,
                    "FSProb_Initialize Warning: re-setting BC to periodic, dim {}, face {}\n", dim,
                    face);
        BdryType[dim][face] = 0;
      }

  // check that periodic faces match
  for (dim = 0; dim < rank; dim++)
    if ((BdryType[dim][0] * BdryType[dim][1] == 0) && (BdryType[dim][0] + BdryType[dim][1] != 0)) {
      enzo::print(stderr, "FSProb_Initialize Warning: non-matching periodic BCs, dim {}\n", dim);
      BdryType[dim][0] = 0;
      BdryType[dim][1] = 0;
    }

  // ensure that new EBdryVals array pointers are set to NULL
  for (dim = 0; dim < rank; dim++)
    for (face = 0; face < 2; face++)
      BdryVals[dim][face] = NULL;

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

  // dt gives the time step size (initialize to zero)
  dt = 0.0;

  // dt_suggest gives the desired time step size (initialize to large)
  dt_suggest = huge_number;

  // a, adot give cosmological expansion & rate
  a = 1.0;
  adot = 0.0;

  // EScale gives variable scalings for implicit solver
  if (EScale <= 0.0) {
    enzo::print(stderr, "Initialize: illegal FSRadiationScaling = {:g}\n", EScale);
    enzo::print(stderr, "   re-setting to 1.0\n");
    EScale = 1.0;  // default is no scaling
  }
  if (debug)
    enzo::print("FSProb::Initialize: EScale = {:g}\n", EScale);

  // Theta gives the implicit time-stepping method (1->BE, 0.5->CN, 0->FE)
  if ((theta < 0.0) || (theta > 1.0)) {
    enzo::print(stderr, "FSProb Initialize: illegal FSRadiationTheta = {:g}\n", theta);
    enzo::print(stderr, "   re-setting theta to 1.0 (Backwards Euler)\n");
    theta = 1.0;  // default is backwards Euler
  }

  // kappa gives the background opacity
  if (kappa0 < 0.0) {
    enzo::print(stderr, "FSProb Initialize: illegal FSRadiationOpacity = {:g} < 0\n", kappa0);
    enzo::print(stderr, "   re-setting to 1e-31\n");
    kappa0 = 1.0e-31;
  }

  // unless this is used for LW radiation, disable spatially-dependent opacity
  if ((RadiativeTransferFLD > 1) && kappa_h2on) {
    enzo::print(stderr, "FSProb_Initialize Warning: kappa_h2on disabled for FLD-only problem\n");
    kappa_h2on = 0;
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

  //   for non-periodic domain, unset neighbor info.
#ifndef MPI_INT
  Eint MPI_PROC_NULL = -3;
  Eint MPI_COMM_WORLD = 0;
#endif
  for (dim = 0; dim < rank; dim++) {
    if ((OnBdry[dim][0]) && (BdryType[dim][0] != 0))
      NBors[dim][0] = MPI_PROC_NULL;
    if ((OnBdry[dim][1]) && (BdryType[dim][1] != 0))
      NBors[dim][1] = MPI_PROC_NULL;
  }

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

  // set up vector container for previous time step (empty data)
  Eint xghosts = NumberOfGhostZones, yghosts = 0, zghosts = 0;
  if (rank > 1) {
    yghosts = NumberOfGhostZones;
    if (rank > 2) {
      zghosts = NumberOfGhostZones;
    }
  }
  Eint empty = 1;
  U0 = new EnzoVector(LocDims[0], LocDims[1], LocDims[2], xghosts, xghosts, yghosts, yghosts,
                      zghosts, zghosts, 1, NBors[0][0], NBors[0][1], NBors[1][0], NBors[1][1],
                      NBors[2][0], NBors[2][1], empty);
  GhDims[0][0] = xghosts;
  GhDims[0][1] = xghosts;
  GhDims[1][0] = yghosts;
  GhDims[1][1] = yghosts;
  GhDims[2][0] = zghosts;
  GhDims[2][1] = zghosts;

  // set up vectors for temporary storage
  sol = U0->clone();     // linear system solution
  extsrc = U0->clone();  // emissivity sources
  if (kappa_h2on == 1)   // opacity (don't allocate if unused)
    kappa = U0->clone();
  else
    kappa = new EnzoVector(LocDims[0], LocDims[1], LocDims[2], xghosts, xghosts, yghosts, yghosts,
                           zghosts, zghosts, 1, NBors[0][0], NBors[0][1], NBors[1][0], NBors[1][1],
                           NBors[2][0], NBors[2][1], empty);

  // initialize HYPRE stuff
#ifdef USE_HYPRE
  //    initialize the diagnostic information
  totIters = 0;

  //    set up the grid
  //       create the grid object
  HYPRE_StructGridCreate(MPI_COMM_WORLD, rank, &grid);

  //       set my grid extents as if we have one part with multiple boxes.
  //       Have each processor describe it's own global extents
  std::int32_t ilower[3] = {SolvIndices[0][0], SolvIndices[1][0], SolvIndices[2][0]};
  std::int32_t iupper[3] = {SolvIndices[0][1], SolvIndices[1][1], SolvIndices[2][1]};
  HYPRE_StructGridSetExtents(grid, ilower, iupper);

  //       set grid periodicity
  std::int32_t periodicity[3] = {0, 0, 0};
  if (BdryType[0][0] == 0)
    periodicity[0] = GlobDims[0];
  if (BdryType[1][0] == 0)
    periodicity[1] = GlobDims[1];
  if (BdryType[2][0] == 0)
    periodicity[2] = GlobDims[2];
  HYPRE_StructGridSetPeriodic(grid, periodicity);

  //       assemble the grid
  HYPRE_StructGridAssemble(grid);

  //   set up the stencil
  if (rank == 1)
    stSize = 3;
  else if (rank == 2)
    stSize = 5;
  else
    stSize = 7;
  HYPRE_StructStencilCreate(rank, stSize, &stencil);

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

  //   allocate temporary arrays
  Eint Nx = (SolvIndices[0][1] - SolvIndices[0][0] + 1);
  Eint Ny = (SolvIndices[1][1] - SolvIndices[1][0] + 1);
  Eint Nz = (SolvIndices[2][1] - SolvIndices[2][0] + 1);
  matentries = new double[stSize * Nx * Ny * Nz];
  rhsentries = new double[Nx * Ny * Nz];
  HYPREbuff = new double[Nx];
  HYPRE_StructMatrixCreate(MPI_COMM_WORLD, grid, stencil, &J);
  HYPRE_StructMatrixInitialize(J);
  HYPRE_StructVectorCreate(MPI_COMM_WORLD, grid, &rhsvec);
  HYPRE_StructVectorInitialize(rhsvec);
  HYPRE_StructVectorCreate(MPI_COMM_WORLD, grid, &solvec);
  HYPRE_StructVectorInitialize(solvec);

#else  // ifdef USE_HYPRE

  ENZO_FAIL("FSProb usage requires HYPRE to be enabled!");

#endif

  //   check MG solver parameters
  if (sol_maxit < 0) {
    enzo::print(stderr, "Illegal FSRadiationMaxMGIters = {}. Setting to 20\n", sol_maxit);
    sol_maxit = 20;
  }
  if ((sol_rlxtype < 0) || (sol_rlxtype > 3)) {
    enzo::print(stderr, "Illegal FSRadiationMGRelaxType = {}. Setting to 1\n", sol_rlxtype);
    sol_rlxtype = 1;
  }
  if (sol_npre < 0) {
    enzo::print(stderr, "Illegal FSRadiationMGPreRelax = {}. Setting to 1\n", sol_npre);
    sol_npre = 1;
  }
  if (sol_npost < 0) {
    enzo::print(stderr, "Illegal FSRadiationMGPostRelax = {}. Setting to 1\n", sol_npost);
    sol_npost = 1;
  }
  if (sol_tolerance < 1.0e-15) {
    enzo::print(stderr, "Illegal FSRadiationTolerance = {:g}. Setting to 1e-4\n", sol_tolerance);
    sol_tolerance = 1.0e-4;
  }

  ////////////////////////////////
  // set up any problem-specific local data initializers here,
  // depending on the ProblemType
  Real ZERO = 0.0;
  Real ONE = 1.0;
  FILE *fptr = NULL;
  switch (ProblemType) {
    // FSMultiSource Test
    case 450:

      // first call local problem initializer (to allocate/setup local data)
      if (FSMultiSourceInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in FSMultiSourceInitialize");

      // set BCs based on input, 0 implies periodic, otherwise set to zero-valued
      if (BdryType[0][0] != 0) {
        if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x0 left)");
        if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x0 right)");
      }
      if (BdryType[1][0] != 0) {
        if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x1 left)");
        if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x1 right)");
      }
      if (BdryType[2][0] != 0) {
        if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x2 left)");
        if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x2 right)");
      }

      break;

    // FSRadWave Test
    case 451:

      ONE = 1.0e-15;
      // first call local problem initializer (to allocate/setup local data)
      // [call this other problem init because it sets a homogeneous field]
      if (FSMultiSourceInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in FSMultiSourceInitialize");

      // set x-left BC to Dirichlet, x-right to Neumann, leave others as periodic
      if (this->SetupBoundary(0, 0, 1, &ONE) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x0 left)");
      if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x0 right)");

      break;

    // FSRadPoint Test
    case 452:

      // first call local problem initializer (to allocate/setup local data)
      // [call this other problem init because it sets a homogeneous field]
      if (FSMultiSourceInitialize(fptr, fptr, TopGrid, MetaData, 1) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in FSMultiSourceInitialize");

      // set all boundaries to homogeneous Neumann
      if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x0 left)");
      if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x0 right)");
      if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x1 left)");
      if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x1 right)");
      if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x2 left)");
      if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
        ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x2 right)");

      break;

    // running a multi-frequency problem, don't initialize data but do set up BCs
    case 460:
    case 462:

      // set BCs based on input, 0 implies periodic, otherwise set to zero-valued
      if (BdryType[0][0] != 0) {
        if (this->SetupBoundary(0, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x0 left)");
        if (this->SetupBoundary(0, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x0 right)");
      }
      if (BdryType[1][0] != 0) {
        if (this->SetupBoundary(1, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x1 left)");
        if (this->SetupBoundary(1, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x1 right)");
      }
      if (BdryType[2][0] != 0) {
        if (this->SetupBoundary(2, 0, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x2 left)");
        if (this->SetupBoundary(2, 1, 1, &ZERO) == FAIL)
          ENZO_FAIL("FSProb Initialize: Error in SetupBoundary (x2 right)");
      }

      break;

    default:

      // by default do not call any local problem initializer -- assumes
      // the problem has been set up elsewhere, and that BCs are periodic
      break;
  }
  ////////////////////////////////

  // output FS problem solver parameters to output log file
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *outfptr;
    if ((outfptr = fopen(outfilename, "a")) == NULL) {
      enzo::print(stderr, "Error opening parameter output file {}!!\n", outfilename);
      return FAIL;
    } else {
      enzo::print(outfptr, "FSRadiationScaling = {:g}\n", EScale);
      enzo::print(outfptr, "FSRadiationTheta = {:g}\n", theta);
      enzo::print(outfptr, "FSRadiationOpacity = {:g}\n", kappa0);
      enzo::print(outfptr, "FSRadiationH2OpacityOn = {}\n", kappa_h2on);
      enzo::print(outfptr, "FSRadiationNGammaDot = {:g}\n", NGammaDot);
      enzo::print(outfptr, "FSRadiationEtaRadius = {:g}\n", EtaRadius);
      enzo::print(outfptr, "FSRadiationEtaCenter = {:g} {:g} {:g}\n", EtaCenter[0], EtaCenter[1],
                  EtaCenter[2]);
      enzo::print(outfptr, "FSRadiationLimiterType = {}\n", LimType);
      enzo::print(outfptr, "FSRadiationBoundaryX0Faces = {} {}\n", BdryType[0][0], BdryType[0][1]);
      if (rank > 1) {
        enzo::print(outfptr, "FSRadiationBoundaryX1Faces = {} {}\n", BdryType[1][0],
                    BdryType[1][1]);
        if (rank > 2) {
          enzo::print(outfptr, "FSRadiationBoundaryX2Faces = {} {}\n", BdryType[2][0],
                      BdryType[2][1]);
        }
      }
      enzo::print(outfptr, "FSRadiationMaxDt = {:g}\n", maxdt);
      enzo::print(outfptr, "FSRadiationInitialGuess = {}\n", initial_guess);
      enzo::print(outfptr, "FSRadiationTolerance = {:g}\n", sol_tolerance);
      enzo::print(outfptr, "FSRadiationMaxMGIters = {}\n", sol_maxit);
      enzo::print(outfptr, "FSRadiationMGRelaxType = {}\n", sol_rlxtype);
      enzo::print(outfptr, "FSRadiationMGPreRelax = {}\n", sol_npre);
      enzo::print(outfptr, "FSRadiationMGPostRelax = {}\n", sol_npost);

      // close parameter file
      fclose(outfptr);
    }
  }

  //  if (debug)  printf("Leaving FSProb::Initialize routine\n");

  return SUCCESS;
}
#endif
