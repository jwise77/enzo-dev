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
/  Main Solver routine
/
/  written by: Daniel Reynolds
/  date:       June, 2009
/  modified:   
/
/  PURPOSE: Takes in relevant problem-defining parameters, as well as
/           Enzo data arrays.  These arrays may be scaled from the 
/           internal Enzo units to some that are more suitable for 
/           the implicit solve, as determined by the input parameter 
/           EScale.  Then sets up and solves the comoving, scaled 
/           equation for the free-streaming radiation, estimates the 
/           preferred time step size for the next time step, and returns 
/           the solution to the calling routine.
/
/           This routine will be called repeatedly (once per time step), 
/           so it should NOT allocate any memory.
/
************************************************************************/
#ifdef TRANSFER
#include "EnzoDebugFlag.h"
#include "FSProb.h"
#include "mpi/EnzoMpiCollectives.h"
#include "CosmologyParameters.h"

/* function prototypes */

int FSProb::Evolve(HierarchyEntry *ThisGrid, Real deltat) {
  //  if (debug)  printf("Entering FSProb::Evolve routine\n");

  // Only continue if we own this grid
  if (MyProcessorNumber != ThisGrid->GridData->ReturnProcessorNumber())
    return SUCCESS;

  // declare some variables
  int i, j, k;

#ifdef USE_MPI
  //  check that MyProcessorNumber agrees with MPI process ID
  int MPI_id;
  MPI_Comm_rank(MPI_COMM_WORLD, &MPI_id);
  if (MyProcessorNumber != MPI_id) {
    enzo::print(stderr, "ERROR: Enzo PID {} doesn't match MPI ID {}\n", MyProcessorNumber,
                int(MPI_id));
    ENZO_FAIL(" ");
  }
#endif
#if !defined(MPI_INT) && defined(USE_HYPRE)
  int MPI_COMM_WORLD = 0;
#endif

  // start MPI timer
#ifdef USE_MPI
  Real stime = MPI_Wtime();
#else
  Real stime = 0.0;
#endif

  // get information from Grid
  dt = deltat;
  told = ThisGrid->GridData->ReturnTime();
  tnew = told + dt;

  // Ensure host residency before HYPRE/Fortran FLD reads/writes BaryonField.
  ThisGrid->GridData->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  // attach radiation array to U0 vector (depends on how called)
  Real *Efold;
  if (RadiativeTransferFLD == 1)
    Efold = ThisGrid->GridData->AccessKDissH2I();
  else
    Efold = ThisGrid->GridData->AccessRadiationFrequency0();
  U0->SetData(0, Efold);

  // have U0 begin communication of neighbor information
  if (U0->exchange_start() == FAIL)
    ENZO_FAIL("FSProb Evolve: vector exchange_start error");

  // get internal Enzo units (old and new time steps)
  double MassUnits;
  Real TempUnits, VelUnits, RadUnits;
  LenUnits0 = TimeUnits0 = LenUnits = TimeUnits = 1.0;
  DenUnits0 = TempUnits = VelUnits = MassUnits = RadUnits = 1.0;
  if (GetUnits(&DenUnits0, &LenUnits0, &TempUnits, &TimeUnits0, &VelUnits, &MassUnits, told) ==
      FAIL)
    ENZO_FAIL("FSProb Evolve: Error in GetUnits.");
  RadUnits = DenUnits0 * VelUnits * VelUnits;
  EUnits0 = RadUnits * EScale;
  DenUnits = TempUnits = VelUnits = MassUnits = 1.0;
  if (GetUnits(&DenUnits, &LenUnits, &TempUnits, &TimeUnits, &VelUnits, &MassUnits, tnew) == FAIL)
    ENZO_FAIL("FSProb Evolve: Error in GetUnits.");
  RadUnits = DenUnits * VelUnits * VelUnits;
  EUnits = RadUnits * EScale;

  // set a, adot, unit scalings to correct time-level values
  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(told, &a0, &adot0) == FAIL)
      ENZO_FAIL("FSProb Evolve: CosmologyComputeExpansionFactor error.");
    if (CosmologyComputeExpansionFactor(tnew, &a, &adot) == FAIL)
      ENZO_FAIL("FSProb Evolve: CosmologyComputeExpansionFactor error.");
    aUnits = 1.0 / (1.0 + InitialRedshift);
  }

  // rescale the time to physical values
  dt *= TimeUnits;
  told *= TimeUnits0;
  tnew *= TimeUnits;
  adot /= TimeUnits;
  adot0 /= TimeUnits0;

  // begin diagnostics
  if (debug) {
    enzo::print("\n  =====================================================================\n");
    enzo::print("  Free-Streaming Radiation Solver:\n");
  }

  // fill in the emissivity source array
  int src_set = 0;
  Real *RadSrc = extsrc->GetData(0);
  Real *EmissivitySource;
  if (RadSrc == NULL)
    ENZO_FAIL("FSProb Evolve: could not access Radiation source.");
  //   access emissivity field provided by RadiativeTransfer module (John Wise)
  if (RadiativeTransfer > 0) {
    // access external emissivity field
    EmissivitySource = ThisGrid->GridData->AccessEmissivity0();
    if (EmissivitySource == NULL)
      ENZO_FAIL("FSProb Evolve: could not access emissivity field");
    // copy data
    for (i = 0; i < ArrDims[0] * ArrDims[1] * ArrDims[2]; i++)
      RadSrc[i] = EmissivitySource[i];
    src_set = 1;
  }
#ifdef EMISSIVITY
  //   access emissivity field provided by StarMaker routines (Geoffrey So)
  if (StarMakerEmissivityField) {
    // access external emissivity field
    EmissivitySource = ThisGrid->GridData->AccessEmissivity0();
    if (EmissivitySource == NULL)
      ENZO_FAIL("FSProb Evolve: could not access emissivity field");
    // copy data
    for (i = 0; i < ArrDims[0] * ArrDims[1] * ArrDims[2]; i++)
      RadSrc[i] = EmissivitySource[i];
    src_set = 1;
  }
#endif
  //   if left unset, call the local routine to set up the emissivity field
  //   (based on ProblemType)
  if (src_set == 0) {
    if (this->RadiationSource(RadSrc) != SUCCESS)
      ENZO_FAIL("FSProb Evolve: Error in RadiationSource routine");
    src_set = 1;
  }

  // Compute active-cell extsrc and U0 norms concurrently while overlapping U0->exchange_end()
  // (active cells do not depend on ghost zones updated by exchange_end()).
  Real sum_in[2] = {extsrc->local_sum_sq(), U0->local_sum_sq() / (EScale * EScale)};
  Real max_in[2] = {extsrc->local_max_abs(), U0->local_max_abs() / EScale};
  Real sum_out[2] = {sum_in[0], sum_in[1]};
  Real max_out[2] = {max_in[0], max_in[1]};
  enzo::mpi::AsyncReduction<Real> sum_red;
  enzo::mpi::AsyncReduction<Real> max_red;
#ifdef USE_MPI
  const bool need_norm_reduce = !extsrc->is_single_rank_domain();
  if (need_norm_reduce) {
    sum_red.start_allreduce(sum_in, sum_out, 2, MPI_SUM, MPI_COMM_WORLD);
    max_red.start_allreduce(max_in, max_out, 2, MPI_MAX, MPI_COMM_WORLD);
  }
#endif

  // have U0 finish communication of neighbor information
  if (U0->exchange_end() == FAIL)
    ENZO_FAIL("FSProb Evolve: vector exchange_end error");

  // rescale Enzo units with input scalings to non-dimensionalize within solver
  U0->scale_component(0, 1.0 / EScale);

  // enforce boundary conditions on the state U0
  if (this->EnforceBoundary(U0) != SUCCESS)
    ENZO_FAIL("FSProb Evolve: Error in EnforceBoundary routine");

#ifdef USE_MPI
  if (need_norm_reduce) {
    sum_red.wait();
    max_red.wait();
  }
#endif
  Real srcNorm = sqrt(sum_out[0] / extsrc->global_size());
  Real srcMax = max_out[0];
  if (debug)
    enzo::print("    emissivity norm = {:g},  max = {:g}\n", srcNorm, srcMax);

  // output status of current solution
  Real Efs_rms = sqrt(sum_out[1] / U0->global_size());
  Real Efs_max = max_out[1];
  if (debug) {
    enzo::print("    current internal (physical) values:\n");
    enzo::print("       Efs rms = {:10.4e} ({:8.2e}), max = {:10.4e} ({:8.2e})\n", Efs_rms,
                Efs_rms * EUnits0, Efs_max, Efs_max * EUnits0);
  }

  // check whether solver even needs to be called
  if ((srcMax == 0.0) && (Efs_rms == Efs_max)) {
    U0->scale_component(0, EScale);
    dt /= TimeUnits;
    told /= TimeUnits0;
    tnew /= TimeUnits;
    adot *= TimeUnits;
    adot0 *= TimeUnits0;
    return SUCCESS;  // no sources, nothing interesting
  }

  // calculate initial guess at time-evolved solution
  if (this->InitialGuess(sol, U0, extsrc) != SUCCESS)
    ENZO_FAIL("FSProb Evolve: Error in InitialGuess routine");

  // enforce boundary conditions on new time step initial guess
  if (this->EnforceBoundary(sol) != SUCCESS)
    ENZO_FAIL("FSProb Evolve: Error in EnforceBoundary routine");

  // Calculate the spatially-dependent opacity (if used as LW solver).
  if (RadiativeTransferFLD == 1) {
    Real *H2 = ThisGrid->GridData->AccessH2IDensity();
    this->ComputeOpacityLW(H2);
    if (enzo::debug_all_ranks()) {
      Real kappa_max;
      Real kappa_min;
      Real kappa_rms;
      if (kappa_h2on) {
        kappa_max = kappa->infnorm();
        kappa_min = kappa->minval();
        kappa_rms = kappa->rmsnorm();
      } else
        kappa_max = kappa_min = kappa_rms = kappa0;
      if (debug) {
        enzo::print("    max(kappa) = {:10.4e}, min(kappa) = {:10.4e}, mean(kappa) = {:10.4e}\n",
                    kappa_max, kappa_min, kappa_rms);
      }
    }
  } else if (debug)
    enzo::print("    kappa = {:10.4e}\n", kappa0);

  // set up the linear system matrix & rhs
  Real *Efnew = sol->GetData(0);
  Real *opacity = kappa->GetData(0);
  Real rhsnorm;
  if (this->SetupSystem(matentries, rhsentries, &rhsnorm, Efnew, Efold, RadSrc, opacity) != SUCCESS)
    ENZO_FAIL("FSProb Evolve: Error in SetupSystem routine");

  // solve the free-streaming radiation problem to obtain the
  // background propagation.
#ifdef USE_HYPRE
  std::int32_t entries[7] = {0, 1, 2, 3, 4, 5, 6};
  std::int32_t ilower[3] = {SolvIndices[0][0], SolvIndices[1][0], SolvIndices[2][0]};
  std::int32_t iupper[3] = {SolvIndices[0][1], SolvIndices[1][1], SolvIndices[2][1]};
  HYPRE_StructMatrixSetBoxValues(J, ilower, iupper, stSize, entries, matentries);

  //       assemble matrix
  HYPRE_StructMatrixAssemble(J);

  //       insert rhs into HYPRE vector b
  HYPRE_StructVectorSetBoxValues(rhsvec, ilower, iupper, rhsentries);

  //       set the linear solver tolerance (rescale to relative residual and not actual)
  double delta = (rhsnorm > 0.0) ? enzo::min(sol_tolerance / rhsnorm, 1.0e-8) : 1.0e-8;

  //       insert zero initial guess into HYPRE vector solvec
  int ix, iy, iz, size;
  size = (SolvIndices[0][1] - SolvIndices[0][0] + 1) * (SolvIndices[1][1] - SolvIndices[1][0] + 1) *
         (SolvIndices[2][1] - SolvIndices[2][0] + 1);
  for (ix = 0; ix < size; ix++)
    matentries[ix] = 0.0;
  HYPRE_StructVectorSetBoxValues(solvec, ilower, iupper, matentries);

  //       assemble vectors
  HYPRE_StructVectorAssemble(solvec);
  HYPRE_StructVectorAssemble(rhsvec);

  //   if (debug)  printf("Writing out matrix to file J.mat\n");
  //   HYPRE_StructMatrixPrint("J.mat",J,0);
  //   ENZO_FAIL("FSProb Evolve: stopping prematurely after writing matrix.");

  //   if (debug)  printf("Writing out rhs to file b.vec\n");
  //   HYPRE_StructVectorPrint("b.vec",rhsvec,0);

  //   if (debug)  printf("Writing out initial guess to file x.vec\n");
  //   HYPRE_StructVectorPrint("x.vec",solvec,0);

  //       set up the solver [GMRES] and preconditioner [PFMG]
  //          create the solver & preconditioner
  HYPRE_StructSolver solver;
  HYPRE_StructSolver preconditioner;
  HYPRE_StructGMRESCreate(MPI_COMM_WORLD, &solver);
  HYPRE_StructPFMGCreate(MPI_COMM_WORLD, &preconditioner);

  //          set preconditioner options
  HYPRE_StructPFMGSetMaxIter(preconditioner, sol_maxit);
  HYPRE_StructPFMGSetRelaxType(preconditioner, sol_rlxtype);
  HYPRE_StructPFMGSetNumPreRelax(preconditioner, sol_npre);
  HYPRE_StructPFMGSetNumPostRelax(preconditioner, sol_npost);

  //          set solver options
  HYPRE_StructGMRESSetPrintLevel(solver, sol_printl);
  HYPRE_StructGMRESSetLogging(solver, sol_log);
  if (rank > 1) {
    HYPRE_StructGMRESSetMaxIter(solver, sol_maxit);
    HYPRE_StructGMRESSetPrecond(solver, (HYPRE_PtrToStructSolverFcn)HYPRE_StructPFMGSolve,
                                (HYPRE_PtrToStructSolverFcn)HYPRE_StructPFMGSetup, preconditioner);
  } else {  // ignore preconditioner for 1D tests (bug); increase CG its
    HYPRE_StructGMRESSetMaxIter(solver, sol_maxit * 500);
  }
  if (delta != 0.0)
    HYPRE_StructGMRESSetTol(solver, delta);
  HYPRE_StructGMRESSetup(solver, J, rhsvec, solvec);

  //       solve the linear system
  HYPRE_StructGMRESSolve(solver, J, rhsvec, solvec);

  //       extract solver & preconditioner statistics
  double finalresid = 1.0;
  std::int32_t Sits = 0;
  std::int32_t Pits = 0;
  HYPRE_StructGMRESGetFinalRelativeResidualNorm(solver, &finalresid);
  HYPRE_StructGMRESGetNumIterations(solver, &Sits);
  HYPRE_StructPFMGGetNumIterations(preconditioner, &Pits);
  totIters += Sits;
  if (debug)
    enzo::print("    lin resid = {:.1e} (tol = {:.1e}, init = {:.1e}), its = ({},{})\n",
                finalresid * rhsnorm, sol_tolerance, rhsnorm, Sits, Pits);
  if ((sol_tolerance != 0.0) || (finalresid != finalresid)) {
    // if the final actual residual is too large, or is nan, quit
    if ((finalresid * rhsnorm > sol_tolerance) || (finalresid != finalresid)) {
      enzo::print(stderr,
                  " ----------------------------------------------------------------------\n");
      enzo::print(stderr, "   Error: could not achieve prescribed tolerance!\n");
      enzo::print(stderr,
                  " ======================================================================\n\n");
      ENZO_FAIL(" ");
    }
  }

  //       extract values from solution vector
  int Zbl, Ybl, xBuff, yBuff, zBuff;
  xBuff = GhDims[0][0] - SolvOff[0];
  yBuff = (GhDims[1][0] - SolvOff[1]) - SolvIndices[1][0];
  zBuff = (GhDims[2][0] - SolvOff[2]) - SolvIndices[2][0];
  for (iz = SolvIndices[2][0]; iz <= SolvIndices[2][1]; iz++) {
    Zbl = (iz + zBuff) * ArrDims[0] * ArrDims[1];
    ilower[2] = iz;
    iupper[2] = iz;
    for (iy = SolvIndices[1][0]; iy <= SolvIndices[1][1]; iy++) {
      Ybl = (iy + yBuff) * ArrDims[0];
      ilower[1] = iy;
      iupper[1] = iy;
      HYPRE_StructVectorGetBoxValues(solvec, ilower, iupper, HYPREbuff);
      for (ix = 0; ix <= SolvIndices[0][1] - SolvIndices[0][0]; ix++)
        Efnew[Zbl + Ybl + xBuff + ix] += HYPREbuff[ix];
    }
  }

  //       destroy HYPRE solver structures
  HYPRE_StructGMRESDestroy(solver);
  HYPRE_StructPFMGDestroy(preconditioner);

#else  // ifdef USE_HYPRE

  ENZO_FAIL("FSProb_Evolve ERROR: this module requires USE_HYPRE to be set!");

#endif

  // enforce a solution floor on the radiation values
  Real Ef_floor = 1.0e-50;
  for (i = 0; i < ArrDims[0] * ArrDims[1] * ArrDims[2]; i++)
    Efnew[i] = enzo::max(Efnew[i], Ef_floor);

  // output status of resulting solution
  if (debug) {
    Efs_rms = sol->rmsnorm();
    Efs_max = sol->infnorm();
    enzo::print("    resulting internal (physical) values:\n");
    enzo::print("       Efs rms = {:10.4e} ({:8.2e}), max = {:10.4e} ({:8.2e})\n", Efs_rms,
                Efs_rms * EUnits, Efs_max, Efs_max * EUnits);
  }

  // estimate the next time step size (in case it is asked)
  Real diff, w, tmp;
  int x0len = LocDims[0] + GhDims[0][0] + GhDims[0][1];
  int x1len = LocDims[1] + GhDims[1][0] + GhDims[1][1];

  // perform local estimates for the radiation energy relative change
  Real dtfac = 0.0;   //// change this to an input parameter ////
  Real dtnorm = 2.0;  //// change this to an input parameter ////
  Real atol = 1.0;    //// change this to an input parameter ////
  Real mindt = 0.0;   //// change this to an input parameter ////
  if (dtfac > 0.0) {
    Real loc_est = 0.0;
    if (dtnorm > 0.0) {
      for (k = GhDims[2][0]; k < LocDims[2] + GhDims[2][0]; k++)
        for (j = GhDims[1][0]; j < LocDims[1] + GhDims[1][0]; j++)
          for (i = GhDims[0][0]; i < LocDims[0] + GhDims[0][0]; i++) {
            w = dtfac * (sqrt(fabs(Efnew[(k * x1len + j) * x0len + i] *
                                   Efold[(k * x1len + j) * x0len + i])) +
                         atol);
            diff = Efnew[(k * x1len + j) * x0len + i] - Efold[(k * x1len + j) * x0len + i];
            tmp = fabs(diff / w);
            loc_est += enzo::pow(tmp, dtnorm);
          }
    } else {
      for (k = GhDims[2][0]; k < LocDims[2] + GhDims[2][0]; k++)
        for (j = GhDims[1][0]; j < LocDims[1] + GhDims[1][0]; j++)
          for (i = GhDims[0][0]; i < LocDims[0] + GhDims[0][0]; i++) {
            w = dtfac * (sqrt(fabs(Efnew[(k * x1len + j) * x0len + i] *
                                   Efold[(k * x1len + j) * x0len + i])) +
                         atol);
            diff = Efnew[(k * x1len + j) * x0len + i] - Efold[(k * x1len + j) * x0len + i];
            tmp = fabs(diff / w);
            loc_est = (loc_est > tmp) ? loc_est : tmp;
          }
    }

    // communicate to obtain overall sum/max
    Real glob_est;
    int Nglobal = GlobDims[0] * GlobDims[1] * GlobDims[2];
#ifdef USE_MPI
    if (Nglobal == LocDims[0] * LocDims[1] * LocDims[2])
      glob_est = loc_est;
    else {
      MPI_Datatype DataType = enzo::mpi_type<Real>();
      if (dtnorm > 0.0)
        MPI_Allreduce(&loc_est, &glob_est, 1, DataType, MPI_SUM, MPI_COMM_WORLD);
      else
        MPI_Allreduce(&loc_est, &glob_est, 1, DataType, MPI_MAX, MPI_COMM_WORLD);
    }
#else
    glob_est = loc_est;
#endif

    // compute overall norm
    if (dtnorm > 0.0)
      glob_est = enzo::pow(glob_est / Nglobal, 1.0 / dtnorm);

    // compute time step estimate (physical units)
    dt_suggest = (glob_est == 0.0) ? huge_number : dt / glob_est;
    dt_suggest = enzo::min(dt_suggest, huge_number);

    // limit maximum growth per step
    dt_suggest = enzo::min(dt_suggest, 1.1 * dt);

    // rescale dt estimates to normalized values
    dt_suggest /= TimeUnits;

    // account for min/max time step size (according to user)
    dt_suggest = enzo::max(dt_suggest, mindt);
    dt_suggest = enzo::min(dt_suggest, maxdt);

    if (debug)
      enzo::print("    dt_suggest = {:8.2e}\n", dt_suggest);
    if (dt_suggest > 0.0)
      ThisGrid->GridData->SetMaxRadiationDt(dt_suggest);

  }  // end if (dtfac > 0.0)
  else if (maxdt > 0.0) {
    dt_suggest = maxdt;
    if (debug)
      enzo::print("    dt_suggest = {:8.2e}\n", dt_suggest);
    if (dt_suggest > 0.0)
      ThisGrid->GridData->SetMaxRadiationDt(dt_suggest);
  }

  // rescale results back to Enzo units
  sol->scale_component(0, EScale);

  // rescale the time to normalized values
  dt /= TimeUnits;
  told /= TimeUnits0;
  tnew /= TimeUnits;
  adot *= TimeUnits;
  adot0 *= TimeUnits0;

  // update Enzo data with new values (Enzo pointer to Ef is in U0)
  U0->copy(sol);

  // stop MPI timer, add to cumulative clock, output to stdout
#ifdef USE_MPI
  Real ftime = MPI_Wtime();
#else
  Real ftime = 0.0;
#endif
  FStime += ftime - stime;
  if (debug)
    enzo::print("    FS cumulative wall time = {:g}\n", FStime);

  if (debug)
    enzo::print("  =====================================================================\n");

  // return success
  return SUCCESS;
}
#endif
