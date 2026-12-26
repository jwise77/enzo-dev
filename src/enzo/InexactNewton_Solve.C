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
/  Inexact Newton Solve Routine
/
/  written by: Daniel R. Reynolds
/  date:       March, 2006
/  modified1:
/
/  PURPOSE: Implements a damped inexact Newton method:  Given an initial 
/           guess x0, while nonlinear residual is too large, do
/                  (i) solve J(x)*s = -f(x) + r
/                 (ii) update x += l*s, for 0 < l <= 1
/           where J(x) = d/dx[f(x)] is the Jacobian matrix.
/
/           The measure of nonlinear convergence is given via NtolNorm, 
/           where different values denote different measures of 
/           nonlinear convergence:
/                  0  ->  ||f(x)||_rms < Ntol
/                  1  ->  ||f(x)||_inf < Ntol
/                  2  ->  ||f(x)||_rms / ||f(x0)||_rms < Ntol
/                  3  ->  ||f(x)||_inf / ||f(x0)||_inf  < Ntol
/                  4  ->  ||f(x)||_rms / ||x||_rms < Ntol
/                  5  ->  ||f(x)||_inf / ||x||_inf < Ntol
/                  6  ->  ||f(x)||_rms / ||x0||_rms < Ntol
/                  7  ->  ||f(x)||_inf / ||x0||_inf < Ntol
/           where ||.||_rms denotes the root-mean-squared norm (2-norm 
/           divided by number of values) and ||.||_inf denotes the 
/           infinity norm (or maximum absolute value).  Choices 1 and 2 
/           require raw residual values below Ntol; choices 2 and 3 
/           require relative residual decrease below Ntol; choices 4 
/           and 5 weight the residual by the magnitude of the solution; 
/           choices 6 and 7 weight the residual by the magnitude of the 
/           previous time-level solution.  Control over the test type 
/           and Ntol are given through the SetNewtonNorm() and 
/           SetNewtonTolerance() routines.
/
/           The inexactness parameter, r, in step (i) is given through 
/           the InexactNewtonForce() routine.  The linesearch step size
/           l is found in the LinesearchStepSize() routine.  The linear 
/           solver used in step (i) is provided by the problem-specific 
/           lsolve() routine.
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif

#include "performance.h"
#include "InexactNewton.h"
#include "global_data.h"
#include "mpi/EnzoMpiCollectives.h"

// Purpose: Solve the nonlinear system f(x) = 0 with a damped inexact Newton
//   method: solve J(x) * dx = f(x) (with forcing INforce) and update
//   x <- x - LSsize * dx until the NtolNorm-selected residual measure falls
//   below Ntol or Nmax_it iterations are reached.
//
// Discretization & scaling: Supports norms 0-7 (absolute, initial-relative,
//   solution-relative, and previous-solution-relative RMS or infinity norms;
//   see file header). Residual/solution units follow prob's EnzoVector scaling.
//   If normscale < 1e-16, it resets to 1.0 to avoid dividing by zero.
//
// Inputs/outputs:
//   prob - NonlinearProblemABC supplying nlresid, lsetup, and lsolve callbacks.
//   x    - initial guess on entry, updated solution vector on exit.
//   Returns SUCCESS (or FAIL on nlresid, INforce, lsetup, lsolve, or vector error).
//
// Algorithm steps:
//   Step 1: Evaluate initial residual, coalesce RMS/max norms, set normscale.
//   Step 2: Run Newton loop (INforce, lsetup, lsolve, damped linesearch or axpy).
//   Step 3: Coalesce post-step norms, update fnormtest, exit when < Ntol.
//
// Residency/MPI: Host-orchestrated across MPI_COMM_WORLD. Skips MPI collectives
//   when is_single_rank_domain() is true; otherwise overlaps up to two
//   non-blocking AsyncReduction calls (sum and max) per pass to hide latency.
int InexactNewtonSolver::Solve(NonlinearProblemABC *prob, EnzoVector *x) {
  //   if (debug)  printf("Entering InexactNewtonSolver::Solve routine\n");

  // local variable (for convergence test)
  Real normscale = 1.0, fnormtest = 0.0;

  // Step 1: Evaluate initial residual and coalesce scaling norms via AsyncReduction.
  if (prob->nlresid(fvec, x) != SUCCESS) {
    enzo::print(stderr, "Error in problem nlresid routine.\n");
    return FAIL;
  }
  // Coalesce initial residual and scaling norms into concurrent non-blocking reductions.
  Real sum_in[2] = {fvec->local_sum_sq(), Real(0)};
  Real max_in[2] = {Real(0), Real(0)};
  int n_sum = 1, n_max = 0;
  if (NtolNorm == 1 || NtolNorm == 3 || NtolNorm == 5) {
    max_in[n_max++] = fvec->local_max_abs();
  }
  if (NtolNorm == 4 || NtolNorm == 6) {
    sum_in[n_sum++] = x->local_sum_sq();
  }
  if (NtolNorm == 5 || NtolNorm == 7) {
    max_in[n_max++] = x->local_max_abs();
  }
  if (NtolNorm == 7) {
    max_in[n_max++] = fvec->local_max_abs();
  }
  Real sum_out[2] = {sum_in[0], sum_in[1]};
  Real max_out[2] = {max_in[0], max_in[1]};
#ifdef USE_MPI
  if (!fvec->is_single_rank_domain()) {
    enzo::mpi::AsyncReduction<Real> sum_red;
    enzo::mpi::AsyncReduction<Real> max_red;
    sum_red.start_allreduce(sum_in, sum_out, n_sum, MPI_SUM, MPI_COMM_WORLD);
    if (n_max > 0) {
      max_red.start_allreduce(max_in, max_out, n_max, MPI_MAX, MPI_COMM_WORLD);
    }
    sum_red.wait();
    if (n_max > 0) {
      max_red.wait();
    }
  }
#endif
  fnorm = fnorm0 = sqrt(sum_out[0] / fvec->global_size());

  // set convergence norm scalings if needed
  if (NtolNorm == 2)
    normscale = fnorm0;
  else if (NtolNorm == 3)
    normscale = max_out[0];
  else if (NtolNorm == 6)
    normscale = sqrt(sum_out[1] / x->global_size());
  else if (NtolNorm == 7)
    normscale = max_out[0];
  if (normscale < 1e-16)
    normscale = 1.0;  // just in case

  // base convergence test scaling off of NtolNorm
  if (NtolNorm == 0)
    fnormtest = fnorm;
  else if (NtolNorm == 1)
    fnormtest = max_out[0];
  else if (NtolNorm == 2)
    fnormtest = fnorm / normscale;
  else if (NtolNorm == 3)
    fnormtest = max_out[0] / normscale;
  else if (NtolNorm == 4)
    fnormtest = fnorm / sqrt(sum_out[1] / x->global_size());
  else if (NtolNorm == 5)
    fnormtest = max_out[0] / max_out[1];
  else if (NtolNorm == 6)
    fnormtest = fnorm / normscale;
  else if (NtolNorm == 7)
    fnormtest = max_out[1] / normscale;
  else
    fnormtest = fnorm;

  // Step 2: Run Newton iterations while the scaled residual exceeds Ntol.
  Niters = 0;
  if (fnormtest >= Ntol) {
    for (Niters = 0; Niters < Nmax_it; Niters++) {
      if (debug) {
        enzo::print("  -----------------------------------------------------------------------\n");
        enzo::print("   Newton iteration {}, ||f|| = {:g} (tol = {:g})\n", Niters, fnormtest, Ntol);
        enzo::print("  -----------------------------------------------------------------------\n");
      }

      // obtain inexact Newton force
      if (InexactNewtonForce() != SUCCESS) {
        enzo::print(stderr, "Error: Inexact Newton Force error\n");
        return FAIL;
      }

      // set up Jacobian for Newton solve
      if (prob->lsetup(x) != SUCCESS) {
        enzo::print(stderr, "Error: Newton linear system setup error\n");
        return FAIL;
      }

      // solve problem-specific inexact Newton system, J(u)*dx=f
      if (prob->lsolve(dx, fvec, x, INforce) != SUCCESS) {
        enzo::print(stderr, "Error: Newton linear solver error\n");
        return FAIL;
      }

      if (DampNewt != 0) {
        // perform linesearch globalization
        if (LinesearchStepSize(prob, x, dx) != SUCCESS) {
          // 	  fprintf(stderr,"Error: Line-search step size error\n");
          // 	  return FAIL;
        }
        // NOTE: after a successful linesearch globalization, the temporary
        // vector tmp1 contains the Newton updated state x = x - LSsize*dx;
        // fvec contains the corresponding nonlinear residual, and fnorm
        // contains the RMS norm of fvec.

        // copy vtmp1 to x
        if (x->copy(tmp1) != SUCCESS) {
          enzo::print(stderr, "Error in EnzoVector copy routine\n");
          return FAIL;
        }
      } else {
        // perform the update manually
        LSsize = 1.0;
        if (x->axpy(-LSsize, dx) != SUCCESS) {
          enzo::print(stderr, "Error in EnzoVector axpy routine!\n");
          return FAIL;
        }
        if (prob->nlresid(fvec, x) != SUCCESS) {
          enzo::print(stderr, "Error in Problem nlresid routine!\n");
          return FAIL;
        }
      }

      // Step 3: Coalesce post-update residual/solution norms into async reductions.
      Real iter_sum_in[2] = {Real(0), Real(0)};
      Real iter_max_in[2] = {Real(0), Real(0)};
      int iter_n_sum = 0, iter_n_max = 0;
      const bool need_fnorm = (DampNewt == 0);
      if (need_fnorm) {
        iter_sum_in[iter_n_sum++] = fvec->local_sum_sq();
      }
      if (NtolNorm == 1 || NtolNorm == 3 || NtolNorm == 5 || NtolNorm == 7) {
        iter_max_in[iter_n_max++] = fvec->local_max_abs();
      }
      if (NtolNorm == 4) {
        iter_sum_in[iter_n_sum++] = x->local_sum_sq();
      }
      if (NtolNorm == 5) {
        iter_max_in[iter_n_max++] = x->local_max_abs();
      }
      Real iter_sum_out[2] = {iter_sum_in[0], iter_sum_in[1]};
      Real iter_max_out[2] = {iter_max_in[0], iter_max_in[1]};
      // Dispatch sum and max reductions concurrently across non-singleton MPI domains.
#ifdef USE_MPI
      if (!fvec->is_single_rank_domain() && (iter_n_sum > 0 || iter_n_max > 0)) {
        enzo::mpi::AsyncReduction<Real> isum_red;
        enzo::mpi::AsyncReduction<Real> imax_red;
        if (iter_n_sum > 0) {
          isum_red.start_allreduce(iter_sum_in, iter_sum_out, iter_n_sum, MPI_SUM, MPI_COMM_WORLD);
        }
        if (iter_n_max > 0) {
          imax_red.start_allreduce(iter_max_in, iter_max_out, iter_n_max, MPI_MAX, MPI_COMM_WORLD);
        }
        if (iter_n_sum > 0) {
          isum_red.wait();
        }
        if (iter_n_max > 0) {
          imax_red.wait();
        }
      }
#endif
      if (need_fnorm) {
        fnorm = sqrt(iter_sum_out[0] / fvec->global_size());
      }
      const Real x_rms =
          (NtolNorm == 4) ? sqrt(iter_sum_out[need_fnorm ? 1 : 0] / x->global_size()) : Real(1);

      // base convergence test scaling off of NtolNorm
      if (NtolNorm == 0)
        fnormtest = fnorm;
      else if (NtolNorm == 1)
        fnormtest = iter_max_out[0];
      else if (NtolNorm == 2)
        fnormtest = fnorm / normscale;
      else if (NtolNorm == 3)
        fnormtest = iter_max_out[0] / normscale;
      else if (NtolNorm == 4)
        fnormtest = fnorm / x_rms;
      else if (NtolNorm == 5)
        fnormtest = iter_max_out[0] / iter_max_out[1];
      else if (NtolNorm == 6)
        fnormtest = fnorm / normscale;
      else if (NtolNorm == 7)
        fnormtest = iter_max_out[0] / normscale;

      // check for convergence, otherwise set old residual value for next pass
      if (fnormtest < Ntol) {
        Niters += 1;
        break;
      } else
        fnorm0 = fnorm;
    }
  }

  // output final residual and return
  if (debug) {
    enzo::print("  -----------------------------------------------------------------------\n");
    enzo::print("   Final Newton residual: {} iters, ||f|| = {:g} (tol = {:g})\n",
                std::int32_t(Niters), fnormtest, Ntol);
    enzo::print("  =======================================================================\n");
  }

  return SUCCESS;
}
