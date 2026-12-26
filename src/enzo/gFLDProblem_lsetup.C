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
/  Gray Flux-Limited Diffusion Implicit Problem linear Newton system 
/  setup function
/
/  written by: Daniel Reynolds
/  date:       August, 2006
/  modified1:  
/
/  PURPOSE: Called by implicit solver to notify the Problem of 
/           updates to the current state (given in the vector u), 
/           so that the linear system matrix J(u) may be updated 
/           if necessary.  For the gray FLD problem, we here compute 
/           only the local Jacobian components over the domain, and 
/           leave the actual matrix setup/solve for the lsolve 
/           routine, since we use a Schur-complement formulation for 
/           the linear system solution.
/
************************************************************************/
#ifdef TRANSFER
#include <vector>

#include "gFLDProblem.h"
#include "mpi/EnzoMpiCollectives.h"

// Purpose & pipeline role:
//   Updates the spatially local block Jacobian L = I - dt*theta * dF_loc/du at the
//   current Newton iterate u (at time tnew) for the gray FLD implicit step. Called
//   by the inexact-Newton solver before lsolve, which forms and solves the Schur
//   complement system using the stored L[0..Nchem+1] blocks.
//
// Governing equations & discretization:
//   For the theta-method residual u - U0 - dt*theta*F(u) - dt*(1-theta)*F(U0) = 0,
//   evaluates L_{ij} = delta_{ij} - dt*theta * (dF_loc_i / du_j) in scaled code units.
//   Models {1, 4, 5, 10} with approx_jac == 0 invoke analytic Fortran derivatives via
//   LocalJac; all other cases (including Model 2) use forward finite differences with
//   step sigma = sqrt(eps) * max(|u_s|, 1e-3 * utypical_s). Under AnalyticChem == 1,
//   rows 1..1+Nchem differentiate AnalyticResid directly without the -dt*theta factor.
//
// Algorithm steps:
//   Step 1: Validate prepared state and u dimensions against LocDims/ArrDims; zero L.
//   Step 2: Analytic branch (approx_jac == 0, Model in {1,4,5,10}): unpack L/u views,
//           call LocalJac, scale by -dt*theta, and add the identity diagonal.
//   Step 3: Approximate branch: compute species typical magnitudes via a coalesced
//           MPI_Iallreduce (using RMS eh/ecScale for ec because ec0 = 0).
//   Step 4: Evaluate finite-difference Jacobian columns using LocRHS and, when
//           AnalyticChem == 1, AnalyticResid for gas energy and chemistry rows.
//   Step 5: Add a unit diagonal to L[1](1) for isothermal AnalyticChem + Model 4 so
//           the decoupled gas-energy block remains nonsingular.
//
// Residency & invariants:
//   Host-only execution; reads U0, eh, and u without modifying u. Overwrites tmp1-tmp3
//   in the finite-difference branch. Uses enzo::mpi::AsyncReduction under USE_MPI.
int gFLDProblem::lsetup(EnzoVector *u) {
  //   if (debug)  printf("Entering gFLDProblem::lsetup routine\n");

  // Step 1: validate problem readiness and vector layout against local/ghost dims
  if (!prepared)
    ENZO_FAIL("lsetup error: gFLDProblem not yet prepared");

  // get local mesh description
  int usz[4], ghXl, ghXr, ghYl, ghYr, ghZl, ghZr;
  u->size(&usz[0], &usz[1], &usz[2], &usz[3], &ghXl, &ghXr, &ghYl, &ghYr, &ghZl, &ghZr);
  if (usz[0] != LocDims[0])
    ENZO_FAIL("lsetup error: x0 vector dims do not match");
  if (usz[1] != LocDims[1])
    ENZO_FAIL("lsetup error: x1 vector dims do not match");
  if (usz[2] != LocDims[2])
    ENZO_FAIL("lsetup error: x2 vector dims do not match");
  if (usz[3] != (2 + Nchem))
    ENZO_FAIL("lsetup error: nspecies do not match");
  if ((usz[0] + ghXl + ghXr) != ArrDims[0])
    ENZO_FAIL("lsetup error: x0 vector sizes do not match");
  if ((usz[1] + ghYl + ghYr) != ArrDims[1])
    ENZO_FAIL("lsetup error: x1 vector sizes do not match");
  if ((usz[2] + ghZl + ghZr) != ArrDims[2])
    ENZO_FAIL("lsetup error: x2 vector sizes do not match");

  // clear Jacobian data arrays
  int i, j, ns;
  for (ns = 0; ns < (2 + Nchem); ns++)
    L[ns]->constant(0.0);

  // Step 2: Compute local Jacobian analytically for Models {1, 4, 5, 10} when
  // approx_jac == 0 (otherwise fall back to finite-difference approximation).
  if ((approx_jac == 0) && ((Model == 10) || (Model == 4) || (Model == 5) || (Model == 1))) {
    // access variables, Jacobian blocks; allocate temporary variables
    Real *Eg = NULL, *ec = NULL, *nHI = NULL, *nHeI = NULL, *nHeII = NULL;
    Real *Egjac_Eg = NULL, *Egjac_ec = NULL, *Egjac_HI = NULL, *Egjac_HeI = NULL,
         *Egjac_HeII = NULL;
    Real *ecjac_Eg = NULL, *ecjac_ec = NULL, *ecjac_HI = NULL, *ecjac_HeI = NULL,
         *ecjac_HeII = NULL;
    Real *HIjac_Eg = NULL, *HIjac_ec = NULL, *HIjac_HI = NULL, *HIjac_HeI = NULL,
         *HIjac_HeII = NULL;
    Real *HeIjac_Eg = NULL, *HeIjac_ec = NULL, *HeIjac_HI = NULL, *HeIjac_HeI = NULL,
         *HeIjac_HeII = NULL;
    Real *HeIIjac_Eg = NULL, *HeIIjac_ec = NULL, *HeIIjac_HI = NULL, *HeIIjac_HeI = NULL,
         *HeIIjac_HeII = NULL;
    Eg = u->GetData(0);
    ec = u->GetData(1);
    Egjac_Eg = (L[0])->GetData(0);
    Egjac_ec = (L[0])->GetData(1);
    ecjac_Eg = (L[1])->GetData(0);
    ecjac_ec = (L[1])->GetData(1);

    // no chemistry species: leave species pointers and cross-blocks NULL
    if (Nchem == 0) {
      nHI = nHeI = nHeII = NULL;
      Egjac_HI = Egjac_HeI = Egjac_HeII = NULL;
      ecjac_HI = ecjac_HeI = ecjac_HeII = NULL;
      HIjac_Eg = HIjac_ec = HIjac_HI = HIjac_HeI = HIjac_HeII = NULL;
      HeIjac_Eg = HeIjac_ec = HeIjac_HI = HeIjac_HeI = HeIjac_HeII = NULL;
      HeIIjac_Eg = HeIIjac_ec = HeIIjac_HI = HeIIjac_HeI = HeIIjac_HeII = NULL;
      // pure-hydrogen chemistry: bind HI state and 3x3 (Eg, ec, HI) Jacobian blocks
    } else if (Nchem == 1) {
      nHI = u->GetData(2);
      nHeI = nHeII = NULL;

      Egjac_HI = (L[0])->GetData(2);
      Egjac_HeI = Egjac_HeII = NULL;

      ecjac_HI = (L[1])->GetData(2);
      ecjac_HeI = ecjac_HeII = NULL;

      HIjac_Eg = (L[2])->GetData(0);
      HIjac_ec = (L[2])->GetData(1);
      HIjac_HI = (L[2])->GetData(2);
      HIjac_HeI = HIjac_HeII = NULL;

      HeIjac_Eg = HeIjac_ec = HeIjac_HI = HeIjac_HeI = HeIjac_HeII = NULL;
      HeIIjac_Eg = HeIIjac_ec = HeIIjac_HI = HeIIjac_HeI = HeIIjac_HeII = NULL;
      // hydrogen+helium chemistry: bind HI/HeI/HeII state and 5x5 Jacobian blocks
    } else if (Nchem == 3) {
      nHI = u->GetData(2);
      nHeI = u->GetData(3);
      nHeII = u->GetData(4);

      Egjac_HI = (L[0])->GetData(2);
      Egjac_HeI = (L[0])->GetData(3);
      Egjac_HeII = (L[0])->GetData(4);

      ecjac_HI = (L[1])->GetData(2);
      ecjac_HeI = (L[1])->GetData(3);
      ecjac_HeII = (L[1])->GetData(4);

      HIjac_Eg = (L[2])->GetData(0);
      HIjac_ec = (L[2])->GetData(1);
      HIjac_HI = (L[2])->GetData(2);
      HIjac_HeI = (L[2])->GetData(3);
      HIjac_HeII = (L[2])->GetData(4);

      HeIjac_Eg = (L[3])->GetData(0);
      HeIjac_ec = (L[3])->GetData(1);
      HeIjac_HI = (L[3])->GetData(2);
      HeIjac_HeI = (L[3])->GetData(3);
      HeIjac_HeII = (L[3])->GetData(4);

      HeIIjac_Eg = (L[4])->GetData(0);
      HeIIjac_ec = (L[4])->GetData(1);
      HeIIjac_HI = (L[4])->GetData(2);
      HeIIjac_HeI = (L[4])->GetData(3);
      HeIIjac_HeII = (L[4])->GetData(4);
    }

    // call the analytic jacobian computation routine
    if (this->LocalJac(Egjac_Eg, Egjac_ec, Egjac_HI, Egjac_HeI, Egjac_HeII, ecjac_Eg, ecjac_ec,
                       ecjac_HI, ecjac_HeI, ecjac_HeII, HIjac_Eg, HIjac_ec, HIjac_HI, HIjac_HeI,
                       HIjac_HeII, HeIjac_Eg, HeIjac_ec, HeIjac_HI, HeIjac_HeI, HeIjac_HeII,
                       HeIIjac_Eg, HeIIjac_ec, HeIIjac_HI, HeIIjac_HeI, HeIIjac_HeII, &tnew, Eg, ec,
                       nHI, nHeI, nHeII) == FAIL)
      ENZO_FAIL("lsetup: LocalJac failure!");

    // rescale local Jacobians by dt*theta for implicit time-stepping,
    // and add identity contribution
    for (i = 0; i < 2 + Nchem; i++) {
      for (j = 0; j < 2 + Nchem; j++) {
        (L[i])->scale_component(j, -dt * theta);
      }
      (L[i])->addconst_component(i, 1.0);
    }

  }

  //    approximate Jacobian
  // Step 3: approximate branch; gather global typical scales in one async reduction
  else {
    // we compute the local components of the Jacobian system via
    // finite-differencing.
    //   get typical values for input vectors via a single coalesced MPI_Iallreduce
    std::vector<Real> utypical(2 + Nchem, 0.0);
    std::vector<Real> sum_in(2 + Nchem, 0.0);
    std::vector<Real> sum_out(2 + Nchem, 0.0);
    sum_in[0] = U0->local_sum_sq_component(0);  // radiation energy
    for (i = 2; i < Nchem + 2; i++)             // chemistry
      sum_in[i] = U0->local_sum_sq_component(i);

    //      override fluid energy correction typical value (since ec0=0)
    Real dtmp1 = 0.0;
    for (i = 0; i < ArrDims[0] * ArrDims[1] * ArrDims[2]; i++)
      dtmp1 += eh[i] * eh[i];
    dtmp1 = sqrt(dtmp1 / ArrDims[0] / ArrDims[1] / ArrDims[2]) / ecScale;
    sum_in[1] = dtmp1;
    sum_out = sum_in;
#ifdef USE_MPI
    const bool need_reduce =
        (!U0->is_single_rank_domain()) || (layout[0] * layout[1] * layout[2] != 1);
    enzo::mpi::AsyncReduction<Real> typ_red;
    if (need_reduce) {
      typ_red.start_allreduce(sum_in.data(), sum_out.data(), 2 + Nchem, MPI_SUM, MPI_COMM_WORLD);
    }
    if (need_reduce) {
      typ_red.wait();
    }
#endif
    const Real gnorm_scale =
        static_cast<Real>(U0->num_species()) / static_cast<Real>(U0->global_size());
    utypical[0] = sqrt(sum_out[0] * gnorm_scale);
    for (i = 2; i < Nchem + 2; i++)
      utypical[i] = sqrt(sum_out[i] * gnorm_scale);
#ifdef USE_MPI
    utypical[1] = (layout[0] * layout[1] * layout[2] == 1)
                      ? dtmp1
                      : (sum_out[1] / NumberOfProcessors);  // estimate based on equidistribution
#else
    utypical[1] = dtmp1;
#endif

    //      just in case any of the species are not currently used
    for (i = 0; i < Nchem + 2; i++)
      utypical[i] = (utypical[i] == 0.0) ? 1.0 : utypical[i];

    // Step 4: evaluate base RHS, machine epsilon, and forward-difference columns
    EnzoVector *fval = tmp1;
    EnzoVector *utmp = tmp2;
    EnzoVector *ftmp = tmp3;

    //   compute the local rhs at the current state, new time (fval)
    if (this->LocRHS(fval, tnew, u) == FAIL)
      ENZO_FAIL("lsetup error: LocRHS failure");

    // determine floating-point roundoff
    Real epsilon = 1.0;
    while ((1.0 + epsilon * 0.5) > 1.0)
      epsilon *= 0.5;

    // approximate the local jacobian components differently,
    // depending on whether we are using AnalyticChem or not.
    int iz, iy, ix, idx, ns2;
    Real sigma, *uarray, *utmparray, *farray, *ftmparray, *Lblock;
    Real typfac = 0.001;
    if (AnalyticChem == 1) {
      /////////// First, adjust fval(2:3) to use analytical residual ///////////
      if (this->AnalyticResid(U0, u, fval, dt) == FAIL)
        ENZO_FAIL("lsetup error: AnalyticResid failure");

      /////////// Second, handle the radiation (theta method) ///////////
      //   perturb each component of the current state (utmp),
      //   for each perturbation, compute the local rhs (ftmp);
      //   with these, approximate the Jacobian columns of E wrt that component (L)
      for (ns = 0; ns < (2 + Nchem); ns++) {
        // [re]set utmp to the current state
        utmp->copy(u);

        // perturb the appropriate component of utmp
        uarray = u->GetData(ns);
        utmparray = utmp->GetData(ns);
        for (iz = ghZl; iz < ghZl + usz[2]; iz++) {
          for (iy = ghYl; iy < ghYl + usz[1]; iy++) {
            for (ix = ghXl; ix < ghXl + usz[0]; ix++) {
              idx = (iz * ArrDims[1] + iy) * ArrDims[0] + ix;
              // sigma = sqrt(epsilon)*max(fabs(uarray[idx]),1.0);
              sigma = sqrt(epsilon) * enzo::max(fabs(uarray[idx]), typfac * utypical[ns]);
              utmparray[idx] += sigma;
            }
          }
        }

        // compute the local rhs due to this perturbation (ftmp)
        if (this->LocRHS(ftmp, tnew, utmp) == FAIL)
          ENZO_FAIL("lsetup error: LocRHS failure");

        // store the resulting Jacobian approximations to E components
        farray = fval->GetData(0);
        ftmparray = ftmp->GetData(0);
        Lblock = (L[0])->GetData(ns);
        for (iz = ghZl; iz < ghZl + usz[2]; iz++) {
          for (iy = ghYl; iy < ghYl + usz[1]; iy++) {
            for (ix = ghXl; ix < ghXl + usz[0]; ix++) {
              idx = (iz * ArrDims[1] + iy) * ArrDims[0] + ix;
              // sigma = sqrt(epsilon)*max(fabs(uarray[idx]),1.0);
              sigma = sqrt(epsilon) * enzo::max(fabs(uarray[idx]), typfac * utypical[ns]);
              Lblock[idx] = -dt * theta * (ftmparray[idx] - farray[idx]) / sigma;
            }  // ix loop
          }  // iy loop
        }  // iz loop
      }  // ns loop

      // add identity contribution to Jac_EE
      (L[0])->addconst_component(0, 1.0);

      /////////// Now, handle the remaining components ///////////
      for (ns = 0; ns < (2 + Nchem); ns++) {
        // [re]set utmp to the current state
        utmp->copy(u);

        // perturb the appropriate component of utmp
        uarray = u->GetData(ns);
        utmparray = utmp->GetData(ns);
        for (iz = ghZl; iz < ghZl + usz[2]; iz++) {
          for (iy = ghYl; iy < ghYl + usz[1]; iy++) {
            for (ix = ghXl; ix < ghXl + usz[0]; ix++) {
              idx = (iz * ArrDims[1] + iy) * ArrDims[0] + ix;
              // sigma = sqrt(epsilon)*max(fabs(uarray[idx]),1.0);
              sigma = sqrt(epsilon) * enzo::max(fabs(uarray[idx]), typfac * utypical[ns]);
              utmparray[idx] += sigma;
            }
          }
        }

        // compute the AnalyticResid due to this perturbation (ftmp)
        if (this->AnalyticResid(U0, utmp, ftmp, dt) == FAIL)
          ENZO_FAIL("lsetup error: AnalyticResid failure");

        // store the resulting Jacobian approximations
        for (ns2 = 1; ns2 < (2 + Nchem); ns2++) {
          farray = fval->GetData(ns2);
          ftmparray = ftmp->GetData(ns2);
          Lblock = (L[ns2])->GetData(ns);
          for (iz = ghZl; iz < ghZl + usz[2]; iz++) {
            for (iy = ghYl; iy < ghYl + usz[1]; iy++) {
              for (ix = ghXl; ix < ghXl + usz[0]; ix++) {
                idx = (iz * ArrDims[1] + iy) * ArrDims[0] + ix;
                // sigma = sqrt(epsilon)*max(fabs(uarray[idx]),1.0);
                sigma = sqrt(epsilon) * enzo::max(fabs(uarray[idx]), typfac * utypical[ns]);
                Lblock[idx] = (ftmparray[idx] - farray[idx]) / sigma;
              }  // ix loop
            }  // iy loop
          }  // iz loop
        }  // ns2 loop
      }  // ns loop

      // If we're not using AnalyticChem, do this as usual
    } else {
      //   perturb each component of the current state (utmp),
      //   for each perturbation, compute the local rhs (ftmp);
      //   with these, approximate the Jacobian columns wrt that component (L)
      for (ns = 0; ns < (2 + Nchem); ns++) {
        // [re]set utmp to the current state
        utmp->copy(u);

        // perturb the appropriate component of utmp
        uarray = u->GetData(ns);
        utmparray = utmp->GetData(ns);
        for (iz = ghZl; iz < ghZl + usz[2]; iz++) {
          for (iy = ghYl; iy < ghYl + usz[1]; iy++) {
            for (ix = ghXl; ix < ghXl + usz[0]; ix++) {
              idx = (iz * ArrDims[1] + iy) * ArrDims[0] + ix;
              // sigma = sqrt(epsilon)*max(fabs(uarray[idx]),1.0);
              sigma = sqrt(epsilon) * enzo::max(fabs(uarray[idx]), typfac * utypical[ns]);
              utmparray[idx] += sigma;
            }
          }
        }

        // compute the local rhs due to this perturbation (ftmp)
        if (this->LocRHS(ftmp, tnew, utmp) == FAIL)
          ENZO_FAIL("lsetup error: LocRHS failure");

        // store the resulting Jacobian approximations
        for (ns2 = 0; ns2 < (2 + Nchem); ns2++) {
          farray = fval->GetData(ns2);
          ftmparray = ftmp->GetData(ns2);
          Lblock = (L[ns2])->GetData(ns);
          for (iz = ghZl; iz < ghZl + usz[2]; iz++) {
            for (iy = ghYl; iy < ghYl + usz[1]; iy++) {
              for (ix = ghXl; ix < ghXl + usz[0]; ix++) {
                idx = (iz * ArrDims[1] + iy) * ArrDims[0] + ix;
                // sigma = sqrt(epsilon)*max(fabs(uarray[idx]),1.0);
                sigma = sqrt(epsilon) * enzo::max(fabs(uarray[idx]), typfac * utypical[ns]);
                Lblock[idx] = -dt * theta * (ftmparray[idx] - farray[idx]) / sigma;
              }  // ix loop
            }  // iy loop
          }  // iz loop
        }  // ns2 loop
      }  // ns loop

      // add identity contribution to self-variable local matrices
      for (i = 0; i < 2 + Nchem; i++)
        (L[i])->addconst_component(i, 1.0);

    }  // if (AnalyticChem)

  }  // end approximate Jacobian

  // Step 5: keep decoupled isothermal ec block nonsingular under AnalyticChem
  if ((AnalyticChem == 1) && (Model == 4))
    (L[1])->addconst_component(1, 1.0);

  // return success
  return SUCCESS;
}
#endif
