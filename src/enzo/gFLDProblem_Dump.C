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
/  Gray Flux-Limited Diffusion Implicit Problem Class dump routine
/  
/
/  written by: Daniel Reynolds
/  date:       April, 2007
/  modified1:  
/
/  PURPOSE: Outputs entire problem state to stderr and files.  Useful 
/           upon solve failure.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDProblem.h"

// Purpose:
//   Diagnostic dump routine invoked on solver failure (or manual debugging) to print
//   gFLDProblem configuration, norms, and field/Jacobian/residual vector dumps.
//
// Diagnostics & Units:
//   Prints solver times (told, tnew, dt) and scaling factors (ErUnits, ecUnits, NiUnits,
//   and base Enzo units), plus RMS and infinity norms of state vectors (U0, ucur), RHS
//   vectors (rhs0, rhs), block Jacobian entries L[ns], opacities (OpacityP, OpacityE),
//   and the nonlinear residual f(ucur) = nlresid(tmp3, ucur).
//
// Algorithm Steps:
//   Step 1: Print scalar solver parameters and unit scalings to stderr when debug is set.
//   Step 2: Write module parameters to RTdump.params when debug is set.
//   Step 3: Report RMS and max norms for U0, ucur, rhs0, rhs, and L[ns] blocks.
//   Step 4: Dump U0, ucur, rhs0, rhs, and L[ns] components to *.vec files via writeall.
//   Step 5: Wrap OpacityP/OpacityE in a non-owning EnzoVector to log norms and dump files.
//   Step 6: Compute nlresid(tmp3, ucur), report component norms, and dump fu_*.vec files.
//
// Preconditions & Invariants:
//   Host-resident distributed EnzoVectors; rmsnorm_component, infnorm_component, and
//   writeall perform collective MPI operations, so all ranks must invoke Dump together.
//   Uses member workspace tmp3 without mutating U0 or ucur.
int gFLDProblem::Dump(EnzoVector *ucur) {
  // Step 1: Print scalar solver configuration and unit scaling factors.
  if (debug)
    enzo::print(stderr, "\n\nDumping gFLDProblem:\n");

  if (debug) {
    enzo::print(stderr, "  told = {:g}\n", told);
    enzo::print(stderr, "  tnew = {:g}\n", tnew);
    enzo::print(stderr, "  dt = {:g}\n", dt);
    enzo::print(stderr, "  theta = {:g}\n", theta);
    enzo::print(stderr, "  LimType = {}\n", LimType);
    enzo::print(stderr, "  Nchem = {}\n", Nchem);
    enzo::print(stderr, "  Model = {}\n", Model);
    enzo::print(stderr, "  AnalyticChem = {}\n", AnalyticChem);
    enzo::print(stderr, "  AprxJacobian = {}\n", approx_jac);
    enzo::print(stderr, "  ESpectrum = {}\n", ESpectrum);
    enzo::print(stderr, "  aUnits = {:g}\n", aUnits);
    enzo::print(stderr, "  ErUnits = {:g}\n", ErUnits);
    enzo::print(stderr, "  ecUnits = {:g}\n", ecUnits);
    enzo::print(stderr, "  NiUnits = {:g}\n", NiUnits);
    enzo::print(stderr, "  ErScale = {:g}\n", ErScale);
    enzo::print(stderr, "  ecScale = {:g}\n", ecScale);
    enzo::print(stderr, "  NiScale = {:g}\n", NiScale);
    enzo::print(stderr, "  DenUnits = {:g}\n", DenUnits);
    enzo::print(stderr, "  LenUnits = {:g}\n", LenUnits);
    enzo::print(stderr, "  TimeUnits = {:g}\n", TimeUnits);
    enzo::print(stderr, "  TempUnits = {:g}\n", TempUnits);
    enzo::print(stderr, "  VelUnits = {:g}\n", VelUnits);
    enzo::print(stderr, "  MassUnits = {:g}\n", MassUnits);
  }

  // Step 2: Serialize FLD module parameters to RTdump.params.
  if (debug) {
    enzo::print(stderr, "Dumping FLD module parameters to file RTdump.params\n");
    FILE *fptr = fopen("RTdump.params", "w");
    if (fptr != NULL) {
      this->WriteParameters(fptr);
      fclose(fptr);
    }
  }

  // Step 3: Compute and log RMS/max norms for state, RHS, and Jacobian blocks.
  Real rmstmp, inftmp;
  for (int ns = 0; ns <= Nchem + 1; ns++) {
    rmstmp = U0->rmsnorm_component(ns);
    inftmp = U0->infnorm_component(ns);
    if (debug)
      enzo::print(stderr, "\n  U0({}): rms = {:g}, max = {:g}\n", ns, rmstmp, inftmp);

    rmstmp = ucur->rmsnorm_component(ns);
    inftmp = ucur->infnorm_component(ns);
    if (debug)
      enzo::print(stderr, "  u({}): rms = {:g}, max = {:g}\n", ns, rmstmp, inftmp);

    rmstmp = rhs0->rmsnorm_component(ns);
    inftmp = rhs0->infnorm_component(ns);
    if (debug)
      enzo::print(stderr, "  rhs0({}): rms = {:g}, max = {:g}\n", ns, rmstmp, inftmp);

    rmstmp = rhs->rmsnorm_component(ns);
    inftmp = rhs->infnorm_component(ns);
    if (debug)
      enzo::print(stderr, "  rhs({}): rms = {:g}, max = {:g}\n", ns, rmstmp, inftmp);

    for (int ns2 = 0; ns2 <= Nchem + 1; ns2++) {
      rmstmp = (L[ns])->rmsnorm_component(ns2);
      inftmp = (L[ns])->infnorm_component(ns2);
      if (debug)
        enzo::print(stderr, "  Lblock({},{}): rms = {:g}, max = {:g}\n", ns, ns2, rmstmp, inftmp);
    }
  }

  // Step 4: Dump state, RHS, and Jacobian block vectors to *.vec files.
  char ofile[160];
  char tmp_str[64];
  char tmp_str2[64];
  for (int ns = 0; ns <= Nchem + 1; ns++) {
    enzo::format_to_buf(tmp_str, "{}", ns);

    enzo::format_to_buf(ofile, "u0_{}.vec", tmp_str);
    if (debug)
      enzo::print(stderr, "  writing U0({}) to {}\n", ns, ofile);
    U0->writeall(ofile, ns);

    enzo::format_to_buf(ofile, "u_{}.vec", tmp_str);
    if (debug)
      enzo::print(stderr, "  writing u({}) to {}\n", ns, ofile);
    ucur->writeall(ofile, ns);

    enzo::format_to_buf(ofile, "rhs0_{}.vec", tmp_str);
    if (debug)
      enzo::print(stderr, "  writing rhs0({}) to {}\n", ns, ofile);
    rhs0->writeall(ofile, ns);

    enzo::format_to_buf(ofile, "rhs_{}.vec", tmp_str);
    if (debug)
      enzo::print(stderr, "  writing rhs({}) to {}\n", ns, ofile);
    rhs->writeall(ofile, ns);

    // Dump Jacobian block coupling row ns to column ns2.
    for (int ns2 = 0; ns2 <= Nchem + 1; ns2++) {
      enzo::format_to_buf(tmp_str2, "{}", ns2);
      enzo::copy_str(ofile, "Lblock_");
      enzo::append_str(ofile, tmp_str);
      enzo::append_str(ofile, tmp_str2);
      enzo::append_str(ofile, ".vec");
      if (debug)
        enzo::print(stderr, "  writing Lblock({},{}) to {}\n", ns, ns2, ofile);
      (L[ns])->writeall(ofile, ns2);
    }
  }

  // Step 5: Wrap OpacityP/OpacityE in a non-owning vector and dump them.
  // output opacities (create temporary vector to do output)
  int empty = 1;
  EnzoVector Opacities =
      EnzoVector(LocDims[0], LocDims[1], LocDims[2], GhDims[0][0], GhDims[0][1], GhDims[1][0],
                 GhDims[1][1], GhDims[2][0], GhDims[2][1], 3, NBors[0][0], NBors[0][1], NBors[1][0],
                 NBors[1][1], NBors[2][0], NBors[2][1], empty);
  Opacities.SetData(0, OpacityP);
  Opacities.SetData(1, OpacityE);
  rmstmp = Opacities.rmsnorm_component(0);
  inftmp = Opacities.infnorm_component(0);
  if (debug)
    enzo::print(stderr, "\n  Planck mean opacity: rms = {:g}, max = {:g}\n", rmstmp, inftmp);
  rmstmp = Opacities.rmsnorm_component(1);
  inftmp = Opacities.infnorm_component(1);
  if (debug)
    enzo::print(stderr, "  Energy mean opacity: rms = {:g}, max = {:g}\n", rmstmp, inftmp);

  enzo::copy_str(ofile, "opacityP");
  enzo::append_str(ofile, ".vec");
  if (debug)
    enzo::print(stderr, "  writing Planck mean opacity to {}\n", ofile);
  Opacities.writeall(ofile, 0);
  enzo::copy_str(ofile, "opacityE");
  enzo::append_str(ofile, ".vec");
  if (debug)
    enzo::print(stderr, "  writing Energy mean opacity to {}\n", ofile);
  Opacities.writeall(ofile, 1);

  // Step 6: Evaluate nonlinear residual nlresid(tmp3, ucur) and dump it.
  // output current residual (store in tmp3)
  this->nlresid(tmp3, ucur);
  for (int ns = 0; ns <= Nchem + 1; ns++) {
    rmstmp = tmp3->rmsnorm_component(ns);
    inftmp = tmp3->infnorm_component(ns);
    if (debug)
      enzo::print(stderr, "  f({}): rms = {:g}, max = {:g}\n", ns, rmstmp, inftmp);
    enzo::format_to_buf(tmp_str, "{}", ns);
    enzo::format_to_buf(ofile, "fu_{}.vec", tmp_str);
    if (debug)
      enzo::print(stderr, "  writing f({}) to {}\n", ns, ofile);
    tmp3->writeall(ofile, ns);
  }

  return SUCCESS;
}
#endif
