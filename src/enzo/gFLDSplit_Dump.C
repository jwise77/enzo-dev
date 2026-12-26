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
/  Dump routine
/  
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  
/
/  PURPOSE: Outputs entire problem state to stderr and files.  Useful 
/           upon solve failure.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"

// Diagnostic dump invoked on solver failure: when debug is nonzero, prints timestep/unit
// metadata and component RMS/inf norms to stderr and writes parameters to RTdump.params.
// Unconditionally writes global component vectors U0 and ucur to u0_<ns>.vec and u_<ns>.vec
// for ns = 0..Nchem+1 via EnzoVector::writeall (collective MPI I/O when USE_MPI is enabled).
int gFLDSplit::Dump(EnzoVector *ucur) {
  if (debug)
    enzo::print(stderr, "\n\nDumping gFLDSplit:\n");

  // Print solver clocks, subcycle limits, model flags, and unit/scaling factors.
  if (debug) {
    enzo::print(stderr, "  told = {:g}\n", told);
    enzo::print(stderr, "  tnew = {:g}\n", tnew);
    enzo::print(stderr, "  dt = {:g}\n", dt);
    enzo::print(stderr, "  dtrad = {:g}\n", dtrad);
    enzo::print(stderr, "  dtchem = {:g}\n", dtchem);
    enzo::print(stderr, "  maxsubcycles = {:g}\n", maxsubcycles);
    enzo::print(stderr, "  maxchemsub = {:g}\n", maxchemsub);
    enzo::print(stderr, "  theta = {:g}\n", theta);
    enzo::print(stderr, "  Nchem = {}\n", Nchem);
    enzo::print(stderr, "  Model = {}\n", Model);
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
    enzo::print(stderr, "  VelUnits = {:g}\n", VelUnits);
  }

  // Write full FLD parameter configuration to RTdump.params.
  if (debug) {
    enzo::print(stderr, "Dumping FLD module parameters to file RTdump.params\n");
    FILE *fptr = fopen("RTdump.params", "w");
    if (fptr != NULL) {
      this->WriteParameters(fptr);
      fclose(fptr);
    }
  }

  // Report global RMS and Linf norms for old (U0) and current (ucur) scaled state vectors.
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
  }

  // Serialize every state component (0: Er, 1: ec, 2..Nchem+1: species) to disk.
  char ofile[64];
  char tmp_str[64];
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
  }

  // // output opacities (create temporary vector to do output)
  // int empty = 1;
  // EnzoVector Opacities = EnzoVector(LocDims[0], LocDims[1], LocDims[2],
  // 				    GhDims[0][0], GhDims[0][1], GhDims[1][0],
  // 				    GhDims[1][1], GhDims[2][0], GhDims[2][1],
  // 				    1, NBors[0][0], NBors[0][1], NBors[1][0],
  // 				    NBors[1][1], NBors[2][0], NBors[2][1], empty);
  // Opacities.SetData(0, OpacityE);
  // rmstmp = Opacities.rmsnorm_component(0);
  // inftmp = Opacities.infnorm_component(0);
  // if (debug)
  //   fprintf(stderr,"\n  Energy mean opacity: rms = %g, max = %g\n",rmstmp,inftmp);

  // strcpy(ofile,"opacityE");
  // strcat(ofile,".vec");
  // if (debug)
  //   fprintf(stderr,"  writing Energy mean opacity to %s\n",ofile);
  // Opacities.writeall(ofile,0);

  return SUCCESS;
}
#endif
