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
/  Dump routine
/
/  written by: Daniel Reynolds
/  date:       March, 2009
/  modified:
/
************************************************************************/
#ifdef TRANSFER
#include "FSProb.h"

/*
 * Dumps the current `FSProb` solver diagnostics, unit scaling factors, and parameters
 * (`FSdump.params`) when `debug` is set, and writes the distributed radiation field `sol`
 * to `Ef.vec` via collective `EnzoVector::writeall` (used on solver failure; `ucur` is
 * retained for interface compatibility).
 */
int FSProb::Dump(EnzoVector *ucur) {
  if (debug)
    enzo::print(stderr, "\n\nDumping FSProb:\n");

  if (debug) {
    enzo::print(stderr, "  told = {:g}\n", told);
    enzo::print(stderr, "  tnew = {:g}\n", tnew);
    enzo::print(stderr, "  dt = {:g}\n", dt);
    enzo::print(stderr, "  theta = {:g}\n", theta);
    enzo::print(stderr, "  kappa = {:g}\n", kappa0);
    enzo::print(stderr, "  NGammaDot = {:g}\n", NGammaDot);
    enzo::print(stderr, "  EtaRadius = {:g}\n", EtaRadius);
    enzo::print(stderr, "  EtaCenter = {:g} {:g} {:g}\n", EtaCenter[0], EtaCenter[1], EtaCenter[2]);
    enzo::print(stderr, "  LimType = {}\n", LimType);
    enzo::print(stderr, "  dt_suggest = {:g}\n", dt_suggest);
    enzo::print(stderr, "  aUnits = {:g}\n", aUnits);
    enzo::print(stderr, "  EUnits = {:g}\n", EUnits);
    enzo::print(stderr, "  EScale = {:g}\n", EScale);
    enzo::print(stderr, "  LenUnits = {:g}\n", LenUnits);
    enzo::print(stderr, "  TimeUnits = {:g}\n", TimeUnits);
  }

  if (debug) {
    enzo::print(stderr, "Dumping FS module parameters to file FSdump.params\n");
    FILE *fptr = fopen("FSdump.params", "w");
    if (fptr != NULL) {
      this->WriteParameters(fptr);
      fclose(fptr);
    }
  }

  const char ofile[] = "Ef.vec";
  if (debug)
    enzo::print(stderr, "  writing FS radiation to {}\n", ofile);
  sol->writeall(ofile, 0);

  return SUCCESS;
}
#endif
