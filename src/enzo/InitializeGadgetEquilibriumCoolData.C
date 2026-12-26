/***********************************************************************
/
/  Initialize GADGET Equilibrium cooling data
/
/  written by: Brian O'Shea
/  date:       September 2003
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
/  NOTE:  This routine is based on code in the GADGET code, written
/    by Volker Springel and Naoki Yoshida.  The subroutines are
/    essentially identical to the Gadget cooling routines, with an
/    Enzo-friendly wrapper around them.  As of the addition of this
/    comment to the code (Feb. 2004) the cooling code is private and
/    NOT FOR PUBLIC RELEASE until Volker makes the cooling code public
/    in Gadget.  See the Gadget web page for more details:
/
/      http://www.mpa-garching.mpg.de/~volker/gadget/
/
/      --B.W.O'Shea, Feb. 2004
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "Gadget.h"

void GadgetInitCoolMemory(void);
void GadgetMakeCoolingTable(void);
void GadgetReadIonizeParams(const char *fname);
void GadgetIonizeParamsTable(Real redshift);

// Initialize Gadget-style equilibrium cooling tables and UV background data at
// code time `Time`. Under ComovingCoordinates, computes redshift from Enzo's
// normalized expansion factor `a = (1 + InitialRedshift) / (1 + z)`, reads
// TREECOOL from the working directory on each rank, and returns SUCCESS (or
// aborts via ENZO_FAIL if expansion-factor computation fails).
int InitializeGadgetEquilibriumCoolData(FLOAT Time) {
  if (debug)
    enzo::print(stderr, "in InitializeGadgetEquilibriumCoolData\n");

  FLOAT a = 1.0, dadt, redshift = 0.;

  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
    }
    redshift = (1 + InitialRedshift) / a - 1;
  }

  GadgetInitCoolMemory();
  GadgetMakeCoolingTable();
  GadgetReadIonizeParams("TREECOOL");
  GadgetIonizeParamsTable(redshift);

  if (debug)
    enzo::print("InitializeGadgetEquilibriumCoolData:  Cooling tables initialized.  Done\n");

  return SUCCESS;
}
