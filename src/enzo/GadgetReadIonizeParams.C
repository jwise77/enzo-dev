/***********************************************************************
/
/  GRID CLASS (initialize gadget cooling routines)
/
/  written by: Brian O'Shea
/  date:       June 2002
/  modified1:
/
/  PURPOSE:
/    given the name of a file, read the ionization parameters
/    and store them in an array
/
/  RETURNS:
/    void - no returns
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

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"
#include "Gadget.h"

// Reads up to TABLESIZE seven-column UV background rows (log10(1+z), gH0, gHe, gHep, eH0,
// eHe, eHep) from ASCII file fname into the global Gadget ionization arrays and records the
// count of leading non-zero gH0 rows in nheattab. Reads fname on ROOT_PROCESSOR only and
// broadcasts the file text via enzo::read_text_file_rank0_bcast; root echoes the table to
// stdout. Host-only; collective across MPI ranks when USE_MPI is enabled.
void GadgetReadIonizeParams(const char *fname) {
  int i;
  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(fname, table_text)) {
    ENZO_VFAIL("Cannot read ionization table in file `{}'\n", fname);
  }

  for (i = 0; i < TABLESIZE; i++)
    gH0[i] = 0;

  enzo::MemoryLineReader reader(table_text);
  for (i = 0; i < TABLESIZE; i++)
    if (reader.scan_tokens(inlogz[i], gH0[i], gHe[i], gHep[i], eH0[i], eHe[i], eHep[i]) != 7)
      break;

  /*  nheattab is the number of entries in the table */

  for (i = 0, nheattab = 0; i < TABLESIZE; i++)
    if (gH0[i] != 0.0)
      nheattab++;
    else
      break;

  //if(ProcessorNumber == 0){

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("GadgetReadIonizeParams: read ionization table with {} entries in file `{}'.\n\n",
                nheattab, fname);
    for (i = 0; i < TABLESIZE; i++)
      //      printf("%" FSYM" %" FSYM" %" FSYM" %" FSYM" %" FSYM" %" FSYM" %" FSYM,
      enzo::print("{:e} {:e} {:e} {:e} {:e} {:e} {:e}\n", inlogz[i], gH0[i], gHe[i], gHep[i],
                  eH0[i], eHe[i], eHep[i]);
    fflush(stdout);
  }
  /*  need to put this into the files as well...  */
}
