/***********************************************************************
/
/  ASSIGN FINAL MASS TO STAR OBJECT
/
/  written by: John Wise
/  date:       April, 2010
/  modified1: 
/
/  PURPOSE: When we're using an IMF, assign the this->FinalMass when we
/           first create the star object.
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "phys_constants.h"

std::uint64_t mt_random(void);

/* Sample a Pop III stellar FinalMass [Msun] via binary search of the tabulated cumulative
   IMFData array across [PopIIILowerMassCutoff, PopIIIUpperMassCutoff] and set LifeTime
   [code time] from the Schaerer (2002) main-sequence fit using TimeUnits [s/code_time].
   Host-only creation helper; increments global PopIIIInitialMassFunctionCalls. */
int Star::AssignFinalMassFromIMF(Real TimeUnits) {
  std::uint64_t random_int = mt_random();
  const int max_random = (1 << 16);
  Real x = (Real)(random_int % max_random) / (Real)(max_random);
  Real dm = log10(PopIIIUpperMassCutoff / PopIIILowerMassCutoff) / (Real)(IMF_TABLE_ENTRIES - 1);

  /* (binary) search for the mass bin corresponding to the random
     number */

  int width = IMF_TABLE_ENTRIES / 2;
  int bin_number = IMF_TABLE_ENTRIES / 2;

  while (width > 1) {
    width /= 2;
    if (x > IMFData[bin_number])
      bin_number += width;
    else if (x < IMFData[bin_number])
      bin_number -= width;
    else
      break;
  }

  this->FinalMass = PopIIILowerMassCutoff * enzo::pow(10.0, bin_number * dm);

  /* Adjust the lifetime (taken from the fit in Schaerer 2002) now we
     know the stellar mass.  It was set to the lifetime of a star with
     M=PopIIILowerMassCutoff in pop3_maker.src as a placeholder. */

  Real logm = log10((Real)this->FinalMass);

  // First in years, then convert to code units
  this->LifeTime =
      enzo::pow(10.0, (9.785 - 3.759 * logm + 1.413 * logm * logm - 0.186 * logm * logm * logm)) /
      (TimeUnits / yr_s);

  //  printf("random_num = %f, mass = %f Msun, lifetime = %f Myr\n",
  //	 x, this->FinalMass, this->LifeTime * TimeUnits / Myr_s);

  PopIIIInitialMassFunctionCalls++;

  return SUCCESS;
}
