/***********************************************************************
/
/  WRITES THE RADIATION FIELD DATA
/
/  written by: Greg Bryan
/  date:       October, 1999
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <string.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

Eint WriteRadiationData(FILE *fptr) {
  Eint i;

  /* write scalar data. */

  enzo::print(fptr, "TimeFieldLastUpdated = {}\n",
              enzo::full_prec(RadiationData.TimeFieldLastUpdated));

  /* write field. */

  if (RadiationFieldType >= 10 && RadiationFieldType <= 11) {
    for (i = 0; i < RadiationData.NumberOfFrequencyBins; i++)
      enzo::print(fptr, "{:g} {:g} {:g} {:g}\n", RadiationData.Spectrum[0][i],
                  RadiationData.Spectrum[1][i], RadiationData.Spectrum[2][i],
                  RadiationData.Spectrum[3][i]);
  }

  return SUCCESS;
}
