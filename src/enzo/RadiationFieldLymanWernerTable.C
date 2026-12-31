/***********************************************************************
/
/  CALCULATE TABULATED LW BACKGROUND
/
/  written by: Michele Trenti and Britton Smith
/  date:       April, 2009
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include <math.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"

// Linearly interpolate (with endpoint clamping outside [z_min, z_max]) the
// tabulated Lyman-Werner specific intensity J21
// [1e-21 erg s^-1 cm^-2 Hz^-1 sr^-1] at Redshift from
// RadiationData.LymanWerner_{redshift,J21}, ordered in descending redshift.
// Read-only host lookup with no MPI or GPU side effects.
int RadiationFieldLymanWernerTable(Real Redshift, Real *J21) {
  const int nbins = RadiationData.NumberOfLWRedshiftBins;
  if (nbins <= 0 || RadiationData.LymanWerner_redshift == NULL ||
      RadiationData.LymanWerner_J21 == NULL) {
    return FAIL;
  }
  if (nbins == 1 || Redshift >= RadiationData.LymanWerner_redshift[0]) {
    *J21 = enzo::max(Real(0.0), RadiationData.LymanWerner_J21[0]);
    return SUCCESS;
  }
  if (Redshift <= RadiationData.LymanWerner_redshift[nbins - 1]) {
    *J21 = enzo::max(Real(0.0), RadiationData.LymanWerner_J21[nbins - 1]);
    return SUCCESS;
  }

  int index = 0;
  int highpoint = nbins - 1;
  while (highpoint - index > 1) {
    const int midpoint = (highpoint + index) >> 1;
    if (Redshift <= RadiationData.LymanWerner_redshift[midpoint]) {
      index = midpoint;
    } else {
      highpoint = midpoint;
    }
  }

  const Real slope =
      (RadiationData.LymanWerner_J21[index + 1] - RadiationData.LymanWerner_J21[index]) /
      (RadiationData.LymanWerner_redshift[index + 1] - RadiationData.LymanWerner_redshift[index]);

  *J21 = enzo::max(Real(0.0), (Redshift - RadiationData.LymanWerner_redshift[index]) * slope +
                                  RadiationData.LymanWerner_J21[index]);

  return SUCCESS;
}
