/*
 * MakeFieldConservative.C - Query whether a baryon field requires density weighting.
 *
 * David Collins. 2011-05-25
 */
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Return TRUE if field is a primitive/specific quantity (velocities, species fractions, or
// specific energy) that must be multiplied by gas Density before conservative AMR
// interpolation, projection, or flux correction. Excludes already-conserved densities,
// radiation, non-interpolated/MHD/potential/acceleration fields, Zeus velocities, and
// TotalEnergy when HydroMethod == MHD_Li && MHDCTUseSpecificEnergy == FALSE. Host-only query.
int MakeFieldConservative(field_type field) {
  int MultiplyField = TRUE, counter = 0;
  //types_to_skip lists types not to be multiplied.
  //Please leave FieldUndefined as the last element, it terminates the loop.
  //
  field_type types_to_skip[] = {Bfield1,       Bfield2,       Bfield3,       PhiField,
                                DrivingField1, DrivingField2, DrivingField3, GravPotential,
                                Acceleration0, Acceleration1, Acceleration2, DebugField,
                                FieldUndefined};

  if (FieldTypeIsDensity(field))
    MultiplyField = FALSE;
  if (FieldTypeIsRadiation(field))
    MultiplyField = FALSE;
  if (FieldTypeNoInterpolate(field))
    MultiplyField = FALSE;
  if ((field >= Velocity1 && field <= Velocity3) && HydroMethod == Zeus_Hydro) {
    MultiplyField = FALSE;
  }
  while (types_to_skip[counter] != FieldUndefined) {
    if (field == types_to_skip[counter++]) {
      MultiplyField = FALSE;
      break;
    }
  }

  if (field == TotalEnergy && HydroMethod == MHD_Li && MHDCTUseSpecificEnergy == FALSE) {
    MultiplyField = FALSE;
  }

  return MultiplyField;
}
