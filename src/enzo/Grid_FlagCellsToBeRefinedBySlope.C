/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY SLOPE)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Alexei Kritsuk, Feb. 2005. Fixed a bug by adding the second
/                              fabs() at around L107. Added a switch on
/                              ProblemType.
/  modified2:  Brian O'Shea, May 2006.  Changed problemtype 30 to just refine
/                              on Density and TotalEnergy (as suggested by 
/                              Alexei Kritsuk).  This is for supernovae.
/
/  PURPOSE:
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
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

Eint grid::FlagCellsToBeRefinedBySlope() {
  /* declarations */

  Eint i, j, k, index, dim;
  Eint Start[MAX_DIMENSION], End[MAX_DIMENSION];

  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* error check */

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  /* Make sure quantities are defined at least to dim 3 */

  for (dim = GridRank; dim < 3; dim++) {
    GridDimension[dim] = 1;
    GridStartIndex[dim] = 0;
    GridEndIndex[dim] = 0;
  }

  /* loop over all zones */

  for (dim = 0; dim < 3; dim++) {
    Start[dim] = GridStartIndex[dim];
    End[dim] = GridEndIndex[dim];
  }

  /* compute size */

  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* allocate a temporary slope field. */

  Real *TempBuffer = new Real[size];

  /* loop over active dimensions */

  Eint Offset = 1;

  /* some problems do not need to check all the fields, in particular
     the velocity components */

  Eint NumberOfFields = NumberOfBaryonFields;

  // Override NumberOfFields for some specific problems:

  if (ProblemType == 6)
    NumberOfFields = 1;  // Implosion (AK)
  if (ProblemType == 7)
    NumberOfFields = 2;  // SedovBlast (AK)
  if (ProblemType == 11)
    NumberOfFields = 2;  // RadiatingShock (BWO)
  if (ProblemType == 30)
    NumberOfFields = 2;  // Cosmology (BWO 23 May 2006)

  for (dim = 0; dim < GridRank; dim++)
    if (GridDimension[dim] > 1) {
      for (Eint field = 0; field < NumberOfFields; field++) {
        bool doField = false;
        Real MinimumSlopeForRefinementThis;
        if (SlopeFlaggingFields[0] == INT_UNDEFINED) {
          MinimumSlopeForRefinementThis = MinimumSlopeForRefinement[0];
          doField = true;
        } else {
          for (Eint g = 0; g < MAX_FLAGGING_METHODS; g++) {
            if (SlopeFlaggingFields[g] == FieldType[field]) {
              MinimumSlopeForRefinementThis = MinimumSlopeForRefinement[g];
              doField = true;
            }
          }
        }

        if (doField) {
          /* zero slope */

          for (i = 0; i < size; i++)
            *(TempBuffer + i) = 0.0;

          /* compute slope */

          for (k = Start[2]; k <= End[2]; k++)
            for (j = Start[1]; j <= End[1]; j++)
              for (i = Start[0]; i <= End[0]; i++) {
                index = i + j * GridDimension[0] + k * GridDimension[1] * GridDimension[0];
                *(TempBuffer + index) =
                    0.5 * fabs((*(BaryonField[field] + index + Offset) -
                                *(BaryonField[field] + index - Offset)) /
                               enzo::max(fabs(*(BaryonField[field] + index)), tiny_number));
              }

          /* flag field based on slope */

          for (i = 0; i < size; i++)
            FlaggingField[i] += (TempBuffer[i] > MinimumSlopeForRefinementThis) ? 1 : 0;

        }  // end loop over do condition

      }  // end loop over field

      Offset *= GridDimension[dim];

    }  // end loop over dimension

  /* delete buffer */

  delete[] TempBuffer;

  /* Count number of flagged Cells. */

  Eint NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i] > 0)
      NumberOfFlaggedCells++;

  return NumberOfFlaggedCells;
}
