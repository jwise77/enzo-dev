/***********************************************************************
  /
  /  GRID CLASS (FLAG CELLS TO BE REFINED BY SECOND DERIVATIVE)
  /
  /  written by: Samuel Skillman 
  /  date:       October, 2012
  /  modified1:  
  /
  /  PURPOSE: 
  /    flag cells based on the second derivative, normalized by an
  /    average of the first derivatives.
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

// Flags active cells via Lohner's normalized second-derivative error indicator across
// BaryonField[0] (default) or the fields listed in SecondDerivativeFlaggingFields. Sums
// squared mixed/unmixed second differences normalized by averaged first variations plus
// SecondDerivativeEpsilon-scaled field magnitudes, and flags cells above
// MinimumSecondDerivativeForRefinement. Host-only execution; returns total flagged cells or -1.
int grid::FlagCellsToBeRefinedBySecondDerivative() {
  int i, j, k, index, dim;
  int Start[MAX_DIMENSION], End[MAX_DIMENSION];

  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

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

  int size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* allocate a temporary second derivative and normalization field. */

  Real *TopBuffer = new Real[size];
  Real *BottomBuffer = new Real[size];

  /* By default evaluate only field 0; otherwise test all fields matching
     SecondDerivativeFlaggingFields. */
  int NumberOfFields = 1;
  if (SecondDerivativeFlaggingFields[0] != INT_UNDEFINED) {
    NumberOfFields = NumberOfBaryonFields;
  }

  bool doField = false;
  Real MinimumSecondDerivativeForRefinementThis;
  int Offsets[3];
  for (dim = 0; dim < GridRank; dim++)
    Offsets[dim] = 1;

  for (dim = 0; dim < GridRank - 1; dim++) {
    Offsets[dim + 1] = Offsets[dim] * GridDimension[dim];
  }

  for (int field = 0; field < NumberOfFields; field++) {
    doField = false;
    if (SecondDerivativeFlaggingFields[0] == INT_UNDEFINED) {
      MinimumSecondDerivativeForRefinementThis = MinimumSecondDerivativeForRefinement[0];
      doField = true;
    } else {
      for (int g = 0; g < MAX_FLAGGING_METHODS; g++) {
        if (SecondDerivativeFlaggingFields[g] == FieldType[field]) {
          MinimumSecondDerivativeForRefinementThis = MinimumSecondDerivativeForRefinement[g];
          doField = true;
        }
      }
    }

    if (!doField)
      continue;

    /* loop over active dimensions */
    for (i = 0; i < size; i++) {
      TopBuffer[i] = 0.0;
      BottomBuffer[i] = 1.0;  //Protects from 0.0/0.0 later on.
    }

    /* compute second derivative criteria */
    for (k = Start[2]; k <= End[2]; k++)
      for (j = Start[1]; j <= End[1]; j++)
        for (i = Start[0]; i <= End[0]; i++) {
          index = i + j * GridDimension[0] + k * GridDimension[1] * GridDimension[0];
          BottomBuffer[index] = 0.0;
          for (int dimk = 0; dimk < GridRank; dimk++) {
            for (int diml = 0; diml < GridRank; diml++) {
              // Top buffer is the 2nd order partial derivatives
              TopBuffer[index] +=
                  0.125 * enzo::pow(BaryonField[field][index + Offsets[dimk] + Offsets[diml]] -
                                        BaryonField[field][index + Offsets[dimk] - Offsets[diml]] -
                                        BaryonField[field][index - Offsets[dimk] + Offsets[diml]] +
                                        BaryonField[field][index - Offsets[dimk] - Offsets[diml]],
                                    2.0);
              // BottomBuffer is the normalization, which is an average of the
              // first derivatives + SecondDerivativeEpsilong * an average of
              // the field values, filtering out oscillations.
              BottomBuffer[index] += enzo::pow(
                  0.5 * (fabs(BaryonField[field][index + Offsets[dimk]] -
                              BaryonField[field][index]) +
                         fabs(BaryonField[field][index] -
                              BaryonField[field][index - Offsets[dimk]])) +
                      SecondDerivativeEpsilon *
                          (fabs(BaryonField[field][index + Offsets[dimk] + Offsets[diml]]) +
                           fabs(BaryonField[field][index + Offsets[dimk] - Offsets[diml]]) +
                           fabs(BaryonField[field][index - Offsets[dimk] + Offsets[diml]]) +
                           fabs(BaryonField[field][index - Offsets[dimk] - Offsets[diml]])),
                  2.0);
            }
          }
        }

    /* flag field based on second derivative */
    for (i = 0; i < size; i++) {
      TopBuffer[i] = (BottomBuffer[i] > Real(0.0)) ? sqrt(TopBuffer[i] / BottomBuffer[i]) : Real(0);
      FlaggingField[i] += (TopBuffer[i] > MinimumSecondDerivativeForRefinementThis) ? 1 : 0;
    }
  }  // end loop over field

  /* delete buffer */

  delete[] TopBuffer;
  delete[] BottomBuffer;

  /* Count number of flagged Cells. */

  int NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i] > 0)
      NumberOfFlaggedCells++;

  return NumberOfFlaggedCells;
}
