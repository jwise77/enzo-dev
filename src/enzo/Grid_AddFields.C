/***********************************************************************
/
/  GRID CLASS (ADD RADIATION FIELDS WHEN RESTARTING FROM NON-RT DATA)
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <cstring>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

int grid::AddFields(int TypesToAdd[], int NumberOfFields) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  int dim, i, j, n, size = 1;
  Real value;

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  const int old_num_fields = NumberOfBaryonFields;
  if (ProcessorNumber == MyProcessorNumber) {
    for (i = 0; i < NumberOfFields; i++) {
      n = old_num_fields + i;
      if (BaryonField[n] != NULL) {
        ENZO_VFAIL("BaryonField[{}] already assigned?\n", n)
      }
    }
    this->EnsureBaryonSlabCapacity(old_num_fields + NumberOfFields, size, old_num_fields);
  }

  for (i = 0; i < NumberOfFields; i++) {
    n = old_num_fields + i;
    FieldType[n] = TypesToAdd[i];

    if (ProcessorNumber == MyProcessorNumber) {
      value = (TypesToAdd[i] == SNColour || TypesToAdd[i] == Metallicity ||
               TypesToAdd[i] == MetalSNIaDensity || TypesToAdd[i] == MetalSNIIDensity)
                  ? tiny_number
                  : 0.0;
      if (value == Real(0.0)) {
        std::memset(BaryonField[n], 0, static_cast<std::size_t>(size) * sizeof(Real));
      } else {
        for (j = 0; j < size; j++)
          BaryonField[n][j] = value;
      }
    }  // ENDIF this processor

  }  // ENDFOR i

  NumberOfBaryonFields += NumberOfFields;

  return SUCCESS;
}
