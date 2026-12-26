/***********************************************************************
/
/  GRID CLASS (ADD RANDOM FORCING FIELDS TO THE LIST OF BARYON FIELDS)
/
/  written by: Alexei Kritsuk
/  date:       January 2004
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Allocate RandomForcingField[0..GridRank-1] (zero-initialized, code velocity units) on
// the owning rank if absent and append them to BaryonField as Velocity1..Velocity3
// entries, incrementing NumberOfBaryonFields. Calls RequireOnHost(kBaryons, kReadWrite);
// caller must detach the appended pointers before grid cleanup or normal baryon loops.
int grid::AppendForcingToBaryonFields() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  /* check if this does concern us. */

  if (ProcessorNumber == MyProcessorNumber) {
    int size = 1;
    for (int dim = 0; dim < GridRank; dim++)
      size *= GridDimension[dim];
    if (RandomForcingField[0] == NULL) {
      RandomForcingField[0] = new Real[size];
      for (int i = 0; i < size; i++)
        RandomForcingField[0][i] = 0.0;
    }
    if (GridRank > 1)
      if (RandomForcingField[1] == NULL) {
        RandomForcingField[1] = new Real[size];
        for (int i = 0; i < size; i++)
          RandomForcingField[1][i] = 0.0;
      }
    if (GridRank > 2)
      if (RandomForcingField[2] == NULL) {
        RandomForcingField[2] = new Real[size];
        for (int i = 0; i < size; i++)
          RandomForcingField[2][i] = 0.0;
      }
  }

  /* Add RandomForcingFields as extra BaryonFields. */

  BaryonField[NumberOfBaryonFields] = RandomForcingField[0];
  FieldType[NumberOfBaryonFields++] = Velocity1;
  if (GridRank > 1) {
    BaryonField[NumberOfBaryonFields] = RandomForcingField[1];
    FieldType[NumberOfBaryonFields++] = Velocity2;
  }
  if (GridRank > 2) {
    BaryonField[NumberOfBaryonFields] = RandomForcingField[2];
    FieldType[NumberOfBaryonFields++] = Velocity3;
  }

  /*  if (debug)
    printf("ForcingAppended[%" ISYM"] NBF %" ISYM"\n", ProcessorNumber,
	   NumberOfBaryonFields);
  */

  return SUCCESS;
}
