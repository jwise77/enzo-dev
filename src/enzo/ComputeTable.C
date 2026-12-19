/***********************************************************************
/
/  EVALUATE A TABLE OF VALUES OF THE GIVEN FUNCTION
/
/  written by: Greg Bryan
/  date:       June, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

Eint ComputeTable(Real Min, Real Max, Real Step, Real (*Function)(Real), Real **Table,
                  Real *TableStep, Real *TableMin, Real *TableMax) {
  /* Check if the table that has previously been constructed (if there is one)
     is applicable for the requested table.  If it is, we're done. */

  if (*Table != NULL)
    if (*TableMin <= Min && *TableMax >= Max && Step <= *TableStep) {
      return SUCCESS;
    }

  /* If there was a previous table, delete it. */

  if (*Table != NULL)
    delete[] *Table;
  else {
    *TableMin = Min;
    *TableMax = Max;
    *TableStep = Step;
  }

  /* Set Table values to use the most demanding of the parameters. */

  *TableMin = enzo::min(*TableMin, Min);
  *TableMax = enzo::max(*TableMax, Max);
  *TableStep = enzo::min(*TableStep, Step);

  /* Allocate room for table. */

  Eint Space = Eint((*TableMax - *TableMin) / (*TableStep)) + 1;
  if (debug)
    enzo::print("ComputeTable: building table with max = {:f}, n = {}.\n", *TableMax, Space);
  *Table = new Real[Space];

  /* Fill out table. */

  for (Eint i = 0; i < Space; i++)
    *(*Table + i) = (*Function)(Min + Real(i) * Step);

  /* Done. */

  if (debug)
    enzo::print("ComputeTable: done building table.\n");

  return SUCCESS;
}
