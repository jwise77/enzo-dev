/*********************************************************************
/
/  CLEAR EMISSIVITY FUNCTION
/
/  written by: Geoffrey So
/  date:       Jan 9, 2009
/
/  PURPOSE:
/    To clear the emissivity array (implimented as a BaryonField) when
/    starting in the next timestep in the root grid, so that when
/    CalcEmiss(...) is called, BaryonField[EmisNum] will have all values 
/    initalized to 0
/
/
/
/
*********************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"

Eint FindField(Eint field, Eint farray[], Eint numfields);

#ifdef EMISSIVITY
Eint grid::CheckEmissivity() {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  //int size = GridDimension[0]*GridDimension[1]*GridDimension[2];
  Eint EtaNum;

  // Copying what's done in Grid_IdentifyPhysicalQuantities to check
  if ((EtaNum = FindField(Emissivity0, FieldType, NumberOfBaryonFields)) < 0) {
    enzo::print(stderr, "Cannot find Emissivity0.\n");
    return FAIL;
  }
  Eint emis_x = 0, emis_y = 0, emis_z = 0, emis_index = 0;
  for (Eint emis_z = 0; emis_z < GridDimension[2]; emis_z++)
    for (Eint emis_y = 0; emis_y < GridDimension[1]; emis_y++)
      for (Eint emis_x = 0; emis_x < GridDimension[0]; emis_x++) {
        emis_index = emis_x + GridDimension[0] * (emis_y + GridDimension[1] * emis_z);
        if (BaryonField[EtaNum][emis_index] != 0) {
          enzo::print("Check Emiss {:0.12g} at {} {} {}\n", BaryonField[EtaNum][emis_index], emis_x,
                      emis_y, emis_z);
          enzo::print("This is processor {} in EvolveLevel\n", MyProcessorNumber);
        }
      }
  //  printf("DONE \n");
  return SUCCESS;
}
#endif
