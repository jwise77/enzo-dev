/*
   This is just a C wrapper for srand48() called from Fortran code.
*/
 
#include <stdio.h>
#include <stdlib.h>
 
#include "macros_and_parameters.h"

extern "C" void FORTRAN_NAME(ran1)(Eint *idim);

/*
  amd    trailing underscore_            nec    trailing underscore_
  dec    trailing underscore_            sgi    trailing underscore_
  intel  trailing underscore_            sun    trailing underscore_
  linux  trailing underscore_
 
  hp     NO trailing underscore          cray   NO trailing underscore
  ibm    NO trailing underscore
 
  Cray uses UPPERCASE names.
*/
 
#if defined(IRIS4) || defined(SUN)   || defined(COMPAQ) || \
    defined(IA64) || defined(LINUX) || defined(NEC) || defined(CRAYX1) || defined(XT3)
extern "C" void enzo_seed_(Eint *seed, Eint *irangen)
#endif
 
#if defined(SP2) || defined(HP)
  extern "C" void enzo_seed(Eint *seed, Eint *irangen)
#endif
 
{
  long seed_value;

  if (*irangen == 0) {
    seed_value = (long) (*seed);
    enzo::print("Seed value {}\n", seed_value);
    srand48(seed_value);
  }

  if (*irangen == 1) {
    enzo::print("RAN1 Seed value {}\n", *seed);
    FORTRAN_NAME(ran1)(seed);
  }

  if (*irangen < 0 || *irangen > 1) {
    enzo::print("Value of RandomNumberGenerator = {} is unknown.\n", *irangen);
    exit(EXIT_FAILURE);
  }

}
