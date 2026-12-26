#include <stdio.h>
#include <stdlib.h>

#include "macros_and_parameters.h"

extern "C" FLOAT FORTRAN_NAME(ran1)(int *idim);

/*
  Fortran-to-C symbol-mangling conventions across supported platforms:
  amd    trailing underscore_            nec    trailing underscore_
  dec    trailing underscore_            sgi    trailing underscore_
  intel  trailing underscore_            sun    trailing underscore_
  linux  trailing underscore_

  hp     NO trailing underscore          cray   NO trailing underscore
  ibm    NO trailing underscore

  Cray uses UPPERCASE names.
*/

#if defined(IRIS4) || defined(SUN) || defined(COMPAQ) || defined(IA64) || defined(LINUX) || \
    defined(NEC) || defined(CRAYX1) || defined(XT3)
/* Seed the Fortran-callable RNG selected by *irangen: 0 initializes srand48
   from *seed, 1 passes *seed to ran1 (negative seeds reset state). Aborts via
   exit(EXIT_FAILURE) if *irangen is outside [0, 1]. */
extern "C" void enzo_seed_(int *seed, int *irangen)
#endif

#if defined(SP2) || defined(HP)
    extern "C" void enzo_seed(int *seed, int *irangen)
#endif

{
  long seed_value;

  if (*irangen == 0) {
    seed_value = (long)(*seed);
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
