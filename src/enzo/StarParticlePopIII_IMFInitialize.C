/***********************************************************************
/
/  POP III IMF LOOKUP TABLE INITIALIZATION
/
/  written by: John Wise
/  date:       April, 2010
/  modified1:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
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

void mt_init(unsigned int seed);
std::uint64_t mt_random(void);

namespace {

// Build the normalized cumulative Pop III IMF lookup table IMFData[IMF_TABLE_ENTRIES]
// over log-spaced masses [PopIIILowerMassCutoff, PopIIIUpperMassCutoff] (in solar masses)
// for dN/dM ~ M^PopIIIInitialMassFunctionSlope * exp(-(PopIIIStarMass / M)^1.6).
// Returns true if IMFData was newly allocated and populated, false if already initialized.
bool InitializePopIIIIMFTable() {
  const Real CutoffExponent = 1.6;

  if (IMFData != NULL)
    return false;

  IMFData = new Real[IMF_TABLE_ENTRIES];

  int i;
  Real m, m0, dm, total_fn;

  dm = log10(PopIIIUpperMassCutoff / PopIIILowerMassCutoff) / (Real)(IMF_TABLE_ENTRIES - 1);
  m0 = log10(PopIIILowerMassCutoff);
  total_fn = 0;
  for (i = 0; i < IMF_TABLE_ENTRIES; i++) {
    m = enzo::pow(10.0, m0 + i * dm);
    total_fn += enzo::pow(m, PopIIIInitialMassFunctionSlope) *
                exp(-enzo::pow((PopIIIStarMass / m), CutoffExponent));
    IMFData[i] = total_fn;
  }  // ENDFOR i

  // Normalize
  for (i = 0; i < IMF_TABLE_ENTRIES; i++)
    IMFData[i] /= IMFData[IMF_TABLE_ENTRIES - 1];

  return true;
}

}  // namespace

// Initialize the Pop III IMF lookup table and restore the Mersenne Twister RNG state for
// standard Pop III star particles by replaying 1 + PopIIIInitialMassFunctionCalls draws
// across restarts. Executed independently per MPI rank; CPU-only.
int StarParticlePopIII_IMFInitialize(void) {
  if (!InitializePopIIIIMFTable())
    return SUCCESS;

  /* Initialize the random number generator.  Call it 1+NumberOfCalls
     to get the generator back to the same state as it was before the
     restart (if any). */

  if (PopIIIInitialMassFunctionSeed == INT_UNDEFINED)
    mt_init(time(NULL));  //+100*MyProcessorNumber);
  else
    mt_init(PopIIIInitialMassFunctionSeed);  //+100*MyProcessorNumber);
  for (int i = 0; i < 1 + PopIIIInitialMassFunctionCalls; i++)
    mt_random();

  return SUCCESS;
}

// Initialize the Pop III IMF lookup table and seed the Mersenne Twister RNG for
// ActiveParticle SmartStar Pop III formation, offsetting ActiveParticlesIMFSeed (or
// time(NULL) when negative) by MyProcessorNumber for per-rank decorrelation. CPU-only.
int SmartStarPopIII_IMFInitialize(void) {
  if (!InitializePopIIIIMFTable())
    return SUCCESS;

  /* Initialize the random number generator seeded from ActiveParticlesIMFSeed
     (defaults to MetaData.CycleNumber + MyProcessorNumber). */
  const unsigned int seed =
      (ActiveParticlesIMFSeed >= 0)
          ? static_cast<unsigned int>(ActiveParticlesIMFSeed + MyProcessorNumber)
          : static_cast<unsigned int>(time(NULL) + MyProcessorNumber);
  mt_init(seed);
  return SUCCESS;
}
