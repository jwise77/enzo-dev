/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR KH PROBLEM)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Alexei Kritsuk, December 2004.  
/  modified2:  Gregg Dobrowalski, Feb 2005.  
/  modified3:  Alexei Kritsuk, April 2005. v_y perturbations + more parameters.
/  modified4:  Cameron Hummels, December 2013. mersennes twister RNG
/
/  PURPOSE: Sets the field variables in the domain.
/          
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"

/* including mersennes twister random number generator; allows
   reproducible behavior with same seed */

void mt_init(unsigned int seed);

std::uint64_t mt_random();

// Initializes a sharp-interface 2D Kelvin-Helmholtz instability with inner slab
// (0.25 <= j < 0.75 * Ny) at KHInnerDensity, KHInnerInternalEnergy, and KHInnerVx,
// and outer slab at existing density, KHOuterInternalEnergy, and KHOuterVx in code
// units, perturbed by random [-0.5, 0.5] * KHPerturbationAmplitude velocities seeded
// by KHRandomSeed (KHInnerPressure/KHOuterPressure are unused). Owning MPI rank, host CPU.
int grid::KHInitializeGrid(Real KHInnerDensity, Real KHInnerInternalEnergy,
                           Real KHOuterInternalEnergy, Real KHPerturbationAmplitude, Real KHInnerVx,
                           Real KHOuterVx, Real KHInnerPressure, Real KHOuterPressure,
                           int KHRandomSeed) {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  int size = 1, dim;
  Real rand_x, rand_y;

  /* initialize random number generator from seed */
  mt_init(((unsigned int)KHRandomSeed));

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Find fields: density, total energy, velocity1-3. */

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }

  /* set fields in "inner" region: .25 < y < .75 */

  int index, jndex, i;
  for (i = 0; i < size; i++) {
    index = i % GridDimension[0];
    jndex = (i - index) / GridDimension[0];

    rand_x = (Real)(mt_random() % 32768) / (32768.0) - 0.5;
    rand_y = (Real)(mt_random() % 32768) / (32768.0) - 0.5;

    const Real vy = KHPerturbationAmplitude * rand_y;
    const Real vz = (hf.Vel3Num >= 0) ? BaryonField[hf.Vel3Num][i] : Real(0);

    if (jndex >= GridDimension[1] / 4 && jndex < 3 * GridDimension[1] / 4) {  //AK
      const Real vx = KHInnerVx + KHPerturbationAmplitude * rand_x;
      enzo::init::WriteCellHydroMHDState(*this, hf, i, KHInnerDensity, KHInnerInternalEnergy, vx,
                                         vy, vz);
    } else {
      const Real vx = KHOuterVx + KHPerturbationAmplitude * rand_x;
      enzo::init::WriteCellHydroMHDState(*this, hf, i, BaryonField[hf.DensNum][i],
                                         KHOuterInternalEnergy, vx, vy, vz);
    }
  }

  if (debug) {
    enzo::print(stderr, "GKHIG: BF[2][0]:{:f} BF[2][size/2]: {:f}\n", BaryonField[hf.Vel1Num][0],
                BaryonField[hf.Vel1Num][size / 2]);

    enzo::print(stderr, "GKHIG: BF[3][0]:{:f} BF[3][size/2]: {:f}\n", BaryonField[hf.Vel2Num][0],
                BaryonField[hf.Vel2Num][size / 2]);
  }
  return SUCCESS;
}
