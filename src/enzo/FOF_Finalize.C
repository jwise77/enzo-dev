/***********************************************************************
/
/  INLINE HALO FINDER HELPER FUNCTION :: INITIALIZATION
/
/  written by: John Wise
/  date:       November, 2009
/
/  PURPOSE:    Moves particle data from FOF memory to the enzo's 
/              grid memory.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <math.h>
#include <cstdint>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"

#include "FOF_allvars.h"
#include "FOF_nrutil.h"
#include "FOF_proto.h"

Eint CommunicationTransferParticles(grid *GridPointer[], Eint NumberOfGrids, Eint TopGridDims[]);
Eint CommunicationCollectParticles(LevelHierarchyEntry *LevelArray[], Eint level,
                                   bool ParticlesAreLocal, bool SyncNumberOfParticles,
                                   bool MoveStars, Eint CollectMode);
Eint CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], Eint NumberOfGrids);

/* 
   Move all particles on this processor (slab) to the first root grid
   on this processor, then let CommunicationTransferParticles and
   CommunicationCollectParticles do all the work.
*/

void FOF_Finalize(FOFData &D, LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                  Eint FOFOnly) {
  /* Get enzo units */

  Real TemperatureUnits, DensityUnits, LengthUnits, VelocityUnits, TimeUnits;
  double MassUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           MetaData->Time);

  // Sometimes MassUnits is infinite (in cgs) when using single
  // precision, so calculate it in double precision.

  const std::int64_t TopGridDims3 = static_cast<std::int64_t>(MetaData->TopGridDims[0]) *
                                    static_cast<std::int64_t>(MetaData->TopGridDims[1]) *
                                    static_cast<std::int64_t>(MetaData->TopGridDims[2]);

  MassUnits = (double)DensityUnits * pow(LengthUnits, 3.0) / TopGridDims3;

  Eint dummy, Zero = 0;
  LevelHierarchyEntry *Temp;

  for (Temp = LevelArray[0]; Temp; Temp = Temp->NextGridThisLevel)
    if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      Temp->GridData->MoveParticlesFOF(Zero, D.Pbase, dummy, D, VelocityUnits, MassUnits, COPY_IN);
      break;
    }

  /* Particles are copied into the grid, now delete them in the FOF
     variable. */

  delete[] D.Pbase;
  D.Pbase = NULL;
  D.P = NULL;

  if (FOFOnly == FALSE) {
    /* Move the particles into their correct grids.  Just like
     RebuildHierarchy. */

    Eint level, n, ngrids = 0;

    for (Temp = LevelArray[0]; Temp; Temp = Temp->NextGridThisLevel)
      ngrids++;

    std::vector<grid *> GridPointer(static_cast<std::size_t>(ngrids));
    for (n = 0, Temp = LevelArray[0]; Temp; Temp = Temp->NextGridThisLevel) {
      GridPointer[n] = Temp->GridData;
      n++;
    }

    bool ParticlesAreLocal, SyncNumberOfParticles, MoveStars;

    // Root grids (sync number of particles first)
    ParticlesAreLocal = false;
    SyncNumberOfParticles = false;
    MoveStars = false;
    CommunicationCollectParticles(LevelArray, 0, ParticlesAreLocal, SyncNumberOfParticles,
                                  MoveStars, SIBLINGS_ONLY);

    CommunicationTransferParticles(GridPointer.data(), ngrids, MetaData->TopGridDims);

    ParticlesAreLocal = false;
    SyncNumberOfParticles = true;
    CommunicationCollectParticles(LevelArray, 0, ParticlesAreLocal, SyncNumberOfParticles,
                                  MoveStars, SIBLINGS_ONLY);

    // Move to subgrids.  SUBGRIDS_GLOBAL because subgrids could be
    // distributed across many processors.
    ParticlesAreLocal = true;
    SyncNumberOfParticles = true;
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      if (LevelArray[level] != NULL)
        CommunicationCollectParticles(LevelArray, level, ParticlesAreLocal, SyncNumberOfParticles,
                                      MoveStars, SUBGRIDS_GLOBAL);

  }  // ENDIF FOFOnly == FALSE
}
