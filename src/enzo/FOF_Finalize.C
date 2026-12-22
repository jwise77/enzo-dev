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
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"

/* 
   Move all particles on this processor (slab) to the first root grid
   on this processor, then let CommunicationTransferParticles and
   CommunicationCollectParticles do all the work.
*/

void FOF_Finalize(FOFData &D, LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                  int FOFOnly) {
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

  int dummy, Zero = 0;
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
    /* Re-ingest updated local root particles and migrate directly across all hierarchy levels
       in one pass via RankParticleRebin + SparseExchangeNBX. */
    auto &store = enzo::particles::RankParticleStore::instance();
    if (!store.is_initialized()) {
      store.initialize(MetaData->TopGridRank, NumberOfParticleAttributes);
    }
    store.ingest_hierarchy(LevelArray, 0);
    enzo::particles::RebinOptions opts;
    opts.mode = enzo::particles::RebinMode::kFullHierarchy;
    opts.keep_local_on_static = false;
    if (enzo::particles::RebinAndMigrateRankParticles(LevelArray, MetaData, 0, opts) == FAIL) {
      ENZO_FAIL("Error in RebinAndMigrateRankParticles in FOF_Finalize.\n");
    }
  }  // ENDIF FOFOnly == FALSE
}
