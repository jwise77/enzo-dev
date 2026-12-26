/***********************************************************************
/
/  (WRAPPER) ADD H2 DISSOCIATION EMISSION FROM RADIATIVE PARTICLES
/
************************************************************************/

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"

// Dispatches optically thin H2 Lyman-Werner (11.2-13.6 eV) dissociation updates on this grid.
// Uses the Barnes-Hut SourceClusteringTree when clustering is active with >= 10 sources and
// neither optically thin FUV nor MultiSpecies > 1 IR radiation is needed; otherwise delegates
// to AddH2DissociationFromSources (distributed LET / multi-band path). Host/GPU dispatch
// follows the callee.
int grid::AddH2Dissociation(int NumberOfSources) {
  const bool need_multiband_let = enzo::rt::IsOpticallyThinFUVActive() ||
                                  (enzo::rt::IsOpticallyThinIRActive() && MultiSpecies > 1);
  if (RadiativeTransferOpticallyThinSourceClustering == TRUE && NumberOfSources >= 10 &&
      SourceClusteringTree != NULL && !need_multiband_let) {
    this->AddH2DissociationFromTree();
  } else {
    this->AddH2DissociationFromSources();
  }

  return SUCCESS;
}
