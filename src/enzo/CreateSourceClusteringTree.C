#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "mpi/EnzoMpi.h"
#include "rt/SuperSourceBuilder.h"

int loop_count = 0;
void DeleteSourceClusteringTree(SuperSourceEntry *&leaf);
int ReassignSuperSources(LevelHierarchyEntry *LevelArray[]);
void PrintSourceClusteringTree(SuperSourceEntry *leaf, FILE *fptr);

// Legacy radiative-transfer clustering entrypoint. When SourceList is NULL,
// delegates to SuperSourceManager to build the flat SuperSourceTable from
// GlobalRadiationSources across LevelArray (nShine is unused).
int CreateSourceClusteringTree([[maybe_unused]] int nShine, SuperSourceData *SourceList,
                               LevelHierarchyEntry *LevelArray[]) {
  if (GlobalRadiationSources == NULL)
    return SUCCESS;

  if (SourceList == NULL) {
    return enzo::rt::SuperSourceManager::instance().BuildFromGlobalRadiationSources(LevelArray);
  }
  return SUCCESS;
}

// Recursively frees a legacy SuperSourceEntry tree in post-order and nulls
// leaf. Skips deallocation when SuperSourceManager owns the arena node.
void DeleteSourceClusteringTree(SuperSourceEntry *&leaf) {
  if (leaf == NULL)
    return;
  if (enzo::rt::SuperSourceManager::instance().OwnsTreePointer(leaf)) {
    leaf = NULL;
    return;
  }
  int i;
  for (i = 0; i < MAX_LEAF; i++)
    if (leaf->ChildSource[i] != NULL)
      DeleteSourceClusteringTree(leaf->ChildSource[i]);
  delete leaf;
  leaf = NULL;
}

// Recursively prints SuperSourceEntry tree nodes (rank, LeafID, parent/child
// pointers, code-unit position, and ClusteringRadius) to fptr in pre-order.
void PrintSourceClusteringTree(SuperSourceEntry *leaf, FILE *fptr) {
  int i;

  if (leaf == NULL)
    return;

  enzo::print(
      fptr,
      "Source clustering[P{}]: leaf {}, SRC = {:p}, parent = {:p},\n                        "
      "children = {:p} {:p}\n                        pos = {:f} {:f} {:f}, cradius = {:g}\n",
      MyProcessorNumber, leaf->LeafID, static_cast<const void *>(leaf),
      static_cast<const void *>(leaf->ParentSource),
      static_cast<const void *>(leaf->ChildSource[0]),
      static_cast<const void *>(leaf->ChildSource[1]), leaf->Position[0], leaf->Position[1],
      leaf->Position[2], leaf->ClusteringRadius);

  for (i = 0; i < MAX_LEAF; i++)
    if (leaf->ChildSource[i] != NULL)
      PrintSourceClusteringTree(leaf->ChildSource[i], fptr);
}
