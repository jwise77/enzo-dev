#define DEBUG 0
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "RadiationSource.h"
#include "PhotonPackage.h"

/* Find super source leaf in the binary tree, given a LeafID. */

void PrintSourceClusteringTree(SuperSourceEntry *leaf, FILE *fptr);

SuperSourceEntry *FindSuperSourceByID(Eint &LeafID, Eint SearchNewTree = TRUE) {
  if (LeafID < 0)
    return NULL;

  SuperSourceEntry *temp = (SearchNewTree) ? SourceClusteringTree : OldSourceClusteringTree;
  SuperSourceEntry *last = NULL;

  while (1) {
    if (temp == NULL) {
      if (DEBUG) {
        FILE *fptr = fopen("sources.dat", "w");
        PrintSourceClusteringTree(SourceClusteringTree, fptr);
        fclose(fptr);
        enzo::print(stdout,
                    "WARNING: NULL leaf in clustering tree. Source was deleted? LeafID = {}, temp "
                    "= {:p}, last = {:p}\n",
                    LeafID, static_cast<const void *>(temp), static_cast<const void *>(last));
        if (last != NULL)
          enzo::print(stdout, "\t last->leafID = {}\n", last->LeafID);
      }
      LeafID = INT_UNDEFINED;
      return NULL;
    }

    if (LeafID == temp->LeafID)
      return temp;

    for (Eint i = 0; i < MAX_LEAF - 1; i++) {
      last = temp;
      if (i == MAX_LEAF - 2 && temp->ChildSource[i + 1] == NULL) {
        temp = temp->ChildSource[i];
      } else {
        if (LeafID >= temp->ChildSource[i]->LeafID && LeafID < temp->ChildSource[i + 1]->LeafID) {
          temp = temp->ChildSource[i];
        } else if (i == MAX_LEAF - 2) {
          temp = temp->ChildSource[i + 1];
        }
      }
    }
  }
}
