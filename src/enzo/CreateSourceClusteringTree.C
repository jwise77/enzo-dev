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

int loop_count;
void DeleteSourceClusteringTree(SuperSourceEntry *&leaf);
int ReassignSuperSources(LevelHierarchyEntry *LevelArray[]);
void PrintSourceClusteringTree(SuperSourceEntry *leaf, FILE *fptr);

std::int32_t compare_x(const void *a, const void *b) {
  SuperSourceData *ia = (SuperSourceData *)a;
  SuperSourceData *ib = (SuperSourceData *)b;
  if (ia->Position[0] - ib->Position[0] < 0)
    return -1;
  else if (ia->Position[0] - ib->Position[0] > 0)
    return 1;
  return 0;
}
std::int32_t compare_y(const void *a, const void *b) {
  SuperSourceData *ia = (SuperSourceData *)a;
  SuperSourceData *ib = (SuperSourceData *)b;
  if (ia->Position[1] - ib->Position[1] < 0)
    return -1;
  else if (ia->Position[1] - ib->Position[1] > 0)
    return 1;
  return 0;
}
std::int32_t compare_z(const void *a, const void *b) {
  SuperSourceData *ia = (SuperSourceData *)a;
  SuperSourceData *ib = (SuperSourceData *)b;
  if (ia->Position[2] - ib->Position[2] < 0)
    return -1;
  else if (ia->Position[2] - ib->Position[2] > 0)
    return 1;
  return 0;
}

int CreateSourceClusteringTree(int nShine, SuperSourceData *SourceList,
                               LevelHierarchyEntry *LevelArray[]) {
  if (GlobalRadiationSources == NULL)
    return SUCCESS;

  const int LymanWernerBin = 3;

  int i, j, LR_leaf_flag[2], dim, sort_dim, nleft, nright;
  bool top_level = false;
  SuperSourceEntry *new_leaf = NULL;
  SuperSourceData *temp = NULL;  // workspace

  /* Create work arrays and delete old tree (if it exists) if this is
     the first time (indicated by SourceList == NULL) */

  if (SourceList == NULL) {
    struct SuperSourceWirePOD {
      FLOAT pos[MAX_DIMENSION];
      double luminosity;
      Real lw_luminosity;
      std::int32_t owner_rank;
      std::int32_t local_ord;
    };

    loop_count = 0;
    top_level = true;
    std::vector<RadiationSourceEntry *> local_ptrs;
    std::vector<SuperSourceWirePOD> local_wires;
    for (RadiationSourceEntry *RadSource = GlobalRadiationSources->NextSource; RadSource != NULL;
         RadSource = RadSource->NextSource) {
      if (ProblemType != 50 && RadSource->CreationTime > PhotonTime) {
        continue;
      }
      SuperSourceWirePOD w{};
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        w.pos[dim] = RadSource->Position[dim];
      }
      w.luminosity = RadSource->Luminosity;
      int lw_bin = -1;
      for (int ebin = 0; ebin < RadSource->EnergyBins; ebin++) {
        if (RadSource->Energy[ebin] >= 11.2 && RadSource->Energy[ebin] < 13.6) {
          lw_bin = ebin;
          break;
        }
      }
      if (lw_bin >= 0) {
        w.lw_luminosity = RadSource->Luminosity * RadSource->SED[lw_bin];
      } else if (RadSource->EnergyBins > LymanWernerBin) {
        w.lw_luminosity = RadSource->Luminosity * RadSource->SED[LymanWernerBin];
      } else {
        w.lw_luminosity = RadSource->LWLuminosity;
      }
      w.owner_rank = MyProcessorNumber;
      w.local_ord = static_cast<std::int32_t>(local_ptrs.size());
      local_ptrs.push_back(RadSource);
      local_wires.push_back(w);
    }

    std::vector<SuperSourceWirePOD> all_wires;
#ifdef USE_MPI
    if (ProblemType != 50 && NumberOfProcessors > 1) {
      const int loc_n = static_cast<int>(local_wires.size());
      std::vector<int> cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
      MPI_Allgather(&loc_n, 1, MPI_INT, cnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
      std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
      int tot = 0;
      for (int r = 0; r < NumberOfProcessors; ++r) {
        displs[static_cast<std::size_t>(r)] = tot;
        tot += cnts[static_cast<std::size_t>(r)];
      }
      if (tot <= 1) {
        if (ReassignSuperSources(LevelArray) == FAIL) {
          ENZO_FAIL("Error in ReassignSuperSources.\n");
        }
        if (OldSourceClusteringTree != NULL) {
          DeleteSourceClusteringTree(OldSourceClusteringTree);
        }
        OldSourceClusteringTree = SourceClusteringTree;
        SourceClusteringTree = NULL;
        return SUCCESS;
      }
      all_wires.resize(static_cast<std::size_t>(tot));
      const MPI_Datatype dt = enzo::mpi::contiguous_type<SuperSourceWirePOD>();
      MPI_Allgatherv(loc_n > 0 ? local_wires.data() : nullptr, loc_n, dt, all_wires.data(),
                     cnts.data(), displs.data(), dt, MPI_COMM_WORLD);
    } else
#endif
    {
      if (local_wires.size() <= 1) {
        if (ReassignSuperSources(LevelArray) == FAIL) {
          ENZO_FAIL("Error in ReassignSuperSources.\n");
        }
        if (OldSourceClusteringTree != NULL) {
          DeleteSourceClusteringTree(OldSourceClusteringTree);
        }
        OldSourceClusteringTree = SourceClusteringTree;
        SourceClusteringTree = NULL;
        return SUCCESS;
      }
      all_wires.swap(local_wires);
    }

    nShine = static_cast<int>(all_wires.size());
    SourceList = new SuperSourceData[nShine];
    for (i = 0; i < nShine; i++) {
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        SourceList[i].Position[dim] = all_wires[static_cast<std::size_t>(i)].pos[dim];
      }
      SourceList[i].Luminosity = all_wires[static_cast<std::size_t>(i)].luminosity;
      SourceList[i].LWLuminosity = all_wires[static_cast<std::size_t>(i)].lw_luminosity;
      const auto &w = all_wires[static_cast<std::size_t>(i)];
      SourceList[i].Source = (ProblemType == 50 || w.owner_rank == MyProcessorNumber)
                                 ? local_ptrs[static_cast<std::size_t>(w.local_ord)]
                                 : NULL;
    }

    // Copy clustering tree from previous timestep
    if (ReassignSuperSources(LevelArray) == FAIL) {
      ENZO_FAIL("Error in ReassignSuperSources.\n");
    }
    if (OldSourceClusteringTree != NULL)
      DeleteSourceClusteringTree(OldSourceClusteringTree);
    OldSourceClusteringTree = SourceClusteringTree;
    SourceClusteringTree = NULL;

  }  // ENDIF SourceList == NULL (first time)

  /* Calculate "center of light" first and assign it to the tree. */

  FLOAT center[MAX_DIMENSION];
  double weight = 0.0;
  Real lw_lum = 0.0;

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    center[dim] = 0.0;

  for (i = 0; i < nShine; i++) {
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      center[dim] += SourceList[i].Position[dim] * SourceList[i].Luminosity;
    weight += SourceList[i].Luminosity;
    lw_lum += SourceList[i].LWLuminosity;
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    center[dim] /= weight;

  /* Now calculate the maximum separation of the center and particles */

  FLOAT dx;
  Real radius2, max_separation = -1e20;
  for (i = 0; i < nShine; i++) {
    radius2 = 0.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      dx = center[dim] - SourceList[i].Position[dim];
      radius2 += dx * dx;
    }
    max_separation = enzo::max(max_separation, radius2);
  }
  max_separation = sqrt(max_separation);

  /* Create new leaf and insert into tree */

  new_leaf = new SuperSourceEntry;
  new_leaf->ParentSource = NULL;
  for (i = 0; i < MAX_LEAF; i++)
    new_leaf->ChildSource[i] = NULL;
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    new_leaf->Position[dim] = center[dim];
  new_leaf->ClusteringRadius = max_separation;
  new_leaf->LeafID = loop_count;
  new_leaf->LWLuminosity = lw_lum;

  if (SourceClusteringTree == NULL)  // top-grid (first time through)
    SourceClusteringTree = new_leaf;
  else
    for (i = 0; i < MAX_LEAF; i++)
      if (SourceClusteringTree->ChildSource[i] == NULL) {
        new_leaf->ParentSource = SourceClusteringTree;
        if (SourceClusteringTree->ClusteringRadius < new_leaf->ClusteringRadius)
          new_leaf->ClusteringRadius = 0.9 * SourceClusteringTree->ClusteringRadius;
        SourceClusteringTree->ChildSource[i] = new_leaf;
        SourceClusteringTree = new_leaf;
        break;
      }

  /* Assign this leaf to the particle.  It will be overwritten by
     finer levels later since we want the particle to know its finest
     leaf then it can work its way up the hierarchy of super
     sources. */

  for (i = 0; i < nShine; i++) {
    if (SourceList[i].Source != NULL) {
      SourceList[i].Source->SuperSource = SourceClusteringTree;
    }
  }

  sort_dim = loop_count % MAX_DIMENSION;
  switch (sort_dim) {
    case 0:
      qsort(SourceList, nShine, sizeof(SuperSourceData), compare_x);
      break;
    case 1:
      qsort(SourceList, nShine, sizeof(SuperSourceData), compare_y);
      break;
    case 2:
      qsort(SourceList, nShine, sizeof(SuperSourceData), compare_z);
      break;
    default:
      ENZO_VFAIL("sort_dim = {} ?!  This should never be greater than 2.\n", sort_dim)
  }  // ENDSWITCH
  loop_count++;

  //  printf("%" ISYM" (%" ISYM", %" ISYM") :: %" FSYM" %" FSYM" %" FSYM"\n",
  //	 loop_count-1, sort_dim, nShine,
  //	 center[0], center[1], center[2]);
  //  for (i = 0; i < nShine; i++)
  //    printf("==> %" FSYM" %" FSYM" %" FSYM"\n", SourceList[i].Position[0],
  //	   SourceList[i].Position[1], SourceList[i].Position[2]);

  FLOAT leftdiff, rightdiff;

  if (nShine == 3) {
    leftdiff = SourceList[1].Position[sort_dim] - SourceList[0].Position[sort_dim];
    rightdiff = SourceList[2].Position[sort_dim] - SourceList[1].Position[sort_dim];
    if (rightdiff > leftdiff) {
      nleft = 2;
      nright = 1;
    } else {
      nleft = 1;
      nright = 2;
    }
  } else {
    nleft = (nShine + 1) / 2;
    nright = nShine - nleft;
  }
  /* Divide into children if there are more than one source */

  if (nShine > 2) {
    // Left leaf (copy to temp, make tree, copy back)
    if (nleft > 1) {
      temp = new SuperSourceData[nleft];
      for (i = 0; i < nleft; i++)
        temp[i] = SourceList[i];
      CreateSourceClusteringTree(nleft, temp, NULL);
      for (i = 0; i < nleft; i++)
        SourceList[i] = temp[i];
      SourceClusteringTree = SourceClusteringTree->ParentSource;
      delete[] temp;
    }

    // Right leaf
    if (nright > 1) {
      temp = new SuperSourceData[nright];
      for (i = 0; i < nright; i++)
        temp[i] = SourceList[nleft + i];
      CreateSourceClusteringTree(nright, temp, NULL);
      for (i = 0; i < nright; i++)
        SourceList[nleft + i] = temp[i];
      SourceClusteringTree = SourceClusteringTree->ParentSource;
      delete[] temp;
    }
  }  // ENDIF nShine > 2

  else {
    sort_dim = SourceClusteringTree->LeafID % MAX_DIMENSION;
    if (nShine > 1) {
      if (SourceList[0].Position[sort_dim] < SourceList[1].Position[sort_dim]) {
        // Determine whether the [0]-source is the left (=0) or right
        // (=1) and the same thing for the [1]-source.
        LR_leaf_flag[0] = 0;
        LR_leaf_flag[1] = 1;
      } else {
        LR_leaf_flag[0] = 1;
        LR_leaf_flag[1] = 0;
      }
    } else {
      LR_leaf_flag[0] = 0;
    }
    for (i = 0; i < nShine; i++) {
      new_leaf = new SuperSourceEntry;
      new_leaf->ParentSource = NULL;
      for (j = 0; j < MAX_LEAF; j++)
        new_leaf->ChildSource[j] = NULL;
      for (dim = 0; dim < MAX_DIMENSION; dim++)
        new_leaf->Position[dim] = SourceList[i].Position[dim];
      new_leaf->ClusteringRadius = 0;
      new_leaf->LeafID = INT_UNDEFINED;
      new_leaf->LWLuminosity = SourceList[i].LWLuminosity;
      new_leaf->ParentSource = SourceClusteringTree;
      SourceClusteringTree->ChildSource[LR_leaf_flag[i]] = new_leaf;
    }  // ENDFOR i
  }

  if (top_level)
    delete[] SourceList;

  return SUCCESS;
}

void DeleteSourceClusteringTree(SuperSourceEntry *&leaf) {
  int i;
  for (i = 0; i < MAX_LEAF; i++)
    if (leaf->ChildSource[i] != NULL)
      DeleteSourceClusteringTree(leaf->ChildSource[i]);
  delete leaf;
  leaf = NULL;
}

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
