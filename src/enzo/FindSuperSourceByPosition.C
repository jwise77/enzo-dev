#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#ifdef __aarch64__
#include "sse2neon.h"
#else
#include <xmmintrin.h>
#endif
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "RadiationSource.h"
#include "PhotonPackage.h"
#include "rt/SuperSourceBuilder.h"

/* Find super source leaf in the binary tree, given a photon package.
   Search by position and photon radius. */

/* Travel down the tree until a child leaf is found with a clustering
   radius smaller than the merging radius of the photon. */

/* ONLY VALID FOR MAX_LEAF=2! (i.e. binary tree) */

int FindSuperSourceByPosition(const FLOAT SourcePosition[MAX_DIMENSION], FLOAT Radius,
                              std::int32_t &OutLeafID) {
  auto &ss_mgr = enzo::rt::SuperSourceManager::instance();
  if (SourceClusteringTree != NULL && ss_mgr.valid() &&
      ss_mgr.OwnsTreePointer(SourceClusteringTree)) {
    OutLeafID = enzo::rt::SuperSourceManager::FindLeafIDInTable(
        ss_mgr.current_table(), SourcePosition, Radius, RadiativeTransferPhotonMergeRadius,
        DomainLeftEdge, DomainRightEdge, RadiativeTransferPeriodicBoundary != FALSE);
    return SUCCESS;
  }

  int dim_search;
  SuperSourceEntry *temp = SourceClusteringTree;
  Real SearchRadius;  // min clustering search radius
  SearchRadius = 0.5 * Radius / RadiativeTransferPhotonMergeRadius;

  while (1) {
    if (temp == NULL) {
      ENZO_FAIL(
          "FindSuperSourceByPosition: NULL leaf in clustering tree.  This shouldn't happen.\n")
    }
    if (temp->LeafID < 0) {
      if (temp->ParentSource == NULL || temp->ParentSource->LeafID < 0) {
        ENZO_FAIL("FindSuperSourceByPosition: terminal leaf without valid parent LeafID.\n");
      }
      temp = temp->ParentSource;
      break;
    }

    dim_search = temp->LeafID % MAX_DIMENSION;

    // Left leaf
    if (SourcePosition[dim_search] < temp->Position[dim_search]) {
      if (temp->ChildSource[0] == NULL)
        break;
      if (temp->ChildSource[0]->LeafID < 0 || temp->ChildSource[0]->ClusteringRadius < SearchRadius)
        break;
      temp = temp->ChildSource[0];
    }

    // Right leaf
    else {
      if (temp->ChildSource[1] == NULL)
        break;
      if (temp->ChildSource[1]->LeafID < 0 || temp->ChildSource[1]->ClusteringRadius < SearchRadius)
        break;
      temp = temp->ChildSource[1];
    }
  }

  OutLeafID = static_cast<std::int32_t>(temp->LeafID);

  return SUCCESS;
}

/**********************************************************************/
// Overloaded function with a position instead of a photon package as
// the input.  Using the new clustering tree.

int FindSuperSourceByPosition(FLOAT *pos, SuperSourceEntry **result, int DEBUG) {
  auto &ss_mgr = enzo::rt::SuperSourceManager::instance();
  if (!DEBUG && SourceClusteringTree != NULL && ss_mgr.valid() &&
      ss_mgr.OwnsTreePointer(SourceClusteringTree)) {
    const auto &tbl = ss_mgr.current_table();
    const std::int32_t sid = enzo::rt::SuperSourceManager::FindLeafIDInTable(
        tbl, pos, FLOAT(0), RadiativeTransferPhotonMergeRadius, DomainLeftEdge, DomainRightEdge,
        RadiativeTransferPeriodicBoundary != FALSE);
    if (sid >= 0 && sid < tbl.Count() && static_cast<std::size_t>(sid) < tbl.LeafPtr.size() &&
        tbl.LeafPtr[static_cast<std::size_t>(sid)] != nullptr) {
      *result = tbl.LeafPtr[static_cast<std::size_t>(sid)];
    } else {
      *result = SourceClusteringTree;
    }
    return SUCCESS;
  }

  int dim, dim_search;
  SuperSourceEntry *temp = SourceClusteringTree;
  Real merge_inv = 0.5 / RadiativeTransferPhotonMergeRadius;
  FLOAT SearchRadius;  // min clustering search radius
  FLOAT dx;
  //SearchRadius = 0.5*(*PP)->Radius / RadiativeTransferPhotonMergeRadius;

  while (1) {
    if (temp == NULL) {
      ENZO_FAIL(
          "FindSuperSourceByPosition: NULL leaf in clustering tree. This shouldn't happen.\n");
    }

    //dim_search = loop_count % MAX_DIMENSION;
    if (temp->LeafID >= 0)
      dim_search = temp->LeafID % MAX_DIMENSION;
    else if (temp->ParentSource != NULL)
      dim_search = temp->ParentSource->LeafID % MAX_DIMENSION;
    else
      dim_search = 0;

    if (DEBUG)
      enzo::print("leaf {}: dim = {}, pos = {:f} {:f} {:f}, leafpos = {:f} {:f} {:f}\n",
                  temp->LeafID, dim_search, pos[0], pos[1], pos[2], temp->Position[0],
                  temp->Position[1], temp->Position[2]);

    // Left leaf
    if (pos[dim_search] < temp->Position[dim_search]) {
      if (DEBUG)
        enzo::print("--> Picking left leaf\n");
      if (temp->ChildSource[0] == NULL)
        break;
      // Compute distance from position to the first child
      SearchRadius = 0.0;
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        dx = pos[dim] - temp->ChildSource[0]->Position[dim];
        if (RadiativeTransferPeriodicBoundary) {
          const FLOAT width = DomainRightEdge[dim] - DomainLeftEdge[dim];
          if (dx > FLOAT(0.5) * width)
            dx -= width;
          else if (dx < FLOAT(-0.5) * width)
            dx += width;
        }
        SearchRadius += dx * dx;
      }
      SearchRadius = merge_inv * sqrt(SearchRadius);
      if (DEBUG)
        enzo::print("->> cluster_radius = {:g}, search = {}\n",
                    temp->ChildSource[0]->ClusteringRadius, enzo::full_prec(SearchRadius));
      if (temp->ChildSource[0]->ClusteringRadius < SearchRadius &&
          temp->ChildSource[0]->ClusteringRadius > 0)
        break;
      temp = temp->ChildSource[0];
    }  // ENDIF left leaf

    // Right leaf
    else {
      if (DEBUG)
        enzo::print("--> Picking right leaf\n");
      if (temp->ChildSource[1] == NULL)
        break;
      // Compute distance from position to the second child
      SearchRadius = 0.0;
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        dx = pos[dim] - temp->ChildSource[1]->Position[dim];
        if (RadiativeTransferPeriodicBoundary) {
          const FLOAT width = DomainRightEdge[dim] - DomainLeftEdge[dim];
          if (dx > FLOAT(0.5) * width)
            dx -= width;
          else if (dx < FLOAT(-0.5) * width)
            dx += width;
        }
        SearchRadius += dx * dx;
      }
      SearchRadius = merge_inv * sqrt(SearchRadius);
      if (DEBUG)
        enzo::print("->> cluster_radius = {:g}, search = {}\n",
                    temp->ChildSource[1]->ClusteringRadius, enzo::full_prec(SearchRadius));
      if (temp->ChildSource[1]->ClusteringRadius < SearchRadius &&
          temp->ChildSource[1]->ClusteringRadius > 0)
        break;
      temp = temp->ChildSource[1];
    }  // ENDELSE right left

  }  // ENDWHILE

  *result = temp;

  return SUCCESS;
}

/* SSE intrinsic approximate inverse sqrt.  IEEE precision isn't
   required to choose the correct leafs. */

inline void vrsqrt(float *__x, float *__outrsqrt) {
  __m128 x = _mm_set_ss(*__x);
  __m128 recip = _mm_rsqrt_ss(x);
  _mm_store_ss(__outrsqrt, recip);
  // _m128* precip = (__m128 *)__outrsqrt;
  // *precip = _mm_mul_ss(_mm_set_ss(0.5f), _mm_add_ss(recip, _mm_rcp_ss(_mm_mul_ss(x, recip))));
}

Real CalculateLWFromTree(const FLOAT pos[], const Real angle, const SuperSourceEntry *Leaf,
                         const Real min_radius, Real result0) {
  int dim;
  FLOAT dx, radius2;
  Real tan_angle, result;
  float temp, radius_inv;

  if (Leaf == NULL)
    return result0;

  result = result0;
  radius2 = 0.0;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    dx = std::fabs(Leaf->Position[dim] - pos[dim]);
    if (RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(dim))
      dx = enzo::min(dx, (DomainRightEdge[dim] - DomainLeftEdge[dim]) - dx);
    radius2 += dx * dx;
  }

  temp = (float)radius2;
  temp = enzo::max(min_radius, temp);
  vrsqrt(&temp, &radius_inv);
  //radius_inv = 1.0 / sqrtf((float)radius2);
  tan_angle = Leaf->ClusteringRadius * radius_inv;

  //  int pid = (Leaf->ParentSource == NULL) ? -1 : Leaf->ParentSource->LeafID;
  //  printf("Leaf->ID = %" ISYM " (%" ISYM "), cradius = %g, radius = %g, tan_angle = %g, result0 = %g\n",
  //	 Leaf->LeafID, pid, Leaf->ClusteringRadius, sqrt(radius2), tan_angle, result0);

  // Larger than opening angle -> go to children
  if (tan_angle > angle) {
    result = CalculateLWFromTree(pos, angle, Leaf->ChildSource[0], min_radius, result);
    result = CalculateLWFromTree(pos, angle, Leaf->ChildSource[1], min_radius, result);
  }

  // Smaller than opening angle -> use this in the calculation
  else {
    result += Leaf->LWLuminosity * radius_inv * radius_inv;
  }

  //printf("\t after[%" ISYM "] -- result = %g\n", Leaf->LeafID, result);

  return result;
}
