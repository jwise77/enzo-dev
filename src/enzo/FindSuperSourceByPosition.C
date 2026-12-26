#include <cstdlib>
#include <cstdio>
#include <cmath>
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

// Recursively accumulates the optically thin 1/r^2 Lyman-Werner luminosity proxy
// (LWLuminosity / max(min_radius, r^2)) at position pos (code coords) from the binary
// SuperSourceEntry tree rooted at Leaf. Applies periodic minimum-image shifts on axes where
// RadiativeTransferPeriodicBoundary and IsDomainPeriodicAxis(dim) hold. Note that min_radius
// is a squared-distance floor compared directly against radius2. Opens internal nodes whenever
// angle <= 0 or ClusteringRadius^2 > angle^2 * r2_clamped. Host-only read-only traversal.
Real CalculateLWFromTree(const FLOAT pos[], const Real angle, const SuperSourceEntry *Leaf,
                         const Real min_radius, Real result0) {
  if (Leaf == NULL)
    return result0;

  Real result = result0;
  FLOAT radius2 = 0.0;
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    FLOAT dx = std::fabs(Leaf->Position[dim] - pos[dim]);
    if (RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(dim))
      dx = enzo::min(dx, (DomainRightEdge[dim] - DomainLeftEdge[dim]) - dx);
    radius2 += dx * dx;
  }

  const Real r2_clamped = enzo::max(min_radius, static_cast<Real>(radius2));

  // Larger than opening angle -> recurse into children (zero sqrt on internal nodes)
  const bool has_children = (Leaf->ChildSource[0] != NULL || Leaf->ChildSource[1] != NULL);
  if (has_children && (angle <= Real(0) || Leaf->ClusteringRadius * Leaf->ClusteringRadius >
                                               (angle * angle) * r2_clamped)) {
    result = CalculateLWFromTree(pos, angle, Leaf->ChildSource[0], min_radius, result);
    result = CalculateLWFromTree(pos, angle, Leaf->ChildSource[1], min_radius, result);
  } else {
    result += Leaf->LWLuminosity / r2_clamped;
  }

  return result;
}
