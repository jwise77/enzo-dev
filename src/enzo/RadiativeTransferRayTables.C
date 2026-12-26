/***********************************************************************
/
/  RADIATIVE TRANSFER RAY TABLES (HEALPIX + FLAT SUPERSOURCE TABLE)
/
/  PURPOSE:
/    Precompute multi-level HEALPix NESTED directions and inverse-direction
/    DDA coefficients (levels 0..6) plus flat LeafID-indexed SuperSource
/    clustering arrays.
/
************************************************************************/
#include <algorithm>
#include <cmath>

#include "RadiativeTransferRayTables.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "RadiationSource.h"

namespace enzo_rt {

namespace {

// Recursively find the largest non-negative LeafID in the SuperSourceEntry
// clustering tree so flat table arrays can be sized once to max_id + 1.
void ScanMaxLeafID(const SuperSourceEntry *node, std::int32_t &max_id) {
  if (node == nullptr)
    return;
  if (node->LeafID >= 0 && static_cast<std::int32_t>(node->LeafID) > max_id) {
    max_id = static_cast<std::int32_t>(node->LeafID);
  }
  for (int c = 0; c < MAX_LEAF; c++) {
    if (node->ChildSource[c] != nullptr)
      ScanMaxLeafID(node->ChildSource[c], max_id);
  }
}

// Populate flat LeafID-indexed SoA arrays (positions in code length,
// ClusteringRadius, ParentID/FirstChild/NextSibling links, LWLuminosity,
// ValidFlag, and host LeafPtr) by traversing the SuperSourceEntry tree.
// Host-only setup routine invoked by SuperSourceTable::Build.
void FillSuperSourceTable(SuperSourceEntry *node, SuperSourceTable &tbl) {
  if (node == nullptr)
    return;
  const std::int32_t id = static_cast<std::int32_t>(node->LeafID);
  if (id >= 0 && id < static_cast<std::int32_t>(tbl.PosX.size())) {
    tbl.PosX[id] = node->Position[0];
    tbl.PosY[id] = node->Position[1];
    tbl.PosZ[id] = node->Position[2];
    tbl.ClusteringRadius[id] = node->ClusteringRadius;
    tbl.ParentID[id] = (node->ParentSource != nullptr && node->ParentSource->LeafID >= 0)
                           ? static_cast<std::int32_t>(node->ParentSource->LeafID)
                           : -1;
    std::int32_t prev_cid = -1;
    for (int c = 0; c < MAX_LEAF; c++) {
      if (node->ChildSource[c] != nullptr && node->ChildSource[c]->LeafID >= 0) {
        const std::int32_t cid = static_cast<std::int32_t>(node->ChildSource[c]->LeafID);
        if (cid >= 0 && cid < static_cast<std::int32_t>(tbl.PosX.size())) {
          if (prev_cid < 0) {
            tbl.FirstChild[id] = cid;
          } else {
            tbl.NextSibling[prev_cid] = cid;
          }
          prev_cid = cid;
        }
      }
    }
    tbl.LWLuminosity[id] = node->LWLuminosity;
    tbl.ValidFlag[id] = 1;
    tbl.LeafPtr[id] = node;
  }
  for (int c = 0; c < MAX_LEAF; c++) {
    if (node->ChildSource[c] != nullptr)
      FillSuperSourceTable(node->ChildSource[c], tbl);
  }
}

}  // namespace

HealpixRayTable &HealpixRayTable::Instance() {
  static HealpixRayTable table;
  return table;
}

// Lazily populate cached HEALPix NESTED ray directions, inverse components,
// and axis sign flags for levels 0..kMaxCachedHealpixLevel, plus per-level
// solid angles, angular widths, and split_unit_factor for rays_per_cell.
// Host-only singleton initialization; call outside OpenMP parallel regions.
void HealpixRayTable::EnsureBuilt(enzo::Real rays_per_cell) {
  if (!built_) {
    std::size_t off = 0;
    for (std::int32_t lvl = 0; lvl <= kMaxCachedHealpixLevel; lvl++) {
      level_offset[lvl] = off;
      off += static_cast<std::size_t>(HealpixNpix(lvl));
    }
    for (std::int32_t lvl = 0; lvl <= kMaxHealpixLevel; lvl++) {
      omega[lvl] = HealpixOmega(lvl);
      dtheta[lvl] = std::sqrt(omega[lvl]);
    }

    // Precompute cached levels in parallel when pixel count is large enough;
    // dir[3] stays zero as 4-byte alignment padding in CachedRayDir.
    entries_.resize(off);

    for (std::int32_t lvl = 0; lvl <= kMaxCachedHealpixLevel; lvl++) {
      const int64_t nside = static_cast<int64_t>(HealpixNside(lvl));
      const int64_t npix = static_cast<int64_t>(HealpixNpix(lvl));
      const std::size_t base = level_offset[lvl];
#ifdef _OPENMP
#pragma omp parallel for if (npix >= 768) schedule(static)
#endif
      for (int64_t pix = 0; pix < npix; pix++) {
        double vec[3];
        pix2vec_nest64(nside, pix, vec);
        CachedRayDir &e = entries_[base + static_cast<std::size_t>(pix)];
        e.dir[3] = 0;
        for (int d = 0; d < 3; d++) {
          e.dir_vec[d] = vec[d];
          ClassifyRayAxis(static_cast<enzo::Coord>(vec[d]), e.inv_u[d], e.dir[d]);
        }
      }
    }
    built_ = true;
  }

  // Recompute analytical split factor nside * sqrt(3 / (pi * rays_per_cell))
  // whenever rays_per_cell changes, covering both cached and uncached levels.
  if (rays_per_cell > enzo::Real(0.0) && rays_per_cell != cached_rays_per_cell_) {
    const double base_factor = std::sqrt(3.0 / (pi * static_cast<double>(rays_per_cell)));
    for (std::int32_t lvl = 0; lvl <= kMaxHealpixLevel; lvl++) {
      const double nside_d = static_cast<double>(HealpixNside(lvl));
      split_unit_factor[lvl] = static_cast<enzo::Coord>(nside_d * base_factor);
    }
    cached_rays_per_cell_ = rays_per_cell;
  }
}

// Rebuild the pointer-free flat SuperSourceTable from the SuperSourceEntry
// tree root (clearing prior entries first). Sets IsRankLocal to 1 in serial
// runs and 0 under MPI until populated by distributed-source setup. Host-only.
void SuperSourceTable::Build(SuperSourceEntry *root) {
  Clear();
  if (root == nullptr)
    return;
  std::int32_t max_id = -1;
  ScanMaxLeafID(root, max_id);
  if (max_id < 0)
    return;
  const std::size_t n = static_cast<std::size_t>(max_id) + 1;
  PosX.assign(n, enzo::Coord(0.0));
  PosY.assign(n, enzo::Coord(0.0));
  PosZ.assign(n, enzo::Coord(0.0));
  ClusteringRadius.assign(n, enzo::Real(0.0));
  ParentID.assign(n, -1);
  FirstChild.assign(n, -1);
  NextSibling.assign(n, -1);
  LWLuminosity.assign(n, enzo::Real(0.0));
  ValidFlag.assign(n, 0);
  IsRankLocal.assign(n, (NumberOfProcessors <= 1) ? 1 : 0);
  LeafPtr.assign(n, nullptr);
  FillSuperSourceTable(root, *this);
}

}  // namespace enzo_rt
