/***********************************************************************
/
/  GRID CLASS (DESTRUCTOR)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "mctp/RankMCTracerStore.h"
#include "LevelAdjacencyCache.h"
#include "EnzoDevicePool.h"
#include "SuperNova.h"
#include "particles/HierarchyAABBIndex.h"
#ifdef TRANSFER
#include "PhotonPackage.h"
#endif

/* function prototypes */

void DeleteFluxes(fluxes *Fluxes);
void WriteListOfInts(FILE *fptr, int N, int nums[]);

// Releases all owned heap arrays, contiguous SoA baryon/particle/gravity/MHD slabs, boundary
// fluxes, photon packages, and optional SGS LES workspaces upon grid destruction. Invalidates
// HierarchyAABBIndex and detaches from RankMCTracerStore to prevent dangling grid references;
// unconditionally frees MHD-CT slabs and prolongation buffers even if UseMHDCT was toggled off.
// Host-side teardown (Release*Slab() also releases any associated device allocations).
namespace {
thread_local int g_defer_grid_dtor_inv_depth = 0;
thread_local bool g_defer_grid_dtor_inv_all = false;
thread_local int g_defer_grid_dtor_inv_min_level = MAX_DEPTH_OF_HIERARCHY;
}  // namespace

void BeginDeferredGridDestructorInvalidation() noexcept {
  if (g_defer_grid_dtor_inv_depth == 0) {
    g_defer_grid_dtor_inv_all = false;
    g_defer_grid_dtor_inv_min_level = MAX_DEPTH_OF_HIERARCHY;
  }
  ++g_defer_grid_dtor_inv_depth;
}

void EndDeferredGridDestructorInvalidation() noexcept {
  if (g_defer_grid_dtor_inv_depth <= 0) {
    return;
  }
  --g_defer_grid_dtor_inv_depth;
  if (g_defer_grid_dtor_inv_depth > 0) {
    return;
  }
  if (g_defer_grid_dtor_inv_all) {
    enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
    InvalidateCachedSiblingLists();
    InvalidateCachedSublingLists();
    InvalidateCachedHostPotentialPlans();
    enzo::device_pool::invalidate_level_epoch_caches(0);
  } else if (g_defer_grid_dtor_inv_min_level < MAX_DEPTH_OF_HIERARCHY) {
    const int min_l = g_defer_grid_dtor_inv_min_level;
    for (int l = min_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      enzo::particles::HierarchyAABBIndex::instance().invalidate_level(l);
      InvalidateCachedSiblingList(l);
      InvalidateCachedSublingList(l);
      InvalidateCachedHostPotentialPlan(l);
    }
    // Cross-level caches (PPM subfaces, UFG, ProjParent, StarFilter, Pgm2a) explicitly
    // track child level generations (`min_l`), preserving parent single-level caches.
    enzo::device_pool::invalidate_level_epoch_caches(min_l);
  }
  g_defer_grid_dtor_inv_all = false;
  g_defer_grid_dtor_inv_min_level = MAX_DEPTH_OF_HIERARCHY;
}

grid::~grid() {
  int i, j;

  // Skip hierarchy/epoch cache invalidation for ephemeral scratch particle-bucket
  // grids (e.g., temporary `new grid` in StarParticleHandler / ParticleSplitter),
  // which are never part of LevelArray and may be destroyed inside OpenMP loops.
  const bool is_hierarchy_or_data_grid =
      (ID > 0 || GridDimension[0] > 1 || NumberOfBaryonFields > 0 || GravitatingMassField != NULL ||
       PotentialField != NULL);
  if (is_hierarchy_or_data_grid) {
    if (g_defer_grid_dtor_inv_depth > 0) {
      if (GridLevel > 0 && GridLevel < MAX_DEPTH_OF_HIERARCHY) {
        if (GridLevel < g_defer_grid_dtor_inv_min_level) {
          g_defer_grid_dtor_inv_min_level = GridLevel;
        }
      } else {
        g_defer_grid_dtor_inv_all = true;
      }
    } else if (GridLevel > 0 && GridLevel < MAX_DEPTH_OF_HIERARCHY) {
      enzo::particles::HierarchyAABBIndex::instance().invalidate_level(GridLevel);
      InvalidateCachedSiblingList(GridLevel);
      InvalidateCachedSublingList(GridLevel);
      InvalidateCachedHostPotentialPlan(GridLevel);
      // Cross-level caches explicitly track child level generations (`GridLevel`),
      // preserving parent single-level caches cleanly.
      enzo::device_pool::invalidate_level_epoch_caches(GridLevel);
    } else {
      enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
      InvalidateCachedSiblingLists();
      InvalidateCachedSublingLists();
      InvalidateCachedHostPotentialPlans();
      enzo::device_pool::invalidate_level_epoch_caches(0);
    }
  }

  for (i = 0; i < MAX_DIMENSION; i++) {
    delete[] CellLeftEdge[i];
    delete[] CellWidth[i];
    delete[] RandomForcingField[i];
    if (PhaseFctMultEven[i] != NULL)
      delete[] PhaseFctMultEven[i];
    if (PhaseFctMultOdd[i] != NULL)
      delete[] PhaseFctMultOdd[i];
  }

  if (PhaseFctInitEven != NULL)
    delete[] PhaseFctInitEven;
  if (PhaseFctInitOdd != NULL)
    delete[] PhaseFctInitOdd;

  // Release SGS Jacobian, filtered-field, and mixed-moment buffers when LES was enabled.
  if (UseSGSModel == 1) {
    for (i = 0; i < MAX_DIMENSION; i++) {
      for (j = 0; j < MAX_DIMENSION; j++) {
        if (JacVel[i][j] != NULL) {
          delete[] JacVel[i][j];
          JacVel[i][j] = NULL;
        }

        if (JacB[i][j] != NULL) {
          delete[] JacB[i][j];
          JacB[i][j] = NULL;
        }
      }
    }

    for (i = 0; i < 7; i++) {
      if (FilteredFields[i] != NULL)
        delete[] FilteredFields[i];
      FilteredFields[i] = NULL;
    }

    for (i = 0; i < 6; i++) {
      if (FltrhoUU[i] != NULL)
        delete[] FltrhoUU[i];
      FltrhoUU[i] = NULL;

      if (FltBB[i] != NULL)
        delete[] FltBB[i];
      FltBB[i] = NULL;
    }

    for (i = 0; i < 3; i++) {
      if (FltUB[i] != NULL)
        delete[] FltUB[i];
      FltUB[i] = NULL;
    }
  }

  // Release particle, acceleration, baryon, gravity, and flagging SoA slabs plus tracer hooks.
  this->ReleaseParticleSlab();
  this->ReleaseParticleAccelSlab();
  this->ReleaseAccelSlab();
  this->ReleaseBaryonSlab();
  this->ReleaseOldBaryonSlab();
  this->ReleaseRk4Accumulator();
  this->ReleaseDenseOutputSlopes();
  for (i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
    delete[] InterpolatedField[i];
  }

  this->ReleaseOldAccelSlab();

  DeleteFluxes(BoundaryFluxes);
  delete BoundaryFluxes;

  this->ReleasePotentialSlab();
  this->ReleaseGravMassSlab();
  this->ReleaseGravMassParticlesSlab();
  this->ReleaseFlaggingSlab();
  delete[] MassFlaggingField;
  delete[] ParticleMassFlaggingField;
  enzo::mctp::RankMCTracerStore::instance().detach_destroyed_grid(this);

#ifdef TRANSFER
  this->DeletePhotonPackages(TRUE);
  delete[] SubgridMarker;
#endif

  /*
  if (debug && GridRank > 0) {
    printf("grid->destructor: deleting grid with dims = ");
    WriteListOfInts(stdout, GridRank, GridDimension);
  }
*/

  // MHD stuff (unconditionally release slabs/slots even if UseMHDCT was toggled off)
  for (i = 0; i < 3; i++) {
    delete[] MHDParentTemp[i];
    MHDParentTemp[i] = NULL;
    delete[] MHDChildTemp[i];
    MHDChildTemp[i] = NULL;
  }
  MHDProlongActive = false;
  this->MHD_ProlongFree();
  this->ReleaseMHDSlab();
  this->ReleaseOldMHDSlab();
  delete[] MHDCT_temp_conserved_energy;
  MHDCT_temp_conserved_energy = NULL;
}
