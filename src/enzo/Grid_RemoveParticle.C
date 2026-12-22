/***********************************************************************
/
/  REMOVE A PARTICLE BY ITS POSITION AND TYPE
/
/  written by: John Wise
/  date:       June, 2006
/  modified1:
/
/  RETURNS: 0 = not found; 1 = removed
/
************************************************************************/

#include <cmath>
#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "particles/RankParticleStore.h"

int grid::RemoveParticle(PINT ID, bool disable) {
  int i, found = FALSE;

  if (MyProcessorNumber != ProcessorNumber)
    return found;

  if (this->IsStoreBackedParticleSlice()) {
    auto &store = enzo::particles::RankParticleStore::instance();
    const int slice_begin = this->GetParticleSliceBegin();
    const int slice_end = slice_begin + NumberOfParticles;
    int global_slot = store.find_special_slot(ID);
    if (global_slot >= slice_begin && global_slot < slice_end) {
      this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
      const int local_i = global_slot - slice_begin;
      if (disable) {
        ParticleType[local_i] = PARTICLE_TYPE_DARK_MATTER;
        ParticleMass[local_i] = tiny_number;
        store.unregister_special_id(ID);
      } else {
        store.mark_deleted_slot(global_slot, nullptr, false);
      }
      return TRUE;
    }
  }

  if (NumberOfParticles > 0)
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);

  for (i = 0; i < NumberOfParticles; i++)
    if (ParticleNumber[i] == ID) {
      if (disable) {
        ParticleType[i] = PARTICLE_TYPE_DARK_MATTER;
        ParticleMass[i] = tiny_number;
        if (this->IsStoreBackedParticleSlice()) {
          enzo::particles::RankParticleStore::instance().unregister_special_id(ID);
        }
      } else if (this->IsStoreBackedParticleSlice()) {
        enzo::particles::RankParticleStore::instance().mark_deleted_slot(
            this->GetParticleSliceBegin() + i, nullptr, false);
      } else {
        ParticleMass[i] = FLOAT_UNDEFINED;
      }
      found = TRUE;
      break;
    }

  return found;
}

int grid::CompactMarkedParticles() {
  if (NumberOfParticles <= 0 || MyProcessorNumber != ProcessorNumber) {
    return SUCCESS;
  }

  if (this->IsStoreBackedParticleSlice()) {
    auto &store = enzo::particles::RankParticleStore::instance();
    const int lvl = this->GetStoreGridLevel();
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    const int slice_begin = this->GetParticleSliceBegin();
    bool any_deleted = false;
    for (int i = 0; i < NumberOfParticles; ++i) {
      if (ParticleType[i] == enzo::particles::kDeletedParticleType ||
          ParticleMass[i] == FLOAT_UNDEFINED || ParticleMass[i] < Real(0)) {
        any_deleted = true;
        store.mark_deleted_slot(slice_begin + i, nullptr, false);
      }
    }
    if (any_deleted && !enzo_omp::in_parallel()) {
      store.flush_mutations(lvl);
    }
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  int out = 0;
  for (int i = 0; i < NumberOfParticles; ++i) {
    if (ParticleType[i] == enzo::particles::kDeletedParticleType ||
        ParticleMass[i] == FLOAT_UNDEFINED || ParticleMass[i] < Real(0)) {
      continue;
    }
    if (out != i) {
      ParticleMass[out] = ParticleMass[i];
      ParticleNumber[out] = ParticleNumber[i];
      ParticleType[out] = ParticleType[i];
      for (int d = 0; d < GridRank; ++d) {
        ParticlePosition[d][out] = ParticlePosition[d][i];
        ParticleVelocity[d][out] = ParticleVelocity[d][i];
      }
      for (int a = 0; a < NumberOfParticleAttributes; ++a) {
        if (ParticleAttribute[a] != NULL) {
          ParticleAttribute[a][out] = ParticleAttribute[a][i];
        }
      }
    }
    ++out;
  }
  NumberOfParticles = out;
  if (NumberOfParticles == 0) {
    this->DeleteParticles();
  }
  return SUCCESS;
}

int grid::IngestNewParticlesFromTempGrid(grid *TempGrid) {
  if (TempGrid == NULL || MyProcessorNumber != ProcessorNumber ||
      MyProcessorNumber != TempGrid->ProcessorNumber) {
    return SUCCESS;
  }
  const int n_new = TempGrid->NumberOfParticles;
  const int n_ap = TempGrid->NumberOfActiveParticles;
  if (n_new <= 0 && n_ap <= 0) {
    return SUCCESS;
  }

  Real ref_factors[MAX_DIMENSION] = {Real(1), Real(1), Real(1)};
  if (TempGrid->CellWidth[0] != NULL && CellWidth[0] != NULL) {
    this->ComputeRefinementFactorsFloat(TempGrid, ref_factors);
  }
  Real mass_scale = Real(1.0);
  for (int d = 0; d < GridRank; ++d) {
    mass_scale *= ref_factors[d];
  }
  mass_scale = (mass_scale > Real(0)) ? (Real(1.0) / mass_scale) : Real(1.0);

  if (n_ap > 0) {
    ActiveParticleList<ActiveParticleType> move_ap(n_ap);
    const int dlevel = (ref_factors[0] > Real(0) && RefineBy > 1)
                           ? enzo::nint(std::log(ref_factors[0]) / std::log(Real(RefineBy)))
                           : 0;
    for (int i = 0; i < n_ap; ++i) {
      TempGrid->ActiveParticles[i]->AdjustMassByFactor(mass_scale);
      TempGrid->ActiveParticles[i]->ReduceLevel(dlevel);
      TempGrid->ActiveParticles[i]->AssignCurrentGrid(this);
      TempGrid->ActiveParticles[i]->SetGridID(this->ID);
      move_ap.copy_and_insert(*(TempGrid->ActiveParticles[i]));
    }
    TempGrid->DeleteActiveParticles();
    this->AddActiveParticles(move_ap, 0, move_ap.size());
  }

  if (n_new > 0) {
    TempGrid->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    if (this->IsStoreBackedParticleSlice()) {
      auto &store = enzo::particles::RankParticleStore::instance();
      const int store_lvl = this->GetStoreGridLevel();
      const int store_gidx = this->GetParticleStoreLocalGridIdx();
      for (int i = 0; i < n_new; ++i) {
        Coord ppos[3] = {Coord(0), Coord(0), Coord(0)};
        Real pvel[3] = {Real(0), Real(0), Real(0)};
        Real pattr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {Real(0)};
        for (int d = 0; d < GridRank; ++d) {
          ppos[d] = TempGrid->ParticlePosition[d][i];
          pvel[d] = TempGrid->ParticleVelocity[d][i];
        }
        for (int a = 0; a < NumberOfParticleAttributes; ++a) {
          pattr[a] = (TempGrid->ParticleAttribute[a] != NULL) ? TempGrid->ParticleAttribute[a][i]
                                                              : Real(0);
        }
        store.append_host_particle(store_lvl, store_gidx, ppos, pvel,
                                   TempGrid->ParticleMass[i] * mass_scale,
                                   TempGrid->ParticleNumber[i], TempGrid->ParticleType[i], pattr);
      }
      TempGrid->NumberOfParticles = 0;
      TempGrid->DeleteParticles();
      NewStarScanDirty = true;
      StarParticlesDirty = true;
      if (!enzo_omp::in_parallel()) {
        store.flush_mutations(store_lvl);
      }
      return SUCCESS;
    }

    // Standalone slab fallback (e.g. isolated unit-test grid outside LevelArray).
    const int old_np = NumberOfParticles;
    if (old_np > 0) {
      this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    }
    this->EnsureParticleSlabCapacity(old_np + n_new, false);
    for (int i = 0; i < n_new; ++i) {
      const int dst = old_np + i;
      ParticleMass[dst] = TempGrid->ParticleMass[i] * mass_scale;
      ParticleNumber[dst] = TempGrid->ParticleNumber[i];
      ParticleType[dst] = TempGrid->ParticleType[i];
      for (int d = 0; d < GridRank; ++d) {
        ParticlePosition[d][dst] = TempGrid->ParticlePosition[d][i];
        ParticleVelocity[d][dst] = TempGrid->ParticleVelocity[d][i];
      }
      for (int a = 0; a < NumberOfParticleAttributes; ++a) {
        ParticleAttribute[a][dst] =
            (TempGrid->ParticleAttribute[a] != NULL) ? TempGrid->ParticleAttribute[a][i] : Real(0);
      }
    }
    NumberOfParticles = old_np + n_new;
    this->MarkHostDirty(enzo::target::FieldGroupIndex::kParticles);
    TempGrid->NumberOfParticles = 0;
    TempGrid->DeleteParticles();
    NewStarScanDirty = true;
    StarParticlesDirty = true;
  }

  return SUCCESS;
}

int grid::MoveAllActiveParticles(int NumberOfGrids, grid *FromGrid[]) {
  if (NumberOfGrids < 1) {
    ENZO_VFAIL("NumberOfGrids({}) must be > 0.\n", NumberOfGrids);
  }
  int subgrid_aps = 0;
  for (int g = 0; g < NumberOfGrids; ++g) {
    if (FromGrid[g] != NULL && MyProcessorNumber == FromGrid[g]->ProcessorNumber) {
      subgrid_aps += FromGrid[g]->NumberOfActiveParticles;
    }
  }
  if (subgrid_aps == 0) {
    return SUCCESS;
  }

  Real ref_factors[MAX_DIMENSION] = {Real(1), Real(1), Real(1)};
  this->ComputeRefinementFactorsFloat(FromGrid[0], ref_factors);
  Real mass_decrease = Real(1.0);
  for (int d = 0; d < GridRank; ++d) {
    mass_decrease *= ref_factors[d];
  }
  mass_decrease = (mass_decrease > Real(0)) ? (Real(1.0) / mass_decrease) : Real(1.0);
  const int dlevel = (ref_factors[0] > Real(0) && RefineBy > 1)
                         ? enzo::nint(std::log(ref_factors[0]) / std::log(Real(RefineBy)))
                         : 0;

  ActiveParticleList<ActiveParticleType> move_ap(subgrid_aps);
  for (int g = 0; g < NumberOfGrids; ++g) {
    grid *fg = FromGrid[g];
    if (fg == NULL || MyProcessorNumber != fg->ProcessorNumber ||
        fg->NumberOfActiveParticles <= 0) {
      continue;
    }
    for (int i = 0; i < fg->NumberOfActiveParticles; ++i) {
      fg->ActiveParticles[i]->AdjustMassByFactor(mass_decrease);
      fg->ActiveParticles[i]->ReduceLevel(dlevel);
      fg->ActiveParticles[i]->AssignCurrentGrid(this);
      fg->ActiveParticles[i]->SetGridID(this->ID);
      move_ap.copy_and_insert(*(fg->ActiveParticles[i]));
    }
    fg->DeleteActiveParticles();
  }
  this->AddActiveParticles(move_ap, 0, subgrid_aps);
  return SUCCESS;
}
