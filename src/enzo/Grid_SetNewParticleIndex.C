/***********************************************************************
/
/  GRID CLASS (SEARCH FOR ALL STAR PARTICLES AND RETURN HOW MANY)
/
/  written by: Greg Bryan
/  date:       September, 2000
/  modified1:  JHK & JHW (2009)
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <iostream>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "StarTypeDescriptors.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"

/*
 * Counts local unindexed particles (ParticleNumber == INT_UNDEFINED, skipping
 * kDeletedParticleType tombstones) into NewStarCount (star-counter types) and
 * NewOtherCount. Stages standalone kParticles read-only on host.
 */
void grid::CountUnindexedParticles(int &NewStarCount, int &NewOtherCount) {
  NewStarCount = 0;
  NewOtherCount = 0;
  if (MyProcessorNumber != ProcessorNumber || NumberOfParticles <= 0)
    return;
  if (!this->IsStoreBackedParticleSlice()) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  }
  for (int n = 0; n < NumberOfParticles; n++) {
    if (ParticleType[n] == enzo::particles::kDeletedParticleType) {
      continue;
    }
    if (ParticleNumber[n] == INT_UNDEFINED) {
      if (enzo::particles::is_star_counter_particle_type(ParticleType[n]))
        NewStarCount++;
      else
        NewOtherCount++;
    }
  }
}

/*
 * Assigns global particle IDs starting at NextID to all unindexed non-deleted
 * local particles, accumulating star-counter vs. other counts into
 * NumberCount1/NumberCount2 and clearing HasNewParticlesForIndex. Registers
 * special IDs and syncs IDs to device for store-backed slices, and claims
 * pending FIFO RankStarChemicalTable birth records for individual stars.
 */
void grid::SetNewParticleIndex(PINT &NumberCount1, PINT &NumberCount2, PINT &NextID) {
  if (MyProcessorNumber != ProcessorNumber)
    return;
  HasNewParticlesForIndex = false;
  RecordedNumberOfParticles = NumberOfParticles;
  if (NumberOfParticles <= 0)
    return;
  const bool store_backed = this->IsStoreBackedParticleSlice();
  if (!store_backed) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  }
  const int slice_begin = this->GetParticleSliceBegin();
  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  const bool check_pending_chem = chem_tbl.has_pending_grid_births(this);
  int first_assigned = -1;
  int last_assigned = -1;

  // Assign contiguous IDs to unindexed live particles and enroll special/chemical entries.
  for (int n = 0; n < NumberOfParticles; n++) {
    if (ParticleType[n] == enzo::particles::kDeletedParticleType) {
      continue;
    }
    if (ParticleNumber[n] == INT_UNDEFINED) {
      const PINT assigned_id = NextID++;
      ParticleNumber[n] = assigned_id;
      if (first_assigned < 0) {
        first_assigned = n;
      }
      last_assigned = n;
      if (enzo::particles::is_star_counter_particle_type(ParticleType[n]))
        NumberCount1++;
      else
        NumberCount2++;
      if (store_backed) {
        enzo::particles::RankParticleStore::instance().register_special_slot(
            assigned_id, slice_begin + n, ParticleType[n]);
      }
      // Match individual-star births with staged FIFO chemical abundance records.
      if (check_pending_chem && enzo::star::IsIndividualStarFamilyType(ParticleType[n])) {
        const Real attr_bmass = (NumberOfParticleAttributes > 3 && ParticleAttribute[3] != NULL)
                                    ? ParticleAttribute[3][n]
                                    : static_cast<Real>(-1);
        Coord ppos[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
        for (int d = 0; d < GridRank && d < 3; ++d) {
          if (ParticlePosition[d] != NULL) {
            ppos[d] = ParticlePosition[d][n];
          }
        }
        chem_tbl.claim_next_pending_grid_birth(this, assigned_id, enzo::abs(ParticleType[n]),
                                               attr_bmass, ppos);
      }
    }
  }
  if (check_pending_chem) {
    chem_tbl.clear_pending_grid_births(this);
  }
  // Push only the contiguous [first_assigned, last_assigned] ID span to the device store.
  if (first_assigned >= 0) {
    MarkNewStarScanDirty();
    if (store_backed) {
      enzo::particles::RankParticleStore::instance().sync_assigned_ids_to_device(
          ParticleStoreLevel_, slice_begin + first_assigned, last_assigned - first_assigned + 1);
    }
  }
  return;
}

#define NO_DEBUG

/*
 * Assigns sequential global identifiers starting at next_id to all active
 * particles on this grid whose Identifier is INT_UNDEFINED. Host-only update
 * of ActiveParticles CPU objects.
 */
void grid::SetNewActiveParticleIndex(PINT &next_id) {
  int n;

  for (n = 0; n < NumberOfActiveParticles; n++)
    if (ActiveParticles[n]->Identifier == INT_UNDEFINED) {
      ActiveParticles[n]->Identifier = next_id++;
#ifdef DEBUG
      std::cout << "SNPI[" << MyProcessorNumber << "] " << "GridID: " << this->ID
                << " APID: " << ActiveParticles[n]->Identifier << std::endl;
#endif
    }

  return;
}
