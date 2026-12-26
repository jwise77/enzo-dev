/***********************************************************************
/
/  GRID CLASS & LEVEL HELPER (COMPUTE ROOT-GRID LW EMISSIVITY FROM RankStarTable)
/
/  PURPOSE:
/    Allocates `Emissivity0` on root grids and deposits LW emissivity directly
/    from rank-local `RankStarTable` active stars (>99% direct on-rank root
/    ancestor lookup via `RankParticleStore` `ancestor_local_idx[0]`; <1%
/    1-way `SparseExchangeNBX` scatter when a star's finest subgrid lives on a
/    different MPI rank than its covering root grid).
/
************************************************************************/

// Step 4: Exchange off-rank FLDEmissivityDepositPOD records via 1-way SparseExchangeNBX.
#ifdef USE_MPI
#include "mpi.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <unordered_map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "Star.h"
#include "RadiationSource.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"

namespace {

struct FLDEmissivityDepositPOD {
  Coord pos[3];
  double eta_erg_s;
  std::int32_t global_grid_id;
  std::int32_t pad32;
};

// Deposit a point source's Lyman-Werner luminosity eta_erg_s (proper erg s^-1) into the
// nearest-grid-point cell of g's Emissivity0 field (proper erg s^-1 cm^-3), clamping pos
// (code length units) to active grid indices. No-op if g is non-local or Emissivity0 is absent.
// Caller must ensure BaryonField on g is host-resident (kReadWrite).
void deposit_eta_into_local_grid(grid *g, const Coord pos[3], double eta_erg_s) {
  if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber || eta_erg_s <= 0.0) {
    return;
  }
  const int eta_num = g->FindBaryonFieldIndex(Emissivity0);
  if (eta_num < 0) {
    return;
  }
  // Step 2: Deposit local RankStarTable stars via root ancestor or queue remote NBX sends.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           g->ReturnTime());
  double cell_vol = 1.0;
  const int ndim = g->GetGridRank();
  for (int d = 0; d < ndim; ++d) {
    cell_vol *= static_cast<double>(g->GetCellWidthSafe(d));
  }
  cell_vol *= enzo::pow(static_cast<double>(LengthUnits), 3.0);
  if (cell_vol <= 0.0) {
    return;
  }

  int ci[3] = {0, 0, 0};
  for (int d = 0; d < ndim; ++d) {
    const int gs = g->GetGridStartIndex(d);
    const int ge = g->GetGridEndIndex(d);
    const Coord cw = g->GetCellWidthSafe(d);
    const int raw = gs + static_cast<int>((pos[d] - g->GetGridLeftEdge(d)) / cw);
    ci[d] = std::clamp(raw, gs, ge);
  }
  const int idx = (ci[2] * g->GetGridDimension(1) + ci[1]) * g->GetGridDimension(0) + ci[0];
  g->AccessBaryonField(eta_num)[idx] += static_cast<Real>(eta_erg_s / cell_vol);
}

// Compute a Star particle's time-averaged Lyman-Werner luminosity (proper erg s^-1) over
// the FLD step [time_fld, time_fld + dt_fld] (code time units), scaling photon rate lum[3]
// by bin-3 photon energy (default 12.8 eV) and remaining stellar lifetime fraction.
// time_units converts code time to seconds. Returns 0.0 if inactive, expired, or dt_fld <= 0.
double compute_star_lw_eta_erg_s(Star &cstar, Real time_units, FLOAT time_fld, Real dt_fld) {
  if (!cstar.IsActive() || dt_fld <= Real(0.0)) {
    return 0.0;
  }
  Real time_frac = Real(1.0);
  if (cstar.ReturnBirthTime() + cstar.ReturnLifetime() < time_fld + dt_fld) {
    time_frac = (cstar.ReturnBirthTime() + cstar.ReturnLifetime() - time_fld) / dt_fld;
  }
  if (time_frac <= Real(0.0)) {
    return 0.0;
  }
  int nbins = 0;
  Real energies[MAX_ENERGY_BINS] = {};
  double lum[MAX_ENERGY_BINS] = {};
  if (cstar.ComputePhotonRates(time_units, nbins, energies, lum) == FAIL || lum[3] <= 0.0) {
    return 0.0;
  }
  const Real e_lw = (energies[3] > Real(0.0)) ? energies[3] : Real(12.8);
  return lum[3] * static_cast<double>(e_lw) * static_cast<double>(erg_eV) *
         static_cast<double>(time_frac);
}

}  // namespace

// Append and zero Emissivity0 (erg s^-1 cm^-3) on this grid and, on the owning rank,
// deposit LW emissivity for ProblemType == 50 GlobalRadiationSources or (standalone
// single-grid fallback) local RankStarTable stars inside this grid. TimeFLD and dtFLD are
// in code time units; LConv converts internal source rates to photons s^-1.
// Preconditions: Appends Emissivity0 to FieldType on all ranks; host-stages kBaryons on owner.
int grid::CreateEmissivityLW(FLOAT TimeFLD, Real dtFLD) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  if (RadiativeTransfer == FALSE || RadiativeTransferFLD == FALSE) {
    return SUCCESS;
  }

  // Register Emissivity0 in FieldType on all ranks, then allocate and zero on owning rank.
  const int EtaNum = NumberOfBaryonFields;
  FieldType[NumberOfBaryonFields++] = Emissivity0;

  if (MyProcessorNumber != ProcessorNumber) {
    return SUCCESS;
  }

  int size = 1;
  double CellVolume = 1.0;
  for (int dim = 0; dim < GridRank; ++dim) {
    size *= GridDimension[dim];
    CellVolume *= CellWidth[dim][0];
  }

  // Step 2: Deposit local RankStarTable stars via root ancestor or queue remote NBX sends.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  CellVolume *= enzo::pow(LengthUnits, 3.0);

  this->EnsureBaryonSlabCapacity(NumberOfBaryonFields, size, EtaNum);
  for (int i = 0; i < size; ++i) {
    BaryonField[EtaNum][i] = Real(0.0);
  }

  // ProblemType 50: deposit GlobalRadiationSources overlapping this grid directly.
  if (ProblemType == 50) {
    const double LConv =
        static_cast<double>(TimeUnits) / std::pow(static_cast<double>(LengthUnits), 3);
    for (RadiationSourceEntry *RS =
             (GlobalRadiationSources != NULL) ? GlobalRadiationSources->NextSource : NULL;
         RS != NULL; RS = RS->NextSource) {
      if (this->PointInGrid(RS->Position) == FALSE) {
        continue;
      }
      Real TimeFraction = Real(1.0);
      if (RS->CreationTime + RS->LifeTime < TimeFLD + dtFLD) {
        TimeFraction = (RS->CreationTime + RS->LifeTime - TimeFLD) / dtFLD;
      }
      if (TimeFraction <= Real(0.0)) {
        continue;
      }
      // Select 11.2-13.6 eV LW SED bin (fallback bin 3 or LWLuminosity) and NGP cell.
      int lw_bin = -1;
      for (int ebin = 0; ebin < RS->EnergyBins; ++ebin) {
        if (RS->Energy[ebin] >= 11.2 && RS->Energy[ebin] < 13.6) {
          lw_bin = ebin;
          break;
        }
      }
      Real E_LW = Real(12.8);
      double L_LW = 0.0;
      if (lw_bin >= 0) {
        E_LW = RS->Energy[lw_bin];
        L_LW = RS->Luminosity * RS->SED[lw_bin] / LConv;
      } else if (RS->EnergyBins > 3) {
        E_LW = RS->Energy[3];
        L_LW = RS->Luminosity * RS->SED[3] / LConv;
      } else {
        L_LW = RS->LWLuminosity / LConv;
      }
      const int i = static_cast<int>((RS->Position[0] - GridLeftEdge[0]) / CellWidth[0][0]);
      const int j = static_cast<int>((RS->Position[1] - GridLeftEdge[1]) / CellWidth[1][0]);
      const int k = static_cast<int>((RS->Position[2] - GridLeftEdge[2]) / CellWidth[2][0]);
      const int index = GRIDINDEX(i, j, k);
      BaryonField[EtaNum][index] +=
          static_cast<Real>(L_LW * E_LW * erg_eV / CellVolume * TimeFraction);
    }
    return SUCCESS;
  }

  // Standalone single-grid fallback: deposit any local RankStarTable stars inside this grid.
  auto &table = enzo::particles::RankStarTable::instance();
  const int nloc = table.num_local_stars();
  for (int si = 0; si < nloc; ++si) {
    const auto &rec = table.records()[static_cast<std::size_t>(si)];
    if (!this->PointInGrid(const_cast<Coord *>(rec.pos))) {
      continue;
    }
    Star cstar;
    table.record_to_star(si, cstar);
    const double eta = compute_star_lw_eta_erg_s(cstar, TimeUnits, TimeFLD, dtFLD);
    if (eta > 0.0) {
      deposit_eta_into_local_grid(this, rec.pos, eta);
    }
  }

  return SUCCESS;
}

// Allocate/zero Emissivity0 on every level-0 root grid and deposit LW emissivity
// (proper erg s^-1 cm^-3) from all active stars and active-particle GlobalRadiationSources.
//
// Role: Root-grid source builder for the optically thin Lyman-Werner FLD solver; replaces
// O(N_root * N_star) global scans with O(1) RankParticleStore root ancestor lookups (>99%)
// plus 1-way SparseExchangeNBX scatter for cross-rank stars.
//
// Steps:
//   1. Collect root grids, allocate/zero Emissivity0 (handling ProblemType == 50 inline).
//   2. Deposit local RankStarTable stars via ancestor_local_idx[0] or queue remote NBX sends.
//   3. Deposit ActiveParticle GlobalRadiationSources into covering local or remote root grids.
//   4. Exchange off-rank FLDEmissivityDepositPOD records via SparseExchangeNBX.
//
// Preconditions: Host-stages kBaryons kReadWrite on local root grids; passes dtFLD = 0 to
// CreateEmissivityLW on initial allocation so local stars are not double-deposited before Step 2.
int PopulateRootEmissivityLW(LevelHierarchyEntry *LevelArray[], FLOAT TimeFLD, Real dtFLD) {
  if (RadiativeTransfer == FALSE || RadiativeTransferFLD == FALSE || LevelArray == nullptr ||
      LevelArray[0] == NULL) {
    return SUCCESS;
  }

  std::vector<grid *> root_grids;
  std::unordered_map<int, grid *> local_root_by_id;
  for (LevelHierarchyEntry *Temp = LevelArray[0]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
    if (Temp->GridData != nullptr) {
      root_grids.push_back(Temp->GridData);
      if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        local_root_by_id[Temp->GridData->GetGridID()] = Temp->GridData;
      }
    }
  }
  const int nroot = static_cast<int>(root_grids.size());

  // Step 1: Allocate and zero Emissivity0 on every root grid (also handles ProblemType == 50).
  for (grid *rg : root_grids) {
    const int eta_prev = rg->FindBaryonFieldIndex(Emissivity0);
    if (eta_prev < 0) {
      // ProblemType 50: deposit GlobalRadiationSources overlapping this grid directly.
      if (ProblemType == 50) {
        rg->CreateEmissivityLW(TimeFLD, dtFLD);
        continue;
      }
      // Allocate & zero Emissivity0 without double-depositing local stars before NBX scatter.
      rg->CreateEmissivityLW(TimeFLD, Real(0.0));
    } else if (rg->ReturnProcessorNumber() == MyProcessorNumber) {
      rg->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      Real *eta_buf = rg->AccessBaryonField(eta_prev);
      const int sz = rg->GetGridSize();
      for (int c = 0; c < sz; ++c) {
        eta_buf[c] = Real(0.0);
      }
      // Re-deposit ProblemType 50 sources when Emissivity0 was already allocated on rg.
      if (ProblemType == 50 && GlobalRadiationSources != NULL) {
        Real DensityU = 1, LengthU = 1, TempU = 1, TimeU = 1, VelU = 1;
        GetUnits(&DensityU, &LengthU, &TempU, &TimeU, &VelU, rg->ReturnTime());
        const double LConv = static_cast<double>(TimeU) / std::pow(static_cast<double>(LengthU), 3);
        for (RadiationSourceEntry *RS = GlobalRadiationSources->NextSource; RS != NULL;
             RS = RS->NextSource) {
          if (RS->Position == NULL || rg->PointInGrid(RS->Position) == FALSE) {
            continue;
          }
          if (RS->CreationTime >= TimeFLD + dtFLD || RS->CreationTime + RS->LifeTime <= TimeFLD) {
            continue;
          }
          Real TimeFraction = Real(1.0);
          if (dtFLD > Real(0.0)) {
            const FLOAT t0 = enzo::max(RS->CreationTime, TimeFLD);
            const FLOAT t1 =
                enzo::min(RS->CreationTime + static_cast<Coord>(RS->LifeTime), TimeFLD + dtFLD);
            TimeFraction = std::clamp(static_cast<Real>((t1 - t0) / dtFLD), Real(0.0), Real(1.0));
          }
          if (TimeFraction <= Real(0.0)) {
            continue;
          }
          // Select 11.2-13.6 eV LW SED bin (or bin 3 / LWLuminosity fallback) and deposit.
          int lw_bin = -1;
          for (int ebin = 0; ebin < RS->EnergyBins; ++ebin) {
            if (RS->Energy != NULL && RS->Energy[ebin] >= 11.2 && RS->Energy[ebin] < 13.6) {
              lw_bin = ebin;
              break;
            }
          }
          Real E_LW = Real(12.8);
          double L_LW = 0.0;
          if (lw_bin >= 0 && RS->SED != NULL) {
            E_LW = RS->Energy[lw_bin];
            L_LW = RS->Luminosity * RS->SED[lw_bin] / LConv;
          } else if (RS->EnergyBins > 3 && RS->Energy != NULL && RS->SED != NULL) {
            E_LW = RS->Energy[3];
            L_LW = RS->Luminosity * RS->SED[3] / LConv;
          } else {
            L_LW = RS->LWLuminosity / LConv;
          }
          const double eta_p50 =
              L_LW * static_cast<double>(E_LW) * erg_eV * static_cast<double>(TimeFraction);
          if (eta_p50 > 0.0) {
            deposit_eta_into_local_grid(rg, RS->Position, eta_p50);
          }
        }
      }
    }
  }
  // ProblemType 50: deposit GlobalRadiationSources overlapping this grid directly.
  if (ProblemType == 50) {
    return SUCCESS;
  }

  // Step 2: Deposit local RankStarTable stars via root ancestor or queue remote NBX sends.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           LevelArray[0]->GridData->ReturnTime());

  auto &table = enzo::particles::RankStarTable::instance();
  auto &store = enzo::particles::RankParticleStore::instance();
  const auto *store_geom = store.host_grid_geom();
  const auto &store_grids = store.local_grids();
  const int n_store_grids = store.num_local_grids();

  std::map<int, std::vector<FLDEmissivityDepositPOD>> peer_sends;
  const int nloc = table.num_local_stars();
  for (int si = 0; si < nloc; ++si) {
    const auto &rec = table.records()[static_cast<std::size_t>(si)];
    Star cstar;
    table.record_to_star(si, cstar);
    const double eta = compute_star_lw_eta_erg_s(cstar, TimeUnits, TimeFLD, dtFLD);
    if (eta <= 0.0) {
      continue;
    }

    // Fast path (>99%): O(1) rank-local root ancestor lookup via RankParticleStore!
    grid *local_root = nullptr;
    if (store.is_initialized() && store_geom != nullptr) {
      const int slot = store.find_special_slot(rec.id);
      if (slot >= 0) {
        const int s_lgi = store.host_view().local_grid_idx[slot];
        if (s_lgi >= 0 && s_lgi < n_store_grids) {
          const int anc0 = store_geom[s_lgi].ancestor_local_idx[0];
          if (anc0 >= 0 && anc0 < static_cast<int>(store_grids.size())) {
            grid *cand = store_grids[static_cast<std::size_t>(anc0)];
            if (cand != nullptr && cand->ReturnProcessorNumber() == MyProcessorNumber &&
                cand->PointInGrid(const_cast<Coord *>(rec.pos))) {
              local_root = cand;
            }
          }
        }
      }
    }
    if (local_root != nullptr) {
      deposit_eta_into_local_grid(local_root, rec.pos, eta);
      continue;
    }

    // Locate covering root grid (local or remote).
    for (int ri = 0; ri < nroot; ++ri) {
      grid *rg = root_grids[static_cast<std::size_t>(ri)];
      if (rg != nullptr && rg->PointInGrid(const_cast<Coord *>(rec.pos))) {
        const int owner = rg->ReturnProcessorNumber();
        if (owner == MyProcessorNumber) {
          deposit_eta_into_local_grid(rg, rec.pos, eta);
        } else if (owner >= 0 && owner < NumberOfProcessors) {
          FLDEmissivityDepositPOD dep{};
          dep.pos[0] = rec.pos[0];
          dep.pos[1] = rec.pos[1];
          dep.pos[2] = rec.pos[2];
          dep.eta_erg_s = eta;
          dep.global_grid_id = rg->GetGridID();
          peer_sends[owner].push_back(dep);
        }
        break;
      }
    }
  }

  // Step 3: Deposit active-particle GlobalRadiationSources into covering root grids.
  if (dtFLD > Real(0.0) && GlobalRadiationSources != NULL) {
    const double LConv =
        static_cast<double>(TimeUnits) / std::pow(static_cast<double>(LengthUnits), 3);
    for (RadiationSourceEntry *RS = GlobalRadiationSources->NextSource; RS != NULL;
         RS = RS->NextSource) {
      if (!RS->IsActiveParticle || RS->Position == NULL) {
        continue;
      }
      if (RS->CreationTime >= TimeFLD + dtFLD || RS->CreationTime + RS->LifeTime <= TimeFLD) {
        continue;
      }
      const FLOAT t0 = enzo::max(RS->CreationTime, TimeFLD);
      const FLOAT t1 =
          enzo::min(RS->CreationTime + static_cast<Coord>(RS->LifeTime), TimeFLD + dtFLD);
      const Real TimeFraction =
          std::clamp(static_cast<Real>((t1 - t0) / dtFLD), Real(0.0), Real(1.0));
      if (TimeFraction <= Real(0.0)) {
        continue;
      }
      // Select LW energy bin (11.2-13.6 eV or LWLuminosity) and compute time-weighted eta.
      int lw_bin = -1;
      for (int ebin = 0; ebin < RS->EnergyBins; ++ebin) {
        if (RS->Energy != NULL && RS->Energy[ebin] >= Real(11.2) && RS->Energy[ebin] < Real(13.6)) {
          lw_bin = ebin;
          break;
        }
      }
      Real E_LW = Real(12.8);
      double L_LW = 0.0;
      if (lw_bin >= 0 && RS->SED != NULL) {
        E_LW = RS->Energy[lw_bin];
        L_LW = static_cast<double>(RS->Luminosity) * static_cast<double>(RS->SED[lw_bin]) / LConv;
      } else if (RS->LWLuminosity > Real(0.0)) {
        L_LW = static_cast<double>(RS->LWLuminosity) / LConv;
      }
      const double eta =
          L_LW * static_cast<double>(E_LW) * erg_eV * static_cast<double>(TimeFraction);
      if (eta <= 0.0) {
        continue;
      }
      // Match source position to covering root grid and deposit locally or queue NBX send.
      for (int ri = 0; ri < nroot; ++ri) {
        grid *rg = root_grids[static_cast<std::size_t>(ri)];
        if (rg != nullptr && rg->PointInGrid(RS->Position)) {
          const int owner = rg->ReturnProcessorNumber();
          if (owner == MyProcessorNumber) {
            deposit_eta_into_local_grid(rg, RS->Position, eta);
          } else if (owner >= 0 && owner < NumberOfProcessors) {
            FLDEmissivityDepositPOD dep{};
            dep.pos[0] = RS->Position[0];
            dep.pos[1] = RS->Position[1];
            dep.pos[2] = RS->Position[2];
            dep.eta_erg_s = eta;
            dep.global_grid_id = rg->GetGridID();
            peer_sends[owner].push_back(dep);
          }
          break;
        }
      }
    }
  }

  // Step 4: Exchange off-rank FLDEmissivityDepositPOD records via 1-way SparseExchangeNBX.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBX<FLDEmissivityDepositPOD>(
        peer_sends, enzo::mpi::Tag::kFldEmissivityNbx, MPI_COMM_WORLD,
        [&](int /*src_rank*/, const FLDEmissivityDepositPOD *deps, std::size_t count) {
          for (std::size_t c = 0; c < count; ++c) {
            grid *target = nullptr;
            const auto it = local_root_by_id.find(deps[c].global_grid_id);
            if (it != local_root_by_id.end() &&
                it->second->PointInGrid(const_cast<Coord *>(deps[c].pos))) {
              target = it->second;
            } else {
              for (grid *rg : root_grids) {
                if (rg != nullptr && rg->ReturnProcessorNumber() == MyProcessorNumber &&
                    rg->PointInGrid(const_cast<Coord *>(deps[c].pos))) {
                  target = rg;
                  break;
                }
              }
            }
            if (target != nullptr) {
              deposit_eta_into_local_grid(target, deps[c].pos, deps[c].eta_erg_s);
            }
          }
        });
  }
#endif

  return SUCCESS;
}
