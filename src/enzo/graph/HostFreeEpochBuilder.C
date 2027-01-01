/***********************************************************************
/
/  HOST-FREE FULL-PHYSICS LEVEL EPOCH SNAPSHOT & METADATA BUILDER
/
/  PURPOSE:
/    Acquires read-only per-level VRAM cache snapshots
/    (`collect_hf_level_snapshots`), validates epoch pointer/generation
/    currency (`leaf_epoch_pointers_match`), and decomposes full-physics
/    level epoch construction (`build_full_physics_leaf_epoch`) into
/    focused per-stage binders for CFL/particles, PDF/MG, PPM/subfluxes,
/    cooling, star-filter/comoving, and UFG/SBC.
/
************************************************************************/

#include "preincludes.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "CosmologyDevice.h"
#include "CosmologyParameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
#include "EnzoTarget.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelAdjacencyCache.h"
#include "RadiativeTransferParameters.h"
#include "StarParticleData.h"
#include "StarTypeDescriptors.h"
#include "TopGridData.h"
#include "cooling/RateCoolKernels.h"
#include "cooling/RateCoolTypes.h"
#include "graph/HostFreeInternal.h"
#include "graph/PpmLevelGraphCache.h"
#include "particles/RankParticleStore.h"
#include "ppm/PpmStageHelpers.h"
#include "rk/RkTypes.h"
#include "star/IndividualStarParams.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int RadiationFieldCalculateRates(FLOAT Time);

#if defined(ENZO_GPU_GRAPHS)

namespace enzo::graph::hf_internal {

namespace {

struct WcSubfluxSlot {
  grid *parent = nullptr;
  grid *child = nullptr;  // nullptr for exterior boundary slot
  std::size_t elem_off = 0;
  std::size_t elems = 0;
  int li = 0;
  int nbf = 0;
};

struct EpochPackSlices {
  enzo::staging::Slice<PpmCopyOldDesc> copy_old{};
  enzo::staging::Slice<std::int32_t> copy_toffs{};
  enzo::staging::Slice<Coord> loga{};
  enzo::staging::Slice<Coord> logt{};
  enzo::staging::Slice<Real> mg_rhs_base{};
  enzo::staging::Slice<enzo::part_dev::AccGatherGridDescPOD> acc_g{};
  enzo::staging::Slice<enzo::ppm::PpmGraphLiveBind> ppm_perms{};
  enzo::staging::Slice<Real> cw_base{};
  enzo::staging::Slice<enzo::ppm::PpmSubgridFaceDesc> sf[3]{};
  enzo::staging::Slice<std::size_t> sfo[3]{};
  enzo::staging::Slice<enzo::pdf::ZeroSlabDesc> sf_z{};
  enzo::staging::Slice<std::size_t> sf_zo{};
  enzo::staging::Slice<enzo::pdf::ZeroSlabDesc> bf_z{};
  enzo::staging::Slice<std::size_t> bf_zo{};
  enzo::staging::Slice<enzo::pdf::FluxAddDesc> fa{};
  enzo::staging::Slice<std::int32_t> fat{};
  enzo::staging::Slice<enzo::ufg::UfgBfTask> ufg_bft{};
  enzo::staging::Slice<enzo::ufg::UfgCellTask> ufg_ct{};
  enzo::staging::Slice<enzo::cooling::RateCoolBatchItem> ci{};
  enzo::staging::Slice<enzo::cooling::CloudyGridCache> cgc{};
  enzo::staging::Slice<std::int32_t> ct{};
  enzo::staging::Slice<std::int32_t> scnt{};
  enzo::staging::Slice<enzo::pdf::ComovingGridDesc> cm{};
  enzo::staging::Slice<std::int32_t> cmt{};
};

struct EpochBuildScratch {
  FLOAT t0 = FLOAT(0.0);
  Real du0 = Real(1.0), lu0 = Real(1.0), tu0 = Real(1.0), timeu0 = Real(1.0), vu0 = Real(1.0);
  int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
  int B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1, CRNum = -1;
  int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
  int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;

  int part_lvl_beg = 0;
  int part_lvl_cnt = 0;
  int part_g_first = 0;
  int part_num_lvl_grids = 0;
  enzo::particles::RankParticleSoAView pview{};
  enzo::cfl::CflScalarParams cfl_sp{};
  std::vector<Real> h_mg_rhs_base;
  std::vector<enzo::part_dev::AccGatherGridDescPOD> h_acc_gather;

  std::vector<Real> h_cw_base;
  std::vector<WcSubfluxSlot> wc_slots;
  std::vector<enzo::ppm::PpmSubgridFaceDesc> h_sf[3];
  std::vector<std::size_t> h_sfo[3];
  std::uint64_t sf_total_elems[3] = {0u, 0u, 0u};
  bool has_subfaces = false;
  std::vector<enzo::pdf::ZeroSlabDesc> h_sf_zero;
  std::vector<std::size_t> h_sf_zero_offs;
  std::vector<enzo::pdf::ZeroSlabDesc> h_bf_zero;
  std::vector<std::size_t> h_bf_zero_offs;
  std::vector<enzo::pdf::FluxAddDesc> h_flux_add;
  std::vector<std::int32_t> h_flux_add_toffs;
  std::vector<enzo::ufg::UfgBfTask> h_ufg_bft;
  std::vector<enzo::ufg::UfgCellTask> h_ufg_ct;
  std::vector<PpmCopyOldDesc> h_copy_old;
  std::vector<std::int32_t> h_copy_toffs;

  bool use_cool = false;
  const enzo::cooling::RateCoolTableView *d_cool_tv = nullptr;
  int cool_rslot = 0;
  std::vector<enzo::cooling::RateCoolBatchItem> h_cool_items;
  std::vector<std::int32_t> h_cool_toffs;
  enzo::cooling::CloudyGridCache h_cool_gc{};

  std::vector<enzo::pdf::ComovingGridDesc> h_comov;
  std::vector<std::int32_t> h_comov_toffs;

  EpochPackSlices sl{};
};

void push_zero_slab_entry(std::vector<enzo::pdf::ZeroSlabDesc> &descs,
                          std::vector<std::size_t> &offs, void *ptr, std::size_t n_elems) {
  if (ptr == nullptr || n_elems == 0) {
    return;
  }
  const std::size_t b = n_elems * sizeof(Real);
  const bool aligned8 = ((reinterpret_cast<std::uintptr_t>(ptr) & 7u) == 0);
  const std::size_t nw = aligned8 ? (b / sizeof(std::uint64_t)) : 0;
  const std::size_t items =
      aligned8 ? ((b + sizeof(std::uint64_t) - 1) / sizeof(std::uint64_t)) : b;
  const std::size_t off = offs.back();
  descs.push_back(enzo::pdf::ZeroSlabDesc{ptr, b, off, nw});
  offs.push_back(off + items);
}

std::size_t calc_flux_slab_elems(const fluxes &f, int rank, int nbf) noexcept {
  std::size_t tot = 0;
  for (int d = 0; d < rank; ++d) {
    int fsz = 1;
    for (int j = 0; j < rank; ++j) {
      const int len =
          static_cast<int>(f.LeftFluxEndGlobalIndex[d][j] - f.LeftFluxStartGlobalIndex[d][j] + 1);
      fsz *= (len > 0) ? len : 0;
    }
    tot += 2u * static_cast<std::size_t>(nbf) * static_cast<std::size_t>(fsz);
  }
  return tot;
}

void append_wc_subface_descs(const fluxes &tmp_f, int rank, int nbf, int li,
                             const std::int64_t ggs[3],
                             std::vector<enzo::ppm::PpmSubgridFaceDesc> out_sf[3]) {
  std::size_t dim_off = 0u;
  for (int d = 0; d < rank; ++d) {
    int fsz = 1;
    for (int j = 0; j < rank; ++j) {
      const int len = static_cast<int>(tmp_f.LeftFluxEndGlobalIndex[d][j] -
                                       tmp_f.LeftFluxStartGlobalIndex[d][j] + 1);
      fsz *= (len > 0) ? len : 0;
    }
    const int idim = (d == 0) ? 1 : 0;
    const int jdim = (d == 2) ? 1 : 2;
    enzo::ppm::PpmSubgridFaceDesc fd{};
    fd.d_flux_slab = nullptr;
    fd.h_flux_slab = nullptr;
    fd.dim_offset = dim_off;
    fd.face_size = static_cast<std::size_t>(fsz);
    fd.nfields = nbf;
    fd.fistart = static_cast<int>(tmp_f.RightFluxStartGlobalIndex[d][idim] - ggs[idim]);
    fd.fiend = static_cast<int>(tmp_f.RightFluxEndGlobalIndex[d][idim] - ggs[idim]);
    fd.fjstart = static_cast<int>(tmp_f.RightFluxStartGlobalIndex[d][jdim] - ggs[jdim]);
    fd.fjend = static_cast<int>(tmp_f.RightFluxEndGlobalIndex[d][jdim] - ggs[jdim]);
    fd.lface = static_cast<int>(tmp_f.LeftFluxStartGlobalIndex[d][d] - ggs[d]);
    fd.rface = static_cast<int>(tmp_f.RightFluxStartGlobalIndex[d][d] - ggs[d] + 1);
    fd.grid_idx = li;
    fd.dim = d;
    out_sf[d].push_back(fd);
    dim_off += 2u * static_cast<std::size_t>(nbf) * static_cast<std::size_t>(fsz);
  }
}

bool prepare_hf_cfl_and_particles(FullPhysicsLevelEpoch &ep, TopGridData *MetaData,
                                  HierarchyEntry *Grids[], int ng, int level,
                                  const HfSnapshotBundle &snaps, EpochBuildScratch &sc) {
  grid *fg = Grids[0]->GridData;
  auto &pstore = enzo::particles::RankParticleStore::instance();
  if (pstore.is_initialized()) {
    const auto hv = pstore.host_view();
    sc.part_lvl_beg = hv.level_offsets[level];
    sc.part_lvl_cnt = hv.level_offsets[level + 1] - sc.part_lvl_beg;
    sc.part_g_first = pstore.level_first_grid(level);
    sc.part_num_lvl_grids = std::max(0, pstore.level_first_grid(level + 1) - sc.part_g_first);
    const bool need_dep_p = (snaps.dep.valid && snaps.dep.n_dep_particles > 0);
    if (sc.part_lvl_cnt > 0 || need_dep_p) {
      if (sc.part_lvl_cnt > 0) {
        pstore.require_level_on_device(level, enzo::target::AccessMode::kReadWrite);
        if (SelfGravity) {
          pstore.ensure_accel_capacity(/*include_pot=*/false, /*on_device=*/true);
          pstore.require_accel_level_on_device(level, enzo::target::AccessMode::kReadWrite);
        }
      }
      if (need_dep_p && snaps.dep.n_dep_particles > sc.part_lvl_cnt) {
        for (int ls = level + 1; ls < MAX_DEPTH_OF_HIERARCHY; ++ls) {
          if (hv.level_offsets[ls + 1] > hv.level_offsets[ls]) {
            pstore.require_level_on_device(ls, enzo::target::AccessMode::kReadOnly);
          }
        }
      }
      sc.pview = pstore.device_view();
      if (sc.pview.pos[0] == nullptr || sc.pview.vel[0] == nullptr || sc.pview.mass == nullptr ||
          sc.pview.type == nullptr || sc.pview.local_grid_idx == nullptr ||
          (sc.part_lvl_cnt > 0 && SelfGravity &&
           (sc.pview.acc[0] == nullptr || sc.pview.acc[1] == nullptr ||
            sc.pview.acc[2] == nullptr))) {
        ep.release();
        return false;
      }
    }
  }

  sc.t0 = fg->ReturnTime();
  if (GetUnits(&sc.du0, &sc.lu0, &sc.tu0, &sc.timeu0, &sc.vu0, sc.t0) == FAIL) {
    return false;
  }
  if (fg->IdentifyPhysicalQuantities(sc.DensNum, sc.GENum, sc.Vel1Num, sc.Vel2Num, sc.Vel3Num,
                                     sc.TENum, sc.B1Num, sc.B2Num, sc.B3Num, sc.PhiNum,
                                     sc.CRNum) == FAIL) {
    return false;
  }
  if (MultiSpecies > 1) {
    if (fg->IdentifySpeciesFields(sc.DeNum, sc.HINum, sc.HIINum, sc.HeINum, sc.HeIINum, sc.HeIIINum,
                                  sc.HMNum, sc.H2INum, sc.H2IINum, sc.DINum, sc.DIINum,
                                  sc.HDINum) == FAIL) {
      return false;
    }
  }
  int rp0 = -1, rp1 = -1, rp2 = -1;
  bool check_rpres = false;
#ifdef TRANSFER
  if (RadiationPressure && RadiativeTransfer) {
    if (fg->IdentifyRadiationPressureFields(rp0, rp1, rp2) == FAIL) {
      return false;
    }
    check_rpres = (rp0 >= 0);
  }
#endif
  auto &cfl_sp = sc.cfl_sp;
  cfl_sp.dens_f = sc.DensNum;
  cfl_sp.ge_f = sc.GENum;
  cfl_sp.v1_f = sc.Vel1Num;
  cfl_sp.v2_f = sc.Vel2Num;
  cfl_sp.v3_f = sc.Vel3Num;
  cfl_sp.te_f = sc.TENum;
  cfl_sp.de_f = sc.DeNum;
  cfl_sp.hi_f = sc.HINum;
  cfl_sp.hii_f = sc.HIINum;
  cfl_sp.hei_f = sc.HeINum;
  cfl_sp.heii_f = sc.HeIINum;
  cfl_sp.heiii_f = sc.HeIIINum;
  cfl_sp.h2i_f = sc.H2INum;
  cfl_sp.h2ii_f = sc.H2IINum;
  cfl_sp.rp0 = rp0;
  cfl_sp.rp1 = rp1;
  cfl_sp.rp2 = rp2;
  cfl_sp.max_vi = 3;
  cfl_sp.is_hd_rk = 0;
  cfl_sp.use_de = (DualEnergyFormalism != 0) ? 1 : 0;
  cfl_sp.use_h2_gamma =
      (MultiSpecies > 1 && enzo::abs(Gamma - Real(1.0)) > Real(10.0) * enzo::real_epsilon) ? 1 : 0;
  cfl_sp.have_h2_fields = (sc.DeNum >= 0 && sc.HINum >= 0 && sc.HIINum >= 0 && sc.HeINum >= 0 &&
                           sc.HeIINum >= 0 && sc.HeIIINum >= 0 && sc.H2INum >= 0 && sc.H2IINum >= 0)
                              ? 1
                              : 0;
  cfl_sp.check_rpres = check_rpres ? 1 : 0;
  cfl_sp.temp_units_v = sc.tu0;
  cfl_sp.min_sup_v = Real(0.0);
  cfl_sp.gamma_v = Gamma;
  cfl_sp.gm1_v = Gamma - Real(1.0);
  cfl_sp.gm1_rk = enzo::max(Gamma - Real(1.0), static_cast<Real>(tiny_number));
  cfl_sp.afloat = Real(1.0);
  cfl_sp.vgx = GridVelocity[0];
  cfl_sp.vgy = GridVelocity[1];
  cfl_sp.vgz = GridVelocity[2];
  cfl_sp.cfl = enzo::rk::effective_rk_cfl(MetaData->CourantSafetyNumber, false, TimeStepping);
  cfl_sp.tiny_v = static_cast<Real>(tiny_number);
  cfl_sp.huge_v = static_cast<Real>(huge_number);

  // MG unscaled RHS constants in Grids[0..ng-1] order.
  if (SelfGravity && snaps.mg.has_rhs_scales && snaps.mg.num_patches == ng) {
    sc.h_mg_rhs_base.resize(static_cast<std::size_t>(ng), Real(0.0));
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      const FLOAT gcs = g->ReturnGravitatingMassFieldCellSize();
      const int rank = g->GetGridRank();
      double inv_vol = 1.0;
      for (int d = 0; d < rank; ++d) {
        inv_vol *= static_cast<double>(g->ReturnGravitatingMassFieldDimension(d) - 1);
      }
      sc.h_mg_rhs_base[static_cast<std::size_t>(g1)] =
          static_cast<Real>(static_cast<double>(GravitationalConstant) * inv_vol *
                            static_cast<double>(gcs) * static_cast<double>(gcs));
    }
  }

  // Particle acceleration CIC gather descriptors (indexed by local_grid_idx - g_first).
  if (SelfGravity && sc.part_lvl_cnt > 0 && sc.part_num_lvl_grids > 0) {
    sc.h_acc_gather.resize(static_cast<std::size_t>(sc.part_num_lvl_grids));
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      const int rel = g->GetParticleStoreLocalGridIdx() - sc.part_g_first;
      if (rel < 0 || rel >= sc.part_num_lvl_grids) {
        return false;
      }
      g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
      auto &gd = sc.h_acc_gather[static_cast<std::size_t>(rel)];
      gd.ax_f = g->GetDeviceAccelerationField(0);
      gd.ay_f = g->GetDeviceAccelerationField(1);
      gd.az_f = g->GetDeviceAccelerationField(2);
      if (gd.ax_f == nullptr || gd.ay_f == nullptr || gd.az_f == nullptr) {
        return false;
      }
      gd.le0 = g->GetCellLeftEdge(0, 0);
      gd.le1 = g->GetCellLeftEdge(1, 0);
      gd.le2 = g->GetCellLeftEdge(2, 0);
      gd.inv_dx = FLOAT(1.0) / g->ReturnGravitatingMassFieldCellSize();
      gd.half_coef = Real(0.0);
      gd.dim0 = g->GetGridDimension(0);
      gd.dim1 = g->GetGridDimension(1);
      gd.dim2 = g->GetGridDimension(2);
      gd.rank = 3;
      gd.valid = 1;
    }
  }
  return true;
}

bool prepare_hf_ppm_and_subfluxes(FullPhysicsLevelEpoch &ep, bool is_leaf, bool wcycle_mode,
                                  HierarchyEntry *Grids[], const std::vector<int> &hydro_order,
                                  int ng, const HfSnapshotBundle &snaps,
                                  const std::vector<Real *> &flat_sf_slabs,
                                  const std::vector<int> &flat_sf_grid_idx,
                                  const std::vector<int> &flat_sf_nfields, EpochBuildScratch &sc) {
  const auto &ppm = snaps.ppm;
  sc.h_cw_base.reserve(static_cast<std::size_t>(ppm.cw_count));
  std::vector<std::size_t> sf_elem_offsets(static_cast<std::size_t>(ng), 0u);
  std::vector<std::size_t> sf_elem_counts(static_cast<std::size_t>(ng), 0u);
  std::size_t total_sf_elems = 0;

  ep.bound_baryon_slabs.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_old_baryon_slabs.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_old_accel_slabs.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_pot_slabs.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_flux_dsts.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_new.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_old.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_acc_new.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_acc_old.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_pstore_rel.clear();
  if (SelfGravity && sc.part_lvl_cnt > 0 && sc.part_num_lvl_grids > 0) {
    ep.bound_pstore_rel.resize(static_cast<std::size_t>(ng), -1);
    for (int li = 0; li < ng; ++li) {
      const int g1 = hydro_order[static_cast<std::size_t>(li)];
      ep.bound_pstore_rel[static_cast<std::size_t>(li)] =
          Grids[g1]->GridData->GetParticleStoreLocalGridIdx() - sc.part_g_first;
    }
  }

  std::vector<enzo::ppm::PpmSubgridFaceDesc> wc_rebuilt_sf[3];
  for (int li = 0; li < ng; ++li) {
    const int g1 = hydro_order[static_cast<std::size_t>(li)];
    grid *g = Grids[g1]->GridData;
    grid *par = Grids[g1]->ParentGrid->GridData;
    ep.bound_baryon_slabs[static_cast<std::size_t>(li)] = g->GetDeviceBaryonSlab();
    ep.bound_old_baryon_slabs[static_cast<std::size_t>(li)] = g->GetDeviceOldBaryonSlab();
    ep.bound_old_accel_slabs[static_cast<std::size_t>(li)] =
        SelfGravity ? g->GetDeviceOldAccelSlab() : nullptr;
    ep.bound_pot_slabs[static_cast<std::size_t>(li)] =
        SelfGravity ? g->GetDevicePotentialField() : nullptr;
    ep.bound_parent_new[static_cast<std::size_t>(li)] = par->GetDeviceBaryonSlab();
    ep.bound_parent_old[static_cast<std::size_t>(li)] = par->GetDeviceOldBaryonSlab();
    if (SelfGravity) {
      ep.bound_parent_acc_new[static_cast<std::size_t>(li)] = par->GetDeviceAccelSlab();
      ep.bound_parent_acc_old[static_cast<std::size_t>(li)] = par->GetDeviceOldAccelSlab();
    }
    for (int d = 0; d < 3; ++d) {
      const int dn = g->GetGridDimension(d);
      const Real cw = static_cast<Real>(g->GetCellWidthSafe(d));
      sc.h_cw_base.insert(sc.h_cw_base.end(), static_cast<std::size_t>(dn), cw);
    }
    if (is_leaf || wcycle_mode) {
      fluxes *bf = g->ReturnBoundaryFluxesPtr();
      if (FluxCorrection && bf != nullptr) {
        RequireFluxesOnDevice(bf, g->GetGridRank(), g->ReturnNumberOfBaryonFields(),
                              enzo::target::AccessMode::kReadWrite);
        if (bf->FluxDeviceSlab == nullptr || bf->FluxTotalElems == 0) {
          return false;
        }
        ep.bound_flux_dsts[static_cast<std::size_t>(li)] = bf->FluxDeviceSlab;
        if (is_leaf) {
          sf_elem_offsets[static_cast<std::size_t>(li)] = total_sf_elems;
          sf_elem_counts[static_cast<std::size_t>(li)] = bf->FluxTotalElems;
          total_sf_elems += enzo::target::align_up_elements(bf->FluxTotalElems, sizeof(Real));
        }
      }
    }
    if (wcycle_mode && !is_leaf) {
      const int rank = g->GetGridRank();
      const int nbf = g->ReturnNumberOfBaryonFields();
      std::int64_t ggs[3] = {0, 0, 0};
      if (ppm.subfaces_stale) {
        for (int d = 0; d < rank; ++d) {
          ggs[d] = enzo::nint<std::int64_t>((g->GetGridLeftEdge(d) - DomainLeftEdge[d]) /
                                            g->GetCellWidthSafe(d)) -
                   g->GetGridStartIndex(d);
        }
      }
      int rf[MAX_DIMENSION] = {1, 1, 1};
      for (HierarchyEntry *ch = Grids[g1]->NextGridNextLevel; ch != nullptr;
           ch = ch->NextGridThisLevel) {
        fluxes tmp_f{};
        g->ComputeRefinementFactors(ch->GridData, rf);
        ch->GridData->ReturnFluxDims(tmp_f, rf);
        const std::size_t elems = calc_flux_slab_elems(tmp_f, rank, nbf);
        if (ppm.subfaces_stale) {
          append_wc_subface_descs(tmp_f, rank, nbf, li, ggs, wc_rebuilt_sf);
        }
        sc.wc_slots.push_back(WcSubfluxSlot{g, ch->GridData, total_sf_elems, elems, li, nbf});
        total_sf_elems += enzo::target::align_up_elements(elems, sizeof(Real));
      }
      fluxes tmp_f{};
      g->ComputeRefinementFactors(g, rf);
      g->ReturnFluxDims(tmp_f, rf);
      const std::size_t elems = calc_flux_slab_elems(tmp_f, rank, nbf);
      if (ppm.subfaces_stale) {
        append_wc_subface_descs(tmp_f, rank, nbf, li, ggs, wc_rebuilt_sf);
      }
      sf_elem_offsets[static_cast<std::size_t>(li)] = total_sf_elems;
      sf_elem_counts[static_cast<std::size_t>(li)] = elems;
      sc.wc_slots.push_back(WcSubfluxSlot{g, nullptr, total_sf_elems, elems, li, nbf});
      total_sf_elems += enzo::target::align_up_elements(elems, sizeof(Real));
    }
  }
  if (static_cast<std::int32_t>(sc.h_cw_base.size()) != ppm.cw_count) {
    return false;
  }

  if ((is_leaf || wcycle_mode) && total_sf_elems > 0) {
    const std::size_t need_sf = enzo::target::align_up_bytes(total_sf_elems * sizeof(Real));
    if (ep.d_subflux_arena == nullptr || ep.subflux_arena_bytes < need_sf) {
      if (ep.d_subflux_arena != nullptr) {
        enzo::device_pool::free_device_slab(ep.d_subflux_arena, ep.subflux_arena_bytes);
        ep.d_subflux_arena = nullptr;
        ep.subflux_arena_bytes = 0;
      }
      ep.d_subflux_arena = enzo::device_pool::alloc_device_slab(need_sf);
      if (ep.d_subflux_arena == nullptr) {
        ep.invalidate_meta();
        return false;
      }
      ep.subflux_arena_bytes = need_sf;
    }
  }
  auto *d_sf_base = static_cast<Real *>(ep.d_subflux_arena);

  sc.h_sf_zero_offs.push_back(0);
  sc.h_bf_zero_offs.push_back(0);
  sc.h_flux_add_toffs.push_back(0);
  if ((is_leaf || wcycle_mode) && total_sf_elems > 0) {
    if (wcycle_mode && !is_leaf) {
      push_zero_slab_entry(sc.h_sf_zero, sc.h_sf_zero_offs, d_sf_base, total_sf_elems);
    }
    for (int li = 0; li < ng; ++li) {
      const std::size_t cnt = sf_elem_counts[static_cast<std::size_t>(li)];
      const int g1 = hydro_order[static_cast<std::size_t>(li)];
      fluxes *bf = Grids[g1]->GridData->ReturnBoundaryFluxesPtr();
      if (wcycle_mode && FluxCorrection && bf != nullptr && bf->FluxDeviceSlab != nullptr &&
          bf->FluxTotalElems > 0) {
        push_zero_slab_entry(sc.h_bf_zero, sc.h_bf_zero_offs, bf->FluxDeviceSlab,
                             bf->FluxTotalElems);
      }
      if (cnt == 0 || bf == nullptr || bf->FluxDeviceSlab == nullptr) {
        continue;
      }
      if (bf->FluxTotalElems != cnt) {
        ep.invalidate_meta();
        return false;
      }
      Real *d_src = d_sf_base + sf_elem_offsets[static_cast<std::size_t>(li)];
      Real *d_dst = bf->FluxDeviceSlab;
      if (is_leaf) {
        push_zero_slab_entry(sc.h_sf_zero, sc.h_sf_zero_offs, d_src, cnt);
      }
      sc.h_flux_add.push_back(enzo::pdf::FluxAddDesc{d_dst, d_src, static_cast<int>(cnt)});
      enzo::batch::append_tile_offset(sc.h_flux_add_toffs, static_cast<std::int64_t>(cnt), 256);
    }
  }

  for (int d = 0; d < 3; ++d) {
    sc.h_sf[d] =
        (wcycle_mode && !is_leaf && ppm.subfaces_stale) ? wc_rebuilt_sf[d] : ppm.h_subfaces[d];
    if (is_leaf) {
      for (auto &sf : sc.h_sf[d]) {
        if (sf.grid_idx < 0 || sf.grid_idx >= ng || d_sf_base == nullptr) {
          ep.invalidate_meta();
          return false;
        }
        sf.d_flux_slab = d_sf_base + sf_elem_offsets[static_cast<std::size_t>(sf.grid_idx)];
        sc.has_subfaces = true;
      }
    } else if (wcycle_mode) {
      if (sc.h_sf[d].size() != sc.wc_slots.size() || d_sf_base == nullptr) {
        ep.invalidate_meta();
        return false;
      }
      for (std::size_t k = 0; k < sc.h_sf[d].size(); ++k) {
        if (sc.h_sf[d][k].grid_idx != sc.wc_slots[k].li ||
            sc.h_sf[d][k].nfields != sc.wc_slots[k].nbf) {
          ep.invalidate_meta();
          return false;
        }
        sc.h_sf[d][k].d_flux_slab = d_sf_base + sc.wc_slots[k].elem_off;
        sc.has_subfaces = true;
      }
    } else {
      if (sc.h_sf[d].size() != flat_sf_slabs.size()) {
        ep.invalidate_meta();
        return false;
      }
      for (std::size_t k = 0; k < sc.h_sf[d].size(); ++k) {
        if (sc.h_sf[d][k].grid_idx != flat_sf_grid_idx[k] ||
            sc.h_sf[d][k].nfields != flat_sf_nfields[k] || flat_sf_slabs[k] == nullptr) {
          ep.invalidate_meta();
          return false;
        }
        sc.h_sf[d][k].d_flux_slab = flat_sf_slabs[k];
        sc.has_subfaces = true;
      }
    }
  }
  if (!is_leaf && !wcycle_mode) {
    ep.bound_subflux_slabs.assign(flat_sf_slabs.begin(), flat_sf_slabs.end());
  }
  return true;
}

bool prepare_hf_ufg_and_copy_old(FullPhysicsLevelEpoch &ep, bool is_leaf, bool wcycle_mode,
                                 HierarchyEntry *Grids[], int ng, const HfSnapshotBundle &snaps,
                                 EpochBuildScratch &sc) {
  auto *d_sf_base = static_cast<Real *>(ep.d_subflux_arena);
  if (wcycle_mode && !is_leaf) {
    if (!snaps.has_ufg || !snaps.ufg_flux.valid || !snaps.ufg_proj.valid ||
        snaps.ufg_flux.wave_t_beg.size() > 12u || d_sf_base == nullptr) {
      ep.invalidate_meta();
      return false;
    }
    const auto &ufg_flux = snaps.ufg_flux;
    std::unordered_map<const grid *, Real *> ext_flux_map;
    std::unordered_map<const grid *, std::unordered_map<const grid *, Real *>> sub_flux_map;
    ext_flux_map.reserve(static_cast<std::size_t>(ng) * 2u);
    for (const auto &sl : sc.wc_slots) {
      Real *ptr = d_sf_base + sl.elem_off;
      if (sl.child == nullptr) {
        ext_flux_map[sl.parent] = ptr;
      } else {
        sub_flux_map[sl.parent][sl.child] = ptr;
      }
    }
    sc.h_ufg_bft = ufg_flux.h_bf_tasks;
    for (std::size_t k = 0; k < sc.h_ufg_bft.size(); ++k) {
      const int pi = ufg_flux.bf_pair_idx[k];
      const grid *par = ufg_flux.pair_parents[static_cast<std::size_t>(pi)];
      auto it = ext_flux_map.find(par);
      if (it == ext_flux_map.end()) {
        ep.invalidate_meta();
        return false;
      }
      sc.h_ufg_bft[k].d_bf = it->second;
    }
    sc.h_ufg_ct = ufg_flux.h_cell_tasks;
    for (std::size_t k = 0; k < sc.h_ufg_ct.size(); ++k) {
      const int pi = ufg_flux.cell_pair_idx[k];
      grid *par = ufg_flux.pair_parents[static_cast<std::size_t>(pi)];
      const grid *ch = ufg_flux.pair_children[static_cast<std::size_t>(pi)];
      const bool is_sub = (ufg_flux.pair_is_subling[static_cast<std::size_t>(pi)] != 0u);
      if (is_sub) {
        auto it = ext_flux_map.find(par);
        if (it == ext_flux_map.end()) {
          ep.invalidate_meta();
          return false;
        }
        sc.h_ufg_ct[k].d_init = it->second;
      } else {
        auto itp = sub_flux_map.find(par);
        if (itp == sub_flux_map.end()) {
          ep.invalidate_meta();
          return false;
        }
        auto itc = itp->second.find(ch);
        if (itc == itp->second.end()) {
          ep.invalidate_meta();
          return false;
        }
        sc.h_ufg_ct[k].d_init = itc->second;
      }
      if (sc.h_ufg_ct[k].d_pot != nullptr) {
        Real *dp = par->GetDevicePotentialField();
        if (dp == nullptr) {
          ep.invalidate_meta();
          return false;
        }
        sc.h_ufg_ct[k].d_pot = dp;
      }
    }
  }

  if (!is_leaf) {
    sc.h_copy_old.reserve(static_cast<std::size_t>(ng) * (SelfGravity ? 2u : 1u));
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      const int nf = g->ReturnNumberOfBaryonFields();
      const std::size_t bstr = static_cast<std::size_t>(g->GetBaryonFieldStride());
      const std::size_t obstr = static_cast<std::size_t>(g->GetOldBaryonFieldStride());
      Real *d_b = g->GetDeviceBaryonSlab();
      Real *d_ob = g->GetDeviceOldBaryonSlab();
      if (d_b == nullptr || d_ob == nullptr || bstr == 0 || bstr != obstr) {
        ep.invalidate_meta();
        return false;
      }
      sc.h_copy_old.push_back(PpmCopyOldDesc{d_ob, d_b, static_cast<std::size_t>(nf) * bstr});
      if (SelfGravity && nf > 0) {
        const std::size_t astr = static_cast<std::size_t>(g->GetAccelFieldStride());
        const std::size_t oastr = static_cast<std::size_t>(g->GetOldAccelFieldStride());
        Real *d_a = g->GetDeviceAccelSlab();
        Real *d_oa = g->GetDeviceOldAccelSlab();
        if (d_a == nullptr || d_oa == nullptr || astr == 0 || astr != oastr) {
          ep.invalidate_meta();
          return false;
        }
        sc.h_copy_old.push_back(
            PpmCopyOldDesc{d_oa, d_a, static_cast<std::size_t>(g->GetGridRank()) * oastr});
      }
    }
    sc.h_copy_toffs = enzo::batch::build_tile_offsets(
        sc.h_copy_old.size(),
        [&](std::size_t i) -> std::int32_t {
          return static_cast<std::int32_t>(sc.h_copy_old[i].count);
        },
        4096);
  }
  return true;
}

bool prepare_hf_cooling_and_comoving(FullPhysicsLevelEpoch &ep, HierarchyEntry *Grids[], int ng,
                                     EpochBuildScratch &sc) {
  grid *fg = Grids[0]->GridData;
  if (sc.use_cool) {
    const enzo::cooling::RateCoolTableView tv_host = enzo::cooling::get_table_view(false);
    if (tv_host.cl_rank == 3) {
      sc.cool_rslot = 1;
    } else if (tv_host.cl_rank == 4) {
      sc.cool_rslot = 2;
    } else if (tv_host.cl_rank == 5) {
      sc.cool_rslot = 3;
    }
    FLOAT a_init = 1.0, dadt_init = 0.0;
    Real a_units = Real(1.0);
    if (ComovingCoordinates) {
      CosmologyComputeExpansionFactor(sc.t0, &a_init, &dadt_init);
      a_units = Real(1.0) / Real(1.0 + InitialRedshift);
    }
    if (RadiationFieldType != 0) {
      RadiationFieldCalculateRates(sc.t0);
    }
    const int addRT = (RadiativeTransfer || RadiativeTransferFLD) ? 1 : 0;
    const int rt_coupled =
        (RadiativeTransferFLD && !RadiativeTransfer) ? 0 : RadiativeTransferCoupledRateSolver;
    int kphHI = -1, gammaN = -1, kphHeI = -1, kphHeII = -1, kdissH2I_n = -1, kphHM = -1,
        kdissH2II_n = -1;
    fg->IdentifyRadiativeTransferFields(kphHI, gammaN, kphHeI, kphHeII, kdissH2I_n, kphHM,
                                        kdissH2II_n);
    int sn_c = -1, met_n = -1, met_ia = -1, met_ii = -1, mbh_c = -1, g1_c = -1, g2_c = -1;
    fg->IdentifyColourFields(sn_c, met_n, met_ia, met_ii, mbh_c, g1_c, g2_c);
    const int use_mhd_i = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
    const double hi_sh_b = static_cast<double>(RadiationData.HIAveragePhotoHeatingCrossSection) *
                           static_cast<double>(sc.lu0);
    const double hei_sh_b = static_cast<double>(RadiationData.HeIAveragePhotoHeatingCrossSection) *
                            static_cast<double>(sc.lu0);
    const double heii_sh_b =
        static_cast<double>(RadiationData.HeIIAveragePhotoHeatingCrossSection) *
        static_cast<double>(sc.lu0);
    sc.h_cool_toffs.push_back(0);
    sc.h_cool_items.reserve(static_cast<std::size_t>(ng));
    std::size_t cool_tot_act = 0;
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      int dims[3] = {g->GetGridDimension(0), g->GetGridDimension(1), g->GetGridDimension(2)};
      int st_i[3] = {g->GetGridStartIndex(0), g->GetGridStartIndex(1), g->GetGridStartIndex(2)};
      int en_i[3] = {g->GetGridEndIndex(0), g->GetGridEndIndex(1), g->GetGridEndIndex(2)};
      const Real dx_c = static_cast<Real>(g->GetCellWidthSafe(0));
      enzo::cooling::RateCoolBatchItem it{};
      it.bslab = g->GetDeviceBaryonSlab();
      it.fstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
      it.fidx.dens = sc.DensNum;
      it.fidx.te = sc.TENum;
      it.fidx.ge = sc.GENum;
      it.fidx.vel1 = sc.Vel1Num;
      it.fidx.vel2 = sc.Vel2Num;
      it.fidx.vel3 = sc.Vel3Num;
      it.fidx.de = sc.DeNum;
      it.fidx.hi = sc.HINum;
      it.fidx.hii = sc.HIINum;
      it.fidx.hei = sc.HeINum;
      it.fidx.heii = sc.HeIINum;
      it.fidx.heiii = sc.HeIIINum;
      it.fidx.hm = sc.HMNum;
      it.fidx.h2i = sc.H2INum;
      it.fidx.h2ii = sc.H2IINum;
      it.fidx.di = sc.DINum;
      it.fidx.dii = sc.DIINum;
      it.fidx.hdi = sc.HDINum;
      it.fidx.metal = met_n;
      it.fidx.sn_colour = sn_c;
      it.fidx.kphHI = kphHI;
      it.fidx.kphHeI = kphHeI;
      it.fidx.kphHeII = kphHeII;
      it.fidx.kdissH2I = kdissH2I_n;
      it.fidx.photogamma = gammaN;
      it.fidx.pe_heating = -1;
      it.params = enzo::cooling::build_rate_cool_params(
          dims, st_i, en_i, 3, Real(1.0e-6), dx_c, static_cast<Real>(a_init), a_units, sc.du0,
          sc.lu0, sc.tu0, sc.timeu0, MultiSpecies, (met_n >= 0) ? TRUE : FALSE, MetalCooling,
          H2FormationOnDust, DualEnergyFormalism, static_cast<int>(HydroMethod), use_mhd_i, addRT,
          rt_coupled, FALSE, static_cast<Real>(hi_sh_b * static_cast<double>(dx_c)),
          static_cast<Real>(hei_sh_b * static_cast<double>(dx_c)),
          static_cast<Real>(heii_sh_b * static_cast<double>(dx_c)), RadiativeCoolingModel);
      const std::size_t nact = static_cast<std::size_t>(en_i[0] - st_i[0] + 1) *
                               static_cast<std::size_t>(en_i[1] - st_i[1] + 1) *
                               static_cast<std::size_t>(en_i[2] - st_i[2] + 1);
      cool_tot_act += nact;
      enzo::batch::append_tile_offset(sc.h_cool_toffs, static_cast<std::int64_t>(nact), 128);
      sc.h_cool_items.push_back(it);
    }
    if (!sc.h_cool_items.empty()) {
      sc.h_cool_gc = enzo::cooling::rc_init_cloudy_grid_cache(tv_host, sc.h_cool_items[0].params);
    }
    const std::size_t need_cq = enzo::target::align_up_bytes(
        std::max<std::size_t>(cool_tot_act, 1u) * sizeof(enzo::cooling::StiffBatchWorkItem));
    if (ep.d_cool_queue == nullptr || ep.cool_queue_bytes < need_cq) {
      if (ep.d_cool_queue != nullptr) {
        enzo::device_pool::free_device_slab(ep.d_cool_queue, ep.cool_queue_bytes);
        ep.d_cool_queue = nullptr;
        ep.cool_queue_bytes = 0;
      }
      ep.d_cool_queue = enzo::device_pool::alloc_device_slab(need_cq);
      if (ep.d_cool_queue == nullptr) {
        ep.invalidate_meta();
        return false;
      }
      ep.cool_queue_bytes = need_cq;
    }
  }

  if (ComovingCoordinates) {
    sc.h_comov_toffs.push_back(0);
    sc.h_comov.reserve(static_cast<std::size_t>(ng));
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      const int sz = g->GetGridDimension(0) * g->GetGridDimension(1) * g->GetGridDimension(2);
      enzo::pdf::ComovingGridDesc gd{};
      gd.d_b = g->GetDeviceBaryonSlab();
      gd.d_ob = g->GetDeviceOldBaryonSlab();
      gd.fs = static_cast<std::size_t>(g->GetBaryonFieldStride());
      gd.ofs = (gd.d_ob != nullptr) ? static_cast<std::size_t>(g->GetOldBaryonFieldStride()) : 0u;
      gd.ncells = sz;
      gd.rank = 3;
      gd.dens = sc.DensNum;
      gd.te = sc.TENum;
      gd.ge = sc.GENum;
      gd.v1 = sc.Vel1Num;
      gd.v2 = sc.Vel2Num;
      gd.v3 = sc.Vel3Num;
      gd.de = sc.DeNum;
      gd.hi = sc.HINum;
      gd.hii = sc.HIINum;
      gd.hei = sc.HeINum;
      gd.heii = sc.HeIINum;
      gd.heiii = sc.HeIIINum;
      gd.h2i = sc.H2INum;
      gd.h2ii = sc.H2IINum;
      sc.h_comov.push_back(gd);
      enzo::batch::append_tile_offset(sc.h_comov_toffs, static_cast<std::int64_t>(sz), 256);
    }
  }
  return true;
}

void reserve_hf_epoch_slices(enzo::staging::StagingPack &pk, const HfSnapshotBundle &snaps,
                             EpochBuildScratch &sc) {
  auto &sl = sc.sl;
  if (!sc.h_copy_old.empty() && !sc.h_copy_toffs.empty()) {
    sl.copy_old = pk.reserve(sc.h_copy_old);
    sl.copy_toffs = pk.reserve(sc.h_copy_toffs);
  }
  if (ComovingCoordinates) {
    sl.loga = pk.reserve<Coord>(static_cast<std::size_t>(CosmologyTableNumberOfBins));
    sl.logt = pk.reserve<Coord>(static_cast<std::size_t>(CosmologyTableNumberOfBins));
  }
  if (SelfGravity && snaps.mg.valid && !snaps.mg.is_persistent && !sc.h_mg_rhs_base.empty()) {
    sl.mg_rhs_base = pk.reserve(sc.h_mg_rhs_base);
  }
  if (!sc.h_acc_gather.empty()) {
    sl.acc_g = pk.reserve(sc.h_acc_gather);
  }
  sl.ppm_perms = pk.reserve<enzo::ppm::PpmGraphLiveBind>(3);
  sl.cw_base = pk.reserve(sc.h_cw_base);
  for (int d = 0; d < 3; ++d) {
    if (!sc.h_sf[d].empty()) {
      sl.sf[d] = pk.reserve(sc.h_sf[d]);
      if (snaps.ppm.subfaces_stale) {
        sc.h_sfo[d].reserve(sc.h_sf[d].size() + 1u);
        sc.h_sfo[d].push_back(0u);
        std::size_t tot = 0u;
        for (const auto &fd : sc.h_sf[d]) {
          const std::size_t nfi = static_cast<std::size_t>(fd.fiend - fd.fistart + 1);
          const std::size_t nfj = static_cast<std::size_t>(fd.fjend - fd.fjstart + 1);
          tot += nfi * nfj;
          sc.h_sfo[d].push_back(tot);
        }
        sc.sf_total_elems[d] = static_cast<std::uint64_t>(tot);
        sl.sfo[d] = pk.reserve(sc.h_sfo[d]);
      }
    }
  }
  if (!sc.h_sf_zero.empty()) {
    sl.sf_z = pk.reserve(sc.h_sf_zero);
    sl.sf_zo = pk.reserve(sc.h_sf_zero_offs);
  }
  if (!sc.h_bf_zero.empty()) {
    sl.bf_z = pk.reserve(sc.h_bf_zero);
    sl.bf_zo = pk.reserve(sc.h_bf_zero_offs);
  }
  if (!sc.h_flux_add.empty()) {
    sl.fa = pk.reserve(sc.h_flux_add);
    sl.fat = pk.reserve(sc.h_flux_add_toffs);
  }
  if (!sc.h_ufg_bft.empty()) {
    sl.ufg_bft = pk.reserve(sc.h_ufg_bft);
  }
  if (!sc.h_ufg_ct.empty()) {
    sl.ufg_ct = pk.reserve(sc.h_ufg_ct);
  }
  if (sc.use_cool) {
    sl.ci = pk.reserve(sc.h_cool_items);
    sl.cgc = pk.reserve<enzo::cooling::CloudyGridCache>(1);
    sl.ct = pk.reserve(sc.h_cool_toffs);
    sl.scnt = pk.reserve<std::int32_t>(1);
  }
  if (!sc.h_comov.empty()) {
    sl.cm = pk.reserve(sc.h_comov);
    sl.cmt = pk.reserve(sc.h_comov_toffs);
  }
}

void bind_hf_cfl_and_particles(enzo::staging::StagingPack &pk, grid *fg,
                               const HfSnapshotBundle &snaps, const EpochBuildScratch &sc,
                               HfLeafLiveState &h_live, HfStepBind &h_bind) {
  if (ComovingCoordinates) {
    pk.copy_in(sc.sl.loga, CosmologyTableLoga,
               static_cast<std::size_t>(CosmologyTableNumberOfBins));
    pk.copy_in(sc.sl.logt, CosmologyTableLogt,
               static_cast<std::size_t>(CosmologyTableNumberOfBins));
    h_live.cosmo.d_loga = pk.device_ptr(sc.sl.loga);
    h_live.cosmo.d_logt = pk.device_ptr(sc.sl.logt);
    h_live.cosmo.num_bins = CosmologyTableNumberOfBins;
    h_live.cosmo.comoving_coordinates = 1;
    h_live.cosmo.loga_initial = CosmologyTableLogaInitial;
    h_live.cosmo.loga_final = CosmologyTableLogaFinal;
    h_live.cosmo.omega_matter = OmegaMatterNow;
    h_live.cosmo.omega_lambda = OmegaLambdaNow;
    h_live.cosmo.omega_radiation = OmegaRadiationNow;
    h_live.cosmo.hubble_now = HubbleConstantNow;
    h_live.cosmo.initial_redshift = static_cast<Real>(InitialRedshift);
    h_live.cosmo.box_size = ComovingBoxSize;
    h_live.cosmo.max_expansion_rate = MaxExpansionRate;
    h_live.initial_redshift = static_cast<Real>(InitialRedshift);
    h_live.uaye = Real(1.0) / Real(1.0 + InitialRedshift);
  }
  h_live.cool_comp_coeff = CoolData.comp;
  h_live.time_units_cgs = sc.timeu0;
  h_live.cool_f3 = CoolData.f3;
  h_live.rad_field_redshift = RadiationFieldRedshift;
  h_live.rad_field_type = RadiationFieldType;
  h_live.pop3_od_thresh = PopIIIOverDensityThreshold;
  h_live.sm_od_thresh = StarMakerOverDensityThreshold;
  h_live.has_indiv_star = (STARMAKE_METHOD(INDIVIDUAL_STAR) != 0) ? 1 : 0;
  h_live.has_pop3_or_cl =
      ((STARMAKE_METHOD(POP3_STAR) != 0) || (STARMAKE_METHOD(STAR_CLUSTER) != 0)) ? 1 : 0;
  {
    const bool indiv_div = (enzo::star::GlobalIndividualStarParams().check_velocity_div != 0);
    const bool pop3_div = (StarMakerVelDivCrit != 0);
    const bool req_div = (h_live.has_indiv_star && h_live.has_pop3_or_cl)
                             ? (indiv_div && pop3_div)
                             : (h_live.has_indiv_star ? indiv_div : pop3_div);
    h_live.star_check_div = req_div ? 1 : 0;
  }
  h_live.part_cfl_safety = ParticleCourantSafetyNumber;
  h_live.dx_part[0] = static_cast<Real>(fg->GetCellWidthSafe(0));
  h_live.dx_part[1] = static_cast<Real>(fg->GetCellWidthSafe(1));
  h_live.dx_part[2] = static_cast<Real>(fg->GetCellWidthSafe(2));
  h_live.huge_val = static_cast<Real>(huge_number);
  h_live.tiny_val = static_cast<Real>(tiny_number);

  h_bind.cfl_descs = snaps.cfl.d_descs;
  h_bind.cfl_toffs = snaps.cfl.d_toffs;
  h_bind.cfl_n_descs = snaps.cfl.n_descs;
  h_bind.cfl_total_tiles = snaps.cfl.total_tiles;
  h_bind.cfl_sp = sc.cfl_sp;

  for (int d = 0; d < 3; ++d) {
    h_bind.p_pos[d] = sc.pview.pos[d];
    h_bind.p_vel[d] = sc.pview.vel[d];
    h_bind.p_acc[d] = sc.pview.acc[d];
  }
  h_bind.p_mass = sc.pview.mass;
  h_bind.p_type = sc.pview.type;
  h_bind.p_gidx = sc.pview.local_grid_idx;
  h_bind.part_lvl_beg = static_cast<std::int32_t>(sc.part_lvl_beg);
  h_bind.part_lvl_cnt = static_cast<std::int32_t>(sc.part_lvl_cnt);
  h_bind.part_g_first = static_cast<std::int32_t>(sc.part_g_first);
  h_bind.part_num_lvl_grids = static_cast<std::int32_t>(sc.part_num_lvl_grids);
  h_bind.part_deleted_type = static_cast<std::int32_t>(enzo::particles::kDeletedParticleType);
  h_bind.part_has_acc = SelfGravity ? 1 : 0;
  h_bind.part_comov = ComovingCoordinates ? 1 : 0;
}

void bind_hf_pdf_and_mg(enzo::staging::StagingPack &pk, const HfSnapshotBundle &snaps,
                        const EpochBuildScratch &sc, HfLeafLiveState &h_live, HfStepBind &h_bind,
                        enzo::grav::MgGraphLiveBind &h_mb) {
  if (!SelfGravity) {
    return;
  }
  const auto &dep = snaps.dep;
  if (dep.valid) {
    h_bind.dep_zd = dep.d_zd;
    h_bind.dep_ztoffs = dep.d_ztoffs;
    h_bind.dep_n_zero = dep.n_zero_descs;
    h_bind.dep_zero_tiles = dep.zero_total_tiles;
    h_bind.dep_sd = dep.d_sd;
    h_bind.dep_p_begin = dep.p_begin;
    h_bind.dep_n_particles = dep.n_dep_particles;
    h_bind.dep_g_first = dep.g_first;
    h_bind.dep_num_src_grids = dep.num_src_grids;
    if (dep.d_sd != nullptr && dep.num_src_grids > 0) {
      h_live.d_dep_sd = dep.d_sd;
      h_live.n_dep_sd = dep.num_src_grids;
    }
  }
  const auto &pdf = snaps.pdf;
  if (pdf.valid) {
    h_bind.pgm1_descs = pdf.d_pgm1_descs;
    h_bind.pgm1_toffs = pdf.d_pgm1_toffs;
    h_bind.n_pgm1 = pdf.n_pgm1;
    h_bind.pgm1_tiles = pdf.pgm1_tiles;
    if (pdf.run_bary) {
      h_bind.bary_bd = pdf.d_bd;
      h_bind.bary_bt = pdf.d_bt;
      h_bind.bary_bx = pdf.d_bx;
      h_bind.n_bary = pdf.n_bd;
      h_bind.bary_tiles = pdf.bt_tiles;
    }
    if (pdf.run_ovl) {
      h_bind.ovl_ov = pdf.d_ov;
      h_bind.ovl_ot = pdf.d_ot;
      h_bind.n_ovl = pdf.n_ov;
      h_bind.ovl_tiles = pdf.ot_tiles;
    }
    if (pdf.run_comov) {
      h_bind.comov_cm = pdf.d_cm;
      h_bind.comov_ct = pdf.d_ct;
      h_bind.n_comov_sub = pdf.n_cm;
      h_bind.comov_sub_tiles = pdf.ct_tiles;
      h_bind.pdf_avg_dens = pdf.avg_dens;
    }
    h_bind.pgm2b_descs = pdf.d_pgm2b_descs;
    h_bind.pgm2b_toffs = pdf.d_pgm2b_toffs;
    h_bind.n_pgm2b = pdf.n_pgm2b;
    h_bind.pgm2b_tiles = pdf.pgm2b_tiles;
    h_bind.comf_boxes = pdf.d_comf_boxes;
    h_bind.comf_toffs = pdf.d_comf_toffs;
    h_bind.n_comf = pdf.n_comf;
    h_bind.comf_tiles = pdf.comf_tiles;
  }
  const auto &mg = snaps.mg;
  if (mg.valid) {
    h_mb.d_ctrl = mg.d_ctrl;
    h_mb.d_pot_dests = mg.d_pot_dests;
    h_mb.d_pot_overlaps = mg.d_pot_overlaps;
    h_mb.d_shell_tiles = mg.d_shell_tiles;
    h_mb.d_dest_to_patch = mg.d_dest_to_patch;
    h_mb.num_light = mg.num_light;
    h_mb.num_light_shell = mg.num_light_shell;
    h_mb.num_shell_tiles = mg.has_pot_shell ? mg.num_shell_tiles : 0;
    h_mb.skip_final_shell_copy = mg.skip_final_shell_copy ? 1 : 0;
    const bool use_stat_p = (!mg.is_persistent && mg.is_static_persistent);
    h_mb.use_persistent = mg.is_persistent ? 1 : (use_stat_p ? 2 : 0);
    h_mb.n_persist = mg.is_persistent ? mg.n_persist : (use_stat_p ? mg.num_light : 0);
    h_mb.persist_outer_launches = (mg.is_persistent || use_stat_p) ? mg.outer_launches : 1;
    h_mb.persist_skip_last_shell =
        ((mg.is_persistent || use_stat_p) && mg.skip_final_shell_copy) ? 1 : 0;
    h_mb.rhs_scale_mult = Real(1.0);
    h_live.d_mg_ctrl = mg.d_ctrl;
    if (mg.is_persistent) {
      if (!sc.h_mg_rhs_base.empty() && mg.rhs_base_c0 != Real(0.0)) {
        h_live.mg_persist_rhs_raw_c0 = sc.h_mg_rhs_base[0];
        h_live.mg_persist_rhs_base_c0 = mg.rhs_base_c0;
      }
    } else if (!sc.sl.mg_rhs_base.empty() && mg.d_rhs_c != nullptr) {
      pk.copy_in(sc.sl.mg_rhs_base, sc.h_mg_rhs_base);
      h_live.d_mg_rhs_c = mg.d_rhs_c;
      h_live.d_mg_rhs_c_base = pk.device_ptr(sc.sl.mg_rhs_base);
      h_live.n_mg_patches = mg.num_patches;
    }
  }
  const auto &grav = snaps.grav;
  if (grav.valid) {
    h_bind.grav_pg = grav.d_pg;
    h_bind.grav_pt = grav.d_pt;
    h_bind.n_grav_pg = grav.n_pg;
    h_bind.grav_pt_tiles = grav.pt_tiles;
    if (grav.do_rpres) {
      h_bind.grav_rg = grav.d_rg;
      h_bind.grav_rt = grav.d_rt;
      h_bind.n_grav_rg = grav.n_rg;
      h_bind.grav_rt_tiles = grav.rt_tiles;
    }
  }
  if (!sc.sl.acc_g.empty()) {
    pk.copy_in(sc.sl.acc_g, sc.h_acc_gather);
    h_live.d_acc_gather = pk.device_ptr(sc.sl.acc_g);
    h_live.n_acc_gather = static_cast<std::int32_t>(sc.h_acc_gather.size());
    h_bind.acc_gather = h_live.d_acc_gather;
  }
  if (snaps.sab_par.valid) {
    h_live.d_sab_ov_coefs = snaps.sab_par.d_ov_coefs;
    h_live.d_sab_err = snaps.sab_par.d_err;
    h_bind.sab_subs = snaps.sab_par.d_subs;
    h_bind.sab_metas = snaps.sab_par.d_metas;
    h_bind.sab_toffs_f = snaps.sab_par.d_toffs_f;
    h_bind.sab_err = snaps.sab_par.d_err;
    h_bind.sab_ov_coefs = snaps.sab_par.d_ov_coefs;
    h_bind.sab_count = snaps.sab_par.count;
    h_bind.sab_ntiles_f = snaps.sab_par.ntiles_f;
  }
  if (snaps.sab_sib.valid) {
    h_bind.sab_sib_blocks = snaps.sab_sib.d_blocks;
    h_bind.sab_sib_toffs = snaps.sab_sib.d_toffs;
    h_bind.sab_sib_nblk = snaps.sab_sib.nblk;
    h_bind.sab_sib_tiles = snaps.sab_sib.total_tiles;
  }
}

void bind_hf_ppm_stage(enzo::staging::StagingPack &pk, FullPhysicsLevelEpoch &ep, bool is_leaf,
                       const HfSnapshotBundle &snaps, const EpochBuildScratch &sc,
                       HfLeafLiveState &h_live, enzo::ppm::PpmGraphLiveBind &out_perm0) {
  const auto &ppm = snaps.ppm;
  for (int d = 0; d < 3; ++d) {
    ep.sl_sf[d] = sc.sl.sf[d];
    if (!sc.sl.sf[d].empty()) {
      pk.copy_in(sc.sl.sf[d], sc.h_sf[d]);
    }
    if (!sc.sl.sfo[d].empty()) {
      pk.copy_in(sc.sl.sfo[d], sc.h_sfo[d]);
    }
  }
  if (!sc.sl.copy_old.empty()) {
    pk.copy_in(sc.sl.copy_old, sc.h_copy_old);
    pk.copy_in(sc.sl.copy_toffs, sc.h_copy_toffs);
  }
  enzo::ppm::PpmGraphLiveBind h_perms[3];
  for (int ixyz = 0; ixyz < 3; ++ixyz) {
    h_perms[ixyz] = ppm.perm_binds[ixyz];
    if (!sc.sl.copy_old.empty()) {
      h_perms[ixyz].d_copy_old = pk.device_ptr(sc.sl.copy_old);
      h_perms[ixyz].d_copy_old_toffs = pk.device_ptr(sc.sl.copy_toffs);
      h_perms[ixyz].n_copy_old = static_cast<std::int32_t>(sc.h_copy_old.size());
      h_perms[ixyz].n_copy_old_tiles = sc.h_copy_toffs.back();
    } else if (is_leaf) {
      h_perms[ixyz].d_copy_old = nullptr;
      h_perms[ixyz].d_copy_old_toffs = nullptr;
      h_perms[ixyz].n_copy_old = 0;
      h_perms[ixyz].n_copy_old_tiles = 0;
    }
    for (int step = 0; step < 3; ++step) {
      const int dir = h_perms[ixyz].step_dir[step];
      if (dir >= 0 && dir < 3 && !sc.sl.sf[dir].empty()) {
        h_perms[ixyz].d_subfaces[step] = pk.device_ptr(sc.sl.sf[dir]);
        if (ppm.subfaces_stale) {
          h_perms[ixyz].d_subface_offs[step] = pk.device_ptr(sc.sl.sfo[dir]);
          h_perms[ixyz].subface_counts[step] = static_cast<std::int32_t>(sc.h_sf[dir].size());
          h_perms[ixyz].total_face_elems[step] = sc.sf_total_elems[dir];
        }
      } else if (!sc.has_subfaces || ppm.subfaces_stale) {
        h_perms[ixyz].d_subfaces[step] = nullptr;
        h_perms[ixyz].d_subface_offs[step] = nullptr;
        h_perms[ixyz].subface_counts[step] = 0;
        h_perms[ixyz].total_face_elems[step] = 0;
      }
    }
  }
  pk.copy_in(sc.sl.ppm_perms, h_perms, 3);
  pk.copy_in(sc.sl.cw_base, sc.h_cw_base);
  h_live.d_ppm_perm_binds = pk.device_ptr(sc.sl.ppm_perms);
  h_live.d_ppm_ctrl = ppm.d_ctrl;
  h_live.d_ppm_cw = ppm.d_cw;
  h_live.d_ppm_cw_base = pk.device_ptr(sc.sl.cw_base);
  h_live.n_ppm_cw = ppm.cw_count;
  out_perm0 = h_perms[0];
}

void bind_hf_cooling_stage(enzo::staging::StagingPack &pk, const FullPhysicsLevelEpoch &ep,
                           const EpochBuildScratch &sc, HfLeafLiveState &h_live,
                           enzo::cooling::HfCoolBind &h_cb) {
  if (!sc.use_cool) {
    return;
  }
  pk.copy_in(sc.sl.ci, sc.h_cool_items);
  pk.copy_in_scalar(sc.sl.cgc, sc.h_cool_gc);
  pk.copy_in(sc.sl.ct, sc.h_cool_toffs);
  pk.zero_in(sc.sl.scnt);
  h_live.d_cool_tv = sc.d_cool_tv;
  h_live.d_cool_items = pk.device_ptr(sc.sl.ci);
  h_live.d_cool_gc = pk.device_ptr(sc.sl.cgc);
  h_live.d_cool_stiff_cnt = pk.device_ptr(sc.sl.scnt);
  h_live.n_cool_items = static_cast<std::int32_t>(sc.h_cool_items.size());
  h_cb.d_tv = sc.d_cool_tv;
  h_cb.d_items = h_live.d_cool_items;
  h_cb.d_gc = h_live.d_cool_gc;
  h_cb.d_toffs = pk.device_ptr(sc.sl.ct);
  h_cb.d_queue = static_cast<enzo::cooling::StiffBatchWorkItem *>(ep.d_cool_queue);
  h_cb.d_stiff_cnt = h_live.d_cool_stiff_cnt;
  h_cb.n_items = h_live.n_cool_items;
  h_cb.ntiles = sc.h_cool_toffs.back();
}

void bind_hf_star_and_comoving_stage(enzo::staging::StagingPack &pk, FullPhysicsLevelEpoch &ep,
                                     const HfSnapshotBundle &snaps, const EpochBuildScratch &sc,
                                     HfLeafLiveState &h_live, HfStepBind &h_bind) {
  if (snaps.star_filt.valid && snaps.star_filt.ntiles > 0) {
    h_live.d_star_flags = snaps.star_filt.d_flags;
    h_live.n_star_grids = snaps.star_filt.nb;
    ep.d_star_flags = snaps.star_filt.d_flags;
    ep.n_star_grids = snaps.star_filt.nb;
    h_bind.sf_tiles = snaps.star_filt.d_tiles;
    h_bind.sf_grids = snaps.star_filt.d_grids;
    h_bind.sf_subs = snaps.star_filt.d_subs;
    h_bind.sf_flags = snaps.star_filt.d_flags;
    h_bind.sf_ntiles = snaps.star_filt.ntiles;
  }
  if (!sc.sl.cm.empty()) {
    pk.copy_in(sc.sl.cm, sc.h_comov);
    pk.copy_in(sc.sl.cmt, sc.h_comov_toffs);
    h_live.d_comov_descs = pk.device_ptr(sc.sl.cm);
    h_live.n_comov_descs = static_cast<std::int32_t>(sc.h_comov.size());
    const Real gm1 = Gamma - Real(1.0);
    h_bind.comov_descs = h_live.d_comov_descs;
    h_bind.comov_toffs = pk.device_ptr(sc.sl.cmt);
    h_bind.n_comov_descs = h_live.n_comov_descs;
    h_bind.comov_tiles = sc.h_comov_toffs.back();
    h_bind.comov_gamma = Gamma;
    h_bind.comov_tiny = static_cast<Real>(tiny_number);
    h_bind.comov_msup = Real(0.0);
    h_bind.comov_temp_units = sc.tu0;
    h_bind.comov_gterm = (enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon)
                             ? (Real(3.0) - Real(2.0) / gm1)
                             : Real(0.0);
  }
}

void bind_hf_ufg_and_sbc_stage(enzo::staging::StagingPack &pk, FullPhysicsLevelEpoch &ep,
                               bool is_leaf, bool wcycle_mode, const HfSnapshotBundle &snaps,
                               const EpochBuildScratch &sc, HfLeafLiveState &h_live,
                               HfStepBind &h_bind) {
  if (!sc.sl.sf_z.empty()) {
    pk.copy_in(sc.sl.sf_z, sc.h_sf_zero);
    pk.copy_in(sc.sl.sf_zo, sc.h_sf_zero_offs);
    h_bind.sf_zero_descs = pk.device_ptr(sc.sl.sf_z);
    h_bind.sf_zero_offs = pk.device_ptr(sc.sl.sf_zo);
    h_bind.sf_zero_nslabs = sc.h_sf_zero.size();
    h_bind.sf_zero_total = sc.h_sf_zero_offs.back();
  }
  if (!sc.sl.bf_z.empty()) {
    pk.copy_in(sc.sl.bf_z, sc.h_bf_zero);
    pk.copy_in(sc.sl.bf_zo, sc.h_bf_zero_offs);
    h_bind.bf_zero_descs = pk.device_ptr(sc.sl.bf_z);
    h_bind.bf_zero_offs = pk.device_ptr(sc.sl.bf_zo);
    h_bind.bf_zero_nslabs = sc.h_bf_zero.size();
    h_bind.bf_zero_total = sc.h_bf_zero_offs.back();
  }
  if (!sc.sl.fa.empty()) {
    pk.copy_in(sc.sl.fa, sc.h_flux_add);
    pk.copy_in(sc.sl.fat, sc.h_flux_add_toffs);
    ep.d_flux_add_descs = pk.device_ptr(sc.sl.fa);
    ep.d_flux_add_toffs = pk.device_ptr(sc.sl.fat);
    ep.n_flux_add = static_cast<std::int32_t>(sc.h_flux_add.size());
    ep.flux_add_tiles = sc.h_flux_add_toffs.back();
    h_bind.flux_add_descs = ep.d_flux_add_descs;
    h_bind.flux_add_toffs = ep.d_flux_add_toffs;
    h_bind.n_flux_add = ep.n_flux_add;
    h_bind.flux_add_tiles = ep.flux_add_tiles;
  }
  h_bind.flux_add_in_ufg = (wcycle_mode && !is_leaf) ? 1 : 0;
  if (wcycle_mode && !is_leaf && snaps.has_ufg) {
    const auto &ufg_flux = snaps.ufg_flux;
    const auto &ufg_proj = snaps.ufg_proj;
    if (!sc.sl.ufg_bft.empty()) {
      pk.copy_in(sc.sl.ufg_bft, sc.h_ufg_bft);
      h_bind.ufg_bft = pk.device_ptr(sc.sl.ufg_bft);
      h_bind.ufg_n_bf = static_cast<std::int32_t>(sc.h_ufg_bft.size());
      h_bind.ufg_bf_tiles = ufg_flux.total_bf_tiles;
    }
    if (!sc.sl.ufg_ct.empty()) {
      pk.copy_in(sc.sl.ufg_ct, sc.h_ufg_ct);
      h_bind.ufg_ct = pk.device_ptr(sc.sl.ufg_ct);
    }
    h_bind.ufg_meta = ufg_flux.d_meta;
    h_bind.ufg_bfo = ufg_flux.d_bfo;
    h_bind.ufg_co = ufg_flux.d_co;
    h_bind.ufg_n_waves = static_cast<std::int32_t>(ufg_flux.wave_t_beg.size());
    for (int w = 0; w < h_bind.ufg_n_waves && w < 12; ++w) {
      h_bind.ufg_wave_t_beg[w] = ufg_flux.wave_t_beg[static_cast<std::size_t>(w)];
      h_bind.ufg_wave_t_end[w] = ufg_flux.wave_t_end[static_cast<std::size_t>(w)];
      h_bind.ufg_wave_off_beg[w] = ufg_flux.wave_off_beg[static_cast<std::size_t>(w)];
      h_bind.ufg_wave_tiles[w] = ufg_flux.wave_tiles[static_cast<std::size_t>(w)];
    }
    h_bind.ufg_sp.dual_e = (DualEnergyFormalism == TRUE) ? 1 : 0;
    h_bind.ufg_sp.use_mhd = 0;
    h_bind.ufg_sp.rank = 3;
    h_bind.ufg_sp.dens_f = sc.DensNum;
    h_bind.ufg_sp.ge_f = sc.GENum;
    h_bind.ufg_sp.te_f = sc.TENum;
    h_bind.ufg_sp.v1_f = sc.Vel1Num;
    h_bind.ufg_sp.v2_f = sc.Vel2Num;
    h_bind.ufg_sp.v3_f = sc.Vel3Num;
    h_bind.ufg_sp.b1_f = sc.B1Num;
    h_bind.ufg_sp.b2_f = sc.B2Num;
    h_bind.ufg_sp.b3_f = sc.B3Num;
    h_bind.ufg_sp.tiny_v = static_cast<Real>(tiny_number);
    h_bind.ufg_sp.min_col = enzo::chem::passive_scalar_floor(h_bind.ufg_sp.tiny_v);
    h_bind.ufg_sp.de_eta1 = static_cast<Real>(DualEnergyFormalismEta1);
    h_bind.ufg_sp.eos_p = enzo::eos::make_params_at_time(EOSType, sc.t0);

    h_bind.ufg_proj_pairs = ufg_proj.d_pairs;
    h_bind.ufg_proj_metas = ufg_proj.d_metas;
    h_bind.ufg_proj_nbf_offs = ufg_proj.d_nbf_offs;
    h_bind.ufg_proj_cell_offs = ufg_proj.d_cell_offs;
    h_bind.ufg_proj_nb = ufg_proj.npairs;
    h_bind.ufg_proj_nbf_tiles = ufg_proj.total_nbf_tiles;
    h_bind.ufg_proj_cell_tiles = ufg_proj.total_cell_tiles;
  }
  if (snaps.sbc_par.valid) {
    h_live.d_sbc_ov_coefs = snaps.sbc_par.d_ov_coefs;
    h_live.d_sbc_err = snaps.sbc_par.d_err;
    h_bind.sbc_subs = snaps.sbc_par.d_subs;
    h_bind.sbc_metas = snaps.sbc_par.d_metas;
    h_bind.sbc_toffs = snaps.sbc_par.d_toffs;
    h_bind.sbc_toffs_f = snaps.sbc_par.d_toffs_f;
    h_bind.sbc_err = snaps.sbc_par.d_err;
    h_bind.sbc_ov_coefs = snaps.sbc_par.d_ov_coefs;
    h_bind.sbc_count = snaps.sbc_par.count;
    h_bind.sbc_ntiles_f = snaps.sbc_par.ntiles_f;
    h_bind.sbc_ntiles_de = snaps.sbc_par.any_de ? snaps.sbc_par.ntiles_de : 0;
  }
  if (snaps.sbc_sib.valid) {
    h_bind.sbc_sib_blocks = snaps.sbc_sib.d_blocks;
    h_bind.sbc_sib_toffs = snaps.sbc_sib.d_toffs;
    h_bind.sbc_sib_nblk = snaps.sbc_sib.nblk;
    h_bind.sbc_sib_tiles = snaps.sbc_sib.total_tiles;
  }
  h_bind.sbc_tiny = static_cast<Real>(tiny_number);
  h_bind.sbc_eps = static_cast<Real>(1.0e-35);
}

}  // namespace

bool collect_hf_level_snapshots(int level, int ng, HierarchyEntry *Grids[], grid *fg,
                                grid *fg_hydro, bool is_leaf, bool need_ufg, grid *first_child,
                                HfSnapshotBundle &out, int *fail_rej_slot,
                                std::uint32_t *pdf_rej_mask, SiblingGridList SiblingList[],
                                TopGridData *MetaData) {
  auto fail = [&](int slot) noexcept -> bool {
    if (fail_rej_slot != nullptr) {
      *fail_rej_slot = slot;
    }
    return false;
  };
  out = HfSnapshotBundle{};
  if (!get_cached_cfl_level(level, ng, fg, out.cfl)) {
    return fail(2);
  }
  const std::uint64_t child_ep =
      (level + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(level + 1) : 0u;
  if (!get_cached_ppm_level(level, ng, GetLevelSiblingEpoch(level), child_ep, out.ppm,
                            /*allow_stale_subfaces=*/!is_leaf)) {
    return fail(3);
  }
  if (!get_cached_sbc_parent_level(level, ng, fg, /*accel=*/false, out.sbc_par) ||
      (ng > 1 && !get_cached_sib_halo_level(level, ng, fg, /*accel=*/false, out.sbc_sib))) {
    return fail(4);
  }
  if (SelfGravity) {
    if (!get_cached_dep_part_level(level, ng, fg, out.dep, Grids)) {
      return fail(5);
    }
    if (!get_cached_pdf_levels(level, ng, fg, out.pdf, pdf_rej_mask, Grids, SiblingList,
                               MetaData)) {
      return fail(6);
    }
    const std::uint64_t mg_ep = GetLevelSiblingEpoch(level);
    if ((!get_cached_mg_level(level, ng, mg_ep, out.mg) &&
         !get_cached_persistent_mg_level(level, ng, mg_ep, out.mg)) ||
        out.mg.num_light != out.mg.num_patches) {
      return fail(7);
    }
    if (!get_cached_grav_accel_level(level, ng, fg_hydro, out.grav)) {
      return fail(8);
    }
    if (!get_cached_sbc_parent_level(level, ng, fg, /*accel=*/true, out.sab_par) ||
        (ng > 1 && !get_cached_sib_halo_level(level, ng, fg, /*accel=*/true, out.sab_sib))) {
      return fail(9);
    }
  }
  if (StarParticleCreation != 0) {
    if (!get_cached_star_filter_level(level, ng, fg, out.star_filt)) {
      return fail(10);
    }
  }
  if (need_ufg && !is_leaf) {
    if (first_child == nullptr || !get_cached_ufg_flux_level(level, first_child, out.ufg_flux) ||
        !get_cached_ufg_proj_level(level, first_child, out.ufg_proj)) {
      return fail(11);
    }
    out.has_ufg = true;
  }
  return true;
}

bool leaf_epoch_pointers_match(const FullPhysicsLevelEpoch &ep, bool is_leaf, bool wcycle_mode,
                               HierarchyEntry *Grids[], const std::vector<int> &hydro_order, int ng,
                               int level, const HfSnapshotBundle &snaps,
                               const std::vector<Real *> &flat_sf_slabs,
                               bool *only_subflux_changed_out, int *fail_rsn_out) noexcept {
  auto fail_r = [&](int r) noexcept -> bool {
    if (fail_rsn_out != nullptr) {
      *fail_rsn_out = r;
    }
    return false;
  };
  if (only_subflux_changed_out != nullptr) {
    *only_subflux_changed_out = false;
  }
  if (!ep.valid || ep.is_leaf != is_leaf || ep.wcycle_mode != wcycle_mode || ep.level != level ||
      ep.ng != ng) {
    return fail_r(0);
  }
  const std::uint64_t lg = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t pg = enzo::device_pool::level_epoch_cache_generation(level - 1);
  const std::uint64_t se = GetLevelSiblingEpoch(level);
  const std::uint64_t cse =
      (!is_leaf && level + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(level + 1) : 0u;
  auto &pstore = enzo::particles::RankParticleStore::instance();
  const enzo::ufg::FluxCorrectMeta *u_meta = snaps.has_ufg ? snaps.ufg_flux.d_meta : nullptr;
  const enzo::ufg::ProjPairDesc *u_proj = snaps.has_ufg ? snaps.ufg_proj.d_pairs : nullptr;
  if (ep.lvl_gen != lg || ep.par_gen != pg || ep.sib_ep != se || ep.child_sib_ep != cse ||
      ep.first_grid != Grids[0]->GridData ||
      ep.first_grid_id != Grids[0]->GridData->GetGridInstanceID()) {
    return fail_r(1);
  }
  if (ep.vram_evict_gen != enzo::device_pool::vram_eviction_generation()) {
    return fail_r(2);
  }
  if (ep.cfl_d_descs != snaps.cfl.d_descs || ep.dep_d_sd != snaps.dep.d_sd ||
      ep.dep_p_begin != snaps.dep.p_begin || ep.dep_n_particles != snaps.dep.n_dep_particles ||
      ep.pdf_d_pgm1 != snaps.pdf.d_pgm1_descs || ep.pdf_d_bd != snaps.pdf.d_bd ||
      ep.pdf_d_ov != snaps.pdf.d_ov || ep.pdf_d_comf != snaps.pdf.d_comf_boxes ||
      ep.mg_d_ctrl != snaps.mg.d_ctrl || ep.grav_d_pg != snaps.grav.d_pg ||
      ep.ppm_d_descs != snaps.ppm.d_descs || ep.sbc_d_subs != snaps.sbc_par.d_subs ||
      ep.sab_d_subs != snaps.sab_par.d_subs || ep.sbc_sib_d_blocks != snaps.sbc_sib.d_blocks ||
      ep.sab_sib_d_blocks != snaps.sab_sib.d_blocks || ep.sf_d_tiles != snaps.star_filt.d_tiles ||
      ep.ufg_d_meta != u_meta || ep.ufg_proj_d_pairs != u_proj) {
    return fail_r(2);
  }
  // Verify exact live RankParticleStore slice & device pointers for `level` instead of
  // invalidating on global GetHierarchySiblingEpoch()/grid_layout_epoch() bumps from finer levels.
  if (pstore.is_initialized()) {
    const auto hv = pstore.host_view();
    const int pbeg = hv.level_offsets[level];
    const int pcnt = hv.level_offsets[level + 1] - pbeg;
    const int pgf = pstore.level_first_grid(level);
    const int png = std::max(0, pstore.level_first_grid(level + 1) - pgf);
    if (ep.h_bind_template.part_lvl_beg != static_cast<std::int32_t>(pbeg) ||
        ep.h_bind_template.part_lvl_cnt != static_cast<std::int32_t>(pcnt) ||
        ep.h_bind_template.part_g_first != static_cast<std::int32_t>(pgf) ||
        ep.h_bind_template.part_num_lvl_grids != static_cast<std::int32_t>(png)) {
      return fail_r(3);
    }
    const bool need_dep_p = (snaps.dep.valid && snaps.dep.n_dep_particles > 0);
    if (pcnt > 0 || need_dep_p) {
      const auto pv = pstore.device_view();
      if (ep.h_bind_template.p_pos[0] != pv.pos[0] || ep.h_bind_template.p_pos[1] != pv.pos[1] ||
          ep.h_bind_template.p_pos[2] != pv.pos[2] || ep.h_bind_template.p_vel[0] != pv.vel[0] ||
          ep.h_bind_template.p_vel[1] != pv.vel[1] || ep.h_bind_template.p_vel[2] != pv.vel[2] ||
          ep.h_bind_template.p_mass != pv.mass || ep.h_bind_template.p_type != pv.type ||
          ep.h_bind_template.p_gidx != pv.local_grid_idx) {
        return fail_r(3);
      }
      if (pcnt > 0 && SelfGravity &&
          (ep.h_bind_template.p_acc[0] != pv.acc[0] || ep.h_bind_template.p_acc[1] != pv.acc[1] ||
           ep.h_bind_template.p_acc[2] != pv.acc[2])) {
        return fail_r(3);
      }
    }
    if (pcnt > 0 && SelfGravity && static_cast<int>(ep.bound_pstore_rel.size()) != ng) {
      return fail_r(3);
    }
  } else if (ep.h_bind_template.part_lvl_cnt != 0) {
    return fail_r(3);
  }
  if (static_cast<int>(ep.bound_baryon_slabs.size()) != ng) {
    return fail_r(5);
  }
  bool subflux_changed = false;
  if (!is_leaf && !wcycle_mode) {
    if (ep.bound_subflux_slabs.size() != flat_sf_slabs.size()) {
      return fail_r(4);
    }
    for (std::size_t i = 0; i < flat_sf_slabs.size(); ++i) {
      if (ep.bound_subflux_slabs[i] != flat_sf_slabs[i]) {
        if (only_subflux_changed_out == nullptr || snaps.ppm.subfaces_stale ||
            !ep.pack.has_value()) {
          return fail_r(4);
        }
        subflux_changed = true;
        break;
      }
    }
  }
  for (int li = 0; li < ng; ++li) {
    const int g1 = hydro_order[static_cast<std::size_t>(li)];
    grid *g = Grids[g1]->GridData;
    grid *par = (Grids[g1]->ParentGrid != nullptr) ? Grids[g1]->ParentGrid->GridData : nullptr;
    if (g == nullptr || par == nullptr) {
      return fail_r(5);
    }
    if (g->GetDeviceBaryonSlab() != ep.bound_baryon_slabs[static_cast<std::size_t>(li)]) {
      return fail_r(5);
    }
    if (!is_leaf) {
      if (g->GetDeviceOldBaryonSlab() != ep.bound_old_baryon_slabs[static_cast<std::size_t>(li)]) {
        return fail_r(5);
      }
      if (SelfGravity &&
          g->GetDeviceOldAccelSlab() != ep.bound_old_accel_slabs[static_cast<std::size_t>(li)]) {
        return fail_r(5);
      }
      if (wcycle_mode && SelfGravity &&
          g->GetDevicePotentialField() != ep.bound_pot_slabs[static_cast<std::size_t>(li)]) {
        return fail_r(5);
      }
    }
    if (is_leaf || wcycle_mode) {
      const fluxes *bf = g->ReturnBoundaryFluxesPtr();
      const Real *bf_d = (bf != nullptr) ? bf->FluxDeviceSlab : nullptr;
      if (bf_d != ep.bound_flux_dsts[static_cast<std::size_t>(li)]) {
        return fail_r(5);
      }
    }
    if (par->GetDeviceBaryonSlab() != ep.bound_parent_new[static_cast<std::size_t>(li)] ||
        par->GetDeviceOldBaryonSlab() != ep.bound_parent_old[static_cast<std::size_t>(li)]) {
      return fail_r(5);
    }
    if (SelfGravity &&
        (par->GetDeviceAccelSlab() != ep.bound_parent_acc_new[static_cast<std::size_t>(li)] ||
         (ep.bound_parent_acc_old[static_cast<std::size_t>(li)] != nullptr &&
          par->GetDeviceOldAccelSlab() != ep.bound_parent_acc_old[static_cast<std::size_t>(li)]))) {
      return fail_r(5);
    }
    if (!ep.bound_pstore_rel.empty() &&
        (g->GetParticleStoreLocalGridIdx() - ep.h_bind_template.part_g_first) !=
            ep.bound_pstore_rel[static_cast<std::size_t>(li)]) {
      return fail_r(3);
    }
  }
  if (subflux_changed && only_subflux_changed_out != nullptr) {
    *only_subflux_changed_out = true;
  }
  return true;
}

bool build_full_physics_leaf_epoch(GpuGraphBackend *be, FullPhysicsLevelEpoch &ep, bool is_leaf,
                                   bool wcycle_mode, TopGridData *MetaData, HierarchyEntry *Grids[],
                                   const std::vector<int> &hydro_order, int ng, int level,
                                   const HfSnapshotBundle &snaps,
                                   const std::vector<Real *> &flat_sf_slabs,
                                   const std::vector<int> &flat_sf_grid_idx,
                                   const std::vector<int> &flat_sf_nfields) {
  ep.invalidate_meta();

  grid *fg = Grids[0]->GridData;
  grid *fg_par = (Grids[0]->ParentGrid != nullptr) ? Grids[0]->ParentGrid->GridData : nullptr;
  if (fg == nullptr || fg_par == nullptr) {
    return false;
  }
  if (SelfGravity && snaps.mg.valid && snaps.mg.num_light != snaps.mg.num_patches) {
    return false;
  }

  EpochBuildScratch sc{};
  sc.use_cool = (MultiSpecies && RadiativeCooling && !GadgetEquilibriumCooling);
  sc.d_cool_tv = sc.use_cool ? get_cached_rate_cool_device_tv() : nullptr;
  if (sc.use_cool && sc.d_cool_tv == nullptr) {
    return false;
  }
  if (ComovingCoordinates && (CosmologyTableLoga == nullptr || CosmologyTableLogt == nullptr ||
                              CosmologyTableNumberOfBins < 2)) {
    return false;
  }

  if (!prepare_hf_cfl_and_particles(ep, MetaData, Grids, ng, level, snaps, sc) ||
      !prepare_hf_ppm_and_subfluxes(ep, is_leaf, wcycle_mode, Grids, hydro_order, ng, snaps,
                                    flat_sf_slabs, flat_sf_grid_idx, flat_sf_nfields, sc) ||
      !prepare_hf_ufg_and_copy_old(ep, is_leaf, wcycle_mode, Grids, ng, snaps, sc) ||
      !prepare_hf_cooling_and_comoving(ep, Grids, ng, sc)) {
    return false;
  }

  auto &pk = ep.pack.emplace();
  reserve_hf_epoch_slices(pk, snaps, sc);
  pk.allocate();

  HfLeafLiveState h_live{};
  HfStepBind h_bind{};
  enzo::grav::MgGraphLiveBind h_mb{};
  enzo::ppm::PpmGraphLiveBind h_perm0{};
  enzo::cooling::HfCoolBind h_cb{};

  bind_hf_cfl_and_particles(pk, fg, snaps, sc, h_live, h_bind);
  bind_hf_pdf_and_mg(pk, snaps, sc, h_live, h_bind, h_mb);
  bind_hf_ppm_stage(pk, ep, is_leaf, snaps, sc, h_live, h_perm0);
  bind_hf_cooling_stage(pk, ep, sc, h_live, h_cb);
  bind_hf_star_and_comoving_stage(pk, ep, snaps, sc, h_live, h_bind);
  bind_hf_ufg_and_sbc_stage(pk, ep, is_leaf, wcycle_mode, snaps, sc, h_live, h_bind);

  if (!be->memcpy_h2d_async(pk.device_base(), pk.host_base(), pk.total_bytes())) {
    pk.upload(0, enzo::target::FieldGroupIndex::kCount);
  }

  SharedHfGraphKey gkey{};
  gkey.cool_rslot = sc.cool_rslot;
  gkey.riemann_solver = snaps.ppm.riemann_solver;
  gkey.mg_outer_launches = (SelfGravity && snaps.mg.valid) ? snaps.mg.outer_launches : 0;
  gkey.mg_use_persistent = (SelfGravity && snaps.mg.valid && snaps.mg.is_persistent);
  gkey.mg_use_static_persistent =
      (SelfGravity && snaps.mg.valid && !snaps.mg.is_persistent && snaps.mg.is_static_persistent);
  gkey.mg_all_persistent = (gkey.mg_use_persistent || gkey.mg_use_static_persistent);
  gkey.mg_persist_teams = gkey.mg_use_persistent ? snaps.mg.n_persist : 0;
  int mg_st_bkt = 0;
  if (gkey.mg_use_static_persistent && snaps.mg.num_light > 0) {
    const int sm_cap =
        std::min(64, std::max(1, enzo::device_pool::query_device_multiprocessor_count()));
    mg_st_bkt = 16;
    while (mg_st_bkt < snaps.mg.num_light && mg_st_bkt < sm_cap) {
      mg_st_bkt <<= 1;
    }
    if (mg_st_bkt > sm_cap) {
      mg_st_bkt = sm_cap;
    }
  }
  gkey.mg_static_teams = mg_st_bkt;
  int mg_bkt = 32;
  if (SelfGravity && snaps.mg.valid && !snaps.mg.is_persistent && !snaps.mg.is_static_persistent) {
    while (mg_bkt < snaps.mg.num_light && mg_bkt < 1024) {
      mg_bkt <<= 1;
    }
    if (mg_bkt < snaps.mg.num_light) {
      mg_bkt = snaps.mg.num_light;
    }
  }
  gkey.mg_bucket_patches = mg_bkt;
  gkey.mg_use_nowf =
      (!SelfGravity || !snaps.mg.valid)
          ? true
          : (snaps.mg.is_persistent ? !snaps.mg.allow_wavefront
                                    : (snaps.mg.max_patch_size < enzo::grav::kMgWavefrontMinCells));
  gkey.self_grav = (SelfGravity != 0 && snaps.mg.valid);
  gkey.use_cool = sc.use_cool;
  gkey.use_star_filt = (StarParticleCreation != 0);
  gkey.use_comov = (ComovingCoordinates != 0);
  gkey.ppm_colors = (snaps.ppm.max_ncolors > 0);
  gkey.ppm_de = snaps.ppm.dual_energy;
  gkey.ppm_fb = snaps.ppm.do_fb;

  auto &pstore = enzo::particles::RankParticleStore::instance();
  ep.h_live_template = h_live;
  ep.h_bind_template = h_bind;
  ep.h_mg_bind_template = h_mb;
  ep.h_ppm_bind_template = h_perm0;
  ep.h_cool_bind_template = h_cb;
  ep.graph_key = gkey;
  ep.valid = true;
  ep.is_leaf = is_leaf;
  ep.wcycle_mode = wcycle_mode;
  ep.level = level;
  ep.ng = ng;
  ep.lvl_gen = enzo::device_pool::level_epoch_cache_generation(level);
  ep.par_gen = enzo::device_pool::level_epoch_cache_generation(level - 1);
  ep.sib_ep = GetLevelSiblingEpoch(level);
  ep.child_sib_ep =
      (!is_leaf && level + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(level + 1) : 0u;
  ep.part_hier_ep = GetHierarchySiblingEpoch();
  ep.part_layout_ep = pstore.is_initialized() ? pstore.grid_layout_epoch() : 0u;
  ep.vram_evict_gen = enzo::device_pool::vram_eviction_generation();
  ep.first_grid = fg;
  ep.first_grid_id = fg->GetGridInstanceID();
  ep.cfl_d_descs = snaps.cfl.d_descs;
  ep.dep_d_sd = snaps.dep.d_sd;
  ep.dep_p_begin = snaps.dep.p_begin;
  ep.dep_n_particles = snaps.dep.n_dep_particles;
  ep.pdf_d_pgm1 = snaps.pdf.d_pgm1_descs;
  ep.pdf_d_bd = snaps.pdf.d_bd;
  ep.pdf_d_ov = snaps.pdf.d_ov;
  ep.pdf_d_comf = snaps.pdf.d_comf_boxes;
  ep.mg_d_ctrl = snaps.mg.d_ctrl;
  ep.grav_d_pg = snaps.grav.d_pg;
  ep.ppm_d_descs = snaps.ppm.d_descs;
  ep.sbc_d_subs = snaps.sbc_par.d_subs;
  ep.sab_d_subs = snaps.sab_par.d_subs;
  ep.sbc_sib_d_blocks = snaps.sbc_sib.d_blocks;
  ep.sab_sib_d_blocks = snaps.sab_sib.d_blocks;
  ep.sf_d_tiles = snaps.star_filt.d_tiles;
  ep.ufg_d_meta = snaps.has_ufg ? snaps.ufg_flux.d_meta : nullptr;
  ep.ufg_proj_d_pairs = snaps.has_ufg ? snaps.ufg_proj.d_pairs : nullptr;
  return true;
}

}  // namespace enzo::graph::hf_internal

#endif  // ENZO_GPU_GRAPHS
