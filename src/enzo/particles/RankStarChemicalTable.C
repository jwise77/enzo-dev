/***********************************************************************
/
/  SPECIAL-PARTICLE RANK-LOCAL SOA CHEMICAL ABUNDANCE & METADATA TABLE
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <hdf5.h>

#include "particles/RankStarChemicalTable.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "CosmologyParameters.h"
#include "EnzoFormat.h"
#include "EnzoMpiTags.h"
#include "EnzoTraits.h"
#include "ErrorExceptions.h"
#include "TopGridData.h"
#include "global_data.h"
#include "h5utilities.h"
#include "mpi/EnzoMpi.h"
#include "particles/RankParticleStore.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"
#include "typedefs.h"

namespace enzo::particles {

namespace {

std::vector<field_type> BuildCanonicalSchemaFields(const enzo::chem::ChemicalRegistryConfig &cfg) {
  if (enzo::star::GlobalIndividualStarParams().output_chemical_tags == 0) {
    return {};
  }
  std::vector<field_type> fields;
  enzo::chem::ForEachChemicalTracerField(cfg, /*multi_metals_flag=*/2, /*for_particles=*/true,
                                         [&](field_type ft) { fields.push_back(ft); });
  return fields;
}

}  // namespace

RankStarChemicalTable &RankStarChemicalTable::instance() noexcept {
  static RankStarChemicalTable tbl;
  return tbl;
}

void RankStarChemicalTable::clear() noexcept {
  schema_initialized_ = false;
  schema_fields_.clear();
  field_to_tag_slot_.clear();
  live_store_.clear();
  deleted_store_.clear();
  std::lock_guard<std::mutex> lock(pending_mtx_);
  pending_births_.clear();
}

void RankStarChemicalTable::ensure_schema(const enzo::chem::ChemicalRegistryConfig &cfg) {
  std::vector<field_type> desired = BuildCanonicalSchemaFields(cfg);
  if (schema_initialized_ && desired == schema_fields_) {
    return;
  }

  const int old_nt = static_cast<int>(schema_fields_.size());
  const int new_nt = static_cast<int>(desired.size());
  std::unordered_map<int, int> new_map;
  for (int i = 0; i < new_nt; ++i) {
    new_map[static_cast<int>(desired[static_cast<std::size_t>(i)])] = i;
  }

  std::vector<int> old_to_new(static_cast<std::size_t>(std::max(0, old_nt)), -1);
  for (int oi = 0; oi < old_nt; ++oi) {
    const auto it = new_map.find(static_cast<int>(schema_fields_[static_cast<std::size_t>(oi)]));
    if (it != new_map.end()) {
      old_to_new[static_cast<std::size_t>(oi)] = it->second;
    }
  }

  live_store_.remap_columns(old_nt, new_nt, old_nt > 0 ? old_to_new.data() : nullptr);
  deleted_store_.remap_columns(old_nt, new_nt, old_nt > 0 ? old_to_new.data() : nullptr);
  schema_fields_ = std::move(desired);
  field_to_tag_slot_ = std::move(new_map);
  schema_initialized_ = true;
}

int RankStarChemicalTable::find_tag_slot(field_type ft) const noexcept {
  const auto it = field_to_tag_slot_.find(static_cast<int>(ft));
  return (it != field_to_tag_slot_.end()) ? it->second : -1;
}

int RankStarChemicalTable::find_element_slot(int atomic_number, bool pop3_set) const noexcept {
  const field_type ft = pop3_set ? enzo::chem::pop3_element_field(atomic_number)
                                 : enzo::chem::primary_element_field(atomic_number);
  return find_tag_slot(ft);
}

Real RankStarChemicalTable::get_element_fraction(PINT id, int atomic_number,
                                                 bool pop3_set) const noexcept {
  const int ts = find_element_slot(atomic_number, pop3_set);
  const Real *fr = find_fractions(id);
  return (ts >= 0 && fr != nullptr) ? fr[ts] : static_cast<Real>(0);
}

int RankStarChemicalTable::upsert_entry(const StarChemicalEntryHeaderPOD &hdr,
                                        const Real *fractions, int fractions_count) {
  if (hdr.id < 0 || hdr.id == INT_UNDEFINED) {
    return -1;
  }
  if (!schema_initialized_) {
    ensure_schema();
  }
  return live_store_.upsert(hdr, fractions, fractions_count, num_tags());
}

void RankStarChemicalTable::stage_pending_grid_birth(const grid *g,
                                                     const StarChemicalEntryHeaderPOD &hdr,
                                                     const std::vector<Real> &fractions,
                                                     const Coord *birth_pos) {
  if (g == nullptr) {
    return;
  }
  PendingStarBirthRecord rec{};
  rec.header = hdr;
  if (birth_pos != nullptr) {
    rec.birth_pos[0] = birth_pos[0];
    rec.birth_pos[1] = birth_pos[1];
    rec.birth_pos[2] = birth_pos[2];
    rec.has_birth_pos = true;
  }
  rec.fractions = fractions;
  std::lock_guard<std::mutex> lock(pending_mtx_);
  if (!schema_initialized_) {
    ensure_schema();
  }
  pending_births_[g].push_back(std::move(rec));
}

bool RankStarChemicalTable::has_pending_grid_births(const grid *g) const noexcept {
  if (g == nullptr) {
    return false;
  }
  std::lock_guard<std::mutex> lock(pending_mtx_);
  const auto it = pending_births_.find(g);
  return (it != pending_births_.end() && !it->second.empty());
}

bool RankStarChemicalTable::claim_next_pending_grid_birth(const grid *g, PINT assigned_id,
                                                          int expected_abs_type,
                                                          Real expected_birth_mass_msun,
                                                          const Coord *expected_pos) {
  if (g == nullptr) {
    return false;
  }
  PendingStarBirthRecord rec{};
  bool found = false;
  {
    std::lock_guard<std::mutex> lock(pending_mtx_);
    auto it = pending_births_.find(g);
    if (it == pending_births_.end() || it->second.empty()) {
      return false;
    }
    auto &dq = it->second;
    auto matches_rec = [&](const PendingStarBirthRecord &cand) noexcept -> bool {
      if (expected_abs_type > 0 && cand.header.particle_type != expected_abs_type) {
        return false;
      }
      if (expected_birth_mass_msun >= static_cast<Real>(0)) {
        const double tol = 1.0e-5 * std::max(1.0, static_cast<double>(cand.header.birth_mass_msun));
        if (std::fabs(static_cast<double>(cand.header.birth_mass_msun) -
                      static_cast<double>(expected_birth_mass_msun)) > tol) {
          return false;
        }
      }
      if (expected_pos != nullptr && cand.has_birth_pos) {
        for (int d = 0; d < 3; ++d) {
          if (std::fabs(static_cast<double>(cand.birth_pos[d] - expected_pos[d])) > 1.0e-6) {
            return false;
          }
        }
      }
      return true;
    };

    // Match front in normal FIFO order; if an earlier unindexed particle was deleted before
    // SetNewParticleIndex, drop unmatched stale front entries rather than shifting abundances.
    std::size_t match_idx = 0;
    bool any_match = false;
    for (std::size_t qi = 0; qi < dq.size(); ++qi) {
      if (matches_rec(dq[qi])) {
        match_idx = qi;
        any_match = true;
        break;
      }
    }
    if (any_match) {
      while (match_idx > 0) {
        dq.pop_front();
        --match_idx;
      }
      rec = std::move(dq.front());
      dq.pop_front();
      found = true;
    }
    if (dq.empty()) {
      pending_births_.erase(it);
    }
  }
  if (!found) {
    return false;
  }
  rec.header.id = assigned_id;
  upsert_entry(rec.header, rec.fractions.empty() ? nullptr : rec.fractions.data(),
               static_cast<int>(rec.fractions.size()));
  return true;
}

void RankStarChemicalTable::clear_pending_grid_births(const grid *g) noexcept {
  std::lock_guard<std::mutex> lock(pending_mtx_);
  if (g == nullptr) {
    pending_births_.clear();
  } else {
    pending_births_.erase(g);
  }
}

void RankStarChemicalTable::prune_missing_store_entries() {
  auto &store = RankParticleStore::instance();
  if (!store.is_initialized() || live_store_.empty()) {
    return;
  }
  live_store_.retain_if(num_tags(), [&](const StarChemicalEntryHeaderPOD &h, std::size_t) {
    return store.find_special_slot(h.id) >= 0;
  });
}

bool RankStarChemicalTable::has_active_binary_stage(PINT id) const noexcept {
  const StarChemicalEntryHeaderPOD *h = find_header(id);
  if (h == nullptr) {
    return false;
  }
  const auto stage = static_cast<enzo::star::PopIIIBinaryStage>(h->binary_stage);
  return stage == enzo::star::PopIIIBinaryStage::kBothAlive ||
         stage == enzo::star::PopIIIBinaryStage::kSecondaryAlive;
}

void RankStarChemicalTable::update_lifecycle_state(PINT id, std::int32_t new_particle_type,
                                                   std::int8_t snia_channel,
                                                   std::uint8_t pop3_flag) noexcept {
  if (StarChemicalEntryHeaderPOD *h = live_store_.find_mutable_header(id); h != nullptr) {
    h->particle_type = new_particle_type;
    h->snia_channel = snia_channel;
    h->pop3_flag = pop3_flag;
  }
}

void RankStarChemicalTable::update_binary_state(
    PINT id, std::int32_t new_particle_type, Real birth_mass_msun, Coord birth_time,
    Real metallicity, std::uint8_t binary_stage, Real secondary_birth_mass_msun,
    Real remnant_mass1_msun, Real remnant_mass2_msun, std::uint8_t primary_remnant_kind,
    std::uint8_t secondary_remnant_kind, std::uint8_t origin_individual_star,
    std::uint8_t pop3_flag) {
  if (id < 0 || id == INT_UNDEFINED) {
    return;
  }
  if (StarChemicalEntryHeaderPOD *h = live_store_.find_mutable_header(id); h != nullptr) {
    h->particle_type = new_particle_type;
    if (birth_mass_msun > static_cast<Real>(0)) {
      h->birth_mass_msun = birth_mass_msun;
    }
    h->binary_stage = binary_stage;
    h->secondary_birth_mass_msun = secondary_birth_mass_msun;
    h->remnant_mass1_msun = remnant_mass1_msun;
    h->remnant_mass2_msun = remnant_mass2_msun;
    h->primary_remnant_kind = primary_remnant_kind;
    h->secondary_remnant_kind = secondary_remnant_kind;
    h->origin_individual_star = origin_individual_star;
    if (pop3_flag != 0U) {
      h->pop3_flag = pop3_flag;
    }
    return;
  }
  if (binary_stage == 0U && !(secondary_birth_mass_msun > static_cast<Real>(0)) &&
      enzo::abs(new_particle_type) != PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
    return;
  }
  StarChemicalEntryHeaderPOD hdr{};
  hdr.id = id;
  hdr.birth_time = birth_time;
  hdr.birth_mass_msun = birth_mass_msun;
  hdr.metallicity = metallicity;
  hdr.particle_type = new_particle_type;
  hdr.snia_channel = -1;
  hdr.pop3_flag = pop3_flag;
  hdr.binary_stage = binary_stage;
  hdr.secondary_birth_mass_msun = secondary_birth_mass_msun;
  hdr.remnant_mass1_msun = remnant_mass1_msun;
  hdr.remnant_mass2_msun = remnant_mass2_msun;
  hdr.primary_remnant_kind = primary_remnant_kind;
  hdr.secondary_remnant_kind = secondary_remnant_kind;
  hdr.origin_individual_star = origin_individual_star;
  upsert_entry(hdr, nullptr, 0);
}

void RankStarChemicalTable::retire_to_deleted_ledger(PINT id, Coord death_time) {
  live_store_.retire_swap(
      id, num_tags(), &deleted_store_,
      [death_time](StarChemicalEntryHeaderPOD &dh) { dh.death_time = death_time; });
}

void RankStarChemicalTable::migrate_with_particles(
    const std::vector<std::pair<PINT, int>> &outgoing_special_to_proc,
    [[maybe_unused]] bool do_mpi_exchange) {
  // Globally symmetric gate across all MPI ranks so collective NBX exchange never deadlocks
  // when one rank owns 0 chemical/binary entries and another rank owns >= 1.
  const bool chem_active = (STARMAKE_METHOD(INDIVIDUAL_STAR) != 0) ||
                           (STARFEED_METHOD(INDIVIDUAL_STAR) != 0) ||
                           (enzo::star::GlobalPopIIINSMParams().enabled != 0) ||
                           enzo::chem::GlobalConfig().has_any_baryon_chemical_fields(MultiMetals);
  if (!chem_active) {
    return;
  }
  if (!schema_initialized_) {
    ensure_schema();
  }
  live_store_.migrate_nbx(outgoing_special_to_proc, num_tags(), enzo::mpi::Tag::kStarChemHeaderNbx,
                          do_mpi_exchange);
  prune_missing_store_entries();
}

void RankStarChemicalTable::reconcile_after_initial_partition() {
  if (!schema_initialized_ && !live_store_.empty()) {
    ensure_schema();
  }
  std::vector<StarChemicalEntryHeaderPOD> all_hdrs;
  std::vector<Real> all_fracs;
  if (!AllgatherPodAndSlab(live_store_.headers(), live_store_.slab(), num_tags(), all_hdrs,
                           all_fracs)) {
    return;
  }

  ensure_schema();
  const int nt = num_tags();
  live_store_.clear();

  auto &store = RankParticleStore::instance();
  if (!store.is_initialized()) {
    return;
  }
  for (std::size_t i = 0; i < all_hdrs.size(); ++i) {
    const StarChemicalEntryHeaderPOD &h = all_hdrs[i];
    if (store.find_special_slot(h.id) >= 0) {
      const Real *fr = (nt > 0) ? (all_fracs.data() + i * static_cast<std::size_t>(nt)) : nullptr;
      upsert_entry(h, fr, nt);
    }
  }
}

int RankStarChemicalTable::write_hdf5(const char *output_basename, const TopGridData &meta_data) {
  if (output_basename == nullptr || output_basename[0] == '\0') {
    return SUCCESS;
  }

  const std::int64_t loc_cnts[2] = {static_cast<std::int64_t>(live_store_.size()),
                                    static_cast<std::int64_t>(deleted_store_.size())};
  std::int64_t glb_cnts[2] = {loc_cnts[0], loc_cnts[1]};
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(loc_cnts, glb_cnts, 2, enzo::mpi_type<std::int64_t>(), MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  if (glb_cnts[0] <= 0 && glb_cnts[1] <= 0) {
    return SUCCESS;
  }

  if (!schema_initialized_) {
    ensure_schema();
  }
  const int nt = num_tags();

  std::vector<StarChemicalEntryHeaderPOD> root_live_h, root_del_h;
  std::vector<Real> root_live_f, root_del_f;
  GatherPodAndSlabToRoot(live_store_.headers(), &live_store_.slab(), nt, glb_cnts[0], root_live_h,
                         &root_live_f);
  GatherPodAndSlabToRoot(deleted_store_.headers(), &deleted_store_.slab(), nt, glb_cnts[1],
                         root_del_h, &root_del_f);
  deleted_store_.clear();

  int root_ok = 1;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    auto write_table_to_group =
        [&](hid_t grp_id, const std::vector<StarChemicalEntryHeaderPOD> &hdrs,
            const std::vector<Real> &fracs, bool include_death_time) -> bool {
      const std::size_t n = hdrs.size();
      std::vector<std::size_t> order(n);
      for (std::size_t i = 0; i < n; ++i) {
        order[i] = i;
      }
      std::sort(order.begin(), order.end(),
                [&](std::size_t a, std::size_t b) { return hdrs[a].id < hdrs[b].id; });

      const hsize_t hn = static_cast<hsize_t>(n);
      std::vector<PINT> col_id(n);
      std::vector<std::int32_t> col_type(n);
      std::vector<Real> col_bmass(n), col_met(n);
      std::vector<Real> col_m2(n), col_rem1(n), col_rem2(n);
      std::vector<Coord> col_btime(n), col_dtime(n);
      std::vector<std::int8_t> col_snia(n);
      std::vector<std::uint8_t> col_pop3(n);
      std::vector<std::uint8_t> col_bstage(n), col_rk1(n), col_rk2(n), col_orig(n);
      for (std::size_t i = 0; i < n; ++i) {
        const auto &h = hdrs[order[i]];
        col_id[i] = h.id;
        col_type[i] = h.particle_type;
        col_bmass[i] = h.birth_mass_msun;
        col_met[i] = h.metallicity;
        col_m2[i] = h.secondary_birth_mass_msun;
        col_rem1[i] = h.remnant_mass1_msun;
        col_rem2[i] = h.remnant_mass2_msun;
        col_btime[i] = h.birth_time;
        col_dtime[i] = h.death_time;
        col_snia[i] = h.snia_channel;
        col_pop3[i] = h.pop3_flag;
        col_bstage[i] = h.binary_stage;
        col_rk1[i] = h.primary_remnant_kind;
        col_rk2[i] = h.secondary_remnant_kind;
        col_orig[i] = h.origin_individual_star;
      }

      if (!enzo::h5::write_dataset_1d(grp_id, "particle_index", enzo::hdf5_file_type<PINT>(),
                                      enzo::hdf5_mem_type<PINT>(), hn, col_id.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "particle_type", enzo::hdf5_file_type<std::int32_t>(),
                                      enzo::hdf5_mem_type<std::int32_t>(), hn, col_type.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "birth_mass_msun", enzo::hdf5_file_type<Real>(),
                                      enzo::hdf5_mem_type<Real>(), hn, col_bmass.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "birth_time", enzo::hdf5_file_type<Coord>(),
                                      enzo::hdf5_mem_type<Coord>(), hn, col_btime.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "metallicity", enzo::hdf5_file_type<Real>(),
                                      enzo::hdf5_mem_type<Real>(), hn, col_met.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "snia_channel", H5T_STD_I8LE, H5T_NATIVE_INT8, hn,
                                      col_snia.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "pop3_flag", H5T_STD_U8LE, H5T_NATIVE_UINT8, hn,
                                      col_pop3.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "secondary_birth_mass_msun",
                                      enzo::hdf5_file_type<Real>(), enzo::hdf5_mem_type<Real>(), hn,
                                      col_m2.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "remnant_mass1_msun", enzo::hdf5_file_type<Real>(),
                                      enzo::hdf5_mem_type<Real>(), hn, col_rem1.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "remnant_mass2_msun", enzo::hdf5_file_type<Real>(),
                                      enzo::hdf5_mem_type<Real>(), hn, col_rem2.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "binary_stage", H5T_STD_U8LE, H5T_NATIVE_UINT8, hn,
                                      col_bstage.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "primary_remnant_kind", H5T_STD_U8LE,
                                      H5T_NATIVE_UINT8, hn, col_rk1.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "secondary_remnant_kind", H5T_STD_U8LE,
                                      H5T_NATIVE_UINT8, hn, col_rk2.data()) ||
          !enzo::h5::write_dataset_1d(grp_id, "origin_individual_star", H5T_STD_U8LE,
                                      H5T_NATIVE_UINT8, hn, col_orig.data())) {
        return false;
      }
      if (include_death_time &&
          !enzo::h5::write_dataset_1d(grp_id, "death_time", enzo::hdf5_file_type<Coord>(),
                                      enzo::hdf5_mem_type<Coord>(), hn, col_dtime.data())) {
        return false;
      }

      std::vector<Real> col_tag(n);
      for (int t = 0; t < nt; ++t) {
        const char *lbl =
            enzo::chem::StarAbundanceLabel(schema_fields_[static_cast<std::size_t>(t)]);
        if (lbl == nullptr) {
          continue;
        }
        for (std::size_t i = 0; i < n; ++i) {
          col_tag[i] = fracs[order[i] * static_cast<std::size_t>(nt) + static_cast<std::size_t>(t)];
        }
        if (!enzo::h5::write_dataset_1d(grp_id, lbl, enzo::hdf5_file_type<Real>(),
                                        enzo::hdf5_mem_type<Real>(), hn, col_tag.data())) {
          return false;
        }
      }
      return true;
    };

    const std::string filename = std::string(output_basename) + ".star_abundances";
    const hid_t fid = H5Fcreate(filename.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (fid < 0) {
      root_ok = 0;
    } else {
      const PINT n_live64 = static_cast<PINT>(root_live_h.size());
      const PINT n_del64 = static_cast<PINT>(root_del_h.size());
      const int n_tags32 = nt;
      const Coord cur_time = meta_data.Time;
      if (writeScalarAttribute(fid, enzo::hdf5_mem_type<PINT>(), "NumberOfStars", &n_live64) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<PINT>(), "NumberOfDeletedStars",
                               &n_del64) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<int>(), "NumberOfChemicalTags",
                               &n_tags32) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<Coord>(), "CurrentTime", &cur_time) != 0 ||
          writeStringAttribute(fid, "SNIaChannelLegend",
                               "-1=None,0=DDS,1=sCh,2=SDS,3=HeRS (Ruiter et al. 2011)") != 0) {
        root_ok = 0;
      }

      if (root_ok != 0 && !root_live_h.empty() &&
          !write_table_to_group(fid, root_live_h, root_live_f, /*include_death_time=*/false)) {
        root_ok = 0;
      }
      if (root_ok != 0 && !root_del_h.empty()) {
        const hid_t dgrp =
            H5Gcreate2(fid, "DeletedStarAbundances", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (dgrp < 0 ||
            !write_table_to_group(dgrp, root_del_h, root_del_f, /*include_death_time=*/true)) {
          root_ok = 0;
        }
        if (dgrp >= 0) {
          H5Gclose(dgrp);
        }
      }
      H5Fclose(fid);
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_ok, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif
  if (root_ok == 0) {
    ENZO_VFAIL("RankStarChemicalTable: failed writing {}.star_abundances.\n", output_basename);
  }
  return SUCCESS;
}

int RankStarChemicalTable::read_hdf5_for_restart(const char *input_basename) {
  if (input_basename == nullptr || input_basename[0] == '\0') {
    return SUCCESS;
  }
  ensure_schema();
  const int nt = num_tags();

  const std::string filename = std::string(input_basename) + ".star_abundances";
  int file_exists = 0;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::FILE *fp = std::fopen(filename.c_str(), "rb");
    if (fp != nullptr) {
      std::fclose(fp);
      file_exists = 1;
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&file_exists, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif
  if (file_exists == 0) {
    return SUCCESS;
  }

  live_store_.clear();

  int root_ok = 1;
  int total_n = 0;
  std::vector<StarChemicalEntryHeaderPOD> all_hdrs;
  std::vector<Real> all_fracs;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const hid_t fid = H5Fopen(filename.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid < 0) {
      root_ok = 0;
    } else {
      if (H5Lexists(fid, "particle_index", H5P_DEFAULT) > 0) {
        std::vector<PINT> col_id;
        std::vector<std::int32_t> col_type;
        std::vector<Real> col_bmass, col_met;
        std::vector<Coord> col_btime;
        std::vector<std::int8_t> col_snia;
        std::vector<std::uint8_t> col_pop3;
        if (!enzo::h5::read_dataset_1d(fid, "particle_index", enzo::hdf5_mem_type<PINT>(),
                                       col_id) ||
            !enzo::h5::read_dataset_1d(fid, "particle_type", enzo::hdf5_mem_type<std::int32_t>(),
                                       col_type) ||
            !enzo::h5::read_dataset_1d(fid, "birth_mass_msun", enzo::hdf5_mem_type<Real>(),
                                       col_bmass) ||
            !enzo::h5::read_dataset_1d(fid, "birth_time", enzo::hdf5_mem_type<Coord>(),
                                       col_btime) ||
            !enzo::h5::read_dataset_1d(fid, "metallicity", enzo::hdf5_mem_type<Real>(), col_met) ||
            !enzo::h5::read_dataset_1d(fid, "snia_channel", H5T_NATIVE_INT8, col_snia) ||
            !enzo::h5::read_dataset_1d(fid, "pop3_flag", H5T_NATIVE_UINT8, col_pop3)) {
          root_ok = 0;
        } else {
          const std::size_t n = col_id.size();
          if (col_type.size() != n || col_bmass.size() != n || col_btime.size() != n ||
              col_met.size() != n || col_snia.size() != n || col_pop3.size() != n) {
            root_ok = 0;
          } else {
            total_n = static_cast<int>(n);
            std::vector<Real> col_m2, col_rem1, col_rem2;
            std::vector<std::uint8_t> col_bstage, col_rk1, col_rk2, col_orig;
            auto read_opt = [&](const char *dname, hid_t mem_t, auto &vec) -> bool {
              return (H5Lexists(fid, dname, H5P_DEFAULT) > 0) &&
                     enzo::h5::read_dataset_1d(fid, dname, mem_t, vec) && vec.size() == n;
            };
            const bool has_m2 =
                read_opt("secondary_birth_mass_msun", enzo::hdf5_mem_type<Real>(), col_m2);
            const bool has_rem1 =
                read_opt("remnant_mass1_msun", enzo::hdf5_mem_type<Real>(), col_rem1);
            const bool has_rem2 =
                read_opt("remnant_mass2_msun", enzo::hdf5_mem_type<Real>(), col_rem2);
            const bool has_bstage = read_opt("binary_stage", H5T_NATIVE_UINT8, col_bstage);
            const bool has_rk1 = read_opt("primary_remnant_kind", H5T_NATIVE_UINT8, col_rk1);
            const bool has_rk2 = read_opt("secondary_remnant_kind", H5T_NATIVE_UINT8, col_rk2);
            const bool has_orig = read_opt("origin_individual_star", H5T_NATIVE_UINT8, col_orig);
            all_hdrs.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
              StarChemicalEntryHeaderPOD h{};
              h.id = col_id[i];
              h.particle_type = col_type[i];
              h.birth_mass_msun = col_bmass[i];
              h.birth_time = col_btime[i];
              h.metallicity = col_met[i];
              h.snia_channel = col_snia[i];
              h.pop3_flag = col_pop3[i];
              if (has_m2) {
                h.secondary_birth_mass_msun = col_m2[i];
              }
              if (has_rem1) {
                h.remnant_mass1_msun = col_rem1[i];
              }
              if (has_rem2) {
                h.remnant_mass2_msun = col_rem2[i];
              }
              if (has_bstage) {
                h.binary_stage = col_bstage[i];
              }
              if (has_rk1) {
                h.primary_remnant_kind = col_rk1[i];
              }
              if (has_rk2) {
                h.secondary_remnant_kind = col_rk2[i];
              }
              if (has_orig) {
                h.origin_individual_star = col_orig[i];
              }
              all_hdrs[i] = h;
            }
            if (nt > 0 && n > 0) {
              all_fracs.assign(n * static_cast<std::size_t>(nt), static_cast<Real>(0));
              std::vector<Real> col_tag;
              for (int t = 0; t < nt; ++t) {
                const char *lbl =
                    enzo::chem::StarAbundanceLabel(schema_fields_[static_cast<std::size_t>(t)]);
                if (lbl != nullptr &&
                    enzo::h5::read_dataset_1d(fid, lbl, enzo::hdf5_mem_type<Real>(), col_tag) &&
                    col_tag.size() == n) {
                  for (std::size_t i = 0; i < n; ++i) {
                    all_fracs[i * static_cast<std::size_t>(nt) + static_cast<std::size_t>(t)] =
                        col_tag[i];
                  }
                }
              }
            }
          }
        }
      }
      H5Fclose(fid);
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int hdr[2] = {root_ok, total_n};
    MPI_Bcast(hdr, 2, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
    root_ok = hdr[0];
    total_n = hdr[1];
    if (root_ok != 0 && total_n > 0) {
      const std::int64_t total_elems =
          static_cast<std::int64_t>(total_n) * static_cast<std::int64_t>(std::max(0, nt));
      if (total_elems > static_cast<std::int64_t>(std::numeric_limits<int>::max())) {
        ENZO_VFAIL(
            "RankStarChemicalTable::read_hdf5_for_restart: total fraction count ({}) exceeds "
            "32-bit MPI_Bcast limit.\n",
            total_elems);
      }
      if (MyProcessorNumber != ROOT_PROCESSOR) {
        all_hdrs.resize(static_cast<std::size_t>(total_n));
        if (nt > 0) {
          all_fracs.resize(static_cast<std::size_t>(total_elems));
        }
      }
      const MPI_Datatype mpi_hdr = enzo::mpi::contiguous_type<StarChemicalEntryHeaderPOD>();
      MPI_Bcast(all_hdrs.data(), total_n, mpi_hdr, ROOT_PROCESSOR, MPI_COMM_WORLD);
      if (nt > 0) {
        MPI_Bcast(all_fracs.data(), static_cast<int>(total_elems), enzo::mpi_type<Real>(),
                  ROOT_PROCESSOR, MPI_COMM_WORLD);
      }
    }
  }
#endif

  if (root_ok == 0) {
    ENZO_VFAIL("RankStarChemicalTable: failed reading {}.star_abundances.\n", input_basename);
  }

  auto &store = RankParticleStore::instance();
  if (!store.is_initialized()) {
    ENZO_FAIL(
        "RankStarChemicalTable::read_hdf5_for_restart requires RankParticleStore to be initialized "
        "before loading star abundances so records are filtered to rank-owned particles.\n");
  }
  for (int i = 0; i < total_n; ++i) {
    const StarChemicalEntryHeaderPOD &h = all_hdrs[static_cast<std::size_t>(i)];
    if (store.find_special_slot(h.id) >= 0) {
      const Real *fr =
          (nt > 0) ? (all_fracs.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(nt))
                   : nullptr;
      upsert_entry(h, fr, nt);
    }
  }
  return SUCCESS;
}

}  // namespace enzo::particles
