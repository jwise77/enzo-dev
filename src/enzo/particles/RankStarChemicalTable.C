/***********************************************************************
/
/  STAR-ONLY RANK-LOCAL SOA CHEMICAL ABUNDANCE & METADATA TABLE
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <hdf5.h>

#include "particles/RankStarChemicalTable.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "EnzoFormat.h"
#include "EnzoMpiTags.h"
#include "EnzoTraits.h"
#include "ErrorExceptions.h"
#include "h5utilities.h"
#include "typedefs.h"
#include "global_data.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/RankParticleStore.h"
#include "star/PopIIINSMPhysics.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

namespace enzo::particles {

namespace {

int Write1dDataset(hid_t loc_id, const char *name, hid_t file_type, hid_t mem_type, hsize_t count,
                   const void *data) {
  const hid_t dspace = H5Screate_simple(1, &count, nullptr);
  if (dspace < 0) {
    return FAIL;
  }
  const hid_t dset =
      H5Dcreate2(loc_id, name, file_type, dspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (dset < 0) {
    H5Sclose(dspace);
    return FAIL;
  }
  const herr_t st = (count > 0 && data != nullptr)
                        ? H5Dwrite(dset, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data)
                        : static_cast<herr_t>(0);
  H5Dclose(dset);
  H5Sclose(dspace);
  return (st < 0) ? FAIL : SUCCESS;
}

template <typename T>
bool Read1dDataset(hid_t loc_id, const char *name, hid_t mem_type, std::vector<T> &out) {
  if (H5Lexists(loc_id, name, H5P_DEFAULT) <= 0) {
    return false;
  }
  const hid_t dset = H5Dopen2(loc_id, name, H5P_DEFAULT);
  if (dset < 0) {
    return false;
  }
  const hid_t dspace = H5Dget_space(dset);
  const hssize_t npts = (dspace >= 0) ? H5Sget_simple_extent_npoints(dspace) : -1;
  if (dspace >= 0) {
    H5Sclose(dspace);
  }
  if (npts < 0) {
    H5Dclose(dset);
    return false;
  }
  out.resize(static_cast<std::size_t>(npts));
  herr_t st = 0;
  if (npts > 0) {
    st = H5Dread(dset, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
  }
  H5Dclose(dset);
  return st >= 0;
}

std::vector<field_type> BuildCanonicalSchemaFields(const enzo::chem::ChemicalRegistryConfig &cfg) {
  std::vector<field_type> fields;
  auto push_unique = [&](field_type ft) {
    if (ft != FieldUndefined && std::find(fields.begin(), fields.end(), ft) == fields.end()) {
      fields.push_back(ft);
    }
  };

  // 1. Primary tracked elements (including H and He when requested in atomic_numbers).
  for (int z : cfg.atomic_numbers) {
    if (z >= 1 && z <= enzo::chem::kMaxAtomicNumber) {
      push_unique(enzo::chem::primary_element_field(z));
    }
  }
  // Ensure H, C, Fe are available for Chiaki+2017 Pop III progenitor tagging when Pop III is active.
  if (cfg.pop3_formation != 0) {
    push_unique(enzo::chem::primary_element_field(1));
    push_unique(enzo::chem::primary_element_field(6));
    push_unique(enzo::chem::primary_element_field(26));
  }

  // 2. Optional Pop III separate element tags (Z >= 3).
  if (cfg.pop3_separate_yields != 0) {
    for (int z : cfg.atomic_numbers) {
      if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
        push_unique(enzo::chem::pop3_element_field(z));
      }
    }
  }

  // 3. Optional nucleosynthetic source-channel tags.
  if (cfg.track_agb_metal_density != 0) {
    push_unique(MetalAGBDensity);
  }
  if (cfg.pop3_formation != 0 && cfg.follow_stellar_yields != 0) {
    push_unique(MetalPopIIIDensity);
    push_unique(MetalPISNeDensity);
  }
  if (cfg.track_wind_density != 0) {
    push_unique(MetalWindIntermediateDensity);
    push_unique(MetalWindMassiveDensity);
  }
  if (cfg.track_sn_metal_density != 0) {
    push_unique(MetalSNIaDensity);
    if (cfg.snia_model == 2) {
      push_unique(MetalSNIaSChDensity);
      push_unique(MetalSNIaSDSDensity);
      push_unique(MetalSNIaHeRSDensity);
    }
    push_unique(MetalSNIIDensity);
  }
  if (cfg.rprocess_model != 0 || enzo::star::GlobalPopIIINSMParams().enabled != 0) {
    push_unique(MetalRProcessDensity);
  }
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
  headers_.clear();
  fractions_.clear();
  id_to_slot_.clear();
  deleted_headers_.clear();
  deleted_fractions_.clear();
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

  auto remap_slab = [&](std::size_t count, std::vector<Real> &slab) {
    if (count == 0) {
      slab.clear();
      return;
    }
    std::vector<Real> remapped(count * static_cast<std::size_t>(new_nt), static_cast<Real>(0));
    for (int oi = 0; oi < old_nt; ++oi) {
      auto it = new_map.find(static_cast<int>(schema_fields_[static_cast<std::size_t>(oi)]));
      if (it != new_map.end()) {
        const int ni = it->second;
        for (std::size_t r = 0; r < count; ++r) {
          remapped[r * static_cast<std::size_t>(new_nt) + static_cast<std::size_t>(ni)] =
              slab[r * static_cast<std::size_t>(old_nt) + static_cast<std::size_t>(oi)];
        }
      }
    }
    slab.swap(remapped);
  };

  remap_slab(headers_.size(), fractions_);
  remap_slab(deleted_headers_.size(), deleted_fractions_);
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

int RankStarChemicalTable::find_slot(PINT id) const noexcept {
  const auto it = id_to_slot_.find(id);
  return (it != id_to_slot_.end()) ? it->second : -1;
}

const StarChemicalEntryHeaderPOD *RankStarChemicalTable::find_header(PINT id) const noexcept {
  const int s = find_slot(id);
  return (s >= 0 && s < static_cast<int>(headers_.size())) ? &headers_[static_cast<std::size_t>(s)]
                                                           : nullptr;
}

const Real *RankStarChemicalTable::find_fractions(PINT id) const noexcept {
  const int nt = num_tags();
  if (nt <= 0) {
    return nullptr;
  }
  const int s = find_slot(id);
  if (s < 0 || s >= static_cast<int>(headers_.size())) {
    return nullptr;
  }
  return fractions_.data() + static_cast<std::size_t>(s) * static_cast<std::size_t>(nt);
}

Real RankStarChemicalTable::get_element_fraction(PINT id, int atomic_number,
                                                 bool pop3_set) const noexcept {
  const int ts = find_element_slot(atomic_number, pop3_set);
  const Real *fr = find_fractions(id);
  if (ts < 0 || fr == nullptr) {
    return static_cast<Real>(0);
  }
  return fr[ts];
}

int RankStarChemicalTable::upsert_entry(const StarChemicalEntryHeaderPOD &hdr,
                                        const Real *fractions, int fractions_count) {
  if (hdr.id < 0 || hdr.id == INT_UNDEFINED) {
    return -1;
  }
  if (!schema_initialized_) {
    ensure_schema();
  }
  const int nt = num_tags();
  const int copy_n = (fractions != nullptr) ? std::min(nt, std::max(0, fractions_count)) : 0;

  int slot = find_slot(hdr.id);
  if (slot >= 0) {
    headers_[static_cast<std::size_t>(slot)] = hdr;
    if (nt > 0) {
      Real *dst = fractions_.data() + static_cast<std::size_t>(slot) * static_cast<std::size_t>(nt);
      for (int c = 0; c < copy_n; ++c) {
        dst[c] = fractions[c];
      }
      for (int c = copy_n; c < nt; ++c) {
        dst[c] = static_cast<Real>(0);
      }
    }
    return slot;
  }

  slot = static_cast<int>(headers_.size());
  headers_.push_back(hdr);
  if (nt > 0) {
    fractions_.resize(headers_.size() * static_cast<std::size_t>(nt), static_cast<Real>(0));
    Real *dst = fractions_.data() + static_cast<std::size_t>(slot) * static_cast<std::size_t>(nt);
    for (int c = 0; c < copy_n; ++c) {
      dst[c] = fractions[c];
    }
  }
  id_to_slot_[hdr.id] = slot;
  return slot;
}

void RankStarChemicalTable::stage_pending_grid_birth(const grid *g,
                                                     const StarChemicalEntryHeaderPOD &hdr,
                                                     const std::vector<Real> &fractions) {
  if (g == nullptr) {
    return;
  }
  if (!schema_initialized_) {
    ensure_schema();
  }
  PendingStarBirthRecord rec{};
  rec.header = hdr;
  rec.fractions = fractions;
  pending_births_[g].push_back(std::move(rec));
}

bool RankStarChemicalTable::has_pending_grid_births(const grid *g) const noexcept {
  if (g == nullptr || pending_births_.empty()) {
    return false;
  }
  const auto it = pending_births_.find(g);
  return (it != pending_births_.end() && !it->second.empty());
}

bool RankStarChemicalTable::claim_next_pending_grid_birth(const grid *g, PINT assigned_id) {
  if (g == nullptr || pending_births_.empty()) {
    return false;
  }
  auto it = pending_births_.find(g);
  if (it == pending_births_.end() || it->second.empty()) {
    return false;
  }
  PendingStarBirthRecord rec = std::move(it->second.front());
  it->second.pop_front();
  if (it->second.empty()) {
    pending_births_.erase(it);
  }
  rec.header.id = assigned_id;
  upsert_entry(rec.header, rec.fractions.empty() ? nullptr : rec.fractions.data(),
               static_cast<int>(rec.fractions.size()));
  return true;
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
  const int s = find_slot(id);
  if (s >= 0 && s < static_cast<int>(headers_.size())) {
    StarChemicalEntryHeaderPOD &h = headers_[static_cast<std::size_t>(s)];
    h.particle_type = new_particle_type;
    h.snia_channel = snia_channel;
    h.pop3_flag = pop3_flag;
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
  const int s = find_slot(id);
  if (s >= 0 && s < static_cast<int>(headers_.size())) {
    StarChemicalEntryHeaderPOD &h = headers_[static_cast<std::size_t>(s)];
    h.particle_type = new_particle_type;
    if (birth_mass_msun > static_cast<Real>(0)) {
      h.birth_mass_msun = birth_mass_msun;
    }
    h.binary_stage = binary_stage;
    h.secondary_birth_mass_msun = secondary_birth_mass_msun;
    h.remnant_mass1_msun = remnant_mass1_msun;
    h.remnant_mass2_msun = remnant_mass2_msun;
    h.primary_remnant_kind = primary_remnant_kind;
    h.secondary_remnant_kind = secondary_remnant_kind;
    h.origin_individual_star = origin_individual_star;
    if (pop3_flag != 0U) {
      h.pop3_flag = pop3_flag;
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
  const int s = find_slot(id);
  if (s < 0 || s >= static_cast<int>(headers_.size())) {
    return;
  }
  const int nt = num_tags();
  StarChemicalEntryHeaderPOD dh = headers_[static_cast<std::size_t>(s)];
  dh.death_time = death_time;
  deleted_headers_.push_back(dh);
  if (nt > 0) {
    const Real *src =
        fractions_.data() + static_cast<std::size_t>(s) * static_cast<std::size_t>(nt);
    deleted_fractions_.insert(deleted_fractions_.end(), src, src + nt);
  }

  // Swap-remove from active living vectors in O(1).
  const int last = static_cast<int>(headers_.size()) - 1;
  if (s != last) {
    const PINT moved_id = headers_[static_cast<std::size_t>(last)].id;
    headers_[static_cast<std::size_t>(s)] = headers_[static_cast<std::size_t>(last)];
    if (nt > 0) {
      std::memcpy(fractions_.data() + static_cast<std::size_t>(s) * static_cast<std::size_t>(nt),
                  fractions_.data() + static_cast<std::size_t>(last) * static_cast<std::size_t>(nt),
                  static_cast<std::size_t>(nt) * sizeof(Real));
    }
    id_to_slot_[moved_id] = s;
  }
  headers_.pop_back();
  if (nt > 0) {
    fractions_.resize(headers_.size() * static_cast<std::size_t>(nt));
  }
  id_to_slot_.erase(id);
}

void RankStarChemicalTable::migrate_with_particles(
    const std::vector<std::pair<PINT, int>> &outgoing_special_to_proc,
    [[maybe_unused]] bool do_mpi_exchange) {
  // Globally symmetric gate across all MPI ranks so collective MPI_Allreduce below never
  // deadlocks when one rank owns 0 chemical/binary entries and another rank owns >= 1.
  const bool chem_active = (STARMAKE_METHOD(INDIVIDUAL_STAR) != 0) ||
                           (STARFEED_METHOD(INDIVIDUAL_STAR) != 0) ||
                           (enzo::star::GlobalPopIIINSMParams().enabled != 0) ||
                           enzo::chem::GlobalConfig().has_any_baryon_chemical_fields(MultiMetals);
  if (!chem_active) {
    return;
  }

  const int nt = num_tags();
  std::map<int, std::vector<StarChemicalEntryHeaderPOD>> peer_hdr_sends;
  std::map<int, std::vector<StarChemicalFractionWirePOD>> peer_frac_sends;

  if (!headers_.empty() && !outgoing_special_to_proc.empty()) {
    std::vector<std::uint8_t> remove_mask(headers_.size(), 0U);
    bool any_removed = false;
    for (const auto &kv : outgoing_special_to_proc) {
      const PINT pid = kv.first;
      const int dst_proc = kv.second;
      if (dst_proc == MyProcessorNumber || dst_proc < 0 || dst_proc >= NumberOfProcessors) {
        continue;
      }
      const int s = find_slot(pid);
      if (s < 0 || remove_mask[static_cast<std::size_t>(s)] != 0U) {
        continue;
      }
      remove_mask[static_cast<std::size_t>(s)] = 1U;
      any_removed = true;
      peer_hdr_sends[dst_proc].push_back(headers_[static_cast<std::size_t>(s)]);
      if (nt > 0) {
        const Real *fr =
            fractions_.data() + static_cast<std::size_t>(s) * static_cast<std::size_t>(nt);
        auto &fvec = peer_frac_sends[dst_proc];
        for (int c = 0; c < nt; ++c) {
          fvec.push_back(StarChemicalFractionWirePOD{pid, c, nt, fr[c]});
        }
      }
    }

    if (any_removed) {
      std::vector<StarChemicalEntryHeaderPOD> kept_hdr;
      std::vector<Real> kept_frac;
      kept_hdr.reserve(headers_.size());
      if (nt > 0) {
        kept_frac.reserve(fractions_.size());
      }
      id_to_slot_.clear();
      for (std::size_t i = 0; i < headers_.size(); ++i) {
        if (remove_mask[i] == 0U) {
          const int new_s = static_cast<int>(kept_hdr.size());
          id_to_slot_[headers_[i].id] = new_s;
          kept_hdr.push_back(headers_[i]);
          if (nt > 0) {
            const Real *src = fractions_.data() + i * static_cast<std::size_t>(nt);
            kept_frac.insert(kept_frac.end(), src, src + nt);
          }
        }
      }
      headers_.swap(kept_hdr);
      fractions_.swap(kept_frac);
    }
  }

#ifdef USE_MPI
  if (do_mpi_exchange && NumberOfProcessors > 1) {
    int loc_flags[2] = {peer_hdr_sends.empty() ? 0 : 1, peer_frac_sends.empty() ? 0 : 1};
    int glb_flags[2] = {0, 0};
    MPI_Allreduce(loc_flags, glb_flags, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (glb_flags[0] != 0) {
      std::vector<StarChemicalEntryHeaderPOD> recv_hdrs;
      enzo::mpi::SparseExchangeNBXCollect<StarChemicalEntryHeaderPOD>(
          peer_hdr_sends, enzo::mpi::Tag::kStarChemHeaderNbx, MPI_COMM_WORLD, recv_hdrs);

      std::unordered_map<PINT, std::vector<Real>> recv_frac_map;
      if (glb_flags[1] != 0) {
        std::vector<StarChemicalFractionWirePOD> recv_fracs;
        enzo::mpi::SparseExchangeNBXCollect<StarChemicalFractionWirePOD>(
            peer_frac_sends, enzo::mpi::Tag::kStarChemFractionsNbx, MPI_COMM_WORLD, recv_fracs);
        for (const auto &w : recv_fracs) {
          auto &vec = recv_frac_map[w.star_id];
          if (static_cast<int>(vec.size()) < std::max(nt, w.total_tags)) {
            vec.assign(static_cast<std::size_t>(std::max(nt, w.total_tags)), static_cast<Real>(0));
          }
          if (w.tag_index >= 0 && w.tag_index < static_cast<int>(vec.size())) {
            vec[static_cast<std::size_t>(w.tag_index)] = w.value;
          }
        }
      }

      for (const auto &h : recv_hdrs) {
        const auto it = recv_frac_map.find(h.id);
        if (it != recv_frac_map.end() && !it->second.empty()) {
          upsert_entry(h, it->second.data(), static_cast<int>(it->second.size()));
        } else {
          upsert_entry(h, nullptr, 0);
        }
      }
    }
  }
#endif
}

void RankStarChemicalTable::reconcile_after_initial_partition() {
#ifdef USE_MPI
  if (NumberOfProcessors <= 1) {
    return;
  }
  const int loc_n = static_cast<int>(headers_.size());
  int glb_max = loc_n;
  MPI_Allreduce(&loc_n, &glb_max, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (glb_max <= 0) {
    return;
  }
  if (!schema_initialized_) {
    ensure_schema();
  }
  const int nt = num_tags();

  std::vector<int> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
  MPI_Allgather(&loc_n, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  int total_n = 0;
  std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
  for (int r = 0; r < NumberOfProcessors; ++r) {
    displs[static_cast<std::size_t>(r)] = total_n;
    total_n += counts[static_cast<std::size_t>(r)];
  }
  if (total_n <= 0) {
    return;
  }

  std::vector<StarChemicalEntryHeaderPOD> all_hdrs(static_cast<std::size_t>(total_n));
  const MPI_Datatype mpi_hdr = enzo::mpi::contiguous_type<StarChemicalEntryHeaderPOD>();
  MPI_Allgatherv((loc_n > 0) ? headers_.data() : nullptr, loc_n, mpi_hdr, all_hdrs.data(),
                 counts.data(), displs.data(), mpi_hdr, MPI_COMM_WORLD);

  std::vector<Real> all_fracs;
  if (nt > 0) {
    std::vector<int> fcounts(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> fdispls(static_cast<std::size_t>(NumberOfProcessors), 0);
    for (int r = 0; r < NumberOfProcessors; ++r) {
      fcounts[static_cast<std::size_t>(r)] = counts[static_cast<std::size_t>(r)] * nt;
      fdispls[static_cast<std::size_t>(r)] = displs[static_cast<std::size_t>(r)] * nt;
    }
    all_fracs.resize(static_cast<std::size_t>(total_n) * static_cast<std::size_t>(nt));
    MPI_Allgatherv((loc_n > 0) ? fractions_.data() : nullptr, loc_n * nt, enzo::mpi_type<Real>(),
                   all_fracs.data(), fcounts.data(), fdispls.data(), enzo::mpi_type<Real>(),
                   MPI_COMM_WORLD);
  }

  headers_.clear();
  fractions_.clear();
  id_to_slot_.clear();

  auto &store = RankParticleStore::instance();
  if (!store.is_initialized()) {
    return;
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
#endif
}

int RankStarChemicalTable::write_hdf5(const char *output_basename, const TopGridData &meta_data) {
  if (output_basename == nullptr || output_basename[0] == '\0') {
    return SUCCESS;
  }

  const std::int64_t loc_cnts[2] = {static_cast<std::int64_t>(headers_.size()),
                                    static_cast<std::int64_t>(deleted_headers_.size())};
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

  auto gather_group_to_root = [&](const std::vector<StarChemicalEntryHeaderPOD> &loc_h,
                                  const std::vector<Real> &loc_f, std::int64_t glb_n64,
                                  std::vector<StarChemicalEntryHeaderPOD> &out_h,
                                  std::vector<Real> &out_f) {
    if (glb_n64 <= 0) {
      return;
    }
    if (glb_n64 > static_cast<std::int64_t>(std::numeric_limits<int>::max())) {
      ENZO_VFAIL("RankStarChemicalTable: count ({}) exceeds single-output MPI_Gatherv limit.\n",
                 glb_n64);
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      const int loc_n = static_cast<int>(loc_h.size());
      const int glb_n = static_cast<int>(glb_n64);
      std::vector<int> counts;
      std::vector<int> displs;
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        counts.assign(static_cast<std::size_t>(NumberOfProcessors), 0);
        displs.assign(static_cast<std::size_t>(NumberOfProcessors), 0);
      }
      MPI_Gather(&loc_n, 1, MPI_INT,
                 (MyProcessorNumber == ROOT_PROCESSOR) ? counts.data() : nullptr, 1, MPI_INT,
                 ROOT_PROCESSOR, MPI_COMM_WORLD);
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        for (int r = 1; r < NumberOfProcessors; ++r) {
          displs[static_cast<std::size_t>(r)] =
              displs[static_cast<std::size_t>(r - 1)] + counts[static_cast<std::size_t>(r - 1)];
        }
        out_h.resize(static_cast<std::size_t>(glb_n));
      }
      const MPI_Datatype mpi_hdr = enzo::mpi::contiguous_type<StarChemicalEntryHeaderPOD>();
      MPI_Gatherv((loc_n > 0) ? loc_h.data() : nullptr, loc_n, mpi_hdr,
                  (MyProcessorNumber == ROOT_PROCESSOR) ? out_h.data() : nullptr,
                  (MyProcessorNumber == ROOT_PROCESSOR) ? counts.data() : nullptr,
                  (MyProcessorNumber == ROOT_PROCESSOR) ? displs.data() : nullptr, mpi_hdr,
                  ROOT_PROCESSOR, MPI_COMM_WORLD);
      if (nt > 0) {
        std::vector<int> fcounts;
        std::vector<int> fdispls;
        if (MyProcessorNumber == ROOT_PROCESSOR) {
          fcounts.resize(static_cast<std::size_t>(NumberOfProcessors));
          fdispls.resize(static_cast<std::size_t>(NumberOfProcessors));
          for (int r = 0; r < NumberOfProcessors; ++r) {
            fcounts[static_cast<std::size_t>(r)] = counts[static_cast<std::size_t>(r)] * nt;
            fdispls[static_cast<std::size_t>(r)] = displs[static_cast<std::size_t>(r)] * nt;
          }
          out_f.resize(static_cast<std::size_t>(glb_n) * static_cast<std::size_t>(nt));
        }
        MPI_Gatherv((loc_n > 0) ? loc_f.data() : nullptr, loc_n * nt, enzo::mpi_type<Real>(),
                    (MyProcessorNumber == ROOT_PROCESSOR) ? out_f.data() : nullptr,
                    (MyProcessorNumber == ROOT_PROCESSOR) ? fcounts.data() : nullptr,
                    (MyProcessorNumber == ROOT_PROCESSOR) ? fdispls.data() : nullptr,
                    enzo::mpi_type<Real>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
      }
      return;
    }
#endif
    out_h = loc_h;
    out_f = loc_f;
  };

  std::vector<StarChemicalEntryHeaderPOD> root_live_h, root_del_h;
  std::vector<Real> root_live_f, root_del_f;
  gather_group_to_root(headers_, fractions_, glb_cnts[0], root_live_h, root_live_f);
  gather_group_to_root(deleted_headers_, deleted_fractions_, glb_cnts[1], root_del_h, root_del_f);

  deleted_headers_.clear();
  deleted_fractions_.clear();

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

      if (Write1dDataset(grp_id, "particle_index", enzo::hdf5_file_type<PINT>(),
                         enzo::hdf5_mem_type<PINT>(), hn, col_id.data()) == FAIL ||
          Write1dDataset(grp_id, "particle_type", enzo::hdf5_file_type<std::int32_t>(),
                         enzo::hdf5_mem_type<std::int32_t>(), hn, col_type.data()) == FAIL ||
          Write1dDataset(grp_id, "birth_mass_msun", enzo::hdf5_file_type<Real>(),
                         enzo::hdf5_mem_type<Real>(), hn, col_bmass.data()) == FAIL ||
          Write1dDataset(grp_id, "birth_time", enzo::hdf5_file_type<Coord>(),
                         enzo::hdf5_mem_type<Coord>(), hn, col_btime.data()) == FAIL ||
          Write1dDataset(grp_id, "metallicity", enzo::hdf5_file_type<Real>(),
                         enzo::hdf5_mem_type<Real>(), hn, col_met.data()) == FAIL ||
          Write1dDataset(grp_id, "snia_channel", H5T_STD_I8LE, H5T_NATIVE_INT8, hn,
                         col_snia.data()) == FAIL ||
          Write1dDataset(grp_id, "pop3_flag", H5T_STD_U8LE, H5T_NATIVE_UINT8, hn,
                         col_pop3.data()) == FAIL ||
          Write1dDataset(grp_id, "secondary_birth_mass_msun", enzo::hdf5_file_type<Real>(),
                         enzo::hdf5_mem_type<Real>(), hn, col_m2.data()) == FAIL ||
          Write1dDataset(grp_id, "remnant_mass1_msun", enzo::hdf5_file_type<Real>(),
                         enzo::hdf5_mem_type<Real>(), hn, col_rem1.data()) == FAIL ||
          Write1dDataset(grp_id, "remnant_mass2_msun", enzo::hdf5_file_type<Real>(),
                         enzo::hdf5_mem_type<Real>(), hn, col_rem2.data()) == FAIL ||
          Write1dDataset(grp_id, "binary_stage", H5T_STD_U8LE, H5T_NATIVE_UINT8, hn,
                         col_bstage.data()) == FAIL ||
          Write1dDataset(grp_id, "primary_remnant_kind", H5T_STD_U8LE, H5T_NATIVE_UINT8, hn,
                         col_rk1.data()) == FAIL ||
          Write1dDataset(grp_id, "secondary_remnant_kind", H5T_STD_U8LE, H5T_NATIVE_UINT8, hn,
                         col_rk2.data()) == FAIL ||
          Write1dDataset(grp_id, "origin_individual_star", H5T_STD_U8LE, H5T_NATIVE_UINT8, hn,
                         col_orig.data()) == FAIL) {
        return false;
      }
      if (include_death_time &&
          Write1dDataset(grp_id, "death_time", enzo::hdf5_file_type<Coord>(),
                         enzo::hdf5_mem_type<Coord>(), hn, col_dtime.data()) == FAIL) {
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
        if (Write1dDataset(grp_id, lbl, enzo::hdf5_file_type<Real>(), enzo::hdf5_mem_type<Real>(),
                           hn, col_tag.data()) == FAIL) {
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

      if (root_ok != 0 && !root_live_h.empty()) {
        if (!write_table_to_group(fid, root_live_h, root_live_f, /*include_death_time=*/false)) {
          root_ok = 0;
        }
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

  headers_.clear();
  fractions_.clear();
  id_to_slot_.clear();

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
        if (!Read1dDataset(fid, "particle_index", enzo::hdf5_mem_type<PINT>(), col_id) ||
            !Read1dDataset(fid, "particle_type", enzo::hdf5_mem_type<std::int32_t>(), col_type) ||
            !Read1dDataset(fid, "birth_mass_msun", enzo::hdf5_mem_type<Real>(), col_bmass) ||
            !Read1dDataset(fid, "birth_time", enzo::hdf5_mem_type<Coord>(), col_btime) ||
            !Read1dDataset(fid, "metallicity", enzo::hdf5_mem_type<Real>(), col_met) ||
            !Read1dDataset(fid, "snia_channel", H5T_NATIVE_INT8, col_snia) ||
            !Read1dDataset(fid, "pop3_flag", H5T_NATIVE_UINT8, col_pop3)) {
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
            const bool has_m2 = Read1dDataset(fid, "secondary_birth_mass_msun",
                                              enzo::hdf5_mem_type<Real>(), col_m2) &&
                                col_m2.size() == n;
            const bool has_rem1 =
                Read1dDataset(fid, "remnant_mass1_msun", enzo::hdf5_mem_type<Real>(), col_rem1) &&
                col_rem1.size() == n;
            const bool has_rem2 =
                Read1dDataset(fid, "remnant_mass2_msun", enzo::hdf5_mem_type<Real>(), col_rem2) &&
                col_rem2.size() == n;
            const bool has_bstage =
                Read1dDataset(fid, "binary_stage", H5T_NATIVE_UINT8, col_bstage) &&
                col_bstage.size() == n;
            const bool has_rk1 =
                Read1dDataset(fid, "primary_remnant_kind", H5T_NATIVE_UINT8, col_rk1) &&
                col_rk1.size() == n;
            const bool has_rk2 =
                Read1dDataset(fid, "secondary_remnant_kind", H5T_NATIVE_UINT8, col_rk2) &&
                col_rk2.size() == n;
            const bool has_orig =
                Read1dDataset(fid, "origin_individual_star", H5T_NATIVE_UINT8, col_orig) &&
                col_orig.size() == n;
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
                    Read1dDataset(fid, lbl, enzo::hdf5_mem_type<Real>(), col_tag) &&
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
      if (MyProcessorNumber != ROOT_PROCESSOR) {
        all_hdrs.resize(static_cast<std::size_t>(total_n));
        if (nt > 0) {
          all_fracs.resize(static_cast<std::size_t>(total_n) * static_cast<std::size_t>(nt));
        }
      }
      const MPI_Datatype mpi_hdr = enzo::mpi::contiguous_type<StarChemicalEntryHeaderPOD>();
      MPI_Bcast(all_hdrs.data(), total_n, mpi_hdr, ROOT_PROCESSOR, MPI_COMM_WORLD);
      if (nt > 0) {
        MPI_Bcast(all_fracs.data(), total_n * nt, enzo::mpi_type<Real>(), ROOT_PROCESSOR,
                  MPI_COMM_WORLD);
      }
    }
  }
#endif

  if (root_ok == 0) {
    ENZO_VFAIL("RankStarChemicalTable: failed reading {}.star_abundances.\n", input_basename);
  }

  auto &store = RankParticleStore::instance();
  const bool filter_by_store = store.is_initialized();
  for (int i = 0; i < total_n; ++i) {
    const StarChemicalEntryHeaderPOD &h = all_hdrs[static_cast<std::size_t>(i)];
    if (!filter_by_store || store.find_special_slot(h.id) >= 0) {
      const Real *fr =
          (nt > 0) ? (all_fracs.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(nt))
                   : nullptr;
      upsert_entry(h, fr, nt);
    }
  }
  return SUCCESS;
}

}  // namespace enzo::particles
