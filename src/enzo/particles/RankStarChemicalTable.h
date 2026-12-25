/***********************************************************************
/
/  STAR-ONLY RANK-LOCAL SOA CHEMICAL ABUNDANCE & METADATA TABLE
/
/  PURPOSE:
/    Stores birth mass, Pop III progenitor status, Ruiter et al. (2011)
/    SNIa channel assignment, and arbitrary-element birth chemical mass
/    fractions for ALL star particles on each MPI rank (active >= M_floor,
/    passive unresolved < M_floor, white dwarfs, and remnants) keyed by
/    64-bit PINT particle_index:
/
/      - Zero memory overhead per dark-matter particle:
/        RankParticleStore stays at MAX_NUMBER_OF_PARTICLE_ATTRIBUTES = 4.
/      - Zero MPI collectives or CPU work when unused.
/      - Migrates across MPI ranks in lockstep with RankParticleRebin
/        and load-balance slice moves via SparseExchangeNBX.
/      - Serializes to `<output>.star_abundances` HDF5 (including a
/        `/DeletedStarAbundances` subgroup for remnant-less PISN / SNIa
/        true deletions) and reloads across arbitrary M -> N rank restarts.
/
************************************************************************/

#ifndef ENZO_PARTICLES_RANK_STAR_CHEMICAL_TABLE_H_
#define ENZO_PARTICLES_RANK_STAR_CHEMICAL_TABLE_H_

#include <cstddef>
#include <cstdint>
#include <deque>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "EnzoChemicalRegistry.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

class grid;
struct TopGridData;

namespace enzo::particles {

struct StarChemicalEntryHeaderPOD {
  PINT id = -1;
  Coord birth_time = static_cast<Coord>(0);
  Coord death_time = static_cast<Coord>(0);  // populated only in deleted ledger
  Real birth_mass_msun = static_cast<Real>(0);
  Real metallicity = static_cast<Real>(0);
  Real secondary_birth_mass_msun = static_cast<Real>(0);
  Real remnant_mass1_msun = static_cast<Real>(0);
  Real remnant_mass2_msun = static_cast<Real>(0);
  std::int32_t particle_type = 0;
  std::int8_t snia_channel = -1;            // -1 = none, 0 = DDS, 1 = sCh, 2 = SDS, 3 = HeRS
  std::uint8_t pop3_flag = 0;               // 1 if Pop III progenitor
  std::uint8_t binary_stage = 0;            // enzo::star::PopIIIBinaryStage
  std::uint8_t primary_remnant_kind = 0;    // enzo::star::PopIIIRemnantKind
  std::uint8_t secondary_remnant_kind = 0;  // enzo::star::PopIIIRemnantKind
  std::uint8_t origin_individual_star = 0;  // 1 if IndividualStarPopIII, 0 if classic PopIII
  std::uint8_t pad[2] = {0, 0};
};

struct StarChemicalFractionWirePOD {
  PINT star_id = -1;
  std::int32_t tag_index = 0;
  std::int32_t total_tags = 0;
  Real value = static_cast<Real>(0);
};

struct PendingStarBirthRecord {
  StarChemicalEntryHeaderPOD header;
  std::vector<Real> fractions;
};

class RankStarChemicalTable {
 public:
  static RankStarChemicalTable &instance() noexcept;

  void clear() noexcept;

  // Rebuilds or refreshes the deterministic tag schema from enzo::chem::GlobalConfig().
  void ensure_schema(const enzo::chem::ChemicalRegistryConfig &cfg = enzo::chem::GlobalConfig());

  int num_tags() const noexcept { return static_cast<int>(schema_fields_.size()); }
  const std::vector<field_type> &schema_fields() const noexcept { return schema_fields_; }
  int find_tag_slot(field_type ft) const noexcept;
  int find_element_slot(int atomic_number, bool pop3_set = false) const noexcept;

  int num_local_entries() const noexcept { return static_cast<int>(headers_.size()); }
  bool empty() const noexcept { return headers_.empty(); }
  int num_deleted_entries() const noexcept { return static_cast<int>(deleted_headers_.size()); }

  // Insert or update a chemical record with a known 64-bit PINT id.
  int upsert_entry(const StarChemicalEntryHeaderPOD &hdr, const Real *fractions,
                   int fractions_count);

  // FIFO pre-ID staging for newly born stars on `g` before SetNewParticleIndex assigns PINT ids.
  void stage_pending_grid_birth(const grid *g, const StarChemicalEntryHeaderPOD &hdr,
                                const std::vector<Real> &fractions);
  bool has_pending_grid_births(const grid *g) const noexcept;
  bool claim_next_pending_grid_birth(const grid *g, PINT assigned_id);

  // O(1) lookup by 64-bit PINT id (returns -1 if absent on this rank).
  int find_slot(PINT id) const noexcept;
  const StarChemicalEntryHeaderPOD *find_header(PINT id) const noexcept;
  const Real *find_fractions(PINT id) const noexcept;
  Real get_element_fraction(PINT id, int atomic_number, bool pop3_set = false) const noexcept;

  bool is_snia_destined_wd(PINT id) const noexcept {
    const StarChemicalEntryHeaderPOD *h = find_header(id);
    return (h != nullptr && h->snia_channel >= 0);
  }

  // True when `id` is a Pop III binary in kBothAlive or kSecondaryAlive stage.
  bool has_active_binary_stage(PINT id) const noexcept;

  // Updates particle_type / snia_channel / pop3_flag when a star evolves (e.g. MS -> WD or Remnant).
  void update_lifecycle_state(PINT id, std::int32_t new_particle_type, std::int8_t snia_channel,
                              std::uint8_t pop3_flag) noexcept;

  // Updates (or upserts, for classic PopIII binaries) binary/NSM metadata while preserving
  // existing chemical abundance fractions and SNIa channel assignment.
  void update_binary_state(PINT id, std::int32_t new_particle_type, Real birth_mass_msun,
                           Coord birth_time, Real metallicity, std::uint8_t binary_stage,
                           Real secondary_birth_mass_msun, Real remnant_mass1_msun,
                           Real remnant_mass2_msun, std::uint8_t primary_remnant_kind,
                           std::uint8_t secondary_remnant_kind, std::uint8_t origin_individual_star,
                           std::uint8_t pop3_flag);

  // Moves a truly deleted star's record (Pop III PISN or WD Type Ia SN) into the deleted ledger
  // so its pre-explosion birth chemical tags flush to `/DeletedStarAbundances` at next output.
  void retire_to_deleted_ledger(PINT id, Coord death_time);

  // Lockstep NBX migration alongside RankParticleRebin and load-balance slice moves.
  void migrate_with_particles(const std::vector<std::pair<PINT, int>> &outgoing_special_to_proc,
                              bool do_mpi_exchange);

  // Reconciles t=0 problem-initializer records across MPI ranks after initial grid partitioning.
  void reconcile_after_initial_partition();

  // HDF5 checkpoint/output `<output_basename>.star_abundances` write & M->N rank restart read.
  int write_hdf5(const char *output_basename, const TopGridData &meta_data);
  int read_hdf5_for_restart(const char *input_basename);

 private:
  RankStarChemicalTable() = default;

  bool schema_initialized_ = false;
  std::vector<field_type> schema_fields_;
  std::unordered_map<int, int> field_to_tag_slot_;

  std::vector<StarChemicalEntryHeaderPOD> headers_;
  std::vector<Real> fractions_;  // [headers_.size() * num_tags()]
  std::unordered_map<PINT, int> id_to_slot_;

  std::vector<StarChemicalEntryHeaderPOD> deleted_headers_;
  std::vector<Real> deleted_fractions_;  // [deleted_headers_.size() * num_tags()]

  std::unordered_map<const grid *, std::deque<PendingStarBirthRecord>> pending_births_;
};

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_RANK_STAR_CHEMICAL_TABLE_H_
