/***********************************************************************
/
/  SHARED SPECIAL-PARTICLE SIDECAR STORAGE, NBX MIGRATION, & MPI GATHER
/
/  PURPOSE:
/    Unifies rank-local PINT-keyed sidecar indexing, swap-erase / graveyard
/    retirement, lockstep SparseExchangeNBX rank migration, backing-store
/    compaction, and MPI root-gather / allgather collectives shared across
/    special particle subsystems (`Star`, `IndividualStar`, `SmartStar`,
/    `AccretingParticle` / sink, `MBH`, `RankStarTable`, `RankParticleStore`
/    `.deleted_particles`, and `RankStarChemicalTable` `.star_abundances`).
/
************************************************************************/

#ifndef ENZO_PARTICLES_SPECIAL_PARTICLE_SIDECAR_H_
#define ENZO_PARTICLES_SPECIAL_PARTICLE_SIDECAR_H_

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <unordered_map>
#include <utility>
#include <vector>

#include "EnzoMpiTags.h"
#include "EnzoTraits.h"
#include "ErrorExceptions.h"
#include "global_data.h"
#include "macros_and_parameters.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"

namespace enzo::particles {

// Progenitor metadata shared across Star, RankStarTable's IndividualStarSidecarPOD, and
// RankStarChemicalTable's StarChemicalEntryHeaderPOD.
struct StarProgenitorMetaPOD {
  Real birth_mass_msun = static_cast<Real>(0);
  std::int8_t snia_channel = -1;  // -1 = none, 0 = DDS, 1 = sCh, 2 = SDS, 3 = HeRS
  std::uint8_t pop3_flag = 0;     // 1 if Pop III progenitor
  std::uint8_t pad[2] = {0, 0};
};

// Generic rank-local PINT-indexed sidecar table storing fixed-size HeaderPOD records
// (requiring `PINT id`) paired with an optional `num_cols`-strided contiguous row slab.
template <typename HeaderPOD, typename SlabElemT = Real>
class IdKeyedSlabStore {
 public:
  void clear() noexcept {
    headers_.clear();
    slab_.clear();
    id_to_slot_.clear();
  }

  int size() const noexcept { return static_cast<int>(headers_.size()); }
  bool empty() const noexcept { return headers_.empty(); }

  const std::vector<HeaderPOD> &headers() const noexcept { return headers_; }
  std::vector<HeaderPOD> &mutable_headers() noexcept { return headers_; }
  const std::vector<SlabElemT> &slab() const noexcept { return slab_; }
  std::vector<SlabElemT> &mutable_slab() noexcept { return slab_; }

  int find_slot(PINT id) const noexcept {
    const auto it = id_to_slot_.find(id);
    return (it != id_to_slot_.end()) ? it->second : -1;
  }

  const HeaderPOD *find_header(PINT id) const noexcept {
    const int s = find_slot(id);
    return (s >= 0 && s < static_cast<int>(headers_.size()))
               ? &headers_[static_cast<std::size_t>(s)]
               : nullptr;
  }

  HeaderPOD *find_mutable_header(PINT id) noexcept {
    const int s = find_slot(id);
    return (s >= 0 && s < static_cast<int>(headers_.size()))
               ? &headers_[static_cast<std::size_t>(s)]
               : nullptr;
  }

  const SlabElemT *find_row(PINT id, int num_cols) const noexcept {
    if (num_cols <= 0) {
      return nullptr;
    }
    const int s = find_slot(id);
    if (s < 0 || s >= static_cast<int>(headers_.size())) {
      return nullptr;
    }
    return slab_.data() + static_cast<std::size_t>(s) * static_cast<std::size_t>(num_cols);
  }

  // Rebuilds the contiguous row-major slab from `old_cols` to `new_cols` columns using
  // `old_to_new_col` mapping, zero-initializing unmapped destination columns.
  void remap_columns(int old_cols, int new_cols, const int *old_to_new_col) {
    const std::size_t n = headers_.size();
    if (n == 0 || new_cols <= 0) {
      slab_.clear();
      return;
    }
    std::vector<SlabElemT> remapped(n * static_cast<std::size_t>(new_cols),
                                    static_cast<SlabElemT>(0));
    if (old_cols > 0 && old_to_new_col != nullptr) {
      for (int oi = 0; oi < old_cols; ++oi) {
        const int ni = old_to_new_col[oi];
        if (ni >= 0 && ni < new_cols) {
          for (std::size_t r = 0; r < n; ++r) {
            remapped[r * static_cast<std::size_t>(new_cols) + static_cast<std::size_t>(ni)] =
                slab_[r * static_cast<std::size_t>(old_cols) + static_cast<std::size_t>(oi)];
          }
        }
      }
    }
    slab_.swap(remapped);
  }

  // Inserts or overwrites the record keyed by `hdr.id` and its `num_cols`-wide slab row
  // (zero-padding beyond `row_count`), returning the slot index or -1 on invalid id.
  int upsert(const HeaderPOD &hdr, const SlabElemT *row_data, int row_count, int num_cols) {
    if (hdr.id < 0 || hdr.id == INT_UNDEFINED) {
      return -1;
    }
    const int copy_n =
        (row_data != nullptr && num_cols > 0) ? std::min(num_cols, std::max(0, row_count)) : 0;

    int slot = find_slot(hdr.id);
    if (slot >= 0) {
      headers_[static_cast<std::size_t>(slot)] = hdr;
      if (num_cols > 0) {
        SlabElemT *dst =
            slab_.data() + static_cast<std::size_t>(slot) * static_cast<std::size_t>(num_cols);
        for (int c = 0; c < copy_n; ++c) {
          dst[c] = row_data[c];
        }
        for (int c = copy_n; c < num_cols; ++c) {
          dst[c] = static_cast<SlabElemT>(0);
        }
      }
      return slot;
    }

    slot = static_cast<int>(headers_.size());
    headers_.push_back(hdr);
    if (num_cols > 0) {
      slab_.resize(headers_.size() * static_cast<std::size_t>(num_cols), static_cast<SlabElemT>(0));
      SlabElemT *dst =
          slab_.data() + static_cast<std::size_t>(slot) * static_cast<std::size_t>(num_cols);
      for (int c = 0; c < copy_n; ++c) {
        dst[c] = row_data[c];
      }
    }
    id_to_slot_[hdr.id] = slot;
    return slot;
  }

  void append_raw_unindexed(const HeaderPOD &hdr, const SlabElemT *row_data, int num_cols) {
    headers_.push_back(hdr);
    if (num_cols > 0 && row_data != nullptr) {
      slab_.insert(slab_.end(), row_data, row_data + num_cols);
    } else if (num_cols > 0) {
      slab_.resize(headers_.size() * static_cast<std::size_t>(num_cols), static_cast<SlabElemT>(0));
    }
  }

  // O(1) swap-remove by PINT id, optionally transferring the removed header and row into a
  // graveyard store (`retired_sink`) with `on_retire(HeaderPOD &)` applied first.
  template <typename RetireFn>
  bool retire_swap(PINT id, int num_cols, IdKeyedSlabStore<HeaderPOD, SlabElemT> *retired_sink,
                   RetireFn &&on_retire) {
    const int s = find_slot(id);
    if (s < 0 || s >= static_cast<int>(headers_.size())) {
      return false;
    }
    if (retired_sink != nullptr) {
      HeaderPOD dh = headers_[static_cast<std::size_t>(s)];
      on_retire(dh);
      const SlabElemT *src =
          (num_cols > 0)
              ? (slab_.data() + static_cast<std::size_t>(s) * static_cast<std::size_t>(num_cols))
              : nullptr;
      retired_sink->append_raw_unindexed(dh, src, num_cols);
    }

    const int last = static_cast<int>(headers_.size()) - 1;
    if (s != last) {
      const PINT moved_id = headers_[static_cast<std::size_t>(last)].id;
      headers_[static_cast<std::size_t>(s)] = headers_[static_cast<std::size_t>(last)];
      if (num_cols > 0) {
        std::memcpy(
            slab_.data() + static_cast<std::size_t>(s) * static_cast<std::size_t>(num_cols),
            slab_.data() + static_cast<std::size_t>(last) * static_cast<std::size_t>(num_cols),
            static_cast<std::size_t>(num_cols) * sizeof(SlabElemT));
      }
      id_to_slot_[moved_id] = s;
    }
    headers_.pop_back();
    if (num_cols > 0) {
      slab_.resize(headers_.size() * static_cast<std::size_t>(num_cols));
    }
    id_to_slot_.erase(id);
    return true;
  }

  // Compacts headers and slab rows in-place, retaining only entries where `keep_pred(hdr, i)`
  // returns true, and rebuilds `id_to_slot_` if any entries were removed.
  template <typename KeepPred>
  void retain_if(int num_cols, KeepPred &&keep_pred) {
    if (headers_.empty()) {
      return;
    }
    std::size_t write_idx = 0;
    for (std::size_t i = 0; i < headers_.size(); ++i) {
      if (keep_pred(headers_[i], i)) {
        if (write_idx != i) {
          headers_[write_idx] = headers_[i];
          if (num_cols > 0) {
            const SlabElemT *src = slab_.data() + i * static_cast<std::size_t>(num_cols);
            SlabElemT *dst = slab_.data() + write_idx * static_cast<std::size_t>(num_cols);
            std::copy(src, src + num_cols, dst);
          }
        }
        ++write_idx;
      }
    }
    if (write_idx == headers_.size()) {
      return;
    }
    headers_.resize(write_idx);
    if (num_cols > 0) {
      slab_.resize(write_idx * static_cast<std::size_t>(num_cols));
    } else {
      slab_.clear();
    }
    id_to_slot_.clear();
    for (std::size_t i = 0; i < headers_.size(); ++i) {
      id_to_slot_[headers_[i].id] = static_cast<int>(i);
    }
  }

  // Serializes `[HeaderPOD][int32_t ncols][ncols * SlabElemT]` packets for all records whose
  // backing particle is migrating to another MPI rank, and compacts local storage.
  void extract_outgoing_nbx_bytes(const std::vector<std::pair<PINT, int>> &outgoing_special_to_proc,
                                  int num_cols,
                                  std::map<int, std::vector<std::uint8_t>> &peer_byte_sends) {
    if (headers_.empty() || outgoing_special_to_proc.empty()) {
      return;
    }
    const int nc = std::max(0, num_cols);
    const std::size_t row_bytes = static_cast<std::size_t>(nc) * sizeof(SlabElemT);
    const std::size_t rec_bytes = sizeof(HeaderPOD) + sizeof(std::int32_t) + row_bytes;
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
      auto &buf = peer_byte_sends[dst_proc];
      const std::size_t off = buf.size();
      buf.resize(off + rec_bytes);
      std::memcpy(buf.data() + off, &headers_[static_cast<std::size_t>(s)], sizeof(HeaderPOD));
      const std::int32_t wire_nc = static_cast<std::int32_t>(nc);
      std::memcpy(buf.data() + off + sizeof(HeaderPOD), &wire_nc, sizeof(std::int32_t));
      if (row_bytes > 0) {
        const SlabElemT *row =
            slab_.data() + static_cast<std::size_t>(s) * static_cast<std::size_t>(nc);
        std::memcpy(buf.data() + off + sizeof(HeaderPOD) + sizeof(std::int32_t), row, row_bytes);
      }
    }

    if (any_removed) {
      retain_if(nc, [&](const HeaderPOD &, std::size_t idx) { return remove_mask[idx] == 0U; });
    }
  }

  // Deserializes `[HeaderPOD][int32_t ncols][ncols * SlabElemT]` packets received from
  // SparseExchangeNBXCollect and upserts each record into local storage.
  void ingest_incoming_nbx_bytes(const std::vector<std::uint8_t> &recv_bytes, int num_cols) {
    std::size_t cursor = 0;
    std::vector<SlabElemT> tmp_row;
    while (cursor + sizeof(HeaderPOD) + sizeof(std::int32_t) <= recv_bytes.size()) {
      HeaderPOD h{};
      std::int32_t wire_nc = 0;
      std::memcpy(&h, recv_bytes.data() + cursor, sizeof(HeaderPOD));
      cursor += sizeof(HeaderPOD);
      std::memcpy(&wire_nc, recv_bytes.data() + cursor, sizeof(std::int32_t));
      cursor += sizeof(std::int32_t);
      const std::size_t wbytes =
          (wire_nc > 0) ? (static_cast<std::size_t>(wire_nc) * sizeof(SlabElemT)) : 0U;
      if (cursor + wbytes > recv_bytes.size()) {
        break;
      }
      if (wire_nc > 0) {
        tmp_row.resize(static_cast<std::size_t>(wire_nc));
        std::memcpy(tmp_row.data(), recv_bytes.data() + cursor, wbytes);
        upsert(h, tmp_row.data(), static_cast<int>(wire_nc), num_cols);
      } else {
        upsert(h, nullptr, 0, num_cols);
      }
      cursor += wbytes;
    }
  }

  // Extracts migrating records to peer byte buffers and performs collective MPI-3 NBX
  // exchange (`SparseExchangeNBXCollect`) whenever any rank has outgoing packets.
  void migrate_nbx(const std::vector<std::pair<PINT, int>> &outgoing_special_to_proc, int num_cols,
                   int nbx_tag, bool do_mpi_exchange) {
    std::map<int, std::vector<std::uint8_t>> peer_byte_sends;
    extract_outgoing_nbx_bytes(outgoing_special_to_proc, num_cols, peer_byte_sends);
#ifdef USE_MPI
    if (do_mpi_exchange && NumberOfProcessors > 1) {
      int loc_any = peer_byte_sends.empty() ? 0 : 1;
      int glb_any = 0;
      MPI_Allreduce(&loc_any, &glb_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      if (glb_any != 0) {
        std::vector<std::uint8_t> recv_bytes;
        enzo::mpi::SparseExchangeNBXCollect<std::uint8_t>(peer_byte_sends, nbx_tag, MPI_COMM_WORLD,
                                                          recv_bytes);
        ingest_incoming_nbx_bytes(recv_bytes, num_cols);
      }
    }
#else
    (void)nbx_tag;
    (void)do_mpi_exchange;
#endif
  }

 private:
  std::vector<HeaderPOD> headers_;
  std::vector<SlabElemT> slab_;
  std::unordered_map<PINT, int> id_to_slot_;
};

// Collective root-gather helper shared by RankParticleStore (.deleted_particles),
// RankStarTable (MBHParticleIO), and RankStarChemicalTable (.star_abundances).
template <typename RecordPOD, typename SlabElemT = Real>
inline void GatherPodAndSlabToRoot(const std::vector<RecordPOD> &local_recs,
                                   const std::vector<SlabElemT> *local_slab, int num_cols,
                                   std::int64_t known_global_count,
                                   std::vector<RecordPOD> &out_root_recs,
                                   std::vector<SlabElemT> *out_root_slab = nullptr) {
  out_root_recs.clear();
  if (out_root_slab != nullptr) {
    out_root_slab->clear();
  }

  const int nc = (local_slab != nullptr && out_root_slab != nullptr) ? std::max(0, num_cols) : 0;
  std::int64_t glb_n64 = known_global_count;
#ifdef USE_MPI
  if (glb_n64 < 0) {
    const std::int64_t loc_n64 = static_cast<std::int64_t>(local_recs.size());
    glb_n64 = loc_n64;
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc_n64, &glb_n64, 1, enzo::mpi_type<std::int64_t>(), MPI_SUM, MPI_COMM_WORLD);
    }
  }
#else
  if (glb_n64 < 0) {
    glb_n64 = static_cast<std::int64_t>(local_recs.size());
  }
#endif
  if (glb_n64 <= 0) {
    return;
  }

  // Verify combined record and slab element counts fit in signed 32-bit MPI_Gatherv counts.
  const std::int64_t max_elems = (nc > 0) ? (glb_n64 * static_cast<std::int64_t>(nc)) : glb_n64;
  if (glb_n64 > static_cast<std::int64_t>(std::numeric_limits<int>::max()) ||
      max_elems > static_cast<std::int64_t>(std::numeric_limits<int>::max())) {
    ENZO_VFAIL(
        "GatherPodAndSlabToRoot: record count ({}, slab_elems={}) exceeds 32-bit MPI_Gatherv "
        "limit.\n",
        glb_n64, max_elems);
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const int loc_n = static_cast<int>(local_recs.size());
    const int glb_n = static_cast<int>(glb_n64);
    std::vector<int> counts;
    std::vector<int> displs;
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      counts.assign(static_cast<std::size_t>(NumberOfProcessors), 0);
      displs.assign(static_cast<std::size_t>(NumberOfProcessors), 0);
    }
    MPI_Gather(&loc_n, 1, MPI_INT, (MyProcessorNumber == ROOT_PROCESSOR) ? counts.data() : nullptr,
               1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      for (int r = 1; r < NumberOfProcessors; ++r) {
        displs[static_cast<std::size_t>(r)] =
            displs[static_cast<std::size_t>(r - 1)] + counts[static_cast<std::size_t>(r - 1)];
      }
      out_root_recs.resize(static_cast<std::size_t>(glb_n));
    }
    // Gather per-rank counts, build prefix displacements, and gather contiguous HeaderPOD records.
    const MPI_Datatype mpi_rec = enzo::mpi::contiguous_type<RecordPOD>();
    MPI_Gatherv((loc_n > 0) ? local_recs.data() : nullptr, loc_n, mpi_rec,
                (MyProcessorNumber == ROOT_PROCESSOR) ? out_root_recs.data() : nullptr,
                (MyProcessorNumber == ROOT_PROCESSOR) ? counts.data() : nullptr,
                (MyProcessorNumber == ROOT_PROCESSOR) ? displs.data() : nullptr, mpi_rec,
                ROOT_PROCESSOR, MPI_COMM_WORLD);
    // Scale counts/displacements by `nc` and gather row-major slab payloads onto ROOT_PROCESSOR.
    if (nc > 0) {
      std::vector<int> scounts;
      std::vector<int> sdispls;
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        scounts.resize(static_cast<std::size_t>(NumberOfProcessors));
        sdispls.resize(static_cast<std::size_t>(NumberOfProcessors));
        for (int r = 0; r < NumberOfProcessors; ++r) {
          scounts[static_cast<std::size_t>(r)] = counts[static_cast<std::size_t>(r)] * nc;
          sdispls[static_cast<std::size_t>(r)] = displs[static_cast<std::size_t>(r)] * nc;
        }
        out_root_slab->resize(static_cast<std::size_t>(glb_n) * static_cast<std::size_t>(nc));
      }
      MPI_Gatherv((loc_n > 0) ? local_slab->data() : nullptr, loc_n * nc,
                  enzo::mpi_type<SlabElemT>(),
                  (MyProcessorNumber == ROOT_PROCESSOR) ? out_root_slab->data() : nullptr,
                  (MyProcessorNumber == ROOT_PROCESSOR) ? scounts.data() : nullptr,
                  (MyProcessorNumber == ROOT_PROCESSOR) ? sdispls.data() : nullptr,
                  enzo::mpi_type<SlabElemT>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
    }
    return;
  }
#endif

  out_root_recs = local_recs;
  if (nc > 0) {
    *out_root_slab = *local_slab;
  }
}

template <typename RecordPOD>
inline void GatherPodRecordsToRoot(const std::vector<RecordPOD> &local_recs,
                                   std::int64_t known_global_count,
                                   std::vector<RecordPOD> &out_root_recs) {
  GatherPodAndSlabToRoot<RecordPOD, Real>(local_recs, nullptr, 0, known_global_count, out_root_recs,
                                          nullptr);
}

// Collectively allgathers POD headers and optional `num_cols`-wide slab rows across all MPI
// ranks (collective over MPI_COMM_WORLD). Returns true if multi-rank data was gathered, false
// in serial builds or when all ranks hold zero records.
template <typename HeaderPOD, typename SlabElemT = Real>
inline bool AllgatherPodAndSlab(const std::vector<HeaderPOD> &local_hdrs,
                                const std::vector<SlabElemT> &local_slab, int num_cols,
                                std::vector<HeaderPOD> &out_all_hdrs,
                                std::vector<SlabElemT> &out_all_slab) {
  out_all_hdrs.clear();
  out_all_slab.clear();
#ifdef USE_MPI
  if (NumberOfProcessors <= 1) {
    return false;
  }
  const int loc_n = static_cast<int>(local_hdrs.size());
  int glb_max = loc_n;
  MPI_Allreduce(&loc_n, &glb_max, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (glb_max <= 0) {
    return false;
  }

  std::vector<int> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
  MPI_Allgather(&loc_n, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  int total_n = 0;
  std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
  for (int r = 0; r < NumberOfProcessors; ++r) {
    displs[static_cast<std::size_t>(r)] = total_n;
    total_n += counts[static_cast<std::size_t>(r)];
  }
  if (total_n <= 0) {
    return false;
  }

  // Allgather POD header records across MPI_COMM_WORLD into contiguous `out_all_hdrs`.
  out_all_hdrs.resize(static_cast<std::size_t>(total_n));
  const MPI_Datatype mpi_hdr = enzo::mpi::contiguous_type<HeaderPOD>();
  MPI_Allgatherv((loc_n > 0) ? local_hdrs.data() : nullptr, loc_n, mpi_hdr, out_all_hdrs.data(),
                 counts.data(), displs.data(), mpi_hdr, MPI_COMM_WORLD);

  // When slab columns are present, validate 32-bit MPI_Allgatherv bounds and gather slab rows.
  const int nc = std::max(0, num_cols);
  if (nc > 0) {
    const std::int64_t total_elems =
        static_cast<std::int64_t>(total_n) * static_cast<std::int64_t>(nc);
    if (total_elems > static_cast<std::int64_t>(std::numeric_limits<int>::max())) {
      ENZO_VFAIL(
          "AllgatherPodAndSlab: total element count ({}) exceeds 32-bit MPI_Allgatherv limit.\n",
          total_elems);
    }
    std::vector<int> scounts(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> sdispls(static_cast<std::size_t>(NumberOfProcessors), 0);
    for (int r = 0; r < NumberOfProcessors; ++r) {
      scounts[static_cast<std::size_t>(r)] = counts[static_cast<std::size_t>(r)] * nc;
      sdispls[static_cast<std::size_t>(r)] = displs[static_cast<std::size_t>(r)] * nc;
    }
    out_all_slab.resize(static_cast<std::size_t>(total_elems));
    MPI_Allgatherv((loc_n > 0) ? local_slab.data() : nullptr, loc_n * nc,
                   enzo::mpi_type<SlabElemT>(), out_all_slab.data(), scounts.data(), sdispls.data(),
                   enzo::mpi_type<SlabElemT>(), MPI_COMM_WORLD);
  }
  return true;
#else
  (void)local_hdrs;
  (void)local_slab;
  (void)num_cols;
  return false;
#endif
}

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_SPECIAL_PARTICLE_SIDECAR_H_
