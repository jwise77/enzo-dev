/***********************************************************************
/
/  TYPE-SAFE HDF5 OUTPUT & CHECKPOINT RESTART FOR MONTE CARLO TRACERS
/
/  PURPOSE:
/    Implements both Mode 0 per-grid HDF5 datasets (/GridXXXXXXXX/
/    MonteCarloTracer* + NumberOfMonteCarloTracersPerCell, preserving
/    Corey Brummel-Smith's dataset layout with strict EnzoTraits.h
/    64-bit PINT / Coord / Real / int types) and Mode 1 rank-contiguous
/    /RankMCTracers parallel HDF5 I/O.
/
************************************************************************/

#include "preincludes.h"

#ifndef USE_HDF4
#include <hdf5.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "EnzoFormat.h"
#include "EnzoScratchPool.h"
#include "EnzoTraits.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "mctp/RankMCTracerStore.h"

namespace enzo::mctp {

namespace {

#ifndef USE_HDF4

// Probes whether HDF5 dataset `name` exists under `loc_id` while suppressing HDF5 error stacks.
bool dataset_exists_quiet(hid_t loc_id, const char *name) {
  hid_t dset = -1;
  H5E_BEGIN_TRY {
    dset = H5Dopen(loc_id, name);
  }
  H5E_END_TRY
  if (dset >= 0) {
    H5Dclose(dset);
    return true;
  }
  return false;
}

// Probes whether HDF5 group `name` exists under `loc_id` while suppressing HDF5 error stacks.
bool group_exists_quiet(hid_t loc_id, const char *name) {
  hid_t grp = -1;
  H5E_BEGIN_TRY {
    grp = H5Gopen(loc_id, name);
  }
  H5E_END_TRY
  if (grp >= 0) {
    H5Gclose(grp);
    return true;
  }
  return false;
}

// Writes a contiguous 1D HDF5 dataset `name` of `count` elements under `group_id` using
// `EnzoTraits.h` file/memory type mappings; emits an empty dataset when `count == 0`. Host-only.
template <typename T>
int write_1d_h5(hid_t group_id, const char *name, const T *data, std::size_t count) {
  const hsize_t dims[1] = {static_cast<hsize_t>(count)};
  const hid_t dsp = H5Screate_simple(1, dims, nullptr);
  if (dsp < 0) {
    ENZO_VFAIL("MCTracerIO: failed creating dataspace for {}.\n", name);
  }
  const hid_t dset = H5Dcreate(group_id, name, enzo::hdf5_file_type<T>(), dsp, H5P_DEFAULT);
  if (dset < 0) {
    H5Sclose(dsp);
    ENZO_VFAIL("MCTracerIO: failed creating dataset {}.\n", name);
  }
  if (count > 0 && data != nullptr) {
    if (H5Dwrite(dset, enzo::hdf5_mem_type<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0) {
      H5Dclose(dset);
      H5Sclose(dsp);
      ENZO_VFAIL("MCTracerIO: failed writing dataset {}.\n", name);
    }
  }
  H5Dclose(dset);
  H5Sclose(dsp);
  return SUCCESS;
}

// Opens 1D HDF5 dataset `name` under `group_id`, checks its extent equals `expected_count`, and
// reads into `data` via `enzo::hdf5_mem_type<T>()`. Fails via `ENZO_VFAIL` on mismatch. Host-only.
template <typename T>
int read_1d_h5(hid_t group_id, const char *name, T *data, std::size_t expected_count) {
  const hid_t dset = H5Dopen(group_id, name);
  if (dset < 0) {
    ENZO_VFAIL("MCTracerIO: failed opening dataset {}.\n", name);
  }
  const hid_t dsp = H5Dget_space(dset);
  const hssize_t npts = (dsp >= 0) ? H5Sget_simple_extent_npoints(dsp) : -1;
  if (dsp >= 0) {
    H5Sclose(dsp);
  }
  if (npts < 0 || static_cast<std::size_t>(npts) != expected_count) {
    H5Dclose(dset);
    ENZO_VFAIL("MCTracerIO: dataset {} length mismatch (got {}, expected {}).\n", name,
               static_cast<long long>(npts), expected_count);
  }
  if (expected_count > 0 && data != nullptr) {
    if (H5Dread(dset, enzo::hdf5_mem_type<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0) {
      H5Dclose(dset);
      ENZO_VFAIL("MCTracerIO: failed reading dataset {}.\n", name);
    }
  }
  H5Dclose(dset);
  return SUCCESS;
}

// Recursively collects `(grid*, level)` pairs from `HierarchyEntry` in deterministic disk-ID order.
void collect_hierarchy_grids(HierarchyEntry *entry, int level,
                             std::vector<std::pair<grid *, int>> &out) {
  for (HierarchyEntry *cur = entry; cur != nullptr; cur = cur->NextGridThisLevel) {
    if (cur->GridData != nullptr) {
      out.emplace_back(cur->GridData, level);
    }
    if (cur->NextGridNextLevel != nullptr) {
      collect_hierarchy_grids(cur->NextGridNextLevel, level + 1, out);
    }
  }
}

// Extracts 3D padded/active dimensions, start/end indices, left edge, and code-unit cell widths
// from `g`, setting unused axes `>= rank` to singleton unit spans with `dx = 1`. Host-only.
void extract_grid_box(grid *g, int &rank, int dims[3], int start[3], int end[3], int active[3],
                      Coord left[3], Coord dx[3]) {
  int dims_raw[MAX_DIMENSION] = {1, 1, 1};
  Coord l_raw[MAX_DIMENSION] = {Coord(0), Coord(0), Coord(0)};
  Coord r_raw[MAX_DIMENSION] = {Coord(1), Coord(1), Coord(1)};
  g->ReturnGridInfo(&rank, dims_raw, l_raw, r_raw);
  for (int d = 0; d < 3; ++d) {
    if (d < rank) {
      dims[d] = dims_raw[d];
      start[d] = g->GetGridStartIndex(d);
      end[d] = g->GetGridEndIndex(d);
      active[d] = end[d] - start[d] + 1;
      left[d] = l_raw[d];
      dx[d] = (active[d] > 0) ? ((r_raw[d] - l_raw[d]) / static_cast<Coord>(active[d])) : Coord(1);
    } else {
      dims[d] = 1;
      start[d] = 0;
      end[d] = 0;
      active[d] = 1;
      left[d] = Coord(0);
      dx[d] = Coord(1);
    }
  }
}

#endif  // !USE_HDF4

}  // namespace

// Writes Mode 0 (`IOFormat == 0`) per-grid HDF5 datasets (`NumberOfMonteCarloTracersPerCell`
// and 1D `MonteCarloTracer*` arrays) under `/GridXXXXXXXX` using `EnzoTraits.h` types.
//
// Layout & Ordering:
// - Gas tracers are sorted deterministically by active cell-major index followed by non-gas
//   carrier-bound tracers, preserving Corey Brummel-Smith's per-cell reader layout.
// - `kGasCell` positions are reconstructed at code-unit cell centers from `cell_idx`.
//
// Algorithm Steps:
//   Step 1: Guard Mode 0 ownership and extract grid dimensions and code-unit spacing.
//   Step 2: Build active per-cell counts and deterministic cell-major sort order.
//   Step 3: Write 3D `NumberOfMonteCarloTracersPerCell` active-region dataset.
//   Step 4: Pack SoA staging buffers and write core 1D and active attribute datasets.
//
// Residency & Invariants:
// - Host-only, collective-free write on the owning MPI rank; no-op under `USE_HDF4`.
int RankMCTracerStore::write_grid_hdf5([[maybe_unused]] grid *g,
                                       [[maybe_unused]] std::int64_t group_id_i64) const {
#ifdef USE_HDF4
  return SUCCESS;
#else
  if (!is_active() || MCTracerParams.IOFormat != 0 || g == nullptr || group_id_i64 < 0 ||
      g->ReturnProcessorNumber() != MyProcessorNumber) {
    return SUCCESS;
  }

  // Step 1: Extract grid dimensions and code-unit spacing on the owning rank.
  const hid_t group_id = static_cast<hid_t>(group_id_i64);
  int grank = 3;
  int dims[3], start[3], end[3], active[3];
  Coord left[3], dx[3];
  extract_grid_box(g, grank, dims, start, end, active, left, dx);

  const std::size_t active_size = static_cast<std::size_t>(active[0]) *
                                  static_cast<std::size_t>(active[1]) *
                                  static_cast<std::size_t>(active[2]);
  std::vector<Real> per_cell(active_size, static_cast<Real>(0));

  const GridMCTracerBucket *b = find_bucket(g);
  const std::size_t n_tr = (b != nullptr) ? b->size() : 0;

  // Order gas tracers in deterministic cell-major active order (matching Corey's per-cell reader
  // layout) followed by any non-gas carrier-bound tracers.
  std::vector<std::size_t> order;
  order.reserve(n_tr);
  if (n_tr > 0) {
    std::vector<std::pair<int, std::size_t>> keyed;
    keyed.reserve(n_tr);
    for (std::size_t idx = 0; idx < n_tr; ++idx) {
      if (b->carrier_type[idx] == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        const int c = b->cell_idx[idx];
        const int q = c / dims[0];
        const int ci = std::clamp(c - q * dims[0] - start[0], 0, active[0] - 1);
        const int ck = std::clamp(q / dims[1] - start[2], 0, active[2] - 1);
        const int cj = std::clamp(q - (ck + start[2]) * dims[1] - start[1], 0, active[1] - 1);
        const int act_idx = (ck * active[1] + cj) * active[0] + ci;
        per_cell[static_cast<std::size_t>(act_idx)] += static_cast<Real>(1);
        keyed.emplace_back(act_idx, idx);
      } else {
        keyed.emplace_back(static_cast<int>(active_size) + 1, idx);
      }
    }
    std::stable_sort(keyed.begin(), keyed.end(),
                     [](const auto &lhs, const auto &rhs) { return lhs.first < rhs.first; });
    for (const auto &kv : keyed) {
      order.push_back(kv.second);
    }
  }

  // Step 3: Write active-region 3D NumberOfMonteCarloTracersPerCell dataset.
  hsize_t out_dims[MAX_DIMENSION] = {1, 1, 1};
  for (int d = 0; d < grank; ++d) {
    out_dims[grank - d - 1] = static_cast<hsize_t>(active[d]);
  }
  const hid_t dsp_cell = H5Screate_simple(grank, out_dims, nullptr);
  if (dsp_cell < 0) {
    ENZO_FAIL("MCTracerIO: failed creating NumberOfMonteCarloTracersPerCell dataspace.\n");
  }
  const hid_t dset_cell = H5Dcreate(group_id, "NumberOfMonteCarloTracersPerCell",
                                    enzo::hdf5_file_real_type(), dsp_cell, H5P_DEFAULT);
  if (dset_cell < 0) {
    H5Sclose(dsp_cell);
    ENZO_FAIL("MCTracerIO: failed creating NumberOfMonteCarloTracersPerCell dataset.\n");
  }
  if (H5Dwrite(dset_cell, enzo::hdf5_mem_type<Real>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
               per_cell.data()) < 0) {
    H5Dclose(dset_cell);
    H5Sclose(dsp_cell);
    ENZO_FAIL("MCTracerIO: failed writing NumberOfMonteCarloTracersPerCell dataset.\n");
  }
  H5Dclose(dset_cell);
  H5Sclose(dsp_cell);

  // Step 4: Stage contiguous SoA buffers ordered by `order` when the grid holds tracers.
  if (n_tr == 0) {
    return SUCCESS;
  }

  std::vector<PINT> uid(n_tr), gid(n_tr);
  std::vector<std::int32_t> exch(n_tr);
  std::vector<Real> tmass(n_tr);
  std::vector<Coord> ctime(n_tr);
  std::vector<Coord> ipos_x(n_tr), ipos_y(n_tr), ipos_z(n_tr);
  std::vector<Coord> pos_x(n_tr), pos_y(n_tr), pos_z(n_tr);

  // Gather tracer fields and reconstruct code-unit cell centers for `kGasCell` entries.
  for (std::size_t out_i = 0; out_i < n_tr; ++out_i) {
    const std::size_t idx = order[out_i];
    uid[out_i] = b->unique_id[idx];
    gid[out_i] = b->group_id[idx];
    exch[out_i] = b->exchange_count[idx];
    tmass[out_i] = b->mass[idx];
    ctime[out_i] = b->creation_time[idx];
    ipos_x[out_i] = b->initial_pos[0][idx];
    ipos_y[out_i] = b->initial_pos[1][idx];
    ipos_z[out_i] = b->initial_pos[2][idx];
    if (b->carrier_type[idx] == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
      const int c = b->cell_idx[idx];
      const int q = c / dims[0];
      const int ci = c - q * dims[0];
      const int ck = q / dims[1];
      const int cj = q - ck * dims[1];
      pos_x[out_i] =
          left[0] + (static_cast<Coord>(ci - start[0]) + static_cast<Coord>(0.5)) * dx[0];
      pos_y[out_i] =
          (grank >= 2)
              ? (left[1] + (static_cast<Coord>(cj - start[1]) + static_cast<Coord>(0.5)) * dx[1])
              : Coord(0);
      pos_z[out_i] =
          (grank >= 3)
              ? (left[2] + (static_cast<Coord>(ck - start[2]) + static_cast<Coord>(0.5)) * dx[2])
              : Coord(0);
    } else {
      pos_x[out_i] = b->pos[0][idx];
      pos_y[out_i] = b->pos[1][idx];
      pos_z[out_i] = b->pos[2][idx];
    }
  }

  // Emit core 1D tracer datasets followed by active history/extra attribute arrays.
  write_1d_h5<std::int32_t>(group_id, "MonteCarloTracerExchangeCount", exch.data(), n_tr);
  write_1d_h5<PINT>(group_id, "MonteCarloTracerGroupID", gid.data(), n_tr);
  write_1d_h5<PINT>(group_id, "MonteCarloTracerUniqueID", uid.data(), n_tr);
  write_1d_h5<Real>(group_id, "MonteCarloTracerMass", tmass.data(), n_tr);
  write_1d_h5<Coord>(group_id, "MonteCarloTracerCreationTime", ctime.data(), n_tr);
  write_1d_h5<Coord>(group_id, "MonteCarloTracerInitialPosition_x", ipos_x.data(), n_tr);
  write_1d_h5<Coord>(group_id, "MonteCarloTracerInitialPosition_y", ipos_y.data(), n_tr);
  write_1d_h5<Coord>(group_id, "MonteCarloTracerInitialPosition_z", ipos_z.data(), n_tr);
  write_1d_h5<Coord>(group_id, "MonteCarloTracerPosition_x", pos_x.data(), n_tr);
  write_1d_h5<Coord>(group_id, "MonteCarloTracerPosition_y", pos_y.data(), n_tr);
  write_1d_h5<Coord>(group_id, "MonteCarloTracerPosition_z", pos_z.data(), n_tr);

  const int na = std::clamp(num_attrs_, 0, kMaxMCTracerAttrs);
  std::vector<Real> attr_buf(n_tr);
  for (int a = 0; a < na; ++a) {
    for (std::size_t out_i = 0; out_i < n_tr; ++out_i) {
      const std::size_t idx = order[out_i];
      attr_buf[out_i] = (idx < b->attr[a].size()) ? b->attr[a][idx] : static_cast<Real>(0);
    }
    write_1d_h5<Real>(group_id, attribute_dataset_name(a), attr_buf.data(), n_tr);
  }

  return SUCCESS;
#endif
}

// Reads Mode 0 per-grid HDF5 tracer datasets for `g` during restart, or defers to
// `read_rank_mctp_hdf5_if_present` when per-grid datasets are absent (Mode 1 or pre-restart).
//
// Data Mapping & Level Reconstruction:
// - Initializes store rank and effective attribute count from `MCTracerParams`.
// - Estimates `approx_lvl` via `log(TopGridDx[0] / dx[0]) / log(RefineBy)` and clamps positions
//   to active cell indices; loaded tracers default to `kGasCell` with `kMCFlagNone`.
//
// Algorithm Steps:
//   Step 1: Lazily open `procfilename` and `Grid{:08d}` when caller passes `group_id < 0`.
//   Step 2: Probe Mode 0 datasets (recording deferred source if absent) and size `n_tr`.
//   Step 3: Read 1D core and present optional attribute datasets into staging buffers.
//   Step 4: Compute `approx_lvl`, clamp active cell indices, and append `MCTracerWirePOD` items.
//
// Residency & Invariants:
// - Host-only, collective-free read on owning MPI rank; sets `seeded_or_loaded_ = true` once
//   Mode 0 presence (even `n_tr == 0`) is confirmed; no-op under `USE_HDF4`.
int RankMCTracerStore::read_grid_hdf5([[maybe_unused]] grid *g, [[maybe_unused]] int disk_grid_id,
                                      [[maybe_unused]] std::int64_t group_id_i64,
                                      [[maybe_unused]] const char *procfilename,
                                      [[maybe_unused]] bool read_data) {
#ifdef USE_HDF4
  return SUCCESS;
#else
  if (!is_active() || !read_data || g == nullptr ||
      g->ReturnProcessorNumber() != MyProcessorNumber) {
    return SUCCESS;
  }

  initialize(g->GetGridRank(), MCTracerParams.effective_num_attributes());

  hid_t file_id = -1;
  hid_t group_id = static_cast<hid_t>(group_id_i64);
  bool opened_group = false;
  // Step 1: Open source `.cpuNNNN` file and grid group lazily when `group_id < 0`.
  if (group_id < 0) {
    if (procfilename == nullptr || procfilename[0] == '\0') {
      return SUCCESS;
    }
    file_id = H5Fopen(procfilename, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file_id < 0) {
      return SUCCESS;
    }
    char gname[64];
    enzo::format_to_buf(gname, "Grid{:08d}", disk_grid_id);
    H5E_BEGIN_TRY {
      group_id = H5Gopen(file_id, gname);
    }
    H5E_END_TRY
    if (group_id < 0) {
      H5Fclose(file_id);
      return SUCCESS;
    }
    opened_group = true;
  }

  auto close_local = [&]() {
    if (opened_group) {
      H5Gclose(group_id);
      H5Fclose(file_id);
    }
  };

  if (!dataset_exists_quiet(group_id, "NumberOfMonteCarloTracersPerCell") &&
      !dataset_exists_quiet(group_id, "MonteCarloTracerUniqueID")) {
    // Either Mode 1 (/RankMCTracers) or a checkpoint prior to AddToRestart.
    remember_grid_input_source(g, disk_grid_id, procfilename);
    close_local();
    return SUCCESS;
  }

  // Step 2: Query tracer count, reset bucket, and mark store loaded even for empty grids.
  std::size_t n_tr = 0;
  if (dataset_exists_quiet(group_id, "MonteCarloTracerUniqueID")) {
    const hid_t dset = H5Dopen(group_id, "MonteCarloTracerUniqueID");
    const hid_t dsp = H5Dget_space(dset);
    const hssize_t npts = (dsp >= 0) ? H5Sget_simple_extent_npoints(dsp) : 0;
    if (dsp >= 0) {
      H5Sclose(dsp);
    }
    H5Dclose(dset);
    n_tr = (npts > 0) ? static_cast<std::size_t>(npts) : 0;
  }

  GridMCTracerBucket &b = get_or_create_bucket(g);
  b.clear_tracers();
  g->SetNumberOfMonteCarloTracers(static_cast<int>(n_tr));
  seeded_or_loaded_ = true;

  if (n_tr == 0) {
    close_local();
    return SUCCESS;
  }

  // Step 3: Read core 1D datasets and any present optional attribute arrays.
  std::vector<PINT> uid(n_tr), gid(n_tr);
  std::vector<std::int32_t> exch(n_tr, 0);
  std::vector<Real> tmass(n_tr);
  std::vector<Coord> ctime(n_tr);
  std::vector<Coord> ipos_x(n_tr), ipos_y(n_tr), ipos_z(n_tr);
  std::vector<Coord> pos_x(n_tr), pos_y(n_tr), pos_z(n_tr);

  read_1d_h5<std::int32_t>(group_id, "MonteCarloTracerExchangeCount", exch.data(), n_tr);
  read_1d_h5<PINT>(group_id, "MonteCarloTracerGroupID", gid.data(), n_tr);
  read_1d_h5<PINT>(group_id, "MonteCarloTracerUniqueID", uid.data(), n_tr);
  read_1d_h5<Real>(group_id, "MonteCarloTracerMass", tmass.data(), n_tr);
  read_1d_h5<Coord>(group_id, "MonteCarloTracerCreationTime", ctime.data(), n_tr);
  read_1d_h5<Coord>(group_id, "MonteCarloTracerInitialPosition_x", ipos_x.data(), n_tr);
  read_1d_h5<Coord>(group_id, "MonteCarloTracerInitialPosition_y", ipos_y.data(), n_tr);
  read_1d_h5<Coord>(group_id, "MonteCarloTracerInitialPosition_z", ipos_z.data(), n_tr);
  read_1d_h5<Coord>(group_id, "MonteCarloTracerPosition_x", pos_x.data(), n_tr);
  read_1d_h5<Coord>(group_id, "MonteCarloTracerPosition_y", pos_y.data(), n_tr);
  read_1d_h5<Coord>(group_id, "MonteCarloTracerPosition_z", pos_z.data(), n_tr);

  const int na = std::clamp(num_attrs_, 0, kMaxMCTracerAttrs);
  std::vector<Real> attrs[kMaxMCTracerAttrs];
  for (int a = 0; a < na; ++a) {
    attrs[a].assign(n_tr, static_cast<Real>(0));
    const char *aname = attribute_dataset_name(a);
    if (dataset_exists_quiet(group_id, aname)) {
      read_1d_h5<Real>(group_id, aname, attrs[a].data(), n_tr);
    }
  }

  // Step 4: Extract grid box and estimate refinement level from dx ratio.
  int grank = 3;
  int dims[3], start[3], end[3], active[3];
  Coord left[3], dx[3];
  extract_grid_box(g, grank, dims, start, end, active, left, dx);
  const int approx_lvl = (TopGridDx[0] > Coord(0) && dx[0] > Coord(0) && RefineBy > 1)
                             ? enzo::nint<int>(std::log(static_cast<double>(TopGridDx[0] / dx[0])) /
                                               std::log(static_cast<double>(RefineBy)))
                             : 0;

  // Pack `MCTracerWirePOD` records with clamped active-cell indices and `kGasCell` carrier.
  b.reserve(n_tr, na);
  for (std::size_t i = 0; i < n_tr; ++i) {
    MCTracerWirePOD w{};
    w.unique_id = uid[i];
    w.group_id = gid[i];
    w.carrier_id = -1;
    w.pos[0] = pos_x[i];
    w.pos[1] = pos_y[i];
    w.pos[2] = pos_z[i];
    w.initial_pos[0] = ipos_x[i];
    w.initial_pos[1] = ipos_y[i];
    w.initial_pos[2] = ipos_z[i];
    w.creation_time = ctime[i];
    w.mass = tmass[i];
    for (int a = 0; a < na; ++a) {
      w.attr[a] = attrs[a][i];
    }
    w.exchange_count = exch[i];
    int ijk[3] = {0, 0, 0};
    for (int d = 0; d < grank && d < 3; ++d) {
      int ai = static_cast<int>(std::floor(static_cast<double>((w.pos[d] - left[d]) / dx[d])));
      ai = std::clamp(ai, 0, std::max(0, active[d] - 1));
      ijk[d] = start[d] + ai;
    }
    w.dst_cell_idx = (ijk[2] * dims[1] + ijk[1]) * dims[0] + ijk[0];
    w.dst_level = approx_lvl;
    w.old_level = static_cast<std::int16_t>(approx_lvl);
    w.carrier_type = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
    w.flags = kMCFlagNone;
    b.append_wire(w, na);
  }

  close_local();
  return SUCCESS;
#endif
}

// Writes Mode 1 (`IOFormat == 1`) rank-contiguous HDF5 group `/RankMCTracers` into `file_id_i64`
// for all local grids in `TopGrid`, indexed by 1-based `grid_ids` and CSR `grid_offsets`.
// Reconstructs code-unit cell-center positions for `kGasCell` tracers and appends active
// attribute datasets using `EnzoTraits.h` types. Host-only, collective-free; no-op under HDF4.
int RankMCTracerStore::write_rank_mctp_hdf5([[maybe_unused]] std::int64_t file_id_i64,
                                            [[maybe_unused]] HierarchyEntry *TopGrid) const {
#ifdef USE_HDF4
  return SUCCESS;
#else
  if (!is_active() || MCTracerParams.IOFormat != 1 || file_id_i64 < 0 || TopGrid == nullptr) {
    return SUCCESS;
  }

  std::vector<std::pair<grid *, int>> hgrids;
  collect_hierarchy_grids(TopGrid, 0, hgrids);

  std::vector<std::int32_t> grid_ids;
  std::vector<std::int64_t> grid_offsets;
  grid_offsets.push_back(0);

  // Allocate rank-contiguous SoA staging arrays indexed by CSR `grid_offsets`.
  std::vector<PINT> uid, gid;
  std::vector<std::int32_t> exch;
  std::vector<Real> tmass;
  std::vector<Coord> ctime;
  std::vector<Coord> ipos_x, ipos_y, ipos_z;
  std::vector<Coord> pos_x, pos_y, pos_z;
  std::vector<Real> attrs[kMaxMCTracerAttrs];
  const int na = std::clamp(num_attrs_, 0, kMaxMCTracerAttrs);

  int disk_gid = 1;
  for (const auto &gp : hgrids) {
    grid *g = gp.first;
    const int this_disk_id = disk_gid++;
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    grid_ids.push_back(this_disk_id);
    const GridMCTracerBucket *b = find_bucket(g);
    if (b != nullptr && !b->empty()) {
      int grank = 3;
      int dims[3], start[3], end[3], active[3];
      Coord left[3], dx[3];
      extract_grid_box(g, grank, dims, start, end, active, left, dx);
      const std::size_t n = b->size();
      // Append tracer properties for this local grid in bucket storage order.
      for (std::size_t idx = 0; idx < n; ++idx) {
        uid.push_back(b->unique_id[idx]);
        gid.push_back(b->group_id[idx]);
        exch.push_back(b->exchange_count[idx]);
        tmass.push_back(b->mass[idx]);
        ctime.push_back(b->creation_time[idx]);
        ipos_x.push_back(b->initial_pos[0][idx]);
        ipos_y.push_back(b->initial_pos[1][idx]);
        ipos_z.push_back(b->initial_pos[2][idx]);
        // Reconstruct code-unit cell center for gas tracers; keep carrier position otherwise.
        if (b->carrier_type[idx] == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
          const int c = b->cell_idx[idx];
          const int q = c / dims[0];
          const int ci = c - q * dims[0];
          const int ck = q / dims[1];
          const int cj = q - ck * dims[1];
          pos_x.push_back(left[0] +
                          (static_cast<Coord>(ci - start[0]) + static_cast<Coord>(0.5)) * dx[0]);
          pos_y.push_back(
              (grank >= 2) ? (left[1] +
                              (static_cast<Coord>(cj - start[1]) + static_cast<Coord>(0.5)) * dx[1])
                           : Coord(0));
          pos_z.push_back(
              (grank >= 3) ? (left[2] +
                              (static_cast<Coord>(ck - start[2]) + static_cast<Coord>(0.5)) * dx[2])
                           : Coord(0));
        } else {
          pos_x.push_back(b->pos[0][idx]);
          pos_y.push_back(b->pos[1][idx]);
          pos_z.push_back(b->pos[2][idx]);
        }
        for (int a = 0; a < na; ++a) {
          attrs[a].push_back((idx < b->attr[a].size()) ? b->attr[a][idx] : static_cast<Real>(0));
        }
      }
    }
    grid_offsets.push_back(static_cast<std::int64_t>(uid.size()));
  }

  // Create `/RankMCTracers` group and emit CSR index plus contiguous 1D tracer datasets.
  const hid_t file_id = static_cast<hid_t>(file_id_i64);
  const hid_t grp = H5Gcreate(file_id, "RankMCTracers", 0);
  if (grp < 0) {
    ENZO_FAIL("MCTracerIO: failed creating /RankMCTracers group.\n");
  }

  write_1d_h5<std::int32_t>(grp, "grid_ids", grid_ids.data(), grid_ids.size());
  write_1d_h5<std::int64_t>(grp, "grid_offsets", grid_offsets.data(), grid_offsets.size());

  const std::size_t tot = uid.size();
  write_1d_h5<std::int32_t>(grp, "MonteCarloTracerExchangeCount", exch.data(), tot);
  write_1d_h5<PINT>(grp, "MonteCarloTracerGroupID", gid.data(), tot);
  write_1d_h5<PINT>(grp, "MonteCarloTracerUniqueID", uid.data(), tot);
  write_1d_h5<Real>(grp, "MonteCarloTracerMass", tmass.data(), tot);
  write_1d_h5<Coord>(grp, "MonteCarloTracerCreationTime", ctime.data(), tot);
  write_1d_h5<Coord>(grp, "MonteCarloTracerInitialPosition_x", ipos_x.data(), tot);
  write_1d_h5<Coord>(grp, "MonteCarloTracerInitialPosition_y", ipos_y.data(), tot);
  write_1d_h5<Coord>(grp, "MonteCarloTracerInitialPosition_z", ipos_z.data(), tot);
  write_1d_h5<Coord>(grp, "MonteCarloTracerPosition_x", pos_x.data(), tot);
  write_1d_h5<Coord>(grp, "MonteCarloTracerPosition_y", pos_y.data(), tot);
  write_1d_h5<Coord>(grp, "MonteCarloTracerPosition_z", pos_z.data(), tot);
  for (int a = 0; a < na; ++a) {
    write_1d_h5<Real>(grp, attribute_dataset_name(a), attrs[a].data(), tot);
  }

  H5Gclose(grp);
  return SUCCESS;
#endif
}

// Reads Mode 1 (`/RankMCTracers`) rank-contiguous HDF5 tracer data for all deferred local grids
// recorded in `restart_sources_` during `read_grid_hdf5`.
//
// Layout & Mapping:
// - Groups local grids by `.cpuNNNN` filename so each HDF5 file is opened at most once.
// - Slices contiguous datasets using CSR `grid_ids` and `grid_offsets`, reconstructs `approx_lvl`
//   from `log(TopGridDx[0] / dx[0]) / log(RefineBy)`, and clamps positions to active cells.
//
// Algorithm Steps:
//   Step 1: Group deferred local grids by `.cpuNNNN` source file and clear `restart_sources_`.
//   Step 2: Open each file, probe `/RankMCTracers`, and read CSR index plus 1D tracer arrays.
//   Step 3: Slice per-grid `[beg, end)` spans into `MCTracerWirePOD` entries in each bucket.
//   Step 4: Close HDF5 handles and set `seeded_or_loaded_` if any rank group was loaded.
//
// Residency & Invariants:
// - Host-only, collective-free per owning MPI rank; skips missing files or checkpoints without
//   `/RankMCTracers` cleanly; no-op under `USE_HDF4`.
int RankMCTracerStore::read_rank_mctp_hdf5_if_present([[maybe_unused]] HierarchyEntry *TopGrid,
                                                      [[maybe_unused]] TopGridData &MetaData) {
#ifdef USE_HDF4
  return SUCCESS;
#else
  if (!is_active() || TopGrid == nullptr) {
    restart_sources_.clear();
    return SUCCESS;
  }
  initialize(MetaData.TopGridRank, MCTracerParams.effective_num_attributes());
  if (restart_sources_.empty()) {
    return SUCCESS;
  }

  // Group remembered local grids by source .cpuNNNN file so each file is opened at most once.
  std::map<std::string, std::unordered_map<int, grid *>> file_to_grids;
  for (const auto &src : restart_sources_) {
    if (src.grid_ptr != nullptr && src.grid_ptr->ReturnProcessorNumber() == MyProcessorNumber &&
        !src.proc_filename.empty()) {
      file_to_grids[src.proc_filename][src.disk_grid_id] = src.grid_ptr;
    }
  }
  restart_sources_.clear();

  const int na = std::clamp(num_attrs_, 0, kMaxMCTracerAttrs);
  bool found_any_rank_group = false;

  // Step 2: Open each unique source file once and skip files lacking `/RankMCTracers`.
  for (const auto &fkv : file_to_grids) {
    const hid_t fid = H5Fopen(fkv.first.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid < 0) {
      continue;
    }
    if (!group_exists_quiet(fid, "RankMCTracers")) {
      H5Fclose(fid);
      continue;
    }
    found_any_rank_group = true;
    const hid_t grp = H5Gopen(fid, "RankMCTracers");
    if (grp < 0) {
      H5Fclose(fid);
      ENZO_VFAIL("MCTracerIO: failed opening /RankMCTracers in {}.\n", fkv.first.c_str());
    }

    auto dset_len = [&](const char *dname) -> std::size_t {
      const hid_t d = H5Dopen(grp, dname);
      if (d < 0) {
        return 0;
      }
      const hid_t s = H5Dget_space(d);
      const hssize_t n = (s >= 0) ? H5Sget_simple_extent_npoints(s) : 0;
      if (s >= 0) {
        H5Sclose(s);
      }
      H5Dclose(d);
      return (n > 0) ? static_cast<std::size_t>(n) : 0;
    };

    // Read CSR `grid_ids`/`grid_offsets` index and size contiguous SoA read buffers to `tot`.
    const std::size_t n_gids = dset_len("grid_ids");
    const std::size_t n_offs = dset_len("grid_offsets");
    const std::size_t tot = dset_len("MonteCarloTracerUniqueID");
    std::vector<std::int32_t> gids(n_gids);
    std::vector<std::int64_t> goffs(n_offs);
    read_1d_h5<std::int32_t>(grp, "grid_ids", gids.data(), n_gids);
    read_1d_h5<std::int64_t>(grp, "grid_offsets", goffs.data(), n_offs);

    std::vector<PINT> uid(tot), gid(tot);
    std::vector<std::int32_t> exch(tot);
    std::vector<Real> tmass(tot);
    std::vector<Coord> ctime(tot);
    std::vector<Coord> ipos_x(tot), ipos_y(tot), ipos_z(tot);
    std::vector<Coord> pos_x(tot), pos_y(tot), pos_z(tot);
    std::vector<Real> attrs[kMaxMCTracerAttrs];

    // Bulk-read core 1D arrays and any present optional attribute datasets for this file.
    if (tot > 0) {
      read_1d_h5<std::int32_t>(grp, "MonteCarloTracerExchangeCount", exch.data(), tot);
      read_1d_h5<PINT>(grp, "MonteCarloTracerGroupID", gid.data(), tot);
      read_1d_h5<PINT>(grp, "MonteCarloTracerUniqueID", uid.data(), tot);
      read_1d_h5<Real>(grp, "MonteCarloTracerMass", tmass.data(), tot);
      read_1d_h5<Coord>(grp, "MonteCarloTracerCreationTime", ctime.data(), tot);
      read_1d_h5<Coord>(grp, "MonteCarloTracerInitialPosition_x", ipos_x.data(), tot);
      read_1d_h5<Coord>(grp, "MonteCarloTracerInitialPosition_y", ipos_y.data(), tot);
      read_1d_h5<Coord>(grp, "MonteCarloTracerInitialPosition_z", ipos_z.data(), tot);
      read_1d_h5<Coord>(grp, "MonteCarloTracerPosition_x", pos_x.data(), tot);
      read_1d_h5<Coord>(grp, "MonteCarloTracerPosition_y", pos_y.data(), tot);
      read_1d_h5<Coord>(grp, "MonteCarloTracerPosition_z", pos_z.data(), tot);
      for (int a = 0; a < na; ++a) {
        attrs[a].assign(tot, static_cast<Real>(0));
        const char *aname = attribute_dataset_name(a);
        if (dataset_exists_quiet(grp, aname)) {
          read_1d_h5<Real>(grp, aname, attrs[a].data(), tot);
        }
      }
    }

    // Step 3: Slice each owned grid's CSR range `[beg, end)` into its local bucket.
    for (std::size_t gi = 0; gi < n_gids && gi + 1 < n_offs; ++gi) {
      auto it = fkv.second.find(gids[gi]);
      if (it == fkv.second.end() || it->second == nullptr) {
        continue;
      }
      grid *g = it->second;
      const std::size_t beg = static_cast<std::size_t>(goffs[gi]);
      const std::size_t end = static_cast<std::size_t>(goffs[gi + 1]);
      GridMCTracerBucket &b = get_or_create_bucket(g);
      b.clear_tracers();
      g->SetNumberOfMonteCarloTracers(static_cast<int>(end - beg));
      if (end <= beg) {
        continue;
      }
      int grank = 3;
      int dims[3], start[3], end_idx[3], active[3];
      Coord left[3], dx[3];
      extract_grid_box(g, grank, dims, start, end_idx, active, left, dx);
      const int approx_lvl =
          (TopGridDx[0] > Coord(0) && dx[0] > Coord(0) && RefineBy > 1)
              ? enzo::nint<int>(std::log(static_cast<double>(TopGridDx[0] / dx[0])) /
                                std::log(static_cast<double>(RefineBy)))
              : 0;
      // Pack `MCTracerWirePOD` entries with clamped active cells and `kGasCell` carrier type.
      b.reserve(end - beg, na);
      for (std::size_t k = beg; k < end; ++k) {
        MCTracerWirePOD w{};
        w.unique_id = uid[k];
        w.group_id = gid[k];
        w.carrier_id = -1;
        w.pos[0] = pos_x[k];
        w.pos[1] = pos_y[k];
        w.pos[2] = pos_z[k];
        w.initial_pos[0] = ipos_x[k];
        w.initial_pos[1] = ipos_y[k];
        w.initial_pos[2] = ipos_z[k];
        w.creation_time = ctime[k];
        w.mass = tmass[k];
        for (int a = 0; a < na; ++a) {
          w.attr[a] = attrs[a][k];
        }
        w.exchange_count = exch[k];
        int ijk[3] = {0, 0, 0};
        for (int d = 0; d < grank && d < 3; ++d) {
          int ai = static_cast<int>(std::floor(static_cast<double>((w.pos[d] - left[d]) / dx[d])));
          ai = std::clamp(ai, 0, std::max(0, active[d] - 1));
          ijk[d] = start[d] + ai;
        }
        w.dst_cell_idx = (ijk[2] * dims[1] + ijk[1]) * dims[0] + ijk[0];
        w.dst_level = approx_lvl;
        w.old_level = static_cast<std::int16_t>(approx_lvl);
        w.carrier_type = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
        w.flags = kMCFlagNone;
        b.append_wire(w, na);
      }
    }

    H5Gclose(grp);
    H5Fclose(fid);
  }

  // Step 4: Mark store populated once at least one `/RankMCTracers` group has been restored.
  if (found_any_rank_group) {
    seeded_or_loaded_ = true;
  }
  return SUCCESS;
#endif
}

}  // namespace enzo::mctp
