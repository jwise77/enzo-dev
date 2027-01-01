/***********************************************************************
/
/  HDF5 STELLAR YIELD TABLES (RANK-0 LOAD + FLAT MPI_Bcast)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <hdf5.h>

#include "star/StellarYieldTables.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "EnzoFormat.h"
#include "ErrorExceptions.h"
#include "typedefs.h"
#include "global_data.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"

namespace enzo::star {

namespace {

// Returns lower bracket index in [0, n - 2] enclosing val on a sorted ascending axis,
// clamping out-of-range queries to the endpoint interval (0 when n <= 1).
int FindLowerBracketVec(const std::vector<double> &grid, double val) noexcept {
  const int n = static_cast<int>(grid.size());
  if (n <= 1) {
    return 0;
  }
  if (val <= grid.front()) {
    return 0;
  }
  if (val >= grid.back()) {
    return n - 2;
  }
  auto it = std::upper_bound(grid.begin(), grid.end(), val);
  return std::max(0, std::min(n - 2, static_cast<int>(it - grid.begin()) - 1));
}

// Loads one HDF5 stellar yield group (/SN, /Wind, /PopIII, or optional /AGB) into YieldGrid2D.
//
// Purpose & pipeline role:
//   Executes exclusively on ROOT_PROCESSOR inside StellarYieldTableSet::ensure_loaded prior to
//   flat MPI_Bcast dissemination across all simulation ranks.
//
// HDF5 schema & memory layout invariants:
//   Reads datasets via native types (H5T_NATIVE_DOUBLE, H5T_NATIVE_INT) to avoid 32/64-bit type
//   mismatches. On disk, `yields` is C row-major `(Nm, Nz, n_disk_cols)` with `atomic_numbers`
//   tagging total mass (-1), total metals (0), and elements Z >= 1. The loader transposes into
//   element-major planes `elem_yields[ec * (nm * nz) + im * nz + iz]` and records O(1) column
//   lookups in `col_for_z[Z]`.
//
// Algorithm steps:
//   Step 1: Reset output grid and verify group existence (allowing absent optional groups).
//   Step 2: Read 1D mass (`M` [Msun]) and metallicity (`Z`) axis vectors.
//   Step 3: Read `atomic_numbers` via H5T_NATIVE_INT and validate length >= 2.
//   Step 4: Read flattened 3D `yields` buffer and verify exact `nm * nz * n_disk_cols` count.
//   Step 5: Map special (-1, 0) and elemental columns into `col_for_z`; require both totals.
//   Step 6: Transpose disk (im, iz, col) tensor into contiguous (col, im, iz) planes.
//
// MPI / OpenMP residency:
//   Rank-0 host-only I/O routine; must complete before BroadcastYieldGrid runs collectively.
bool LoadGroupOnRoot(hid_t file_id, const char *group_name, bool optional_group, YieldGrid2D &out,
                     std::string &err_out) {
  // Step 1: Clear output and skip missing optional groups cleanly.
  out.clear();

  const htri_t exists = H5Lexists(file_id, group_name, H5P_DEFAULT);
  if (exists <= 0) {
    if (optional_group) {
      return true;
    }
    err_out = std::string("Missing required HDF5 group '/") + group_name + "'";
    return false;
  }

  // Reusable reader for 1D/flattened double datasets using native host double memory type.
  auto read_1d_double = [&](const std::string &dpath, std::vector<double> &vec) -> bool {
    const hid_t dset = H5Dopen2(file_id, dpath.c_str(), H5P_DEFAULT);
    if (dset < 0) {
      err_out = "Failed to open dataset " + dpath;
      return false;
    }
    const hid_t dspace = H5Dget_space(dset);
    const hssize_t npts = (dspace >= 0) ? H5Sget_simple_extent_npoints(dspace) : -1;
    if (dspace >= 0) {
      H5Sclose(dspace);
    }
    if (npts <= 0) {
      H5Dclose(dset);
      err_out = "Empty dataspace in " + dpath;
      return false;
    }
    vec.resize(static_cast<std::size_t>(npts));
    const herr_t st = H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, vec.data());
    H5Dclose(dset);
    if (st < 0) {
      err_out = "H5Dread failed on " + dpath;
      return false;
    }
    return true;
  };

  // Step 2: Load mass [Msun] and metallicity axis arrays and verify finite strict monotonicity.
  const std::string base = std::string("/") + group_name;
  if (!read_1d_double(base + "/M", out.m_grid) || !read_1d_double(base + "/Z", out.z_grid)) {
    return false;
  }
  out.nm = static_cast<int>(out.m_grid.size());
  out.nz = static_cast<int>(out.z_grid.size());
  for (int im = 0; im < out.nm; ++im) {
    const double mv = out.m_grid[static_cast<std::size_t>(im)];
    if (!std::isfinite(mv) || !(mv > 0.0)) {
      err_out = "Non-finite or non-positive mass axis entry in " + base + "/M";
      return false;
    }
    if (im > 0 && !(mv > out.m_grid[static_cast<std::size_t>(im - 1)])) {
      err_out = "Mass axis is not strictly ascending in " + base + "/M";
      return false;
    }
  }
  for (int iz = 0; iz < out.nz; ++iz) {
    const double zv = out.z_grid[static_cast<std::size_t>(iz)];
    if (!std::isfinite(zv) || zv < 0.0) {
      err_out = "Non-finite or negative metallicity axis entry in " + base + "/Z";
      return false;
    }
    if (iz > 0 && !(zv > out.z_grid[static_cast<std::size_t>(iz - 1)])) {
      err_out = "Metallicity axis is not strictly ascending in " + base + "/Z";
      return false;
    }
  }

  // Step 3: Read atomic_numbers with H5T_NATIVE_INT (never HDF5_I8 into 32-bit int!).
  std::vector<int> disk_anums;
  {
    const std::string apath = base + "/atomic_numbers";
    const hid_t dset = H5Dopen2(file_id, apath.c_str(), H5P_DEFAULT);
    if (dset < 0) {
      err_out = "Failed to open " + apath;
      return false;
    }
    const hid_t dspace = H5Dget_space(dset);
    const hssize_t npts = (dspace >= 0) ? H5Sget_simple_extent_npoints(dspace) : -1;
    if (dspace >= 0) {
      H5Sclose(dspace);
    }
    if (npts < 2) {
      H5Dclose(dset);
      err_out = "Invalid atomic_numbers length in " + apath;
      return false;
    }
    disk_anums.resize(static_cast<std::size_t>(npts));
    const herr_t st =
        H5Dread(dset, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, disk_anums.data());
    H5Dclose(dset);
    if (st < 0) {
      err_out = "H5Dread failed on " + apath;
      return false;
    }
  }

  // Step 4: Load raw flattened yields tensor and verify extent matches (Nm, Nz, n_disk_cols).
  const int n_disk_cols = static_cast<int>(disk_anums.size());
  std::vector<double> raw_yields;
  if (!read_1d_double(base + "/yields", raw_yields)) {
    return false;
  }
  if (static_cast<std::size_t>(out.nm) * static_cast<std::size_t>(out.nz) *
          static_cast<std::size_t>(n_disk_cols) !=
      raw_yields.size()) {
    err_out = "Yield tensor size mismatch in " + base + "/yields";
    return false;
  }
  for (double yv : raw_yields) {
    if (!std::isfinite(yv)) {
      err_out = "Non-finite yield value in " + base + "/yields";
      return false;
    }
  }

  // Step 5: Map special total/metal tags and elemental atomic numbers to O(1) plane indices.
  int col_mtot = -1;
  int col_metal = -1;
  out.col_for_z.fill(-1);
  std::vector<int> elem_disk_cols;
  for (int c = 0; c < n_disk_cols; ++c) {
    const int z = disk_anums[static_cast<std::size_t>(c)];
    if (z < 0) {
      col_mtot = c;
    } else if (z == 0) {
      col_metal = c;
    } else if (z >= 1 && z <= enzo::chem::kMaxAtomicNumber &&
               out.col_for_z[static_cast<std::size_t>(z)] < 0) {
      out.col_for_z[static_cast<std::size_t>(z)] = static_cast<int>(elem_disk_cols.size());
      elem_disk_cols.push_back(c);
    }
  }
  if (col_mtot < 0 || col_metal < 0) {
    err_out = "Missing Mtot (-1) or Metal_Mtot (0) columns in " + base + "/atomic_numbers";
    return false;
  }

  out.num_elem_cols = static_cast<int>(elem_disk_cols.size());
  const std::size_t nmz = static_cast<std::size_t>(out.nm * out.nz);
  out.mtot.assign(nmz, 0.0);
  out.metal_mtot.assign(nmz, 0.0);
  out.elem_yields.assign(static_cast<std::size_t>(out.num_elem_cols) * nmz, 0.0);

  // Step 6: Transpose C row-major yields raw[(im * Nz + iz) * n_disk_cols + disk_col]
  // of shape (Nm, Nz, n_disk_cols) into contiguous (elem_col, im, iz) planes.
  for (int im = 0; im < out.nm; ++im) {
    for (int iz = 0; iz < out.nz; ++iz) {
      const std::size_t mz_idx = static_cast<std::size_t>(im * out.nz + iz);
      const std::size_t raw_base = mz_idx * static_cast<std::size_t>(n_disk_cols);
      out.mtot[mz_idx] = raw_yields[raw_base + static_cast<std::size_t>(col_mtot)];
      out.metal_mtot[mz_idx] = raw_yields[raw_base + static_cast<std::size_t>(col_metal)];
      for (int ec = 0; ec < out.num_elem_cols; ++ec) {
        const int dc = elem_disk_cols[static_cast<std::size_t>(ec)];
        out.elem_yields[static_cast<std::size_t>(ec) * nmz + mz_idx] =
            raw_yields[raw_base + static_cast<std::size_t>(dc)];
      }
    }
  }

  out.present = true;
  return true;
}

// Validates physical SMS yield bounds (0 <= sum_{Z>=3} elem <= Metal_Mtot <= Mej < M and
// non-negative elemental yields) at every (M, Z) grid point on ROOT_PROCESSOR.
bool ValidateSmsYieldTableOnRoot(const char *group_name, const YieldGrid2D &g,
                                 std::string &err_out) {
  const std::size_t nmz = static_cast<std::size_t>(g.nm * g.nz);
  for (int im = 0; im < g.nm; ++im) {
    const double m_star = g.m_grid[static_cast<std::size_t>(im)];
    for (int iz = 0; iz < g.nz; ++iz) {
      const std::size_t mz_idx = static_cast<std::size_t>(im * g.nz + iz);
      const double mej = g.mtot[mz_idx];
      const double mmet = g.metal_mtot[mz_idx];
      if (!(mej >= 0.0) || !(mej < m_star)) {
        err_out = std::string("SMS yield Mej out of [0, M) bounds in /") + group_name;
        return false;
      }
      if (!(mmet >= 0.0) || mmet > mej * (1.0 + 1.0e-12)) {
        err_out = std::string("SMS yield Metal_Mtot out of [0, Mej] bounds in /") + group_name;
        return false;
      }
      for (int ec = 0; ec < g.num_elem_cols; ++ec) {
        const double ev = g.elem_yields[static_cast<std::size_t>(ec) * nmz + mz_idx];
        if (!(ev >= 0.0)) {
          err_out = std::string("Negative elemental SMS yield in /") + group_name;
          return false;
        }
      }
      double sum_z3 = 0.0;
      for (int anum = 3; anum <= enzo::chem::kMaxAtomicNumber; ++anum) {
        const int ec = g.col_for_z[static_cast<std::size_t>(anum)];
        if (ec >= 0) {
          sum_z3 += g.elem_yields[static_cast<std::size_t>(ec) * nmz + mz_idx];
        }
      }
      if (sum_z3 > mmet * (1.0 + 1.0e-10)) {
        err_out = std::string("Elemental metal sum exceeds Metal_Mtot in /") + group_name;
        return false;
      }
    }
  }
  return true;
}

#ifdef USE_MPI
// Broadcasts a YieldGrid2D from ROOT_PROCESSOR across MPI_COMM_WORLD as flat contiguous
// buffers. Non-root ranks allocate vectors from the broadcast header; collective on all ranks.
void BroadcastYieldGrid(YieldGrid2D &g) {
  int hdr[4] = {g.present ? 1 : 0, g.nm, g.nz, g.num_elem_cols};
  MPI_Bcast(hdr, 4, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
  g.present = (hdr[0] != 0);
  g.nm = hdr[1];
  g.nz = hdr[2];
  g.num_elem_cols = hdr[3];
  if (!g.present) {
    g.clear();
    return;
  }

  const std::size_t nmz = static_cast<std::size_t>(g.nm * g.nz);
  const std::size_t nelem_tot = static_cast<std::size_t>(g.num_elem_cols) * nmz;
  if (MyProcessorNumber != ROOT_PROCESSOR) {
    g.m_grid.resize(static_cast<std::size_t>(g.nm));
    g.z_grid.resize(static_cast<std::size_t>(g.nz));
    g.mtot.resize(nmz);
    g.metal_mtot.resize(nmz);
    g.elem_yields.resize(nelem_tot);
  }
  MPI_Bcast(g.col_for_z.data(), static_cast<int>(g.col_for_z.size()), MPI_INT, ROOT_PROCESSOR,
            MPI_COMM_WORLD);
  MPI_Bcast(g.m_grid.data(), g.nm, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Bcast(g.z_grid.data(), g.nz, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Bcast(g.mtot.data(), static_cast<int>(nmz), MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Bcast(g.metal_mtot.data(), static_cast<int>(nmz), MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
  if (nelem_tot > 0) {
    MPI_Bcast(g.elem_yields.data(), static_cast<int>(nelem_tot), MPI_DOUBLE, ROOT_PROCESSOR,
              MPI_COMM_WORLD);
  }
}
#endif

}  // namespace

// Bilinearly interpolates yield [Msun] at (mass_msun [Msun], metallicity [mass fraction]) for
// atomic_number (< 0 total ejecta, 0 total metals, >= 1 element Z). Clamps Z at both edges,
// returns 0 for unmodeled elements, and scales linearly by mass_msun / m_eval when mass
// extrapolation is enabled. Read-only and thread-safe on host after load.
double YieldGrid2D::interpolate(double mass_msun, double metallicity, int atomic_number,
                                bool allow_mass_extrapolation) const {
  if (!present || nm < 1 || nz < 1) {
    ENZO_FAIL("YieldGrid2D::interpolate called on unloaded yield table.\n");
  }
  if (!std::isfinite(mass_msun) || !(mass_msun > 0.0)) {
    return 0.0;
  }
  if (!allow_mass_extrapolation && (mass_msun < m_grid.front() || mass_msun > m_grid.back())) {
    ENZO_VFAIL(
        "YieldGrid2D::interpolate: stellar mass {} Msun outside table bounds [{}, {}] Msun "
        "with IndividualStarExtrapolateYields = 0.\n",
        mass_msun, m_grid.front(), m_grid.back());
  }
  if (atomic_number > 0) {
    if (atomic_number > enzo::chem::kMaxAtomicNumber) {
      return 0.0;
    }
    if (col_for_z[static_cast<std::size_t>(atomic_number)] < 0) {
      // Element not synthesized by this table's nuclear network (e.g. Z > 56 in LC18 CCSN).
      return 0.0;
    }
  }

  const double m_eval = std::max(m_grid.front(), std::min(m_grid.back(), mass_msun));
  const double z_safe = std::isfinite(metallicity) ? metallicity : z_grid.front();
  const double z_eval = std::max(z_grid.front(), std::min(z_grid.back(), z_safe));

  const int im = (nm >= 2) ? FindLowerBracketVec(m_grid, m_eval) : 0;
  const int iz = (nz >= 2) ? FindLowerBracketVec(z_grid, z_eval) : 0;

  const double t =
      (nm >= 2 && m_grid[static_cast<std::size_t>(im + 1)] > m_grid[static_cast<std::size_t>(im)])
          ? ((m_eval - m_grid[static_cast<std::size_t>(im)]) /
             (m_grid[static_cast<std::size_t>(im + 1)] - m_grid[static_cast<std::size_t>(im)]))
          : 0.0;
  const double u =
      (nz >= 2 && z_grid[static_cast<std::size_t>(iz + 1)] > z_grid[static_cast<std::size_t>(iz)])
          ? ((z_eval - z_grid[static_cast<std::size_t>(iz)]) /
             (z_grid[static_cast<std::size_t>(iz + 1)] - z_grid[static_cast<std::size_t>(iz)]))
          : 0.0;

  const double *plane = nullptr;
  const std::size_t nmz = static_cast<std::size_t>(nm * nz);
  if (atomic_number < 0) {
    plane = mtot.data();
  } else if (atomic_number == 0) {
    plane = metal_mtot.data();
  } else {
    const int ec = col_for_z[static_cast<std::size_t>(atomic_number)];
    plane = elem_yields.data() + static_cast<std::size_t>(ec) * nmz;
  }

  const int im1 = (nm >= 2) ? (im + 1) : 0;
  const int iz1 = (nz >= 2) ? (iz + 1) : 0;
  const double v00 = plane[im * nz + iz];
  const double v01 = plane[im * nz + iz1];
  const double v11 = plane[im1 * nz + iz1];
  const double v10 = plane[im1 * nz + iz];

  const double interp_val =
      (1.0 - t) * (1.0 - u) * v00 + (1.0 - t) * u * v01 + t * u * v11 + t * (1.0 - u) * v10;
  const double scale = (m_eval > 0.0) ? (mass_msun / m_eval) : 1.0;
  return interp_val * scale;
}

StellarYieldTableSet &StellarYieldTableSet::instance() noexcept {
  static StellarYieldTableSet tbl;
  return tbl;
}

void StellarYieldTableSet::clear() noexcept {
  loaded_ = false;
  sms_loaded_ = false;
  sms_loaded_filename_.clear();
  sn_.clear();
  wind_.clear();
  agb_.clear();
  pop3_.clear();
  for (int m = 0; m < 3; ++m) {
    sms_[m].clear();
  }
}

// Lazily opens the HDF5 yield table on ROOT_PROCESSOR, loads /SN, /Wind, /PopIII, and optional
// /AGB groups, and broadcasts all four YieldGrid2D tables over MPI_COMM_WORLD. Must be called
// collectively by all MPI ranks; aborts uniformly on any I/O or schema error.
int StellarYieldTableSet::ensure_loaded(const std::string &filename,
                                        const std::string &preferred_dir) {
  if (loaded_) {
    return SUCCESS;
  }

  const auto &params = GlobalIndividualStarParams();
  const std::string fname = filename.empty() ? params.stellar_yields_filename : filename;

  int root_ok = 1;
  std::string err_msg;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const std::string path = ResolveIndividualStarTablePath(fname, preferred_dir);
    const hid_t fid = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid < 0) {
      root_ok = 0;
      err_msg = "Failed to open HDF5 yield table " + path;
    } else {
      if (!LoadGroupOnRoot(fid, "SN", /*optional_group=*/false, sn_, err_msg) ||
          !LoadGroupOnRoot(fid, "Wind", /*optional_group=*/false, wind_, err_msg) ||
          !LoadGroupOnRoot(fid, "PopIII", /*optional_group=*/false, pop3_, err_msg) ||
          !LoadGroupOnRoot(fid, "AGB", /*optional_group=*/true, agb_, err_msg)) {
        root_ok = 0;
      }
      H5Fclose(fid);
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_ok, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (root_ok != 0) {
      BroadcastYieldGrid(sn_);
      BroadcastYieldGrid(wind_);
      BroadcastYieldGrid(agb_);
      BroadcastYieldGrid(pop3_);
    }
  }
#endif

  if (root_ok == 0) {
    ENZO_VFAIL("StellarYieldTableSet::ensure_loaded failed: {}\n", err_msg.c_str());
  }
  loaded_ = true;
  return SUCCESS;
}

// Dispatches yield interpolation [Msun] to Pop III (Z = 0, forced mass extrapolation), CCSN, or
// stellar wind / AGB (splitting at agb_threshold_msun [Msun] when /AGB exists). Read-only and
// thread-safe on host after ensure_loaded().
double StellarYieldTableSet::interpolate_yield_msun(YieldTableKind kind, double birth_mass_msun,
                                                    double metallicity, int atomic_number,
                                                    double agb_threshold_msun,
                                                    bool allow_mass_extrapolation) const {
  if (!loaded_) {
    ENZO_FAIL("StellarYieldTableSet::interpolate_yield_msun called before ensure_loaded().\n");
  }
  if (kind == YieldTableKind::kPopIIISN) {
    return pop3_.interpolate(birth_mass_msun, 0.0, atomic_number,
                             /*allow_mass_extrapolation=*/true);
  }
  if (kind == YieldTableKind::kCoreCollapseSN) {
    return sn_.interpolate(birth_mass_msun, metallicity, atomic_number, allow_mass_extrapolation);
  }
  // Stellar wind or AGB phase
  if (birth_mass_msun <= agb_threshold_msun && agb_.present) {
    return agb_.interpolate(birth_mass_msun, metallicity, atomic_number, allow_mass_extrapolation);
  }
  return wind_.interpolate(birth_mass_msun, metallicity, atomic_number, allow_mass_extrapolation);
}

// Loads `/SMS_10pct`, `/SMS_50pct`, and `/SMS_COcore` from the Nandal et al. (2025b) HDF5
// bundle on ROOT_PROCESSOR and broadcasts all three YieldGrid2D tables across MPI_COMM_WORLD.
// Must be called collectively by all MPI ranks outside OpenMP parallel regions.
int StellarYieldTableSet::ensure_sms_loaded(const std::string &filename,
                                            const std::string &preferred_dir) {
  const std::string fname = filename.empty() ? "input/nandal_2026_sms_yields.h5" : filename;
  const std::string cache_key = preferred_dir + "\n" + fname;
  if (sms_loaded() && sms_loaded_filename_ == cache_key) {
    return SUCCESS;
  }
  if (sms_loaded_ || sms_[0].present || sms_[1].present || sms_[2].present) {
    for (int m = 0; m < 3; ++m) {
      sms_[m].clear();
    }
    sms_loaded_ = false;
    sms_loaded_filename_.clear();
  }
  int root_ok = 1;
  std::string err_msg;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const std::string path = ResolveIndividualStarTablePath(fname, preferred_dir);
    const hid_t fid = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid < 0) {
      root_ok = 0;
      err_msg = "Failed to open SMS yield HDF5 table " + path;
    } else {
      const char *kGroups[3] = {"SMS_10pct", "SMS_50pct", "SMS_COcore"};
      for (int m = 0; m < 3 && root_ok != 0; ++m) {
        if (!LoadGroupOnRoot(fid, kGroups[m], /*optional_group=*/false, sms_[m], err_msg) ||
            !ValidateSmsYieldTableOnRoot(kGroups[m], sms_[m], err_msg)) {
          root_ok = 0;
        }
      }
      H5Fclose(fid);
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_ok, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (root_ok != 0) {
      for (int m = 0; m < 3; ++m) {
        BroadcastYieldGrid(sms_[m]);
      }
    } else {
      int err_len = (MyProcessorNumber == ROOT_PROCESSOR) ? static_cast<int>(err_msg.size()) : 0;
      MPI_Bcast(&err_len, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
      if (err_len > 0) {
        if (MyProcessorNumber != ROOT_PROCESSOR) {
          err_msg.assign(static_cast<std::size_t>(err_len), '\0');
        }
        MPI_Bcast(err_msg.data(), err_len, MPI_CHAR, ROOT_PROCESSOR, MPI_COMM_WORLD);
      }
    }
  }
#endif

  if (root_ok == 0) {
    for (int m = 0; m < 3; ++m) {
      sms_[m].clear();
    }
    sms_loaded_ = false;
    sms_loaded_filename_.clear();
    ENZO_VFAIL("StellarYieldTableSet::ensure_sms_loaded failed: {}\n", err_msg.c_str());
  }
  sms_loaded_ = true;
  sms_loaded_filename_ = cache_key;
  return SUCCESS;
}

const YieldGrid2D &StellarYieldTableSet::sms_table(SmsMassLossMode mode) const {
  const int idx = static_cast<int>(mode);
  if (idx < 0 || idx >= 3) {
    ENZO_VFAIL("StellarYieldTableSet::sms_table: invalid SmsMassLossMode {}.\n", idx);
  }
  return sms_[idx];
}

// Evaluates Nandal et al. (2025b) SMS yield [Msun] for the requested mass-loss mode and
// atomic_number (< 0 total ejecta, 0 total metals, >= 1 element Z). Read-only and thread-safe
// on host after ensure_sms_loaded().
double StellarYieldTableSet::interpolate_sms_yield_msun(SmsMassLossMode mode, double mass_msun,
                                                        double metallicity,
                                                        int atomic_number) const {
  if (!sms_loaded()) {
    ENZO_FAIL(
        "StellarYieldTableSet::interpolate_sms_yield_msun called before ensure_sms_loaded().\n");
  }
  const int idx = static_cast<int>(mode);
  if (idx < 0 || idx >= 3) {
    ENZO_VFAIL("StellarYieldTableSet::interpolate_sms_yield_msun: invalid SmsMassLossMode {}.\n",
               idx);
  }
  return sms_[idx].interpolate(mass_msun, metallicity, atomic_number,
                               /*allow_mass_extrapolation=*/true);
}

}  // namespace enzo::star
