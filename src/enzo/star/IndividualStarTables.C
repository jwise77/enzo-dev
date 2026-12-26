/***********************************************************************
/
/  PARSEC ZAMS, OSTAR2002 RADIATION, IMF, WIND, WD & SNIa PHYSICS TABLES
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include "star/IndividualStarTables.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

#include "EnzoChemicalRegistry.h"
#include "EnzoFormat.h"
#include "EnzoTraits.h"
#include "ErrorExceptions.h"
#include "CosmologyParameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "StarParticleData.h"
#include "phys_constants.h"

namespace enzo::star {

namespace {

// Returns true if path is non-empty and readable on the local filesystem.
bool FileIsReadable(const std::string &path) noexcept {
  if (path.empty()) {
    return false;
  }
  std::FILE *fp = std::fopen(path.c_str(), "rb");
  if (fp != nullptr) {
    std::fclose(fp);
    return true;
  }
  return false;
}

// Joins dir and file with one '/' separator (omitted when dir is empty or ends in '/').
std::string JoinPath(const std::string &dir, const std::string &file) {
  if (dir.empty()) {
    return file;
  }
  if (dir.back() == '/') {
    return dir + file;
  }
  return dir + "/" + file;
}

// Returns the lower bracket index in [0, n - 2] enclosing val on a sorted ascending axis,
// clamping out-of-range queries to the boundary interval (0 when n <= 2).
int FindLowerBracket(const std::vector<double> &grid, double val) noexcept {
  const int n = static_cast<int>(grid.size());
  if (n <= 2) {
    return 0;
  }
  if (val <= grid.front()) {
    return 0;
  }
  if (val >= grid.back()) {
    return n - 2;
  }
  auto it = std::upper_bound(grid.begin(), grid.end(), val);
  int idx = static_cast<int>(it - grid.begin()) - 1;
  return std::max(0, std::min(n - 2, idx));
}

// Evaluates the one-sided Bose-Einstein energy integral over [x, inf) of u^3 / (e^u - 1) du
// (dimensionless). For x < 0.08, subtracts a Bernoulli expansion on [0, x] from pi^4 / 15 to
// avoid cancellation; for larger x, sums the geometric series up to 512 terms to 1e-13
// relative tolerance. Pure host helper with no shared state.
double EvalOneSidedBlackBodyEnergySeries(double x) noexcept {
  // Integral_x^\infty u^3 / (e^u - 1) du; exact at x = 0 is pi^4 / 15.
  if (!(x > 0.0)) {
    return (pi * pi * pi * pi) / 15.0;
  }
  if (x > 700.0) {
    return 0.0;
  }
  if (x < 0.08) {
    // pi^4/15 - Integral_0^x u^2 * (u / (e^u - 1)) du using Bernoulli series
    // u/(e^u - 1) = 1 - u/2 + u^2/12 - u^4/720 + u^6/30240.
    const double x3 = x * x * x;
    const double x4 = x3 * x;
    const double x5 = x4 * x;
    const double x7 = x5 * x * x;
    const double x9 = x7 * x * x;
    const double low_part = x3 / 3.0 - x4 / 8.0 + x5 / 60.0 - x7 / 5040.0 + x9 / 272160.0;
    return std::max(0.0, (pi * pi * pi * pi) / 15.0 - low_part);
  }
  double sum = 0.0;
  for (int n = 1; n <= 512; ++n) {
    const double dn = static_cast<double>(n);
    const double nx = dn * x;
    if (nx > 700.0) {
      break;
    }
    const double inv_n = 1.0 / dn;
    const double inv_n2 = inv_n * inv_n;
    const double term = (x * x * x * inv_n + 3.0 * x * x * inv_n2 + 6.0 * x * inv_n2 * inv_n +
                         6.0 * inv_n2 * inv_n2) *
                        std::exp(-nx);
    sum += term;
    if (n >= 4 && term <= 1.0e-13 * sum) {
      break;
    }
  }
  return sum;
}

// Evaluates the one-sided Bose-Einstein photon-number integral from x to infinity of
// u^2 / (e^u - 1) du (dimensionless). Subtracts a Bernoulli-number series on [0, x] from
// 2 * zeta(3) for x < 0.08 and switches to the exponential series above 0.08 to preserve full
// double precision. Pure host helper with no shared state.
double EvalOneSidedBlackBodyPhotonSeries(double x) noexcept {
  // Integral_x^\infty u^2 / (e^u - 1) du; exact at x = 0 is 2 * zeta(3).
  constexpr double kTwoZeta3 = 2.4041138063191885708;
  if (!(x > 0.0)) {
    return kTwoZeta3;
  }
  if (x > 700.0) {
    return 0.0;
  }
  if (x < 0.08) {
    // 2*zeta(3) - Integral_0^x u * (u / (e^u - 1)) du.
    const double x2 = x * x;
    const double x3 = x2 * x;
    const double x4 = x3 * x;
    const double x6 = x4 * x2;
    const double x8 = x6 * x2;
    const double low_part = x2 / 2.0 - x3 / 6.0 + x4 / 48.0 - x6 / 4320.0 + x8 / 241920.0;
    return std::max(0.0, kTwoZeta3 - low_part);
  }
  double sum = 0.0;
  for (int n = 1; n <= 512; ++n) {
    const double dn = static_cast<double>(n);
    const double nx = dn * x;
    if (nx > 700.0) {
      break;
    }
    const double inv_n = 1.0 / dn;
    const double inv_n2 = inv_n * inv_n;
    const double term = (x * x * inv_n + 2.0 * x * inv_n2 + 2.0 * inv_n2 * inv_n) * std::exp(-nx);
    sum += term;
    if (n >= 4 && term <= 1.0e-13 * sum) {
      break;
    }
  }
  return sum;
}

}  // namespace

// Resolves a stellar data table filename against the current working directory, preferred_dir
// (falling back to GlobalIndividualStarParams().table_directory), input/,
// input/individual_stars/, and optional ENZO_DEFAULT_INPUT_DIR paths. Aborts via ENZO_VFAIL if
// no candidate is readable; callers normally invoke this on ROOT_PROCESSOR before MPI_Bcast.
std::string ResolveIndividualStarTablePath(const std::string &filename,
                                           const std::string &preferred_dir) {
  std::vector<std::string> candidates;
  candidates.push_back(filename);

  const std::string &cfg_dir =
      preferred_dir.empty() ? GlobalIndividualStarParams().table_directory : preferred_dir;
  if (!cfg_dir.empty()) {
    candidates.push_back(JoinPath(cfg_dir, filename));
  }
  candidates.push_back(JoinPath("input", filename));
  candidates.push_back(JoinPath("input/individual_stars", filename));
#ifdef ENZO_DEFAULT_INPUT_DIR
  candidates.push_back(JoinPath(ENZO_DEFAULT_INPUT_DIR, filename));
  candidates.push_back(
      JoinPath(std::string(ENZO_DEFAULT_INPUT_DIR) + "/individual_stars", filename));
#endif

  for (const std::string &cand : candidates) {
    if (FileIsReadable(cand)) {
      return cand;
    }
  }

  std::string tried;
  for (std::size_t i = 0; i < candidates.size(); ++i) {
    if (i > 0) {
      tried += ", ";
    }
    tried += "'" + candidates[i] + "'";
  }
  ENZO_VFAIL(
      "ResolveIndividualStarTablePath: could not open stellar data table '{}'. "
      "Searched: [{}]. Set IndividualStarTableDirectory to the directory containing the "
      "table files.\n",
      filename.c_str(), tried.c_str());
  return filename;
}

// =====================================================================
// Stateless SplitMix64 RNG
// =====================================================================

std::uint64_t SplitMix64Hash(std::uint64_t seed, std::int64_t key_a, std::int64_t key_b,
                             std::int64_t cycle, std::uint32_t stream) noexcept {
  std::uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
  auto mix64 = [](std::uint64_t x) noexcept -> std::uint64_t {
    x = (x ^ (x >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27U)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31U);
  };
  z = mix64(z ^ (static_cast<std::uint64_t>(key_a) * 0xD6E8FEB86659FD93ULL));
  z = mix64(z ^ (static_cast<std::uint64_t>(key_b) * 0xA5A35625E62B2C1DULL));
  z = mix64(z ^ (static_cast<std::uint64_t>(cycle) * 0x9E3779B97F4A7C15ULL));
  z = mix64(z ^ ((static_cast<std::uint64_t>(stream) + 1ULL) * 0xBF58476D1CE4E5B9ULL));
  return z;
}

double SplitMix64Uniform01(std::uint64_t seed, std::int64_t key_a, std::int64_t key_b,
                           std::int64_t cycle, std::uint32_t stream) noexcept {
  const std::uint64_t h = SplitMix64Hash(seed, key_a, key_b, cycle, stream);
  return static_cast<double>(h >> 11U) * (1.0 / 9007199254740992.0);
}

double SplitMix64Normal01(std::uint64_t seed, std::int64_t key_a, std::int64_t key_b,
                          std::int64_t cycle, std::uint32_t stream) noexcept {
  const double u1 = std::max(1.0e-15, SplitMix64Uniform01(seed, key_a, key_b, cycle, stream));
  const double u2 = SplitMix64Uniform01(seed, key_a, key_b, cycle, stream ^ 0x80000000U);
  return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * pi * u2);
}

// =====================================================================
// ParsecZamsTable
// =====================================================================

ParsecZamsTable &ParsecZamsTable::instance() noexcept {
  static ParsecZamsTable tbl;
  return tbl;
}

// Resets the loaded flag, grid dimensions, and all cached PARSEC axis and payload vectors.
void ParsecZamsTable::clear() noexcept {
  loaded_ = false;
  nm_ = 0;
  nz_ = 0;
  m_grid_.clear();
  z_grid_.clear();
  lum_lsun_.clear();
  teff_k_.clear();
  radius_cm_.clear();
  lifetime_s_.clear();
  agb_start_s_.clear();
}

// Loads and broadcasts the PARSEC zero-age main-sequence (ZAMS) stellar evolution grid.
//
// Purpose & pipeline role:
//   Lazily initializes the process-wide ParsecZamsTable singleton from `parsec_zams.in` so star
//   formation, stellar evolution, wind, and radiation modules share one consistent (M, Z)
//   lookup table without redundant disk reads.
//
// Table schema & storage layout:
//   Each non-comment ASCII row stores (M [Msun], Z [mass fraction], log10(L / Lsun),
//   log10(Teff / K), log10(R / cm), lifetime [s], agb_start [s]). Logarithmic quantities are
//   converted to linear values on load and stored row-major as `arr[im * nz_ + iz]`.
//
// Algorithm steps:
//   Step 1: Return immediately if the singleton is already loaded.
//   Step 2: On ROOT_PROCESSOR, open `parsec_zams.in`, parse rows, and collect sorted unique M
//           and Z grid axes.
//   Step 3: Validate the rectangular nm_ * nz_ grid and populate flat linear payload arrays.
//   Step 4: Broadcast status header, dimensions, axes, and flat payload arrays over
//           MPI_COMM_WORLD when NumberOfProcessors > 1.
//   Step 5: Fail uniformly across all ranks on any I/O or validation error; else mark loaded.
//
// MPI / OpenMP residency & invariants:
//   Must be called collectively across MPI ranks on first use (rank-0 performs all disk I/O).
//   After returning SUCCESS, arrays are immutable and safe for concurrent host OpenMP reads.
int ParsecZamsTable::ensure_loaded(const std::string &preferred_dir) {
  // Step 1: Skip work once the singleton holds validated table data.
  if (loaded_) {
    return SUCCESS;
  }

  int root_ok = 1;
  std::string err_msg;

  // Step 2: Parse raw ASCII rows and extract unique sorted (M, Z) coordinates on rank 0.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const std::string path = ResolveIndividualStarTablePath("parsec_zams.in", preferred_dir);
    std::FILE *fp = std::fopen(path.c_str(), "r");
    if (fp == nullptr) {
      root_ok = 0;
      err_msg = "Failed to open " + path;
    } else {
      struct RawRow {
        double m, z, log_l, log_teff, log_r, life_s, agb_s;
      };
      std::vector<RawRow> rows;
      char line[MAX_LINE_LENGTH];
      while (std::fgets(line, sizeof(line), fp) != nullptr) {
        const char *p = line;
        while (*p == ' ' || *p == '\t') {
          ++p;
        }
        if (*p == '\0' || *p == '#' || *p == '\r' || *p == '\n') {
          continue;
        }
        RawRow r{};
        if (std::sscanf(p, "%lf %lf %lf %lf %lf %lf %lf", &r.m, &r.z, &r.log_l, &r.log_teff,
                        &r.log_r, &r.life_s, &r.agb_s) == 7) {
          rows.push_back(r);
        }
      }
      std::fclose(fp);

      // Deduplicate M within 1e-9 Msun and Z within 1e-11 mass fraction before sorting.
      for (const RawRow &r : rows) {
        if (m_grid_.empty() || std::abs(r.m - m_grid_.back()) > 1.0e-9) {
          if (std::find_if(m_grid_.begin(), m_grid_.end(), [&](double x) {
                return std::abs(x - r.m) <= 1.0e-9;
              }) == m_grid_.end()) {
            m_grid_.push_back(r.m);
          }
        }
        if (std::find_if(z_grid_.begin(), z_grid_.end(),
                         [&](double x) { return std::abs(x - r.z) <= 1.0e-11; }) == z_grid_.end()) {
          z_grid_.push_back(r.z);
        }
      }
      std::sort(m_grid_.begin(), m_grid_.end());
      std::sort(z_grid_.begin(), z_grid_.end());
      nm_ = static_cast<int>(m_grid_.size());
      nz_ = static_cast<int>(z_grid_.size());

      // Step 3: Verify complete rectangular grid and scatter rows into flat linear arrays.
      if (nm_ < 2 || nz_ < 2 || static_cast<int>(rows.size()) != nm_ * nz_) {
        root_ok = 0;
        err_msg = "Malformed parsec_zams.in grid dimensions";
      } else {
        const std::size_t ntot = static_cast<std::size_t>(nm_ * nz_);
        lum_lsun_.assign(ntot, 0.0);
        teff_k_.assign(ntot, 0.0);
        radius_cm_.assign(ntot, 0.0);
        lifetime_s_.assign(ntot, 0.0);
        agb_start_s_.assign(ntot, 0.0);

        for (const RawRow &r : rows) {
          int im = -1;
          int iz = -1;
          for (int i = 0; i < nm_; ++i) {
            if (std::abs(m_grid_[static_cast<std::size_t>(i)] - r.m) <= 1.0e-9) {
              im = i;
              break;
            }
          }
          for (int j = 0; j < nz_; ++j) {
            if (std::abs(z_grid_[static_cast<std::size_t>(j)] - r.z) <= 1.0e-11) {
              iz = j;
              break;
            }
          }
          if (im < 0 || iz < 0) {
            root_ok = 0;
            err_msg = "Unmatched (M, Z) entry in parsec_zams.in";
            break;
          }
          // Convert base-10 log columns to linear physical units in row-major (M, Z) order.
          const std::size_t flat = static_cast<std::size_t>(im * nz_ + iz);
          lum_lsun_[flat] = std::pow(10.0, r.log_l);
          teff_k_[flat] = std::pow(10.0, r.log_teff);
          radius_cm_[flat] = std::pow(10.0, r.log_r);
          lifetime_s_[flat] = r.life_s;
          agb_start_s_[flat] = r.agb_s;
        }
      }
    }
  }

  // Step 4: Broadcast load status, grid dimensions, axes, and flat payload buffers from rank 0.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int hdr[3] = {root_ok, nm_, nz_};
    MPI_Bcast(hdr, 3, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
    root_ok = hdr[0];
    nm_ = hdr[1];
    nz_ = hdr[2];
    if (root_ok != 0) {
      const std::size_t ntot = static_cast<std::size_t>(nm_ * nz_);
      if (MyProcessorNumber != ROOT_PROCESSOR) {
        m_grid_.resize(static_cast<std::size_t>(nm_));
        z_grid_.resize(static_cast<std::size_t>(nz_));
        lum_lsun_.resize(ntot);
        teff_k_.resize(ntot);
        radius_cm_.resize(ntot);
        lifetime_s_.resize(ntot);
        agb_start_s_.resize(ntot);
      }
      MPI_Bcast(m_grid_.data(), nm_, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
      MPI_Bcast(z_grid_.data(), nz_, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
      MPI_Bcast(lum_lsun_.data(), static_cast<int>(ntot), MPI_DOUBLE, ROOT_PROCESSOR,
                MPI_COMM_WORLD);
      MPI_Bcast(teff_k_.data(), static_cast<int>(ntot), MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
      MPI_Bcast(radius_cm_.data(), static_cast<int>(ntot), MPI_DOUBLE, ROOT_PROCESSOR,
                MPI_COMM_WORLD);
      MPI_Bcast(lifetime_s_.data(), static_cast<int>(ntot), MPI_DOUBLE, ROOT_PROCESSOR,
                MPI_COMM_WORLD);
      MPI_Bcast(agb_start_s_.data(), static_cast<int>(ntot), MPI_DOUBLE, ROOT_PROCESSOR,
                MPI_COMM_WORLD);
    }
  }
#endif

  // Step 5: Abort uniformly across all ranks on failure; otherwise publish loaded state.
  if (root_ok == 0) {
    ENZO_VFAIL("ParsecZamsTable::ensure_loaded failed: {}\n", err_msg.c_str());
  }
  loaded_ = true;
  return SUCCESS;
}

// Bilinearly interpolates ZAMS stellar properties at (mass_msun [Msun], metallicity [mass
// fraction]). Metallicity is clamped to table bounds; mass outside table bounds aborts unless
// allow_extrapolation is true, applying smooth main-sequence/Eddington scalings. Returns
// ParsecStellarPoint (Lsun, K, cm, s, cm/s^2). Read-only and thread-safe after load.
ParsecStellarPoint ParsecZamsTable::interpolate(double mass_msun, double metallicity,
                                                bool allow_extrapolation) const {
  if (!loaded_ || nm_ < 2 || nz_ < 2) {
    ENZO_FAIL("ParsecZamsTable::interpolate called before ensure_loaded().\n");
  }
  if (!allow_extrapolation && (mass_msun < m_grid_.front() || mass_msun > m_grid_.back())) {
    ENZO_VFAIL(
        "ParsecZamsTable::interpolate: stellar mass {} Msun outside PARSEC bounds [{}, {}] "
        "Msun with extrapolation disabled.\n",
        mass_msun, m_grid_.front(), m_grid_.back());
  }

  const double m_eval = std::max(m_grid_.front(), std::min(m_grid_.back(), mass_msun));
  const double z_eval = std::max(z_grid_.front(), std::min(z_grid_.back(), metallicity));

  const int im = FindLowerBracket(m_grid_, m_eval);
  const int iz = FindLowerBracket(z_grid_, z_eval);

  const double m0 = m_grid_[static_cast<std::size_t>(im)];
  const double m1 = m_grid_[static_cast<std::size_t>(im + 1)];
  const double z0 = z_grid_[static_cast<std::size_t>(iz)];
  const double z1 = z_grid_[static_cast<std::size_t>(iz + 1)];
  const double t = (m1 > m0) ? ((m_eval - m0) / (m1 - m0)) : 0.0;
  const double u = (z1 > z0) ? ((z_eval - z0) / (z1 - z0)) : 0.0;

  auto bilerp = [&](const std::vector<double> &arr) noexcept -> double {
    const double v00 = arr[static_cast<std::size_t>(im * nz_ + iz)];
    const double v01 = arr[static_cast<std::size_t>(im * nz_ + (iz + 1))];
    const double v11 = arr[static_cast<std::size_t>((im + 1) * nz_ + (iz + 1))];
    const double v10 = arr[static_cast<std::size_t>((im + 1) * nz_ + iz)];
    return (1.0 - t) * (1.0 - u) * v00 + (1.0 - t) * u * v01 + t * u * v11 + t * (1.0 - u) * v10;
  };

  ParsecStellarPoint pt{};
  pt.luminosity_lsun = bilerp(lum_lsun_);
  pt.teff_k = bilerp(teff_k_);
  pt.radius_cm = bilerp(radius_cm_);
  pt.lifetime_s = bilerp(lifetime_s_);
  pt.agb_start_s = bilerp(agb_start_s_);

  // Smooth physical scaling if mass_msun lies slightly outside [0.95, 120] Msun:
  //   - Low mass (< 0.95 Msun): L ~ M^3.5, tau ~ M^-2.5, R ~ M^0.8
  //   - Very massive (> 120 Msun, Eddington limit): L ~ M, R ~ M^0.5, tau ~ const
  if (mass_msun > 0.0 && mass_msun < m_grid_.front()) {
    const double ratio = mass_msun / m_grid_.front();
    pt.luminosity_lsun *= std::pow(ratio, 3.5);
    pt.radius_cm *= std::pow(ratio, 0.8);
    pt.teff_k *= std::pow(ratio, 0.475);
    const double t_scale = std::pow(ratio, -2.5);
    pt.lifetime_s *= t_scale;
    pt.agb_start_s *= t_scale;
  } else if (mass_msun > m_grid_.back()) {
    const double ratio = mass_msun / m_grid_.back();
    pt.luminosity_lsun *= ratio;
    pt.radius_cm *= std::sqrt(ratio);
  }

  const double m_eff = std::max(1.0e-3, mass_msun);
  pt.surface_gravity_cgs = (pt.radius_cm > 0.0)
                               ? (GravConst * (m_eff * SolarMass) / (pt.radius_cm * pt.radius_cm))
                               : 0.0;
  return pt;
}

// =====================================================================
// Ostar2002Table & Planck Blackbody Evaluators
// =====================================================================

Ostar2002Table &Ostar2002Table::instance() noexcept {
  static Ostar2002Table tbl;
  return tbl;
}

// Resets the loaded flag, grid dimensions, axis vectors, and all six OSTAR2002 band arrays.
void Ostar2002Table::clear() noexcept {
  loaded_ = false;
  nt_ = 0;
  ng_ = 0;
  nz_ = 0;
  teff_grid_.clear();
  g_grid_.clear();
  z_solar_grid_.clear();
  for (auto &v : band_flux_) {
    v.clear();
  }
}

// Loads and broadcasts the six un-logged April-2020 OSTAR2002 stellar atmosphere flux tables.
//
// Purpose & pipeline role:
//   Populates the process-wide Ostar2002Table singleton with ionizing photon-flux bands
//   (q0, q1, q2) and non-ionizing energy-flux bands (LW, FUV, IR) used by radiative transfer
//   and FUV photoelectric heating routines.
//
// Table schema & storage layout:
//   Each ASCII file maps (Teff [K], log10(g [cm/s^2])) across ten fixed metallicity columns
//   expressed in Z / Zsun_OSTAR2002. Surface gravities are converted to linear cgs units and
//   stored in row-major order as `band_flux_[b][(it * ng_ + ig) * nz_ + iz]`.
//
// Algorithm steps:
//   Step 1: Return immediately if already loaded.
//   Step 2: On ROOT_PROCESSOR, init the 10-point metallicity axis and parse each band file.
//   Step 3: Build sorted unique (Teff, linear g) grids from band 0 (q0_photon_rates).
//   Step 4: Validate nt_ * ng_ rows and scatter the 10 metallicity columns into flat 3D arrays.
//   Step 5: Broadcast status header, dimensions, axes, and all six band arrays via MPI_Bcast.
//   Step 6: Abort uniformly across all ranks on any I/O or format error; else mark loaded.
//
// MPI / OpenMP residency & invariants:
//   Collective initialization across MPI ranks (rank 0 performs all disk reads). Read-only
//   and safe for concurrent host OpenMP queries once SUCCESS is returned.
int Ostar2002Table::ensure_loaded(const std::string &preferred_dir) {
  // Step 1: Skip initialization once all six band tables are resident.
  if (loaded_) {
    return SUCCESS;
  }

  static constexpr const char *kBandFiles[6] = {
      "q0_photon_rates.in", "q1_photon_rates.in",  "q2_photon_rates.in",
      "LW_energy_rates.in", "FUV_energy_rates.in", "IR_energy_rates.in",
  };
  static constexpr double kDefaultZGrid[10] = {0.0, 0.001, 0.01, 0.02, 1.0 / 30.0,
                                               0.1, 0.2,   0.5,  1.0,  2.0};

  int root_ok = 1;
  std::string err_msg;

  // Step 2: Load each band file sequentially on ROOT_PROCESSOR across the fixed 10-Z grid.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    z_solar_grid_.assign(kDefaultZGrid, kDefaultZGrid + 10);
    nz_ = 10;

    for (int b = 0; b < 6 && root_ok != 0; ++b) {
      const std::string path = ResolveIndividualStarTablePath(kBandFiles[b], preferred_dir);
      std::FILE *fp = std::fopen(path.c_str(), "r");
      if (fp == nullptr) {
        root_ok = 0;
        err_msg = std::string("Failed to open ") + path;
        break;
      }

      struct Row {
        double t;
        double log_g;
        double vals[10];
      };
      std::vector<Row> rows;
      char line[MAX_LINE_LENGTH];
      while (std::fgets(line, sizeof(line), fp) != nullptr) {
        const char *p = line;
        while (*p == ' ' || *p == '\t') {
          ++p;
        }
        if (*p == '\0' || *p == '#' || *p == '\r' || *p == '\n') {
          continue;
        }
        Row r{};
        const int nread =
            std::sscanf(p, "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &r.t, &r.log_g,
                        &r.vals[0], &r.vals[1], &r.vals[2], &r.vals[3], &r.vals[4], &r.vals[5],
                        &r.vals[6], &r.vals[7], &r.vals[8], &r.vals[9]);
        if (nread == 12) {
          rows.push_back(r);
        }
      }
      std::fclose(fp);

      // Step 3: Derive sorted unique Teff and linear surface-gravity axes from band 0.
      if (b == 0) {
        for (const Row &r : rows) {
          if (std::find_if(teff_grid_.begin(), teff_grid_.end(), [&](double x) {
                return std::abs(x - r.t) <= 1.0e-6;
              }) == teff_grid_.end()) {
            teff_grid_.push_back(r.t);
          }
          const double g_lin = std::pow(10.0, r.log_g);
          if (std::find_if(g_grid_.begin(), g_grid_.end(), [&](double x) {
                return std::abs(x - g_lin) <= 1.0e-6 * g_lin;
              }) == g_grid_.end()) {
            g_grid_.push_back(g_lin);
          }
        }
        std::sort(teff_grid_.begin(), teff_grid_.end());
        std::sort(g_grid_.begin(), g_grid_.end());
        nt_ = static_cast<int>(teff_grid_.size());
        ng_ = static_cast<int>(g_grid_.size());
      }

      // Step 4: Verify rectangular (Teff, g) coverage and populate flattened band buffer.
      if (nt_ < 2 || ng_ < 2 || static_cast<int>(rows.size()) != nt_ * ng_) {
        root_ok = 0;
        err_msg = std::string("Malformed OSTAR2002 grid dimensions in ") + path;
        break;
      }

      band_flux_[b].assign(static_cast<std::size_t>(nt_ * ng_ * nz_), 0.0);
      for (const Row &r : rows) {
        int it = -1;
        int ig = -1;
        const double g_lin = std::pow(10.0, r.log_g);
        for (int i = 0; i < nt_; ++i) {
          if (std::abs(teff_grid_[static_cast<std::size_t>(i)] - r.t) <= 1.0e-6) {
            it = i;
            break;
          }
        }
        for (int j = 0; j < ng_; ++j) {
          if (std::abs(g_grid_[static_cast<std::size_t>(j)] - g_lin) <= 1.0e-6 * g_lin) {
            ig = j;
            break;
          }
        }
        if (it < 0 || ig < 0) {
          root_ok = 0;
          err_msg = std::string("Unmatched (Teff, log g) row in ") + path;
          break;
        }
        for (int iz = 0; iz < nz_; ++iz) {
          band_flux_[b][static_cast<std::size_t>((it * ng_ + ig) * nz_ + iz)] = r.vals[iz];
        }
      }
    }
  }

  // Step 5: Broadcast status, dimensions, axes, and contiguous band buffers across all ranks.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int hdr[4] = {root_ok, nt_, ng_, nz_};
    MPI_Bcast(hdr, 4, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
    root_ok = hdr[0];
    nt_ = hdr[1];
    ng_ = hdr[2];
    nz_ = hdr[3];
    if (root_ok != 0) {
      const std::size_t ntot = static_cast<std::size_t>(nt_ * ng_ * nz_);
      if (MyProcessorNumber != ROOT_PROCESSOR) {
        teff_grid_.resize(static_cast<std::size_t>(nt_));
        g_grid_.resize(static_cast<std::size_t>(ng_));
        z_solar_grid_.resize(static_cast<std::size_t>(nz_));
        for (auto &v : band_flux_) {
          v.resize(ntot);
        }
      }
      MPI_Bcast(teff_grid_.data(), nt_, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
      MPI_Bcast(g_grid_.data(), ng_, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
      MPI_Bcast(z_solar_grid_.data(), nz_, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
      for (int b = 0; b < 6; ++b) {
        MPI_Bcast(band_flux_[b].data(), static_cast<int>(ntot), MPI_DOUBLE, ROOT_PROCESSOR,
                  MPI_COMM_WORLD);
      }
    }
  }
#endif

  // Step 6: Fail collectively if rank-0 load failed; otherwise mark singleton loaded.
  if (root_ok == 0) {
    ENZO_VFAIL("Ostar2002Table::ensure_loaded failed: {}\n", err_msg.c_str());
  }
  loaded_ = true;
  return SUCCESS;
}

// Attempts trilinear interpolation of surface flux for `band` at (teff_k [K], g_cgs [cm/s^2],
// metallicity [mass fraction], clamped in Z / Zsun_OSTAR2002). Returns false if unloaded,
// outside (Teff, g) table bounds, or bordering an unpopulated zero Eddington-limit corner so
// callers fall back to Planck blackbody rates. Read-only and thread-safe on host after load.
bool Ostar2002Table::try_interpolate_surface_flux(OstarBand band, double teff_k, double g_cgs,
                                                  double metallicity,
                                                  double &flux_out) const noexcept {
  if (!loaded_ || nt_ < 2 || ng_ < 2 || nz_ < 2) {
    return false;
  }
  if (teff_k < teff_grid_.front() || teff_k > teff_grid_.back() || g_cgs < g_grid_.front() ||
      g_cgs > g_grid_.back()) {
    return false;
  }

  const double z_rel =
      std::max(z_solar_grid_.front(),
               std::min(z_solar_grid_.back(), metallicity / enzo::phys::Zsun_OSTAR2002));

  const int it = FindLowerBracket(teff_grid_, teff_k);
  const int ig = FindLowerBracket(g_grid_, g_cgs);
  const int iz = FindLowerBracket(z_solar_grid_, z_rel);

  const auto &arr = band_flux_[static_cast<int>(band)];
  auto at = [&](int ti, int gi, int zi) noexcept -> double {
    return arr[static_cast<std::size_t>((ti * ng_ + gi) * nz_ + zi)];
  };

  // Unpopulated Eddington-limit (Teff, log g) grid points in the April-2020 un-logged OSTAR2002
  // tables are stored as 0.0000E+00.
  const double c000 = at(it, ig, iz);
  const double c010 = at(it, ig + 1, iz);
  const double c110 = at(it + 1, ig + 1, iz);
  const double c100 = at(it + 1, ig, iz);
  const double c001 = at(it, ig, iz + 1);
  const double c011 = at(it, ig + 1, iz + 1);
  const double c111 = at(it + 1, ig + 1, iz + 1);
  const double c101 = at(it + 1, ig, iz + 1);
  if (c000 <= 0.0 || c010 <= 0.0 || c110 <= 0.0 || c100 <= 0.0 || c001 <= 0.0 || c011 <= 0.0 ||
      c111 <= 0.0 || c101 <= 0.0) {
    return false;
  }

  const double t =
      (teff_k - teff_grid_[static_cast<std::size_t>(it)]) /
      (teff_grid_[static_cast<std::size_t>(it + 1)] - teff_grid_[static_cast<std::size_t>(it)]);
  const double u =
      (g_cgs - g_grid_[static_cast<std::size_t>(ig)]) /
      (g_grid_[static_cast<std::size_t>(ig + 1)] - g_grid_[static_cast<std::size_t>(ig)]);
  const double v = (z_rel - z_solar_grid_[static_cast<std::size_t>(iz)]) /
                   (z_solar_grid_[static_cast<std::size_t>(iz + 1)] -
                    z_solar_grid_[static_cast<std::size_t>(iz)]);

  flux_out = (1.0 - t) * (1.0 - u) * (1.0 - v) * c000 + (1.0 - t) * u * (1.0 - v) * c010 +
             t * u * (1.0 - v) * c110 + t * (1.0 - u) * (1.0 - v) * c100 +
             (1.0 - t) * (1.0 - u) * v * c001 + (1.0 - t) * u * v * c011 + t * u * v * c111 +
             t * (1.0 - u) * v * c101;
  return true;
}

// Returns the Planck photon surface flux above e_min_ev [eV] at teff_k [K] scaled by 1/pi to
// match the OSTAR2002 q0..q2 table normalization (scaled by 4 * pi * R^2 in evaluate_bands).
double BlackBodyPhotonSurfaceFlux(double teff_k, double e_min_ev) noexcept {
  if (!(teff_k > 0.0)) {
    return 0.0;
  }
  // Surface flux = pi * B_photon = 2 * pi * (kT)^3 / (h^3 c^2) * Integral_x^\infty u^2/(e^u-1) du
  // Note: OSTAR2002 q0..q2 tables store 2 * (kT)^3 / (h^3 c^2) * I(x) (multiplied by 4*pi*R^2,
  // matching donor IndividualStarComputeIonizingRates convention where factors were fit).
  const double kt = kboltz * teff_k;
  const double x = (e_min_ev * erg_eV) / kt;
  const double pref = 2.0 * (kt * kt * kt) / (h_planck * h_planck * h_planck * clight * clight);
  return pref * EvalOneSidedBlackBodyPhotonSeries(x);
}

// Returns the mean photon energy [eV] of a Planck blackbody at teff_k [K] above e_min_ev [eV],
// switching to the asymptotic Wien limit E_min + kT when x = E_min / kT > 200.
double BlackBodyAveragePhotonEnergyEv(double teff_k, double e_min_ev) noexcept {
  if (!(teff_k > 0.0)) {
    return e_min_ev;
  }
  const double kt = kboltz * teff_k;
  const double x = (e_min_ev * erg_eV) / kt;
  if (x > 200.0) {
    // Asymptotic Wien limit: <E> -> E_min + kT
    return e_min_ev + kt * eV_erg;
  }
  const double u_sum = EvalOneSidedBlackBodyEnergySeries(x);
  const double n_sum = EvalOneSidedBlackBodyPhotonSeries(x);
  if (!(n_sum > 0.0)) {
    return e_min_ev + kt * eV_erg;
  }
  return (u_sum / n_sum) * kt * eV_erg;
}

// Returns Planck energy surface flux integrated over [e_min_ev, e_max_ev] [eV] at teff_k [K],
// normalized by 1/pi to match OSTAR2002 energy-band tables (units: erg cm^-2 s^-1).
double BlackBodyBandSurfaceFlux(double teff_k, double e_min_ev, double e_max_ev) noexcept {
  if (!(teff_k > 0.0) || !(e_max_ev > e_min_ev)) {
    return 0.0;
  }
  const double kt = kboltz * teff_k;
  const double x1 = (e_min_ev * erg_eV) / kt;
  const double x2 = (e_max_ev * erg_eV) / kt;
  const double pref =
      2.0 * (kt * kt * kt * kt) / (h_planck * h_planck * h_planck * clight * clight);
  const double diff =
      std::max(0.0, EvalOneSidedBlackBodyEnergySeries(x1) - EvalOneSidedBlackBodyEnergySeries(x2));
  return pref * diff;
}

// Evaluates six radiative emission bands for a star given (teff_k [K], radius_cm [cm],
// g_cgs [cm/s^2], metallicity [mass fraction]). Uses OSTAR2002 trilinear interpolation when
// enabled and populated, falling back to Planck blackbody fluxes scaled by params.bb_*_factors
// (indexed below vs at/above min_teff_k()). Returns HI/HeI/HeII photon rates [s^-1] & mean
// energies [eV], plus disjoint LW/FUV/IR luminosities [erg/s] and photon rates [s^-1].
MultiBandStarRates Ostar2002Table::evaluate_bands(double teff_k, double radius_cm, double g_cgs,
                                                  double metallicity,
                                                  const IndividualStarParams &params) const {
  MultiBandStarRates out{};
  if (!(teff_k > 0.0) || !(radius_cm > 0.0)) {
    return out;
  }

  const double area = 4.0 * pi * radius_cm * radius_cm;
  const bool use_ostar = (params.blackbody_only == 0 && loaded_);
  const int bb_idx = (teff_k < min_teff_k()) ? 0 : 1;

  // 1. Ionizing bands (HI, HeI, HeII)
  double q0_f = 0.0, q1_f = 0.0, q2_f = 0.0;
  if (!(use_ostar &&
        try_interpolate_surface_flux(OstarBand::kQ0HI, teff_k, g_cgs, metallicity, q0_f) &&
        try_interpolate_surface_flux(OstarBand::kQ1HeI, teff_k, g_cgs, metallicity, q1_f) &&
        try_interpolate_surface_flux(OstarBand::kQ2HeII, teff_k, g_cgs, metallicity, q2_f))) {
    q0_f = BlackBodyPhotonSurfaceFlux(teff_k, HI_ionizing_energy_eV);
    q1_f = BlackBodyPhotonSurfaceFlux(teff_k, HeI_ionizing_energy_eV);
    q2_f = BlackBodyPhotonSurfaceFlux(teff_k, HeII_ionizing_energy_eV);
    if (params.blackbody_only == 0) {
      q0_f *= static_cast<double>(params.bb_q0_factors[bb_idx]);
      q1_f *= static_cast<double>(params.bb_q1_factors[bb_idx]);
      q2_f *= static_cast<double>(params.bb_q2_factors[bb_idx]);
    }
  }
  out.q_hi_photons_s = area * q0_f;
  out.q_hei_photons_s = area * q1_f;
  out.q_heii_photons_s = area * q2_f;
  out.e_hi_ev = BlackBodyAveragePhotonEnergyEv(teff_k, HI_ionizing_energy_eV);
  out.e_hei_ev = BlackBodyAveragePhotonEnergyEv(teff_k, HeI_ionizing_energy_eV);
  out.e_heii_ev = BlackBodyAveragePhotonEnergyEv(teff_k, HeII_ionizing_energy_eV);

  // 2. LW band [11.2, 13.5984] eV
  double lw_f = 0.0;
  if (!(use_ostar &&
        try_interpolate_surface_flux(OstarBand::kLWEnergy, teff_k, g_cgs, metallicity, lw_f))) {
    lw_f = BlackBodyBandSurfaceFlux(teff_k, LW_threshold_energy_eV, HI_ionizing_energy_eV);
    if (params.blackbody_only == 0) {
      lw_f *= static_cast<double>(params.bb_lw_factors[bb_idx]);
    }
  }
  out.l_lw_erg_s = area * lw_f;
  out.q_lw_photons_s = out.l_lw_erg_s / (LW_photon_energy_eV * erg_eV);

  // 3. FUV band strictly bounded to [5.6, 11.2] eV (disjoint from the [11.2, 13.6] eV LW band).
  double fuv_f = 0.0;
  if (!(use_ostar &&
        try_interpolate_surface_flux(OstarBand::kFUVEnergy, teff_k, g_cgs, metallicity, fuv_f))) {
    fuv_f = BlackBodyBandSurfaceFlux(teff_k, FUV_threshold_energy_eV, LW_threshold_energy_eV);
    if (params.blackbody_only == 0) {
      fuv_f *= static_cast<double>(params.bb_fuv_factors[bb_idx]);
    }
  }
  out.l_fuv_erg_s = area * fuv_f;
  out.q_fuv_photons_s = out.l_fuv_erg_s / (FUV_photon_energy_eV * erg_eV);

  // 4. IR band [0.76, 5.6] eV
  double ir_f = 0.0;
  if (!(use_ostar &&
        try_interpolate_surface_flux(OstarBand::kIREnergy, teff_k, g_cgs, metallicity, ir_f))) {
    ir_f = BlackBodyBandSurfaceFlux(teff_k, IR_threshold_energy_eV, FUV_threshold_energy_eV);
    if (params.blackbody_only == 0) {
      ir_f *= static_cast<double>(params.bb_ir_factors[bb_idx]);
    }
  }
  out.l_ir_erg_s = area * ir_f;
  out.q_ir_photons_s = out.l_ir_erg_s / (IR_photon_energy_eV * erg_eV);
  return out;
}

// Evaluates lifetime-averaged radiative emission rates for metal-free Pop III stars from the
// Heger & Woosley (2010) piecewise log-cubic fits (10-100 Msun, split at 35 Msun, linear mass
// extrapolation above 100 Msun). Divides total emitted photons by lifetime_s [s] to produce
// HI/HeI/HeII/LW/FUV/IR photon rates [s^-1], band luminosities [erg/s], and mean ionizing
// photon energies [eV]. Pure stateless host function.
MultiBandStarRates ComputePopIIIHegerWoosley2010Rates(double birth_mass_msun,
                                                      double lifetime_s) noexcept {
  MultiBandStarRates out{};
  if (!(birth_mass_msun >= 10.0) || !(lifetime_s > 0.0)) {
    return out;
  }
  const double m_fit = std::min(birth_mass_msun, 100.0);
  const double x = std::log10(m_fit);
  const double x2 = x * x;
  const double x3 = x2 * x;

  // Log-cubic fits to lifetime-integrated photon yields in bands: HI(0), HeI(1), HeII(2),
  // LW(3), IR(4), and FUV(7), split at 35 Msun.
  double q_tot[8] = {};
  if (m_fit < 35.0) {
    q_tot[0] = std::pow(10.0, -1.2618 * x3 + 4.8613 * x2 - 4.4976 * x + 63.507);
    q_tot[1] = std::pow(10.0, -0.10090 * x3 - 0.22907 * x2 + 3.3247 * x + 58.788);
    q_tot[2] = std::pow(10.0, 3.7096 * x3 - 16.701 * x2 + 28.367 * x + 43.733);
    q_tot[3] = std::pow(10.0, -1.8868 * x3 + 7.6565 * x2 - 8.9860 * x + 65.457);
    q_tot[4] = std::pow(10.0, -2.7242 * x3 + 11.538 * x2 - 15.151 * x + 68.400);
    q_tot[7] = std::pow(10.0, -2.3146 * x3 + 9.6461 * x2 - 12.168 * x + 67.769);
  } else {
    q_tot[0] = std::pow(10.0, 1.6675 * x3 - 9.1524 * x2 + 17.875 * x + 51.583);
    q_tot[1] = std::pow(10.0, 0.41553 * x3 - 2.8421 * x2 + 7.5444 * x + 56.596);
    q_tot[2] = std::pow(10.0, 0.31015 * x3 - 3.1192 * x2 + 10.218 * x + 51.874);
    q_tot[3] = std::pow(10.0, 4.7327 * x3 - 25.093 * x2 + 45.244 * x + 35.422);
    q_tot[4] = std::pow(10.0, -33.190 * x3 + 173.86 * x2 - 299.88 * x + 233.27);
    q_tot[7] = std::pow(10.0, -1.3126 * x3 + 6.2667 * x2 - 8.4472 * x + 66.389);
  }

  // Scale photon yields linearly with mass above the 100 Msun fit ceiling, then time-average.
  if (birth_mass_msun > 100.0) {
    const double scale = birth_mass_msun / 100.0;
    for (double &v : q_tot) {
      v *= scale;
    }
  }
  const double inv_life = 1.0 / lifetime_s;
  out.q_hi_photons_s = q_tot[0] * inv_life;
  out.q_hei_photons_s = q_tot[1] * inv_life;
  out.q_heii_photons_s = q_tot[2] * inv_life;
  out.q_lw_photons_s = q_tot[3] * inv_life;
  out.q_ir_photons_s = q_tot[4] * inv_life;
  out.q_fuv_photons_s = q_tot[7] * inv_life;

  // Compute mean ionizing photon energies [eV] and non-ionizing band luminosities [erg/s].
  out.e_hi_ev = std::pow(10.0, 7.1694e-4 * x3 - 5.2935e-2 * x2 + 2.5684e-1 * x + 1.0847);
  out.e_hei_ev = std::pow(10.0, -6.5004e-3 * x3 + 5.8389e-3 * x2 + 9.5175e-2 * x + 1.3787);
  out.e_heii_ev = std::pow(10.0, -9.2050e-4 * x3 - 5.7004e-3 * x2 + 5.5792e-2 * x + 1.7217);
  out.l_lw_erg_s = out.q_lw_photons_s * (LW_photon_energy_eV * erg_eV);
  out.l_ir_erg_s = out.q_ir_photons_s * (IR_photon_energy_eV * erg_eV);
  out.l_fuv_erg_s = out.q_fuv_photons_s * (FUV_photon_energy_eV * erg_eV);
  return out;
}

// =====================================================================
// Bug-Fixed IMF Lookup Table
// =====================================================================

void ImfLookupTable::clear() noexcept {
  initialized_ = false;
  cdf_.clear();
}

// Evaluates unnormalized dN / d(log10 M) at m_msun [Msun] for the selected IMF type:
// 0 = Salpeter (1955), 1 = Chabrier (2003) single-star lognormal + power law,
// 2 = Kroupa (2001) continuous three-segment power law, and 3 = Pop III Larson power law with
// exponential low-mass cutoff. Pure stateless host helper.
double ImfLookupTable::evaluate_dn_dlog10m(int imf_type, double m_msun,
                                           const IndividualStarParams &params,
                                           double pop3_char_mass_msun, double pop3_slope) noexcept {
  if (!(m_msun > 0.0)) {
    return 0.0;
  }
  if (imf_type == 0) {
    // Salpeter (1955): dN / d(log10 M) ~ M^salpeter_slope (default -1.35 -> dN/dM ~ M^-2.35)
    return std::pow(m_msun, static_cast<double>(params.salpeter_slope));
  }
  if (imf_type == 1) {
    // Chabrier (2003, PASP 115, 763, Table 1 single-star IMF):
    //   m <= 1 Msun: xi(log10 m) = 0.158 * exp(-(log10(m) - log10(0.08))^2 / (2 * 0.69^2))
    //   m >  1 Msun: xi(log10 m) = A_chab * m^-1.3 (continuous at m = 1 Msun!)
    const double log_m0 = std::log10(0.08);
    constexpr double sigma = 0.69;
    if (m_msun <= 1.0) {
      const double d = std::log10(m_msun) - log_m0;
      return 0.158 * std::exp(-0.5 * (d * d) / (sigma * sigma));
    }
    const double a_chab = 0.158 * std::exp(-0.5 * (log_m0 * log_m0) / (sigma * sigma));
    return a_chab * std::pow(m_msun, -1.3);
  }
  if (imf_type == 2) {
    // Kroupa (2001, MNRAS 322, 231):
    //   dN / dM = C_i * M^alpha_i (default alpha = -0.3, -1.3, -2.3)
    //   => dN / d(log10 M) = ln(10) * M * dN/dM = ln(10) * C_i * M^(alpha_i + 1)
    //   with exact continuity factors at M = 0.08 and M = 0.5 Msun!
    const double a1 = static_cast<double>(params.kroupa_alpha1);
    const double a2 = static_cast<double>(params.kroupa_alpha2);
    const double a3 = static_cast<double>(params.kroupa_alpha3);
    const double c3 = 1.0;
    const double c2 = c3 * std::pow(0.5, a3 - a2);
    const double c1 = c2 * std::pow(0.08, a2 - a1);
    if (m_msun < 0.08) {
      return c1 * std::pow(m_msun, a1 + 1.0);
    }
    if (m_msun < 0.5) {
      return c2 * std::pow(m_msun, a2 + 1.0);
    }
    return c3 * std::pow(m_msun, a3 + 1.0);
  }
  // Pop III Larson-power-law IMF (imf_type == 3)
  constexpr double kCutoffExp = 1.6;
  return std::pow(m_msun, pop3_slope) *
         std::exp(-std::pow(pop3_char_mass_msun / m_msun, kCutoffExp));
}

// Builds a normalized cumulative distribution function (CDF) over kNumEntries uniformly spaced
// log10(M / Msun) knots on [lower_mass_msun, upper_mass_msun] via composite Simpson quadrature.
// Aborts on invalid bounds or zero integral; must run before concurrent sample_mass_msun calls.
void ImfLookupTable::initialize(int imf_type, double lower_mass_msun, double upper_mass_msun,
                                const IndividualStarParams &params, double pop3_char_mass_msun,
                                double pop3_slope) {
  if (!(lower_mass_msun > 0.0) || !(upper_mass_msun > lower_mass_msun)) {
    ENZO_VFAIL("ImfLookupTable::initialize: invalid bounds [{}, {}] Msun.\n", lower_mass_msun,
               upper_mass_msun);
  }
  m_min_ = lower_mass_msun;
  m_max_ = upper_mass_msun;
  log10_m_min_ = std::log10(lower_mass_msun);
  const double log10_m_max = std::log10(upper_mass_msun);
  d_log10_m_ = (log10_m_max - log10_m_min_) / static_cast<double>(kNumEntries - 1);

  // Integrate dN / d(log10 M) across each log-mass interval using Simpson's rule.
  cdf_.assign(static_cast<std::size_t>(kNumEntries), 0.0);
  double f_a =
      evaluate_dn_dlog10m(imf_type, lower_mass_msun, params, pop3_char_mass_msun, pop3_slope);
  double accum = 0.0;
  for (int i = 1; i < kNumEntries; ++i) {
    const double la = log10_m_min_ + static_cast<double>(i - 1) * d_log10_m_;
    const double lb = log10_m_min_ + static_cast<double>(i) * d_log10_m_;
    const double m_mid = std::pow(10.0, 0.5 * (la + lb));
    const double m_b = std::pow(10.0, lb);
    const double f_mid =
        evaluate_dn_dlog10m(imf_type, m_mid, params, pop3_char_mass_msun, pop3_slope);
    const double f_b = evaluate_dn_dlog10m(imf_type, m_b, params, pop3_char_mass_msun, pop3_slope);
    accum += (d_log10_m_ / 6.0) * (f_a + 4.0 * f_mid + f_b);
    cdf_[static_cast<std::size_t>(i)] = accum;
    f_a = f_b;
  }

  // Normalize CDF to exact [0, 1] endpoints so boundary draws clamp cleanly.
  if (!(accum > 0.0)) {
    ENZO_FAIL("ImfLookupTable::initialize: zero total IMF integral.\n");
  }
  const double inv_tot = 1.0 / accum;
  for (double &v : cdf_) {
    v *= inv_tot;
  }
  cdf_.front() = 0.0;
  cdf_.back() = 1.0;
  initialized_ = true;
}

// Inverts the precomputed log-spaced IMF CDF at uniform deviate u01 in [0, 1] using binary
// search and linear interpolation in log10(M / Msun), clamped to [m_min_, m_max_] [Msun].
// Read-only and thread-safe after initialize().
double ImfLookupTable::sample_mass_msun(double u01) const noexcept {
  if (!initialized_ || cdf_.size() < 2) {
    return m_min_;
  }
  if (u01 <= 0.0) {
    return m_min_;
  }
  if (u01 >= 1.0) {
    return m_max_;
  }
  auto it = std::upper_bound(cdf_.begin(), cdf_.end(), u01);
  const int idx = std::max(0, std::min(kNumEntries - 2, static_cast<int>(it - cdf_.begin()) - 1));
  const double c0 = cdf_[static_cast<std::size_t>(idx)];
  const double c1 = cdf_[static_cast<std::size_t>(idx + 1)];
  const double frac = (c1 > c0) ? ((u01 - c0) / (c1 - c0)) : 0.0;
  const double log10_m = log10_m_min_ + (static_cast<double>(idx) + frac) * d_log10_m_;
  return std::max(m_min_, std::min(m_max_, std::pow(10.0, log10_m)));
}

ImfLookupTable &PrimaryImfTable() noexcept {
  static ImfLookupTable tbl;
  return tbl;
}

ImfLookupTable &PopIIIImfTable() noexcept {
  static ImfLookupTable tbl;
  return tbl;
}

// =====================================================================
// Pop III C/Fe Threshold, Cummings+2019 WD IFMR, Winds, & SNIa DTD
// =====================================================================

bool IsAbovePopIIIChiakiThreshold(double c_mass_frac, double fe_mass_frac,
                                  double h_mass_frac) noexcept {
  // Chiaki, Susa & Hirano (2017, MNRAS 472, L115):
  //   10^([C/H] - 2.30) + 10^([Fe/H]) >= 10^-5.07 => Pop II (above critical threshold).
  if (!(h_mass_frac > 0.0)) {
    return false;
  }
  const double h_num = h_mass_frac / enzo::chem::AtomicWeightAmu(1);
  if (!(h_num > 0.0)) {
    return false;
  }

  const double eps_h_sun = enzo::chem::SolarLogAbundance(1, 0);
  const double c_h_sun = enzo::chem::SolarLogAbundance(6, 0) - eps_h_sun;
  const double fe_h_sun = enzo::chem::SolarLogAbundance(26, 0) - eps_h_sun;

  double sum_criterion = 0.0;
  if (c_mass_frac > 0.0) {
    const double c_num = c_mass_frac / enzo::chem::AtomicWeightAmu(6);
    const double bracket_c_h = std::log10(c_num / h_num) - c_h_sun;
    sum_criterion += std::pow(10.0, bracket_c_h - 2.30);
  }
  if (fe_mass_frac > 0.0) {
    const double fe_num = fe_mass_frac / enzo::chem::AtomicWeightAmu(26);
    const double bracket_fe_h = std::log10(fe_num / h_num) - fe_h_sun;
    sum_criterion += std::pow(10.0, bracket_fe_h);
  }

  const double threshold = std::pow(10.0, -5.07);
  return sum_criterion >= threshold;
}

// Evaluates the Cummings et al. (2019, ApJ 871, L18) MIST piecewise-linear initial-final mass
// relation mapping progenitor birth mass [Msun] to white dwarf remnant mass [Msun].
double ComputeCummings2019WDMassMsun(double birth_mass_msun) noexcept {
  // Cummings et al. (2019, ApJ 871, L18) MIST initial-final mass relation
  // (continuous across the M = 3.60 Msun piecewise knot).
  if (birth_mass_msun < 2.85) {
    return 0.080 * birth_mass_msun + 0.489;
  }
  if (birth_mass_msun <= 3.60) {
    return 0.187 * birth_mass_msun + 0.184;
  }
  return 0.107 * birth_mass_msun + 0.471;
}

// Computes the Leitherer, Robert & Drissen (1992) stellar wind terminal velocity [km/s] from
// birth mass [Msun], luminosity [Lsun], effective temperature [K], and metallicity fraction
// (clamped below at 1e-6 * Zsun_Legacy).
double ComputeLeitherer1992WindVelocityKms(double birth_mass_msun, double lum_lsun, double teff_k,
                                           double metallicity) noexcept {
  if (!(birth_mass_msun > 0.0) || !(lum_lsun > 0.0) || !(teff_k > 0.0)) {
    return 0.0;
  }
  const double z_ratio = std::max(1.0e-6, metallicity / enzo::phys::Zsun_Legacy);
  const double log_v = 1.23 - 0.30 * std::log10(lum_lsun) + 0.55 * std::log10(birth_mass_msun) +
                       0.64 * std::log10(teff_k) + 0.13 * std::log10(z_ratio);
  return std::pow(10.0, log_v);
}

// Computes the Leitherer, Robert & Drissen (1992) radiation-driven wind mass-loss rate [Msun/s]
// from birth mass [Msun], luminosity [Lsun], effective temperature [K], and metallicity mass
// fraction (clamped below at 1e-6 * Zsun_Legacy).
double ComputeLeitherer1992WindMassLossMsunPerSec(double birth_mass_msun, double lum_lsun,
                                                  double teff_k, double metallicity) noexcept {
  if (!(birth_mass_msun > 0.0) || !(lum_lsun > 0.0) || !(teff_k > 0.0)) {
    return 0.0;
  }
  const double z_ratio = std::max(1.0e-6, metallicity / enzo::phys::Zsun_Legacy);
  const double log_mdot = -24.06 + 2.45 * std::log10(lum_lsun) -
                          1.10 * std::log10(birth_mass_msun) + 1.31 * std::log10(teff_k) +
                          0.80 * std::log10(z_ratio);
  return std::pow(10.0, log_mdot) / yr_s;
}

// Evaluates the Ruiter et al. (2011) Type Ia supernova delay-time distribution [yr^-1 Msun^-1]
// at age_yr [yr] via log10-linear interpolation over 45 monotonic knots spanning [0, 14] Gyr
// (channel: 0=Total, 1=DDS, 2=sCh, 3=SDS, 4=HeRS). Extrapolates log-linearly past 14 Gyr;
// returns 0 for invalid channel or negative age. Pure thread-safe host function.
double Ruiter2011SNIaDTD(double age_yr, int channel) noexcept {
  if (channel < 0 || channel >= 5) {
    return 0.0;
  }
  // Strictly monotonic 45-knot time grid [Gyr] for Ruiter et al. (2011) SNIa delay-time channels:
  // avoids duplicate knots that could divide 0/0 -> NaN.
  static constexpr int kNumKnots = 45;
  static constexpr double kTimesGyr[kNumKnots] = {
      0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6,  0.7,  0.8,  0.9,  1.0,  1.1,  1.2,  1.3,  1.4,
      1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.5,  3.0,  3.5,  4.0,  4.5,  5.0,  5.5,  6.0,  6.5,
      7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0, 10.5, 11.0, 11.5, 12.0, 12.5, 13.0, 13.5, 14.0};

  static constexpr double kLogRates[5][kNumKnots] = {
      // Channel 0: total SN Ia delay-time rate (log10 [yr^-1 Msun^-1])
      {-12.823, -12.647, -12.309, -12.213, -12.377, -12.551, -12.637, -12.558, -12.393,
       -12.349, -12.375, -12.456, -12.536, -12.614, -12.687, -12.735, -12.779, -12.822,
       -12.864, -12.902, -12.942, -13.098, -13.201, -13.336, -13.436, -13.498, -13.615,
       -13.645, -13.705, -13.757, -13.821, -13.879, -13.950, -14.019, -14.068, -14.150,
       -14.217, -14.204, -14.212, -14.276, -14.384, -14.385, -14.487, -14.727, -14.946},
      // Channel 1: double-degenerate scenario (DDS) delay-time rate
      {-12.946, -12.946, -12.571, -12.366, -12.485, -12.605, -12.724, -12.844, -12.924,
       -12.982, -13.040, -13.097, -13.155, -13.206, -13.243, -13.279, -13.316, -13.353,
       -13.389, -13.411, -13.429, -13.515, -13.602, -13.688, -13.725, -13.783, -13.934,
       -13.957, -13.971, -14.024, -14.099, -14.162, -14.226, -14.265, -14.301, -14.413,
       -14.465, -14.449, -14.447, -14.478, -14.530, -14.570, -14.634, -14.817, -15.000},
      // Channel 2: sub-Chandrasekhar double-detonation (sCh) delay-time rate
      {-13.449, -12.956, -12.656, -12.762, -13.145, -14.330, -13.701, -12.934, -12.566,
       -12.479, -12.494, -12.581, -12.668, -12.755, -12.842, -12.894, -12.941, -12.988,
       -13.035, -13.082, -13.129, -13.328, -13.440, -13.620, -13.775, -13.862, -13.923,
       -13.988, -14.085, -14.147, -14.176, -14.226, -14.342, -14.425, -14.497, -14.578,
       -14.642, -14.642, -14.657, -14.783, -15.026, -14.908, -15.111, -15.555, -16.000},
      // Channel 3: single-degenerate scenario (SDS) delay-time rate
      {-15.392, -15.392, -15.392, -15.392, -15.129, -14.801, -14.635, -14.594, -14.663,
       -14.732, -14.783, -14.820, -14.857, -14.881, -14.881, -14.881, -14.887, -14.938,
       -14.990, -15.023, -15.036, -14.651, -14.788, -14.779, -15.000, -14.817, -15.160,
       -14.870, -15.080, -15.043, -15.327, -15.415, -15.148, -15.425, -15.427, -15.244,
       -15.451, -15.376, -15.452, -15.485, -15.637, -15.704, -15.788, -16.144, -16.500},
      // Channel 4: helium-rich donor (HeRS) delay-time rate
      {-14.949, -14.949, -14.949, -14.076, -13.690, -13.574, -13.709, -13.844, -13.945,
       -14.027, -14.110, -14.195, -14.305, -14.415, -14.528, -14.653, -14.704, -14.649,
       -14.594, -14.575, -14.731, -16.086, -17.560, -19.035, -20.509, -21.984, -23.459,
       -24.933, -26.408, -27.882, -29.357, -30.831, -32.306, -33.780, -35.255, -36.729,
       -38.204, -39.678, -41.153, -42.627, -44.102, -45.576, -47.051, -48.525, -50.000},
  };

  // Convert age to Gyr and interpolate in log10(rate), extrapolating past the 14 Gyr knot.
  const double t_gyr = age_yr * 1.0e-9;
  if (t_gyr < kTimesGyr[0]) {
    return 0.0;
  }
  double log_rate = 0.0;
  if (t_gyr >= kTimesGyr[kNumKnots - 1]) {
    const int last = kNumKnots - 1;
    const double slope = (kLogRates[channel][last] - kLogRates[channel][last - 1]) /
                         (kTimesGyr[last] - kTimesGyr[last - 1]);
    log_rate = kLogRates[channel][last] + slope * (t_gyr - kTimesGyr[last]);
  } else {
    auto it = std::upper_bound(kTimesGyr, kTimesGyr + kNumKnots, t_gyr);
    const int idx = std::max(0, std::min(kNumKnots - 2, static_cast<int>(it - kTimesGyr) - 1));
    const double f = (t_gyr - kTimesGyr[idx]) / (kTimesGyr[idx + 1] - kTimesGyr[idx]);
    log_rate = (1.0 - f) * kLogRates[channel][idx] + f * kLogRates[channel][idx + 1];
  }
  return std::pow(10.0, log_rate);
}

// Samples whether a newly formed white dwarf explodes as a Type Ia supernova, its explosion
// lifetime measured from main-sequence birth (code time units), and its progenitor channel.
//
// Purpose & pipeline role:
//   Called when a star particle enters the white dwarf track so non-exploding remnants can be
//   passively demoted out of the active stellar feedback table while SN Ia progenitors receive
//   deterministic explosion times and channels.
//
// Governing physics & equations:
//   Model 1 follows Maoz et al. (2012) power-law DTD dP/dt ~ t^-beta over [t_WD_form, t_Hubble]
//   with analytic inverse-CDF sampling (log-uniform when beta == 1). Model 2 integrates the
//   Ruiter et al. (2011) total DTD over [t_WD_form, 14 Gyr] via 512-bin log-spaced composite
//   Simpson quadrature and selects {DDS, sCh, SDS, HeRS} from channel rate ratios at t_yr.
//
// Algorithm steps:
//   Step 1: Compute Hubble-time horizon (code units) and enforce the progenitor mass window.
//   Step 2: Apply deterministic fixed-delay override if wd_fixed_lifetime_myr > 0.
//   Step 3: Draw explosion probability on SplitMix64 stream 0 and rescale to u_time.
//   Step 4: Sample explosion age and channel for Maoz+2012 (model 1) or Ruiter+2011 (model 2).
//   Step 5: Convert explosion time to code units from BirthTime with a 1.5 * dt safety floor.
//
// MPI / OpenMP residency & invariants:
//   Stateless SplitMix64 draws keyed by `star_id` guarantee identical fates across MPI rank
//   counts and OpenMP schedules. Enzo LifeTime is measured from BirthTime, never epoch + delay.
WhiteDwarfSNIaDraw SampleWhiteDwarfSNIaFate(PINT star_id, double birth_mass_msun,
                                            double current_age_code, double dt_code,
                                            double time_units_s, int snia_model,
                                            const IndividualStarParams &params) {
  // Step 1: Set Hubble-time fallback horizon and reject stars outside the SN Ia mass window.
  WhiteDwarfSNIaDraw draw{};
  const double h_param = (ComovingCoordinates && HubbleConstantNow > static_cast<Real>(0))
                             ? static_cast<double>(HubbleConstantNow)
                             : 0.701;
  const double hubble_time_s = (1.0 / h_param) * 1.0e4 * Myr_s;
  const double hubble_time_code = hubble_time_s / time_units_s;
  draw.total_lifetime_code = 1000.0 * hubble_time_code;

  // Enforce progenitor mass window [IndividualStarSNIaMinimumMass, IndividualStarSNIaMaximumMass]
  // consistently across ALL SNIa models.
  if (snia_model <= 0 || birth_mass_msun < static_cast<double>(params.snia_min_mass) ||
      birth_mass_msun > static_cast<double>(params.snia_max_mass) ||
      !(params.snia_fraction > static_cast<Real>(0))) {
    return draw;
  }

  // Step 2: Deterministic testing override using a fixed post-WD delay in Myr.
  if (params.wd_fixed_lifetime_myr > static_cast<Real>(0)) {
    draw.will_explode = true;
    const double delay_code = std::max(
        1.5 * dt_code, static_cast<double>(params.wd_fixed_lifetime_myr) * Myr_s / time_units_s);
    draw.total_lifetime_code = std::max(0.0, current_age_code) + delay_code;
    if (snia_model == 2) {
      const double u_ch = SplitMix64Uniform01(params.effective_imf_seed(), star_id, 0x51A0, 0, 1U);
      const double t_yr = draw.total_lifetime_code * time_units_s / yr_s;
      double r_ch[4] = {Ruiter2011SNIaDTD(t_yr, 1), Ruiter2011SNIaDTD(t_yr, 2),
                        Ruiter2011SNIaDTD(t_yr, 3), Ruiter2011SNIaDTD(t_yr, 4)};
      const double r_sum = r_ch[0] + r_ch[1] + r_ch[2] + r_ch[3];
      if (r_sum > 0.0) {
        double csum = 0.0;
        draw.snia_channel = 3;
        for (int c = 0; c < 4; ++c) {
          csum += r_ch[c] / r_sum;
          if (u_ch <= csum) {
            draw.snia_channel = static_cast<std::int8_t>(c);
            break;
          }
        }
      } else {
        draw.snia_channel = 0;
      }
    } else {
      draw.snia_channel = 0;
    }
    return draw;
  }

  // Step 3: Draw explosion eligibility from stream 0 and condition u_time onto [0, 1).
  const double u_prob = SplitMix64Uniform01(params.effective_imf_seed(), star_id, 0x51A0, 0, 0U);
  const double f_snia = static_cast<double>(params.snia_fraction);
  if (u_prob >= f_snia) {
    return draw;  // ~95.7% of WDs never explode -> passive demotion out of RankStarTable!
  }

  const double u_time = u_prob / f_snia;  // Uniform [0, 1) conditioned on exploding!
  const double min_age_s = std::max(1.0e6 * yr_s, std::max(0.0, current_age_code) * time_units_s);
  const double max_age_s = std::max(min_age_s * 1.01, hubble_time_s);

  // Step 4: Sample explosion age and channel according to the configured DTD model.
  double t_explode_s = min_age_s;
  if (snia_model == 1) {
    // Maoz et al. (2012) power-law DTD: dP/dt ~ t^-beta over [t_WD_form, t_Hubble] from MS birth!
    const double beta = static_cast<double>(params.dtd_slope);
    if (std::abs(beta - 1.0) < 1.0e-7) {
      t_explode_s = min_age_s * std::pow(max_age_s / min_age_s, u_time);
    } else {
      const double p = 1.0 - beta;
      const double t0_p = std::pow(min_age_s, p);
      const double t1_p = std::pow(max_age_s, p);
      t_explode_s = std::pow(t0_p + u_time * (t1_p - t0_p), 1.0 / p);
    }
    draw.snia_channel = 0;
  } else if (snia_model == 2) {
    // Ruiter et al. (2011) 4-channel DTD conditioned on t >= current_age (t_WD_form) up to 14 Gyr!
    const double min_yr = std::max(1.0e6, min_age_s / yr_s);
    const double max_yr = std::max(min_yr * 1.01, 14.0e9);
    constexpr int kBins = 512;
    const double log_min = std::log10(min_yr);
    const double dlog = (std::log10(max_yr) - log_min) / static_cast<double>(kBins - 1);
    std::array<double, kBins> cdf{};
    double t_prev = min_yr;
    double f_a = Ruiter2011SNIaDTD(t_prev, 0);
    double accum = 0.0;
    for (int i = 1; i < kBins; ++i) {
      const double t_cur = std::pow(10.0, log_min + static_cast<double>(i) * dlog);
      const double f_mid = Ruiter2011SNIaDTD(0.5 * (t_prev + t_cur), 0);
      const double f_b = Ruiter2011SNIaDTD(t_cur, 0);
      accum += ((t_cur - t_prev) / 6.0) * (f_a + 4.0 * f_mid + f_b);
      cdf[static_cast<std::size_t>(i)] = accum;
      t_prev = t_cur;
      f_a = f_b;
    }
    double t_yr = min_yr;
    if (accum > 0.0) {
      const double target = u_time * accum;
      auto it = std::upper_bound(cdf.begin(), cdf.end(), target);
      const int idx = std::max(0, std::min(kBins - 2, static_cast<int>(it - cdf.begin()) - 1));
      const double c0 = cdf[static_cast<std::size_t>(idx)];
      const double c1 = cdf[static_cast<std::size_t>(idx + 1)];
      const double frac = (c1 > c0) ? ((target - c0) / (c1 - c0)) : 0.0;
      t_yr = std::pow(10.0, log_min + (static_cast<double>(idx) + frac) * dlog);
    }
    t_explode_s = t_yr * yr_s;

    // Draw specific Ruiter+2011 channel {0=DDS, 1=sCh, 2=SDS, 3=HeRS} at t_yr.
    const double u_ch = SplitMix64Uniform01(params.effective_imf_seed(), star_id, 0x51A0, 0, 1U);
    const double r_ch[4] = {Ruiter2011SNIaDTD(t_yr, 1), Ruiter2011SNIaDTD(t_yr, 2),
                            Ruiter2011SNIaDTD(t_yr, 3), Ruiter2011SNIaDTD(t_yr, 4)};
    const double r_sum = r_ch[0] + r_ch[1] + r_ch[2] + r_ch[3];
    draw.snia_channel = 0;
    if (r_sum > 0.0) {
      double csum = 0.0;
      draw.snia_channel = 3;
      for (int c = 0; c < 4; ++c) {
        csum += r_ch[c] / r_sum;
        if (u_ch <= csum) {
          draw.snia_channel = static_cast<std::int8_t>(c);
          break;
        }
      }
    }
  } else {
    ENZO_VFAIL("SampleWhiteDwarfSNIaFate: unsupported IndividualStarSNIaModel = {}.\n", snia_model);
  }

  // Step 5: Store lifetime relative to BirthTime (never add BirthTime onto LifeTime).
  draw.will_explode = true;
  draw.total_lifetime_code =
      std::max(std::max(0.0, current_age_code) + 1.5 * dt_code, t_explode_s / time_units_s);
  return draw;
}

// Lazily initializes primary/Pop III IMF lookup tables, PARSEC ZAMS tracks, and (when
// need_radiation_tables is true and blackbody_only == 0) OSTAR2002 atmosphere tables.
// Must be invoked collectively across all MPI ranks because table loaders perform MPI_Bcast.
int EnsureIndividualStarTablesInitialized(bool need_radiation_tables) {
  const auto &params = GlobalIndividualStarParams();
  const auto &chem_cfg = enzo::chem::GlobalConfig();

  // Initialize IMF CDF tables and PARSEC ZAMS tracks when individual-star physics is active.
  if (STARMAKE_METHOD(INDIVIDUAL_STAR) || STARFEED_METHOD(INDIVIDUAL_STAR)) {
    if (!PrimaryImfTable().is_initialized()) {
      PrimaryImfTable().initialize(params.imf_type,
                                   static_cast<double>(params.imf_lower_mass_cutoff),
                                   static_cast<double>(params.imf_upper_mass_cutoff), params);
    }
    if (chem_cfg.pop3_formation != 0 && !PopIIIImfTable().is_initialized()) {
      const double p3_lo = (PopIIILowerMassCutoff > static_cast<Real>(0))
                               ? static_cast<double>(PopIIILowerMassCutoff)
                               : 10.0;
      const double p3_hi =
          (PopIIIUpperMassCutoff > p3_lo) ? static_cast<double>(PopIIIUpperMassCutoff) : 300.0;
      const double p3_char =
          (PopIIIStarMass > static_cast<Real>(0)) ? static_cast<double>(PopIIIStarMass) : 20.0;
      PopIIIImfTable().initialize(3, p3_lo, p3_hi, params, p3_char,
                                  static_cast<double>(PopIIIInitialMassFunctionSlope));
    }
    if (ParsecZamsTable::instance().ensure_loaded(params.table_directory) == FAIL) {
      return FAIL;
    }
  }

  // Load PARSEC tracks for FUV heating and OSTAR2002 spectra for non-blackbody rates.
  if (need_radiation_tables) {
    if ((STARMAKE_METHOD(INDIVIDUAL_STAR) || STARFEED_METHOD(INDIVIDUAL_STAR) ||
         params.fuv_heating != 0) &&
        !ParsecZamsTable::instance().is_loaded()) {
      if (ParsecZamsTable::instance().ensure_loaded(params.table_directory) == FAIL) {
        return FAIL;
      }
    }
    if (params.blackbody_only == 0) {
      if (Ostar2002Table::instance().ensure_loaded(params.table_directory) == FAIL) {
        return FAIL;
      }
    }
  }
  return SUCCESS;
}

}  // namespace enzo::star
